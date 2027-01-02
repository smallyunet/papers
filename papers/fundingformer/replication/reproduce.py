"""Rebuild all table bodies and paired date intervals from score aggregates."""

from pathlib import Path
import hashlib
import argparse
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
IN = ROOT / "inputs"


def read(key):
    return pd.read_csv(IN / (key + ".csv"))


def load(key):
    d = read(key).set_index("date")
    d.index = pd.to_datetime(d.index)
    assert d.index.is_unique and d.index.is_monotonic_increasing
    return d


def draws(x, block):
    # Sample common calendar starts across columns, including a partial final block.
    x = x.reindex(pd.date_range(x.index[0], x.index[-1])).to_numpy()
    n = len(x)
    assert n >= block
    v = np.column_stack([np.nan_to_num(x), np.isfinite(x[:, 0])])
    cs = np.vstack([np.zeros(v.shape[1]), np.tile(v, (2, 1)).cumsum(axis=0)])
    rng = np.random.default_rng(17)
    m, r = divmod(n, block)
    full = cs[block : n + block] - cs[:n]
    for _ in range(40):
        ix = rng.integers(0, n, (250, m + int(r > 0)))
        z = full[ix[:, :m]].sum(1)
        if r:
            j = ix[:, -1]
            z += cs[j + r] - cs[j]
        assert (z[:, -1] > 0).all()
        yield z[:, :-1] / z[:, [-1]]


def paired(d, tests, block, tag, records):
    df = pd.DataFrame({k + "-" + v: d[k] - d[v] for k, v, _ in tests})
    assert df.notna().all().all()
    boot = np.concatenate(list(draws(df, block)))
    ans = {}
    for (k, v, level), key, x in zip(tests, df, boot.T):
        lo, hi = np.quantile(x, [(1 - level) / 2, (1 + level) / 2])
        a = (df[key].mean(), lo, hi)
        ans[key] = a
        records.append([tag, block, key, level, *a, len(df), int((df[key] > 0).sum())])
    return ans


def run():
    assert __debug__
    for row in (ROOT / "SHA256SUMS").read_text().splitlines():
        h, path = row.split("  ")
        assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == h, path
    tables = []
    records = []

    def table(key, lines):
        tables.append(
            "\\newcommand{\\"
            + key
            + "}{%\n"
            + "\n".join(" & ".join(str(x) for x in line) + r"\\" for line in lines)
            + "\n}"
        )

    def num(v, n=4):
        return f"\u0024{v:.{n}f}\u0024"

    def ci(a, n=4):
        return num(a[0], n) + r" \,[" + num(a[1], n) + ", " + num(a[2], n) + "]"

    def vals(a, items, n=4):
        return [num(a[k], n) for k in items.split()]

    panels = {k: load(k) for k in ["rolling", "new"]}
    r, h = panels.values()
    assert len(r) == 1341 and len(h) == 541
    means = {k: d.mean() for k, d in panels.items()}
    all_ci = {}
    test = [
        ("net", "mix", 0.975),
        ("joint", "mix", 0.975),
        ("direct", "fixed", 0.9875),
        ("convex", "fixed", 0.9875),
        ("fixed20", "adaptive", 0.9875),
        ("mix", "adaptive", 0.9875),
        ("joint", "net", 0.95),
        ("direct", "net", 0.95),
        ("convex", "fixed20", 0.95),
        ("pooled", "adaptive", 0.95),
        ("placebo", "adaptive", 0.95),
        ("volatility", "adaptive", 0.95),
        ("direct", "cap", 0.95),
        ("shuffle", "fixed", 0.95),
        ("equal_tree", "fixed", 0.95),
    ]
    for panel, d in panels.items():
        f = read("pairs_" + panel)
        assert not f.duplicated(["date", "split"]).any()
        assert f.groupby("date").size().eq(10 if panel == "rolling" else 1).all()
        np.testing.assert_allclose((f.net + f.joint) / 2 - f.mix, f.cancel, atol=1e-10)
        avg = f.groupby("date").mean(numeric_only=True)
        assert list(avg.index) == list(d.index.strftime("%Y-%m-%d"))
        np.testing.assert_allclose(d[avg.columns], avg, atol=1e-10)
        for n in ["", "20", "80"]:
            np.testing.assert_allclose(
                d.convex - d["fixed" + n],
                d["gross" + n] - d["wrong" + n] - d["overshoot" + n],
                atol=1e-10,
            )
        np.testing.assert_allclose(
            d[["w0", "w20", "w80", "w160"]].sum(1), 1, atol=1e-10
        )
        extra = [
            (k, "mix", 0.95) for k in ["two_net", "two_tree", "net3", "switch", "mix3"]
        ]
        for block in (7, 14, 28, 61):
            c = paired(d, test + extra, block, panel, records)
            if block == 14:
                all_ci[panel] = c
        print(
            panel,
            "direct to net, joint to net (%), static share (%):",
            100 * (1 - d.net.mean() / d.direct.mean()),
            100 * (1 - d.net.mean() / d.joint.mean()),
            100 * (d.direct - d.convex).mean() / (d.direct - d.fixed).mean(),
        )
    early = read("development")
    lines = []
    for k, d in early.groupby("panel"):
        assert len(d) == 61
        a = d.mean(numeric_only=True)
        lines.append(
            [
                {
                    "23_0": "2023",
                    "24_0": "2024",
                    "25_0": "2025",
                    "26_0": "2026, original",
                    "26_1": "2026, additional",
                }[k],
                *vals(a, "tree joint net"),
                *(
                    vals(a, "attention_median uniform_adaptive flat_adaptive")
                    if k >= "25_0"
                    else ["--"] * 3
                ),
            ]
        )
    table("DevRows", lines)
    dev = read("pilot").groupby(["model", "source"]).mae_bp.mean()
    np.testing.assert_allclose(
        dev.loc[["lightgbm", "nano"]], [4.719, 4.589, 5.310, 5.324], atol=0.0005, rtol=0
    )
    fresh = read("fresh_costs")
    for k in ["20", ""]:
        np.testing.assert_allclose(
            fresh.convex - fresh["fixed" + k],
            fresh["gross" + k] - fresh["wrong" + k] - fresh["overshoot" + k],
            atol=1e-10,
        )
    rev = read("reversal")
    daily = read("reversal_daily")
    for (orientation, group), sub in daily.groupby(["orientation", "group"]):
        x = sub.drop(columns=["orientation", "group"]).set_index("date")
        x.index = pd.to_datetime(x.index)
        assert (
            x.index.is_unique and x.index.isin(r.index).all() and x.notna().all().all()
        )
        boot = np.concatenate(list(draws(x.reindex(r.index), 14)))
        results = np.vstack([x.mean(), np.quantile(boot, [0.025, 0.975], axis=0)]).T
        ref = rev[(rev.orientation == orientation) & (rev.group == group)].set_index(
            "metric"
        )
        assert ref.days.eq(len(x)).all()
        np.testing.assert_allclose(
            results, ref.loc[x.columns, ["mean", "lo", "hi"]], rtol=0, atol=1e-9
        )
    print("Verified", len(rev), "reversal intervals.")
    lines = []
    for group, metric, label in [
        ("all", "tree_gain", "All, joint tree"),
        ("high", "tree_gain", "High, joint tree"),
        ("high", "attention", "High, uniform"),
        ("high", "mlp_gap", "High, MLP"),
        ("target_out", "cap_effect", "Target outside, clipping"),
    ]:
        q = rev[(rev.group == group) & (rev.metric == metric)].sort_values(
            "orientation"
        )
        assert list(q.orientation) == ["A", "B"]
        lines.append([label, *[ci(v) for v in q[["mean", "lo", "hi"]].values]])
    table("ReverseRows", lines)
    labels = {
        "direct": "Direct L1",
        "smooth160": "Direct smooth, 160",
        "smooth960": "Direct smooth, 960",
        "short": "Joint, 156 trees",
        "joint": "Joint, 960 trees",
        "net": "Transformer",
        "mix": "Equal blend",
        "fixed20": "Static + 20",
        "fixed": "Static + 160",
        "convex": "Static",
        "adaptive": "Six states",
    }

    def both(key, items, n=5):
        table(
            key,
            [[label, *[num(m[k], n) for m in means.values()]] for k, label in items],
        )

    both(
        "BaseRows",
        [
            ("last", "Yesterday"),
            ("latest", "Latest eight hours times three"),
            *[
                (k, labels[k])
                for k in [
                    "direct",
                    "smooth960",
                    "convex",
                    "fixed20",
                    "fixed",
                    "short",
                    "joint",
                    "net",
                    "mix",
                ]
            ],
        ],
    )
    table(
        "BlendRows",
        [
            [label, num(r[k].mean(), 5), ci(all_ci["rolling"][k + "-mix"], 5)]
            for k, label in [
                ("net", "Transformer"),
                ("joint", "Joint tree"),
                ("two_net", "Two networks"),
                ("two_tree", "Two tree specifications"),
                ("net3", "Three networks"),
                ("switch", "Volatility switch"),
                ("mix3", "Three networks plus tree"),
            ]
        ],
    )
    years = []
    f = read("pairs_rolling")
    decisions = read("decisions").set_index("scope")
    for year, d in r.groupby(r.index.year):
        g = f[f.date.str[:4] == str(year)].groupby("split").mean(numeric_only=True)
        n = ((g.net > g.mix) & (g.joint > g.mix)).sum()
        bounds = paired(d, test[:2], 14, str(year), records)
        passed = n >= 8 and all(t[1] > 0 for t in bounds.values())
        assert (
            n == decisions.loc[str(year), "wins"]
            and passed == decisions.loc[str(year), "passes"]
        )
        years.append(
            [
                year,
                len(d),
                *vals(d.mean(), "net joint mix"),
                f"{n}/10",
                "Yes" if passed else "No",
            ]
        )
    table("YearRows", years)
    s = f.groupby("split").mean(numeric_only=True)
    assert ((s.net > s.mix) & (s.joint > s.mix)).sum() == 10
    assert (s.adaptive < s.fixed20).sum() == 5 and (s.mix < s.adaptive).all()
    monthly = r.resample("MS").mean()
    assert ((monthly.net > monthly.mix) & (monthly.joint > monthly.mix)).sum() == 26
    paired(load("no_development"), test[:2], 14, "no_development", records)
    table(
        "MainRows",
        [
            [label, *[ci(c[k], 5) for c in all_ci.values()]]
            for k, label in [
                ("net-mix", "Network $-$ blend"),
                ("joint-mix", "Joint $-$ blend"),
                ("direct-fixed", "Direct $-$ R160"),
                ("convex-fixed", "Static $-$ R160"),
                ("fixed20-adaptive", "R20 $-$ adaptive"),
                ("mix-adaptive", "Blend $-$ adaptive"),
            ]
        ],
    )
    both(
        "ResidualRows",
        [
            ("feature", "Static as a direct-tree feature"),
            ("last_tree", "Yesterday + tree"),
            ("latest_tree", "Latest eight hours times three + tree"),
            ("equal_tree", "Uniform anchors + tree"),
            ("omit_tree", "Omit latest anchor and refit + tree"),
            ("daily_tree", "Daily lags in residual tree"),
            ("shuffle", "Permuted training residuals"),
            ("linear", "Linear correction"),
            ("cap", "Clip final forecast to training range"),
            ("fixed20", "20 rounds"),
            ("fixed80", "80 rounds"),
            ("fixed", "160 rounds"),
        ],
    )
    table(
        "CostRows",
        [
            [
                label,
                n or "160",
                *vals(
                    a,
                    "move"
                    + (n or "160")
                    + " gross"
                    + n
                    + " wrong"
                    + n
                    + " overshoot"
                    + n,
                ),
                num(a.convex - a["fixed" + n]),
            ]
            for label, a in zip(["Rolling", "Early"], means.values())
            for n in ["20", "80", ""]
        ],
    )
    both(
        "PolicyRows",
        [
            ("pooled", "One weight vector per fit"),
            ("volatility", "Contract volatility only"),
            ("adaptive", "Six states"),
            ("placebo", "Permuted states"),
            ("scaled", "Multiplier on 20 rounds"),
            ("half", "Mean of 20 and 160 rounds"),
            ("market", "Source market only"),
            ("crossed", "Market and contract volatility"),
        ],
    )
    vol = read("volatility")
    st = read("states").query("kind=='state'").copy()
    st["vol"] = st.label.astype(int) // 2
    lines = []
    for name, label in zip(panels, ["Rolling", "Early"]):
        bins = read("bins_" + name)
        for i, v in enumerate(["Low", "Medium", "High"]):
            b = bins[bins.vol == i].set_index("date")[["share", "fixed20", "mix"]]
            b.index = pd.to_datetime(b.index)
            assert b.index.equals(panels[name].index)
            z = np.concatenate(list(draws(b, 14)))
            assert (z[:, 0] > 0).all()
            x = st[(st.panel == name) & (st.vol == i)]
            y = vol[(vol.panel == name) & (vol.vol == i)].set_index("ref")
            for ref in ["fixed20", "mix"]:
                np.testing.assert_allclose(
                    [b.share.mean(), b[ref].mean()],
                    y.loc[ref, ["share", "contribution"]].astype(float),
                    rtol=0,
                    atol=1e-9,
                )
                np.testing.assert_allclose(
                    np.quantile(z[:, b.columns.get_loc(ref)] / z[:, 0], [0.025, 0.975]),
                    y.loc[ref, ["lo", "hi"]].astype(float),
                    rtol=0,
                    atol=1e-9,
                )
                np.testing.assert_allclose(
                    x["contribution_" + ref].sum() / x.mass.sum(),
                    y.loc[ref, "gain"],
                    atol=1e-9,
                )
            lines.append(
                [
                    label,
                    v,
                    num(100 * x.mass.sum(), 2),
                    num(y.loc["fixed20", "gain"], 5),
                    num(y.loc["mix", "gain"], 5),
                    num(y.loc["mix", "contribution"], 5),
                ]
            )
    table("VolRows", lines)
    print("Verified", len(vol), "volatility intervals.")
    cover = read("coverage").set_index("panel")
    lines = []
    transfer = read("transfer")
    for k, label in [
        ("new", "New tickers"),
        ("min5", "At least five per venue"),
        ("overlap", "Common family-days"),
        ("matched_control", "Familiar tickers"),
        ("kucoin_new", "KuCoin, new"),
        ("deribit", "Deribit proxy"),
        ("long_binance_new", "Binance only"),
        ("late", "2025"),
        ("held", "2026, original"),
        ("fresh", "2026, additional"),
    ]:
        if k == "new":
            d = h
        else:
            d = transfer[transfer.panel == k].drop(columns="panel").set_index("date")
            d.index = pd.to_datetime(d.index)
            paired(
                d,
                [
                    ("fixed20", "adaptive", 0.95),
                    ("mix", "adaptive", 0.95),
                    ("net", "mix", 0.95),
                    ("joint", "mix", 0.95),
                ],
                14,
                k,
                records,
            )
        assert len(d) == cover.loc[k, "days"]
        lines.append(
            [
                label,
                len(d),
                f"{cover.loc[k, 'targets']:,.0f}",
                *vals(d.mean(), "fixed20 adaptive net joint mix"),
            ]
        )
    table("TransferRows", lines)
    loo = read("leave_one")
    assert len(loo) == loo.fam.nunique() == 48
    np.testing.assert_allclose(
        [loo.net.min(), loo.net.max(), loo.joint.min(), loo.joint.max()],
        [0.01623, 0.01771, 0.02238, 0.02643],
        atol=0.000005,
        rtol=0,
    )
    stats = read("contributions").query("kind=='outside'")
    for name, a in means.items():
        z = stats[stats.panel == name]
        np.testing.assert_allclose(z.weight.sum(), 1, atol=1e-10)
        for model in ["convex", "direct", "mix", "cap"]:
            np.testing.assert_allclose(
                z[model].sum(), a[model] - a["fixed"], atol=1e-8, rtol=0
            )
        for ref in ["fixed20", "mix"]:
            bins = vol[(vol.panel == name) & (vol.ref == ref)]
            np.testing.assert_allclose(
                bins.contribution, bins.share * bins.gain, atol=1e-9
            )
            np.testing.assert_allclose(
                bins.contribution.sum(), a[ref] - a.adaptive, atol=1e-9
            )
    audit = read("fits")
    train = audit[audit.name.str.startswith("80")]
    assert (len(train), train.n.min(), train.n.max()) == (440, 2431, 2952)
    assert (len(audit), audit.folds.sum(), audit.oof.sum()) == (494, 1974, 671845)
    return "\n".join(tables) + "\n", pd.DataFrame(
        records,
        columns=[
            "panel",
            "block",
            "contrast",
            "level",
            "gain",
            "lo",
            "hi",
            "days",
            "wins",
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    tex, df = run()
    target = ROOT.parent / "rows.tex"
    expected = ROOT / "intervals.csv"
    if args.write:
        target.write_text(tex)
        df.to_csv(expected, index=False, float_format="%.12g")
    else:
        assert target.read_text() == tex, "LaTeX rows differ"
        pd.testing.assert_frame_equal(df, pd.read_csv(expected), rtol=1e-9, atol=1e-10)
    print("Verified all table bodies and", len(df), "paired intervals.")
