"""Recompute the paper tables from the included aggregates, without network access."""

import pandas as pd, numpy as np
from pathlib import Path
from math import ceil


def read(name):
    return pd.read_csv(Path("tables") / name)


d = pd.read_csv("summary.csv")
p = read("pooled.csv")
print("Table 1")
for panel, n, imm in [("all", 401, 352), ("crypto", 401, 391), ("api", 299, 228)]:
    g = d[d.panel == panel]
    assert len(g) == n and (g.depth == g.k95).sum() == imm
    print(
        panel,
        n,
        imm,
        g[["depth", "exact", "k95", "k99", "k100"]].median().tolist(),
        g["first"].mean(),
        g["first"].min(),
        g.guarantee.mean(),
        g.share95.mean(),
    )
    if panel != "api":
        z = (
            p[p.crypto == (panel == "crypto")]
            .dropna(subset="optimal")
            .merge(g, left_on="day", right_on="date", suffixes=("_p", ""))
        )
        assert len(z) == n and (z.depth == z.depth_p).all()
        print(
            "constraint, search and combined medians",
            np.median(z.optimal / z.top),
            z["first"].median(),
            np.median(z.optimal / z.top * z["first"]),
        )
        print(
            "greedy later",
            (z.greedydepth > z.depth).sum(),
            "median greedy depth",
            z.greedydepth.median(),
        )
    else:
        continue
print("Table 2")
s = read("stars.csv")
print(s.n.sum(), s.star.mean(), s.random.mean())
q = read("observations.csv.gz")
for v in ["base", "strict", "three", "week"]:
    g = q[(q.variant == "base") & ~q.tie] if v == "strict" else q[q.variant == v]
    print(
        v,
        len(g),
        g.groupby("t")[["star", "random"]].mean().mean().tolist(),
        g[["eps0", "eps1", "eps2", "eps3"]].median().tolist(),
    )
print("Tables 3 and 5")
f = read("daily.csv.gz").query('mode=="pool" and variant=="main"')
f = pd.concat([f, read("other_caps.csv.gz")])
assert np.allclose(f.gross, f.fund + f.basis)
b = read("results.csv").query('mode=="pool" and variant=="main"')
rng = np.random.default_rng(999)


def tail(x):
    k = ceil(x.shape[-1] * 0.05)
    return np.partition(x, k - 1, axis=-1)[..., :k].mean(-1)


ci = read("cap_ci.csv")
capital = read("capital.csv")
for sample in ["early", "late"]:
    z = f[f["sample"] == sample]
    gross = z.pivot(index="t", columns="rule", values="gross")
    assert gross.notna().all().all()
    a = gross.top.values
    train = gross.index < (gross.index.max() + gross.index.min() + 1) / 2
    for rule in ["top", "cap2", "disjoint"]:
        r = z[z.rule == rule]
        y = gross[rule].values
        for fee in [0, 1, 5]:
            net = y - fee * r.turn.values
            row = b[(b["sample"] == sample) & (b.rule == rule) & (b.fee == fee)].iloc[0]
            assert np.allclose(
                [
                    net.mean(),
                    net.std(),
                    tail(net),
                    r.turn.mean(),
                    r.fund.mean(),
                    r.basis.mean(),
                ],
                [row.avg, row.sd, row.tail5, row.turn, row.fund, row.basis],
            )
        print(
            sample,
            rule,
            len(y),
            np.round(
                [
                    r.fund.mean(),
                    r.basis.mean(),
                    y.mean(),
                    y.std(),
                    tail(y),
                    np.mean(y < 0),
                    r.turn.mean(),
                    y.mean() / r.turn.mean(),
                    y.mean() - r.turn.mean(),
                    net.mean(),
                ],
                5,
            ),
        )
        h = np.argsort(a)[: ceil(len(a) * 0.05)]
        if rule == "cap2":
            print(
                "same worst days of top",
                len(h),
                "improved",
                sum(y[h] > a[h] + 1e-9),
                "mean change",
                np.mean(y[h] - a[h]),
                "intersection",
                len(set(h) & set(np.argsort(y)[: len(h)])),
            )
    print("Table 4")
    m = min(1, gross.disjoint.values[train].std() / a[train].std())
    for name, x in [
        ("baseline", m * a[~train]),
        ("disjoint", gross.disjoint.values[~train]),
    ]:
        vals = [x.mean(), x.std(), tail(x)]
        print(name, m, len(x), vals)
        assert np.allclose(
            vals,
            capital.query(
                'sample==@sample and variant=="main" and fee==0 and part=="second"'
            )[name],
        )
    for cap in [1, 2, 3, 4, 5]:
        y = gross["disjoint" if cap == 1 else "cap" + str(cap)].values
        for span, mask in [
            ("all", np.ones(len(a), bool)),
            ("first", train),
            ("last", ~train),
        ]:
            n = mask.sum()
            ix = (
                (rng.integers(n, size=(3000, ceil(n / 14), 1)) + np.arange(14)) % n
            ).reshape(3000, -1)[:, :n]
            for metric, func in [
                ("tail", tail),
                ("mean", lambda x: x.mean(-1)),
                ("sd", lambda x: x.std(-1)),
            ]:
                v = func(y[mask][ix]) - func(a[mask][ix])
                target = ci.query(
                    "sample==@sample and cap==@cap and span==@span and metric==@metric"
                ).iloc[0]
                assert np.allclose(
                    np.percentile(v, [2.5, 97.5]), [target.lo, target.hi]
                )
print("Paired block intervals verified.")
a = read("allocation.csv")
a["calc"] = a.counts.apply(lambda s: 10 / (10 + sum(int(k) // 2 for k in s.split(","))))
assert np.allclose(a.calc, a.bound)
m = a.merge(d, on=["panel", "date"], validate="one_to_one")
assert len(m) == len(d) and (m.bound <= m.guarantee + 1e-8).all()
print("Mean conditional bound", m.groupby("panel").bound.mean())
print("Worst 5% of uninterrupted windows in bp")
h = read("horizon.csv")
for (sample, rule), g in f[f.rule.isin(["top", "cap2", "disjoint"])].groupby(
    ["sample", "rule"]
):
    q = g.set_index("t").gross
    for L in [7, 14]:
        z = q.reindex(range(q.index.min(), q.index.max() + 1)).rolling(L).sum().dropna()
        row = h.query(
            "sample==@sample and rule==@rule and fee==0 and horizon==@L"
        ).iloc[0]
        assert len(z) == row.windows and np.isclose(tail(z.values), row["tail"])
        print(sample, rule, L, len(z), round(tail(z.values), 4))
