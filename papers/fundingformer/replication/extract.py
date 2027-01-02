"""Optional bridge from archived research runs to public loss summaries."""

import hashlib
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

root, out = map(Path, sys.argv[1:])
out.mkdir(parents=True, exist_ok=True)
new = set(
    pd.read_csv(root / "P9-A/data/inventory.csv", keep_default_na=False)
    .query("group=='new'")
    .fam
)
assert len(new) == 48


def read(name):
    return pd.read_csv(root / name, keep_default_na=False)


def write(d, name):
    d.to_csv(out / (name + ".csv"), index=False, float_format="%.14g")


def scores(panel):
    # Independent row arithmetic, then equal weights across venues and orientations.
    frames = []
    groups = []
    pattern = "80*.json" if panel == "rolling" else "matched-*.json"
    for f in sorted((root / "P11/fits").glob(pattern)):
        path = f.with_suffix(".csv.gz")
        assert (
            hashlib.sha256(path.read_bytes()).hexdigest()
            == json.loads(f.read_text())["sha"]
        )
        q = read(path)
        if panel == "new":
            q = q[q.fam.isin(new) & q.venue.isin(["binance", "bybit"])]
        assert not q.duplicated(["date", "fam", "venue", "source"]).any()
        assert q.groupby(["date", "fam", "venue"]).size().eq(2).all()
        e = (
            q[["convex", "fixed20", "fixed80", "fixed", "adaptive", "joint"]]
            .sub(q.bp, axis=0)
            .abs()
        )
        r = q[["net17", "net29", "net43"]].sub(q.bp, axis=0).to_numpy()
        u = (q.joint - q.bp).to_numpy()[:, None]
        e["net"] = abs(r).mean(1)
        e["mix"] = abs((r + u) / 2).mean(1)
        e["opposite"] = (r * u < 0).mean(1)
        e["cancel"] = np.where(r * u < 0, np.minimum(abs(r), abs(u)), 0).mean(1)
        for i in range(3):
            mask = (q.state // 2 == i).astype(float)
            part = pd.DataFrame(
                dict(
                    share=mask,
                    fixed20=mask * (e.fixed20 - e.adaptive),
                    mix=mask * (e.mix - e.adaptive),
                )
            )
            groups.append(
                part.groupby([q.date, q.venue])
                .mean()
                .groupby(level=0)
                .mean()
                .reset_index()
                .assign(vol=i)
            )
        frame = (
            e.groupby([q.date, q.venue]).mean().groupby(level=0).mean().reset_index()
        )
        frames.append(frame.assign(split=f.stem.split("-")[0]))
    write(
        pd.concat(groups).groupby(["date", "vol"]).mean().reset_index(), "bins_" + panel
    )
    z = pd.concat(frames)
    assert z.groupby("date").size().eq(10 if panel == "rolling" else 1).all()
    write(
        z[
            [
                "date",
                "split",
                "net",
                "joint",
                "mix",
                "fixed20",
                "adaptive",
                "opposite",
                "cancel",
            ]
        ],
        "pairs_" + panel,
    )
    return z.groupby("date").mean(numeric_only=True)


for panel in ["rolling", "new"]:
    d = scores(panel)
    for path in [
        (
            "P8/results/daily.csv"
            if panel == "rolling"
            else "P9-A/results/matched-new.csv"
        ),
        "P10/results/" + panel + ".csv",
        "P11/results/" + panel + ".csv",
        "P11/breadth/" + panel + "-daily.csv",
    ]:
        old = read(path).set_index("date")
        if path.startswith("P10/"):
            old = old.rename(columns={"move": "move160"})
        assert old.index.equals(d.index)
        for col in old.select_dtypes("number"):
            if col in d:
                np.testing.assert_allclose(d[col], old[col], rtol=0, atol=1e-6)
            else:
                d[col] = old[col]
    write(d.reset_index(), panel)
    print(
        panel,
        len(d),
        d[["net", "joint", "mix", "fixed20", "adaptive", "opposite", "cancel"]]
        .mean()
        .to_dict(),
    )

early = []
for tag in ["23_0", "24_0", "25_0", "26_0", "26_1"]:
    d = read("P5/" + tag + "/date.csv").set_index("date")[["tree", "net", "joint"]]
    if tag in ["25_0", "26_0", "26_1"]:
        p = {"25_0": "external25", "26_0": "original", "26_1": "fresh26"}[tag]
        z = read("P4/" + p + "/daily.csv").groupby("date").mean(numeric_only=True)
        np.testing.assert_allclose(
            d[["tree", "net"]], z[["tree", "attention_adaptive"]], atol=1e-6, rtol=0
        )
        d = d.join(
            z[
                [
                    "attention_median",
                    "attention_static",
                    "uniform_adaptive",
                    "flat_adaptive",
                ]
            ]
        )
    early.append(d.reset_index().assign(panel=tag))
write(pd.concat(early), "development")
write(read("P2/main17/scores.csv")[["venue", "source", "model", "mae_bp"]], "pilot")
write(
    read("P10/results/fresh.csv")[
        [
            "date",
            "convex",
            "fixed20",
            "fixed",
            "gross20",
            "wrong20",
            "overshoot20",
            "gross",
            "wrong",
            "overshoot",
        ]
    ],
    "fresh_costs",
)
contrasts = []
rows = []
for code, folder in [("A", "P7"), ("B", "review")]:
    q = read(folder + "/diagnostics/parts.csv.gz")
    y = q.bp.to_numpy()[:, None]
    lo, hi = q.lo.to_numpy()[:, None], q.hi.to_numpy()[:, None]
    n, u, m = [
        q[[key + str(seed) for seed in (17, 29, 43)]].to_numpy()
        for key in ("net", "uniform", "flat")
    ]
    e = abs(n - y).mean(1)
    gain = abs(q.joint - q.bp) - e
    capped = abs(q.joint.clip(q.lo, q.hi) - q.bp) - abs(n.clip(lo, hi) - y).mean(1)
    score = pd.DataFrame(
        dict(
            tree_gain=gain,
            attention=abs(u - y).mean(1) - e,
            mlp_gap=abs(m - y).mean(1) - e,
            cap_effect=gain - capped,
        )
    )
    for group, mask in [
        ("all", q.date.notna()),
        ("high", q.vol.eq("high")),
        ("target_out", q.target_out),
    ]:
        daily = score[mask].groupby([q.date, q.venue]).mean().groupby(level=0).mean()
        contrasts.append(daily.reset_index().assign(orientation=code, group=group))
    p = read(folder + "/diagnostics/intervals.csv")
    p = p[
        (p.period == "all")
        & (p.block == 14)
        & p.group.isin(["all", "high", "target_out"])
        & p.metric.isin(["tree_gain", "attention", "mlp_gap", "cap_effect"])
    ]
    rows.append(p.assign(orientation=code))
write(pd.concat(rows), "reversal")
write(pd.concat(contrasts), "reversal_daily")
for path, name in [
    ("P10/results/gains.csv", "contributions"),
    ("P11/results/breakdown.csv", "states"),
    ("P11/results/volatility_check.csv", "volatility"),
    ("P11/results/audit.csv", "fits"),
    ("P8/results/loo.csv", "leave_one"),
]:
    write(read(path), name)
s = read("P11/results/mae.csv")
panels = [
    "rolling",
    "new",
    "long_binance_new",
    "matched_control",
    "kucoin_new",
    "deribit",
    "late",
    "held",
    "fresh",
    "min5",
    "min2",
    "overlap",
    "strict",
]
write(
    s[s.panel.isin(panels)][["panel", "days", "targets", "tickers", "first", "end"]],
    "coverage",
)
more = []
for panel in panels[2:]:
    d = read("P11/results/" + panel + ".csv")
    more.append(
        d[
            ["date", "fixed20", "adaptive", "mix", "net", "joint", "fixed", "convex"]
        ].assign(panel=panel)
    )
write(pd.concat(more), "transfer")
for path, name in [
    ("P8/results/no_dev.csv", "no_development"),
    ("P8/results/replication_check.csv", "decisions"),
]:
    write(read(path), name)
