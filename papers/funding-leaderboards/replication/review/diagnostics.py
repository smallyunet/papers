"""Numerical review using daily portfolio aggregates. No external requests."""

import numpy as np, pandas as pd
from math import ceil

rng = np.random.default_rng(14159)
B = 4000


def tail(x):
    k = ceil(x.shape[-1] / 20)
    return np.partition(x, k - 1, axis=-1)[..., :k].mean(-1)


def boot(t, L=14, calendar=True):
    a = np.arange(min(t), max(t) + 1) if calendar else t
    n = len(a)
    idx = ((rng.integers(n, size=(B, ceil(n / L), 1)) + np.arange(L)) % n).reshape(
        B, -1
    )[:, :n]
    return pd.Index(t).get_indexer(a[idx.ravel()]).reshape(idx.shape)


def stat(x, idx):
    ok = idx >= 0
    n = ok.sum(-1)
    k = (n + 19) // 20
    r = np.where(ok, x[idx], np.inf)
    r = np.partition(r, k.max() - 1, axis=-1)[:, : k.max()]
    r.sort(axis=-1)
    return np.stack(
        [
            np.where(ok, x[idx], 0).sum(-1) / n,
            r.cumsum(-1)[np.arange(len(k)), k - 1] / k,
        ],
        axis=-1,
    )


def point(x):
    return np.array([x.mean(), tail(x)])


def comp(a, b, idx):
    return point(b) - point(a), stat(b, idx) - stat(a, idx)


def record(s, label, a, b, idx):
    effect, dist = comp(a, b, idx)
    lo, hi = np.percentile(dist, [2.5, 97.5], axis=0)
    rows.append(
        [
            s,
            label,
            len(a),
            *point(a),
            *point(b),
            effect[0],
            lo[0],
            hi[0],
            effect[1],
            lo[1],
            hi[1],
        ]
    )
    return effect, dist


raw = pd.read_csv("replay.csv")
br = pd.read_csv("bridge.csv")
port = pd.read_csv("inputs/daily.csv")
other = pd.read_csv("inputs/other_caps.csv")
rows = []
effect = []
dist = []
for s, g in raw.query("complete and variant=='main'").groupby("sample"):
    t = g.t.values
    base = g.top.values
    two = g.two.values
    cut = t < (min(t) + max(t) + 1) / 2
    idx = boot(t)
    for L in [7, 14, 28]:
        record(s, f"calendar{L}", base, two, idx if L == 14 else boot(t, L))
    for cap in [1, 2, 3, 4]:
        b = (
            g.one.values
            if cap == 1
            else two
            if cap == 2
            else other.query(
                "sample==@s and rule==@rule",
                local_dict={"rule": "cap" + str(cap), "s": s},
            )
            .set_index("t")
            .loc[t]
            .gross.values
        )
        p, v = record(s, f"cap{cap}", base, b, idx)
        effect.append(p[1])
        dist.append(v[:, 1])
    for name, sub in raw[
        raw.complete & raw.t.isin(t) & (raw["sample"] == s) & (raw.variant != "main")
    ].groupby("variant"):
        record(s, name, sub.top.values, sub.two.values, boot(sub.t.values))
    for label, mask in [
        ("first", cut),
        ("last", ~cut),
        ("gap_1pc", g.gap <= 0.01),
        ("gap_halfpc", g.gap <= 0.005),
    ]:
        record(s, label, base[mask], two[mask], boot(t[mask]))
    for r in ["cap2", "disjoint"]:
        z = port[port["sample"] == s].pivot(index="t", columns="rule", values="gross")
        cost = port[port["sample"] == s].pivot(index="t", columns="rule", values="turn")
        ratio = min(1, z[r][cut].std() / z.top[cut].std())
        ev = boot(t[~cut])
        print(
            s,
            r,
            "train ratio",
            ratio,
            "evaluation sd",
            z.top[~cut].std(ddof=0) * ratio,
            z[r][~cut].std(ddof=0),
        )
        for c in [0, 0.25, 0.5, 1.0]:
            net = z - c * cost
            record(
                s,
                f"scaled_{r}_{c}",
                net.top.values[~cut] * ratio,
                net[r].values[~cut],
                ev,
            )
        # Calendar-block sampling of both halves with refitting. Gross only.
        tr = boot(t[cut])
        b = z[r].values[cut]
        a = z.top.values[cut]

        def sd(x):
            return np.nanstd(np.where(tr < 0, np.nan, x[tr]), axis=1)

        rs = np.minimum(1, sd(b) / sd(a))
        v = stat(z[r].values[~cut], ev) - stat(z.top.values[~cut], ev) * rs[:, None]
        print("refit", np.percentile(v, [2.5, 97.5], axis=0).round(4).tolist())
    d = br.query('sample==@s and stop=="cert95"').set_index("t").loc[t]
    record(s, "cert95_minus_full", d.greedy.values, d.gross.values, idx)
    record(s, "funding_only", g.top_fund.values, g.two_fund.values, idx)
    print(
        "tail flags",
        s,
        [
            (w, int((g.nsmallest(ceil(len(g) / 20), w).active_gap > 0.01).sum()))
            for w in ["top", "two", "one"]
        ],
    )
    print(
        "top tail by component",
        g.nsmallest(ceil(len(g) / 20), "top")[["top_fund", "top_basis"]]
        .mean()
        .tolist(),
    )
df = pd.DataFrame(
    rows,
    columns="sample test n meanA tailA meanB tailB mean loM hiM tail loT hiT".split(),
)
df.to_csv("sensitivity.csv", index=False)
v = np.array(dist)
d = np.array(effect)
se = v.std(axis=1)
c = np.percentile(np.max(abs((v - d[:, None]) / se[:, None]), axis=0), 95)
print("Max-t diagnostic", c)
print(np.c_[d, d - c * se, d + c * se].round(4))
print(
    df[
        df.test.isin(
            [
                "calendar7",
                "calendar14",
                "calendar28",
                "omit_deribit",
                "cert95_minus_full",
                "first",
                "last",
                "gap_1pc",
                "scaled_cap2_0",
                "scaled_cap2_1.0",
                "funding_only",
            ]
        )
    ]
    .round(3)
    .to_string(index=False)
)
