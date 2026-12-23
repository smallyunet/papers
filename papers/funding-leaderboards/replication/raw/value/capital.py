import pandas as pd, numpy as np
from math import ceil

f = pd.read_csv("daily.csv.gz")
rows = []
rng = np.random.default_rng(874)


def stats(y):
    n = y.shape[-1]
    k = ceil(n / 20)
    return [
        np.mean(y, -1),
        np.std(y, -1),
        np.partition(y, k - 1, axis=-1)[..., :k].mean(-1),
    ]


for (name, var), g in f[f["mode"] == "pool"].groupby(["sample", "variant"]):
    t = g[g.rule == "top"].set_index("t")
    d = g[g.rule == "disjoint"].set_index("t")
    cutoff = (t.index.max() + t.index.min() + 1) / 2
    train = t.index < cutoff
    a = t.gross.values
    b = d.gross.values
    for cost in [0, 0.25, 1]:
        top = a - cost * t.turn.values
        dis = b - cost * d.turn.values
        ratio = min(1, b[train].std() / a[train].std())
        for part, k, z in [
            ("all", np.ones(len(a), bool), 1.0),
            ("second", ~train, ratio),
        ]:
            x = top[k] * z
            y = dis[k]
            n = len(y)
            ix = (rng.integers(n, size=(1600, ceil(n / 14), 1)) + np.arange(14)) % n
            ix = ix.reshape(1600, -1)[:, :n]
            for key, u, v, ub, vb in zip(
                ["avg", "sd", "tail"], stats(x), stats(y), stats(x[ix]), stats(y[ix])
            ):
                lo, hi = np.percentile(vb - ub, [2.5, 97.5])
                rows.append([name, var, cost, part, z, n, key, u, v, v - u, lo, hi])
r = pd.DataFrame(
    rows,
    columns="sample variant fee part multiplier days metric baseline disjoint diff lo hi".split(),
)
r.to_csv("capital.csv", index=False)
print(
    r.query('fee==0 and part=="second" and variant in ["pool4","main","ladder7"]')
    .round(3)
    .to_string(index=False)
)
