from replay import *
from qin import read, pairs
import heapq

m = pd.read_csv(panel / "markets.csv", keep_default_na=False)
unknown = m.category.values == "unknown"
rows = []
for label, day, x, idx in read():
    if label != "all":
        continue
    e = heapq.nsmallest(10, pairs(x, idx))
    hit = np.array([unknown[i] or unknown[-j] for _, _, _, i, j, a in e])
    r = np.array([-v for v, *_ in e])
    rows.append((day, hit.sum(), hit.mean(), r[hit].sum() / r.sum()))
h = pd.DataFrame(rows, columns=["date", "rows_unknown", "fraction", "score_fraction"])
h.to_csv("composition.csv", index=False)
print(
    m.category.value_counts().to_dict(),
    (h.rows_unknown > 0).sum(),
    h.fraction.mean(),
    h.score_fraction.mean(),
)
for s in ["early", "late"]:
    d, a, v, r, p = load(s == "early")
    g = pd.read_csv("replay.csv").query('sample==@s and variant=="main"')
    print(
        s,
        "price outliers by venue",
        dict(
            zip(
                v, (abs(p / np.median(p, axis=2, keepdims=True) - 1) > 0.01).sum((0, 1))
            )
        ),
    )
    for b, key in [(10, "top"), (2, "two"), (1, "one")]:
        flags = []
        for row in g.itertuples():
            t = row.t
            w = weights(r[t - 2], b)
            pr = p[t : t + 2]
            gap = np.abs(pr / np.median(pr, axis=2, keepdims=True) - 1)
            flags.append(
                [
                    getattr(row, key),
                    np.max(gap[:, w != 0]),
                    np.max(gap[:, :, 5] * (w[:, 5] != 0)),
                    np.max(gap[:, :, 3] * (w[:, 3] != 0)),
                ]
            )
        z = np.array(sorted(flags))
        k = int(np.ceil(len(g) * 0.05))
        print(key, (z[:, 1:] > 0.01).sum(0), (z[:k, 1:] > 0.01).sum(0))
