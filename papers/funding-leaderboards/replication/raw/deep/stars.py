"""Daily counts and exact random-edge probabilities on the ten-venue panel."""

from diagnostics import old, np, pd, geometry
from math import comb

rows = []
for a, ids in old.meta.groupby("asset").indices.items():
    if len(ids) < 6:
        continue
    r = old.r[ids].T
    for t in np.where(np.isfinite(r[:-1]).sum(axis=1) >= 6)[0]:
        x = r[t, np.isfinite(r[t])]
        info = geometry(x)
        if info is None:
            continue
        d = (np.round(np.abs(x[:, None] - x[None, :]), 9) > 0).sum(axis=1)
        pr = sum(comb(v, 3) for v in d) / comb(d.sum() // 2, 3)
        rows.append((t, int(info["star"]), pr))
f = pd.DataFrame(rows, columns=["t", "star", "random"])
out = f.groupby("t").agg(
    n=("star", "size"), star=("star", "mean"), random=("random", "mean")
)
print(out.n.sum(), out.star.mean(), out.random.mean())
out.to_csv("stars.csv")
