from pathlib import Path
import os, hashlib, itertools, math
from collections import Counter
import pandas as pd, numpy as np

root = Path(
    os.getenv("PANEL", Path(__file__).resolve().parents[1] / "raw/archive")
)
npz = np.load(root / "panel.npz")
r = npz["r"]
dates = npz["days"].astype("datetime64[D]")
meta = pd.read_csv(root / "markets.csv", keep_default_na=False)
assert len(meta) == len(r) and not meta.duplicated(["asset", "venue"]).any()
for f in ("panel.npz", "markets.csv"):
    print(f, hashlib.sha256((root / f).read_bytes()).hexdigest())
assets = meta.asset.values
venues = meta.venue.values
crypto = meta.category.values == "crypto"
i, j = np.array(
    [
        p
        for g in meta.groupby("asset").indices.values()
        for p in itertools.combinations(g, 2)
    ]
).T


def B(k):
    m = (math.isqrt(1 + 8 * k) - 1) // 2
    return m * (m + 1) * (2 * m + 1) // 3 + 2 * (m + 1) * (k - m * (m + 1) // 2)


def metrics(p, t, lag, ranked):
    k = len(p)
    a, b = map(Counter, zip(*p))
    c = Counter(assets[x] for x, y in p)
    gross = a + b
    q = sum(z * z for z in gross.values())
    signed = sum((a[x] - b[x]) ** 2 for x in gross)
    bound = sum(B(z) for z in c.values())
    if ranked:
        assert q >= bound
    else:
        bound = 2 * k
    v = Counter(venues[x] for xy in p for x in xy)
    result = dict(
        k=k,
        unique=len(gross),
        coins=len(c),
        maxleg=max(gross.values()) / k,
        maxcoin=max(c.values()) / k,
        maxvenue=max(v.values()) / (2 * k),
        gross=2 * k * k / q,
        netvar=signed / (2 * k),
        limit=2 * k * k / bound,
        cancel=int(q != signed),
        signal=sum(r[x, t] - r[y, t] for x, y in p) / k,
        future=sum(r[x, t + lag] - r[y, t + lag] for x, y in p) / k,
    )
    return result


def select(p, k, mode):
    seen = set()
    z = []
    for x, y in p:
        keys = {x, y} if mode == "leg" else {assets[x]}
        if keys & seen:
            continue
        seen.update(keys)
        z.append((x, y))
        if len(z) == k:
            break
    return z


def run(sample, lag=1):
    out = []
    for t, date in enumerate(dates[:-lag]):
        d = r[i, t] - r[j, t]
        ok = np.isfinite(d) & (d != 0)
        if sample == "crypto":
            ok &= crypto[i] & crypto[j]
        if sample == "week":
            if t < 6:
                continue
            ok &= (
                np.isfinite(r[:, t - 6 : t + 1]).all(1)[i]
                & np.isfinite(r[:, t - 6 : t + 1]).all(1)[j]
            )
        idx = np.where(ok)[0]
        # ties: descending rate on short, ascending on long, then fixed market order
        x = np.where(d[idx] > 0, i[idx], j[idx])
        y = np.where(d[idx] > 0, j[idx], i[idx])
        order = np.lexsort((-y, x, r[y, t], -r[x, t], -abs(d[idx])))
        pairs = list(zip(x[order], y[order]))

        def record(scope, name, p):
            out.append(
                dict(
                    day=date,
                    scope=scope,
                    rule=name,
                    **metrics(p, t, lag, name not in ("leg", "asset")),
                )
            )

        if len(pairs) >= 10:
            record("all", "top", pairs[:10])
            for mode in ("leg", "asset"):
                z = select(pairs, 10, mode)
                if len(z) == 10:
                    record("all", mode, z)
            if sample == "base":
                for k in (5, 20, 50, 100):
                    if len(pairs) >= k:
                        record("all", "top" + str(k), pairs[:k])
        groups = {}
        for x0, y0 in pairs:
            groups.setdefault(assets[x0], []).append((x0, y0))
        for coin, p in groups.items():
            n = len(set(itertools.chain.from_iterable(p)))
            if n < 6:
                continue
            # greedy can leave tied endpoints; exact disjoint pairing of high and low halves
            nodes = sorted(
                set(itertools.chain.from_iterable(p)), key=lambda x: (-r[x, t], x)
            )
            z = list(zip(nodes[:3], nodes[-3:]))
            if any(r[x, t] <= r[y, t] for x, y in z):
                continue
            record(coin, "top", p[:3])
            record(coin, "leg", z)
            if sample == "base" and len(p) >= 10:
                record(coin, "ten", p[:10])
    return pd.DataFrame(out)


if __name__ == "__main__":
    for sample, lag in [("base", 1), ("crypto", 1), ("delay", 2), ("week", 1)]:
        f = run(sample, lag)
        f.to_csv(sample + ".csv.gz", index=False, float_format="%.12g")
        print(sample, len(f), flush=True)
