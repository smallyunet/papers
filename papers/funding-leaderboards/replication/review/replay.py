"""Independent replay. Run here on the original archived files. No networking."""

from pathlib import Path
import numpy as np, pandas as pd, json, os, itertools, functools

root = Path(os.environ.get("ARCHIVE", Path(__file__).resolve().parents[1] / "raw"))
panel = Path(
    os.environ.get(
        "PANEL", Path(__file__).resolve().parents[1] / "raw/archive"
    )
)


def load(early):
    a = "BTC ETH SOL DOGE XRP LTC ADA LINK".split()[: 8 if early else 5]
    v = (
        "binance bybit kucoin aster " + ("hl deribit" if early else "mexc bingx")
    ).split()
    z = np.load(panel / "panel.npz")
    d = (
        pd.date_range("2025-01-01", "2025-10-31")
        if early
        else pd.to_datetime(z["days"].astype("datetime64[D]"))
    )
    fields = pd.read_csv(panel / "markets.csv", keep_default_na=False)
    p = np.full((len(d) + 1, len(a), 6), np.nan)
    r = p[:-1].copy()
    start = d[0].value // 1000000
    for j, name in enumerate(a):
        for k, ex in enumerate(v):
            if early:
                t, f = np.array(
                    json.loads((root / "deep/cache" / f"{ex}_{name}.json").read_text())
                ).T
                h = (t - start) / 3600000
                nr = np.rint(h)
                grid = 1 if k >= 4 else 8
                for i in range(len(d)):
                    pick = (nr > 24 * i) & (nr <= 24 * i + 24)
                    if (
                        pick.sum() != 24 // grid
                        or np.max(abs(h[pick] - nr[pick])) > 1 / 60
                        or not np.all(np.diff(nr[pick]) == grid)
                    ):
                        continue
                    r[i, j, k] = f[pick].sum() * 10000
            else:
                m = (fields.asset == name) & (fields.venue == ex)
                assert m.sum() == 1
                r[:, j, k] = z["r"][m][0]
            vals = json.loads((root / "value/prices" / f"{ex}_{name}.json").read_text())
            p[:, j, k] = [
                vals.get(str(start + 86400000 * i), [np.nan])[0] for i in range(len(p))
            ]
    return d, a, v, r.round(9), p


@functools.lru_cache(None)
def masks(n):
    e = np.array(list(itertools.combinations(range(n), 2)))
    res = []
    for k in range(1, n + 1):
        c = np.array(
            [
                x
                for x in itertools.combinations(range(len(e)), k)
                if np.bincount(e[list(x)].ravel()).max() <= 2
            ]
        )
        res.append(c)
    return e, res


def optimum(x):
    # Best feasible sum for each cardinality and asset, then max-plus convolution.
    edges, sets = masks(x.shape[1])
    g = np.abs(x[:, edges[:, 0]] - x[:, edges[:, 1]])
    g[g == 0] = -np.inf
    best = np.zeros((len(x), x.shape[1] + 1))
    for j, s in enumerate(sets, 1):
        if len(s):
            best[:, j] = g[:, s].sum(-1).max(1)
        else:
            best[:, j] = -np.inf
    dp = np.r_[0.0, np.full(10, -np.inf)]
    for b in best:
        dp = np.maximum.reduce(
            [np.r_[np.full(j, -np.inf), dp[: 11 - j] + v] for j, v in enumerate(b)]
        )
    return dp[-1] / 10


def weights(x, cap):
    c, n = x.shape
    pairs = []
    for a in range(c):
        for i, j in itertools.permutations(range(n), 2):
            if x[a, i] > x[a, j]:
                pairs.append((-round(float(x[a, i] - x[a, j]), 9), -x[a, i], a, i, -j))
    pairs.sort()
    deg = np.zeros_like(x)
    y = np.zeros_like(x)
    cnt = 0
    for _, _, a, i, m in pairs:
        if max(deg[a, i], deg[a, -m]) >= cap:
            continue
        deg[a, i] += 1
        deg[a, -m] += 1
        y[a, i] += 1
        y[a, -m] -= 1
        cnt += 1
        if cnt == 10:
            return y / 10
    if cap == 1:
        inc = []
        for a, row in enumerate(x):
            order = np.argsort(-row, kind="stable")
            for j in range(1, n // 2 + 1):
                if (row[order[:j]] <= row[order[-j:]]).any():
                    break
                inc.append(
                    (row[order[-j]] - row[order[j - 1]], a, j, order[j - 1], order[-j])
                )
        if len(inc) >= 10:
            y *= 0
            for _, a, j, i, k in sorted(inc)[:10]:
                y[a, i] += 1
                y[a, k] -= 1
            return y / 10
    return None


def run(sample):
    d, a, v, r, p = load(sample == "early")
    rows = []
    variants = ["main", "core4"] + ["omit_" + ex for ex in v]
    for variant in variants:
        keep = np.array(
            [
                k < 4 if variant == "core4" else variant != "omit_" + ex
                for k, ex in enumerate(v)
            ]
        )
        for t in range(2, len(d)):
            x = r[t - 2][:, keep]
            if not np.isfinite(x).all():
                continue
            W = [weights(x, b) for b in (10, 2, 1)]
            if any(w is None for w in W):
                continue
            y = r[t][:, keep]
            u = p[t][:, keep]
            z = p[t + 1][:, keep]
            use = sum(abs(w) for w in W) > 0
            if not (
                np.isfinite(u).all()
                and np.isfinite(z).all()
                and np.isfinite(y[use]).all()
            ):
                continue
            mid = np.median(u, 1, keepdims=True)
            gap = abs(np.array([u, z]) / np.median([u, z], axis=2, keepdims=True) - 1)
            arow = dict(
                sample=sample,
                variant=variant,
                date=d[t].date(),
                t=t,
                complete=np.isfinite(y).all(),
                gap=gap.max(),
                active_gap=gap[:, use].max(),
            )
            for w, key in zip(W, ["top", "two", "one"]):
                fund = np.nansum(y * w)
                basis = 1e4 * np.sum((u - z) * w / mid)
                arow[key] = fund + basis
                arow[key + "_fund"] = fund
                arow[key + "_signal"] = (x * w).sum()
                arow[key + "_basis"] = basis
            if variant == "main":
                arow["opt2"] = optimum(x)
                assert arow["opt2"] + 1.0e-7 >= arow["two_signal"]
            rows.append(arow)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    raw = pd.concat([run(s) for s in ["early", "late"]])
    ref = pd.read_csv("../tables/daily.csv.gz").query(
        'variant=="main" and mode=="pool"'
    )
    raw.to_csv("replay.csv", index=False)
    for s, g in raw.query('variant=="main"').groupby("sample"):
        a = g[g.complete]
        gap = a.opt2 - a.two_signal
        print(
            s,
            len(g),
            len(a),
            (gap > 1e-7).sum(),
            gap.max(),
            gap.mean(),
            (a.gap > 0.01).sum(),
            (a.active_gap > 0.01).sum(),
        )
        for rule, k in zip(["top", "cap2", "disjoint"], ["top", "two", "one"]):
            z = ref[(ref["sample"] == s) & (ref.rule == rule)].set_index("t")
            assert np.array_equal(a.t, z.index)
            for key, j in [
                ("gross", ""),
                ("fund", "_fund"),
                ("basis", "_basis"),
                ("signal", "_signal"),
            ]:
                assert np.allclose(z[key], a[k + j], atol=1e-7, rtol=1e-10)
    print("Aggregate replay matched.")
