from external import np, pd, prepare, coins, detail
from geometry import cost
import sys

sys.path.insert(0, "..")
import pilot as old

rng = np.random.default_rng(628)


def cases(X):
    z = np.sort(X, axis=1)
    a = z[:, 1] - z[:, 0]
    b = z[:, 2] - z[:, 0]
    c = z[:, -1] - z[:, -2]
    d = z[:, -1] - z[:, -3]
    return (a > d) | (c > b)


def null():
    rows = []
    for n in range(6, 11):
        for label, dist in [
            ("uniform", rng.random),
            ("normal", rng.standard_normal),
            ("laplace", lambda s: rng.laplace(size=s)),
            ("t3", lambda s: rng.standard_t(3, s)),
            ("cauchy", rng.standard_cauchy),
        ]:
            rows.append(
                [label, n, np.mean([cases(dist((20000, n))).mean() for _ in range(10)])]
            )
    pd.DataFrame(rows, columns=["law", "n", "star"]).to_csv("null.csv", index=False)


def geometry(x):
    # ascending, lower leg a (0-based), higher leg b
    n = len(x)
    a, b = np.triu_indices(n, 1)
    x = np.sort(x)
    scores = np.round(x[b] - x[a], 9)
    o = np.lexsort((a, -b, -scores))
    o = o[scores[o] > 0]
    a = a[o]
    b = b[o]
    s = scores[o]
    if len(s) < 3 or min(x[-3:] - x[:3]) <= 0:
        return None
    rows = np.zeros(n, dtype=int)
    cols = rows.copy()
    depth = 0
    result = {}
    for h, (l, u) in enumerate(zip(a, b), 1):
        rows[n - 1 - u] += 1
        cols[l] += 1
        rank = min(rows + np.arange(n))
        q = min(rank, n // 2)
        if q == 3 and not depth:
            depth = h
        if h in (3, 6, 10):
            G = sum((rows[::-1] + cols) ** 2)
            N = sum((rows[::-1] - cols) ** 2)
            C = rows[::-1] @ cols
            assert G - N == 4 * C and G + N >= 2 * cost(h, rank)
            result.update(
                {
                    f"m{h}": q,
                    f"r{h}": rank,
                    f"cancel{h}": int(C > 0),
                    f"net{h}": N / (2 * h),
                    f"gross{h}": 2 * h * h / G,
                    f"tight{h}": int(G + N == 2 * cost(h, rank)),
                }
            )
        if depth and h >= 10:
            break
    assert depth >= 6
    assert depth <= 2 * n - 2
    result.update(
        star=result["m3"] == 1,
        depth=depth,
        by6=depth <= 6,
        by8=depth <= 8,
        by10=depth <= 10,
        tie=s[2] == s[3],
        n=n,
    )
    if s[2] != s[3]:
        assert (
            result["star"] == cases(x[None, :])[0]
            or min(
                abs((x[1] - x[0]) - (x[-1] - x[-3])),
                abs((x[-1] - x[-2]) - (x[2] - x[0])),
            )
            < 1e-8
        )
    return result


def original():
    values = []
    for coin, group in old.meta.groupby("asset").indices.items():
        if len(group) < 6:
            continue
        r = old.r[group].T
        for t in np.where(np.isfinite(r[:-1]).sum(axis=1) >= 6)[0]:
            x = r[t]
            v = geometry(x[np.isfinite(x)])
            if v:
                values.append(dict(t=t, name=coin, **v))
    d = pd.DataFrame(values)
    print("main", len(d))
    groups = [("all", d), ("strict", d[~d.tie]), ("major", d[d.name.isin(coins)])] + [
        (str(i), d[d.n == i]) for i in range(6, 11)
    ]
    result = []
    for label, q in groups:
        daily = q.groupby("t").mean(numeric_only=True)
        result.append(
            dict(
                part=label,
                count=len(q),
                dates=len(daily),
                med_depth=q.depth.median(),
                **daily.mean().to_dict(),
            )
        )
    pd.DataFrame(result).to_csv("original.csv", index=False)


def economic():
    p = prepare()[:, :, :6]
    out = []
    for mode in ["all", "strict"]:
        # fixed capital per coin. Missing realized components are never imputed
        for c, r in enumerate(p):
            prev = np.zeros((4, 6))
            for t, x in enumerate(r[:-1]):
                if not np.isfinite(x).all():
                    prev = np.zeros((4, 6))
                    continue
                z = detail(x, r[t + 1])
                w = np.zeros((4, 6))
                if z:
                    a, w[1], w[2] = z
                    w[0] = w[1] / a["share"]
                    w[3] = w[2] * a["share"]
                    if mode == "strict" and a["tie"]:
                        w[:] = 0
                if not np.isfinite(r[t + 1]).all():
                    continue
                for i, tag in enumerate(["top", "scaled", "alt", "low_alt"]):
                    out.append(
                        [
                            mode,
                            t,
                            c,
                            tag,
                            np.sum(abs(w[i] - prev[i])),
                            w[i] @ r[t + 1],
                            sum(abs(w[i])) / 2,
                        ]
                    )
                prev = w
    f = pd.DataFrame(out, columns="mode t c rule turnover earn budget".split())
    f = f[f["mode"].isin(["all", "strict"])]
    tab = []
    for (m, rule), g in f.groupby(["mode", "rule"]):
        d = g.groupby("t").mean(numeric_only=True)
        d = d[g.groupby("t").size() == 8]
        tab.append(
            dict(
                mode=m,
                rule=rule,
                days=len(d),
                budget=d.budget.mean(),
                bp=d.earn.mean(),
                sd=d.earn.std(ddof=0),
                turn=d.turnover.mean(),
                break_even=d.earn.mean() / d.turnover.mean(),
                cost1=(d.earn - d.turnover).mean(),
                cost5=(d.earn - 5 * d.turnover).mean(),
            )
        )
    pd.DataFrame(tab).to_csv("funding_only.csv", index=False)


if __name__ == "__main__":
    null()
    original()
    economic()
