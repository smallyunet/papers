from external import (
    np,
    pd,
    prepare,
    edges,
    rank,
    perfect,
    coins,
    venues,
    detail,
    D,
    combinations,
)
from diagnostics import cases

rng = np.random.default_rng(554)
p = prepare()


def extra():
    base = p[:, :, :6]
    star = []
    for c, x in enumerate(base):
        for t, r in enumerate(x[:-1]):
            if not np.isfinite(r).all():
                continue
            s, sign, o = rank(r)
            if not (s[perfect].min(1) > 0).any():
                continue
            yes = s[o[2]]
            force = o[s[o] > yes]
            tie = o[s[o] == yes]

            def isstar(e):
                return int(max(np.bincount(edges[e].ravel())) == 3)

            possible = [
                isstar(np.r_[force, a]) for a in combinations(tie, 3 - len(force))
            ]
            count = s[o[0]] > 0
            z = {}
            for k in [3, 6, 8, 10]:
                # Exact probability to see a 3-matching if cutoff ties broken uniformly.
                hi = set(o[s[o] > s[o[k - 1]]])
                eq = set(o[s[o] == s[o[k - 1]]])
                games = [
                    set(u) for u in perfect if s[u].min() > 0 and set(u) <= hi | eq
                ]
                best = min((len(u - hi) for u in games), default=k + 1)
                z[f"possible{k}"] = int(best <= k - len(hi))
                z[f"fixed{k}"] = int(any(u <= set(o[:k]) for u in games))
                z[f"certain{k}"] = int(
                    bool(games)
                    and all(
                        any(u <= hi | set(v) for u in games)
                        for v in combinations(eq, k - len(hi))
                    )
                )
            star.append(
                dict(
                    t=t,
                    coin=coins[c],
                    fixed=isstar(o[:3]),
                    low=min(possible),
                    high=max(possible),
                    uniform=np.mean(possible),
                    **z,
                )
            )
    f = pd.DataFrame(star)
    daily = f.groupby("t").mean(numeric_only=True)
    daily.mean().to_csv("ties.csv")
    print("tie bounds", daily.mean().round(4).to_dict())
    # Null: preserve market marginals and serial dependence, disrupt contemporaneous alignment.
    records = []
    for c, x in enumerate(base):
        x = x[np.isfinite(x).all(1)]

        def share(a):
            v = np.sort(a, axis=1)
            valid = (v[:, 3:] > v[:, :3]).all(1)
            # exact third versus fourth edge gap
            s = np.sort(abs(v[:, edges[:, 0]] - v[:, edges[:, 1]]), axis=1)
            keep = valid & (s[:, -3] - s[:, -4] > 1e-8)
            return cases(v[keep]).mean()

        for i in range(401):
            y = (
                x
                if i == 0
                else np.column_stack([np.roll(z, rng.integers(len(z))) for z in x.T])
            )
            records.append([coins[c], i, share(y)])
    m = pd.DataFrame(records, columns=["coin", "trial", "star"]).pivot(
        index="trial", columns="coin", values="star"
    )
    m["average"] = m.mean(axis=1)
    m.to_csv("rotation.csv")
    print("phase", m.average[0], m.average[1:].quantile([0.025, 0.5, 0.975]).values)


def cross():
    f = []
    for v in range(7):
        use = [i for i in range(7) if i != v]
        for c, x in enumerate(p):
            r = x[:, use]
            for t in range(D - 1):
                if not np.isfinite(r[t : t + 2]).all():
                    continue
                z = detail(r[t], r[t + 1])
                if z:
                    f.append(dict(t=t, coin=coins[c], drop=venues[v], **z[0]))
    f = pd.DataFrame(f)
    common = f.groupby(["coin", "t"]).size()
    key = set(common[common == 7].index)
    f["common"] = [(c, t) in key for c, t in zip(f.coin, f.t)]
    out = []
    for scope, m in [("own", f), ("common", f[f.common])]:
        for drop, h in m.groupby("drop"):
            a = h.groupby("t").mean(numeric_only=True)
            out.append(
                dict(
                    scope=scope,
                    drop=drop,
                    n=len(h),
                    days=len(a),
                    star=a.star.mean(),
                    gain=(a.alt - a.scaled).mean(),
                    volchange=a.alt.std(ddof=0) - a.scaled.std(ddof=0),
                )
            )
    tab = pd.DataFrame(out)
    tab.to_csv("leavevenue.csv", index=False)
    print(tab.round(4).to_string(index=False))


def verify():
    # independently compute the minimum radius for each allowed deletion count by testing thresholds
    for trial in range(300):
        x = rng.random(6) * 15
        s, _, o = rank(x)
        z = detail(x, x)[0]
        for h in range(4):
            r = z["eps" + str(h)]
            for eps in [r + 1e-7, r - 1e-7]:
                if eps < 0:
                    continue
                ok = False
                for M in perfect:
                    w = s.copy() - eps
                    w[M] += 2 * eps
                    if (w > w[M].min()).sum() <= h + 2 and len(
                        set(M) & set(w.argsort()[-h - 3 :])
                    ) == 3:
                        ok = True
                        break
                assert ok == (eps > r)
    print("validated 1200 radius boundary pairs")


if __name__ == "__main__":
    extra()
    cross()
    verify()
