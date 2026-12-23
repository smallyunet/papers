"""Apply prefix stops on actual price panels. Deterministic ties as in economic replay."""

from replay import load, np, pd, itertools


def stops(x):
    n = x.shape[1]
    ranked = [np.argsort(-a, kind="stable") for a in x]
    edges = sorted(
        (-round(float(row[i] - row[j]), 9), -row[i], a, i, -j)
        for a, row in enumerate(x)
        for i, j in itertools.permutations(range(n), 2)
        if row[i] > row[j]
    )
    seen = set()
    found = {}
    prev = None
    for k, (neg, _, a, i, j) in enumerate(edges, 1):
        seen.add((a, i, -j))
        if k < 10:
            continue
        inc = []
        for c, o in enumerate(ranked):
            for h in range(1, n // 2 + 1):
                if not all((c, r, s) in seen for r, s in zip(o[:h], o[-h:])):
                    break
                inc.append((x[c, o[h - 1]] - x[c, o[-h]], c, h))
        if len(inc) < 10:
            continue
        take = sorted(inc, key=lambda a: (-round(a[0], 9), a[1], a[2]))[:10]
        V = sum(z[0] for z in take)
        U = sum(max(-neg, z[0]) for z in take)
        for name, ratio in [("first", 0), ("cert95", 0.95), ("exact", 1)]:
            if name in found or V + 1e-8 < ratio * U:
                continue
            w = np.zeros_like(x)
            for _, c, h in take:
                o = ranked[c]
                w[c, o[h - 1]] += 0.1
                w[c, o[-h]] -= 0.1
            found[name] = (k, w, V / 10, V / U)
        if len(found) == 3:
            return found
    raise AssertionError("not feasible")


def main():
    raw = pd.read_csv("replay.csv").query('variant=="main" and complete')
    out = []
    for s, g in raw.groupby("sample"):
        d, coins, venues, r, p = load(s == "early")
        for row in g.itertuples():
            t = row.t
            u = p[t]
            z = p[t + 1]
            for name, (k, w, v, alpha) in stops(r[t - 2]).items():
                if name == "exact":
                    assert np.isclose(v, row.one_signal)
                q = w / np.median(u, axis=1, keepdims=True)
                fund = (w * r[t]).sum()
                basis = (q * (u - z)).sum() * 1e4
                out.append(
                    dict(
                        sample=s,
                        t=t,
                        date=row.date,
                        stop=name,
                        k=k,
                        v=v,
                        share=v / row.one_signal,
                        certificate=alpha,
                        fund=fund,
                        basis=basis,
                        gross=fund + basis,
                        greedy=row.one,
                        top=row.top,
                    )
                )
    d = pd.DataFrame(out)
    d.to_csv("bridge.csv", index=False)
    for (s, key), g in d.groupby(["sample", "stop"]):

        def T(x):
            return x.nsmallest(int(np.ceil(len(x) * 0.05))).mean()

        print(
            s,
            key,
            len(g),
            round(g.k.median(), 1),
            round(g.share.mean(), 6),
            sum(g.certificate >= 0.95 - 1e-9),
            np.round(
                [
                    g.gross.mean(),
                    T(g.gross),
                    g.greedy.mean(),
                    T(g.greedy),
                    abs(g.gross - g.greedy).mean(),
                    (abs(g.gross - g.greedy) > 1e-6).mean(),
                ],
                4,
            ),
        )


if __name__ == "__main__":
    main()
