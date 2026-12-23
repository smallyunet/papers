import sys

sys.path.insert(0, "..")
import pilot as b
import pandas as pd, numpy as np
import networkx as nx
from collections import defaultdict


def run(crypto):
    rows = []
    for t, day in enumerate(b.dates[:-1]):
        x = b.r[:, t]
        y = b.r[:, t + 1]
        i, j = b.i, b.j
        d = x[i] - x[j]
        ok = np.isfinite(d) & (d != 0)
        if crypto:
            ok &= b.crypto[i] & b.crypto[j]
        i = i[ok]
        j = j[ok]
        a = np.where(x[i] > x[j], i, j)
        u = np.where(x[i] > x[j], j, i)
        order = np.lexsort((-u, a, x[u], -x[a], -abs(x[a] - x[u])))
        pairs = list(zip(a[order], u[order]))
        if len(pairs) < 10:
            continue
        greedy = []
        used = set()
        nodes = defaultdict(set)
        matches = {}
        q = 0
        # incrementally recompute matching on each small asset subgraph
        before = 0
        depth = None
        greedydepth = None
        g = defaultdict(list)
        for k, (i, j) in enumerate(pairs, 1):
            coin = b.assets[i]
            g[coin].append((i, j))
            new = len(nx.max_weight_matching(nx.Graph(g[coin]), maxcardinality=True))
            q += new - matches.get(coin, 0)
            matches[coin] = new
            if k == 10:
                before = q
            if q == 10 and depth is None:
                depth = k
            if i not in used and j not in used and len(greedy) < 10:
                greedy.append((i, j))
                used.update([i, j])
                if len(greedy) == 10:
                    greedydepth = k
            if depth and greedydepth:
                break
        for i, j in pairs:
            nodes[b.assets[i]].update((i, j))
        # Concave value by number of selected pairs. Enforce strict positive-gap matching feasibility.
        marginal = []
        lists = {}
        for coin, idx in nodes.items():
            z = sorted(idx, key=lambda i: (-x[i], i))
            lists[coin] = z
            for k in range(1, len(z) // 2 + 1):
                if not all(x[i] > x[j] for i, j in zip(z[:k], z[-k:])):
                    break
                marginal.append((x[z[k - 1]] - x[z[-k]], coin, k))
        marginal.sort(key=lambda h: (-h[0], h[1], h[2]))
        cnt = defaultdict(int)
        for _, c, m in marginal[:10]:
            cnt[c] += 1
        best = [
            (i, j) for c, k in cnt.items() for i, j in zip(lists[c][:k], lists[c][-k:])
        ]
        assert bool(depth) == (len(best) == 10)
        top = pairs[:10]

        def val(edges, r):
            return (
                np.mean([r[i] - r[j] for i, j in edges]) if len(edges) == 10 else np.nan
            )

        if depth:
            assert (
                len(set(i for e in best for i in e)) == 20
                and abs(val(best, x) - sum(z[0] for z in marginal[:10]) / 10) < 1e-6
            )
            if greedydepth:
                assert val(best, x) + 1e-7 >= val(greedy, x)
        rows.append(
            dict(
                day=day,
                crypto=crypto,
                edges=len(pairs),
                coins=len(nodes),
                q=before,
                depth=depth,
                greedydepth=greedydepth,
                top=val(top, x),
                ret_top=val(top, y),
                greedy=val(greedy, x),
                ret_greedy=val(greedy, y),
                optimal=val(best, x),
                ret_opt=val(best, y),
            )
        )
    return pd.DataFrame(rows)


def verify():
    from itertools import combinations

    for n in range(2, 9):
        import itertools

        for x in itertools.combinations_with_replacement(range(4), n):
            g = nx.Graph()
            g.add_weighted_edges_from(
                (i, j, x[j] - x[i]) for i, j in combinations(range(n), 2) if x[i] < x[j]
            )
            M = nx.max_weight_matching(g, maxcardinality=True)
            q = len(M)
            assert q == max(
                [0]
                + [
                    k
                    for k in range(1, n // 2 + 1)
                    if all(x[i] < x[i + n - k] for i in range(k))
                ]
            )
            assert sum(abs(x[i] - x[j]) for i, j in M) == sum(x[n - q :]) - sum(x[:q])


verify()
tab = pd.concat([run(False), run(True)])
tab.to_csv("pooled.csv", index=False)
for flag, z in tab.groupby("crypto"):
    a = z.dropna(subset=["depth"])
    c = a.dropna(subset=["greedydepth"])
    e = c.dropna()
    print(
        flag,
        len(z),
        len(a),
        len(c),
        len(e),
        z.q.mean(),
        a.depth.quantile([0.1, 0.5, 0.9, 1]).tolist(),
        (a.depth <= 20).mean(),
        (a.depth <= 50).mean(),
    )
    print(
        "greedy depth",
        c.greedydepth.median(),
        "ties",
        np.isclose(c.optimal, c.greedy).mean(),
        "retained",
        (a.optimal / a.top).median(),
        "extra",
        (c.optimal - c.greedy).mean(),
    )
    print("outcomes", e[["ret_top", "ret_greedy", "ret_opt"]].mean())
