# Exact constrained frontier. Verify against direct unrestricted graph matching for each pooled day at minimum feasible depth.
import sys

sys.path.insert(0, "..")
import pilot as b
import pandas as pd, numpy as np, networkx as nx
from collections import defaultdict

f = pd.read_csv("pooled.csv")
rows = []
for row in f.dropna(subset=["depth"]).itertuples():
    t = int((np.datetime64(row.day) - b.dates[0]).astype(int))
    i, j = b.i, b.j
    x = b.r[:, t]
    d = x[i] - x[j]
    ok = np.isfinite(d) & (d != 0)
    if row.crypto:
        ok &= b.crypto[i] & b.crypto[j]
    i = i[ok]
    j = j[ok]
    a = np.where(x[i] > x[j], i, j)
    u = np.where(x[i] > x[j], j, i)
    order = np.lexsort((-u, a, x[u], -x[a], -abs(x[a] - x[u])))
    pairs = list(zip(a[order], u[order]))
    depth = int(row.depth)
    pref = {}
    prefix = defaultdict(list)
    for k, (i, j) in enumerate(pairs[: int(row.greedydepth)], 1):
        coin = b.assets[i]
        prefix[coin].append((i, j))
        nodes = sorted(
            set(z for p in prefix[coin] for z in p), key=lambda z: (-x[z], z)
        )
        active = set(prefix[coin])
        size = 0
        for h in range(1, len(nodes) // 2 + 1):
            if not all((i, j) in active for i, j in zip(nodes[:h], nodes[-h:])):
                break
            size = h
        pref[coin] = [x[nodes[l]] - x[nodes[-1 - l]] for l in range(size)]
        marginal = sorted((v for z in pref.values() for v in z), reverse=True)
        if k < depth:
            assert len(marginal) < 10
            continue
        signal = sum(marginal[:10]) / 10
        if k == depth:
            G = nx.Graph()
            for i0, j0 in pairs[:k]:
                G.add_edge(i0, j0, weight=int(round(1e8 * (x[i0] - x[j0]))))
            M = nx.max_weight_matching(G, maxcardinality=True)
            assert (
                len(M) == 10
                and abs(sum(abs(x[i] - x[j]) for i, j in M) / 10 - signal) < 1e-6
            )
        rows.append(
            [row.day, row.crypto, k, depth, signal, row.optimal, signal / row.optimal]
        )
        if abs(signal - row.optimal) < 1e-8:
            break
    else:
        raise ValueError("global optimum not attained")
f = pd.DataFrame(rows, columns="day crypto k depth attainable optimal fraction".split())
f.to_csv("prefix.csv", index=False)
for flag, g in f.groupby("crypto"):
    p = g.groupby("day").first()
    q = g.groupby("day").last()
    print(
        flag,
        len(p),
        p.fraction.mean(),
        p.fraction.median(),
        p.fraction.min(),
        np.isclose(p.fraction, 1).mean(),
        q.k.median(),
        (q.k <= 40).mean(),
        (q.k <= 50).mean(),
    )
    print(
        "budgets",
        [(k, (p.depth <= k).mean(), (q.k <= k).mean()) for k in (20, 30, 40, 50)],
    )
