"""Visible graph audit only. Generate ranked input separately. No diagonal tests or marginal solver."""

import numpy as np, pandas as pd
import json, os, heapq
from pathlib import Path
from functools import lru_cache
from itertools import combinations
from replay import panel, root


def read():
    z = np.load(panel / "panel.npz")
    m = pd.read_csv(panel / "markets.csv", keep_default_na=False)
    group = list(m.groupby("asset").indices.values())
    for t, day in enumerate(z["days"].astype("datetime64[D]")[:-1]):
        x = z["r"][:, t]
        for label, mask in [
            ("all", np.isfinite(x)),
            ("crypto", np.isfinite(x) & (m.category.values == "crypto")),
        ]:
            yield (
                label,
                str(day),
                x,
                [idx[mask[idx]] for idx in group if mask[idx].sum() > 1],
            )
    api = np.full((304, 8, 6), np.nan)
    for c, coin in enumerate("BTC ETH SOL DOGE LTC XRP ADA LINK".split()):
        for v, name in enumerate("binance bybit htx kucoin aster hl".split()):
            t, f = np.array(
                json.loads((root / "deep/cache" / f"{name}_{coin}.json").read_text())
            ).T
            h = (t - 1735689600000) / 3600000
            nr = np.rint(h)
            grid = 1 if v == 5 else 8
            for i in range(304):
                pick = (nr > 24 * i) & (nr <= 24 * i + 24)
                if (
                    pick.sum() != 24 // grid
                    or np.max(abs(h[pick] - nr[pick])) > 1 / 60
                    or not np.all(np.diff(nr[pick]) == grid)
                ):
                    continue
                api[i, c, v] = round(f[pick].sum() * 1e4, 9)
    for t, x in enumerate(api[:-1]):
        if np.isfinite(x).all():
            yield (
                "api",
                str(np.datetime64("2025-01-01") + t),
                -np.sort(-x, axis=1).flatten(),
                np.arange(48).reshape(8, 6),
            )


def pairs(x, groups):
    for a, ids in enumerate(groups):
        for i, j in combinations(ids, 2):
            if x[i] == x[j]:
                continue
            if x[i] < x[j]:
                i, j = j, i
            yield (x[j] - x[i], -x[i], x[j], i, -j, a)


def match(E):
    # Enumerate alternatives at a visible vertex, including leaving it unmatched.
    links = {}
    for u, v, w in E:
        links.setdefault(u, []).append((v, w))
        links.setdefault(v, []).append((u, w))

    @lru_cache(None)
    def rec(S):
        if not S:
            return [0]
        u = min(S)
        left = S - {u}
        cur = rec(left).copy()
        for v, w in links[u]:
            if v not in left:
                continue
            for j, p in enumerate(rec(left - {v}), 1):
                if j == len(cur):
                    cur.append(w + p)
                else:
                    cur[j] = max(cur[j], w + p)
        return cur

    return rec(frozenset(links))


def solve(edges, end=100):
    E = {}
    D = {}
    for k, (neg, _, _, u, v, a) in enumerate(edges, 1):
        E.setdefault(a, []).append((u, -v, -neg))
        D[a] = match(E[a])
        if sum(len(d) - 1 for d in D.values()) < 10:
            continue
        # Generic exact-cardinality composition. No concavity assumed.
        f = [0.0]
        for d in D.values():
            z = [-np.inf] * min(11, len(f) + len(d) - 1)
            for i, x in enumerate(f):
                for j, y in enumerate(d[: 11 - i]):
                    z[i + j] = max(z[i + j], x + y)
            f = z
        best = max(x - (10 - i) * neg for i, x in enumerate(f))
        yield k, f[10] / 10, best / 10
        if k >= end:
            return


if __name__ == "__main__":
    q = pd.read_csv("../tables/certificates.csv")
    old = {key: g for key, g in q.groupby(["panel", "date"])}
    out = []
    for label, date, x, groups in read():
        edges = heapq.nsmallest(110, pairs(x, groups))
        g = old.get((label, date))
        if g is None:
            assert not list(solve(edges))
            continue
        series = list(solve(edges, g.k.max()))
        assert np.array_equal(g.k, [k for k, v, u in series])
        delta = max(
            max(abs(v - r.v), abs(u - r.u))
            for r, (k, v, u) in zip(g.itertuples(), series)
        )
        assert delta < 1e-8, (date, delta)
        xx = np.rint(np.nan_to_num(x) * 1e9).astype(np.int64)
        ticks = heapq.nsmallest(110, pairs(xx, groups))
        f = []
        for k, v, u in solve(ticks):
            f.append((k, v, u))
            if v == u:
                break
        assert f[-1][1] == f[-1][2]
        out.append(
            [
                label,
                date,
                len(series),
                delta,
                g.k.iloc[0],
                f[0][0],
                g.k.iloc[-1],
                f[-1][0],
                f[0][1] / f[-1][1],
                int(f[0][1] * 100 >= 95 * f[0][2]),
                sum(1 for e in ticks if e[0] == ticks[f[0][0] - 1][0]),
            ]
        )
    df = pd.DataFrame(
        out,
        columns="panel date prefixes error depth fixeddepth k100 fixedk100 fixedshare immediate tie_size".split(),
    )
    assert df.prefixes.sum() == len(q)
    df.to_csv("qin.csv", index=False)
    for label, g in df.groupby("panel"):
        print(
            label,
            len(g),
            g.prefixes.sum(),
            g.error.max(),
            (g.depth != g.fixeddepth).sum(),
            (g.k100 != g.fixedk100).sum(),
            g.fixedshare.mean(),
            g.immediate.sum(),
            (g.tie_size > 1).sum(),
        )
