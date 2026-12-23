"""Count-aware and open-universe certificates. Integer units of 1e-9 bp."""

import sys, gzip, json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import numpy as np, pandas as pd

sys.path.insert(0, str(Path("review").resolve()))
from qin import match, read, pairs


def inc(x, cap):
    x = sorted(x, reverse=True)
    return [x[i] - x[-i - 1] for i in range(cap)]


def full(x):
    return inc(x, min(len(x) // 2, len(x) - max(Counter(x).values())))


def recover(es):
    # Solve edge differences in the observed component, fixing the visible low at 0.
    u, v, r = es[0]
    x = {u: r, v: 0}
    for i, j, w in es[1:]:
        assert i in x or j in x
        if i in x:
            x.setdefault(j, x[i] - w)
        else:
            x[i] = x[j] + w
        assert x[i] - x[j] == w
    return list(x.values())


def envelope(x, n, t):
    if not x:
        return [t] * (n // 2)
    z = n - len(x)
    if not z:
        return full(x)
    high = max(x)
    left = high - t
    right = t
    assert 0 <= left <= right
    if left == right:
        return full(x + [left] * z)
    assert all(a <= left or a >= right for a in x)
    cap = min(n // 2, n - max(Counter(x).values()))
    up = max(0, min(z, n // 2 - sum(w >= right for w in x)))
    return inc(x + [right] * up + [left] * (z - up), cap)


def paths(counts, edges, targets, end=False):
    # Inference takes only inventory and the stream; no original score vector.
    remaining = sum(c // 2 for c in counts)
    es = defaultdict(list)
    xs = {}
    marginal = {}
    output = {}
    for k, (a, i, j, t) in enumerate(edges, 1):
        if a not in es:
            remaining -= counts[a] // 2
        es[a].append((i, j, t))
        xs[a] = recover(es[a])
        f = match(es[a])
        marginal[a] = [int(v - u) for u, v in zip(f, f[1:])]
        assert marginal[a] == inc(xs[a], len(f) - 1)
        d = sorted([v for z in marginal.values() for v in z], reverse=True)
        if len(d) < min(targets):
            continue
        upper = [t] * min(remaining, max(targets))
        for b in es:
            upper.extend(envelope(xs[b], counts[b], t))
        upper.sort(reverse=True)
        for m in targets:
            if m > len(d) or output.get(m, {}).get("open100"):
                continue
            V = sum(d[:m])
            B = sum(max(w, t) for w in d[:m])
            H = sum(upper[:m])
            if end and k == len(edges):
                B = H = V
            assert V <= H <= B
            if m not in output:
                assert len(d) == m
                r = sum(len(l) // 2 for l in marginal.values())
                assert V * (m + r) >= m * B
                output[m] = dict(
                    depth=k,
                    first=V,
                    parity=m / (m + r),
                    open=V / B,
                    known=V / H,
                    curve=[],
                )
            q = output[m]
            if k == q["depth"]:
                q["unseen"] = remaining
                q["weak"] = sum(v < t for v in d[:m])
            for slots in [1, 2, 4, 8, 20]:
                extra = sum(sorted(upper[:m] + [t] * slots, reverse=True)[:m])
                if end and k == len(edges):
                    extra = V
                assert H <= extra <= B
                if slots >= m:
                    assert extra == B
                assert (extra == V) == (B == V)
                if V == extra:
                    q.setdefault("extra" + str(slots), k)
                if k == q["depth"]:
                    q["pass" + str(slots)] = int(V * 100 >= 95 * extra)
            q["curve"].append((k, V, B, H))
            for lab, b in [("open", B), ("known", H)]:
                for pct in (95, 99, 100):
                    key = lab + str(pct)
                    if 100 * V >= pct * b and key not in q:
                        q[key] = k
                        q[key + "value"] = V
        if all(output.get(m, {}).get("open100") for m in targets):
            break
    return output


def archive():
    with gzip.open("tables/lists.jsonl.gz", "wt") as out:
        for panel, date, x, gs in read():
            x = [int(round(y * 1e9)) for y in np.nan_to_num(x)]
            ticks = [list(map(int, g)) for g in gs]
            ids = [{node: j for j, node in enumerate(g)} for g in ticks]
            counts = list(map(len, ticks))
            edges = [
                (a, ids[a][i], ids[a][-j], -w)
                for w, _, _, i, j, a in sorted(pairs(x, ticks))
            ]
            opt = sorted(
                [v for g in ticks for v in full([x[i] for i in g])], reverse=True
            )
            targets = [
                m
                for m in ([3, 5, 10, 15, 20] if panel == "api" else [10])
                if m <= len(opt)
            ]
            if not targets:
                continue
            q = paths(counts, edges, targets, True)
            stop = max(z["open100"] for z in q.values())
            assert all(q[m]["open100value"] == sum(opt[:m]) for m in targets)
            out.write(
                json.dumps(
                    [panel, date, counts, edges[:stop], targets, stop == len(edges)],
                    separators=(",", ":"),
                )
                + "\n"
            )


def run():
    rows = []
    n = 0
    with gzip.open("tables/lists.jsonl.gz", "rt") as src:
        for line in src:
            panel, date, counts, edges, targets, end = json.loads(line)
            answers = paths(counts, edges, targets, end)
            for m in targets:
                row = answers[m]
                curve = row.pop("curve")
                opt = row["open100value"]
                assert all(v <= opt <= h <= b for k, v, b, h in curve)
                assert all(
                    y[2] <= x[2] and y[3] <= x[3] and y[1] >= x[1]
                    for x, y in zip(curve, curve[1:])
                )
                n += len(curve)
                for key in list(row):
                    if key == "first" or key.endswith("value"):
                        row[key] /= opt
                rows.append(
                    dict(
                        panel=panel,
                        date=date,
                        M=m,
                        actual=next(k for k, v, b, h in curve if v == opt),
                        **row,
                    )
                )
    f = pd.DataFrame(rows)
    f.to_csv("tables/inventory.csv", index=False)
    print("profiles and prefixes", len(f), n)
    for (panel, m), g in f.groupby(["panel", "M"]):
        print(
            panel,
            m,
            len(g),
            "medians",
            g[["depth", "actual", "open95", "known95", "open100", "known100"]]
            .median()
            .tolist(),
            "means",
            g[["first", "parity", "open", "known"]].mean().round(5).tolist(),
            "immediate95",
            sum(g.depth == g.open95),
            sum(g.depth == g.known95),
            "earlier100",
            sum(g.open100 > g.known100),
            "avg/max savings",
            round((g.open100 - g.known100).mean(), 3),
            max(g.open100 - g.known100),
        )


if __name__ == "__main__":
    if "--raw" in sys.argv:
        archive()
    run()
