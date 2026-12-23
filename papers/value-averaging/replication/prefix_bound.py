"""Upper certificate for the 12-reversal exclusion. All comparisons use integers."""

import numpy as np
import sys, csv

if not __debug__:
    raise RuntimeError("Enable assertions")
L = int(sys.argv[1]) if len(sys.argv) > 1 else 12000
assert 12000 <= L <= 30000
S = 10**7
A = 12 * S // 100
M = 6 * S
INF = 10 * S
Z = 2 * L
R = 10**12


def heights():
    # b=1+1/L. Generate outward-rounded b^j. Derive upward-rounded step capacities.
    lo = hi = R
    low = [R]
    high = [R]
    for j in range(1, Z + 1):
        lo += lo // L
        hi += (hi + L - 1) // L
        low.append(lo)
        high.append(hi)
    pos = [(h * S + R - 1) // R for h in high]
    neg = [(R * S + l - 1) // l for l in low]
    H = {
        s: next(i for i, n in enumerate(low) if n * q >= p * R)
        for s, p, q in [(1, 11, 10), (-1, 10, 9)]
    }
    lower = [R * S // h for h in high][:0:-1] + [l * S // R for l in low]
    return (
        H,
        np.array(neg[:0:-1] + pos, dtype=np.int64),
        np.array(lower, dtype=np.int64),
    )


H, E, lower = heights()
print("grid, jump capacities", L, H, flush=True)


def slope(s, j):
    # Upper bound on s*(exp(s*z)-1) at b-log index j
    return s * (E[Z + s * j] - S) if s == 1 else S - lower[Z - j]


def width(s, j):
    v = slope(s, j)
    return np.where(
        j >= Z, 0, np.where(v <= 0, INF, np.minimum(INF, A * S // np.maximum(v, 1)))
    )


def channel(d, s):
    # g[n,j] = min_k d[n-k,k*H[s]+1-j], for 0<=k<=n.
    # j = -Z,...,Z, beyond Z saturate, negative arguments infeasible.
    g = np.full((59, 2 * Z + 1), INF, dtype=np.int64)
    h = H[s]
    g[:, : Z + 2] = np.minimum(INF, d[:, np.minimum(np.arange(Z + 1, -1, -1), Z)])
    for n in range(1, 59):
        g[n, h:] = np.minimum(g[n, h:], g[n - 1, :-h])
        g[n, :h] = np.minimum(g[n, :h], g[n - 1, 0])
    return g


def tail(first):
    # Rows are budgets, columns upper bounds on the first signed slope index.
    j = np.arange(Z + 1)
    s = -first
    d = np.where(j[None, :] <= np.arange(59)[:, None] * H[s], width(s, j)[None, :], INF)
    d = np.minimum.accumulate(d, axis=1)
    for i in range(11, 2, -1):
        s = -s
        d = channel(d, s)[:, Z:] + width(s, j)
        d = np.minimum.accumulate(d, axis=1)
    return channel(d, -first)


def step(x, sg, j, early):
    # Enclose early multiplicative slope on each cell, then use a rectangular
    # upper integral. Endpoints of these cells are in hundredths of a deposit.
    remaining = np.full_like(j, A)
    x = x.copy()
    saturated = j >= Z
    assert np.all(j >= -Z)
    base = (E if sg == 1 else lower)[Z + sg * np.minimum(j, Z)]
    for b in sorted(set([k for row in early for k in row[:2]] + [600])):
        if b == 0:
            continue
        rate = base.copy()
        for lo, hi, r, t in early:
            if b > hi:
                continue
            if sg == 1:
                rate = (rate * (100 + (t if b <= lo else max(0, t))) + 99) // 100
            else:
                rate = rate * (100 + (r if b <= lo else min(0, r))) // 100
        speed = np.maximum(0, sg * (rate - S))
        dx = np.maximum(0, b * (S // 100) - x)
        possible = speed * dx
        full = possible >= remaining * S
        take = np.where(full, remaining * S // np.maximum(speed, 1), dx)
        remaining = np.where(full, 0, remaining - (possible + S - 1) // S)
        x += np.where(saturated, 0, take)
    return np.where((remaining > 0) & ~saturated, INF, x)


rows = []


def record(s, kind, val, threshold=M, box=None):
    assert val > threshold, (s, kind, val, box)
    rows.append([L, s, kind, int(val), threshold, str(box or "")])


def check(s):
    g = tail(s)
    # Positive ordinary signed logs. Test the first two moves together.
    j = np.arange(1, Z + 1)
    y2 = width(-s, j)
    two = INF
    for n in range(1, 58):
        j1 = np.minimum(n * H[s] + 1 - j, Z)
        y1 = np.where(j1 > 0, width(s, np.maximum(0, j1)), INF)
        a = y1 + y2 + g[57 - n, Z + 1 :]
        two = min(two, np.where(a <= M, y1 + y2, INF).min())
    record(s, "two", two, 6 * S // 10)
    # Independent bound: append an opposite move before the 12.
    d = np.minimum.accumulate(g[:, Z:] + width(-s, np.arange(Z + 1)), axis=1)
    d = np.minimum.accumulate(channel(d, s)[:, Z:] + width(s, np.arange(Z + 1)), axis=1)
    record(s, "55", d[55, Z])
    prior = channel(d, -s)
    record(s, "half", (prior[58, Z + 1 :] + width(-s, j) // 2).min())
    record(s, "tiny", prior[57, Z + 1])

    def prove(N, early, descr):
        budget = N - len(early)
        # Prune using the remaining 10 moves. No condition on sign of first two reduced peaks.
        j = np.arange(-3 * max(H.values()), Z + 1)
        idx = np.where(g[budget, Z + j] <= M)[0]
        j = j[idx]
        val = INF
        for n in range(budget + 1):
            a = g[budget - n, Z + j]
            use = a <= M
            if not use.any():
                break
            k = j[use]
            b1 = step(np.zeros_like(k), s, n * H[s] + 1 - k, early)
            b2 = step(b1, -s, k, early)
            total = b2 + a[use]
            val = min(val, total.min())
        record(s, descr, val, box=early)

    for t in [-1, 1]:
        prove(56, [(0, 20, min(0, 10 * t), max(0, 10 * t))], "two zeros early 20")
        if s == -1:
            prove(56, [(0, 30, min(0, 10 * t), max(0, 10 * t))], "two zeros early 30")
    for u in [-1, 1]:
        for v in [-1, 1]:
            for w in [-1, 1]:
                a = 30 if u < 0 else 10
                b = a + 30 if v < 0 else a
                early = [
                    (0, k, min(0, 10 * t), max(0, 10 * t))
                    for k, t in zip([10, a, b], [u, v, w])
                ]
                if s == 1 and (u, v, w) == (-1, 1, 1):
                    for l, h, k in [(0, 5, 30), (5, 10, 18)]:
                        prove(
                            57, [early[0], (0, 30, l, h), (0, k, 0, 10)], "rise (-++)"
                        )
                elif s == -1 and u == v == -1:
                    for l, h in [(-10, -7), (-7, 0), (0, 5), (5, 10)]:
                        if l * w < 0 or h * w < 0:
                            continue
                        prove(57, early[:2] + [(37, 60, l, h)], "fall large")
                    for i in range(3):
                        x = [10, 10, 10]
                        x[i] = [4, 7, 7][i]
                        prove(
                            57,
                            [
                                (0, x[0], -x[1], 0),
                                (0, x[0] + 2 * x[1], -x[2], 0),
                                (0, 37, min(0, 10 * w), max(0, 10 * w)),
                            ],
                            "fall small",
                        )
                else:
                    prove(57, early, "other")


if __name__ == "__main__":
    for s in [-1, 1]:
        check(s)
        for kind in sorted({r[2] for r in rows if r[1] == s}):
            vals = [r[3] for r in rows if r[1] == s and r[2] == kind]
            print(s, kind, len(vals), min(vals))
    assert len(rows) == 39
    if L == 12000:
        with open("results/prefix_bound.csv", "w") as f:
            out = csv.writer(f)
            out.writerow(
                [
                    "L",
                    "direction",
                    "test",
                    "minimum_units",
                    "must_exceed",
                    "early_boxes",
                ]
            )
            out.writerows(rows)
