"""Independent consistency check of all Appendix C exclusions.
Uses the published boxes, a different grid, and direct minimization over counts.
"""

import ast
import csv
from fractions import Fraction as F
from pathlib import Path
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")
L = 15000
S = 10**8
Z = 2 * L
cap = 6 * S
a = 12 * S // 100
inf = 100 * S
hs = {1: 1430, -1: 1581}
for sign, q in [(1, F(11, 10)), (-1, F(10, 9))]:
    assert F(L + 1, L) ** hs[sign] >= q


# Directed enclosures of b^i and b^-i computed separately.
def bracket(mult, div):
    scale = 10**18
    lo = hi = scale
    out = []
    for i in range(Z + 1):
        out.append((lo * S // scale, (hi * S + scale - 1) // scale))
        lo = lo * mult // div
        hi = (hi * mult + div - 1) // div
    return out


bounds = np.array(bracket(L, L + 1)[:0:-1] + bracket(L + 1, L), dtype="int64")


def price(s, j):
    assert np.all(j >= -Z)
    return bounds[Z + s * np.minimum(Z, j), int(s == 1)]


def cost(s, j):
    speed = s * (price(s, j) - S)
    return np.where(j == Z, 0, a * S // np.maximum(speed, 1))


def bridge(D, s, idx):
    # minimum over actual k, independent of the fast shift recursion
    ans = np.full((59, len(idx)), inf, dtype=np.int64)
    for k in range(59):
        ix = np.clip(k * hs[s] + 1 - idx, 0, Z)
        np.minimum(ans[k:], D[: 59 - k, ix], out=ans[k:])
    return ans


def advance(x, u, s, box, cuts):
    # Integrate rates over a partition, maintaining exact integer area units.
    required = np.full_like(u, a * S)
    done = u >= Z
    v = price(s, u)
    for l, r in zip(cuts, cuts[1:]):
        factors = F(1)
        for low, high, lr, hr in box:
            if l >= high:
                continue
            rate = hr if s == 1 else lr
            if r > low and rate * s < 0:
                rate = 0
            factors *= F(100 + rate, 100)
        speed = np.maximum(
            0, -((-s * v * factors.numerator) // factors.denominator) - s * S
        )
        span = np.maximum(0, r * S // 100 - x)
        enough = span * speed >= required
        x = x + np.where(
            done, 0, np.where(enough, required // np.maximum(speed, 1), span)
        )
        required = np.where(done | enough, 0, required - span * speed)
        done = done | enough
    return np.where(done, x, inf)


with (Path(__file__).parent / "results" / "prefix_bound.csv").open() as file:
    rows = list(csv.DictReader(file))
assert len(rows) == 39
assert len({(r["direction"], r["early_boxes"]) for r in rows if r["early_boxes"]}) == 31
for s in [-1, 1]:
    j = np.arange(1, Z + 1, dtype=np.int64)
    D = np.full((59, Z + 1), inf, dtype=np.int64)
    D[:, 1:] = np.where(j <= np.arange(59)[:, None] * hs[-s], cost(-s, j), inf)
    for i in range(11, 0, -1):
        np.minimum.accumulate(D, axis=1, out=D)
        if i == 2:
            test = np.arange(-3 * max(hs.values()), Z + 1, dtype=np.int64)
            rem = bridge(D, -s, test)
            use = np.arange(len(test) - Z, len(test))
            g = rem[:, use]
        else:
            g = bridge(D, s if i % 2 else -s, j)
        D[:, 1:] = cost(s if i % 2 else -s, j) + g
    np.minimum.accumulate(D, axis=1, out=D)
    prior = bridge(D, -s, j)
    assert (
        D[55, -1] > cap
        and (prior[58] + cost(-s, j) // 2).min() > cap
        and prior[57, 0] > cap
    )
    for n in range(1, 58):
        h = np.minimum(Z, n * hs[s] + 1 - j)
        width = cost(s, h.clip(0)) + cost(-s, j)
        assert not (
            (h > 0) & (width <= cap // 10) & (width + rem[57 - n, use] <= cap)
        ).any()
    for row in rows:
        if int(row["direction"]) != s or not row["early_boxes"]:
            continue
        box = ast.literal_eval(row["early_boxes"])
        budget = {1: 55, 3: 54}[len(box)]
        cuts = sorted({0, 600} | {b for f in box for b in f[:2]})
        b, ix = np.nonzero(rem[: budget + 1] <= cap)
        v = test[ix]
        u = (budget - b) * hs[s] + 1 - v
        X = advance(np.zeros_like(u), u, s, box, cuts)
        Y = advance(X, v, -s, box, cuts)
        result = (Y + rem[b, ix]).min()
        print(s, row["test"], result / S, flush=True)
        assert result > cap
print("39 checks passed")
