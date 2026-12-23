"""Sharpness for freely chosen fixed targets. All certificate inputs are rational."""

from fractions import Fraction as Q
from itertools import accumulate
from math import prod
from directional import needed
import csv

counts = [5, 5, 5, 5, 4, 5, 5, 5, 4, 5, 5, 3]
gross = [Q(9, 10), Q(11, 10)] * 5 + [Q(9, 10), Q(1092, 1000)]
lead = Q(602, 10000)
products = [prod(g**n for g, n in zip(gross[i:], counts[i:])) for i in range(12)]
points = [Q(0), *accumulate(2 * lead / abs(p - 1) for p in products)]
assert sum(counts) == 56 and Q(59969, 10000) < points[-1] < Q(59970, 10000)
assert products[0] > Q(72, 100)
assert all((p - 1) * (-1) ** (i + 1) > 0 for i, p in enumerate(products))
assert all(sum(needed(13, Q(3, 50), 6, Q(1, 10), up)) > 58 for up in (False, True))
# Construct the entire schedule before evaluating any witness. At the next
# block boundary all previous targets are affordable, so gains are additive.
targets = [Q(1), 2 - 10 * lead / products[0]]
assert 0 < targets[1] < 2
returns = [Q(0), Q(-1, 10)]
gains = returns[1] * targets[1]
knots = [Q(0), Q(0)]
for n, g, b in zip(counts, gross, points[1:]):
    for _ in range(n):
        a = len(returns) + 1 + b + gains
        assert a > 0
        targets.append(a)
        returns.append(g - 1)
        knots.append(b)
        gains += a * (g - 1)
assert len(targets) == len(returns) == 58 and max(map(abs, returns)) <= Q(1, 10)
# Direct account ledger, including the target equalities and all 13 leads.
with open("results/general.csv", "w") as f:
    out = csv.writer(f)
    out.writerow(["node", "reserve", "margin", "bp_59_deposits", "bp_60_deposits"])
    for i, b in enumerate(points):
        cash = b
        risky = dc = Q(1)
        for j, (r, a, k) in enumerate(zip(returns, targets, knots)):
            wealth = cash + risky
            if j >= 2:
                assert (wealth == a) == (b == k)
            assert (wealth >= a) == (b >= k)
            risky = min(wealth, a)
            cash = wealth - risky + 1
            risky *= 1 + r
            dc = dc * (1 + r) + 1
        margin = risky + cash - dc - b
        assert margin == (-1) ** i * lead
        # Add a zero return and one deposit to both savers.
        assert (cash + risky + 1) - (dc + 1) - b == margin
        assert abs(margin) * 10000 / 60 > 10
        out.writerow(
            [i, b, margin, float(margin * 10000 / 59), float(margin * 10000 / 60)]
        )
        print(i, round(float(b), 8), float(margin * 10000 / 60))
