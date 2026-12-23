"""Independent checks on the integer bounds and recurrence in Appendix C."""

import prefix_bound as p
from fractions import Fraction as Q


# Compare the accelerated minimum with direct enumeration of all exit counts
# on sampled states for each of the ten suffix moves and both orientations.
def verify_channel(d, s):
    data = original(d, s)
    for n in range(59):
        for j in [-p.Z, -p.Z + 1, -103, 0, 1, 70, 1000, 2450, 3100, p.Z - 1, p.Z]:
            raw = min(
                [p.INF]
                + [
                    int(d[n - k, min(p.Z, k * p.H[s] + 1 - j)])
                    for k in range(n + 1)
                    if k * p.H[s] + 1 >= j
                ]
            )
            assert raw == data[n, p.Z + j], (s, n, j, raw, data[n, p.Z + j])
    assert (data[1:] <= data[:-1]).all() and (data[:, 1:] >= data[:, :-1]).all()
    return data


original = p.channel
p.channel = verify_channel
base = Q(p.L + 1, p.L)
for i in (-p.Z, -4200, -3800, -1265, -1144, -1, 0, 1, 1144, 1265, 3456, p.Z):
    assert int(p.lower[p.Z + i]) <= p.S * base**i <= int(p.E[p.Z + i])
assert base ** p.H[1] >= Q(11, 10) and base ** p.H[-1] >= Q(10, 9)
for s in [-1, 1]:
    p.check(s)
assert len(p.rows) == 39
print("Exit counts, monotonicity and power checks passed")
