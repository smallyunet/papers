from certificate import *
from functools import lru_cache


# Independent fixed-cardinality optimization on bitmasks for each returned prefix.
def best(z, m, k):
    edges = sorted(
        [
            (
                -int(x[i] - x[j]),
                -int(x[i]),
                int(x[j]),
                100 * a + i,
                -(100 * a + j),
                a,
                i,
                j,
            )
            for a, x in enumerate(z)
            for i, j in it.combinations(range(len(x)), 2)
            if x[i] > x[j]
        ]
    )
    offset = np.cumsum([0] + list(map(len, z)))
    by = [[] for _ in range(sum(map(len, z)))]
    for w, _, _, _, _, a, i, j in edges[:k]:
        by[offset[a] + i].append((offset[a] + j, -w))

    @lru_cache(None)
    def dp(mask, count):
        if not count:
            return 0
        if mask.bit_count() < 2 * count:
            return -100000
        i = (mask & -mask).bit_length() - 1
        mask ^= 1 << i
        return max(
            [dp(mask, count)]
            + [
                w + dp(mask ^ (1 << int(j)), count - 1)
                for j, w in by[i]
                if mask & (1 << int(j))
            ]
        )

    return dp((1 << len(by)) - 1, m)


rng = np.random.default_rng(473)
n = 0
for trial in range(600):
    z = [
        np.sort(rng.integers(0, 11, rng.integers(2, 6)))[::-1]
        for _ in range(rng.integers(1, 4))
    ]
    m = int(rng.integers(1, 6))
    s = solve(z, m)
    v0 = best(z, m, 1000)
    assert bool(s) == (v0 > 0)
    if not s:
        continue
    assert best(z, m, s[0][0] - 1) < 0
    for k, v, u in s:
        assert abs(best(z, m, k) - v * m) < 1e-7 and u * m + 1e-7 >= v0 >= v * m - 1e-7
        assert abs(s[-1][1] * m - v0) < 1e-7
        n += 1
print("600 boards, optimality tests on", n, "feasible prefixes")
for m in range(1, 21):
    r = m // 2
    z = (
        [np.array([2.0, 1.0, 1.0, 0.0]) for _ in range(r)]
        + [np.array([1.0, 0.0]) for _ in range(m % 2)]
        + [np.array([0.99999999, 0.0]) for _ in range(r)]
    )
    s = solve(z, m)
    assert abs(s[0][1] / s[-1][1] - m / (m + r)) < 1e-7
print("sharpness constructions passed for M=1,...,20")
for M in range(1, 13):
    for mask in range(2 ** (M - 1)):
        cuts = [0] + [j for j in range(1, M) if (mask >> (j - 1)) & 1] + [M]
        ms = np.diff(cuts)
        r = sum(ms // 2)
        z = [
            np.array([2.0] * (m - m // 2) + [1.0] * m + [0.0] * (m // 2)) for m in ms
        ] + [np.array([0.99999999, 0.0]) for _ in range(r)]
        profile = []
        s = solve(z, M, profile=profile)
        assert list(ms) == profile and abs(s[0][1] / s[-1][1] - M / (M + r)) < 1e-7
print("4,095 ordered compositions through M=12 passed the conditional bound check")
