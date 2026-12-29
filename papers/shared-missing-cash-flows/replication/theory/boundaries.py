"""Exact linear arithmetic. Work on the expanded sums, with no calls to the block algorithms."""

import z3 as z
from itertools import product, combinations, permutations


def maximum(xs):
    s = xs[0]
    for x in xs[1:]:
        s = z.If(s >= x, s, x)
    return s


def decide(label, phi, expected):
    solver = z.Solver()
    solver.set(timeout=45000)
    solver.add(phi)
    r = solver.check()
    print(label, r, flush=True)
    assert r == expected


def small():
    # Each first-account block is a singleton. With J peaks shifted to zero,
    # the row-I differences at d and f can also be removed as constants.
    a, b, c, g0, g1, r0, r1 = z.Reals("a b c g0 g1 r0 r1")
    x, y, t = z.Reals("x y t")
    origins = [0, 0, 0, 0, 0, 0]
    entries = [a + c, a, b + c, b, c, 0]

    def pair(S, ci, cj, losses, coef):
        i = maximum([v + s for v, s in zip(coef, S)]) - maximum(
            [coef[k] - e + S[k] for k, e in zip((0, 2, 5), losses[:2] + [0])]
        )
        j = maximum(S) - maximum([S[0] - losses[2], S[2] - losses[3], S[5]])
        return z.And(i >= ci, j < cj)

    free = z.Reals("A B C D E F")
    physical = [x + t, x, y + t, y, t, 0]
    domain = z.And(
        g0 >= 0,
        g1 >= 0,
        r0 >= 0,
        r1 >= 0,
        z.Or(g0 == 0, g1 == 0),
        z.Or(r0 == 0, r1 == 0),
    )

    def query(i, j, losses, d):
        return z.And(
            domain,
            pair(free, i, j, losses, d),
            z.ForAll([x, y, t], z.Not(pair(physical, i, j, losses, d))),
        )

    decide(
        "T4 equal threshold universal disagreement",
        query(1, 1, [g0, g1, r0, r1], entries),
        z.unsat,
    )
    decide(
        "T4 unequal thresholds counterexample",
        query(2, 1, [0] * 4, [-2, -1, -1, 0, -1, 0]),
        z.sat,
    )


def repeating(sort):
    # H={000,001,010,100}, every unknown has label-0 shift zero.
    # I has bonus 2 for label 1. J has pooled terms -3 at 000 and -5 elsewhere, via two auxiliaries.
    x = [sort("c" + str(k)) for k in range(3)]
    f = sum(maximum([0, t + 2]) for t in x) - maximum([0] + [t + 2 for t in x])
    g = sum(maximum([0, t]) for t in x) - maximum([-3] + [t - 5 for t in x])
    decide(
        "T5 disconnected support " + str(sort.__name__),
        z.And(f >= 5, g < 5),
        z.sat if sort == z.Real else z.unsat,
    )


def t12():
    # Prove equivalence of the cash test and each reduced comparison for every real U.
    # Use vertex permutation symmetry. Count opportunities on all loopless digraphs with <=4 vertices separately.
    for n in range(2, 10):
        u = [z.Real("u%d" % i) for i in range(n)]
        for m in [False, True]:
            x = [-1, 0] if m else [1, 1]
            x += [-n] * (n - 2)
            b = [1 if m else -1] + [0] * (n - 1)
            a = [p + q for p, q in zip(u, x)]
            gap = maximum(a) + max(b) - maximum([p + q for p, q in zip(a, b)])
            logic = (
                z.And([u[0] > u[1]] + [u[0] > p - n for p in u[2:]])
                if m
                else z.And([u[0] >= u[1] + 1] + [u[0] >= p - n for p in u[2:]])
            )
            decide(
                f"T12 K={n} miss={m}", z.Xor(gap < 1 if m else gap >= 1, logic), z.unsat
            )


def t10():
    for k in range(2, 21):
        # Cyclic system. For every proper subfamily order ranks from the omitted edge's head.
        for omit in range(k):
            u = [(i - omit - 1) % k for i in range(k)]
            for i in range(k):
                j = (i + 1) % k
                a = [u[s] + (1 if s in (i, j) else -k) for s in range(k)]
                assert (
                    max(a) - max(p - int(s == j) for s, p in enumerate(a)) >= 1
                ) == (i != omit)
    print("T10 cycle deletions K=2..20 passed")


def t11():
    for n in range(2, 61):

        def hit(p, q, a, b):
            x = p + 1 - a
            y = b - 1 - q
            return max(0, x) + max(0, y) - max(0, x + y) >= 1

        for i in range(n + 1):
            assert all(hit(i, 4 * i, j, 4 * j) == (j != i + 1) for j in range(1, n + 1))
            assert hit(i, 4 * i, 1, 4 * n) == (i == n)

        def lift(a, b):
            f = [0, 4 * n - 1, 0, 0]
            return (
                max(f[0], 1 - a + f[1], b - 1 + f[2], b - a + f[3])
                - max(f[0], b - a + f[3])
                >= 1
            )

        assert not lift(1, 4 * n) and all(lift(i, 4 * i) for i in range(1, n + 1))
    print("T11 deletion and lifted scores n=2..60 passed")


if __name__ == "__main__":
    repeating(z.Real)
    repeating(z.Int)
    t10()
    t11()
    t12()
    small()
