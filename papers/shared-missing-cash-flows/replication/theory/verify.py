"""Independent symbolic checks. Run with python verify.py, no browser or network."""

from pair import *
import z3
from itertools import combinations, combinations_with_replacement
import random, collections


def peak(a):
    p = a[0]
    for x in a[1:]:
        p = z3.If(p >= x, p, x)
    return p


def sat(T, I, J):
    x = [
        [z3.Real(f"x{v}_{k}") for k in range(len(d))] for v, d in enumerate(profiles(T))
    ]

    def test(row):
        A, q, B = row
        return q + sum(
            peak([a + z for a, z in zip(col, var)]) for col, var in zip(A, x)
        ) >= peak([b + sum(col[k] for col, k in zip(x, t)) for b, t in zip(B, T)])

    s = z3.SolverFor("QF_LRA")
    s.add(test(I), z3.Not(test(J)))
    a = s.check()
    assert a != z3.unknown
    return a == z3.sat


def make(T):
    a, b = next(
        (t, u) for t in T for u in T if t != u and any(k == l for k, l in zip(t, u))
    )
    I = []
    J = []
    for x, y, D in zip(a, b, profiles(T)):
        I.append([int(k == y) if x != y else 0 for k in range(len(D))])
        J.append([0] * len(D))
    B = [sum(col[k] for col, k in zip(I, t)) - len(a) * int(t not in [a, b]) for t in T]
    m = sum(x != y for x, y in zip(a, b))
    Y = [1 - m if t == a else -m for t in T]
    return (I, -m, B), (J, -m, Y)


def check(T, I, J, symbolic=True):
    res = Index(T).solve(I, J)
    if res is not None:
        assert event(T, I, res) and not event(T, J, res)
    if symbolic:
        assert sat(T, I, J) == (res is not None), (T, I, J, res)
    return res is not None, free(T, I, J)


def exhaustive():
    for h in range(2, 7):
        n = z = 0
        for m in range(3, 6):
            opts = [a for k in range(1, m) for a in combinations(range(1, m), k)]
            for cuts in combinations_with_replacement(opts, h):
                if len(set(cuts)) == 1:
                    continue
                T = signatures(cuts, m)
                sy = (m <= 4) or n % 211 == 0
                assert check(T, *make(T), sy) == (False, True)
                n += 1
                z += int(sy)
        print("asynchronous", h, n, "SMT subsample", z, flush=True)


def randtests():
    rng = random.Random(4217)
    for h in (2, 3, 4, 5, 6, 8):
        out = collections.Counter()
        for _ in range(160):
            m = rng.randrange(3, 9)
            cuts = [
                sorted(rng.sample(range(1, m), rng.randrange(1, m))) for v in range(h)
            ]
            if _ % 5 == 0:
                cuts = [cuts[0]] * h
            T = signatures(cuts, m)

            def gen():
                X = [[rng.randrange(-2, 3) for _ in d] for d in profiles(T)]
                B = [sum(col[k] for col, k in zip(X, t)) - rng.randrange(4) for t in T]
                return X, -rng.randrange(1, 4), B

            I = gen()
            J = gen()
            if _ % 3 == 0:
                J = (I[0], J[1], I[2])
            solved, lift = check(T, I, J)
            assert not solved or lift
            if len(set(tuple(k) for k in cuts)) == 1:
                assert solved == lift
            out[solved, lift] += 1
        print("random", h, out, flush=True)


def tiny():
    T = [(0, 0), (1, 0), (2, 1)]
    # Row offset equals d0,d1,d2 and c,f, minus a loss min(ell0,ell1)=0.
    # Fix J block peaks to zero by translation, I differences d2=f=0.
    outcomes = collections.Counter()
    for c, a, b in product(range(-2, 3), repeat=3):
        for g, h in product([(0, 0), (0, 1), (1, 0), (0, 2), (2, 0)], repeat=2):
            I = ([[a, b, 0], [c, 0]], -1, [a + c - g[0], b + c - g[1], 0])
            J = ([[0, 0, 0], [0, 0]], -1, [-h[0], -h[1], 0])
            real, lift = check(T, I, J, False)
            assert real == lift
            outcomes[real] += 1
    print("asynchronous no auxiliary", outcomes, flush=True)


def color():
    # Every simple graph on 2 through 5 vertices, excluding isolated vertices
    for n in range(2, 6):
        edges = list(combinations(range(n), 2))
        num = 0
        for flags in product([0, 1], repeat=len(edges)):
            E = [e for e, f in zip(edges, flags) if f]
            if len(set(sum((list(e) for e in E), []))) != n:
                continue
            T = [(0,) * n] + [
                tuple(c if k in e else 0 for k in range(n))
                for e in E
                for c in range(1, 4)
            ]
            I = ([[0, 1, 1, 1]] * n, -n, [0] + [2] * (len(T) - 1))
            J = ([[0, 0, 0, 0]] * n, -n, [1 - n] + [-n] * (len(T) - 1))
            assert sat(T, I, J) == any(
                all(q[a] != q[b] for a, b in E) for q in product(range(3), repeat=n)
            )
            num += 1
        print("graph", n, num, flush=True)


if __name__ == "__main__":
    tiny()
    randtests()
    exhaustive()
    color()
