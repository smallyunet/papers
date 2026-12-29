"""No call into production pair code. Check the fixed-witness LP reduction using exact rational arithmetic."""

import z3 as z
import random
from itertools import product, combinations
from collections import Counter

rng = random.Random(62185)


def mx(v):
    p = v[0]
    for t in v[1:]:
        p = z.If(p < t, t, p)
    return p


def test(T, I, J):
    # Compare the original paths at every time (before block compression) with projected covering constraints.
    h = len(T[0])
    labels = [list(sorted(set(col))) for col in zip(*T)]
    x = [[z.Real(f"x{i}_{j}") for j in col] for i, col in enumerate(labels)]

    def hit(row):
        Z, c = row
        adjusted = [
            [v + (x[i][u[i]] if i < h else 0) for u, v in zip(T, p)]
            for i, p in enumerate(Z)
        ]
        return (
            sum(mx(col) for col in adjusted) - mx(list(map(sum, zip(*adjusted)))) >= c
        )

    S = z.SolverFor("QF_LRA")
    ans = S.check(hit(I), z.Not(hit(J)))
    assert ans != z.unknown

    def collapse(row):
        Z, c = row
        A = [
            [max(Z[v][l] for l, t in enumerate(T) if t[v] == a) for a in col]
            for v, col in enumerate(labels)
        ]
        Q = sum(max(p) for p in Z[h:]) - c
        return A, Q, list(map(sum, zip(*Z)))

    A, q, B = collapse(I)
    X, r, Y = collapse(J)
    v = [z.Real(f"w{i}") for i in range(h)]
    S = z.SolverFor("QF_LRA")
    S.add([w >= 0 for w in v])
    for t, y in zip(T, Y):
        b = y - r - sum(k[l] for k, l in zip(X, t))
        if b <= 0:
            continue
        for s in product(*labels):
            # Put d=0 on unchanged coordinates implicitly by summing only over changes.
            need = [sum(w for i, w in enumerate(v) if s[i] != t[i]) < b]
            for u, p in zip(T, B):
                if any(o != a and o != b0 for o, a, b0 in zip(u, s, t)):
                    continue
                rhs = p - q - sum(a[k] - j[k] + j[l] for a, j, k, l in zip(A, X, s, u))
                need.append(sum(v[i] for i, k in enumerate(s) if u[i] != k) >= rhs)
            res = S.check(*need)
            assert res != z.unknown
            if res == z.sat:
                assert ans == z.sat
                return True
    assert ans == z.unsat
    return False


def arbitrary():
    counts = Counter()
    for h in [2, 3, 4]:
        for i in range(120):
            n = rng.randint(4, 7)
            T = [tuple(rng.randrange(2) for _ in range(h)) for j in range(n)]
            T = [tuple(int(k != T[0][j]) for j, k in enumerate(t)) for t in T]

            def row():
                return [
                    [0] + [rng.randrange(-2, 3) for _ in range(n - 1)]
                    for _ in range(h + 1)
                ], rng.randint(1, 7)

            I, J = row(), row()
            if i % 5 == 0:
                J = I
            counts[test(T, I, J)] += 1
    print("raw paths vs rational covering constraints", counts)


def color():
    # Raw first differences would cancel after initial normalization; evaluate them in normalized cumulative units.
    count = 0
    for n in range(2, 5):
        edges = list(combinations(range(n), 2))
        for flags in product([0, 1], repeat=len(edges)):
            E = [e for e, f in zip(edges, flags) if f]
            if len(set(i for e in E for i in e)) != n:
                continue
            T = [(0,) * n] + [
                tuple(c if i in e else 0 for i in range(n))
                for c in range(1, 4)
                for e in E
            ]
            I = [[int(x > 0) for x in col] for col in zip(*T)] + [[0] * len(T)] * 2
            J = [[0] * len(T)] * n + [
                [0] + [n - 1] * (len(T) - 1),
                [0] + [-n] * (len(T) - 1),
            ]
            variables = [
                [0] + [z.Real(f"g{i}_{j}") for j in range(1, 4)] for i in range(n)
            ]

            def f(Z):
                a = [
                    [y + (variables[v][t[v]] if v < n else 0) for y, t in zip(p, T)]
                    for v, p in enumerate(Z)
                ]
                return sum(mx(v) for v in a) - mx(list(map(sum, zip(*a))))

            assert z.SolverFor("QF_LRA").check(f(I) >= n, f(J) < n) == (
                z.sat
                if any(
                    all(g[a] != g[b] for a, b in E) for g in product(range(3), repeat=n)
                )
                else z.unsat
            )
            count += 1
    print("raw graph paths verified", count)


def sparse():
    u, b = z.Reals("u b")
    for goal, x, y in [(u >= b, u - b + 1, -1), (u <= b, u - b - 1, 1)]:
        hit = mx([0, x]) + max(0, y) - mx([0, x + y]) >= 1
        assert z.SolverFor("QF_LRA").check(z.Xor(hit, goal)) == z.unsat
    print("one-period cash comparisons universal equivalence passed")


if __name__ == "__main__":
    sparse()
    arbitrary()
    color()
