"""Regression cases for proofs. Small graph endpoint reduction checked by direct symbolic comparisons."""

from verify import *


def edge():
    T = [(0, 0, 0), (1, 1, 0), (1, 1, 1)]
    I = ([[0, 1], [0, 1], [0, 0]], -1, [0, 2, -1])
    J = ([[0, 0]] * 3, -1, [0, -1, -1])
    x = [[0, -3], [0, 0], [0, -3]]
    assert event(T, I, x) and not event(T, J, x)
    assert check(T, *make(T)) == (False, True)
    print("Failed unit-bonus extension and repaired example checked.")


def sidon(v, n):
    return 4 * ((2 * n * n + 1) * v + v * v)


def clique():
    n = 4
    edges = list(combinations(range(1, n + 1), 2))
    count = 0
    for flags in product([0, 1], repeat=len(edges)):
        E = [e for e, f in zip(edges, flags) if f]
        codes = [sidon(i, n) for i in range(1, n + 1)]
        edgecodes = [sidon(i, n) + sidon(j, n) for i, j in E]
        k = 3
        ok = any(
            all(e in E for e in combinations(S, 2))
            for S in combinations(range(1, n + 1), k)
        )
        x = z3.Reals("x y z")
        for miss in [False, True]:
            rows = []
            for f, targets in [(v, codes) for v in x] + [
                (a + b, edgecodes) for a, b in combinations(x, 2)
            ]:
                for t in targets:
                    rows.extend([f >= t + int(miss), f <= t - int(miss)])
            s = z3.SolverFor("QF_LRA")
            s.add(
                z3.PbGe(
                    [(z3.Not(a) if miss else a, 1) for a in rows], len(rows) // 2 + 6
                )
            )
            ans = s.check()
            assert ans != z3.unknown and (ans == z3.sat) == ok
            count += 1
    print("Clique threshold reductions verified", count)


if __name__ == "__main__":
    edge()
    clique()
