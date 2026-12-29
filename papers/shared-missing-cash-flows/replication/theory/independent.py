"""Independent certificates by complete signature enumeration and dual packing, no SMT."""

import random, itertools as it
from collections import Counter
import numpy as np
import pair, oracle, twin


def specs(m, h):
    for groups in it.combinations_with_replacement(range(1, 1 << (m - 1)), h):
        yield [
            tuple((g & ((1 << j) - 1)).bit_count() for g in groups) for j in range(m)
        ]


def dual(T, s, p, dem):
    # Only constraints that can survive restriction to the two retained labels.
    b = []
    for u, n in zip(T, dem):
        if n <= 0 or any(k not in (a, z) for k, a, z in zip(u, p, s)):
            continue
        mask = sum(1 << v for v, (k, z) in enumerate(zip(u, s)) if k != z)
        if not mask:
            return None
        b.append((mask, n))
    return max(
        [0]
        + [n for _, n in b]
        + [i + j for (L, i), (R, j) in it.combinations(b, 2) if not L & R]
    )


def explicit(T, I, J, full=False):
    A, q, B = I
    X, r, Y = J
    sig = list(it.product(*[range(len(x)) for x in X]))
    val = lambda a, s: sum(x[k] for x, k in zip(a, s))
    free = real = False
    idx = pair.Index(T)
    for s in sig:
        g = val(A, s) - val(X, s)
        ds = [b - q - val(X, u) - g for b, u in zip(B, T)]
        for p, b, y in zip(T, B, Y):
            R = y - r - val(X, p)
            if R <= 0:
                continue
            if val(A, s) + q - val(X, s) - r > max(
                bt for bt, pt in zip(B, T) if pt == p
            ) - y and all(d <= 0 for u, d in zip(T, ds) if s == u):
                free = True
            d = dual(T, s, p, ds)
            if d is not None and d < R:
                real = True
            if full:
                active = [
                    j
                    for j, u in enumerate(T)
                    if all(k == z or k == a for k, a, z in zip(u, p, s))
                ]
                d0 = idx.cover(s, p, active, ds, 0, R)
                assert (d0 is not None) == (d is not None and d < R)
                if d0 is not None:
                    assert sum(d0) == d
    x = idx.solve(I, J)
    assert real == (x is not None) and free == pair.free(T, I, J) and (not real or free)
    if x is not None:
        for j, row in enumerate((I, J)):
            V, c, M = row
            assert (
                max(val(V, u) + val(x, u) for u in sig) + c
                >= max(b + val(x, u) for b, u in zip(M, T))
            ) == (j == 0)
    return real, free


def checkboxes():
    boxes = words = n = 0
    for h, m in [(2, 5), (3, 4), (4, 4), (5, 3)]:
        for T in specs(m, h):
            idx = pair.Index(T)
            n += 1
            for t, B in idx.boxes.items():
                universe = set(it.product(*idx.dom))
                for dom, active, F in B:
                    boxes += 1
                    for s in it.product(*dom):
                        words += 1
                        universe.remove(s)
                        assert active == [
                            j
                            for j, u in enumerate(T)
                            if all(a == b or a == c for a, b, c in zip(u, t, s))
                        ]
                assert not universe
    print("partition checks", n, boxes, words, flush=True)


def randompairs():
    rng = random.Random(7079)
    counts = Counter()
    for h, m in [(1, 6), (2, 6), (3, 5), (4, 5), (5, 4), (6, 3)]:
        for trial in range(350):
            cuts = [rng.randrange(1, 1 << (m - 1)) for _ in range(h)]
            if trial % 4 == 0:
                cuts = [cuts[0]] * h
            T = [
                tuple((g & ((1 << j) - 1)).bit_count() for g in cuts) for j in range(m)
            ]

            def row():
                X = [[rng.randint(-2, 2) for _ in range(k + 1)] for k in T[-1]]
                return (
                    X,
                    rng.randint(-4, 1),
                    [
                        sum(col[k] for col, k in zip(X, u)) - rng.randint(0, 4)
                        for u in T
                    ],
                )

            i, j = row(), row()
            if trial % 7 == 0:
                j = (i[0], j[1], j[2])
            r, f = explicit(T, i, j, trial < 35)
            counts[r, f] += 1
            if len(set(cuts)) == 1:
                assert r == f, (T, i, j, r, f)
                U = list(dict.fromkeys(T))
                b = [
                    [max(b for u, b in zip(T, y[2]) if u == z) for z in U]
                    for y in (i, j)
                ]
                inc = oracle.impl(
                    np.array([i[0], j[0]]), np.array([i[1], j[1]]), np.array(b)
                )
                assert inc[0, 1] != r
    print("complete dual vs two trees", counts, flush=True)


def test_sync_and_async():
    # All set partitions, including recurrent labels. Use raw paths at each time, not collapsed X and B.
    def rgs(m, p=(0,)):
        if len(p) == m:
            if max(p):
                yield p
        else:
            for k in range(max(p) + 2):
                yield from rgs(m, p + (k,))

    n = 0
    for h, m in [(2, 5), (3, 4), (4, 4), (5, 3)]:
        for blocks in it.combinations_with_replacement(rgs(m), h):
            T = list(zip(*blocks))
            if len(set(blocks)) == 1:
                continue
            a, b = next(
                (u, v)
                for u, v in it.combinations(T, 2)
                if u != v and any(k == l for k, l in zip(u, v))
            )
            w = next(v for v in range(h) if a[v] == b[v])
            k = sum(i != j for i, j in zip(a, b))
            I = [[int(a[v] != b[v] and u[v] == b[v]) for u in T] for v in range(h)] + [
                [0 if u in (a, b) else -h for u in T]
            ]
            J = [[(1 - k) * int(v == w and u == a) for u in T] for v in range(h)] + [
                [0 if u == a else -k for u in T]
            ]

            def sums(M):
                X = [
                    [
                        max(c[i] for i, z in enumerate(p) if z == j)
                        for j in range(max(p) + 1)
                    ]
                    for c, p in zip(M, blocks)
                ]
                return X, max(M[-1]) - k, list(map(sum, zip(*M)))

            def lifted(M):
                X, q, B = sums(M)
                sep = max(
                    q + sum(c[z] for z, c in zip(s, X)) - int(s == b) * k
                    for s in it.product(*[range(len(y)) for y in X])
                )
                return sep >= max(y - k * int(u == b) for u, y in zip(T, B))

            assert lifted(I) and not lifted(J)
            assert all(all(x == 0 for x in col) for col in sums(J)[0])
            n += 1
    print("raw-path necessity lifted witnesses including recurrences", n, flush=True)


def brute_scan():
    rng = random.Random(4166)
    count = 0
    for _ in range(460):
        n = rng.randrange(1, 10)
        D = [tuple(rng.randrange(-2, 3) for _ in range(6)) for i in range(n)]
        w = [rng.randrange(-4, 5) for i in range(n)]
        # integer-intercept triangle cells, including diagonals, sample at thirds.
        x, y = np.meshgrid(np.arange(-30, 31), np.arange(-30, 31))
        S = sum(
            v
            * (
                np.maximum.reduce([x * 0 + 3 * a, 3 * b + x, 3 * c + y, 3 * d + x + y])
                >= np.maximum(3 * e, 3 * f + x + y)
            )
            for v, (a, b, c, d, e, f) in zip(w, D)
        )
        for box in (None, (-2, 1, -1, 2), (0, 0, -2, 1), (1, 1, 1, 1)):
            sub = (
                S
                if not box
                else S[
                    (x >= box[0] * 3)
                    & (x <= box[1] * 3)
                    & (y >= box[2] * 3)
                    & (y <= box[3] * 3)
                ]
            )
            expected = (int(sub.min()), int(sub.max()))
            assert twin.exact(w, D, box) == expected
            L = 10**26
            assert twin.exact(
                [v * L for v in w],
                [[c * L for c in p] for p in D],
                None if not box else tuple(L * z for z in box),
            ) == tuple(t * L for t in expected)
            count += 2
    print("third-grid vs axis sweep", count, flush=True)


def edges():
    T = [(0,), (0,), (1,)]
    I = ([[0, 0]], -1, [0, -1, -1])
    J = ([[0, 0]], -1, [-1, 0, -1])
    assert not pair.free(T, I, J) and pair.Index(T).solve(I, J) is None
    for w in (-1000000001, 1000000001):
        assert twin.exact([w], [[0] * 6]) == (w, w)
    assert twin.exact([], []) == (0, 0)
    for m in [1, 10**16, 10**40]:
        assert oracle.impl(
            np.zeros((2, 2, 1), int), np.array([-1, -1]), np.zeros((2, 1), int)
        ).all()
        assert oracle.impl(
            np.zeros((2, 1, 2), int),
            np.array([-1, -1]),
            np.array([[0, 0], [2 * m, 2 * m]]),
        ).all()
    assert pair.Index([(0,) * 1050, (1,) * 1050]).boxes
    print("numeric guards, one block and depth 1050 passed", flush=True)


if __name__ == "__main__":
    edges()
    test_sync_and_async()
    checkboxes()
    randompairs()
    brute_scan()
