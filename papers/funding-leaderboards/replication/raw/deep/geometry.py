from math import comb
import csv


def tri(q):
    return q * (q + 1) // 2


def cost(k, q):
    assert k >= tri(q) and q >= 1
    t, r = divmod(k - tri(q), q)
    return (
        q * (q + 1) * (2 * q + 1) // 3 + q * t * (2 * q + t + 1) + 2 * r * (q + t + 1)
    )


def enumerate_n(n):
    # ascending rate indices j=0...n-1, incoming prefix length p[j] of strictly lower markets
    def gen(p, x):
        j = len(p)
        if j == n:
            yield p, x
            return
        for v in range(p[-1], j + 1):
            lower = max(x[-1], x[v - 1] + 1 if v else x[-1])
            upper = x[v] + 1 if v < j else lower + 2
            assert lower < upper
            yield from gen(p + [v], x + [(lower + upper) / 2])

    return gen([0], [0.0])


def exact_matching(E):
    L = {0}
    for a, b in E:
        m = (1 << a) + (1 << b)
        L.update([v | m for v in L if not v & m])
    return max(bin(v).count("1") for v in L) // 2


def check():
    table = {}
    counts = []
    for n in range(2, 12):
        total = 0
        over = 0
        for p, x in enumerate_n(n):
            total += 1
            k = sum(p)
            if not k:
                continue
            e = [(a, b) for b in range(n) for a in range(p[b])]
            assert e == [(a, b) for b in range(n) for a in range(b) if x[b] - x[a] > 1]
            cols = [sum(u > j for u in p) for j in range(n)]
            R = min(i + b for i, b in enumerate(p[::-1]))
            diag = [0] * n
            for a, b in e:
                diag[n - b + a] += 1
            assert R == max(diag)
            q = min(R, n // 2)
            if n <= 9:
                assert q == exact_matching(e)
            G = sum((a + b) ** 2 for a, b in zip(p, cols))
            N = sum((a - b) ** 2 for a, b in zip(p, cols))
            C = sum(a * b for a, b in zip(p, cols))
            L = cost(k, R)
            assert (G + N) == 4 * sum(i * t for i, t in enumerate(diag))
            assert G - 2 * C >= L and G - N == 4 * C
            key = (n, k, q, R)
            row = table.setdefault(key, [0, G, G, N, N, G - 2 * C, L])
            row[0] += 1
            row[1] = min(row[1], G)
            row[2] = max(row[2], G)
            row[3] = min(row[3], N)
            row[4] = max(row[4], N)
            row[5] = min(row[5], G - 2 * C)
        assert total == comb(2 * n, n) // (n + 1)
        counts.append(total)
    with open("frontier.csv", "w") as f:
        w = csv.writer(f)
        w.writerow(
            "n k matching rook shapes gross_min gross_max net_min net_max role_min bound".split()
        )
        for key, row in sorted(table.items()):
            assert row[-1] == row[-2]
            w.writerow([*key, *row])
    print("shapes", sum(counts), "n<=9", sum(counts[:8]), "cells", len(table))


if __name__ == "__main__":
    check()
