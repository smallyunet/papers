"""Independent extremal check. Enumerate boundary assignments and solve graph matchings."""

from inventory import envelope, match, combinations
from itertools import combinations_with_replacement, product


def exhaustive(x, n, t):
    z = n - len(x)
    R = max(x) if x else t
    L = R - t
    U = t
    best = [0]
    for hidden in product([L, U], repeat=z):
        y = list(x) + list(hidden)
        # With slack, hidden ties can be separated by vanishing perturbations.
        # At a singleton there is no perturbation freedom.
        edges = [
            (i, j, abs(y[i] - y[j]))
            for i, j in combinations(range(n), 2)
            if y[i] != y[j] or (j >= len(x) and L < U)
        ]
        for h, w in enumerate(match(edges)):
            if h == len(best):
                best.append(w)
            best[h] = max(best[h], w)
    return best


def verify(x, n, t):
    a = exhaustive(x, n, t)
    b = envelope(x, n, t)
    assert a == [sum(b[:h]) for h in range(len(b) + 1)], (x, n, t, a, b)
    return len(a) - 1


cases = tests = pin = slack = 0
for n in range(2, 9):
    tests += verify([], n, 3)
    cases += 1
    for a in combinations_with_replacement(range(5), n):
        if a[0] != 0 or not a[-1]:
            continue
        E = sorted(
            (a[i] - a[j], -a[j], -j, i)
            for i, j in combinations(range(n), 2)
            if a[i] != a[j]
        )
        seen = set()
        for w, _, j, i in E:
            seen.update([i, -j])
            tests += verify([a[h] for h in seen], n, -w)
            cases += 1
            if len(seen) < n:
                pin += a[-1] == -2 * w
                slack += a[-1] < -2 * w
print(
    "asset prefixes incl. empty fixtures",
    cases,
    "positive cardinalities",
    tests,
    "forced hidden",
    pin,
    "free hidden",
    slack,
)
