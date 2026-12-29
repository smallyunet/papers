"""Integer exact pair oracle for interval partitions. Each row is (X,q,B).
X[v][label] is the known block maximum, q is unaffected peaks minus threshold,
B[t] includes all known payments. Time signatures may repeat.
"""

from itertools import product


def profiles(T):
    return [set(p) for p in zip(*T)]


def signatures(cuts, end):
    from bisect import bisect_right

    return [tuple(bisect_right(b, t) for b in cuts) for t in range(end)]


def cells(T, t, side, domains):
    """Disjoint boxes indexed by the longest matched prefix on one side."""
    h = len(domains)
    order = sorted(
        range(h),
        key=lambda v: next((j for j, u in enumerate(side) if u[v] != t[v]), len(side)),
    )
    tree = {}
    for u in side:
        node = tree
        for v in order:
            if u[v] == t[v]:
                break
            node = node.setdefault(u[v], {})

    boxes = []
    stack = [(tree, domains, 0)]
    while stack:
        node, box, k = stack.pop()
        if not node:
            boxes.append(box)
            continue
        v = order[k]
        miss = domains[v] - node.keys()
        if miss:
            b = box.copy()
            b[v] = miss
            boxes.append(b)
        for a, sub in reversed(list(node.items())):
            b = box.copy()
            b[v] = {a}
            stack.append((sub, b, k + 1))
    return boxes


class Index:
    def __init__(self, T):
        self.T = T
        self.dom = profiles(T)
        self.h = len(self.dom)
        assert all(d == set(range(len(d))) for d in self.dom)
        for col in zip(*T):
            assert len(set(col)) == 1 + sum(x != y for x, y in zip(col, col[1:]))
        self.boxes = {}
        for i, t in enumerate(T):
            if t in self.boxes:
                continue
            a = cells(T, t, T[:i][::-1], self.dom)
            b = cells(T, t, T[i + 1 :], self.dom)
            boxes = []
            for left, right in product(a, b):
                box = [x & y for x, y in zip(left, right)]
                if not all(box):
                    continue
                # Only coordinates outside F can vary in any compatible pooled term.
                s = tuple(next(iter(x)) for x in box)
                active = [
                    j
                    for j, u in enumerate(T)
                    if all(k == r or k == z for k, r, z in zip(u, t, s))
                ]
                fixed = {v for j in active for v, k in enumerate(T[j]) if k != t[v]}
                assert all(len(box[v]) == 1 for v in fixed)
                F = tuple(v for v in range(self.h) if v not in fixed)
                boxes.append((box, active, F))
            self.boxes[t] = boxes

    def candidates(self, t, d):
        for box, active, F in self.boxes[t]:
            s = [max(x, key=lambda l: d[v][l]) for v, x in enumerate(box)]
            yield s, active
            if all(s[v] == t[v] for v in F):
                alt = max(
                    (
                        (d[v][k] - d[v][t[v]], v, k)
                        for v in F
                        for k in box[v]
                        if k != t[v]
                    ),
                    default=None,
                )
                if alt:
                    _, v, k = alt
                    s = s.copy()
                    s[v] = k
                    yield s, active
            elif all(t[v] in box[v] for v in F):
                s = s.copy()
                for v in F:
                    s[v] = t[v]
                yield s, active

    def solve(self, I, J):
        I, J = integers(I), integers(J)
        A, q, B = I
        X, r, Y = J
        d = [[a - x for a, x in zip(av, xv)] for av, xv in zip(A, X)]
        loss = [sum(x[k] for x, k in zip(X, t)) for t in self.T]
        costs = [b - q - l for b, l in zip(B, loss)]
        top = sum(max(v) for v in d)
        for i, t in enumerate(self.T):
            budget = Y[i] - r - loss[i]
            if budget <= 0 or costs[i] - top >= budget:
                continue
            for s, active in self.candidates(t, d):
                gain = sum(col[k] for col, k in zip(d, s))
                if costs[i] - gain >= budget:
                    continue
                delta = self.cover(s, t, active, costs, gain, budget)
                if delta is not None:
                    # Force all incompatible pooled terms below the hit witness.
                    M = max([0] + [c - gain for c in costs]) + 1
                    return [
                        [
                            -x - (0 if k == s[v] else delta[v] if k == t[v] else M)
                            for k, x in enumerate(col)
                        ]
                        for v, col in enumerate(X)
                    ]
        return None

    def cover(self, s, t, active, costs, gain, budget):
        # Greedy interval multicover. Coordinates may carry arbitrarily many units.
        delta = [0] * self.h
        end = [max(j for j in active if self.T[j][v] == t[v]) for v in range(self.h)]
        for j in active:
            u = self.T[j]
            need = costs[j] - gain
            if need <= 0:
                continue
            allowed = [v for v in range(self.h) if t[v] != s[v] and u[v] == t[v]]
            if not allowed:
                return None
            need -= sum(delta[v] for v in allowed)
            if need > 0:
                if need >= budget:
                    return None
                budget -= need
                delta[max(allowed, key=lambda v: end[v])] += need
        return delta


def event(T, row, x):
    row = integers(row)
    A, q, B = row
    return q + sum(max(a + b for a, b in zip(av, xv)) for av, xv in zip(A, x)) >= max(
        b + sum(col[k] for col, k in zip(x, t)) for b, t in zip(B, T)
    )


def free(T, I, J):
    I, J = integers(I), integers(J)
    A, q, B = I
    X, r, Y = J
    # A repeated signature has only one free variable. Collapse each row separately.
    pooled_i, pooled_j = {}, {}
    for t, b, y in zip(T, B, Y):
        pooled_i[t] = max(b, pooled_i.get(t, b))
        pooled_j[t] = max(y, pooled_j.get(t, y))
    T = list(pooled_i)
    B = [pooled_i[t] for t in T]
    Y = [pooled_j[t] for t in T]
    right = min(
        (
            b - y
            for t, b, y in zip(T, B, Y)
            if y > r + sum(col[k] for col, k in zip(X, t))
        ),
        default=None,
    )
    if right is None:
        return False
    # Retain the top |T|+1 separable scores. Only a pooled word can be ineligible.
    from heapq import nlargest

    best = [(q - r, ())]
    for av, xv in zip(A, X):
        best = nlargest(
            len(T) + 1,
            (
                (g + a - x, s + (k,))
                for g, s in best
                for k, (a, x) in enumerate(zip(av, xv))
            ),
        )
    banned = {t for t, b in zip(T, B) if b > q + sum(col[k] for col, k in zip(A, t))}
    return any(g > right and s not in banned for g, s in best)


def integers(row):
    from operator import index

    A, q, B = row
    return [list(map(index, v)) for v in A], index(q), list(map(index, B))
