"""Exact endpoints over two free final payments. Input columns A00,A10,A01,A11,B00,B11."""

import numpy as np


def exact(w, D, box=None):
    from operator import index

    w = [index(x) for x in w]
    rows = [tuple(map(index, row)) for row in D]
    if len(w) != len(rows) or any(len(r) != 6 for r in rows):
        raise ValueError("shape")
    if box is not None:
        box = tuple(map(index, box))
        if len(box) != 4 or box[0] > box[1] or box[2] > box[3]:
            raise ValueError("empty or malformed box")
    if not w:
        return 0, 0
    size = max(abs(x) for r in rows for x in r)
    if box:
        size = max(size, *map(abs, box))
    if 64 * (size + 1) >= 2**63 or 4 * sum(map(abs, w)) >= 2**63:
        return big(w, rows, box)
    w = np.asarray(w, dtype=np.int64)
    D = np.asarray(rows, dtype=np.int64)
    l, h = scan(w, D, box)
    s, t = scan(
        w, D[:, [0, 2, 1, 3, 4, 5]], None if box is None else (*box[2:], *box[:2])
    )
    return min(l, s), max(h, t)


def scan(w, D, box):
    a, b, c, d, e, f = D.T
    # x,y doubled: twice every critical x, plus representatives for the open cells
    u = np.r_[e - b, c - f]
    if box:
        xl, xh, yl, yh = box
        u = np.r_[u, xl, xh]
    xs = np.unique(np.r_[2 * u, 2 * u - 1, 2 * u + 1])
    if box:
        xs = xs[(xs >= 2 * xl) & (xs <= 2 * xh)]
    lo = sum(abs(int(i)) for i in w)
    hi = -lo
    for start in range(0, len(xs), 2048):
        X = xs[start : start + 2048, None]
        left = np.maximum(2 * a, 2 * b + X)
        right = np.maximum(2 * c, 2 * d + X)
        bad0 = left < 2 * e
        bad1 = right < 2 * f + X
        # starts included, ends included. Use another factor of two on y to expose open gaps.
        up = bad0 & ~bad1
        down = ~bad0 & bad1
        cut = np.where(up, 2 * (2 * e - right), 2 * (left - 2 * f - X) + 1)
        jump = (up.astype(int) - down) * w
        base = (~bad0) @ w
        if box:
            base += np.where(cut <= 4 * yl, jump, 0).sum(1)
            jump = np.where((cut > 4 * yl) & (cut <= 4 * yh), jump, 0)
        ix = cut.argsort(1, kind="mergesort")
        run = np.take_along_axis(jump, ix, 1).cumsum(1) + base[:, None]
        last = np.take_along_axis(cut, ix, 1)
        keep = np.c_[last[:, 1:] != last[:, :-1], np.ones(len(last), bool)]
        lo = min(lo, run[keep].min(), base.min())
        hi = max(hi, run[keep].max(), base.max())
    return int(lo), int(hi)


def big(w, rows, box):
    # Python integer version. Coordinates here are scaled by four.
    ans = []
    for axis in range(2):
        L = {z for a, b, c, d, e, f in rows for z in (4 * (e - b), 4 * (c - f))}
        if box:
            l, r, m, n = map(lambda x: 4 * x, box)
            L.update((l, r))
        for x in {z + dx for z in L for dx in (-2, 0, 2)}:
            if box and not l <= x <= r:
                continue
            cuts = {}
            score = 0
            for (a, b, c, d, e, f), wt in zip(rows, w):
                A = max(4 * a, 4 * b + x)
                B = max(4 * c, 4 * d + x)
                if A >= 4 * e:
                    score += wt
                if (A >= 4 * e) == (B >= 4 * f + x):
                    continue
                y, jump = (4 * e - B, wt) if A < 4 * e else (A - 4 * f - x + 1, -wt)
                cuts[y] = cuts.get(y, 0) + jump
            if box:
                score += sum(j for y, j in cuts.items() if y <= m)
            bot = top = score
            for y in sorted(cuts):
                if box and not m < y <= n:
                    continue
                score += cuts[y]
                bot = min(bot, score)
                top = max(top, score)
            ans.append((bot, top))
        rows = [(a, c, b, d, e, f) for a, b, c, d, e, f in rows]
        if box:
            box = box[2:] + box[:2]
    return min(x for x, y in ans), max(y for x, y in ans)
