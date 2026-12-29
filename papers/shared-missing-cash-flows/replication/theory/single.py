import numpy as np, pickle
from sample import C
from scipy.sparse.csgraph import maximum_flow
from scipy.sparse import csr_matrix


def single(rows):
    W = np.array([w for w, p, z in rows])
    Z = np.stack([z for w, p, z in rows])
    pat = rows[0][1]
    _, v, b = pat[0]
    assert all(p == pat for w, p, z in rows) and len(pat) == 1
    cuts = [0, *b, 25]
    A = Z[:, v, :] + (Z.max(2).sum(1) - Z[:, v, :].max(1) - C)[:, None]
    B = Z.sum(1)
    a = np.stack([A[:, i:j].max(1) for i, j in zip(cuts, cuts[1:])], axis=1)
    b = np.stack([B[:, i:j].max(1) for i, j in zip(cuts, cuts[1:])], axis=1)
    # for equal coefficient profiles up to a common additive constant, merge into one score
    _, ix, inv = np.unique(
        np.vstack([a, b]) - a[0], axis=1, return_index=True, return_inverse=True
    )
    return W, a[:, ix], b[:, ix], ix, inv.reshape(-1), a[0]


def conflict(a, b):
    G = a >= b
    # row i can win, row j can lose iff some g,b have positive slack
    can = np.zeros((len(a), len(a)), bool)
    for g in range(a.shape[1]):
        for t in range(a.shape[1]):
            val = a[:, g] - b[:, t]
            can |= G[:, g, None] & (~G[None, :, t]) & (val[:, None] > val[None, :])
    return ~can


def flow(W, inc):
    from operator import index

    w = [index(x) for x in W]
    if not w:
        return 0
    if 1 + sum(map(abs, w)) > 2**31 - 1:
        from largeflow import exact_large

        return exact_large(w, inc)
    W = np.asarray(w, dtype=np.int64)
    n = len(W)
    m = np.zeros((n + 2, n + 2), np.int64)
    m[n, :n] = np.maximum(W, 0)
    m[:n, n + 1] = np.maximum(-W, 0)
    m[:n, :n] = inc * (abs(W).sum() + 1)
    f = maximum_flow(csr_matrix(m), n, n + 1)
    return f.flow_value


if __name__ == "__main__":
    for tag in ["two", "ten"]:
        for day, s, rows in pickle.load(open(tag + ".pkl", "rb")):
            if not rows or len(set(p for w, p, z in rows)) > 1 or len(rows[0][1]) != 1:
                continue
            w, a, b, *_ = single(rows)
            inc = conflict(a, b)
            print(
                day,
                len(w),
                a.shape[1],
                (a >= b).sum(1).min(),
                (a >= b).sum(1).max(),
                sum(abs(w)),
                sum(w > 0),
                sum(w < 0),
                flow(-w, inc),
                flow(w, inc),
            )
