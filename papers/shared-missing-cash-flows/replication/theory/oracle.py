from sample import *
from single import flow


def aligned(rows):
    pat = rows[0][1]
    if not all(p == pat for w, p, z in rows):
        return None
    if len(set(u[2] for u in pat)) != 1:
        return None
    V = sorted({u[1] for u in pat})
    cuts = [0, *pat[0][2], 25]
    Z = np.stack([z for w, p, z in rows])
    # N x H x K venue shifts (identical incidence for all portfolios)
    X = np.stack([Z[:, V, s:t].max(2) for s, t in zip(cuts, cuts[1:])], axis=2)
    K = Z.max(2).sum(1) - Z[:, V, :].max(2).sum(1) - C
    B = np.stack([Z[:, :, s:t].sum(1).max(1) for s, t in zip(cuts, cuts[1:])], 1)
    return X, K, B


def impl(X, K, B):
    import operator

    X, K, B = map(np.asarray, (X, K, B))
    n, h, k = X.shape
    if not h or not k or K.shape != (n,) or B.shape != (n, k):
        raise ValueError("shape")
    if not n:
        return np.zeros((0, 0), bool)
    for a in (X, K, B):
        if a.dtype.kind not in "iuO":
            raise TypeError("integer inputs required")

    def bound(a):
        if a.dtype.kind == "O":
            return max(abs(operator.index(x)) for x in a.flat)
        return max(abs(int(a.min())), abs(int(a.max())))

    large = 8 * (h * bound(X) + bound(K) + bound(B) + 1)
    if 2 * large >= 2**63:
        from pair import free

        T = [(j,) * h for j in range(k)]
        R = list(zip(X, K, B))
        return np.array([[not free(T, p, q) for q in R] for p in R])
    X, K, B = [a.astype(np.int64, copy=False) for a in (X, K, B)]
    G = X.sum(1) + K[:, None] >= B
    gain = np.full((n, n), -(large), dtype=np.int64)
    cost = -gain
    for t in range(k):
        b = B[:, t]
        cost = np.minimum(
            cost, np.where(~G[None, :, t], b[:, None] - b[None, :], large)
        )
        a = X[:, :, t].sum(1)
        gain = np.maximum(
            gain, np.where(G[:, t, None], a[:, None] - a[None, :], -(large))
        )
    if h > 1 and k > 1:
        # best nondiagonal tuple by keeping common column or introducing first deviation
        off = -(large)
        for v in range(h):
            delta = X[:, None, v, :] - X[None, :, v, :]
            if v:
                largest = delta.argmax(2)
                m = delta.max(2)
                second = np.partition(delta, -2, axis=2)[:, :, -2]
                changed = (
                    old
                    + np.where(
                        np.arange(k) == largest[:, :, None],
                        second[:, :, None],
                        m[:, :, None],
                    )
                ).max(2)
                off = np.maximum(off + m, changed)
            old = delta if v == 0 else old + delta
        gain = np.maximum(gain, off)
    return (gain + K[:, None] - K[None, :]) <= cost


if __name__ == "__main__":
    import pickle

    for tag in ["two", "ten"]:
        for day, s, rows in pickle.load(open(tag + ".pkl", "rb")):
            if not rows:
                continue
            a = aligned(rows)
            if a is None:
                continue
            w = np.array([w for w, p, z in rows])
            inc = impl(*a)
            print(
                day,
                len(rows),
                sum(w[w > 0]),
                -sum(w[w < 0]),
                flow(-w, inc),
                flow(w, inc),
            )
