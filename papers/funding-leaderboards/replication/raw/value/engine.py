from panel import panel, np, pd
from itertools import combinations
from collections import Counter


def select(x, mode, slots=10, quota=2):
    C = len(x)
    M = slots if mode == "pool" else (2 if x.shape[1] <= 5 else 3)
    U = [
        (
            abs(z[i] - z[j]),
            (a, i) if z[i] > z[j] else (a, j),
            (a, j) if z[i] > z[j] else (a, i),
        )
        for a, z in enumerate(x)
        for i, j in combinations(range(x.shape[1]), 2)
        if z[i] != z[j]
    ]
    U.sort(key=lambda e: (-round(e[0], 9), -x[e[1]], e[1], -e[2][1]))
    W = np.zeros((5, C, x.shape[1]))
    for k in range(C) if mode == "sleeves" else [-1]:
        g = [e for e in U if k < 0 or e[1][0] == k]
        z = np.zeros_like(W)
        for l, cap in enumerate([M, quota, 1]):
            m = Counter()
            j = 0
            for _, a, b in g:
                if max(m[a], m[b]) >= cap:
                    continue
                m.update([a, b])
                z[l][a] += 1 / M
                z[l][b] -= 1 / M
                j += 1
                if j == M:
                    break
            if j < M and l == 2:
                gains = []
                for a in [k] if k >= 0 else range(C):
                    order = np.argsort(-x[a], kind="stable")
                    for h in range(1, len(order) // 2 + 1):
                        if min(x[a, order[:h]] - x[a, order[-h:]]) <= 0:
                            break
                        gains.append((x[a, order[h - 1]] - x[a, order[-h]], a, h))
                if len(gains) >= M:
                    z[l] = 0
                    for _, a, h in sorted(gains, key=lambda g: (-g[0], g[1], g[2]))[:M]:
                        order = np.argsort(-x[a], kind="stable")
                        z[l, a, order[h - 1]] += 1 / M
                        z[l, a, order[-h]] -= 1 / M
                    j = M
            if j < M:
                break
        if j < M:
            continue
        z[3] = z[0] * abs(z[2]).max() / abs(z[0]).max()
        z[4] = z[0] * (z[2] * x).sum() / (z[0] * x).sum()
        W += z / (C if k >= 0 else 1)
    assert np.allclose(W.sum(2), 0) and abs(W).sum((1, 2)).max() < 2.0000001
    return W


labels = ["top", "cap2", "disjoint", "same_max", "same_signal"]


def run(name, data, mode, variant, quota=2):
    dates, C, V, r, p = data
    lag = 1 if variant != "immediate" else 0
    look = 3 if variant == "3day" else 1
    if variant == "common":
        r = r[:, :5]
        p = p[:, :5]
        C = C[:5]
    if variant == "core":
        r = r[:, :5, :4]
        p = p[:, :5, :4]
    if variant == "liquid":
        r = r[:, :5, [0, 1, 2, 4]]
        p = p[:, :5, [0, 1, 2, 4]]
    if variant == "four":
        r = r[:, :, :4]
        p = p[:, :, :4]
    if variant == "noaster":
        r = np.delete(r, 3, axis=2)
        p = np.delete(p, 3, axis=2)
    smooth = {"ladder3": 3, "ladder7": 7}.get(variant, 1)
    out = []
    prev = None
    history = {}
    for t in range(look + lag, len(r)):
        x = r[t - lag - look : t - lag].mean(0)
        y = r[t]
        a, b = (
            p[t : t + 2, :, :, 0] if variant != "close" else p[t - 1 : t + 1, :, :, 1]
        )
        if not np.isfinite(x).all():
            continue
        history[t] = select(
            x, mode, {"pool3": 3, "pool4": 4, "pool5": 5}.get(variant, 10), quota
        )
        if t < look + lag + smooth - 1 or not np.isfinite([y, a, b]).all():
            continue
        w = sum(history.get(t - j, 0) for j in range(smooth)) / smooth
        if abs(w[0]).sum() == 0:
            continue
        if (
            variant == "no_outlier"
            and max(
                abs(
                    np.r_[a, b] / np.median(np.r_[a, b], axis=1, keepdims=True) - 1
                ).flat
            )
            > 0.005
        ):
            continue
        price = np.median(a, axis=1, keepdims=True)
        qty = w / price
        f = (w * y).sum((1, 2))
        basis = (qty * (a - b)).sum((1, 2)) * 10000
        assert (
            np.max(
                abs(
                    basis
                    - ((a - b - (a - b).mean(1, keepdims=True)) * qty).sum((1, 2)) * 1e4
                )
            )
            < 1e-7
        )
        opp = abs(w).sum((1, 2)) / 2
        if prev is None or prev + 1 < t:
            old = np.zeros_like(qty)
        turn = (abs(qty - old) * a).sum((1, 2))
        end = (abs(qty) * b).sum((1, 2))
        for i, key in enumerate(labels):
            out.append(
                dict(
                    sample=name,
                    mode=mode,
                    variant=variant,
                    date=dates[t],
                    t=t,
                    rule=key,
                    signal=(x * w[i]).sum(),
                    fund=f[i],
                    basis=basis[i],
                    gross=f[i] + basis[i],
                    turn=turn[i],
                    end=end[i],
                    maxleg=abs(w[i]).max(),
                    venue=abs(w[i]).sum(0).max(),
                    exposure=opp[i],
                )
            )
        prev = t
        old = qty
    frame = pd.DataFrame(out)
    frame["turn"] += frame.end.where(
        frame.groupby("rule").t.shift(-1).ne(frame.t + 1), 0
    )
    return frame


if __name__ == "__main__":
    tabs = []
    for name in ["early", "late"]:
        data = panel(name)
        for mode in ["sleeves", "pool"]:
            for variant in [
                "main",
                "close",
                "immediate",
                "3day",
                "no_outlier",
                "common",
                "ladder3",
                "ladder7",
                "noaster",
                "four",
                "liquid",
                "core",
                "pool3",
                "pool4",
                "pool5",
            ]:
                if variant.startswith("pool") and mode != "pool":
                    continue
                if variant == "common" and name == "late":
                    continue
                tabs.append(run(name, data, mode, variant))
    f = pd.concat(tabs)
    f.to_csv("daily.csv.gz", index=False)
    print(
        f[f.variant == "main"]
        .groupby(["sample", "mode", "rule"])[
            ["signal", "fund", "basis", "gross", "turn", "maxleg", "venue", "exposure"]
        ]
        .mean()
        .round(3)
    )
