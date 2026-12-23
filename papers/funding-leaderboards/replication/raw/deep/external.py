import json, numpy as np, pandas as pd, hashlib
from itertools import combinations
from fetch import A, B, base, H, coins

D = (B - A) // (24 * H)
venues = ["binance", "bybit", "htx", "kucoin", "aster", "hl", "deribit"]


def prepare():
    panel = np.full((len(coins), D, len(venues)), np.nan)
    counts = []
    for c, name in enumerate(coins):
        for a, v in enumerate(venues):
            path = base / f"{v}_{name}.json"
            if not path.exists():
                raise FileNotFoundError(path)
            arr = np.array(json.loads(path.read_text()))
            t = (arr[:, 0] - A) / H
            hr = np.rint(t).astype(int)
            assert len(set(hr)) == len(hr) and min(hr) > 0 and max(hr) <= D * 24
            for j in range(D):
                idx = np.where((hr - 1) // 24 == j)[0]
                if len(idx) != (24 if v in ("hl", "deribit") else 3):
                    continue
                if np.max(abs(hr[idx] - t[idx])) > 1 / 60:
                    continue
                if not np.all(np.diff(hr[idx]) == 24 // len(idx)):
                    continue
                panel[c, j, a] = round(arr[idx, 1].sum() * 1e4, 9)
            counts.append(
                [
                    name,
                    v,
                    len(t),
                    np.isfinite(panel[c, :, a]).sum(),
                    np.max(abs(hr - t)) * 3600,
                    hashlib.sha256(path.read_bytes()).hexdigest(),
                ]
            )
    pd.DataFrame(
        counts, columns="coin venue rows days max_seconds sha256".split()
    ).to_csv("inputs.csv", index=False)
    return panel


edges = np.array(list(combinations(range(6), 2)))
perfect = np.array(
    [u for u in combinations(range(15), 3) if len(set(edges[list(u)].flatten())) == 6]
)
assert len(perfect) == 15


def rank(x):
    a, b = edges.T
    p = np.round(x[a] - x[b], 9)
    u = np.where(p >= 0, a, b)
    v = np.where(p >= 0, b, a)
    order = np.lexsort((-v, u, x[v], -x[u], -abs(p)))
    return abs(p), np.sign(p), order


def detail(x, y):
    s, sign, ordr = rank(x)
    good = s[perfect].min(1) > 0
    if not good.any():
        return
    m = perfect[good]
    ranks = np.argsort(ordr) + 1
    depth = min(ranks[m].max(1))
    # infimum symmetric edgewise perturbation for a 3-matching in top 3 after up to h nonmatching deletions
    best = s[m].min(1)
    other = np.broadcast_to(s, (len(m), 15)).copy()
    other[np.arange(len(m))[:, None], m] = -np.inf
    other.sort(axis=1)
    critical = [max(0.0, min(other[:, -1 - h] - best) / 2) for h in (0, 1, 2, 3)]
    z = np.argsort(-x, kind="stable")
    delta = x[z[:3]] - x[z[3:]]
    assert min(delta) > 0 and abs(max(best) - min(delta)) < 1e-7
    g = ordr[:3]
    e = edges[g]
    a, b = e.T
    star = np.bincount(e.flatten()).max() == 3
    mult = np.bincount(e.flatten(), minlength=6)
    rand = sum(t * (t - 1) * (t - 2) for t in np.bincount(edges[s > 0].flatten()))
    h = sum(s > 0)
    rand /= h * (h - 1) * (h - 2)
    z3 = s[g].mean()
    dis = delta.mean()
    raw = np.mean((y[a] - y[b]) * sign[g])
    alt = np.mean(y[z[:3]] - y[z[3:]])
    out = dict(
        star=star,
        random=rand,
        tie=s[ordr[2]] == s[ordr[3]],
        depth=depth,
        cut6=depth <= 6,
        cut8=depth <= 8,
        share=dis / z3,
        signal=z3,
        raw=raw,
        alt=alt,
        scaled=raw * dis / z3,
        signal_alt=dis,
    )
    out.update({"eps" + str(h): w for h, w in enumerate(critical)})
    # Equal-asset sleeves, approximate nominal rebalancing per unit one-leg budget
    w = np.zeros(6)
    np.add.at(w, a, sign[g] / 3)
    np.add.at(w, b, -sign[g] / 3)
    wa = np.zeros(6)
    wa[z[:3]] = 1 / 3
    wa[z[3:]] = -1 / 3
    assert np.allclose(np.abs(w) * 3, mult)
    return out, w * dis / z3, wa


def run(panel):
    rows = []
    for variant in ["base", "noaster", "nohl", "delay", "three", "week"]:
        use = [
            a
            for a, v in enumerate(venues)
            if v != {"noaster": "aster", "nohl": "hl"}.get(variant, "deribit")
        ]
        lag = 2 if variant == "delay" else 1
        look = {"week": 7, "three": 3}.get(variant, 1)
        for c, name in enumerate(coins):
            r = panel[c][:, use]
            prev = None
            for t in range(look - 1, D - lag):
                x = r[t + 1 - look : t + 1].mean(0).round(9)
                if not np.isfinite(x).all():
                    continue
                z = detail(x, r[t + lag])
                if z is None:
                    continue
                out, w, wa = z
                if prev is not None and prev[0] == t - 1:
                    out["turn_scaled"] = sum(abs(w - prev[1]))
                    out["turn_alt"] = sum(abs(wa - prev[2]))
                prev = (t, w, wa)
                rows.append(dict(variant=variant, t=t, coin=name, **out))
    f = pd.DataFrame(rows)
    f.to_csv("observations.csv.gz", index=False)
    return f


def measure(df):
    rng = np.random.default_rng(741)
    out = []
    for label, g in df.groupby("variant"):
        groups = [("all", g)]
        if label == "base":
            groups += [
                ("previous4", g[g.coin.isin(coins[:4])]),
                ("new4", g[g.coin.isin(coins[4:])]),
                ("strict", g[~g.tie]),
                ("early", g[g.t < 151]),
                ("late", g[g.t >= 151]),
            ]
            groups += [(c, g[g.coin == c]) for c in coins]
        for part, q in groups:
            p = q.dropna(subset=["raw", "alt"]).copy()
            if p.empty:
                continue
            p["extra_turn"] = p.turn_alt - p.turn_scaled
            p["gain"] = p.alt - p.scaled
            p["gain1"] = p.gain - p.extra_turn
            p["gain5"] = p.gain - 5 * p.extra_turn
            day = p.groupby("t").mean(numeric_only=True)
            z = q.groupby("t").mean(numeric_only=True)
            record = dict(
                variant=label,
                part=part,
                n=len(q),
                matched=len(p),
                dates=len(day),
                assets=p.coin.nunique(),
            )
            for col in [
                "star",
                "random",
                "tie",
                "depth",
                "cut6",
                "cut8",
                "share",
                "signal",
                "signal_alt",
            ]:
                record[col] = z[col].mean()
            for col in ["eps0", "eps1", "eps2", "eps3", "depth"]:
                record["med_" + col] = q[col].median()
            record["fragile01"] = (q.eps0 <= 0.1).mean()
            for col in ["raw", "alt", "scaled", "gain", "extra_turn", "gain1", "gain5"]:
                record[col] = day[col].mean()
            for col in ["raw", "alt", "scaled"]:
                record["sd_" + col] = day[col].std(ddof=0)
                record["loss_" + col] = (day[col] < 0).mean()
            for b in [7, 14, 28] if label == "base" and part == "all" else [14]:
                dates = np.arange(q.t.min(), q.t.max() + 1)
                ix = (
                    rng.integers(
                        len(dates), size=(4000, int(np.ceil(len(dates) / b)), 1)
                    )
                    + np.arange(b)
                ) % len(dates)
                ix = ix.reshape(4000, -1)[:, : len(dates)]
                for c, v in [
                    ("star", z.star),
                    ("gain", day.gain),
                    ("gain1", day.gain1),
                    ("sd", day.alt),
                    ("depth", z.depth),
                ]:
                    a = v.reindex(dates).values[ix]
                    stat = (
                        np.nanmean(a, axis=1)
                        if c != "sd"
                        else np.nanstd(a, axis=1)
                        - np.nanstd(day.scaled.reindex(dates).values[ix], axis=1)
                    )
                    record[f"{c}_lo{b}"], record[f"{c}_hi{b}"] = np.nanpercentile(
                        stat, [2.5, 97.5]
                    )
            out.append(record)
    tab = pd.DataFrame(out)
    tab.to_csv("external.csv", index=False, float_format="%.8g")
    print(
        tab[
            "variant part n matched assets star random med_depth med_eps0 raw scaled alt gain gain_lo14 gain_hi14 sd_scaled sd_alt gain1".split()
        ]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    measure(run(prepare()))
