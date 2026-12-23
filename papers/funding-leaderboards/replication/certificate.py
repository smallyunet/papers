"""Run inside the replication directory. --raw requires local inputs."""

import sys
import itertools as it
from pathlib import Path
import numpy as np
import pandas as pd
import networkx as nx


def solve(z, M=10, verify=False, ids=None, profile=None):
    if ids is None:
        ids = [np.arange(len(x)) + 100 * a for a, x in enumerate(z)]
    # list of vectors sorted high to low, gaps at equal values excluded
    scores = sorted(
        [
            (
                -float(x[i] - x[j]),
                -float(x[i]),
                float(x[j]),
                int(ids[a][i]),
                -int(ids[a][j]),
                a,
                i,
                -j,
            )
            for a, x in enumerate(z)
            for i, j in it.combinations(range(len(x)), 2)
            if x[i] > x[j]
        ]
    )
    latest = [[] for x in z]
    seen = [set() for x in z]
    results = []
    G = nx.Graph()
    for k, (w, _, _, _, _, a, i, negj) in enumerate(scores, 1):
        j = -negj
        seen[a].add((i, j))
        if verify:
            G.add_edge((a, i), (a, j), weight=int(round(-w * 1e8)))
        x = z[a]
        n = len(x)
        h = len(latest[a]) + 1
        if h <= n // 2 and all((b, n - h + b) in seen[a] for b in range(h)):
            latest[a].append(x[h - 1] - x[n - h])
        m = sorted(it.chain.from_iterable(latest), reverse=True)[:M]
        if len(m) < M:
            continue
        v = sum(m)
        u = sum(max(s, -w) for s in m)
        if not results and profile is not None:
            profile.extend(len(series) for series in latest if series)
            assert sum(profile) == M
            assert v + 1e-8 >= u * M / (M + sum(count // 2 for count in profile))
        if verify and not results:
            matching = nx.max_weight_matching(G, maxcardinality=True)
            assert (
                len(matching) == M
                and abs(sum(G[i][j]["weight"] for i, j in matching) * 1e-8 - v) < 1e-5
            )
        assert v + 1.0e-8 >= u * M / (M + M // 2)
        results.append((k, v / M, u / M))
        if u - v < 1e-10:
            break
    if not results:
        return []
    opt = results[-1][1]
    assert all(v <= opt + 1e-8 and u + 1e-8 >= opt for _, v, u in results)
    return results


def generate():
    base = Path(__file__).resolve().parent / "raw"
    if "--root" in sys.argv:
        base = Path(sys.argv[sys.argv.index("--root") + 1]).resolve()
    if (base / "pilot.py").exists():
        sys.path.insert(0, str(base))
    import pilot as p

    series = []
    allocation = []

    def add(label, day, z, ids=None):
        profile = []
        for k, v, u in solve(z, verify=True, ids=ids, profile=profile):
            series.append((label, str(day), k, v, u))
        if profile:
            increments = []
            for x in z:
                for j in range(1, len(x) // 2 + 1):
                    if min(x[:j] - x[-j:]) <= 0:
                        break
                    increments.append(x[j - 1] - x[-j])
            assert abs(sum(sorted(increments, reverse=True)[:10]) / 10 - v) < 1e-7
            allocation.append(
                (
                    label,
                    str(day),
                    ",".join(map(str, sorted(profile))),
                    10 / (10 + sum(count // 2 for count in profile)),
                )
            )

    groups = list(p.meta.groupby("asset").indices.values())
    for t, day in enumerate(p.dates[:-1]):
        x = p.r[:, t]
        for label, mask in [
            ("all", np.isfinite(x)),
            ("crypto", np.isfinite(x) & p.crypto),
        ]:
            ids = [g[mask[g]] for g in groups]
            ids = [g[np.lexsort((g, -x[g]))] for g in ids if len(g) > 1]
            add(label, day, [x[g] for g in ids], ids)
    import os

    old = os.getcwd()
    os.chdir(base / "deep")
    sys.path.insert(0, str(base / "deep"))
    from external import prepare

    r = prepare()[:, :, :6]
    os.chdir(old)
    for t in range(r.shape[1] - 1):
        if np.isfinite(r[:, t, :]).all():
            add(
                "api",
                np.datetime64("2025-01-01") + t,
                [np.sort(b)[::-1] for b in r[:, t, :]],
            )
    f = pd.DataFrame(series, columns=["panel", "date", "k", "v", "u"])
    f.to_csv("tables/certificates.csv", index=False)
    pd.DataFrame(allocation, columns=["panel", "date", "counts", "bound"]).to_csv(
        "tables/allocation.csv", index=False
    )
    check = (
        f[f.panel != "api"]
        .groupby(["panel", "date"])
        .agg(first=("k", "min"), best=("v", "max"), v0=("v", "first"))
    )
    orig = pd.read_csv(base / "deep/pooled.csv").dropna(subset=["depth"])
    orig["panel"] = np.where(orig.crypto, "crypto", "all")
    orig = orig.set_index(["panel", "day"]).sort_index()
    assert np.allclose(orig.depth, check["first"]) and np.allclose(
        orig.optimal, check.best
    )
    pref = pd.read_csv(base / "deep/prefix.csv")
    pref["panel"] = np.where(pref.crypto, "crypto", "all")
    assert np.allclose(pref.groupby(["panel", "day"]).attainable.first(), check.v0)
    print(
        "Cross-checked first feasible values and full optima against earlier implementation."
    )


def report():
    f = pd.read_csv("tables/certificates.csv")
    out = []
    for (label, date), g in f.groupby(["panel", "date"]):
        opt = g.v.iloc[-1]
        assert np.all(g.u + 1e-8 >= opt) and np.all(g.v / opt >= 2 / 3 - 1e-8)
        assert np.all(np.diff(g.v) > -1e-7)
        r = dict(
            panel=label,
            date=date,
            depth=g.k.iloc[0],
            exact=g.k[g.v + 1e-8 >= opt].iloc[0],
            first=g.v.iloc[0] / opt,
            guarantee=g.v.iloc[0] / g.u.iloc[0],
        )
        for a in [90, 95, 99, 100]:
            l = g[g.v + 1e-10 >= g.u * a / 100].iloc[0]
            r["k" + str(a)] = int(l.k)
            r["share" + str(a)] = l.v / opt
        out.append(r)
    d = pd.DataFrame(out)
    d.to_csv("summary.csv", index=False)
    for label, g in d.groupby("panel"):
        print(
            label,
            len(g),
            g[
                [
                    "depth",
                    "exact",
                    "first",
                    "guarantee",
                    "k90",
                    "k95",
                    "k99",
                    "k100",
                    "share95",
                    "share99",
                ]
            ]
            .agg(["mean", "min", "median", "max"])
            .round(5)
            .to_string(),
        )
        print(
            "extra95",
            (g.k95 - g.depth).median(),
            (g.depth == g.k95).mean(),
            (g.k95 <= 40).mean(),
            (g.k99 <= 40).mean(),
        )


if __name__ == "__main__":
    if "--raw" in sys.argv:
        generate()
    report()
