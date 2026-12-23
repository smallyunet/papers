import numpy as np, pandas as pd

f = pd.read_csv("daily.csv.gz")
rng = np.random.default_rng(755)
allres = []
thresholds = []
held = []
stats = []


def ES(z):
    k = int(np.ceil(z.shape[-1] * 0.05))
    return np.partition(z, k - 1, axis=-1)[..., :k].mean(axis=-1)


def metrics(y):
    return [
        np.mean(y, axis=-1),
        np.std(y, axis=-1),
        ES(y),
        np.mean(y < 0, axis=-1),
        np.sqrt(np.mean(np.minimum(y, 0) ** 2, axis=-1)),
    ]


keys = "avg sd tail5 negative downside".split()
for (sample, mode, variant), g in f.groupby(["sample", "mode", "variant"]):
    tags = dict(sample=sample, mode=mode, variant=variant)
    groups = {k: v.set_index("t").sort_index() for k, v in g.groupby("rule")}
    top = groups["top"]
    alt = groups["disjoint"]
    n = len(top)
    assert all(np.array_equal(h.index, top.index) for h in groups.values())
    # Paired resampling by circular calendar blocks, retaining all observed days in selected blocks.
    dates = np.arange(top.index.min(), top.index.max() + 1)
    for rule, z in groups.items():
        for fee in [0, 0.1, 0.25, 0.5, 1, 2, 5]:
            y = z.gross - fee * z.turn
            allres.append(
                dict(
                    **tags,
                    rule=rule,
                    n=n,
                    fee=fee,
                    **z[
                        [
                            "signal",
                            "fund",
                            "basis",
                            "turn",
                            "maxleg",
                            "venue",
                            "exposure",
                        ]
                    ].mean(),
                    **dict(zip(keys, metrics(y.to_numpy()))),
                    worst=min(y),
                    breakeven=z.gross.mean() / z.turn.mean(),
                )
            )
    if variant != "main":
        continue
    for k in [7, 14, 28]:
        # fixed number of usable rows per resample via sequences of actual calendar blocks
        blocks = (
            rng.integers(len(dates), size=(2400, 2 * ((len(dates) + k - 1) // k), 1))
            + np.arange(k)
        ) % len(dates)
        a = top.index.get_indexer(dates[blocks.reshape(-1)])
        a = a.reshape(len(blocks), -1)
        ix = np.array([row[row >= 0][:n] for row in a if (row >= 0).sum() >= n])
        for fee in [0, 0.25, 1]:
            for peer in ["top", "same_max", "same_signal", "cap2"]:
                b = groups[peer]
                y = (alt.gross - fee * alt.turn).values
                x = (b.gross - fee * b.turn).values
                for key, ab, bb, ai, bi in zip(
                    keys, metrics(y), metrics(x), metrics(y[ix]), metrics(x[ix])
                ):
                    lo, hi = np.percentile(ai - bi, [2.5, 97.5])
                    stats.append(
                        dict(
                            **tags,
                            peer=peer,
                            fee=fee,
                            block=k,
                            metric=key,
                            diff=ab - bb,
                            lo=lo,
                            hi=hi,
                        )
                    )
    for peer in ["top", "cap2", "same_max", "same_signal"]:
        b = groups[peer]
        loss = (b.gross - alt.gross).mean()
        turn = (b.turn - alt.turn).mean()
        leg = (b.maxleg - alt.maxleg).mean()
        venue = (b.venue - alt.venue).mean()
        thresholds.append(
            dict(
                **tags,
                peer=peer,
                gross_sacrifice=loss,
                saved_turnover=turn,
                fee_indifferent=loss / turn if abs(turn) > 1e-10 else np.nan,
                leg_reduction=leg,
                venue_reduction=venue,
                stress_indifferent=loss / leg if leg > 1e-10 else np.nan,
            )
        )
    for fee in [0, 0.25, 1]:
        train = top.index < (top.index.min() + top.index.max() + 1) / 2
        y = alt.gross - fee * alt.turn
        x = top.gross - fee * top.turn
        ratio = min(1, y[train].std() / x[train].std())
        for rule, z in [("disjoint", y), ("lower_top", ratio * x), ("top", x)]:
            held.append(
                dict(
                    **tags,
                    fee=fee,
                    ratio=ratio,
                    rule=rule,
                    n=sum(~train),
                    **dict(zip(keys, metrics(z[~train].values))),
                )
            )
for name, data in [
    ("results", allres),
    ("intervals", stats),
    ("threshold", thresholds),
    ("holdout", held),
]:
    pd.DataFrame(data).to_csv(name + ".csv", index=False, float_format="%.9g")
