"""Lagged, trailing size estimates. Gross convention, common evaluation dates."""

import numpy as np, pandas as pd

f = pd.read_csv("review/replay.csv").query('complete and variant=="main"')


def tail(z):
    return np.sort(z)[: int(np.ceil(0.05 * len(z)))].mean()


res = []
second = []
for s, g in f.groupby("sample"):
    g = g.set_index("t")
    for window in (30, 60, 90):
        # At the open of t skip the outcome ending at that open.
        betas = (
            (g.two.rolling(window).std() / g.top.rolling(window).std())
            .shift(2)
            .clip(upper=1)
        )
        valid = betas.index[92:]
        x = (g.top * betas).loc[valid]
        y = g.two.loc[valid]
        assert x.notna().all()
        idx = valid[valid >= (g.index.min() + g.index.max() + 1) / 2]
        second.append(
            [
                s,
                window,
                len(idx),
                betas.loc[idx].mean(),
                y.loc[idx].mean() - x.loc[idx].mean(),
                tail(y.loc[idx]) - tail(x.loc[idx]),
            ]
        )
        res.append(
            [
                s,
                window,
                len(x),
                betas.loc[valid].mean(),
                x.mean(),
                y.mean(),
                x.std(ddof=0),
                y.std(ddof=0),
                tail(x),
                tail(y),
                y.mean() - x.mean(),
                tail(y) - tail(x),
            ]
        )
out = pd.DataFrame(
    res,
    columns="sample window n size scaled two sd_scaled sd_two tail_scaled tail_two delta tail_delta".split(),
)
out.to_csv("tables/rolling.csv", index=False)
print(out.round(4).to_string(index=False))

sec = pd.DataFrame(second, columns="sample window n size delta tail_delta".split())
sec.to_csv("tables/rolling_second.csv", index=False)
print(sec.round(4).to_string(index=False))
