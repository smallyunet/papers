import numpy as np, pandas as pd, sys, json
from pathlib import Path
from prices import coins, folder, day

sys.path.insert(0, "..")
import pilot as old


def panel(which):
    early = which == "early"
    C = coins[: 8 if early else 5]
    V = (
        "binance bybit kucoin aster".split()
        + ("hl deribit" if early else "mexc bingx").split()
    )
    dates = (
        pd.date_range("2025-01-01", "2025-10-31")
        if early
        else pd.to_datetime(old.dates)
    )
    rates = np.full((len(dates), len(C), 6), np.nan)
    prices = np.full((len(dates) + 1, len(C), 6, 2), np.nan)
    start = int(dates[0].timestamp()) * 1000
    for j, c in enumerate(C):
        for i, v in enumerate(V):
            if early:
                path = Path("../deep/cache") / f"{v}_{c}.json"
                t, y = np.array(json.loads(path.read_text())).T
                h = (t - start) / 3600000
                hr = h.round().astype(int)
                for d in range(len(dates)):
                    ix = np.flatnonzero((hr - 1) // 24 == d)
                    if (
                        len(ix) != (24 if i >= 4 else 3)
                        or np.max(abs(hr[ix] - h[ix])) > 1 / 60
                    ):
                        continue
                    if np.all(np.diff(hr[ix]) == 24 // len(ix)):
                        rates[d, j, i] = y[ix].sum() * 1e4
            else:
                m = (old.assets == c) & (old.venues == v)
                assert m.sum() == 1
                rates[:, j, i] = old.r[m][0]
            data = json.loads((folder / f"{v}_{c}.json").read_text())
            for k in range(len(prices)):
                prices[k, j, i] = data.get(str(start + day * k), [np.nan, np.nan])
    return dates, C, V, rates.round(9), prices


if __name__ == "__main__":
    for name in ["early", "late"]:
        dates, C, V, r, p = panel(name)
        print(name, V, len(dates), np.isfinite(r).all((1, 2)).sum())
        print(np.isfinite(r).sum(0))
        for z in range(2):
            a = p[:, :, :, z]
            d = abs(a / np.nanmedian(a, axis=2, keepdims=True) - 1)
            print(
                z,
                np.isnan(d).sum(),
                np.nanpercentile(d, [50, 90, 99, 99.9, 100]),
                (d > 0.01).sum(),
            )
            for t, j, i in np.argwhere(d > 0.02)[:5]:
                print(dates[0] + pd.Timedelta(days=int(t)), C[j], V[i], a[t, j])
