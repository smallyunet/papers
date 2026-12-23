import requests, json, time, concurrent.futures as cf
from pathlib import Path
from probe import urls

folder = Path("prices")
folder.mkdir(exist_ok=True)
day = 86400000
coins = "BTC ETH SOL DOGE XRP LTC ADA LINK".split()
venues = "binance bybit kucoin aster hl deribit mexc bingx".split()


def get(v):
    s = requests.Session()
    for c in coins[: 5 if v in ["mexc", "bingx"] else 8]:
        path = folder / f"{v}_{c}.json"
        if path.exists():
            continue
        start = 1735689600000 if v not in ["mexc", "bingx"] else 1763078400000
        end = (
            1761955200000
            if v in ["hl", "deribit"] or c not in coins[:5]
            else 1797984000000
        )
        data = {}
        for a in range(
            start, end + day, {"kucoin": 190, "deribit": 30}.get(v, 450) * day
        ):
            b = min(end, a + ({"kucoin": 190, "deribit": 30}.get(v, 450) - 1) * day)
            url = dict(
                binance=urls[0],
                aster=urls[1],
                bybit=urls[2],
                kucoin=urls[3],
                hl=urls[6],
                deribit=urls[7].replace("1D", "60"),
                mexc="https://contract.mexc.com/api/v1/contract/kline/BTC_USDT?interval=Day1&start=1763078400&end=1797984000",
                bingx="https://open-api.bingx.com/openApi/swap/v3/quote/klines?symbol=BTC-USDT&interval=1d&limit=500&startTime=1763078400000",
            )[v]
            url = (
                url.replace("XBT", ("XBT" if c == "BTC" else c))
                .replace("BTC", c)
                .replace("1735689600000", str(a))
                .replace("1761955200000", str(b + day - 1))
            )
            for k in range(3):
                try:
                    time.sleep((1.3 if v == "hl" else 0.35) + k * 3)
                    res = (
                        s.post(
                            url,
                            json={
                                "type": "candleSnapshot",
                                "req": {
                                    "coin": c,
                                    "interval": "1d",
                                    "startTime": a,
                                    "endTime": b + day - 1,
                                },
                            },
                            timeout=18,
                        )
                        if v == "hl"
                        else s.get(url, timeout=18)
                    )
                    res.raise_for_status()
                    x = res.json()
                    if v in ("binance", "aster", "kucoin", "bybit"):
                        batch = [
                            (int(t[0]), t[1], t[4])
                            for t in (
                                x
                                if v in ["aster", "binance"]
                                else x["data"]
                                if v == "kucoin"
                                else x["result"]["list"]
                            )
                        ]
                    if v == "mexc":
                        g = x["data"]
                        batch = [
                            (t * 1000, o, z)
                            for t, o, z in zip(g["time"], g["open"], g["close"])
                        ]
                    if v == "bingx":
                        batch = [
                            (int(t["time"]), t["open"], t["close"]) for t in x["data"]
                        ]
                    if v == "hl":
                        batch = [(t["t"], t["o"], t["c"]) for t in x]
                    if v == "deribit":
                        g = x["result"]
                        close = dict(zip(g["ticks"], g["close"]))
                        batch = [
                            (t, o, close[t + 23 * 3600000])
                            for t, o in zip(g["ticks"], g["open"])
                            if t % day == 0 and t + 23 * 3600000 in close
                        ]
                    for t, o, z in batch:
                        if a <= t <= b:
                            assert t % day == 0 and float(o) > 0 and float(z) > 0
                            data[t] = [float(o), float(z)]
                    break
                except Exception as e:
                    if k == 2:
                        print(v, c, repr(e), flush=True)
                        raise
        path.write_text(json.dumps(data, sort_keys=True))
        print(v, c, len(data), (end - start) // day + 1, flush=True)


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(6) as e:
        jobs = [e.submit(get, v) for v in venues]
        for job in jobs:
            job.result()
