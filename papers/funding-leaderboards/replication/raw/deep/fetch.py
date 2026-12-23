import requests, time, concurrent.futures as cf, json
from pathlib import Path

base = Path("cache")
base.mkdir(exist_ok=True)
A = 1735689600000
B = 1761955200000
H = 3600000
coins = "BTC ETH SOL DOGE LTC XRP ADA LINK".split()


def collect(v):
    s = requests.Session()
    for coin in coins:
        F = base / (v + "_" + coin + ".json")
        if F.exists():
            continue
        data = {}
        start = A
        end = B
        page = 1

        def get(url, body=None):
            for trial in range(3):
                time.sleep((1.65 if v == "hl" else 0.27) + trial * 12)
                try:
                    res = (
                        s.post(url, json=body, timeout=18)
                        if body
                        else s.get(url, timeout=18)
                    )
                    res.raise_for_status()
                    return res.json()
                except requests.RequestException:
                    if trial >= 2:
                        raise

        for z in range(45):
            if v in ["binance", "aster"]:
                host = {"binance": "binance.com", "aster": "asterdex.com"}[v]
                f = get(
                    f"https://fapi.{host}/fapi/v1/fundingRate?symbol={coin}USDT&startTime={start}&endTime={B + 60000}&limit=1000"
                )
                rows = [(int(m["fundingTime"]), m["fundingRate"]) for m in f]
            if v == "bybit":
                f = get(
                    f"https://api.bybit.com/v5/market/funding/history?category=linear&symbol={coin}USDT&endTime={end + 60000 if z == 0 else end}&limit=200"
                )
                rows = [
                    (int(m["fundingRateTimestamp"]), m["fundingRate"])
                    for m in f["result"]["list"]
                ]
            if v == "htx":
                f = get(
                    f"https://api.hbdm.com/linear-swap-api/v1/swap_historical_funding_rate?contract_code={coin}-USDT&page_index={page}&page_size=100"
                )
                rows = [
                    (int(m["funding_time"]), m["realized_rate"] or m["funding_rate"])
                    for m in f["data"]["data"]
                ]
                if z == 0 and rows:
                    page = max(
                        2, int((max(t for t, _ in rows) - B) / (100 * 8 * H)) - 1
                    )
                else:
                    page += 1
            if v == "kucoin":
                sym = ("XBT" if coin == "BTC" else coin) + "USDTM"
                stop = min(start + 28 * 24 * H, B + 60000)
                f = get(
                    f"https://api-futures.kucoin.com/api/v1/contract/funding-rates?symbol={sym}&from={start}&to={stop}"
                )
                rows = [(int(m["timepoint"]), m["fundingRate"]) for m in f["data"]]
            if v == "hl":
                f = get(
                    "https://api.hyperliquid.xyz/info",
                    dict(
                        type="fundingHistory",
                        coin=coin,
                        startTime=start,
                        endTime=B + 60000,
                    ),
                )
                rows = [(int(m["time"]), m["fundingRate"]) for m in f]
            for t, p in rows:
                if A + 60000 < t <= B + 60000:
                    assert t not in data or data[t] == float(p)
                    data[t] = float(p)
            if v == "kucoin":
                if stop > B:
                    break
                start = stop
                continue
            if not rows:
                break
            if v in ["bybit", "htx"]:
                end = min(t for t, _ in rows) - 1
                if end < A:
                    break
            else:
                start = max(t for t, _ in rows) + 1
                if start > B:
                    break
        else:
            raise ValueError((v, coin, "pagination"))
        F.write_text(json.dumps(sorted(data.items())))
        print(v, coin, len(data), flush=True)


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(6) as e:
        tasks = [
            e.submit(collect, v)
            for v in ["binance", "bybit", "aster", "htx", "kucoin", "hl"]
        ]
        for task in tasks:
            if task.exception():
                print(task.exception())
