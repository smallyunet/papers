from fetch import requests, time, json, A, B, H, base, coins

for coin in coins:
    p = base / f"deribit_{coin}.json"
    if p.exists():
        continue
    data = {}
    for start in range(A, B, 24 * H * 14):
        time.sleep(0.35)
        stop = min(B, start + 24 * H * 14)
        chunk = base / f"{coin}.{start}.part"
        if chunk.exists():
            data.update({int(k): u for k, u in json.loads(chunk.read_text()).items()})
            continue
        print(coin, start, flush=True)
        x = requests.get(
            "https://www.deribit.com/api/v2/public/get_funding_rate_history",
            params={
                "instrument_name": coin + "_USDC-PERPETUAL",
                "start_timestamp": start,
                "end_timestamp": stop,
            },
            timeout=45,
        )
        if x.status_code == 400:
            print(coin, x.text[:160])
            break
        x.raise_for_status()
        chunk.write_text(
            json.dumps(
                {
                    m["timestamp"]: m["interest_1h"]
                    for m in x.json()["result"]
                    if A < m["timestamp"] <= B
                }
            )
        )
        for m in x.json()["result"]:
            t = m["timestamp"]
            y = m["interest_1h"]
            assert data.get(t, y) == y
            if A < t <= B:
                data[t] = y
    if data:
        p.write_text(json.dumps(sorted(data.items())))
    print(coin, len(data), flush=True)
