import requests,concurrent.futures as cf
urls=['https://fapi.binance.com/fapi/v1/klines?symbol=BTCUSDT&interval=1d&startTime=1735689600000&limit=500','https://fapi.asterdex.com/fapi/v1/klines?symbol=BTCUSDT&interval=1d&startTime=1735689600000&limit=500','https://api.bybit.com/v5/market/kline?category=linear&symbol=BTCUSDT&interval=D&start=1735689600000&end=1761955200000&limit=500','https://api-futures.kucoin.com/api/v1/kline/query?symbol=XBTUSDTM&granularity=1440&from=1735689600000&to=1761955200000','https://api.hbdm.com/linear-swap-ex/market/history/kline?contract_code=BTC-USDT&period=1day&size=1000','https://api.hbdm.com/linear-swap-ex/market/history/kline?contract_code=BTC-USDT&period=4hour&from=1735689600&to=1738281600&size=200','https://api.hyperliquid.xyz/info','https://www.deribit.com/api/v2/public/get_tradingview_chart_data?instrument_name=BTC_USDC-PERPETUAL&start_timestamp=1735689600000&end_timestamp=1761955200000&resolution=1D']
def probe(u):
 try:
  v=requests.get(u,timeout=15) if 'hyperliquid' not in u else requests.post(u,json={'type':'candleSnapshot','req':{'coin':'BTC','interval':'1d','startTime':1735689600000,'endTime':1761955200000}},timeout=20)
  print(urls.index(u),v.status_code,len(v.content),v.text[:165],v.text[-85:],flush=True)
 except Exception as e:print(e)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(6) as e:list(e.map(probe,urls))
