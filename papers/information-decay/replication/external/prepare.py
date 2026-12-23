import pandas as pd,numpy as np,zipfile,hashlib,itertools
raw=open('../lau.zip','rb').read()
assert hashlib.md5(raw).hexdigest()=='349a2ffd5922859338a3ba59fbcb40df'
z=zipfile.ZipFile('../lau.zip')
grid=pd.date_range('2023-05-13','2025-11-13')
def load(name):return pd.read_csv(z.open('projectresearch_replication_v1.0/data/'+name+'_funding.csv'))
rows=[];info=[];ix=[]
for coin in ['btc','eth','sol','doge']:
 start=len(rows)
 for venue in ['binance','bybit','hyperliquid']:
  if venue=='hyperliquid':
   df=load(coin)
   g=df.groupby(pd.to_datetime(df.time_ms,unit='ms').dt.floor('D')).funding_rate
   rate=g.sum().where(g.size().isin([3,24]))
   print(coin,g.size().value_counts().to_dict())
  else:
   df=load(coin+'_'+venue)
   rate=df.set_index(pd.to_datetime(df.date)).rate
  assert rate.index.is_unique
  rows.append(rate.reindex(grid).values*1e4)
  info.append([venue,coin.upper(),'crypto'])
 for a,b in itertools.combinations(range(start,start+3),2):
  ok=np.isfinite(rows[a]-rows[b])
  ts=np.flatnonzero(np.convolve(ok.astype(int),np.ones(21,int),'valid')==21)+13
  ix.extend((a,b,t) for t in ts)
pd.DataFrame(info,columns=['venue','asset','category']).to_csv('markets.csv',index=False)
np.savez('panel.npz',ix=np.array(ix),days=grid.values.astype('datetime64[D]').astype(int),r=rows,c=np.zeros_like(rows))
