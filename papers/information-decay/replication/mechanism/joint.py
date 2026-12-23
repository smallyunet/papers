"""Additional exploratory stress test, using the same panels as rules.py."""
from rules import *
# Control for same-venue-pair spreads on other assets with actual settlement data.
# Compute the peer median before outcome filters, within the observable daily grid.
peer=np.full((2,4,len(grid)),np.nan)
for venue_index,v in enumerate(['binance','bybit']):
 cex=R[info.venue.values==v][:,idx]
 dex=R[info.venue.values=='hyperliquid'][:,idx]
 for k in range(4):
  others=np.delete(dex-cex,k,axis=0)
  valid=np.isfinite(others).sum(0)>=2
  peer[venue_index,k,valid]=np.nanmedian(others[:,valid],axis=0)
vi=(df.venue.values=='bybit').astype(int)
ai=pd.Index(info.asset.unique()).get_indexer(df.asset)
pos=np.searchsorted(dates,df.d.values-1)
x=peer[vi[:,None],ai[:,None],pos[:,None]+np.arange(-13,1)]
assert np.isfinite(x).all()
features=np.c_[slow,x[:,-1],x.mean(1),np.median(x,axis=1)]
r=[]
for kind in ['summary','seven']:
 def design(m):
  if kind=='summary':
   return np.c_[features,df[[m+str(j) for j in range(1,4)]].values]
  # Reconstruct lags directly on each consecutive complete pair-day series.
  parts=[]
  for coin in info.asset.unique():
   vq=pd.read_csv(archive.open('projectresearch_replication_v1.0/data/'+coin.lower()+'_funding.csv'))
   vq.index=pd.to_datetime(vq.time_ms,unit='ms').dt.floor('h')
   path=vq.premium.reindex(pd.date_range(grid[0],periods=len(grid)*24,freq='h')).values.reshape(-1,24)*1e4
   parts.append(F(path.reshape(-1,3,8).mean(2)).sum(1))
  dex=np.array(parts) if m=='pooled' else R[info.venue.values=='hyperliquid'][:,idx]
  cex=np.stack([R[info.venue.values==v][:,idx] for v in ['binance','bybit']])
  lags=(dex[None,:,:]-cex)[vi[:,None],ai[:,None],pos[:,None]-np.arange(7)]
  assert np.allclose(lags[:,0],df[m+'1'])
  return np.c_[features,lags]
 P0=design('pooled'); A0=design('actual')
 losses={}
 for h in [1,7,28]:
  y=df['actualy'+str(h)].values
  losses[h]=tuple(abs(y[test]-predict(x,y,d,months,28)) for x in [P0,A0])
 summarize(r,'rules','all',kind,dt,losses)
save(r,'joint.csv')
