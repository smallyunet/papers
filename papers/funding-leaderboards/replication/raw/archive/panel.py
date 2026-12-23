from audit import read,pd,np
from itertools import combinations
d=read()
assert not d.duplicated(['id','hour']).any() and d.lag.abs().max()<60000 and np.isfinite(d.bp).all()
d=d[d.category.isin(['crypto','unknown']) & (d.factor==1)&d.asset.ne('')].copy()
d=d[d.groupby(['venue','asset']).id.transform('nunique')==1].copy()
d['day']=(d.hour-1)//24
d['bit']=1<<((d.hour-1)%24).to_numpy()
g=d.groupby(['id','day']).agg(rate=('bp','sum'),mask=('bit','sum'))
masks={sum(1<<i for i in range(h-1,24,h)):h for h in [1,2,4,8]}
g['cad']=g['mask'].map(masks)
meta=d.drop_duplicates('id').set_index('id')
print(len(d),len(g),g.cad.value_counts(),g.cad.isna().sum())
R=g.rate.where(g.cad.notna()).unstack()
C=g.cad.unstack()
days=np.arange(R.columns.min(),R.columns.max()+1)
R=R.reindex(columns=days); C=C.reindex(columns=days)
out=[]
for asset,sub in meta.groupby('asset'):
 for i,j in combinations(sub.sort_values('venue').index,2):
  a,b=R.index.get_indexer([i,j])
  r=R.values[a]-R.values[b]
  ok=np.isfinite(r)
  if ok.sum()<21: continue
  t=np.flatnonzero(np.convolve(ok.astype(int),np.ones(21,int),'valid')==21)+13
  if not len(t):continue
  out.append((asset,a,b,t))
print(len(out),len(set(x[0] for x in out)),sum(len(x[-1]) for x in out))
ix=np.concatenate([np.column_stack([np.full(len(t),a),np.full(len(t),b),t]) for _,a,b,t in out])
info=meta.loc[R.index,['venue','asset','verified','category']].reset_index()
info.to_csv('markets.csv',index=False)
print(pd.Series(pd.to_datetime(days[ix[:,2]],unit='D')).dt.to_period('M').value_counts().sort_index())
np.savez_compressed('panel.npz',r=R.values,c=C.values,ix=ix,days=days)
