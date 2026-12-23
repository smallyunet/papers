from common import *
import zipfile,hashlib
assert hashlib.md5(Path('../lau.zip').read_bytes()).hexdigest()=='349a2ffd5922859338a3ba59fbcb40df'
archive=zipfile.ZipFile('../lau.zip')
hold='hold' in sys.argv
p=np.load('../external/panel.npz')
R=p['r'];days=p['days']
info=pd.read_csv('../external/markets.csv')
def F(x):return x+np.clip(1-x,-5,5)
frames=[];audit=[];jensen=[]
end='2026-06-16' if hold else '2025-11-13'
grid=pd.date_range('2024-01-01',end,freq='D')
if hold:
 import os
 os.makedirs('hold',exist_ok=True)
 os.chdir('hold')
 days=grid.values.astype('datetime64[D]').astype(int)
 R=np.full((len(info),len(grid)),np.nan)
 for j,row in info.iterrows():
  if row.venue=='hyperliquid':continue
  f=pd.read_csv(archive.open('projectresearch_replication_v1.0/data/'+row.asset.lower()+'_'+row.venue+'_funding.csv'))
  R[j]=f.set_index(pd.to_datetime(f.date)).rate.reindex(grid).values*1e4
dates=grid.values.astype('datetime64[D]').astype(int)
idx=np.searchsorted(days,dates)
assert np.array_equal(days[idx],dates)
for i in np.flatnonzero(info.venue=='hyperliquid'):
 asset=info.asset[i]
 q=pd.read_csv(archive.open('projectresearch_replication_v1.0/data/'+asset.lower()+'_funding.csv'))
 q.index=pd.to_datetime(q.time_ms,unit='ms').dt.floor('h')
 q=q.loc['2024':end]
 assert q.index.is_unique
 err=abs(F(q.premium*1e4)/8-q.funding_rate*1e4)
 assert err.max()<1e-5 and np.isfinite(err).all()
 P=q.premium.reindex(pd.date_range(grid[0],periods=24*len(grid),freq='h')).values.reshape(-1,24)*1e4
 pooled=F(P.reshape(-1,3,8).mean(2)).sum(1)
 if hold:
  g=q.groupby(q.index.floor('D')).funding_rate
  R[i]=g.sum().where(g.size()==24).reindex(grid).values*1e4
 actual=R[i,idx];linear=P.sum(1)/8
 paths={}
 for size in [1,2,4,8]:
  z=P.reshape(-1,24//size,size)
  upper=np.maximum(z-6,0).mean(2)-np.maximum(z.mean(2)-6,0)
  lower=np.maximum(-4-z,0).mean(2)-np.maximum(-4-z.mean(2),0)
  wedge=(upper-lower).sum(1)*size/8
  paths[str(size)+'h']=F(z.mean(2)).sum(1)*size/8
  assert np.nanmax(abs(F(P).sum(1)/8-paths[str(size)+'h']-wedge))<1e-9
  clean=np.isfinite(wedge)
  jensen.append(dict(asset=asset,size=size,days=clean.sum(),upper=upper[clean].sum(1).mean()*size/8,lower=lower[clean].sum(1).mean()*size/8,mean_abs=abs(wedge[clean]).mean(),nonzero=(abs(wedge[clean])>1e-8).mean()))
 # Averaging in the linear region must commute exactly.
 assert np.nanmax(abs(P.reshape(-1,3,8).mean(2).sum(1)-linear))<1e-10
 assert np.nanmax(abs(F(P).sum(1)/8-actual))<.00024
 audit.append(dict(asset=asset,hours=len(q),max_error=err.max(),flat_share=(q.funding_rate==.0000125).mean(),avg_abs_pool=np.nanmean(abs(actual-pooled)),avg_abs_linear=np.nanmean(abs(actual-linear)),mean_pool=np.nanmean(actual-pooled),mean_linear=np.nanmean(actual-linear)))
 for j in np.flatnonzero((info.asset==asset)&(info.venue!='hyperliquid')):
  cen=R[j,idx];valid=np.isfinite(cen+pooled+linear+actual)
  t=np.flatnonzero(np.convolve(valid.astype(int),np.ones(42,int),'valid')==42)+13
  age=np.cumsum(valid)
  t=t[age[t]>=60]
  data=dict(d=dates[t]+1,asset=asset,venue=info.venue[j])
  for name,hl in [('actual',actual),('pooled',pooled),('linear',linear),*paths.items()]:
   spread=pd.Series(np.where(valid,hl-cen,np.nan))
   data[name+'0']=spread.expanding().median().values[t]
   data[name+'1']=spread.values[t]
   data[name+'2']=spread.rolling(14).mean().values[t]
   data[name+'3']=spread.rolling(14).median().values[t]
   for h in [1,7,28]:data[name+'y'+str(h)]=spread.values[t+h]
  frames.append(pd.DataFrame(data))
pd.DataFrame(jensen).to_csv("dispersion.csv",index=False)
pd.DataFrame(audit).to_csv('formula_audit.csv',index=False)
df=pd.concat(frames,ignore_index=True)
months=np.arange('2024-07','2025-11',dtype='datetime64[M]').astype('datetime64[D]').astype(int)
if hold:months=np.array([D('2025-11-14')])
d=df.d.values; test=d>=months[0];dt=d[test]
print('dates',len(np.unique(dt)),len(dt),'missing',np.ptp(dt)+1-len(np.unique(dt)))
rows=[];diff={}
for name in ['actual','pooled','linear']:
 X=df[[name+str(j) for j in range(4)]].values
 losses={}
 for h in (1,7,28):
  y=df[name+'y'+str(h)].values
  losses[h]=tuple(abs(y[test]-predict(X[:,:k],y,d,months,28)) for k in [1,4])
 for subset,mask in [('all',np.ones(len(dt),bool)),('binance',df.venue.values[test]=='binance'),('bybit',df.venue.values[test]=='bybit')]:
  summarize(rows,'rules',subset,name,dt[mask],{h:(u[mask],v[mask]) for h,(u,v) in losses.items()})
 diff[name]={h:u-v for h,(u,v) in losses.items()}
for name in ['pooled','linear']:
 summarize(rows,'rules','all','actual_minus_'+name,dt,{h:(diff['actual'][h],diff[name][h]) for h in (1,7,28)})
out=pd.DataFrame(rows)
out.loc[out.contrast.str.contains('minus'),'gain']=np.nan
save(out.to_dict('records'),'rules.csv')
# Predict one common observed target. Test pooling information loss and wedge.
fixed=[];L={}
A=df[['actual'+str(j) for j in range(1,4)]].values
B=df[['pooled'+str(j) for j in range(1,4)]].values
slow=df[['actual0']].values
for h in (1,7,28):
 y=df['actualy'+str(h)].values
 L[h]={k:abs(y[test]-predict(X,y,d,months,28)) for k,X in [('actual',np.c_[slow,A]),('pooled',np.c_[slow,B]),('joint',np.c_[slow,B,A-B])]}
for u,v in [('pooled','actual'),('pooled','joint'),('actual','joint')]:
 for subset,mask in [('all',np.ones(len(dt),bool)),('binance',df.venue.values[test]=='binance'),('bybit',df.venue.values[test]=='bybit')]:
  summarize(fixed,'fixed',subset,u+'_'+v,dt[mask],{h:(l[u][mask],l[v][mask]) for h,l in L.items()})
save(fixed,'fixed.csv')
dose=[]
for size in ['1h','2h','4h','8h']:
 X=np.c_[slow,df[[size+str(j) for j in range(1,4)]].values]
 losses={}
 for h in (1,7,28):
  y=df['actualy'+str(h)].values
  losses[h]=(abs(y[test]-predict(X,y,d,months,28)),L[h]['actual'])
 for tag,k in [('all',np.ones(len(dt),bool)),('2024',dt<D('2025-01-01')),('2025',(dt>=D('2025-01-01'))&(dt<D('2026-01-01'))),('2026',dt>=D('2026-01-01'))]+[('omit_'+coin,df.asset.values[test]!=coin) for coin in info.asset.unique()]:
  if not k.any():continue
  summarize(dose,'dose',tag,size,dt[k],{h:(u[k],v[k]) for h,(u,v) in losses.items()})
save(dose,'dose.csv')

if hold:
 h1=out[(out.subset=='all')&(out.contrast=='actual_minus_pooled')&(out.h=='1-7')]
 hh=pd.DataFrame(fixed)
 h2=hh[(hh.subset=='all')&(hh.contrast=='pooled_actual')&hh.h.isin(['1','1-7'])]
 hdf=pd.concat([h1,h2]).sort_values('p28')
 hdf['family_p']=np.minimum(1,np.maximum.accumulate(hdf.p28.values*[3,2,1]))
 hdf.to_csv('locked.csv',index=False)
