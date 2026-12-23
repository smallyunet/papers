"""Separate implementation of later-period comparisons. No imports from forecasting code."""
import numpy as np, pandas as pd, zipfile, hashlib
from pathlib import Path
from scipy.optimize import linprog
from scipy.stats import norm
assert hashlib.md5(Path('../lau.zip').read_bytes()).hexdigest()=='349a2ffd5922859338a3ba59fbcb40df'
z=zipfile.ZipFile('../lau.zip')
def source(stem):return pd.read_csv(z.open('projectresearch_replication_v1.0/data/'+stem+'_funding.csv'))
start=pd.Timestamp('2024-01-01'); end=pd.Timestamp('2026-06-16'); split=pd.Timestamp('2025-11-14')
calendar=pd.date_range(start,end)
frames=[]
for coin in ('btc','eth','sol','doge'):
 q=source(coin)
 q.index=pd.to_datetime(q.time_ms,unit='ms').dt.floor('h')
 q=q.loc[start:'2026-06-16']
 assert q.index.is_unique
 def pay(v):return 1+(v-6).clip(lower=0)-(-4-v).clip(lower=0)
 np.testing.assert_allclose(pay(q.premium*1e4)/8,q.funding_rate*1e4,atol=5.01e-7)
 obs=(q.funding_rate*1e4).resample('D').sum(min_count=24)
 pooled=pay((q.premium*1e4).resample('8h').sum(min_count=8)/8).resample('D').sum(min_count=3)
 for exchange in ['binance','bybit']:
  g=source(coin+'_'+exchange)
  fee=g.set_index(pd.to_datetime(g.date)).rate.reindex(calendar)*1e4
  actual=obs-fee; synthetic=pooled-fee
  f=pd.DataFrame(index=calendar)
  for tag,x in [('a',actual),('p',synthetic)]:
   f[tag+'0']=x.expanding(60).median().shift(1)
   f[tag+'1']=x.shift(1)
   f[tag+'2']=x.rolling(14).mean().shift(1)
   f[tag+'3']=x.rolling(14).median().shift(1)
   for h in [1,7]:f[tag+'y'+str(h)]=x.shift(1-h)
  f['complete']=actual.rolling(28).count().shift(-27)==28
  for key in list(f):
   if key[-1] in '0123' and 'y' not in key:f[key+'delay']=f[key].shift(1)
  frames.append(f)
# Use the same evaluation dates across the delayed and undelayed models.
frames=pd.concat(frames)
def fit(X,y):
 # Dual of the weighted absolute loss problem. Balanced dates in this sample.
 sol=linprog(y,A_eq=X.T,b_eq=np.zeros(X.shape[1]),bounds=(-1.,1.),method='highs-ds')
 assert sol.success
 beta=sol.eqlin.marginals
 assert abs(abs(X@beta-y).sum()+sol.fun)<1e-5
 return beta
rows=[];scores=[]
for shift in ['','delay']:
 data=frames.loc[frames.complete].dropna(subset=[k+shift for k in ['a0','a2','p0','p2']])
 assert data.groupby(level=0).size().eq(8).all()
 tr=data.index+pd.Timedelta(days=28)<split;te=data.index>=split
 assert data.index[te].nunique()==188
 losses={}
 for h in [1,7]:
  for name,feature,target,slow in [('actual','a','a','a'),('pooled','p','p','p'),('pooled_fixed','p','a','a'),('base','', 'a','a'),('base_pool','','p','p')]:
   cols=[slow+'0']+[feature+str(k) for k in [1,2,3] if feature]
   X=data[[s+shift for s in cols]].values
   y=data[target+'y'+str(h)].values
   pred=X[te]@fit(X[tr],y[tr])
   losses[name,h]=pd.Series(abs(pred-y[te]),index=data.index[te]).groupby(level=0).mean()
 fixed={h:losses['pooled_fixed',h]-losses['actual',h] for h in [1,7]}
 changed={h:losses['base',h]-losses['actual',h]-losses['base_pool',h]+losses['pooled',h] for h in [1,7]}
 for name,s in [('day1',fixed[1]),('difference',fixed[1]-fixed[7]),('payment',changed[1]-changed[7])]:
  x=s.values-s.mean();n=len(x)
  if not shift:
   ref=pd.read_csv('../mechanism/hold/locked.csv')
   row=ref[(ref.contrast==('actual_minus_pooled' if name=='payment' else 'pooled_actual')) & (ref.h==('1' if name=='day1' else '1-7'))]
   assert len(row)==1 and abs(s.mean()-row.bp.item())<.0001
  for k in [7,28,56]:
   variance=x@x+2*sum((1-j/(k+1))*(x[j:]@x[:-j]) for j in range(1,k+1))
   se=np.sqrt(variance)/n
   rows.append([shift or 'original',name,k,s.mean(),s.mean()-1.96*se,s.mean()+1.96*se,2*norm.sf(abs(s.mean()/se))])
  scores.append(s.rename((shift or 'original')+'_'+name))
pd.concat(scores,axis=1).to_csv('rule-date-loss.csv')
pd.DataFrame(rows,columns=['inputs','contrast','lag','bp','lo','hi','p']).to_csv('rule-check.csv',index=False)
