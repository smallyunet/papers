"""Run inside ssrn-v2 or its counterpart in the replication archive."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path('../mechanism').resolve()))
from peer import run
from common import predict,compare
import numpy as np,pandas as pd
from scipy.stats import t as tdist
results=[];diags=[]
def record(tag,test,df):
 z=df.groupby('d').gain.mean()
 blocks=np.array([s.mean() for s in np.array_split(z.values,6)])
 radius=tdist.ppf(.975,5)*blocks.std(ddof=1)/np.sqrt(6)
 results.append(dict(sample=tag,test=test,n=len(df),**compare(z.values,z.index.values),groups6=blocks.mean(),gl=blocks.mean()-radius,gu=blocks.mean()+radius,positive=sum(blocks>0),minimum=blocks.min(),maximum=blocks.max()))
for label,root in [('public',Path('../external')),('main',Path('..'))]:
 if label=='main' and '--public-only' in sys.argv: continue
 df,months=run(root,label,28,0,True)
 df=df[df.complete].reset_index(drop=True)
 p=np.load(root/'panel.npz')
 R=p['r']; d=df.d.values; a=df.a.values;b=df.b.values; ix=np.searchsorted(p['days'],d-1)
 info=pd.read_csv(root/'markets.csv',keep_default_na=False)
 X=df[['x'+str(i) for i in range(7)]].values
 # Rebuild randomly chosen peer medians by brute force excluding the focal symbol.
 byvenue={v:dict(zip(g.asset,g.index)) for v,g in info.groupby('venue')}
 for i in np.random.default_rng(42).choice(len(d),128,replace=False):
  u,v=byvenue[info.venue[a[i]]],byvenue[info.venue[b[i]]]
  other=sorted((u.keys()&v.keys())-{info.asset[a[i]]})
  M=R[[u[s] for s in other],ix[i]-13:ix[i]+1]-R[[v[s] for s in other],ix[i]-13:ix[i]+1]
  assert np.isfinite(M).sum(0).min()>=2
  med=np.nanmedian(M,axis=0)
  own=R[a[i],:ix[i]+1]-R[b[i],:ix[i]+1]
  np.testing.assert_allclose(X[i],[np.nanmedian(own),own[-1],own[-14:].mean(),np.median(own[-14:]),med[-1],med.mean(),np.median(med)],atol=1e-8)
 test=d>=months[0]
 old=np.load('../mechanism/'+label+'_test.npz')
 assert np.array_equal(old['dates'],d[test]) and np.array_equal(old['pid'],(a*len(R)+b)[test])
 prev=R[a[:,None],ix[:,None]-np.arange(1,14)]-R[b[:,None],ix[:,None]-np.arange(1,14)]
 Z=np.c_[X[:,[0,4,5,6]],prev.mean(1),np.median(prev,axis=1)]
 delta={}
 for h in (1,7,28):
  y=R[a,ix+h]-R[b,ix+h]
  np.testing.assert_allclose(y[test],old['y'+str(h)])
  last=predict(X[:,[0,4,5,6,1]],y,d,months,28)
  past=predict(Z,y,d,months,28)
  union=predict(np.c_[Z,X[:,1]],y,d,months,28)
  loss=lambda z:abs(z-y[test])
  base=loss(old['peer'+str(h)]); full=loss(old['both'+str(h)])
  delta[h]=pd.DataFrame(dict(d=d[test],pid=old['pid'],gain=base-full,lag=base-loss(last),extra=loss(last)-full,past=base-loss(past),last_added=loss(past)-loss(union),lag_average=(base-loss(last)+loss(past)-loss(union))/2,past_average=(base-loss(past)+loss(last)-loss(union))/2))
  for k in ['gain','lag','extra','past','last_added','lag_average','past_average']:
   record(label,k+str(h),delta[h][['d',k]].rename(columns={k:'gain'}))
 for k in ['gain','lag','extra','past','last_added','lag_average','past_average']:
  r=delta[1].copy();r['gain']=r[k]-delta[7][k]
  record(label,k+'1minus7',r)
  r=delta[7].copy();r.d+=6
  matched=delta[1].merge(r,on=['pid','d'],validate='one_to_one')
  matched['gain']=matched[k+'_x']-matched[k+'_y']
  record(label,k+'same_target',matched)
  print(label,k,results[-2]['bp'],results[-1]['bp'],flush=True)
  if k=='gain':
   # separate non-overlapping calendar phases for reporting
   for phase in range(7):
    r=delta[1].copy();r['gain']-=delta[7].gain
    record(label,'phase'+str(phase),r[r.d%7==phase])
 for h in (1,7,28):
  q=delta[h].groupby('d')[['gain','lag','extra','past','last_added','lag_average','past_average']].mean().reset_index()
  q['h']=h;q['sample']=label;diags.append(q)
pd.DataFrame(results).to_csv('diagnostics.csv',index=False)
pd.concat(diags).to_csv('date-loss.csv',index=False)
