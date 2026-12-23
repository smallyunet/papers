import numpy as np,pandas as pd
from scipy.optimize import minimize
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from inference import ci,daily
def D(s):return int(np.datetime64(s,'D').astype(int))
def lad(X,y,w):
 def fun(b):
  e=y-np.einsum('ij,j->i',X,b)
  v=np.sqrt(e*e+1e-10)
  return np.sum(w*v),-np.einsum('ij,i->j',X,w*e/v)
 res=minimize(fun,np.zeros(X.shape[1]),jac=True,method='BFGS',options={'maxiter':400,'gtol':1e-5})
 assert np.max(abs(res.jac))<.001,res
 return res.x
def predict(X,y,d,months,purge,eligible=None):
 test=d>=months[0];out=np.full(len(d),np.nan)
 for i,cut in enumerate(months):
  tr=d+purge<cut;te=(d>=cut)&(d<(months[i+1] if i+1<len(months) else d.max()+1))
  if eligible is not None:tr &= eligible
  if not te.any(): continue
  assert tr.sum()>0 and d[tr].max()+purge<d[te].min()
  _,inv,cnt=np.unique(d[tr],return_inverse=True,return_counts=True)
  w=1/cnt[inv]
  coef=lad(X[tr],y[tr],w/w.sum())
  out[te]=np.einsum('ij,j->i',X[te],coef)
 assert np.isfinite(out[test]).all()
 return out[test]
def compare(x,d):
 # Use a continuous calendar, with no interpolation across gaps.
 r=dict(bp=x.mean(),dates=len(d),wins=(x>0).mean())
 if len(d)>1 and (np.diff(d)==1).all():
  for b in [14,28,56]:
   r['low'+str(b)],r['high'+str(b)],r['p'+str(b)]=ci(x,b)
 elif len(d)>1:
  calendar=np.full(np.ptp(d)+1,np.nan);calendar[d-d.min()]=x
  for b in [14,28,56]:
   if len(d)<2*b:continue
   rng=np.random.default_rng(197)
   n=len(calendar)
   idx=(rng.integers(n,size=(5000,int(np.ceil(n/b))))[:,:,None]+np.arange(b))%n
   sim=np.nanmean(calendar[idx.reshape(5000,-1)[:,:n]],axis=1)
   assert np.isfinite(sim).all()
   r['low'+str(b)],r['high'+str(b)]=np.quantile(sim,[.025,.975])
   r['p'+str(b)]=(1+(abs(sim-x.mean())>=abs(x.mean())).sum())/5001
 return r
def save(rows,path):
 df=pd.DataFrame(rows)
 for _,g in df.groupby(['sample','subset','contrast']):
  p=g.loc[g.h.isin(['1','7','28']),'p28'].sort_values()
  if len(p)==3 and p.notna().all():df.loc[p.index,'holm']=np.minimum(1,np.maximum.accumulate(p.values*[3,2,1]))
 df.to_csv(path,index=False)
def summarize(rows,sample,subset,contrast,d,losses):
 dates=np.unique(d)
 diffs={}
 for h,(u,v) in losses.items():
  z=daily(u-v,d);diffs[h]=z
  base=daily(u,d).mean()
  rows.append(dict(sample=sample,subset=subset,contrast=contrast,h=str(h),n=len(d),base=base,gain=100*z.mean()/base if base else np.nan,**compare(z,dates)))
 for h in [7,28]:
  if h in diffs:rows.append(dict(sample=sample,subset=subset,contrast=contrast,h='1-'+str(h),n=len(d),**compare(diffs[1]-diffs[h],dates)))
