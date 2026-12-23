from common import *
from itertools import combinations
def run(root,label,H,delay,full=False):
 p=np.load(root/'panel.npz'); R=p['r']; C=p['c']; days=p['days']
 info=pd.read_csv(root/'markets.csv',keep_default_na=False)
 months=np.load(root/'pred.npz')['months'][3:]
 blocks=[];coverage=[]
 for v,w in combinations(sorted(info.venue.unique()),2):
  A=info.index[info.venue==v];B=info.index[info.venue==w]
  assert info.asset[A].is_unique and info.asset[B].is_unique
  assets,i,j=np.intersect1d(info.asset[A],info.asset[B],return_indices=True)
  a=A.values[i];b=B.values[j]; x=R[a]-R[b]
  if len(x)<3:continue
  # For each date compute the middle two possible leave-one-out medians.
  peer=np.full_like(x,np.nan)
  for t in range(x.shape[1]):
   k=np.flatnonzero(np.isfinite(x[:,t]))
   if len(k)<3:continue
   order=k[np.argsort(x[k,t])]; vals=x[order,t]
   lower=(len(k)-2)//2;upper=(len(k)-1)//2
   ranks=np.arange(len(k))
   peer[order,t]=(vals[lower+(ranks<=lower)]+vals[upper+(ranks<=upper)])/2
   if t%41==0:assert np.isclose(peer[order[1],t],np.median(np.delete(vals,1)))
  def rolling(z,n,kind):
   return getattr(pd.DataFrame(z.T).rolling(n),kind)().values.T
  def history(z):
   return [z,rolling(z,14,'mean'),rolling(z,14,'median')]
  ref=pd.DataFrame(x.T).expanding(60).median().values.T
  X=[ref,*history(x),*history(peer)]
  hist=np.isfinite(ref)&np.isfinite(X[2])&np.isfinite(X[5])
  if delay:hist[:,:]=np.c_[np.zeros(len(x),bool),hist[:,:-1]]
  mature=hist & (days[None,:]+1>=months[0]) & (days[None,:]+1+H<=days[-1]+1)
  ok=np.isfinite(rolling(x,H,'mean'))
  ok[:,:]=np.c_[ok[:,H:],np.zeros((len(x),H),bool)]
  coverage.append((v,w,mature.sum(),(mature&ok).sum()))
  i,t=np.where(hist&((days[None,:]+H<=days[-1]) if full else ok))
  if not len(i):continue
  Z=np.column_stack([f[i,t-delay] for f in X])
  sync=np.all((C[a[i,None],t[:,None]+np.arange(-13,1)]==8)&(C[b[i,None],t[:,None]+np.arange(-13,1)]==8),axis=1)
  blocks.append(pd.DataFrame(dict(a=a[i],b=b[i],d=days[t]+1,sync=sync,complete=ok[i,t],**{'x'+str(k):z for k,z in enumerate(Z.T)},**{'y'+str(h):x[i,t+h] for h in [1,7,28] if h<=H})))
 data=pd.concat(blocks,ignore_index=True)
 if full:return data,months
 cov=pd.DataFrame(coverage,columns=['v','w','eligible','complete'])
 print(label,cov.eligible.sum(),cov.complete.sum(),flush=True)
 cov.to_csv(label+'_coverage.csv',index=False)
 d=data.d.values;test=d>=months[0];dates=d[test]
 X=data[['x'+str(i) for i in range(7)]].values
 a=data.a.values[test];b=data.b.values[test];pid=a*len(R)+b;asset=info.asset.values[a]
 dates_unique=np.unique(dates)
 balanced=np.isin(pid,pd.Series(pid).value_counts().loc[lambda z:z==len(dates_unique)].index)
 print(label,len(dates_unique),len(set(pid)),len(set(asset)),balanced.sum(),flush=True)
 pred={};truth={}
 for h in [1,7,28]:
  if h>H:continue
  y=data['y'+str(h)].values
  truth[h]=y[test]
  pred[h]={k:predict(X[:,cols],y,d,months,H) for k,cols in [('slow',[0]),('own',[0,1,2,3]),('peer',[0,4,5,6]),('both',range(7))]}
 rows=[];allrows=np.ones(len(a),bool)
 masks={'all':allrows,'balanced':balanced}
 if label=='main':
  masks['past8h']=data.sync.values[test]
  masks['known']=(info.category.values[a]=='crypto')&(info.category.values[b]=='crypto')
  masks['common4']=np.isin(asset,['BTC','ETH','SOL','DOGE'])
  masks['noAster']=(info.venue.values[a]!='aster')&(info.venue.values[b]!='aster')
 if label=='public':
  masks['cex']=(info.venue.values[b]!='hyperliquid')&(info.venue.values[a]!='hyperliquid')
  masks['hl']=~masks['cex']
 for u,v in [('slow','own'),('slow','peer'),('peer','both'),('own','both')]:
  losses={h:(abs(truth[h]-z[u]),abs(truth[h]-z[v])) for h,z in pred.items()}
  for tag,k in masks.items():
   if not k.any():continue
   summarize(rows,label,tag,u+'_'+v,dates[k],{h:(s[k],q[k]) for h,(s,q) in losses.items()})
  summarize(rows,label,'capped10bp',u+'_'+v,dates,{h:(np.minimum(s,10),np.minimum(q,10)) for h,(s,q) in losses.items()})
  ids,inv=np.unique(np.column_stack((dates,pd.factorize(asset)[0])),axis=0,return_inverse=True)
  def ag(r):return np.bincount(inv,r)/np.bincount(inv)
  summarize(rows,label,'asset_date',u+'_'+v,ids[:,0].astype(int),{h:(ag(s),ag(q)) for h,(s,q) in losses.items()})
 save(rows,label+'_peer.csv')
 np.savez_compressed(label+'_test.npz',dates=dates,pid=pid,asset=asset.astype(str),**{'y'+str(h):t for h,t in truth.items()},**{k+str(h):q for h,z in pred.items() for k,q in z.items()})
if __name__=='__main__':
 for root,label in [(Path('../external'),'public'),(Path('..'),'main')]:
  if '--public-only' in sys.argv and label=='main':continue
  for H,delay,s in [(28,0,''),(28,1,'_delay'),(7,0,'_7')]:
   run(root,label+s,H,delay)
