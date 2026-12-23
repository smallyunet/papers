from peer import run
from common import *
rows=[]
for root,label in [(Path('../external'),'public'),(Path('..'),'main')]:
 if '--public-only' in sys.argv and label=='main':continue
 data,months=run(root,label,28,0,True)
 data=data[data.complete].copy()
 p=np.load(root/'panel.npz');R=p['r']
 d=data.d.values;t=np.searchsorted(p['days'],d-1)
 a=data.a.values;b=data.b.values
 X=data[['x'+str(i) for i in range(7)]].values
 lag=np.column_stack([R[a,t-k]-R[b,t-k] for k in range(7)])
 assert np.allclose(lag[:,0],X[:,1])
 test=d>=months[0];dates=d[test];truth={};pred={}
 old=np.load(label+'_test.npz')
 for h in (1,7,28):
  y=data['y'+str(h)].values
  pred[h]={'both':old['both'+str(h)],'last':X[test,1],'peer':old['peer'+str(h)],'own':old['own'+str(h)]}
  for key,features in [('ar1',np.c_[X[:,0],lag[:,0]]),('ar7',np.c_[X[:,0],lag]),('ar7extra',np.c_[X[:,0],lag,X[:,2:]]),('simple',np.c_[X[:,0],X[:,1],X[:,2]])]:
   pred[h][key]=predict(features,y,d,months,28)
  truth[h]=y[test]
  assert np.allclose(truth[h],old['y'+str(h)])
 for u,v in [('ar1','both'),('ar7','both'),('simple','both'),('last','both'),('ar7','ar7extra'),('own','both')]:
  losses={h:(abs(truth[h]-z[u]),abs(truth[h]-z[v])) for h,z in pred.items()}
  summarize(rows,label,'all',u+'_'+v,dates,losses)
save(rows,'bench_public.csv' if '--public-only' in sys.argv else 'bench.csv')
