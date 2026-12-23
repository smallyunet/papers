from peer import run
from common import *
rows=[]
for root,label in [(Path('../external'),'public'),(Path('..'),'main')]:
 if '--public-only' in sys.argv and label=='main':continue
 data,months=run(root,label,28,0,True)
 d=data.d.values;test=d>=months[0];dates=d[test];dt=np.unique(dates)
 X=data[['x'+str(i) for i in range(7)]].values
 old=np.load(label+'_test.npz')
 for mode in ['original','available']:
  summary={}
  for h in [1,7,28]:
   y=data['y'+str(h)].values
   available=np.isfinite(y)
   tr=data.complete.values if mode=='original' else available
   pred={k:predict(X[:,cols],y,d,months,28 if mode=='original' else h,tr) for k,cols in [('peer',[0,4,5,6]),('both',range(7))]}
   if mode=='original':
    for k in pred:assert np.allclose(old[k+str(h)],pred[k][data.complete.values[test]],atol=1e-6)
   f,g=pred.values()
   z=abs(y[test]-f)-abs(y[test]-g)
   cap=abs(f-g)
   assert np.nanmax(abs(z)-cap)<1e-9
   summary[str(h)]=(np.where(np.isfinite(z),z,-cap),np.where(np.isfinite(z),z,cap))
   print(label,mode,h,len(z),np.isnan(z).sum(),flush=True)
  for h in ['7','28']:
   summary['1-'+h]=(summary['1'][0]-summary[h][1],summary['1'][1]-summary[h][0])
  for h,(lo,hi) in summary.items():
   assert (lo<=hi).all()
   for name,z in [('min',lo),('max',hi)]:
    rows.append(dict(sample=label,model=mode,h=h,bound=name,n=len(z),unresolved=(hi>lo).sum(),**compare(daily(z,dates),dt)))
pd.DataFrame(rows).to_csv('bounds.csv',index=False)
