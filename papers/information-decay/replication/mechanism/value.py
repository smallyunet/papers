from common import *
rows=[]
for tag in ['main','public','main_7','public_7','main_delay','public_delay']:
 if '--public-only' in sys.argv and tag.startswith('main'):continue
 p=np.load(tag+'_test.npz')
 d=p['dates'];dt=np.unique(d)
 assert (np.diff(dt)==1).all()
 cash={};turn={}
 for name in ['slow','peer','own','both']:
  # Equal per pair budget on evaluable rows. No cross-pair netting.
  s=np.sign(p[name+'1'])
  w=s/np.unique(d,return_counts=True,return_inverse=True)[2][np.unique(d,return_inverse=True)[1]]
  cash[name]=np.bincount(d-d.min(),weights=w*p['y1'])
  # Opening, closing, resizing each position on each leg. Zero holdings outside sample.
  pos=pd.DataFrame(dict(pair=p['pid'],d=d,w=w)).pivot(index='d',columns='pair',values='w').fillna(0).values
  turn[name]=2*np.abs(np.diff(pos,axis=0,prepend=0,append=0)).sum(axis=1)
  turn[name][-2]+=turn[name][-1];turn[name]=turn[name][:-1]
  g=cash[name];t=turn[name]
  rows.append(dict(sample=tag,policy=name,fills=t.mean(),breakeven=g.mean()/t.mean(),net025=(g-.25*t).mean(),net1=(g-t).mean(),q05=np.quantile(g,.05),**compare(g,dt)))
 for a,b in [('peer','both'),('own','both'),('slow','both')]:
  g=cash[b]-cash[a];t=turn[b]-turn[a]
  rows.append(dict(sample=tag,policy=b+'-'+a,fills=t.mean(),net025=(g-.25*t).mean(),net1=(g-t).mean(),**compare(g,dt)))
pd.DataFrame(rows).to_csv('value.csv',index=False)
