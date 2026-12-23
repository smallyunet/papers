from common import *
for label in ['public','main']:
 if '--public-only' in sys.argv and label=='main':continue
 p=np.load(label+'_test.npz')
 df=pd.read_csv(label+'_peer.csv')
 assert len(set(zip(p['dates'],p['pid'])))==len(p['dates'])
 for h in ['1','7','28']:
  x=abs(p['y'+h]-p['peer'+h])-abs(p['y'+h]-p['both'+h])
  value=pd.Series(x).groupby(p['dates']).mean().mean()
  target=df.loc[(df.h==h)&(df.subset=='all')&(df.contrast=='peer_both'),'bp'].item()
  assert abs(value-target)<1e-10
 v=pd.read_csv('value.csv')
 for model in ['peer','both']:
  expected=pd.Series(np.sign(p[model+'1'])*p['y1']).groupby(p['dates']).mean().mean()
  assert np.isclose(v[(v['sample']==label)&(v.policy==model)].bp.item(),expected)
 print(label,len(x),'observations checked')
for path in ['','hold/']:
 f=pd.read_csv(path+'formula_audit.csv')
 assert f.max_error.max()<1e-5
 r=pd.read_csv(path+'rules.csv').query("subset=='all'").set_index(['contrast','h'])
 for h in ['1','7','28','1-7']:
  assert np.isclose(r.bp['actual',h]-r.bp['pooled',h],r.bp['actual_minus_pooled',h])
 dose=pd.read_csv(path+'dose.csv')
 assert dose[dose.contrast=='1h'].bp.abs().max()<1e-5
 print(path+'formula checks passed',f.hours.sum())
assert len(pd.read_csv('hold/locked.csv'))==3
