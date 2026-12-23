from engine import panel,select,np,pd
from pathlib import Path
import json
f=pd.read_csv('daily.csv.gz');c=0
for name in ('early','late'):
 dates,coins,venues,r,p=panel(name)
 for mode in ('pool','sleeves'):
  g=f[(f['mode']==mode)&(f['variant']=='main')&(f['sample']==name)]
  dd=g[g.rule=='top'].t.values
  prev=-10
  for t in dd:
   y=g[g.t==t]
   k=select(r[t-2],mode)
   assert np.allclose(np.max(abs(k[3])),np.max(abs(k[2])))
   assert np.isclose((k[4]*r[t-2]).sum(),(k[2]*r[t-2]).sum())
   assert np.allclose(y.fund,np.einsum('kij,ij->k',k,r[t]))
   # price PnL via unique named contract-level value differences
   price0=p[t,:,:,0];price1=p[t+1,:,:,0]
   quantity=k/np.median(price0,axis=1)[:,None]
   pnl=(quantity*price0).sum((1,2))-(quantity*price1).sum((1,2))
   assert np.allclose(pnl*1e4,y.basis)
   cost=(np.abs((quantity-(last if prev+1==t else 0))*price0)).sum((1,2))
   if t+1 not in dd:cost+=np.abs(quantity*price1).sum((1,2))
   assert np.allclose(cost,y.turn)
   prev=t;last=quantity;c+=len(y)
print('strategy days verified',c)
