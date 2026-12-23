import pandas as pd,numpy as np
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'live12'))
from bench import frozen
here=Path(__file__).resolve().parent
r=pd.read_csv(here/'runs.csv')
print(r.shape)
assert len(r)==(1636*2+8675)*4*7
assert not r.duplicated(['case','market','start','extra','method']).any()
v=r[['p'+str(i) for i in range(1,13)]].values
assert v.min()>-1e-7 and v.max()<1875+1e-7 and abs(v.sum(1)-r.spent).max()<1e-6 and (r.spent-18000-r.extra).max()<1e-6
hist=r[r.case.isin(['history','par'])].copy()
ps={(m,int(s)):p for m,s,ds,d,p,b in frozen()}
p=np.array([ps[m,s] for m,s in zip(hist.market,hist.start)])
g=hist.D.values-(v[hist.index]/p).sum(1)
assert abs(hist.end_gap.values-np.maximum(g,0)*p[:,-1]).max()<1e-6
assert (hist.success==(g<1e-7)).all()
stress=r[~r.case.isin(['history','par'])]
rows=[]
for subset,sub in [('all',hist),('original_inside',hist.query('band==1 and original==1')),('inside',hist.query('band==1')),('original',hist.query('original==1'))]:
 a=sub.groupby(['case','extra','method']).agg(N=('success','size'),won=('success','sum'),mean_gap=('end_gap','mean'),p95=('end_gap',lambda s:s.quantile(.95)),paid=('spent','mean')).reset_index()
 a['subset']=subset;rows.append(a)
 if subset in ['all','original_inside']:print(a.query("extra==330").round(2).to_string(index=False))
pd.concat(rows).to_csv(here/'summary.csv',index=False)
tab=(1-stress.success).groupby([stress.extra,stress.method,stress.case]).sum().unstack()
tab['total']=tab.sum(axis=1)
tab.to_csv(here/'stress.csv');print(tab.to_string())
assert list(tab.loc[(329.6125,'threshold')])[-1]==110
assert tab.loc[(329.6125,'dynamic'),'total']==0
for typ in ['history','par']:
 h=hist.query("case==@typ and extra==330").pivot(index=['market','start'],columns='method',values='success')
 print(h.groupby(level=0).sum().to_string())
 for mode in ['simple25','simple125','card']:
    print(typ,mode,'vs dynamic',sum(h[mode]>h.dynamic),sum(h[mode]<h.dynamic))

# Paired comparisons on windows that become feasible only with the extra reserve.
from bench import best
h=hist.query("case=='history' and extra==330").copy()
h['possible']=[best(ps[m,s],18330,1875)>=d-1e-7 for m,s,d in zip(h.market,h.start,h.D)]
w=h.pivot(index=['market','start','original','possible'],columns='method',values='success').reset_index()
assert len(w)==1636 and w.original.sum()==550 and w.possible.sum()==623
assert w.loc[w.original==1,['threshold','card','dynamic']].all().all()
new=w[(w.original==0)&w.possible]
assert len(new)==73 and tuple(new[['threshold','card','dynamic']].sum())==(53,40,46)
paired=new.groupby(['threshold','card']).size().to_dict()
assert paired=={(0,0):16,(0,1):4,(1,0):17,(1,1):36}
print("Newly feasible, (threshold, monthly table) counts",paired)
