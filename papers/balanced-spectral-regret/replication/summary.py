"""Tables from audited roots and independent random-phase terminal scenarios."""
import sys,json,math
import numpy as np,pandas as pd
from search import library
from fractions import Fraction
def bench(q):
    return (1-1/(q*np.sin(np.pi/(2*q))))/(24*np.sin(np.pi/(4*q))**2)
def row(q,v,n,z):
    return dict(q=q,V=v,normalized=v/q**2,E_lower=bench(q),reduction_at_least_pct=100*(1-v/bench(q)),support=n,frequencies=' '.join('%.8f'%t for t in z))
finite=[row(2,1/12,6,[])];scen=[]
for q in range(3,int(sys.argv[1])+1):
    r=json.load(open(f'root{q}all.json'))
    v=r['t'][-1]/10**60;k=len(r['R'])
    z=q*np.arccos(np.array([2*(x/10**60)-1 for x in r['t'][-k-1:-1]]))
    d=pd.read_csv(f'optimal{q}all.csv');dates=d.values[:,:4].astype(int)-1
    w=d.probability.to_numpy()
    assert max(abs(np.bincount(dates.ravel(),weights=np.repeat(w,4))-1/q))<1e-12
    assert np.all(dates//q==np.arange(4)) and np.all(dates.sum(1)==8*q-2)
    finite.append(row(q,v,len(w),z))
    S=library(q)
    for t,I in zip(z,r['R']):
        rho=S[I]
        phase=np.pi*2*np.arange(1024)/1024
        u=np.sqrt(2)*np.cos(phase[:,None]+np.arange(4*q-1)*t/q)
        cum=np.c_[u[:,::-1].cumsum(1)[:,::-1],np.zeros(len(phase))]
        def mse(X):
            def f(A):return ((X[:,A].mean(2)-X.mean(1)[:,None])**2).mean(0)
            return f(dates)@w-f(rho).mean()
        lin=mse(cum)
        assert abs(lin-v)<1.e-10
        stats=dict(q=q,z=t,V=v,linear=lin)
        for vol in [.0001,.001,.01,.03]:
            stats[str(vol)]=mse(np.expm1(cum*vol))/vol**2
        scen.append(stats)
pd.DataFrame(finite).to_csv('finite.csv',index=False)
pd.DataFrame(scen).to_csv('stress.csv',index=False)
d=pd.read_csv('expected/historical.csv')
t=[]
for q,g in d.query("case=='main'").groupby('q'):
    t.append(dict(q=q,windows=g['count'].sum(),wins=int((g.R_vs_E<0).sum()),median_pct=g.R_vs_E.median(),mean_pct=g.R_vs_E.mean(),median_bp=(g.R_bp-g.E_bp).median(),reversal=int((g.R_vs_E*g.logR_vs_logE<0).sum()),thin_median_pct=d.query("case=='thin' and q==@q").R_vs_E.median()))
pd.DataFrame(t).to_csv('panel.csv',index=False)
