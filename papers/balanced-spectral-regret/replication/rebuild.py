"""Optional reconstruction from the original separate daily data. See README."""
import sys,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from numpy.lib.stride_tricks import sliding_window_view

assert __debug__
root=Path(sys.argv[1])
manifest={Path(f).name:h for h,f in (r.split() for r in Path('snapshots.sha256').read_text().splitlines())}
quality=pd.read_csv('expected/quality.csv')
assert len(manifest)==len(quality)==53
data=[]
for r in quality.itertuples():
    path=next(p for p in root.rglob(r.asset+'.csv') if hashlib.sha256(p.read_bytes()).hexdigest()==manifest[p.name])
    p=pd.read_csv(path,index_col=0,parse_dates=True).iloc[:,0].loc[r.start:r.end]
    assert len(p)==r.prices and p.index.is_monotonic_increasing and p.index.is_unique and (p>0).all()
    data.append((r.group,r.asset,None,p))
def plan(q,label):
    if label=='R':
        d=pd.read_csv(f'expected/optimal{q}all.csv')
        dates=d.values[:,:4].astype(int)-1
        w=d.probability.to_numpy()
    else:
        s={'A':'++--','B':'+-+-','C':'+--+'}[label]
        dates=np.array([[j*q+(i if t=='+' else q-1-i) for j,t in enumerate(s)] for i in range(q)])
        w=np.full(q,1/q)
    assert (dates//q==np.arange(4)).all() and (dates.sum(1)==8*q-2).all()
    assert max(abs(np.bincount(dates.ravel(),weights=np.repeat(w,4))-1/q))<1e-12
    return dates,w
rows=[]
for q in range(3,21):
    n=4*q
    plans={key:plan(q,key) for key in 'ABCR'}
    tests=[('R','E'),('R','A'),('R','B'),('R','C'),('logR','logE')]
    months=[]
    for g,a,_,p in data:
        raw=sliding_window_view(p.to_numpy(),n)
        def group_loss(X):
            avg=X.mean(1)
            def loss(s,w):
                y=sum(X[:,col] for col in s.T)/4-avg[:,None]
                assert np.max(abs(y@w))<1e-9
                return (y**2)@w*1e8
            return {k:loss(*t) for k,t in plans.items()}
        batch=[]
        for idx in range(0,len(raw),512):
            Y=raw[idx:idx+512];X=Y[:,[-1]]/Y
            batch.append(pd.DataFrame(dict(**group_loss(X),**{'log'+k:v for k,v in group_loss(np.log(X)).items()})))
        L=pd.concat(batch,ignore_index=True)
        L.index=p.index[n-1:]
        L['E']=(L.A+L.B+L.C)/3
        L['logE']=(L.logA+L.logB+L.logC)/3
        recent=L[p.index[:len(L)]>=pd.Timestamp('2021-01-01')]

        for label,Z in [('main',L),('recent',recent),('thin',L.iloc[::n])]:
            if not len(Z):continue
            M=Z.mean()
            row=dict(q=q,group=g,asset=a,case=label,count=len(Z),**{k+'_bp':np.sqrt(M[k]) for k in M.index})
            for x,y in tests:row[x+'_vs_'+y]=100*(M[x]/M[y]-1)

            rows.append(row)

pd.DataFrame(rows).to_csv('historical.csv',index=False)
Q=range(3,21)
months=pd.period_range('2021-01','2026-06',freq='M')
base=np.empty((len(months),len(Q),len(data),2))
for col,q in enumerate(Q):
    plans={x:plan(q,x) for x in 'ABCR'}
    for j,(_,a,_,p) in enumerate(data):
        n=4*q
        dates=p.index[:-n+1].to_period('M')
        assert p.index[-n].date()>=pd.Timestamp("2026-07-01").date()
        good=dates.isin(months)
        idx=months.get_indexer(dates[good])
        assert min(np.bincount(idx,minlength=len(months)))>0
        P=sliding_window_view(p.to_numpy(),n)[good]
        x=P[:,[-1]]/P
        avg=x.mean(1)
        def loss(y,w):
            e=sum(x[:,u] for u in y.T)/4-avg[:,None]
            return (e**2)@w
        A,B,C,R=[loss(*plans[x]) for x in 'ABCR']
        for k,v in enumerate([R,(A+B+C)/3]):
            base[:,col,j,k]=np.bincount(idx,weights=v)
    print(q,flush=True)
np.save('monthly.npy',base,allow_pickle=False)
