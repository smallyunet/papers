"""Optional reconstruction from the original separate daily data. See README."""
import sys,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from numpy.lib.stride_tricks import sliding_window_view

assert __debug__
root=Path(sys.argv[1])
manifest={Path(f).name:h for h,f in (r.split() for r in Path('data/snapshots.sha256').read_text().splitlines())}
quality=pd.read_csv('data/quality.csv')
assert len(manifest)==len(quality)==53
data=[]
for r in quality.itertuples():
    path=next(p for p in root.rglob(r.asset+'.csv') if hashlib.sha256(p.read_bytes()).hexdigest()==manifest[p.name])
    p=pd.read_csv(path,index_col=0,parse_dates=True).iloc[:,0].loc[r.start:r.end]
    assert len(p)==r.prices and p.index.is_monotonic_increasing and p.index.is_unique and (p>0).all()
    data.append((r.group,r.asset,None,p))
import json
from fixed import B
Q=list(range(21,81))
W=pd.read_csv('data/results.csv').set_index('q')
months=pd.period_range('2021-01','2025-06',freq='M')
tot=np.empty((len(months),len(Q),len(data),3))
out=[]
for c,q in enumerate(Q):
    n=4*q
    doc=json.load(open(f'witness/r{q}.json'))
    S=np.array(doc['S']);t=np.array([i/B for i in doc['t'][:len(S)]])
    SR=np.vstack((S,n-1-S[:,::-1]));wr=np.tile(t/2,2)
    assert max(abs(np.bincount(SR.ravel(),weights=wr.repeat(4))-1/q))<1e-13
    A=np.array([[b*q+(r if s=='+' else q-1-r) for b,s in enumerate(h)] for h in ('++--','+-+-','+--+') for r in range(q)])
    w=W.loc[q,['A','B','C']].to_numpy(float)
    assert abs(w.sum()-1)<1e-12
    # Loss is a difference of two quadratic forms. Diagonals cancel and only 6 pair terms per schedule remain.
    def weights(S,t):
        i,j=np.triu_indices(4,1)
        K=np.zeros((n,n))
        np.add.at(K,(S[:,i],S[:,j]),t[:,None]/8)
        return K
    mats=np.stack([weights(SR,wr),weights(A,w.repeat(q)/q),weights(A,np.ones(len(A))/len(A))])
    ii,jj=np.nonzero(mats.sum(0));coef=mats[:,ii,jj]
    for f,(g,a,_,p) in enumerate(data):
        P=sliding_window_view(p.to_numpy(),n)
        idx=months.get_indexer(p.index[:len(P)].to_period('M'))
        assert np.bincount(idx[idx>=0],minlength=len(months)).min()>0
        def calc(x):
            y=x-x.mean(1,keepdims=True)
            z=np.concatenate([coef@(b[:,ii].T*b[:,jj].T) for b in np.array_split(y,(len(y)+511)//512)],axis=1)
            z+=np.sum(y*y,1)/(4*n)
            assert min(z.ravel())>=-1e-15
            for S,T,h in [(SR,wr,0),(A,w.repeat(q)/q,1)]:
                direct=(y[::197,S].mean(2)**2)@T
                assert np.max(abs(z[h,::197]-direct))<1e-12
            return z
        x=P[:,[-1]]/P
        z=calc(x);logz=calc(np.log(x))
        for i,m in enumerate(z):tot[:,c,f,i]=np.bincount(idx[idx>=0],weights=m[idx>=0])
        for label,j in [('all',slice(None)),('thin',slice(None,None,n)),('common',idx>=0)]:
            r,u,e=z[:,j].mean(1);b,l,_=logz[:,j].mean(1)
            out.append(dict(q=q,asset=a,group=g,sample=label,windows=len(z[0,j]),R_bp=1e4*r**.5,W_bp=1e4*u**.5,E_bp=1e4*e**.5,R_W=100*(r/u-1),R_E=100*(r/e-1),linear_R_W=100*(b/l-1)))
    print(q,flush=True)
np.save('data/monthly.npy',tot)
pd.DataFrame(out).to_csv('data/panel.csv',index=False)
