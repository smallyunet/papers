import pandas as pd,numpy as np,sys
Q=range(3,21)
months=pd.period_range('2021-01','2026-06',freq='M')
base=np.load(sys.argv[1] if len(sys.argv)>1 else 'expected/monthly.npy',allow_pickle=False)
assert base.shape==(66,18,53,2) and np.all(base>0)
data=range(53)
def ratios(z):
    return 100*(z[...,0]/z[...,1]-1).mean(axis=-1)
mean=ratios(base.sum(axis=0))
N=len(months);rows=[]
for L in (6,12,18):
    B=10000;rng=np.random.default_rng(6000+L)
    draw=(rng.integers(N,size=(B,(N+L-1)//L,1))+np.arange(L))%N
    count=np.stack([np.bincount(v,minlength=N) for v in draw.reshape(B,-1)[:,:N]])
    values=np.concatenate([ratios((c@base.reshape(N,-1)).reshape(len(c),len(Q),len(data),2)) for c in np.split(count,20)])
    rad=np.percentile(abs(values-mean).max(axis=1),95)
    for i,q in enumerate(Q):
        lo,hi=np.percentile(values[:,i],[2.5,97.5])
        rows.append(dict(block=L,q=q,mean=mean[i],lo=lo,hi=hi,simlo=mean[i]-rad,simhi=mean[i]+rad))
    lo,hi=np.percentile(values.mean(axis=1),[2.5,97.5])
    rows.append(dict(block=L,q='pooled',mean=mean.mean(),lo=lo,hi=hi))
pd.DataFrame(rows).to_csv('joint.csv',index=False)
