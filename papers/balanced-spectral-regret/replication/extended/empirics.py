import pandas as pd, numpy as np
h=pd.read_csv('data/panel.csv')
a=np.load('data/monthly.npy')
assert a.shape==(54,60,53,3)
s=h.groupby(['sample','q']).agg(n=('windows','sum'),wins=('R_W',lambda x:(x<0).sum()),median=('R_W','median'),mean=('R_W','mean'),Emean=('R_E','mean'))
s.to_csv('data/tables.csv')
for k,t in h.groupby('sample'):
 print(k,len(t),t.windows.sum(),(t.R_W<0).sum(),t.R_W.median(),t.R_W.mean(),t.R_E.mean(),np.sum((t.R_W<0)!=(t.linear_R_W<0)))
print(s.loc['all'].loc[[21,32,40,60,80]])
print(h[(h['sample']=='all')&h.asset.isin(['SPY','QQQ','BTC','GLD','TLT'])&h.q.isin([21,80])][['asset','q','R_bp','W_bp','R_W']])
def ratio(X):
 return 100*(X[...,0]/X[...,1]-1).mean(-1)
avg=ratio(a.sum(0))
assert abs(avg-s.loc['common']['mean'].values).max()<1e-10
for b in [a,a[:27],a[27:]]:
 print('common',ratio(b.sum(0)).mean(),100*(b[...,0].sum()/b[...,1].sum()-1))
N=len(a);items=[]
for L in (6,12,18,24,27):
    rng=np.random.default_rng(7300+L)
    draw=(rng.integers(N,size=(10000,(N+L-1)//L,1))+np.arange(L))%N
    c=np.array([np.bincount(v,minlength=N) for v in draw.reshape(10000,-1)[:,:N]])
    v=np.concatenate([ratio((b@a[:,:,:,:2].reshape(N,-1)).reshape(len(b),60,53,2)) for b in np.split(c,50)])
    r=np.percentile(abs(v-avg).max(1),95)
    lo,hi=np.percentile(v.mean(1),[2.5,97.5])
    print(L,'pooled',avg.mean(),lo,hi,'sim',r,((avg+r<0)|(avg-r>0)).sum())
    items.append(dict(block=L,q='pooled',mean=avg.mean(),lo=lo,hi=hi))
    for j,m in enumerate(avg):
        lo,hi=np.percentile(v[:,j],[2.5,97.5])
        items.append(dict(block=L,q=j+21,mean=m,lo=lo,hi=hi,simlo=m-r,simhi=m+r))
pd.DataFrame(items).to_csv('data/blocks.csv',index=False)
quality=pd.read_csv('data/quality.csv')
idx=quality['group'].values
for g in sorted(set(idx)):
    print(g, np.sum(idx==g),ratio(a[:,:,idx==g].sum(0)).mean(),ratio(a[:,:,idx!=g].sum(0)).mean())
for g in [np.arange(60),np.arange(39,46),np.setdiff1d(np.arange(60),np.arange(39,46))]:
 print('range',len(g),ratio(a[:,g].sum(0)).mean(),ratio(a[:27,g].sum(0)).mean(),ratio(a[27:,g].sum(0)).mean())
t=h[h['sample']=='common']
print('log',t.linear_R_W.mean(), 'at60..66',t[t.q.between(60,66)].linear_R_W.mean())
