"""First-lead cohorts, growth targets, timing concentration and matched budgets."""
from run import sources, windows, np, pd, curves, clipped, counts, levels, P

markets=['US','Japan','Europe','EM']
series=sources()
def sample_equity(n):
    blocks=[series[k].loc['1990-07':'2025-12'] for k in markets]
    assert all(len(v)==426 for v in blocks)
    return np.vstack([windows(v.r.values,n)[:,1:] for v in blocks])

r=sample_equity(60)
x,y,_,_=curves(r,0*r)
cohort=[]
for cap in [6,12,24,None]:
    B,Y=clipped(x,y,cap)
    pos=Y>=.06
    neg=Y<=-.06
    fail=np.any(np.maximum.accumulate(pos,axis=1)&neg,axis=1)
    later=(~pos[:,0])&pos.any(axis=1)
    multi=counts(Y/60*10000,levels)[:,3]>=2
    cohort.append([cap or 'all',pos[:,0].sum(),later.sum(),fail.sum(),(later&fail).sum(),multi.sum(),(multi&pos[:,0]).sum()])
    if cap==6:
        delta=(Y[:,-1]-Y[:,0])*10000/60
        print('cash margin p05, p50, p95',np.quantile(delta,[.05,.50,.95]))
assert cohort==[[6,597,93,91,0,2,2],[12,597,135,96,0,26,26],[24,597,140,96,0,47,47],['all',597,140,96,0,49,49]]
pd.DataFrame(cohort,columns='cap initial later win_then_loss later_then_loss multi multi_initial'.split()).to_csv(P/'lead.csv',index=False)

events=pd.read_csv(P/'onset.csv').dropna(subset=['second_reversal'])
assert len(events)==49 and events.start.max()=='2008-01'
byyear=pd.crosstab(events.market,events.start.str[:4].astype(int)).reindex(index=markets,columns=range(1990,2022),fill_value=0)
byyear.to_csv(P/'years.csv')
panel=pd.read_csv(P/'paths.csv.gz')
base=panel[(panel['mode']=='base')&panel.market.isin(markets)&(panel.start>='1990-07')&(panel.months==60)]
raw=base[base.cap=='all']
assert (raw.n10.ge(2).values==multi).all()
recent=raw[raw.start>='2010-01']
assert len(recent)==532 and not recent.n10.ge(2).any()
assert (base[base.cap=='6'].n10.value_counts().sort_index().tolist()==[1316,150,2])

growth=[]
for rate in [0,3,6,9,12]:
    g=(1+rate/100)**(1/12)-1
    X,Y,_,_=curves(r,r*0,g)
    b,z=clipped(X,Y,6)
    # Check all knots using a separate risky position and cash account.
    cash=b.copy()
    stock=dc=0.
    target=1.
    for R in (1+r).T:
        cash+=1
        trade=np.minimum(cash,target-stock)
        cash-=trade
        stock=(stock+trade)*R[:,None]
        dc=(dc+1)*R
        target=target*(1+g)+1
    assert np.allclose(stock+cash-b-dc[:,None],z,rtol=1e-9,atol=1e-8)
    up=((z[:,0]<=-.06)&(z[:,-1]>=.06)).sum()
    down=((z[:,0]>=.06)&(z[:,-1]<=-.06)).sum()
    growth.append([rate,up,down,up+down,(counts(z/60*10000,levels)[:,3]>=2).sum()])
assert growth==[[0,57,86,143,2],[3,119,88,207,5],[6,197,89,286,8],[9,264,92,356,9],[12,260,95,355,7]]
pd.DataFrame(growth,columns='annual_pct up down switches multi'.split()).to_csv(P/'growth.csv',index=False)

horizon=[]
for n in [36,60,120]:
    r=sample_equity(n)
    x,y,_,_=curves(r,r*0)
    z=clipped(x,y,n/10)[1]
    horizon.append([n,n/10,len(z),(counts(z/n*10000,levels)[:,3]>=2).sum()])
assert [a[-1] for a in horizon]==[7,2,0]
pd.DataFrame(horizon,columns='months cap windows multi'.split()).to_csv(P/'matched.csv',index=False)
print('Extension checks passed')
