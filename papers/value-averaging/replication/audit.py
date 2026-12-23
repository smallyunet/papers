from run import *
from bounds import bound
from itertools import combinations
from math import log
from certify import ledger as rational, Q, knots
import json
a=pd.read_csv(P/'paths.csv.gz')
assert (a.n10.ge(2)==a.two_bp.ge(10)).all()
rng=np.random.default_rng(20261220)
for _ in range(300):
    v=rng.integers(-20,20,8)
    one,two=peaks(v[None,:])
    for m,h in enumerate([one,two],1):
        assert max([0]+[min(sign*(-1)**j*v[k] for j,k in enumerate(i)) for sign in [1,-1] for i in combinations(range(8),m+1)])==h[0]
for t,v in json.load(open('witness.json')).items():
    t=int(t)
    r=list(map(Q,v))
    z=np.array(list(map(float,r)))[None,:]
    x,y=sample(z,0*z,'base')
    assert counts(y/(t+1)*1e4,levels)[0,3]==t-2
    for i in knots(r):
        assert abs(float(rational(r,i))-np.interp(float(i),x[0],y[0]))<1e-8
    assert bound(t,.001*(t+1),float(max(knots(r))),float(max(map(abs,r))))==t-2
eq=a[~a.market.isin(['BTC','ETH'])&(a.months==60)&(a.start>='1990-07')].copy()
d=eq.query('mode=="base" and cap=="6"').copy()
assert len(d)==1468 and (d.n10>=2).sum()==2
d['phase']=d.groupby('market').cumcount()%60
d['up']=(d.start_bp<=-10)&(d.end_bp>=10)
d['down']=(d.start_bp>=10)&(d.end_bp<=-10)
d['multi']=d.n10>=2
z=d.groupby('phase')[['multi','up','down']].sum()
z.to_csv(P/'phases.csv')
print('phase incidence',z.multi.value_counts().to_dict())
d.groupby('market')[['up','down','multi']].sum().to_csv(P/'directions.csv')
# Cash benchmark vs investing the whole reserve from the beginning, same money.
# Regression cases: after the final knot, on a knot, and inside a segment.
for raw,cap in [([.1],6), ([-.1,.05],.1), ([-.1,.05],.05)]:
    r=np.array([raw])
    x,y=clipped(*sample(r,0*r,'base'),cap)
    assert x[0,-1]==cap
    assert np.allclose(y[:,-1:],ledger(r,np.array([[float(cap)]])))
    if len(raw)==1:
        assert np.isclose(y[0,-1]-x[0,-1]*raw[0],-.6)

rows=[]
for k,p in sources().items():
    if k in ['BTC','ETH']:continue
    p=p.loc['1990-07':'2025-12']; r=windows(p.r.values,60)[:,1:]
    for mode in ['base','fee10','fee50','rf']:
        for cap in [6,12]:
            X,Y=clipped(*sample(r,windows(p.rf.values,60)[:,1:],mode),cap)
            z=eq[(eq.market==k)&(eq['mode']==mode)&(eq.cap==str(cap))]
            assert np.allclose(Y[:,-1]/60*1e4,z.end_bp.values,atol=1e-5)
            f=float(mode[3:])/10000 if mode.startswith('fee') else 0
            A=np.prod(1+windows(p.rf.values,60)[:,1:],axis=1) if mode=='rf' else 1
            active=Y-X*(np.prod(1+r,axis=1)/(1+f)-A)[:,None]
            # Independently invest scheduled dollars and the full initial reserve.
            # Use a stock/cash account for VA. Both mark before the final trade.
            assert np.all(X[:,-1]==cap)
            va=0.;dc=0.;cash=float(cap)
            for j,R in enumerate((1+r).T):
                cash=cash+1
                trade=np.minimum(j+1-va,cash/(1+f))
                cash=cash-trade-f*abs(trade)
                assert cash.min()>-1e-8
                va=(va+trade)*R
                if mode=='rf':cash*=1+p.rf.values[1+j:1+j+len(r)]
                dc=(dc+(1+(cap if j==0 else 0))/(1+f))*R
            assert np.allclose(va+cash-dc,active[:,-1],atol=1e-9,rtol=1e-10)
            for rule,y in [('cash',Y),('invest',active)]:
                bp=y/60*10000
                N=counts(bp,levels)[:,3]
                rows.append(dict(market=k,rule=rule,mode=mode,cap=cap,N=len(bp),multi=(N>=2).sum(),wins=(bp[:,-1]>=10).sum(),losses=(bp[:,-1]<=-10).sum(),median=np.median(bp[:,-1])))
df=pd.DataFrame(rows); df.to_csv(P/'benchmark.csv',index=False)
print(df.query('mode=="base" & cap==6').to_string(index=False))
# Export all significant runs for base 5y within 6; linear interpolation against +/-d
out=[]
for k,s in d.loc[d.multi,['market','start']].values:
    r=sources()[k].r.loc[s:].iloc[:60].values[None,1:]
    x,y=clipped(*sample(r,0*r,'base'),6)
    x,ix=np.unique(x[0],return_index=True);y=y[0,ix]/60*10000
    for sig in [-1,1]:
        intervals=[]
        for l,h,u,v in zip(x,x[1:],sig*y,sig*y[1:]):
            if max(u,v)<10:continue
            if u<10:l=l+(h-l)*(10-u)/(v-u)
            elif v<10:h=l+(h-l)*(10-u)/(v-u)
            if intervals and intervals[-1][1]==l:intervals[-1][1]=h
            else:intervals.append([l,h])
        for l,h in intervals:out.append([k,s,sig,l,h])
pd.DataFrame(out,columns='market start sign Bmin Bmax'.split()).to_csv(P/'intervals.csv',index=False)
print(out)
