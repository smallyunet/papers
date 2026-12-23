"""Check both sharp thresholds. Python 3 standard library. Do not disable assertions."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import json
if not __debug__:raise RuntimeError('Assertions required')
here=Path(__file__).resolve().parent
D=F(48,5)
N=12
cap=1875
def band_data(band):
    # interval isolating the smaller root, and polynomial in ascending powers
    if band==10:
        s=F(1392776000,768460851)
        return F(10,11),F(10,9),s,s,(1392776000,-768460851,0)
    assert band==5
    return F(19,20),F(21,20),F('2.09314670971932808'),F('2.09314670971932809'),(364361350437,-213463061259,18818352400)

def path(a,b,s):
    c=(D-1)/(11-s)
    T=sum(a**i for i in range(4))+F(3,5)*a**4
    z=(D-1-(2+b+b*b)*c)/T
    return [F(1),c,c,b*c,b*b*c]+[z*a**i for i in range(7)]
def offline(q):return sum(sorted(q,reverse=True)[:9])+F(3,5)*sorted(q,reverse=True)[9]
def play(q,s):
    cash=12-s;need=D;paid=[]
    for i,p in enumerate(q):
        x=1 if cash*p>=need else max(0,cash-(11-i))
        x=min(x,cash,need/p)
        need-=x*p;cash-=x
        paid.append(x)
    return paid,need

def analytic(band):
    a,b,lo,hi,(p0,p1,p2)=band_data(band)
    f=lambda t:p0+p1*t+p2*t*t
    m=2 if band==10 else 3
    assert m-1<lo<=hi<m and p2>=0 and p1+2*p2*m<0
    assert f(lo)>=0>=f(hi)
    # q and all linear inequalities below have affine numerator over 11-s.
    for s in (lo,hi):
        q=path(a,b,s)
        assert q[0]==1 and min(q)>0 and all(a*u<=v<=b*u for u,v in zip(q,q[1:]))
        assert sum(q[:9])+F(3,5)*q[9]==D
        assert min(q[3:-1])>q[-1]
    # Polynomial identity for the analytic branch, degree at most two.
    def identity(t):
        q=path(a,b,F(t))
        x=[1,0,2-t]+[1]*9 if m==2 else [1,0,0]+[1]*8+[3-t]
        return (sum(u*v for u,v in zip(q,x))-D)*(11-t)
    factor=identity(0)/p0
    assert factor>0 and all(identity(t)==factor*f(t) for t in [0,1,2])
    # Rational, directly executable one-cent counterexample, even for band 5.
    cents=(12-D-hi)*cap*100//1
    assert cents==(12-D-lo)*cap*100//1
    q=path(a,b,lo)
    s_bad=12-D-F(cents,cap*100)
    s_good=s_bad-F(1,cap*100)
    paid,miss=play(q,s_bad)
    assert offline(q)>=D and miss>0 and play(q,s_good)[1]==0
    print(band,'extra bracket',float((12-D-hi)*cap),float((12-D-lo)*cap),
          'first sufficient cent',cents+1,'miss in restart value at previous cent',float(miss*cap))
    return q

def lower(a,b,v):
    # min v.q over q[0]=1, a<=q[i+1]/q[i]<=b, no further restrictions
    z=v[-1]
    for x in reversed(v[:-1]):z=x+min(a*z,b*z)
    return z
def bound(a,b,x,y,skip,s,raw):
    assert len(raw)==1+len(skip) and all(type(t) is int and t>=0 for t in raw)
    lam,*weights=[F(t,10**9) for t in raw]
    v=[u-lam*t for u,t in zip(x,y)]
    constant=lam*D
    for r,(j,w) in enumerate(zip(skip,weights)):
        # W is at least 12-s and only j-r earlier dates were paid.
        constant-=w*D
        for i in range(j):
            if i not in skip:v[i]+=w
        v[j]+=w*(12-s-j+r)
    return constant+lower(a,b,v)
def verify(band):
    analytic(band)
    a,b,lo,hi,_=band_data(band)
    cert=json.loads((here/f'dual{band}.json').read_text())
    assert len(cert)==660
    tight=(1,2) if band==10 else (1,2,11)
    totals=[[0,0,0] for m in tight]
    margins=[]
    for j,k in combinations(range(12),2):
        for l in range(12):
            if l in (j,k):continue
            L=[F(i in (j,k))+F(2,5)*(i==l) for i in range(12)]
            y=[1-t for t in L]
            entry=cert[f'{j},{k},{l}']
            floor=bound(a,b,L,y,(),0,entry['basic'])
            for m in range(1,len(tight)+1):
                s=min(hi,F(m))
                c=(D-1)/(11-s)
                stats=totals[m-1]
                skips=list(combinations(range(1,12),m))
                if str(m) not in entry:
                    assert floor>=s*c
                    stats[0]+=len(skips)
                    continue
                vals=entry[str(m)]
                assert len(vals)==len(skips)
                for js,raw in zip(skips,vals):
                    if raw is None:
                        assert (j,k,l)==(10,11,9) and js==tight
                        stats[2]+=1
                        continue
                    x=[F(i not in js) for i in range(12)]
                    x[js[-1]]=m-s
                    margin=bound(a,b,x,y,js,s,raw)-D
                    assert margin>=0,(band,j,k,l,js,margin)
                    margins.append(margin)
                    stats[1]+=1
    assert sum(r[2] for r in totals)==1
    print('m | basic | detailed | analytic')
    for m,v in enumerate(totals,1):print(m,*v)
    print('total',sum(map(sum,totals)),'min detailed surplus',float(min(margins)))

if __name__=='__main__':
    for band in (10,5):verify(band)
