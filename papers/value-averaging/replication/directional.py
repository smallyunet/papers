"""Integer comparisons for Theorem 2 and rational buy/sell certificates."""
from fractions import Fraction as Q
from pathlib import Path
from math import prod, factorial
from certify import ledger, knots
import json,csv

def requirements(m,d,M,first_up):
    down=m//2 if first_up else (m+1)//2
    C=M/(2*d)-down
    if C<=0:return None
    def cost(n):return (1+n/C)**n
    full,tail=cost(m),cost(m-1)
    return (full,tail) if first_up else (tail,full)

def min_periods(q,factor):
    assert factor>1
    n=0;budget=1
    while budget<q:
        n+=1;budget*=factor
    return n

def needed(m,d,M,rho,first_up):
    req=requirements(m,d,M,first_up)
    if req is None:return None
    return min_periods(req[0],1+rho),min_periods(req[1],1/(1-rho))

def upper(t,d,M,rho):
    assert 0<rho<1 and d>0 and M>0
    for m in range(t-2,0,-1):
        for up in (False,True):
            k=needed(m,d,M,rho,up)
            if k and sum(k)<=t-1:return m
    return 0

def check(data,label,m,first,d,writer):
    r=list(map(Q,data['returns']))
    bs=list(map(Q,data['reserves']))
    assert len(r)==59 and len(bs)==m+1
    assert all(abs(v)<=Q(1,10) for v in r)
    assert 0<=bs[0] and bs[-1]<=6 and all(a<b for a,b in zip(bs,bs[1:]))
    ys=[ledger(r,b) for b in bs]
    for j,(b,y) in enumerate(zip(bs,ys)):
        assert first*(-1)**j*y>=d
        w=1+b;dc=Q(1)
        for t,h in enumerate(r,1):
            w+=1+h*min(t,w);dc=dc*(1+h)+1
        assert w-dc-b==y
        writer.writerow([label,j,b,y,float(y*10000/60)])
    if label=='nine':
        nodes=sorted({Q(0),Q(6)} | {x for x in knots(r) if 0<x<6})
        margins=[ledger(r,x) for x in nodes]
        signs=[y>0 for y in margins if abs(y)>=d]
        assert len(nodes)==55 and sum(a!=b for a,b in zip(signs,signs[1:]))==9
        print('All 55 linear-target nodes checked, 9 material reversals')
    plus=prod(max(1,1+v) for v in r)
    minus=prod(max(1,1/(1+v)) for v in r)
    print(label, 'minimum bp', float(min(map(abs,ys))*10000/60),
          'all positive product',float(plus),'variation factor',float(plus*minus))
    return plus,plus*minus

if __name__=='__main__':
    d=Q(3,50)
    rho=Q(1,10)
    assert needed(13,d,6,rho,True)==(36,28)
    assert needed(13,d,6,rho,False)==(31,33)
    assert upper(59,d,6,rho)==12
    for up in (True,False):
        assert requirements(9,d,6,up)[0]>Q(37,10)
    # Lower bounds for sqrt(2) and the exponential, with no floating-point logs.
    root=Q(1414,1000); exponent=Q(1781,1000)
    assert root**2<2 and (1+6*root)**2/(47+Q(7,2))>exponent
    assert sum(exponent**j/factorial(j) for j in range(9))>Q(593,100)
    with Path('results/bounded.csv').open('w') as f:
        writer=csv.writer(f);writer.writerow(['case','node','reserve','margin','bp'])
        for label,m in [('nine',9),('bounded',8),('variation8',8),('variation6',6)]:
            data=json.loads(Path(label+'.json').read_text())
            plus,total=check(data,label,m,1,d,writer)
            if label=='variation8':assert plus<Q(367,100)
            if label=='variation6':assert total<5
        sparse={11:-7,21:-6,27:9,28:-8,29:9,30:-7,34:-9,35:-5,36:-10,
                37:-8,41:-5,47:3,53:9,56:7,57:3,58:9,59:9}
        check(dict(returns=[Q(sparse.get(j,0),100) for j in range(1,60)],reserves=[0,3,6]),'late_loss',2,-1,d,writer)
    with Path('results/directional.csv').open('w') as f:
        writer=csv.writer(f);writer.writerow(['T','d','M','rho','upper'])
        for p in [5,10,15,20]:
            for bp in [5,10,25,50,100]:
                a=Q(60*bp,10000);h=Q(p,100)
                writer.writerow([59,a,6,h,upper(59,a,6,h)])
