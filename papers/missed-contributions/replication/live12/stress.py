from policy import Recovery
from bench import best
from pathlib import Path
from fractions import Fraction as F
from random import Random
from itertools import product

def paths():
    nodes=[];internal=set()
    for i,l in enumerate((Path(__file__).resolve().parents[1]/'progress/alt/witness10.txt').read_text().splitlines()):
        par,q,*_=l.split();par=int(par);internal.add(par)
        nodes.append((nodes[par] if par>=0 else [])+[float(1/F(q))])
    for i,p in enumerate(nodes):
        if i not in internal:yield 'tree',p
    for r in product((.9,1.1),repeat=11):
        p=[1.]
        for x in r:p.append(p[-1]*x)
        yield 'edge',p
    rng=Random(3177)
    for _ in range(6000):
        p=[1.]
        for j in range(11):p.append(p[-1]*rng.uniform(.9,1.1))
        # move a qualifying path to its exact eligibility boundary on a ray in conversion space
        if best(p,18000,1875)>=18000:
            a,b=0.,1.
            for _ in range(52):
                m=(a+b)/2
                test=[1/((1-m)/x+m/1.1**i) for i,x in enumerate(p)]
                if best(test,18000,1875)>=18000:a=m
                else:b=m
            yield 'boundary',[1/((1-a)/x+a/1.1**i) for i,x in enumerate(p)]
        yield 'uniform',p

if __name__=='__main__':
    from collections import Counter
    tests=list(paths())
    for front in (False,True):
        total=Counter();fail=Counter();cost=0;worst=0
        for case,p in tests:
            if best(p,18000,1875)<18000-1e-7:continue
            total[case]+=1
            obj=Recovery(18000,cash=18329.6125,front=front)
            for x in p:obj.next(x)
            if obj.gap>1e-6:fail[case]+=1
            cost=max(cost,18329.6125-obj.left);worst=max(worst,obj.gap)
        print('safe_early',front,total,fail,cost,worst)
        assert not fail

    from bench import rule
    for method in ('threshold','early','flat'):
        misses=Counter()
        for case,ps in tests:
            if best(ps,18000,1875)<18000-1e-7:continue
            cash=18329.6125;gap=18000
            for i,p in enumerate(ps):
                x=rule(method,i,cash,gap,p,1875,18000,18329.6125,None)
                cash-=x;gap-=x/p
            if gap>1e-6:misses[case]+=1
        print(method,misses)
