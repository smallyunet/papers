"""Exact signed projection checks and exhaustive deterministic cycle checks."""
from itertools import product, combinations
from collections import defaultdict
from fractions import Fraction as F
from math import prod

def block(q,k=2):
    n=q+1
    # x_i are cumulative returns in units log 2. shift factors act on measures.
    a={(0,)*n:1}
    for m,j in [(i,0) for i in range(1,2**n)]+[(2**(n-1),i) for i in range(1,k+1)]:
        b=defaultdict(int)
        for x,w in a.items():
            b[x]-=w*2**j
            b[tuple(t+((m>>i)&1) for i,t in enumerate(x))]+=w
        a={x:w for x,w in b.items() if w}
    intervals=list(combinations(range(n+1),2))
    for edges in combinations(intervals,q):
        d=defaultdict(int)
        for x,w in a.items():
            y=(0,)+x
            d[tuple(y[j]-y[i] for i,j in edges)]+=w
        assert not any(d.values())
    for j in range(k+1):
        d=defaultdict(F)
        for x,w in a.items(): d[x[:-1]]+=w*F(2)**(j*(x[-1]-x[-2]))
        assert not any(d.values())
    # Nonzero log via prime valuation, no floating point or exponentiation of big weights.
    for p in (3,5,7,11,13,17,19,23,29,31,37,41,43):
        v=0
        for x,w in a.items():
            h=max(x)
            z=2**h+sum(2**(h-t) for t in x)
            while z%p==0: z//=p;v+=w
        if v: break
    assert v
    print('q',q,'atoms',len(a),'joint projections',len(list(combinations(intervals,q))),'prime',p,'valuation',v)

def cycle(q,L):
    m=2*q+1
    N=(2*m+2)*L
    hist=defaultdict(int)
    for signs in product((-1,1),repeat=m):
        path=[0]
        for r in [1]*(2*L)+[v for s in signs for v in [-s]*L+[s]*L]:
            path.append(path[-1]+r)
        for i in range(N):
            low=path[i]
            for j in range(i,N+1):
                low=min(low,path[j])
                hist[i,j]+=prod(signs)*(path[i]-low)
    for (i,j),v in hist.items():
        assert v==max(0,min(L,4*L-i,j-2*m*L)-max(0,2*L-i))
    return len(hist)

for q in (1,2,3):
    block(q)
    print('deterministic windows',sum(cycle(q,l) for l in range(1,6)))

def integral_check(m):
    # Integrate in z independently using every possible intersection of affine pieces.
    for v in range(8*m+9):
        t=F(v,4)
        lines=[(0,F(0)),(0,F(1)),(-1,F(4)),(1,t-2*m),(-1,F(2))]
        pts={F(0),F(2+2*m)}
        for (a,b),(c,d) in combinations(lines,2):
            if a!=c and 0<(d-b)/(a-c)<2+2*m: pts.add((d-b)/(a-c))
        def f(z): return max(0,min(1,4-z,z+t-2*m)-max(0,2-z))
        points=sorted(pts)
        area=sum((f(x)+f(y))*(y-x)/2 for x,y in zip(points,points[1:]))
        u=t-2*m+4
        assert area==(max(F(0),u)**2-2*max(F(0),u-2)**2+max(F(0),u-4)**2)/4
    return v+1

print('integrals',sum(integral_check(2*q+1) for q in range(1,11)))
