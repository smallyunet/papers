"""Rational certificate over continuous frequencies. Check with -S, no SciPy required."""
from itertools import combinations,accumulate
from fractions import Fraction as Q
from math import comb,lcm
import sys,json
SCALE=10**10
def setup(q):
    n=4*q;m=n-2
    sets=[s for s in combinations(range(n),4) if sum(s)==2*(n-1)]
    # e*4n is an integer. Responses are polynomials in u=(cos(theta)+1)/2.
    V=[list(accumulate(n*int(i in s)-4 for i in range(n-1))) for s in sets]
    good=[j for j,v in enumerate(V) if max(map(abs,v))<n]
    labels=[]
    for signs in ('++--','+-+-'):
        ids=[sets.index(tuple(b*q+(j if s=='+' else q-1-j) for b,s in enumerate(signs))) for j in range(q)]
        assert set(ids)<=set(good)
        assert sorted(x for i in ids for x in sets[i])==list(range(n))
        labels.append([next(i for i in ids if h in sets[i]) for h in range(n)])
    scale=lcm(*(comb(m,i) for i in range(m+1)))
    T=[];a=[1]+[0]*m;b=[-1,2]+[0]*(m-1)
    for k in range(m+1):
        T.append([sum(a[j]*comb(i,j)*(scale//comb(m,j)) for j in range(i+1)) for i in range(m+1)])
        a,b=b,[4*x-2*y-z for x,y,z in zip([0]+b[:-1],b,a)]
    p=[]
    for v in V:
        co=[sum(x*y for x,y in zip(v,v[h:]))*(2 if h else 1) for h in range(m+1)]
        p.append([sum(x*y for x,y in zip(co,row)) for row in zip(*T)])
    return sets,good,labels,p,scale*(4*n)**2
def split(p):
    left=[];right=[];m=len(p[0])-1
    for v in p:
        a=[];b=[]
        for shift in range(m,-1,-1):
            a.append(v[0]<<shift);b.append(v[-1]<<shift)
            v=[x+y for x,y in zip(v,v[1:])]
        left.append(a);right.append(b[::-1])
    return left,right
