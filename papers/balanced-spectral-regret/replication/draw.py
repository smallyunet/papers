"""Generate a four-order policy at any integer q>=2 using exact integer draws."""
from certify_limit import repair
from random import Random
from itertools import accumulate
from bisect import bisect_right
from functools import lru_cache
from collections import Counter
import sys
@lru_cache(None)
def tables(M):
    m,S,J,W,den=repair(f'primal{M}.json')
    assert m==M
    return S.tolist(),J.tolist(),list(accumulate(map(int,W))),int(den)
def decrement(r,m,t):
    # systematic draw on a circle of m-1 ticks, 2 complete revolutions
    assert all(0<=i<m for i in r) and sum(r)==2*(m-1)
    out=[]
    for a in r:
        out.append(a-int(t<a))
        t=(t-a)%(m-1)
    return out
def draw(q,rng,M=512):
    S,J,cum,den=tables(M)
    i=bisect_right(cum,rng.randrange(den))
    k=(q+M-1)//M
    m=M*k
    u=rng.randrange(k)
    r=[(s%M)*k+(u if j in (0,J[i]+1) else k-1-u) for j,s in enumerate(S[i])]
    if rng.randrange(2):r=[m-1-t for t in reversed(r)]
    while m>q:
        r=decrement(r,m,rng.randrange(m-1))
        m-=1
    assert sum(r)==2*q-2 and all(0<=t<q for t in r)
    return tuple(j*q+t+1 for j,t in enumerate(r))
if __name__=='__main__':
    rng=Random(20261229)
    for m in range(3,70):
        r=sorted([rng.randrange(m),rng.randrange(m)])
        r+=[m-1-a for a in r]
        A=[decrement(r,m,t) for t in range(m-1)]
        assert all(min(a)>=0 and max(a)<m-1 and sum(a)==2*(m-2) for a in A)
        assert all(sum(r[i]-a[i] for a in A)==r[i] for i in range(4))
    for m in (256,512):
        for q in [2,11,33,63,255,256,257,511,512,513,1024,2049]:
            for _ in range(8):draw(q,rng,m)
    print('integer draws checked')
    for q in map(int,sys.argv[1:]):print(q,draw(q,rng))
