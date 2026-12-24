"""Offline exact tests for order-upper.md and order-lower.md. No external packages."""
from fractions import Fraction as F
from itertools import combinations
from math import comb, prod, lcm
from collections import defaultdict

def signed(q):
    d = 2*q
    m = 4*d*d
    nodes = [0,1]+[4*i*i for i in range(1,d+1)]
    w = {x:F(1,prod(x-y for y in nodes if y != x)) for x in nodes}
    w = {x:v/w[0] for x,v in w.items()}
    b = sum(v for v in w.values() if v>0)
    assert 1<=b<2 and w[1]<0
    for j in range(d+1):
        assert sum(v*x**j for x,v in w.items())==0
    for j in range(d+1):
        for t in range(j+1):
            # Probability of a specified string of length j with t ones.
            assert sum(v*F(comb(m-j,x-t) if x>=t else 0,comb(m,x))
                       for x,v in w.items())==0
    # Check every subset cardinality. Update hypergeometric probabilities recursively.
    parts=w.copy()
    for h in range(m+1):
        gap=sum(parts.values())/b
        assert 0<=gap<=1 and (gap==0)==(h<=d)
        if h<m:
            parts={x:z*F(m-h-x,m-h) for x,z in parts.items() if z}
    assert gap==1/b
    return m,{x:-v/b for x,v in w.items()}

def kernel(q,L):
    d=q//2+1
    vals=[]
    for k in range(L+1):
        x=1-F(2*k,L)
        a,b=F(1),x
        y=F(d)
        for i in range(1,d):
            y+=2*(d-i)*b
            a,b=b,2*x*b-a
        r=(y/(d*d))**2
        assert (k>0 or r==1) and 0<=r<=1
        if k: assert r<=F(L,d*d*k)**2
        vals.append(r)
    for _ in range(q+1):
        vals=[b-a for a,b in zip(vals,vals[1:])]
    assert not any(vals)
    return L+1

def windows():
    m,w=signed(1)
    per={x:v/comb(m,x) for x,v in w.items()}
    den=lcm(*(p.denominator for p in per.values()))
    s=3*m
    n=3*s
    gaps=[[0]*(n+1) for _ in range(n)]
    samples=0
    for x,p in per.items():
        weight=int(p*den)
        for ones in combinations(range(m),x):
            samples+=1
            path=list(range(s+1))+[s]*s
            for i in range(m):
                path.extend((s-1 if i in ones else s+1,s,s))
            for i in range(n):
                low=path[i]
                g=gaps[i]
                for j in range(i+1,n+1):
                    if path[j]<low: low=path[j]
                    g[j]+=weight*(path[i]-low)
    vals=[gaps[i][j] for i in range(n) for j in range(i+1,n+1)]
    assert min(vals)==0
    assert all(F(gaps[i][n],den)==-w[0] for i in range(s,2*s))
    print('q=1 deterministic schedules',samples,'windows',len(vals),'positive',sum(x>0 for x in vals),'negative',sum(x<0 for x in vals))

# G=2^(r/2), r=-3,1,5,9. To check E[G^j] cancel the common 2^(-3j/2).
r=(-3,1,5,9)
p0=[F(t,85) for t in (64,0,21,0)]
p1=[F(t,85) for t in (0,84,0,1)]
def moment(p,j): return sum(v*4**(t*j) for t,v in enumerate(p))
def mean(p): return sum(x*y for x,y in zip(p,r))
def law(v):
    a=(v-mean(p0))/(mean(p1)-mean(p0))
    p=[(1-a)*x+a*y for x,y in zip(p0,p1)]
    assert mean(p)==v and min(p)>=0
    for j in range(3): assert moment(p,j)==moment(p0,j)==moment(p1,j)
    return p
def track(v,steps,e=0):
    dist={(e,0):F(1)}
    for step in range(steps):
        nxt=defaultdict(F)
        for (err,z),mass in dist.items():
            p=law(v-F(1,2)*((err>0)-(err<0)))
            for t,y in zip(r,p):
                nxt[err+t-v,z+t]+=y*mass
        dist=nxt
    return dist
def slot(sign):
    out=defaultdict(F)
    for (e,x),p in track(F(sign,2),2).items():
        for (f,y),b in track(F(-sign,2),2).items():
            for (g,z),c in track(0,2,e+f).items():
                out[x+y+z,g]+=p*b*c
    assert sum(out.values())==1
    return out
if __name__=='__main__':
    for q in (1,2,3,4,8,16):
        m,w=signed(q)
        print('q',q,'slots',m,'full OR gap',float(-w[0]),'all subset sizes and all patterns through',2*q,'pass')
    print('Fejer rational values',sum(kernel(q,L) for q in range(1,31) for L in (33,64,129)))
    windows()
    a,b=slot(1),slot(-1)
    assert a==b
    print('conditional k=2 feedback, identical terminal states',len(a),'total mass',sum(a.values()))
