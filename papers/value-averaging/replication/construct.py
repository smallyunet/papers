"""Sharp linear-target VA witnesses, no dependencies outside the standard library."""
from fractions import Fraction as Q
from math import lcm
import csv
from pathlib import Path

def design(T):
    assert T>=3
    n=T-1
    m=n//2
    a,b,u,v=([Q(0)]*(m+2) for _ in range(4))
    if n%2:
        a[m+1]=Q(1)
        top=m
    else:
        a[m]=b[m]=Q(1)
        u[m]=Q(2*m)
        top=m-1
    for i in range(top,0,-1):
        b[i]=a[i+1]
        u[i]=v[i]=4*i*b[i]
        a[i]=(2*u[i]+u[i+1])/(2*i+1)-b[i]
        assert a[i]>=1
    x=[Q(0),1/a[1]]
    for i in range(1,m+1):
        x.append(x[-1]+u[i])
        if i<=top:x.append(x[-1]+v[i])
    order=[j for i in range(1,m+1) for j in (2*i,2*i-1)]
    if n%2:order.append(n)
    z=[Q(0)]+[x[j] for j in order]
    c=[(z[t-1]-z[t])/t for t in range(1,T)]
    c.append(-a[m+1] if n%2 else -a[m]-b[m])
    z.append(z[-1]-T*c[-1])
    V=sum(abs(t*r) for t,r in enumerate(c,1))
    assert V>=1
    eps=1/Q(16*V**3)
    # Independent verification of the first-order slopes, sorted by reserve.
    w=[Q(0)]*n
    for j,rank in enumerate(order):w[rank-1]=c[j+1]
    s=Q(0)
    for i in reversed(range(n)):
        s+=w[i]
        assert s==(b[(i+1)//2] if i%2 else -a[i//2+1])
    f=Q(0)
    for i in range(n):
        f+=s*(x[i+1]-x[i])
        assert f==-1 if i%2==0 else f>=1
        s-=w[i]
    return c,x,z,eps

def exact(c,x,eps):
    # Integer common denominator H for returns and test budgets.
    r=[eps*w for w in c]
    B=[eps*q for q in x[1:]]
    H=lcm(*(w.denominator for w in r+B))
    bs=[int(w*H) for w in B]
    W=[H+v for v in bs]
    D=scale=H
    for j,w in enumerate(r,1):
        num=int(w*H)
        assert H+num>0
        target=j*scale
        nxt=scale*H
        W=[(v+scale)*H+num*min(v,target) for v in W]
        D=D*(H+num)+nxt
        scale=nxt
    delta=[v-D-b*(scale//H) for v,b in zip(W,bs)]
    for j,v in enumerate(delta):
        assert (-1 if j%2==0 else 1)*v*4*eps.denominator**2>=3*scale*eps.numerator**2
    return delta,scale

def example(T):
    c,x,z,eps=design(T)
    d,S=exact(c,x,eps)
    print(T, 'c=',c,'x=',x,'eps=',eps)
    print('scaled margin', [float(Q(v,S)/eps**2) for v in d])
if __name__=='__main__':
    with Path('verified.csv').open('w') as f:
        writer=csv.writer(f)
        writer.writerow(['T','reversals','max_abs_return','min_abs_margin_over_eps_squared','signs'])
        for T in [*range(3,41),50,60,80,100]:
            c,x,z,eps=design(T)
            d,S=exact(c,x,eps)
            writer.writerow([T,T-2,float(eps*max(map(abs,c))),float(Q(min(map(abs,d)),S)/eps**2),''.join('+' if v>0 else '-' for v in d)])
        print('Exact checks passed')
