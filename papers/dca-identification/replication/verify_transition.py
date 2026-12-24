"""Finite algebra and numerical cross-checks. No network, data, or simulation."""
from fractions import Fraction as F
from math import comb, prod, exp, log, ceil, sqrt, acosh, cos, acos, pi
from itertools import product
from decimal import Decimal as D
def quad(f,a,b,points=None,epsabs=1e-12):
    def simpson(left,right):
        return (right-left)*(f(left)+4*f((left+right)/2)+f(right))/6
    def adapt(left,right,whole,tol,depth):
        mid=(left+right)/2
        x,y=simpson(left,mid),simpson(mid,right)
        if abs(x+y-whole)<15*tol:
            return x+y+(x+y-whole)/15
        assert depth>0
        return adapt(left,mid,x,tol/2,depth-1)+adapt(mid,right,y,tol/2,depth-1)
    pts=[a]+(points or [])+[b]
    return sum(adapt(x,y,simpson(x,y),epsabs/len(pts),36) for x,y in zip(pts,pts[1:]))
from finite import compute,residual,anchors

def signed(d):
    grid=[0,1]+[4*i*i for i in range(1,d+1)]
    m=4*d*d
    w={x:F(prod(-z for z in grid if z),prod(x-z for z in grid if x!=z)) for x in grid}
    b=sum(z for z in w.values() if z>0)
    assert 1<=b<2
    for j in range(d+1):
        assert sum(z*x**j for x,z in w.items())==0
    for h in range(m+1):
        gap=sum(z*F(comb(m-x,h),comb(m,h)) for x,z in w.items())/b
        assert 0<=gap<=1
    return {x:z/b for x,z in w.items()}

def tensor(d,g):
    w=signed(d)
    # Each x denotes the number of one bits, not a location.
    a={xs:prod(w[x] for x in xs)/2**(g-1) for xs in product(w,repeat=g)}
    assert sum(z for z in a.values() if z>0)==1
    assert sum(z for z in a.values() if z<0)==-1
    assert a[(0,)*g]>=F(2,4**g)
    for rs in product(range(d+2),repeat=g):
        if sum(rs)<g*(d+1):
            assert prod(sum(v*comb(x,r) for x,v in w.items()) for r in rs)==0
    # Equal per-bit weights within groups. Direct log versus Laplace transform.
    def integrand(t):
        if not t: return 0.
        return exp(-t)*prod(sum(float(v)*exp(-t*x*(j+1)) for x,v in w.items()) for j in range(g))/(2**(g-1)*t)
    direct=-sum(float(v)*log(1+sum((j+1)*x for j,x in enumerate(xs))) for xs,v in a.items())
    integral=quad(integrand,0,100,points=[.001,.01,.1,1,10],epsabs=1e-12)
    assert direct>0 and abs(direct-integral)<1e-10
    return len(a)

def logcosh(t):
    return t+log((1+exp(-2*t))/2)

def check_or(h,k):
    factors=[]
    b=k
    while 2*b<=h:
        degree=ceil(6*k*sqrt(h/b))
        factors.append((b,degree,logcosh(degree*acosh((h+b)/(h-b)))))
        b*=2
    r=k+sum(d for b,d,v in factors)
    B=32*h
    Dg=ceil(sqrt(512*B/h))
    vals=[]
    for t in range(B+1):
        if t==0: lt=0.
        elif t<=k: lt=-float('inf')
        else:
            lt=log(comb(t-1,k))
            for b,d,v in factors:
                y=abs((h+b-2*t)/(h-b))
                lt+=(logcosh(d*acosh(y)) if y>1 else log(max(1e-300,abs(cos(d*acos(y))))))-v
        if 1<=t<=h: assert lt<=-k-2*log(1+t)
        if t>h: assert lt<=r*log(128*t/h)
        vals.append(lt)
    assert vals[0]==0
    mx=0.
    for H,z in enumerate(vals):
        mx=max(mx,z)
        if H>h: assert mx+r*log(B/(Dg**2*H))<=-r*log(4)+1e-7
    return len(vals)

if __name__=='__main__':
    print('signed measures d=1..12',sum(len(signed(d)) for d in range(1,13)))
    print('tensor count vectors, 16 tests',sum(tensor(d,g) for d in (1,2,3,4) for g in (1,2,3,4)))
    print('OR and cutoff grid',sum(check_or(h,k) for h in (32,64,125,256,1024) for k in (1,2,3,5,8)))
    for sd in (0.05,0.10):
        b=sd*sqrt(3)
        # Compute interpolant by Lagrange form independently of finite.py.
        m=b/sqrt(2)
        nodes=[-m,0,m]
        def fn(x):
            return abs(x-sum(y*prod((exp(x)-exp(z))/(exp(y)-exp(z)) for z in nodes if z!=y) for y in nodes))/(2*b)
        e=quad(fn,-b,b,points=nodes,epsabs=1e-14)
        assert abs(e-float(residual(D(str(b)))))<1e-14
        for T in (120,240):
            for q in range(1,49):
                err,p,R=anchors(T,q,D(str(b)))
                assert (R+1)+p*(2*R+1)>=T
                assert R+p*(2*R-1)<T
                assert err>0
            values=[next(q for q in range(1,49) if compute(T,q,D(str(sd)))[-1]<tol) for tol in (100,10,1)]
            print('T,sd',T,sd,'first q certified under 100,10,1 log bp:',values)
