"""Construct two stationary examples. Compute ell_2 and the signed T=3 gap."""
from decimal import Decimal as D, localcontext
from math import comb
from collections import defaultdict

cases = [('0.005','0.05'), ('0.005','0.10'), ('0.0002','0.10')]

def sinhc(x):
    return (x.exp()-(-x).exp())/(2*x) if x else D(1)

def inputs(mean, sd):
    mu, b = D(mean), D(sd)*D(3).sqrt()
    lo = (mu-b).exp()
    m = mu.exp()*sinhc(b)
    var = (2*mu).exp()*sinhc(2*b)-m*m
    z = m+var/(m-lo)
    p = (z-m)/(z-lo)
    assert lo < m < z <= (mu+b).exp()
    drift = p*lo.ln()+(1-p)*z.ln()
    h = 2*b/5
    R = h.exp()
    c = {(0,0): D(1)}
    for i,j,x,y,k in [(1,0,0,0,1),(1,0,0,1,1),(0,1,0,0,1),
                      (0,1,0,0,R),(0,1,0,0,R**2)]:
        new = defaultdict(D)
        for (u,v),a in c.items():
            new[u+i,v+j] += a
            new[u+x,v+y] -= k*a
        c = new
    eps = D('0.9')/(25*max(map(abs,c.values())))
    coeff = [[c[i,j] for j in range(5)] for i in range(5)]
    for i in range(5):
        for k in range(3):
            assert abs(sum(c[i,j]*R**(k*j) for j in range(5))) < D('1e-22')
        assert abs(sum(c[j,i] for j in range(5))) < D('1e-22')
        assert min(D('0.04')-abs(eps*a) for a in coeff[i]) > 0
    for k in range(9):
        assert abs(sum(c[i,k-i] for i in range(5))) < D('1e-22')
    return mu,b,h,R,eps,coeff,drift

def evaluate(mean,sd,N,precision):
    with localcontext() as ctx:
        ctx.prec = precision
        mu,b,h,R,eps,c,ell = inputs(mean,sd)
        rho = ((abs(mu)+b).exp()+(2*(abs(mu)+b)).exp()-2)/3
        assert rho < 1
        tail = 2*eps/3*sum(abs(x) for row in c for x in row)*rho**(N+1)/((N+1)*(1-rho))
        t = [(-h*a).exp() for a in range(N+1)]
        m = [(-(mu-2*h)*a).exp()*sinhc(h*a/2) for a in range(N+1)]
        def moment(a,j):
            z,w = t[a],t[j]
            return m[a]*m[j]*(z-1)*(z-w)*(w-1)*(w-R)*(w-R*R)
        powers = [sum(comb(a,j)*moment(a,j) for j in range(a+1)) for a in range(N+1)]
        def term(n):
            return sum(comb(n,a)*(-2)**(n-a)*powers[a] for a in range(n+1))/(n*3**n)
        gap = 2*eps/3*sum((-1)**(n+1)*term(n) for n in range(1,N+1))
        return ell, gap, tail

if __name__ == '__main__':
    print('mu,sigma,ell2,J3_plus_minus_in_log_bp,tail48_in_log_bp')
    for mean,sd in cases:
        ell,gap,tail = evaluate(mean,sd,48,80)
        _,other,_ = evaluate(mean,sd,64,110)
        assert abs(gap-other) <= tail and abs(gap)>tail
        print(f'{mean},{sd},{ell:.12f},{gap*10000:.12E},{tail*10000:.3E}')
        mu,b,h,R,eps,c,_ = inputs(mean,sd)
        assert (b-mu).exp() < 1+(mu-b).exp()
        assert 0 < gap < 6*eps*(7*h).exp()*h**5
        assert 6*eps*(7*h).exp()*h**5*10000 < D('0.00163')
