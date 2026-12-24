"""Alternative arithmetic checks. Python 3.10+. No manuscript modules imported."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from collections import Counter
from itertools import product
from math import prod
from pathlib import Path
import csv
getcontext().prec=72
root=Path(__file__).resolve().parent
# The sign of an expression involving logarithms is checked via a rational product.
def check_mass(weights, c):
    for f in (lambda x,y:x,lambda x,y:y,lambda x,y:x+y):
        acc=Counter()
        for (x,y),w in weights.items(): acc[f(x,y)]+=w
        assert not any(acc.values())
    return prod((1+F(2)**(-x)/c+F(2)**(-x-y)/c**2)**w for (x,y),w in weights.items())
# Use the 3-cycle and its reverse, to agree also on sums.
a={(-1,1):1,(0,-1):1,(1,0):1,(-1,0):-1,(0,1):-1,(1,-1):-1}
assert check_mass(a,F(2))==F(66,65)
print('without conditional restriction: ratio 66/65, stationary gap', (D(66)/65).ln()/54)
w=Counter()
for i,j,k,l,m in product(range(2),repeat=5):
    w[i+k,j+l+m-i]+=(-1)**(5-i-j-k-l-m)*2**(1-l+2*(1-m))
w={xy:v for xy,v in w.items() if v}
assert len(w)==13 and all(-2<=min(xy)<=max(xy)<=4 for xy in w)
for x in range(3):
    for j in range(3): assert sum(v*F(2)**(j*y) for (u,y),v in w.items() if u==x)==0
r=check_mass(w,F(1))
assert r.denominator%3**7==0 and r.denominator%3**8!=0
print('Sec 3.1 exact product',r, 'weights',len(w))
def sinh(z):return (z.exp()-(-z).exp())/2
def ell(sd,mu):
    b=D(sd)*D(3).sqrt()
    lo,hi=(mu-b).exp(),(mu+b).exp()
    m=mu.exp()*sinh(b)/b
    v=(2*mu).exp()*sinh(2*b)/(2*b)-m*m
    c=m+v/(m-lo)
    p=(c-m)/(c-lo)
    assert lo<m<c<=hi and 0<p<1
    assert abs(p*(lo-m)**2+(1-p)*(c-m)**2-v)<D('1e-60')
    return p*lo.ln()+(1-p)*c.ln()
for sd in ('0.05','0.10','0.25'):
    print('SD',sd,'ell2',ell(sd,D('0.005')),'critical mean',-ell(sd,D(0)))
# Reconstruct interpolation polynomial via Lagrange basis, integrate its
# absolute discrepancy by the known cubic remainder signs in log coordinates.
def error(b):
    grid=[-b/D(2).sqrt(),D(0),b/D(2).sqrt()]
    knots=[x.exp() for x in grid]
    def integral(t):
        v=t*t/2
        for i,x in enumerate(knots):
            y,z=[a for a in knots if a!=x]
            v-=grid[i]*((2*t).exp()/2-(y+z)*t.exp()+y*z*t)/((x-y)*(x-z))
        return v
    return sum(abs(integral(i)-integral(j)) for i,j in zip([-b]+grid,grid+[b]))/(2*b)
cache={}
def anchor(T,q,p,b):
    radius=next(r for r in range(T) if 1+r+(2*r+1)*p>=T)
    key=(b,radius)
    # Stable positive tail recurrence instead of subtracting a truncated series.
    if key not in cache:
        z=b*radius
        rho=1-2/(z.exp()+1)
        vals=[D(0)]*49
        h=rho**49
        tail=D(0)
        j=49
        if rho<D('0.95'):
            while h>D('1e-64'):
                tail+=h/j
                h*=rho
                j+=1
        else:
            tail=-(1-rho).ln()-sum(rho**j/j for j in range(1,49))
        for j in range(48,-1,-1):
            vals[j]=min(2*z,4*tail)
            if j: tail+=rho**j/j
        cache[key]=vals
    return cache[key][q-p]*10000
rows=list(csv.DictReader((root/'finite.csv').open()))
assert len(rows)==192
for T,sd in product((120,240),('0.05','0.10')):
    b=D(sd)*D(3).sqrt()
    e=error(b)
    out=[]
    for q in range(1,49):
        v=min(anchor(T,q,p,b) for p in range(q+1))
        w=2*(T-1-q)*e*10000
        row,=[a for a in rows if int(a['months'])==T and int(a['q'])==q and D(a['monthly_log_sd'])==D(sd)]
        for key,x in zip(['grid_log_bp','C2_log_bp','combined_log_bp'],[v,w,min(v,w)]):
            assert abs(x-D(row[key]))<D('6e-10')*x,(key,x,row)
        out.append(min(v,w))
    print('T,sd',T,sd,'crossings',[next(i for i,v in enumerate(out,1) if v<tol) for tol in (100,10,1)])
print('192 rows x 3 bound columns checked')

# Independent test of the separable counting argument from (8).
# transform on four two-coordinate blocks, with all states allowed.
# Each block uses a binary anchor a and a binary interior b.
B=4
def value(mask):
    z=[(mask>>i)&1 for i in range(2*B)]
    H=sum(z[::2])
    V=sum((1-z[i])*(1+z[i+1]) for i in range(0,2*B,2))
    ER=1-sum(z[i]*(2+z[i+1]) for i in range(0,2*B,2))
    return (1+V)*(1-H)*ER
x=[value(i) for i in range(1<<(2*B))]
for bit in range(2*B):
    for i in range(len(x)):
        if i&(1<<bit): x[i]-=x[i^(1<<bit)]
degree=max(i.bit_count() for i,v in enumerate(x) if v)
assert degree==5
print('Coordinate count proxy example: observed order',degree,'predicted 2 + 1 + 2 = 5')
# At q=1 check that the non-iid counterexample violates the conditional first moment.
assert sum(wt*F(2)**(y+1) for (x,y),wt in a.items() if x==-1)!=0
print('Smallest n for L>=1 for the two Table 1 support caps:')
for sd in ('0.05','0.10'):
    u=D('0.005')+D(sd)*D(3).sqrt()
    print(sd, int((32*(1+u)).exp())+1)

# Proposition 1. Differentiate p times a polynomial in alpha and omega
# using the exact quotient-rule identities for the three shares.
def derivative(poly,axis,shift):
    out=Counter()
    for (i,j),c in poly.items():
        out[i,j]+=c*((i if axis=='r' else -j)-shift)
        if axis=='r':
            out[i+1,j]-=c*(1+i+j)
        else:
            out[i,j+1]+=c*(1+i+j)
    return {ij:v for ij,v in out.items() if v}
expr={(0,0):-1}
for axis,k in [('s',2),('s',1),('s',0),('r',0)]:
    expr=derivative(expr,axis,k)
assert expr=={(1,1):12,(1,2):-36,(1,3):24}
print('Proposition 1 derivative check passed')
