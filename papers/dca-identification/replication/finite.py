"""Finite-horizon analytical examples. Python stdlib only."""
from decimal import Decimal as D, getcontext
import csv
getcontext().prec=60

def residual(b):
    # Log-uniform on [-b,b]; interpolate log growth in G at three symmetric log knots.
    x=b/D(2).sqrt()
    u,v=(-x).exp(),x.exp()
    # P(g)=a(g-1)+c(g-1)^2
    c=(x/(v-1)+x/(u-1))/(v-u)
    a=x/(v-1)-c*(v-1)
    def integral(t):
        return t*t/2-a*(t.exp()-t)-c*((2*t).exp()/2-2*t.exp()+t)
    cuts=(-b,-x,D(0),x,b)
    return sum(abs(integral(i)-integral(j)) for i,j in zip(cuts,cuts[1:]))/(2*b)

def anchors(T,q,b):
    # anchor at day 0 plus p freely placed points, radius R, degree q-p.
    if q>=T-1: return D(0),T-1,0
    best=(D('Infinity'),0,0)
    for p in range(q+1):
        radius=max(0,-((p+1-T)//(2*p+1)))
        z=b*radius
        rho=(z.exp()-1)/(z.exp()+1)
        d=q-p
        err=4*(-(1-rho).ln()-sum(rho**j/j for j in range(1,d+1)))
        best=min(best,(min(err,2*z),p,radius))
    return best

def compute(T,q,sigma):
    b=sigma*D(3).sqrt()
    eps=residual(b)
    grid,p,radius=anchors(T,q,b)
    linear=2*max(0,T-q-1)*eps
    return (T,q,sigma,p,radius,grid*10000,linear*10000,min(grid,linear)*10000)

if __name__=='__main__':
    with open('finite.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['months','q','monthly_log_sd','extra_anchors','radius','grid_log_bp','C2_log_bp','combined_log_bp'])
        for T in (120,240):
            for sigma in (D('0.05'),D('0.10')):
                for q in range(1,49):
                    row=compute(T,q,sigma)
                    w.writerow([*row[:5],*(f'{v:.10g}' for v in row[5:])])
