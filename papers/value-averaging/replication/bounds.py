from math import log1p,tanh,ceil,inf
def bound(t,d,M=inf,rho=1):
    # analytic upper bounds, numeric evaluation away from equality
    if t<3 or rho==0 or M<=0:return 0
    H=-(t-1)*log1p(-rho) if rho<1 else inf
    for m in range(t-2,0,-1):
        for p in range(1,m//2+1):
            j=t-1-m+2*p
            width=min(M,rho*j*(j+1)/2)
            if (2*d*p>=width if rho==1 else 2*d*p>width*tanh(H/(4*p))):break
        else:
            if rho<1 and any(d*(l-1)>min(M,rho*(t-1-m+l)*(t-m+l)/2)*tanh(H/(4*(l-1))) for l in range(2,m+1)):continue
            return m
    return 0
if __name__=='__main__':
    for n in (36,60,120):
        for bp in [10,25,50,100,200]:
            print(n,bp,[bound(n-1,n*bp/10000,6,r) for r in [1,.2,.1,.05]])
