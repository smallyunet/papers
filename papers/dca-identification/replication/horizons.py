"""Optional spline/Simpson computation of stationary J_T for the specified pair."""
import numpy as np
from scipy.interpolate import CubicSpline
from actual import inputs, cases, evaluate

def compute(mean,sd,sub,limit=240):
    mu,b,h,R,eps,c,ell = inputs(mean,sd)
    diff = float(eps)*np.array(c,dtype=float)
    mu,b,h = map(float,(mu,b,h))
    dx = h/sub
    assert sub%2 == 0
    # The state before step t is at most log(t+1) + t*(mu+b).
    # Shrink the domain with the number of steps left. Beyond the reachable
    # range keep a buffer of 12 mesh widths per step for interpolation.
    t = np.arange(limit+1)
    size = np.ceil((np.log1p(t)+t*(mu+b))/dx).astype(int)+12*(t+1)
    x = dx*np.arange(size[-1]+5*sub)
    soft = np.logaddexp(0,x+mu-b)
    weights = np.ones(sub+1)
    weights[1::2] = 4
    weights[2:-1:2] = 2
    weights /= 3*sub
    def bins(f,n):
        # Each cell is integrated on sub subintervals. No extrapolation.
        y = soft[:n+5*sub]
        assert y[-1] <= x[len(f)-1]
        vals = CubicSpline(x[:len(f)],f)(y)
        avg = np.convolve(vals,weights,'valid')
        return np.array([avg[j*sub:j*sub+n] for j in range(5)])
    def run(sign):
        prev = x[:size[-1]]
        inner = None
        P = 0.04+sign*diff
        for n in range(1,limit):
            length = size[limit-n]
            cells = bins(prev,length)
            one = cells.mean(axis=0)
            if n==1:
                curr = one
            else:
                two = sum(bins(row,length)[i] for i,row in enumerate(P @ inner))
                curr = (one+two)/2
            if n+1 in (3,120,240):
                yield (n+1, (2*curr[0]+one[0])/3+mu-np.log(n+1))
            prev,inner = curr,cells
    plus,minus = dict(run(1)),dict(run(-1))
    return {T: (v,minus[T],(v-minus[T])*1e4) for T,v in plus.items()}

if __name__ == '__main__':
    print('mu,sigma,subdivisions,T,Jplus,Jminus,gap_log_bp',flush=True)
    for mean,sd in cases:
        exact = float(evaluate(mean,sd,48,80)[1])*1e4
        last = {}
        for sub in (4,8,16,32):
            out = compute(mean,sd,sub)
            for T,(jp,jm,gap) in out.items():
                print(f'{mean},{sd},{sub},{T},{jp:.14f},{jm:.14f},{gap:.10e}',flush=True)
                if sub == 32:
                    assert abs(gap-last[T][2]) < 1e-9
                    if T==3:
                        assert abs(gap-exact) < 1e-9
            last = out
