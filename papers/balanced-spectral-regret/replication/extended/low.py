"""Exclude all low frequencies for any near-optimal continuum policy."""
from verify import *
from fixed import B
import sys
assert __debug__
def cutoff(make):
 q=64;gq=24
 d=json.load(open('price1024.json'));atoms=[rat(z) for z,w in d['atoms']]
 G=library(q,True);X,D=rows(G,4*q)
 I=library(gq,True);H,T=rows(I,4*gq)
 state={} if make else json.load(open('low.json'))
 cap=Q('.018020')
 thr=Q('.018018')
 if make:
    from game import Game
    from scipy.optimize import linprog
    g=Game(q,True);h=Game(gq,True)
    M=np.stack([g.sums(g.cost(float(u))) for u in atoms],axis=1)
    price=np.interp(np.arange(2*q+1)*1024/q,np.arange(2049),d["y"])
    seed=np.union1d(g.sym,np.flatnonzero(M@np.array([.460223523305,.352720894012,.187055582683])-g.X@price<2/q**2))
 R=[projected(0,z)[0]/(8*z*z)+cap+Q(1,6*q*q) for z in atoms]
 C=[list(map(int,trig(z,q))) for z in atoms]
 def plan(u):
    if make:
        J=seed
        y=g.sums(g.cost(float(u)))
        for it in range(50):
            r=linprog(-y[J],A_eq=g.X[J].T,b_eq=g.b,A_ub=M[J].T,b_ub=np.array(R,float),options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
            assert r.success
            lam=-r.ineqlin.marginals;p=r.eqlin.marginals
            s=M@lam-y-g.X@p
            if s.min()>-1e-8:break
            J=np.union1d(J,np.argpartition(s,4*q)[:4*q])
        w=[] if u<Q('.61') else [round(t*W) for t in h.lp([h.cost(float(u))],idx=h.sym)[3]]
        state[str(u)]=[[round(t*10**10) for t in lam],[round(t*W) for t in p],w]
    return state[str(u)]
 def bound(X,D,y,c,m):
    assert max(map(abs,y))<100*W and len(y)==2*m+1 and len(c)==4*m+1 and max(map(abs,c))<300*W
    y=np.array(y,np.int64);c=np.array(c,np.int64)
    gap=int(min(sum(c[i] for i in D.T)-sum(y[i] for i in X.T)))
    return Q(2*sum(map(int,y))-int(y[0])-int(y[-1]),m*W)+Q(gap,W)
 @lru_cache(None)
 def gap(u):
    ll,y,w=plan(u)
    assert len(ll)==3 and min(ll)>=0 and max(ll)<100*10**10
    lam=[Q(i,10**10) for i in ll]
    c=[int(sum(t*b/(8*z*z) for t,b,z in zip(lam,r,atoms))-int(x)/(8*u*u)) for r,x in zip(zip(*C),trig(u,q))]
    hi=sum(t*h for t,h in zip(lam,R))-bound(X,D,y,c,q)+Q(1,6*q*q)
    lo=(8*(sin(2*u)/(2*u))**2-2)/(8*u*u)
    if w:lo=max(lo,bound(H,T,w,[int(int(x)/(8*u*u)) for x in trig(u,gq)],gq)-Q(1,6*gq*gq))
    return 8*u*u*(hi-lo-thr+Q(1,10**9))
 def visit(a,b,n=0):
    if max(gap(a),gap(b))+Q(44,8)*(b-a)**2<=0:return
    assert n<17,(float(a),float(gap(a)),float(b),float(gap(b)))
    m=(a+b)/2;visit(a,m,n+1);visit(m,b,n+1)
 visit(Q('.06'),Q('1.05'))
 if make:json.dump(state,open('low.json','w'))
 print('low verified',gap.cache_info(),max(max(abs(x) for x in y) for l,y,w in state.values())/W)
def poly():
 for j in range(10000):
    a=Q(j,10000);b=a+Q(1,10000)
    assert ((1+a)*(2-b))**2>32*b*b*(1-a)
 print('strip polynomial verified')
if __name__=='__main__':poly();cutoff(sys.argv[1]=='make')
