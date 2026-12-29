"""Proposal engine only. No optimality decision is made in floating point."""
import numpy as np
import sys,json
from functools import lru_cache
from scipy.optimize import linprog,minimize_scalar
from game import Game
from math import pi,sin,cos
def rules(q):
 return np.array([[[s*q+(j if a=='+' else q-1-j) for s,a in enumerate(code)] for j in range(q)] for code in ['++--','+-+-','+--+']])
def inv(z,k):
 L=2*z;d=k*pi-L;j=k-1;A=j*d;x=d/k;h=(2*k-1)*x
 r=k*j/2*(sin(x)+sin(h)/(2*k-1))
 t=.5*((L/2-A)*cos(x)-k*sin(h)/2)
 return 4*(.5+sin(2*L)/(4*L)-2*(r+t)/L)-2
def limitabc(z):
 k=1 if z<2 else 2
 f=np.array([(2-2*cos(2*z))*(2+2*cos(z)),(2-2*cos(z))*(2+2*cos(2*z)),(2-2*cos(2*z))*(2-2*cos(z))])
 return ((1+sin(z)/z)*.5*sum((4-j)*2*cos(j*z) for j in range(1,4))*.5+((1+sin(z)/z)+(1-sin(z)/z)*f/4-2)-inv(z,k))/(8*z*z)
def dist(s,q):
 h=np.zeros(4*q)
 for i in range(4):
    for j in range(i):h+=np.bincount(s[:,i]-s[:,j],minlength=4*q)/len(s)
 return h
def oracle(q,z):
 i=np.argsort(np.cos(z*(np.arange(2*q)+.5)/q))
 return np.array([sorted([2*q-1-a,2*q-1-b,2*q+a,2*q+b]) for a,b in zip(i[:q],i[::-1][:q])])
class Model:
 def __init__(self,q):
    self.q=q
    if q:
        self.F=np.stack([dist(s,q) for s in rules(q)])
        self.grid=np.arange(4*q)/q
 def cost(self,z):
    q=self.q
    return np.cos(self.grid*z)/(32*q*q*sin(z/(2*q))**2)
 @lru_cache(None)
 def oracle(self,z):
    return dist(oracle(self.q,z),self.q)
 def abc(self,z):
    if not self.q:return limitabc(z)
    return (self.F-self.oracle(z))@self.cost(z)
 def peaks(self,H,bands):
    peaks=[]
    for l,r in bands:
        if self.q:
            choices={tuple(self.oracle(z)) for z in np.linspace(l,r,251)}
            for h in choices:
                d=H-h
                a=minimize_scalar(lambda z:-d@self.cost(z),bounds=(l,r),method='bounded',options={'xatol':1e-11})
                peaks.append((-a.fun,a.x))
        else:
            a=minimize_scalar(lambda z:-H@limitabc(z),bounds=(l,r),method='bounded',options={'xatol':1e-11})
            peaks.append((-a.fun,a.x))
    return sorted(peaks,reverse=True)
 def searchabc(self):
    bands=[(1.42,1.5707963),(2.805,3.13)]
    if self.q:bands+=[(4.22,4.68)]
    Z=[z for l,r in bands for z in np.linspace(l,r,12)]
    for it in range(27):
        A=np.c_[np.array([self.abc(z) for z in Z]),-np.ones(len(Z))]
        s=linprog([0,0,0,1],A_ub=A,b_ub=np.zeros(len(Z)),A_eq=[[1,1,1,0]],b_eq=[1],options={'dual_feasibility_tolerance':1e-10,'primal_feasibility_tolerance':1e-10})
        assert s.success,s.message
        p=s.x[:3];v=s.fun;m=-s.ineqlin.marginals
        peaks=self.peaks(p@self.F if self.q else p,bands)
        if peaks[0][0]<v+1.5e-10 or it==26:break
        Z=[t for t,w in zip(Z,m) if w>1e-10]+[z for a,z in peaks if a>v+1e-11]
    eq=self.peaks(self.F.mean(0) if self.q else np.ones(3)/3,bands)[0]
    return dict(q=self.q,wa=p.tolist(),a=v,ap=peaks[0][0],da=[[float(t),float(w)] for t,w in zip(Z,m) if w>1e-10],e=eq[0],ze=eq[1])
 def full(self,d):
    q=self.q;g=Game(q)
    bands=[(1.41,1.55),(2.82,3.07),(4.31,4.60)]
    Z=list(np.r_[np.linspace(1.45,1.5,7),np.linspace(2.93,2.99,7),np.linspace(4.37,4.54,13)])
    for it in range(25):
        C=np.array([self.cost(z) for z in Z])
        v,J,w,y,m,gap=g.lp(C,np.array([self.oracle(z)@c for z,c in zip(Z,C)]),tol=6e-10)
        g.J=np.union1d(g.init,J)
        H=np.bincount(g.D[J].ravel(),weights=np.repeat(w,6),minlength=4*q)
        peaks=self.peaks(H,bands)
        if max(peaks)[0]-v<8e-10 or it==24:break
        Z=[z for z,t in zip(Z,m) if t>1e-9]+[z for u,z in peaks if u>v+2e-10]
    print('full',q,v,max(peaks),w[~g.g[J]].sum(),flush=True)
    assert g.g[J].all()
    d.update(v=v,vp=max(peaks)[0],w=w.tolist(),S=g.S[J].tolist(),y=y.tolist(),j=[0]*len(w),dv=[[float(z),float(t)] for z,t in zip(Z,m) if t>1e-10])
if __name__=='__main__':
 for q in map(int,sys.argv[1:]):
    try:
        model=Model(q)
        d=model.searchabc()
        print('ABC',q,d['a'],d['ap'],d['e'],np.round(d['wa'],6),flush=True)
        if q>20:model.full(d)
        json.dump(d,open(f'cert/p{q}.json','w'))
    except Exception:
        import traceback;traceback.print_exc()
