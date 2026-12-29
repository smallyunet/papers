"""Folded row generation for the stationary minimax regret game."""
from itertools import combinations
import numpy as np,sys,json
from scipy.optimize import linprog,minimize_scalar
from scipy.sparse import csr_matrix
def library(q,end=False):
 n=4*q-1+end
 rows=[]
 for a in range(n//2+1):
    b,c=np.triu_indices(n+1,k=int(not end))
    d=2*n-a-b-c
    ok=(b>=a+1-end)&(d>=c+1-end)&(d<=n)&(a+d<=n)
    rows.append(np.array([a+np.zeros(ok.sum(),int),b[ok],c[ok],d[ok]]).T)
 return np.vstack(rows).astype(np.int32)
class Game:
 def __init__(self,q,end=False):
    self.q=q;self.n=n=4*q-1+end;self.end=end
    S=self.S=library(q,end);self.H=np.minimum(S,n-S)
    self.X=csr_matrix((np.ones(S.size),self.H.ravel(),np.arange(0,S.size+1,4)),shape=(len(S),n//2+1))
    self.b=np.full(n//2+1,2./q)
    if end:self.b[[0,-1]]=1/q
    self.g=np.all((S>=q*np.arange(4))&(S<q*(1+np.arange(4))+end),axis=1)
    self.D=S[:,[1,2,3,2,3,3]]-S[:,[0,0,0,1,1,2]]
    self.lin=np.arange(n+1)/q
    self.sym=np.flatnonzero(S[:,0]+S[:,3]==n)
    self.init=np.flatnonzero(self.g&(S[:,0]+S[:,3]==n)&((S[:,1]-S[:,0]==q)|(S[:,0]+S[:,1]==2*q-1+end)))
    self.J=self.init
 def cost(self,z):
    return np.cos(z*self.lin)/(8*z*z if self.end else 32*self.q**2*np.sin(z/(2*self.q))**2)
 def sums(self,c,ix=None):
    return sum(c[h] for h in (self.D if ix is None else self.D[ix]).T)
 def lp(self,C,V=None,idx=None,face=False,tol=2e-9):
    q=self.q;k=len(C)
    J=self.J if idx is None else idx
    if V is None and k==1:C=C[0]
    for it in range(140):
        if V is not None:
            mat=np.c_[np.array([self.sums(c,J) for c in C]),-np.ones(k)]
            obj=np.r_[np.zeros(len(J)),1.]
            eq=np.c_[self.X[J].toarray().T,np.zeros(len(self.b))]
            kw=dict(A_ub=mat,b_ub=V)
        else:
            obj=self.sums(C,J);eq=self.X[J].T;kw={}
        for acc in [1.e-10,1.e-9,1.e-8]:
            r=linprog(obj,A_eq=eq,b_eq=self.b,**kw,options={'dual_feasibility_tolerance':acc,'primal_feasibility_tolerance':acc})
            if r.success:break
        if not r.success:raise ValueError(r.message)
        y=r.eqlin.marginals
        if V is None:c=C;m=None;w=r.x
        else:m=-r.ineqlin.marginals;c=m@C;w=r.x[:-1]
        gap=self.sums(c)-self.X@y
        if face:gap[~self.g]=np.inf
        if gap.min()>=-max(tol,2*acc):
            return r.fun,J[w>1e-9],w[w>1e-9],y,m,gap
        add=np.argpartition(gap,min(len(gap)-1,4*q))[:4*q]
        J=np.union1d(J,add[gap[add]<-tol*.2])
        if len(J)>max(25*q,800):
            J=np.union1d(J[gap[J]<1e-5],add)
    raise ValueError('no convergence')
 def oracle(self,z):
    return self.lp([self.cost(z)],idx=self.sym)
