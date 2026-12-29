from design import *
from lower import rows
from scipy.linalg import qr, null_space
from scipy.optimize import root
from scipy.sparse import hstack
def index(q,S):
 return (S[:,0]*4*q+S[:,1])*4*q+S[:,2]
def rad(q,zz):
 r=np.argsort(np.cos(zz*(np.arange(2*q)+.5)/q))
 return tuple(sorted(tuple(sorted((u,v))) for u,v in zip(r[:q],r[::-1][:q])))
def hd(q,T):
 return np.bincount(rows(T,4*q-1)[1].ravel(),minlength=4*q)
def setup(q):
 d=json.load(open(f'cert/p{q}.json'))
 S=np.array(d['S']);p=np.array(d['w']);H,D=rows(S,4*q-1)
 atoms={}
 for z,w in d['dv']:
    key=rad(q,z)
    x,t=atoms.get(key,(0,0)); atoms[key]=((z*w+x*t)/(t+w),t+w)
 return d,S,p,atoms
def fit(q,S,p,atoms):
 H,D=rows(S,4*q-1)
 X=np.eye(2*q)[H].sum(1)
 C=qr(X,pivoting=True)[2][:np.linalg.matrix_rank(X)]
 J=qr(X[:,C].T,pivoting=True)[2][:len(C)]
 T=np.eye(len(S))[np.setdiff1d(np.arange(len(S)),J)]
 def reset(p):p[J]+=np.linalg.solve(X[J][:,C].T,2/q-X[:,C].T@p)
 p=p.copy();reset(p)
 for v in T:v[J]=np.linalg.solve(X[J][:,C].T,-v@X[:,C])
 Q=np.eye(4*q)[D].sum(1);G=T@Q
 R=[];Z=[];W=[]
 for key,(z,w) in atoms.items():
    R.append(hd(q,oracle(q,z))/q);Z.append(z);W.append(w)
 R=np.array(R);k=len(Z);a=len(T);u=np.arange(4*q)/q
 def unpack(t):return p+t[:a]@T,t[a:a+k],np.r_[t[a+k:],1-t[a+k:].sum()]
 def fun(t):
    v,z,w=unpack(t);z=z[:,None]
    m=32*q*q*np.sin(z/(2*q))**2
    A=np.cos(z*u)/m;B=-np.sin(z*u)*u/m-A/(q*np.tan(z/(2*q)))
    h=v@Q-R;F=(A*h).sum(1)
    return np.r_[F[1:]-F[0],(B*h).sum(1),G@(w@A)]
 t0=np.r_[np.zeros(a),Z,W[:-1]]
 s=root(fun,t0,tol=1e-11)
 v,z,w=unpack(s.x)
 c=np.array([np.cos(t*u)/(32*q*q*np.sin(t/(2*q))**2) for t in z])
 return v,z,w,w@c,C,J,float(np.max(abs(fun(s.x)))),np.sum((v@Q-R[0])*c[0])
def price(g,S,c):
 ids={int(t):j for j,t in enumerate(index(g.q,S))}
 ks=index(g.q,g.S)
 J=np.flatnonzero(np.isin(ks,list(ids)))
 assert np.array_equal(g.S[J],S)
 cost=g.sums(c)
 h=cost-g.X@np.array(json.load(open(f'cert/p{g.q}.json'))['y'])
 A=np.unique(np.r_[J,np.argsort(h)[:6*g.q]])
 mask=np.ones(len(g.S));mask[J]=0
 for _ in range(40):
    res=linprog(np.r_[np.zeros(len(g.b)),-1],A_eq=hstack([g.X[J],np.zeros((len(J),1))]),b_eq=cost[J],A_ub=hstack([g.X[A],mask[A,None]]),b_ub=cost[A],bounds=(None,None),options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
    if not res.success:return None,-1
    y=res.x[:-1];gap=cost-g.X@y;gap[J]=1
    if gap.min()>res.x[-1]-1e-9 or gap.min()>1e-8:return y,gap.min()
    A=np.union1d(A,np.argpartition(gap,3*g.q)[:3*g.q])
 raise RuntimeError()
if __name__=='__main__':
 for q in map(int,sys.argv[1:]):
    d,S,p,atoms=setup(q)
    v,z,w,c,C,J,err,V=fit(q,S,p,atoms)
    y,gap=price(Game(q),S,c)
    print(q,'ok' if min(v)>0 and min(w)>0 and err<1e-12 and gap>1e-10 and all(rad(q,t)==key for t,key in zip(z,atoms)) else 'fail','%.2g %.2g %.2g %.2g %.3g'%(min(v),min(w),gap,err,V-d['v']),np.round(z,5),flush=True)
