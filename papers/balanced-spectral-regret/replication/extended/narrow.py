from lower import *
from scipy.optimize import linprog,minimize_scalar
from scipy.sparse import csr_matrix
from math import pi
from design import inv
from certify_limit import repair
def near(q,y,c,t=.25):
    P=select(y,c,(t+1.01)/q**2,1.001/q**2)
    S=children(P,8*q)
    S=S[np.all(S%2==1,axis=1)]//2
    S=S[np.all(S//q==np.arange(4),axis=1)]
    return S
def coeff(file):
 q,S,j,w,den=repair(file)
 w=w.astype(float)/den
 D=rows(S,4*q-1)[1];H=D[np.arange(len(D))[:,None],np.array([[0,5],[1,4],[2,3]])[j]]
 h=np.bincount(D.ravel(),weights=w.repeat(6),minlength=4*q)
 k=np.bincount(H.ravel(),weights=w.repeat(2),minlength=4*q)
 return np.r_[k,h-k]
def fun(z):
 q=512;c=np.cos(z*np.arange(4*q)/q)/(8*z*z)
 return np.r_[c,c*np.sinc(z/q/np.pi)]
def loss(h,z):
 return h@fun(z)-inv(z,round(z/1.48))/(8*z*z)
def setup(q=512):
 d=json.load(open('price512.json'));y=np.array(d['y']);atoms=d['atoms']
 c=sum(w*np.cos(z*np.arange(4*q+1)/q)/(8*z*z) for z,w in atoms)
 S=np.array(json.load(open("primal512.json"))["S"]); P=(S[:,None,:]+sig).reshape(-1,4); S=np.unique(P[np.all(P//q==np.arange(4),axis=1)],axis=0)
 i=np.arange(q)
 S=np.r_[S,np.array([i,i+q,3*q-1-i,4*q-1-i]).T]
 H,D=rows(S,4*q-1)
 same=np.array([[0,5],[1,4],[2,3]])
 gamma=sum(w*(1-np.sinc(z/q/np.pi))*np.cos(z*D/q)/(8*z*z) for z,w in atoms)
 j=np.argmin(gamma[:,same].sum(2),axis=1)
 H2=D[np.arange(len(D))[:,None],same[j]]
 def objective(z):
    sinc=np.sinc(z/q/np.pi)
    return ((sinc*np.cos(z*D/q).sum(1)+(1-sinc)*np.cos(z*H2/q).sum(1))-inv(z,round(z/1.48)))/(8*z*z)
 X=csr_matrix((np.ones(S.size),H.ravel(),np.arange(0,S.size+1,4)),shape=(len(S),2*q))
 from scipy.sparse import hstack
 A=hstack((X.T,np.zeros((2*q,1))))
 return S,j,objective,A
def adjust(f,name):
 q=512;S,j,g,A=cache
 Z=[1.47672,2.95805,4.4491]
 for it in range(12):
    T=np.array([g(z)-f(z) for z in Z])
    res=linprog(np.r_[np.zeros(len(S)),1],A_eq=A,b_eq=np.full(2*q,2/q),A_ub=np.c_[1000*(T-.018),-np.ones(len(Z))],b_ub=np.zeros(len(Z)),method="highs-ipm",options={"ipm_optimality_tolerance":1.e-11,'dual_feasibility_tolerance':1.e-10,'primal_feasibility_tolerance':1.e-10})
    if not res.success:raise ValueError(res.message)
    w=res.x[:-1]
    p=[]
    for l,r in [(1.4,1.55),(2.8,3.09),(4.31,4.56)]:
        a=minimize_scalar(lambda z: f(z)-g(z)@w,bounds=(l,r),method='bounded',options={'xatol':1e-10})
        p.append((-a.fun,a.x))
    if max(p)[0]-res.fun/1000-.018<5e-10 or it==11:break
    Z=[t for v,t in p]+[t for t,m in zip(Z,-res.ineqlin.marginals) if m>1e-7]
 I=w>1e-12
 file='laws/'+name+'.json'
 json.dump(dict(q=q,S=S[I].tolist(),j=j[I].tolist(),w=w[I].tolist()),open(file,'w'))
 h=coeff(file)
 print(name,it,round((max(p)[0]-.018019282201)*1e6,4),[(round(z,5),round((loss(h,z)-.018019282201)*1e6,3)) for v,z in p],flush=True)
def h(a,b,z):
 return -np.cos(2*a*z)*(np.sin(b*z)*np.sinc((2-a-b)*z/np.pi))**2
if __name__=='__main__':
 cache=setup()
 print(len(cache[0]),flush=True)
 for i,a in enumerate([1.14,1.28,1.85]):
    for t in [.00006,.00016,.00035]:
        adjust(lambda z:t*h(a,(2-a)/2,z),f'n{i}-{int(t*1e6)}')
