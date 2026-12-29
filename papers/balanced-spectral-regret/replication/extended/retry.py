from build import *
def retry(q):
 d,S,p,atoms=setup(q)
 g=Game(q);m=Model(q)
 c=sum(w*g.cost(z) for z,w in d['dv'])
 sl=g.sums(c)-g.X@np.array(d['y'])
 J=np.flatnonzero(sl<2e-6)
 A=g.X[J].toarray().T
 Z=[z for z,w in d['dv']]
 for it in range(30):
    C=np.array([g.cost(z) for z in Z])
    G=np.array([g.sums(c,J)-m.oracle(z)@c for c,z in zip(C,Z)])
    scale=1e4
    s=linprog(np.r_[np.zeros(len(J)),1],A_eq=np.c_[A,np.zeros(2*q)],b_eq=g.b,A_ub=np.c_[(G-.018)*scale,-np.ones(len(Z))],b_ub=np.zeros(len(Z)),options={'dual_feasibility_tolerance':1e-10,'primal_feasibility_tolerance':1e-10})
    if not s.success:print('break',s.message);break
    val=s.fun/scale+.018
    v=s.x[:-1];ids=J[v>1e-8];v=v[v>1e-8];w=-s.ineqlin.marginals
    atoms={}
    for z,t in zip(Z,w):
        if t<1e-8:continue
        k=rad(q,z)
        x,b=atoms.get(k,(0,0));atoms[k]=((x*b+z*t)/(b+t),b+t)
    try:
        vv,zz,ww,c,C,_,err,V=fit(q,g.S[ids],v,atoms)
        print(q,it,len(v),min(vv),min(ww),err,flush=True)
        if min(vv)>0 and min(ww)>0 and err<1e-12 and all(rad(q,t)==key for t,key in zip(zz,atoms)):
            make(q,(d,g.S[ids],v,atoms));return
    except Exception as e:print(str(e)[:120])
    H=np.bincount(g.D[ids].ravel(),weights=np.repeat(v,6),minlength=4*q)
    peaks=m.peaks(H,[(1.41,1.55),(2.82,3.07),(4.31,4.60)])
    Z=[z for z,t in zip(Z,w) if t>1e-9]+[z for a,z in peaks if a>val+1e-15]
    Z=list(dict.fromkeys(Z))
for q in map(int,sys.argv[1:]):retry(q)
