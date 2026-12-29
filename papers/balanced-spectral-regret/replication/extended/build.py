from fit import *
from fixed import B,FJ,invint,checkroot
import traceback
def make(q,custom=None):
 d,S,p,atoms=setup(q) if custom is None else custom
 v,z,w,c,C,J,err,V=fit(q,S,p,atoms)
 assert min(v)>0 and min(w)>0 and err<1e-12 and all(rad(q,t)==key for t,key in zip(z,atoms)),(q,min(v),min(w),err)
 y,gap=price(Game(q),S,c)
 assert gap>1e-10,(q,gap)
 d=dict(q=q,S=S.tolist(),C=C.tolist(),R=[oracle(q,t).tolist() for t in z],y=[round(x*B) for x in y])
 t=[round(x*B) for x in np.r_[v,y[C],w/(32*q*q*np.sin(z/(2*q))**2),z,V]]
 for i in range(7):
    f,A=FJ(d,t)
    if max(abs(f))<10**14:break
    M=invint(A)
    t=[int(x) for x in (np.array(t,object)-(M@f)//10**15)]
 d['t']=t
 checkroot(d)
 json.dump(d,open(f'witness/r{q}.json','w'))
 print(q,'OK',i,max(abs(f)),gap,flush=True)
if __name__=='__main__':
 for q in map(int,sys.argv[1:]):
    try:make(q)
    except Exception:
        print('FAIL',q,flush=True);traceback.print_exc()
