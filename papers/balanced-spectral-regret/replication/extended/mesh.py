"""Common upper chords for the excess of any of the reference laws over B0."""
from verify import *
from certify_limit import repair,vector
import glob
B0=Q('.018019282201')
def law(file):
 q,S,j,w,den=repair(file);assert q==512
 D=rows(S,4*q-1)[1]
 H=D[np.arange(len(D))[:,None],np.array([[0,5],[1,4],[2,3]])[j]]
 ha=hist(S,w,q)
 hs=[0]*(4*q+1)
 for r,b in zip(H,w):
    for i in r:hs[i]+=int(b)
 assert sum(hs)==2*den
 return hs,[a-b for a,b in zip(ha,hs)],den
def mesh():
 z=[1050000];h=[1476720,2958050,4449100]
 while z[-1]<7500000:
    d=min(abs(z[-1]-a) for a in h)
    z.append(min(7500000,z[-1]+min(25000,60+d//22)))
 return z
def build(make):
 files=['primal512.json']+sorted(glob.glob('laws/n*.json')+glob.glob('laws/b*.json')+glob.glob('laws/d*.json'))
 L=[law(f) for f in files]
 print(len(files),len(mesh()),flush=True)
 den=L[0][-1];assert all(t[-1]==den for t in L)
 # dot products of small digits, then reconstruct with arbitrary precision
 coeff=np.array([u for h in L for u in h[:2]],dtype=np.int64)
 def chunk(X):
    return [(X//(10**(6*k)))%10**6 for k in range(3)]
 Z=mesh();zs=[Q(a,10**6) for a in Z]
 C=np.array([vector(t,512) for t in zs]).T
 V=np.zeros((len(coeff),len(zs)),object)
 for i,U in enumerate(chunk(coeff)):
    for j,P in enumerate(chunk(C)):
        V+=(U@P).astype(object)*10**(6*(i+j))
 # negative entries reconstructed modulo 10^18
 V-=(coeff@(C<0).astype(np.int64)).astype(object)*10**18
 M=40;X,D=rows(library(M,True),4*M)
 extra={} if make else json.load(open('far7.json'))
 if make:
    from game import Game
    g=Game(M,True)
 I=[]
 for i,z in enumerate(zs):
    lo=8*(sin(2*z)/(2*z))**2-2
    if safe_cont(z):lo=max(lo,projected(0,z)[0])
    elif z<Q('1.29'):
        if make:extra[str(z)]=[round(a*W) for a in g.lp([np.cos(float(z)*g.lin)],idx=g.sym)[3]]
        y=np.array(extra[str(z)],np.int64)
        assert len(y)==81 and max(abs(int(t)) for t in y)<100*W
        c=trig(z,M)
        s=int(min(sum(c[j] for j in D.T)-sum(y[j] for j in X.T)))
        lo=max(lo,Q(2*sum(map(int,y))-int(y[0])-int(y[-1]),M*W)+Q(s,W)-8*z*z/(6*M*M))
    sinc=sin(z/512)/(z/512)
    ell=max(z-zs[max(0,i-1)],zs[min(len(zs)-1,i+1)]-z)
    T=[]
    for k in range(len(L)):
        val=(V[2*k,i]+sinc*V[2*k+1,i])/(den*W)
        r=(val-lo+ERR+Q(44,8)*ell**2)/(8*z*z)-B0
        T.append(-((-r*10**12)//1))
    I.append(T)
 if make:json.dump(extra,open('far7.json','w'))
 print('mesh certified',max(r[0] for r in I),len(extra))
 if make:json.dump([Z,I],open('mesh.json','w'))
 else:assert [Z,I]==json.load(open('mesh.json'))
if __name__=='__main__':build(sys.argv[1]=='make')
