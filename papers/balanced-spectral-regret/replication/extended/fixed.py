"""Explicit integer approximation for a small box around a spectral saddle."""
from fractions import Fraction as Q
import numpy as np
from math import factorial
from lower import rows
B=10**48
assert __debug__ and Q(1, factorial(80))<Q(1,10**90)
def cs(t,q):
    # arguments in [0,1], degree 79
    a,b=int(t),B*q
    u=1;c=s=0
    for i in range(79,-1,-1):
        c,s=u-a*s,a*c
        u*=max(i,1)*b
    return c*B//(u//b),s*B//(u//b)
def trig3(t,q):
    assert 20<q<=160 and B<t<5*B
    c,s=cs(t,q)
    a,b=B,0;co=[];si=[]
    for j in range(4*q):
        co.append(a);si.append(b)
        a,b=(a*c-b*s)//B,(a*s+b*c)//B
    return [[*co],[-j*x//q for j,x in enumerate(si)],[-j*j*x//(q*q) for j,x in enumerate(co)]],[16*q*q*(B-c),16*q*s,16*c]
def FJ(d,t):
    q=d['q'];S=np.array(d['S']);C=d['C'];R=d['R']
    H,D=rows(S,4*q-1)
    a=len(S);l=len(C);k=len(R);n=a+l+2*k+1;u=a+l;v=u+k
    assert len(t)==n
    p=t[:a];y=d['y'].copy()
    for j,x in zip(C,t[a:u]):y[j]=x
    m=t[u:v];z=t[v:-1];V=t[-1]
    F=[0]*n;A=np.zeros((n,n),object)
    X=np.eye(2*q,dtype=int)[H].sum(1)[:,C].astype(object)
    A[:l,:a]=B*X.T
    F[:l]=(A[:l,:a]@np.array(p,object)//B-2*B//q).tolist()
    A[l:l+a,a:u]=-B*X
    F[l:l+a]=[-sum(y[h] for h in r) for r in H]
    F[u]=-B
    for i,(r,w,zz) in enumerate(zip(R,m,z)):
        K,T=trig3(zz,q)
        DD=rows(np.array(r),4*q-1)[1]
        W=np.array(K,object)[:,D].sum(2)
        U=np.array(K,object)[:,DD].sum((1,2))//q
        F[l:l+a]=[x+int(h)*w//B for x,h in zip(F[l:l+a],W[0])]
        F[u]+=T[0]*w//B
        A[l:l+a,u+i]=W[0];A[l:l+a,v+i]=W[1]*w//B
        A[u,u+i]=T[0];A[u,v+i]=T[1]*w//B
        G=W@np.array(p,object)//B-U-np.array(T,object)*V//B
        for e in range(2):
            j=u+1+2*i+e
            F[j]=int(G[e]);A[j,:a]=W[e];A[j,-1]=-T[e];A[j,v+i]=G[e+1]
    return np.array(F,object),A
def inverse(A):
    return np.rint(np.linalg.inv(np.array(A,float)/B)*1e15).astype(object)
def invint(A):
    return np.vectorize(int,otypes=[object])(inverse(A))
def rank(A):
    A=[list(map(int,r)) for r in A];i=0
    for j in range(len(A[0])):
        t=next((t for t in range(i,len(A)) if A[t][j]),None)
        if t is None:continue
        A[i],A[t]=A[t],A[i]
        for h in range(i+1,len(A)):
            if A[h][j]:
                f=A[h][j];g=A[i][j]
                r=[x*g-y*f for x,y in zip(A[h],A[i])]
                from math import gcd
                d=gcd(*r) or 1
                A[h]=[x//d for x in r]
        i+=1
    return i
def checkroot(d):
    q=d['q'];S=np.array(d['S']);C=d['C'];R=d['R'];k=len(R);a=len(S);l=len(C);u=a+l;v=u+k
    t=d['t'];n=len(t);r=10**26 # radius 1e-22
    assert n<=900 and k<=8 and len(set(C))==l and min(C)>=0 and max(C)<2*q
    assert all(type(x)==int and abs(x)<5*B for x in t+d['y'])
    assert len(d['y'])==2*q and min(t[:a]+t[u:v])>r and 17*B//1000<t[-1]<19*B//1000
    assert S.dtype.kind=='i' and np.all(S//q==np.arange(4)) and np.all(S.sum(1)==8*q-2)
    assert np.all(S[:,0]+S[:,3]<=4*q-1)
    H=rows(S,4*q-1)[0];X=np.eye(2*q,dtype=int)[H].sum(1)
    assert rank(np.vstack((X,np.ones(2*q,int))))==l and rank(X[:,C])==l
    O=np.eye(4*q,dtype=int)[S].sum(1);O=O[:,:2*q]-O[:,2*q:][:,::-1];O=O[O.any(1)]
    assert len(O)==0 or rank(O)==len(O)
    for T in R:
        T=np.array(T);assert T.shape==(q,4) and T.dtype.kind=='i'
        assert np.all(np.diff(T)>0) and np.all(T.sum(1)==8*q-2) and np.array_equal(np.sort(T.ravel()),np.arange(4*q))
    f,A=FJ(d,t)
    M=invint(A);L=max(abs(M).sum(1))
    err=10**12 # in units of 1e-48
    assert max(abs(M@f))+L*err<r*10**15//2
    # verify inverse quality using sparse columns
    D=np.zeros_like(M)
    for j in range(n):
        ix=np.flatnonzero(A[:,j])
        D[:,j]=M[:,ix]@A[ix,j]
        D[j,j]-=B*10**15
    assert max(abs(D).sum(1))+L*n*(err+10**7*r)<B*10**15//2,(L,n)
    return True
