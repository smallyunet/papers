from search import *
from itertools import product
import time
sig=np.array([r for r in product(range(-1,2),repeat=4) if sum(r)==0],np.int32)
def children(S,n):
    if not len(S):return np.empty((0,4),dtype=np.int32)
    # every valid sorted child has a sorted predecessor within 1. Account for reflection.
    A=(S[:,None,:]*2+sig).reshape(-1,4)
    A=A[(A[:,0]>=0)&(A[:,3]<=n)&np.all(A[:,:-1]<=A[:,1:],1)]
    j=A[:,0]+A[:,3]>n; A[j]=n-A[j,::-1]
    key=A.astype(np.int64)@np.array([(n+1)**2,n+1,1,0])
    return A[np.unique(key,return_index=True)[1]]
def rows(S,n):
    return np.minimum(S,n-S),S[:,[1,2,3,2,3,3]]-S[:,[0,0,0,1,1,2]]
def residual(S,y,c):
    H,D=rows(S,len(c)-1)
    return sum(c[h] for h in D.T)-sum(y[h] for h in H.T)
def select(y,c,t,taylor,base=16):
    n=len(c)-1
    if n<=4*base:S=library(n//4,True)
    else:
        diff=max(0,max(2*y[1::2]-y[::2][:-1]-y[::2][1:]))
        prev=select(y[::2],c[::2],t+taylor+2*diff,4*taylor,base)
        S=children(prev,n)
    return S[residual(S,y,c)<=t]
