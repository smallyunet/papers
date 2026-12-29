"""Cross-pair cost bounds for every optimal continuum spectrum."""
from verify import Q,sin
from middle import proof
import numpy as np
assert __debug__
if __name__=='__main__':proof(False)
N=200
x=np.arange(2*N+1)
def ref():
 A=0
 for z,w in zip([1476720,2958050,4449100],[4602,3527,1871]):
    u=Q(z,10**6)
    c=np.array([int(sin(u*(i+N)/(2*N))*(sin(u*(i-N)/(2*N))/(u*(i-N)/(2*N)) if i!=N else 1)*10**9) for i in range(2*N+1)],np.int64)
    A=A+(c[:,None]*c[None,:]//10**9)*w
 return A
def check():
 A=ref()
 # secants are uniform averages of sine, so second derivatives bounded by z^2/3
 err=Q(18,1000)+Q(2*7,8*N*N)+Q(1,10**7)
 def bounds(H):
    return Q(int(H.min()),10**13)-err,Q(int(H.max()),10**13)+err
 t=min(bounds(A[:N+1,:N+1])[0],bounds(A[N:,N:])[0])
 assert t>Q('.248')
 assert bounds(A)[0]>Q('.04')
 assert bounds(A[50:N+1,50:N+1])[0]>Q('.34')
 margins=[]
 def joint(a,b):
    return np.r_[A[N+a:N+b+1,:N+1],A[N-b:N-a+1,N:]]
 for i in range(N):
    l,h=bounds(joint(i,i+1))
    assert h>l>0
    assert (h+l-t<0 or (h+l-t)**2<4*h*l)
    assert h*Q(i+1,2*N-i-1)<Q('.33')
    margins.append(float((h+l-t)**2-4*h*l))
 print('secants certified',float(t),max(margins))
if __name__=='__main__':check()
