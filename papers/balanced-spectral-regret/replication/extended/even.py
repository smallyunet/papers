"""Same-side rows. Outward grid, integer evaluation, rational error margins."""
from verify import Q,cos,sin
import numpy as np
assert __debug__
N=64
P=10**8
def check(sign):
 d,s,t=np.indices((N+1,)*3,dtype=np.int64)
 ok=(d+s+t<=((4*N)//3 if sign<0 else N)+3)
 if sign<0:ok&=(2*d+s+2*t<=2*N+5)&(2*d+2*s+t<=2*N+5)
 d,s,t=d[ok],s[ok],t[ok]
 def tab(f,n):return np.array([int(P*f(i)) for i in range(n+1)],np.int64)
 val=0
 for j,w in zip([147672,295805,444910],[4602,3527,1871]):
    z=Q(j,100000)
    def sc(i):return sin(z*i/(2*N))/(z*i/(2*N)) if i else Q(1)
    phi=tab(lambda i:sin(z*(1+sign*Q(i,2*N)))*sc(i),2*N)
    amp=tab(lambda i:sc(i)**2,N)
    c=tab(lambda i:cos(z*(2+sign*Q(i,N))),4*N)
    v=c[2*d+s+t]*amp[s]//P*amp[t]//P
    v=(v*int(P*z*z)//P)*s*t//(N*N)
    val=val+w*(4*(phi[d+s]*phi[d+t]//P)-v)
 # Loss 0.018 for functions with norm <=1, derivatives <=4,16.
 # Scale by 70 for z^2 times the trigonometric average.
 bound=val-180*(4*P+(70*P*s*t+N*N-1)//(N*N))
 a=Q(int(min(bound)),10000*P)-Q(1,100000)-Q(3*2400,8*N*N)
 print('same-side row',sign,float(a))
 assert a>(Q(".80") if sign<0 else Q(".77"))
if __name__=='__main__':
 check(-1);check(1)
