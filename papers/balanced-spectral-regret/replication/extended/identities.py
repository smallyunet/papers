"""Exact independent small-calendar checks. These supplement the analytic identities."""
from fractions import Fraction as F
from itertools import combinations
assert __debug__
def check(q):
 # exp(i*z/(2q))=(3+4i)/5. Work with z² J so no division by an angle.
 C={0:F(1)};S={0:F(0)}
 for j in range(1,8*q+1):
    C[j]=(3*C[j-1]-4*S[j-1])/5
    S[j]=(4*C[j-1]+3*S[j-1])/5
    C[-j]=C[j];S[-j]=-S[j]
 counts=[0]*5
 for a,b,c in combinations(range(1-4*q,4*q,2),3):
    d=-(a+b+c)
    if d<=c or d>=4*q:continue
    X=[a,b,c,d]
    m=sum(abs(x)>2*q for x in X);counts[m]+=1
    raw=sum(C[x-y] for x,y in combinations(X,2))
    assert 2*raw+4==sum(C[x] for x in X)**2+sum(S[x] for x in X)**2
    mirror=sum((C[x]+C[y])**2 for x,y in [(a,b),(c,d)])-2
    assert raw-mirror==-2*C[a+b]*(1-C[a+c])*(1-C[a+d])
    if m not in (0,4): continue
    if abs(d)>abs(a):X=[-v for v in X[::-1]]
    if X[1]>0:
        u,v,w=X[1:]
        D=2*q-u-v-w;B=u+v;T=u+w
    else:
        D,r,s,t=sorted(abs(abs(x)-2*q) for x in X)
        B=r-D;T=s-D
    sign=1 if m else -1
    assert min(D,B,T)>=0 and 2*D+2*B+T<=4*q and 2*D+B+2*T<=4*q
    assert (D+B+T<=2*q if m else 3*(D+B+T)<=8*q)
    l,h,j,k=[2*q+sign*(D+p) for p in (0,B,T,B+T)]
    assert sorted(X) in [sorted([-l,h,j,-k]),sorted([l,-h,-j,k])]
    def f(x):return C[x]-C[2*q]
    J=sum(f(x) for x in X)**2-2*sum(f(x)**2 for x in X)+sum(S[x] for x in X)**2
    assert J==4*(f(l)*f(k)+f(h)*f(j))-4*C[l+k]*(1-C[B])*(1-C[T])
 return counts
if __name__=='__main__':
 rows=[check(q) for q in range(2,11)]
 print('exact phase identity checks by m',list(map(sum,zip(*rows))))
