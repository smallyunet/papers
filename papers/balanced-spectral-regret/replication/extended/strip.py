"""Global boundary argument via finite nonnegative multipliers."""
from verify import *
from scipy.optimize import linprog
import sys
assert __debug__
Z,A=json.load(open("mesh.json")); A=np.array(A,dtype=np.int64)
N=1024;P=10**9
assert Z[0]==1050000 and Z[-1]==7500000 and len(Z)==len(A) and max(map(abs,A.ravel().tolist()))<10**11
z=np.array(Z,dtype=np.int64)
step=np.maximum(np.r_[0,np.diff(z)],np.r_[np.diff(z),0])
assert min(np.diff(z))>0
def tables():
    c,s=np.array([[int(v*P//BIG) for v in cs(Q(t,10**6*N))] for t in Z],np.int64).T
    a=P+z*0;b=z*0
    C=[a];S=[b]
    for j in range(4*N):
        a,b=(a*c-b*s)//P,(a*s+b*c)//P
        C.append(a);S.append(b)
    return C,S
C,S=tables()
def prod(a,b):return a*b//P
def lower(i,j,o):
    # value at a=i/N, c=j/N and b=2-a-c
    k=2*N-i-j-o
    assert 0<=k<=2*N and 0<=j<=N
    sinc=S[j]*(N*10**6)//(z*j) if j else 0*z+P
    f=prod(S[k],sinc)
    return -prod(C[2*i],prod(f,f))-100000-(7*step*step+999)//1000
def extreme():
    # All four radii >=1.69. Interval evaluation over each adjacent frequency cell.
    out=[]
    for i,x in enumerate(Z):
        u=Q(x,10**6);e=Q(int(step[i]),10**6);tol=Q(1,10**10)
        m=sin(2*u)/(2*u);v=(1+sin(4*u)/(4*u))/2-m*m
        a,b=Q('1.69')*(u-e),2*(u+e)
        vals=[cos(a),cos(b)]+[Q((-1)**k) for k in range(7) if a-tol<=k*pi<=b+tol]
        l,r=min(vals)-tol,max(vals)+tol
        dist=max(0,l-m-e-tol,m-e-tol-r)
        y=dist**2-(r-l)**2/4-v-4*e-tol
        out.append(int(y*P/(2*(u+e if y>0 else u-e)**2))-2)
    return np.array(out,np.int64)
def run(make):
    doc={} if make else json.load(open('strip.json'))
    def check(h,name):
        if make:
            res=linprog(h/P,A_ub=-A.T*1e-7,b_ub=np.zeros(A.shape[1]),A_eq=np.ones((1,len(z))),b_eq=[1])
            assert res.success
            w=np.rint(-res.ineqlin.marginals*1e7).astype(np.int64)
            doc[name]=[[int(i),int(w[i])] for i in np.flatnonzero(w)]
        w=np.zeros(A.shape[1],np.int64)
        for i,u in doc[name]:w[i]=u
        assert min(w)>=0 and sum(map(int,w))<60000000
        # h is scaled by 1e9, multipliers by 100, A by 1e12
        return int(min(h*100000-A@w))
    # For extreme we directly use bounds valid at any frequency in the cell.
    ex=check(extreme(),'extreme')
    assert ex>0
    print('extreme gain',ex/1e14,flush=True)
    @lru_cache(None)
    def vertex(i,j,o):return check(lower(i,j,o),str((i,j,o)))
    counts=[0]*12;res=[]
    def visit(i,j,k,d=0):
        if (i+k)*3<2*N-8 or i*20>37*N or i+2*j>2*N:return
        if i>=640 and i+k<=1920 and i+k+j+k<=2*N-8:
            t=min(vertex(u,v,o) for u in (i,i+k) for v in (j,j+k) for o in (0,8))
            if t*N*N> (225*k*k+29*64)*10**14:
                res.append(Q(t,10**14)-Q(225*k*k+29*64,N*N));counts[d]+=1;return
        assert k>=2,(i,j,k,t/1e14)
        for u in [i,i+k//2]:
            for v in [j,j+k//2]:visit(u,v,k//2,d+1)
    for i in [0,1024]:visit(i,0,N)
    if make:json.dump(doc,open('strip.json','w'))
    print('boundary strip checked',vertex.cache_info(),counts,float(min(res)))
if __name__=='__main__':run(sys.argv[1]=='make')
