from verify import *
from scipy.optimize import linprog
from itertools import product
assert __debug__
Z,A=json.load(open('mesh.json'))
Z=np.array(Z,np.int64);A=np.array(A,np.int64)
L=np.maximum(np.r_[0,np.diff(Z)],np.r_[np.diff(Z),0])
atoms=np.array([1476720,2958050,4449100],np.int64)
w=np.array([4602,3527,1871],np.int64)
D=abs(Z[:,None]-atoms);i=D.argmin(1)
def proof(make):
 data={} if make else json.load(open('mid.json'))
 m=10**20
 for a in product((-1,1),repeat=3):
    b=np.array(a,np.int64)
    h=(10000*b[i]-w@b)*10**5-4000*D.min(1)-(7*L*L+999)//1000
    if make:
        sol=linprog(h/1e9,A_ub=-A.T*1e-7,b_ub=np.zeros(A.shape[1]),A_eq=np.ones((1,len(Z))),b_eq=[1])
        assert sol.success
        data[str(a)]=np.rint(-sol.ineqlin.marginals*1e7).astype(np.int64).tolist()
    x=np.array(data[str(a)],np.int64)
    assert min(x)>=0 and sum(map(int,x))<60000000 and max(abs(A.ravel()))<10**11
    m=min(m,int(min(h*100000-A@x)))
 print('universal floor',m/1e14)
 assert m > -17316*10**8
 if make:json.dump(data,open('mid.json','w'))
 # grid, outward cells, bound second derivatives for interpolation at the 3 atoms
 n=128;P=10**9;y=np.arange(n//2,n+1,dtype=np.int64);a=y[:,None,None];b=y[None,:,None];c=np.arange(n//2+1,dtype=np.int64)[None,None,:]
 ok=(a+1>=b)&(b+c+2>=a)&(a+b+c<=2*n+3)&(a+b+3>=n+c)
 t=0
 for z,r in zip(atoms,w):
    u=Q(int(z),10**6)
    h=np.array([int(-cos(2*u*j/n)*P) for j in range(n+1)],np.int64)
    k=np.array([int(sin(u*j/n)**2*P) for j in range(n+1)],np.int64)
    p=np.array([P]+[int((sin(u*j/n)/(u*j/n))**2*P) for j in range(1,n+1)],np.int64)
    t=t+((h[a]*k[b]//P)*p[c]//P)*r
 bound=Q(int(t[ok].min()),10000*P)-Q(1,10**7)-Q(3*81,8*n*n)
 print('middle lower',float(bound))
 assert bound>Q('.02913')
if __name__=='__main__':proof(sys.argv[1]=='make')
