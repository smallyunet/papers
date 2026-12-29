"""Integer and rational verification for the continuous minimax game. No floating result is used on replay."""
import json,sys,math
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
from lower import select,library,rows
from math import factorial
assert __debug__
W=10**15;BIG=10**36
def atan(n):
    a=sum(Q((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(50))
    return a,Q(1,101*n**101)
pi=Q('3.141592653589793238')
p,a=atan(5);t,b=atan(239)
assert pi<16*p-4*(t+b)<16*(p+a)-4*t<pi+Q(1,10**18)
assert Q(31**160,factorial(160))<Q(1,10**40)
@lru_cache(50000)
def cs(x):
    assert abs(x)<=31
    c=s=0;u=1
    a,b=x.numerator,x.denominator
    for i in range(159,-1,-1):
        c,s=u-s*a,c*a;u*=b*max(1,i)
    return c*BIG//(u//b),s*BIG//(u//b)
def sin(x):return Q(cs(x)[1],BIG)
def cos(x):return Q(cs(x)[0],BIG)
def vector(z,m):
    c,s=cs(z/m);a,b=BIG,0;values=[]
    assert 4*z<=31 and m<=4096
    for i in range(4*m+1):
        values.append(a*W//BIG)
        a,b=(a*c-b*s)//BIG,(a*s+b*c)//BIG
    return np.array(values,dtype=np.int64)
def anti(z,k):
    L=2*z;d=k*pi-L;j=k-1;A=j*d
    assert 1<=k<=3 and d>0 and d+k*Q(1,10**18)<Q(35,100)*k and 2*(A+j*k*Q(1,10**18))<L
    x=d/k;h=(2*k-1)*x
    r=(sin(x)*k*j+sin(h)*j*k/(2*k-1))/2
    t=((L/2-A)*cos(x)-k*sin(h)/2)/2
    return 4*(Q(1,2)+sin(2*L)/(4*L)-2*(r+t)/L)-2
def lower(file):
    d=json.load(open(file))
    y=np.array([round(Q(str(t))*W) for t in d['y']],dtype=np.int64)
    q=(len(y)-1)//2
    assert 16<=q<=4096 and q&(q-1)==0 and len(y)==2*q+1 and np.max(abs(y))<=W
    atoms=[(Q(str(z)),Q(str(w))) for z,w in d['atoms']]
    assert len(atoms)==3 and sum(w for z,w in atoms)==1 and all(w>0 and z>1 for z,w in atoms)
    c=np.zeros(4*q+1,dtype=np.int64);ref=Q(0)
    for k,(z,w) in enumerate(atoms,1):
        C=vector(z,q)
        c+=np.array([int(int(x)*w/(8*z*z)) for x in C],dtype=np.int64)
        ref+=w*anti(z,k)/(8*z*z)
    assert np.max(abs(c))<W
    # residual check with recursive pruning. Errors in 6 sampled coefficients
    # absorbed in the child-to-parent bound as well as in final lower bound.
    tol=Q(str(d.get('tol','3e-9')));threshold=-int(W*tol)
    bad=select(y,c,threshold,(W+q*q-1)//(q*q)+100)
    assert len(bad)==0
    val=Q(2*sum(map(int,y))-int(y[0])-int(y[-1]),q*W)-tol-ref-Q(1,6*q*q)-Q(1,10**12)
    print('lower',q,'floor e-12',val*10**12//1,flush=True)
    return val
def repair(file):
    f=json.load(open(file));q=f['q'];S=np.array(f['S'],int)
    H,D=rows(S,4*q-1)
    assert np.all(S//q==np.arange(4)) and np.all(S.sum(1)==8*q-2)
    assert all(w>0 for w in f['w'])
    scale=10**14
    w=np.array([int(Q(str(x))*q*scale) for x in f['w']],dtype=np.int64)
    counts=np.zeros(2*q,dtype=np.int64)
    for h in H.T:np.add.at(counts,h,w)
    if max(counts)>2*scale:
        v=int(max(counts));w=np.array([int(x)*2*scale//v for x in w],dtype=np.int64)
        counts*=0
        for h in H.T:np.add.at(counts,h,w)
    deficits=2*scale-counts
    assert min(deficits)>=0
    A=[];B=[];T=[];i=0;j=q
    while i<q and j<2*q:
        step=min(deficits[i],deficits[j])
        if step:A.append([i,j,4*q-1-j,4*q-1-i]);B.append(step);T.append(0)
        deficits[i]-=step;deficits[j]-=step
        if not deficits[i]:i+=1
        if not deficits[j]:j+=1
    assert not any(deficits)
    S=np.r_[S,np.array(A,dtype=int).reshape(-1,4)]
    w=np.r_[2*w,np.array(B,dtype=np.int64)]
    J=np.array(f['j']+T,dtype=int)
    assert len(S)==len(J)==len(w) and np.all((J>=0)&(J<3))
    H,D=rows(S,4*q-1);den=2*q*scale
    assert np.all(S//q==np.arange(4)) and np.all(S.sum(1)==8*q-2)
    assert np.all(w>=0) and sum(map(int,w))==den and 6*den<2**62
    counts*=0
    for h in H.T:np.add.at(counts,h,w)
    assert np.all(counts==4*scale)
    return q,S,J,w,den
def upper(file,target):
    q,S,J,w,den=repair(file)
    H,D=rows(S,4*q-1)
    same=np.array([[0,5],[1,4],[2,3]])[J]
    allc=np.zeros(4*q+1,dtype=np.int64);samec=allc.copy()
    for row,t,I in zip(D,w,same):
        np.add.at(allc,row,t);np.add.at(samec,row[I],t)
    diff=allc-samec
    assert min(diff)>=0 and sum(map(int,diff))==4*den
    lpfile='far.json'
    doc= json.load(open(lpfile))
    M=40;R=library(M,True);X,DX=rows(R,4*M)
    def far(z):
        key=str(z)
        y=np.array(doc[key],dtype=np.int64)
        assert len(y)==2*M+1 and max(abs(y))<100*W
        c=vector(z,M)
        gap=min(sum(c[h] for h in DX.T)-sum(y[h] for h in X.T))
        return Q(2*sum(map(int,y))-int(y[0])-int(y[-1]),M*W)+Q(int(gap)-12,W)-8*z*z/(6*M*M)
    @lru_cache(None)
    def gap(z):
        C=vector(z,q)
        def dot(v):return Q(sum(int(x)*int(y) for x,y in zip(v,C)),W*den)
        v=dot(samec)+sin(z/q)/(z/q)*dot(diff)
        if Q('1.397')<=z<=Q('1.56'):lo=anti(z,1)
        elif Q('2.795')<=z<=Q('3.10'):lo=anti(z,2)
        elif Q('4.21')<=z<=Q('4.63'):lo=anti(z,3)
        elif Q('.95')<=z<Q('1.397') or Q('2.70')<=z<Q('2.795'):lo=far(z)
        else:lo=8*(sin(2*z)/(2*z))**2-2
        return v-lo-8*z*z*target+Q(1,10**12)
    def check(a,b,depth=0):
        if max(gap(a),gap(b))+Q(44,8)*(b-a)**2<=0:return
        assert depth<22,(float(a),float(b),float(gap(a)),float(gap(b)))
        c=(a+b)/2;check(a,c,depth+1);check(c,b,depth+1)
    assert Q(18,1000)<target<Q(19,1000)
    check(Q('0.13'),Q('7.5'))
    print('upper',q,str(target),gap.cache_info(),len(doc),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='lower':lower(sys.argv[2])
    else:upper(sys.argv[2],Q(sys.argv[3]))
