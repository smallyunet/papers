"""Check the fixed-order game on the entire frequency interval.
Mode make uses a linear solver ONLY to propose prices for difficult off-peak points.
Mode check consumes the saved prices. No optimizer is used for verifying inequalities.
"""
import json,sys,traceback,math
from fractions import Fraction as Q
import numpy as np
from functools import lru_cache
from certify_limit import repair,cos,sin,cs,W,BIG,pi
from lower import library,rows,residual
assert __debug__
ERR=Q(1,10**11)
def rat(x):return Q(str(x))
def grid(x,k=10**11):return Q(round(rat(x)*k),k)
def probs(vec):
 p=[grid(w,10**12) for w in vec]
 p[p.index(max(p))]+=1-sum(p)
 assert min(p)>=0 and sum(p)==1
 return p
def trig(z,m):
 assert 0<z<=10 and 1<=m<=1024
 c,s=cs(z/m);u,v=BIG,0;val=[]
 for _ in range(4*m+1):
    val.append(u*W//BIG)
    u,v=(u*c-v*s)//BIG,(u*s+v*c)//BIG
 return np.array(val,np.int64)
def denom(q,z):
 return 32*q*q*sin(z/(2*q))**2 if q else 8*z*z
def cont_abc(z):
 # E cos of a same-sign pair is cos(kz), that of a different-sign pair has the sinc factor.
 b=sin(z)/z
 return tuple(sum(cos((j-i)*z)*(1 if s[i]==s[j] else b) for i in range(4) for j in range(i+1,4)) for s in ['++--','+-+-','+--+'])
def contanti(z,k):
 L=2*z;d=k*pi-L;j=k-1;A=j*d
 assert 1<=k<=3 and d>0 and d+k*Q(1,10**18)<Q(58,100)*k and 2*(A+j*k*Q(1,10**18))<L
 x=d/k;h=(2*k-1)*x
 r=(sin(x)*k*j+sin(h)*j*k/(2*k-1))/2
 t=((L/2-A)*cos(x)-k*sin(h)/2)/2
 return 4*(Q(1,2)+sin(2*L)/(4*L)-2*(r+t)/L)-2
def safe_cont(z):
 for k in (1,2,3):
    d=k*pi-2*z
    if 0<d and d+k*Q(1,10**18)<Q(58,100)*k and (k-1)*(d+k*Q(1,10**18))<z:return k
 return None
def projected(q,z):
 # Numerator from reflected radii with projections sorted in opposite order
 if not q:return contanti(z,safe_cont(z)),True
 y=sorted(map(int,trig(z,2*q)[1:4*q:2]))
 assert len(y)==2*q
 val=Q(2*sum(a*(a+b) for a,b in zip(y,reversed(y))),q*W*W)-2
 return val, max(abs(a+b) for a,b in zip(y,reversed(y)))<57*W//100
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def hist(S,w,q):
 D=rows(S,4*q-1)[1]
 counts=[0]*(4*q+1)
 for row,t in zip(D,w):
    for i in row:counts[i]+=int(t)
 assert sum(counts)==6*sum(map(int,w))
 return counts
def hrules(q):
 h=[]
 for s in ('++--','+-+-','+--+'):
    A=np.array([[q*i+(j if t=='+' else q-1-j) for i,t in enumerate(s)] for j in range(q)])
    h.append(hist(A,[1]*q,q))
 return h
def bounds(q,make):
 file=f'cert/p{q}.json'
 p=json.load(open(file));assert p['q']==q and (not q or 3<=q<=128)
 aux=f'cert/a{q}.json'
 doc={} if make else json.load(open(aux))
 @lru_cache(None)
 def arrays():
    m=q or 40
    S=library(m,not q)
    return S,rows(S,4*m-int(bool(q)))
 @lru_cache(None)
 def game():
    from game import Game
    return Game(q or 40,not q)
 @lru_cache(None)
 def lp(z):
    k=str(z);M=q or 40
    if make:
        g=game()
        prices=g.lp([np.cos(float(z)*g.lin)],idx=g.sym)[3]
        doc[k]=[round(float(x)*W) for x in prices]
    y=np.array(doc[k],dtype=np.int64)
    assert len(y)==2*M+int(not q) and max(map(lambda t:abs(int(t)),y))<200*W
    H,D=arrays()[1];c=trig(z,M)
    slack=int(min(sum(c[i] for i in D.T)-sum(y[i] for i in H.T)))
    if q:return Q(2*sum(map(int,y)),q*W)+Q(slack,W)
    return Q(2*sum(map(int,y))-int(y[0])-int(y[-1]),M*W)+Q(slack,W)-8*z*z/(6*M*M)
 hasfull=q>20
 if hasfull:
    m,S,J,w,den=repair(file)
    assert m==q and len(S)>0
    hv=hist(S,w,q)
 if q:ha=hrules(q)
 wa=probs(p['wa'])
 @lru_cache(None)
 def abc(z):
    if not q:return cont_abc(z)
    c=list(map(int,trig(z,q)))
    return tuple(Q(dot(h,c),q*W) for h in ha)
 @lru_cache(None)
 def costs(z):
    a=abc(z)
    r=[dot(a,wa),sum(a)/3]
    if hasfull:r.append(Q(dot(hv,list(map(int,trig(z,q)))),den*W))
    return r
 def lower(mix,mode):
    zs=[grid(z) for z,t in mix]
    lam=probs([t for z,t in mix])
    val=[Q(0)]*3
    ref=0
    for z,w in zip(zs,lam):
        assert 1<z<5
        v=w/denom(q,z)
        lo=projected(q,z)[0]
        ref+=v*lo
        for i,a in enumerate(abc(z)):val[i]+=v*a
    if mode=='a':return min(val)-ref-ERR
    if mode=='e':return sum(val)/3-ref-ERR
    assert mode=='v' and q
    y=np.array([round(rat(t)*W) for t in p['y']],dtype=np.int64)
    assert len(y)==2*q and max(abs(int(x)) for x in y)<W
    coeff=np.zeros(4*q+1,np.int64)
    for z,w in zip(zs,lam):
        v=w/denom(q,z)
        coeff+=np.array([int(int(x)*v) for x in trig(z,q)],np.int64)
    gap=int(min(residual(arrays()[0],y,coeff[:4*q])))
    return Q(2*sum(map(int,y)),q*W)+Q(gap,W)-ref-ERR
 low=[lower(p['da'],'a'),lower([[p['ze'],1]],'e')]
 if hasfull:low.append(lower(p['dv'],'v'))
 t=[grid(p['ap'])+Q(1,10**9),grid(p['e'])+Q(1,10**9)]
 if hasfull:t+=[grid(p['vp'])+Q(1,10**8)]
 assert min(t)>Q('0.017') and max(t)<Q('.026')
 @lru_cache(None)
 def gap(z):
    # max across all policies checked at this q; common oracle.
    val=max(x-denom(q,z)*b for x,b in zip(costs(z),t))+ERR
    lo=8*(sin(2*z)/(2*z))**2-2
    if val-lo< -Q('.01'):return val-lo
    if q or safe_cont(z):
        a,valid=projected(q,z)
        if valid:return val-max(a,lo)
    if val-lo< -Q('.001'):return val-lo
    return val-max(lo,lp(z))
 def prove(a,b,level=0):
    if max(gap(a),gap(b))+Q(44,8)*(b-a)**2<=0:return
    assert level<23,(float(a),float(b),float(gap(a)),float(gap(b)))
    h=(a+b)/2
    prove(a,h,level+1);prove(h,b,level+1)
 if q>=4:assert 9<q*pi and 1/denom(q,Q(9))*8+ERR<min(t)
 prove(Q('.14'),Q(10 if q==3 else 9))
 assert all(v<=u for v,u in zip(low,t))
 if make:json.dump(doc,open(aux,'w'))
 B=[int(v*10**11)/1e11 for v in low]
 result=dict(q=q,Alo=B[0],Ahi=float(t[0]),Elo=B[1],Ehi=float(t[1]),endpoints=gap.cache_info().misses,prices=lp.cache_info().misses)
 if hasfull:result.update(Vlo=B[-1],Vhi=float(t[-1]))
 result.update(zip('ABC',map(float,wa)))
 print(result,flush=True)
 return result
if __name__=='__main__':
 for q in map(int,sys.argv[2:]):
    try:
        r=bounds(q,sys.argv[1]=='make')
        json.dump(r,open(f'cert/out{q}.json','w'))
    except Exception:
        print('ERROR',q,flush=True);traceback.print_exc()
