"""Integer/rational saddle proof. A numerical inverse only proposes a preconditioner."""
import sys,json,traceback
import numpy as np
from fixed import *
from verify import trig,denom,pi,projected,sin,ERR,library,W,hist
from lower import residual
from functools import lru_cache
from pathlib import Path
assert __debug__
def certify(q,make=False):
    d=json.load(open(f'witness/r{q}.json'));assert q==d['q']
    checkroot(d)
    S=np.array(d['S']);a=len(S);R=d['R'];k=len(R);t=d['t'];p=t[:a];m=t[-2*k-1:-k-1];z=t[-k-1:-1];V=Q(t[-1],B)
    y=d['y'].copy()
    for j,x in zip(d['C'],t[a:a+len(d['C'])]):y[j]=x
    assert sum(p)<2*B and sum(m)<B and max(map(abs,y))<B
    Y=np.array([x*W//B for x in y],np.int64)
    K=np.array([sum(int(x)*b for x,b in zip(r,m))*W//(B*B) for r in zip(*(trig3(zz,q)[0][0] for zz in z))],np.int64)
    G=library(q)
    assert np.all(S[1:,0]*((4*q)**2)+S[1:,1]*(4*q)+S[1:,2]>S[:-1,0]*((4*q)**2)+S[:-1,1]*(4*q)+S[:-1,2])
    def key(T):return (T[:,0]*4*q+T[:,1])*4*q+T[:,2]
    J=np.flatnonzero(np.isin(key(G),key(S)))
    assert np.array_equal(G[J],S)
    vals=residual(G,Y,K);assert max(abs(vals[J]))<100
    vals[J]=10**16
    slack=int(min(vals))
    assert slack>100
    H=hist(S,p,q)
    def dot(c):return sum(int(x)*b for x,b in zip(c,H))
    ds=[]
    for zz,T in zip(z,R):
        center=Q(zz,B);r=Q(1,3000);T=np.array(T)
        def crossing():
            for l in range(1,4*q):
                for j in [1,2,3,4]:
                    lo=2*j*pi*q/l;hi=lo+Q(1,10**14)
                    if center+r>=lo and center-r<=hi:return True
            return False
        while crossing():
            r/=2;assert r>Q(1,10**5)
        ys=list(map(int,trig(center,2*q)[1:4*q:2]))
        idx=sorted(range(2*q),key=ys.__getitem__)
        assert min(ys[j]-ys[i] for i,j in zip(idx,idx[1:]))>10
        assert max(abs(ys[i]+ys[j]) for i,j in zip(idx,idx[::-1]))<W*57//100
        expected={tuple(sorted((2*q-1-i,2*q-1-j,2*q+i,2*q+j))) for i,j in zip(idx[:q],idx[::-1][:q])}
        assert set(map(tuple,T))==expected
        K,T2=trig3(zz,q);d2=K[2];DD=rows(T,4*q-1)[1]
        curvature=Q(dot(d2),B*B)-Q(sum(d2[i] for i in DD.ravel()),q*B)-V*Q(T2[2],B)
        assert curvature+ERR+200*r<0,(float(curvature),float(center))
        ds.append((center-r,center+r))
    # endpoint prices. The LP is used for generation only.
    fname=f'witness/f{q}.json'
    doc={} if make else json.load(open(fname))
    @lru_cache(None)
    def arrays():return rows(G,4*q-1)
    @lru_cache(None)
    def game():
        from game import Game
        return Game(q)
    @lru_cache(None)
    def gap(u):
        c=trig(u,q);v=Q(dot(c),W*B)-V*denom(q,u)+ERR
        lo=8*(sin(2*u)/(2*u))**2-2
        if v-lo<-Q('.001'):return v-lo
        h,valid=projected(q,u)
        if valid:return v-max(lo,h)
        key=str(u)
        if make:
            g=game()
            prices=g.lp([np.cos(float(u)*g.lin)],idx=g.sym)[3]
            doc[key]=[round(float(x)*W) for x in prices]
        y=np.array(doc[key],dtype=np.int64);assert len(y)==2*q and max(abs(int(i)) for i in y)<200*W
        X,D=arrays()
        s=int(min(sum(c[i] for i in D.T)-sum(y[i] for i in X.T)))
        return v-max(lo,Q(2*sum(map(int,y)),q*W)+Q(s,W))
    def check(a,b,level=0):
        if max(gap(a),gap(b))+Q(44,8)*(a-b)**2<0:return
        assert level<26,(float(a),float(b),float(gap(a)),float(gap(b)))
        h=(a+b)/2;check(a,h,level+1);check(h,b,level+1)
    assert V>Q('.017') and 8/denom(q,Q(9))+ERR<V
    last=Q('.14')
    for left,right in sorted(ds):
        assert left>last
        check(last,left);last=right
    check(last,Q(9))
    if make:json.dump(doc,open(fname,'w'))
    out=dict(q=q,value=float(V),support=a,contacts=k,slack=(slack-100)/W,points=gap.cache_info().misses,frequency=' '.join('%.10f'%(x/B) for x in sorted(z)))
    print('OK',out,flush=True)
    return out
if __name__=='__main__':
 import csv
 out=[];failed=[]
 for q in map(int,sys.argv[2:]):
    try:out.append(certify(q,sys.argv[1]=='make'))
    except Exception:print('FAIL',q,flush=True);failed.append(q);traceback.print_exc()
 assert not failed,failed
 with open('exact.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
