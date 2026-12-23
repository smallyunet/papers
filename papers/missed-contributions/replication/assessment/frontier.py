"""Certify both sides of the static commitment benchmark using rational arithmetic."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys,json
base=Path(__file__).resolve().parent
D=F(48,5);scale=10**11
def rates(band):return (F(10,11),F(10,9)) if band==10 else (F(19,20),F(21,20))
def comparators():
    for p,q in combinations(range(12),2):
        for r in range(12):
            if r not in (p,q):yield [0 if i in (p,q) else F(3,5) if i==r else 1 for i in range(12)]
def certify(band):
    a,b=rates(band)
    obj=json.loads((base/f'commit{band}.json').read_text())
    x=[F(t,scale) for t in obj['schedule']]
    assert len(x)==12 and min(x)>=0 and max(x)<=1
    assert len(obj['dual'])==660
    lower=[]
    for (y,raw) in zip(comparators(),obj['dual']):
        assert len(raw)==23 and min(raw)>=0
        u=[F(t,scale) for t in raw]
        w=u[-1]
        c=[xi-w*yi for xi,yi in zip(x,y)]
        for i in range(11):
            c[i]+=a*u[i]-b*u[11+i]
            c[i+1]+=u[11+i]-u[i]
        lower.append(w*D+sum(v*(a**i if v>=0 else b**i) for i,v in enumerate(c)))
    assert len(lower)==660 and min(lower)>=D
    upper=1875*(sum(x)-D)
    z=0;lhs=[F(0)]*12
    for path,wt in obj['witness']:
        q=list(map(F,path));l=F(wt,scale)
        assert len(q)==12 and q[0]==1 and l>=0 and all(a*i<=j<=b*i for i,j in zip(q,q[1:]))
        s=sorted(q,reverse=True)
        assert sum(s[:9])+F(3,5)*s[9]>=D
        z+=l
        lhs=[v+l*p for v,p in zip(lhs,q)]
    lo=1875*(D*z-sum(max(0,t-1) for t in lhs)-D)
    assert lo<=upper
    print(band,len(obj['witness']),float(lo),float(upper),'outward cents',int(lo*100),-(-upper*100//1),'schedule',list(map(float,x)))
def build(band):
    import numpy as np
    from scipy.optimize import linprog
    a,b=rates(band)
    I=np.eye(12);A=np.vstack([float(a)*I[:-1]-I[1:],I[1:]-float(b)*I[:-1]])
    paths=set()
    x=np.ones(12)*.8
    options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9}
    for iteration in range(18):
        extra=set();dual=[];minimum=100.
        for y in comparators():
            res=linprog(x,np.vstack([A,-np.array(y,float)]),[0]*22+[-9.6],bounds=[(1,1)]+[(0,None)]*11,method='highs',options=options)
            assert res.success
            minimum=min(minimum,res.fun)
            dual.append([max(0,round(w*scale)) for w in -res.ineqlin.marginals])
            if res.fun>=9.6-1e-8:continue
            q=[F(1)]
            for t in res.x[1:]:
                q.append(min(b*q[-1],max(a*q[-1],F(round(t*scale)+5,scale))))
            s=sorted(q,reverse=True)
            if sum(s[:9])+F(3,5)*s[9]>=D:extra.add(tuple(q))
        print(band,iteration,len(paths),minimum,flush=True)
        if minimum>=9.6-1e-8:break
        paths.update(extra);ordered=sorted(paths)
        opt=linprog(np.ones(12),-np.asarray(ordered,float),[-9.6]*len(ordered),bounds=(0,1),method='highs',options=options)
        assert opt.success
        x=opt.x
    assert minimum>=9.6-1e-8
    cert={'schedule':[min(scale,round(t*scale)+5000) for t in x],'dual':dual,'witness':[[list(map(str,p)),round(w*scale)] for p,w in zip(ordered,-opt.ineqlin.marginals) if w>1e-10]}
    (base/f'commit{band}.json').write_text(json.dumps(cert))
if __name__=='__main__':
    for band in (10,5):
        if '--build' in sys.argv:build(band)
        certify(band)
