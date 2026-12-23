"""Rational verification of full reversal count. Solver outputs are only seeds."""
from fractions import Fraction as Q
from pathlib import Path
import json,csv
def ledger(r,B):
    price=Q(1); cash=B; shares=base=Q(0)
    for t,v in enumerate(r,1):
        cash+=1; base+=1/price
        cost=min(cash,t-price*shares)
        shares+=cost/price;cash-=cost
        assert cash>=0 and shares>=0
        price*=1+v
    return (shares-base)*price+cash-B
def knots(r):
    out=set()
    for i in range(1,len(r)):
        w=Q(i+1)
        for j in reversed(range(1,i+1)):
            v=r[j-1]
            w-=1
            w=w/(1+v) if w<=j*(1+v) else w-j*v
        out.add(max(0,w-1))
    return sorted(out)
if __name__=='__main__':
    path=Path('witness.json')
    with open('results/exact.csv','w') as f:
        w=csv.writer(f);w.writerow(['T','B','margin','bp','B_float'])
        for t,seq in json.loads(path.read_text()).items():
            r=list(map(Q,seq));t=int(t)
            assert len(r)==t and min(r)>-1
            k=knots(r);v=[ledger(r,b) for b in k]
            assert len(k)==t-1 and all(a*b<0 for a,b in zip(v,v[1:]))
            h=min(map(abs,v))*10000/(t+1)
            assert h>=10
            print(t,round(float(h),4),float(max(k)),float(max(map(abs,r))))
            for b,y in zip(k,v):w.writerow([t,b,y,float(y*10000/(t+1)),float(b)])
    for h in [1,2,3,4,5]:
        e=Q(1,10**h)
        r=[e-1,e-1,Q(5,2),e-1]
        print(float(e),[float(ledger(r,Q(b))) for b in [0,1,3]])
