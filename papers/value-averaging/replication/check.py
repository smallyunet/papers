"""Independent rational audit with reverse thresholds and a share ledger."""
from construct import design, Q
import csv

def knots(r):
    out={Q(0)}
    for t in range(1,len(r)):
        w=Q(t+1)
        for j in range(t,0,-1):
            w-=1
            R=1+r[j-1]
            w=w/R if w<=j*R else w-j*(R-1)
        out.add(max(Q(0),w-1))
    return sorted(out)

def ledger(r,B):
    price=Q(1)
    cash=B
    shares=dca=Q(0)
    for i,h in enumerate(r,1):
        cash+=1
        dca+=1/price
        purchase=min(cash,i-shares*price)
        shares+=purchase/price
        cash-=purchase
        assert cash>=0 and shares>=0
        price*=1+h
    # At the last valuation the common deposit cancels.
    return (shares-dca)*price+cash-B

def verify(r,show=False):
    k=knots(r)
    vals=[ledger(r,x) for x in k]
    assert vals[-1]==ledger(r,k[-1]+1)
    roots=[]
    for a,b,l,h in zip(k,k[1:],vals,vals[1:]):
        assert ledger(r,(a+b)/2)==(l+h)/2
        if l*h<0:
            z=a-l*(b-a)/(h-l)
            assert ledger(r,z)==0
            roots.append(z)
    assert len(roots)==len(r)-2
    if show:
        print('knots:', k, 'margins:',vals)
        print('roots:',roots,[float(v) for v in roots])

if __name__=='__main__':
    for T in range(3,21):
        c,x,_,eps=design(T)
        r=[eps*v for v in c]
        verify(r)
    r=[Q(v,100) for v in (-13,6,-12,3,-6)]
    verify(r,True)
    with open('example.csv','w') as f:
        w=csv.writer(f)
        w.writerow(['reserve','exact_margin','margin'])
        for num in (1,13,25,37):
            b=Q(num,100)
            m=ledger(r,b)
            w.writerow([b,m,float(m)])
    print('Independent exact checks passed')
