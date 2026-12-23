"""Fresh rational and ledger checks. No calls to replication routines."""
from fractions import Fraction as Q
from math import factorial,comb
from pathlib import Path
import csv,zipfile
from collections import Counter
from decimal import Decimal, getcontext
getcontext().prec=40
rep=Path(__file__).resolve().parent
# Count exact sets of exceedances by their size p and number j of spoiled windows.
def masses(n,h):
    for j in range(h):
        weight=Q(h,n+h) if j==0 else Q(0)
        for p in range(1,j+1):
            ways=2*comb(j-1,p-1)
            if p>=2: ways+=(j-1)*comb(j-2,p-2)
            weight+=ways*Q(h,(n+h)*comb(n+h-1,p))
        yield weight
cases=0
for h in range(1,41):
    for n in [2*h,2*h+1,3*h,7*h]:
        val=Q()
        for j,prob in enumerate(masses(n,h)):
            val+=prob
            assert val==Q(h,n+h-j)*(1+Q(j,n+h-j+1))
            cases+=1
F=list(masses(360,120))[:13]
assert 1-sum(F)==Q(1037,1407)
print('Proposition 3:',cases,'checks, target',1-sum(F))
# Index the DP by number of complete starts t. Split on highest X.
# Omit unneeded elements when the side has no full window.
# Use probability normalization, and count upper and middle promotions separately.
law=[{(0,0):Q(1)}]
for t in range(1,242):
    z=Counter()
    # reversal symmetry in the chosen position sets
    for pivot in range(1,(t+112)//2+1+((t+112)%2)):
        mirror=t+113-pivot
        mult=1 if pivot==mirror else 2
        up=sum(1<=pivot-s+1<=t for s in [15,36,78,99])
        mid=int(57<=pivot<=t+56)
        for (a,b),p in law[max(0,pivot-113)].items():
            for (c,e),q in law[max(0,t-pivot)].items():
                z[a+c+up,b+e+mid]+=mult*p*q
    law.append({key:v/(t+112) for key,v in z.items()})
    assert sum(law[t].values())==1
    assert sum(i*w for (i,j),w in law[t].items())==Q(4*t,113)
    assert sum(j*w for (i,j),w in law[t].items())==Q(t,113)
# Directly compute successes over the two possible test priority levels.
high=mid=Q()
for (a,b),p in law[241].items():
    high+=p*Q(max(0,a-12),a+1)
    mid+=p*Q(sum(a+x>12 for x in range(b+1)),b+1)
regular=1-sum(F)+sum(p*sum(prob for (a,b),prob in law[241-j].items() if j+a+b>12) for j,p in enumerate(F))
ans=(4*high+mid+108*regular)/113
print('Conditional coverage high / middle / ordinary:',*map(float,(high,mid,regular)))
print('Total coverage',Decimal(ans.numerator)/Decimal(ans.denominator))
assert ans==Q((rep/'evidence.txt').read_text().split()[-1])
print('Full rational value identical to archive')
