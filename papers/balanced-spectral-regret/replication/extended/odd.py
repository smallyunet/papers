"""Check a local failure at the certified q=60 saddle. Run proof.py check 60 first."""
from fractions import Fraction as Q
from itertools import product,combinations
import json
assert __debug__
d=json.load(open('witness/r60.json'))
k=len(d['R']);t=d['t'];D=10**48
m=[Q(a,D) for a in t[-2*k-1:-k-1]]
z=[Q(a,D) for a in t[-k-1:-1]]
assert len(z)==len(m)<=8 and all(0<x<5 for x in z) and sum(m)<1 and min(m)>0
def cos(x):
 assert abs(x)<20
 # Degree 118. Taylor through 119; remainder < 20^120/120! < 1e-40.
 v=Q(1)
 for j in range(118,0,-2):v=1-x*x*v/(j*(j-1))
 return Q(v*10**25//1,10**25)
from math import factorial
assert 20**120*10**40<factorial(120)
from functools import lru_cache
@lru_cache(None)
def edge(i):return sum(a*cos(b*i/60) for a,b in zip(m,z))
def cost(s):return sum(edge(b-a) for a,b in combinations(s,2))
S=[(18,104,177,179),(9,107,180,182)]
assert all(sum(r)==478 and len(set(r))==4 for r in S)
H=[max(119-x,x-120) for r in S for x in r]
y=dict(zip(H,[Q(v-10,10**12) for v in [-7729417969,-18633614751,-12127269800,-12192530871,-4218028603,-17072965871,361784159,0]]))
assert len(y)==8
outer=[h for h in H if h>=60];inner=[h for h in H if h<60]
assert len(outer)==4
n=0
for a,b,c,e in product(outer,inner,inner,outer):
 if a+b!=c+e:continue
 n+=1
 r=119-a,119-b,120+c,120+e
 assert cost(r)-y[a]-y[b]-y[c]-y[e]>Q(1,10**16)
gap=(sum(y.values())-sum(map(cost,S)))/2-Q(1,10**16)
assert n==18 and gap>Q('0.00007246')
print('odd local obstruction',n,float(gap))
