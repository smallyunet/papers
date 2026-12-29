"""Compare same-side certificates with uncompressed real arithmetic on random paths."""
import numpy as np
import z3 as z
import sameside as s
from master import master
from itertools import product
from collections import Counter
s.C=3
rng=np.random.default_rng(72822)
def peak(a):
 u=a[0]
 for x in a[1:]:u=z.If(x>u,x,u)
 return u
def literal(rows,hit):
 S=z.SolverFor('QF_LRA')
 for w,p,Z in rows:
  v=Z[:,:5].astype(object).tolist()
  for a,j,b in p:
   for k in range(1,5):
    ix=int(np.searchsorted(b,k,side='right'))
    if ix:v[j][k]+=z.Real(f'u{a}_{ix}')
  g=sum(map(peak,v))-peak([sum(col) for col in zip(*v)])
  S.add(g>=s.C if hit else g<s.C)
 status=S.check()
 assert status!=z.unknown
 return status==z.unsat
out=Counter()
for hit in [True,False]:
 while sum(v for (h,b),v in out.items() if h==hit)<500:
  pat=[(i,i,tuple(j for j in range(1,5) if j==4 or rng.integers(2))) for i in range(3)]
  rows=[]
  for _ in range(2):
   p=(pat[0],) if hit else tuple([pat[0]]+[q for q in pat[1:] if rng.integers(2)])
   y=rng.integers(-8,9,(4,5));y[:,0]=0
   Z=np.pad(y,((0,0),(0,20)),mode='edge')
   rows.append((1,p,Z))
  if any(literal([r],hit) for r in rows):continue
  a=s.hitpair(*rows) if hit else s.conflict(*map(s.rowspec,rows))
  assert a==literal(rows,hit),(hit,a,[(p,Z[:,:5]) for w,p,Z in rows])
  out[hit,bool(a)]+=1
print(sorted(out.items()))
for n in range(1,10):
 for _ in range(50):
  W=rng.integers(1,7,n).tolist()
  sets=[list(set(rng.integers(n,size=int(rng.integers(1,6))).tolist())) for j in range(17)]
  assert master(W,sets)[0]==min(sum(w*b for w,b in zip(W,bits)) for bits in product((0,1),repeat=n) if all(any(bits[i] for i in c) for c in sets))
print('450 exact hitting-set comparisons passed')
