import numpy as np
from collections import defaultdict
C=10**10
def rowspec(row):
 w,p,z=row
 # Only one unknown leg per venue in this certificate family.
 if len(set(v for i,v,b in p))<len(p):return None
 D={};loss=z.max(1).sum()-z.sum(0)
 for i,v,b in p:
  a=np.array([z[v,l:h].max() for l,h in zip([0,*b],[*b,25])])
  ix=np.searchsorted(b,np.arange(25),side='right')
  D[i]=a[ix];loss+=a[ix]-a.max()
 return C-loss,D
def conflict(d,e):
 R,A=d;S,B=e
 I=A.keys()&B.keys()
 if not I:return False
 i=R>0;j=S>0
 if not i.any() or not j.any():return True
 cost=sum(np.maximum((A[k]-B[k])[j][None,:]-(A[k]-B[k])[i][:,None],0) for k in I)
 return bool((cost>=R[i][:,None]+S[j][None,:]).all())

# hit case only safe after pooling repeated block terms separately
def hitpair(r1,r2):
 w,p,z=r1;w2,p2,y=r2
 if p!=p2 or len(p)!=1:return False
 i,v,b=p[0]
 def coeff(z):
  a=z[v]+z.max(1).sum()-z[v].max()-C
  val=np.stack([a,z.sum(0)])
  return np.array([val[:,l:h].max(1) for l,h in zip([0,*b],[*b,25])]).T
 A,B=coeff(z);D,E=coeff(y)
 return bool((A[A>=B]-E[A>=B]).max()+(D[D>=E]-B[D>=E]).max()<0)
def edges(r,sign):
 spec=[rowspec(t) for t in r];g=defaultdict(list)
 for j,(w,p,z) in enumerate(r):
  if spec[j] is None:continue
  for i,v,b in p:g[i].append(j)
 pairs=set((i,j) for ids in g.values() for i in ids for j in ids if i<j and r[i][0]*r[j][0]>0)
 for i,j in sorted(pairs):
  miss=r[i][0]*sign<0
  if (conflict(spec[i],spec[j]) if miss else hitpair(r[i],r[j])):yield i,j
