import pandas as pd,numpy as np
s=pd.read_csv('caps.csv')
for sample,a in s.groupby('sample'):
 print(sample)
 a=a.set_index('quota').drop(5)
 for k in [1,2,3]:
  w=(a.gross[10]-a.gross[k])/(a['tail'][k]-a['tail'][10])
  print(k,'vs 10',round(w,4))
 for k,row in a.iterrows():
  lo,hi=0.,float('inf')
  for j,y in a.iterrows():
   if j==k:continue
   gap=row['tail']-y['tail']
   if gap>0:lo=max(lo,(y.gross-row.gross)/gap)
   elif gap<0:hi=min(hi,(y.gross-row.gross)/gap)
  if lo<hi:print(k,round(lo,4),round(hi,4))
f=pd.read_csv('daily.csv.gz')
out=[]
for (s,r),g in f.query('mode=="pool" and variant=="main"').groupby(['sample','rule']):
 for fee in [0,.25,1]:
  h=g.set_index('t')
  y=(h.gross-fee*h.turn).reindex(range(h.index.min(),h.index.max()+1))
  for d in [1,7,14]:
   z=y.rolling(d).sum().dropna()
   out.append([s,r,fee,d,len(z),z.mean(),(z<0).mean(),z.min(),z.nsmallest(int(np.ceil(len(z)*.05))).mean()])
q=pd.DataFrame(out,columns='sample rule fee horizon windows mean neg worst tail'.split())
q.to_csv('horizon.csv',index=False)
print(q.query('fee==0 and rule in ("cap2","top","disjoint")').round(3).to_string(index=False))
