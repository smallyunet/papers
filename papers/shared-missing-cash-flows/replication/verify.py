"""Public check of aggregate and discrete claims conditional on supplied conflicts and witness scores."""
import gzip,json,csv,datetime
from pathlib import Path
from master import master
from collections import Counter
def read(f):
 with open(f+'.csv') as g:return list(csv.DictReader(g))
def integer(x):
 v=int(float(x));assert v==float(x)
 return v
def date(day):
 return str(datetime.date(1970,1,1)+datetime.timedelta(days=int(day)))
def run(tag,R):
 prev=read(tag+'_revised')
 raw=read(tag+'_scores')
 stand=read(tag+'_baseline')
 D=len(prev)*R
 assert len({a['date'] for a in prev})==len(prev)
 out=[];init=Counter();after=Counter()
 for a,b,ref in zip(prev,raw,stand,strict=True):
  day=a['date'];assert day==b['date']==date(ref['day'])
  assert (int(ref['lo']),int(ref['hi']))==(int(b['row_min']),int(b['row_max']))
  o1,i1,i2,o2=[integer(a[s]) for s in ['outer_min','feas_min','feas_max','outer_max']]
  assert int(b['row_min'])<=o1<=i1<=i2<=o2<=int(b['row_max'])
  init['min']+=i1-o1;init['max']+=o2-i2
  init['days']+=int(o1!=i1 or i2!=o2)
  for sign,side in [(-1,'min'),(1,'max')]:
   if (o1==i1 if sign==-1 else o2==i2):continue
   init['ends']+=1
   item=cases.pop((day,sign))
   w=item['weights'];c=item['constant']
   assert len(w)==int(b['n']) and c==int(b['large_fixed'])-int(b['small_fixed'])
   cap=sum(max(0,x*sign) for x in w)
   assert c+sign*cap==int(b['net_'+side])
   cuts=item['pairs']+item['cores']
   assert all(all(0<=i<len(w) for i in cut) for cut in cuts)
   loss,discard=master(list(map(abs,w)),cuts)
   assert loss==item['cost'] and discard==item['discard']
   witness=item['witness_score'];new=c+sign*witness
   assert witness<=cap-loss
   if sign==-1:
    o1=max(o1,c-cap+loss);assert o1<=new<=i1;i1=new
   else:
    o2=min(o2,c+cap-loss);assert i2<=new<=o2;i2=new
  assert o1<=i1 and i2<=o2
  after['min']+=i1-o1;after['max']+=o2-i2
  after['ends']+=int(o1<i1)+int(o2>i2);after['days']+=int(o1<i1 or o2>i2)
  out.append([day,o1,i1,i2,o2])
  if i1!=o1 or i2!=o2:print('open',out[-1])
 total=[sum(a[k] for a in out) for k in range(1,5)]
 sep=sum(int(b['row_max'])-int(b['row_min']) for b in raw)
 print(tag,'denominator',D,'separate width',sep,'outer and feasible',total)
 print('pp',[round(100*x/D,7) for x in total])
 print('before',dict(init),'after',dict(after),'width gain',1-(total[3]-total[0])/sep)
 with open(tag+'_endpoints.csv','w') as f:
  p=csv.writer(f);p.writerow(['date','outer_min','feas_min','feas_max','outer_max']);p.writerows(out)
 return total
with gzip.open('conflicts.json.gz','rt') as f:L=json.load(f)
cases={(a['day'],a['sign']):a for a in L};assert len(L)==len(cases)
two=run('two',256);ten=run('ten',1024);assert not cases
for tag in ['two','ten']:
 m=read(tag+'_mask')
 assert len(m)==3*(717 if tag=='two' else 50)
 for a in m:
  assert int(a['row_lo'])<=int(a['flow_lo'])<=int(a['lo'])<=int(a['truth'])<=int(a['hi'])<=int(a['flow_hi'])<=int(a['row_hi'])
 print(tag,'mask',len(m),'boxed errors',sum(int(a['bp'])==10 and not int(a['jlo'])<=int(a['truth'])<=int(a['jhi']) for a in m))
 for a in read(tag+'_baseline'):
  nums=[int(a[b]) for b in 'lo cadence_lo observed cadence_hi hi'.split()]
  assert nums==sorted(nums)
for a in read('sensitivity'):
 assert float(a['lo'])<=float(a['cadence_lo'])<=float(a['observed'])<=float(a['cadence_hi'])<=float(a['hi'])
print('All public aggregate checks passed')
