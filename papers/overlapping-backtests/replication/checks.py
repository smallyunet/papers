from run import score,us,np,csv
from itertools import product
from fractions import Fraction
from math import comb
for n in (120,360,480):
    a=score(us[:n][None,:])
    for j in range(n-119):
        r=us[j:j+120]
        price=np.cumprod(1+r)
        value=price[-1]*np.sum(1/price)
        cash=0; low=0;shares=0
        for t,x in enumerate(price,1):
            cash+=1-(t-shares*x)
            shares=t/x
            low=min(cash,low)
        np.testing.assert_allclose(a[:,0,j],[120-value,-low,-min(r)],atol=1e-10)
cases=0
for n in range(2,13):
    for h in range(1,n//2+1):
        mass=[Fraction(0)]*(n-h+2)
        for bits in product((0,1),repeat=n):
            c=sum(any(bits[i:i+h]) for i in range(n-h+1))
            mass[c]+=Fraction(h,(n+h)*comb(n+h-1,sum(bits)))
        assert sum(mass)==1
        for d in range(h):
            assert sum(mass[:d+1])==Fraction(h,n+h-d)*(1+Fraction(d,n+h-d+1))
            cases+=1
print('iid exact cases',cases)
rows=list(csv.DictReader(open('metrics.csv')))
assert len(rows)==36
for r in rows:
    n=int(r['n']);d=(n-119)//20
    if r['risk']=='maxloss' and r['model']=='log':
        q=1-120/(n+120-d)*(1+d/(n+121-d))
        print(n,q)
        assert abs(float(r['q95'])-q)<4*float(r['se95'])
    if r['risk']=='maxloss':assert r['maximum']==r['disjoint']
print('passed')
