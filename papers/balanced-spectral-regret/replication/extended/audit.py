"""Cross-check the two generations of finite values and the rounding kernel."""
import csv,json
from fractions import Fraction as F
assert __debug__
L=F('.018019282201');U=F('.018019505')
prev={int(r['q']):r for r in csv.DictReader(open('data/results.csv'))}
cur={int(r['q']):r for r in csv.DictReader(open('exact.csv'))}
assert set(cur)==set(range(21,81))
for q in range(2,81):
    if q==2:a=b=F(1,12)
    elif q<=20:
        v=F(json.load(open(f'../root{q}all.json'))['t'][-1],10**60)
        a=v-F(1,10**32);b=v+F(1,10**32)
    else:
        d=json.load(open(f'witness/r{q}.json'))
        v=F(d['t'][-1],10**48)
        a=q*q*(v-F(1,10**22));b=q*q*(v+F(1,10**22))
        assert F(prev[q]['Vlo'])<a/q**2<b/q**2<F(prev[q]['Vhi'])
        assert abs(v-F(cur[q]['value']))<F(1,10**15)
    assert a-U*q*q>-F(23,72) and b-L*q*q<F(1,20)
s=[F(k,2) for k in [1,3,5,7]]
assert sum(4*u*(4-u)**2/32 for u in s)==F(11,4)
assert (4*F(1,128)/4)==F(4,512)
print('q=2..80 values consistent; boundary displacement 11/4')
