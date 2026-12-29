"""Bridge the finite certificates to the explicit universal bound."""
from certify_limit import lower,upper
from fractions import Fraction as F
import json
assert __debug__
L=F('.018019282201');H=F('.018019505')
assert lower('price1024.json')>=L
anchors={k:F('.01806') if k<48 else F('.01805') if k<64 else F('.01804') for k in range(41,81)}
anchors.update({256:F('.018019607'),512:H})
for k,t in anchors.items():upper(f'cert/p{k}.json' if k<=80 else f'primal{k}.json',t)
Q=range(81,512)
assert F(1,6)+F(1,36)+F(355,113)**2/48<F('.401')
v,q=max((min((t-L)*q*q+F('.401')+F(-q%k,2) for k,t in anchors.items()),q) for q in Q)
assert v<F('8.4')
print('max upper remainder for q=81..511',float(v),q)
for q in range(21,81):
 t=F(json.load(open(f'witness/r{q}.json'))['t'][-1],10**48)
 assert (t+F(1,10**22)-L)*q*q<F('.0181')
assert F(8,3)+F(11,4)*(1+F(2,512))+F(1,36)+F(355,113)**2/48<F('5.67')
print('upper constant verified')
