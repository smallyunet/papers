from fractions import Fraction as F
from itertools import combinations
p=F(1,10);c=[1,p]
for i in range(10):c.append(2*p*c[-1]-c[-2])
def cost(s):return sum(c[j-i] for i,j in combinations(s,2))
def check(I,Y):
 y=list(map(F,Y.split()))
 assert sorted(sum(I,()))==list(range(12))
 for s in combinations(range(12),4):
    if sum(s)!=22:continue
    if I[0][1]==5 and [i//3 for i in s]!=list(range(4)):continue
    assert cost(s)>=sum(y[min(i,11-i)] for i in s)
 assert sum(cost(s) for s in I)==2*sum(y)
 return 2*sum(y)/3
a=check([(0,5,6,11),(1,3,8,10),(2,4,7,9)],'-2.17953420288 -0.992902272 -1.0866624 0 0.1162656 1.4389056')
b=check([(0,2,9,11),(1,3,8,10),(4,5,6,7)],'-0.96431474688 0 0 -0.992902272 -0.978 0')
print(float(a),float(b),float(a-b))
