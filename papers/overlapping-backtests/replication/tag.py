from fractions import Fraction as Q
from math import factorial,comb
from itertools import combinations
from peaks import weights
S=(14,35,56,77,98)
def calc(low,L=113,S=S,exact=False,h=120,n=360,d=12):
    assert L<=h and n>=2*h and d<h and set(low)<=set(S)
    training=n
    length=n-h+L
    arr=[]
    for n in range(length+1):
        if n<L:arr.append({(0,0):factorial(n) if exact else 1.});continue
        p={}
        for j in range(n):
            a=sum(j+L-n<=i<=j for i in S)
            b=sum(j+L-n<=i<=j for i in low)
            mult=comb(n-1,j) if exact else 1/n
            for (x,y),v in arr[j].items():
                for (z,w),u in arr[n-1-j].items():
                    t=(x+z+a,y+w+b)
                    p[t]=p.get(t,0)+mult*v*u
        arr.append(p)
    k=len(S);s=len(low)
    if exact:
        assert all(sum(a.values())==factorial(i) for i,a in enumerate(arr))
    F=lambda a,b:Q(a,b) if exact else a/b
    hit=sum(v*((k-s)*min(1,F(d+1,c-b+1))+s*min(1,F(max(0,d+1-c+b),b+1))) for (c,b),v in arr[-1].items())*F(1,L*(factorial(length) if exact else 1))
    normal=sum(w*sum(v for (c,b),v in arr[-1-i].items() if c+i<=d)*F(L-k,L*(factorial(length-i) if exact else 1)) for i,w in enumerate(weights(h,d,training)))
    return 1-hit-normal
