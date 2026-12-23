from math import comb,factorial
from fractions import Fraction as Q
def weights(h,d,n):
    last=0;arr=[]
    for j in range(d+1):
        f=Q(h,n+h-j)*(1+Q(j,n+h-j+1))
        arr.append(f-last);last=f
    return arr
