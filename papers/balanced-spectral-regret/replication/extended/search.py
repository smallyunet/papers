"""Folded row generation for the stationary minimax regret game."""
from itertools import combinations
import numpy as np,sys,json


def library(q,end=False):
 n=4*q-1+end
 rows=[]
 for a in range(n//2+1):
    b,c=np.triu_indices(n+1,k=int(not end))
    d=2*n-a-b-c
    ok=(b>=a+1-end)&(d>=c+1-end)&(d<=n)&(a+d<=n)
    rows.append(np.array([a+np.zeros(ok.sum(),int),b[ok],c[ok],d[ok]]).T)
 return np.vstack(rows).astype(np.int32)
