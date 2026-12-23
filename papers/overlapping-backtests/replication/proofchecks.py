"""Exhaustive cross-checks for steps of previous proofs, independent of verify.py."""
from itertools import product,permutations
from fractions import Fraction as Q
def circular():
    for h in (1,2):
        for N in range(max(3,4*h-2),10):
            m=N-2*h+1
            vmax=[0]*m
            for tail in permutations(range(1,N)):
                v=(0,)+tail
                scores=[sum(v[(i+j)%N]>v[i] for j in range(h,N-h+1)) for i in range(N)]
                for d in range(m):vmax[d]=max(vmax[d],sum(x<=d for x in scores))
            assert vmax==[min(h+2*d,2*h-1+d) for d in range(m)]
    print('circular orders passed')
def signs():
    # Homogeneous sign rules, exhaustive for h<=4. Transitivity tested directly on ordered triples.
    for h in (1,2,3,4):
        signs=1<<h;top=signs-1
        valid=[]
        for mask in range(1<<signs):
            f=lambda i: mask>>i&1
            if any(f(i)==f(top^i) for i in range(signs)):continue
            if any(f(i) and f(j) and not f(k) for i in range(signs) for j in range(signs)
                   for k in range(signs) if (i&j&~k)==0 and (k&~(i|j))==0):continue
            assert any(all(f(i)==((i>>p&1)^inv) for i in range(signs)) for p in range(h) for inv in range(2))
            valid.append(mask)
        assert len(valid)==2*h
    print('sign rules passed')
circular(); signs()
# lower proof constants, avoiding floating point
assert Q(1,10**6*109)>Q(9,10**9)
for H in range(241):
    residual=max(0,H-120)-Q(H-12,10)
    if H not in (12,132):
        assert residual>=(Q(-108,10) if 13<=H<=131 else Q(1,10))
assert (240**3+240**2)*(10**40+1)*3*Q(1,10**60)<Q(1,10**11)
assert (2*10**40+1)*121*13*120<10**46
assert (10**240+1)*2**240<10**314
assert Q(1,10**228)-Q(120**2*2,10**240)>Q(1,10**229)
assert Q(8,10**9)-Q(1,10**11)-240*Q(1,10**40)>Q(240,10**11)
# Every disjoint comparison arc either includes a whole forward section or
# includes one of the two matching pieces [0,t], [t+1,119].
for i in range(480):
    arc=set((i+j)%480 for j in range(241))
    for t in range(120):
        assert any(set(range(k,k+t+1))<=arc or set(range(k+t+1,k+120))<=arc for k in [0,240])
# exhaust configurations on small circles to test the obstruction
for h in range(2,8):
    M=(1<<(2*h))-1
    intervals=[sum(1<<((i+j)%(2*h)) for j in range(h)) for i in range(2*h)]
    for mask in range(1,M+1):
        if any(x&mask==mask for x in intervals):continue
        z=[x for i,x in enumerate(intervals) if mask>>i&1]
        assert any(a&b&c==0 for a in z for b in z for c in z)
print('lower-bound arithmetic, arc geometry and small-circle obstructions passed')
# Repeat a full order enumeration for a smaller two-tier example.
from math import factorial
from collections import Counter
h=3;n=6;d=1
def exhaustive():
    fail=Q(0)
    for x in permutations(range(n+h)):
        def f(i):
            w=x[i:i+h]
            pos=w.index(max(w))
            return (2 if pos==0 else 1 if pos==1 else 0,max(w))
        y=f(n)
        scores=[f(i) for i in range(n-h+1)]
        if y[0]==0:fail+=int(sum(z>y for z in scores)<=d)
        else:
            a=sum(z[0]>y[0] for z in scores)
            b=sum(z[0]==y[0] for z in scores)
            fail+=min(1,Q(max(0,d+1-a),b+1))
    return 1-fail/factorial(n+h)
def small():
    from tag import calc
    return calc((1,),L=3,S=(0,1),exact=True,h=3,n=6,d=1)
assert exhaustive()==small()
print('Tiered rule: all 9! permutations checked',small())

# The left edge can contain higher disjoint starts (Figure 1).
assert [j for j in range(2) if j+6<=7]==[0,1]
for h in range(1,161):
    for d in range(h):
        for i in range(d,h+d):
            assert max(0,i-h+1)+max(0,2*d-i)<=d
# Check counts on the line against direct enumeration.
for h in range(1,26):
    for d in range(h):
        for i in range(d,h+d):
            assert sum(i-j>=h for j in range(d))==max(0,i-h+1)
            assert sum(j-i>=h for j in range(i+1,h+2*d))==max(0,2*d-i)
print('Attainment: both edges checked')
