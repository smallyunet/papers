"""Sequential manual rule. Price is the current total-return index / first index."""
from math import floor
TABLE=[(0,100,48,25),(100,1000,375,-175),(150,1000,395,-125),
       (150,1000,425,-25),(175,1000,700,-25),(225,1000,1000,-50),
       (375,1000,2000,-250),(350,1000,5500,-65),(325,1000,3250,150)]
def raw(t,s,d,card=False):
    if card and 3<=t<=11:
        u,v,k,delta=TABLE[t-3]
        return (u*s+k*d)/v+delta
    if t<=2:return 0
    if t<=4:return .45*d
    if t<=7:return s/10+d/2
    if t==8:return s/5+d
    if t<=11:return s/3+3*d
    return s
def choose(t,g,c,lot=25,card=False):
    if not 1<=t<=12 or lot not in (25,125):raise ValueError()
    s=(13-t)*1875-c
    d=g-c
    if t<=2:return min(g,c,1875.)
    rem=s-raw(t,s,d,card)
    # round remaining reductions to feasible grid, include unchanged S. Ties: pay more.
    mn=max(0, -floor((1875-s)/lot)*lot)
    mx=min(floor(s/lot)*lot,(12-t)*1875)
    r=max(mn,min(mx,floor(rem/lot+.5)*lot))
    if s<=(12-t)*1875 and rem>=(r+s)/2:r=s
    return max(0,min(1875.,c,g,1875-s+r))
def sim(ps,E=350,D=18000,lot=25,card=False):
    c=18000+E;g=D
    for t,p in enumerate(ps,1):
        x=choose(t,g*p,c,lot,card)
        c-=x;g=max(0,g-x/p)
    return g,c
