"""Independent exact lower certificates. Inputs: parent index, normalized quote, two nonnegative leaf masses."""
from fractions import Fraction as F
from pathlib import Path
def certify(band):
    a,b=(F(10,11),F(10,9)) if band==10 else (F(19,20),F(21,20))
    D=F(48,5)
    p=[];q=[];L=[];U=[];paths=[]
    for i,line in enumerate(Path(__file__).with_name(f'witness{band}.txt').read_text().splitlines()):
        par,x,l,u=line.split()
        p.append(int(par));q.append(F(x));L.append(int(l));U.append(int(u))
        assert min(L[i],U[i])>=0
        if not i:assert p[0]==-1 and q[0]==1
        else:assert 0<=p[i]<i and a*q[p[i]]<=q[i]<=b*q[p[i]]
        paths.append((paths[p[i]] if i else [])+[q[i]])
    leaves=set(range(len(p)))-set(p)
    for i in range(len(p)-1,-1,-1):
        if i in leaves:
            v=sorted(paths[i],reverse=True)
            assert len(v)==12 and sum(v[:9])+F(3,5)*v[9]>=D
        if i:
            L[p[i]]+=L[i];U[p[i]]+=U[i]
    # verify original non-leaf masses are zero
    for i in set(p)-{-1}:
        children=[j for j in range(1,len(p)) if p[j]==i]
        assert sum(L[j] for j in children)==L[i] and sum(U[j] for j in children)==U[i]
    assert U[0]>0
    gap=1875*((D*L[0]-sum(max(0,l*x-u) for l,u,x in zip(L,U,q)))/U[0]-D)
    print(band,len(leaves),float(gap),'lower (cents)',gap*100//1)
    return gap
if __name__=='__main__':
    for band in [10,5]:certify(band)
