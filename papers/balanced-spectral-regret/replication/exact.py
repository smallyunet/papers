"""Exact saddle certificates. python3 -S exact.py check 3 4 5 6 7. Assertions required."""
import sys,json,csv,math
from fractions import Fraction as Q
from itertools import combinations,accumulate
from math import comb,lcm
from certify import setup,split
assert __debug__
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def dotp(row,v):return sum(v[i] for i in row)
def transpose(x):return list(zip(*x))
def quant(x,N=10**60):return Q(round(x*N),N)
def norm(A):return max(sum(map(abs,row)) for row in A)
def run(q,mode):
    n=4*q;d=n-2;absolute=mode=='risk'
    sets,g,_,P,D=setup(q)
    mask=[i for i,s in enumerate(sets) if s[0]+s[3]<=n-1]
    P=[P[i] for i in mask];S=[sets[i] for i in mask];N=len(S)
    H=[tuple(min(x,n-1-x) for x in s) for s in S]
    X=[[r.count(i) for i in range(2*q)] for r in H]
    vfile=f'root{q}{mode}.json'
    doc=json.load(open(vfile))
    J,C,R=doc['J'],doc['cols'],doc['R']
    a=len(J);b=len(C);k=len(R);l=a+b+2*k+1
    assert len(set(J))==a and all(mask[i] in g for i in J)
    assert len(set(C))==b and all(0<=i<2*q for i in C)
    for I in R:
        if absolute:assert not I
        else:
            assert len(I)==q and all(len(set(H[i]))==2 for i in I)
            assert all(sum(X[i][t] for i in I)==2 for t in range(2*q))
    # ensure chosen columns imply all marginal equations via exact recurrence on affine rows
    def rank(A):
        A=[list(map(Q,r)) for r in A];i=0
        for j in range(len(A[0])):
            r=next((t for t in range(i,len(A)) if A[t][j]),None)
            if r is None:continue
            A[i],A[r]=A[r],A[i]
            for t in range(i+1,len(A)):
                z=A[t][j]/A[i][j]
                A[t]=[x-z*y for x,y in zip(A[t],A[i])]
            i+=1
        return i
    assert rank([X[i] for i in J]+[[1]*(2*q)])==b
    assert rank([[X[i][j] for j in C] for i in J])==b
    orient=[[int(j in S[i])-int(n-1-j in S[i]) for j in range(2*q)]
            for i in J if S[i][0]+S[i][3]<n-1]
    if orient: assert rank(orient)==len(orient)
    def vals(u,rows):
        def basis(d):
            return [comb(d,i)*u**i*(1-u)**(d-i) for i in range(d+1)]
        b0,b1,b2=map(basis,[d,d-1,d-2])
        return [[dot(v,b0)/D,d*dot([y-x for x,y in zip(v,v[1:])],b1)/D,
            d*(d-1)*dot([x-2*y+z for x,y,z in zip(v,v[1:],v[2:])],b2)/D] for v in rows]
    def unpack(t):
        y=[Q(x,10**12) for x in doc['y']]
        for j,v in zip(C,t[a:a+b]):y[j]=v
        return t[:a],y,t[a+b:a+b+k],t[-k-1:-1],t[-1]
    def func(t):
        p,y,m,u,v=unpack(t);F=[];A=[];f=[];r=[]
        for z,I in zip(u,R):
            W=vals(z,[P[i] for i in J+I]);f.append(transpose(W[:a]))
            r.append([sum(row)/q for row in transpose(W[a:])] if I else [0]*3)
        for j in C:
            row=[X[i][j] for i in J]
            F.append(dot(row,p)-Q(2,q));A.append(row+[0]*(l-a))
        for j,i in enumerate(J):
            row=[f[h][0][j] for h in range(k)]
            F.append(dot(row,m)-dotp(H[i],y))
            A.append([0]*a+[-X[i][w] for w in C]+row+[m[h]*f[h][1][j] for h in range(k)]+[0])
        F.append(sum(m)-1);A.append([0]*(a+b)+[1]*k+[0]*(k+1))
        for h in range(k):
            for e in (0,1):
                F.append(dot(p,f[h][e])-r[h][e]-(0 if e else v))
                der=dot(p,f[h][e+1])-r[h][e+1]
                A.append(list(f[h][e])+[0]*(b+k)+[der if j==h else 0 for j in range(k)]+[0 if e else -1])
        return F,A
    scale=10**60
    t=[Q(x,scale) for x in doc['t']];assert len(t)==l
    p,y,m,u,v=unpack(t);delta=Q(1,10**32)
    assert min(p+m+u)>delta and max(u)<1-delta and max(p+m)<1
    f,A=func(t)
    M=[[Q(x,scale) for x in row] for row in doc['M']]
    assert len(M)==l and all(len(row)==l for row in M)
    # residual for t -> t-M F(t). Bound derivatives with Markov inequality.
    assert max(abs(dot(row,f)) for row in M)<delta/2
    B0=n*n;B1=B0*2*d*d;B2=B1*2*d*d;B3=B2*2*d*d
    rad=norm([[int(i==j)-dot(row,col) for j,col in enumerate(transpose(A))] for i,row in enumerate(M)])
    assert rad+norm(M)*l*l*(l+2)*B3*delta<Q(1,2)
    # Strict dual slack away from J. All omitted rows get a positive margin.
    # All cost polynomials use the same denominator, so combine the frequency mixture first.
    nums=[int(x*scale) for x in u]
    coeff=[comb(d,j)*sum(int(m[r]*scale)*z**j*(scale-z)**(d-j) for r,z in enumerate(nums)) for j in range(d+1)]
    denom=D*scale**(d+1)
    assert all(x*scale==z for x,z in zip(u,nums)) and all((x*scale).denominator==1 for x in m)
    slack=Q(min(dot(P[i],coeff)-int(dotp(H[i],y)*denom) for i in range(N) if i not in J),denom)
    assert all((v0*denom).denominator==1 for v0 in y)
    assert slack>(k*(B0+B1)+4)*delta
    print('saddle',q,mode,'v',float(v),'support',a,'dual slack',float(slack),flush=True)
    # Full spectral majorization. On a contact interval prove oracle partition by
    # price repair and prove negative curvature. Off contact use coefficient LP.
    def leaf(T,den,path):
        contact=next((i for i in range(k) if (doc['leaves'][path][0]==i)),None)
        if contact is not None:
            left=Q(int('0'+path,2),2**len(path));right=left+Q(1,2**len(path))
            assert left<=u[contact]-delta and u[contact]+delta<=right
            I=R[contact]
            if any(dot([T[i][j]-2*T[i][j+1]+T[i][j+2] for i in J],p)-Q(sum(T[i][j]-2*T[i][j+1]+T[i][j+2] for i in I),q)
                +delta*sum(abs(T[i][j]-2*T[i][j+1]+T[i][j+2]) for i in J)>=0 for j in range(d-1)):return None
        out=[]
        for j in sorted(range(d+1),key=lambda j:abs(j-d/2)):
            c=[row[j] for row in T]
            w=doc['leaves'][path][1][len(out)]
            if not absolute:assert all(type(x)==int for x in w) and len(w)==2*q
            if contact is not None:
                if not absolute:
                    z=[4*x*den for x in w]
                    for i in I:
                        dr=c[i]*10**12-den*dotp(H[i],w)
                        for h in set(H[i]):z[h]+=dr
                    if any(4*x*10**12<dotp(t,z) for x,t in zip(c,H)):return None
            else:
                lo=0 if absolute else Q(2*den*sum(w),q*10**12)+Q(min(10**12*x-den*dotp(t,w) for x,t in zip(c,H)),10**12)
                if dot([c[i] for i in J],p)+delta*sum(abs(c[i]) for i in J)-lo>den*(v-delta):return None
            out.append(w)
        return [contact,out]
    def visit(T,den,path):
        if path in doc['leaves']:
            assert leaf(T,den,path) is not None
            return
        assert len(path)<23,(q,path)
        x,y1=split(T)
        visit(x,den<<d,path+'0');visit(y1,den<<d,path+'1')
    visit(P,D,'')
    print('envelope',q,mode,len(doc['leaves']),flush=True)
    with open(f'optimal{q}{mode}.csv','w') as fh:
        w=csv.writer(fh);w.writerow(['day1','day2','day3','day4','probability'])
        for i,x in zip(J,p):
            A=sorted({S[i],tuple(n-1-j for j in S[i][::-1])})
            for s in A:w.writerow([j+1 for j in s]+[float(x/len(A))])
if __name__=='__main__':
    assert sys.argv[1]=='check'
    for q in map(int,sys.argv[2:]):run(q,'all')
