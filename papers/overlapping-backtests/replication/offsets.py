from peaks import weights,Q,comb,factorial
def offsets(L,S,h=120,n=360,d=12):
    assert len(set(S))==len(S) and min(S)>=0 and max(S)<L<=h
    a=weights(h,d,n); m=n-h+1
    P=[]
    for size in range(m+L):
        if size<L:
            P.append([factorial(size)]);continue
        val=[0]*(size+1)
        for j in range(size):
            delta=sum(j+L-size<=i<=j for i in S)
            y=comb(size-1,j)
            for t,b in enumerate(P[j]):
                if b:
                    for s,c in enumerate(P[size-1-j]):
                        if c:val[t+s+delta]+=y*b*c
        while val[-1]==0:val.pop()
        assert sum(val)==factorial(size)
        P.append(val)
    hit=Q(len(S),L)
    promo=sum(x*min(1,Q(d+1,i+1)) for i,x in enumerate(P[-1]))/Q(factorial(m+L-1))
    rest=sum(f*Q(sum(P[-1-j][:d+1-j]),factorial(m+L-1-j)) for j,f in enumerate(a))
    return 1-hit*promo-(1-hit)*rest
