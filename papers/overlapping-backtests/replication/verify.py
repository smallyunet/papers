"""Exact subset DP, independent of the proposed formula. No browser or network."""
import csv
def exact(N,h):
    adj=[sum(1<<j for j in range(N) if h<=(i-j)%N<=N-h) for i in range(N)]
    # Minimum, over all elimination orders, of maximum remaining degree.
    a=bytearray(1<<N)
    best=[0]*(N-2*h+2)
    for s in range(1,1<<N):
        v=s
        q=N
        while v:
            t=v&-v
            q=min(q,max(a[s^t],(s&adj[t.bit_length()-1]).bit_count()))
            v-=t
        a[s]=q
        best[q]=max(best[q],s.bit_count())
    for d,x in enumerate(best):
        best[d]=max(x,best[d-1] if d else 0)
    return best
def construction(N,h,d):
    B=min(h+2*d,2*h-1+d)
    j=min(d,h-1)
    order=list(range(B,N))+list(range(j,B-j))+list(range(j))+list(range(B-j,B))
    scores=[order.index(i) for i in range(N)]
    k=N-2*h+1-d
    return sum(scores[i]>sorted(scores[(i+x)%N] for x in range(h,N-h+1))[k-1] for i in range(N))
with open('exact.csv','w') as f:
    w=csv.writer(f);w.writerow(['N','h','d','attained','exact','proved_bound'])
    for N in range(2,17):
        for h in range(1,N//2+1):
            for d,v in enumerate(exact(N,h)[:-1]):
                b=construction(N,h,d)
                bound=min(2*h-1+d,h+2*d if N>=4*h-2 else h+3*d if N>=3*h-2 else N)
                assert min(h+2*d,2*h-1+d)<=b<=v<=bound,(N,h,d,b,v,bound)
                w.writerow([N,h,d,b,v,bound])
                if v!=b: print(N,h,d,b,v)
for n in (360,480,600):
    for d in (0,1,12,119,120,n-120):
        assert construction(n+120,120,d)==min(120+2*d,239+d)
