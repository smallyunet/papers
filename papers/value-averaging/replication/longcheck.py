from certify import Q,ledger,knots
import json,csv
from bounds import bound
rows=[]
with open('long-paths.json') as source:
    paths = json.load(source)
for t, o, rho, returns in paths:
    seq = list(map(Q, returns))
    r=[Q(0)]*o+seq+[Q(0)]*(59-o-t)
    assert len(r)==59 and max(map(abs,r))<=Q(rho)
    x=sorted({Q(0),Q(6),*(min(v,6) for v in knots(r))})
    y=[ledger(r,b) for b in x]
    prev=0;m=0
    for b,v in zip(x,y):
        sign=0 if abs(v)<Q(6,100) else (1 if v>0 else -1)
        rows.append([rho,t,o,b,v,sign,','.join(map(str,seq))])
        if sign:
            m+=prev*sign<0
            prev=sign
    print(rho,t,m,bound(59,.06,6,float(rho)))
    assert m>=t-2
with open('results/long.csv','w') as f:
    w=csv.writer(f)
    w.writerow(['limit','active_steps','leading_zeros','reserve','margin','sign','returns'])
    w.writerows(rows)
