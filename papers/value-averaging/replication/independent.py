"""Read-only check. Python 3.10+ standard library. Argument = manuscript directory."""
import hashlib
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from statistics import median
from math import prod
from zipfile import ZipFile

ROOT = Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parents[1]) / 'replication'
MONTHS = [str(i // 12) + f"{i%12+1:02d}" for i in range(1990*12+6,2026*12)]
D = Q(6,100)
LEVELS = (0,5,10,25,50,100)

def read_data():
    for market, (filename, _, digest) in zip(('US','Japan','Europe','EM'),
            json.loads((ROOT/'monthly.json').read_text()), strict=True):
        src = ROOT/'data'/filename
        assert hashlib.sha256(src.read_bytes()).hexdigest() == digest
        with ZipFile(src) as z:
            rows = z.read(z.namelist()[0]).decode('latin1').splitlines()
        table = {}
        for row in rows:
            fields = [v.strip() for v in row.split(',')]
            if fields[0] in MONTHS:
                assert fields[0] not in table
                table[fields[0]] = (Q(fields[1])+Q(fields[-1]))/100
        yield market, [table[m] for m in MONTHS]

def forward(returns):
    # At a left endpoint l, VA wealth is a*B+b up to the next endpoint.
    pieces = [(Q(0),Q(1),Q(1))]
    dca = gross = Q(1)
    L = deficit = Q(0)
    for t,r in enumerate(returns,1):
        g = 1+r
        dca = dca*g+1
        gross *= g
        deficit -= t*r
        L = max(L,deficit)
        new = []
        for j,(l,a,b) in enumerate(pieces):
            k = (t-b)/a
            if k>l:
                new.append((l,a*g,b*g+1))
            if j+1==len(pieces) or k<pieces[j+1][0]:
                new.append((max(l,k),a,b+1+t*r))
        pieces = new
    assert pieces[-1][1]==1
    return [(l,a-1,b-dca) for l,a,b in pieces], gross-1, L

def nodes(pieces,cap):
    vals = [l*a+b for l,a,b in pieces if cap is None or l<=cap]
    if cap is not None:
        l,a,b = next(p for p in reversed(pieces) if p[0]<=cap)
        vals.append(cap*a+b)
    return vals

def sign(v,d=D):
    return (v>0)-(v<0) if abs(v)>=d else 0

def changes(y,d):
    prev = count = 0
    for v in y:
        s = sign(v,d)
        if s:
            count += prev*s<0
            prev = s
    return count

def endpoints(rs,annual):
    # Float check for growth scenarios only. The primary tables use fractions.
    a = w0 = dc = 1.
    w6 = 7.
    rate = (1+annual)**(1/12)
    for r in rs:
        u = float(r)
        w0 += min(a,w0)*u+1
        w6 += min(a,w6)*u+1
        dc = dc*(1+u)+1
        a = a*rate+1
    return w0-dc,w6-dc-6

def main():
    stats = Counter()
    growth = Counter()
    for market,series in read_data():
        inv = []
        for i in range(367):
            rs = series[i+1:i+60]
            assert len(rs)==59
            capped = max(map(abs,rs))<=Q(1,10)
            if capped:
                stats['monthly']+=1
                p=prod(max(1,1+r) for r in rs)
                v=p*prod(max(1,1/(1+r)) for r in rs)
                stats['gains']+=p<=Q(37,10)
                stats['variation']+=v<=Q(593,100)
            curve,ret,L = forward(rs)
            for cap in [6,12,24,None]:
                y = nodes(curve,cap)
                for level in LEVELS:
                    n = changes(y,Q(60*level,10000))
                    stats[cap,level] += n>=2
                    if level==10:
                        if capped and cap is None:
                            stats['capped any'] += n>=1
                            stats['capped multiple'] += n>=2
                        stats[cap,'multi starts VA'] += n>=2 and y[0]>=D
                        stats[cap,'flip'] += sign(y[0])*sign(y[-1])<0
                        stats[cap,'later'] += y[0]<D and max(y)>=D
                        seen = False
                        for v in y:
                            seen |= v>=D
                            if seen and v<=-D:
                                stats[cap,'failure'] += 1
                                stats[cap,'late failure'] += y[0]<D
                                break
            cash = nodes(curve,6)[-1]
            active = cash-6*ret
            # Separate fully invested DCA recursion, starting with 7, no idle cash.
            w = dc = Q(7)
            for j,r in enumerate(rs,1):
                w += 1+min(j,w)*r
                dc = (1+r)*dc+1
            assert w-dc==active
            inv.append(active)
            old = cash-min(L,6)*ret
            stats['L<6'] += L<6
            stats['changed'] += sign(old)!=sign(active)
            for key,val in [('cash',cash),('original',old),('invest',active)]:
                stats[key,sign(val)] += 1
            for g in (0,3,6,9,12):
                l,h = endpoints(rs,g/100)
                if g==0:
                    assert abs(h-float(cash))<1e-9
                assert min(abs(abs(l)-0.06),abs(abs(h)-0.06))>1e-9
                growth[g,'up'] += l<=-0.06 and h>=0.06
                growth[g,'down'] += l>=0.06 and h<=-0.06
        print(market,'invest W/L/N',*[sum(sign(v)==s for v in inv) for s in (1,-1,0)],
              'median %',round(float(median(inv)*100/60),4))
    for cap in [6,12,24,None]:
        print(cap, 'multi',LEVELS, [stats[cap,x] for x in LEVELS],
              {key:stats[cap,key] for key in ('flip','multi starts VA','later','failure','late failure')})
    for k in ('cash','original','invest'):
        print(k,'W/L/N',*[stats[k,s] for s in (1,-1,0)])
    print('L<6',stats['L<6'],'category changes',stats['changed'])
    for g in (0,3,6,9,12):
        print(g,'growth % up/down',growth[g,'up'],growth[g,'down'])
    # Synthetic counterexample found by search, independent of historical data.
    sparse = {11:-7,21:-6,27:9,28:-8,29:9,30:-7,34:-9,35:-5,36:-10,
              37:-8,41:-5,47:3,53:9,56:7,57:3,58:9,59:9}
    curve,_,_ = forward([Q(sparse.get(j,0),100) for j in range(1,60)])
    values = [nodes(curve,b)[-1] for b in (0,3,6)]
    assert [sign(v) for v in values]==[-1,1,-1]
    assert [stats[6,'flip'],stats[None,10],stats[24,5]]==[143,49,60]
    assert [stats['invest',s] for s in (1,-1,0)]==[390,1044,34]
    assert [stats[6,'later'],stats[None,'later'],stats[None,'late failure']]==[93,140,0]
    assert (stats['capped any'],stats['capped multiple'])==(1,0)
    print('Monthly cap, unlimited reserve, any/multiple at 10 bp',stats['capped any'],stats['capped multiple'])
    assert [stats[k] for k in ('monthly','gains','variation')]==[236,217,204]
    assert [(growth[g,'up'],growth[g,'down']) for g in (0,3,6,9,12)]==[(57,86),(119,88),(197,89),(264,92),(260,95)]
    assert [[stats[c,l] for l in LEVELS] for c in (6,12,24,None)]==[
        [18,6,2,0,0,0],[52,41,26,8,0,0],[70,60,47,28,7,1],[72,62,49,28,7,1]]
    assert [stats[c,'multi starts VA'] for c in (6,12,24,None)]==[2,26,47,49]
    assert [stats[c,'failure'] for c in (6,12,24,None)]==[91,96,96,96]
    print('synthetic B=0,3,6 in bp', [round(float(v*10000/60),4) for v in values])

if __name__=='__main__':
    main()
