"""Exact counts for worst-month risk. Monetary losses are integer basis points."""
import csv, json, zipfile
from decimal import Decimal, getcontext
from collections import Counter
from fractions import Fraction
from pathlib import Path
from math import floor
from bisect import bisect_left
getcontext().prec=40
root=Path(__file__).resolve().parent
with zipfile.ZipFile(root/'data'/json.loads((root/'monthly.json').read_text())[0][0]) as z:
    rows=csv.reader(z.read(z.namelist()[0]).decode('latin1').splitlines())
    loss=[-int((Decimal(row[1])+Decimal(row[4]))*100) for row in rows
          if len(row)==5 and row[0].isdigit() and len(row[0])==6]
assert len(loss)==1204
shift=floor(Decimal(str(json.loads((root/'adjustments.json').read_text())['maxloss']))*10000)
assert shift==244

def evaluate(size):
    blocks=[loss[i:i+size] for i in range(len(loss)-size+1)]
    peaks=sorted(map(max,blocks))
    K=len(peaks)
    def training(cut):
        below=bisect_left(peaks,cut)
        if size==1:
            left=right=[below**12]+[(K-below)*below**(12-a)*K**(a-1) for a in range(1,13)]
        else:
            left=[0]*13
            right=[0]*13
            for block in blocks:
                bad=[i for i,x in enumerate(block) if x>=cut]
                left[bad[-1]+1 if bad else 0]+=1
                right[12-bad[0] if bad else 0]+=1
        assert sum(left)==sum(right)==K**(12//size)
        f=below**(336//size)*sum(w*sum(right[:13-i]) for i,w in enumerate(left))
        if size==1:
            assert f==below**348*(K+12*(K-below))*K**11
        return f,below**(360//size)
    errors=Counter()
    cum=0
    for x,mass in sorted(Counter(peaks).items()):
        tests=(cum+mass)**(120//size)-cum**(120//size)
        cum+=mass
        raw,mx=training(x)
        adj,_=training(x-shift)
        for key,number in [('q95',raw),('maximum',mx),('adjusted',adj)]:
            errors[key]+=tests*number
    assert cum==K
    return {key:1-Fraction(value,K**(480//size)) for key,value in errors.items()}

with (root/'discrete.csv').open('w') as handle:
    writer=csv.writer(handle)
    writer.writerow(['model','rule','coverage','exact'])
    for size,model in [(1,'iid'),(12,'block')]:
        out=evaluate(size)
        assert out['q95']<=out['maximum'] and out['q95']<=out['adjusted']
        for key,q in out.items():
            writer.writerow([model,key,Decimal(q.numerator)/Decimal(q.denominator),q])
