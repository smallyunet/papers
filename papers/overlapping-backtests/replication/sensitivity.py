"""Fresh paths for table 1 using cumulative prices and prefix sums."""
import numpy as np, zipfile, csv
from pathlib import Path
from decimal import Decimal
rep=Path(__file__).resolve().parent
with zipfile.ZipFile(next((rep/'data').glob('*.zip'))) as z:
    data=z.read(z.namelist()[0]).decode('latin1').splitlines()
basis=np.array([int(100*(Decimal(a[1])+Decimal(a[-1]))) for a in csv.reader(data) if len(a)==5 and len(a[0])==6 and a[0].isdigit()])
rng=np.random.Generator(np.random.Philox(67321))
M=10000
width=100
starts=np.r_[0:241,360]
original=list(csv.DictReader((rep/'metrics.csv').open()))
for model in ('log','iid','block'):
    hits=[]
    for _ in range(M//width):
        if model=='log':
            s=.16/np.sqrt(12)
            r=rng.lognormal(np.log(1.006)-.5*s**2,s,(width,480))-1
            raw=r
        elif model=='iid':
            raw=basis[rng.integers(0,len(basis),(width,480))]
            r=raw/10000
        else:
            idx=rng.integers(0,1193,(width,40,1))+np.arange(12)
            raw=basis[idx].reshape(width,480)
            r=raw/10000
        def prefix(x):return np.pad(x.cumsum(axis=1),((0,0),(1,0)))
        price=(1+r).cumprod(axis=1)
        shares=prefix(1/price)
        dca=120-price[:,starts+119]*(shares[:,starts+120]-shares[:,starts])
        total=prefix(raw)
        weighted=prefix(raw*np.arange(480))
        va=np.zeros_like(dca)
        for t in range(2,121):
            end=starts+t
            need=starts*(total[:,end]-total[:,starts])-weighted[:,end]+weighted[:,starts]
            va=np.maximum(va,need)
        worst=-np.lib.stride_tricks.sliding_window_view(raw,120,axis=1).min(axis=2)[:,starts]
        scores=np.stack((dca,va,worst),axis=-1)
        thresholds=np.sort(scores[:,:-1],axis=1)[:,[228,240]]
        hits.append(thresholds>=scores[:,[-1]])
    total=np.concatenate(hits)
    for j,score in enumerate(['DCA','VA','maxloss']):
        old=next(v for v in original if v['model']==model and v['risk']==score and v['n']=='360')
        for t,name in enumerate(['q95','maximum']):
            y=total[:,t,j].mean()
            x=float(old[name])
            z=(y-x)/np.sqrt(x*(1-x)/20000+y*(1-y)/M)
            print(model,score,name,'original/fresh/z',x,y,round(z,3))
