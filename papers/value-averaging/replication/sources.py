from pathlib import Path
import hashlib,json,zipfile,re
import numpy as np
import pandas as pd
from numpy.lib.stride_tricks import sliding_window_view as windows
P=Path('results')
P.mkdir(exist_ok=True)
def sources():
    monthly=json.loads(Path('monthly.json').read_text())
    for name,url,digest in monthly+json.loads(Path('crypto-source.json').read_text()):
        assert hashlib.sha256(Path('data',name).read_bytes()).hexdigest()==digest
    data={}
    for (name,*_),a in zip(monthly,['US','Japan','Europe','EM']):
        with zipfile.ZipFile('data/'+name) as f:
            lines=f.read(f.namelist()[0]).decode('latin1').splitlines()
        items=[line.split(',') for line in lines if re.match(r'^\d{6}\s*,',line)]
        idx=pd.to_datetime([x[0].strip() for x in items],format='%Y%m').to_period('M')
        vals=np.array([[float(x[1]),float(x[-1])] for x in items])
        assert idx.equals(pd.period_range(idx[0],idx[-1],freq='M')) and vals.min()>-90
        data[a]=pd.DataFrame(dict(r=vals.sum(1)/100,rf=vals[:,1]/100),index=idx)
    for a in ['BTC','ETH']:
        bars=[v for i in reversed(range(4)) for v in json.loads(Path(f'data/{a.lower()}usd{i}.json').read_text())['data']['ohlc']]
        ts=pd.Series([float(v['close']) for v in bars],index=pd.to_datetime([int(v['timestamp']) for v in bars],unit='s'))
        assert ts.index.equals(pd.date_range(ts.index.min(),ts.index.max())) and ts.min()>0
        p=ts[ts.index.is_month_end]
        p.index=p.index.to_period('M')
        data[a]=pd.DataFrame(dict(r=p.pct_change(),rf=data['US'].rf.reindex(p.index)))
    return data
