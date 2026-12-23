"""Pass manual/runs.csv from a fresh empirical.sh run as the only argument."""
import pandas as pd
import sys
from pathlib import Path
x=pd.read_csv(sys.argv[1])
x=x.query("extra==330 and method in ('threshold','card') and case in ('history','par')")
w=x.pivot(index=['case','market','start','band','original','D'],columns='method',values='success').reset_index()
assert len(w)==3272 and not w.isna().any().any()
w['diff']=w.threshold-w.card
w['offset']=(w.start//100*12+w.start%100-1)%18
for keys,label in [(['case','band','original'],'by_conditions'),(['case','offset'],'by_offset')]:
 result=w.groupby(keys).agg(windows=('card','size'),threshold=('threshold','sum'),monthly=('card','sum'),difference=('diff','sum'))
 result.to_csv(Path(__file__).with_name(label+'.csv'))
