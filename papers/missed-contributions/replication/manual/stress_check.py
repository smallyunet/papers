"""Recreate Table 5 without historical data, leaving any historical run untouched."""
import sys, csv, collections
sys.argv[1:] = ['--stress-only']
from compare import here, methods, tests, go
with (here.parent/'expected'/'stress.csv').open() as f:
    ref=list(csv.DictReader(f))
assert len(ref)==len(methods)*4
for row in ref:
    e, method=float(row['extra']),row['method']
    missed=collections.Counter(k for k,_,d,ps,_ in tests if not go(method,d,ps,e)[0])
    for k in ('boundary','edge','tree','uniform'):
        assert missed[k]==int(row[k]),(method,k,e,missed,row)
    assert sum(missed.values())==int(row['total'])
print('All 28 stress comparisons matched.')
