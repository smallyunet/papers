"""Additional horizon and lag comparisons. Supply the prepared V2 root directory."""
import argparse
import csv
import sys
from pathlib import Path
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('root', type=Path, help='V2 project after public.sh, or local two-panel project')
parser.add_argument('--include-main', action='store_true', help='Also use the separate ten-venue panel')
args = parser.parse_args()
project = args.root.resolve()
sys.path.insert(0, str(project / 'mechanism'))
from peer import run, predict, daily, ci

def estimate(label, root):
    data, months = run(root, label, 28, 0, full=True)
    data = data[data.complete]
    days = data.d.values
    test = days >= months[0]
    dates = days[test]
    panel = np.load(root / 'panel.npz')
    rates = panel['r']
    t = np.searchsorted(panel['days'], days - 1)
    a, b = data.a.values, data.b.values
    x = data[['x'+str(i) for i in range(7)]].values
    control = x[:, [0,4,5,6]]
    lags = np.column_stack([rates[a,t-k]-rates[b,t-k] for k in range(7)])
    assert np.allclose(lags[:,0], x[:,1])
    old = np.load(project / 'mechanism' / (label+'_test.npz'))
    assert np.array_equal(dates, old['dates'])
    assert np.array_equal(old['pid'], (a*len(rates)+b)[test])
    assert np.all(np.diff(np.unique(dates)) == 1)
    gains = {'summary':{}, 'seven_lags':{}}
    for h in [1,2,3,4,5,6,7,14,21,28]:
        y = rates[a,t+h] - rates[b,t+h]
        base = predict(control, y, days, months, 28)
        loss = abs(base-y[test])
        variants = {'summary':x}
        if h in (1,7):
            variants['seven_lags'] = np.column_stack([control,lags])
        for model,features in variants.items():
            pred = predict(features,y,days,months,28)
            if model=='summary' and h in (1,7,28):
                assert np.allclose(base,old['peer'+str(h)]) and np.allclose(pred,old['both'+str(h)])
            z = daily(loss-abs(pred-y[test]), dates)
            gains[model][h] = z
            yield [label,model,str(h),len(z),z.mean(),100*z.mean()/daily(loss,dates).mean(),*ci(z,28)[:2]]
    for model,g in gains.items():
        for i,j in [(1,2),(2,7),(1,7)]:
            if i in g and j in g:
                z = g[i]-g[j]
                yield [label,model,f'{i} minus {j}',len(z),z.mean(),'',*ci(z,28)[:2]]

rows = list(estimate('public',project/'external'))
if args.include_main:
    rows.extend(estimate('main',project))
with open('recomputed.csv','w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['panel','model','day','dates','gain_bp','gain_pct','lo95_bp','hi95_bp'])
    w.writerows(rows)
