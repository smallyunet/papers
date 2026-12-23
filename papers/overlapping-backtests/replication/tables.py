"""Check the numerical statements and printed cells in the manuscript."""
import csv
from decimal import Decimal as D,ROUND_HALF_UP
from pathlib import Path
read=lambda f:list(csv.DictReader(open(f)))
def percent(x):
    return str((D(x)*100).quantize(D('.01'),rounding=ROUND_HALF_UP))
data=read('metrics.csv')
paper=Path('../main.tex').read_text()
def checkcells(row):
    seq=' & '.join(str(x) for x in row)
    assert seq in paper,seq
for source,title in zip(['log','iid','block','history'],['Lognormal','US months','US year blocks','US history']):
    records=[r for r in data if r['model']==source and r['n']=='360']
    assert [r['risk'] for r in records]==['DCA','VA','maxloss']
    if source!='history':
        checkcells([title]+[percent(r[t]) for r in records for t in ('q95','maximum')])
    checkcells([title]+[percent(r['adjusted']) for r in records])
hist=read('history.csv')
for n in (360,480,600):
    rows=[r for r in hist if r['n']==str(n)]
    def counts(data):
        return [sum(float(a['y_'+x])<=float(a['q_'+x]) for a in data) for x in ('dca','va','loss')]
    checkcells([f'{n//12} years',len(rows),*counts(rows),*counts(rows[-485:])])
    assert rows[-485]['start']=='197607' and rows[-1]['start']=='201611'
g=read('exact.csv')
inside=[r for r in g if int(r['N'])>=4*int(r['h'])-2]
assert len(g)==372 and len(inside)==288 and all(r['attained']==r['exact']==r['proved_bound'] for r in inside)
assert sum(r['attained']!=r['exact'] for r in g)==28

from fractions import Fraction as Q
from math import sqrt
def pct3(v):
    return str((D(v)*100).quantize(D('.001'),rounding=ROUND_HALF_UP))
exact=read('discrete.csv')
assert len(exact)==6
for model,name in [('iid','Months'),('block','Year blocks')]:
    row=next(x for x in data if x['n']=='360' and x['model']==model and x['risk']=='maxloss')
    cells=[name]
    for key in ['q95','maximum','adjusted']:
        z=next(q for q in exact if q['model']==model and q['rule']==key)
        assert abs(Q(z['coverage'])-Q(z['exact']))<Q(1,10**39)
        cells.extend([pct3(z['coverage']),pct3(row[key])])
    checkcells(cells)
for n in [360,480,600]:
    m=n-119
    assert f'{m-m//20} of {m}' in paper
uncertainty=read('uncertainty.csv')
assert len(uncertainty)==27
for u in uncertainty:
    row=next(x for x in data if x['n']=='360' and x['model']==u['model'] and x['risk']==u['risk'])
    assert D(row[u['rule']])*20000==D(u['covered'])
    delta=float(row[u['rule']])-float(row['q95'])
    assert abs(delta-float(u['change_vs_q95']))<1e-12
    assert abs(sqrt(delta*(1-delta)/19999)-float(u['paired_se']))<1e-12
    if u['model']=='log' and (u['risk'],u['rule']) in [('DCA','maximum'),('VA','maximum'),('maxloss','adjusted')]:
        assert pct3(u['change_vs_q95']) in paper and pct3(u['paired_se']) in paper
assert max(float(u['se']) for u in uncertainty if u['rule']!='adjusted')<.00312
fresh=[x.split() for x in Path('sensitivity.txt').read_text().splitlines()]
assert len(fresh)==18
assert max(abs(float(x[-1])) for x in fresh)<=1.88
assert max(abs(D(x[-2])-D(x[-3])) for x in fresh)==D('0.0094')
print('All four tables, paired errors, sensitivity and combinatorial counts passed')
