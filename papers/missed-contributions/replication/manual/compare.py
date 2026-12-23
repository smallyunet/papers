"""Identical windows and adversarial tests, only the decision rule varies."""
from pathlib import Path
from manual_rule import choose
import sys,csv,collections,math
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'live12'))
from bench import frozen,best,rule,Recovery
from stress import paths
from lower import witness,F

methods=['threshold','simple25','simple125','card','dynamic','early','flat']
tests=[(k,str(i),18000,p,1) for i,(k,p) in enumerate(paths()) if best(p,18000,1875)>=18000-1e-7]
assert collections.Counter(x[0] for x in tests)=={'tree':87,'edge':1306,'boundary':3641,'uniform':3641}
synthetic_only = sys.argv[1:] == ['--stress-only']
hist=[] if synthetic_only else frozen()
assert synthetic_only or len(hist)==1636
def go(method,d,ps,E):
    g=d; c=18000+E
    pays=[];finish=0
    obj=Recovery(d,cash=c,grid=125 if d==18000 else 36) if method=='dynamic' else None
    for t,p in enumerate(ps,1):
        if obj:x,_=obj.next(p)
        elif method in ('flat','early','threshold'):
            x=rule(method,t-1,c,g,p,1875,18000,18000+E,None)
        else:
            x=choose(t,g*p,c,125 if method=='simple125' else 25,method=='card')
        assert -1e-7<=x<=min(g*p,c,1875)+1e-7
        c-=x;g=max(0,g-x/p)
        if not finish and g<1e-7:finish=t
        pays.append(x)
    assert abs(g-max(0,d-sum(x/p for x,p in zip(pays,ps))))<1e-6
    return [int(finish>0),finish,18000+E-c,g*ps[-1],*pays]

def run():
    with open(here/'runs.csv','w') as f:
        out=csv.writer(f)
        out.writerow(['case','market','start','D','band','original','extra','method','success','finished','spent','end_gap']+['p%d'%i for i in range(1,13)])
        for par in [False,True]:
            group=[('par' if par else 'history',m,s,18000 if par else d,p,b) for m,s,ds,d,p,b in hist]
            if par:group.extend((k,'synthetic',s,d,p,b) for k,s,d,p,b in tests)
            for E in [329.6125,330,350,375]:
                wins=collections.Counter()
                for typ,m,s,d,ps,b in group:
                    orig=best(ps,18000,1875)>=d-1e-7
                    for mode in methods:
                        res=go(mode,d,ps,E)
                        if par and orig and b and (mode=='dynamic' or mode=='card' and E==330 or mode=='simple25' and E==350 or mode=='simple125' and E==375):assert res[0],(typ,m,s,d,mode)
                        out.writerow([typ,m,s,d,int(b),int(orig),E,mode,*res])
                        if typ in ('history','par'):wins[mode]+=res[0]
                print(par,E,wins,flush=True)
if __name__=='__main__':run()
