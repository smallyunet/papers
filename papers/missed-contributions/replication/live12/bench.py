"""Single-machine research replay. Outputs prices, paths, per-strategy payments and outcomes."""
from fractions import Fraction as F
import csv,hashlib,zipfile,sys,json,re
from pathlib import Path
from policy import Recovery,root
here=Path(__file__).resolve().parent
def frozen():
    return histories()
def histories():
    if len(sys.argv)!=2:raise ValueError("Supply a directory with the four frozen ZIP archives")
    folder=Path(sys.argv[1])
    data=[]
    for market,(file,url,digest) in zip(['US','Japan','Europe','EM'],json.loads((here.parent/'monthly.json').read_text())):
        src=folder/file
        assert hashlib.sha256(src.read_bytes()).hexdigest()==digest
        with zipfile.ZipFile(src) as f: rows=f.read(f.namelist()[0]).decode('latin1').splitlines()
        vals={r[0].strip():1+(F(r[1])+F(r[-1]))/100 for r in csv.reader(rows) if r and re.fullmatch('[0-9]{6}',r[0].strip())}
        dates=[f'{1990+i//12:04d}{1+i%12:02d}' for i in range(6,432)]
        prices=[];p=1
        for m in dates:p*=vals[m];prices.append(p)
        for i in range(409):
            j=i+6
            D=sum(3000*prices[j]/v for v in prices[i:j])
            rel=[x/prices[j] for x in prices[j:j+12]]
            band=all(F(9,10)<=vals[m]<=F(11,10) for m in dates[j+1:j+12])
            data.append((market,dates[i],dates[j:j+12],float(D),list(map(float,rel)),band))
    return data

def best(prices,K,B):
    left=K;units=0.
    for p in sorted(prices):
        v=min(B,left);units+=v/p;left-=v
    return units

def rule(method,t,cash,gap,p,cap,base,initial,static):
    n=12-t
    if method=='flat':x=initial/12
    elif method=='early':x=cap
    elif method=='late':x=cash-(n-1)*cap
    elif method=='target':x=max(gap*p/n,cash-(n-1)*cap)
    elif method=='threshold':x=cap if cash>=gap*p else cash-(n-1)*cap
    elif method=='fixed':x=static[t]*initial
    else:raise ValueError(method)
    return min(cash,gap*p,cap,max(x,0.))
