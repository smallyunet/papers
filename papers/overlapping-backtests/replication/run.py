import numpy as np, csv, json, hashlib, re, zipfile
from pathlib import Path
from numpy.lib.stride_tricks import sliding_window_view as windows
p=Path(__file__).resolve().parent
name,url,digest=json.loads((p/'monthly.json').read_text())[0]
source=p/'data'/name
assert hashlib.sha256(source.read_bytes()).hexdigest()==digest
with zipfile.ZipFile(source) as z:
    rows=[x.split(',') for x in z.read(z.namelist()[0]).decode('latin1').splitlines() if re.match(r'^\d{6}\s*,',x)]
us=np.array([float(x[1])+float(x[-1]) for x in rows])/100
months=[int(x[0][:4])*12+int(x[0][4:6]) for x in rows]
assert np.all(np.diff(months)==1) and us.min()>-1
print(len(us),rows[0][0],rows[-1][0],digest)
rng=np.random.default_rng(212002)
H=120
def score(r):
    n=r.shape[1]-119
    w=np.ones((len(r),n)); z=w*0; b=z.copy()
    for i in range(1,H):
        x=r[:,i:i+n]
        w*=1+x;w+=1;z+=i*x;np.maximum(b,-z,out=b)
    return np.array([120-w,b,windows(-r,H,axis=1).max(-1)])
def sample(model,L):
    if model=='log':
        s=.16/np.sqrt(12)
        return np.expm1(rng.normal(np.log1p(.006)-s*s/2,s,(200,L)))
    if model=='iid': return rng.choice(us,(200,L))
    return us[rng.integers(len(us)-11,size=(200,L//12,1))+np.arange(12)].reshape(200,L)
def get(a,n):
    m=n-H+1;k=(95*m+99)//100
    t=a[:,:,:m];y=a[:,:,n]
    return np.stack([y-np.partition(t,k-1,axis=2)[:,:,k-1],y-t.max(2),y-t[:,:,::H].max(2)],axis=2)
def draw(model,n):
    return np.concatenate([get(score(sample(model,n+H)),n) for _ in range(100)],axis=1)
if __name__=='__main__':
    delta=np.sort(draw('log',360)[:,:,0],axis=1)[:,19000]
    print('corrections',delta)
    (p/'adjustments.json').write_text(json.dumps(dict(zip(('DCA','VA','maxloss'),delta.tolist())),indent=2)+'\n')
    extra=[]
    with open('metrics.csv','w') as f:
        out=csv.writer(f);out.writerow('n model risk count q95 maximum disjoint adjusted se95'.split())
        for n in (360,480,600):
            for model in ('log','iid','block','history'):
                a=draw(model,n) if model!='history' else get(score(windows(us,n+H)),n)
                for label,x,d in zip(('DCA','VA','maxloss'),a,delta):
                    if n==360 and model!='history':
                        raw=x[:,0]<=0
                        for rule,flags in [('q95',raw),('maximum',x[:,1]<=0),('adjusted',x[:,0]<=d)]:
                            change=flags.astype(float)-raw
                            extra.append([model,label,rule,int(flags.sum()),flags.std(ddof=1)/np.sqrt(len(x)),change.mean(),change.std(ddof=1)/np.sqrt(len(x))])
                    rates=(x<=0).mean(0);q=rates[0]
                    out.writerow([n,model,label,len(x),*rates,(x[:,0]<=d).mean() if n==360 else '',np.sqrt(q*(1-q)/len(x)) if model!='history' else ''])
                f.flush()

    with open('uncertainty.csv','w') as f:
        out=csv.writer(f)
        out.writerow('model risk rule covered se change_vs_q95 paired_se'.split())
        out.writerows(extra)
