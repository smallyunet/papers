import numpy as np
def ci(delta,l=14):
 # Circular blocks in calendar time, paired within date.
 num=len(delta);rng=np.random.default_rng(197)
 if num<2*l:return np.nan,np.nan,np.nan
 starts=rng.integers(num,size=(5000,int(np.ceil(num/l))))
 idx=(starts[:,:,None]+np.arange(l))%num
 sim=delta[idx.reshape(5000,-1)[:,:num]].mean(1)
 return *np.quantile(sim,[.025,.975]),(1+(abs(sim-delta.mean())>=abs(delta.mean())).sum())/5001
def daily(x,days):
 g=days-days.min()
 return np.bincount(g,x)[np.bincount(g)>0]/np.bincount(g)[np.bincount(g)>0]
def summarize(group,mask,base,alt,days,truth):
 e,f=truth-base,truth-alt
 u,v=abs(e),abs(f)
 def avg(q):return daily(q,days).mean()
 z=daily(u-v,days); lo,hi,pval=ci(z)
 return dict(group=group,subset=mask,n=len(z),obs=len(v),baseMAE=avg(u),mae=avg(v),bp=z.mean(),gain=100*z.mean()/avg(u),pooled=100*(1-v.mean()/u.mean()),rmse0=np.sqrt(avg(e*e)),rmse=np.sqrt(avg(f*f)),lo=lo,hi=hi,p=pval,wins=(z>0).mean(),q99=np.quantile(v,.99),baseq99=np.quantile(u,.99))
