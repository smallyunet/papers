from sources import sources,windows,pd,P
from curves import np,curves
# Exact knots for positive proportional fee, zero cash rate.
# z=position+cash/(1+fee) after trading. Last date marked pre-trade.
def fee_knots(r,f):
    n,T=r.shape
    h=1+f; l=(1-f)/h
    # Breakpoints as functions of z_j for transition j -> j+1
    a=np.arange(1,T+1,dtype=float)
    t=np.minimum(a,(a+1)/(1+r))
    t[:,-1]=a[-1]
    K=np.concatenate([np.broadcast_to(a,(n,T)),t],axis=1).reshape(n,2,T)
    for j in reversed(range(T-1)):
        R=1+r[:,j,None,None]
        m=a[j]
        v=K[:,:,j+1:]-1/h
        y=R*m-(1-l)*np.maximum(0,R*m-m-1)
        K[:,:,j+1:]=np.where(v>=y,m+v-y,np.where(v<=m+1,v/R,(m+1+(v-m-1)/l)/R))
    return np.sort(np.c_[np.zeros(n),np.maximum(0,h*K.reshape(n,-1)-1)],axis=1)

def ledger(r,B,f=0,q=None):
    # Independent book using risky holdings and cash; terminal deposit cancels
    h=1+f
    c=B.copy(); bank=B.copy(); y=0; d=0
    for j in range(r.shape[1]):
        c=c+1
        buy=np.minimum(j+1-y,c/h)
        c=c-buy-f*abs(buy)
        assert c.min()>-1e-7
        R=1+r[:,j,None]
        y=(y+buy)*R
        d=(d+1/h)*R
        if q is not None:
            c*=1+q[:,j,None];bank*=1+q[:,j,None]
    return y+c-d-bank

def clipped(x,y,M):
    if M is None:return x,y
    ix=(x<=M).sum(1)-1; line=np.arange(len(x))
    j=np.minimum(ix+1,x.shape[1]-1)
    dx=x[line,j]-x[line,ix]
    val=y[line,ix]+(M-x[line,ix])*(y[line,j]-y[line,ix])/np.where(dx>0,dx,1)
    # Preserve the last true knot AND the actual endpoint. Even when
    # the cash margin is flat beyond the last knot, invested DCA is not.
    return np.c_[np.minimum(x,M),np.full(len(x),M)], np.c_[np.where(x>M,val[:,None],y),val]

def peaks(y):
    # largest threshold for one and two strict reversals
    one=np.maximum(0,np.minimum(y.max(1),-y.min(1)))
    def peak(z):
        left=np.maximum.accumulate(-z,axis=1)
        right=np.maximum.accumulate(-z[:,::-1],axis=1)[:,::-1]
        return np.minimum(z,np.minimum(left,right)).max(1)
    return one,np.maximum(0,np.maximum(peak(y),peak(-y)))

def counts(y,levels):
    prev=np.zeros((len(y),len(levels)))
    N=prev.copy()
    for col in y.T:
        s=np.sign(col[:,None])*(abs(col[:,None])>=levels)
        N+=s*prev<0
        prev=np.where(s!=0,s,prev)
    return N.astype(int)
def sample(r,q,mode):
    n,T=r.shape
    if mode.startswith('fee'):
        f=float(mode[3:])/10000
        x=fee_knots(r,f)
        y=ledger(r,x,f)
        # Check linearity on all segments against separate executions.
        assert np.allclose(ledger(r,(x[:,1:]+x[:,:-1])/2,f),(y[:,1:]+y[:,:-1])/2,atol=1e-7,rtol=1e-9)
        assert np.allclose(ledger(r,x[:,-1:]+1,f),y[:,-1:],atol=1e-7,rtol=1e-9)
    else:
        q=q if mode=='rf' else 0*r
        x,y,_,_=curves(r,q)
        y*=np.prod(1+q,axis=1)[:,None]
        assert np.allclose(y,ledger(r,x,q=q),atol=1e-7,rtol=1e-9)
    y[abs(y)<1e-8]=0
    return x,y
levels=np.array([0,1,5,10,25,50,100,200,500])
def main():
    rows=[]; events=[]; fixed=[]
    for k,p in sources().items():
        p=p.dropna().loc[:'2025-12']
        for h in [36,60,120]:
            if len(p)<h:continue
            r=windows(p.r.values,h)[:,1:];q=windows(p.rf.values,h)[:,1:]
            for mode in ['base','rf','fee10','fee50']:
                X,Y=sample(r,q,mode)
                meta=pd.DataFrame(dict(start=p.index[:len(r)].astype(str),end=p.index[h-1:].astype(str),market=k,months=h,mode=mode))
                for cap in [None,6,12,24]:
                    x,y=clipped(X,Y,cap)
                    val=y/h*10000
                    m1,m2=peaks(val)
                    N=counts(val,levels)
                    assert np.all((N[:,3]>=2)==(m2>=10)) and np.all((N[:,3]>=1)==(m1>=10))
                    d=meta.copy()
                    d['cap']=cap or 'all'
                    d['one_bp']=m1;d['two_bp']=m2
                    d['start_bp']=val[:,0];d['end_bp']=val[:,-1]
                    d['both_cap_bp']=peaks(y/(h+x)*10000)[1]
                    d['swing_bp']=np.ptp(val,axis=1)
                    d['fixed_flip10']=(val[:,0]*val[:,-1]<0)&(np.minimum(abs(val[:,0]),abs(val[:,-1]))>=10)
                    d['change_bp']=val[:,-1]-val[:,0]
                    for j,b in enumerate(levels):d[f'n{b}']=N[:,j]
                    rows.append(d)
                    if cap is None and mode=='base':
                        for i in np.where(N[:,0]>=2)[0]:
                            for B,F in zip(*[np.unique(x[i]),val[i,np.unique(x[i],return_index=True)[1]]]):
                                events.append([k,h,d.start[i],B,F])
    a=pd.concat(rows,ignore_index=True)
    a.to_csv(P/'paths.csv.gz',index=False,float_format='%.10g',compression=dict(method='gzip',mtime=0))
    pd.DataFrame(events,columns='market months start reserve margin_bp'.split()).to_csv(P/'knots.csv',index=False)
    summary=[]
    equity=~a.market.isin(['BTC','ETH'])
    for name,df in [('full',a),('common',a[equity&(a.start>='1990-07')]),('recent',a[equity&(a.start>='2010-01')])]:
        for g in [df,df.assign(market='pooled')]:
            for (k,h,md,b),z in g.groupby(['market','months','mode','cap']):
                result=dict(period=name,market=k,h=h,mode=md,cap=b,N=len(z),max_two=z.two_bp.max(),bothcap10=(z.both_cap_bp>=10).sum(),fixed10=z.fixed_flip10.sum(),change_median=z.change_bp.median(),change_q05=z.change_bp.quantile(.05),change_q95=z.change_bp.quantile(.95),improve10=(z.change_bp>=10).sum(),worsen10=(z.change_bp<=-10).sum())
                for bp in levels:
                    t=z[f'n{bp}']
                    result.update({f'any{bp}':(t>=1).sum(),f'multi{bp}':(t>=2).sum(),f'max{bp}':t.max()})
                summary.append(result)
    pd.DataFrame(summary).to_csv(P/'summary.csv',index=False,float_format='%.7g')
if __name__=='__main__':main()
