import numpy as np
def curves(r,q,g=0):
    # N paths, T transitions, T+1 unit deposits. Discount all amounts to date 0.
    n,T=r.shape
    A=np.column_stack((np.ones(n),np.cumprod(1+q,axis=1)))
    b=1/A
    a=b*np.cumsum((1+g)**np.arange(T+1))
    R=(1+r)/(1+q)
    assert np.min(R)>0
    # Solve each W_t(B)=a_t backwards, vectorising over all t>j.
    K=a.copy()
    for j in reversed(range(T)):
        v=K[:,j+1:]-b[:,j+1:j+2]
        m=a[:,j:j+1]
        z=R[:,j:j+1]
        K[:,j+1:]=np.where(v<=z*m,v/z,v+(1-z)*m)
    K=np.maximum(K-1,0)
    K[K<1e-9]=0
    L=K.max(1)
    c=np.cumsum(b[:,1:]+R*a[:,:-1]-a[:,1:],axis=1)
    assert np.allclose(L,np.maximum(0,-c.min(1)),atol=1e-7,rtol=1e-9)
    d=w=np.ones(n)
    for j in range(T):
        d=d*R[:,j]+b[:,j+1]
        w=w+(R[:,j]-1)*np.minimum(w,a[:,j])+b[:,j+1]
    rank=np.argsort(K,axis=1)
    x=np.take_along_axis(K,rank,1)
    factors=np.take_along_axis(np.column_stack((R,np.ones(n))),rank,1)
    slope=np.cumprod(factors[:,::-1],axis=1)[:,::-1][:,1:]-1
    y=np.column_stack((w-d,(w-d)[:,None]+np.cumsum(slope*np.diff(x,axis=1),axis=1)))
    assert np.allclose(y[:,-1],a[:,-1]+c[:,-1]-d,atol=1e-7,rtol=1e-9)
    y[abs(y)<1e-8]=0
    return x,y,K,d
