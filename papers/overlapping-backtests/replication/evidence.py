"""Run from replication/. Historical scores recomputed without calling run.score."""
import csv, numpy as np
from run import us,rows,score,windows
from fractions import Fraction as Q
from tag import calc
from offsets import offsets
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'svg.hashsalt':'coverage','axes.spines.left':False,'axes.spines.bottom':False})
ink='#183651';teal='#117478';red='#aa4b29';light='#e6eef2'
def save(fig,name):
    fig.savefig('../'+name+'.svg',metadata={'Date':None})
    plt.close(fig)
def geometry():
    N=24;h=6;d=2;B=10
    order=[*range(B,N),*range(d,B-d),0,1,8,9]
    rank=[1+order.index(i) for i in range(N)]
    deg=[sum(rank[(i+j)%N]>rank[i] for j in range(h,N-h+1)) for i in range(N)]
    assert [i for i,c in enumerate(deg) if c<=d]==list(range(B))
    fig,ax=plt.subplots(figsize=(7,1.65));fig.subplots_adjust(0,0,1,1);ax.axis('off')
    ax.set(xlim=(-4,24),ylim=(-.35,4.5))
    for i in range(N):
        for y,v in enumerate([deg[i],rank[i],i]):
            ax.add_patch(plt.Rectangle((i,y),.96,.92,facecolor=(teal if i<B else light) if y==0 else (ink if y==1 else 'white')))
            ax.text(i+.48,y+.46,str(v),ha='center',va='center',color='white' if y==1 or (y==0 and i<B) else ink,fontsize=8)
    for y,label in enumerate(['Higher','Rank','Start']):ax.text(-3.95,y+.42,label,va='center',color=ink)
    for a,b,label,c in [(0,2,'Edge',teal),(2,8,'Middle',teal),(8,10,'Edge',teal),(10,24,'Outside',ink)]:
        ax.plot([a+.1,b-.1],[3.05,3.05],color=c,lw=1.5)
        ax.text((a+b)/2,3.62,label,ha='center',va='center',color=c,fontsize=8)
    print('ranks',rank,deg);save(fig,'circle')
def history():
    R=windows(us,120);prices=np.cumprod(1+R,axis=1)
    vals=np.stack([120-(prices[:,-1,None]/prices).sum(1),
        np.maximum(0,-np.cumsum(R[:,1:]*np.arange(1,120),axis=1).min(1)),-R.min(1)])
    orig=score(us[None,:])[:,0,:]
    np.testing.assert_allclose(vals,orig,rtol=1e-10,atol=1e-10)
    # use original recurrence to keep exact tie convention
    results={}; details=[]
    for n in [360,480,600]:
        m=n-119;k=(95*m+99)//100
        train=windows(orig,m,axis=1)[:,:len(us)-n-119]
        q=np.sort(train,axis=-1)[:,:,k-1];y=orig[:,n:]
        covered=y<=q;results[n]=covered
        print(n,'all',covered.sum(1),'matched',covered[:,-485:].sum(1),'max', (y<=train.max(2)).sum(1))
        for i in range(y.shape[1]):
            details.append([n,rows[n+i][0],*q[:,i],*y[:,i]])
        if n==360:
            print('offsets',[(min(a),max(a)) for a in [[r[j::120].mean() for j in range(120)] for r in covered]])
    with open('history.csv','w') as f:
        w=csv.writer(f);w.writerow('n start q_dca q_va q_loss y_dca y_va y_loss'.split());w.writerows(details)
    fig,axes=plt.subplots(3,1,figsize=(7,2.05),sharex=True)
    fig.subplots_adjust(.215,.18,.98,.87,hspace=.35)
    from matplotlib.colors import ListedColormap
    for ax,line,name in zip(axes,results[360],['DCA shortfall','VA reserve','Worst month']):
        ax.imshow(line[None,:],cmap=ListedColormap([red,light]),aspect='auto',interpolation='nearest',extent=[1956.5,1956.5+len(line)/12,0,1])
        ax.set_yticks([]);ax.tick_params(length=0,labelsize=8)
        ax.text(-.022,.5,name,ha='right',va='center',transform=ax.transAxes,color=ink)
    axes[-1].set_xticks([1960,1970,1980,1990,2000,2010,2016])
    axes[0].text(0,1.34,'Start of the ten-year test period',color=ink,transform=axes[0].transAxes,fontsize=8.5)
    axes[0].text(1,1.34,'Rust = threshold exceeded',ha='right',color=red,transform=axes[0].transAxes,fontsize=8.5)
    save(fig,'history')
def curve():
    fig,ax=plt.subplots(figsize=(7,2.5));fig.subplots_adjust(.09,.2,.97,.93)
    d=np.arange(0,31)
    for v,n,c in [(100*(241-d)/242,'IID continuous scores',ink),(100*(1-120/(480-d)*(1+d/(481-d))),'Worst month (IID)',teal),(100*(1-(120+2*d)/480),'Cyclic minimum',red)]:
        ax.plot(d,v,color=c,lw=1.7,label=n)
        ax.scatter([12],[v[12]],s=20,c=c,zorder=4)
        ax.text(12.6,v[12]+1.05,'%.2f%%'%v[12],color=c,fontsize=8)
    ax.axvline(12,color='#aaaaaa',lw=.7,linestyle='--')
    ax.set_xticks([0,6,12,18,24,30]);ax.set_yticks([60,70,80,90,100]);ax.set_ylabel('Coverage (%)')
    ax.set_xlabel('Rank offset, d = 241 − k')
    ax.grid(axis='y',color=light);ax.legend(loc='center right',frameon=False,fontsize=8,ncol=1,bbox_to_anchor=(.388,.59))
    save(fig,'ranks')
if __name__=='__main__':
    geometry();history();curve()
    old=calc((),exact=True);new=calc((56,),exact=True)
    assert old==offsets(113,(14,35,56,77,98))
    assert Q(715685640329,10**12)<new<Q(715685640330,10**12)<old
    print('ordinary',float(old),old,'tiered',float(new),new)
