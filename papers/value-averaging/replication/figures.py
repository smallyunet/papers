from run import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'svg.hashsalt':'va'})
ink='#111111';grey='#515151';dark='#333333'
def save(fig,name):
    fig.savefig('../'+name+'.svg',metadata={'Date':None},bbox_inches='tight',pad_inches=.04)
r=np.array([[-.13,.06,-.12,.03,-.06]])
x,y=sample(r,r*0,'base')
x,ix=np.unique(np.minimum(x[0],.42),return_index=True)
y=ledger(r,x[None,:])[0]*10000/6
fig,ax=plt.subplots(figsize=(6.5,2.15))
ax.axhline(0,c=ink,lw=.6)
for s,col in [(1,'#888888'),(-1,ink)]: ax.fill_between(x,0,y,where=s*y>=0,interpolate=True,color=col,alpha=.21)
ax.plot(x,y,lw=1.6,c=ink)
for j,z in enumerate([.0786579644,.1724492075,.33940384]):
    ax.plot(z,0,'o',color=ink,ms=4)
    ax.annotate(f'{z:.3f}',(z,0),xytext=(0,-15 if j==1 else 8),textcoords='offset points',ha='center')
ax.set(xlabel='Initial reserve (deposits)',ylabel='VA margin (bp)',xlim=(0,.42),ylim=(-5,3.4))
save(fig,'example')
d=pd.read_csv(P/'paths.csv.gz')
d=d[(d.months==60)&(d.start>='1990-07')&~d.market.isin(['BTC','ETH'])&(d['mode']=='base')]
fig,axs=plt.subplots(1,2,figsize=(7.2,2.85),layout='constrained')
ax=axs[0]
for cap,color,ls in zip(['all','24','12','6'],[ink,'#777777','#333333','#555555'],['-','--','-.',':']):
    v=d[d.cap==cap].two_bp
    grid=np.r_[0,np.sort(v[(v>0)&(v<50)].unique()),50]
    ax.step(grid,[(v>=x).sum() if x else (v>0).sum() for x in grid],where='pre',label='Unlimited' if cap=='all' else cap+' deposits',color=color,lw=1.5,ls=ls)
ax.set(xlabel='Minimum lead per side (bp)',ylabel='Windows with at least two reversals',xlim=(0,50),ylim=(0,80))
ax.axvline(10,ls=':',color='#888')
ax.legend(frameon=False,fontsize=8)
ax.set_title('A   Reserve limits',loc='left',weight='bold',fontsize=10)
ax=axs[1]
for k,start,c in [('Europe','2004-07',ink),('EM','2008-01',dark)]:
    p=sources()[k].loc[start:].iloc[:60];r=p.r.values[None,1:]
    x,y=clipped(*sample(r,0*r,'base'),6)
    ax.plot(x[0],y[0]/60*1e4,lw=1.5,color=c,ls='-' if k=='Europe' else '--',label=k+' from '+start)
ax.axhspan(-10,10,color='#ddd',alpha=.55,label='Within 10 bp')
ax.axhline(0,color='#999',lw=.6)
ax.legend(frameon=False,fontsize=8)
ax.set_title('B   Six-deposit cases',loc='left',weight='bold',fontsize=10)
ax.set(xlabel='Initial reserve (deposits)',ylabel='VA margin (bp)',xlim=(0,6))
save(fig,'historical')
s=d[d.cap=='6'].copy()
s['phase']=s.groupby('market').cumcount()%60
print(s.groupby('phase').fixed_flip10.sum().value_counts())
print(s.groupby('phase').fixed_flip10.mean().describe())

# Counts by start year. A blank tile denotes zero, including the final 13 columns.
years=pd.read_csv(P/'years.csv',index_col=0)
fig,ax=plt.subplots(figsize=(7.1,1.55),layout='constrained')
from matplotlib.colors import LinearSegmentedColormap
cmap=LinearSegmentedColormap.from_list('cases',['#f5f5f5','#bdbdbd','#555555','#101010'])
ax.imshow(years.to_numpy(),aspect='auto',cmap=cmap,vmin=0,vmax=9)
for i,row in enumerate(years.values):
    for j,n in enumerate(row):
        if n:ax.text(j,i,str(n),ha='center',va='center',fontsize=8,color='white' if n>=5 else ink)
ax.set_xticks(range(0,32,3),years.columns[::3],fontsize=8)
ax.set_yticks(range(4),['US','Japan','Europe','EM'],fontsize=8)
ax.set_xticks(np.arange(-.5,32),minor=True)
ax.set_yticks(np.arange(-.5,4),minor=True)
ax.grid(which='minor',color='white',linewidth=.8)
ax.tick_params(which='both',length=0,pad=4)
for sp in ax.spines.values():sp.set_visible(False)
ax.set_xlabel('Year of first deposit')
save(fig,'timing')

# Auxiliary construction and a compounded witness, on separate scales.
from construct import design
from pathlib import Path
import json
c,nodes,anc,_=design(5)
xx=np.array(list(map(float,nodes)))
yy=np.array([float(sum(r*min(t,b) for r,b in zip(c,anc))) for t in nodes])
fig,(left,right)=plt.subplots(1,2,figsize=(7.25,2.35),layout='constrained')
left.plot(xx,yy,color=grey,marker='o',markersize=3)
left.set_title('A   Auxiliary function, T = 5',loc='left',fontsize=9,weight='bold')
left.axhline(0,color=ink,lw=.6)
left.set(xlabel='Scaled reserve x',ylabel='G(x)')
left.set_ylim(-2.5,4.6)
for i,(x0,y0) in enumerate(zip(xx[1:],yy[1:]),1):
    left.annotate('z'+str(anc.index(nodes[i])).translate(str.maketrans('1234','₁₂₃₄')),(x0,y0),xytext=(3,5 if y0>0 else -10),textcoords='offset points',fontsize=8)
data=json.loads(Path('nine.json').read_text())
r=np.array([data['returns']],float);b=np.array(data['reserves'],float)
x,y=clipped(*sample(r,r*0,'base'),6)
right.axhspan(-10,10,color='#eeeeee')
right.axhline(0,color=ink,lw=.6)
right.plot(x[0],y[0]*10000/60,color=ink,lw=1.35)
right.scatter(b,ledger(r,b[None,:])[0]*10000/60,facecolors="white",edgecolors=ink,linewidths=.85,s=13,zorder=3)
right.set_title('B   Nine reversals, T = 59',loc='left',fontsize=9,weight='bold')
right.set(xlabel='Initial reserve (deposits)',ylabel='VA margin (bp)',xlim=(-.15,6.15))
save(fig,'construction')
