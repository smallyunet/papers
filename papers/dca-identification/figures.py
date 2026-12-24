"""Regenerate both vector figures from source/ using Matplotlib."""
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#849099','text.color':'#1f3442',
                     'xtick.color':'#293e49','ytick.color':'#293e49'})
blue='#175572'
red='#b44822'
fig,ax=plt.subplots(figsize=(6.25,2.42))
for a,b,s in [(0,1,'Lead'),(1,2,'Plateau'),(2,3,'Three slots')]:
    ax.text((a+b)/2,1.27,s,ha='center',weight='bold')
    ax.axvline(b,color='#acb8c0',lw=.8,ls=':')
ax.axvspan(1,2,color='#eef3f4')
ax.plot([0,1,2],[0,1,1],color=blue,lw=2)
for i,bit in enumerate([1,0,1]):
    a=2+i/3
    ax.plot([a,a+1/9,a+2/9],[1,1+(1-2*bit)/9,1],lw=2,color=red if bit else blue)
    ax.plot([a+2/9,a+3/9],[1,1],lw=2,color=blue)
    ax.text(a+1/6,.67,str(bit),ha='center',weight='bold')
ax.text(2.5,.45,'Slot indicators',ha='center')
ax.annotate('Investment starts here',xy=(1.5,1),xytext=(1.5,.28),ha='center',fontsize=8,
            arrowprops={'arrowstyle':'->','color':blue})
ax.set(xlim=(-.01,3.04),ylim=(-.02,1.45),xticks=[0,1,2,3],xticklabels=['0','$s$','$2s$','$3s$'],
       yticks=[0,1],yticklabels=['0','$as$'],ylabel='Target log price')
fig.tight_layout(pad=.4)
fig.savefig('cycle.pdf')
with open('replication/finite.csv') as f: data=list(csv.DictReader(f))
fig,ax=plt.subplots(figsize=(6.25,2.86))
for T,sigma,c,style,z in [(120,.05,blue,'-',14),(120,.10,red,'-',20),(240,.05,blue,'--',20),(240,.10,red,'--',29)]:
    rows=[x for x in data if int(x['months'])==T and float(x['monthly_log_sd'])==sigma and int(x['q'])<=34]
    ys=[float(x['combined_log_bp']) for x in rows]
    ax.semilogy(range(1,35),ys,style,color=c,lw=1.6,label=f'{T} months, {sigma:.0%}')
    ax.plot(z,ys[z-1],'o',ms=4,mec='white',mew=.45,color=c)
ax.set(xlim=(1,34),ylim=(.01,2000),xticks=[1,5,10,14,20,25,29,34],xlabel='Information order q',ylabel='Upper bound (log bp)')
ax.set_yticks([.01,.1,1,10,100,1000],labels=['0.01','0.1','1','10','100','1,000'])
ax.yaxis.set_minor_locator(FixedLocator([]))
ax.grid(axis='y',color='#bcc7cc',lw=.45)
ax.axhline(1,lw=.85,color='#465660')
ax.legend(frameon=False,loc='lower left',fontsize=8)
fig.tight_layout(pad=.55)
fig.savefig('bounds.pdf')
