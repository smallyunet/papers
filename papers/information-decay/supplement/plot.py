"""Draw Figure 1 from the reported estimates."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.ticker import FormatStrFormatter
here=Path(__file__).resolve().parent
df=pd.read_csv(here/'estimates.csv')
df=df[(df.model=='summary') & df.day.str.isdigit()]
plt.rcParams.update({'pdf.fonttype':42,'font.size':10,'text.color':'#1b2a39','axes.labelcolor':'#1b2a39'})
fig,axes=plt.subplots(1,2,figsize=(8.1,3.0),sharey=True)
for ax,key,title,col in zip(axes,['main','public'],['A   Funding Spy','B   Public archive'],['#185093','#08796b']):
    z=df[df.panel==key]
    x=z.day.astype(int).values
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e0e6ec',lw=.65)
    ax.axhline(0,color='#74808b',lw=.9)
    ax.errorbar(x,z.gain_bp,yerr=[z.gain_bp-z.lo95_bp,z.hi95_bp-z.gain_bp],
                color=col,ecolor=col,lw=1.4,elinewidth=1,capsize=2.1,fmt='o-',ms=4.6,mec='white',mew=.65)
    ax.set_xlim(.05,29)
    ax.set_ylim(-.115,.55)
    ax.set_xticks([1,3,5,7,14,21,28])
    ax.set_yticks([-.1,0,.1,.2,.3,.4,.5])
    ax.yaxis.set_major_formatter(FormatStrFormatter('%.1f'))
    ax.set_title(title,loc='left',fontsize=11,weight='bold',pad=6)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=4,labelsize=9)
    ax.set_xlabel('Forecast horizon (days)',labelpad=5)
axes[0].set_ylabel('Reduction in MAE (bp)',labelpad=6)
fig.subplots_adjust(left=.097,right=.985,bottom=.18,top=.87,wspace=.12)
fig.savefig(here.parent/'horizons.pdf')
