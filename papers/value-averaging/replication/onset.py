from run import *
df=pd.read_csv(P/'paths.csv.gz')
df=df[(df.start>='1990-07')&(df.months==60)&(df['mode']=='base')&(df.cap=='all')&~df.market.isin(['BTC','ETH'])]
a=[];data=sources()
for row in df[df.n10>=1].itertuples():
    r=data[row.market].loc[row.start:row.end].r.values[None,1:]
    x,y=sample(r,r*0,'base')
    x,ind=np.unique(x[0],return_index=True);y=y[0,ind]/60*10000
    prev=0;hits=[]
    for i,v in enumerate(y):
        if abs(v)<10 or np.sign(v)==prev:continue
        prev=np.sign(v)
        hits.append(0 if i==0 else x[i-1]+(x[i]-x[i-1])*(10*prev-y[i-1])/(v-y[i-1]))
    assert len(hits)==1+row.n10
    a.append([row.market,row.start,*hits])
z=pd.DataFrame(a,columns=['market','start','first_significant','first_reversal','second_reversal'])
z.to_csv(P/'onset.csv',index=False)
print(z.describe())
print(z.groupby('market').second_reversal.median())
