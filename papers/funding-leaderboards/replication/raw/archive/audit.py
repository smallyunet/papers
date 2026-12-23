import pandas as pd,numpy as np
def read():
 d=pd.read_csv('market.csv.gz',names='venue asset id category verified factor ms rate'.split(),keep_default_na=False)
 d['hour']=np.rint(d.ms/3600000).astype(int)
 d['lag']=d.ms-d.hour*3600000
 d['bp']=d.rate*1e4
 return d
if __name__=='__main__':
 d=read()
 print(pd.__version__,len(d),d.category.value_counts(),d.factor.value_counts().head())
 print(d.groupby('venue').agg({'asset':'nunique','id':'nunique','ms':'size','lag':['min','max'],'bp':['min','max']}))
 print(d.groupby('id').size().describe(),d.duplicated(['id','hour']).sum())
 print(d.groupby('venue').id.unique().apply(lambda x:list(x[:3])))
 print(d.groupby('venue').lag.apply(lambda x:(x.abs()>60000).mean()))
