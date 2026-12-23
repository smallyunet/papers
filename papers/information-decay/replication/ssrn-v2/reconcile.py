import pandas as pd
import numpy as np
d=pd.read_csv('diagnostics.csv')
s=d[d['sample']=='public'].set_index('test')
for k,v in {'gain1':.32161,'gain7':.04238,'gain1minus7':.27923,'gainsame_target':.27709,'lag_average1minus7':.25263,'past_average1minus7':.02523,'last_added1minus7':.22555}.items():
 assert abs(s.loc[k,'bp']-v)<.0001
t=pd.read_csv('rule-check.csv')
np.testing.assert_allclose(t[t.lag==28].bp,[.00976,.00883,.00200,.00775,.00460,.00944],atol=.0001)
print('Replication checks passed')
