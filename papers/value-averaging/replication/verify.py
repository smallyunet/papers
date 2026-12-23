"""Compare computed outcomes with the empirical exhibits in the paper."""
import pandas as pd
from pathlib import Path
P=Path("results")
a=pd.read_csv(P/"summary.csv")
a=a[(a.market=="pooled")&(a["mode"]=="base")]
s=a[(a.period=="common")&(a.h==60)].set_index("cap").loc[["6","12","24","all"]]
assert s[["multi0","multi5","multi10","multi25","multi50","multi100"]].values.tolist()==[[18,6,2,0,0,0],[52,41,26,8,0,0],[70,60,47,28,7,1],[72,62,49,28,7,1]]
assert s.max_two.round(2).tolist()==[16.34,40.20,120.26,120.26]
assert s.loc["6","fixed10"]==143
b=pd.read_csv(P/"benchmark.csv")
b=b[(b["mode"]=="base")&(b.cap==6)]
assert b.groupby("rule")[["wins","losses"]].sum().values.tolist()==[[594,832],[390,1044]]
assert b.pivot(index="market",columns="rule",values="wins").loc[["US","Japan","Europe","EM"]].values.tolist()==[[77,63],[141,139],[162,71],[214,117]]
assert pd.read_csv(P/"directions.csv").set_index("market").loc[["US","Japan","Europe","EM"]].values.tolist()==[[6,10,0],[13,58,0],[14,12,1],[24,6,1]]
assert a[(a.period=="common")&(a.cap=="6")].sort_values("h")[["N","any10","multi10"]].values.tolist()==[[1564,200,22],[1468,152,2],[1228,40,0]]
assert a[(a.period=="recent")&(a.cap=="6")].sort_values("h")[["N","multi10"]].values.tolist()==[[628,1],[532,0],[292,0]]
assert pd.read_csv(P/"onset.csv").second_reversal.quantile([.25,.5,.75]).round(2).tolist()==[9.92,11.59,14.10]
print("Paper checks passed")
