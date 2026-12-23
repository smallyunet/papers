import pandas as pd

f = pd.read_csv("results.csv")
d = f[f.fee == 0]
vals = "avg sd tail5 turn"
for (sample, mode), g in d.groupby(["sample", "mode"]):
    p = g.pivot(index="variant", columns="rule", values=vals.split())
    print(sample, mode)
    q = pd.concat(
        [p.xs(k, axis=1, level=1).add_suffix("_" + k) for k in ("top", "disjoint")],
        axis=1,
    )
    q["sacrifice"] = q.avg_top - q.avg_disjoint
    q["fee_cross"] = q.sacrifice / (q.turn_top - q.turn_disjoint)
    q["risk_adjusted_gain"] = q.avg_disjoint - q.avg_top * q.sd_disjoint / q.sd_top
    print(q.round(3).to_string())
print(
    d[d.variant == "main"][
        "sample mode rule n fund basis avg sd negative tail5 worst maxleg venue exposure turn breakeven".split()
    ]
    .round(3)
    .to_string(index=False)
)
q = pd.read_csv("intervals.csv")
print(q.query("peer=='top' and fee==0 and block==14").round(3).to_string(index=False))
print(pd.read_csv("holdout.csv").query("fee==0").round(3).to_string(index=False))
