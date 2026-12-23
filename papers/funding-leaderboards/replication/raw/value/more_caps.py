from engine import panel, run, pd

frames = []
for name in ["early", "late"]:
    data = panel(name)
    for quota in [3, 4, 5, 10]:
        f = run(name, data, "pool", "main", quota).query("rule=='cap2'").copy()
        f["rule"] = "cap" + str(quota)
        frames.append(f)
pd.concat(frames).to_csv("other_caps.csv.gz", index=False)
