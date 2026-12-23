from inventory import *

f = pd.read_csv("tables/inventory.csv")
df = f.query('panel=="api"')
common = df[df.M == 20].date
rng = np.random.default_rng(2294)
for (lab, m), g in f.groupby(["panel", "M"]):
    coarse = g.unseen >= g.weak
    assert np.allclose(g.loc[coarse, "open"], g.loc[coarse, "known"])
    print(
        lab,
        m,
        len(g),
        "unseen sufficient",
        sum(coarse),
        "improved certificate",
        sum(g.known > g.open + 1e-10),
        "extra exact",
    )
    print(
        "earlier and immediate95",
        [
            (s, sum(g.open100 > g["extra" + str(s)]), int(g["pass" + str(s)].sum()))
            for s in [1, 2, 4, 8, 20]
        ],
    )
    if lab == "api":
        sub = g[g.date.isin(common)]
        a = g.copy()
        a["savings"] = a.open100 - a.known100
        y = (
            a.set_index(pd.to_datetime(a.date))
            .savings.reindex(pd.date_range("2025-01-01", "2025-10-30"))
            .values
        )
        n = len(y)
        ix = (rng.integers(0, n, (4000, (n + 13) // 14, 1)) + np.arange(14)) % n
        ci = np.percentile(np.nanmean(y[ix.reshape(4000, -1)[:, :n]], 1), [2.5, 97.5])
        print(
            "calendar CI",
            ci,
            "common",
            len(sub),
            (sub.open100 - sub.known100).mean(),
            sum(sub.open100 > sub.known100),
            "subperiods",
            a.groupby(a.date < "2025-06-01").savings.mean().to_dict(),
        )
print(
    "announced ends",
    sum(json.loads(line)[-1] for line in gzip.open("tables/lists.jsonl.gz", "rt")),
)
