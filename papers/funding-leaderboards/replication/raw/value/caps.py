from engine import panel, run, np, pd

f = pd.read_csv("daily.csv.gz")
rng = np.random.default_rng(999)
out = []
diff = []
for sample in ["early", "late"]:
    data = panel(sample)
    base = f.query('sample==@sample and mode=="pool" and variant=="main"')
    top = base.query('rule=="top"').set_index("t")
    for q in [1, 2, 3, 4, 5, 10]:
        cap = (
            base.query("rule=='disjoint'").set_index("t")
            if q == 1
            else run(sample, data, "pool", "main", q)
            .query('rule=="cap2"')
            .set_index("t")
        )
        assert cap.index.equals(top.index)
        if q in [2, 10]:
            assert np.allclose(
                cap.gross, base[base.rule == ("cap2" if q == 2 else "top")].gross
            )
        if q == 1:
            assert np.allclose(cap.gross, base[base.rule == "disjoint"].gross)

        def tail(a):
            n = int(np.ceil(a.shape[-1] * 0.05))
            return np.partition(a, n - 1, axis=-1)[..., :n].mean(-1)

        ratio = cap.gross.std() / top.gross.std()
        out.append(
            dict(
                sample=sample,
                quota=q,
                n=len(cap),
                gross=cap.gross.mean(),
                sd=cap.gross.std(ddof=0),
                tail=tail(cap.gross.values),
                turn=cap.turn.mean(),
                cost1=(cap.gross - cap.turn).mean(),
                maxleg=cap.maxleg.mean(),
                venue=cap.venue.mean(),
                retention=cap.gross.mean() / top.gross.mean(),
                loss_saved=1 - tail(cap.gross.values) / tail(top.gross.values),
                riskmatched=cap.gross.mean() - top.gross.mean() * ratio,
            )
        )
        if q == 10:
            continue
        for span in ["all", "first", "last"]:
            mask = top.index < (top.index.min() + top.index.max() + 1) / 2
            m = {"all": np.ones(len(top), bool), "first": mask, "last": ~mask}[span]
            z = top[m]
            a = z.gross.values
            b = cap[m].gross.values
            n = len(z)
            ix = (
                rng.integers(n, size=(3000, int(np.ceil(n / 14)), 1)) + np.arange(14)
            ) % n
            ix = ix.reshape(3000, -1)[:, :n]
            for k, meth in [
                ("mean", lambda x: x.mean(-1)),
                ("sd", lambda x: x.std(-1)),
                ("tail", tail),
            ]:
                lo, hi = np.percentile(meth(b[ix]) - meth(a[ix]), [2.5, 97.5])
                diff.append([sample, q, span, k, meth(b) - meth(a), lo, hi])
tab = pd.DataFrame(out)
tab.to_csv("caps.csv", index=False)
print(tab.round(3).to_string(index=False))
df = pd.DataFrame(diff, columns=["sample", "cap", "span", "metric", "diff", "lo", "hi"])
df.to_csv("cap_ci.csv", index=False)
print(df[df.cap == 2].round(3).to_string(index=False))
