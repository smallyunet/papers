from pathlib import Path
import pandas as pd, numpy as np

q = pd.read_csv("qin.csv")
assert q.prefixes.sum() == 5625 and q.error.max() < 1e-8
print("prefixes", q.prefixes.sum(), "max error", q.error.max())
e = pd.read_csv("composition.csv")
print("Unknown share", len(e), e.fraction.mean(), e.score_fraction.mean())
ref = pd.read_csv("inputs/daily.csv")
br = pd.read_csv("bridge.csv")
f = pd.read_csv("replay.csv").query('variant=="main" and complete')
assert len(f) == 604
for s, g in f.groupby("sample"):
    for rule, k in zip(["top", "cap2", "disjoint"], ["top", "two", "one"]):
        z = ref[(ref["sample"] == s) & (ref.rule == rule)].set_index("t")
        assert np.array_equal(g.t, z.index)
        for key, j in [
            ("gross", ""),
            ("fund", "_fund"),
            ("basis", "_basis"),
            ("signal", "_signal"),
        ]:
            assert np.allclose(z[key], g[k + j], rtol=1e-10, atol=1e-7)
        print(s, k, "cost 0.5", np.mean(z.gross - 0.5 * z.turn))
    v = g.opt2 - g.two_signal
    print(s, "cap2 miss", len(g), (v > 1e-7).sum(), v.mean(), v.max())
    for name, t in br[br["sample"] == s].groupby("stop"):
        assert len(t) == len(g)
        if name == "cert95":
            assert t.share.min() >= 0.95 - 1e-8
        if name == "exact":
            assert np.allclose(t.greedy, t.gross)
        print(
            s,
            name,
            t.k.median(),
            t.share.mean(),
            t.gross.mean(),
            t.gross.nsmallest(int(np.ceil(len(t) / 20))).mean(),
        )
print("Reconstructed values agree with original portfolio aggregates.")
