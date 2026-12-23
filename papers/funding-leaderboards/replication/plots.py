from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from matplotlib.ticker import PercentFormatter

out = Path(__file__).resolve().parents[1]
out.mkdir(exist_ok=True)
plt.rcParams.update(
    {
        "font.size": 9,
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "axes.axisbelow": True,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "font.family": "DejaVu Sans",
        "text.color": "#142f47",
        "xtick.color": "#334e60",
        "ytick.color": "#334e60",
    }
)
navy, teal, rust = "#1c4264", "#007970", "#ac481a"


def save(f, name):
    f.savefig(out / (name + ".pdf"), bbox_inches="tight", pad_inches=0.05)
    plt.close(f)


s = (
    pd.read_csv("tables/inventory.csv")
    .query("M==10")
    .rename(columns={"open95": "k95", "open100": "k100"})
)
f, axs = plt.subplots(1, 2, figsize=(7.1, 2.55), sharey=True)
for ax, (n, title) in zip(
    axs,
    [
        ("all", "A    Ten venues   /   401 days"),
        ("api", "B    Six venues   /   299 days"),
    ],
):
    g = s[s.panel == n]
    ax.grid(axis="y", color="#dde5e9", lw=0.65)
    ax.set_title(title, loc="left", fontsize=10, pad=9)
    for v, c, l, ls in [
        ("depth", navy, "Feasible", "-"),
        ("k95", teal, "95% certified", "--"),
        ("k100", rust, "Exact certified", ":"),
    ]:
        x = np.arange(10, 62)
        ax.step(
            x,
            [(g[v] <= k).mean() for k in x],
            where="post",
            label=l,
            color=c,
            linestyle=ls,
            lw=1.7,
        )
    ax.set(
        xlim=(10, 61),
        ylim=(-0.01, 1.03),
        xticks=np.arange(10, 61, 10),
        yticks=np.arange(0, 1.01, 0.25),
        xlabel="Rank reached",
    )
    ax.yaxis.set_major_formatter(PercentFormatter(1, 0))
axs[0].set_ylabel("Share of days")
f.legend(
    *axs[0].get_legend_handles_labels(),
    loc="lower center",
    frameon=False,
    ncol=3,
    bbox_to_anchor=(0.52, -0.22),
)
save(f, "depth")
f, axs = plt.subplots(1, 2, figsize=(7.2, 1.68))
for ax, links, title in zip(
    axs,
    [[(0, 3)], [(0, 2), (1, 3)]],
    ["A    Take the largest first", "B    Reassign its endpoints"],
):
    ax.axis("off")
    ax.set_xlim(-0.24, 3.3)
    ax.set_ylim(-0.55, 1.6)
    ax.text(-0.16, 1.38, title, size=10, weight="bold")
    for i in range(4):
        ax.scatter(i, 0, s=130, color=navy, zorder=4)
        ax.text(i, -0.35, ["3.0", "1.9", "1.1", "0.0"][i], ha="center")
    for (i, j), color in zip(links, [teal, rust]):
        h = 0.87 if i == 0 else 0.46
        ax.plot([i, i, j, j], [0, h, h, 0], color=color, lw=1.6)
        ax.text(
            (i + j) / 2 + (0.45 if i == 1 else 0),
            h + 0.08,
            "3.0" if j - i == 3 else "1.9",
            ha="center",
            color=color,
            size=9,
        )
save(f, "pairs")
inv = pd.read_csv("tables/inventory.csv").query('panel=="api"')
fig, axs = plt.subplots(1, 2, figsize=(7.25, 2.32), gridspec_kw={"wspace": 0.38})
ax = axs[0]
for m, c, ls in [(10, navy, ":"), (15, teal, "--"), (20, rust, "-")]:
    g = inv.query("M==@m")
    v = g.open100 - g.known100
    x = np.arange(1, 37)
    ax.step(
        x,
        [(v >= k).mean() for k in x],
        where="post",
        c=c,
        lw=1.7,
        ls=ls,
        label=f"{m} pairs",
    )
ax.legend(frameon=False, loc="upper right", fontsize=8)
ax.set(
    xlabel="Rows saved, at least",
    ylim=(-0.02, 1.03),
    xticks=[1, 5, 10, 15, 20, 25, 30, 35],
    yticks=[0, 0.25, 0.50, 0.75, 1],
    xlim=(1, 36),
)
ax.set_title("A    Earlier exact certification", loc="left", fontsize=10, pad=8)
ax = axs[1]
g = inv[inv.M == 20]
x = np.arange(6)
vals = [(g.depth == g.known95).sum()] + [
    g["pass" + str(t)].sum() for t in (1, 2, 4, 8, 20)
]
ax.bar(x, np.array(vals) / len(g), color=[teal] + [navy] * 4 + [rust], width=0.62)
for i, v in enumerate(vals):
    ax.text(i, v / len(g) + 0.022, str(v), ha="center", fontsize=8)
ax.set(
    xlabel="Extra unseen pairs allowed",
    xticks=x,
    xticklabels=["0", "1", "2", "4", "8", "20"],
    ylim=(0, 1.14),
    yticks=[0, 0.25, 0.5, 0.75, 1],
)
ax.set_title("B    Immediate 95% test, 20 pairs", loc="left", fontsize=10, pad=8)
for ax in axs:
    ax.grid(axis="y", color="#dae4eb", lw=0.7)
    ax.yaxis.set_major_formatter(PercentFormatter(1, 0))
save(fig, "inventory")
ci = pd.read_csv("review/sensitivity.csv")
fig, axs = plt.subplots(1, 2, figsize=(7.25, 2.58), gridspec_kw={"wspace": 0.56})
for ax, (s, ex, tail, title) in zip(
    axs,
    [
        ("early", ["hl", "deribit"], ["Hyperliquid", "Deribit"], "A    Earlier"),
        ("late", ["mexc", "bingx"], ["MEXC", "BingX"], "B    Later"),
    ],
):
    z = (
        ci[ci["sample"] == s]
        .set_index("test")
        .loc[
            ["calendar14"]
            + ["omit_" + n for n in ["binance", "bybit", "kucoin", "aster"] + ex]
        ]
    )
    ax.axvline(0, lw=0.8, color="#405b70")
    ax.grid(axis="x", color="#dfe6ec", lw=0.7)
    for i, r in enumerate(z.itertuples()):
        ax.errorbar(
            r.tail,
            i,
            xerr=[[r.tail - r.loT], [r.hiT - r.tail]],
            fmt="o",
            ms=4,
            capsize=2,
            color=(navy if i == 0 else rust if r.tail < 0 else teal),
        )
    ax.set_yticks(
        range(7), ["All venues", "Binance", "Bybit", "KuCoin", "Aster"] + tail
    )
    ax.set_ylim(6.55, -0.55)
    ax.set_xlabel("Tail change (bp/day)")
    ax.set_title(title, loc="left", fontsize=10, pad=7)
save(fig, "venues")
