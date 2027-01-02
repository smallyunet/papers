"""Render vector figures from public aggregates. Optional, TeX uses checked-in PDFs."""

from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT.parent
blue = "#204d73"
red = "#b34625"
grey = "#526477"
mpl.rcParams.update(
    {
        "font.size": 9,
        "font.family": "DejaVu Sans",
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlesize": 10,
        "text.color": "#172b3d",
        "xtick.color": grey,
        "ytick.color": "#192937",
    }
)


def save(fig, name):
    fig.savefig(
        OUT / (name + ".pdf"),
        bbox_inches="tight",
        pad_inches=0.04,
        metadata={"CreationDate": None, "ModDate": None},
    )
    plt.close(fig)


r = pd.read_csv(ROOT / "inputs/rolling.csv", parse_dates=["date"]).set_index("date")
splits = (
    pd.read_csv(ROOT / "inputs/pairs_rolling.csv")
    .groupby("split")
    .mean(numeric_only=True)
)
fig, ax = plt.subplots(
    1, 2, figsize=(7.6, 3.2), gridspec_kw={"width_ratios": [1, 1.6], "wspace": 0.32}
)
ax[0].set_title("A   Asset splits")
ax[1].set_title("B   Trailing 90-day means")
y = np.arange(10)
for a in ax:
    a.set_axisbelow(True)
for i, (key, color, lab, m) in enumerate(
    [("net", blue, "Network", "o"), ("joint", red, "Joint tree", "s")]
):
    ax[0].scatter(
        splits[key] - splits.mix,
        y + (i - 0.5) * 0.28,
        s=16,
        c=color,
        marker=m,
        label=lab,
        zorder=3,
    )
    ax[1].plot(
        (r[key] - r.mix).rolling(90).mean(),
        c=color,
        lw=1.15,
        ls=["-", "--"][i],
        label=lab,
    )
ax[0].set_yticks(y, splits.index)
ax[0].invert_yaxis()
ax[0].set_xlim(left=0)
ax[0].xaxis.grid(color="#d2dce3", lw=0.6)
ax[0].xaxis.set_major_locator(MaxNLocator(4))
ax[1].yaxis.grid(color="#d2dce3", lw=0.6)
ax[1].axhline(0, c=grey, lw=0.8)
ax[1].set_xticks(
    pd.to_datetime([f"{y}-01-01" for y in range(2024, 2028)]),
    ["2024", "2025", "2026", "2027"],
)
ax[1].legend(frameon=False, loc="upper right", fontsize=8)
ax[0].set_xlabel("Gain (bp)")
ax[1].set_xlabel("Window ending date")
ax[1].set_ylabel("Gain (bp)")
save(fig, "blending")

g = pd.read_csv(ROOT / "inputs/states.csv").query("kind=='state'")
fig, ax = plt.subplots(1, 2, figsize=(7.5, 2.6), sharey=True)
for a, p, h in zip(ax, ["rolling", "new"], ["A   Rolling", "B   Early transfer"]):
    sub = g[g.panel == p].sort_values("label")
    a.set_title(h)
    pos = np.arange(6)
    left = np.zeros(6)
    for key, c, label in zip(
        ["w0", "w20", "w80", "w160"],
        ["#d6e1eb", blue, "#70aaa6", "#c2683e"],
        ["Static", "20 rounds", "80 rounds", "160 rounds"],
    ):
        share = 100 * sub[key].values
        a.barh(pos, share, left=left, color=c, height=0.72, label=label)
        if key == "w20":
            for j, v in enumerate(share):
                a.text(
                    left[j] + v / 2,
                    j,
                    f"{v:.0f}%",
                    ha="center",
                    va="center",
                    color="white",
                    size=8,
                )
        left += share
    a.set_xlim(0, 100)
    a.set_xticks([0, 25, 50, 75, 100])
ax[0].set_yticks(
    pos, ["Low", "Low + shift", "Middle", "Middle + shift", "High", "High + shift"]
)
ax[0].invert_yaxis()
ax[0].legend(loc="upper center", bbox_to_anchor=(1.08, -0.13), ncol=4, frameon=False)
save(fig, "weights")

ci = pd.read_csv(ROOT / "intervals.csv")
fig, ax = plt.subplots(1, 2, figsize=(7.3, 2.7), sharey=True)
keys = [
    "net-mix",
    "joint-mix",
    "direct-fixed",
    "convex-fixed",
    "fixed20-adaptive",
    "mix-adaptive",
]
for a, k, title in zip(ax, ["rolling", "new"], ["A   Rolling", "B   Early transfer"]):
    a.set_title(title)
    q = ci[(ci.panel == k) & (ci.block == 14)].set_index("contrast").loc[keys]
    a.axvline(0, color=grey, lw=0.8)
    a.set_axisbelow(True)
    a.xaxis.grid(color="#d2dce3", lw=0.6)
    for j, (_, row) in enumerate(q.iterrows()):
        color = blue if row.lo > 0 else (red if row.hi < 0 else grey)
        a.plot([row.lo, row.hi], [j, j], lw=1.8, c=color)
        a.scatter(
            row.gain,
            j,
            c=color,
            s=21,
            marker="o" if (row.lo > 0 or row.hi < 0) else "D",
            zorder=3,
        )
    for y in [1.5, 3.5]:
        a.axhline(y, color="#c8d4dc", lw=0.6)
    a.set_ylim(5.55, -0.55)
    a.xaxis.set_major_locator(MaxNLocator(5))
    a.set_xlabel("Difference in MAE (bp)")
ax[0].set_yticks(
    range(6),
    [
        "Network − blend",
        "Joint tree − blend",
        "Direct − R160",
        "Static − R160",
        "R20 − adaptive",
        "Blend − adaptive",
    ],
)
save(fig, "intervals")
