#!/usr/bin/env python3
"""Figure: genomic-background comparison.

Standardised carrier-conditioned association (z) in 11 rule-defined control
windows against the dhps target window, under four analysis specifications.
Values from results/tables/T51_control_distribution_10k.csv (10,000 permutations).
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 8,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.direction": "out",
    "ytick.direction": "out",
})

CONTROLS = ["mid1", "mid2", "mid3", "mid5", "mid7", "mid8",
            "mid9", "mid10", "mid11", "mid12", "mid14"]

Z = {
    "GEAA\nJaccard": {
        "controls": [-1.2416, -2.3686, 2.3695, 1.7261, -0.0273, 2.2676,
                     -4.0984, 0.6850, -0.9772, -0.4500, -4.3418],
        "dhps": 1.4142},
    "GEAA\nconcordance": {
        "controls": [-0.9817, -0.7158, 5.0117, 1.3834, 2.9327, -5.3253,
                     -5.0145, -0.0125, 2.6056, -0.3308, -2.9776],
        "dhps": 4.7421},
    "AGEAA\nJaccard": {
        "controls": [-1.1133, -3.0442, 1.9560, 2.8621, 1.0402, 2.0677,
                     -3.9154, 0.8845, -0.0146, -0.4741, -5.1385],
        "dhps": 5.1240},
    "AGEAA\nconcordance": {
        "controls": [-1.0939, -0.6428, 4.6991, 2.4674, 3.9902, -5.5862,
                     -5.0197, -0.2918, 2.8159, -0.3847, -4.3036],
        "dhps": 7.1460},
}

INK = "#1a1a1a"
ACCENT = "#257de0"
GREY = "#6e6e6e"
BAND = "#e8e8e8"
GRID = "#cfcfcf"

fig, ax = plt.subplots(figsize=(6.9, 3.6), dpi=400)

# reference band: conventional two-sided significance under the within-window null
ax.axhspan(-1.96, 1.96, color=BAND, zorder=0, linewidth=0)
ax.axhline(0, color=GRID, linewidth=0.6, zorder=1)

rng = np.random.default_rng(7)
labels = list(Z.keys())

for i, lab in enumerate(labels):
    cz = np.asarray(Z[lab]["controls"])
    jitter = rng.uniform(-0.13, 0.13, size=cz.size)
    ax.scatter(i + jitter - 0.10, cz, s=26, facecolors="none",
               edgecolors=GREY, linewidths=0.9, zorder=3)
    ax.scatter([i + 0.22], [Z[lab]["dhps"]], s=52, marker="D",
               color=ACCENT, edgecolors="white", linewidths=0.8, zorder=4)
    # label the one control window that exceeds dhps
    if lab == "GEAA\nconcordance":
        k = int(np.argmax(cz))
        ax.annotate("chr3", xy=(i + jitter[k] - 0.10, cz[k]),
                    xytext=(i - 0.52, cz[k] + 0.35), fontsize=7, color=INK,
                    arrowprops=dict(arrowstyle="-", lw=0.6, color=GREY))

ticklabels = list(labels)
ticklabels[0] = ticklabels[0] + "\n(primary)"
ax.set_xticks(range(len(labels)))
ax.set_xticklabels(ticklabels)
ax.set_xlim(-0.75, len(labels) - 0.45)
ax.set_ylim(-7.2, 8.4)
ax.set_yticks(range(-6, 9, 2))
ax.set_ylabel("Standardised carrier-conditioned association ($z$)")
ax.yaxis.grid(True, color=GRID, linewidth=0.4, zorder=0)
ax.set_axisbelow(True)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(INK)

handles = [
    Line2D([], [], marker="o", linestyle="none", markerfacecolor="none",
           markeredgecolor=GREY, markersize=5.2, markeredgewidth=0.9,
           label="Control windows (n = 11)"),
    Line2D([], [], marker="D", linestyle="none", color=ACCENT,
           markersize=5.8, label="$dhps$ window"),
    Patch(facecolor=BAND, edgecolor="none",
          label="$|z| < 1.96$ under within-window null"),
]
ax.legend(handles=handles, loc="upper left", frameon=False,
          fontsize=7, handletextpad=0.6, borderaxespad=0.2,
          labelspacing=0.5)

fig.tight_layout(pad=0.6)
fig.savefig("Figure_background.png", bbox_inches="tight", facecolor="white")
fig.savefig("Figure_background.pdf", bbox_inches="tight", facecolor="white")
print("written")

for lab in labels:
    cz = np.asarray(Z[lab]["controls"])
    d = Z[lab]["dhps"]
    rank = 1 + int((cz > d).sum())
    print(f"{lab.replace(chr(10),' '):22s} dhps {d:6.2f}  controls "
          f"{cz.min():6.2f} to {cz.max():5.2f}  mean {cz.mean():6.2f} "
          f"sd {cz.std(ddof=1):5.2f}  rank {rank}/12")
