#!/usr/bin/env python3
"""Figure 4: exclusion-ring profile.

Carrier-conditioned association at dhps as markers within an increasing radius
of the CDS are removed. Values from T53_exclusion_ring_10k.csv (10,000 perms).
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 8,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
})

R = np.array([0, 1, 2, 5, 10, 15, 20, 30])          # kb
NMARK = [25, 23, 23, 21, 20, 17, 17, 14]

SER = [
    ("GEAA, Jaccard",     [1.41, -0.01, -0.01, -1.13, -2.85, -3.81, -3.81, -1.98],
     "#257de0", "--", "o"),
    ("GEAA, concordance", [4.74, 0.99, 0.99, -0.99, -2.14, -1.50, -1.50, -0.05],
     "#257de0", "-", "D"),
    ("AGEAA, Jaccard",    [5.12, 3.40, 3.40, 2.35, -0.02, -2.29, -2.29, -1.09],
     "#e76624", "--", "o"),
    ("AGEAA, concordance", [7.15, 2.94, 2.94, 0.94, -0.71, -1.58, -1.58, -0.62],
     "#e76624", "-", "D"),
]

INK, GREY, BAND, GRID = "#1a1a1a", "#6e6e6e", "#e8e8e8", "#cfcfcf"

X = np.arange(len(R))           # evenly spaced thresholds, not a distance scale

fig, ax = plt.subplots(figsize=(6.3, 3.8), dpi=400)
ax.axhspan(-1.96, 1.96, color=BAND, zorder=0, linewidth=0)
ax.axhline(0, color=GRID, linewidth=0.6, zorder=1)

for name, z, col, ls, mk in SER:
    ax.plot(X, z, ls, color=col, linewidth=1.3, marker=mk, markersize=4.2,
            markerfacecolor="white", markeredgewidth=1.1, markeredgecolor=col,
            label=name, zorder=3, clip_on=False)

ax.annotate("two markers within 1 kb\nof the CDS removed",
            xy=(1.06, 1.3), xytext=(1.5, 5.3), fontsize=7, color=INK,
            ha="left", va="center",
            arrowprops=dict(arrowstyle="->", lw=0.7, color=GREY))

ax.set_xticks(X)
ax.set_xticklabels([f"{r}\n({n})" for r, n in zip(R, NMARK)])
ax.set_xlabel("Exclusion radius around the $dhps$ CDS, kb (markers retained)")
ax.set_ylabel("Standardised carrier-conditioned association ($z$)")
ax.set_xlim(-0.35, len(R) - 0.65)
ax.set_ylim(-5.0, 8.0)
ax.set_yticks(range(-4, 9, 2))
ax.yaxis.grid(True, color=GRID, linewidth=0.4, zorder=0)
ax.set_axisbelow(True)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(INK)

ax.legend(loc="upper right", frameon=False, fontsize=7,
          handlelength=2.4, labelspacing=0.45, borderaxespad=0.3)

fig.tight_layout(pad=0.6)
fig.savefig("Figure_ring.png", bbox_inches="tight", facecolor="white")
fig.savefig("Figure_ring.pdf", bbox_inches="tight", facecolor="white")
print("written")
for name, z, _, _, _ in SER:
    print(f"{name:20s} r=0 {z[0]:5.2f} -> r=1kb {z[1]:5.2f}  drop {z[0]-z[1]:5.2f}")
