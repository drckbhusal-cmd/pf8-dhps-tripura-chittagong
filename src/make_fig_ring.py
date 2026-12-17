#!/usr/bin/env python3
"""Figure 4: exclusion-ring profile.

Carrier-conditioned association at dhps as markers within an increasing radius
of the CDS are removed.

Values are read from T53_exclusion_ring_10k.csv (10,000 permutations, seed
20261214). Nothing is hardcoded. z is rounded to two decimals before plotting,
which is how the published figure was drawn; without that the markers shift by
a fraction of a pixel and the figure no longer matches the one in the paper.

Usage:
    python make_fig_ring.py --root /path/to/results/tables --out /path/to/figs
    ROOT = '...'; OUT = '...'; exec(open('make_fig_ring.py').read())
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def _arg(flag, default=None):
    for a in sys.argv[1:]:
        if a.startswith(flag + "="):
            return a.split("=", 1)[1]
    if flag in sys.argv:
        i = sys.argv.index(flag)
        if i + 1 < len(sys.argv):
            return sys.argv[i + 1]
    return default


ROOT = globals().get("ROOT") or _arg("--root") or os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "results", "tables")
OUT = globals().get("OUT") or _arg("--out") or "."
os.makedirs(OUT, exist_ok=True)

SRC = os.path.join(ROOT, "T53_exclusion_ring_10k.csv")
t53 = pd.read_csv(SRC)
print(f"read {SRC}  ({t53.shape[0]}x{t53.shape[1]})")

R_BP = sorted(t53.radius_bp.unique())
R = [int(r / 1000) for r in R_BP]
NMARK = [int(t53.loc[t53.radius_bp == r, "markers"].iloc[0]) for r in R_BP]


def series(carriers, measure):
    s = t53[(t53.carriers == carriers) & (t53.measure == measure)]
    s = s.set_index("radius_bp").reindex(R_BP)
    assert not s.z.isna().any(), f"missing radii for {carriers}/{measure}"
    return [round(float(v), 2) for v in s.z]


SER = [
    ("GEAA, Jaccard",      series("GEAA", "Jac-5308"),  "#257de0", "--", "o"),
    ("GEAA, concordance",  series("GEAA", "Conc"),      "#257de0", "-",  "D"),
    ("AGEAA, Jaccard",     series("AGEAA", "Jac-5308"), "#e76624", "--", "o"),
    ("AGEAA, concordance", series("AGEAA", "Conc"),     "#e76624", "-",  "D"),
]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 8,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
})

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
fig.savefig(os.path.join(OUT, "Figure_ring.png"), bbox_inches="tight", facecolor="white")
# PDF output omits CreationDate, so re-rendering gives byte-identical files;
# with the timestamp in place every run differs in that field alone.
fig.savefig(os.path.join(OUT, "Figure_ring.pdf"), bbox_inches="tight",
            facecolor="white", metadata={"CreationDate": None})
print("written")
for name, z, _, _, _ in SER:
    print(f"{name:20s} r=0 {z[0]:5.2f} -> r=1kb {z[1]:5.2f}  drop {z[0]-z[1]:5.2f}")
