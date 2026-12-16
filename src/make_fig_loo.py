#!/usr/bin/env python3
"""Figure 5: leave-one-out influence.

(a) change in z when each marker is dropped, against distance from the dhps CDS
(b) change in z when each Tripura carrier is dropped
Values from T54_lomo_10k.csv and T55_loco_10k.csv (10,000 permutations).
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 8,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
})

FULL = {"GEAA Jac": 1.4142, "GEAA Conc": 4.7421,
        "AGEAA Jac": 5.1240, "AGEAA Conc": 7.1460}

DIST = [563, 823, 2463, 3952, 5723, 11309, 11932, 12001, 23659, 23843,
        26846, 35225, 36636, 40719, 40728, 42889, 43234, 44199, 45342,
        45965, 46810, 47079, 47158, 47238, 47428]

LOMO = {
    "AGEAA Conc": [5.07, 5.09, 6.98, 5.43, 5.92, 7.93, 8.75, 6.97, 7.32, 8.09,
                   7.51, 6.50, 7.27, 8.53, 8.53, 7.18, 7.87, 7.31, 7.29, 7.23,
                   6.52, 7.09, 6.77, 7.26, 7.18],
    "AGEAA Jac":  [4.32, 4.38, 5.07, 4.53, 3.61, 5.97, 5.14, 4.30, 5.29, 6.17,
                   5.25, 4.98, 5.24, 5.30, 5.30, 5.18, 5.35, 5.17, 5.12, 5.10,
                   5.07, 5.29, 5.82, 5.13, 5.12],
    "GEAA Conc":  [3.14, 2.64, 4.57, 3.01, 3.97, 5.84, 6.44, 4.86, 4.81, 5.80,
                   5.10, 3.92, 4.84, 6.06, 6.06, 4.77, 5.20, 4.83, 4.80, 4.84,
                   4.13, 4.71, 4.30, 4.71, 4.70],
    "GEAA Jac":   [0.96, 0.60, 1.38, 0.73, 0.45, 2.59, 1.15, 0.84, 1.57, 2.51,
                   1.54, 1.20, 1.42, 1.50, 1.50, 1.44, 1.48, 1.43, 1.41, 1.41,
                   1.44, 1.67, 1.98, 1.43, 1.39],
}

LOCO = {
    "AGEAA Conc": [6.83, 6.80, 6.80, 7.02, 7.12, 6.82, 6.79, 6.93, 6.97,
                   6.73, 6.68, 7.07, 6.51, 6.91],
    "AGEAA Jac":  [4.90, 4.84, 4.84, 5.04, 5.20, 4.90, 4.81, 5.02, 5.20,
                   4.79, 4.80, 5.12, 4.78, 4.97],
    "GEAA Conc":  [4.59, 4.60, 4.60, 4.71, 4.70, 4.51, 4.52, 5.10, 4.64, 4.63,
                   4.50, 4.41, 4.61, 4.24, 4.64],
    "GEAA Jac":   [1.47, 1.45, 1.45, 1.49, 1.49, 1.31, 1.29, 1.92, 1.40, 1.53,
                   1.29, 1.27, 1.44, 1.21, 1.44],
}

STYLE = {  # name: (colour, marker, filled)
    "GEAA Jac":   ("#257de0", "o", False),
    "GEAA Conc":  ("#257de0", "D", True),
    "AGEAA Jac":  ("#e76624", "o", False),
    "AGEAA Conc": ("#e76624", "D", True),
}
ORDER = ["GEAA Jac", "GEAA Conc", "AGEAA Jac", "AGEAA Conc"]
PRETTY = {"GEAA Jac": "GEAA, Jaccard", "GEAA Conc": "GEAA, concordance",
          "AGEAA Jac": "AGEAA, Jaccard", "AGEAA Conc": "AGEAA, concordance"}

INK, GREY, GRID = "#1a1a1a", "#6e6e6e", "#cfcfcf"
YLIM = (-2.9, 2.4)

fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.2, 3.5), dpi=400,
                               gridspec_kw={"width_ratios": [1.65, 1]})

# ---- panel A: leave one marker out ----
d = np.asarray(DIST, float)
for name in ORDER:
    col, mk, filled = STYLE[name]
    dz = np.asarray(LOMO[name]) - FULL[name]
    axA.scatter(d, dz, s=28, marker=mk,
                facecolors=col if filled else "none",
                edgecolors=col, linewidths=1.0, zorder=3, label=PRETTY[name])
axA.axhline(0, color=INK, linewidth=0.8, zorder=2)
axA.set_xscale("log")
axA.set_xlim(380, 70000)
axA.set_ylim(*YLIM)
axA.set_xlabel("Distance of dropped marker from $dhps$ CDS (bp)")
axA.set_ylabel("Change in $z$ when dropped")
axA.set_xticks([1000, 10000])
axA.set_xticklabels(["1,000", "10,000"])
axA.yaxis.grid(True, color=GRID, linewidth=0.4, zorder=0)
axA.set_axisbelow(True)
axA.annotate("markers within 1 kb", xy=(700, -2.0), xytext=(1500, -2.55),
             fontsize=7, color=INK,
             arrowprops=dict(arrowstyle="->", lw=0.7, color=GREY))
axA.set_title("a   Leave one marker out", loc="left", fontsize=8.5, pad=6)

# ---- panel B: leave one carrier out ----
rng = np.random.default_rng(3)
for i, name in enumerate(ORDER):
    col, mk, filled = STYLE[name]
    dz = np.asarray(LOCO[name]) - FULL[name]
    jit = rng.uniform(-0.17, 0.17, size=dz.size)
    axB.scatter(i + jit, dz, s=28, marker=mk,
                facecolors=col if filled else "none",
                edgecolors=col, linewidths=1.0, zorder=3)
axB.axhline(0, color=INK, linewidth=0.8, zorder=2)
axB.set_xticks(range(4))
axB.set_xticklabels(["GEAA\nJac", "GEAA\nConc", "AGEAA\nJac", "AGEAA\nConc"])
axB.set_xlim(-0.6, 3.6)
axB.set_ylim(*YLIM)
axB.set_xlabel("Specification")
axB.yaxis.grid(True, color=GRID, linewidth=0.4, zorder=0)
axB.set_axisbelow(True)
axB.set_title("b   Leave one Tripura carrier out", loc="left", fontsize=8.5, pad=6)

for ax in (axA, axB):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK)

handles = []
for name in ORDER:
    col, mk, filled = STYLE[name]
    handles.append(Line2D([], [], marker=mk, linestyle="none",
                          markerfacecolor=col if filled else "none",
                          markeredgecolor=col, markeredgewidth=1.0,
                          markersize=5.2, label=PRETTY[name]))
axA.legend(handles=handles, loc="upper left", frameon=False, fontsize=7,
           labelspacing=0.4, handletextpad=0.6, borderaxespad=0.2)

fig.tight_layout(pad=0.7, w_pad=1.6)
fig.savefig("Figure_loo.png", bbox_inches="tight", facecolor="white")
fig.savefig("Figure_loo.pdf", bbox_inches="tight", facecolor="white")
print("written")
for name in ORDER:
    a = np.asarray(LOMO[name]) - FULL[name]
    b = np.asarray(LOCO[name]) - FULL[name]
    print(f"{PRETTY[name]:20s} marker dz [{a.min():5.2f},{a.max():5.2f}]  "
          f"carrier dz [{b.min():5.2f},{b.max():5.2f}]")
