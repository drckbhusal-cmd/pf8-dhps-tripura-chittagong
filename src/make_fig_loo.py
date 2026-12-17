#!/usr/bin/env python3
"""Supplementary Fig. S2: leave-one-out influence.

(a) change in z when each marker is dropped, against distance from the dhps CDS
(b) change in z when each Tripura carrier is dropped

Values are read from T54_lomo_10k.csv, T55_loco_10k.csv and, for the full-cohort
reference values, T51_control_distribution_10k.csv (10,000 permutations, seed
20261214). Nothing is hardcoded. Leave-one-out z is rounded to two decimals and
the reference z to four, which is how the published figure was drawn.

The AGEAA series carry 14 carriers and the GEAA series 15, because one Tripura
carrier is GEAA but not AGEAA.

Usage:
    python make_fig_loo.py --root /path/to/results/tables --out /path/to/figs
    ROOT = '...'; OUT = '...'; exec(open('make_fig_loo.py').read())
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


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

_t51 = pd.read_csv(os.path.join(ROOT, "T51_control_distribution_10k.csv"))
_t54 = pd.read_csv(os.path.join(ROOT, "T54_lomo_10k.csv"))
_t55 = pd.read_csv(os.path.join(ROOT, "T55_loco_10k.csv"))
print(f"read T51 {_t51.shape}, T54 {_t54.shape}, T55 {_t55.shape} from {ROOT}")

_KEY = {"GEAA Jac": ("GEAA", "Jac-5308"), "GEAA Conc": ("GEAA", "Conc"),
        "AGEAA Jac": ("AGEAA", "Jac-5308"), "AGEAA Conc": ("AGEAA", "Conc")}

# full-cohort reference z at the dhps window
FULL = {}
for _n, (_c, _m) in _KEY.items():
    _r = _t51[(_t51.window == "dhps") & (_t51.carriers == _c) & (_t51.measure == _m)]
    assert len(_r) == 1, f"T51: expected one dhps row for {_c}/{_m}, got {len(_r)}"
    FULL[_n] = round(float(_r.z.iloc[0]), 4)

# panel a: markers ordered by distance from the CDS
_ref = _t54[(_t54.carriers == "GEAA") & (_t54.measure == "Jac-5308")].sort_values("dist_from_cds")
DIST = [int(v) for v in _ref.dist_from_cds]

LOMO = {}
for _n, (_c, _m) in _KEY.items():
    _s = _t54[(_t54.carriers == _c) & (_t54.measure == _m)].sort_values("dist_from_cds")
    assert list(_s.dist_from_cds) == DIST, f"T54: marker order differs for {_c}/{_m}"
    LOMO[_n] = [round(float(v), 2) for v in _s.z]

# panel b: one point per dropped carrier
LOCO = {}
for _n, (_c, _m) in _KEY.items():
    _s = _t55[(_t55.carriers == _c) & (_t55.measure == _m)]
    LOCO[_n] = [round(float(v), 2) for v in _s.z]


plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 8,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
})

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
fig.savefig(os.path.join(OUT, "Figure_loo.png"), bbox_inches="tight", facecolor="white")
# PDF output omits CreationDate, so re-rendering gives byte-identical files;
# with the timestamp in place every run differs in that field alone.
fig.savefig(os.path.join(OUT, "Figure_loo.pdf"), bbox_inches="tight",
            facecolor="white", metadata={"CreationDate": None})
print("written")
for name in ORDER:
    a = np.asarray(LOMO[name]) - FULL[name]
    b = np.asarray(LOCO[name]) - FULL[name]
    print(f"{PRETTY[name]:20s} marker dz [{a.min():5.2f},{a.max():5.2f}]  "
          f"carrier dz [{b.min():5.2f},{b.max():5.2f}]")
