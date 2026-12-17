#!/usr/bin/env python3
"""Figure 1: study design and derivation of the reported statistic.

Panel b is read from T60_carrier_noncarrier_10k.csv (10,000 permutations, seed
20261214, 5,308-sample allele orientation): the observed carrier and non-carrier
contrasts, the permutation null mean and SD, the excess and z. Nothing in panel b
is hardcoded.

Panel a states the cohort composition (1,732 samples; 30 Tripura, 859 Chittagong,
843 Myanmar; 15, 514 and 330 GEAA carriers). These counts are NOT read from a
deposited table, because none carries them in this form - T23_carrier_classification
reports the pre-window-filter stage, not the analysis cohort. They are the figures
stated in the Methods and reproduced by the cohort assertions in notebook 01. If the
cohort definition ever changes, panel a must be updated by hand.

Usage:
    python make_fig1.py --root /path/to/results/tables --out /path/to/figs
    ROOT = '...'; OUT = '...'; exec(open('make_fig1.py').read())
"""
import os
import sys

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch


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

SRC = os.path.join(ROOT, "T60_carrier_noncarrier_10k.csv")
_t60 = pd.read_csv(SRC)
print(f"read {SRC}  ({_t60.shape[0]}x{_t60.shape[1]})")


def _row(group):
    r = _t60[(_t60.definition == "GEAA") & (_t60.measure == "Jaccard")
             & (_t60.group == group)]
    assert len(r) == 1, f"T60: expected one GEAA/Jaccard/{group} row, got {len(r)}"
    return r.iloc[0]


_carr, _non = _row("carrier"), _row("non-carrier")
OBS_C = round(float(_carr.observed), 4)
OBS_N = round(float(_non.observed), 4)
NULL_M = round(float(_carr.null_mean), 4)
NULL_S = round(float(_carr.null_sd), 4)
EXCESS = round(float(_carr.excess), 4)
ZVAL = round(float(_carr.z), 2)
NPERM = 10000

# panel a: cohort composition - see the note in the docstring above
N_TRI, N_CHI, N_MYA = 30, 859, 843
C_TRI, C_CHI, C_MYA = 15, 514, 330


plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 9,
})

CARR, NON, INK, GREY = "#257de0", "#e76624", "#1a1a1a", "#6e6e6e"
PANEL = "#f2f2f0"

fig = plt.figure(figsize=(7.0, 6.1), dpi=400)
axA = fig.add_axes([0.02, 0.46, 0.96, 0.50]); axA.axis("off")
axB = fig.add_axes([0.02, 0.02, 0.96, 0.38]); axB.axis("off")
axA.set_xlim(0, 100); axA.set_ylim(0, 100)
axB.set_xlim(0, 100); axB.set_ylim(0, 100)

def box(ax, x, y, w, h, title, lines):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.6,rounding_size=2",
                                linewidth=1.1, edgecolor="#4a4a4a", facecolor="white"))
    ax.text(x + w / 2, y + h - 6, title, ha="center", va="center",
            fontsize=10, fontweight="bold", color=INK)
    for k, (txt, col) in enumerate(lines):
        ax.text(x + w / 2, y + h - 17 - k * 10, txt, ha="center", va="center",
                fontsize=9, color=col)

# ---- panel a ----
axA.text(-1, 97, "a", fontsize=13, fontweight="bold", color=INK)
box(axA, 2, 36, 32, 30, f"Tripura  (n = {N_TRI})",
    [(f"{C_TRI} GEAA carriers", CARR), (f"{N_TRI - C_TRI} non-carriers", NON)])
box(axA, 62, 62, 36, 30, f"Chittagong  (n = {N_CHI})",
    [(f"{C_CHI} carriers", CARR), (f"{N_CHI - C_CHI} non-carriers", NON)])
box(axA, 62, 6, 36, 30, f"Myanmar  (n = {N_MYA})",
    [(f"{C_MYA} carriers", CARR), (f"{N_MYA - C_MYA} non-carriers", NON)])

for y0, y1, lab, ly in ((54, 80, "pairwise similarity to Chittagong", 79),
                        (48, 24, "pairwise similarity to Myanmar", 19)):
    axA.add_patch(FancyArrowPatch((35, y0), (60, y1), arrowstyle="-|>",
                                  mutation_scale=13, linewidth=1.1,
                                  color="#4a4a4a", shrinkA=0, shrinkB=2))
    axA.text(42, ly, lab, ha="center", va="center", fontsize=8.0,
             style="italic", color="#3a3a3a",
             bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
axA.text(47, 51, "computed separately\nfor carriers and non-carriers",
         ha="center", va="center", fontsize=8.5, color="#3a3a3a",
         bbox=dict(facecolor="white", edgecolor="none", pad=2))
axA.text(50, -6, "Pairs are matched on carrier status. Pairwise similarity is computed over "
         "pair-informative SNPs in a\n100 kb window at $dhps$ and, separately, in "
         "control windows.", ha="center", va="center", fontsize=8.5, color="#3a3a3a")

# ---- panel b ----
axB.text(-1, 103, "b", fontsize=13, fontweight="bold", color=INK)
ROWS = [
    ("Observed contrast, GEAA carriers", f"{OBS_C:+.4f}", CARR),
    ("Observed contrast, non-carriers", f"{OBS_N:+.4f}", NON),
    ("GEAA-carrier contrast null, labels shuffled\n"
     f"within population \u00d7 year ({NPERM:,} draws)",
     f"mean {NULL_M:+.4f},  SD {NULL_S:.4f}", "#3a3a3a"),
]
y = 86
for lab, val, col in ROWS:
    axB.text(1, y, lab, ha="left", va="center", fontsize=9, color=col)
    axB.text(58, y, val, ha="left", va="center", fontsize=9, color=col)
    y -= 15 if "\n" not in lab else 19

axB.plot([1, 99], [34, 34], color="#9a9a9a", linewidth=0.9)
axB.add_patch(FancyBboxPatch((1, 4), 98, 27, boxstyle="round,pad=0.4,rounding_size=1",
                             linewidth=0, facecolor=PANEL))
axB.text(3, 24, f"Excess over the null  =  {OBS_C:.4f} \u2212 {NULL_M:.4f}",
         ha="left", va="center", fontsize=9, color=INK)
axB.text(58, 24, f"{EXCESS:+.4f}", ha="left", va="center", fontsize=10.5,
         fontweight="bold", color=INK)
axB.text(3, 11, f"$z$  =  {EXCESS:.4f} / {NULL_S:.4f}", ha="left", va="center",
         fontsize=9, color=INK)
axB.text(58, 11, f"{ZVAL:.2f}", ha="left", va="center", fontsize=10.5,
         fontweight="bold", color=INK)
axB.text(97, 18, "the principal reported\neffect is the excess,\nnot the raw difference",
         ha="right", va="center", fontsize=8, style="italic", color="#5a5a5a")
axB.text(1, -4, "Calculations use unrounded values; the components shown here are rounded.",
         ha="left", va="center", fontsize=8, color=GREY)

fig.savefig(os.path.join(OUT, "Figure_design.png"), bbox_inches="tight", facecolor="white")
# PDF output omits CreationDate, so re-rendering gives byte-identical files;
# with the timestamp in place every run differs in that field alone.
fig.savefig(os.path.join(OUT, "Figure_design.pdf"), bbox_inches="tight",
            facecolor="white", metadata={"CreationDate": None})
print(f"written; check {OBS_C} - {NULL_M} = {round(OBS_C - NULL_M, 4)}"
      f"  z = {round(EXCESS / NULL_S, 2)}")
