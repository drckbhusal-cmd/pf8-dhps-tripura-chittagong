#!/usr/bin/env python3
"""Figure 1: study design and derivation of the reported statistic.
Panel b values from T60_carrier_noncarrier_10k.csv (10,000 permutations,
5,308-sample allele orientation)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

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
box(axA, 2, 36, 32, 30, "Tripura  (n = 30)",
    [("15 GEAA carriers", CARR), ("15 non-carriers", NON)])
box(axA, 62, 62, 36, 30, "Chittagong  (n = 859)",
    [("514 carriers", CARR), ("345 non-carriers", NON)])
box(axA, 62, 6, 36, 30, "Myanmar  (n = 843)",
    [("330 carriers", CARR), ("513 non-carriers", NON)])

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
    ("Observed contrast, GEAA carriers", "+0.1045", CARR),
    ("Observed contrast, non-carriers", "+0.0201", NON),
    ("GEAA-carrier contrast null, labels shuffled\n"
     "within population × year (10,000 draws)", "mean +0.0824,  SD 0.0156", "#3a3a3a"),
]
y = 86
for lab, val, col in ROWS:
    axB.text(1, y, lab, ha="left", va="center", fontsize=9, color=col)
    axB.text(58, y, val, ha="left", va="center", fontsize=9, color=col)
    y -= 15 if "\n" not in lab else 19

axB.plot([1, 99], [34, 34], color="#9a9a9a", linewidth=0.9)
axB.add_patch(FancyBboxPatch((1, 4), 98, 27, boxstyle="round,pad=0.4,rounding_size=1",
                             linewidth=0, facecolor=PANEL))
axB.text(3, 24, "Excess over the null  =  0.1045 − 0.0824",
         ha="left", va="center", fontsize=9, color=INK)
axB.text(58, 24, "+0.0221", ha="left", va="center", fontsize=10.5,
         fontweight="bold", color=INK)
axB.text(3, 11, "$z$  =  0.0221 / 0.0156", ha="left", va="center",
         fontsize=9, color=INK)
axB.text(58, 11, "1.41", ha="left", va="center", fontsize=10.5,
         fontweight="bold", color=INK)
axB.text(97, 18, "the principal reported\neffect is the excess,\nnot the raw difference",
         ha="right", va="center", fontsize=8, style="italic", color="#5a5a5a")
axB.text(1, -4, "Calculations use unrounded values; the components shown here are rounded.",
         ha="left", va="center", fontsize=8, color=GREY)

fig.savefig("Figure_design.png", bbox_inches="tight", facecolor="white")
fig.savefig("Figure_design.pdf", bbox_inches="tight", facecolor="white")
print("written; check 0.1045 - 0.0824 =", round(0.1045 - 0.0824, 4),
      " z =", round(0.0221 / 0.0156, 2))
