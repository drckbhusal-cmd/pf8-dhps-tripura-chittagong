"""Study-design schematic.

Panel a gives the comparison structure; panel b gives the statistic, laid out
so that the excess over the permutation null is visibly distinct from the raw
identity difference.

All values are the reported ones: observed carrier contrast 0.1249, observed
non-carrier contrast -0.0283, null mean 0.0563, null SD 0.0156, excess 0.0685,
z 4.4.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

BLUE, ORANGE, GREY = "#0072B2", "#D55E00", "#555555"
INK, FAINT = "#222222", "#8A8A8A"

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "text.color": INK})

fig = plt.figure(figsize=(7.4, 6.4))
ax_a = fig.add_axes([0.02, 0.53, 0.96, 0.44])
ax_b = fig.add_axes([0.02, 0.04, 0.96, 0.34])
for ax in (ax_a, ax_b):
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")


def box(ax, x, y, w, h, title, lines):
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.02",
        linewidth=1.4, edgecolor=GREY, facecolor="white", zorder=2))
    ax.text(x + w / 2, y + h - 0.075, title, ha="center", va="top",
            fontsize=10, fontweight="bold", color=INK, zorder=3)
    for i, (txt, col) in enumerate(lines):
        ax.text(x + w / 2, y + h - 0.195 - i * 0.115, txt, ha="center",
                va="top", fontsize=8.5, color=col, zorder=3)


# ------------------------------------------------------------------ panel a
box(ax_a, 0.015, 0.30, 0.28, 0.38, "Tripura  (n = 30)",
    [("15 GEAA carriers", BLUE), ("15 non-carriers", ORANGE)])
box(ax_a, 0.60, 0.56, 0.30, 0.38, "Chittagong  (n = 859)",
    [("514 carriers", BLUE), ("345 non-carriers", ORANGE)])
box(ax_a, 0.60, 0.04, 0.30, 0.38, "Myanmar  (n = 843)",
    [("330 carriers", BLUE), ("513 non-carriers", ORANGE)])

ax_a.add_patch(FancyArrowPatch((0.30, 0.56), (0.585, 0.72),
                               arrowstyle="-|>", mutation_scale=13,
                               linewidth=1.3, color=GREY, zorder=1))
ax_a.text(0.44, 0.70, "identity to Chittagong", ha="center", va="bottom",
          fontsize=8.5, color=GREY, style="italic")

ax_a.add_patch(FancyArrowPatch((0.30, 0.42), (0.585, 0.26),
                               arrowstyle="-|>", mutation_scale=13,
                               linewidth=1.3, color=GREY, zorder=1))
ax_a.text(0.44, 0.26, "identity to Myanmar", ha="center", va="top",
          fontsize=8.5, color=GREY, style="italic")

ax_a.text(0.445, 0.49, "computed separately\nfor carriers and non-carriers",
          ha="center", va="center", fontsize=8, color=GREY, linespacing=1.4)
ax_a.text(-0.012, 1.04, "a", fontsize=13, fontweight="bold", va="top")

fig.text(0.5, 0.468,
         "Pairs are matched on carrier status. Identity is computed over "
         "pair-informative SNPs in a\n100 kb window at $dhps$ and, "
         "separately, in three control windows.",
         ha="center", va="top", fontsize=8, color=GREY, linespacing=1.6)

# ------------------------------------------------------------------ panel b
R = 0.55
rows = [
    (0.88, "Observed contrast, GEAA carriers", "+0.1249", BLUE, False),
    (0.72, "Observed contrast, non-carriers", "−0.0283", ORANGE, False),
    (0.52, "Permutation null, carrier labels shuffled\n"
           "within population × year (2,000 draws)",
           "mean +0.0563,  SD 0.0156", GREY, False),
    (0.25, "Excess over the null  =  0.1249 − 0.0563", "+0.0685", INK, True),
    (0.10, "z  =  0.0685 / 0.0156", "4.4", INK, True),
]

ax_b.add_patch(FancyBboxPatch(
    (0.005, 0.015), 0.99, 0.325,
    boxstyle="round,pad=0.004,rounding_size=0.015",
    linewidth=0, facecolor="#F2F2EF", zorder=0))
ax_b.plot([0.005, 0.995], [0.40, 0.40], color=FAINT, linewidth=0.9)

for y, lab, val, col, strong in rows:
    ax_b.text(0.02, y, lab, ha="left", va="center",
              fontsize=8.5 if "\n" in lab else 9.2,
              color=col, linespacing=1.5, zorder=3)
    ax_b.text(R, y, val, ha="left", va="center",
              fontsize=10.5 if strong else 9.2,
              fontweight="bold" if strong else "normal", color=col, zorder=3)

ax_b.text(0.975, 0.21, "the principal reported\neffect is the excess,\n"
                       "not the raw difference",
          ha="right", va="center", fontsize=7.8, color=GREY, style="italic",
          linespacing=1.5, zorder=3)
ax_b.text(0.02, -0.07, "Calculations use unrounded values; the components "
                       "shown here are rounded.",
          ha="left", va="top", fontsize=7.2, color=FAINT, zorder=3)
ax_b.text(-0.012, 1.00, "b", fontsize=13, fontweight="bold", va="top")

fig.savefig("fig_design.png", dpi=300, bbox_inches="tight", pad_inches=0.14)
print("wrote fig_design.png")
