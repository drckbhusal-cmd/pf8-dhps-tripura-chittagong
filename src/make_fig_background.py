#!/usr/bin/env python3
"""Figure 3: genomic-background comparison.

Standardised carrier-conditioned association (z) in 11 rule-defined control
windows against the dhps target window, under four analysis specifications.

Values are read from T51_control_distribution_10k.csv (10,000 permutations,
seed 20261214). Nothing is hardcoded. z is rounded to four decimals before
plotting, which is how the published figure was drawn.

Usage:
    python make_fig_background.py --root /path/to/results/tables --out /path/to/figs
    ROOT = '...'; OUT = '...'; exec(open('make_fig_background.py').read())
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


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

SRC = os.path.join(ROOT, "T51_control_distribution_10k.csv")
t51 = pd.read_csv(SRC)
print(f"read {SRC}  ({t51.shape[0]}x{t51.shape[1]})")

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

SPEC = [("GEAA\nJaccard",      "GEAA",  "Jac-5308"),
        ("GEAA\nconcordance",  "GEAA",  "Conc"),
        ("AGEAA\nJaccard",     "AGEAA", "Jac-5308"),
        ("AGEAA\nconcordance", "AGEAA", "Conc")]

Z = {}
for _lab, _carr, _meas in SPEC:
    _s = t51[(t51.carriers == _carr) & (t51.measure == _meas)].set_index("window")
    _missing = [w for w in CONTROLS + ["dhps"] if w not in _s.index]
    assert not _missing, f"{_carr}/{_meas}: missing windows {_missing}"
    Z[_lab] = {"controls": [round(float(_s.loc[w, "z"]), 4) for w in CONTROLS],
               "dhps": round(float(_s.loc["dhps", "z"]), 4)}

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
fig.savefig(os.path.join(OUT, "Figure_background.png"), bbox_inches="tight", facecolor="white")
# PDF output omits CreationDate, so re-rendering gives byte-identical files;
# with the timestamp in place every run differs in that field alone.
fig.savefig(os.path.join(OUT, "Figure_background.pdf"), bbox_inches="tight",
            facecolor="white", metadata={"CreationDate": None})
print("written")

for lab in labels:
    cz = np.asarray(Z[lab]["controls"])
    d = Z[lab]["dhps"]
    rank = 1 + int((cz > d).sum())
    print(f"{lab.replace(chr(10),' '):22s} dhps {d:6.2f}  controls "
          f"{cz.min():6.2f} to {cz.max():5.2f}  mean {cz.mean():6.2f} "
          f"sd {cz.std(ddof=1):5.2f}  rank {rank}/12")
