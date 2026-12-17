"""Build the manuscript figures that are derived from saved result tables.

No analysis value is hardcoded in this file. Each figure names the CSV it
reads, and the script prints that provenance as it runs, so a figure can
always be traced back to the table it came from.

  Supplementary Fig. S1   T1_resistance_by_population.csv
  Figure 2                T2b_mixedness_sensitivity.csv  (falls back to
                          T21_pairs_unfiltered.csv with a warning)

Figures 1, 3 and 4 and Supplementary Fig. S2 are built by make_fig1.py,
make_fig_background.py, make_fig_ring.py and make_fig_loo.py respectively.

Earlier revisions of this script also built a four-window forest plot and an
exclusion-ring profile, numbered Figure 2 and Figure 3 at the time. Both were
superseded during revision: the forest plot by Figure 3 (control-window
background) and the profile by Figure 4 (exclusion ring), which are computed
at 10,000 permutations under the allele orientation described in the Methods.
Those sections have been removed rather than renumbered, because the tables
they read (T34, T36, T37, T37b) predate the orientation correction.

Usage:
    python make_figures.py --root /path/to/results/tables --out /path/to/figs
    ROOT = '...'; OUT = '...'; exec(open('make_figures.py').read())
"""
import os
import sys
import glob

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BLUE, ORANGE, GREEN, GREY = "#0072B2", "#D55E00", "#009E73", "#555555"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.edgecolor": "#999999", "axes.linewidth": 0.8,
    "xtick.color": GREY, "ytick.color": GREY,
    "axes.labelcolor": "#222222", "text.color": "#222222",
    "axes.spines.top": False, "axes.spines.right": False,
})


def _arg(flag, default=None):
    for a in sys.argv[1:]:
        if a.startswith(flag + "="):
            return a.split("=", 1)[1]
    if flag in sys.argv:
        i = sys.argv.index(flag)
        if i + 1 < len(sys.argv):
            return sys.argv[i + 1]
    return default


ROOT = globals().get("ROOT") or _arg("--root")
if ROOT is None:
    best = None
    for s in ("/content/drive/MyDrive", "/content", ".", ".."):
        if not os.path.isdir(s):
            continue
        for d in glob.glob(os.path.join(s, "**", ""), recursive=True):
            n = len(glob.glob(os.path.join(d, "T*.csv")))
            if n and (best is None or n > best[1]):
                best = (d, n)
    ROOT = best[0] if best else None
if ROOT is None:
    raise SystemExit("No directory containing T*.csv found. Pass --root.")
ROOT = os.path.join(ROOT, "")

OUT = globals().get("OUT") or _arg("--out") or "."
os.makedirs(OUT, exist_ok=True)
print("reading tables from:", ROOT)
print("writing figures to :", OUT)


def load(name, required=True):
    p = ROOT + name
    if not os.path.exists(p):
        if required:
            raise SystemExit(f"missing required table: {p}")
        return None
    d = pd.read_csv(p)
    print(f"  read {name}  ({d.shape[0]}x{d.shape[1]})")
    return d


# ===================================================== Supplementary Fig. S1
print("\nSupplementary Fig. S1")
t1 = load("T1_resistance_by_population.csv")
SRC = [("Odisha", "Odisha"), ("West Bengal", "West Bengal"),
       ("Tripura", "Tripura"), ("Bangladesh", "Chittagong")]
DRUGS = [("Chloroquine", BLUE), ("Pyrimethamine", ORANGE),
         ("Sulfadoxine", GREEN)]

t1i = t1.set_index("population")
labels = [f"{disp}\n(n={int(t1i.loc[key, 'n']):,})" for key, disp in SRC]

fig, ax = plt.subplots(figsize=(7.0, 3.4))
x = np.arange(len(SRC))
w = 0.26
for k, (drug, col) in enumerate(DRUGS):
    vals = [float(t1i.loc[key, f"{drug}_pct"]) for key, _ in SRC]
    off = (k - 1) * w
    ax.bar(x + off, vals, w * 0.92, label=drug, color=col,
           edgecolor="white", linewidth=0.8)
    for xi, v in zip(x + off, vals):
        ax.text(xi, v + 1.8, f"{v:.1f}", ha="center", va="bottom",
                fontsize=7, color=GREY)
ax.set_xticks(x)
ax.set_xticklabels(labels)
ax.set_ylabel("Samples with inferred resistance (%)")
ax.set_ylim(0, 112)
ax.set_yticks([0, 25, 50, 75, 100])
ax.grid(axis="y", color="#E6E6E6", linewidth=0.7)
ax.set_axisbelow(True)
ax.legend(frameon=False, ncol=3, loc="upper left", bbox_to_anchor=(0, 1.16))
fig.tight_layout()
fig.savefig(os.path.join(OUT, "figS1.png"), dpi=300)
# PDF output omits CreationDate, so re-rendering gives byte-identical files;
# with the timestamp in place every run differs in that field alone.
fig.savefig(os.path.join(OUT, "figS1.pdf"), metadata={"CreationDate": None})
plt.close(fig)


# ===================================================================== Fig. 2
print("\nFigure 2")
pairs = load("T2b_mixedness_sensitivity.csv", required=False)
RESTRICTION = "monoclonal samples (Fws > 0.95)"
if pairs is None:
    pairs = load("T21_pairs_unfiltered.csv")
    RESTRICTION = "ALL quality-passing samples"
    print("  WARNING: T2b_mixedness_sensitivity.csv not found.")
    print("  Figure 2 will be built from ALL samples, which is NOT the")
    print("  version described in the manuscript. Run")
    print("  save_monoclonal_pairs.py first to generate T2b.")

KEY = {"IN:Odisha": "Odisha", "IN:West Bengal": "West Bengal",
       "IN:Tripura": "Tripura", "Bangladesh": "Chittagong",
       "Myanmar": "Myanmar", "Thailand": "Thailand", "Cambodia": "Cambodia"}
pairs = pairs.copy()
pairs["a"] = pairs["pop_a"].map(KEY)
pairs["b"] = pairs["pop_b"].map(KEY)

NEAR = "n_lt_0.0003"


def row(a, b):
    m = pairs[((pairs.a == a) & (pairs.b == b)) |
              ((pairs.a == b) & (pairs.b == a))]
    if m.empty:
        raise SystemExit(f"no row for {a} x {b} in the pair table")
    r = m.iloc[0]
    return int(r["n_pairs"]), int(r[NEAR]), float(r["min"])


WITHIN = ["Odisha", "West Bengal", "Tripura", "Chittagong",
          "Myanmar", "Thailand", "Cambodia"]
BETWEEN = [("Tripura", "Chittagong"), ("West Bengal", "Chittagong"),
           ("Odisha", "Chittagong"), ("Chittagong", "Myanmar"),
           ("Myanmar", "Thailand"), ("Thailand", "Cambodia")]

labels, rate, near, cols = [], [], [], []
for p in WITHIN:
    n, c, mn = row(p, p)
    labels.append(p); rate.append(c / n * 1000); near.append(mn)
    cols.append(BLUE)
for a, b in BETWEEN:
    n, c, mn = row(a, b)
    labels.append(f"{a} – {b}"); rate.append(c / n * 1000); near.append(mn)
    cols.append(ORANGE)

x = np.arange(len(labels))
SPLIT = len(WITHIN) - 0.5
FLOOR = 3e-3

fig, (a1, a2) = plt.subplots(2, 1, figsize=(8.2, 6.6), sharex=True,
                             gridspec_kw={"hspace": 0.10})
for xi, v, col in zip(x, rate, cols):
    if v == 0:
        a1.bar(xi, FLOOR, 0.66, color="white", edgecolor=col,
               linewidth=1.0, linestyle=":")
    else:
        a1.bar(xi, v, 0.66, color=col, edgecolor="white", linewidth=0.8)
a1.set_yscale("log")
a1.set_ylim(FLOOR * 0.55, 400)
a1.set_ylabel("Near-identical pairs\nper 1,000 comparisons")
for xi, v in zip(x, rate):
    if v == 0:
        a1.text(xi, FLOOR * 1.25, "0", ha="center", va="bottom",
                fontsize=8.5, color=ORANGE, fontweight="bold")
    else:
        a1.text(xi, v * 1.3, f"{v:.3g}", ha="center", va="bottom",
                fontsize=7, color=GREY)
a1.grid(axis="y", color="#E6E6E6", linewidth=0.7)
a1.set_axisbelow(True)
a1.axvline(SPLIT, color="#CCCCCC", linewidth=1.0, zorder=1)
a1.bar(0, 0, color=BLUE, label="Within population")
a1.bar(0, 0, color=ORANGE, label="Between populations")
a1.legend(frameon=False, ncol=2, loc="upper left", bbox_to_anchor=(0, 1.17))

a2.scatter(x, near, s=50, color=cols, zorder=3, edgecolor="white",
           linewidth=0.8)
a2.axhline(3e-4, color=GREY, linestyle="--", linewidth=1.0, zorder=2)
a2.text(len(labels) - 0.45, 3.4e-4, "near-identical threshold, 3 × 10⁻⁴",
        ha="right", va="bottom", fontsize=7.5, color=GREY)
a2.axvline(SPLIT, color="#CCCCCC", linewidth=1.0, zorder=1)
a2.set_yscale("log")
a2.set_ylabel("Distance of closest pair")
a2.grid(axis="y", color="#E6E6E6", linewidth=0.7)
a2.set_axisbelow(True)
a2.set_xticks(x)
a2.set_xticklabels(labels, fontsize=8, rotation=40, ha="right",
                   rotation_mode="anchor")
a2.set_ylim(5e-7, 3e-3)
a2.set_xlim(-0.8, len(labels) - 0.2)
for ax, tag in ((a1, "a"), (a2, "b")):
    ax.text(-0.085, 1.03, tag, transform=ax.transAxes,
            fontsize=12, fontweight="bold", va="bottom")
fig.subplots_adjust(left=0.13, right=0.98, top=0.89, bottom=0.26)
fig.savefig(os.path.join(OUT, "fig2.png"), dpi=300,
            bbox_inches="tight", pad_inches=0.12)
fig.savefig(os.path.join(OUT, "fig2.pdf"), bbox_inches="tight",
            pad_inches=0.12, metadata={"CreationDate": None})
plt.close(fig)
print("  restriction used:", RESTRICTION)

print("\ndone: figS1.png/.pdf, fig2.png/.pdf")
if RESTRICTION != "monoclonal samples (Fws > 0.95)":
    print("NOTE: Figure 2 does not match the manuscript - see warning above.")
