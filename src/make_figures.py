"""Build every manuscript figure from the saved result tables.

No analysis value is hardcoded in this file. Each figure names the CSV it
reads, and the script prints that provenance as it runs, so a figure can
always be traced back to the table it came from.

  Supplementary Fig. S1   T1_resistance_by_population.csv
  Figure 1                T2b_mixedness_sensitivity.csv  (falls back to
                          T21_pairs_unfiltered.csv with a warning)
  Figure 2                T34_final_all_windows.csv + T36_crt_final.csv
  Figure 3                T37_profile_AGEAA.csv + T37b_profile_GEAA.csv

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
plt.close(fig)


# ===================================================================== Fig. 1
print("\nFigure 1")
pairs = load("T2b_mixedness_sensitivity.csv", required=False)
RESTRICTION = "monoclonal samples (Fws > 0.95)"
if pairs is None:
    pairs = load("T21_pairs_unfiltered.csv")
    RESTRICTION = "ALL quality-passing samples"
    print("  WARNING: T2b_mixedness_sensitivity.csv not found.")
    print("  Figure 1 will be built from ALL samples, which is NOT the")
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
fig.savefig(os.path.join(OUT, "fig1.png"), dpi=300,
            bbox_inches="tight", pad_inches=0.12)
plt.close(fig)
print("  restriction used:", RESTRICTION)


# ===================================================================== Fig. 2
print("\nFigure 2")
t34 = load("T34_final_all_windows.csv")
t36 = load("T36_crt_final.csv")

GEAA_K = [d for d in t34.definition.unique() if d.startswith("GEAA")][0]
AGEAA_K = [d for d in t34.definition.unique() if d.startswith("AGEAA")][0]
WINLAB = {"dhps": "$dhps$\n(locus)", "chr4": "chr4\n(contains $dhfr$-ts)",
          "chr2": "chr2\n(putative neutral)",
          "chr11": "chr11\n(putative neutral)"}

fig, ax = plt.subplots(figsize=(7.4, 4.4))
yc, y = [], 0.0
for win in ("dhps", "chr4", "chr2", "chr11"):
    nm = None
    for defn, col, mk in ((GEAA_K, BLUE, "o"), (AGEAA_K, ORANGE, "s")):
        r = t34[(t34.definition == defn) & (t34.window == win)].iloc[0]
        nm = int(r["markers"])
        val, sd, z = float(r["excess"]), float(r["null_sd"]), float(r["z"])
        ax.errorbar(val, y, xerr=2 * sd, fmt=mk, color=col, markersize=7,
                    elinewidth=1.6, capsize=3.5, capthick=1.4, zorder=3,
                    markeredgecolor="white", markeredgewidth=0.8)
        lbl = "z ≈ 0" if abs(z) < 0.05 else f"z {z:+.1f}"
        ax.text(val + 2 * sd + 0.006, y, lbl, va="center", ha="left",
                fontsize=8, color=col)
        y -= 1.0
    yc.append((WINLAB[win], nm, y + 1.5))
    y -= 0.8

r = t36.iloc[0]
val, sd, z, nm = (float(r["excess"]), float(r["null_sd"]),
                  float(r["z"]), int(r["markers"]))
ax.errorbar(val, y, xerr=2 * sd, fmt="D", color=GREEN, markersize=6.5,
            elinewidth=1.6, capsize=3.5, capthick=1.4, zorder=3,
            markeredgecolor="white", markeredgewidth=0.8)
ax.text(val + 2 * sd + 0.006, y, f"z {z:+.1f}", va="center", ha="left",
        fontsize=8, color=GREEN)
yc.append(("$crt$\n(CVIET carriers)", nm, y))

ax.axvline(0, color=GREY, linestyle="--", linewidth=1.0, zorder=2)
ax.set_yticks([p for *_, p in yc])
ax.set_yticklabels([l for l, *_ in yc], fontsize=9)
for lab, nm, p in yc:
    ax.text(-0.052, p + (0.55 if lab.startswith("$crt$") else 1.25),
            f"{nm} markers", fontsize=7.5, color=GREY, va="bottom")
ax.set_xlabel("Carrier-specific excess over the permutation null")
ax.set_xlim(-0.055, 0.215)
ax.set_ylim(y - 0.9, 1.0)
ax.grid(axis="x", color="#E6E6E6", linewidth=0.7)
ax.set_axisbelow(True)
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)
h = [plt.Line2D([], [], color=BLUE, marker="o", linestyle="", markersize=7),
     plt.Line2D([], [], color=ORANGE, marker="s", linestyle="", markersize=7),
     plt.Line2D([], [], color=GREEN, marker="D", linestyle="", markersize=6.5)]
ax.legend(h, ["GEAA carriers (4-codon, pre-specified)",
              "AGEAA carriers (5-codon, post hoc)",
              "CVIET carriers (separate definition)"],
          frameon=False, fontsize=8.5, loc="lower right",
          bbox_to_anchor=(1.0, 0.02))
fig.savefig(os.path.join(OUT, "fig2.png"), dpi=300,
            bbox_inches="tight", pad_inches=0.12)
plt.close(fig)


# ===================================================================== Fig. 3
print("\nFigure 3")
ta = load("T37_profile_AGEAA.csv").sort_values("mask_kb")
tg = load("T37b_profile_GEAA.csv").sort_values("mask_kb")
assert list(ta.mask_kb) == list(tg.mask_kb), "profile radii differ"
assert list(ta.markers) == list(tg.markers), "marker counts differ"

xp = np.arange(len(tg))
fig, ax = plt.subplots(figsize=(6.6, 4.2))
for d, col, mk, lab in ((ta, ORANGE, "s", "AGEAA (5-codon, post hoc)"),
                        (tg, BLUE, "o", "GEAA (4-codon, pre-specified)")):
    ax.plot(xp, d.excess.values, color=col, linewidth=2.0, zorder=2, label=lab)
    for xi, v, z in zip(xp, d.excess.values, d.z.values):
        filled = abs(z) >= 3
        ax.plot(xi, v, mk, color=col if filled else "white",
                markeredgecolor=col, markeredgewidth=1.8,
                markersize=8, zorder=3)
ax.axhline(0, color=GREY, linestyle="--", linewidth=1.0, zorder=1)
top = ax.secondary_xaxis("top")
top.set_xticks(xp)
top.set_xticklabels([str(int(m)) for m in tg.markers], fontsize=8)
top.set_xlabel("Markers retained in the window", fontsize=8.5, labelpad=6)
top.tick_params(length=0)
top.spines["top"].set_visible(False)
ax.set_xticks(xp)
ax.set_xticklabels([str(int(k)) for k in tg.mask_kb])
ax.set_xlabel("Markers within ± kb of $dhps$ excluded")
ax.set_ylabel("Carrier-specific excess over the null")
ax.set_xlim(-0.35, len(xp) - 0.5)
ax.set_ylim(-0.05, 0.158)
ax.set_yticks([-0.05, -0.025, 0, 0.025, 0.05, 0.075, 0.1, 0.125, 0.15])
ax.grid(axis="y", color="#E6E6E6", linewidth=0.7)
ax.set_axisbelow(True)
ax.text(0.02, 0.03, "filled symbols, z ≥ 3", transform=ax.transAxes,
        fontsize=7.5, color=GREY)
ax.legend(frameon=False, fontsize=8.5, loc="upper right",
          bbox_to_anchor=(1.0, 0.97))
fig.savefig(os.path.join(OUT, "fig3.png"), dpi=300,
            bbox_inches="tight", pad_inches=0.12)
plt.close(fig)

print("\ndone: figS1.png, fig1.png, fig2.png, fig3.png")
if RESTRICTION != "monoclonal samples (Fws > 0.95)":
    print("NOTE: Figure 1 does not match the manuscript — see warning above.")
