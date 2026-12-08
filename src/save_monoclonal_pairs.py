"""Generate T2b_mixedness_sensitivity.csv — the one table the manuscript uses
that was never saved.

Table 2, Figure 1 and the genome-wide paragraph all report pair counts and
minimum distances under the Fws > 0.95 monoclonal restriction. Only the
all-sample equivalent (T21_pairs_unfiltered.csv) is on disk. This script
recomputes the monoclonal version and writes it in the same schema.

Run it in the session where the genome-wide distance matrix exists. It will
look for what it needs, say what it found, and verify its own output against
the thirteen values already in the manuscript before writing anything.

    exec(open('save_monoclonal_pairs.py').read())

If auto-detection picks the wrong objects, set them by hand first:
    DIST = <square distance matrix>
    POPS = <population label per sample>
    FWS  = <Fws per sample>
    exec(open('save_monoclonal_pairs.py').read())
"""
import os
import itertools
from math import comb

import numpy as np
import pandas as pd

OUTDIR = globals().get("OUTDIR", "/content/drive/MyDrive/pf8_project/")
THRESH = 0.95

# ---------------------------------------------------------------- discovery
g = globals()


def _np(x):
    return np.asarray(x.values if hasattr(x, "values") else x)


DIST = g.get("DIST")
POPS = g.get("POPS")
FWS = g.get("FWS")

if DIST is None:
    cands = []
    for n, v in list(g.items()):
        try:
            a = _np(v)
        except Exception:
            continue
        if (getattr(a, "ndim", 0) == 2 and a.shape[0] == a.shape[1]
                and a.shape[0] > 500 and a.dtype.kind == "f"):
            cands.append((n, a.shape[0]))
    print("square float matrices found:", cands)
    if len(cands) == 1:
        DIST = _np(g[cands[0][0]])
        print("  using", cands[0][0])
    elif cands:
        print("  ambiguous — set DIST = <name> and rerun")

if DIST is None:
    raise SystemExit(
        "No distance matrix in memory. Run the notebook that builds the "
        "genome-wide distance matrix first, then rerun this script.")

N = DIST.shape[0]
print(f"distance matrix: {N} x {N}")

for name, target in (("POPS", "population labels"), ("FWS", "Fws values")):
    if g.get(name) is not None:
        continue
    hits = []
    for n, v in list(g.items()):
        try:
            a = _np(v)
        except Exception:
            continue
        if getattr(a, "ndim", 0) != 1 or a.shape[0] != N:
            continue
        isstr = a.dtype.kind in "OUS"
        isnum = a.dtype.kind == "f" and np.nanmin(a) >= 0 and np.nanmax(a) <= 1
        if (name == "POPS" and isstr) or (name == "FWS" and isnum):
            hits.append(n)
    print(f"candidates for {target} (length {N}):", hits)
    if len(hits) == 1:
        if name == "POPS":
            POPS = _np(g[hits[0]])
        else:
            FWS = _np(g[hits[0]])
        print("  using", hits[0])

if POPS is None or FWS is None:
    raise SystemExit(
        "Could not identify population labels and/or Fws. Set POPS and FWS "
        "explicitly and rerun.")

POPS = np.asarray(POPS)
FWS = np.asarray(FWS, dtype=float)
mono = FWS > THRESH
print(f"\nmonoclonal samples (Fws > {THRESH}): {mono.sum()} of {N}")
print(pd.Series(POPS[mono]).value_counts().to_string())

# ------------------------------------------------------------- computation
order = list(pd.unique(POPS))
rows = []
for a, b in itertools.combinations_with_replacement(order, 2):
    ia = np.where(mono & (POPS == a))[0]
    ib = np.where(mono & (POPS == b))[0]
    if len(ia) == 0 or len(ib) == 0:
        continue
    if a == b:
        if len(ia) < 2:
            continue
        iu, ju = np.triu_indices(len(ia), k=1)
        d = DIST[np.ix_(ia, ia)][iu, ju]
    else:
        d = DIST[np.ix_(ia, ib)].ravel()
    rows.append({
        "pop_a": a, "pop_b": b, "n_pairs": int(d.size),
        "n_exact_zero": int((d == 0).sum()),
        "mean": float(d.mean()), "min": float(d.min()),
        "n_eq_0": int((d == 0).sum()),
        "n_lt_1e-06": int((d < 1e-6).sum()),
        "n_lt_0.0001": int((d < 1e-4).sum()),
        "n_lt_0.0003": int((d < 3e-4).sum()),
        "n_lt_0.001": int((d < 1e-3).sum()),
        "n_lt_0.01": int((d < 1e-2).sum()),
    })
out = pd.DataFrame(rows)

# ----------------------------------------------------- self-verification
EXPECT = {
    ("IN:Tripura", "Bangladesh"): (31140, 0), ("IN:West Bengal", "Bangladesh"): (46710, 0),
    ("IN:Odisha", "Bangladesh"): (44980, 0), ("Bangladesh", "Myanmar"): (787150, 0),
    ("Myanmar", "Thailand"): (683410, 18), ("Thailand", "Cambodia"): (1047645, 4254),
    ("IN:Odisha", "IN:Odisha"): (1326, 1), ("IN:West Bengal", "IN:West Bengal"): (1431, 15),
    ("IN:Tripura", "IN:Tripura"): (630, 3), ("Bangladesh", "Bangladesh"): (373680, 371),
    ("Myanmar", "Myanmar"): (413595, 8313), ("Thailand", "Thailand"): (281625, 1089),
    ("Cambodia", "Cambodia"): (972315, 45552),
}
print("\nverification against the values already in the manuscript")
print(f"{'comparison':34s} {'pairs':>9s} {'near':>7s}   status")
ok = True
for (a, b), (ep, ec) in EXPECT.items():
    m = out[((out.pop_a == a) & (out.pop_b == b)) |
            ((out.pop_a == b) & (out.pop_b == a))]
    if m.empty:
        print(f"{a+' x '+b:34s} {'-':>9s} {'-':>7s}   NOT PRODUCED")
        ok = False
        continue
    r = m.iloc[0]
    gp, gc = int(r["n_pairs"]), int(r["n_lt_0.0003"])
    good = (gp == ep) and (gc == ec)
    ok &= good
    note = "match" if good else f"MISMATCH expected {ep}/{ec}"
    print(f"{a+' x '+b:34s} {gp:9d} {gc:7d}   {note}")

print("\nall thirteen reproduce:", ok)
if not ok:
    print("NOT WRITING the table. Investigate the mismatch before saving —\n"
          "a disagreement here means the manuscript and this run disagree.")
else:
    os.makedirs(OUTDIR, exist_ok=True)
    p = os.path.join(OUTDIR, "T2b_mixedness_sensitivity.csv")
    out.to_csv(p, index=False)
    print("wrote", p, out.shape)
