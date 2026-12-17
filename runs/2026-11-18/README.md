# Snapshot, 18 November 2026

Tables T16–T40 exactly as written by the notebooks on 18 November 2026, before the
re-execution of 19 November. They were held at `pf8_cached_2026-11-18` and deposited
here on 17 December 2026.

## What this is for

`12_verification_rerun.ipynb` re-executed the analyses on 19 November against the same
Pf8 release and compared the output against this snapshot with `filecmp.cmp(...,
shallow=False)`. Cell 26 of that notebook reports `identical 18, different 0` for the
eighteen tables from notebooks 09, 10 and 11 (T23–T40).

The point of depositing the snapshot is that you need not take that on trust.

## Check it yourself

```
python3 - <<'PY'
import filecmp, glob, os
same = diff = 0
for p in sorted(glob.glob("runs/2026-11-18/*.csv")):
    q = os.path.join("results/tables", os.path.basename(p))
    if filecmp.cmp(p, q, shallow=False): same += 1
    else: diff += 1; print("DIFFERS", os.path.basename(p))
print(f"identical {same}, different {diff}")
PY
```

or simply `diff -r runs/2026-11-18 results/tables` and ignore the files only in the latter.

## Result as of 17 December 2026

All **25** tables are byte-identical to their counterparts in `results/tables/`. That
covers the eighteen the original claim was made for (T23–T40) and the seven it was not
(T16–T22), which are also unchanged.

`T37b`, `T41`, `T41b`, `T42` and `T43` postdate this snapshot and are not part of it.
Neither are `T44`–`T60` or `T2b`, which come from the December reanalysis.
