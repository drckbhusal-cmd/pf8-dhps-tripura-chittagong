# Localized sharing of *dhps* resistance-associated genetic backgrounds in *Plasmodium falciparum* from Tripura and Chittagong

Analysis of MalariaGEN Pf8 (2025 release) testing whether parasites carrying the
same *dhps* sulfadoxine-resistance haplotype on either side of the
India–Bangladesh border share more of the genome immediately around *dhps* than
non-carriers from the same populations do, and whether any such excess is
specific to *dhps* rather than a property of the populations.

The statistic is **identity by state, not identity by descent**. No claim of
common descent, parasite movement or cross-border transmission is made or
supported by this analysis.

## Data

MalariaGEN Pf8, open access, no application required.
Source: <https://pf8-release.cog.sanger.ac.uk/>

Raw data files are **not** committed. Run `python src/download_pf8.py` to fetch
the four metadata files; they are public and need no credentials.

The `malariagen_data` package is deliberately not used. It reads from a Google
Cloud bucket that returns `403 Forbidden` for ordinary Google accounts. The same
files are published on Sanger's HTTPS mirror, which is what the download script
uses.

Cohort: **7,031** QC-pass genomes from India (250), Bangladesh (1,315),
Myanmar (1,001), Thailand (994), Cambodia (1,748) and Laos (1,723). The
locus-focused analyses use the five-country subset of **5,308** samples.

## Reproducing

```
pip install -r requirements.txt
python src/download_pf8.py
```

Then run the notebooks in `notebooks/` in numerical order.

### Read this before you run anything

The notebooks were written for Google Colab and **cache their expensive
intermediates to Google Drive**, at the path hardcoded as

```python
DRIVE = "/content/drive/MyDrive/pf8_project"
```

On startup each notebook copies whatever it finds there into the working
directory. Create that folder, or repoint the variable, before running.

Any runtime stated inside a notebook — "about 10 minutes", "no downloads" —
**assumes a warm cache**. On a cold run the notebooks must instead:

- extract five 100 kb windows (`dhps`, `crt`, `dhfr`, chr2, chr11) from the
  remote per-chromosome VCFs, which total about 152 GB, using `bcftools` over
  HTTPS; and
- rebuild `D_submatrix.npy` with 5,308 HTTP byte-range reads of the 33,325 ×
  33,325 Pf8 mean-genotype-distance matrix.

That is several hours, not minutes, and a Colab session will probably disconnect
partway. Run it in stages and let each notebook write its cache to Drive as it
goes. The four metadata files are small and are always downloaded.

Outputs are written to `results/tables/`. Every number in the manuscript traces
to a file there.

## What each notebook produces

| Notebook | Writes | Status |
| --- | --- | --- |
| `01_cohort_and_markers` | T1, T2_fisher_dhps_AKAA, S_* tables | Current |
| `02_relatedness_and_haplotypes` | T2_near_identical_pairs, T3, T4, T5, S_dhps_backgrounds, D_samples | Current for the genome-wide result; T5 superseded by T34 |
| `03_hmmibd` | T8, T9 | **Failed method application** — see Known defects |
| `04_control_windows` | T13, T14 | Superseded by 09 and 11 |
| `05_figures` | Figures | Current |
| `06_masking_test` | T16, T17 | **Superseded; prints a wrong verdict** — see Known defects |
| `07_locate_dhps_and_remask` | T18, T19, T20 | Superseded by 09 |
| `08_zero_distance_fix` | T21, T22 | Current for the zero-distance filter |
| `09_definitive_rerun` | T23–T28 | Superseded by 11 for headline values |
| `10_influence_and_calibration` | T29–T33 | Current for the four-codon definition; *crt* section defective |
| `11_final_both_definitions` | T34–T40 | **Current — the manuscript values** |

Two further tables were produced during the November 2026 reproduction run and
are recorded in `runs/`:

| Table | What it is |
| --- | --- |
| `T2b_mixedness_sensitivity.csv` | Near-identical pair counts recomputed on monoclonal samples only (Fws > 0.95), after the populations were found to differ in mixedness |
| `T8b_hmmibd_frequency_filtered.csv` | hmmIBD rerun with the frequency filter used elsewhere in the project, leaving 25 common variants at *dhps* |

Table numbers are not contiguous. Some were retired during the analysis and the
numbering was not compacted, so that references in the analysis log and the
appraisal dossier continue to resolve.

**Name collision.** There are two files called `T2`. `T2_fisher_dhps_AKAA.csv`
comes from notebook 01; `T2_near_identical_pairs.csv` comes from notebook 02.
They are unrelated. The names are kept because the dossier and the log cite them.

## Known defects, preserved

These are left in place rather than corrected, because the record of the error
is part of the evidence. All are documented in the analysis log.

**`03_hmmibd` filters sites on a count, not a frequency.** The condition
`np.minimum((g == 1).sum(), (g == 0).sum()) >= 1` admits a site at which a single
sample of 2,378 carries the alternate allele. The 329 sites it retained at *dhps*
are therefore mostly near-monomorphic and carry no information about relatedness.
This, and not any property of the parasites, is why hmmIBD found about a dozen
informative sites per pair and discarded 69% of pairs. With the correct frequency
filter the window holds 25 common variants — too few for an HMM to segment into
IBD tracts. hmmIBD's own `discordance` field is computed over its own
informative-marker subset and is not comparable to raw pairwise discordance,
which is 0.021 over co-called sites. **The z = 1.67 in T8 must not be reported as
a weak negative finding**, because hmmIBD's pair filtering is not random with
respect to call rate or population.

**`06_masking_test` anchors on the wrong position.** It uses 562548, about 12 kb
from *dhps*, and prints a confident verdict that is wrong. Corrected in
`07_locate_dhps_and_remask`, which adds a cross-check that raises if the anchor
drifts more than 10 kb from the stated coordinates.

**`10_influence_and_calibration` has a broken *crt* section.** It references
columns that do not exist in Pf8 (`crt_72[C]`, `crt_73[V]`, …; the real field is
`crt_72-76[CVMNK]`) and tests *crt* carriers against the *dhps* markers rather
than the chromosome 7 window. It does not crash — the missing columns resolve to
"missing", so T32 records *crt* as not testable. The *crt* result used in the
manuscript is T36, from notebook 11.

**`02_relatedness_and_haplotypes` contained a guard that was wrong.** It asserted
that the diagonal of the distance submatrix was below 1e-4. Pf8's mean genotype
distance uses within-sample allele frequencies, so self-distance is zero only for
monoclonal samples; the observed maximum is 7.8e-4. The guard now tests row
alignment instead. This is the only defect that has been corrected in place.

## Reproduction

All analyses were re-executed from these notebooks on 18–19 November 2026 against
the same Pf8 release. All eighteen result tables from notebooks 09, 10 and 11
reproduced **byte-for-byte**, including the seeded permutation null
distributions. Execution records with outputs are in `runs/`.

## Repository layout

```
src/                 download script
notebooks/           one notebook per analysis phase
runs/                dated execution records, with outputs
results/tables/      CSV output, committed
```

## Status

The analysis is complete and verified; no further computation is planned.
Thirteen phases are recorded in the analysis log, including the phases that were
withdrawn or corrected.

## Citation

This analysis uses the MalariaGEN Pf8 data resource and its contributing partner
studies, which should be cited in any publication arising from it.

Abdel Hamid MM, Abdelraheem MH, Acheampong DO, Adam I, Aide P, Ajibaye O, et al.
Pf8: an open dataset of *Plasmodium falciparum* genome variation in 33,325
worldwide samples. *Wellcome Open Res*. 2025;10:325.

## Contact

Dr C. K. Bhusal, All India Institute of Medical Sciences, Gorakhpur

## Licence

MIT
