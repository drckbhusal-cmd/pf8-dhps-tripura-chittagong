# Assessing *Plasmodium falciparum* *dhps*-flanking similarity across India, Bangladesh and Myanmar: sensitivity to allele coding, haplotype definition and genomic background

Analysis of MalariaGEN Pf8 (2025 release) testing whether parasites carrying the
same *dhps* sulfadoxine-resistance haplotype in Tripura and in Chittagong
Division, Bangladesh are more similar to one another immediately around *dhps*
than they are to parasites from Myanmar, relative to the same contrast among
non-carriers from those populations, and whether any such excess is specific to
*dhps* rather than a property of the populations.

The statistic is **identity by state, not identity by descent**. No claim of
common descent, parasite movement or cross-border transmission is made or
supported by this analysis.

## Headline result

**The prespecified test was inconclusive.** Under the allele orientation specified in
the Methods, the four-codon GEAA Jaccard excess is +0.0221 (*z* = 1.41, *p* = 0.081,
10,000 permutations).

**The association is not exceptional against genomic background.** Computed in eleven
100 kb control windows selected by a rule fixed before those windows were analysed, the
standardised association under genotype concordance ranges from *z* = −5.33 to +5.01
(mean −0.31, SD 3.25) — a spread roughly three times that of the within-window
permutation null, which is standardised to unit variance by construction. The *dhps* window ranks **second of
twelve** under four-codon concordance, behind a neutral window at the midpoint of
chromosome 3, and fourth of twelve under the prespecified Jaccard specification. It
ranks first under both five-codon (AGEAA) specifications, which are post hoc.

**What the data do support** is an association concentrated within about 1 kb of the
coding sequence, carried by two markers, whose apparent strength depends on allele
coding, haplotype definition and the comparison set. Those three dependencies are the
subject of the paper.

## Data

MalariaGEN Pf8, open access, no application required.
Source: <https://pf8-release.cog.sanger.ac.uk/>

Raw data files are **not** committed. Run `python src/download_pf8.py` to fetch
the four tabular metadata files and the genome annotation; they are public and
need no credentials.

The `malariagen_data` package is deliberately not used. It reads from a Google
Cloud bucket that returned `403 Forbidden` for the account available to this
study. The same files are published on Sanger's HTTPS mirror, which is what the
download script uses.

Cohorts are nested:

| Cohort | n | Used for |
| --- | --- | --- |
| Pf8 quality-pass, six countries | 7,031 | sample selection |
| Five-country subset | 5,308 | marker filtering, genome-wide relatedness |
| Confirmed five-codon *dhps* haplotype, 90% window call rate | 1,732 | all locus-level analyses |

The 1,732 are 30 from Tripura, 859 from Chittagong Division and 843 from
Myanmar. Every quality-passing Bangladesh sample carries an `Admin level 1`
value of Chittagong; the metadata give no finer collection-site resolution, so
Chittagong Division is not equated with the Chittagong Hill Tracts.

## Reproducing

```
pip install -r requirements.txt
apt-get install -y bcftools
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

- extract sixteen 100 kb windows — `dhps`, `crt`, `dhfr`, the chr2 and chr11
  comparison windows, and the eleven chromosome-midpoint control windows — from
  the remote per-chromosome VCFs, which total about 152 GB, using `bcftools`
  over HTTPS; and
- rebuild `D_submatrix.npy` with 5,308 HTTP byte-range reads of the 33,325 ×
  33,325 Pf8 mean-genotype-distance matrix.

That is several hours, not minutes, and a Colab session will probably disconnect
partway. Run it in stages and let each notebook write its cache to Drive as it
goes. The five files fetched by `src/download_pf8.py` are small and are always
downloaded.

Outputs are written to `results/tables/`. Every value reported in the manuscript
traces to a file there; `docs/verification.md` maps each one to its table.

## What each notebook produces

| Notebook | Writes | Status |
| --- | --- | --- |
| `01_cohort_and_markers` | T1, T2_fisher_dhps_AKAA, S_* tables | Current |
| `02_relatedness_and_haplotypes` | T3–T5, S_dhps_backgrounds, D_samples | Superseded; genome-wide result superseded by 08 |
| `03_hmmibd` | T8, T9 | **Failed method application** — see Known defects |
| `04_control_windows` | T13, T14 | Superseded by 09 and 11 |
| `05_figures` | Figures; `T15_permutation_nulls.npz` | Superseded by `src/make_figures.py`; its figure values predate the final cohort, threshold and stratification |
| `06_masking_test` | T16, T17 | **Superseded; prints a wrong verdict** — see Known defects |
| `07_locate_dhps_and_remask` | T18, T19, T20 | Superseded by 09 |
| `08_zero_distance_fix` | T21, T22 | Current for the genome-wide pair counts |
| `09_definitive_rerun` | T23–T28 | Current for the cohort and sample-flow counts; headline values superseded by 11 |
| `10_influence_and_calibration` | T29–T33 | Current for the four-codon definition; *crt* section defective |
| `11_final_both_definitions` | T34–T40 | Current for the 2,000-permutation four- and five-codon analyses; headline values superseded by 20–22 |
| `12_verification_rerun` | reproduction check over the notebook 09–11 outputs | Current — the basis of the Reproduction section below |
| `13_geaa_exclusion_profile` | exclusion-ring profile around *dhps* | Current |
| `14_codon_audit_and_stratified` | codon audit and the population-by-year stratified comparisons | Current |
| `15_monoclonal_and_figures` | monoclonal pair table and figure inputs | Current |
| `16_sample_independence` | leave-one-carrier-out and sample-independence checks | Current |
| `17_orientation_and_sensitivity` | T44–T46 | Superseded by 18, which extends it; retained as the record of how the orientation discrepancy was found |
| `18_orientation_audit_and_window_plan` | T44–T49 | Current for the orientation audit, marker summary, Table 2 windows and control-window selection |
| `19_control_window_distribution_2k` | T50 | Superseded by 20 (2,000 permutations) |
| `20_control_window_distribution_10k` | T51–T53 | **Current — the manuscript's control-window and exclusion-ring values** |
| `21_sensitivity_analyses_10k` | T54–T59 | **Current — the manuscript's sensitivity analyses** |
| `22_carrier_noncarrier_10k` | T60 | Current for the carrier/non-carrier comparison |
| `23_t2b_regeneration` | T2b | Current — regenerated 17 December 2026 from the cached submatrix |

Notebooks 12–16 carry the code for T37b, T41, T41b, T42 and T43, which are
reported in the manuscript. They were written as separate Colab sessions during
the final phase and were deposited here after the main sequence.
`docs/verification.md` is authoritative for which table each notebook writes.

Notebooks 17 and 18 contain the December 2026 reanalysis under the corrected allele
orientation. Notebook 18 extends 17; its first 36 code cells are identical to 17's, so 18
is the one to read. The dead ends are left in place: the sequence by which the
orientation discrepancy was found is part of the record. The specification sensitivity
analyses reported in the manuscript were then rerun at 10,000 permutations in notebooks
20–22, which write them to T51–T60 rather than leaving them in the notebook.

Figures are built by five scripts in `src/`: `make_fig1.py` (Figure 1, study design),
`make_figures.py` (Figure 2 and Supplementary Figure S1), `make_fig_background.py`
(Figure 3, genomic background), `make_fig_ring.py` (Figure 4, exclusion ring) and
`make_fig_loo.py` (Supplementary Figure S2, marker and carrier influence). Each reads the
committed CSVs and contains no hardcoded analysis values, so a figure cannot drift from
the table behind it.

Table numbers are not contiguous. Some were retired during the analysis and the
numbering was not compacted, so that references in the notebooks and in
`docs/verification.md` continue to resolve. T7 is the only number between T1 and T60 that was never used: no
notebook writes it and no table of that number exists.

Tables from earlier phases, whose numbering was later reassigned, are kept in
`results/tables/superseded/` rather than deleted. Two files are called `T2`:
`T2_fisher_dhps_AKAA.csv` in `results/tables/`, from notebook 01, and
`T2_near_identical_pairs.csv` in `superseded/`, from notebook 02. They are
unrelated, and the separation is the reason the current directory is
unambiguous.

## Known defects, preserved

Defects in superseded notebooks are left in place rather than corrected, because the
record of the error is part of the evidence. Two defects affected the values reported in
the manuscript and have been corrected: the allele orientation, and the marker
redundancy noted below. For those, both the original and the corrected results are
reported rather than the original being replaced silently. All are documented in this
section and in `docs/verification.md`.

**`03_hmmibd` filters sites on a count, not a frequency.** The condition
`np.minimum((g == 1).sum(), (g == 0).sum()) >= 1` admits a site at which a single
sample of 2,378 carries the alternate allele. The 329 sites it retained at *dhps*
are therefore mostly near-monomorphic and carry no information about relatedness.
This, and not any property of the parasites, is why hmmIBD found about a dozen
informative sites per pair and discarded most of them. Two retention figures were
recorded for this run and are inconsistent: 69% of pairs discarded, from a working note
whose source was not preserved, against 6,903 of 81,530 retained (91.5% discarded) in
earlier manuscript drafts. They
could not be reconciled from the preserved outputs, and neither is reported. With the
correct frequency
filter the window holds 25 common variants. hmmIBD's own `discordance` field is
computed over its own informative-marker subset and is not comparable to raw pairwise
discordance, which is 0.021 over co-called sites. **The z = 1.67 in T8 must not be
reported as a weak negative finding**, because hmmIBD's pair filtering is not random
with respect to call rate or population.

Whichever is correct, that figure belongs to this run and not to the final window:
81,530 is 62 × 1,315, the quality-passing
Tripura and Chittagong counts, whereas the analytical cohort gives 30 × 859 = 25,770
pairs. Across the 25 retained markers, Tripura–Chittagong pairs share a median of 9
informative sites (interquartile range 7 to 10), with 99.7% of carrier pairs sharing at
least five, so pair retention is not the obstacle. (An earlier draft reported 95.5%
here; that figure traces to the pre-cohort exploratory hmmIBD run, is not reproducible
under any pair set, and has been replaced by the recomputed 99.7%.) The defensible statement is that the available
information did not support reliable IBD-tract estimation in this application; 25
markers is not a general lower limit for hmmIBD.

**The implemented allele orientation did not match the Methods.** This is the most
consequential defect found, and unlike the others it affected the values reported in
the manuscript rather than a superseded notebook. The Methods state that the counted
allele was the minor allele "with orientation determined once in this 5,308-sample
marker-filtering cohort and held fixed thereafter". The code instead determined
orientation within the 1,732-sample analytical cohort. Two of the 25 *dhps* markers
differ between the two rules: 524357 (allele frequency 0.5279 in the 5,308 cohort,
0.4371 in the 1,732) and 536891 (0.5212 and 0.3918). Both sit within three percentage
points of 0.5 in the reference cohort, so their minor-allele designation is decided by
a small margin. A third marker, 562548, is at 0.4977 and does not flip but would under
trivial perturbation.

The consequence is large. Under the four-codon GEAA definition the carrier excess is
+0.0680 (z = 4.37) with orientation from the 1,732 cohort and +0.0221 (z = 1.41,
p = 0.081) with orientation from the 5,308 cohort. The five-codon AGEAA definition is
far less affected: +0.1269 (z = 7.58) against +0.0866 (z = 5.12). Genotype concordance,
which counts agreement at both allelic states and is therefore invariant to orientation,
is unaffected by the rule: +0.0392 (z = 4.74) under GEAA and +0.0638 (z = 7.15) under
AGEAA, the same figure under either orientation. These are the published
values, at 10,000 permutations with seed 20261214, from T52_cohort_orientation_10k.csv
and T51_control_distribution_10k.csv. An earlier 2,000-permutation rerun, in cell 41 of
notebook 18, gave 4.47, 1.47, 7.76, 5.27, 4.84 and 7.31 in the same order, agreeing to
within Monte Carlo noise. The separate 2,000-permutation control run deposited as
T50_control_distribution.csv gives 1.45, 4.83, 5.12 and 7.20 for the four 5,308-cohort
specifications; the two 2,000-permutation runs differ only by Monte Carlo noise.

Resolution: the 5,308-sample orientation is adopted as the corrected reference analysis
throughout, because it is what the Methods describe, it is fixed before the analytical
cohort is defined, and it does not need recomputing when the cohort changes for a
sensitivity analysis. The 1,732-sample orientation is reported in full alongside it. The
per-marker audit is in `results/tables/T44_orientation_audit.csv`.

**Two *dhps* markers carry identical genotypes.** 591335 and 591344 are 9 bp apart and
have the same call in all 1,728 samples called at both, with identical missingness and no
discordant call. They are distinct genomic positions but provide no independent
information here, and retaining both doubles the weight given to that allele pattern.
Both are retained in the reference analysis, because removing one after its effect is
known would be an outcome-dependent change to the specification; the 24-marker result is
reported as a sensitivity analysis. The three markers carrying most of the signal, at
563, 823 and 3,952 bp from the coding sequence, are correlated with one another at
r = 0.81 to 0.85. Pairwise correlations are in `results/tables/T45_marker_correlation.csv`.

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
the same Pf8 release, in `12_verification_rerun`. All eighteen result tables from
notebooks 09, 10 and 11 reproduced **byte-for-byte**, including the seeded
permutation null distributions, as reported in cell 26 of `12_verification_rerun`.
The 18 November snapshot is deposited in `runs/2026-11-18/`, so the comparison can
be rerun rather than taken on trust; that folder's README gives the command.
Re-checked on 17 December 2026: all 25 snapshot tables, not only the eighteen, are
byte-identical to `results/tables/`.

## Repository layout

```
src/                          download, figure and monoclonal-pair scripts
src/superseded/               earlier schematic script, not used for any figure
notebooks/                    one notebook per analysis phase
runs/2026-11-18/              18 November snapshot of T16-T40, for diffing
results/tables/               CSV output for the reported analyses
results/tables/superseded/    earlier phases, numbering since reassigned
docs/                         verification map
```

## Status

All reported analyses have been re-executed under the corrected allele orientation at
10,000 permutations, and the manuscript has been revised accordingly. The strong
locus-specificity claim has been withdrawn; the paper now reports the prespecified
result, the exploratory results, and the genomic-background comparison that limits what
either can support. Work completed during that reanalysis:

- the monoclonal-restricted repeat of the primary *dhps* comparison (Fᵥₛ > 0.95;
  1,679 of 1,732 samples), which changes no conclusion under either orientation;
- a conventional genotype-concordance analysis alongside the counted-allele Jaccard
  statistic, which is invariant to allele orientation;
- quantification of zero-denominator pairs by population comparison and carrier group:
  none occur, under either orientation;
- leave-one-carrier-out, leave-one-marker-out, exclusion-ring localisation, the *crt*
  negative control and permutation null calibration, all under the 5,308 orientation;
- a genomic-background comparison across eleven additional 100 kb control windows,
  selected by a rule and gene-exclusion screen fixed before those windows were analysed
  (notebook 18; tables T48 to T51). Three of fourteen candidate windows were excluded by
  the screen: chromosomes 4 and 6 for *var* / *rifin* overlap, chromosome 13 for *trap*;
- a study-stratified permutation (15 to 23 strata), which changes the standardised
  association by at most 0.07 under any specification.

### Resolved: the 514 / 515 Chittagong carrier count

Earlier versions of this README listed an unreconciled discrepancy between the
Chittagong GEAA carrier count of 514 and the usable-pair counts in T26 and T28,
which imply 515. This is resolved, and neither number is wrong.

Two samples meet the four-codon GEAA criterion but lack a confirmed single call
at codon 436 (`dhps_436[S]`) and so cannot be assigned a five-codon haplotype.
One of them, `RCN03123`, is a Chittagong GEAA carrier whose codon 436 is
reported as `A,S` — a heterozygous call from a mixed infection, not a failed
genotype. The four-codon cohort of 1,734 therefore contains 515 Chittagong
carriers, while the 1,732-sample five-codon population used for every
locus-level analysis contains 514.

This was confirmed against the cohort rather than inferred: rebuilding the
eligibility filter over the four core windows reproduces 1,732 samples
(Tripura 30, Chittagong 859, Myanmar 843) and 1,734 under the four-codon
definition, with `RCN03123` the single differing Chittagong GEAA carrier.
Note that 42 Bangladesh quality-passing four-codon GEAA carriers have
heterozygous 436 calls; all but one are removed by the 90% window call-rate
requirement before the cohort is formed.

The notebook sequence is itself the record of the analysis, including the phases
that were withdrawn or corrected. None has been removed.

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
