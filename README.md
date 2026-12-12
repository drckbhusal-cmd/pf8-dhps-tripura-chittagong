# Carrier-associated genomic similarity at dhps in Plasmodium falciparum across the India–Bangladesh–Myanmar corridor

Analysis of MalariaGEN Pf8 (2025 release) testing whether parasites carrying the
same *dhps* sulfadoxine-resistance haplotype in Tripura and in Chittagong
Division, Bangladesh are more similar to one another immediately around *dhps*
than they are to parasites from Myanmar, relative to the same contrast among
non-carriers from those populations, and whether any such excess is specific to
*dhps* rather than a property of the populations.

The statistic is **identity by state, not identity by descent**. No claim of
common descent, parasite movement or cross-border transmission is made or
supported by this analysis.

## Data

MalariaGEN Pf8, open access, no application required.
Source: <https://pf8-release.cog.sanger.ac.uk/>

Raw data files are **not** committed. Run `python src/download_pf8.py` to fetch
the four metadata files; they are public and need no credentials.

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

- extract five 100 kb windows (`dhps`, `crt`, `dhfr`, chr2, chr11) from the
  remote per-chromosome VCFs, which total about 152 GB, using `bcftools` over
  HTTPS; and
- rebuild `D_submatrix.npy` with 5,308 HTTP byte-range reads of the 33,325 ×
  33,325 Pf8 mean-genotype-distance matrix.

That is several hours, not minutes, and a Colab session will probably disconnect
partway. Run it in stages and let each notebook write its cache to Drive as it
goes. The four metadata files are small and are always downloaded.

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
| `11_final_both_definitions` | T34–T40 | **Current — the manuscript values** |
| `12_verification_rerun` | reproduction check over the notebook 09–11 outputs | Current — the basis of the Reproduction section below |
| `13_geaa_exclusion_profile` | exclusion-ring profile around *dhps* | Current |
| `14_codon_audit_and_stratified` | codon audit and the population-by-year stratified comparisons | Current |
| `15_monoclonal_and_figures` | monoclonal pair table and figure inputs | Current |
| `16_sample_independence` | leave-one-carrier-out and sample-independence checks | Current |

Notebooks 12–16 carry the code for T37b, T41, T41b, T42 and T43, which are
reported in the manuscript. They were written as separate Colab sessions during
the final phase and were deposited here after the main sequence.
`docs/verification.md` is authoritative for which table each notebook writes.

Figures are built by `src/make_figures.py`, which reads the committed CSVs. It
contains no hardcoded analysis values, so a figure cannot drift from the table
behind it.

Table numbers are not contiguous. Some were retired during the analysis and the
numbering was not compacted, so that references in the analysis log continue to
resolve.

Tables from earlier phases, whose numbering was later reassigned, are kept in
`results/tables/superseded/` rather than deleted. Two files are called `T2`:
`T2_fisher_dhps_AKAA.csv` in `results/tables/`, from notebook 01, and
`T2_near_identical_pairs.csv` in `superseded/`, from notebook 02. They are
unrelated, and the separation is the reason the current directory is
unambiguous.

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
the same Pf8 release, in `12_verification_rerun`. All eighteen result tables from
notebooks 09, 10 and 11 reproduced **byte-for-byte**, including the seeded
permutation null distributions. Execution records with outputs are in
`runs/2026-11-18/`.

## Repository layout

```
src/                          download, figure, schematic and monoclonal-pair scripts
notebooks/                    one notebook per analysis phase
runs/                         dated execution records, with outputs
results/tables/               CSV output for the reported analyses
results/tables/superseded/    earlier phases, numbering since reassigned
docs/                         verification map, analysis log export
```

## Status

The reported analyses are complete and verified. Two items remain outstanding,
and both are stated as limitations in the manuscript:

- a monoclonal-restricted repeat of the primary *dhps* comparison, which was run
  for the genome-wide analysis but not for the locus-level test;
- a genotype-concordance sensitivity analysis alongside the counted-allele
  Jaccard statistic.

### Resolved: the 514 / 515 Chittagong carrier count

Earlier versions of this README listed an unreconciled discrepancy between the
Chittagong GEAA carrier count of 514 and the usable-pair counts in T26 and T28,
which imply 515. This is resolved, and neither number is wrong.

Two samples meet the four-codon GEAA criterion but cannot be assigned a
confirmed five-codon haplotype, and one of them is a Chittagong GEAA carrier
with an unresolvable `dhps_436` call. The four-codon cohort of 1,734 therefore
contains 515 Chittagong carriers, while the 1,732-sample five-codon population
used for every locus-level analysis contains 514. The manuscript states this:
two further samples met the four-codon criterion alone and were not used.

Seventeen phases are recorded in the analysis log, including those that were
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

