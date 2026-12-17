# Verification map

This lists every quantitative claim in the manuscript against the saved result table it came from, so each can be checked directly rather than recomputed. Section B lists values that no saved table backs — those cannot be verified from the deposited outputs and need the pipeline re-run. Section C covers references; all 40 are verified against published records. Section D lists the Discussion claims where the wording carries the most weight. Section E lists open items.

This file accompanies the manuscript. Tables named here are in `results/tables/`; those marked superseded are in `results/tables/superseded/`.

## A note on allele orientation, which affects most of section A

The Methods state that minor-allele orientation was fixed using allele frequencies computed in the 5,308-sample marker-filtering cohort. The code fixed orientation in the 1,732-sample analytical cohort. Two of the 25 *dhps*-window markers flip between the two rules — 524,357 (AF 0.5279 in 5,308, 0.4371 in 1,732) and 536,891 (0.5212, 0.3918) — and a third, 562,548, sits at 0.4977 and nearly flips. Because the Jaccard index counts shared minor alleles, it is not invariant to this choice, and the two rules give materially different results for the primary contrast.

Every Jaccard value in this file is therefore labelled with the cohort that defined allele frequency: **Jac-1732** for the specification as implemented in the original run, **Jac-5308** for the specification as described in the Methods. **Conc** denotes genotype concordance, which counts shared genotypes of either allele and is invariant to orientation.

Genotype concordance is reported alongside Jaccard throughout as the orientation-free comparator. The 25-marker set is primary; the pruned sets in section A.4 are sensitivity analyses. The GEAA contrast remains the primary analysis under both orientations, including where it does not reach conventional significance.

Audit of the two orientations, marker by marker: `T44_orientation_audit.csv`.

## A.1 Cohort, carriers and window definitions

| Reported value | Where it appears | Source |
|---|---|---|
| 7,031 / 5,308 / 1,732 cohort ladder | Table 1, Abstract, Results | derived during cohort construction; reproduced in notebook 17 |
| 30 / 859 / 843 by population | Table 1, Fig. 1, Abstract | cohort construction; reproduced in notebook 17 |
| 1,734 four-codon cohort (30 / 860 / 844) | Methods | reproduced in notebook 17 |
| 15 / 514 / 330 GEAA carriers | Methods, Fig. 1, Abstract | reproduced in notebook 17 — **resolved**, see section B note |
| 14 / 386 / 306 AGEAA carriers | Methods | reproduced in notebook 17 |
| 1,679 of 1,732 monoclonal (F<sub>ws</sub> > 0.95) | Methods, Results | `T1_resistance_by_population` |
| Monoclonal fractions 58.1% / 90.9% | Methods, Results | `T1`, monoclonal_Fws_gt_0.95 ÷ n |
| *dhps* window Pf3D7_08_v3:500,003–599,908, 7,452 records, 25 markers | Methods, Table 2 legend | `dhps_100kb.vcf.gz`; notebook 18 |
| chr4 window Pf3D7_04_v3:700,315–800,000, 9,235 records, 33 markers | Table 2 legend | `dhfr_100kb.vcf.gz`; notebook 18 |
| chr2 window Pf3D7_02_v3:400,096–500,000, 9,222 records, 46 markers | Table 2 legend | `ctl2_100kb.vcf.gz`; notebook 18 |
| chr11 window Pf3D7_11_v3:1,000,013–1,099,997, 9,662 records, 21 markers | Table 2 legend | `ctl11_100kb.vcf.gz`; notebook 18 |

## A.2 Primary contrast, *dhps* window

All values from `T51_control_distribution_10k.csv` and `T52_cohort_orientation_10k.csv` (10,000 permutations). NumPy PCG64 seeds: **20261214** for the 10,000-permutation nulls reported throughout; 1 for the superseded 2,000-permutation nulls; 7 for random-carrier labels. Carrier counts Tripura / Bangladesh / Myanmar: GEAA 15 / 514 / 330, AGEAA 14 / 386 / 306.

| Carriers | Specification | Observed | Null mean ± SD | Excess | z | p |
|---|---|---|---|---|---|---|
| GEAA | Jac-1732 | +0.1249 | +0.0569 ± 0.0155 | +0.0680 | 4.37 | 0.0001 |
| GEAA | **Jac-5308** | +0.1045 | +0.0824 ± 0.0156 | **+0.0221** | **1.41** | **0.081** |
| GEAA | Conc | +0.0777 | +0.0385 ± 0.0083 | +0.0392 | 4.74 | 0.0001 |
| AGEAA | Jac-1732 | +0.1836 | +0.0567 ± 0.0167 | +0.1269 | 7.58 | 0.0001 |
| AGEAA | Jac-5308 | +0.1691 | +0.0825 ± 0.0169 | +0.0866 | 5.12 | 0.0001 |
| AGEAA | Conc | +0.1023 | +0.0385 ± 0.0089 | +0.0638 | 7.15 | 0.0001 |

Superseded: the published `+0.0685 excess, z 4.4, p 0.0005` in `T34_final_all_windows` is the Jac-1732 figure. It reconciles with the notebook 17 rerun (+0.0682, z 4.47) to within Monte Carlo noise; it is a reconciliation, not an identity, because the permutation draws differ.

Marker decomposition of the orientation effect (GEAA, Jac, 5,308 baseline +0.0222 / z 1.48): reorienting 524,357 alone gives +0.0430 / 2.86; 536,891 alone +0.0454 / 2.98; both +0.0682 / 4.49; excluding both +0.0597 / 4.01. Near-additive — predicted +0.0662 against actual +0.0682. Source: `T45_marker_correlation.csv`.

Flipped-marker counts per window, cohort rule against markerset rule: *dhps* 7 / 9, chr4 10 / 10, chr2 4 / 4, chr11 7 / 6.

## A.3 Control windows

All values from `T47_table2_windows.csv`. Supersedes the chr4 / chr2 / chr11 rows of `T34_final_all_windows`.

| Window | Carriers | Jac-1732 (z) | Jac-5308 (z) | Conc (z) |
|---|---|---|---|---|
| chr4 (*dhfr-ts*) | GEAA | −0.0048 (−0.42) | −0.0220 (−1.94) | +0.0021 (0.36) |
| chr4 (*dhfr-ts*) | AGEAA | −0.0001 (−0.01) | −0.0177 (−1.45) | +0.0065 (1.04) |
| chr2 (neutral) | GEAA | −0.0093 (−1.35) | −0.0093 (−1.35) | −0.0007 (−0.30) |
| chr2 (neutral) | AGEAA | −0.0118 (−1.53) | −0.0118 (−1.53) | +0.0014 (0.50) |
| chr11 (neutral) | GEAA | −0.0218 (−1.71) | −0.0110 (−0.93) | **+0.0112 (2.01), p 0.024** |
| chr11 (neutral) | AGEAA | −0.0154 (−1.13) | −0.0010 (−0.08) | **+0.0123 (2.04), p 0.019** |

The chr11 concordance result is the one control that does not behave as a control. It is positive, in the same direction as the *dhps* signal, for both carrier definitions, at nominal p < 0.05. It must be reported as such. Multiplicity correction is **not** invoked, because it would be selected after seeing which window moved.

Eleven additional control windows, defined by a rule fixed before those windows were analysed (chromosome midpoints ±50 kb, excluding windows overlapping declared resistance loci, major antigens and *var* / *rifin* / *stevor* / *surfin* families), establish the distribution of control-window behaviour. Window plan: `T48_control_window_plan.csv`. Gene-overlap screen: `T49_window_gene_overlaps.csv`. Results: `T51_control_distribution_10k.csv`. Three of 14 candidate windows were excluded — chromosome 4 (eight *var* / *rifin*), chromosome 6 (three *var* / *rifin*), chromosome 13 (*trap*, PF3D7_1335900).

Across the eleven windows the GEAA concordance *z* ranges from −5.33 to +5.01 (mean −0.31, SD 3.25), against a within-window null standardised to unit variance. Ranked among twelve windows, *dhps* is **2nd** under GEAA concordance (*z* 4.74; chromosome 3 midpoint gives 5.01), **4th** under GEAA Jaccard (*z* 1.41), and **1st** under both AGEAA specifications (*z* 7.15 and 5.12). Empirical rank fractions 2/12, 4/12, 1/12, 1/12; the floor with eleven controls is 1/12 = 0.083. Ranked by unstandardised excess rather than *z*, *dhps* is 1st under three of the four specifications and **2nd** under GEAA Jaccard, the prespecified primary, where the chromosome 3 midpoint window gives +0.022129 against *dhps* +0.022064 — a margin of 0.000065, about 0.3% of the *dhps* excess. Verified directly against `T51_control_distribution_10k.csv`.

| Specification | Rank of *dhps* by unstandardised excess |
|---|---|
| GEAA Jaccard (primary) | **2nd** |
| GEAA concordance | 1st |
| AGEAA Jaccard | 1st |
| AGEAA concordance | 1st |

The manuscript previously stated “highest under all four specifications” in both Results and Discussion. Corrected on 16 December 2026 to the wording above. The near-equality under the primary specification is additional descriptive evidence that the *dhps* association is not exceptional relative to the selected background windows; it does not establish equivalence or the absence of locus-specific selection, the windows not being exchangeable under a common null. Neither the standardised nor the unstandardised ordering is preferred. These are reported as rank statistics, not *p* values: target and control windows are not exchangeable under a common genomic null.

## A.4 Sensitivity analyses

**Marker pruning** (5,308 orientation, representative marker = highest call rate; three representative-selection rules agree within 0.2 of z). Source: `T59_pruning_10k.csv` (10,000 permutations).

| Threshold | Markers | GEAA Jac | GEAA Conc | AGEAA Jac | AGEAA Conc |
|---|---|---|---|---|---|
| none | 25 | +0.0221, z 1.41, p 0.081 | +0.0392, z 4.74, p 0.0001 | +0.0866, z 5.12, p 0.0001 | +0.0638, z 7.15, p 0.0001 |
| r > 0.90 | 24 | +0.0232, z 1.50, p 0.070 | +0.0489, z 6.06, p 0.0001 | +0.0886, z 5.30, p 0.0001 | +0.0743, z 8.53, p 0.0001 |
| r > 0.80 | 22 | −0.0033, z −0.22, p 0.58 | +0.0168, z 1.95, p 0.025 | +0.0619, z 3.76, p 0.0004 | +0.0416, z 4.49, p 0.0001 |

The GEAA concordance result at r > 0.80 is substantially attenuated but remains nominally significant (*p* = 0.025, as reported). It does not collapse.

**Marker redundancy.** Positions 591,335 and 591,344 are 9 bp apart with r = 1.000 exactly (1 − r = 0.000 × 10⁰), identical missingness (1,728 called each) and zero discordant calls across the cohort — they are one marker recorded twice. The three signal markers 547,377 / 551,179 / 554,568 are mutually correlated at r = 0.81–0.85. Source: `T45_marker_correlation.csv`.

**Exclusion ring** (markers within a radius of the CDS removed; 10,000 permutations per ring). The association is concentrated close to the coding sequence. Removing the two markers within 1 kb — at 563 and 823 bp, retaining 23 of 25 — reduces GEAA concordance from *z* 4.74 to 0.99, AGEAA concordance from 7.15 to 2.94, and GEAA Jaccard from 1.41 to −0.01. The 15 kb and 20 kb rows are identical because no marker lies between 12,001 and 23,659 bp from the CDS. Source: `T53_exclusion_ring_10k.csv`. The earlier radius sweep from `T37_profile_AGEAA` and `T37b_profile_GEAA` (2,000 permutations, pre-orientation) is superseded and not reported.

**Leave-one-carrier-out.** Across the 15 Tripura GEAA carriers, the four-codon Jaccard statistic ranges from *z* 1.21 to 1.92 and the four-codon concordance statistic from 4.24 to 5.10. No individual carrier accounts for the association, **but the primary result is not stable to the exclusion of one carrier**: removing the carrier at the upper end of the range yields *p* = 0.026, crossing the conventional threshold. `RCN13940` is the single Tripura carrier that is GEAA but not AGEAA, and dropping it *raises* the GEAA statistic. The manuscript reports this explicitly and draws no inference from it, there being no prespecified justification for the exclusion. Source: `T55_loco_10k.csv`. **An earlier version of this map stated “no influential sample under any specification”, with ranges Jac 1.25–1.87 and Conc 4.28–4.98 from `T31_leave_one_sample_out` and `T39_loo_samples_AGEAA` (2,000 permutations, pre-orientation). That claim was withdrawn during revision and those ranges are superseded.**

**Leave-one-marker-out.** Signal markers sit at 563, 823, 3,952 and 5,723 bp from the CDS under all four specifications. No single marker is necessary: the largest single-marker reduction leaves the four-codon concordance statistic at *z* = 2.64, as reported. The largest dilutors are 524,357 and 536,891 under Jaccard; 562,548 is the largest under concordance only. Positions 591,335 and 591,344 give identical results (*r* = 1.000). Source: `T54_lomo_10k.csv`, superseding `T30_leave_one_marker_out` and `T38_loo_markers_AGEAA`.

**Zero-denominator pairs.** Nil in every comparison and every carrier group, under both orientations. This closes the Jaccard-metric critique with numbers. Source: notebook 17.

**Negative control (*crt*).** Published: observed +0.1004 against a null of +0.1071 ± 0.0052, excess −0.0067 at *z* = −1.3; CVIET carriers 25 / 799 / 836; 83 markers. An independent rerun gave −0.0064 at *z* = −1.40, agreeing within Monte Carlo noise. The published figure is retained in the manuscript and comes from the original run, not from a 10,000-permutation recomputation; the conclusion — a null result at a secondary locus — is unaffected. Source: `T36_crt_final`, reproduced in notebook 17.

**Null calibration.** Published, over 200 random-label datasets drawn within population-by-year strata: four-codon mean *z* −0.004, SD 0.996, exceeding 1.64 in 3.0% of runs against a nominal 5%, exceeding 3.0 in none; five-codon mean +0.012, SD 0.923, 4.0% exceeding 1.64. An independent rerun gave mean −0.082, SD 1.004, 4.0% above 1.64 and none above 3.0 — a different random draw of 200, consistent to within Monte Carlo variation rather than identical. Source: `T33_calibration`, `T40_calibration_AGEAA`, reproduced in notebook 17.

**IBD feasibility on the real marker set.** Median 9 informative sites per pair (IQR 7–10), with **99.7%** of pairs having ≥ 5, across the 7,710 Tripura–Chittagong carrier pairs. Informative sites are markers at which both members of a pair are called and at least one carries the minor allele, as oriented in the 5,308-sample cohort. The previously reported 95.5% is not reproducible under any pair set and is a second instance of the pre-cohort exploratory hmmIBD run leaking into the manuscript (see section B); it has been replaced. Pair retention is therefore **not** the obstacle to an IBD-based analysis; marker density within the window is. Source: notebook 17.

## A.5 Other reported values, unaffected by orientation

| Reported value | Where it appears | Source table |
|---|---|---|
| Eight direct contrasts, observed / null / excess / z | Table 3 | `T35_final_contrasts`, re-reported under all three specifications in notebook 17 |
| 10 kb p = 0.051 | Results, Supplementary Table S4 | `T37b_profile_GEAA`, 1,000 permutations |
| Exclusion-ring profile | Results, Fig. 4 | `T53_exclusion_ring_10k`, 10,000 permutations. The earlier 10 kb *p* = 0.041 from `T28_profile_final` (2,000 permutations, pre-orientation) is not reported in the submitted manuscript. |
| Study-stratified permutation, 15 → 23 strata | Results | `T56_study_stratified_10k`. Recomputed under the 5,308 orientation at 10,000 permutations; changes the standardised association by at most 0.07. Supersedes `T43_study_stratified`. |
| Genome-wide pair counts, all samples | Supplementary Table S3 | `T21_pairs_unfiltered` |
| 328,750 / 1,316,315 / 81,530 comparisons | Abstract, Results, Discussion | `T21_pairs_unfiltered`, `T22_border_summary` |
| 4,939 of 1,737,512 Thailand–Cambodia | Abstract, Results | `T21_pairs_unfiltered` |
| Minima 8.36 / 8.48 / 8.67 / 9.12 × 10⁻⁴ | Results | `T21_pairs_unfiltered`, min column |
| Resistance percentages and denominators | Supplementary Table S2, Fig. S1 | `T1_resistance_by_population` |
| Seven defining positions absent; none within 50 bp | Methods, Results, Supplementary Table S1 | `T41b_codon_audit_published` |
| Correlations 0.582 / 0.555 at 12.9 / 12.5 kb | Supplementary Methods S3, Discussion | `T16_marker_audit`, `T42_marker_correlations`, `T30` distances |
| Sample flow 62 → 47 → 30 etc. | Supplementary Table S5 | `T23_carrier_classification` plus cohort counts |
| Myanmar 1,001 / 961 / 843 by admin level 1 | Supplementary Table S6 | notebook 17 |
| Jacob overlap 58/62 and 1,147/1,315 | Results, Discussion | Supplementary Methods S1 partner-study counts |

## B. Values no saved table backs

| Value | Status |
|---|---|
| 514 Chittagong GEAA carriers | **Resolved.** The rebuilt cohort gives Bangladesh = 514 on the five-codon definition and 515 on four codons. The single differing sample is `RCN03123`, called `A,S` at codon 436 — a heterozygous call in a mixed infection, not a failed genotype. 42 Bangladesh QC-pass GEAA carriers carry heterozygous 436 calls; all but this one are removed by the 90% window call-rate filter. The `usable_TB = 7,725 = 15 × 515` in `T26` and `T28` is the four-codon figure. Reproduced in notebook 17. |
| Zero-denominator pair counts by group | **Resolved.** Nil throughout, under both orientations. See A.4. |
| All monoclonal pair counts and minima | Unchanged. 31,140 / 46,710 / 44,980 / 787,150 / 683,410 / 1,047,645 pairs, numerators 0 / 0 / 0 / 0 / 18 / 4,254, within-population counts 371 / 15 / 3 / 1, and every monoclonal minimum. Only the all-sample table (`T21`) was saved. The thirteen denominators are reconstructible from `T1`'s monoclonal column; the numerators and minima are not. Reproduced byte-for-byte in the November verification run, so the values are not in doubt — the saved artefact is missing. Deposit as `T2b_mixedness_sensitivity.csv`, regenerated by `src/save_monoclonal_pairs.py`, which checks all thirteen against the reported values before writing. |
| hmmIBD retained 6,903 of 81,530 | **Partly traced, not reconciled.** 81,530 = 62 × 1,315, which is the QC-pass Tripura × Bangladesh product, not the analytical cohort's 30 × 859 = 25,770. The figure therefore comes from a pre-cohort exploratory run. The README's "69% discarded" and the "6,903 of 81,530" (91.5% discarded) cannot both be right and neither is recoverable from preserved outputs. Both are recorded in the README; neither is reported in the manuscript. |
| hmmIBD informative-marker filter settings | Unresolved. The run was exploratory and its parameters were not recorded. |
| Two samples eligible on four codons but not five | Partly resolved — `RCN03123` is one, identified in notebook 17. The second has not been isolated. |

## C. References

| Reference(s) | Verification status |
|---|---|
| 1–22, 24, 27–30 | Journal, year, volume and pages verified against PubMed records retrieved for this manuscript. |
| 23 Jacob 2021 | **Verified.** *eLife* 10, e62997, published 10 August 2021, DOI 10.7554/eLife.62997, PMID 34372970, PMC8354633. First author Christopher G. Jacob. This is the GenRe-Mekong platform paper, which is what the identifier-matching check in Methods relies on. |
| 25 Patgiri 2019 | **Verified.** *Sci. Rep.* 9(1), 13704, published 23 September 2019, DOI 10.1038/s41598-019-50152-w, PMID 31548652, PMC6757058. First author S. J. Patgiri. A Tripura-specific study of *pfcrt*, *pfmdr-1* and *pfk13* with *msp-1*, *msp-2* and *glurp* diversity markers — the closest prior work to this cohort's own population. |
| 26 Billows 2026 | **Verified.** *Nat. Commun.* 17(1), 6318, published 11 May 2026, DOI 10.1038/s41467-026-73006-2, PMID 42115185, PMCID PMC13377190; 17,565 isolates (17,489 previously published, 76 newly sequenced) from 39 countries, using IBD networks, population-structure inference and selection scans. The published title reads “region-specific patterns”; the Research Square preprint read “country- and region-specific”, and the manuscript uses the published form. Its South Asia claims — lowest median IBD 0.002, weak *dhps* selection signals, India named as under-sampled — were read from the full text. |
| 31 Guo 2025 | eLife 2025;14:RP101924, PMID 40827852, verified from the published article. It recommends hmmIBD; cite for the marker-density mechanism only. |
| 4, 5, 10, 13, 14, 15, 19 | Claims attributed to these rest on specific numerical details and should be checked against the full texts. |
| 4 Vinayak 2010 | The AGEAA-on-AGKAA claim for Cambodian parasites was NOT independently verified here; it is corroborated for Indian parasites by Lumb. Confirm from the full text. |
| 13 Lumb 2011 | Full text read: 193 single-clone infections, 15 microsatellite loci from −30 to +28.6 kb, haplotypes from 11 loci within ±8.9 kb, mutant He 0.55 against wild-type 0.80. |
| 8 Mita 2011 | Full text read: 893 isolates, 12 countries, six lineages; Bangladesh is 135 isolates from Bandarban, 2007–2008, 53% triple mutant; India not included. |
| 12 Alam 2011 | Full text read: 11 Thai provinces; AGEAA forms a lineage independent of SGEGA/SGNGA; Yala AGKAA parasites identical at flanking markers and at neutral loci on chromosomes 2 and 3. |
| 16 Mishra 2014 | Full text checked: 42-day Kaplan–Meier, 76.6% (95% CI 64.1–85.2), study conducted in 2012. |
| 32 Manske 2012 | **Verified.** *Nature* 487(7407), 375–379, PMID 22722859, DOI 10.1038/nature11174. 86,158 exonic SNPs in 227 samples; the source of the within-host diversity metric. |
| 33 Auburn 2012 | **Verified.** *PLoS One* 7(2), e32891, DOI 10.1371/journal.pone.0032891. F<sub>ws</sub> derived from read counts at 86,158 SNPs in 64 samples, validated against PCR-based MOI at *msp1* and *msp2*. Together with 32 these support the F<sub>ws</sub> > 0.95 monoclonal definition. |
| 34 Marma 2010 | **Verified.** *Parasitol. Int.* 59(2), 178–182, PMID 20097306. Hospital- and community-based surveys in Bandarban, near the Myanmar border, 2007 and 2008; 139 isolates genotyped at *pfcrt*, *pfmdr1*, *dhfr* and *dhps*. Supports the Bandarban resistance statement in the limitations. |
| 35 Kumar 2016 | **Verified.** *Mol. Biochem. Parasitol.* 210(1–2), 1–4, DOI 10.1016/j.molbiopara.2016.07.005. Reports that Indian genomes are most closely related to each other, with Bangladesh and Myanmar as nearest neighbours, yet remain cleanly segregated from Bangladesh lines. Both halves are relevant here and the citation should not be used to imply only proximity. |
| 36 Soe 2017 | **Verified.** *Parasit. Vectors* 10, 322, DOI 10.1186/s13071-017-2254-x, PMID 28676097. Two southeastern sites (Shwekyin, Myawaddy, bordering Thailand) and one western site (Kyauktaw, in Rakhine, bordering Bangladesh); 267 samples, 184 genotyped at all three loci; allelic distributions differed significantly among the three areas. **Caveat:** the comparison rests on three antigenic loci (*Msp1*, *Msp2*, *Glurp*), which are under immune selection, so it is weaker evidence of population differentiation than genome-wide data would be. The limitations sentence should not be read as more than it is. |
| 37 Rai 2026 | **Verified.** *J. Infect. Dis.*, DOI 10.1093/infdis/jiag268, published 15 May 2026. 93-microhaplotype vivaxGEN panel on *P. vivax* from Bangladesh (n = 35), Bhutan (n = 27) and Nepal (n = 19), 2013–2023, against open-access data from Afghanistan, India and Pakistan. **Volume and pages confirmed:** *J. Infect. Dis.* 234(3), e671–e680, 23 September 2026, PMID 42139514, PMCID PMC13600386. The manuscript’s “234, e671–e680 (2026)” is correct. (Institutional repository records had shown no pagination because they predate issue assignment; the article appeared in advance access in May 2026 and in the September issue.) **Caveat:** the country-wide IBD analysis partitions Bangladesh from the remaining countries, so for Bangladesh the result is separation rather than spread. The manuscript cites it only as evidence existing for another species and states that it does not establish the pattern tested here; that bound must stay. |
| 38 Guo 2026 (hmmibd-rs) | **Verified.** *Malar. J.* 25, 110, published 9 February 2026, DOI 10.1186/s12936-026-05814-2, PMID 41664198. Distinct from 31 Guo 2025 (*eLife* 14, RP101924), which is the benchmarking paper. |
| 39 Carrasquilla 2022 | **Verified.** *PLoS Pathog.* 18(12), e1010993, DOI 10.1371/journal.ppat.1010993, PMID 36542676. IBD among 166 monoclonal whole-genome-sequenced samples; 17 related clonal lineages, six persisting a decade. Whole-genome data, hence far higher marker density than the 25 markers available here — which is precisely the contrast the citation is making. |
| 40 Mbatchou 2023 (BRASS) | **Verified.** *PLoS Genet.* 19(11), e1011020, DOI 10.1371/journal.pgen.1011020, PMID 37934792. States that exchangeability of subjects underlies permutation testing and that population structure in the sample can inflate significance under naive permutation. This is the direct support for the exchangeability caveat in the Discussion. |
| Pending additions | **Resolved.** The references sought on allele-coding conventions and on the effective number of independent markers are no longer required: the effective-markers claim was removed during revision and the supporting references dropped. The manuscript is closed at 40 references, all cited. |

## D. Discussion claims worth the closest reading

| Discussion claim | What to test it against |
|---|---|
| Allele coding materially affects the primary estimate | The load-bearing new claim. GEAA Jaccard moves from z 4.37 to z 1.41 on the orientation rule alone. Confirm the Abstract, Results and Conclusions all state which rule is primary and do not quote the larger figure without it. |
| Genotype concordance supports the same direction | True under the 25-marker set (z 4.74) and at r > 0.90 (z 6.06), attenuated but nominally significant at r > 0.80 (z 1.95, p 0.025). Confirm nothing describes concordance as simply confirming the Jaccard result. |
| Control windows show no comparable effect | **No longer unqualified.** chr11 concordance is positive at p 0.024 for GEAA and 0.019 for AGEAA. Any sentence asserting clean controls must be amended. |
| Bandarban lies within Chittagong Division | True, and the division-level caveat is stated. Check nobody reads it as the same locality — our resolution stops at division. |
| Chin and Rakhine are the Myanmar states bordering Bangladesh | Both, not Rakhine alone. Chin adjoins Bandarban and Rangamati; Kyauktaw, Soe *et al.*'s western site, is in Rakhine. The final Myanmar cohort contains 0 Rakhine samples and no Chin samples at all, which bounds what the Myanmar comparator can represent. |
| Mita described lineage distribution but did not test carrier-conditioned SNP similarity | This replaced an earlier, wrong claim that Bangladeshi lineage assignments were unreported. Confirm against Mita's Figures 2 and 3. |
| Alam's Yala case as the converse pattern | Their neutral loci are chromosomes 2 and 3; ours are 2, 4 and 11, so only chromosome 2 overlaps. Their design is within-population clonality, ours between-population carrier conditioning. Instructive, not a matched replication. |
| Lumb's ±8.9 kb and our ring profile agree on scale | Descriptive consistency only. Confirm nobody upgrades it to independent corroboration of haplotype length. |
| Correlation scan and ring profile agree at 12–13 kb | Same caution: one dataset, one carrier definition — internal consistency, not independent validation. |
| Shared ancestry and convergent selection both remain open | The load-bearing hedge of the paper. Every other claim should be consistent with it — check the Abstract, Conclusions and surveillance paragraph for drift. |
| Collection-site and fine-scale structure remain partly open | The controls remove what affects all windows alike; they do not remove structure specific to *dhps* and correlated with carrier status. Label permutation accommodates marker dependence when constructing the null, but does not prevent correlated markers influencing the statistic and does not address residual fine-scale structure. |
| Mixed infection remains incompletely assessed | The primary test has been repeated under the monoclonal restriction (`T57`): 1,679 of 1,732 samples, GEAA Jaccard *p* = 0.055, conclusions unchanged. The restriction removes few samples once the haplotype and window-completeness filters have been applied, so its power to assess the contribution of mixed infections is limited. The manuscript states this bound. |
| Cross-border zeros are absence of qualifying sampled pairs | Not absence of movement, and not sensitivity to every degree of historical relatedness. Check Figure 2's legend and the Conclusions still respect that bound. |
| Locus specificity rests on controls and paired contrasts | Not on the genome-wide zeros. The Discussion says so; confirm the Abstract does not imply otherwise — and that neither overstates it now that chr11 is positive under concordance. |

## E. Open items

**Blocking submission**

1. Authors' contributions, affiliations, corresponding author.
2. AI-use declaration — text drafted, awaiting confirmation of which review rounds were human and which AI-assisted.
3. GitHub commit hash and Zenodo DOI; repository made public. Placeholders `[FILL]` remain in Supplementary Methods S6.

**Recommended before submission**

4. Bootstrap confidence interval for the principal contrast.
5. ~~Regenerate and deposit the monoclonal pair table.~~ **Closed 17 December 2026.** `T2b_mixedness_sensitivity.csv` is deposited; `make_figures.py` now builds Figure 2 under the monoclonal restriction without falling back. See section G.

**Closed since the previous revision**

- Control-window distribution across eleven rule-defined windows — complete; section A.3 reports it (`T48`, `T49`, `T51`).
- Study-stratified analysis under the 5,308 orientation — complete (`T56`); changes the standardised association by at most 0.07.
- Table 2 rebuilt (`T51`, `T52`); Tables 3 and 4 recomputed at 10,000 permutations (`T58`, `T59`); Figures 1, 3 and 4 and Supplementary Fig. S2 regenerated from scripts (`make_fig1.py`, `make_fig_background.py`, `make_fig_ring.py`, `make_fig_loo.py`). Figure 1b had displayed the superseded 1,732-orientation values and was rebuilt. Figure 2 and Supplementary Fig. S1 are built by `make_figures.py`, which was renumbered to the submitted figure order; its two superseded sections, which read the pre-orientation tables `T34`, `T36`, `T37` and `T37b`, were removed. `make_schematic.py` built the earlier Figure 1 from hardcoded pre-correction values and has been retired to `src/superseded/`.
- Supplementary revised: S4 rewritten with the hmmIBD provenance traced; permutation counts corrected to 10,000; Supplementary Table S4 rebuilt; new S7 control-window methods; new Tables S7 and S8; new Fig. S2.
- Monoclonal-restricted repeat of the primary test — complete (`T57`): 1,679 of 1,732 samples, GEAA Jaccard *p* = 0.055, all conclusions unchanged.
- 514 against 515 Chittagong GEAA carriers — resolved, `RCN03123` identified.
- Genotype-concordance sensitivity analysis — done, now reported as a primary column.
- Zero-denominator pair counts by window and comparison group — nil throughout.
- Ethics determination — not required; the study uses a publicly available database under its terms of use, cited and acknowledged.
- Citation audit — 40 references, all 40 cited as superscripts, no orphans; six references orphaned by the Discussion rewrite were re-cited rather than deleted.

**Not recoverable**

- hmmIBD filter settings for the feasibility run, and the reconciliation of 6,903 / 81,530 against "69% discarded". Recorded in the README as a known defect; not reported in the manuscript. The previously reported 95.5% informative-pair figure traces to the same run and has been replaced by the recomputed 99.7% (section A.4).

## F. Deposited result tables

| Table | Contents |
|---|---|
| `T44_orientation_audit.csv` | Per-marker allele frequency and flip status under both cohorts |
| `T45_marker_correlation.csv` | Pairwise marker correlations, *dhps* window |
| `T46_marker_summary.csv` | Marker-level summary, *dhps* window |
| `T47_table2_windows.csv` | Four core windows, three specifications, 2,000 permutations (superseded) |
| `T48_control_window_plan.csv` | The 14 candidate control windows and the midpoint rule |
| `T49_window_gene_overlaps.csv` | Gene-exclusion screen and outcome per candidate window |
| `T50_control_distribution.csv` | Fifteen windows, 2,000 permutations (superseded) |
| `T51_control_distribution_10k.csv` | Fifteen windows, 10,000 permutations — primary |
| `T52_cohort_orientation_10k.csv` | Four core windows under the 1,732 orientation, 10,000 permutations |
| `T53_exclusion_ring_10k.csv` | Exclusion-ring profile, four specifications |
| `T54_lomo_10k.csv` | Leave-one-marker-out |
| `T55_loco_10k.csv` | Leave-one-Tripura-carrier-out |
| `T56_study_stratified_10k.csv` | 15-strata against 23-strata permutation |
| `T57_monoclonal_10k.csv` | F<sub>ws</sub> > 0.95 restriction |
| `T58_direct_contrasts_10k.csv` | Eight paired contrasts |
| `T59_pruning_10k.csv` | LD-pruned marker sets |
| `T60_carrier_noncarrier_10k.csv` | Carrier and non-carrier contrasts, *dhps* window |

Three further tables are required to rebuild the figures and were not listed above:

| Table | Contents |
|---|---|
| `T1_resistance_by_population.csv` | Inferred resistance by population; input to Supplementary Fig. S1. Deposited. |
| `T21_pairs_unfiltered.csv` | All-sample pair counts and minima; the fallback input to Figure 2. Deposited. If `make_figures.py` falls back to it the figure does **not** match the manuscript, and the script says so. |
| `T2b_mixedness_sensitivity.csv` | Monoclonal-restricted pair counts and minima; the input Figure 2 requires. **Deposited 17 December 2026** (28 rows × 12 columns), regenerated by `src/save_monoclonal_pairs.py` from the cached 5,308 × 5,308 distance submatrix. All thirteen pair counts reproduced the published values exactly before it was written. |

**Figure to table map**

All six figures are regenerated by scripts that read the deposited tables; no
analysis value is hardcoded in any of them. Each rendered figure in
`results/figures/` is byte-identical to the image embedded in the submitted
manuscript or supplementary file, verified by SHA-256 on 17 December 2026.

| Figure | Script | Table(s) read | Deposited file |
|---|---|---|---|
| Fig. 1 | `make_fig1.py` | `T60_carrier_noncarrier_10k.csv` | `Figure_design.png` / `.pdf` |
| Fig. 2 | `make_figures.py` | `T2b_mixedness_sensitivity.csv` | `fig2.png` |
| Fig. 3 | `make_fig_background.py` | `T51_control_distribution_10k.csv` | `Figure_background.png` / `.pdf` |
| Fig. 4 | `make_fig_ring.py` | `T53_exclusion_ring_10k.csv` | `Figure_ring.png` / `.pdf` |
| Supp. Fig. S1 | `make_figures.py` | `T1_resistance_by_population.csv` | `figS1.png` |
| Supp. Fig. S2 | `make_fig_loo.py` | `T54_lomo_10k.csv`, `T55_loco_10k.csv`, `T51` | `Figure_loo.png` / `.pdf` |

Two details a reader reproducing these should know. First, the scripts round
before plotting — to two decimals for the ring and leave-one-out series, four for
the control-window and derivation panels — because that is how the published
figures were drawn; plotting at full precision shifts markers by a fraction of a
pixel and the output no longer matches the paper. Second, **panel a of Figure 1 is
not table-backed**: the cohort composition it states (1,732 samples; 30 Tripura,
859 Chittagong, 843 Myanmar; 15, 514 and 330 GEAA carriers) is not carried by any
deposited table in that form, `T23_carrier_classification` being the pre-window-filter
stage. Those counts come from the Methods and from the cohort assertions in notebook
01, and `make_fig1.py` says so in its docstring. Everything in panel b is read from
`T60`.

**Notebook to table map**

The reanalysis was run interactively across six Colab notebooks between 13 and 17
December 2026. They are deposited as they were run, renamed for what each produced
and renumbered to follow the existing series. Nothing was rewritten, tidied or
reconstructed after the fact.

| Notebook | Date | Tables written |
|---|---|---|
| `18_orientation_audit_and_window_plan.ipynb` | 13 Dec | `T44`, `T45`, `T46`, `T47`, `T48`, `T49`; also builds the four core window VCFs |
| `19_control_window_distribution_2k.ipynb` | 13 Dec | `T50` (2,000 permutations, superseded) |
| `20_control_window_distribution_10k.ipynb` | 14 Dec | `T51`, `T52`, `T53` |
| `21_sensitivity_analyses_10k.ipynb` | 14 Dec | `T54`, `T55`, `T56`, `T57`, `T58`, `T59` |
| `22_carrier_noncarrier_10k.ipynb` | 16 Dec | `T60` |
| `23_t2b_regeneration.ipynb` | 17 Dec | `T2b_mixedness_sensitivity.csv` (see section G) |

**Their stored outputs include intermediate and superseded values.** Notebook 18 in
particular carries output in 49 cells, some predating the allele-orientation
correction and the move to 10,000 permutations. They are kept because they are
evidence of what was actually run, not because every number in them is current.
**Where a notebook output and a deposited table disagree, the table is
authoritative**, and where the table and the manuscript disagree, this map records
it. No value should be quoted from a notebook output.

Earlier tables (`T16`–`T43` and the lower-case `t_*` files) remain in `results/tables/` as the pre-revision record. They are referenced in sections A–D where a claim traces to them, and are not part of the deposit index above.

## G. Figure 2 regeneration, 17 December 2026

`T2b_mixedness_sensitivity.csv` was never saved during the original analysis. It was
regenerated on 17 December 2026 by `src/save_monoclonal_pairs.py` from the cached
5,308 × 5,308 mean-genotype-distance submatrix, with monoclonal defined as
F<sub>ws</sub> > 0.95 (4,063 of 5,308 samples).

**All thirteen pair counts reproduced the published values exactly.** The script
refuses to write the table otherwise, so this is an independent confirmation of
thirteen numbers whose original session no longer exists.

**The minima did not all reproduce.** The thirteen-value check tests pair counts, not
minimum distances. Rebuilding Figure 2 from the deposited table and comparing it against
the figure embedded in the manuscript, five of thirteen points in panel b moved:

| Series | Deposited `T2b` | Previously submitted figure | Ratio |
|---|---|---|---|
| Chittagong | 8.13 × 10⁻⁷ | 9.93 × 10⁻⁷ | 1.22× |
| Myanmar | 1.66 × 10⁻⁶ | 2.00 × 10⁻⁶ | 1.21× |
| Thailand | 2.29 × 10⁻⁶ | 2.00 × 10⁻⁶ | 0.87× |
| Cambodia | 2.10 × 10⁻⁶ | 2.00 × 10⁻⁶ | 0.95× |
| Thailand–Cambodia | 3.46 × 10⁻⁶ | 3.03 × 10⁻⁶ | 0.87× |

Values for the submitted figure were recovered by calibrating its logarithmic axis
against known points; the calibration residual was at most 0.007 dex, so they are
accurate to about 2%.

**Unchanged, to within 0.06 of a pixel:** all four border comparisons
(Tripura–Chittagong, West Bengal–Chittagong, Odisha–Chittagong, Chittagong–Myanmar)
and all three Indian within-population points. The genome-wide argument in the
manuscript rests on those seven, and every one reproduces.

The five that differ are within-population minima of the four large populations plus
Thailand–Cambodia, all between 8 × 10⁻⁷ and 3.5 × 10⁻⁶ — two to three orders of
magnitude below the 3 × 10⁻⁴ near-identical threshold the analysis uses. None is
quoted in the text.

**The cause is not established.** Identical sample sets and an identical distance
matrix would give identical minima, and the exactly matching pair counts indicate the
sample sets are the same, so the two matrices differ at very small values. One
observation: the previously submitted figure placed Myanmar, Thailand and Cambodia at
approximately 2.00 × 10⁻⁶, three distinct populations at one value, which is
consistent with a floor the cached matrix does not have. This has not been resolved.

**Action taken.** Figure 2 in the manuscript was replaced with the version regenerated
from the deposited table, so the figure in the paper and the figure a reader obtains
from the deposit are pixel-identical. No reported value changed; word count, abstract
length, figure and table counts and all citations are unchanged.
