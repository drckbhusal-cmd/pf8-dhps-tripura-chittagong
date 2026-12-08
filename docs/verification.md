# Verification map

This lists every quantitative claim in the manuscript against the saved result table it came from, so each can be checked directly rather than recomputed. Section B lists values that no saved table backs — those cannot be verified from the deposited outputs and need the pipeline re-run. Section C covers references. Section D lists the Discussion claims where the wording carries the most weight.

This file accompanies the manuscript. Tables named here are in
`results/tables/`; those marked superseded are in
`results/tables/superseded/`.

## A. Reported values and their source tables

| Reported value | Where it appears | Source table |
|---|---|---|
| 7,031 / 5,308 / 1,732 cohort ladder | Table 1, Abstract, Results | derived during cohort construction; not a single CSV |
| 30 / 859 / 843 by population | Table 1, Fig. 1, Abstract | cohort construction; cross-check T23 row totals |
| 15 / 514 / 330 GEAA carriers | Methods, Fig. 1, Abstract | crosstab — DISPUTED, see section B |
| 14 / 386 / 306 AGEAA carriers | Methods | crosstab |
| 0.1249 observed, 0.0563 null, 0.0156 SD | Results, Fig. 1b, Table 2 | T34_final_all_windows, GEAA / dhps |
| +0.0685 excess, z 4.4, p 0.0005 | Abstract, Results, Table 2 | T34_final_all_windows |
| −0.0283 non-carrier contrast | Abstract, Results | T34_final_all_windows, non_carrier column |
| 0.1836 / +0.1273 / z 7.7 (AGEAA) | Abstract, Results, Table 2 | T34_final_all_windows, AGEAA / dhps |
| chr4 / chr2 / chr11 excesses and z | Table 2, Fig. 3 | T34_final_all_windows |
| Eight direct contrasts, observed / null / excess / z | Table 3 | T35_final_contrasts |
| Exclusion-ring profile, GEAA | Supplementary Table S4, Fig. 4 | T37b_profile_GEAA |
| Exclusion-ring profile, AGEAA | Supplementary Table S4, Fig. 4 | T37_profile_AGEAA |
| 10 kb p = 0.051 | Results, Supplementary Table S4 | T37b_profile_GEAA, 1,000 permutations |
| 10 kb p = 0.041 | Results | T28_profile_final, 2,000 permutations |
| crt: 83 markers, 25 / 5, −0.0067, z −1.3 | Results | T36_crt_final |
| Leave-one-marker-out 3.2–5.3 / 5.6–8.8 | Results | T30_leave_one_marker_out / T38_loo_markers_AGEAA |
| Marker 542,477 costs 1.3 z | Results | T30, delta_z column |
| Leave-one-carrier-out 4.2–4.9 / 7.4–8.0 | Results, Discussion | T31_leave_one_sample_out / T39_loo_samples_AGEAA |
| Calibration mean −0.004, SD 0.996, 3.0% ≥1.64 | Supplementary Results | T33_calibration (200 rows) |
| Calibration mean +0.012, SD 0.923, 4.0% | Supplementary Results | T40_calibration_AGEAA |
| Study-stratified 4.4→4.3, 7.6→7.5; 15→23 strata | Results | T43_study_stratified |
| Genome-wide pair counts, all samples | Supplementary Table S3 | T21_pairs_unfiltered |
| 328,750 / 1,316,315 / 81,530 comparisons | Abstract, Results, Discussion | T21_pairs_unfiltered, T22_border_summary |
| 4,939 of 1,737,512 Thailand–Cambodia | Abstract, Results | T21_pairs_unfiltered |
| Minima 8.36 / 8.48 / 8.67 / 9.12 × 10⁻⁴ | Results | T21_pairs_unfiltered, min column |
| Resistance percentages and denominators | Supplementary Table S2, Fig. S1 | T1_resistance_by_population |
| Monoclonal fractions 58.1% / 90.9% | Methods, Results | T1, monoclonal_Fws_gt_0.95 ÷ n |
| Seven defining positions absent; none within 50 bp | Methods, Results, Supplementary Table S1 | T41b_codon_audit_published |
| Correlations 0.582 / 0.555 at 12.9 / 12.5 kb | Supplementary Methods S3, Discussion | T16_marker_audit, T42_marker_correlations, T30 distances |
| Sample flow 62→47→30 etc. | Supplementary Table S5 | T23_carrier_classification plus cohort counts |
| Jacob overlap 58/62 and 1,147/1,315 | Results, Discussion | Supplementary Methods S1 partner-study counts |
| hmmIBD retained 6,903 of 81,530 | Discussion, Supplementary S4 | feasibility run — settings not saved, see section B |

## B. Values no saved table backs

| Value | Why it cannot be checked from saved outputs |
|---|---|
| 514 Chittagong GEAA carriers | T26 and T28 record usable_TB = 7,725, which is 15 × 515, not 15 × 514. The Myanmar side reconciles exactly (4,950 = 15 × 330), so the formula is sound and the Chittagong count is in question. Resolve against the data before treating Fig. 1 or the Methods as final. |
| All monoclonal pair counts and minima | 31,140 / 46,710 / 44,980 / 787,150 / 683,410 / 1,047,645 pairs, the numerators 0 / 0 / 0 / 0 / 18 / 4,254, the within-population counts 371 / 15 / 3 / 1, and every monoclonal minimum. Only the all-sample table (T21) was saved. The thirteen denominators are reconstructible from T1's monoclonal column; the numerators and minima are not. Reproduced byte-for-byte in the November verification run, so the values are not in doubt — the saved artefact is missing. |
| Zero-denominator pair counts by group | Promised in an earlier draft and withdrawn, because the analysis never produced them. Needed if the Jaccard-metric critique is to be answered with numbers. |
| hmmIBD informative-marker filter settings | The run that retained 6,903 pairs was exploratory and its parameters were not recorded. |
| Two samples eligible on four codons but not five | Stated in Methods; the identities were not saved, so the sensitivity check cannot be run from deposited outputs. |

## C. References

| Reference(s) | Verification status |
|---|---|
| 1–22, 24, 27–30 | Journal, year, volume and pages verified against PubMed records retrieved for this manuscript (per the existing verification note). |
| 23 Jacob 2021 | Not recovered by that PubMed search; volume, article number and author list to be confirmed from the article. |
| 25 Patgiri 2019 | Author list and article number to be confirmed. |
| 26 Billows 2026 | Record verified (PMID 42115185) but carries no page field; article number 6318 to be confirmed. Its South Asia claims — lowest median IBD 0.002, weak dhps selection signals, India named as under-sampled — were read from the full text. |
| 31 Guo 2025 | New. eLife 2025;14:RP101924, PMID 40827852, verified from the published article. Note it recommends hmmIBD; cite it for the marker-density mechanism only. |
| 4, 5, 10, 13, 14, 15, 19 | Claims attributed to these rest on specific numerical details and should be checked against the full texts (per the existing note). |
| 4 Vinayak 2010 | The AGEAA-on-AGKAA claim for Cambodian parasites was NOT independently verified here; it is corroborated for Indian parasites by Lumb. Worth confirming from the full text. |
| 13 Lumb 2011 | Full text read: 193 single-clone infections, 15 microsatellite loci from −30 to +28.6 kb, haplotypes from 11 loci within ±8.9 kb, mutant He 0.55 against wild-type 0.80. |
| 8 Mita 2011 | Full text read: 893 isolates, 12 countries, six lineages; Bangladesh is 135 isolates from Bandarban, 2007–2008, 53% triple mutant; India not included. |
| 12 Alam 2011 | Full text read: 11 Thai provinces; AGEAA forms a lineage independent of SGEGA/SGNGA; Yala AGKAA parasites identical at flanking markers and at neutral loci on chromosomes 2 and 3. |
| 16 Mishra 2014 | Full text checked for this revision: 42-day Kaplan–Meier, 76.6% (95% CI 64.1–85.2), study conducted in 2012. |

## D. Discussion claims worth the closest reading

| Discussion claim | What to test it against |
|---|---|
| Bandarban lies within Chittagong Division | True, and the division-level caveat is stated. Check nobody reads it as the same locality — our resolution stops at division. |
| Mita described lineage distribution but did not test carrier-conditioned SNP similarity | This replaced an earlier, wrong claim that Bangladeshi lineage assignments were unreported. Confirm against Mita's Figures 2 and 3. |
| Alam's Yala case as the converse pattern | Their neutral loci are chromosomes 2 and 3; ours are 2, 4 and 11, so only chromosome 2 overlaps. Their design is within-population clonality, ours between-population carrier conditioning. The comparison is instructive, not a matched replication. |
| Lumb's ±8.9 kb and our ring profile agree on scale | Stated as descriptive consistency. Confirm nobody upgrades it to independent corroboration of haplotype length. |
| Correlation scan and ring profile agree at 12–13 kb | Same caution: one dataset, one carrier definition, so this is internal consistency rather than independent validation. |
| Shared ancestry and convergent selection both remain open | This is the load-bearing hedge of the paper. Every other claim should be consistent with it — check the Abstract, Conclusions and surveillance paragraph for drift. |
| Collection-site and fine-scale structure remain partly open | The controls remove what affects all windows alike; they do not remove structure specific to dhps and correlated with carrier status. |
| Mixed infection remains incompletely assessed | The primary test was never repeated under the monoclonal restriction. If that analysis is run, this paragraph and the limitations both change. |
| Cross-border zeros are absence of qualifying sampled pairs | Not absence of movement, and not sensitivity to every degree of historical relatedness. Check Figure 2's legend and the Conclusions still respect that bound. |
| Locus specificity rests on controls and paired contrasts | Not on the genome-wide zeros. The Discussion says so; confirm the Abstract does not imply otherwise. |

## E. Open items

- 514 against 515 Chittagong GEAA carriers — resolve against the data.
- Genotype-concordance sensitivity analysis for the Jaccard metric.
- Monoclonal-restricted repeat of the primary dhps test, with the surviving Tripura carrier count stated in advance.
- Regenerate and deposit the monoclonal pair table (T21b).
- Zero-denominator pair counts by window and comparison group.
- hmmIBD filter settings for the feasibility run.
- Ethics committee determination and reference.
- Authors' contributions, affiliations, corresponding author.
- AI-use declaration — text drafted, awaiting confirmation of which review rounds were human and which AI-assisted.
- GitHub commit hash and Zenodo DOI; repository made public.
- README line claiming the windows are restored from Drive is stale.
- Bootstrap confidence interval for the principal contrast (optional, recommended).
