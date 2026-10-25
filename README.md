# Cross-border genomic epidemiology of antimalarial resistance, India–Bangladesh–Myanmar

Analysis of MalariaGEN Pf8 (2025 release) testing whether *Plasmodium falciparum*
populations are genetically continuous across the India–Bangladesh and
India–Myanmar borders, and whether drug-resistance haplotypes are shared across
them.

## Data

MalariaGEN Pf8, open access, no application required.
Source: <https://pf8-release.cog.sanger.ac.uk/>

Raw data files are **not** committed to this repository. Run
`python src/download_pf8.py` to fetch them — they are public and require no
credentials.

Note: the `malariagen_data` package is deliberately not used. It reads from a
Google Cloud bucket that returns `403 Forbidden` for ordinary Google accounts.
The same files are published on Sanger's HTTPS mirror, which is what the
download script uses.

Cohort: **7,031** QC-pass genomes from India (250), Bangladesh (1,315),
Myanmar (1,001), Thailand (994), Cambodia (1,748) and Laos (1,723).

## Reproducing

1. `pip install -r requirements.txt`
2. `python src/download_pf8.py`
3. Run the notebooks in `notebooks/` in numerical order.

Outputs are written to `results/tables/`. Every number reported in the
manuscript traces to a file there.

## Repository layout

```
src/                 download script
notebooks/           one notebook per analysis phase
results/tables/      CSV output, committed
results/figures/     figures, committed
```

## Status

- Phase 1 — cohort definition and resistance markers: **complete**
- Phase 2 — genotype extraction and population structure: not started
- Phase 3 — relatedness and identity-by-descent: not started
- Phase 4 — selection scans: not started
- Phase 5 — sensitivity analyses: not started

## Citation

This analysis uses the MalariaGEN Pf8 data resource and its contributing
partner studies, which should be cited in any publication arising from it.

## Contact

Dr C. K. Bhusal, All India Institute of Medical Sciences, Gorakhpur

## Licence

MIT
