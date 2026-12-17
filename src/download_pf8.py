"""Download the MalariaGEN Pf8 files used in this analysis.

Usage:
    python src/download_pf8.py [output_dir]

All files are public and require no credentials. Note that the
``malariagen_data`` package reads from a Google Cloud bucket that returns
403 Forbidden for ordinary Google accounts, so this fetches from Sanger's
public HTTPS mirror instead.

Only the sample metadata sits under ``metadata/`` and the genome annotation
under ``annotations/``; the remaining files are at the archive root.

This fetches the four tabular inputs and the gene annotation. It does not fetch
the genome-wide distance matrix or the window VCFs; see the note below the file
list for how those are obtained.
"""

import os
import sys
import urllib.error
import urllib.request

ROOT = "https://pf8-release.cog.sanger.ac.uk/"

FILES = {
    "Pf8_samples.txt":
        "metadata/Pf8_samples.txt",
    "Pf8_inferred_resistance_status_classification.tsv":
        "Pf8_inferred_resistance_status_classification.tsv",
    "Pf8_drug_resistance_marker_genotypes.tsv":
        "Pf8_drug_resistance_marker_genotypes.tsv",
    "Pf8_fws.tsv":
        "Pf8_fws.tsv",
    "PlasmoDB-55_Pfalciparum3D7.gff.gz":
        "annotations/PlasmoDB-55_Pfalciparum3D7.gff.gz",
}

# Two further inputs are NOT fetched here.
#
# Pf8_mean_genotype_distance.npy is the genome-wide distance matrix. It is read
# row by row with HTTP Range requests rather than downloaded whole - see cell 10
# of notebooks/02_relatedness_and_haplotypes.ipynb, which parses the .npy header
# and then requests one row at a time. The 5,308-sample submatrix built from it is
# cached locally as results/D_submatrix.npy (113 MB).
#
# The 100 kb window VCFs (dhps, dhfr-ts, chr2, chr11 and the eleven control
# windows) are extracted from the release with bcftools, not downloaded as files.
# See notebook 18. bcftools >= 1.19 is required; see requirements.txt.


def main(outdir="."):
    os.makedirs(outdir, exist_ok=True)
    for local, remote in FILES.items():
        dest = os.path.join(outdir, local)
        if os.path.exists(dest):
            print(f"have       {local}")
            continue
        print(f"fetching   {local} ...")
        try:
            urllib.request.urlretrieve(ROOT + remote, dest)
        except (urllib.error.URLError, OSError) as exc:
            # leave no truncated file behind for the next run to mistake as complete
            if os.path.exists(dest):
                os.remove(dest)
            print(f"FAILED     {local}: {exc}", file=sys.stderr)
            print(f"           tried {ROOT + remote}", file=sys.stderr)
            print("           the mirror is public and needs no credentials; check "
                  "network access and retry", file=sys.stderr)
            return 1
        print(f"           {os.path.getsize(dest):,} bytes")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "."))
