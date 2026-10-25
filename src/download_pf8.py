"""Download the MalariaGEN Pf8 files used in this analysis.

Usage:
    python src/download_pf8.py [output_dir]

All files are public and require no credentials. Note that the
``malariagen_data`` package reads from a Google Cloud bucket that returns
403 Forbidden for ordinary Google accounts, so this fetches from Sanger's
public HTTPS mirror instead.

Only the sample metadata sits under ``metadata/``; the remaining files are
at the archive root.
"""

import os
import sys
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
}


def main(outdir="."):
    os.makedirs(outdir, exist_ok=True)
    for local, remote in FILES.items():
        dest = os.path.join(outdir, local)
        if os.path.exists(dest):
            print(f"have       {local}")
            continue
        print(f"fetching   {local} ...")
        urllib.request.urlretrieve(ROOT + remote, dest)
        print(f"           {os.path.getsize(dest):,} bytes")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
