"""Assign Greengenes2 taxonomy to the processed ASVs by exact sequence lookup.

Step 3 of the feature pipeline (fetch -> process -> taxonomy). Decisions D5.

Greengenes2 placed ~20 million Qiita V4 ASVs into its genome-based phylogeny
(DEPP) and publishes the resulting taxonomy per ASV sequence
(GG2 release README, http://ftp.microbio.me/greengenes_release/2022.10/00README).
Our ASVs are Qiita V4 Deblur ASVs, so most of them are in that file and can be
looked up exactly: no classifier, no QIIME 2 plugin. ASVs not in GG2 stay
unassigned (2026-11-25: 4.6% of ASVs, 0.03% of reads).

Input:  data/features/asv_counts.biom                      (process.py)
        data/raw/reference/greengenes2_2022.10/2022.10.taxonomy.asv.tsv.gz
            (downloaded if missing; download_info.json records URL and date)
Output: data/features/taxonomy.tsv
            sequence, taxon (full GG2 string), confidence,
            domain, phylum, class, order, family, genus, species
            ("" = unnamed at that rank; ASVs not in GG2 are missing)

Run:  python shared/features/taxonomy.py
"""

import gzip
import json
import urllib.request
from datetime import datetime, timezone

import biom
import numpy as np
import pandas as pd

from shared.features.process import OUT_TABLE
from shared.paths import FEATURES_DIR, GG2_DIR, GG2_RELEASE

FILENAME = f"{GG2_RELEASE}.taxonomy.asv.tsv.gz"
URL = f"http://ftp.microbio.me/greengenes_release/{GG2_RELEASE}/{FILENAME}"
GG2_PATH = GG2_DIR / FILENAME
OUT_TAXONOMY = FEATURES_DIR / "taxonomy.tsv"
RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]


def download():
    if GG2_PATH.exists():
        return
    GG2_DIR.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {URL} (~190 MB)")
    tmp = GG2_PATH.with_suffix(".tmp")
    urllib.request.urlretrieve(URL, tmp)
    tmp.rename(GG2_PATH)
    (GG2_DIR / "download_info.json").write_text(json.dumps({
        "url": URL,
        "downloaded_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }, indent=2))


def lookup(sequences: set[str]) -> pd.DataFrame:
    """Stream the GG2 file and keep only rows whose ID is one of our ASVs."""
    rows = []
    with gzip.open(GG2_PATH, "rt") as f:
        next(f)  # header: Feature ID, Taxon, Confidence
        for line in f:
            feature_id, taxon, confidence = line.rstrip("\n").split("\t")
            if feature_id in sequences:
                rows.append((feature_id, taxon, confidence))
    return pd.DataFrame(rows, columns=["sequence", "taxon", "confidence"])


if __name__ == "__main__":
    download()

    table = biom.load_table(str(OUT_TABLE))
    sequences = table.ids(axis="observation")
    reads = pd.Series(np.asarray(table.matrix_data.sum(axis=1)).ravel(), index=sequences)

    taxonomy = lookup(set(sequences))
    split = taxonomy["taxon"].str.split("; ", expand=True)
    split.columns = RANKS
    for rank in RANKS:  # "g__" -> "" (unnamed at that rank)
        taxonomy[rank] = split[rank].str.replace(r"^[a-z]__", "", regex=True)

    FEATURES_DIR.mkdir(parents=True, exist_ok=True)
    taxonomy.to_csv(OUT_TAXONOMY, sep="\t", index=False)

    matched = reads.index.isin(taxonomy["sequence"])
    print(f"ASVs in GG2: {matched.sum():,} of {len(reads):,} ({matched.mean():.1%}), "
          f"{reads[matched].sum() / reads.sum():.2%} of reads")
    named_reads = reads[taxonomy["sequence"]].values
    for rank in ["phylum", "family", "genus", "species"]:
        named = (taxonomy[rank] != "").values
        print(f"  reads named at {rank:<8} {named_reads[named].sum() / reads.sum():.1%}")
    print(f"Saved {OUT_TAXONOMY}")
