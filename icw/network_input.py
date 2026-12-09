"""Build the count matrix for one ICW cohort as input for the R network scripts.

Steps:
1. Cohort samples that are in the processed ASV table (shared/features/process.py).
2. One sample per subject (random, seed 42, shared.cohorts.one_sample_per_subject):
   repeated samples of the same person are not independent observations.
   Done after step 1, so a subject is only lost if none of its samples is usable.
3. --level genus: collapse ASVs to Greengenes2 genera (shared/features/taxonomy.py).
   ASVs without a named genus (not in GG2, or "g__") are dropped and their read
   share is reported (2026-11-25: ~2.5% of reads). --level asv keeps ASVs.
4. Prevalence filter: keep a feature if it reaches the threshold in EITHER
   group (cases or controls). Both groups get the same nodes. A pooled filter
   would be dominated by the much larger control group and could drop taxa
   that are common only in cases (D13). Röttjers & Faust 2018: a prevalence
   filter is "unavoidable", but there is no guideline for the threshold (D11).

Output: data/networks/icw/<cohort>/<level>/
    counts.tsv    samples x features (raw counts; SPIEC-EASI does its own CLR)
    samples.tsv   sample_name, host_subject_id, group, control_group (1, 2, ...: random
                  groups of controls without shared people, each as large as the
                  case group; empty = in no group). Used by all scripts in
                  icw/networks/, so both methods are tested on the same people.
    features.tsv  feature_id (ASV_0001 / GEN_0001 ...), label (sequence or
                  "family; genus"), prevalence_case, prevalence_control,
                  prevalence (pooled, for sorting), reads

Run:  python icw/network_input.py --cohort depression --level asv --min-prevalence 0.3
"""

import argparse

import biom
import numpy as np
import pandas as pd
from scipy import sparse

from shared.cohorts import one_sample_per_subject
from shared.features.process import OUT_TABLE
from shared.features.taxonomy import OUT_TAXONOMY
from shared.paths import COHORT_DIR, DATA_DIR

NETWORK_DIR = DATA_DIR / "networks" / "icw"


def collapse_to_genus(matrix, sequences) -> tuple[sparse.csr_matrix, list[str]]:
    """Sum ASV rows per GG2 genus; ASVs without a named genus are dropped."""
    if not OUT_TAXONOMY.exists():
        raise SystemExit(f"{OUT_TAXONOMY} not found. Run shared/features/taxonomy.py first.")
    taxonomy = pd.read_csv(OUT_TAXONOMY, sep="\t", dtype=str, keep_default_na=False)
    taxonomy = taxonomy.loc[taxonomy["genus"] != ""]
    # Key on family + genus, so equal genus names in different families stay apart
    genus_of = dict(zip(taxonomy["sequence"], taxonomy["family"] + "; " + taxonomy["genus"]))

    labels = pd.Series([genus_of.get(s) for s in sequences])
    assigned = labels.notna().values
    codes, genera = pd.factorize(labels[assigned])
    indicator = sparse.csr_matrix(
        (np.ones(len(codes)), (codes, np.flatnonzero(assigned))),
        shape=(len(genera), len(sequences)),
    )
    return indicator @ matrix, list(genera)


def assign_control_groups(group: pd.Series, n_groups: int, seed: int) -> np.ndarray:
    """Number (1, 2, ...) of the random control group of every person, "" if in none."""
    size = (group == "case").sum()
    controls = np.random.default_rng(seed).permutation(np.flatnonzero(group == "control"))
    if n_groups * size > len(controls):
        raise SystemExit(f"{n_groups} control groups of {size} need {n_groups * size:,} controls, "
                         f"but there are only {len(controls):,}. Use --control-groups "
                         f"{len(controls) // size} or fewer.")
    numbers = np.full(len(group), "", dtype=object)
    for i in range(n_groups):
        numbers[controls[i * size:(i + 1) * size]] = str(i + 1)
    return numbers


def main(cohort_name: str, level: str, min_prevalence: float, n_groups: int, seed: int):
    cohort = pd.read_csv(COHORT_DIR / "icw" / f"{cohort_name}.tsv", sep="\t", dtype=str)
    table = biom.load_table(str(OUT_TABLE))

    n_cohort = cohort["group"].value_counts()
    cohort = cohort.loc[cohort["sample_name"].isin(set(table.ids()))]
    n_in_table = cohort["group"].value_counts()
    cohort = one_sample_per_subject(cohort, random_state=seed)
    n_one_per_subject = cohort["group"].value_counts()
    cohort["control_group"] = assign_control_groups(cohort["group"], n_groups, seed)

    table = table.filter(set(cohort["sample_name"]), inplace=False)
    table = table.sort_order(cohort["sample_name"].tolist(), axis="sample")
    total_reads = table.sum()

    # Work on the sparse matrix (features x samples); only kept features become dense
    matrix = table.matrix_data.tocsr()
    labels = list(table.ids(axis="observation"))
    if level == "genus":
        matrix, labels = collapse_to_genus(matrix, labels)
        print(f"Reads with a named genus: {matrix.sum() / total_reads:.1%}")

    present = matrix > 0
    groups = cohort["group"].values
    by_group = {g: np.asarray(present[:, groups == g].mean(axis=1)).ravel() for g in ("case", "control")}
    prevalence = np.asarray(present.mean(axis=1)).ravel()
    keep = np.flatnonzero((by_group["case"] >= min_prevalence) | (by_group["control"] >= min_prevalence))
    keep = keep[np.argsort(-prevalence[keep], kind="stable")]
    only_case = int((by_group["control"][keep] < min_prevalence).sum())
    only_control = int((by_group["case"][keep] < min_prevalence).sum())

    prefix = "ASV" if level == "asv" else "GEN"
    features = pd.DataFrame({
        "feature_id": [f"{prefix}_{i:04d}" for i in range(1, len(keep) + 1)],
        "label": [labels[i] for i in keep],
        "prevalence_case": by_group["case"][keep].round(4),
        "prevalence_control": by_group["control"][keep].round(4),
        "prevalence": prevalence[keep].round(4),
        "reads": np.asarray(matrix[keep].sum(axis=1)).ravel().astype(int),
    })
    counts = pd.DataFrame(matrix[keep].T.toarray().astype(int),
                          index=cohort["sample_name"].values, columns=features["feature_id"])

    out = NETWORK_DIR / cohort_name / level
    out.mkdir(parents=True, exist_ok=True)
    counts.to_csv(out / "counts.tsv", sep="\t", index_label="sample_name")
    cohort[["sample_name", "host_subject_id", "group", "control_group"]].to_csv(out / "samples.tsv", sep="\t", index=False)
    features.to_csv(out / "features.tsv", sep="\t", index=False)

    zeros = (counts == 0).values.mean()
    print(pd.DataFrame({"in cohort": n_cohort, "in ASV table": n_in_table,
                        "one per subject": n_one_per_subject}).to_string())
    print(f"\n{level} features with prevalence >= {min_prevalence:.0%} in either group: {len(keep)} "
          f"({features['reads'].sum() / total_reads:.1%} of the cohort's reads, {zeros:.1%} zeros)")
    print(f"  above the threshold only in cases: {only_case}, only in controls: {only_control}")
    print(f"Saved to {out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", default="depression")
    parser.add_argument("--level", choices=["asv", "genus"], default="asv")
    parser.add_argument("--min-prevalence", type=float, default=0.3)
    parser.add_argument("--control-groups", type=int, default=20,
                        help="random control groups of the case-group size without shared people")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    main(args.cohort, args.level, args.min_prevalence, args.control_groups, args.seed)
