"""Support the choices for the correlation networks (docs/decisions.md D14).

Network = Pearson correlation between all pairs of features (ASVs or genera) on
CLR-transformed counts. One check per choice:
1. Prevalence threshold (30%) and Pearson or Spearman for building the network
2. Pseudocount (1): does the network change with 0.5 or 0.1?

Controls only: no case correlation is calculated. Cases are used only for their
number (group size) and for the prevalence filter ("either group", as in
icw/network_input.py).

Table 1 uses two correlations (Pearson r of the edge weights of two networks):
- "r groups": networks from two groups of controls, each as large as the case
  group and without shared people (control_group in samples.tsv); mean over all
  pairs of groups. High = the network is reproducible.
- "r shuffled": the real network vs. the network after shuffling every feature
  between people, which removes real associations but keeps its zeros. High =
  much of the network is an artifact of the zeros.

The metrics for comparing two networks, for both methods: icw/networks/compare.py

Needs: icw/network_input.py with the same --level
Run:   python icw/networks/check_choices.py --cohort depression --level asv
Output: console
"""

import argparse
from itertools import combinations

import biom
import numpy as np
import pandas as pd

from icw.network_input import collapse_to_genus
from icw.networks.compare import pearson
from icw.networks.correlation import clr, control_groups, edge_weights, read_samples
from shared.features.process import OUT_TABLE

PREVALENCES = [0.1, 0.3, 0.5]
OTHER_PSEUDOCOUNTS = [0.5, 0.1]
MIN_PREVALENCE = 0.3  # chosen values, used wherever they are not being varied


def r_between_groups(values, groups, method="pearson"):
    networks = [edge_weights(values[g], method) for g in groups]
    return np.mean([pearson(a, b) for a, b in combinations(networks, 2)])


# ============================================================
# Data
# ============================================================

def load_counts(cohort, level):
    """Counts (people x features) down to the lowest prevalence, prevalence, samples."""
    samples = read_samples(cohort, level)
    names = samples["sample_name"].tolist()
    table = biom.load_table(str(OUT_TABLE)).filter(set(names), inplace=False)
    table = table.sort_order(names, axis="sample")
    matrix = table.matrix_data.tocsr()
    if level == "genus":
        matrix, _ = collapse_to_genus(matrix, list(table.ids(axis="observation")))

    # Prevalence in the group where it is higher ("either group")
    is_case = (samples["group"] == "case").values
    present = matrix > 0
    prevalence = np.maximum(
        *(np.asarray(present[:, group].mean(axis=1)).ravel() for group in (is_case, ~is_case)))
    keep = np.flatnonzero(prevalence >= min(PREVALENCES))  # only these become dense
    return matrix[keep].T.toarray(), prevalence[keep], samples


# ============================================================
# Checks
# ============================================================

def print_table(title, rows):
    print(f"\n{title}")
    print(pd.DataFrame(rows).to_string(index=False, float_format=lambda x: f"{x:.3f}"))


def main(cohort, level, seed):
    rng = np.random.default_rng(seed)
    counts, prevalence, samples = load_counts(cohort, level)
    is_control = (samples["group"] == "control").values
    counts, samples = counts[is_control], samples[is_control]  # from here on controls only
    groups = control_groups(samples)
    print(f"{cohort} / {level}: {len(counts):,} controls, {len(groups)} groups of {len(groups[0])} "
          "without shared people")

    rows = []
    for threshold in PREVALENCES:
        kept = counts[:, prevalence >= threshold]
        values = clr(kept)
        shuffled = clr(rng.permuted(kept, axis=0))  # every feature separately
        for method in ("pearson", "spearman"):
            rows.append({"prevalence": f">= {threshold:.0%}", "features": kept.shape[1],
                         "zeros": (kept == 0).mean(), "method": method,
                         "r groups": r_between_groups(values, groups, method),
                         "r shuffled": pearson(edge_weights(shuffled, method), edge_weights(values, method))})
    print_table("1. Prevalence threshold and correlation for building the network (pseudocount 1)", rows)

    chosen = counts[:, prevalence >= MIN_PREVALENCE]
    values = clr(chosen)
    weights = edge_weights(values)
    print("\n2. Pseudocount: edge weights compared with pseudocount 1 (Pearson, prevalence >= 30%)")
    for pseudocount in OTHER_PSEUDOCOUNTS:
        other = edge_weights(clr(chosen, pseudocount))
        print(f"  {pseudocount}: r = {pearson(other, weights):.3f}, "
              f"mean absolute difference = {np.abs(other - weights).mean():.3f}, "
              f"largest = {np.abs(other - weights).max():.3f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", default="depression")
    parser.add_argument("--level", choices=["asv", "genus"], default="asv")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    main(args.cohort, args.level, args.seed)
