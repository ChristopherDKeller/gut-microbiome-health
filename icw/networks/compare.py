"""Compare the networks of both methods: how similar are networks of healthy people?

The similarity between two control groups is the noise at the size of the case
group. A case network only differs if it is less similar than that (D7, D14).

Metrics, calculated from the edge weights of all feature pairs (no edge = 0):
    Pearson (primary)  do the same pairs have strong / weak edges?
    RMSD               average size of the differences. Not comparable between the
                       methods, their weights are on different scales

Input:  results/icw/<cohort>/<level>/{correlation,spiec_easi}/edges.tsv
        (icw/networks/correlation.py, icw/networks/spiec_easi.R; a missing method is skipped)
Output: results/icw/<cohort>/<level>/comparison.txt, also printed
Run:    python icw/networks/compare.py --cohort depression --level asv
"""

import argparse
from itertools import combinations

import numpy as np
import pandas as pd

from icw.network_input import NETWORK_DIR
from shared.paths import ICW_RESULTS

METHODS = ["correlation", "spiec_easi"]


# ============================================================
# Metrics (a, b = edge weights of two networks)
# ============================================================

def pearson(a, b):
    return np.corrcoef(a, b)[0, 1]


def rmsd(a, b):
    return np.sqrt(np.mean((a - b) ** 2))


METRICS = {"Pearson": pearson, "RMSD": rmsd}


# ============================================================
# Comparison
# ============================================================

def load_networks(path, features):
    """Edge weights of every network as a vector over all feature pairs (no edge = 0)."""
    edges = pd.read_csv(path, sep="\t")
    position = {feature: i for i, feature in enumerate(features)}
    networks = {}
    for name, e in edges.groupby("network"):
        matrix = np.zeros((len(features), len(features)))
        i, j = e["from"].map(position).values, e["to"].map(position).values
        matrix[i, j] = matrix[j, i] = e["weight"].values
        networks[name] = matrix[np.triu_indices(len(features), k=1)]
    return networks


def describe(values, digits=3):
    return f"{np.mean(values):.{digits}f} ({np.min(values):.{digits}f} - {np.max(values):.{digits}f})"


def compare(networks):
    """Text lines with all comparisons of one method."""
    groups = [networks[name] for name in sorted(networks) if name.startswith("group_")]
    full, shuffled = networks.get("all_controls"), networks.get("shuffled")
    lines = [f"edges per group: {describe([np.count_nonzero(g) for g in groups], 0)}"] if groups else []
    if full is not None:
        lines.append(f"edges in all_controls: {np.count_nonzero(full)}")

    rows = []
    for name, metric in METRICS.items():
        row = {"": name}
        if len(groups) > 1:
            row["group vs. group"] = describe([metric(a, b) for a, b in combinations(groups, 2)])
        if groups and full is not None:
            row["group vs. all controls"] = describe([metric(g, full) for g in groups])
        rows.append(row)
    lines += [pd.DataFrame(rows).to_string(index=False)]

    if full is not None and shuffled is not None:
        lines.append(f"Pearson, all controls vs. shuffled controls: {pearson(full, shuffled):.3f} "
                     f"({np.count_nonzero(shuffled)} edges in the shuffled network)")
    return lines


def main(cohort, level):
    features = pd.read_csv(NETWORK_DIR / cohort / level / "features.tsv", sep="\t")["feature_id"].tolist()
    out = ICW_RESULTS / cohort / level
    lines = [f"{cohort} / {level}: {len(features)} features, mean (min - max)"]
    for method in METHODS:
        path = out / method / "edges.tsv"
        lines += ["", f"=== {method} ==="]
        lines += compare(load_networks(path, features)) if path.exists() else ["not built yet"]

    text = "\n".join(lines)
    print(text)
    (out / "comparison.txt").write_text(text + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", default="depression")
    parser.add_argument("--level", choices=["asv", "genus"], default="asv")
    args = parser.parse_args()
    main(args.cohort, args.level)
