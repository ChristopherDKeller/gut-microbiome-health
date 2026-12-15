"""Build the fully connected correlation networks (docs/decisions.md D14).

Edge weight = Pearson correlation of two features (ASVs or genera) across people,
on CLR-transformed counts (pseudocount 1). Every pair of features has an edge.

Networks (the same as in icw/networks/spiec_easi.R):
    all_controls  all controls
    group_01 ...  random control groups without shared people, each as large as the
                  case group (control_group in samples.tsv)
    rest_01 ...   all controls except the people of group_01 ... (baseline, D17)
    case          all cases
    shuffled      all controls, every feature shuffled between people: removes real
                  associations but keeps the zeros

Input:  data/networks/icw/<cohort>/<level>/  (icw/network_input.py)
Output: results/icw/<cohort>/<level>/correlation/edges.tsv  (network, from, to, weight)
Run:    python icw/networks/correlation.py --cohort depression --level asv
"""

import argparse

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from icw.network_input import NETWORK_DIR
from shared.paths import ICW_RESULTS

PSEUDOCOUNT = 1


def clr(counts, pseudocount=PSEUDOCOUNT):
    logs = np.log(counts + pseudocount)
    return logs - logs.mean(axis=1, keepdims=True)


def edge_weights(values, method="pearson"):
    """Correlation of every feature pair as a vector (people x features -> pairs)."""
    if method == "spearman":
        values = rankdata(values, axis=0)
    corr = np.corrcoef(values, rowvar=False)
    return corr[np.triu_indices_from(corr, k=1)]


def read_samples(cohort, level):
    return pd.read_csv(NETWORK_DIR / cohort / level / "samples.tsv", sep="\t", dtype=str,
                       keep_default_na=False)


def control_groups(samples):
    """Row numbers of the people in every control group."""
    numbers = samples["control_group"].values
    return [np.flatnonzero(numbers == g) for g in sorted(set(numbers) - {""}, key=int)]


def main(cohort, level, seed):
    samples = read_samples(cohort, level)
    counts = pd.read_csv(NETWORK_DIR / cohort / level / "counts.tsv", sep="\t",
                         dtype={"sample_name": str}).set_index("sample_name")
    counts = counts.loc[samples["sample_name"]]
    features = counts.columns.values
    is_control = (samples["group"] == "control").values
    controls = counts.values[is_control]

    networks = {"all_controls": controls}
    for i, people in enumerate(control_groups(samples), start=1):
        networks[f"group_{i:02d}"] = counts.values[people]
        rest = is_control.copy()
        rest[people] = False
        networks[f"rest_{i:02d}"] = counts.values[rest]
    networks["case"] = counts.values[(samples["group"] == "case").values]
    networks["shuffled"] = np.random.default_rng(seed).permuted(controls, axis=0)

    first, second = np.triu_indices(len(features), k=1)
    edges = pd.concat([
        pd.DataFrame({"network": name, "from": features[first], "to": features[second],
                      "weight": edge_weights(clr(x))})
        for name, x in networks.items()])

    out = ICW_RESULTS / cohort / level / "correlation"
    out.mkdir(parents=True, exist_ok=True)
    edges.to_csv(out / "edges.tsv", sep="\t", index=False)
    print(f"{len(networks)} networks with {len(first):,} edges each. Saved to {out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", default="depression")
    parser.add_argument("--level", choices=["asv", "genus"], default="asv")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    main(args.cohort, args.level, args.seed)
