"""Compare the case network with the control network, against a baseline (D17).

Main comparison: cases vs. all controls, one value per metric.
Baseline: each control group vs. the rest of the controls (no shared people). The
groups have the cases' size and sex ratio, so the baseline shows how different a
group like the cases, but without the disease, is from the controls. The case
network only appears different if it lies outside the baseline values. Reported
descriptively (position among the baseline values, distance in baseline SDs), no
p-value. Its reference has ~1 group more people than the rest networks, which
raises its similarity by ~+0.002 (conservative; D17).
Also reported: all controls vs. shuffled controls (negative control).

Metrics, calculated from the edge weights of all feature pairs (no edge = 0):
    Pearson (primary)  do the same pairs have strong / weak edges?
    RMSD               average size of the differences. Not comparable between the
                       methods, their weights are on different scales

Input:  results/icw/<cohort>/<level>/correlation/edges.tsv      (icw/networks/correlation.py)
        results/icw/<cohort>/<level>/spiec_easi/<network>.edges.tsv (icw/networks/spiec_easi.R)
        A missing method is skipped.
Output: results/icw/<cohort>/<level>/comparison.txt, also printed
Run:    python icw/networks/compare.py --cohort depression --level asv
"""

import argparse
import numpy as np
import pandas as pd

from icw.network_input import NETWORK_DIR
from icw.networks.correlation import control_groups, read_samples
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

def read_edges(folder, valid_names):
    """Edges of every network of one method: {network: DataFrame(from, to, weight)}.

    Only networks in valid_names are read, so files left over from a run with more
    control groups are ignored. A network without edges is kept (all weights 0).
    """
    if (folder / "edges.tsv").exists():  # correlation: all networks in one file
        edges = pd.read_csv(folder / "edges.tsv", sep="\t")
        return {name: e for name, e in edges.groupby("network") if name in valid_names}
    return {f.name.removesuffix(".edges.tsv"): pd.read_csv(f, sep="\t")  # SPIEC-EASI: one file each
            for f in sorted(folder.glob("*.edges.tsv"))
            if f.name.removesuffix(".edges.tsv") in valid_names}


def to_vectors(edges, features):
    """Edge weights of every network as a vector over all feature pairs (no edge = 0)."""
    position = {feature: i for i, feature in enumerate(features)}
    networks = {}
    for name, e in edges.items():
        matrix = np.zeros((len(features), len(features)))
        i, j = e["from"].map(position).values, e["to"].map(position).values
        matrix[i, j] = matrix[j, i] = e["weight"].values
        networks[name] = matrix[np.triu_indices(len(features), k=1)]
    return networks


def describe(values, digits=3):
    return f"{np.mean(values):.{digits}f} ({np.min(values):.{digits}f} - {np.max(values):.{digits}f})"


def baseline_lines(name, metric, networks, numbers):
    """Baseline values and the case value of one metric, with the case's position."""
    baseline = np.array([metric(networks[f"group_{n}"], networks[f"rest_{n}"]) for n in numbers])
    case = metric(networks["case"], networks["all_controls"])
    # Pearson: lower = more different; RMSD: higher = more different
    more_different = baseline > case if name == "Pearson" else baseline < case
    sd = baseline.std(ddof=1)
    return [f"{name:8s} baseline {describe(baseline)}, sd {sd:.3f} | case {case:.3f} | "
            f"more different than {more_different.sum()} of {len(baseline)} control groups, "
            f"{(case - baseline.mean()) / sd:+.1f} baseline SDs from the mean"]


def compare(networks):
    """Text lines with all comparisons of one method."""
    numbers = sorted(name.removeprefix("group_") for name in networks if name.startswith("group_"))
    groups = [networks[f"group_{n}"] for n in numbers]
    full, shuffled = networks.get("all_controls"), networks.get("shuffled")
    lines = [f"edges per group: {describe([np.count_nonzero(g) for g in groups], 0)}"] if groups else []
    for name in ["all_controls", "case"]:
        if name in networks:
            lines.append(f"edges in {name}: {np.count_nonzero(networks[name])}")

    complete = numbers and all(f"rest_{n}" in networks for n in numbers) and \
        "case" in networks and full is not None
    lines.append("")
    if complete:
        lines.append("Case vs. all controls, against the baseline (group vs. rest of the controls):")
        for name, metric in METRICS.items():
            lines += baseline_lines(name, metric, networks, numbers)
    else:
        lines.append("Case comparison: case, all_controls or rest networks not built yet")

    if full is not None and shuffled is not None:
        lines.append(f"\nPearson, all controls vs. shuffled controls: {pearson(full, shuffled):.3f} "
                     f"({np.count_nonzero(shuffled)} edges in the shuffled network)")
    return lines


def main(cohort, level):
    features = pd.read_csv(NETWORK_DIR / cohort / level / "features.tsv", sep="\t")["feature_id"].tolist()
    groups = control_groups(read_samples(cohort, level))
    valid_names = {"all_controls", "shuffled", "case"} | {
        f"{kind}_{i:02d}" for i in range(1, len(groups) + 1) for kind in ("group", "rest")}
    out = ICW_RESULTS / cohort / level
    lines = [f"{cohort} / {level}: {len(features)} features, mean (min - max)"]
    for method in METHODS:
        edges = read_edges(out / method, valid_names)
        lines += ["", f"=== {method} ==="]
        lines += compare(to_vectors(edges, features)) if edges else ["not built yet"]

    text = "\n".join(lines)
    print(text)
    (out / "comparison.txt").write_text(text + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", default="depression")
    parser.add_argument("--level", choices=["asv", "genus"], default="asv")
    args = parser.parse_args()
    main(args.cohort, args.level)
