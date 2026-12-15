"""Do cases and controls differ in anything but the disease? (docs/decisions.md D15)

Compares read depth, age, sex, BMI, country and collection year of the people in the
network input (one sample per person). Uses no network or abundance data.

SMD = standardized mean difference: difference of the two groups in standard
deviations. Independent of group size, unlike a p-value. Common rule of thumb:
|SMD| > 0.1 is a relevant imbalance.

Columns: all controls (the all_controls network), the control groups together
(systematic imbalance left after matching) and the worst single group. Two random
groups of ~160 people differ by ~0.1 SMD by chance, so single groups vary more.
Year and age filters come from the cohort's "balance" settings (icw/cohorts.py,
procedure: D16) and are applied in network_input.py.

Needs:  icw/network_input.py
Run:    python icw/check_balance.py --cohort depression --level asv
Output: console
"""

import argparse

import duckdb
import numpy as np
import pandas as pd

from icw.network_input import NETWORK_DIR
from shared.cohorts import TABLE_NAME, normalize_value, parse_collection_time
from shared.features.process import OUT_SAMPLES
from shared.paths import DB_PATH

COLUMNS = ["sample_name", "sex", "host_age", "host_body_mass_index", "geo_loc_name", "collection_timestamp"]

# Plausible values; everything else counts as missing
AGE_RANGE = (0, 120)
BMI_RANGE = (10, 70)
YEAR_RANGE = (2012, 2026)


def numeric(column, valid_range):
    values = pd.to_numeric(column, errors="coerce")
    return values.where(values.between(*valid_range))


def share(condition, known):
    """1 / 0 per person, missing if unknown."""
    return condition.astype(float).where(known)


def load_variables(samples):
    """One column per variable. samples: sample_name, group."""
    depth = pd.read_csv(OUT_SAMPLES, sep="\t", dtype={"sample_name": str})[["sample_name", "reads"]]
    with duckdb.connect(str(DB_PATH), read_only=True) as con:
        metadata = con.execute(f"SELECT {', '.join(COLUMNS)} FROM {TABLE_NAME}").df()
    data = samples[["sample_name", "group"]].merge(depth, on="sample_name").merge(
        metadata, on="sample_name", how="left")
    sex = data["sex"].map(normalize_value)
    country = data["geo_loc_name"].map(normalize_value).str.split(":").str[0].str.strip()
    year = parse_collection_time(data["collection_timestamp"]).dt.year
    year = year.where(year.between(*YEAR_RANGE))
    return data["group"], pd.DataFrame({
        "reads (log10)": np.log10(data["reads"]),
        "age": numeric(data["host_age"], AGE_RANGE),
        "BMI": numeric(data["host_body_mass_index"], BMI_RANGE),
        "female": share(sex == "female", sex.notna()),
        "country: USA": share(country.isin(["us", "usa"]), country.notna()),
        "country: UK": share(country.isin(["gb", "uk", "united kingdom"]), country.notna()),
        "collection year": year,
    })


def smd(case, control):
    sd = np.sqrt((case.var() + control.var()) / 2)
    return (case.mean() - control.mean()) / sd if sd > 0 else np.nan


def balance_table(samples, variables):
    group = samples["group"].values
    in_group = samples["control_group"].fillna("").values
    numbers = sorted(set(in_group) - {""}, key=int)
    rows = []
    for name, values in variables.items():
        case, control = values[group == "case"], values[group == "control"]
        grouped = values[in_group != ""]
        rows.append({"variable": name, "case": case.mean(), "control": control.mean(),
                     "SMD all controls": smd(case, control),
                     "SMD groups together": smd(case, grouped),
                     "worst group |SMD|": max(abs(smd(case, values[in_group == n])) for n in numbers),
                     "missing case": case.isna().mean(), "missing control": control.isna().mean()})
    return pd.DataFrame(rows), len(numbers)


def main(cohort, level):
    samples = pd.read_csv(NETWORK_DIR / cohort / level / "samples.tsv", sep="\t", dtype=str)
    _, variables = load_variables(samples)
    table, n_groups = balance_table(samples, variables)
    print(f"{cohort}: {(samples['group'] == 'case').sum()} cases, "
          f"{(samples['group'] == 'control').sum():,} controls, {n_groups} control groups")
    print("Means (shares for yes/no variables), |SMD| > 0.1 = relevant imbalance\n")
    print(table.to_string(index=False, float_format=lambda x: f"{x:.2f}"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", default="depression")
    parser.add_argument("--level", choices=["asv", "genus"], default="asv",
                        help="network input to use; both levels contain the same people")
    args = parser.parse_args()
    main(args.cohort, args.level)
