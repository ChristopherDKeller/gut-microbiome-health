"""Do cases and controls differ in anything but the disease? (D15-D17)

Compares read depth, age, sex, BMI, country and collection year of the people in
samples.tsv, i.e. after all filters of icw/network_input.py (year, age, one sample
per person). Uses no network or abundance data.

SMD = standardized mean difference: difference in standard deviations; rule of
thumb: |SMD| > 0.1 is a relevant imbalance. Two columns:
    SMD all controls    cases vs. all controls: the difference in the main comparison
    SMD control groups  cases vs. the control groups together: the part the baseline
                        does not account for (D17). Only these differences can explain
                        a case result instead of the disease.
Variables with more than 5% missing values are listed below the table.

Needs:  icw/network_input.py
Run:    python icw/check_balance.py --cohort depression --level asv
Output: console
"""

import argparse

import duckdb
import numpy as np
import pandas as pd

from icw.cohorts import COHORTS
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
    in_group = samples["control_group"].fillna("").values != ""
    rows, missing = [], []
    for name, values in variables.items():
        case, control = values[group == "case"], values[group == "control"]
        rows.append({"variable": name, "cases": case.mean(), "controls": control.mean(),
                     "SMD all controls": smd(case, control),
                     "SMD control groups": smd(case, values[in_group])})
        share = max(case.isna().mean(), control.isna().mean())
        if share > 0.05:
            missing.append(f"{name}: {case.isna().mean():.0%} of cases, {control.isna().mean():.0%} of controls missing")
    return pd.DataFrame(rows), missing


def main(cohort, level):
    samples = pd.read_csv(NETWORK_DIR / cohort / level / "samples.tsv", sep="\t", dtype=str)
    _, variables = load_variables(samples)
    table, missing = balance_table(samples, variables)
    balance = COHORTS[cohort]["balance"]
    n_groups = samples["control_group"].dropna().nunique()
    print(f"{cohort}: {(samples['group'] == 'case').sum()} cases, "
          f"{(samples['group'] == 'control').sum():,} controls, {n_groups} control groups")
    print(f"Filters: year >= {balance['min_year']}, age >= {balance['min_age']}, "
          f"control groups {'sex-matched' if balance['match_sex'] else 'not matched'}")
    print("Means (shares for yes/no variables). |SMD| > 0.1 = relevant.\n"
          "SMD control groups = imbalance not accounted for by the baseline (D17)\n")
    print(table.to_string(index=False, float_format=lambda x: f"{x:.2f}"))
    if missing:
        print("\n" + "\n".join(missing))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", default="depression")
    parser.add_argument("--level", choices=["asv", "genus"], default="asv",
                        help="network input to use; both levels contain the same people")
    args = parser.parse_args()
    main(args.cohort, args.level)
