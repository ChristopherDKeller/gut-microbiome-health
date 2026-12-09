"""Do cases and controls differ in anything but the disease? (docs/decisions.md D15)

Compares read depth, age, sex, BMI, country and collection year of the people in the
network input (one sample per person). Uses no network or abundance data.

SMD = standardized mean difference: difference of the two groups in standard
deviations. Independent of group size, unlike a p-value. Common rule of thumb:
|SMD| > 0.1 is a relevant imbalance.

Needs:  icw/network_input.py
Run:    python icw/check_balance.py --cohort depression --level asv
Output: console
"""

import argparse

import duckdb
import numpy as np
import pandas as pd

from icw.network_input import NETWORK_DIR
from shared.cohorts import TABLE_NAME, normalize_value
from shared.features.process import OUT_SAMPLES
from shared.paths import DB_PATH

COLUMNS = ["sample_name", "sex", "host_age", "host_body_mass_index", "geo_loc_name", "collection_timestamp"]

# Plausible values; everything else counts as missing
AGE_RANGE = (0, 120)
BMI_RANGE = (10, 70)
YEAR_RANGE = (2012, 2025)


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
    year = pd.to_datetime(data["collection_timestamp"], errors="coerce", format="mixed").dt.year
    year = year.where(year.between(*YEAR_RANGE))
    return data["group"], pd.DataFrame({
        "reads (log10)": np.log10(data["reads"]),
        "age": numeric(data["host_age"], AGE_RANGE),
        "under 18": share(numeric(data["host_age"], AGE_RANGE) < 18, numeric(data["host_age"], AGE_RANGE).notna()),
        "BMI": numeric(data["host_body_mass_index"], BMI_RANGE),
        "female": share(sex == "female", sex.notna()),
        "country: USA": share(country.isin(["us", "usa"]), country.notna()),
        "country: UK": share(country.isin(["gb", "uk", "united kingdom"]), country.notna()),
        "collection year": year,
        "collected before 2016": share(year < 2016, year.notna()),
    })


def balance_table(group, variables):
    rows = []
    for name, values in variables.items():
        case, control = values[group == "case"], values[group == "control"]
        sd = np.sqrt((case.var() + control.var()) / 2)
        rows.append({"variable": name, "case": case.mean(), "control": control.mean(),
                     "SMD": (case.mean() - control.mean()) / sd if sd > 0 else np.nan,
                     "missing case": case.isna().mean(), "missing control": control.isna().mean()})
    return pd.DataFrame(rows)


def main(cohort, level):
    samples = pd.read_csv(NETWORK_DIR / cohort / level / "samples.tsv", sep="\t", dtype=str)
    group, variables = load_variables(samples)
    print(f"{cohort}: {(group == 'case').sum()} cases, {(group == 'control').sum():,} controls")
    print("Means (shares for yes/no variables), |SMD| > 0.1 = relevant imbalance\n")
    print(balance_table(group, variables).to_string(index=False, float_format=lambda x: f"{x:.2f}"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", default="depression")
    parser.add_argument("--level", choices=["asv", "genus"], default="asv",
                        help="network input to use; both levels contain the same people")
    args = parser.parse_args()
    main(args.cohort, args.level)
