"""ICW cohorts: disease cases vs. controls for network comparison.

Output: data/cohorts/icw/<name>.tsv  (sample_name, host_subject_id, group)
        results/icw/<name>/cohort_summary.tsv
Run:    python icw/cohorts.py --cohort depression   (without --cohort: all cohorts)
"""

import argparse

import pandas as pd

from shared.cohorts import (
    FECAL,
    MISSING_VALUES,
    NO_CONDITION,
    NO_RECENT_ANTIBIOTICS,
    any_of,
    assign_groups,
    load_metadata,
    no_other_conditions,
    save_cohort,
)
from shared.paths import ICW_RESULTS


# ============================================================
# Cohort definitions
# ============================================================
# Each cohort has:
#   base     criteria for everyone (fecal, no other conditions, ...)
#   groups   case and control criteria
#   balance  filters applied in icw/network_input.py so that cases and controls
#            differ in as little as possible besides the disease (procedure: D16).
#            Required for every cohort; set a filter to None to switch it off.
#              min_year   only samples collected in or after this year
#              min_age    only people at least this old (host_age)
#              match_sex  every control group gets the cases' numbers of women,
#                         men and unknown sex

COHORTS = {
    # Depression (D15). Three survey versions:
    #   2013-2016  depression_bipolar_schizophrenia: one answer for three illnesses,
    #              so diagnosed people are neither case nor control (base filter)
    #   2016-      mental_illness (Yes/No) + mental_illness_type_depression (true/false)
    #   v2         mental_illness_v2 + mental_illness_type_v2_depression (Microsetta)
    # "false" alone is not a control: it is also the default for people who never
    # answered, so controls need an explicit "no".
    "depression": {
        "base": FECAL
        + no_other_conditions(exclude=["mental_illness_type_depression",
                                       "mental_illness_type_v2_depression"])
        + NO_RECENT_ANTIBIOTICS,
        "groups": {
            "case": [any_of(
                [("mental_illness_type_depression", ["true"])],
                [("mental_illness_type_v2_depression", ["true"])],
            )],
            "control": [
                any_of(
                    [("mental_illness", ["No"])],
                    [("mental_illness_v2", ["No, I do not have this condition"])],
                    [("depression_bipolar_schizophrenia", [NO_CONDITION])],
                ),
                ("mental_illness_type_depression", ["false"] + MISSING_VALUES),
                ("mental_illness_type_v2_depression", ["false"] + MISSING_VALUES),
            ],
        },
        "balance": {
            # The depression question was added in Dec 2015: no cases before 2016,
            # older controls would differ in survey era and sequencing batch (D15)
            "min_year": 2016,
            # Apart from one 5-year-old, the youngest cases are 18.2-19.8 years old (D15)
            "min_age": 18,
            # 60% women among cases vs. 47% among controls (D15)
            "match_sex": True,
        },
    },
}


# ============================================================
# Build cohorts
# ============================================================

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", choices=list(COHORTS), help="build only this cohort")
    args = parser.parse_args()

    metadata = load_metadata()
    print(f"Metadata loaded: {len(metadata):,} samples")

    for name in [args.cohort] if args.cohort else COHORTS:
        definition = COHORTS[name]
        groups = assign_groups(metadata, definition["groups"], definition["base"])
        # A person with a case sample is never a control (other samples dropped)
        case_people = set(metadata.loc[groups == "case", "host_subject_id"].dropna())
        groups[(groups != "case") & metadata["host_subject_id"].isin(case_people)] = "case_person_other_sample"
        cohort = metadata.assign(group=groups)
        cohort = cohort.loc[cohort["group"].isin(definition["groups"].keys())]

        path = save_cohort(cohort, "icw", name)
        print(f"\n{name}: {path}")

        summary_rows = []
        counts = groups.value_counts()
        for group, n in counts.items():
            summary_rows.append({
                "cohort": name,
                "group": group,
                "n_samples": int(n),
                "n_subjects": int(metadata.loc[groups == group, "host_subject_id"].nunique()),
            })

        summary = pd.DataFrame(summary_rows)
        out = ICW_RESULTS / name
        out.mkdir(parents=True, exist_ok=True)
        summary.to_csv(out / "cohort_summary.tsv", sep="\t", index=False)
        print(summary.to_string(index=False))
