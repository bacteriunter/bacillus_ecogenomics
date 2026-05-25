#!/usr/bin/env python3

import pandas as pd

SEED = 42

sal = pd.read_csv(
    "00_metadata/saline_final_candidate_pool.tsv",
    sep="\t",
    dtype=str
).fillna("")

non = pd.read_csv(
    "00_metadata/non_saline_final_candidate_pool.tsv",
    sep="\t",
    dtype=str
).fillna("")

robust = pd.read_csv(
    "00_metadata/shared_species_robust.tsv",
    sep="\t",
    dtype=str
).fillna("")

robust["matched_n_per_group_cap5"] = pd.to_numeric(
    robust["matched_n_per_group_cap5"]
)

selected_sal = []
selected_non = []

for _, row in robust.iterrows():
    species = row["species_clean"]
    n = row["matched_n_per_group_cap5"]

    sal_subset = sal[sal["species_clean"] == species].sample(
        n=n,
        random_state=SEED
    )

    non_subset = non[non["species_clean"] == species].sample(
        n=n,
        random_state=SEED
    )

    sal_subset = sal_subset.copy()
    non_subset = non_subset.copy()

    sal_subset["environment_group"] = "saline"
    non_subset["environment_group"] = "non_saline"

    selected_sal.append(sal_subset)
    selected_non.append(non_subset)

final_df = pd.concat(selected_sal + selected_non, ignore_index=True)

final_df.to_csv(
    "00_metadata/final_matched_dataset.tsv",
    sep="\t",
    index=False
)

print("Final genomes:", len(final_df))
print("\nBy environment:")
print(final_df["environment_group"].value_counts().to_string())

print("\nBy species:")
print(final_df.groupby(["species_clean", "environment_group"]).size())
