#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

input_file = Path("00_metadata/saline_candidate_manual_review.tsv")
output_file = Path("00_metadata/saline_candidate_cleaned.tsv")

exclude_noise_terms = [
    "sponge",
    "oyster",
    "coral",
    "fish",
    "shrimp",
    "crab",
    "mollusk",
    "phycosphere",
    "algae",
    "dysidea",
    "geodia",
    "animal",
    "petroleum",
    "offshore oil",
]

df = pd.read_csv(input_file, sep="\t", dtype=str).fillna("")

combined = (
    df["host"].astype(str).str.lower() + " " +
    df["metadata_text"].astype(str).str.lower()
)

mask = ~combined.apply(
    lambda x: any(term in x for term in exclude_noise_terms)
)

cleaned = df[mask].copy()

cleaned.to_csv(output_file, sep="\t", index=False)

print("Before:", len(df))
print("After:", len(cleaned))
print("Removed:", len(df) - len(cleaned))

print("\nBy salinity tier:")
print(cleaned["salinity_tier"].value_counts().to_string())
