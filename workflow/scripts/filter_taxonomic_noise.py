#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

input_file = Path("00_metadata/bacillus_metadata_candidate_discovery.tsv")
output_file = Path("00_metadata/bacillus_metadata_candidate_filtered.tsv")

exclude_taxa = [
    "bacillus anthracis",
    "bacillus cereus",
    "bacillus thuringiensis",
    "bacillus cytotoxicus",
    "bacillus weihenstephanensis",
    "bacillus mycoides",
    "bacillus pseudomycoides",
    "bacillus toyonensis",
]

df = pd.read_csv(input_file, sep="\t", dtype=str).fillna("")

df["organism_lower"] = df["organism_name"].str.lower()

mask = ~df["organism_lower"].apply(
    lambda x: any(t in x for t in exclude_taxa)
)

filtered = df[mask].copy()

filtered.to_csv(output_file, sep="\t", index=False)

print("Original:", len(df))
print("Filtered:", len(filtered))
print("Removed:", len(df) - len(filtered))

print("\nCandidate classes:")
print(filtered["candidate_class"].value_counts(dropna=False).to_string())
