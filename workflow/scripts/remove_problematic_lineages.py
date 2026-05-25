#!/usr/bin/env python3

import pandas as pd

files = {
    "saline": "00_metadata/saline_defined_species.tsv",
    "non_saline": "00_metadata/non_saline_defined_species.tsv",
}

exclude_species = {
    "Bacillus paranthracis",
    "Bacillus paramycoides",
    "Bacillus wiedmannii",
    "Bacillus infantis",
    "Bacillus tropicus",
}

for label, infile in files.items():
    df = pd.read_csv(infile, sep="\t", dtype=str).fillna("")

    filtered = df[
        ~df["species_clean"].isin(exclude_species)
    ].copy()

    outfile = f"00_metadata/{label}_final_candidate_pool.tsv"
    filtered.to_csv(outfile, sep="\t", index=False)

    print(f"\n{label.upper()}")
    print("Before:", len(df))
    print("After:", len(filtered))
    print("Removed:", len(df) - len(filtered))
    print("Unique species:", filtered["species_clean"].nunique())
