#!/usr/bin/env python3

import pandas as pd

files = {
    "saline": "00_metadata/saline_preqc_species.tsv",
    "non_saline": "00_metadata/non_saline_preqc_species.tsv",
}

for label, infile in files.items():
    df = pd.read_csv(infile, sep="\t", dtype=str).fillna("")

    filtered = df[
        df["species_clean"].str.lower() != "bacillus sp."
    ].copy()

    outfile = f"00_metadata/{label}_defined_species.tsv"
    filtered.to_csv(outfile, sep="\t", index=False)

    print(f"\n{label.upper()}")
    print("Before:", len(df))
    print("After:", len(filtered))
    print("Removed ambiguous:", len(df) - len(filtered))
    print("Unique species:", filtered["species_clean"].nunique())
