#!/usr/bin/env python3

import pandas as pd
import re
from pathlib import Path

files = {
    "saline": "00_metadata/saline_preqc.tsv",
    "non_saline": "00_metadata/non_saline_preqc.tsv",
}

def clean_species(name):
    name = str(name)
    name = name.replace("[", "").replace("]", "")
    name = re.sub(r"\s+", " ", name).strip()

    parts = name.split()

    if len(parts) >= 2 and parts[0].lower() == "bacillus":
        return f"{parts[0]} {parts[1]}"

    return name

for label, infile in files.items():
    df = pd.read_csv(infile, sep="\t", dtype=str).fillna("")
    df["species_clean"] = df["organism_name"].apply(clean_species)

    outfile = f"00_metadata/{label}_preqc_species.tsv"
    df.to_csv(outfile, sep="\t", index=False)

    print(f"\n{label.upper()}")
    print("Rows:", len(df))
    print("Unique organism_name:", df["organism_name"].nunique())
    print("Unique species_clean:", df["species_clean"].nunique())
    print("\nTop species:")
    print(df["species_clean"].value_counts().head(15).to_string())
