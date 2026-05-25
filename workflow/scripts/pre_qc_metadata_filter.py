#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

files = {
    "saline": "00_metadata/saline_candidate_cleaned.tsv",
    "non_saline": "00_metadata/non_saline_candidate_pool.tsv",
}

min_size = 3_000_000
max_size = 7_500_000

for label, infile in files.items():
    df = pd.read_csv(infile, sep="\t", dtype=str).fillna("")

    df["total_sequence_length"] = pd.to_numeric(
        df["total_sequence_length"],
        errors="coerce"
    )

    filtered = df[
        df["total_sequence_length"].between(min_size, max_size)
    ].copy()

    outfile = f"00_metadata/{label}_preqc.tsv"
    filtered.to_csv(outfile, sep="\t", index=False)

    print(f"\n{label.upper()}")
    print("Before:", len(df))
    print("After:", len(filtered))
    print("Removed:", len(df) - len(filtered))
