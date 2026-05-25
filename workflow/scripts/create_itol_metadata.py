#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

meta = pd.read_csv(
    "06_statistics/metadata/final_analysis_metadata.tsv",
    sep="\t",
    dtype=str
).fillna("")

outdir = Path("07_phylogeny/itol")
outdir.mkdir(parents=True, exist_ok=True)

# 1. Environment color strip
env_colors = {
    "saline": "#D55E00",
    "non_saline": "#0072B2"
}

with open(outdir / "itol_environment_strip.txt", "w") as f:
    f.write("DATASET_COLORSTRIP\n")
    f.write("SEPARATOR TAB\n")
    f.write("DATASET_LABEL\tEnvironment\n")
    f.write("COLOR\t#000000\n")
    f.write("STRIP_WIDTH\t30\n")
    f.write("MARGIN\t5\n")
    f.write("SHOW_INTERNAL\t0\n")
    f.write("DATA\n")
    for _, row in meta.iterrows():
        f.write(f"{row['accession']}\t{env_colors[row['environment_group']]}\t{row['environment_group']}\n")

# 2. Species color strip
species = sorted(meta["species_clean"].unique())
palette = [
    "#1b9e77", "#d95f02", "#7570b3", "#e7298a",
    "#66a61e", "#e6ab02", "#a6761d", "#666666",
    "#1f78b4", "#b2df8a", "#fb9a99", "#cab2d6"
]

species_colors = dict(zip(species, palette))

with open(outdir / "itol_species_strip.txt", "w") as f:
    f.write("DATASET_COLORSTRIP\n")
    f.write("SEPARATOR TAB\n")
    f.write("DATASET_LABEL\tSpecies\n")
    f.write("COLOR\t#000000\n")
    f.write("STRIP_WIDTH\t30\n")
    f.write("MARGIN\t5\n")
    f.write("SHOW_INTERNAL\t0\n")
    f.write("DATA\n")
    for _, row in meta.iterrows():
        f.write(f"{row['accession']}\t{species_colors[row['species_clean']]}\t{row['species_clean']}\n")

# 3. Label mapping
with open(outdir / "itol_labels.txt", "w") as f:
    f.write("LABELS\n")
    f.write("SEPARATOR TAB\n")
    f.write("DATA\n")
    for _, row in meta.iterrows():
        label = f"{row['species_clean'].replace(' ', '_')}|{row['environment_group']}|{row['accession']}"
        f.write(f"{row['accession']}\t{label}\n")

print("iTOL files written to:", outdir)
print("Files:")
for p in sorted(outdir.glob("*")):
    print(p)
