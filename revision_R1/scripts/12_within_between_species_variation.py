#!/usr/bin/env python3

from pathlib import Path
from itertools import combinations

import numpy as np
import pandas as pd

# Input files
META = Path(
    "06_statistics/metadata/final_analysis_metadata.tsv"
)

DIST = Path(
    "06_statistics/pangenome_structure/jaccard_distance_matrix.tsv"
)

OUT = Path("revision_R1/results")
OUT.mkdir(parents=True, exist_ok=True)

# Load metadata
meta = pd.read_csv(META, sep="\t", dtype=str)

assert len(meta) == 112
assert meta["accession"].is_unique
assert meta["species_clean"].nunique() == 12

species_map = meta.set_index(
    "accession"
)["species_clean"].to_dict()

# Load original Jaccard distance matrix
dist = pd.read_csv(
    DIST,
    sep="\t",
    index_col=0
)

assert dist.shape == (112, 112)
assert dist.index.is_unique
assert dist.columns.is_unique

assert set(dist.index) == set(meta["accession"])
assert set(dist.columns) == set(meta["accession"])

accessions = meta["accession"].tolist()

dist = dist.loc[accessions, accessions]

values = dist.to_numpy(dtype=float)

assert np.isfinite(values).all()
assert np.allclose(values, values.T)
assert np.allclose(np.diag(values), 0)
assert np.all(values >= 0)
assert np.all(values <= 1)

# Extract unique genome pairs
rows = []

for a, b in combinations(accessions, 2):

    species_a = species_map[a]
    species_b = species_map[b]

    comparison = (
        "Within species"
        if species_a == species_b
        else "Between species"
    )

    species_1, species_2 = sorted(
        [species_a, species_b]
    )

    distance = float(dist.loc[a, b])

    rows.append({
        "accession_1": a,
        "accession_2": b,
        "species_1": species_1,
        "species_2": species_2,
        "comparison": comparison,
        "jaccard_distance": distance,
        "jaccard_similarity": 1 - distance
    })

pairs = pd.DataFrame(rows)

assert len(pairs) == 6216

assert (
    pairs["comparison"] == "Within species"
).sum() == 476

assert (
    pairs["comparison"] == "Between species"
).sum() == 5740

# Save individual pairwise comparisons
pairs.to_csv(
    OUT / "12_pairwise_jaccard_distances.tsv",
    sep="\t",
    index=False,
    float_format="%.8f"
)

# Descriptive statistics
def summarize(values):

    return {
        "n_pairs": len(values),
        "mean": values.mean(),
        "SD": values.std(ddof=1),
        "median": values.median(),
        "Q1": values.quantile(0.25),
        "Q3": values.quantile(0.75),
        "minimum": values.min(),
        "maximum": values.max()
    }

# Global within- and between-species comparison
global_rows = []

for comparison, group in pairs.groupby("comparison"):

    global_rows.append({
        "comparison": comparison,
        **summarize(group["jaccard_distance"])
    })

global_summary = pd.DataFrame(global_rows)

global_summary.to_csv(
    OUT / "12_within_between_global.tsv",
    sep="\t",
    index=False,
    float_format="%.8f"
)

# Within-species variation
within = pairs[
    pairs["comparison"] == "Within species"
]

within_rows = []

for species, group in within.groupby("species_1"):

    n_genomes = (
        meta["species_clean"] == species
    ).sum()

    within_rows.append({
        "species": species,
        "n_genomes": n_genomes,
        **summarize(group["jaccard_distance"])
    })

within_summary = pd.DataFrame(within_rows)

assert len(within_summary) == 12

within_summary.to_csv(
    OUT / "12_within_species_statistics.tsv",
    sep="\t",
    index=False,
    float_format="%.8f"
)

# Between-species variation
between = pairs[
    pairs["comparison"] == "Between species"
]

between_rows = []

for (sp1, sp2), group in between.groupby(
    ["species_1", "species_2"]
):

    between_rows.append({
        "species_1": sp1,
        "species_2": sp2,
        **summarize(group["jaccard_distance"])
    })

between_summary = pd.DataFrame(between_rows)

assert len(between_summary) == 66

between_summary.to_csv(
    OUT / "12_between_species_statistics.tsv",
    sep="\t",
    index=False,
    float_format="%.8f"
)

# Species-level mean distance matrix
species = sorted(meta["species_clean"].unique())

species_matrix = pd.DataFrame(
    np.nan,
    index=species,
    columns=species
)

# Diagonal: mean within-species distance
for row in within_summary.itertuples(index=False):

    species_matrix.loc[
        row.species, row.species
    ] = row.mean

# Off-diagonal: mean between-species distance
for row in between_summary.itertuples(index=False):

    species_matrix.loc[
        row.species_1, row.species_2
    ] = row.mean

    species_matrix.loc[
        row.species_2, row.species_1
    ] = row.mean

species_matrix.to_csv(
    OUT / "12_species_mean_jaccard_matrix.tsv",
    sep="\t",
    float_format="%.8f",
    index_label="species"
)

# Descriptive comparison of global distances
within_mean = within["jaccard_distance"].mean()
between_mean = between["jaccard_distance"].mean()

print("\n=== GLOBAL WITHIN-BETWEEN COMPARISON ===")

print(
    global_summary.round(6).to_string(index=False)
)

print(
    "\nAbsolute difference in mean distance:",
    round(between_mean - within_mean, 6)
)

if within_mean > 0:

    print(
        "Between/within mean distance ratio:",
        round(between_mean / within_mean, 6)
    )

# Within-species results
print("\n=== WITHIN-SPECIES STATISTICS ===")

print(
    within_summary.round(6).to_string(index=False)
)

# Between-species results
print("\n=== FIVE LOWEST BETWEEN-SPECIES DISTANCES ===")

print(
    between_summary.nsmallest(5, "mean")
    .round(6)
    .to_string(index=False)
)

print("\n=== FIVE HIGHEST BETWEEN-SPECIES DISTANCES ===")

print(
    between_summary.nlargest(5, "mean")
    .round(6)
    .to_string(index=False)
)

# Species-level matrix
print("\n=== SPECIES MEAN JACCARD DISTANCE MATRIX ===")

short_matrix = species_matrix.copy()

short_matrix.index = [
    s.replace("Bacillus ", "B. ")
    for s in short_matrix.index
]

short_matrix.columns = [
    s.replace("Bacillus ", "B. ")
    for s in short_matrix.columns
]

print(short_matrix.round(4).to_string())

# Final summary
print("\n=== FINAL SUMMARY ===")
print("Genomes:", len(meta))
print("Species:", len(species))
print("Total genome pairs:", len(pairs))
print("Within-species pairs:", len(within))
print("Between-species pairs:", len(between))
print("Unique species pairs:", len(between_summary))
print("Output directory:", OUT)

