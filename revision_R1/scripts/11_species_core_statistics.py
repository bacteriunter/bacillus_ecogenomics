#!/usr/bin/env python3

from pathlib import Path
import numpy as np
import pandas as pd

# Input files
META = Path(
    "06_statistics/metadata/final_analysis_metadata.tsv"
)

MATRIX = Path(
    "05_pangenome/panaroo_output/gene_presence_absence.Rtab"
)

OUT = Path("revision_R1/results")
OUT.mkdir(parents=True, exist_ok=True)

# Load original metadata and Panaroo matrix
meta = pd.read_csv(META, sep="\t", dtype=str)

matrix = pd.read_csv(
    MATRIX,
    sep="\t",
    index_col=0
)

assert len(meta) == 112
assert meta["accession"].is_unique
assert meta["species_clean"].nunique() == 12
assert matrix.shape == (32222, 112)
assert matrix.index.is_unique
assert matrix.columns.is_unique
assert set(matrix.columns) == set(meta["accession"])
assert matrix.isin([0, 1]).all().all()

# Calculate pangenome fractions
def calculate_statistics(submatrix):

    n = submatrix.shape[1]

    counts = submatrix.sum(axis=1)

    # Retain clusters detected in the selected genomes
    counts = counts[counts > 0]

    prevalence = counts / n

    total = len(counts)

    core = int((prevalence >= 0.99).sum())

    soft_core = int(
        ((prevalence >= 0.95) &
         (prevalence < 0.99)).sum()
    )

    shell = int(
        ((prevalence >= 0.15) &
         (prevalence < 0.95)).sum()
    )

    cloud = int(
        ((prevalence > 0) &
         (prevalence < 0.15)).sum()
    )

    relaxed_core = int(
        (prevalence >= 0.90).sum()
    )

    universal_core = int((counts == n).sum())

    accessory = total - core

    singletons = int((counts == 1).sum())

    assert core + soft_core + shell + cloud == total

    return {
        "n_genomes": n,
        "pangenome_clusters": total,
        "core_99": core,
        "core_100": universal_core,
        "soft_core": soft_core,
        "shell": shell,
        "cloud": cloud,
        "relaxed_core_90": relaxed_core,
        "accessory_clusters": accessory,
        "singleton_clusters": singletons,
        "core_99_pct": 100 * core / total,
        "core_100_pct": 100 * universal_core / total,
        "relaxed_core_90_pct": 100 * relaxed_core / total,
        "accessory_pct": 100 * accessory / total,
        "mean_clusters_per_genome": (
            submatrix.sum(axis=0).mean()
        )
    }

# Global pangenome statistics
global_stats = calculate_statistics(matrix)

global_df = pd.DataFrame([global_stats])

global_df.to_csv(
    OUT / "11_global_core_statistics.tsv",
    sep="\t",
    index=False,
    float_format="%.6f"
)

# Species-level statistics
rows = []
frequency_rows = []

for species, group in meta.groupby("species_clean"):

    accessions = group["accession"].tolist()

    submatrix = matrix[accessions]

    stats = calculate_statistics(submatrix)

    rows.append({
        "species": species,
        **stats
    })

    # Gene cluster frequency distribution
    counts = submatrix.sum(axis=1)

    for k in range(1, len(accessions) + 1):

        frequency_rows.append({
            "species": species,
            "n_genomes": len(accessions),
            "genomes_with_cluster": k,
            "prevalence_pct": (
                100 * k / len(accessions)
            ),
            "n_gene_clusters": int(
                (counts == k).sum()
            )
        })

species_df = pd.DataFrame(rows)

species_df.to_csv(
    OUT / "11_species_core_statistics.tsv",
    sep="\t",
    index=False,
    float_format="%.6f"
)

pd.DataFrame(frequency_rows).to_csv(
    OUT / "11_species_cluster_frequency.tsv",
    sep="\t",
    index=False,
    float_format="%.6f"
)

# Global frequency distribution
global_counts = matrix.sum(axis=1)

global_frequency = pd.DataFrame({
    "genomes_with_cluster": np.arange(1, 113)
})

global_frequency["prevalence_pct"] = (
    100 * global_frequency["genomes_with_cluster"] / 112
)

global_frequency["n_gene_clusters"] = [
    int((global_counts == k).sum())
    for k in range(1, 113)
]

global_frequency.to_csv(
    OUT / "11_global_cluster_frequency.tsv",
    sep="\t",
    index=False,
    float_format="%.6f"
)

# Compare reconstructed fractions with original report
original = {
    "pangenome_clusters": 32222,
    "core_99": 46,
    "soft_core": 0,
    "shell": 11507,
    "cloud": 20669
}

print("\n=== COMPARISON WITH ORIGINAL PANAROO REPORT ===")

for key, expected in original.items():

    observed = global_stats[key]

    status = (
        "MATCH" if observed == expected
        else "DISCREPANCY"
    )

    print(
        f"{key}: original={expected}, "
        f"observed={observed}, {status}"
    )

print("\n=== GLOBAL CORE STATISTICS ===")
print(global_df.T.round(4).to_string(header=False))

print("\n=== SPECIES CORE STATISTICS ===")

columns = [
    "species",
    "n_genomes",
    "pangenome_clusters",
    "core_99",
    "core_100",
    "soft_core",
    "shell",
    "cloud",
    "relaxed_core_90",
    "core_99_pct"
]

print(
    species_df[columns]
    .round(4)
    .to_string(index=False)
)

print("\n=== HIGH-PREVALENCE GLOBAL CLUSTERS ===")

print(
    global_frequency[
        global_frequency["prevalence_pct"] >= 90
    ].round(4).to_string(index=False)
)

print("\n=== FINAL SUMMARY ===")
print("Genomes:", len(meta))
print("Species:", len(species_df))
print("Output directory:", OUT)

