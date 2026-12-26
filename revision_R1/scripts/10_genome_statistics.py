#!/usr/bin/env python3

from pathlib import Path
from collections import Counter

import pandas as pd
from Bio import SeqIO

# Input files
META = Path(
    "06_statistics/metadata/final_analysis_metadata.tsv"
)

FASTA_DIR = Path("01_genomes_raw/genomes_fna")

GFF_DIR = Path(
    "05_pangenome/panaroo_input_gff_clean"
)

MATRIX = Path(
    "05_pangenome/panaroo_output/gene_presence_absence.Rtab"
)

OUT = Path("revision_R1/results")
OUT.mkdir(parents=True, exist_ok=True)

# Load metadata
meta = pd.read_csv(META, sep="\t", dtype=str).fillna("")

assert len(meta) == 112
assert meta["accession"].is_unique
assert meta["species_clean"].nunique() == 12

# Load original Panaroo matrix
matrix = pd.read_csv(MATRIX, sep="\t", index_col=0)

assert matrix.shape == (32222, 112)
assert matrix.index.is_unique
assert matrix.columns.is_unique
assert set(matrix.columns) == set(meta["accession"])
assert matrix.isin([0, 1]).all().all()

cluster_counts = matrix.sum(axis=0)

# Calculate assembly statistics
def fasta_statistics(path):

    lengths = []
    bases = Counter()

    for record in SeqIO.parse(str(path), "fasta"):
        seq = str(record.seq).upper()

        lengths.append(len(seq))
        bases.update(seq)

    total = sum(lengths)

    if total == 0:
        raise ValueError(f"Empty FASTA: {path}")

    lengths.sort(reverse=True)

    cumulative = 0
    n50 = 0
    l50 = 0

    for i, length in enumerate(lengths, start=1):
        cumulative += length

        if cumulative >= total / 2:
            n50 = length
            l50 = i
            break

    canonical = sum(bases[b] for b in "ACGT")

    gc = (
        100 * (bases["G"] + bases["C"]) / canonical
        if canonical > 0 else float("nan")
    )

    n_pct = 100 * bases["N"] / total

    return {
        "genome_size_bp": total,
        "genome_size_Mb": total / 1e6,
        "sequence_count": len(lengths),
        "N50_bp": n50,
        "L50": l50,
        "GC_pct": gc,
        "N_pct": n_pct
    }

# Count annotated CDS in standardized GFF
def count_cds(path):

    cds = 0

    with open(path) as handle:

        for line in handle:

            if line.startswith("##FASTA"):
                break

            if line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) == 9 and fields[2] == "CDS":
                cds += 1

    return cds

# Process individual genomes
rows = []

for i, record in enumerate(
    meta.itertuples(index=False), start=1
):

    accession = record.accession

    fasta = FASTA_DIR / f"{accession}.fna"
    gff = GFF_DIR / f"{accession}.gff"

    if not fasta.is_file():
        raise FileNotFoundError(fasta)

    if not gff.is_file():
        raise FileNotFoundError(gff)

    stats = fasta_statistics(fasta)

    metadata_size = int(record.total_sequence_length)

    row = {
        "accession": accession,
        "species": record.species_clean,
        "environment_group": record.environment_group,
        "assembly_level": record.assembly_level,
        **stats,
        "metadata_genome_size_bp": metadata_size,
        "size_difference_bp": (
            stats["genome_size_bp"] - metadata_size
        ),
        "annotated_CDS": count_cds(gff),
        "panaroo_gene_clusters": int(
            cluster_counts[accession]
        )
    }

    rows.append(row)

    print(f"[{i}/112] {accession}")

df = pd.DataFrame(rows)

df = df.sort_values(
    ["species", "environment_group", "accession"]
)

# Save individual genome statistics
df.to_csv(
    OUT / "10_genome_statistics_individual.tsv",
    sep="\t",
    index=False,
    float_format="%.6f"
)

# Variables for descriptive statistics
variables = [
    "genome_size_bp",
    "genome_size_Mb",
    "sequence_count",
    "N50_bp",
    "L50",
    "GC_pct",
    "N_pct",
    "annotated_CDS",
    "panaroo_gene_clusters"
]

# Descriptive statistics by species
summary_rows = []

for species, group in df.groupby("species"):

    for variable in variables:

        values = group[variable]

        summary_rows.append({
            "species": species,
            "n_genomes": len(group),
            "variable": variable,
            "mean": values.mean(),
            "SD": values.std(ddof=1),
            "median": values.median(),
            "Q1": values.quantile(0.25),
            "Q3": values.quantile(0.75),
            "minimum": values.min(),
            "maximum": values.max()
        })

species_summary = pd.DataFrame(summary_rows)

species_summary.to_csv(
    OUT / "10_genome_statistics_by_species.tsv",
    sep="\t",
    index=False,
    float_format="%.6f"
)

# Global descriptive statistics
global_summary = df[variables].describe().T

global_summary.to_csv(
    OUT / "10_genome_statistics_global.tsv",
    sep="\t",
    float_format="%.6f"
)

# Assembly level distribution
assembly_summary = pd.crosstab(
    df["species"],
    df["assembly_level"],
    margins=True,
    margins_name="Total"
)

assembly_summary.to_csv(
    OUT / "10_assembly_level_by_species.tsv",
    sep="\t"
)

# Terminal report
print("\n=== GLOBAL GENOME STATISTICS ===")

print(
    global_summary[
        ["count", "mean", "std", "min", "50%", "max"]
    ].round(4).to_string()
)

print("\n=== ASSEMBLY LEVEL BY SPECIES ===")
print(assembly_summary.to_string())

print("\n=== SPECIES MEDIANS ===")

print(
    df.groupby("species")[variables]
    .median()
    .round(4)
    .to_string()
)

print("\n=== METADATA SIZE COMPARISON ===")

print(
    "Genomes with identical sizes:",
    (df["size_difference_bp"] == 0).sum()
)

print(
    "Genomes with size discrepancies:",
    (df["size_difference_bp"] != 0).sum()
)

print("\n=== FINAL SUMMARY ===")
print("Genomes:", len(df))
print("Species:", df["species"].nunique())
print("Panaroo clusters:", matrix.shape[0])
print("Output directory:", OUT)

