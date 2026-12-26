#!/usr/bin/env python3

from pathlib import Path
import pandas as pd

from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

# Input and output directories
RES = Path("revision_R1/results")
OUT = Path("revision_R1/supplementary")

OUT.mkdir(parents=True, exist_ok=True)

# Load previously generated results
def load(filename):
    return pd.read_csv(RES / filename, sep="\t")

# Export supplementary tables
def export_table(name, sheets):

    excel_path = OUT / f"{name}.xlsx"

    with pd.ExcelWriter(
        excel_path,
        engine="openpyxl"
    ) as writer:

        for sheet_name, df in sheets.items():

            # Export TSV
            df.to_csv(
                OUT / f"{name}_{sheet_name}.tsv",
                sep="\t",
                index=False,
                float_format="%.8f"
            )

            # Export Excel sheet
            df.to_excel(
                writer,
                sheet_name=sheet_name,
                index=False
            )

            ws = writer.sheets[sheet_name]

            ws.freeze_panes = "A2"
            ws.auto_filter.ref = ws.dimensions

            # Header formatting
            for cell in ws[1]:

                cell.font = Font(
                    name="Calibri",
                    bold=True,
                    color="FFFFFF"
                )

                cell.fill = PatternFill(
                    fill_type="solid",
                    fgColor="24465A"
                )

                cell.alignment = Alignment(
                    vertical="center",
                    wrap_text=True
                )

            ws.row_dimensions[1].height = 32

            # Format data cells
            for row in ws.iter_rows(min_row=2):

                for cell in row:

                    value = cell.value

                    scientific_name = (
                        isinstance(value, str)
                        and value.startswith("Bacillus ")
                    )

                    cell.font = Font(
                        name="Calibri",
                        size=11,
                        italic=scientific_name
                    )

                    if isinstance(value, float):

                        cell.number_format = (
                            "#,##0.0000"
                        )

                    elif isinstance(value, int):

                        cell.number_format = "#,##0"

            # Italicize scientific names in matrix headers
            for cell in ws[1]:

                if (
                    isinstance(cell.value, str)
                    and cell.value.startswith("Bacillus ")
                ):

                    cell.font = Font(
                        name="Calibri",
                        bold=True,
                        italic=True,
                        color="FFFFFF"
                    )

            # Adjust column widths
            for column in ws.columns:

                width = max(
                    len(str(cell.value))
                    if cell.value is not None else 0
                    for cell in column
                )

                ws.column_dimensions[
                    get_column_letter(column[0].column)
                ].width = min(max(width + 3, 13), 42)

    print(f"Created: {excel_path}")


# =====================================================
# TABLE S7: GENOME STATISTICS
# =====================================================

individual = load(
    "10_genome_statistics_individual.tsv"
)

by_species = load(
    "10_genome_statistics_by_species.tsv"
)

global_stats = pd.read_csv(
    RES / "10_genome_statistics_global.tsv",
    sep="\t",
    index_col=0
).reset_index()

assembly = load(
    "10_assembly_level_by_species.tsv"
)

assert len(individual) == 112
assert individual["accession"].is_unique
assert individual["species"].nunique() == 12

variable_labels = {
    "genome_size_bp": "Genome size (bp)",
    "genome_size_Mb": "Genome size (Mb)",
    "sequence_count": "Assembly sequences",
    "N50_bp": "N50 (bp)",
    "L50": "L50",
    "GC_pct": "GC content (%)",
    "N_pct": "N content (%)",
    "annotated_CDS": "Annotated CDS",
    "panaroo_gene_clusters": "Panaroo gene clusters"
}

individual = individual.rename(columns={
    "accession": "Genome accession",
    "species": "Species",
    "environment_group": "Environmental group",
    "assembly_level": "Assembly level",
    "metadata_genome_size_bp": "Metadata genome size (bp)",
    "size_difference_bp": "Genome size difference (bp)",
    **variable_labels
})

individual["Environmental group"] = (
    individual["Environmental group"].replace({
        "saline": "Saline-associated",
        "non_saline": "Non-saline"
    })
)

by_species["variable"] = (
    by_species["variable"].replace(variable_labels)
)

by_species = by_species.rename(columns={
    "species": "Species",
    "n_genomes": "Genomes",
    "variable": "Variable",
    "mean": "Mean",
    "SD": "SD",
    "median": "Median",
    "Q1": "Q1",
    "Q3": "Q3",
    "minimum": "Minimum",
    "maximum": "Maximum"
})

global_stats = global_stats.rename(columns={
    global_stats.columns[0]: "Variable",
    "count": "Genomes",
    "mean": "Mean",
    "std": "SD",
    "min": "Minimum",
    "25%": "Q1",
    "50%": "Median",
    "75%": "Q3",
    "max": "Maximum"
})

global_stats["Variable"] = (
    global_stats["Variable"].replace(variable_labels)
)

assembly = assembly.rename(columns={
    "species": "Species"
})

export_table(
    "Table_S7_genome_statistics",
    {
        "Individual_genomes": individual,
        "Species_summary": by_species,
        "Global_summary": global_stats,
        "Assembly_levels": assembly
    }
)


# =====================================================
# TABLE S8: CORE GENOME STATISTICS
# =====================================================

core_global = load(
    "11_global_core_statistics.tsv"
)

core_species = load(
    "11_species_core_statistics.tsv"
)

frequency_global = load(
    "11_global_cluster_frequency.tsv"
)

frequency_species = load(
    "11_species_cluster_frequency.tsv"
)

assert len(core_species) == 12

assert core_global.loc[
    0, "pangenome_clusters"
] == 32222

assert core_global.loc[0, "core_99"] == 46

core_global.insert(
    0, "species", "Global dataset"
)

core_combined = pd.concat(
    [core_global, core_species],
    ignore_index=True
)

core_combined = core_combined.rename(columns={
    "species": "Species or dataset",
    "n_genomes": "Genomes",
    "pangenome_clusters": "Pangenome clusters",
    "core_99": "Core clusters (99-100%)",
    "core_100": "Universal core clusters (100%)",
    "soft_core": "Soft-core clusters",
    "shell": "Shell clusters",
    "cloud": "Cloud clusters",
    "relaxed_core_90": "Relaxed core clusters (>=90%)",
    "accessory_clusters": "Accessory clusters",
    "singleton_clusters": "Singleton clusters",
    "core_99_pct": "Core proportion (%)",
    "core_100_pct": "Universal core proportion (%)",
    "relaxed_core_90_pct": "Relaxed core proportion (%)",
    "accessory_pct": "Accessory proportion (%)",
    "mean_clusters_per_genome": "Mean clusters per genome"
})

frequency_labels = {
    "species": "Species",
    "n_genomes": "Genomes",
    "genomes_with_cluster": "Genomes with cluster",
    "prevalence_pct": "Prevalence (%)",
    "n_gene_clusters": "Gene clusters"
}

frequency_global = frequency_global.rename(
    columns=frequency_labels
)

frequency_species = frequency_species.rename(
    columns=frequency_labels
)

export_table(
    "Table_S8_core_genome_statistics",
    {
        "Core_statistics": core_combined,
        "Global_frequency": frequency_global,
        "Species_frequency": frequency_species
    }
)


# =====================================================
# TABLE S9: WITHIN AND BETWEEN SPECIES VARIATION
# =====================================================

distance_global = load(
    "12_within_between_global.tsv"
)

distance_within = load(
    "12_within_species_statistics.tsv"
)

distance_between = load(
    "12_between_species_statistics.tsv"
)

distance_matrix = load(
    "12_species_mean_jaccard_matrix.tsv"
)

pairwise = load(
    "12_pairwise_jaccard_distances.tsv"
)

assert len(distance_within) == 12
assert len(distance_between) == 66
assert len(pairwise) == 6216

assert distance_global["n_pairs"].sum() == 6216

distance_labels = {
    "comparison": "Comparison",
    "species": "Species",
    "species_1": "Species 1",
    "species_2": "Species 2",
    "n_genomes": "Genomes",
    "n_pairs": "Genome pairs",
    "mean": "Mean Jaccard distance",
    "SD": "SD",
    "median": "Median",
    "Q1": "Q1",
    "Q3": "Q3",
    "minimum": "Minimum",
    "maximum": "Maximum"
}

distance_global = distance_global.rename(
    columns=distance_labels
)

distance_within = distance_within.rename(
    columns=distance_labels
)

distance_between = distance_between.rename(
    columns=distance_labels
)

distance_matrix = distance_matrix.rename(
    columns={"species": "Species"}
)

# Correctly associate each accession with its species
# in the pairwise supplementary table.

metadata = pd.read_csv(
    "06_statistics/metadata/final_analysis_metadata.tsv",
    sep="\t",
    dtype=str
)

species_map = metadata.set_index(
    "accession"
)["species_clean"]

pairwise["species_1"] = (
    pairwise["accession_1"].map(species_map)
)

pairwise["species_2"] = (
    pairwise["accession_2"].map(species_map)
)

assert pairwise["species_1"].notna().all()
assert pairwise["species_2"].notna().all()

pairwise = pairwise.rename(columns={
    "accession_1": "Genome accession 1",
    "accession_2": "Genome accession 2",
    "species_1": "Species 1",
    "species_2": "Species 2",
    "comparison": "Comparison",
    "jaccard_distance": "Jaccard distance",
    "jaccard_similarity": "Jaccard similarity"
})

export_table(
    "Table_S9_gene_content_variation",
    {
        "Global_comparison": distance_global,
        "Within_species": distance_within,
        "Between_species": distance_between,
        "Mean_distance_matrix": distance_matrix,
        "Genome_pairs": pairwise
    }
)

print("\n=== FINAL SUMMARY ===")
print("Supplementary tables: S7, S8, S9")
print("S7 individual genomes:", len(individual))
print("S8 datasets:", len(core_combined))
print("S9 within-species groups:", len(distance_within))
print("S9 between-species groups:", len(distance_between))
print("S9 genome pairs:", len(pairwise))
print("Output directory:", OUT)

