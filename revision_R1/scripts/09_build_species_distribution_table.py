#!/usr/bin/env python3

from pathlib import Path
import pandas as pd

from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

# --------------------------------------------------
# 1. Configuration
# --------------------------------------------------

BASE = Path.home() / "bacillus_ecogenomics"
OUT = BASE / "revision_R1/supplementary"

OUT.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# 2. Load original datasets
# --------------------------------------------------

sal = pd.read_csv(
    BASE / "00_metadata/saline_final_candidate_pool.tsv",
    sep="\t"
)

non = pd.read_csv(
    BASE / "00_metadata/non_saline_final_candidate_pool.tsv",
    sep="\t"
)

final = pd.read_csv(
    BASE / "06_statistics/metadata/final_analysis_metadata.tsv",
    sep="\t"
)

# --------------------------------------------------
# 3. Species-level distribution
# --------------------------------------------------

species = sorted(final["species_clean"].unique())

table = pd.DataFrame(index=species)

table["Available saline-associated genomes"] = (
    sal.groupby("species_clean").size()
)

table["Available non-saline genomes"] = (
    non.groupby("species_clean").size()
)

table["Selected saline-associated genomes"] = (
    final[final["environment_group"] == "saline"]
    .groupby("species_clean").size()
)

table["Selected non-saline genomes"] = (
    final[final["environment_group"] == "non_saline"]
    .groupby("species_clean").size()
)

table["Total selected genomes"] = (
    table["Selected saline-associated genomes"]
    + table["Selected non-saline genomes"]
)

table.index.name = "Species"

# --------------------------------------------------
# 4. Confirm original sampling rule
# --------------------------------------------------

expected = table[[
    "Available saline-associated genomes",
    "Available non-saline genomes"
]].min(axis=1).clip(upper=5)

assert len(table) == 12

assert (
    table["Selected saline-associated genomes"]
    == expected
).all()

assert (
    table["Selected non-saline genomes"]
    == expected
).all()

assert table["Selected saline-associated genomes"].sum() == 56
assert table["Selected non-saline genomes"].sum() == 56
assert table["Total selected genomes"].sum() == 112

assert final["accession"].is_unique

# --------------------------------------------------
# 5. Add total row
# --------------------------------------------------

table.loc["Total"] = table.sum(axis=0)

table = table.reset_index()

# --------------------------------------------------
# 6. Export TSV
# --------------------------------------------------

filename = "Table_S6_species_level_genome_distribution"

table.to_csv(
    OUT / f"{filename}.tsv",
    sep="\t",
    index=False
)

# --------------------------------------------------
# 7. Export formatted Excel
# --------------------------------------------------

with pd.ExcelWriter(
    OUT / f"{filename}.xlsx",
    engine="openpyxl"
) as writer:

    table.to_excel(
        writer,
        sheet_name="Genome distribution",
        index=False
    )

    ws = writer.sheets["Genome distribution"]

    ws.freeze_panes = "B2"

    # Header formatting
    for cell in ws[1]:

        cell.font = Font(
            bold=True,
            color="FFFFFF"
        )

        cell.fill = PatternFill(
            fill_type="solid",
            fgColor="244062"
        )

        cell.alignment = Alignment(
            horizontal="center",
            vertical="center",
            wrap_text=True
        )

    ws.row_dimensions[1].height = 45

    # Scientific names in italics
    for row in range(2, ws.max_row):

        ws.cell(row, 1).font = Font(
            italic=True
        )

    # Numeric cells
    for row in ws.iter_rows(
        min_row=2,
        min_col=2
    ):

        for cell in row:

            cell.alignment = Alignment(
                horizontal="center",
                vertical="center"
            )

            cell.number_format = "0"

    # Total row
    for cell in ws[ws.max_row]:

        cell.font = Font(bold=True)

        cell.fill = PatternFill(
            fill_type="solid",
            fgColor="DCE6F1"
        )

    # Column widths
    ws.column_dimensions["A"].width = 34

    for col in range(2, ws.max_column + 1):

        ws.column_dimensions[
            get_column_letter(col)
        ].width = 24

# --------------------------------------------------
# 8. Final report
# --------------------------------------------------

print("=== SUPPLEMENTARY TABLE S6 ===")
print(table.to_string(index=False))

print("\nSampling rule verified for all 12 species.")

print("\nGenerated files:")
print(OUT / f"{filename}.tsv")
print(OUT / f"{filename}.xlsx")

