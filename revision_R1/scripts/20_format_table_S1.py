#!/usr/bin/env python3

from pathlib import Path
from openpyxl import load_workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.page import PageMargins
import math

# ============================================================
# 1. Input and output files
# ============================================================

BASE = Path.home() / "bacillus_ecogenomics"

SUPP = BASE / "revision_R1/supplementary"

INPUT = SUPP / "Table_S1_targeted_adaptive_gene_comparison.xlsx"

OUTPUT = SUPP / "Table_S1_formatted.xlsx"

wb = load_workbook(INPUT)

expected_sheets = [
    "Original_results",
    "Initial_panel",
    "Screening_summary"
]

assert wb.sheetnames == expected_sheets
assert wb["Original_results"].max_row == 24
assert wb["Original_results"].max_column == 16
assert wb["Initial_panel"].max_row == 40

# Preserve original data for verification.

original_data = {
    ws.title: list(ws.values)[1:]
    for ws in wb.worksheets
}

# ============================================================
# 2. Editorial header names
# ============================================================

header_names = {
    "KEGG_Ortholog": "KEGG ortholog",
    "Functional_annotation": "Functional annotation",
    "Panaroo_gene_clusters": "Panaroo gene clusters",
    "Saline_genomes_positive": "Saline-associated genomes positive",
    "Non_saline_genomes_positive": "Non-saline proxy genomes positive",
    "Saline_frequency": "Saline-associated frequency",
    "Non_saline_frequency": "Non-saline proxy frequency",
    "Frequency_difference": "Frequency difference (S − NS)",
    "Odds_ratio": "Odds ratio",
    "P_value": "p-value",
    "FDR_q_value": "FDR-adjusted q-value",
    "Functional_category": "Functional category",
    "Functional_subcategory": "Functional subcategory",
    "Functional_interpretation": "Functional interpretation",
    "Frequency_difference_CI95_lower": "95% CI lower bound",
    "Frequency_difference_CI95_upper": "95% CI upper bound"
}

decimal_columns = {
    "Saline_frequency",
    "Non_saline_frequency",
    "Frequency_difference",
    "Odds_ratio",
    "P_value",
    "FDR_q_value",
    "Frequency_difference_CI95_lower",
    "Frequency_difference_CI95_upper"
}

# ============================================================
# 3. Editorial style
# ============================================================

HEADER_FILL = PatternFill(
    "solid", fgColor="17365D"
)

HEADER_FONT = Font(
    name="Calibri",
    size=11,
    bold=True,
    color="FFFFFF"
)

BODY_FONT = Font(
    name="Calibri",
    size=11,
    color="222222"
)

WHITE_FILL = PatternFill(
    "solid", fgColor="FFFFFF"
)

ALTERNATE_FILL = PatternFill(
    "solid", fgColor="F2F5F8"
)

BOTTOM_BORDER = Border(
    bottom=Side(style="thin", color="D9E1E8")
)

# ============================================================
# 4. Format worksheets
# ============================================================

for ws in wb.worksheets:

    original_headers = {
        cell.column: str(cell.value)
        for cell in ws[1]
    }

    ws.sheet_view.showGridLines = False
    ws.freeze_panes = "B2"
    ws.auto_filter.ref = ws.dimensions

    # Header formatting

    for cell in ws[1]:

        old_header = str(cell.value)

        cell.value = header_names.get(
            old_header,
            old_header.replace("_", " ")
        )

        cell.fill = HEADER_FILL
        cell.font = HEADER_FONT

        cell.alignment = Alignment(
            horizontal="center",
            vertical="center",
            wrap_text=True
        )

    ws.row_dimensions[1].height = 44

    # Body formatting

    for row in ws.iter_rows(min_row=2):

        for cell in row:

            cell.font = BODY_FONT
            cell.border = BOTTOM_BORDER

            cell.fill = (
                ALTERNATE_FILL
                if cell.row % 2 == 0
                else WHITE_FILL
            )

            header = original_headers[cell.column]

            if isinstance(cell.value, (int, float)):

                cell.alignment = Alignment(
                    horizontal="right",
                    vertical="center"
                )

                if header in decimal_columns:
                    cell.number_format = "0.0000"

                elif isinstance(cell.value, int):
                    cell.number_format = "0"

                else:
                    cell.number_format = "0.0000"

            else:

                cell.alignment = Alignment(
                    horizontal="left",
                    vertical="center",
                    wrap_text=True
                )

    # Column widths

    for col in ws.columns:

        index = col[0].column
        header = original_headers[index]

        lengths = [
            len(str(cell.value))
            for cell in col
            if cell.value is not None
        ]

        max_length = max(lengths, default=10)

        width = min(max(max_length + 3, 16), 55)

        if header == "KEGG_Ortholog":
            width = 16

        elif header == "Functional_annotation":
            width = 48

        elif header == "Functional_interpretation":
            width = 55

        elif header in {
            "Functional_category",
            "Functional_subcategory"
        }:
            width = 32

        elif header in decimal_columns:
            width = 21

        ws.column_dimensions[
            get_column_letter(index)
        ].width = width

    # Row heights according to text length

    for row in ws.iter_rows(min_row=2):

        required_lines = 1

        for cell in row:

            if isinstance(cell.value, str):

                width = ws.column_dimensions[
                    cell.column_letter
                ].width

                lines = sum(
                    max(1, math.ceil(len(part) / (width * 0.85)))
                    for part in cell.value.split("\n")
                )

                required_lines = max(
                    required_lines,
                    lines
                )

        ws.row_dimensions[row[0].row].height = min(
            max(24, required_lines * 15 + 8),
            409
        )

    # Printing settings

    ws.print_title_rows = "1:1"
    ws.sheet_properties.pageSetUpPr.fitToPage = True

    ws.page_setup.orientation = "landscape"
    ws.page_setup.paperSize = ws.PAPERSIZE_A3
    ws.page_setup.fitToWidth = 1
    ws.page_setup.fitToHeight = 0

    ws.page_margins = PageMargins(
        left=0.25,
        right=0.25,
        top=0.4,
        bottom=0.4,
        header=0.2,
        footer=0.2
    )

    print(
        f"{ws.title}: "
        f"{ws.max_row - 1} records, "
        f"{ws.max_column} columns"
    )

# ============================================================
# 5. Save and verify
# ============================================================

wb.save(OUTPUT)

verified = load_workbook(OUTPUT)

assert verified.sheetnames == expected_sheets

for ws in verified.worksheets:

    assert list(ws.values)[1:] == original_data[ws.title], (
        f"Unexpected data modification in {ws.title}"
    )

print("\nTABLE S1 — EDITORIAL FORMATTING")
print("-" * 55)
print("Original worksheets preserved: YES")
print("Original data values preserved: YES")
print("Confidence intervals preserved: YES")
print("Statistical results preserved: YES")
print("Original workbook overwritten: NO")
print("\nOutput file:")
print(OUTPUT)
print("\nCompleted successfully.")
