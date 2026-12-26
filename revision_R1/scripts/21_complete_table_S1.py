#!/usr/bin/env python3

from pathlib import Path
from copy import copy
import pandas as pd
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter

BASE = Path.home() / "bacillus_ecogenomics"

SOURCE = BASE / "06_statistics/targeted_hmm_panel"
SUPP = BASE / "revision_R1/supplementary"

INPUT = SUPP / "Table_S1_formatted.xlsx"
OUTPUT = SUPP / "Table_S1_final.xlsx"

# 1. Recuperar los umbrales originales

hits = pd.read_csv(
    SOURCE / "targeted_kofam_hits_mapped_to_panaroo.tsv",
    sep="\t"
)

thresholds = hits[
    ["KO", "score_type", "threshold"]
].drop_duplicates()

assert len(thresholds) == 23
assert thresholds["KO"].is_unique
assert thresholds["threshold"].notna().all()
assert thresholds["score_type"].isin(["full", "domain"]).all()

thresholds = thresholds.set_index("KO")

# 2. Denominaciones génicas de referencia
# No representan anotaciones individuales de las proteínas.

gene_names = {
    "K01546": "kdpA",
    "K02000": "proV",
    "K02001": "proW",
    "K02002": "proX",
    "K02036": "pstB",
    "K02040": "pstS",
    "K02410": "fliG",
    "K02483": "OmpR-family response regulator",
    "K02484": "OmpR-family sensor kinase",
    "K02556": "motA",
    "K02557": "motB",
    "K03386": "Peroxiredoxin 2/4 family",
    "K03671": "trxA",
    "K03704": "csp family",
    "K04043": "dnaK",
    "K04077": "groEL",
    "K04078": "groES",
    "K04565": "sodC",
    "K05375": "mbtH family",
    "K05845": "Osmoprotectant-binding protein",
    "K05846": "Osmoprotectant permease",
    "K05847": "Osmoprotectant transport ATPase",
    "K07636": "phoR"
}

# 3. Cargar la tabla previamente formateada

wb = load_workbook(INPUT)
ws = wb["Original_results"]

original_data = list(ws.values)
original_cols = ws.max_column

assert ws.max_row == 24
assert original_cols == 16

# 4. Incorporar las nuevas columnas

headers = [
    "Reference gene symbol or family",
    "KOfam score type",
    "KOfam threshold (bits)"
]

for offset, header in enumerate(headers, start=1):

    cell = ws.cell(
        row=1,
        column=original_cols + offset,
        value=header
    )

    cell._style = copy(ws.cell(1, 16)._style)

# 5. Incorporar información por KO

for row in range(2, ws.max_row + 1):

    ko = ws.cell(row, 1).value

    assert ko in thresholds.index
    assert ko in gene_names

    values = [
        gene_names[ko],
        thresholds.loc[ko, "score_type"],
        float(thresholds.loc[ko, "threshold"])
    ]

    for offset, value in enumerate(values, start=1):

        cell = ws.cell(
            row=row,
            column=original_cols + offset,
            value=value
        )

        cell._style = copy(ws.cell(row, 2)._style)
        cell.number_format = "General"

        if offset == 3:
            cell.number_format = "0.00"

    # Cursivas para símbolos génicos inequívocos

    symbol = gene_names[ko]

    if " " not in symbol:
        cell = ws.cell(row, 17)
        font = copy(cell.font)
        font.italic = True
        cell.font = font

# 6. Ajustar el formato de las nuevas columnas

ws.column_dimensions["Q"].width = 38
ws.column_dimensions["R"].width = 20
ws.column_dimensions["S"].width = 24

last_column = get_column_letter(ws.max_column)

ws.auto_filter.ref = (
    f"A1:{last_column}{ws.max_row}"
)

ws.print_area = (
    f"A1:{last_column}{ws.max_row}"
)

# 7. Verificar que los datos originales no cambiaron

current_data = [
    tuple(row)
    for row in ws.iter_rows(
        min_col=1,
        max_col=original_cols,
        values_only=True
    )
]

assert original_data == current_data
assert ws.max_column == 19

# 8. Guardar sin sobrescribir la versión anterior

wb.save(OUTPUT)

# 9. Resumen

print("\nTABLE S1 UPDATED")
print("=" * 55)

print("Original file:", INPUT.name)
print("Updated file:", OUTPUT.name)
print("KOs:", ws.max_row - 1)
print("Original columns:", original_cols)
print("Final columns:", ws.max_column)

print("\nScore types:")
print(thresholds["score_type"].value_counts())

print("\nSheets preserved:")
for sheet in wb.sheetnames:
    print("-", sheet)

print("\nOriginal data preserved: YES")
print("Statistical results modified: NO")
print("Original file overwritten: NO")

print("\nOutput:")
print(OUTPUT)

