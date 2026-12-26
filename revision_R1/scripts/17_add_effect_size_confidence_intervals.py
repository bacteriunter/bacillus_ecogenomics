#!/usr/bin/env python3

from pathlib import Path
import shutil
import pandas as pd
from statsmodels.stats.proportion import confint_proportions_2indep
from openpyxl import load_workbook
from openpyxl.styles import Font, PatternFill, Alignment

ROOT = Path.home() / "bacillus_ecogenomics"
OUT = ROOT / "revision_R1/supplementary"

STEM = "Table_S1_targeted_adaptive_gene_comparison"

source = OUT / f"{STEM}.xlsx"
backup = OUT / f"{STEM}_before_CI.xlsx"

# Preserve the previous version

if not backup.exists():
    shutil.copy2(source, backup)

# Load original statistical results

df = pd.read_excel(
    source,
    sheet_name="Original_results"
)

ci_columns = [
    "Frequency_difference_CI95_lower",
    "Frequency_difference_CI95_upper"
]

df = df.drop(columns=ci_columns, errors="ignore")

original = df.copy(deep=True)

# Original sample sizes

N_SALINE = 56
N_NON_SALINE = 56
ALPHA = 0.05

assert len(df) == 23

# Calculate confidence intervals using Newcombe's method

lower = []
upper = []

for _, row in df.iterrows():

    count_saline = int(row["Saline_genomes_positive"])
    count_non_saline = int(row["Non_saline_genomes_positive"])

    assert 0 <= count_saline <= N_SALINE
    assert 0 <= count_non_saline <= N_NON_SALINE

    ci_low, ci_high = confint_proportions_2indep(
        count1=count_saline,
        nobs1=N_SALINE,
        count2=count_non_saline,
        nobs2=N_NON_SALINE,
        method="newcomb",
        compare="diff",
        alpha=ALPHA
    )

    lower.append(ci_low)
    upper.append(ci_high)

df["Frequency_difference_CI95_lower"] = lower
df["Frequency_difference_CI95_upper"] = upper

# Confirm preservation of original results

pd.testing.assert_frame_equal(
    df[original.columns],
    original
)

assert (
    df["Frequency_difference_CI95_lower"]
    <= df["Frequency_difference"] + 1e-10
).all()

assert (
    df["Frequency_difference_CI95_upper"]
    >= df["Frequency_difference"] - 1e-10
).all()

# Update only the requested worksheet

wb = load_workbook(source)
ws = wb["Original_results"]

headers = {
    cell.value: cell.column
    for cell in ws[1]
}

for name in ci_columns:

    if name in headers:
        col = headers[name]
    else:
        col = ws.max_column + 1

    header = ws.cell(row=1, column=col, value=name)

    header.font = Font(
        bold=True,
        color="FFFFFF"
    )

    header.fill = PatternFill(
        "solid",
        fgColor="23465B"
    )

    header.alignment = Alignment(
        vertical="center",
        wrap_text=True
    )

    ws.column_dimensions[
        header.column_letter
    ].width = 25

    for i, value in enumerate(df[name], start=2):

        cell = ws.cell(
            row=i,
            column=col,
            value=float(value)
        )

        cell.number_format = "0.0000"

ws.auto_filter.ref = ws.dimensions
ws.freeze_panes = "A2"

wb.save(source)

# Update corresponding TSV files

df.to_csv(
    OUT / f"{STEM}.tsv",
    sep="\t",
    index=False
)

df.to_csv(
    OUT / f"{STEM}_Original_results.tsv",
    sep="\t",
    index=False
)

# Print results

print("\nEFFECT SIZES AND 95% CONFIDENCE INTERVALS\n")

print(
    df[[
        "KEGG_Ortholog",
        "Saline_genomes_positive",
        "Non_saline_genomes_positive",
        "Frequency_difference",
        "Frequency_difference_CI95_lower",
        "Frequency_difference_CI95_upper",
        "FDR_q_value"
    ]].to_string(
        index=False,
        float_format=lambda x: f"{x:.4f}"
    )
)

contains_zero = (
    (df["Frequency_difference_CI95_lower"] <= 0)
    &
    (df["Frequency_difference_CI95_upper"] >= 0)
)

print("\nSUMMARY")
print("KOs evaluated:", len(df))
print("Confidence level: 95%")
print("Method: Newcombe-Wilson")
print("Confidence intervals containing zero:",
      contains_zero.sum())

print("Original statistical results preserved: YES")
print("Original Fisher tests repeated: NO")
print("Previous Excel version preserved:", backup)
print("Updated supplementary table:", source)
