#!/usr/bin/env python3

from pathlib import Path
import numpy as np
import pandas as pd

from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

# --------------------------------------------------
# 1. Configuration
# --------------------------------------------------

BASE = Path.home() / "bacillus_ecogenomics"

STATS = BASE / "06_statistics/pangenome_structure"
RESULTS = BASE / "revision_R1/results"
OUT = BASE / "revision_R1/supplementary"

OUT.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# 2. Load original metadata and distance matrix
# --------------------------------------------------

meta = pd.read_csv(
    BASE / "06_statistics/metadata/final_analysis_metadata.tsv",
    sep="\t"
)

acc = meta["accession"].tolist()

dist = pd.read_csv(
    STATS / "jaccard_distance_matrix.tsv",
    sep="\t",
    index_col=0
)

D = dist.loc[acc, acc].to_numpy(float)

assert len(acc) == 112
assert np.allclose(D, D.T)
assert np.allclose(np.diag(D), 0)

# --------------------------------------------------
# 3. Conventional distance-based sums of squares
# --------------------------------------------------

def calculate_permanova_components(D, groups):

    groups = np.asarray(groups)
    n = len(groups)
    levels = np.unique(groups)
    k = len(levels)

    D2 = D ** 2

    ss_total = D2.sum() / (2 * n)

    ss_residual = 0.0

    for group in levels:

        idx = np.where(groups == group)[0]

        ss_residual += (
            D2[np.ix_(idx, idx)].sum()
            / (2 * len(idx))
        )

    ss_factor = ss_total - ss_residual

    df_factor = k - 1
    df_residual = n - k

    ms_factor = ss_factor / df_factor
    ms_residual = ss_residual / df_residual

    pseudo_f = ms_factor / ms_residual
    r2 = ss_factor / ss_total

    return {
        "Genomes": n,
        "Factor df": df_factor,
        "Residual df": df_residual,
        "Total df": n - 1,
        "Factor SS": ss_factor,
        "Residual SS": ss_residual,
        "Total SS": ss_total,
        "Factor MS": ms_factor,
        "Residual MS": ms_residual,
        "Pseudo-F": pseudo_f,
        "Marginal R2": r2,
        "Explained variation (%)": 100 * r2
    }

# --------------------------------------------------
# 4. Supplementary Table S4
# --------------------------------------------------

analyses = [

    (
        "Environment",
        "environment_group",
        "permanova_environment_group.tsv",
        "Unrestricted"
    ),

    (
        "Species",
        "species_clean",
        "permanova_species_clean.tsv",
        "Unrestricted"
    ),

    (
        "Environment (species-stratified)",
        "environment_group",
        "permanova_environment_stratified_by_species.tsv",
        "Restricted within species"
    )

]

rows = []

for name, factor, filename, scheme in analyses:

    original = pd.read_csv(
        STATS / filename,
        sep="\t"
    ).iloc[0]

    components = calculate_permanova_components(
        D,
        meta[factor]
    )

    # Confirm agreement with original results
    assert np.isclose(
        components["Pseudo-F"],
        original["F"]
    )

    assert np.isclose(
        components["Marginal R2"],
        original["R2"]
    )

    rows.append({

        "Analysis": name,
        **components,
        "P-value": original["p_value"],
        "Permutations": int(original["permutations"]),
        "Permutation scheme": scheme,
        "Random seed": 42

    })

# Include the previously completed strict sensitivity
# analysis for completeness.

strict_meta = pd.read_csv(
    RESULTS / "05_strict_analysis_metadata.tsv",
    sep="\t"
)

strict_res = pd.read_csv(
    RESULTS / "05_strict_sensitivity_permanova.tsv",
    sep="\t"
).iloc[0]

strict_acc = strict_meta["accession"].tolist()

D_strict = dist.loc[
    strict_acc,
    strict_acc
].to_numpy(float)

strict_components = calculate_permanova_components(
    D_strict,
    strict_meta["strict_classification"]
)

assert len(strict_acc) == 41

assert np.isclose(
    strict_components["Pseudo-F"],
    0.338560,
    atol=1e-6
)

assert np.isclose(
    strict_components["Marginal R2"],
    0.008606,
    atol=1e-6
)

rows.append({

    "Analysis": "Environment (strict metadata sensitivity)",
    **strict_components,
    "P-value": 0.614,
    "Permutations": 999,
    "Permutation scheme": "Restricted within species",
    "Random seed": 42

})

table_s4 = pd.DataFrame(rows)

# --------------------------------------------------
# 5. Supplementary Table S5
# --------------------------------------------------

gls = pd.read_csv(
    RESULTS / "07_phylogenetic_multivariate_gls.tsv",
    sep="\t"
).iloc[0]

P = pd.read_csv(
    RESULTS / "07_patristic_distance_matrix.tsv",
    sep="\t",
    index_col=0
)

P = P.loc[acc, acc].to_numpy(float)

alpha = gls["alpha_original_units"]

C = np.exp(-alpha * P)

species = meta["species_clean"].to_numpy()

i, j = np.triu_indices(len(acc), k=1)

within = species[i] == species[j]

d = P[i[within], j[within]]
c = C[i[within], j[within]]

assert len(c) == 476

table_s5 = pd.DataFrame([

    ("Genomes", gls["genomes"]),
    ("Species", gls["species"]),

    ("Reduced model", "Species"),
    ("Full model", "Species + environment"),

    ("Positive PCoA axes", gls["positive_pcoa_axes"]),
    ("Negative PCoA axes", gls["negative_pcoa_axes"]),

    ("Negative inertia fraction",
     gls["negative_inertia_fraction"]),

    ("Negative inertia (%)",
     100 * gls["negative_inertia_fraction"]),

    ("Covariance function",
     "Exponential patristic correlation"),

    ("Patristic distance scaling factor",
     gls["patristic_distance_scale"]),

    ("Correlation decay parameter (scaled)",
     gls["alpha_scaled"]),

    ("Correlation decay parameter (original units)",
     gls["alpha_original_units"]),

    ("Environment df", gls["df_environment"]),
    ("Residual df", gls["df_residual"]),

    ("Environment SS (GLS)",
     gls["SS_environment_GLS"]),

    ("Residual SS (GLS)",
     gls["SS_residual_GLS"]),

    ("Environment MS (GLS)",
     gls["SS_environment_GLS"]
     / gls["df_environment"]),

    ("Residual MS (GLS)",
     gls["SS_residual_GLS"]
     / gls["df_residual"]),

    ("Pseudo-F", gls["pseudo_F"]),
    ("Partial R2", gls["partial_R2"]),

    ("Explained residual variation (%)",
     100 * gls["partial_R2"]),

    ("Bootstrap P-value", gls["p_value"]),

    ("Parametric bootstrap replicates",
     gls["bootstrap_replicates"]),

    ("Random seed", gls["seed"]),

    ("Within-species genome pairs", len(c)),

    ("Minimum within-species patristic distance",
     d.min()),

    ("Median within-species patristic distance",
     np.median(d)),

    ("Maximum estimated within-species correlation",
     c.max()),

    ("Mean estimated within-species correlation",
     c.mean()),

    ("Median estimated within-species correlation",
     np.median(c)),

    ("Pairs with correlation > 0.01",
     int((c > 0.01).sum())),

    ("Pairs with correlation > 0.10",
     int((c > 0.10).sum())),

    ("Pairs with correlation > 0.50",
     int((c > 0.50).sum()))

], columns=["Parameter", "Value"])

# --------------------------------------------------
# 6. Export TSV and formatted Excel tables
# --------------------------------------------------

def export_table(df, filename):

    df.to_csv(
        OUT / f"{filename}.tsv",
        sep="\t",
        index=False
    )

    excel_file = OUT / f"{filename}.xlsx"

    with pd.ExcelWriter(
        excel_file,
        engine="openpyxl"
    ) as writer:

        df.to_excel(
            writer,
            sheet_name="Results",
            index=False
        )

        ws = writer.sheets["Results"]

        ws.freeze_panes = "B2"
        ws.auto_filter.ref = ws.dimensions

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

        ws.row_dimensions[1].height = 32

        for column in ws.columns:

            letter = get_column_letter(
                column[0].column
            )

            width = max(
                len(str(cell.value or ""))
                for cell in column
            )

            ws.column_dimensions[letter].width = min(
                max(width + 3, 14),
                65
            )

            for cell in column[1:]:

                if isinstance(cell.value, float):

                    if 0 < abs(cell.value) < 1e-5:

                        cell.number_format = "0.000000E+00"

                    else:

                        cell.number_format = "0.000000"

    print("Generated:", filename)

export_table(
    table_s4,
    "Table_S4_complete_PERMANOVA_results"
)

export_table(
    table_s5,
    "Table_S5_phylogenetic_multivariate_GLS"
)

# --------------------------------------------------
# 7. Final report
# --------------------------------------------------

print("\n=== SUPPLEMENTARY TABLE S4 ===")
print(table_s4.to_string(index=False))

print("\n=== SUPPLEMENTARY TABLE S5 ===")
print(table_s5.to_string(index=False))

print("\nOUTPUT DIRECTORY:", OUT)

