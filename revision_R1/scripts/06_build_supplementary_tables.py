#!/usr/bin/env python3

import pandas as pd
from pathlib import Path
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter

results = Path("revision_R1/results")
outdir = Path("revision_R1/supplementary")
outdir.mkdir(parents=True, exist_ok=True)

# ==================================================
# TABLE S2. Original metadata and classification
# ==================================================

meta = pd.read_csv(
    results / "04_metadata_review_proposed.tsv",
    sep="\t", dtype=str
).fillna("")

assert len(meta) == 112
assert meta["accession"].is_unique

columns = {
    "accession": "Genome accession",
    "biosample_accession": "BioSample accession",
    "species_clean": "Species",
    "strain": "Strain",
    "geo_loc_name": "Geographic location",
    "isolation_source": "Original isolation source",
    "env_broad_scale": "Broad environmental context",
    "env_local_scale": "Local environmental context",
    "env_medium": "Environmental medium",
    "local_environmental_context": "Additional local context",
    "sample_type": "Sample type",
    "host": "Host",
    "host_biosample": "BioSample host",
    "host_tissue_sampled": "Host tissue sampled",
    "cur_land_use": "Current land use",
    "biosample_title": "BioSample title",
    "project_name": "Project name",
    "environment_group": "Original environmental group",
    "salinity_tier": "Original salinity tier",
    "tier_a_hits": "Original tier A keywords",
    "tier_b_hits": "Original tier B keywords",
    "strict_classification": "Strict classification",
    "classification_evidence": "Classification evidence",
    "review_reason": "Classification rationale",
    "strict_eligible": "Included in sensitivity analysis"
}

s2 = meta[list(columns)].rename(columns=columns)

s2 = s2.sort_values([
    "Species",
    "Original environmental group",
    "Genome accession"
])

s2["Included in sensitivity analysis"] = (
    s2["Included in sensitivity analysis"]
    .str.lower()
    .map({"true": "Yes", "false": "No"})
)

assert (
    s2["Included in sensitivity analysis"] == "Yes"
).sum() == 41

# ==================================================
# TABLE S3. PERMANOVA sensitivity analysis
# ==================================================

original = pd.read_csv(
    "06_statistics/pangenome_structure/"
    "permanova_environment_stratified_by_species.tsv",
    sep="\t"
).iloc[0]

strict = pd.read_csv(
    results / "05_strict_sensitivity_permanova.tsv",
    sep="\t"
).iloc[0]

original_meta = pd.read_csv(
    "06_statistics/metadata/final_analysis_metadata.tsv",
    sep="\t"
)

strict_meta = pd.read_csv(
    results / "05_strict_analysis_metadata.tsv",
    sep="\t"
)

s3 = pd.DataFrame([
    {
        "Analysis": "Original dataset",
        "Genomes": len(original_meta),
        "Species": original_meta["species_clean"].nunique(),
        "Saline genomes": (
            original_meta["environment_group"] == "saline"
        ).sum(),
        "Non-saline proxy genomes": (
            original_meta["environment_group"] == "non_saline"
        ).sum(),
        "Pseudo-F": original["F"],
        "Marginal R2": original["R2"],
        "Explained variation (%)": original["R2"] * 100,
        "P-value": original["p_value"],
        "Permutations": original["permutations"],
        "Permutation strata": "Species"
    },
    {
        "Analysis": "Strict metadata sensitivity",
        "Genomes": len(strict_meta),
        "Species": strict_meta["species_clean"].nunique(),
        "Saline genomes": (
            strict_meta["strict_classification"] == "saline"
        ).sum(),
        "Non-saline proxy genomes": (
            strict_meta["strict_classification"] == "non_saline_proxy"
        ).sum(),
        "Pseudo-F": strict["F"],
        "Marginal R2": strict["R2"],
        "Explained variation (%)": strict["R2"] * 100,
        "P-value": strict["p_value"],
        "Permutations": strict["permutations"],
        "Permutation strata": "Species"
    }
])

# ==================================================
# EXPORT TSV AND EXCEL
# ==================================================

def export_table(df, filename):

    df.to_csv(
        outdir / f"{filename}.tsv",
        sep="\t", index=False
    )

    with pd.ExcelWriter(
        outdir / f"{filename}.xlsx",
        engine="openpyxl"
    ) as writer:

        df.to_excel(writer, sheet_name="Data", index=False)

        ws = writer.sheets["Data"]
        ws.freeze_panes = "A2"
        ws.auto_filter.ref = ws.dimensions

        for cell in ws[1]:
            cell.font = Font(bold=True)
            cell.alignment = Alignment(wrap_text=True)

        for i, col in enumerate(df.columns, start=1):

            width = min(
                65,
                max(15, len(col) + 2,
                    df[col].astype(str).str.len().max() + 2)
            )

            ws.column_dimensions[
                get_column_letter(i)
            ].width = width

            for cell in list(ws.columns)[i-1][1:]:

                cell.alignment = Alignment(
                    vertical="top",
                    wrap_text=True
                )

                if col == "Species" and filename.startswith("Table_S2"):
                    cell.font = Font(italic=True)

                if col in [
                    "Pseudo-F",
                    "Marginal R2",
                    "Explained variation (%)"
                ]:
                    cell.number_format = "0.000000"

                if col == "P-value":
                    cell.number_format = "0.000"

    print("Generated:", filename)

export_table(s2, "Table_S2_genome_environmental_metadata")
export_table(s3, "Table_S3_metadata_sensitivity_analysis")

print("\nTABLE S2 RECORDS:", len(s2))

print("\nTABLE S3")
print(s3.to_string(index=False))

print("\nOUTPUT DIRECTORY:", outdir)

