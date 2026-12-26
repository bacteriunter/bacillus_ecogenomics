#!/usr/bin/env python3

from pathlib import Path
import pandas as pd
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

ROOT = Path.home() / "bacillus_ecogenomics"

SOURCE = ROOT / "06_statistics/targeted_hmm_panel"
OUT = ROOT / "revision_R1/supplementary"

OUT.mkdir(parents=True, exist_ok=True)

# Load original mapped assignments

hits = pd.read_csv(
    SOURCE / "targeted_kofam_hits_mapped_to_panaroo.tsv",
    sep="\t"
)

meta = pd.read_csv(
    ROOT / "06_statistics/metadata/final_analysis_metadata.tsv",
    sep="\t",
    dtype=str
)

# Recover genome accession from original annotation ID

hits["Genome_accession"] = hits["annotation_id"].str.extract(
    r"^((?:GCF|GCA)_\d+\.\d+)_",
    expand=False
)

# Confirm correspondence with original genome metadata

assert len(hits) == 4065

assert hits["Genome_accession"].notna().all(), (
    "Some genome accessions could not be recovered."
)

assert hits["Genome_accession"].isin(meta["accession"]).all(), (
    "Some accessions are absent from the original metadata."
)

assert hits["score_type"].isin(["full", "domain"]).all()

# Identify the bit score used for KOfam threshold filtering

hits["Applied_bit_score"] = hits["full_score"].where(
    hits["score_type"].eq("full"),
    hits["best_domain_score"]
)

# Select original identifiers and annotation scores

table = hits[[
    "protein_id",
    "annotation_id",
    "Genome_accession",
    "KO",
    "definition",
    "full_score",
    "best_domain_score",
    "score_type",
    "Applied_bit_score",
    "threshold",
    "panaroo_gene"
]].rename(columns={
    "protein_id": "Protein_ID",
    "annotation_id": "Annotation_ID",
    "KO": "KEGG_Ortholog",
    "definition": "Functional_annotation",
    "full_score": "Full_sequence_bit_score",
    "best_domain_score": "Best_domain_bit_score",
    "score_type": "KOfam_score_type",
    "threshold": "KOfam_threshold",
    "panaroo_gene": "Panaroo_gene_cluster"
})

table = table.sort_values(
    ["Genome_accession", "KEGG_Ortholog", "Protein_ID"]
).reset_index(drop=True)

# Export supplementary table

stem = "Table_S10_protein_KO_genome_mapping"

table.to_csv(
    OUT / f"{stem}.tsv",
    sep="\t",
    index=False
)

with pd.ExcelWriter(
    OUT / f"{stem}.xlsx",
    engine="openpyxl"
) as writer:

    table.to_excel(
        writer,
        sheet_name="Protein_KO_mapping",
        index=False
    )

    ws = writer.sheets["Protein_KO_mapping"]

    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions

    for cell in ws[1]:
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="23465B")
        cell.alignment = Alignment(
            vertical="center",
            wrap_text=True
        )

    ws.row_dimensions[1].height = 45

    for col in ws.columns:

        width = max(
            len(str(cell.value or ""))
            for cell in col
        )

        ws.column_dimensions[
            get_column_letter(col[0].column)
        ].width = min(max(width + 3, 15), 65)

        if col[0].value in [
            "Full_sequence_bit_score",
            "Best_domain_bit_score",
            "Applied_bit_score",
            "KOfam_threshold"
        ]:
            for cell in col[1:]:
                cell.number_format = "0.0000"

# Summary

print("\nTABLE S10")
print("Protein assignments:", len(table))
print("Unique protein IDs:", table["Protein_ID"].nunique())
print("Unique KOs:", table["KEGG_Ortholog"].nunique())
print("Genomes represented:", table["Genome_accession"].nunique())
print("Unresolved genome accessions: 0")
print("Original files modified: NO")
print("Statistical analyses repeated: NO")

print("\nFiles generated:")
print(OUT / f"{stem}.tsv")
print(OUT / f"{stem}.xlsx")
