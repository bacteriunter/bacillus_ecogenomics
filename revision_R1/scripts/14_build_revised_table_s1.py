#!/usr/bin/env python3

from pathlib import Path
import pandas as pd
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

ROOT = Path.home() / "bacillus_ecogenomics"

SOURCE = ROOT / "06_statistics/targeted_hmm_panel"
ORIGINAL = ROOT / "supplementary"
OUT = ROOT / "revision_R1/supplementary"

OUT.mkdir(parents=True, exist_ok=True)

# ============================================================
# 1. Load original results without recalculating statistics
# ============================================================

original = pd.read_csv(
    ORIGINAL / "Table_S1_targeted_adaptive_gene_comparison.tsv",
    sep="\t"
)

target_kos = (
    SOURCE / "target_kos.txt"
).read_text().split()

all_hits = pd.read_csv(
    SOURCE / "targeted_kofam_all_hits.tsv",
    sep="\t"
)

passed = pd.read_csv(
    SOURCE / "targeted_kofam_passed_hits.tsv",
    sep="\t"
)

best = pd.read_csv(
    SOURCE / "targeted_kofam_best_hits.tsv",
    sep="\t"
)

mapped = pd.read_csv(
    SOURCE / "targeted_kofam_hits_mapped_to_panaroo.tsv",
    sep="\t"
)

assert len(target_kos) == 39
assert len(set(target_kos)) == 39
assert len(original) == 23

# ============================================================
# 2. Functional classification
# ============================================================

classification = {}

def assign(kos, category, subcategory, interpretation):
    for ko in kos.split():
        classification[ko] = {
            "Functional_category": category,
            "Functional_subcategory": subcategory,
            "Functional_interpretation": interpretation
        }

assign(
    "K02000 K02001 K02002 K05845 K05846 K05847",
    "Osmoadaptation-related",
    "Compatible solute transport",
    "Directly relevant to osmoprotection; not exclusive to saline adaptation."
)

assign(
    "K00697 K01087",
    "Osmoadaptation-related",
    "Trehalose biosynthesis",
    "Compatible solute biosynthesis."
)

assign(
    "K06718 K06720",
    "Osmoadaptation-related",
    "Ectoine biosynthesis",
    "Compatible solute biosynthesis."
)

assign(
    "K01546 K03455",
    "Ion homeostasis",
    "Potassium transport and ion balance",
    "Relevant to ionic and osmotic homeostasis; not salinity-specific."
)

assign(
    "K00518 K04565 K03386",
    "General stress response and cellular maintenance",
    "Oxidative stress protection",
    "General antioxidant defense."
)

assign(
    "K03671 K03672",
    "General stress response and cellular maintenance",
    "Redox homeostasis",
    "Cellular redox maintenance and stress response."
)

assign(
    "K03704",
    "General stress response and cellular maintenance",
    "Cold shock response",
    "General stress-associated cellular function."
)

assign(
    "K04043 K04077 K04078",
    "General stress response and cellular maintenance",
    "Protein folding and proteostasis",
    "Housekeeping and stress-responsive molecular chaperones."
)

assign(
    "K02483 K02484",
    "Other cellular functions",
    "Environmental signal transduction",
    "Broad regulatory functions without demonstrated osmotic specificity."
)

assign(
    "K07636",
    "Other cellular functions",
    "Phosphate regulation",
    "Phosphate-responsive regulatory function."
)

assign(
    "K07637",
    "Other cellular functions",
    "Environmental signal transduction",
    "PhoQ-family environmental sensing."
)

assign(
    "K02036 K02040",
    "Other cellular functions",
    "Phosphate acquisition",
    "Nutrient transport and cellular maintenance."
)

assign(
    "K02410 K02556 K02557",
    "Other cellular functions",
    "Motility",
    "Flagellar motor-associated functions."
)

assign(
    "K05375",
    "Other cellular functions",
    "Secondary metabolism",
    "MbtH-associated secondary metabolism."
)

assign(
    "K03709",
    "Other cellular functions",
    "Metal-responsive regulation",
    "Manganese-dependent transcriptional regulation."
)

assign(
    "K11604 K11605 K11606 K11607",
    "Other cellular functions",
    "Metal acquisition",
    "Manganese and iron transport."
)

assign(
    "K11608",
    "Other cellular functions",
    "Lipid metabolism",
    "No direct osmoadaptation specificity established."
)

assign(
    "K06719 K06721",
    "Other cellular functions",
    "Non-bacterial target annotation",
    "No direct relevance to bacterial osmoadaptation established."
)

assert set(classification) == set(target_kos)

functional = pd.DataFrame.from_dict(
    classification,
    orient="index"
).reset_index().rename(columns={
    "index": "KEGG_Ortholog"
})

# ============================================================
# 3. Preserve original results and append classification
# ============================================================

revised = original.merge(
    functional,
    on="KEGG_Ortholog",
    how="left",
    validate="one_to_one",
    sort=False
)

assert len(revised) == len(original)

pd.testing.assert_frame_equal(
    revised[original.columns],
    original
)

# ============================================================
# 4. Document all 39 original target profiles
# ============================================================

definitions = (
    all_hits[["KO", "definition"]]
    .drop_duplicates(subset="KO")
    .set_index("KO")["definition"]
    .to_dict()
)

stages = {
    "Raw_HMM_hits": all_hits,
    "Threshold_passing_hits": passed,
    "Best_protein_assignments": best,
    "Mapped_assignments": mapped
}

counts = {
    name: frame["KO"].value_counts().to_dict()
    for name, frame in stages.items()
}

evaluated = set(original["KEGG_Ortholog"])

panel_rows = []

for ko in target_kos:

    row = {
        "KEGG_Ortholog": ko,
        "Functional_annotation": definitions.get(ko, ""),
        **classification[ko]
    }

    for name, count in counts.items():
        row[name] = int(count.get(ko, 0))

    row["Included_in_statistical_comparison"] = (
        "Yes" if ko in evaluated else "No"
    )

    if ko in evaluated:
        row["Screening_status"] = (
            "Detected above threshold and mapped"
        )
    elif row["Raw_HMM_hits"] == 0:
        row["Screening_status"] = "No raw HMM hits"
    elif row["Threshold_passing_hits"] == 0:
        row["Screening_status"] = (
            "No hits passed the KOfam threshold"
        )
    elif row["Best_protein_assignments"] == 0:
        row["Screening_status"] = (
            "Not retained after best-hit selection"
        )
    elif row["Mapped_assignments"] == 0:
        row["Screening_status"] = (
            "No assignments mapped to Panaroo clusters"
        )
    else:
        row["Screening_status"] = (
            "Not included in original comparison"
        )

    panel_rows.append(row)

panel = pd.DataFrame(panel_rows)

# ============================================================
# 5. Screening summary
# ============================================================

summary = pd.DataFrame([
    {
        "Screening_stage": "Initial target panel",
        "Records": None,
        "Unique_KOs": len(target_kos)
    },
    {
        "Screening_stage": "Raw HMM hits",
        "Records": len(all_hits),
        "Unique_KOs": all_hits["KO"].nunique()
    },
    {
        "Screening_stage": "KOfam threshold filtering",
        "Records": len(passed),
        "Unique_KOs": passed["KO"].nunique()
    },
    {
        "Screening_stage": "Best assignment per protein",
        "Records": len(best),
        "Unique_KOs": best["KO"].nunique()
    },
    {
        "Screening_stage": "Mapping to Panaroo clusters",
        "Records": len(mapped),
        "Unique_KOs": mapped["KO"].nunique()
    },
    {
        "Screening_stage": "Final statistical comparison",
        "Records": None,
        "Unique_KOs": len(evaluated)
    }
])

# ============================================================
# 6. Export revised supplementary table
# ============================================================

stem = "Table_S1_targeted_adaptive_gene_comparison"

sheets = {
    "Original_results": revised,
    "Initial_panel": panel,
    "Screening_summary": summary
}

for name, frame in sheets.items():
    frame.to_csv(
        OUT / f"{stem}_{name}.tsv",
        sep="\t",
        index=False
    )

revised.to_csv(
    OUT / f"{stem}.tsv",
    sep="\t",
    index=False
)

xlsx = OUT / f"{stem}.xlsx"

with pd.ExcelWriter(xlsx, engine="openpyxl") as writer:

    for name, frame in sheets.items():

        frame.to_excel(
            writer,
            sheet_name=name,
            index=False
        )

        ws = writer.sheets[name]
        ws.freeze_panes = "A2"
        ws.auto_filter.ref = ws.dimensions

        for cell in ws[1]:
            cell.font = Font(
                bold=True,
                color="FFFFFF"
            )
            cell.fill = PatternFill(
                "solid",
                fgColor="23465B"
            )
            cell.alignment = Alignment(
                vertical="center",
                wrap_text=True
            )

        ws.row_dimensions[1].height = 45

        for col in ws.columns:

            letter = get_column_letter(col[0].column)

            width = max(
                len(str(cell.value or ""))
                for cell in col
            )

            ws.column_dimensions[letter].width = min(
                max(width + 3, 14),
                65
            )

            for cell in col[1:]:
                cell.alignment = Alignment(
                    vertical="center",
                    wrap_text=True
                )

# ============================================================
# 7. Report
# ============================================================

print("\nSCREENING SUMMARY")
print(summary.to_string(index=False))

print("\nFUNCTIONAL CLASSIFICATION: INITIAL PANEL")
print(panel["Functional_category"].value_counts())

print("\nFUNCTIONAL CLASSIFICATION: EVALUATED KOs")
print(revised["Functional_category"].value_counts())

print("\nOriginal statistical results preserved: YES")
print("Original files overwritten: NO")
print("\nOutput:", xlsx)
