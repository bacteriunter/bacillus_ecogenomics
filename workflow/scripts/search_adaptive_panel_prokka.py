#!/usr/bin/env python3

import pandas as pd
from pathlib import Path
import re

panel_file = Path("06_statistics/targeted_adaptive_panel/adaptive_gene_panel.tsv")
meta_file = Path("06_statistics/metadata/final_analysis_metadata.tsv")
prokka_dir = Path("04_annotation/prokka")
outdir = Path("06_statistics/targeted_adaptive_panel")
outdir.mkdir(parents=True, exist_ok=True)

panel = pd.read_csv(panel_file, sep="\t")
meta = pd.read_csv(meta_file, sep="\t", dtype=str).fillna("")

genes = panel["gene"].tolist()

rows = []

for _, m in meta.iterrows():
    acc = m["accession"]
    tsv = prokka_dir / acc / f"{acc}.tsv"

    found = {g: 0 for g in genes}

    if not tsv.exists():
        print(f"Missing TSV: {tsv}")
        continue

    ann = pd.read_csv(tsv, sep="\t", dtype=str).fillna("")

    searchable_cols = [c for c in ["gene", "product"] if c in ann.columns]

    for g in genes:
        pattern = re.compile(rf"(^|[^A-Za-z0-9_]){re.escape(g)}([^A-Za-z0-9_]|$)", re.IGNORECASE)

        hit = False
        for col in searchable_cols:
            values = ann[col].astype(str)
            if values.apply(lambda x: bool(pattern.search(x))).any():
                hit = True
                break

        found[g] = int(hit)

    row = {
        "accession": acc,
        "environment_group": m["environment_group"],
        "species_clean": m["species_clean"],
    }
    row.update(found)
    rows.append(row)

presence = pd.DataFrame(rows)
presence.to_csv(outdir / "adaptive_panel_presence_absence.tsv", sep="\t", index=False)

# Module scores
module_scores = presence[["accession", "environment_group", "species_clean"]].copy()

for module, sub in panel.groupby("module"):
    module_genes = sub["gene"].tolist()
    module_scores[module + "_count"] = presence[module_genes].sum(axis=1)
    module_scores[module + "_fraction"] = presence[module_genes].mean(axis=1)

module_scores.to_csv(outdir / "adaptive_panel_module_scores.tsv", sep="\t", index=False)

# Summary by environment
summary_rows = []

for g in genes:
    sal = presence[presence["environment_group"] == "saline"][g].sum()
    non = presence[presence["environment_group"] == "non_saline"][g].sum()
    summary_rows.append({
        "gene": g,
        "module": panel.loc[panel["gene"] == g, "module"].iloc[0],
        "saline_present": int(sal),
        "non_saline_present": int(non),
        "saline_freq": sal / (presence["environment_group"] == "saline").sum(),
        "non_saline_freq": non / (presence["environment_group"] == "non_saline").sum(),
        "difference": sal / (presence["environment_group"] == "saline").sum() - non / (presence["environment_group"] == "non_saline").sum()
    })

summary = pd.DataFrame(summary_rows)
summary.to_csv(outdir / "adaptive_panel_gene_summary.tsv", sep="\t", index=False)

print("Presence matrix:", presence.shape)
print("Module scores written.")
print("\nTop differences:")
print(summary.reindex(summary["difference"].abs().sort_values(ascending=False).index).head(20).to_string(index=False))
