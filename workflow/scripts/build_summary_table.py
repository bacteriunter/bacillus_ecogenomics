#!/usr/bin/env python3

import pandas as pd
from pathlib import Path
import re

out = []

meta = pd.read_csv("06_statistics/metadata/final_analysis_metadata.tsv", sep="\t", dtype=str)
out.append(["Final genomes analyzed", len(meta)])
out.append(["Saline-associated genomes", (meta["environment_group"] == "saline").sum()])
out.append(["Non-saline genomes", (meta["environment_group"] == "non_saline").sum()])
out.append(["Shared species represented", meta["species_clean"].nunique()])

summary = Path("05_pangenome/panaroo_output/summary_statistics.txt").read_text()
for line in summary.splitlines():
    if line.strip():
        parts = re.split(r"\s{2,}|\t", line.strip())
        out.append(["Panaroo: " + parts[0], parts[-1]])

env = pd.read_csv("06_statistics/pangenome_structure/permanova_environment_group.tsv", sep="\t")
sp = pd.read_csv("06_statistics/pangenome_structure/permanova_species_clean.tsv", sep="\t")
strat = pd.read_csv("06_statistics/pangenome_structure/permanova_environment_stratified_by_species.tsv", sep="\t")
target = pd.read_csv("06_statistics/targeted_hmm_panel/targeted_kofam_environment_comparison_corrected.tsv", sep="\t")

out.append(["PERMANOVA environment R2", env.loc[0, "R2"]])
out.append(["PERMANOVA environment p", env.loc[0, "p_value"]])
out.append(["PERMANOVA species R2", sp.loc[0, "R2"]])
out.append(["PERMANOVA species p", sp.loc[0, "p_value"]])
out.append(["Stratified PERMANOVA environment R2", strat.loc[0, "R2"]])
out.append(["Stratified PERMANOVA environment p", strat.loc[0, "p_value"]])
out.append(["Targeted adaptive KOs evaluated", target["KO"].nunique()])
out.append(["Significant targeted KOs after FDR correction", int((target["q_value"] < 0.05).sum())])

iqtree = Path("07_phylogeny/iqtree_core/bacillus_core90.iqtree").read_text(errors="ignore")
model = re.search(r"Model of substitution:\s+(.+)", iqtree)
lnl = re.search(r"Log-likelihood of the tree:\s+(.+)", iqtree)

if model:
    out.append(["IQ-TREE model", model.group(1)])
if lnl:
    out.append(["IQ-TREE log-likelihood", lnl.group(1)])

df = pd.DataFrame(out, columns=["Metric", "Value"])
df.to_csv("06_statistics/summary/table1_study_summary.tsv", sep="\t", index=False)

try:
    df.to_excel("06_statistics/summary/table1_study_summary.xlsx", index=False)
except Exception:
    pass
