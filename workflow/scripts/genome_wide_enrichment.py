#!/usr/bin/env python3

import pandas as pd
import numpy as np
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
from pathlib import Path

rtab = pd.read_csv(
    "05_pangenome/panaroo_output/gene_presence_absence.Rtab",
    sep="\t"
)

meta = pd.read_csv(
    "06_statistics/metadata/final_analysis_metadata.tsv",
    sep="\t",
    dtype=str
)

outdir = Path("06_statistics/enrichment")
outdir.mkdir(parents=True, exist_ok=True)

gene_col = rtab.columns[0]
matrix = rtab.set_index(gene_col)

saline = meta[meta["environment_group"] == "saline"]["accession"].tolist()
non = meta[meta["environment_group"] == "non_saline"]["accession"].tolist()

common = [c for c in matrix.columns if c in saline + non]
matrix = matrix[common]

results = []

for gene, row in matrix.iterrows():
    saline_present = int(row[saline].sum())
    saline_absent = len(saline) - saline_present

    non_present = int(row[non].sum())
    non_absent = len(non) - non_present

    table = [
        [saline_present, saline_absent],
        [non_present, non_absent]
    ]

    try:
        odds, p = fisher_exact(table)
    except:
        odds, p = np.nan, 1.0

    prevalence_diff = (saline_present / len(saline)) - (non_present / len(non))

    results.append([
        gene,
        saline_present,
        non_present,
        odds,
        p,
        prevalence_diff
    ])

res = pd.DataFrame(
    results,
    columns=[
        "gene_cluster",
        "saline_present",
        "non_saline_present",
        "odds_ratio",
        "p_value",
        "prevalence_difference"
    ]
)

res["fdr_q"] = multipletests(
    res["p_value"],
    method="fdr_bh"
)[1]

res = res.sort_values("fdr_q")

res.to_csv(
    outdir / "genome_wide_fisher_enrichment.tsv",
    sep="\t",
    index=False
)

sig = res[res["fdr_q"] < 0.05]

sig.to_csv(
    outdir / "significant_gene_clusters.tsv",
    sep="\t",
    index=False
)

print("Total clusters tested:", len(res))
print("Significant after FDR < 0.05:", len(sig))

if len(sig) > 0:
    print(sig.head(20).to_string(index=False))
