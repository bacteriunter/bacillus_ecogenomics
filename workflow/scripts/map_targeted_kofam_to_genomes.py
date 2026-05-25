#!/usr/bin/env python3

import pandas as pd
from pathlib import Path
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

meta = pd.read_csv("06_statistics/metadata/final_analysis_metadata.tsv", sep="\t", dtype=str)
gene_data = pd.read_csv("05_pangenome/panaroo_output/gene_data.csv", dtype=str)
hits = pd.read_csv("06_statistics/targeted_hmm_panel/targeted_kofam_best_hits.tsv", sep="\t", dtype=str)
ko_list = pd.read_csv("04_annotation/kofam/ko_list", sep="\t", dtype=str)

ko_defs = dict(zip(ko_list["knum"], ko_list["definition"]))

# Map clustering_id -> genomes
cluster_to_genomes = (
    gene_data.groupby("clustering_id")["gff_file"]
    .apply(set)
    .to_dict()
)

meta_lookup = meta.set_index("accession")

rows = []

saline_total = (meta["environment_group"] == "saline").sum()
non_total = (meta["environment_group"] == "non_saline").sum()

for _, hit in hits.iterrows():
    cluster = hit["protein_id"]
    ko = hit["KO"]

    genomes = cluster_to_genomes.get(cluster, set())

    saline = 0
    non = 0

    for g in genomes:
        if g not in meta_lookup.index:
            continue
        env = meta_lookup.loc[g, "environment_group"]
        if env == "saline":
            saline += 1
        elif env == "non_saline":
            non += 1

    a = saline
    b = saline_total - saline
    c = non
    d = non_total - non

    _, p = fisher_exact([[a, b], [c, d]])

    rows.append({
        "KO": ko,
        "definition": ko_defs.get(ko, ""),
        "saline_present": saline,
        "non_saline_present": non,
        "saline_freq": saline / saline_total,
        "non_saline_freq": non / non_total,
        "difference": saline / saline_total - non / non_total,
        "p_value": p
    })

df = pd.DataFrame(rows)

# collapse duplicated KO entries
df = (
    df.groupby(["KO", "definition"], as_index=False)
    .agg({
        "saline_present": "max",
        "non_saline_present": "max",
        "saline_freq": "max",
        "non_saline_freq": "max",
        "difference": "max",
        "p_value": "min"
    })
)

df["q_value"] = multipletests(df["p_value"], method="fdr_bh")[1]

df = df.sort_values("q_value")

outdir = Path("06_statistics/targeted_hmm_panel")
df.to_csv(outdir / "targeted_kofam_environment_comparison.tsv", sep="\t", index=False)

print(df.to_string(index=False))
