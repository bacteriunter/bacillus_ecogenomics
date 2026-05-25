#!/usr/bin/env python3

import pandas as pd
from pathlib import Path
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

meta = pd.read_csv("06_statistics/metadata/final_analysis_metadata.tsv", sep="\t", dtype=str).fillna("")
hits = pd.read_csv("06_statistics/targeted_hmm_panel/targeted_kofam_best_hits.tsv", sep="\t", dtype=str).fillna("")
gene_data = pd.read_csv("05_pangenome/panaroo_output/gene_data.csv", dtype=str).fillna("")
gpa = pd.read_csv("05_pangenome/panaroo_output/gene_presence_absence.csv", dtype=str).fillna("")
ko_list = pd.read_csv("04_annotation/kofam/ko_list", sep="\t", dtype=str).fillna("")

outdir = Path("06_statistics/targeted_hmm_panel")
outdir.mkdir(parents=True, exist_ok=True)

accessions = meta["accession"].tolist()
saline = meta.loc[meta["environment_group"] == "saline", "accession"].tolist()
non = meta.loc[meta["environment_group"] == "non_saline", "accession"].tolist()

ko_defs = dict(zip(ko_list["knum"], ko_list["definition"]))

# protein_id from hmmsearch = gene_data clustering_id
protein_to_annotation = dict(zip(gene_data["clustering_id"], gene_data["annotation_id"]))

hits["annotation_id"] = hits["protein_id"].map(protein_to_annotation)
hits = hits.dropna(subset=["annotation_id"]).copy()

# Build annotation_id -> Panaroo gene row index
annotation_to_gene = {}

genome_cols = [c for c in gpa.columns if c in accessions]

for idx, row in gpa.iterrows():
    gene_cluster_name = row["Gene"]
    for acc in genome_cols:
        cell = row[acc]
        if cell:
            # Cells can contain one or more IDs separated by tabs/semicolons in some outputs
            ids = str(cell).replace(";", "\t").split("\t")
            for x in ids:
                x = x.strip()
                if x:
                    annotation_to_gene[x] = gene_cluster_name

hits["panaroo_gene"] = hits["annotation_id"].map(annotation_to_gene)
hits = hits.dropna(subset=["panaroo_gene"]).copy()

hits.to_csv(outdir / "targeted_kofam_hits_mapped_to_panaroo.tsv", sep="\t", index=False)

# KO -> set of Panaroo gene rows
ko_to_genes = hits.groupby("KO")["panaroo_gene"].apply(lambda x: sorted(set(x))).to_dict()

rows = []
ko_presence_rows = []

for ko, genes in ko_to_genes.items():
    sub = gpa[gpa["Gene"].isin(genes)].copy()

    presence_by_genome = {}
    for acc in accessions:
        presence_by_genome[acc] = int(sub[acc].astype(str).ne("").any())

    saline_present = sum(presence_by_genome[a] for a in saline)
    non_present = sum(presence_by_genome[a] for a in non)

    saline_absent = len(saline) - saline_present
    non_absent = len(non) - non_present

    odds, p = fisher_exact([[saline_present, saline_absent],
                            [non_present, non_absent]])

    rows.append({
        "KO": ko,
        "definition": ko_defs.get(ko, ""),
        "n_panaroo_gene_clusters": len(genes),
        "saline_present": saline_present,
        "non_saline_present": non_present,
        "saline_freq": saline_present / len(saline),
        "non_saline_freq": non_present / len(non),
        "difference": saline_present / len(saline) - non_present / len(non),
        "odds_ratio": odds,
        "p_value": p
    })

    for acc in accessions:
        ko_presence_rows.append({
            "accession": acc,
            "KO": ko,
            "presence": presence_by_genome[acc]
        })

res = pd.DataFrame(rows)

if len(res) > 0:
    res["q_value"] = multipletests(res["p_value"], method="fdr_bh")[1]
    res = res.sort_values(["q_value", "p_value", "KO"])
else:
    res["q_value"] = []

res.to_csv(outdir / "targeted_kofam_environment_comparison_corrected.tsv", sep="\t", index=False)

presence = pd.DataFrame(ko_presence_rows)
presence.to_csv(outdir / "targeted_kofam_presence_long.tsv", sep="\t", index=False)

print("Mapped HMM hits:", len(hits))
print("KOs detected:", res["KO"].nunique() if len(res) else 0)
print()
print(res.to_string(index=False))
