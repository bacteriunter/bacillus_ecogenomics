#!/usr/bin/env python3

import pandas as pd

df = pd.read_csv(
    "06_statistics/targeted_hmm_panel/targeted_kofam_environment_comparison_corrected.tsv",
    sep="\t"
)

df = df.sort_values(["q_value", "difference"], ascending=[True, False])

df = df.rename(columns={
    "KO": "KEGG_Ortholog",
    "definition": "Functional_annotation",
    "n_panaroo_gene_clusters": "Panaroo_gene_clusters",
    "saline_present": "Saline_genomes_positive",
    "non_saline_present": "Non_saline_genomes_positive",
    "saline_freq": "Saline_frequency",
    "non_saline_freq": "Non_saline_frequency",
    "difference": "Frequency_difference",
    "odds_ratio": "Odds_ratio",
    "p_value": "P_value",
    "q_value": "FDR_q_value"
})

df.to_csv(
    "supplementary/Table_S1_targeted_adaptive_gene_comparison.tsv",
    sep="\t",
    index=False
)

try:
    df.to_excel(
        "supplementary/Table_S1_targeted_adaptive_gene_comparison.xlsx",
        index=False
    )
except Exception:
    pass
