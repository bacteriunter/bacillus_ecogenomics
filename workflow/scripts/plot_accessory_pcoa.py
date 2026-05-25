#!/usr/bin/env python3

import pandas as pd
import numpy as np
from pathlib import Path
from scipy.spatial.distance import pdist, squareform
import matplotlib.pyplot as plt

rtab = pd.read_csv(
    "05_pangenome/panaroo_output/gene_presence_absence.Rtab",
    sep="\t"
)

meta = pd.read_csv(
    "06_statistics/metadata/final_analysis_metadata.tsv",
    sep="\t",
    dtype=str
)

outdir = Path("08_figures/pcoa")
outdir.mkdir(parents=True, exist_ok=True)

gene_col = rtab.columns[0]
matrix = rtab.set_index(gene_col)

common = [a for a in meta["accession"] if a in matrix.columns]
matrix = matrix[common]

prevalence = matrix.sum(axis=1)

filtered = matrix[
    (prevalence >= 2) &
    (prevalence <= 110)
]

print("Original clusters:", matrix.shape[0])
print("Filtered clusters:", filtered.shape[0])

X = filtered.T.astype(int).values

dist = squareform(pdist(X, metric="jaccard"))

n = dist.shape[0]
D2 = dist ** 2
J = np.eye(n) - np.ones((n, n)) / n
B = -0.5 * J @ D2 @ J

eigvals, eigvecs = np.linalg.eigh(B)
idx = eigvals.argsort()[::-1]

eigvals = eigvals[idx]
eigvecs = eigvecs[:, idx]

positive = eigvals > 0
eigvals = eigvals[positive]
eigvecs = eigvecs[:, positive]

coords = eigvecs * np.sqrt(eigvals)
var_exp = eigvals / eigvals.sum()

plot_df = pd.DataFrame({
    "accession": common,
    "PCoA1": coords[:, 0],
    "PCoA2": coords[:, 1]
}).merge(meta, on="accession")

xlab = f"PCoA1 ({var_exp[0]*100:.1f}%)"
ylab = f"PCoA2 ({var_exp[1]*100:.1f}%)"

# environment
plt.figure(figsize=(7,6))

for grp in ["saline", "non_saline"]:
    sub = plot_df[plot_df["environment_group"] == grp]
    plt.scatter(
        sub["PCoA1"],
        sub["PCoA2"],
        s=70,
        alpha=0.7,
        label=grp,
        edgecolors="black",
        linewidths=0.3
    )

plt.xlabel(xlab)
plt.ylabel(ylab)
plt.title("Accessory genome structure by environment")
plt.legend(frameon=False)
plt.tight_layout()
plt.savefig(outdir / "accessory_pcoa_environment.png", dpi=600)
plt.close()

print("Done.")
