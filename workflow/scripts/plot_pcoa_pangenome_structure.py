#!/usr/bin/env python3

import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

pcoa_file = Path("06_statistics/pangenome_structure/pcoa_coordinates.tsv")
var_file = Path("06_statistics/pangenome_structure/pcoa_variance_explained.tsv")
outdir = Path("08_figures/pcoa")
outdir.mkdir(parents=True, exist_ok=True)

pcoa = pd.read_csv(pcoa_file, sep="\t")
var = pd.read_csv(var_file, sep="\t")

xlab = f"PCoA1 ({var.loc[0, 'variance_explained']*100:.1f}%)"
ylab = f"PCoA2 ({var.loc[1, 'variance_explained']*100:.1f}%)"

def plot_by_group(column, outfile, title):
    plt.figure(figsize=(7, 6))

    groups = sorted(pcoa[column].dropna().unique())

    for g in groups:
        sub = pcoa[pcoa[column] == g]
        plt.scatter(
            sub["PCoA1"],
            sub["PCoA2"],
            label=g,
            s=45,
            alpha=0.85,
            edgecolors="black",
            linewidths=0.3
        )

    plt.xlabel(xlab)
    plt.ylabel(ylab)
    plt.title(title)
    plt.legend(
        bbox_to_anchor=(1.05, 1),
        loc="upper left",
        fontsize=8,
        frameon=False
    )
    plt.tight_layout()
    plt.savefig(outdir / outfile, dpi=600)
    plt.close()

plot_by_group(
    "environment_group",
    "pcoa_by_environment.png",
    "Pangenome structure by environmental group"
)

plot_by_group(
    "species_clean",
    "pcoa_by_species.png",
    "Pangenome structure by species"
)

print("Figures saved in", outdir)
