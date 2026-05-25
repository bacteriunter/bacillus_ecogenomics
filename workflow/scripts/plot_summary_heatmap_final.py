#!/usr/bin/env python3

import pandas as pd
import matplotlib.pyplot as plt

presence = pd.read_csv(
    "06_statistics/targeted_hmm_panel/targeted_kofam_presence_long.tsv",
    sep="\t",
    dtype=str
)

meta = pd.read_csv(
    "06_statistics/metadata/final_analysis_metadata.tsv",
    sep="\t",
    dtype=str
)

presence["presence"] = presence["presence"].astype(int)

df = presence.merge(
    meta[["accession", "species_clean", "environment_group"]],
    on="accession"
)

informative_kos = [
    "K05845",
    "K01546",
    "K03386",
    "K02484"
]

df = df[df["KO"].isin(informative_kos)].copy()

summary = (
    df.groupby(["KO", "species_clean", "environment_group"])["presence"]
    .mean()
    .reset_index()
)

short_species = {
    "Bacillus velezensis": "velez",
    "Bacillus safensis": "safe",
    "Bacillus subtilis": "subt",
    "Bacillus altitudinis": "alti",
    "Bacillus paralicheniformis": "parali",
    "Bacillus licheniformis": "lich",
    "Bacillus pumilus": "pumi",
    "Bacillus inaquosorum": "inaq",
    "Bacillus halotolerans": "halo",
    "Bacillus amyloliquefaciens": "amyl",
    "Bacillus pacificus": "paci",
    "Bacillus vallismortis": "vall"
}

summary["species_short"] = summary["species_clean"].map(short_species)

summary["col"] = (
    summary["species_short"]
    + "_"
    + summary["environment_group"].replace({
        "saline": "S",
        "non_saline": "NS"
    })
)

species_order = meta["species_clean"].drop_duplicates().tolist()

col_order = []
for sp in species_order:
    s = short_species[sp]
    col_order.extend([f"{s}_S", f"{s}_NS"])

mat = summary.pivot(index="KO", columns="col", values="presence")
mat = mat.loc[informative_kos, [c for c in col_order if c in mat.columns]]

ko_names = {
    "K05845": "Osmoprotectant transport",
    "K01546": "Potassium transport",
    "K03386": "Peroxiredoxin",
    "K02484": "OmpR-family sensor kinase"
}

plt.figure(figsize=(14, 4.2))

im = plt.imshow(
    mat.values,
    aspect="auto",
    cmap="Blues",
    vmin=0,
    vmax=1
)

plt.yticks(
    range(len(mat.index)),
    [ko_names[k] for k in mat.index],
    fontsize=11
)

plt.xticks(
    range(len(mat.columns)),
    mat.columns,
    rotation=90,
    fontsize=9
)

cbar = plt.colorbar(im)
cbar.set_label("Presence frequency", fontsize=11)

plt.tight_layout()

plt.savefig(
    "08_figures/targeted_summary_heatmap_final.png",
    dpi=600,
    bbox_inches="tight"
)

plt.close()
