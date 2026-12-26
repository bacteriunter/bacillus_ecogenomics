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


# ============================================================
# Improved graphical presentation
# ============================================================

import numpy as np

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "pdf.fonttype": 42
})

assert mat.shape == (4, 24)
assert not mat.isna().any().any()

fig, ax = plt.subplots(figsize=(17, 6.5))

im = ax.imshow(
    mat.values,
    aspect="auto",
    cmap="Blues",
    vmin=0,
    vmax=1,
    interpolation="nearest"
)

# Functional descriptions and KEGG identifiers

ax.set_yticks(range(len(mat.index)))

ax.set_yticklabels(
    [
        f"{ko_names[k]} ({k})"
        for k in mat.index
    ],
    fontsize=11
)

# Environmental classification for each column

ax.set_xticks(range(len(mat.columns)))

ax.set_xticklabels(
    [c.rsplit("_", 1)[1] for c in mat.columns],
    fontsize=10
)

ax.tick_params(axis="x", length=0, pad=6)

# Species labels centered below each S–NS pair

for i, sp in enumerate(species_order):

    short_name = sp.replace("Bacillus ", "B. ")

    ax.text(
        2 * i + 0.5,
        -0.13,
        short_name,
        transform=ax.get_xaxis_transform(),
        ha="right",
        va="top",
        rotation=55,
        rotation_mode="anchor",
        fontstyle="italic",
        fontsize=11,
        clip_on=False
    )

# Thin separators between individual cells

for x in np.arange(0.5, len(mat.columns), 1):
    ax.axvline(
        x,
        color="white",
        linewidth=0.4,
        alpha=0.7
    )

for y in np.arange(0.5, len(mat.index), 1):
    ax.axhline(
        y,
        color="white",
        linewidth=0.6
    )

# Stronger separators between species

for x in np.arange(1.5, len(mat.columns) - 1, 2):
    ax.axvline(
        x,
        color="#666666",
        linewidth=0.9
    )

# Color scale

cbar = fig.colorbar(
    im,
    ax=ax,
    fraction=0.025,
    pad=0.025
)

cbar.set_label(
    "Proportion of genomes carrying the KO",
    fontsize=11
)

cbar.set_ticks(np.linspace(0, 1, 6))
cbar.ax.tick_params(labelsize=10)

# Environmental classification legend

fig.text(
    0.60,
    0.035,
    "S: Saline-associated     |     NS: Non-saline proxy",
    ha="center",
    fontsize=11
)

fig.subplots_adjust(
    left=0.27,
    right=0.96,
    top=0.96,
    bottom=0.36
)

# Export without overwriting the previous figure

out = "revision_R1/figures/Figure_2_revised_labels"

fig.savefig(
    out + ".png",
    dpi=600,
    bbox_inches="tight",
    facecolor="white"
)

fig.savefig(
    out + ".pdf",
    bbox_inches="tight",
    facecolor="white"
)

plt.close(fig)

print("Figure 2 successfully generated.")
print("Matrix dimensions:", mat.shape)
print("Original KO selection preserved.")
print("Original presence frequencies preserved.")
print("Original species order preserved.")
print("Output:", out + ".png")
print("Output:", out + ".pdf")
