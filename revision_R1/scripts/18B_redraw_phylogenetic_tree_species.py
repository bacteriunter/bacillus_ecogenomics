#!/usr/bin/env python3

from pathlib import Path
from collections import Counter
from Bio import Phylo
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

# ============================================================
# 1. Input and output files
# ============================================================

BASE = Path.home() / "bacillus_ecogenomics"

TREE_FILE = (
    BASE / "07_phylogeny/iqtree_core/bacillus_core90.treefile"
)

ITOL_DIR = BASE / "07_phylogeny/itol_final"

OUTDIR = BASE / "revision_R1/figures"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUTNAME = OUTDIR / "Figure_1_phylogenetic_tree_species"

# ============================================================
# 2. Graphical parameters
# ============================================================

FIGSIZE = (20, 22)
DPI = 600

LABEL_SIZE = 7
SUPPORT_SIZE = 5.5
BRANCH_WIDTH = 0.75

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "pdf.fonttype": 42,
    "svg.fonttype": "none"
})

# ============================================================
# 3. Read original trees
# ============================================================

tree = Phylo.read(TREE_FILE, "newick")

itol_tree = Phylo.read(
    ITOL_DIR / "bacillus_phylogeny_final.tree",
    "newick"
)

# Match the two trees recursively.
# Only terminal identifiers are expected to differ.

tip_mapping = {}

def match_nodes(original, annotated):

    if len(original.clades) != len(annotated.clades):
        raise ValueError("Tree structures differ.")

    if not np.isclose(
        original.branch_length or 0,
        annotated.branch_length or 0,
        rtol=1e-9,
        atol=1e-12
    ):
        raise ValueError("Branch lengths differ.")

    if original.confidence != annotated.confidence:
        raise ValueError("Branch-support values differ.")

    if original.is_terminal():
        tip_mapping[original.name] = annotated.name
        return

    for a, b in zip(original.clades, annotated.clades):
        match_nodes(a, b)

match_nodes(tree.root, itol_tree.root)

tips = tree.get_terminals()
n = len(tips)

assert n == 112
assert len(tip_mapping) == n
assert len(set(tip_mapping.values())) == n

# ============================================================
# 4. Read original iTOL annotations
# ============================================================

def read_itol(path, colorstrip=True):

    records = {}
    in_data = False

    with open(path, encoding="utf-8") as f:

        for line in f:

            line = line.strip()

            if line == "DATA":
                in_data = True
                continue

            if not in_data or not line:
                continue

            if colorstrip:
                key, color, label = line.split(maxsplit=2)
                records[key] = (color, label)
            else:
                key, label = line.split(maxsplit=1)
                records[key] = label

    return records

species = read_itol(
    ITOL_DIR / "species_final.txt"
)

environment = read_itol(
    ITOL_DIR / "environment_final.txt"
)

labels = read_itol(
    ITOL_DIR / "labels_final.txt",
    colorstrip=False
)

assert set(tip_mapping.values()) == set(species)
assert set(tip_mapping.values()) == set(environment)
assert set(tip_mapping.values()) == set(labels)

species_palette = {
    label: color
    for color, label in species.values()
}

environment_palette = {
    label: color
    for color, label in environment.values()
}

assert len(species_palette) == 12

# ============================================================
# 5. Circular phylogram coordinates
# ============================================================

# Branch lengths are preserved.
# Angular positions are assigned for visualization only.

depths = tree.depths()
max_depth = max(depths[t] for t in tips)

gap = np.deg2rad(14)

angles = np.linspace(
    gap / 2,
    2 * np.pi - gap / 2,
    n
)

theta = {
    tip: angle
    for tip, angle in zip(tips, angles)
}

for node in tree.get_nonterminals(order="postorder"):

    theta[node] = np.mean([
        theta[child] for child in node.clades
    ])

radius = {
    node: depth / max_depth
    for node, depth in depths.items()
}

# ============================================================
# 6. Draw phylogenetic branches
# ============================================================

fig = plt.figure(figsize=FIGSIZE)

ax = fig.add_axes(
    [0.035, 0.16, 0.93, 0.81],
    projection="polar"
)

ax.set_theta_zero_location("N")
ax.set_theta_direction(-1)
ax.set_ylim(0, 1.65)
ax.set_axis_off()

for parent in tree.get_nonterminals():

    rp = radius[parent]

    child_angles = [
        theta[child] for child in parent.clades
    ]

    arc = np.linspace(
        min(child_angles),
        max(child_angles),
        100
    )

    ax.plot(
        arc,
        np.full_like(arc, rp),
        color="#303030",
        linewidth=BRANCH_WIDTH,
        zorder=2
    )

    for child in parent.clades:

        a = theta[child]
        rc = radius[child]

        ax.plot(
            [a, a],
            [rp, rc],
            color="#303030",
            linewidth=BRANCH_WIDTH,
            zorder=2
        )

# ============================================================
# 7. Branch-support values
# ============================================================

support_values = []

for node in tree.get_nonterminals():

    if node is tree.root:
        continue

    if node.confidence is None:
        continue

    value = int(round(node.confidence))
    support_values.append(value)

    ax.annotate(
        str(value),
        xy=(theta[node], radius[node]),
        xytext=(2, 2),
        textcoords="offset points",
        fontsize=SUPPORT_SIZE,
        color="#222222",
        ha="left",
        va="bottom",
        bbox={
            "facecolor": "white",
            "edgecolor": "none",
            "alpha": 0.85,
            "pad": 0.15
        },
        zorder=5
    )

# ============================================================
# 8. Species and environmental annotation rings
# ============================================================

angular_width = (angles[1] - angles[0]) * 0.96

for tip in tips:

    accession = tip.name
    identifier = tip_mapping[accession]

    a = theta[tip]
    r = radius[tip]

    species_color, species_name = species[identifier]
    env_color, env_name = environment[identifier]

    # Dashed guides are graphical connectors,
    # not additional evolutionary branch lengths.

    ax.plot(
        [a, a],
        [r, 1.035],
        color="#BBBBBB",
        linewidth=0.45,
        linestyle=":",
        zorder=1
    )

    # Inner ring: species

    ax.bar(
        a,
        0.045,
        width=angular_width,
        bottom=1.045,
        color=species_color,
        edgecolor="none"
    )

    # Outer ring: environmental classification

    ax.bar(
        a,
        0.045,
        width=angular_width,
        bottom=1.105,
        color=env_color,
        edgecolor="none"
    )

    # Scientific species labels

    degrees = np.rad2deg(a)
    rotation = 90 - degrees
    alignment = "left"

    if 180 < degrees < 360:
        rotation += 180
        alignment = "right"

    ax.text(
        a,
        1.175,
        labels[identifier],
        fontsize=LABEL_SIZE,
        fontstyle="italic",
        rotation=rotation,
        rotation_mode="anchor",
        ha=alignment,
        va="center",
        color="#222222"
    )

# ============================================================
# 9. Legends
# ============================================================

species_handles = []

for name, color in sorted(species_palette.items()):

    species_handles.append(
        Patch(
            facecolor=color,
            edgecolor="none",
            label=name
        )
    )

species_legend = fig.legend(
    handles=species_handles,
    title="Species (inner ring)",
    loc="lower center",
    bbox_to_anchor=(0.5, 0.055),
    ncol=4,
    frameon=False,
    fontsize=12,
    title_fontsize=13
)

for text in species_legend.get_texts():
    text.set_fontstyle("italic")

environment_names = {
    "saline": "Saline-associated",
    "non_saline": "Non-saline proxy"
}

environment_handles = [
    Patch(
        facecolor=color,
        edgecolor="none",
        label=environment_names.get(name, name)
    )
    for name, color in environment_palette.items()
]

fig.legend(
    handles=environment_handles,
    title="Environmental classification (outer ring)",
    loc="lower center",
    bbox_to_anchor=(0.5, 0.017),
    ncol=2,
    frameon=False,
    fontsize=12,
    title_fontsize=13
)

# ============================================================
# 10. Scale bar
# ============================================================

scale_length = 0.05

# Convert evolutionary distance to normalized radial units.

normalized_scale = scale_length / max_depth

# Convert radial units to figure coordinates.

bbox = ax.get_position()
radial_extent = ax.get_ylim()[1]

scale_width = (
    normalized_scale * bbox.width /
    (2 * radial_extent)
)

x0 = 0.075
y0 = 0.145

fig.add_artist(
    Line2D(
        [x0, x0 + scale_width],
        [y0, y0],
        transform=fig.transFigure,
        color="black",
        linewidth=1.5
    )
)

fig.text(
    x0 + scale_width / 2,
    y0 - 0.008,
    "0.05 substitutions/site",
    fontsize=10,
    ha="center"
)

fig.text(
    0.5,
    0.985,
    "Core-genome phylogeny",
    ha="center",
    va="top",
    fontsize=17,
    fontweight="bold"
)

fig.text(
    0.5,
    0.965,
    "236 core loci | 198,094 nucleotide sites | "
    "1,000 ultrafast bootstrap replicates",
    ha="center",
    va="top",
    fontsize=12
)

# ============================================================
# 11. Export revised figure
# ============================================================

fig.savefig(
    OUTNAME.with_suffix(".pdf"),
    facecolor="white",
    bbox_inches="tight"
)

fig.savefig(
    OUTNAME.with_suffix(".png"),
    dpi=DPI,
    facecolor="white",
    bbox_inches="tight"
)

plt.close(fig)

# ============================================================
# 12. Summary
# ============================================================

print("\nFIGURE 1 — REVISED PHYLOGENETIC TREE")
print("-" * 55)

print("Genomes:", n)
print("Species:", len(species_palette))
print("Tree correspondence: verified")
print("Original branch lengths: preserved")
print("Original branch supports: preserved")
print("Displayed support values:", len(support_values))

if support_values:
    print("Minimum bootstrap:", min(support_values))
    print("Maximum bootstrap:", max(support_values))

print("\nEnvironmental groups:")

for name, count in sorted(
    Counter(label for _, label in environment.values()).items()
):
    print(name, count)

print("\nOutput files:")
print(OUTNAME.with_suffix(".pdf"))
print(OUTNAME.with_suffix(".png"))

print("\nCompleted successfully.")
