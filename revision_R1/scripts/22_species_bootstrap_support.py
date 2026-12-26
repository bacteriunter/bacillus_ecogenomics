#!/usr/bin/env python3

from pathlib import Path
from Bio import Phylo
import pandas as pd

BASE = Path.home() / "bacillus_ecogenomics"

TREE = BASE / "07_phylogeny/iqtree_core/bacillus_core90.treefile"
META = BASE / "06_statistics/metadata/final_analysis_metadata.tsv"

# 1. Cargar árbol y metadatos originales

tree = Phylo.read(TREE, "newick")
meta = pd.read_csv(META, sep="\t", dtype=str)

tips = {tip.name for tip in tree.get_terminals()}

assert len(tree.get_terminals()) == 112
assert len(tips) == 112
assert meta["accession"].is_unique
assert tips == set(meta["accession"])
assert meta["species_clean"].nunique() == 12

# 2. Recuperar biparticiones y soporte de ramas

splits = {}

for clade in tree.find_clades():

    if clade.is_terminal() or clade is tree.root:
        continue

    descendants = {
        tip.name for tip in clade.get_terminals()
    }

    complement = tips - descendants

    for side in [descendants, complement]:

        key = frozenset(side)

        splits.setdefault(key, [])

        if clade.confidence is not None:
            splits[key].append(float(clade.confidence))

# 3. Identificar ramas que delimitan cada especie

rows = []

for species, group in meta.groupby("species_clean"):

    accessions = frozenset(group["accession"])

    recovered = accessions in splits
    scores = sorted(set(splits.get(accessions, [])))

    support = scores[0] if len(scores) == 1 else None

    rows.append({
        "Species": species,
        "Genomes": len(accessions),
        "Exclusive_species_split": recovered,
        "Ultrafast_bootstrap": support,
        "Recovered_support_values": ";".join(
            str(x) for x in scores
        )
    })

results = pd.DataFrame(rows)

# 4. Mostrar resultados

print("\nSPECIES-LEVEL BOOTSTRAP SUPPORT")
print("=" * 80)
print(results.to_string(index=False))

supported = results["Ultrafast_bootstrap"].dropna()

print("\nSUMMARY")
print("=" * 80)

print("Total genomes:", len(tips))
print("Total species:", len(results))
print("Exclusive species splits:",
      results["Exclusive_species_split"].sum())

print("Species with recovered support:", len(supported))

if len(supported):

    print("Minimum support:", supported.min())
    print("Maximum support:", supported.max())
    print("Median support:", supported.median())
    print("Mean support:", round(supported.mean(), 4))
    print("Support >= 95%:", (supported >= 95).sum())
    print("Support = 100%:", (supported == 100).sum())

print("\nOriginal tree modified: NO")
print("Phylogenetic reconstruction repeated: NO")

