#!/usr/bin/env python3

import pandas as pd
import numpy as np
from pathlib import Path

outdir = Path("revision_R1/results")

# Cargar clasificación estricta aprobada
meta = pd.read_csv(
    outdir / "04_metadata_review_proposed.tsv",
    sep="\t", dtype=str
).fillna("")

meta = meta[
    meta["strict_eligible"].str.lower() == "true"
].copy()

assert len(meta) == 41
assert meta["accession"].is_unique

# Grupos definidos por la clasificación estricta
groups = meta["strict_classification"].values
strata = meta["species_clean"].values

# Cargar matriz de distancias original
dist = pd.read_csv(
    "06_statistics/pangenome_structure/jaccard_distance_matrix.tsv",
    sep="\t", index_col=0
)

accessions = meta["accession"].tolist()

D = dist.loc[accessions, accessions].values

# Verificar composición del subconjunto
composition = pd.crosstab(
    meta["species_clean"],
    meta["strict_classification"]
)

assert composition.shape == (7, 2)
assert (composition > 0).all().all()

# Función PERMANOVA del análisis original
def pseudo_f(distance_matrix, groups):

    groups = np.array(groups)
    D2 = distance_matrix ** 2
    n = len(groups)

    unique = np.unique(groups)
    ss_total = D2.sum() / n
    ss_within = 0.0

    for u in unique:
        idx = np.where(groups == u)[0]

        if len(idx) > 1:
            ss_within += (
                D2[np.ix_(idx, idx)].sum() / len(idx)
            )

    ss_between = ss_total - ss_within
    df_between = len(unique) - 1
    df_within = n - len(unique)

    F = (
        (ss_between / df_between) /
        (ss_within / df_within)
    )

    R2 = ss_between / ss_total

    return F, R2

# Estadísticos observados
obs_f, obs_r2 = pseudo_f(D, groups)

# Permutaciones restringidas por especie
rng = np.random.default_rng(42)
perm_f = []

for _ in range(999):

    perm_groups = groups.copy()

    for sp in np.unique(strata):
        idx = np.where(strata == sp)[0]
        perm_groups[idx] = rng.permutation(
            perm_groups[idx]
        )

    f, _ = pseudo_f(D, perm_groups)
    perm_f.append(f)

perm_f = np.array(perm_f)

p_value = (np.sum(perm_f >= obs_f) + 1) / 1000

# Resultados
result = pd.DataFrame([{
    "analysis": "strict_metadata_sensitivity",
    "genomes": len(meta),
    "species": meta["species_clean"].nunique(),
    "factor": "strict_classification",
    "strata": "species_clean",
    "F": obs_f,
    "R2": obs_r2,
    "R2_percent": obs_r2 * 100,
    "p_value": p_value,
    "permutations": 999
}])

# Guardar archivos independientes
result.to_csv(
    outdir / "05_strict_sensitivity_permanova.tsv",
    sep="\t", index=False
)

composition.to_csv(
    outdir / "05_strict_dataset_composition.tsv",
    sep="\t"
)

meta.to_csv(
    outdir / "05_strict_analysis_metadata.tsv",
    sep="\t", index=False
)

print("\nSTRICT DATASET COMPOSITION")
print(composition)

print("\nSENSITIVITY ANALYSIS")
print(result.to_string(index=False))

