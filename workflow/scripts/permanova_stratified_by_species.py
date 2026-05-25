#!/usr/bin/env python3

import pandas as pd
import numpy as np
from pathlib import Path

dist_file = Path("06_statistics/pangenome_structure/jaccard_distance_matrix.tsv")
meta_file = Path("06_statistics/metadata/final_analysis_metadata.tsv")
outdir = Path("06_statistics/pangenome_structure")
outdir.mkdir(parents=True, exist_ok=True)

dist_df = pd.read_csv(dist_file, sep="\t", index_col=0)
meta = pd.read_csv(meta_file, sep="\t", dtype=str).fillna("")

common = [a for a in meta["accession"] if a in dist_df.index]
meta = meta.set_index("accession").loc[common].reset_index()
D = dist_df.loc[common, common].values

groups = meta["environment_group"].values
strata = meta["species_clean"].values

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
            ss_within += D2[np.ix_(idx, idx)].sum() / len(idx)

    ss_between = ss_total - ss_within
    df_between = len(unique) - 1
    df_within = n - len(unique)

    return (ss_between / df_between) / (ss_within / df_within), ss_between / ss_total

obs_f, obs_r2 = pseudo_f(D, groups)

rng = np.random.default_rng(42)
perm_f = []

for _ in range(999):
    perm_groups = groups.copy()

    for sp in np.unique(strata):
        idx = np.where(strata == sp)[0]
        perm_groups[idx] = rng.permutation(perm_groups[idx])

    f, _ = pseudo_f(D, perm_groups)
    perm_f.append(f)

perm_f = np.array(perm_f)
p_value = (np.sum(perm_f >= obs_f) + 1) / 1000

out = pd.DataFrame([{
    "factor": "environment_group",
    "strata": "species_clean",
    "F": obs_f,
    "R2": obs_r2,
    "p_value": p_value,
    "permutations": 999
}])

out.to_csv(outdir / "permanova_environment_stratified_by_species.tsv", sep="\t", index=False)

print(out.to_string(index=False))
