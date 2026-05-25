#!/usr/bin/env python3

import pandas as pd
import numpy as np
from pathlib import Path
from scipy.spatial.distance import pdist, squareform
from sklearn.decomposition import PCA

rtab_file = Path("05_pangenome/panaroo_output/gene_presence_absence.Rtab")
meta_file = Path("06_statistics/metadata/final_analysis_metadata.tsv")
outdir = Path("06_statistics/pangenome_structure")
outdir.mkdir(parents=True, exist_ok=True)

# Load data
rtab = pd.read_csv(rtab_file, sep="\t")
meta = pd.read_csv(meta_file, sep="\t", dtype=str)

# Panaroo Rtab: first column is gene, remaining columns are genomes
gene_col = rtab.columns[0]
matrix = rtab.set_index(gene_col)

# Ensure metadata order matches matrix columns
common = [acc for acc in meta["accession"] if acc in matrix.columns]
matrix = matrix[common].T
meta = meta.set_index("accession").loc[common].reset_index()

X = matrix.astype(int).values

# Jaccard distance
dist = squareform(pdist(X, metric="jaccard"))
dist_df = pd.DataFrame(dist, index=common, columns=common)
dist_df.to_csv(outdir / "jaccard_distance_matrix.tsv", sep="\t")

# PCoA via centered distance matrix
n = dist.shape[0]
D2 = dist ** 2
J = np.eye(n) - np.ones((n, n)) / n
B = -0.5 * J @ D2 @ J

eigvals, eigvecs = np.linalg.eigh(B)
idx = eigvals.argsort()[::-1]
eigvals = eigvals[idx]
eigvecs = eigvecs[:, idx]

positive = eigvals > 0
eigvals_pos = eigvals[positive]
eigvecs_pos = eigvecs[:, positive]

coords = eigvecs_pos * np.sqrt(eigvals_pos)
var_exp = eigvals_pos / eigvals_pos.sum()

pcoa = pd.DataFrame(coords[:, :5], index=common)
pcoa.columns = [f"PCoA{i+1}" for i in range(pcoa.shape[1])]
pcoa = pcoa.reset_index().rename(columns={"index": "accession"})
pcoa = pcoa.merge(meta, on="accession", how="left")
pcoa.to_csv(outdir / "pcoa_coordinates.tsv", sep="\t", index=False)

pd.DataFrame({
    "axis": [f"PCoA{i+1}" for i in range(len(var_exp))],
    "variance_explained": var_exp
}).to_csv(outdir / "pcoa_variance_explained.tsv", sep="\t", index=False)

# PERMANOVA one-factor implementation
def permanova(distance_matrix, groups, permutations=999, seed=42):
    rng = np.random.default_rng(seed)
    groups = np.array(groups)
    D2 = distance_matrix ** 2
    n = len(groups)

    def pseudo_f(g):
        unique = np.unique(g)
        ss_total = D2.sum() / n
        ss_within = 0.0
        for u in unique:
            idx = np.where(g == u)[0]
            if len(idx) > 1:
                ss_within += D2[np.ix_(idx, idx)].sum() / len(idx)
        ss_between = ss_total - ss_within
        df_between = len(unique) - 1
        df_within = n - len(unique)
        ms_between = ss_between / df_between
        ms_within = ss_within / df_within
        return ms_between / ms_within, ss_between / ss_total

    observed_f, r2 = pseudo_f(groups)

    perm_f = []
    for _ in range(permutations):
        perm = rng.permutation(groups)
        f, _ = pseudo_f(perm)
        perm_f.append(f)

    perm_f = np.array(perm_f)
    p_value = (np.sum(perm_f >= observed_f) + 1) / (permutations + 1)

    return observed_f, r2, p_value

for factor in ["environment_group", "species_clean"]:
    F, R2, p = permanova(dist, meta[factor], permutations=999, seed=42)
    pd.DataFrame([{
        "factor": factor,
        "F": F,
        "R2": R2,
        "p_value": p,
        "permutations": 999
    }]).to_csv(outdir / f"permanova_{factor}.tsv", sep="\t", index=False)

# Dispersion test: distance to group centroid in first PCoA axes
coords_for_disp = coords[:, :min(10, coords.shape[1])]

def dispersion_test(coords, groups, permutations=999, seed=42):
    rng = np.random.default_rng(seed)
    groups = np.array(groups)

    def group_disp(g):
        distances = []
        labels = []
        for u in np.unique(g):
            idx = np.where(g == u)[0]
            centroid = coords[idx].mean(axis=0)
            d = np.linalg.norm(coords[idx] - centroid, axis=1)
            distances.extend(d)
            labels.extend([u] * len(d))
        return np.array(distances), np.array(labels)

    distances, labels = group_disp(groups)

    means = pd.DataFrame({"group": labels, "distance_to_centroid": distances})
    obs_diff = means.groupby("group")["distance_to_centroid"].mean().max() - \
               means.groupby("group")["distance_to_centroid"].mean().min()

    perm_diffs = []
    for _ in range(permutations):
        perm = rng.permutation(groups)
        d, lab = group_disp(perm)
        tmp = pd.DataFrame({"group": lab, "distance_to_centroid": d})
        diff = tmp.groupby("group")["distance_to_centroid"].mean().max() - \
               tmp.groupby("group")["distance_to_centroid"].mean().min()
        perm_diffs.append(diff)

    p_value = (np.sum(np.array(perm_diffs) >= obs_diff) + 1) / (permutations + 1)
    return means, obs_diff, p_value

disp, obs_diff, p_disp = dispersion_test(
    coords_for_disp,
    meta["environment_group"],
    permutations=999,
    seed=42
)

disp.to_csv(outdir / "dispersion_environment_distances.tsv", sep="\t", index=False)

pd.DataFrame([{
    "factor": "environment_group",
    "observed_mean_distance_difference": obs_diff,
    "p_value": p_disp,
    "permutations": 999
}]).to_csv(outdir / "dispersion_environment_test.tsv", sep="\t", index=False)

print("Done.")
print("Outputs written to:", outdir)
