#!/usr/bin/env python3

import os

os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"

from pathlib import Path
import numpy as np
import pandas as pd

from Bio import Phylo
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import minimize_scalar

# --------------------------------------------------
# 1. Configuration
# --------------------------------------------------

BASE = Path.home() / "bacillus_ecogenomics"

META = BASE / "06_statistics/metadata/final_analysis_metadata.tsv"
DIST = BASE / "06_statistics/pangenome_structure/jaccard_distance_matrix.tsv"
TREE = BASE / "07_phylogeny/iqtree_core/bacillus_core90.treefile"

OUT = BASE / "revision_R1/results"
OUT.mkdir(parents=True, exist_ok=True)

SEED = 42
BOOTSTRAPS = 999

rng = np.random.default_rng(SEED)

# --------------------------------------------------
# 2. Load original dataset
# --------------------------------------------------

meta = pd.read_csv(META, sep="\t")
accessions = meta["accession"].tolist()

dist = pd.read_csv(DIST, sep="\t", index_col=0)
D = dist.loc[accessions, accessions].to_numpy(float)

tree = Phylo.read(TREE, "newick")
tips = {t.name: t for t in tree.get_terminals()}

n = len(accessions)

assert n == 112
assert meta["species_clean"].nunique() == 12
assert set(accessions) == set(tips)
assert np.allclose(D, D.T)
assert np.allclose(np.diag(D), 0)

# --------------------------------------------------
# 3. Patristic distance matrix
# --------------------------------------------------

print("Calculating patristic distances...", flush=True)

P = np.zeros((n, n))

for i in range(n):
    for j in range(i + 1, n):
        value = tree.distance(
            tips[accessions[i]],
            tips[accessions[j]]
        )
        P[i, j] = P[j, i] = value

pd.DataFrame(
    P,
    index=accessions,
    columns=accessions
).to_csv(
    OUT / "07_patristic_distance_matrix.tsv",
    sep="\t"
)

# --------------------------------------------------
# 4. Principal coordinates analysis
# --------------------------------------------------

H = np.eye(n) - np.ones((n, n)) / n
G = -0.5 * H @ (D ** 2) @ H

eigenvalues, eigenvectors = np.linalg.eigh(G)

order = np.argsort(eigenvalues)[::-1]
eigenvalues = eigenvalues[order]
eigenvectors = eigenvectors[:, order]

tol = max(abs(eigenvalues)) * 1e-10

positive = eigenvalues > tol
negative = eigenvalues < -tol

Y = (
    eigenvectors[:, positive]
    * np.sqrt(eigenvalues[positive])
)

q = Y.shape[1]

positive_sum = eigenvalues[positive].sum()
negative_sum = abs(eigenvalues[negative]).sum()

negative_fraction = (
    negative_sum / (positive_sum + negative_sum)
)

print("Positive PCoA axes:", q)
print("Negative PCoA axes:", negative.sum())
print("Negative inertia fraction:", negative_fraction)

# --------------------------------------------------
# 5. Reduced and full models
# --------------------------------------------------

species = pd.get_dummies(
    meta["species_clean"],
    drop_first=True,
    dtype=float
).to_numpy()

environment = (
    meta["environment_group"] == "saline"
).astype(float).to_numpy()

X0 = np.column_stack([
    np.ones(n),
    species
])

X1 = np.column_stack([
    X0,
    environment
])

rank0 = np.linalg.matrix_rank(X0)
rank1 = np.linalg.matrix_rank(X1)

df_environment = rank1 - rank0
df_residual = n - rank1

assert df_environment == 1

# --------------------------------------------------
# 6. Phylogenetic covariance
# --------------------------------------------------

scale = np.median(P[P > 0])
P_scaled = P / scale

def covariance(log_alpha):

    alpha = np.exp(log_alpha)

    C = np.exp(-alpha * P_scaled)

    # Numerical stabilization
    C += np.eye(n) * 1e-8

    return C

def fit_gls(Y_data, X, L):

    Yw = solve_triangular(
        L, Y_data, lower=True
    )

    Xw = solve_triangular(
        L, X, lower=True
    )

    beta = np.linalg.lstsq(
        Xw, Yw, rcond=None
    )[0]

    residuals = Yw - Xw @ beta

    rss = np.sum(residuals ** 2)

    return rss, beta, residuals

# --------------------------------------------------
# 7. Estimate correlation decay under null model
# --------------------------------------------------

def objective(log_alpha, Y_data):

    C = covariance(log_alpha)
    L = cholesky(C, lower=True)

    rss, _, _ = fit_gls(Y_data, X0, L)

    logdet = 2 * np.log(np.diag(L)).sum()

    # Working isotropic multivariate Gaussian likelihood
    return (
        q * logdet
        + n * q * np.log(
            max(rss / (n * q), 1e-300)
        )
    )

def estimate_alpha(Y_data):

    fit = minimize_scalar(
        objective,
        args=(Y_data,),
        bounds=(-8, 12),
        method="bounded",
        options={"xatol": 1e-4}
    )

    if not fit.success:
        raise RuntimeError(
            "Correlation optimization failed"
        )

    return fit.x

print("Estimating phylogenetic correlation...", flush=True)

log_alpha = estimate_alpha(Y)
alpha = np.exp(log_alpha)

C = covariance(log_alpha)
L = cholesky(C, lower=True)

# --------------------------------------------------
# 8. Observed environmental effect
# --------------------------------------------------

def test_statistic(Y_data, L_data):

    rss0, _, _ = fit_gls(Y_data, X0, L_data)
    rss1, _, _ = fit_gls(Y_data, X1, L_data)

    ss_environment = max(rss0 - rss1, 0.0)

    F = (
        (ss_environment / df_environment)
        / (rss1 / df_residual)
    )

    partial_R2 = ss_environment / rss0

    return F, partial_R2, rss0, rss1

F_obs, R2_obs, rss0, rss1 = test_statistic(Y, L)

_, beta0, residuals0 = fit_gls(Y, X0, L)

# Estimate covariance between response coordinates
Sigma = (
    residuals0.T @ residuals0
    / (n - rank0)
)

# Positive semidefinite square root
svals, svecs = np.linalg.eigh(Sigma)
svals = np.maximum(svals, 0.0)

Sigma_half = (
    svecs * np.sqrt(svals)
) @ svecs.T

Y_null = X0 @ beta0

# --------------------------------------------------
# 9. Parametric bootstrap under reduced model
# --------------------------------------------------

print("Running parametric bootstrap...", flush=True)

F_boot = np.empty(BOOTSTRAPS)

for b in range(BOOTSTRAPS):

    Z = rng.standard_normal((n, q))

    Y_sim = (
        Y_null
        + L @ Z @ Sigma_half.T
    )

    # Re-estimate phylogenetic decay for each replicate
    log_alpha_sim = estimate_alpha(Y_sim)

    L_sim = cholesky(
        covariance(log_alpha_sim),
        lower=True
    )

    F_boot[b] = test_statistic(
        Y_sim, L_sim
    )[0]

    if (b + 1) % 100 == 0:
        print(
            f"Bootstrap: {b + 1}/{BOOTSTRAPS}",
            flush=True
        )

p_value = (
    1 + np.sum(F_boot >= F_obs)
) / (BOOTSTRAPS + 1)

# --------------------------------------------------
# 10. Save results
# --------------------------------------------------

results = pd.DataFrame([{

    "analysis": "Phylogenetic multivariate GLS",
    "genomes": n,
    "species": meta["species_clean"].nunique(),
    "positive_pcoa_axes": q,
    "negative_pcoa_axes": int(negative.sum()),
    "negative_inertia_fraction": negative_fraction,
    "patristic_distance_scale": scale,
    "alpha_scaled": alpha,
    "alpha_original_units": alpha / scale,
    "log_alpha": log_alpha,
    "df_environment": df_environment,
    "df_residual": df_residual,
    "SS_environment_GLS": rss0 - rss1,
    "SS_residual_GLS": rss1,
    "pseudo_F": F_obs,
    "partial_R2": R2_obs,
    "p_value": p_value,
    "bootstrap_replicates": BOOTSTRAPS,
    "seed": SEED

}])

results.to_csv(
    OUT / "07_phylogenetic_multivariate_gls.tsv",
    sep="\t",
    index=False
)

pd.DataFrame({
    "replicate": np.arange(1, BOOTSTRAPS + 1),
    "pseudo_F": F_boot
}).to_csv(
    OUT / "07_phylogenetic_bootstrap.tsv",
    sep="\t",
    index=False
)

pd.DataFrame({
    "axis": np.arange(1, n + 1),
    "eigenvalue": eigenvalues
}).to_csv(
    OUT / "07_pcoa_eigenvalues.tsv",
    sep="\t",
    index=False
)

print("\n=== PHYLOGENETIC GLS RESULTS ===")
print(results.T.to_string(header=False))

print("\nResults saved in:", OUT)

