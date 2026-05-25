#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

tblout = Path("04_annotation/kofam_targeted/results/target_panel_proteins.tblout")
ko_list = Path("04_annotation/kofam/ko_list")
outdir = Path("06_statistics/targeted_hmm_panel")
outdir.mkdir(parents=True, exist_ok=True)

ko = pd.read_csv(ko_list, sep="\t", dtype=str)
ko = ko[["knum", "threshold", "score_type", "definition"]].copy()
ko["threshold"] = pd.to_numeric(ko["threshold"], errors="coerce")

rows = []

with tblout.open() as f:
    for line in f:
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split(maxsplit=18)
        if len(parts) < 6:
            continue

        target = parts[0]
        query_ko = parts[2]
        full_evalue = parts[4]
        full_score = parts[5]
        best_domain_evalue = parts[7]
        best_domain_score = parts[8]

        rows.append({
            "protein_id": target,
            "KO": query_ko,
            "full_evalue": full_evalue,
            "full_score": full_score,
            "best_domain_evalue": best_domain_evalue,
            "best_domain_score": best_domain_score
        })

hits = pd.DataFrame(rows)

for col in ["full_evalue", "full_score", "best_domain_evalue", "best_domain_score"]:
    hits[col] = pd.to_numeric(hits[col], errors="coerce")

hits = hits.merge(ko, left_on="KO", right_on="knum", how="left")

def pass_threshold(row):
    if pd.isna(row["threshold"]):
        return False
    if row["score_type"] == "full":
        return row["full_score"] >= row["threshold"]
    if row["score_type"] == "domain":
        return row["best_domain_score"] >= row["threshold"]
    return False

hits["pass_kofam_threshold"] = hits.apply(pass_threshold, axis=1)

passed = hits[hits["pass_kofam_threshold"]].copy()

# Keep best hit per protein if multiple KOs pass
passed = passed.sort_values(["protein_id", "full_score"], ascending=[True, False])
best = passed.drop_duplicates("protein_id", keep="first")

hits.to_csv(outdir / "targeted_kofam_all_hits.tsv", sep="\t", index=False)
passed.to_csv(outdir / "targeted_kofam_passed_hits.tsv", sep="\t", index=False)
best.to_csv(outdir / "targeted_kofam_best_hits.tsv", sep="\t", index=False)

print("Raw hits:", len(hits))
print("Passed KOfam threshold:", len(passed))
print("Best passed protein hits:", len(best))
print("\nKO counts:")
if len(best):
    print(best["KO"].value_counts().to_string())
else:
    print("No passed hits.")
