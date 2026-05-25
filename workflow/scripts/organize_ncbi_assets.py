#!/usr/bin/env python3

from pathlib import Path
import shutil

base = Path("01_genomes_raw/ncbi_download/final_112_genomes/ncbi_dataset/data")

targets = {
    ".fna": Path("01_genomes_raw/genomes_fna"),
    ".faa": Path("01_genomes_raw/proteins_faa"),
    ".gff": Path("01_genomes_raw/annotations_gff"),
}

for t in targets.values():
    t.mkdir(parents=True, exist_ok=True)

counts = {".fna": 0, ".faa": 0, ".gff": 0}

for acc_dir in base.iterdir():
    if not acc_dir.is_dir():
        continue
    accession = acc_dir.name

    if not accession.startswith("GCF_"):
        continue

    for f in acc_dir.rglob("*"):
        if not f.is_file():
            continue

        suffix = f.suffix.lower()
        if suffix in targets:
            dest = targets[suffix] / f"{accession}{suffix}"
            shutil.copy2(f, dest)
            counts[suffix] += 1

print("Copied:")
for k, v in counts.items():
    print(k, v)
