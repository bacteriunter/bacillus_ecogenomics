#!/usr/bin/env bash
set -euo pipefail

INPUT_DIR="01_genomes_raw/genomes_fna"
OUT_DIR="04_annotation/prokka"

mkdir -p "$OUT_DIR"

for genome in "$INPUT_DIR"/*.fna; do
    accession=$(basename "$genome" .fna)

    if [[ -f "$OUT_DIR/$accession/$accession.gff" ]]; then
        echo "Skipping $accession (already done)"
        continue
    fi

    echo "Annotating $accession"

    prokka \
        --outdir "$OUT_DIR/$accession" \
        --prefix "$accession" \
        --locustag "$accession" \
        --genus Bacillus \
        --cpus 1 \
        "$genome"
done
