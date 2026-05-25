#!/usr/bin/env bash
set -euo pipefail

MANIFEST="00_metadata/prokka_manifest.txt"
START="$1"
END="$2"

mkdir -p 04_annotation/prokka

sed -n "${START},${END}p" "$MANIFEST" | while read genome; do
    accession=$(basename "$genome" .fna)

    if [[ -f "04_annotation/prokka/$accession/$accession.gff" ]]; then
        echo "Skipping $accession"
        continue
    fi

    echo "Annotating $accession"

    prokka \
        --outdir "04_annotation/prokka/$accession" \
        --prefix "$accession" \
        --locustag "$accession" \
        --genus Bacillus \
        --cpus 1 \
        "$genome"
done
