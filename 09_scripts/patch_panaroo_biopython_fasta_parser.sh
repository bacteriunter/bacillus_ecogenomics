#!/usr/bin/env bash
set -euo pipefail

PANAROO_PROKKA_PY="$(python - << 'PY'
import panaroo.prokka
import inspect
print(inspect.getfile(panaroo.prokka))
PY
)"

BACKUP="${PANAROO_PROKKA_PY}.bak"

if [[ ! -f "$BACKUP" ]]; then
    cp "$PANAROO_PROKKA_PY" "$BACKUP"
fi

sed -i "s/SeqIO.parse(temp_fasta, 'fasta')/SeqIO.parse(temp_fasta, 'fasta-pearson')/" "$PANAROO_PROKKA_PY"

grep -n "SeqIO.parse(temp_fasta" "$PANAROO_PROKKA_PY"
