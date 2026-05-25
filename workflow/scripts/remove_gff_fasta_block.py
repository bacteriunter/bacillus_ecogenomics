#!/usr/bin/env python3

from pathlib import Path

indir = Path("05_pangenome/panaroo_input_gff")
outdir = Path("05_pangenome/panaroo_input_gff_nofasta")
outdir.mkdir(parents=True, exist_ok=True)

count = 0

for gff in sorted(indir.glob("*.gff")):
    out = outdir / gff.name

    with gff.open("r", errors="ignore") as fin, out.open("w") as fout:
        for line in fin:
            if line.startswith("##FASTA"):
                break
            fout.write(line)

    count += 1

print("Processed:", count)
