#!/usr/bin/env python3

from pathlib import Path

indir = Path("05_pangenome/panaroo_input_gff")
outdir = Path("05_pangenome/panaroo_input_gff_clean")
outdir.mkdir(parents=True, exist_ok=True)

for gff in sorted(indir.glob("*.gff")):
    out = outdir / gff.name
    in_fasta = False

    with gff.open("r", errors="ignore") as fin, out.open("w") as fout:
        for line in fin:
            if line.startswith("##FASTA"):
                in_fasta = True
                fout.write(line)
                continue

            if in_fasta and line.startswith((";", "#", "!")):
                continue

            fout.write(line)

print("Sanitized GFF:", len(list(outdir.glob("*.gff"))))
