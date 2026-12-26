#!/usr/bin/env python3

import pandas as pd
import re
from pathlib import Path

# Archivos originales
master = pd.read_csv(
    "00_metadata/bacillus_metadata_master.tsv",
    sep="\t", dtype=str
).fillna("")

final = pd.read_csv(
    "06_statistics/metadata/final_analysis_metadata.tsv",
    sep="\t", dtype=str
).fillna("")

matched = pd.read_csv(
    "00_metadata/final_matched_dataset.tsv",
    sep="\t", dtype=str
).fillna("")

# Directorio independiente para la revisión
outdir = Path("revision_R1/results")
outdir.mkdir(parents=True, exist_ok=True)

# Verificar identificadores
assert len(final) == 112
assert final["accession"].is_unique

# Recuperar metadatos originales
cols = [
    "accession",
    "biosample_accession",
    "bioproject",
    "biosample_title",
    "strain",
    "attribute_names",
    "attribute_values"
]

df = final.merge(
    master[cols],
    on="accession",
    how="left",
    validate="one_to_one",
    indicator=True
)

assert (df["_merge"] == "both").all()
df = df.drop(columns="_merge")

# Recuperar evidencia de clasificación original
df = df.merge(
    matched[[
        "accession",
        "tier_a_hits",
        "tier_b_hits",
        "tier_c_hits",
        "metadata_text"
    ]],
    on="accession",
    how="left",
    validate="one_to_one",
    indicator=True
)

assert (df["_merge"] == "both").all()
df = df.drop(columns="_merge").fillna("")

# Extraer fuente original de aislamiento
def extract_source(row):
    names = row["attribute_names"].split("|")
    values = row["attribute_values"].split("|")

    if len(names) != len(values):
        return pd.Series(["", "attribute_mismatch"])

    sources = []

    for name, value in zip(names, values):
        key = re.sub(r"[\s_-]+", "_", name.strip().lower())

        if key == "isolation_source" and value.strip():
            sources.append(value)

    if sources:
        return pd.Series([
            " | ".join(dict.fromkeys(sources)),
            "recovered"
        ])

    return pd.Series(["", "not_available"])

df[["original_isolation_source", "source_status"]] = (
    df.apply(extract_source, axis=1)
)

# Guardar resultados
outfile = outdir / "01_original_metadata_112.tsv"

df.to_csv(outfile, sep="\t", index=False)

# Resumen
print("\nGENOMES:", len(df))
print("SPECIES:", df["species_clean"].nunique())

print("\nENVIRONMENTAL GROUPS")
print(df["environment_group"].value_counts())

print("\nSALINITY TIERS")
print(pd.crosstab(
    df["salinity_tier"],
    df["environment_group"]
))

print("\nISOLATION SOURCE RECOVERY")
print(df["source_status"].value_counts())

print("\nBIOSAMPLE ACCESSIONS AVAILABLE")
print(df["biosample_accession"].ne("").sum())

print("\nOUTPUT:", outfile)
