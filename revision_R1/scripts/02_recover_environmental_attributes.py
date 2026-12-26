#!/usr/bin/env python3

import json
import re
import pandas as pd
from pathlib import Path

outdir = Path("revision_R1/results")

df = pd.read_csv(
    outdir / "01_original_metadata_112.tsv",
    sep="\t", dtype=str
).fillna("")

# Leer archivo original de NCBI
with open("00_metadata/bacillus_refseq_all.jsonl") as f:
    data = json.load(f)

accessions = set(df["accession"])

records = {
    r["accession"]: r
    for r in data["reports"]
    if r["accession"] in accessions
}

assert len(records) == 112

# Campos ambientales de interés
fields = [
    "isolation_source",
    "env_broad_scale",
    "env_local_scale",
    "env_medium",
    "local_environmental_context",
    "sample_type",
    "host",
    "host_common_name",
    "host_tissue_sampled",
    "cur_land_use",
    "project_name"
]

missing = {
    "", "missing", "na", "n/a",
    "not applicable", "not collected",
    "not provided", "unknown"
}

def normalize(name):
    return re.sub(r"[\s_-]+", "_", name.strip().lower())

rows = []
all_attributes = []

for accession in df["accession"]:

    record = records[accession]
    biosample = record["assembly_info"]["biosample"]

    attributes = {}

    for attr in biosample.get("attributes", []):

        name = str(attr.get("name", ""))
        value = str(attr.get("value", ""))

        all_attributes.append({
            "accession": accession,
            "biosample_accession": biosample.get("accession", ""),
            "attribute_name": name,
            "attribute_value": value
        })

        key = normalize(name)

        if value.strip().lower() not in missing:
            attributes.setdefault(key, []).append(value)

    row = {"accession": accession}

    for field in fields:
        row[field] = " | ".join(
            dict.fromkeys(attributes.get(field, []))
        )

    rows.append(row)

env = pd.DataFrame(rows)

# Conservar metadatos y clasificación originales
result = df.merge(
    env,
    on="accession",
    how="left",
    validate="one_to_one",
    suffixes=("", "_biosample")
)

# Identificar disponibilidad de evidencia ambiental
source_fields = [
    "isolation_source",
    "env_broad_scale",
    "env_local_scale",
    "env_medium",
    "local_environmental_context",
    "sample_type"
]

result["environmental_description_available"] = (
    result[source_fields].ne("").any(axis=1)
)

result.to_csv(
    outdir / "02_environmental_metadata_112.tsv",
    sep="\t", index=False
)

pd.DataFrame(all_attributes).to_csv(
    outdir / "02_all_biosample_attributes.tsv",
    sep="\t", index=False
)

print("\nGENOMES:", len(result))

print("\nAVAILABLE ENVIRONMENTAL FIELDS")
for field in source_fields:
    print(f"{field}: {result[field].ne('').sum()}")

print("\nENVIRONMENTAL DESCRIPTION AVAILABLE")
print(result["environmental_description_available"].value_counts())

print("\nRECORDS WITHOUT ENVIRONMENTAL DESCRIPTION")
print(result.loc[
    ~result["environmental_description_available"],
    ["accession", "biosample_accession", "environment_group"]
].to_string(index=False))

print("\nOUTPUT FILES:")
print(outdir / "02_environmental_metadata_112.tsv")
print(outdir / "02_all_biosample_attributes.tsv")
