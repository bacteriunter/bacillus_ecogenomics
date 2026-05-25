#!/usr/bin/env python3

import json
import csv
from pathlib import Path

input_file = Path("00_metadata/bacillus_refseq_all.jsonl")
output_file = Path("00_metadata/bacillus_metadata_master.tsv")

with input_file.open() as f:
    data = json.load(f)

reports = data.get("reports", [])

fields = [
    "accession",
    "organism_name",
    "assembly_level",
    "refseq_category",
    "total_sequence_length",
    "bioproject",
    "biosample_accession",
    "biosample_title",
    "biosample_organism",
    "strain",
    "geo_loc_name",
    "host",
    "attribute_names",
    "attribute_values",
]

def safe_get(d, *keys):
    cur = d
    for k in keys:
        if not isinstance(cur, dict):
            return ""
        cur = cur.get(k, "")
    return cur if cur is not None else ""

with output_file.open("w", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t")
    writer.writeheader()

    for r in reports:
        accession = r.get("accession", "")
        organism_name = safe_get(r, "organism", "organism_name")

        assembly_info = r.get("assembly_info", {})
        assembly_level = assembly_info.get("assembly_level", "")
        refseq_category = assembly_info.get("refseq_category", "")
        bioproject = assembly_info.get("bioproject_accession", "")

        assembly_stats = r.get("assembly_stats", {})
        total_sequence_length = assembly_stats.get("total_sequence_length", "")

        biosample = assembly_info.get("biosample", {})
        biosample_accession = biosample.get("accession", "")
        biosample_title = biosample.get("title", "")
        biosample_organism = safe_get(biosample, "organism", "organism_name")
        strain = safe_get(biosample, "organism", "infraspecific_names", "strain")
        geo_loc_name = biosample.get("geo_loc_name", "")
        host = biosample.get("host", "")

        attrs = biosample.get("attributes", [])
        attr_names = []
        attr_values = []
        for a in attrs:
            name = a.get("name", "")
            value = a.get("value", "")
            if name or value:
                attr_names.append(str(name))
                attr_values.append(str(value))

        writer.writerow({
            "accession": accession,
            "organism_name": organism_name,
            "assembly_level": assembly_level,
            "refseq_category": refseq_category,
            "total_sequence_length": total_sequence_length,
            "bioproject": bioproject,
            "biosample_accession": biosample_accession,
            "biosample_title": biosample_title,
            "biosample_organism": biosample_organism,
            "strain": strain,
            "geo_loc_name": geo_loc_name,
            "host": host,
            "attribute_names": "|".join(attr_names),
            "attribute_values": "|".join(attr_values),
        })

print(f"Wrote {len(reports)} records to {output_file}")
