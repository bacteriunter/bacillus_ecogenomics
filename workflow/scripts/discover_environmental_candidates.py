#!/usr/bin/env python3

import pandas as pd
import re
from pathlib import Path

input_file = Path("00_metadata/bacillus_metadata_master.tsv")
output_file = Path("00_metadata/bacillus_metadata_candidate_discovery.tsv")

saline_discovery_terms = [
    "saline",
    "salinity",
    "hypersaline",
    "salt",
    "salt lake",
    "salt pan",
    "salt flat",
    "salt marsh",
    "salt crust",
    "saltern",
    "solar saltern",
    "brine",
    "seawater",
    "sea water",
    "sea",
    "marine",
    "marine sediment",
    "ocean",
    "coastal",
    "mangrove",
    "soda lake",
    "alkaline lake",
    "alkaline saline",
    "saline soil",
    "sodic soil",
    "evaporite",
    "halophilic",
    "halotolerant",
]

environmental_terms = [
    "soil",
    "rhizosphere",
    "root",
    "sediment",
    "water",
    "lake",
    "pond",
    "river",
    "wetland",
    "compost",
    "mud",
    "plant",
    "agricultural",
    "field",
    "forest",
]

exclude_terms = [
    "clinical",
    "human",
    "homo sapiens",
    "animal",
    "blood",
    "wound",
    "feces",
    "faeces",
    "gut",
    "stool",
    "urine",
    "sputum",
    "food",
    "milk",
    "dairy",
    "cheese",
    "fermentation",
    "fermented",
    "industrial",
    "bioreactor",
    "mutant",
    "lab strain",
    "laboratory",
    "engineered",
    "patent",
    "patient",
    "disease",
    "infection",
    "cell culture",
]

def clean_text(x):
    if pd.isna(x):
        return ""
    return str(x).lower()

def find_terms(text, terms):
    hits = []
    for term in terms:
        pattern = r"\b" + re.escape(term.lower()) + r"\b"
        if re.search(pattern, text):
            hits.append(term)
    return hits

df = pd.read_csv(input_file, sep="\t", dtype=str).fillna("")

metadata_cols = [
    "organism_name",
    "biosample_title",
    "biosample_organism",
    "strain",
    "geo_loc_name",
    "host",
    "attribute_names",
    "attribute_values",
]

df["metadata_text"] = (
    df[metadata_cols]
    .astype(str)
    .agg(" | ".join, axis=1)
    .map(clean_text)
)

df["saline_discovery_terms_found"] = df["metadata_text"].apply(
    lambda x: ";".join(find_terms(x, saline_discovery_terms))
)
df["environmental_terms_found"] = df["metadata_text"].apply(
    lambda x: ";".join(find_terms(x, environmental_terms))
)
df["exclude_terms_found"] = df["metadata_text"].apply(
    lambda x: ";".join(find_terms(x, exclude_terms))
)

df["saline_discovery_candidate"] = df["saline_discovery_terms_found"].ne("")
df["environmental_candidate"] = df["environmental_terms_found"].ne("")
df["exclude_candidate"] = df["exclude_terms_found"].ne("")

def classify(row):
    if row["exclude_candidate"]:
        return "exclude"
    if row["saline_discovery_candidate"]:
        return "saline_discovery_candidate"
    if row["environmental_candidate"]:
        return "non_saline_environmental_candidate"
    return "unclassified"

df["candidate_class"] = df.apply(classify, axis=1)

df.to_csv(output_file, sep="\t", index=False)

print(df["candidate_class"].value_counts(dropna=False).to_string())
print(f"\nWrote: {output_file}")
