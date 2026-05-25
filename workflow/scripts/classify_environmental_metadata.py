#!/usr/bin/env python3

import pandas as pd
import re
from pathlib import Path

input_file = Path("00_metadata/bacillus_metadata_master.tsv")
output_file = Path("00_metadata/bacillus_metadata_classified.tsv")

saline_terms = [
    "saline",
    "salinity",
    "hypersaline",
    "salt lake",
    "salt pan",
    "saltern",
    "brine",
    "seawater",
    "marine sediment",
    "salt marsh",
    "soda lake",
    "alkaline saline",
    "saline soil",
    "sodic soil",
    "solar saltern",
    "halophilic",
    "halotolerant",
]

exclude_terms = [
    "clinical",
    "human",
    "animal",
    "blood",
    "wound",
    "feces",
    "faeces",
    "gut",
    "food",
    "fermentation",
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
]

ambiguous_terms = [
    "soil",
    "sediment",
    "rhizosphere",
    "plant root",
    "root",
    "compost",
    "lake sediment",
    "marine",
    "ocean",
    "water",
    "wetland",
    "mud",
    "pond",
    "estuary",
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

df["saline_terms_found"] = df["metadata_text"].apply(lambda x: ";".join(find_terms(x, saline_terms)))
df["exclude_terms_found"] = df["metadata_text"].apply(lambda x: ";".join(find_terms(x, exclude_terms)))
df["ambiguous_terms_found"] = df["metadata_text"].apply(lambda x: ";".join(find_terms(x, ambiguous_terms)))

df["saline_candidate"] = df["saline_terms_found"].ne("")
df["exclude_candidate"] = df["exclude_terms_found"].ne("")
df["ambiguous_candidate"] = df["ambiguous_terms_found"].ne("")

def classify(row):
    if row["exclude_candidate"]:
        return "exclude"
    if row["saline_candidate"]:
        return "saline_candidate"
    if row["ambiguous_candidate"]:
        return "ambiguous_environmental"
    return "unclassified"

df["environment_class_initial"] = df.apply(classify, axis=1)

df.to_csv(output_file, sep="\t", index=False)

summary = df["environment_class_initial"].value_counts(dropna=False)
print(summary.to_string())
print(f"\nWrote: {output_file}")
