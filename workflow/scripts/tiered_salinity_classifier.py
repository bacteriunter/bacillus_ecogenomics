#!/usr/bin/env python3

import pandas as pd
import re
from pathlib import Path

input_file = Path("00_metadata/bacillus_metadata_candidate_filtered.tsv")
output_file = Path("00_metadata/bacillus_salinity_tiered.tsv")

tier_a_terms = [
    "saline",
    "hypersaline",
    "salt lake",
    "salt pan",
    "salt flat",
    "salt marsh",
    "salt crust",
    "saltern",
    "solar saltern",
    "brine",
    "saline soil",
    "sodic soil",
    "soda lake",
    "alkaline saline",
    "salt farm",
]

tier_b_terms = [
    "marine",
    "marine sediment",
    "seawater",
    "sea water",
    "sea",
    "ocean",
    "coastal",
    "mangrove",
    "estuary",
]

tier_c_host_noise = [
    "sponge",
    "oyster",
    "algae",
    "coral",
    "fish",
    "shrimp",
    "crab",
    "mollusk",
    "phycosphere",
    "host-associated",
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

df["tier_a_hits"] = df["metadata_text"].apply(lambda x: ";".join(find_terms(x, tier_a_terms)))
df["tier_b_hits"] = df["metadata_text"].apply(lambda x: ";".join(find_terms(x, tier_b_terms)))
df["tier_c_hits"] = df["metadata_text"].apply(lambda x: ";".join(find_terms(x, tier_c_host_noise)))

def classify(row):
    if row["candidate_class"] != "saline_discovery_candidate":
        return "not_saline_candidate"

    if row["tier_c_hits"]:
        return "tier_c_exclude"

    if row["tier_a_hits"]:
        return "tier_a_high_confidence"

    if row["tier_b_hits"]:
        return "tier_b_saline_associated"

    return "needs_manual_review"

df["salinity_tier"] = df.apply(classify, axis=1)

df.to_csv(output_file, sep="\t", index=False)

print(df["salinity_tier"].value_counts(dropna=False).to_string())
print(f"\nWrote: {output_file}")
