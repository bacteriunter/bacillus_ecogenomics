# Bacillus comparative ecogenomics under saline-associated environmental origin

This repository contains the downstream reproducible workflow and curated outputs for a comparative ecogenomics study of 112 *Bacillus* genomes. The dataset was designed to evaluate whether saline-associated environmental origin structures genome-wide and targeted adaptive genomic potential after controlling for species-level phylogenetic structure.

## Study design

The final dataset includes 112 RefSeq genomes distributed across 12 shared *Bacillus* species, with a balanced design of 56 saline-associated and 56 non-saline genomes. Genomes were selected through metadata curation, taxonomic filtering, removal of ambiguous *Bacillus sp.* entries, exclusion of singleton species, and species-matched sampling.

## Main analyses

The project includes:

- standardized genome reannotation with Prokka;
- pangenome inference with Panaroo;
- core-genome phylogeny inferred with IQ-TREE;
- Jaccard-based pangenome structure analysis;
- PERMANOVA and species-stratified PERMANOVA;
- targeted HMM-based screening of adaptive KEGG Orthologs;
- final figures and supplementary tables.

## Main conclusion

Genome-wide pangenome structure was overwhelmingly explained by species identity rather than saline-associated environmental origin. Targeted adaptive determinants related to osmoprotection, ion homeostasis, oxidative stress response, transport, and environmental signaling were broadly distributed across lineages and showed no significant enrichment by environmental origin after FDR correction.

## Repository structure

```text
00_metadata/        Metadata curation files and final accession lists
04_annotation/      Targeted KOfam/HMM outputs retained for downstream analyses
05_pangenome/       Panaroo input/output files retained for reproducibility
06_statistics/      Statistical outputs and processed result tables
07_phylogeny/       IQ-TREE outputs and iTOL-ready files
08_figures/         Final and supplementary figures
workflow/scripts/   Reproducible downstream analysis scripts
supplementary/      Supplementary tables
legacy/             Heavy exploratory/intermediate files excluded from Git
