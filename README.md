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
Manuscript revision — v1.1.0
This release incorporates additional analyses and supplementary
materials prepared in response to peer-review comments on the manuscript:

Assessing environmental metadata as ecological proxies in comparative
bacterial genomics: A phylogenetically controlled Bacillus study

All previously versioned scripts, results, figures, and supplementary
materials from release v1.0.1 have been retained.
Environmental classification
The non-saline category represents a metadata-derived non-saline proxy,
rather than experimentally validated salt sensitivity. Environmental
classification reflects reported isolation context and does not
necessarily demonstrate physiological adaptation.
Additional analyses
- Individual examination of archived BioSample metadata.
- Sensitivity analysis using stricter environmental classification criteria.
- Detailed PERMANOVA statistics and permutation procedures.
- Phylogenetically informed multivariate generalized least squares analysis.
- Species-level genome sampling and candidate-pool characterization.
- Individual and species-level genome assembly statistics.
- Global and species-level core-genome characterization.
- Within- and between-species gene-content variation.
- Functional classification of targeted KEGG Orthologs.
- Protein-to-KO-to-genome mapping and KOfam scoring thresholds.
- Effect-size estimation with 95% confidence intervals.
- Revised phylogenetic visualization with branch-support values.
- Improved targeted functional screening visualization.
Revision directory
revision_R1/
├── scripts/         Analysis and visualization scripts
├── results/         Statistical outputs and curated metadata
├── figures/         Revised and intermediate figures
└── supplementary/   Final and intermediate supplementary materials


Final supplementary materials
File	Description
Table_S1_final.xlsx	Targeted functional screening, effect sizes, confidence intervals, KO definitions and thresholds
Table_S2_genome_environmental_metadata.xlsx	Genome accessions and environmental metadata
Table_S3_metadata_sensitivity_analysis.xlsx	Strict environmental classification sensitivity analysis
Table_S4_complete_PERMANOVA_results.xlsx	Complete PERMANOVA statistics
Table_S5_phylogenetic_multivariate_GLS.xlsx	Phylogenetically informed multivariate analysis
Table_S6_species_level_genome_distribution.xlsx	Species-level sampling and candidate pools
Table_S7_genome_statistics.xlsx	Individual and species-level genome statistics
Table_S8_core_genome_statistics.xlsx	Global and species-level core-genome statistics
Table_S9_gene_content_variation.xlsx	Within- and between-species genomic variation
Table_S10_protein_KO_genome_mapping.xlsx	Protein identifiers, KO assignments, scores and genome accessions
Supplementary_File_S1_Bacillus_phylogenetic_tree.nwk	Original phylogenetic tree in Newick format
All files are located in revision_R1/supplementary/.
Intermediate versions and tab-separated outputs are retained for traceability.
Final revised figures
- revision_R1/figures/Figure_1_phylogenetic_tree_species.pdf
- revision_R1/figures/Figure_1_phylogenetic_tree_species.png
- revision_R1/figures/Figure_2_revised_labels.pdf
- revision_R1/figures/Figure_2_revised_labels.png
Reproducibility and data preservation
The original workflow and its outputs remain available in release v1.0.1.
Revision-specific scripts are provided separately and are not integrated
into the original Snakefile.

The original metadata archive, candidate pools, and Panaroo binary
gene presence-absence matrix are included in this release.

Raw genome FASTA files and cleaned GFF annotations are excluded from
Git because of their combined size. Genome accessions are provided in
the repository and supplementary materials. The original annotation
and preprocessing scripts are retained.

Reproduction of genome-level assembly statistics requires the original
FASTA and cleaned GFF inputs in their documented directory structure.

Intermediate revision outputs are retained to support transparency
and potential subsequent manuscript revisions.
Interpretation
The revised analyses support the limited discriminatory resolution of
the evaluated environmental metadata and genomic markers. Nonsignificant
associations should not be interpreted as biological equivalence or
as evidence of an absence of adaptive differentiation.
Repository and archived release
GitHub:
https://github.com/bacteriunter/bacillus_ecogenomics

Original archived release (v1.0.1):
https://doi.org/10.5281/zenodo.20371027


```

## Manuscript revision — v1.1.0

This release incorporates additional analyses and supplementary materials prepared in response to peer-review comments on the manuscript:

**Assessing environmental metadata as ecological proxies in comparative bacterial genomics: A phylogenetically controlled *Bacillus* study**

All previously versioned scripts, results, figures, and supplementary materials from release v1.0.1 have been retained.

### Environmental classification

The non-saline category represents a metadata-derived non-saline proxy rather than experimentally validated salt sensitivity. Environmental classification reflects reported isolation context and does not necessarily demonstrate physiological adaptation.

### Additional analyses

- Individual examination of archived BioSample metadata.
- Sensitivity analysis using stricter environmental classification criteria.
- Detailed PERMANOVA statistics and permutation procedures.
- Phylogenetically informed multivariate generalized least squares analysis.
- Species-level genome sampling and candidate-pool characterization.
- Individual and species-level genome assembly statistics.
- Global and species-level core-genome characterization.
- Within- and between-species gene-content variation.
- Functional classification of targeted KEGG Orthologs.
- Protein-to-KO-to-genome mapping and KOfam scoring thresholds.
- Effect-size estimation with 95% confidence intervals.
- Revised phylogenetic visualization with branch-support values.
- Improved targeted functional screening visualization.

### Revision directory

    revision_R1/
    ├── scripts/         Analysis and visualization scripts
    ├── results/         Statistical outputs and curated metadata
    ├── figures/         Revised and intermediate figures
    └── supplementary/   Final and intermediate supplementary materials

### Final supplementary materials

| File | Description |
|---|---|
| Table_S1_final.xlsx | Targeted functional screening, effect sizes, confidence intervals, KO definitions and thresholds |
| Table_S2_genome_environmental_metadata.xlsx | Genome accessions and environmental metadata |
| Table_S3_metadata_sensitivity_analysis.xlsx | Strict environmental classification sensitivity analysis |
| Table_S4_complete_PERMANOVA_results.xlsx | Complete PERMANOVA statistics |
| Table_S5_phylogenetic_multivariate_GLS.xlsx | Phylogenetically informed multivariate analysis |
| Table_S6_species_level_genome_distribution.xlsx | Species-level sampling and candidate pools |
| Table_S7_genome_statistics.xlsx | Individual and species-level genome statistics |
| Table_S8_core_genome_statistics.xlsx | Global and species-level core-genome statistics |
| Table_S9_gene_content_variation.xlsx | Within- and between-species genomic variation |
| Table_S10_protein_KO_genome_mapping.xlsx | Protein identifiers, KO assignments, scores and genome accessions |
| Supplementary_File_S1_Bacillus_phylogenetic_tree.nwk | Original phylogenetic tree in Newick format |

All files are located in `revision_R1/supplementary/`.
Intermediate versions and tab-separated outputs are retained for traceability.

### Final revised figures

- `revision_R1/figures/Figure_1_phylogenetic_tree_species.pdf`
- `revision_R1/figures/Figure_1_phylogenetic_tree_species.png`
- `revision_R1/figures/Figure_2_revised_labels.pdf`
- `revision_R1/figures/Figure_2_revised_labels.png`

### Reproducibility and data preservation

The original workflow and its outputs remain available in release v1.0.1.

Revision-specific scripts are provided separately and are not integrated into the original Snakefile.

The original metadata archive, candidate pools, and Panaroo binary gene presence-absence matrix are included in this release.

Raw genome FASTA files and cleaned GFF annotations are excluded from Git because of their combined size. Genome accessions are provided in the repository and supplementary materials. The original annotation and preprocessing scripts are retained.

Reproduction of genome-level assembly statistics requires the original FASTA and cleaned GFF inputs in the following directories:

- `01_genomes_raw/genomes_fna/`
- `05_pangenome/panaroo_input_gff_clean/`

Intermediate revision outputs are retained to support transparency and potential subsequent manuscript revisions.

### Interpretation

The revised analyses support the limited discriminatory resolution of the evaluated environmental metadata and genomic markers. Nonsignificant associations should not be interpreted as biological equivalence or as evidence of an absence of adaptive differentiation.

### Repository and archived release

GitHub:
https://github.com/bacteriunter/bacillus_ecogenomics

Original archived release (v1.0.1):
https://doi.org/10.5281/zenodo.20371027

