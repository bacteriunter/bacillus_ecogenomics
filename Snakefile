# Downstream reproducibility workflow for Bacillus ecogenomics project

rule all:
    input:
        "06_statistics/summary/table1_study_summary.tsv",
        "supplementary/Table_S1_targeted_adaptive_gene_comparison.tsv",
        "08_figures/targeted_summary_heatmap_final.png"

rule summary_table:
    input:
        metadata="06_statistics/metadata/final_analysis_metadata.tsv",
        panaroo_summary="05_pangenome/panaroo_output/summary_statistics.txt",
        env_perm="06_statistics/pangenome_structure/permanova_environment_group.tsv",
        species_perm="06_statistics/pangenome_structure/permanova_species_clean.tsv",
        strat_perm="06_statistics/pangenome_structure/permanova_environment_stratified_by_species.tsv",
        iqtree="07_phylogeny/iqtree_core/bacillus_core90.iqtree",
        targeted="06_statistics/targeted_hmm_panel/targeted_kofam_environment_comparison_corrected.tsv"
    output:
        "06_statistics/summary/table1_study_summary.tsv"
    shell:
        "python workflow/scripts/build_summary_table.py"

rule supplementary_table_s1:
    input:
        "06_statistics/targeted_hmm_panel/targeted_kofam_environment_comparison_corrected.tsv"
    output:
        "supplementary/Table_S1_targeted_adaptive_gene_comparison.tsv"
    shell:
        "python workflow/scripts/build_supplementary_table_s1.py"

rule targeted_heatmap:
    input:
        presence="06_statistics/targeted_hmm_panel/targeted_kofam_presence_long.tsv",
        metadata="06_statistics/metadata/final_analysis_metadata.tsv"
    output:
        "08_figures/targeted_summary_heatmap_final.png"
    shell:
        "python workflow/scripts/plot_summary_heatmap_final.py"
