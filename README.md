# WGBS analysis workflow

1. [Read quality control](scripts/01_upstream_wgbs/00_fastqc_raw.sh), trimming and [alignment](scripts/01_upstream_wgbs/run_02_04_bismark_nondirectional.sh)
2. [CpG methylation profiling and principal component analysis](scripts/01_upstream_wgbs/05_pca_window_methylation.py)
3. [Differential methylation testing](scripts/02_legacy_dss_sensitivity/06_dss_dmr_minCG_sensitivity.R) and DMR detection in [group](scripts/03_mincg5_pipeline/16_dss_call_dmr_minCG5.R) and [paired](scripts/04_pair_consistency/28_dss_paired_cisplatin_minCG5.R) analyses
4. [Genomic annotation](scripts/03_mincg5_pipeline/17_annotate_minCG5_dmrs.py) and [feature distribution](scripts/03_mincg5_pipeline/20_dmr_genomic_feature_distribution_minCG5.py)
5. [GO](scripts/03_mincg5_pipeline/19_enrich_minCG5_genes.R) and [KEGG](scripts/03_mincg5_pipeline/10b_kegg_rest_enrichment.R) enrichment analysis
6. [Sequence motif analysis](scripts/05_motif/05_cisplatin_DMC_sequence_preference_analysis.R)
