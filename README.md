# Whole-genome bisulfite sequencing (WGBS) analysis workflow

1. **Read processing**

   Assess [read quality](scripts/01_upstream_wgbs/00_fastqc_raw.sh), trim adapters and low-quality bases, then [align reads, remove duplicates and extract CpG methylation counts](scripts/01_upstream_wgbs/run_02_04_bismark_nondirectional.sh).
2. **Methylation profiles**

   Summarize CpG coverage and explore variation across samples using [principal component analysis](scripts/01_upstream_wgbs/05_pca_window_methylation.py).
3. **Differential methylation**

   Use DSS to identify differentially methylated CpGs and candidate regions in [group comparisons](scripts/03_mincg5_pipeline/16_dss_call_dmr_minCG5.R) and [paired analyses](scripts/04_pair_consistency/28_dss_paired_cisplatin_minCG5.R).
4. **Genomic annotation**

   Map regions to [genes and promoters](scripts/03_mincg5_pipeline/17_annotate_minCG5_dmrs.py) and summarize their [genomic distribution](scripts/03_mincg5_pipeline/20_dmr_genomic_feature_distribution_minCG5.py).
5. **Functional enrichment**

   Test gene sets for enrichment of [Gene Ontology terms](scripts/03_mincg5_pipeline/19_enrich_minCG5_genes.R) and [KEGG pathways](scripts/03_mincg5_pipeline/10b_kegg_rest_enrichment.R).
6. **Sequence context**

   Compare [sequence motif frequencies](scripts/05_motif/05_cisplatin_DMC_sequence_preference_analysis.R) around differentially methylated CpGs with those around matched background CpGs.
