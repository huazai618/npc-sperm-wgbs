suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ggplot2)
})

project <- getwd()
root <- file.path(project, "05_dmr_dss_nondirectional/minCG5_main_analysis")
outroot <- file.path(root, "enrichment")
dir.create(outroot, recursive=TRUE, showWarnings=FALSE)
comparisons <- c("Before_vs_After", "Control_vs_Before", "Control_vs_After")

gene_sets <- list()
for (comp in comparisons) {
  comp_dir <- file.path(root, comp)
  files <- c(
    overlap=file.path(comp_dir, paste0(comp, ".overlap_gene_occurrences.tsv")),
    promoter=file.path(comp_dir, paste0(comp, ".promoter_gene_occurrences.tsv"))
  )
  for (kind in names(files)) {
    if (!file.exists(files[[kind]])) next
    x <- read.delim(files[[kind]], stringsAsFactors=FALSE, check.names=FALSE)
    if (nrow(x) == 0) next
    groups <- list(
      all=unique(x$gene),
      hyper_group1=unique(x$gene[grepl("higher_.*lower", x$direction)]),
      hypo_group1=unique(x$gene[grepl("lower_.*higher", x$direction)])
    )
    for (nm in names(groups)) {
      genes <- unique(groups[[nm]])
      genes <- genes[!is.na(genes) & genes != ""]
      gene_sets[[paste(comp, kind, nm, sep="__")]] <- genes
    }
  }
}

run_enrich <- function(name, symbols) {
  od <- file.path(outroot, name)
  dir.create(od, recursive=TRUE, showWarnings=FALSE)
  conv <- bitr(symbols, fromType="SYMBOL", toType=c("ENTREZID"), OrgDb=org.Hs.eg.db)
  write.table(conv, file=file.path(od, "gene_symbol_to_entrez.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
  entrez <- unique(conv$ENTREZID)
  if (length(entrez) < 10) return(data.frame(set=name, n_symbol=length(symbols), n_entrez=length(entrez), GO_BP=0, KEGG=NA_integer_))
  ego <- enrichGO(gene=entrez, OrgDb=org.Hs.eg.db, keyType="ENTREZID", ont="BP", pAdjustMethod="BH", pvalueCutoff=0.05, qvalueCutoff=0.2, readable=TRUE)
  if (!is.null(ego)) {
    ego_df <- as.data.frame(ego)
    write.table(ego_df, file=file.path(od, "GO_BP_enrichment.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
    if (nrow(ego_df) > 0) {
      p <- dotplot(ego, showCategory=min(20, nrow(ego_df))) + ggtitle(paste(name, "GO BP"))
      ggsave(file.path(od, "GO_BP_dotplot.png"), p, width=9, height=6, dpi=180)
      ggsave(file.path(od, "GO_BP_dotplot.pdf"), p, width=9, height=6)
    }
  }
  data.frame(set=name, n_symbol=length(symbols), n_entrez=length(entrez), GO_BP=ifelse(exists("ego_df"), nrow(ego_df), 0), KEGG=NA_integer_)
}

summaries <- list()
for (name in names(gene_sets)) {
  message("Enrichment ", name, " n=", length(gene_sets[[name]]))
  summaries[[name]] <- run_enrich(name, gene_sets[[name]])
}
summary_df <- do.call(rbind, summaries)
write.table(summary_df, file=file.path(outroot, "enrichment_summary.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
message("DONE")
