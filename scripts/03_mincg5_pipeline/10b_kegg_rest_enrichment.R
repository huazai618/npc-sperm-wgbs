suppressPackageStartupMessages({
  library(clusterProfiler)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
min_cg <- if (length(args)) as.integer(args[[1]]) else 3L
if (is.na(min_cg) || min_cg < 2L) stop("minCG must be an integer >= 2")
project_dir <- getwd()
root <- file.path(
  project_dir,
  "05_dmr_dss_nondirectional",
  paste0("minCG", min_cg, "_main_analysis")
)
outroot <- file.path(root, "enrichment")
cache_dir <- file.path(outroot, "kegg_reference_cache")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

link_url <- "https://rest.kegg.jp/link/hsa/pathway"
name_url <- "https://rest.kegg.jp/list/pathway/hsa"
link_file <- file.path(cache_dir, "hsa_pathway_gene.tsv")
name_file <- file.path(cache_dir, "hsa_pathway_name.tsv")

download_kegg <- function(url, destination) {
  tmp <- paste0(destination, ".tmp")
  unlink(tmp)
  status <- system2(
    "curl",
    c(
      "--fail", "--location", "--silent", "--show-error",
      "--retry", "3", "--connect-timeout", "20", "--max-time", "180",
      "--output", shQuote(tmp), url
    )
  )
  if (status != 0 || !file.exists(tmp) || file.info(tmp)$size == 0) {
    stop("Failed to download KEGG reference: ", url)
  }
  if (!file.rename(tmp, destination)) {
    stop("Failed to install downloaded KEGG reference: ", destination)
  }
}

download_kegg(link_url, link_file)
download_kegg(name_url, name_file)

term2gene <- read.delim(
  link_file,
  header = FALSE,
  sep = "\t",
  quote = "",
  stringsAsFactors = FALSE,
  col.names = c("term", "gene")
)
term2gene$term <- sub("^path:", "", term2gene$term)
term2gene$gene <- sub("^hsa:", "", term2gene$gene)
term2gene <- unique(term2gene[c("term", "gene")])

term2name <- read.delim(
  name_file,
  header = FALSE,
  sep = "\t",
  quote = "",
  stringsAsFactors = FALSE,
  col.names = c("term", "name")
)
term2name$name <- sub(" - Homo sapiens \\(human\\)$", "", term2name$name)
term2name <- unique(term2name[c("term", "name")])

if (nrow(term2gene) < 10000 || length(unique(term2gene$term)) < 100) {
  stop("Downloaded KEGG pathway-gene mapping failed validation")
}
if (nrow(term2name) < 100) {
  stop("Downloaded KEGG pathway-name mapping failed validation")
}

reference_metadata <- data.frame(
  item = c("pathway_gene", "pathway_name"),
  source_url = c(link_url, name_url),
  downloaded_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"),
  rows = c(nrow(term2gene), nrow(term2name)),
  stringsAsFactors = FALSE
)
write.table(
  reference_metadata,
  file = file.path(cache_dir, "kegg_reference_metadata.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

empty_result <- function() {
  data.frame(
    ID = character(), Description = character(), GeneRatio = character(),
    BgRatio = character(), RichFactor = numeric(), FoldEnrichment = numeric(),
    zScore = numeric(), pvalue = numeric(), p.adjust = numeric(),
    qvalue = numeric(), geneID = character(), Count = integer(),
    stringsAsFactors = FALSE
  )
}

write_kegg_plot <- function(sig, output_dir, set_name) {
  if (nrow(sig) == 0) return(invisible(NULL))
  plot_df <- sig[order(sig$p.adjust, sig$pvalue), , drop = FALSE]
  plot_df <- head(plot_df, 20)
  ratio_parts <- strsplit(as.character(plot_df$GeneRatio), "/", fixed = TRUE)
  plot_df$gene_ratio_numeric <- vapply(
    ratio_parts,
    function(x) as.numeric(x[1]) / as.numeric(x[2]),
    numeric(1)
  )
  plot_df$Description <- factor(
    plot_df$Description,
    levels = rev(plot_df$Description)
  )
  p <- ggplot(plot_df, aes(
    x = gene_ratio_numeric,
    y = Description,
    size = Count,
    color = p.adjust
  )) +
    geom_point() +
    scale_color_viridis_c(direction = -1) +
    labs(
      title = paste(set_name, "KEGG"),
      x = "Gene ratio", y = NULL, color = "Adjusted P", size = "Genes"
    ) +
    theme_bw(base_size = 10) +
    theme(plot.title = element_text(size = 11))
  ggsave(file.path(output_dir, "KEGG_dotplot.png"), p, width = 9, height = 6, dpi = 180)
  ggsave(file.path(output_dir, "KEGG_dotplot.pdf"), p, width = 9, height = 6)
}

kegg_universe <- unique(term2gene$gene)
input_dirs <- list.dirs(outroot, recursive = FALSE, full.names = TRUE)
input_dirs <- input_dirs[file.exists(file.path(input_dirs, "gene_symbol_to_entrez.tsv"))]
if (length(input_dirs) == 0) stop("No enrichment input directories found")

summaries <- vector("list", length(input_dirs))
for (i in seq_along(input_dirs)) {
  od <- input_dirs[[i]]
  set_name <- basename(od)
  message("KEGG enrichment: ", set_name)
  conv <- read.delim(
    file.path(od, "gene_symbol_to_entrez.tsv"),
    sep = "\t", stringsAsFactors = FALSE, check.names = FALSE
  )
  entrez <- unique(as.character(conv$ENTREZID))
  entrez <- entrez[!is.na(entrez) & nzchar(entrez)]
  kegg_input <- intersect(entrez, kegg_universe)

  status <- "success_no_significant_pathways"
  error_message <- ""
  all_df <- empty_result()
  sig_df <- empty_result()

  tryCatch({
    if (length(kegg_input) < 10) stop("Fewer than 10 input genes map to KEGG")
    ekegg <- enricher(
      gene = kegg_input,
      universe = kegg_universe,
      TERM2GENE = term2gene,
      TERM2NAME = term2name,
      pvalueCutoff = 1,
      pAdjustMethod = "BH",
      qvalueCutoff = 1,
      minGSSize = 10,
      maxGSSize = 500
    )
    if (!is.null(ekegg)) all_df <- ekegg@result
    if (nrow(all_df) > 0) {
      keep <- all_df$pvalue <= 0.05 & all_df$p.adjust <= 0.05
      if ("qvalue" %in% names(all_df) && !all(is.na(all_df$qvalue))) {
        keep <- keep & !is.na(all_df$qvalue) & all_df$qvalue <= 0.2
      }
      sig_df <- all_df[keep, , drop = FALSE]
    }
    if (nrow(sig_df) > 0) status <- "success_significant_pathways"
  }, error = function(e) {
    status <<- "error"
    error_message <<- conditionMessage(e)
  })

  write.table(
    all_df,
    file = file.path(od, "KEGG_all_tested_pathways.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  write.table(
    sig_df,
    file = file.path(od, "KEGG_enrichment.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  if (status == "success_significant_pathways") {
    write_kegg_plot(sig_df, od, set_name)
  }

  status_df <- data.frame(
    set = set_name,
    status = status,
    n_entrez_input = length(entrez),
    n_entrez_in_kegg = length(kegg_input),
    n_pathways_tested = nrow(all_df),
    n_significant_pathways = nrow(sig_df),
    error = error_message,
    stringsAsFactors = FALSE
  )
  write.table(
    status_df,
    file = file.path(od, "KEGG_status.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  summaries[[i]] <- status_df
}

summary_df <- do.call(rbind, summaries)
write.table(
  summary_df,
  file = file.path(outroot, "kegg_enrichment_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

combined_summary <- file.path(outroot, "enrichment_summary.tsv")
if (file.exists(combined_summary)) {
  backup <- file.path(outroot, paste0(
    "enrichment_summary.pre_kegg_rerun_minCG", min_cg, "_20260806.tsv"
  ))
  if (!file.exists(backup)) file.copy(combined_summary, backup)
  combined <- read.delim(combined_summary, sep = "\t", stringsAsFactors = FALSE)
  idx <- match(combined$set, summary_df$set)
  combined$KEGG <- summary_df$n_significant_pathways[idx]
  combined$KEGG_status <- summary_df$status[idx]
  write.table(
    combined,
    file = combined_summary,
    sep = "\t", quote = FALSE, row.names = FALSE
  )
}

writeLines(capture.output(sessionInfo()), file.path(cache_dir, "kegg_sessionInfo.txt"))
if (any(summary_df$status == "error")) {
  stop("One or more KEGG gene sets failed; inspect kegg_enrichment_summary.tsv")
}
message("DONE: ", file.path(outroot, "kegg_enrichment_summary.tsv"))
