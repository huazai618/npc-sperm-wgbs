suppressPackageStartupMessages({
  library(DSS)
})

project <- getwd()
root <- file.path(project, "05_dmr_dss_nondirectional")
min_cg <- 5L
comparisons <- c("Control_vs_Before", "Control_vs_After", "Before_vs_After")

run_one <- function(comp) {
  source_dml <- file.path(
    root, paste0(comp, "_minCG3"), paste0(comp, "_DMLtest.tsv.gz")
  )
  if (!file.exists(source_dml)) stop("Missing DML test file: ", source_dml)

  output_dir <- file.path(root, paste0(comp, "_minCG", min_cg))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_dmr <- file.path(
    output_dir, paste0(comp, "_DMR_minCG", min_cg, ".tsv")
  )

  message("Reading existing DML test: ", source_dml)
  dml <- read.delim(gzfile(source_dml), stringsAsFactors = FALSE)
  message("Calling DMRs: ", comp, " minCG=", min_cg)
  dmr <- callDMR(
    dml,
    p.threshold = 1e-5,
    minlen = 50,
    minCG = min_cg,
    dis.merge = 100,
    pct.sig = 0.5
  )
  write.table(dmr, output_dmr, sep = "\t", quote = FALSE, row.names = FALSE)

  data.frame(
    comparison = comp,
    minCG = min_cg,
    source_DMLtest = source_dml,
    n_DMR = nrow(dmr),
    n_hyper_group1 = sum(dmr$diff.Methy > 0, na.rm = TRUE),
    positive_areaStat = sum(dmr$areaStat > 0, na.rm = TRUE),
    n_hypo_group1 = sum(dmr$diff.Methy < 0, na.rm = TRUE),
    negative_areaStat = sum(dmr$areaStat < 0, na.rm = TRUE),
    median_nCG = if (nrow(dmr)) median(dmr$nCG) else NA_real_,
    median_length = if (nrow(dmr)) median(dmr$end - dmr$start + 1) else NA_real_,
    stringsAsFactors = FALSE
  )
}

summary <- do.call(rbind, lapply(comparisons, run_one))
write.table(
  summary,
  file.path(root, "dmr_minCG5_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
writeLines(capture.output(sessionInfo()), file.path(root, "dmr_minCG5_sessionInfo.txt"))
message("DONE: ", file.path(root, "dmr_minCG5_summary.tsv"))
