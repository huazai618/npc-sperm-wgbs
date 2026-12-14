suppressPackageStartupMessages({
  library(DSS)
  library(bsseq)
})

out_root <- "05_dmr_dss_nondirectional"
dir.create(out_root, showWarnings = FALSE, recursive = TRUE)

meta <- read.delim("sample_metadata.tsv", stringsAsFactors = FALSE, check.names = FALSE)
meta$group_simple <- ifelse(meta$group == "Before chemotherapy", "Before", ifelse(meta$group == "After chemotherapy", "After", "Control"))

cov_dir <- "03_methylation_nondirectional"
find_cov <- function(r1) {
  stem <- sub("\\.R1\\.fastq\\.gz$", "", r1)
  f <- file.path(cov_dir, paste0(stem, ".R1_val_1_bismark_bt2_pe.deduplicated.bismark.cov.gz"))
  if (!file.exists(f)) stop("Missing cov file: ", f)
  f
}
meta$cov <- vapply(meta$R1, find_cov, character(1))

read_cov_for_dss <- function(path) {
  message("Reading ", path)
  x <- read.table(gzfile(path), sep="\t", header=FALSE, stringsAsFactors=FALSE,
                  col.names=c("chr","pos","end","pct","N","X"))
  # Bismark cov columns are methylation percentage, methylated count, unmethylated count.
  # DSS expects N=total coverage and X=methylated count.
  data.frame(chr=x$chr, pos=as.integer(x$pos), N=as.integer(x$N + x$X), X=as.integer(x$N))
}

cache_rds <- file.path(out_root, "bsseq_all_samples.rds")
if (file.exists(cache_rds)) {
  BSobj <- readRDS(cache_rds)
} else {
  dat <- lapply(meta$cov, read_cov_for_dss)
  names(dat) <- meta$sample_id
  BSobj <- makeBSseqData(dat, meta$sample_id)
  saveRDS(BSobj, cache_rds)
}

write_meta <- meta[, c("sample_id", "subject_id", "group", "group_simple", "pair_type", "cov")]
write.table(write_meta, file=file.path(out_root, "dmr_sample_metadata.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

comparisons <- list(
  Control_vs_Before = list(g1=meta$sample_id[meta$group_simple=="Control"], g2=meta$sample_id[meta$group_simple=="Before"]),
  Control_vs_After  = list(g1=meta$sample_id[meta$group_simple=="Control"], g2=meta$sample_id[meta$group_simple=="After"]),
  Before_vs_After   = list(g1=meta$sample_id[meta$group_simple=="Before"],  g2=meta$sample_id[meta$group_simple=="After"])
)

run_one <- function(comp_name, g1, g2, minCG) {
  od <- file.path(out_root, paste0(comp_name, "_minCG", minCG))
  dir.create(od, showWarnings=FALSE, recursive=TRUE)
  message("Running ", comp_name, " minCG=", minCG)
  dml_file <- file.path(od, paste0(comp_name, "_DMLtest.tsv.gz"))
  dmr_file <- file.path(od, paste0(comp_name, "_DMR_minCG", minCG, ".tsv"))
  if (file.exists(dml_file)) {
    dml <- read.delim(gzfile(dml_file), stringsAsFactors=FALSE)
  } else {
    dml <- DMLtest(BSobj, group1=g1, group2=g2, smoothing=TRUE, smoothing.span=500, ncores=4)
    write.table(dml, gzfile(dml_file), sep="\t", quote=FALSE, row.names=FALSE)
  }
  dmr <- callDMR(dml, p.threshold=1e-5, minlen=50, minCG=minCG, dis.merge=100, pct.sig=0.5)
  write.table(dmr, file=dmr_file, sep="\t", quote=FALSE, row.names=FALSE)
  summary <- data.frame(
    comparison=comp_name,
    minCG=minCG,
    group1=paste(g1, collapse=","),
    group2=paste(g2, collapse=","),
    n_DMR=nrow(dmr),
    n_hyper=sum(dmr$areaStat > 0, na.rm=TRUE),
    n_hypo=sum(dmr$areaStat < 0, na.rm=TRUE),
    median_nCG=ifelse(nrow(dmr)>0, median(dmr$nCG), NA),
    median_length=ifelse(nrow(dmr)>0, median(dmr$end-dmr$start+1), NA)
  )
  write.table(summary, file=file.path(od, paste0(comp_name, "_summary.tsv")), sep="\t", quote=FALSE, row.names=FALSE)
  summary
}

summaries <- list()
for (cn in names(comparisons)) {
  g1 <- comparisons[[cn]]$g1; g2 <- comparisons[[cn]]$g2
  for (minCG in c(3,2)) {
    summaries[[paste(cn,minCG,sep="_")]] <- run_one(cn, g1, g2, minCG)
  }
}
summary_df <- do.call(rbind, summaries)
write.table(summary_df, file=file.path(out_root, "dmr_minCG2_vs_minCG3_summary.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
message("DONE")
