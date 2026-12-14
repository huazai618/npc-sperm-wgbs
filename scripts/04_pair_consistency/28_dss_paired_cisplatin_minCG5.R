#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DSS)
  library(bsseq)
  library(GenomicRanges)
})

# Paired cisplatin analysis for the four patients with samples collected
# before and after chemotherapy. The subject fixed effect removes stable
# between-patient methylation differences from the treatment contrast.

PROJECT <- getwd()
BSSEQ_FILE <- file.path(PROJECT, "05_dmr_dss_nondirectional", "bsseq_all_samples.rds")
META_FILE <- file.path(PROJECT, "sample_metadata.tsv")
OUT_DIR <- file.path(
  PROJECT,
  "05_dmr_dss_nondirectional",
  "minCG5_paired_cisplatin_analysis"
)

MIN_CG <- 5L
P_THRESHOLD <- 1e-5
MIN_LEN <- 50L
MERGE_DISTANCE <- 100L
PCT_SIG <- 0.5
SMOOTHING_SPAN <- 500L

# A pair is evaluable in a DMR only when both samples meet these thresholds.
# They are deliberately configurable and are recorded in analysis_parameters.tsv.
MIN_REGION_COVERAGE <- 5L
MIN_COVERED_CPG <- 3L
MIN_PAIR_ABS_DELTA <- 0.05
MIN_MEAN_ABS_DELTA <- 0.10

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

resolve_bsseq_samples <- function(bs_names, requested_ids) {
  resolved <- integer(length(requested_ids))
  for (i in seq_along(requested_ids)) {
    sample_id <- requested_ids[[i]]
    exact <- which(bs_names == sample_id)
    if (length(exact) == 1L) {
      resolved[[i]] <- exact
      next
    }
    contained <- which(startsWith(bs_names, sample_id) | grepl(sample_id, bs_names, fixed = TRUE))
    if (length(contained) != 1L) {
      stop(
        "Cannot uniquely match sample ", sample_id,
        " to BSseq columns: ", paste(bs_names, collapse = ", ")
      )
    }
    resolved[[i]] <- contained
  }
  if (anyDuplicated(resolved)) stop("Multiple metadata rows matched the same BSseq column")
  resolved
}

aggregate_by_region <- function(mat, hits, n_regions) {
  result <- matrix(0, nrow = n_regions, ncol = ncol(mat))
  colnames(result) <- colnames(mat)
  if (length(hits) == 0L || n_regions == 0L) return(result)

  values <- mat[subjectHits(hits), , drop = FALSE]
  grouped <- rowsum(values, group = queryHits(hits), reorder = FALSE)
  result[as.integer(rownames(grouped)), ] <- grouped
  result
}

message("Reading metadata and BSseq object")
meta <- read.delim(META_FILE, stringsAsFactors = FALSE, check.names = FALSE)
required_meta <- c("sample_id", "subject_id", "group", "pair_type")
if (!all(required_meta %in% names(meta))) {
  stop("Metadata is missing columns: ", paste(setdiff(required_meta, names(meta)), collapse = ", "))
}

paired_meta <- meta[
  meta$pair_type == "paired" &
    meta$group %in% c("Before chemotherapy", "After chemotherapy"),
  ,
  drop = FALSE
]
paired_meta$Treatment <- factor(
  ifelse(paired_meta$group == "After chemotherapy", "After", "Before"),
  levels = c("Before", "After")
)
paired_meta$Pair <- factor(paired_meta$subject_id)
paired_meta <- paired_meta[order(paired_meta$Pair, paired_meta$Treatment), , drop = FALSE]

pair_counts <- table(paired_meta$Pair, paired_meta$Treatment)
if (nrow(pair_counts) != 4L || any(pair_counts != 1L)) {
  stop("Expected four complete Before/After pairs; observed:\n", paste(capture.output(pair_counts), collapse = "\n"))
}

bs_all <- readRDS(BSSEQ_FILE)
bs_names <- colnames(bs_all)
if (is.null(bs_names)) stop("BSseq object has no sample column names")
bs_idx <- resolve_bsseq_samples(bs_names, paired_meta$sample_id)
bs_pair <- bs_all[, bs_idx]
colnames(bs_pair) <- paired_meta$sample_id

design <- data.frame(
  Treatment = paired_meta$Treatment,
  Pair = paired_meta$Pair,
  row.names = paired_meta$sample_id
)
design_matrix <- model.matrix(~ Treatment + Pair, design)
if (!"TreatmentAfter" %in% colnames(design_matrix)) {
  stop("TreatmentAfter coefficient not found in design matrix")
}

write_tsv(
  cbind(
    paired_meta[, c("sample_id", "subject_id", "group")],
    Treatment = as.character(design$Treatment),
    Pair = as.character(design$Pair)
  ),
  file.path(OUT_DIR, "paired_design.tsv")
)
write_tsv(
  data.frame(
    parameter = c(
      "genome_build", "model", "tested_coefficient", "smoothing",
      "smoothing_span_bp", "p_threshold", "minCG", "min_length_bp",
      "merge_distance_bp", "pct_significant_CpG", "min_region_coverage_per_sample",
      "min_covered_CpG_per_sample", "min_pair_abs_delta_beta",
      "min_mean_abs_delta_beta"
    ),
    value = c(
      "hg19", "~ Treatment + Pair", "TreatmentAfter", "TRUE",
      SMOOTHING_SPAN, P_THRESHOLD, MIN_CG, MIN_LEN, MERGE_DISTANCE,
      PCT_SIG, MIN_REGION_COVERAGE, MIN_COVERED_CPG,
      MIN_PAIR_ABS_DELTA, MIN_MEAN_ABS_DELTA
    )
  ),
  file.path(OUT_DIR, "analysis_parameters.tsv")
)

message("Fitting DSS paired fixed-effect model: ~ Treatment + Pair")
fit <- DMLfit.multiFactor(
  bs_pair,
  design = design,
  formula = ~ Treatment + Pair,
  smoothing = TRUE,
  smoothing.span = SMOOTHING_SPAN
)
saveRDS(fit, file.path(OUT_DIR, "paired_DSS_model_fit.rds"), compress = TRUE)

message("Testing the adjusted After-versus-Before coefficient")
dml <- DMLtest.multiFactor(fit, coef = "TreatmentAfter")
dml_out <- gzfile(file.path(OUT_DIR, "paired_After_vs_Before_DMLtest.tsv.gz"), "wt")
write.table(dml, dml_out, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
close(dml_out)

message("Calling paired minCG=5 DMRs")
dmr <- callDMR(
  dml,
  p.threshold = P_THRESHOLD,
  minlen = MIN_LEN,
  minCG = MIN_CG,
  dis.merge = MERGE_DISTANCE,
  pct.sig = PCT_SIG
)

if (is.null(dmr) || NROW(dmr) == 0L) {
  empty_dmr <- data.frame(
    chr = character(), start = integer(), end = integer(), length = integer(),
    nCG = integer(), areaStat = double(), stringsAsFactors = FALSE
  )
  write_tsv(empty_dmr, file.path(OUT_DIR, "paired_After_vs_Before_DMR_minCG5.tsv"))
  write_tsv(empty_dmr, file.path(OUT_DIR, "paired_DMR_region_methylation_wide.tsv"))
  write_tsv(
    data.frame(
      dmr_id = character(), chr = character(), start = integer(), end = integer(),
      model_direction = character(), sample_id = character(), subject_id = character(),
      treatment = character(), methylation = double(), coverage = integer(),
      covered_CpG = integer(), stringsAsFactors = FALSE
    ),
    file.path(OUT_DIR, "paired_DMR_region_methylation_long.tsv")
  )
  write_tsv(
    data.frame(
      metric = c("paired_model_DMR", "consensus_3of4", "consensus_4of4"),
      n = c(0L, 0L, 0L)
    ),
    file.path(OUT_DIR, "paired_DMR_summary.tsv")
  )
  writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
  message("No DMR passed the prespecified paired minCG=5 criteria")
  quit(save = "no", status = 0L)
}

dmr$dmr_id <- sprintf("paired_DMR_%06d", seq_len(nrow(dmr)))
dmr$model_direction <- ifelse(dmr$areaStat > 0, "hyper_after", "hypo_after")

message("Calculating per-sample methylation and coverage in every paired DMR")
dmr_gr <- GRanges(dmr$chr, IRanges(dmr$start, dmr$end))
cpg_gr <- granges(bs_pair)
hits <- findOverlaps(dmr_gr, cpg_gr, ignore.strand = TRUE)

meth_counts <- getBSseq(bs_pair, type = "M")
total_counts <- getBSseq(bs_pair, type = "Cov")
region_meth <- aggregate_by_region(meth_counts, hits, nrow(dmr))
region_cov <- aggregate_by_region(total_counts, hits, nrow(dmr))
region_cpg <- aggregate_by_region((total_counts > 0) * 1L, hits, nrow(dmr))
region_beta <- region_meth / region_cov
region_beta[region_cov == 0] <- NA_real_

wide <- dmr
for (sample_id in paired_meta$sample_id) {
  wide[[paste0(sample_id, "_meth")]] <- region_beta[, sample_id]
  wide[[paste0(sample_id, "_coverage")]] <- region_cov[, sample_id]
  wide[[paste0(sample_id, "_covered_CpG")]] <- region_cpg[, sample_id]
}

subjects <- levels(paired_meta$Pair)
delta_matrix <- matrix(NA_real_, nrow = nrow(dmr), ncol = length(subjects))
evaluable_matrix <- matrix(FALSE, nrow = nrow(dmr), ncol = length(subjects))
colnames(delta_matrix) <- subjects
colnames(evaluable_matrix) <- subjects

for (subject_id in subjects) {
  before_id <- paired_meta$sample_id[
    paired_meta$subject_id == subject_id & paired_meta$Treatment == "Before"
  ]
  after_id <- paired_meta$sample_id[
    paired_meta$subject_id == subject_id & paired_meta$Treatment == "After"
  ]
  before_beta <- region_beta[, before_id]
  after_beta <- region_beta[, after_id]
  before_cov <- region_cov[, before_id]
  after_cov <- region_cov[, after_id]
  before_cpg <- region_cpg[, before_id]
  after_cpg <- region_cpg[, after_id]

  evaluable <-
    before_cov >= MIN_REGION_COVERAGE & after_cov >= MIN_REGION_COVERAGE &
    before_cpg >= MIN_COVERED_CPG & after_cpg >= MIN_COVERED_CPG
  delta <- after_beta - before_beta
  delta[!evaluable] <- NA_real_

  delta_matrix[, subject_id] <- delta
  evaluable_matrix[, subject_id] <- evaluable
  wide[[paste0(subject_id, "_After_minus_Before")]] <- delta
  wide[[paste0(subject_id, "_evaluable")]] <- evaluable
}

model_sign <- ifelse(wide$areaStat > 0, 1, -1)
same_sign <- sweep(sign(delta_matrix), 1, model_sign, FUN = "==")
same_sign[is.na(same_sign)] <- FALSE
same_sign_effect <- same_sign & abs(delta_matrix) >= MIN_PAIR_ABS_DELTA

wide$n_pairs_evaluable <- rowSums(evaluable_matrix)
wide$n_pairs_same_direction <- rowSums(same_sign)
wide$n_pairs_same_direction_abs_delta_ge_0.05 <- rowSums(same_sign_effect)
wide$mean_delta_beta <- rowMeans(delta_matrix, na.rm = TRUE)
wide$median_delta_beta <- apply(delta_matrix, 1, median, na.rm = TRUE)
wide$mean_delta_beta[wide$n_pairs_evaluable == 0L] <- NA_real_
wide$median_delta_beta[wide$n_pairs_evaluable == 0L] <- NA_real_
wide$abs_mean_delta_beta <- abs(wide$mean_delta_beta)
wide$mean_direction_matches_model <- sign(wide$mean_delta_beta) == model_sign

# Primary consensus sets require all four pairs to be evaluable. This prevents
# missing low-coverage pairs from being silently treated as agreement.
wide$consensus_3of4 <-
  wide$n_pairs_evaluable == 4L &
  wide$n_pairs_same_direction_abs_delta_ge_0.05 >= 3L &
  wide$abs_mean_delta_beta >= MIN_MEAN_ABS_DELTA &
  wide$mean_direction_matches_model
wide$consensus_4of4 <-
  wide$n_pairs_evaluable == 4L &
  wide$n_pairs_same_direction_abs_delta_ge_0.05 == 4L &
  wide$abs_mean_delta_beta >= MIN_MEAN_ABS_DELTA &
  wide$mean_direction_matches_model

write_tsv(dmr, file.path(OUT_DIR, "paired_After_vs_Before_DMR_minCG5.tsv"))
write_tsv(wide, file.path(OUT_DIR, "paired_DMR_region_methylation_wide.tsv"))
write_tsv(
  wide[wide$consensus_3of4, , drop = FALSE],
  file.path(OUT_DIR, "paired_consensus_DMR_3of4.tsv")
)
write_tsv(
  wide[wide$consensus_4of4, , drop = FALSE],
  file.path(OUT_DIR, "paired_consensus_DMR_4of4.tsv")
)

long_rows <- vector("list", nrow(paired_meta))
for (i in seq_len(nrow(paired_meta))) {
  sample_id <- paired_meta$sample_id[[i]]
  long_rows[[i]] <- data.frame(
    dmr_id = wide$dmr_id,
    chr = wide$chr,
    start = wide$start,
    end = wide$end,
    model_direction = wide$model_direction,
    sample_id = sample_id,
    subject_id = paired_meta$subject_id[[i]],
    treatment = as.character(paired_meta$Treatment[[i]]),
    methylation = region_beta[, sample_id],
    coverage = region_cov[, sample_id],
    covered_CpG = region_cpg[, sample_id],
    stringsAsFactors = FALSE
  )
}
write_tsv(
  do.call(rbind, long_rows),
  file.path(OUT_DIR, "paired_DMR_region_methylation_long.tsv")
)

summary <- data.frame(
  metric = c(
    "paired_model_DMR", "hyper_after_DMR", "hypo_after_DMR",
    "all_4_pairs_evaluable", "consensus_3of4", "consensus_4of4"
  ),
  n = c(
    nrow(wide),
    sum(wide$model_direction == "hyper_after"),
    sum(wide$model_direction == "hypo_after"),
    sum(wide$n_pairs_evaluable == 4L),
    sum(wide$consensus_3of4),
    sum(wide$consensus_4of4)
  )
)
write_tsv(summary, file.path(OUT_DIR, "paired_DMR_summary.tsv"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
message("Paired DSS and per-subject consensus analysis complete: ", OUT_DIR)
