#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DSS)
  library(bsseq)
  library(GenomicRanges)
})

PROJECT <- getwd()
ROOT_OUT <- file.path(
  PROJECT,
  "05_dmr_dss_nondirectional",
  "minCG5_paired_cisplatin_analysis"
)
DML_FILE <- file.path(ROOT_OUT, "paired_After_vs_Before_DMLtest.tsv.gz")
BSSEQ_FILE <- file.path(PROJECT, "05_dmr_dss_nondirectional", "bsseq_all_samples.rds")
META_FILE <- file.path(PROJECT, "sample_metadata.tsv")

THRESHOLDS <- c(
  primary_p1e5 = 1e-5,
  sensitivity_p1e4 = 1e-4,
  exploratory_p1e3 = 1e-3,
  exploratory_p1e2 = 1e-2
)
MIN_CG <- 5L
MIN_LEN <- 50L
MERGE_DISTANCE <- 100L
PCT_SIG <- 0.5
MIN_REGION_COVERAGE <- 5L
MIN_COVERED_CPG <- 3L
MIN_PAIR_ABS_DELTA <- 0.05
MIN_MEAN_ABS_DELTA <- 0.10

dir.create(ROOT_OUT, recursive = TRUE, showWarnings = FALSE)

write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

empty_dmr <- function() {
  data.frame(
    chr = character(), start = integer(), end = integer(), length = integer(),
    nCG = integer(), areaStat = double(), stringsAsFactors = FALSE
  )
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
      stop("Cannot uniquely match sample ", sample_id, " to BSseq columns")
    }
    resolved[[i]] <- contained
  }
  if (anyDuplicated(resolved)) stop("Multiple sample IDs matched the same BSseq column")
  resolved
}

aggregate_by_region <- function(mat, hits, n_regions) {
  result <- matrix(0, nrow = n_regions, ncol = ncol(mat))
  colnames(result) <- colnames(mat)
  if (length(hits) == 0L || n_regions == 0L) return(result)
  grouped <- rowsum(
    mat[subjectHits(hits), , drop = FALSE],
    group = queryHits(hits),
    reorder = FALSE
  )
  result[as.integer(rownames(grouped)), ] <- grouped
  result
}

message("Reading the completed paired DML table: ", DML_FILE)
dml <- read.delim(
  gzfile(DML_FILE),
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("NA", "NaN")
)

pvalue_summary <- data.frame(
  metric = c(
    "DML_rows", "finite_pvalue", "p_le_1e-5", "p_le_1e-4",
    "p_le_1e-3", "p_le_1e-2", "FDR_le_0.05"
  ),
  n = c(
    nrow(dml), sum(is.finite(dml$pvals)),
    sum(dml$pvals <= 1e-5, na.rm = TRUE),
    sum(dml$pvals <= 1e-4, na.rm = TRUE),
    sum(dml$pvals <= 1e-3, na.rm = TRUE),
    sum(dml$pvals <= 1e-2, na.rm = TRUE),
    sum(dml$fdrs <= 0.05, na.rm = TRUE)
  )
)
write_tsv(pvalue_summary, file.path(ROOT_OUT, "paired_DML_pvalue_counts.tsv"))

dmr_sets <- list()
threshold_summary <- list()
for (label in names(THRESHOLDS)) {
  threshold <- unname(THRESHOLDS[[label]])
  message("Calling minCG=5 DMRs for ", label, " (p=", threshold, ")")
  dmr <- suppressWarnings(callDMR(
    dml,
    p.threshold = threshold,
    minlen = MIN_LEN,
    minCG = MIN_CG,
    dis.merge = MERGE_DISTANCE,
    pct.sig = PCT_SIG
  ))
  if (is.null(dmr) || NROW(dmr) == 0L) dmr <- empty_dmr()
  if (nrow(dmr)) {
    dmr$threshold_label <- label
    dmr$p_threshold <- threshold
    dmr$dmr_id <- sprintf("%s_DMR_%06d", label, seq_len(nrow(dmr)))
    dmr$model_direction <- ifelse(dmr$areaStat > 0, "hyper_after", "hypo_after")
  } else {
    dmr$threshold_label <- character()
    dmr$p_threshold <- double()
    dmr$dmr_id <- character()
    dmr$model_direction <- character()
  }
  tier_dir <- file.path(ROOT_OUT, label)
  dir.create(tier_dir, recursive = TRUE, showWarnings = FALSE)
  write_tsv(dmr, file.path(tier_dir, "paired_DMR_minCG5.tsv"))
  dmr_sets[[label]] <- dmr
  threshold_summary[[label]] <- data.frame(
    threshold_label = label,
    p_threshold = threshold,
    n_DMR = nrow(dmr),
    n_hyper_after = sum(dmr$model_direction == "hyper_after"),
    n_hypo_after = sum(dmr$model_direction == "hypo_after"),
    stringsAsFactors = FALSE
  )
}
write_tsv(
  do.call(rbind, threshold_summary),
  file.path(ROOT_OUT, "paired_DMR_threshold_sensitivity.tsv")
)

combined <- do.call(rbind, dmr_sets)
if (is.null(combined) || nrow(combined) == 0L) {
  message("No paired minCG=5 DMRs were found at any prespecified sensitivity threshold")
  writeLines(capture.output(sessionInfo()), file.path(ROOT_OUT, "sensitivity_sessionInfo.txt"))
  quit(save = "no", status = 0L)
}
rownames(combined) <- NULL
rm(dml)
invisible(gc())

message("Reading BSseq once to calculate all threshold-specific regional changes")
meta <- read.delim(META_FILE, stringsAsFactors = FALSE, check.names = FALSE)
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
if (nrow(pair_counts) != 4L || any(pair_counts != 1L)) stop("Expected four complete pairs")

bs_all <- readRDS(BSSEQ_FILE)
bs_idx <- resolve_bsseq_samples(colnames(bs_all), paired_meta$sample_id)
bs_pair <- bs_all[, bs_idx]
colnames(bs_pair) <- paired_meta$sample_id

dmr_gr <- GRanges(combined$chr, IRanges(combined$start, combined$end))
cpg_gr <- granges(bs_pair)
hits <- findOverlaps(dmr_gr, cpg_gr, ignore.strand = TRUE)
meth_counts <- getBSseq(bs_pair, type = "M")
total_counts <- getBSseq(bs_pair, type = "Cov")
region_meth <- aggregate_by_region(meth_counts, hits, nrow(combined))
region_cov <- aggregate_by_region(total_counts, hits, nrow(combined))
region_cpg <- aggregate_by_region((total_counts > 0) * 1L, hits, nrow(combined))
region_beta <- region_meth / region_cov
region_beta[region_cov == 0] <- NA_real_

wide <- combined
for (sample_id in paired_meta$sample_id) {
  wide[[paste0(sample_id, "_meth")]] <- region_beta[, sample_id]
  wide[[paste0(sample_id, "_coverage")]] <- region_cov[, sample_id]
  wide[[paste0(sample_id, "_covered_CpG")]] <- region_cpg[, sample_id]
}

subjects <- levels(paired_meta$Pair)
delta_matrix <- matrix(NA_real_, nrow = nrow(wide), ncol = length(subjects))
evaluable_matrix <- matrix(FALSE, nrow = nrow(wide), ncol = length(subjects))
colnames(delta_matrix) <- subjects
colnames(evaluable_matrix) <- subjects

for (subject_id in subjects) {
  before_id <- paired_meta$sample_id[
    paired_meta$subject_id == subject_id & paired_meta$Treatment == "Before"
  ]
  after_id <- paired_meta$sample_id[
    paired_meta$subject_id == subject_id & paired_meta$Treatment == "After"
  ]
  evaluable <-
    region_cov[, before_id] >= MIN_REGION_COVERAGE &
    region_cov[, after_id] >= MIN_REGION_COVERAGE &
    region_cpg[, before_id] >= MIN_COVERED_CPG &
    region_cpg[, after_id] >= MIN_COVERED_CPG
  delta <- region_beta[, after_id] - region_beta[, before_id]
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

final_summary <- list()
for (label in names(THRESHOLDS)) {
  tier_dir <- file.path(ROOT_OUT, label)
  idx <- which(wide$threshold_label == label)
  tier <- wide[idx, , drop = FALSE]
  write_tsv(tier, file.path(tier_dir, "paired_DMR_region_methylation_wide.tsv"))
  write_tsv(
    tier[tier$consensus_3of4, , drop = FALSE],
    file.path(tier_dir, "paired_consensus_DMR_3of4.tsv")
  )
  write_tsv(
    tier[tier$consensus_4of4, , drop = FALSE],
    file.path(tier_dir, "paired_consensus_DMR_4of4.tsv")
  )

  if (nrow(tier) == 0L) {
    long_table <- data.frame(
      dmr_id = character(), chr = character(), start = integer(), end = integer(),
      model_direction = character(), sample_id = character(), subject_id = character(),
      treatment = character(), methylation = double(), coverage = integer(),
      covered_CpG = integer(), stringsAsFactors = FALSE
    )
  } else {
    long_rows <- vector("list", nrow(paired_meta))
    for (i in seq_len(nrow(paired_meta))) {
      sample_id <- paired_meta$sample_id[[i]]
      long_rows[[i]] <- data.frame(
        dmr_id = tier$dmr_id,
        chr = tier$chr,
        start = tier$start,
        end = tier$end,
        model_direction = tier$model_direction,
        sample_id = sample_id,
        subject_id = paired_meta$subject_id[[i]],
        treatment = as.character(paired_meta$Treatment[[i]]),
        methylation = region_beta[idx, sample_id],
        coverage = region_cov[idx, sample_id],
        covered_CpG = region_cpg[idx, sample_id],
        stringsAsFactors = FALSE
      )
    }
    long_table <- do.call(rbind, long_rows)
  }
  write_tsv(
    long_table,
    file.path(tier_dir, "paired_DMR_region_methylation_long.tsv")
  )
  final_summary[[label]] <- data.frame(
    threshold_label = label,
    p_threshold = unname(THRESHOLDS[[label]]),
    n_DMR = nrow(tier),
    n_hyper_after = sum(tier$model_direction == "hyper_after"),
    n_hypo_after = sum(tier$model_direction == "hypo_after"),
    n_all_4_pairs_evaluable = sum(tier$n_pairs_evaluable == 4L),
    n_consensus_3of4 = sum(tier$consensus_3of4),
    n_consensus_4of4 = sum(tier$consensus_4of4),
    stringsAsFactors = FALSE
  )
}
write_tsv(
  do.call(rbind, final_summary),
  file.path(ROOT_OUT, "paired_DMR_consensus_threshold_summary.tsv")
)
writeLines(capture.output(sessionInfo()), file.path(ROOT_OUT, "sensitivity_sessionInfo.txt"))
message("Threshold sensitivity and per-subject consensus analysis complete: ", ROOT_OUT)
