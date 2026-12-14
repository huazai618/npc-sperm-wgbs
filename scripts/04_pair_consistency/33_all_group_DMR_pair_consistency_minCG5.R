#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(bsseq)
  library(GenomicRanges)
  library(ggplot2)
})

PROJECT <- getwd()
RESULT_ROOT <- file.path(
  PROJECT,
  "05_dmr_dss_nondirectional",
  "minCG5_main_analysis"
)
BSSEQ_FILE <- file.path(
  PROJECT,
  "05_dmr_dss_nondirectional",
  "bsseq_all_samples.rds"
)
META_FILE <- file.path(PROJECT, "sample_metadata.tsv")
DMR_FILE <- file.path(
  RESULT_ROOT,
  "Before_vs_After",
  "Before_vs_After.minCG5.annotated.cleaned.tsv"
)
OUT_DIR <- file.path(
  RESULT_ROOT,
  "Before_vs_After",
  "all_DMR_pair_consistency"
)

MIN_REGION_COVERAGE <- 5L
MIN_COMMON_CPG <- 3L
MIN_PAIR_ABS_DELTA <- 0.05

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

write_tsv <- function(x, path) {
  write.table(
    x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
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
    contained <- which(
      startsWith(bs_names, sample_id) |
        grepl(sample_id, bs_names, fixed = TRUE)
    )
    if (length(contained) != 1L) {
      stop("Cannot uniquely match sample ", sample_id, " to BSseq columns")
    }
    resolved[[i]] <- contained
  }
  if (anyDuplicated(resolved)) {
    stop("Multiple metadata rows matched the same BSseq column")
  }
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

split_gene_symbols <- function(x) {
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0L) return(character())
  genes <- trimws(unlist(strsplit(x, ";", fixed = TRUE)))
  sort(unique(genes[nzchar(genes)]))
}

message("Reading all minCG=5 Before-versus-After group DMRs")
dmr <- read.delim(
  DMR_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
if (nrow(dmr) != 4996L) {
  warning("Expected 4,996 DMRs but found ", nrow(dmr))
}
required_dmr <- c(
  "chr", "start", "end", "nCG", "diff.Methy", "abs_diff",
  "overlap_gene_symbols", "promoter_gene_symbols", "nearest_gene_symbol"
)
if (!all(required_dmr %in% names(dmr))) {
  stop("Missing DMR columns: ", paste(setdiff(required_dmr, names(dmr)), collapse = ", "))
}
dmr$dmr_id <- sprintf("group_DMR_%06d", seq_len(nrow(dmr)))
dmr$group_after_minus_before <- -dmr$diff.Methy
dmr$group_direction <- ifelse(
  dmr$group_after_minus_before > 0,
  "after_hyper",
  "after_hypo"
)

message("Reading paired sample metadata and BSseq object")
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
paired_meta <- paired_meta[
  order(paired_meta$Pair, paired_meta$Treatment),
  ,
  drop = FALSE
]
pair_counts <- table(paired_meta$Pair, paired_meta$Treatment)
if (nrow(pair_counts) != 4L || any(pair_counts != 1L)) {
  stop("Expected four complete Before/After pairs")
}

bs_all <- readRDS(BSSEQ_FILE)
bs_idx <- resolve_bsseq_samples(colnames(bs_all), paired_meta$sample_id)
bs_pair <- bs_all[, bs_idx]
colnames(bs_pair) <- paired_meta$sample_id

message("Locating CpGs that overlap the 4,996 group DMRs")
dmr_gr <- GRanges(dmr$chr, IRanges(dmr$start, dmr$end))
all_hits <- findOverlaps(dmr_gr, granges(bs_pair), ignore.strand = TRUE)
covered_bs_rows <- sort(unique(subjectHits(all_hits)))
message("Overlapping BSseq CpG rows: ", format(length(covered_bs_rows), big.mark = ","))

bs_region <- bs_pair[covered_bs_rows, ]
region_hits <- findOverlaps(dmr_gr, granges(bs_region), ignore.strand = TRUE)

message("Loading methylated and total reads for overlapping CpGs")
meth_counts <- getBSseq(bs_region, type = "M")
total_counts <- getBSseq(bs_region, type = "Cov")
region_cpg_all <- aggregate_by_region(
  (total_counts > 0) * 1L,
  region_hits,
  nrow(dmr)
)

wide <- dmr
subjects <- levels(paired_meta$Pair)
delta_matrix <- matrix(
  NA_real_, nrow = nrow(wide), ncol = length(subjects),
  dimnames = list(NULL, subjects)
)
evaluable_matrix <- matrix(
  FALSE, nrow = nrow(wide), ncol = length(subjects),
  dimnames = list(NULL, subjects)
)

message("Calculating changes at CpGs covered both before and after")
for (subject_id in subjects) {
  before_id <- paired_meta$sample_id[
    paired_meta$subject_id == subject_id & paired_meta$Treatment == "Before"
  ]
  after_id <- paired_meta$sample_id[
    paired_meta$subject_id == subject_id & paired_meta$Treatment == "After"
  ]

  before_site_cov <- total_counts[, before_id]
  after_site_cov <- total_counts[, after_id]
  common_site <- before_site_cov > 0 & after_site_cov > 0
  common_hits <- region_hits[
    common_site[subjectHits(region_hits)]
  ]

  before_site_beta <- meth_counts[, before_id] / before_site_cov
  after_site_beta <- meth_counts[, after_id] / after_site_cov
  before_site_beta[!common_site] <- 0
  after_site_beta[!common_site] <- 0

  before_beta_sum <- aggregate_by_region(
    matrix(before_site_beta, ncol = 1L, dimnames = list(NULL, before_id)),
    common_hits,
    nrow(dmr)
  )[, 1]
  after_beta_sum <- aggregate_by_region(
    matrix(after_site_beta, ncol = 1L, dimnames = list(NULL, after_id)),
    common_hits,
    nrow(dmr)
  )[, 1]
  before_cov <- aggregate_by_region(
    matrix(before_site_cov, ncol = 1L, dimnames = list(NULL, before_id)),
    common_hits,
    nrow(dmr)
  )[, 1]
  after_cov <- aggregate_by_region(
    matrix(after_site_cov, ncol = 1L, dimnames = list(NULL, after_id)),
    common_hits,
    nrow(dmr)
  )[, 1]
  common_cpg <- aggregate_by_region(
    matrix(as.integer(common_site), ncol = 1L),
    common_hits,
    nrow(dmr)
  )[, 1]
  before_beta <- before_beta_sum / common_cpg
  after_beta <- after_beta_sum / common_cpg
  before_beta[common_cpg == 0L] <- NA_real_
  after_beta[common_cpg == 0L] <- NA_real_

  evaluable <-
    before_cov >= MIN_REGION_COVERAGE &
    after_cov >= MIN_REGION_COVERAGE &
    common_cpg >= MIN_COMMON_CPG
  delta <- after_beta - before_beta
  delta[!evaluable] <- NA_real_

  delta_matrix[, subject_id] <- delta
  evaluable_matrix[, subject_id] <- evaluable

  wide[[paste0(subject_id, "_Before_meth")]] <- before_beta
  wide[[paste0(subject_id, "_After_meth")]] <- after_beta
  wide[[paste0(subject_id, "_After_minus_Before")]] <- delta
  wide[[paste0(subject_id, "_Before_cov")]] <- before_cov
  wide[[paste0(subject_id, "_After_cov")]] <- after_cov
  wide[[paste0(subject_id, "_Before_all_covered_CpG")]] <-
    region_cpg_all[, before_id]
  wide[[paste0(subject_id, "_After_all_covered_CpG")]] <-
    region_cpg_all[, after_id]
  wide[[paste0(subject_id, "_common_covered_CpG")]] <- common_cpg
  wide[[paste0(subject_id, "_evaluable")]] <- evaluable
  wide[[paste0(subject_id, "_status")]] <- ifelse(
    !evaluable,
    "coverage_insufficient",
    ifelse(
      abs(delta) < MIN_PAIR_ABS_DELTA,
      "no_meaningful_change",
      ifelse(delta > 0, "after_hyper", "after_hypo")
    )
  )
}

after_hyper_matrix <- evaluable_matrix & delta_matrix >= MIN_PAIR_ABS_DELTA
after_hypo_matrix <- evaluable_matrix & delta_matrix <= -MIN_PAIR_ABS_DELTA
no_change_matrix <-
  evaluable_matrix & !after_hyper_matrix & !after_hypo_matrix

wide$n_pairs_evaluable <- rowSums(evaluable_matrix)
wide$n_pairs_after_hyper <- rowSums(after_hyper_matrix)
wide$n_pairs_after_hypo <- rowSums(after_hypo_matrix)
wide$n_pairs_no_meaningful_change <- rowSums(no_change_matrix)
wide$n_pairs_coverage_insufficient <- 4L - wide$n_pairs_evaluable
wide$mean_delta_beta <- rowMeans(delta_matrix, na.rm = TRUE)
wide$median_delta_beta <- apply(delta_matrix, 1, median, na.rm = TRUE)
wide$mean_delta_beta[wide$n_pairs_evaluable == 0L] <- NA_real_
wide$median_delta_beta[wide$n_pairs_evaluable == 0L] <- NA_real_
wide$abs_mean_delta_beta <- abs(wide$mean_delta_beta)

wide$patient_direction_category <- "direction_inconsistent"
wide$patient_direction_category[wide$n_pairs_evaluable < 3L] <-
  "coverage_insufficient"
wide$patient_direction_category[
  wide$n_pairs_evaluable == 4L & wide$n_pairs_after_hyper == 4L
] <- "4of4_after_hyper"
wide$patient_direction_category[
  wide$n_pairs_evaluable == 4L & wide$n_pairs_after_hypo == 4L
] <- "4of4_after_hypo"
wide$patient_direction_category[
  wide$n_pairs_evaluable == 4L & wide$n_pairs_after_hyper == 3L
] <- "strict_3of4_after_hyper"
wide$patient_direction_category[
  wide$n_pairs_evaluable == 4L & wide$n_pairs_after_hypo == 3L
] <- "strict_3of4_after_hypo"
wide$patient_direction_category[
  wide$n_pairs_evaluable == 3L & wide$n_pairs_after_hyper == 3L
] <- "3of3_evaluable_after_hyper"
wide$patient_direction_category[
  wide$n_pairs_evaluable == 3L & wide$n_pairs_after_hypo == 3L
] <- "3of3_evaluable_after_hypo"

wide$patient_consensus_direction <- ifelse(
  grepl("after_hyper$", wide$patient_direction_category),
  "after_hyper",
  ifelse(
    grepl("after_hypo$", wide$patient_direction_category),
    "after_hypo",
    NA_character_
  )
)
wide$patient_consensus_matches_group <-
  !is.na(wide$patient_consensus_direction) &
  wide$patient_consensus_direction == wide$group_direction

wide$strict_3of4_fourth_status <- NA_character_
strict_rows <- which(grepl("^strict_3of4_", wide$patient_direction_category))
for (i in strict_rows) {
  target <- if (
    grepl("after_hyper$", wide$patient_direction_category[[i]])
  ) "after_hyper" else "after_hypo"
  patient_statuses <- vapply(
    subjects,
    function(subject_id) wide[[paste0(subject_id, "_status")]][[i]],
    character(1)
  )
  wide$strict_3of4_fourth_status[[i]] <- paste(
    sort(patient_statuses[patient_statuses != target]),
    collapse = ";"
  )
}

wide$group_support_category <- "direction_inconsistent"
wide$group_support_category[
  wide$patient_direction_category == "coverage_insufficient"
] <- "coverage_insufficient"
wide$group_support_category[
  grepl("^4of4_", wide$patient_direction_category) &
    wide$patient_consensus_matches_group
] <- "group_supported_4of4"
wide$group_support_category[
  grepl("^strict_3of4_", wide$patient_direction_category) &
    wide$patient_consensus_matches_group
] <- "group_supported_strict_3of4"
wide$group_support_category[
  grepl("^3of3_evaluable_", wide$patient_direction_category) &
    wide$patient_consensus_matches_group
] <- "group_supported_3of3_evaluable"
wide$group_support_category[
  !is.na(wide$patient_consensus_direction) &
    !wide$patient_consensus_matches_group
] <- "patient_consensus_opposes_group"

message("Writing full patient-level consistency table")
write_tsv(
  wide,
  file.path(OUT_DIR, "Before_vs_After.all4996_pair_consistency.tsv")
)

direction_levels <- c(
  "4of4_after_hyper", "4of4_after_hypo",
  "strict_3of4_after_hyper", "strict_3of4_after_hypo",
  "3of3_evaluable_after_hyper", "3of3_evaluable_after_hypo",
  "direction_inconsistent", "coverage_insufficient"
)
direction_summary <- as.data.frame(table(factor(
  wide$patient_direction_category,
  levels = direction_levels
)))
names(direction_summary) <- c("patient_direction_category", "n_DMR")
direction_summary$percent_DMR <- 100 * direction_summary$n_DMR / nrow(wide)
write_tsv(
  direction_summary,
  file.path(OUT_DIR, "patient_direction_category_summary.tsv")
)

support_levels <- c(
  "group_supported_4of4",
  "group_supported_strict_3of4",
  "group_supported_3of3_evaluable",
  "patient_consensus_opposes_group",
  "direction_inconsistent",
  "coverage_insufficient"
)
support_summary <- as.data.frame(table(factor(
  wide$group_support_category,
  levels = support_levels
)))
names(support_summary) <- c("group_support_category", "n_DMR")
support_summary$percent_DMR <- 100 * support_summary$n_DMR / nrow(wide)
write_tsv(
  support_summary,
  file.path(OUT_DIR, "group_direction_support_summary.tsv")
)

strict_fourth_summary <- as.data.frame(table(
  patient_direction_category = wide$patient_direction_category[strict_rows],
  fourth_patient_status = wide$strict_3of4_fourth_status[strict_rows]
))
names(strict_fourth_summary)[[3]] <- "n_DMR"
strict_fourth_summary <- strict_fourth_summary[
  strict_fourth_summary$n_DMR > 0L,
  ,
  drop = FALSE
]
write_tsv(
  strict_fourth_summary,
  file.path(OUT_DIR, "strict_3of4_fourth_status_summary.tsv")
)

candidate_files <- c(
  group_supported_4of4 = "group_supported_4of4.tsv",
  group_supported_strict_3of4 = "group_supported_strict_3of4.tsv",
  group_supported_3of3_evaluable = "group_supported_3of3_evaluable.tsv",
  patient_consensus_opposes_group = "patient_consensus_opposes_group.tsv"
)
for (category in names(candidate_files)) {
  candidate <- wide[
    wide$group_support_category == category,
    ,
    drop = FALSE
  ]
  candidate <- candidate[
    order(-candidate$abs_mean_delta_beta, -candidate$abs_diff),
    ,
    drop = FALSE
  ]
  write_tsv(candidate, file.path(OUT_DIR, candidate_files[[category]]))
}

strict_supported <- wide[
  wide$group_support_category == "group_supported_strict_3of4",
  ,
  drop = FALSE
]
strict_supported <- strict_supported[
  order(-strict_supported$abs_mean_delta_beta, -strict_supported$abs_diff),
  ,
  drop = FALSE
]
strict_nonopposing <- strict_supported[
  strict_supported$strict_3of4_fourth_status == "no_meaningful_change",
  ,
  drop = FALSE
]
strict_one_opposite <- strict_supported[
  strict_supported$strict_3of4_fourth_status %in% c(
    "after_hyper", "after_hypo"
  ),
  ,
  drop = FALSE
]
write_tsv(
  strict_nonopposing,
  file.path(OUT_DIR, "group_supported_strict_3of4_nonopposing.tsv")
)
write_tsv(
  strict_one_opposite,
  file.path(OUT_DIR, "group_supported_strict_3of4_one_opposite.tsv")
)

high_confidence <- wide[
  wide$group_support_category == "group_supported_4of4" |
    (
      wide$group_support_category == "group_supported_strict_3of4" &
        wide$strict_3of4_fourth_status == "no_meaningful_change"
    ),
  ,
  drop = FALSE
]
high_confidence <- high_confidence[
  order(-high_confidence$abs_mean_delta_beta, -high_confidence$abs_diff),
  ,
  drop = FALSE
]
write_tsv(
  high_confidence,
  file.path(OUT_DIR, "group_supported_high_confidence.tsv")
)

gene_sets <- c(
  "group_supported_4of4",
  "group_supported_strict_3of4",
  "group_supported_3of3_evaluable"
)
gene_summary_rows <- list()
for (category in gene_sets) {
  z <- wide[wide$group_support_category == category, , drop = FALSE]
  overlap_genes <- split_gene_symbols(z$overlap_gene_symbols)
  promoter_genes <- split_gene_symbols(z$promoter_gene_symbols)
  nearest_genes <- split_gene_symbols(z$nearest_gene_symbol)
  gene_summary_rows[[category]] <- data.frame(
    group_support_category = category,
    n_DMR = nrow(z),
    n_unique_overlap_genes = length(overlap_genes),
    n_unique_promoter_genes = length(promoter_genes),
    n_unique_nearest_genes = length(nearest_genes),
    stringsAsFactors = FALSE
  )
  writeLines(
    overlap_genes,
    file.path(OUT_DIR, paste0(category, ".overlap_genes.txt"))
  )
  writeLines(
    promoter_genes,
    file.path(OUT_DIR, paste0(category, ".promoter_genes.txt"))
  )
  writeLines(
    nearest_genes,
    file.path(OUT_DIR, paste0(category, ".nearest_genes.txt"))
  )
}
gene_summary <- do.call(rbind, gene_summary_rows)
rownames(gene_summary) <- NULL
write_tsv(
  gene_summary,
  file.path(OUT_DIR, "group_supported_gene_count_summary.tsv")
)

write_tsv(
  data.frame(
    parameter = c(
      "input_group_DMR_count",
      "min_region_coverage_per_sample",
      "min_common_CpG_per_pair",
      "min_pair_abs_delta_beta",
      "pair_methylation_method"
    ),
    value = c(
      nrow(wide),
      MIN_REGION_COVERAGE,
      MIN_COMMON_CPG,
      MIN_PAIR_ABS_DELTA,
      "mean per-CpG beta at CpGs covered in both samples"
    )
  ),
  file.path(OUT_DIR, "analysis_parameters.tsv")
)

message("Creating summary figures")
plot_data <- direction_summary
plot_data$patient_direction_category <- factor(
  plot_data$patient_direction_category,
  levels = rev(direction_levels)
)
direction_colors <- c(
  "4of4_after_hyper" = "#C44E52",
  "4of4_after_hypo" = "#277DA1",
  "strict_3of4_after_hyper" = "#DC8A8D",
  "strict_3of4_after_hypo" = "#71A9C4",
  "3of3_evaluable_after_hyper" = "#E8B2B4",
  "3of3_evaluable_after_hypo" = "#A7C9DA",
  "direction_inconsistent" = "#7A7A7A",
  "coverage_insufficient" = "#C9C9C9"
)
direction_labels <- c(
  "4of4_after_hyper" = "4/4 after hypermethylated",
  "4of4_after_hypo" = "4/4 after hypomethylated",
  "strict_3of4_after_hyper" = "Strict 3/4 after hypermethylated",
  "strict_3of4_after_hypo" = "Strict 3/4 after hypomethylated",
  "3of3_evaluable_after_hyper" = "3/3 evaluable after hypermethylated",
  "3of3_evaluable_after_hypo" = "3/3 evaluable after hypomethylated",
  "direction_inconsistent" = "Direction inconsistent",
  "coverage_insufficient" = "Coverage insufficient (<3 pairs)"
)

p_category <- ggplot(
  plot_data,
  aes(x = patient_direction_category, y = n_DMR, fill = patient_direction_category)
) +
  geom_col(width = 0.68) +
  geom_text(aes(label = n_DMR), hjust = -0.15, size = 3.2) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = direction_colors, guide = "none") +
  scale_x_discrete(labels = direction_labels) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title = "Patient-level direction consistency of group DMRs",
    subtitle = paste0(
      "Before vs After; n = ", nrow(wide),
      " minCG=5 group DMRs\n|individual delta beta| >= ",
      MIN_PAIR_ABS_DELTA, "; >= ", MIN_COMMON_CPG, " shared CpGs"
    ),
    x = NULL,
    y = "Number of DMRs"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    plot.margin = margin(8, 24, 8, 8)
  )

ggsave(
  file.path(OUT_DIR, "patient_direction_category_counts.png"),
  p_category, width = 9, height = 6.2, dpi = 350, bg = "white"
)
ggsave(
  file.path(OUT_DIR, "patient_direction_category_counts.pdf"),
  p_category, width = 9, height = 6.2, device = cairo_pdf, bg = "white"
)

evaluable_plot_data <- direction_summary[
  direction_summary$patient_direction_category != "coverage_insufficient",
  ,
  drop = FALSE
]
evaluable_plot_data$patient_direction_category <- factor(
  evaluable_plot_data$patient_direction_category,
  levels = rev(direction_levels[direction_levels != "coverage_insufficient"])
)
p_evaluable <- ggplot(
  evaluable_plot_data,
  aes(x = patient_direction_category, y = n_DMR, fill = patient_direction_category)
) +
  geom_col(width = 0.68) +
  geom_text(aes(label = n_DMR), hjust = -0.15, size = 3.2) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = direction_colors, guide = "none") +
  scale_x_discrete(labels = direction_labels) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
  labs(
    title = "Direction consistency among evaluable group DMRs",
    subtitle = paste0(
      "At least 3 evaluable patient pairs; n = ",
      sum(wide$n_pairs_evaluable >= 3L)
    ),
    x = NULL,
    y = "Number of DMRs"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    plot.margin = margin(8, 24, 8, 8)
  )

ggsave(
  file.path(OUT_DIR, "patient_direction_category_counts_evaluable.png"),
  p_evaluable, width = 9, height = 5.8, dpi = 350, bg = "white"
)
ggsave(
  file.path(OUT_DIR, "patient_direction_category_counts_evaluable.pdf"),
  p_evaluable, width = 9, height = 5.8, device = cairo_pdf, bg = "white"
)

supported <- wide[
  wide$group_support_category %in% c(
    "group_supported_4of4",
    "group_supported_strict_3of4",
    "group_supported_3of3_evaluable"
  ),
  ,
  drop = FALSE
]
if (nrow(supported) > 0L) {
  supported$plot_category <- factor(
    supported$group_support_category,
    levels = c(
      "group_supported_4of4",
      "group_supported_strict_3of4",
      "group_supported_3of3_evaluable"
    ),
    labels = c("4/4", "Strict 3/4", "3/3 evaluable")
  )
  p_effect <- ggplot(
    supported,
    aes(
      x = 100 * group_after_minus_before,
      y = 100 * mean_delta_beta,
      color = plot_category
    )
  ) +
    geom_hline(yintercept = 0, color = "grey65", linewidth = 0.4) +
    geom_vline(xintercept = 0, color = "grey65", linewidth = 0.4) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey55") +
    geom_point(alpha = 0.65, size = 1.7) +
    scale_color_manual(values = c(
      "4/4" = "#B23A48",
      "Strict 3/4" = "#D18B28",
      "3/3 evaluable" = "#277DA1"
    )) +
    labs(
      title = "Group-level and patient-level methylation changes",
      x = "Group-level After - Before (percentage points)",
      y = "Mean patient After - Before (percentage points)",
      color = "Patient support"
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold"),
      axis.text = element_text(color = "black")
    )
  ggsave(
    file.path(OUT_DIR, "group_vs_patient_delta_supported_DMRs.png"),
    p_effect, width = 7.5, height = 6.2, dpi = 350, bg = "white"
  )
  ggsave(
    file.path(OUT_DIR, "group_vs_patient_delta_supported_DMRs.pdf"),
    p_effect, width = 7.5, height = 6.2, device = cairo_pdf, bg = "white"
  )
}

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
message("Complete: ", OUT_DIR)
