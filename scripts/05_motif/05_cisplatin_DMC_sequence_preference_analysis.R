#!/usr/bin/env Rscript

# Formal hypothesis-driven cisplatin sequence-preference analysis.
#
# Primary analysis:
#   raw Bismark methylated/unmethylated counts
#   -> BSseq
#   -> DSS::DMLtest(Before, After)
#   -> formal DMCs called with delta, p threshold, and FDR
#   -> GG/CC, AG/CT, and GNG/CNC sequence enrichment around DMCs
#
# The matched background is sampled only from CpGs actually tested by DMLtest.
# Matching is exact for chromosome and genomic feature and continuous for GC,
# CpG density, DML-window detectability, baseline methylation, DSS uncertainty,
# and raw-count coverage. Formal minCG=5 DMRs are also produced, but DMCs are
# the pre-specified centers for the primary sequence-preference analysis.

options(stringsAsFactors = FALSE)

required_packages <- c(
  "Biostrings", "bsseq", "data.table", "DSS", "GenomicRanges",
  "ggplot2", "RANN", "ragg", "Rsamtools", "rtracklayer"
)
missing_packages <- required_packages[!vapply(
  required_packages,
  requireNamespace,
  logical(1),
  quietly = TRUE
)]
if (length(missing_packages) > 0L) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(Biostrings)
  library(bsseq)
  library(data.table)
  library(DSS)
  library(GenomicRanges)
  library(ggplot2)
  library(Rsamtools)
})

# ---- 1. Fixed paths and pre-specified parameters ----

PROJECT_ROOT <- getwd()
METADATA_FILE <- file.path(
  PROJECT_ROOT,
  "05_dmr_dss_nondirectional",
  "dmr_sample_metadata.tsv"
)
REFERENCE_FASTA_SOURCE <- file.path(PROJECT_ROOT, "reference", "ucsc.hg19.fasta")
REFERENCE_FAI_GZ_SOURCE <- paste0(REFERENCE_FASTA_SOURCE, ".fai.gz")
GTF_FILE <- file.path(PROJECT_ROOT, "reference", "hg19.gtf")

OUTPUT_DIR <- file.path(
  PROJECT_ROOT,
  "05_dmr_dss_nondirectional",
  "minCG5_main_analysis",
  "split_R_results",
  "05_cisplatin_DMC_sequence_preference"
)
DSS_OUTPUT_DIR <- file.path(OUTPUT_DIR, "01_DSS_from_raw_counts")
SEQUENCE_OUTPUT_DIR <- file.path(OUTPUT_DIR, "02_DMC_sequence_preference")
REFERENCE_CACHE_DIR <- file.path(OUTPUT_DIR, "reference_cache")
dir.create(DSS_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SEQUENCE_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REFERENCE_CACHE_DIR, recursive = TRUE, showWarnings = FALSE)

# These thresholds are fixed before examining the new analysis results.
DMC_DELTA <- 0.10
DMC_P_THRESHOLD <- 0.001
DMC_FDR_THRESHOLD <- 0.05
DMR_MIN_CG <- 5L
DMR_MIN_LENGTH <- 50L
DMR_MERGE_DISTANCE <- 100L
DMR_MIN_SIGNIFICANT_FRACTION <- 0.50
DSS_SMOOTHING_SPAN <- 500L
DSS_NCORES <- 4L

WINDOW_OFFSETS <- c(50L, 100L, 500L)
MAX_WINDOW_OFFSET <- max(WINDOW_OFFSETS)
BACKGROUND_PER_DMC <- 5L
CANDIDATE_MULTIPLIER_PER_DMC_CHR <- 80L
MIN_CANDIDATES_PER_CHR <- 3000L
BOOTSTRAP_ITERATIONS <- 1000L
RNG_SEED <- 20260814L
PROMOTER_UPSTREAM <- 2000L
PROMOTER_DOWNSTREAM <- 500L
PLOT_FONT_FAMILY <- "Times New Roman"

ANALYSIS_CHROMOSOMES <- c(
  paste0("chr", 1:22), "chrX", "chrY"
)

input_files <- c(
  METADATA_FILE,
  REFERENCE_FASTA_SOURCE,
  REFERENCE_FAI_GZ_SOURCE,
  GTF_FILE
)
missing_files <- input_files[!file.exists(input_files)]
if (length(missing_files) > 0L) {
  stop("Missing input files: ", paste(missing_files, collapse = ", "))
}

theme_set(
  theme_bw(base_size = 11, base_family = PLOT_FONT_FAMILY) +
    theme(
      text = element_text(family = PLOT_FONT_FAMILY),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      legend.title = element_text(face = "bold")
    )
)
update_geom_defaults("text", list(family = PLOT_FONT_FAMILY))
update_geom_defaults("label", list(family = PLOT_FONT_FAMILY))

save_plot <- function(plot_object, file_stem, width, height) {
  ggsave(
    file.path(SEQUENCE_OUTPUT_DIR, paste0(file_stem, ".png")),
    plot_object,
    width = width,
    height = height,
    dpi = 600,
    device = ragg::agg_png,
    bg = "white"
  )
  saveRDS(
    plot_object,
    file.path(SEQUENCE_OUTPUT_DIR, paste0(file_stem, ".ggplot.rds"))
  )
}

format_p <- function(p_value) {
  if (!is.finite(p_value)) {
    return("NA")
  }
  if (p_value < 0.001) {
    return("<0.001")
  }
  sprintf("%.3f", p_value)
}

safe_wilcoxon <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L || all(abs(x) < sqrt(.Machine$double.eps))) {
    return(1)
  }
  suppressWarnings(wilcox.test(x, mu = 0, exact = FALSE)$p.value)
}

# ---- 2. Read raw Bismark count files and rebuild BSseq ----

metadata <- fread(METADATA_FILE)
metadata <- metadata[group_simple %chin% c("Before", "After")]
metadata[, cov_file := fifelse(
  grepl("^/", cov),
  cov,
  file.path(PROJECT_ROOT, cov)
)]
if (nrow(metadata[group_simple == "Before"]) != 4L ||
    nrow(metadata[group_simple == "After"]) != 4L) {
  stop("Expected four Before and four After samples in metadata.")
}
if (any(!file.exists(metadata$cov_file))) {
  stop(
    "Missing Bismark count files: ",
    paste(metadata$cov_file[!file.exists(metadata$cov_file)], collapse = ", ")
  )
}

read_bismark_counts <- function(path) {
  message("Reading raw methylation counts: ", basename(path))
  counts <- fread(
    path,
    header = FALSE,
    select = c(1L, 2L, 5L, 6L),
    col.names = c("chr", "pos", "methylated", "unmethylated"),
    showProgress = TRUE
  )
  counts <- counts[chr %chin% ANALYSIS_CHROMOSOMES]
  data.frame(
    chr = counts$chr,
    pos = as.integer(counts$pos),
    N = as.integer(counts$methylated + counts$unmethylated),
    X = as.integer(counts$methylated)
  )
}

bsseq_file <- file.path(
  DSS_OUTPUT_DIR,
  "Before_vs_After_BSseq_from_raw_counts.rds"
)
if (file.exists(bsseq_file) && file.size(bsseq_file) > 0L) {
  message("Loading cached BSseq rebuilt from the eight raw count files.")
  bs_object <- readRDS(bsseq_file)
} else {
  message("Rebuilding BSseq from the eight original Bismark count files.")
  count_list <- lapply(metadata$cov_file, read_bismark_counts)
  names(count_list) <- metadata$sample_id
  bs_object <- makeBSseqData(count_list, metadata$sample_id)
  rm(count_list)
  gc()
  saveRDS(bs_object, bsseq_file, compress = TRUE)
}

before_samples <- metadata[group_simple == "Before", sample_id]
after_samples <- metadata[group_simple == "After", sample_id]

# Raw-count coverage is retained as an explicit detectability covariate and is
# joined to DMLtest output by genomic coordinate. DSS legitimately omits some
# BSseq loci that cannot be tested, so row-wise alignment is not assumed.
coverage_cache_file <- file.path(
  DSS_OUTPUT_DIR,
  "Before_vs_After_raw_count_coverage_by_CpG.rds"
)
if (file.exists(coverage_cache_file) &&
    file.size(coverage_cache_file) > 0L) {
  message("Loading cached raw-count coverage covariates.")
  coverage_by_cpg <- readRDS(coverage_cache_file)
} else {
  message("Calculating raw-count coverage covariates.")
  coverage_matrix <- getCoverage(bs_object, type = "Cov")
  before_columns <- match(before_samples, sampleNames(bs_object))
  after_columns <- match(after_samples, sampleNames(bs_object))
  if (anyNA(c(before_columns, after_columns))) {
    stop("Sample names in BSseq do not match metadata.")
  }
  bs_ranges <- rowRanges(bs_object)
  coverage_by_cpg <- data.table(
    chr = as.character(seqnames(bs_ranges)),
    pos = start(bs_ranges),
    mean_coverage_before = rowMeans(
      coverage_matrix[, before_columns, drop = FALSE]
    ),
    mean_coverage_after = rowMeans(
      coverage_matrix[, after_columns, drop = FALSE]
    ),
    mean_coverage_all = rowMeans(coverage_matrix),
    n_samples_covered = rowSums(coverage_matrix > 0L),
    n_samples_coverage_ge3 = rowSums(coverage_matrix >= 3L)
  )
  if (anyDuplicated(coverage_by_cpg, by = c("chr", "pos"))) {
    stop("Duplicate genomic coordinates found in rebuilt BSseq.")
  }
  saveRDS(coverage_by_cpg, coverage_cache_file, compress = FALSE)
  rm(coverage_matrix, bs_ranges)
  gc()
}

# ---- 3. Rerun DSS DMLtest, call formal DMCs, and call formal DMRs ----

core_dml_checkpoint <- file.path(
  DSS_OUTPUT_DIR,
  "Before_vs_After_DMLtest_core_checkpoint.rds"
)
if (file.exists(core_dml_checkpoint) &&
    file.size(core_dml_checkpoint) > 0L) {
  message("Loading cached core DMLtest result.")
  dml <- as.data.table(readRDS(core_dml_checkpoint))
} else {
  message("Running DSS::DMLtest on Before versus After groups.")
  dml <- as.data.table(DMLtest(
    bs_object,
    group1 = before_samples,
    group2 = after_samples,
    equal.disp = FALSE,
    smoothing = TRUE,
    smoothing.span = DSS_SMOOTHING_SPAN,
    ncores = DSS_NCORES
  ))
  saveRDS(dml, core_dml_checkpoint, compress = FALSE)
}

message("Joining raw-count coverage to DMLtest by chromosome and position.")
dml[, dml_row_order__ := .I]
dml <- merge(
  dml,
  coverage_by_cpg,
  by = c("chr", "pos"),
  all.x = TRUE,
  sort = FALSE
)
if (anyNA(dml$mean_coverage_all)) {
  stop("At least one DMLtest CpG could not be matched to raw-count coverage.")
}
setorder(dml, dml_row_order__)
dml[, dml_row_order__ := NULL]
rm(bs_object, coverage_by_cpg)
gc()

dml_file <- file.path(
  DSS_OUTPUT_DIR,
  "Before_vs_After_DMLtest_from_raw_counts.tsv.gz"
)
fwrite(dml, dml_file, sep = "\t", compress = "gzip")

message("Calling formal DMCs with DSS::callDML.")
dmc_called <- as.data.table(callDML(
  dml,
  delta = DMC_DELTA,
  p.threshold = DMC_P_THRESHOLD
))
dmc <- dmc_called[
  is.finite(fdr) &
    fdr < DMC_FDR_THRESHOLD &
    abs(diff) >= DMC_DELTA
]
dmc[, after_minus_before := -diff]
dmc[, direction := fifelse(
  after_minus_before > 0,
  "Hypermethylated after chemotherapy",
  "Hypomethylated after chemotherapy"
)]
setorder(dmc, chr, pos)
dmc[, dmc_id := sprintf("BA_DMC_%07d", .I)]

dmc_file <- file.path(
  DSS_OUTPUT_DIR,
  "Before_vs_After_formal_DMC_delta0.10_p0.001_FDR0.05.tsv.gz"
)
fwrite(dmc, dmc_file, sep = "\t", compress = "gzip")

# Sensitivity counts use the exact probability calculation inside callDML().
sensitivity_deltas <- c(0.05, 0.10, 0.15)
sensitivity_p_thresholds <- c(0.0001, 0.001, 0.01)
dmc_sensitivity <- rbindlist(lapply(
  sensitivity_deltas,
  function(delta_value) {
    probability_over_delta <- pnorm(
      dml$diff - delta_value,
      sd = dml$diff.se
    ) + pnorm(
      dml$diff + delta_value,
      sd = dml$diff.se,
      lower.tail = FALSE
    )
    call_score <- 1 - probability_over_delta
    rbindlist(lapply(
      sensitivity_p_thresholds,
      function(p_threshold_value) {
        selected <- call_score < p_threshold_value &
          dml$fdr < DMC_FDR_THRESHOLD &
          abs(dml$diff) >= delta_value
        data.table(
          delta = delta_value,
          p_threshold = p_threshold_value,
          FDR_threshold = DMC_FDR_THRESHOLD,
          n_DMC = sum(selected, na.rm = TRUE),
          n_hypermethylated_after = sum(
            selected & dml$diff < 0,
            na.rm = TRUE
          ),
          n_hypomethylated_after = sum(
            selected & dml$diff > 0,
            na.rm = TRUE
          )
        )
      }
    ))
  }
))
fwrite(
  dmc_sensitivity,
  file.path(DSS_OUTPUT_DIR, "DMC_threshold_sensitivity_counts.tsv"),
  sep = "\t"
)

message("Calling formal minCG=5 DMRs with DSS::callDMR.")
dmr <- as.data.table(callDMR(
  dml,
  delta = DMC_DELTA,
  p.threshold = DMC_P_THRESHOLD,
  minlen = DMR_MIN_LENGTH,
  minCG = DMR_MIN_CG,
  dis.merge = DMR_MERGE_DISTANCE,
  pct.sig = DMR_MIN_SIGNIFICANT_FRACTION
))
if (nrow(dmr) > 0L) {
  dmr[, after_minus_before := -diff.Methy]
  dmr[, direction := fifelse(
    after_minus_before > 0,
    "Hypermethylated after chemotherapy",
    "Hypomethylated after chemotherapy"
  )]
  dmr[, dmr_id := sprintf("BA_DMR_FORMAL_%06d", .I)]
}
fwrite(
  dmr,
  file.path(
    DSS_OUTPUT_DIR,
    "Before_vs_After_formal_DMR_delta0.10_p0.001_minCG5.tsv"
  ),
  sep = "\t"
)

dss_summary <- data.table(
  result = c(
    "DMLtest-detectable CpGs",
    "Formal DMCs",
    "DMCs hypermethylated after chemotherapy",
    "DMCs hypomethylated after chemotherapy",
    "Formal minCG=5 DMRs",
    "DMRs hypermethylated after chemotherapy",
    "DMRs hypomethylated after chemotherapy"
  ),
  n = c(
    nrow(dml),
    nrow(dmc),
    sum(dmc$after_minus_before > 0),
    sum(dmc$after_minus_before < 0),
    nrow(dmr),
    if (nrow(dmr) > 0L) sum(dmr$after_minus_before > 0) else 0L,
    if (nrow(dmr) > 0L) sum(dmr$after_minus_before < 0) else 0L
  )
)
fwrite(
  dss_summary,
  file.path(DSS_OUTPUT_DIR, "formal_DSS_result_summary.tsv"),
  sep = "\t"
)

if (nrow(dmc) == 0L) {
  stop("No formal DMCs passed the pre-specified thresholds.")
}

# ---- 4. Prepare indexed hg19 reference ----

message("Preparing indexed hg19 FASTA in the analysis cache.")
local_fasta <- file.path(REFERENCE_CACHE_DIR, "hg19.fa")
local_fai <- paste0(local_fasta, ".fai")
if (!file.exists(local_fasta)) {
  linked <- file.symlink(REFERENCE_FASTA_SOURCE, local_fasta)
  if (!linked) {
    stop("Could not create local hg19 FASTA symlink.")
  }
}
if (!file.exists(local_fai)) {
  index_connection <- gzfile(REFERENCE_FAI_GZ_SOURCE, open = "rt")
  index_lines <- readLines(index_connection)
  close(index_connection)
  writeLines(index_lines, local_fai)
}
fai_table <- fread(
  local_fai,
  header = FALSE,
  select = 1:2,
  col.names = c("chr", "chr_length")
)
fai_table <- fai_table[chr %chin% ANALYSIS_CHROMOSOMES]
chromosome_lengths <- setNames(fai_table$chr_length, fai_table$chr)

dmc <- dmc[
  chr %chin% ANALYSIS_CHROMOSOMES &
    pos > MAX_WINDOW_OFFSET &
    pos + MAX_WINDOW_OFFSET <= chromosome_lengths[chr]
]

# ---- 5. Sample background only from the actual DMLtest CpG universe ----

position_in_intervals <- function(position, interval_start, interval_end) {
  if (length(interval_start) == 0L) {
    return(rep(FALSE, length(position)))
  }
  interval_order <- order(interval_start)
  interval_start <- interval_start[interval_order]
  interval_end <- interval_end[interval_order]
  interval_index <- findInterval(position, interval_start)
  inside <- interval_index > 0L
  inside[inside] <- position[inside] <= interval_end[interval_index[inside]]
  inside
}

# Exclude background centers within 500 bp of any formal DMC.
dmc_exclusion_gr <- reduce(GRanges(
  dmc$chr,
  IRanges(
    pmax(1L, dmc$pos - MAX_WINDOW_OFFSET),
    pmin(
      as.integer(chromosome_lengths[dmc$chr]),
      dmc$pos + MAX_WINDOW_OFFSET
    )
  )
))

message("Sampling candidate backgrounds from DMLtest-detectable CpGs.")
setkey(dml, chr, pos)
set.seed(RNG_SEED)
candidate_list <- vector("list", length(ANALYSIS_CHROMOSOMES))
names(candidate_list) <- ANALYSIS_CHROMOSOMES
for (chromosome in ANALYSIS_CHROMOSOMES) {
  chromosome_dmc_n <- sum(dmc$chr == chromosome)
  if (chromosome_dmc_n == 0L) {
    next
  }
  chromosome_dml <- dml[.(chromosome)]
  chromosome_dml <- chromosome_dml[
    pos > MAX_WINDOW_OFFSET &
      pos + MAX_WINDOW_OFFSET <= chromosome_lengths[[chromosome]]
  ]
  exclusion_chr <- dmc_exclusion_gr[
    as.character(seqnames(dmc_exclusion_gr)) == chromosome
  ]
  excluded <- position_in_intervals(
    chromosome_dml$pos,
    start(exclusion_chr),
    end(exclusion_chr)
  )
  eligible <- chromosome_dml[!excluded]
  target_n <- min(
    nrow(eligible),
    max(
      MIN_CANDIDATES_PER_CHR,
      chromosome_dmc_n * CANDIDATE_MULTIPLIER_PER_DMC_CHR
    )
  )
  if (target_n > 0L) {
    candidate_list[[chromosome]] <- eligible[
      sample.int(nrow(eligible), target_n),
      .(
        chr,
        pos,
        mu1,
        diff.se,
        mean_coverage_all,
        n_samples_covered,
        n_samples_coverage_ge3
      )
    ]
  }
  rm(chromosome_dml, eligible, excluded)
}
candidate <- rbindlist(candidate_list, use.names = TRUE, fill = TRUE)
setorder(candidate, chr, pos)
candidate[, background_id := sprintf("DML_BG_%08d", .I)]

candidate_summary <- candidate[, .(n_candidate = .N), by = chr]
candidate_summary <- merge(
  data.table(chr = ANALYSIS_CHROMOSOMES),
  candidate_summary,
  by = "chr",
  all.x = TRUE
)
candidate_summary[is.na(n_candidate), n_candidate := 0L]
candidate_summary[, n_DMC := vapply(
  chr,
  function(chromosome) sum(dmc$chr == chromosome),
  integer(1)
)]
fwrite(
  candidate_summary,
  file.path(
    SEQUENCE_OUTPUT_DIR,
    "DMLtest_background_candidate_summary.tsv"
  ),
  sep = "\t"
)

if (nrow(candidate) < BACKGROUND_PER_DMC * nrow(dmc)) {
  stop("The DMLtest-derived background candidate pool is too small.")
}

# Retain only positions for window-level DMLtest detectability counts.
dml_universe <- dml[, .(chr, pos)]
rm(dml, dmc_called, candidate_list)
gc()

# ---- 6. Build center table and annotate genomic feature ----

centers <- rbindlist(list(
  dmc[, .(
    center_id = dmc_id,
    type = "DMC",
    chr,
    center = pos,
    direction,
    center_mu1 = mu1,
    center_diff_se = diff.se,
    center_mean_coverage = mean_coverage_all,
    center_n_samples_covered = n_samples_covered,
    center_n_samples_coverage_ge3 = n_samples_coverage_ge3,
    after_minus_before
  )],
  candidate[, .(
    center_id = background_id,
    type = "Background",
    chr,
    center = pos,
    direction = NA_character_,
    center_mu1 = mu1,
    center_diff_se = diff.se,
    center_mean_coverage = mean_coverage_all,
    center_n_samples_covered = n_samples_covered,
    center_n_samples_coverage_ge3 = n_samples_coverage_ge3,
    after_minus_before = NA_real_
  )]
), use.names = TRUE)

message("Annotating promoter, gene-body, and intergenic strata.")
gene_gr <- rtracklayer::import(GTF_FILE)
if ("type" %in% names(mcols(gene_gr))) {
  gene_gr <- gene_gr[gene_gr$type == "gene"]
}
gene_gr <- gene_gr[
  as.character(seqnames(gene_gr)) %in% ANALYSIS_CHROMOSOMES
]
promoter_gr <- promoters(
  gene_gr,
  upstream = PROMOTER_UPSTREAM,
  downstream = PROMOTER_DOWNSTREAM + 1L
)
start(promoter_gr) <- pmax(1L, start(promoter_gr))

center_gr <- GRanges(
  centers$chr,
  IRanges(centers$center, centers$center)
)
promoter_hit <- countOverlaps(
  center_gr,
  promoter_gr,
  ignore.strand = TRUE
) > 0L
gene_hit <- countOverlaps(
  center_gr,
  gene_gr,
  ignore.strand = TRUE
) > 0L
centers[, genomic_feature := fifelse(
  promoter_hit,
  "Promoter",
  fifelse(gene_hit, "Gene body", "Intergenic")
)]
rm(gene_gr, promoter_gr, center_gr, promoter_hit, gene_hit)
gc()

# ---- 7. Calculate DMLtest-window detectability ----

message("Calculating DMLtest-window detectability covariates.")
setkey(dml_universe, chr, pos)
rolling_detectability <- function(center_table, universe_table, offset) {
  result <- data.table(
    center_id = center_table$center_id,
    callable_cpg_count = NA_integer_
  )
  for (chromosome in unique(center_table$chr)) {
    center_rows <- which(center_table$chr == chromosome)
    chromosome_positions <- universe_table[.(chromosome), pos]
    if (length(center_rows) == 0L || length(chromosome_positions) == 0L) {
      next
    }
    left_count <- findInterval(
      center_table$center[center_rows] - offset - 1L,
      chromosome_positions
    )
    right_count <- findInterval(
      center_table$center[center_rows] + offset,
      chromosome_positions
    )
    result$callable_cpg_count[center_rows] <- right_count - left_count
  }
  result[, window_offset := offset]
  result
}

detectability_long <- rbindlist(lapply(
  WINDOW_OFFSETS,
  function(offset) rolling_detectability(centers, dml_universe, offset)
))
rm(dml_universe)
gc()

# ---- 8. Extract hg19 sequence and calculate pre-specified motifs ----

calculate_sequence_features <- function(sequence_set, offset, center_ids) {
  subsequence_start <- MAX_WINDOW_OFFSET + 1L - offset
  subsequence_end <- MAX_WINDOW_OFFSET + 1L + offset
  window_sequences <- subseq(
    sequence_set,
    start = subsequence_start,
    end = subsequence_end
  )
  sequence_length <- width(window_sequences)
  gc_matrix <- letterFrequency(
    window_sequences,
    letters = c("G", "C"),
    as.prob = FALSE
  )
  ambiguous_count <- letterFrequency(
    window_sequences,
    letters = "N",
    as.prob = FALSE
  )[, 1]
  gg_cc_count <- vcountPattern("GG", window_sequences) +
    vcountPattern("CC", window_sequences)
  ag_ct_count <- vcountPattern("AG", window_sequences) +
    vcountPattern("CT", window_sequences)
  gng_cnc_count <- vcountPattern(
    "GNG",
    window_sequences,
    fixed = FALSE
  ) + vcountPattern(
    "CNC",
    window_sequences,
    fixed = FALSE
  )
  cpg_count <- vcountPattern("CG", window_sequences)
  data.table(
    center_id = center_ids,
    window_offset = offset,
    sequence_length = sequence_length,
    ambiguous_fraction = ambiguous_count / sequence_length,
    gc_percent = 100 * rowSums(gc_matrix) / sequence_length,
    cpg_count = cpg_count,
    cpg_per100 = 100 * cpg_count / sequence_length,
    gg_cc_count = gg_cc_count,
    gg_cc_per100 = 100 * gg_cc_count / sequence_length,
    ag_ct_count = ag_ct_count,
    ag_ct_per100 = 100 * ag_ct_count / sequence_length,
    gng_cnc_count = gng_cnc_count,
    gng_cnc_per100 = 100 * gng_cnc_count / sequence_length
  )
}

message("Extracting hg19 sequence and calculating GG, AG, and GNG features.")
fasta_file <- FaFile(local_fasta)
sequence_chunk_size <- 20000L
sequence_metric_chunks <- vector(
  "list",
  ceiling(nrow(centers) / sequence_chunk_size)
)
chunk_output_index <- 1L
for (chunk_start in seq.int(1L, nrow(centers), by = sequence_chunk_size)) {
  chunk_end <- min(nrow(centers), chunk_start + sequence_chunk_size - 1L)
  chunk_index <- chunk_start:chunk_end
  chunk_ranges <- GRanges(
    centers$chr[chunk_index],
    IRanges(
      centers$center[chunk_index] - MAX_WINDOW_OFFSET,
      centers$center[chunk_index] + MAX_WINDOW_OFFSET
    )
  )
  chunk_sequences <- scanFa(fasta_file, param = chunk_ranges)
  sequence_metric_chunks[[chunk_output_index]] <- rbindlist(lapply(
    WINDOW_OFFSETS,
    function(offset) calculate_sequence_features(
      chunk_sequences,
      offset,
      centers$center_id[chunk_index]
    )
  ))
  chunk_output_index <- chunk_output_index + 1L
  if (chunk_output_index %% 10L == 0L) {
    message("Sequence chunks completed: ", chunk_output_index - 1L)
  }
}
sequence_metrics_long <- rbindlist(sequence_metric_chunks)
rm(sequence_metric_chunks, chunk_sequences, chunk_ranges)
gc()

center_metrics_long <- merge(
  sequence_metrics_long,
  detectability_long,
  by = c("center_id", "window_offset"),
  all = FALSE
)
center_metrics_long <- merge(
  center_metrics_long,
  centers,
  by = "center_id",
  all.x = TRUE
)
center_metrics_long <- center_metrics_long[
  ambiguous_fraction <= 0.01 &
    callable_cpg_count > 0L &
    is.finite(center_mu1) &
    is.finite(center_diff_se) &
    is.finite(center_mean_coverage)
]

saveRDS(
  center_metrics_long,
  file.path(
    SEQUENCE_OUTPUT_DIR,
    "DMC_background_matching_input_checkpoint.rds"
  ),
  compress = FALSE
)

fwrite(
  center_metrics_long[type == "DMC"],
  file.path(
    SEQUENCE_OUTPUT_DIR,
    "formal_DMC_window_sequence_metrics.tsv.gz"
  ),
  sep = "\t",
  compress = "gzip"
)

# ---- 9. Exact-stratum nearest-neighbor matching ----

MATCH_COVARIATES <- c(
  "gc_percent",
  "cpg_per100",
  "log_callable_cpg_count",
  "center_mu1",
  "log_center_diff_se",
  "log_center_mean_coverage",
  "center_n_samples_covered",
  "center_n_samples_coverage_ge3"
)
MATCH_WEIGHTS <- c(
  "gc_percent" = 1.5,
  "cpg_per100" = 1.5,
  "log_callable_cpg_count" = 1.5,
  "center_mu1" = 3.0,
  "log_center_diff_se" = 3.0,
  "log_center_mean_coverage" = 2.0,
  "center_n_samples_covered" = 1.5,
  "center_n_samples_coverage_ge3" = 1.5
)

prepare_matching_covariates <- function(data) {
  data <- copy(data)
  data[, log_callable_cpg_count := log1p(callable_cpg_count)]
  data[, log_center_diff_se := log(pmax(center_diff_se, 1e-8))]
  data[, log_center_mean_coverage := log1p(center_mean_coverage)]
  data
}

match_direction_window <- function(metric_table, direction_name, offset) {
  analysis_data <- prepare_matching_covariates(
    metric_table[window_offset == offset]
  )
  cases <- analysis_data[
    type == "DMC" & direction == direction_name
  ]
  controls <- analysis_data[type == "Background"]
  cases <- cases[complete.cases(cases[, ..MATCH_COVARIATES])]
  controls <- controls[complete.cases(controls[, ..MATCH_COVARIATES])]

  scale_center <- vapply(
    controls[, ..MATCH_COVARIATES],
    median,
    numeric(1),
    na.rm = TRUE
  )
  scale_spread <- vapply(
    controls[, ..MATCH_COVARIATES],
    mad,
    numeric(1),
    na.rm = TRUE
  )
  zero_spread <- !is.finite(scale_spread) | scale_spread <= 0
  if (any(zero_spread)) {
    scale_spread[zero_spread] <- vapply(
      controls[, ..MATCH_COVARIATES],
      sd,
      numeric(1),
      na.rm = TRUE
    )[zero_spread]
  }
  scale_spread[!is.finite(scale_spread) | scale_spread <= 0] <- 1

  for (covariate in MATCH_COVARIATES) {
    z_name <- paste0("z_", covariate)
    covariate_weight <- MATCH_WEIGHTS[[covariate]]
    cases[, (z_name) := covariate_weight *
      (get(covariate) - scale_center[[covariate]]) /
      scale_spread[[covariate]]]
    controls[, (z_name) := covariate_weight *
      (get(covariate) - scale_center[[covariate]]) /
      scale_spread[[covariate]]]
  }
  z_covariates <- paste0("z_", MATCH_COVARIATES)
  cases[, exact_stratum := paste(chr, genomic_feature, sep = "|")]
  controls[, exact_stratum := paste(chr, genomic_feature, sep = "|")]

  match_rows <- list()
  output_index <- 1L
  for (stratum_name in unique(cases$exact_stratum)) {
    stratum_cases <- cases[exact_stratum == stratum_name]
    stratum_controls <- controls[exact_stratum == stratum_name]
    if (nrow(stratum_controls) < BACKGROUND_PER_DMC) {
      warning("Insufficient controls for stratum: ", stratum_name)
      next
    }
    nearest <- RANN::nn2(
      data = as.matrix(stratum_controls[, ..z_covariates]),
      query = as.matrix(stratum_cases[, ..z_covariates]),
      k = BACKGROUND_PER_DMC,
      searchtype = "standard"
    )
    nearest_index <- nearest$nn.idx
    nearest_distance <- nearest$nn.dists
    if (is.null(dim(nearest_index))) {
      nearest_index <- matrix(
        nearest_index,
        ncol = BACKGROUND_PER_DMC
      )
      nearest_distance <- matrix(
        nearest_distance,
        ncol = BACKGROUND_PER_DMC
      )
    }
    match_rows[[output_index]] <- data.table(
      dmc_id = rep(stratum_cases$center_id, each = BACKGROUND_PER_DMC),
      background_id = stratum_controls$center_id[
        as.vector(t(nearest_index))
      ],
      match_rank = rep(
        seq_len(BACKGROUND_PER_DMC),
        nrow(stratum_cases)
      ),
      standardized_distance = as.vector(t(nearest_distance)),
      direction = direction_name,
      window_offset = offset,
      exact_stratum = stratum_name
    )
    output_index <- output_index + 1L
  }
  rbindlist(match_rows, use.names = TRUE)
}

direction_levels <- c(
  "Hypermethylated after chemotherapy",
  "Hypomethylated after chemotherapy"
)
matching_jobs <- CJ(
  direction = direction_levels,
  window_offset = WINDOW_OFFSETS,
  unique = TRUE
)

message("Matching formal DMCs to DMLtest-derived backgrounds.")
matched_pairs <- rbindlist(lapply(
  seq_len(nrow(matching_jobs)),
  function(index) {
    match_direction_window(
      center_metrics_long,
      matching_jobs$direction[[index]],
      matching_jobs$window_offset[[index]]
    )
  }
))
fwrite(
  matched_pairs,
  file.path(
    SEQUENCE_OUTPUT_DIR,
    "matched_DMC_background_pairs.tsv.gz"
  ),
  sep = "\t",
  compress = "gzip"
)

# ---- 10. Matching diagnostics and sequence enrichment ----

raw_balance_covariates <- c(
  "gc_percent",
  "cpg_per100",
  "callable_cpg_count",
  "center_mu1",
  "center_diff_se",
  "center_mean_coverage",
  "center_n_samples_covered",
  "center_n_samples_coverage_ge3"
)
motif_columns <- c(
  "gg_cc_per100",
  "ag_ct_per100",
  "gng_cnc_per100"
)
motif_labels <- c(
  "gg_cc_per100" = "GG/CC",
  "ag_ct_per100" = "AG/CT",
  "gng_cnc_per100" = "GNG/CNC"
)

bootstrap_ratio_all_motifs <- function(
    case_matrix,
    background_matrix,
    iterations) {
  valid <- complete.cases(case_matrix) & complete.cases(background_matrix)
  case_matrix <- case_matrix[valid, , drop = FALSE]
  background_matrix <- background_matrix[valid, , drop = FALSE]
  n_values <- nrow(case_matrix)
  if (n_values < 2L) {
    return(matrix(NA_real_, nrow = ncol(case_matrix), ncol = 2L))
  }
  bootstrap_ratios <- matrix(
    NA_real_,
    nrow = iterations,
    ncol = ncol(case_matrix)
  )
  for (iteration in seq_len(iterations)) {
    sampled_index <- sample.int(n_values, n_values, replace = TRUE)
    bootstrap_ratios[iteration, ] <-
      colMeans(case_matrix[sampled_index, , drop = FALSE]) /
      colMeans(background_matrix[sampled_index, , drop = FALSE])
  }
  t(apply(
    bootstrap_ratios,
    2,
    quantile,
    probs = c(0.025, 0.975),
    na.rm = TRUE
  ))
}

calculate_job_results <- function(
    metric_table,
    pair_table,
    direction_name,
    offset) {
  job_pairs <- pair_table[
    direction == direction_name & window_offset == offset
  ]
  job_metrics <- metric_table[window_offset == offset]
  case_data <- job_metrics[
    type == "DMC" & direction == direction_name
  ]
  case_data <- case_data[center_id %chin% job_pairs$dmc_id]
  setnames(case_data, "center_id", "dmc_id")

  background_data <- merge(
    job_pairs,
    job_metrics[type == "Background"],
    by.x = "background_id",
    by.y = "center_id",
    all.x = TRUE
  )
  background_means <- background_data[, lapply(
    .SD,
    mean,
    na.rm = TRUE
  ), by = dmc_id, .SDcols = c(raw_balance_covariates, motif_columns)]
  setnames(
    background_means,
    c(raw_balance_covariates, motif_columns),
    paste0(c(raw_balance_covariates, motif_columns), "_background")
  )

  paired_data <- merge(
    case_data,
    background_means,
    by = "dmc_id",
    all = FALSE
  )
  paired_data[, window_offset := offset]
  paired_data[, direction := direction_name]

  balance_rows <- rbindlist(lapply(
    raw_balance_covariates,
    function(covariate) {
      case_value <- paired_data[[covariate]]
      background_value <- paired_data[[paste0(
        covariate,
        "_background"
      )]]
      pooled_sd <- sqrt(
        (var(case_value, na.rm = TRUE) +
          var(background_value, na.rm = TRUE)) / 2
      )
      if (!is.finite(pooled_sd) || pooled_sd <= 0) {
        pooled_sd <- 1
      }
      data.table(
        direction = direction_name,
        window_offset = offset,
        covariate = covariate,
        n_DMC = nrow(paired_data),
        DMC_mean = mean(case_value, na.rm = TRUE),
        background_mean = mean(background_value, na.rm = TRUE),
        standardized_mean_difference = (
          mean(case_value, na.rm = TRUE) -
            mean(background_value, na.rm = TRUE)
        ) / pooled_sd,
        median_absolute_pair_difference = median(
          abs(case_value - background_value),
          na.rm = TRUE
        )
      )
    }
  ))

  case_matrix <- as.matrix(paired_data[, ..motif_columns])
  background_columns <- paste0(motif_columns, "_background")
  background_matrix <- as.matrix(
    paired_data[, ..background_columns]
  )
  set.seed(
    RNG_SEED + offset +
      ifelse(direction_name == direction_levels[[1]], 1L, 2L)
  )
  confidence_intervals <- bootstrap_ratio_all_motifs(
    case_matrix,
    background_matrix,
    BOOTSTRAP_ITERATIONS
  )

  enrichment_rows <- rbindlist(lapply(
    seq_along(motif_columns),
    function(motif_index) {
      motif_column <- motif_columns[[motif_index]]
      case_value <- paired_data[[motif_column]]
      background_value <- paired_data[[paste0(
        motif_column,
        "_background"
      )]]
      data.table(
        direction = direction_name,
        window_offset = offset,
        motif = motif_labels[[motif_column]],
        motif_column = motif_column,
        n_DMC = length(case_value),
        DMC_mean_per100bp = mean(case_value, na.rm = TRUE),
        background_mean_per100bp = mean(background_value, na.rm = TRUE),
        mean_difference_per100bp = mean(
          case_value - background_value,
          na.rm = TRUE
        ),
        fold_enrichment = mean(case_value, na.rm = TRUE) /
          mean(background_value, na.rm = TRUE),
        fold_CI_lower = confidence_intervals[motif_index, 1L],
        fold_CI_upper = confidence_intervals[motif_index, 2L],
        paired_wilcoxon_p = safe_wilcoxon(
          case_value - background_value
        )
      )
    }
  ))

  residual_columns <- paste0(motif_columns, "_residual")
  for (index in seq_along(motif_columns)) {
    paired_data[, (residual_columns[[index]]) :=
      get(motif_columns[[index]]) -
        get(paste0(motif_columns[[index]], "_background"))]
  }

  list(
    balance = balance_rows,
    enrichment = enrichment_rows,
    paired = paired_data[, c(
      "dmc_id",
      "chr",
      "center",
      "direction",
      "window_offset",
      raw_balance_covariates,
      paste0(raw_balance_covariates, "_background"),
      motif_columns,
      paste0(motif_columns, "_background"),
      residual_columns
    ), with = FALSE]
  )
}

message("Calculating enrichment, bootstrap intervals, and match balance.")
job_results <- lapply(seq_len(nrow(matching_jobs)), function(index) {
  calculate_job_results(
    center_metrics_long,
    matched_pairs,
    matching_jobs$direction[[index]],
    matching_jobs$window_offset[[index]]
  )
})
matching_balance <- rbindlist(lapply(job_results, `[[`, "balance"))
enrichment_results <- rbindlist(lapply(job_results, `[[`, "enrichment"))
paired_residuals <- rbindlist(lapply(job_results, `[[`, "paired"))

enrichment_results[, BH_adjusted_p := p.adjust(
  paired_wilcoxon_p,
  method = "BH"
)]
enrichment_results[, significant_BH := BH_adjusted_p < 0.05]
enrichment_results[, log2_fold_enrichment := log2(fold_enrichment)]

direction_contrast <- rbindlist(lapply(WINDOW_OFFSETS, function(offset) {
  offset_data <- paired_residuals[window_offset == offset]
  rbindlist(lapply(seq_along(motif_columns), function(index) {
    residual_column <- paste0(motif_columns[[index]], "_residual")
    hyper_value <- offset_data[
      direction == direction_levels[[1]],
      get(residual_column)
    ]
    hypo_value <- offset_data[
      direction == direction_levels[[2]],
      get(residual_column)
    ]
    data.table(
      window_offset = offset,
      motif = motif_labels[[motif_columns[[index]]]],
      n_hyper = length(hyper_value),
      n_hypo = length(hypo_value),
      mean_background_corrected_hyper = mean(hyper_value, na.rm = TRUE),
      mean_background_corrected_hypo = mean(hypo_value, na.rm = TRUE),
      hyper_minus_hypo = mean(hyper_value, na.rm = TRUE) -
        mean(hypo_value, na.rm = TRUE),
      wilcoxon_p = suppressWarnings(wilcox.test(
        hyper_value,
        hypo_value,
        exact = FALSE
      )$p.value)
    )
  }))
}))
direction_contrast[, BH_adjusted_p := p.adjust(wilcoxon_p, method = "BH")]

fwrite(
  enrichment_results,
  file.path(
    SEQUENCE_OUTPUT_DIR,
    "cisplatin_DMC_sequence_preference_enrichment.tsv"
  ),
  sep = "\t"
)
fwrite(
  matching_balance,
  file.path(SEQUENCE_OUTPUT_DIR, "matching_balance_diagnostics.tsv"),
  sep = "\t"
)
fwrite(
  paired_residuals,
  file.path(
    SEQUENCE_OUTPUT_DIR,
    "DMC_matched_background_residuals.tsv.gz"
  ),
  sep = "\t",
  compress = "gzip"
)
fwrite(
  direction_contrast,
  file.path(
    SEQUENCE_OUTPUT_DIR,
    "hyper_vs_hypo_sequence_contrast.tsv"
  ),
  sep = "\t"
)

# ---- 11. Publication-style 600 dpi figures ----

DIRECTION_COLORS <- c(
  "Hypermethylated after chemotherapy" = "#C44E52",
  "Hypomethylated after chemotherapy" = "#277DA1"
)
MOTIF_COLORS <- c(
  "GG/CC" = "#3B4A5A",
  "AG/CT" = "#2F8F6B",
  "GNG/CNC" = "#B07A2A"
)

forest_data <- copy(enrichment_results)
forest_data[, direction := factor(direction, levels = direction_levels)]
forest_data[, motif := factor(motif, levels = unname(motif_labels))]
forest_data[, window_label := factor(
  paste0("+/-", window_offset, " bp"),
  levels = paste0("+/-", WINDOW_OFFSETS, " bp")
)]
forest_data[, display_label := factor(
  paste(motif, window_label, sep = " | "),
  levels = rev(as.vector(outer(
    unname(motif_labels),
    paste0("+/-", WINDOW_OFFSETS, " bp"),
    paste,
    sep = " | "
  )))
)]

plot_sequence_forest <- ggplot(
  forest_data,
  aes(
    x = fold_enrichment,
    y = display_label,
    color = motif,
    shape = window_label
  )
) +
  geom_vline(
    xintercept = 1,
    color = "grey55",
    linewidth = 0.55,
    linetype = "dashed"
  ) +
  geom_errorbar(
    aes(xmin = fold_CI_lower, xmax = fold_CI_upper),
    orientation = "y",
    width = 0.18,
    linewidth = 0.65
  ) +
  geom_point(size = 2.8, stroke = 0.8) +
  facet_wrap(~ direction, nrow = 1) +
  scale_x_log10() +
  scale_color_manual(values = MOTIF_COLORS, drop = FALSE) +
  scale_shape_manual(values = c(16, 17, 15), drop = FALSE) +
  labs(
    title = paste0(
      "Sequence-context enrichment around chemotherapy-associated DMCs"
    ),
    subtitle = paste0(
      "DMLtest-derived matched background; exact chromosome and feature; ",
      "matched sequence composition and detectability"
    ),
    x = "Fold enrichment versus matched background (log scale)",
    y = NULL,
    color = NULL,
    shape = "Window"
  ) +
  theme(
    panel.grid.major.y = element_blank(),
    legend.position = "top",
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 8.5)
  )

if (interactive()) {
  print(plot_sequence_forest)
}
save_plot(
  plot_sequence_forest,
  "Figure3_DMC_sequence_preference_matched_forest",
  12.0,
  7.2
)

heatmap_data <- copy(enrichment_results)
heatmap_data[, direction := factor(direction, levels = direction_levels)]
heatmap_data[, motif := factor(motif, levels = rev(unname(motif_labels)))]
heatmap_data[, window_label := factor(
  paste0("+/-", window_offset, " bp"),
  levels = paste0("+/-", WINDOW_OFFSETS, " bp")
)]
heatmap_data[, tile_label := paste0(
  sprintf("%.3f", fold_enrichment),
  "x\nBH P ",
  vapply(BH_adjusted_p, format_p, character(1))
)]
heatmap_limit <- max(abs(heatmap_data$log2_fold_enrichment), na.rm = TRUE)

plot_sequence_heatmap <- ggplot(
  heatmap_data,
  aes(x = window_label, y = motif, fill = log2_fold_enrichment)
) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = tile_label), size = 3.0, lineheight = 0.95) +
  facet_wrap(~ direction, nrow = 1) +
  scale_fill_gradient2(
    low = "#277DA1",
    mid = "white",
    high = "#C44E52",
    midpoint = 0,
    limits = c(-heatmap_limit, heatmap_limit)
  ) +
  labs(
    title = "Matched sequence enrichment by formal DMC direction",
    x = "Window around DMC",
    y = NULL,
    fill = "log2 fold\nenrichment"
  ) +
  theme(
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(size = 9)
  )

if (interactive()) {
  print(plot_sequence_heatmap)
}
save_plot(
  plot_sequence_heatmap,
  "Figure3_DMC_sequence_preference_matched_heatmap",
  10.5,
  5.8
)

balance_labels <- c(
  "gc_percent" = "GC content",
  "cpg_per100" = "CpG density",
  "callable_cpg_count" = "DMLtest-detectable CpGs",
  "center_mu1" = "Before-treatment methylation",
  "center_diff_se" = "DSS standard error",
  "center_mean_coverage" = "Mean raw-count coverage",
  "center_n_samples_covered" = "Samples with coverage",
  "center_n_samples_coverage_ge3" = "Samples with coverage >=3"
)
balance_data <- copy(matching_balance)
balance_data[, direction := factor(direction, levels = direction_levels)]
balance_data[, window_label := factor(
  paste0("+/-", window_offset, " bp"),
  levels = paste0("+/-", WINDOW_OFFSETS, " bp")
)]
balance_data[, covariate_label := factor(
  balance_labels[covariate],
  levels = rev(unname(balance_labels))
)]

plot_matching_balance <- ggplot(
  balance_data,
  aes(
    x = standardized_mean_difference,
    y = covariate_label,
    color = direction
  )
) +
  geom_vline(xintercept = 0, color = "grey45", linewidth = 0.45) +
  geom_vline(
    xintercept = c(-0.1, 0.1),
    color = "grey65",
    linewidth = 0.45,
    linetype = "dashed"
  ) +
  geom_segment(
    aes(x = 0, xend = standardized_mean_difference, yend = covariate_label),
    linewidth = 0.65
  ) +
  geom_point(size = 2.7) +
  facet_grid(direction ~ window_label) +
  scale_color_manual(values = DIRECTION_COLORS, guide = "none") +
  labs(
    title = paste0(
      "Balance of formal DMCs and DMLtest-derived matched backgrounds"
    ),
    subtitle = paste0(
      "Absolute standardized mean differences below 0.10 indicate ",
      "acceptable balance"
    ),
    x = "Standardized mean difference",
    y = NULL
  ) +
  theme(
    panel.grid.major.y = element_blank(),
    strip.text = element_text(face = "bold")
  )

if (interactive()) {
  print(plot_matching_balance)
}
save_plot(
  plot_matching_balance,
  "Supplement_DMC_sequence_matching_balance",
  11.0,
  8.0
)

# ---- 12. Reproducibility and completion checks ----

parameters <- data.table(
  parameter = c(
    "comparison",
    "analysis_design",
    "raw_count_input",
    "DSS_smoothing",
    "DSS_smoothing_span",
    "DMC_delta",
    "DMC_p_threshold",
    "DMC_FDR_threshold",
    "DMR_minCG",
    "DMR_min_length",
    "DMR_merge_distance",
    "DMR_pct_significant",
    "genome_build",
    "window_offsets_bp",
    "hypothesis_driven_features",
    "strand_handling",
    "background_universe",
    "background_exclusion",
    "candidate_multiplier_per_DMC_chr",
    "background_per_DMC",
    "exact_matching",
    "continuous_matching",
    "matching_weights",
    "bootstrap_iterations",
    "random_seed",
    "direction_definition",
    "chromatin_analysis"
  ),
  value = c(
    "Before_vs_After",
    "Unpaired group comparison; 4 Before versus 4 After",
    "Eight original Bismark methylated/unmethylated count files",
    "TRUE",
    as.character(DSS_SMOOTHING_SPAN),
    as.character(DMC_DELTA),
    as.character(DMC_P_THRESHOLD),
    as.character(DMC_FDR_THRESHOLD),
    as.character(DMR_MIN_CG),
    as.character(DMR_MIN_LENGTH),
    as.character(DMR_MERGE_DISTANCE),
    as.character(DMR_MIN_SIGNIFICANT_FRACTION),
    "hg19/GRCh37",
    paste(WINDOW_OFFSETS, collapse = ","),
    "GG;AG;GNG",
    "GG+CC;AG+CT;GNG+CNC",
    "Before_vs_After DSS DMLtest-detectable CpGs",
    "Outside every formal DMC +/-500 bp",
    as.character(CANDIDATE_MULTIPLIER_PER_DMC_CHR),
    as.character(BACKGROUND_PER_DMC),
    "chromosome;genomic_feature",
    paste(
      c(
        "GC_percent",
        "CpG_density",
        "DMLtest_detectable_CpG_count",
        "Before_mu1",
        "DSS_diff_SE",
        "mean_raw_coverage",
        "number_of_covered_samples",
        "number_of_samples_coverage_ge3"
      ),
      collapse = ";"
    ),
    paste(
      paste(names(MATCH_WEIGHTS), MATCH_WEIGHTS, sep = "="),
      collapse = ";"
    ),
    as.character(BOOTSTRAP_ITERATIONS),
    as.character(RNG_SEED),
    "After_minus_Before > 0 is hypermethylated after chemotherapy",
    "Not performed; no pre-specified public sperm chromatin dataset"
  )
)
fwrite(
  parameters,
  file.path(OUTPUT_DIR, "analysis_parameters.tsv"),
  sep = "\t"
)

writeLines(
  capture.output(sessionInfo()),
  file.path(OUTPUT_DIR, "sessionInfo.txt")
)

max_abs_smd <- max(
  abs(matching_balance$standardized_mean_difference),
  na.rm = TRUE
)
completion_status <- data.table(
  metric = c(
    "formal_DMC_count",
    "formal_DMR_count",
    "background_candidate_count",
    "maximum_absolute_matching_SMD",
    "matching_balance_target",
    "matching_balance_pass"
  ),
  value = c(
    nrow(dmc),
    nrow(dmr),
    nrow(candidate),
    sprintf("%.6f", max_abs_smd),
    "<0.10",
    as.character(max_abs_smd < 0.10)
  )
)
fwrite(
  completion_status,
  file.path(OUTPUT_DIR, "analysis_completion_status.tsv"),
  sep = "\t"
)

message(
  "Formal DMC sequence-preference analysis completed. DMCs: ", nrow(dmc),
  "; DMRs: ", nrow(dmr),
  "; candidates: ", nrow(candidate),
  "; maximum absolute matching SMD: ", sprintf("%.3f", max_abs_smd),
  "; output: ", OUTPUT_DIR
)
