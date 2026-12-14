#!/usr/bin/env Rscript

# Plot-only companion to 05_cisplatin_DMC_sequence_preference_analysis.R.
# It reuses the completed formal DSS and matched-background results and does
# not rerun BSseq construction, DMLtest, callDML, callDMR, or matching.

options(stringsAsFactors = FALSE)

required_packages <- c(
  "Biostrings", "data.table", "GenomicRanges", "ggplot2", "ggseqlogo",
  "patchwork", "ragg", "Rsamtools"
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
  library(data.table)
  library(GenomicRanges)
  library(ggplot2)
  library(ggseqlogo)
  library(patchwork)
  library(Rsamtools)
})

# ---- 1. Completed-analysis inputs ----

PROJECT_ROOT <- getwd()
ANALYSIS_DIR <- file.path(
  PROJECT_ROOT,
  "05_dmr_dss_nondirectional",
  "minCG5_main_analysis",
  "split_R_results",
  "05_cisplatin_DMC_sequence_preference"
)
DSS_DIR <- file.path(ANALYSIS_DIR, "01_DSS_from_raw_counts")
RESULT_DIR <- file.path(ANALYSIS_DIR, "02_DMC_sequence_preference")
REFERENCE_FASTA <- file.path(ANALYSIS_DIR, "reference_cache", "hg19.fa")

DMC_FILE <- file.path(
  DSS_DIR,
  "Before_vs_After_formal_DMC_delta0.10_p0.001_FDR0.05.tsv.gz"
)
DMR_FILE <- file.path(
  DSS_DIR,
  "Before_vs_After_formal_DMR_delta0.10_p0.001_minCG5.tsv"
)
RESIDUAL_FILE <- file.path(
  RESULT_DIR,
  "DMC_matched_background_residuals.tsv.gz"
)
ENRICHMENT_FILE <- file.path(
  RESULT_DIR,
  "cisplatin_DMC_sequence_preference_enrichment.tsv"
)
CONTRAST_FILE <- file.path(
  RESULT_DIR,
  "hyper_vs_hypo_sequence_contrast.tsv"
)

input_files <- c(
  DMC_FILE,
  DMR_FILE,
  RESIDUAL_FILE,
  ENRICHMENT_FILE,
  CONTRAST_FILE,
  REFERENCE_FASTA,
  paste0(REFERENCE_FASTA, ".fai")
)
missing_files <- input_files[!file.exists(input_files)]
if (length(missing_files) > 0L) {
  stop("Missing completed-analysis input: ", paste(missing_files, collapse = ", "))
}

PLOT_FONT_FAMILY <- "Times New Roman"
PRIMARY_WINDOW <- 50L
LOGO_LEFT <- 5L
LOGO_RIGHT <- 5L
BOOTSTRAP_ITERATIONS <- 1000L
RNG_SEED <- 20260815L

DIRECTION_LEVELS <- c(
  "Hypermethylated after chemotherapy",
  "Hypomethylated after chemotherapy"
)
DIRECTION_LABELS <- c(
  "Hypermethylated after chemotherapy" = "Hyper-DMC",
  "Hypomethylated after chemotherapy" = "Hypo-DMC"
)
DIRECTION_COLORS <- c(
  "Hypermethylated after chemotherapy" = "#C44E52",
  "Hypomethylated after chemotherapy" = "#277DA1"
)
MOTIF_LEVELS <- c("GG/CC", "AG/CT", "GNG/CNC")
MOTIF_COLUMNS <- c(
  "GG/CC" = "gg_cc_per100",
  "AG/CT" = "ag_ct_per100",
  "GNG/CNC" = "gng_cnc_per100"
)
MOTIF_COLORS <- c(
  "GG/CC" = "#3B4A5A",
  "AG/CT" = "#2F8F6B",
  "GNG/CNC" = "#B07A2A"
)

theme_set(
  theme_classic(base_size = 11, base_family = PLOT_FONT_FAMILY) +
    theme(
      text = element_text(family = PLOT_FONT_FAMILY),
      plot.title = element_text(face = "bold"),
      plot.tag = element_text(face = "bold", size = 18),
      axis.text = element_text(color = "black"),
      legend.title = element_text(face = "bold")
    )
)
update_geom_defaults("text", list(family = PLOT_FONT_FAMILY))
update_geom_defaults("label", list(family = PLOT_FONT_FAMILY))

save_plot <- function(plot_object, file_stem, width, height) {
  ggsave(
    filename = file.path(RESULT_DIR, paste0(file_stem, ".png")),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    device = ragg::agg_png,
    bg = "white"
  )
  saveRDS(
    plot_object,
    file.path(RESULT_DIR, paste0(file_stem, ".ggplot.rds"))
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

safe_paired_wilcoxon <- function(case_value, background_value) {
  keep <- is.finite(case_value) & is.finite(background_value)
  if (sum(keep) < 2L) {
    return(NA_real_)
  }
  suppressWarnings(wilcox.test(
    case_value[keep],
    background_value[keep],
    paired = TRUE,
    exact = FALSE
  )$p.value)
}

# ---- 2. Panel B: DMC-centered sequence logo ----

dmc <- fread(DMC_FILE)
dmr <- fread(DMR_FILE)
fasta <- FaFile(REFERENCE_FASTA)

extract_centered_sequences <- function(chr, center, left, right) {
  ranges <- GRanges(
    chr,
    IRanges(start = center - left, end = center + right)
  )
  toupper(as.character(scanFa(fasta, param = ranges)))
}

dmc_sequences_raw <- extract_centered_sequences(
  dmc$chr,
  dmc$pos,
  LOGO_LEFT,
  LOGO_RIGHT
)
center_index <- LOGO_LEFT + 1L
raw_center_base <- substr(
  dmc_sequences_raw,
  center_index,
  center_index
)

# Bismark CpGs may be reported at the reference C (plus strand) or at the
# reference G (minus strand). Reverse-complement G-centered windows so every
# logo sequence is represented in the biologically equivalent C-to-G frame.
dmc_sequences_oriented <- dmc_sequences_raw
minus_strand_index <- which(raw_center_base == "G")
dmc_sequences_oriented[minus_strand_index] <- as.character(
  reverseComplement(DNAStringSet(dmc_sequences_raw[minus_strand_index]))
)
oriented_center_is_c <- substr(
  dmc_sequences_oriented,
  center_index,
  center_index
) == "C"
oriented_partner_is_g <- substr(
  dmc_sequences_oriented,
  center_index + 1L,
  center_index + 1L
) == "G"
valid_dmc_sequence <- grepl(
  "^[ACGT]+$",
  dmc_sequences_oriented
) & oriented_center_is_c
dmc_sequences <- dmc_sequences_oriented[valid_dmc_sequence]

center_is_c <- substr(dmc_sequences, center_index, center_index) == "C"
partner_is_g <- substr(
  dmc_sequences,
  center_index + 1L,
  center_index + 1L
) == "G"
anchor_qc <- data.table(
  metric = c(
    "formal_DMC_total",
    "raw_fraction_reference_center_C",
    "raw_fraction_reference_center_G",
    "oriented_sequences_without_ambiguous_bases",
    "fraction_retained_after_sequence_QC",
    "final_fraction_center_base_C",
    "final_fraction_center_dinucleotide_CG"
  ),
  value = c(
    nrow(dmc),
    mean(raw_center_base == "C"),
    mean(raw_center_base == "G"),
    length(dmc_sequences),
    length(dmc_sequences) / nrow(dmc),
    mean(center_is_c),
    mean(center_is_c & partner_is_g)
  )
)
fwrite(
  anchor_qc,
  file.path(RESULT_DIR, "Figure3B_DMC_logo_anchor_QC.tsv"),
  sep = "\t"
)
if (length(dmc_sequences) / nrow(dmc) < 0.99 ||
    mean(center_is_c) < 0.99 ||
    mean(center_is_c & partner_is_g) < 0.95) {
  stop("DMC coordinates do not consistently anchor an oriented cytosine.")
}

build_logo_matrix <- function(sequence_vector, relative_positions) {
  counts <- consensusMatrix(
    DNAStringSet(sequence_vector),
    baseOnly = TRUE
  )[c("A", "C", "G", "T"), , drop = FALSE]
  probabilities <- sweep(counts, 2L, colSums(counts), "/")
  colnames(probabilities) <- seq_len(ncol(probabilities))
  information <- 2 + colSums(ifelse(
    probabilities > 0,
    probabilities * log2(probabilities),
    0
  ))
  long_table <- as.data.table(as.table(probabilities))
  setnames(long_table, c("base", "position_index", "probability"))
  long_table[, position_index := as.integer(position_index)]
  long_table[, relative_position := relative_positions[position_index]]
  long_table[, information_bits := information[position_index]]
  long_table[, logo_height_bits := probability * information_bits]
  long_table[]
}

logo_positions <- seq.int(-LOGO_LEFT, LOGO_RIGHT)
dmc_logo_matrix <- build_logo_matrix(dmc_sequences, logo_positions)
fwrite(
  dmc_logo_matrix,
  file.path(RESULT_DIR, "Figure3B_DMC_centered_logo_matrix.tsv"),
  sep = "\t"
)

plot_logo_dmc <- ggseqlogo(
  dmc_sequences,
  method = "bits",
  seq_type = "dna"
) +
  geom_vline(
    xintercept = center_index,
    color = "grey45",
    linewidth = 0.45,
    linetype = "dashed"
  ) +
  scale_x_continuous(
    breaks = seq_along(logo_positions),
    labels = logo_positions,
    expand = expansion(mult = c(0.015, 0.015))
  ) +
  labs(
    tag = "B",
    title = "Sequence context around formal DMCs",
    subtitle = paste0(
      format(length(dmc_sequences), big.mark = ","),
      " hg19 DMC-centered sequences\n",
      "Cytosine-strand normalized; ",
      sprintf("%.1f%%", 100 * mean(center_is_c & partner_is_g)),
      " are in a central CpG context"
    ),
    x = "Position relative to DMC cytosine (bp)",
    y = "Information content (bits)"
  ) +
  theme(
    text = element_text(family = PLOT_FONT_FAMILY, color = "black"),
    plot.title = element_text(
      family = PLOT_FONT_FAMILY,
      face = "bold",
      size = 15,
      margin = margin(b = 5)
    ),
    plot.subtitle = element_text(
      family = PLOT_FONT_FAMILY,
      size = 10.5,
      lineheight = 1.05,
      margin = margin(b = 10)
    ),
    plot.tag = element_text(
      family = PLOT_FONT_FAMILY,
      face = "bold",
      size = 18
    ),
    axis.title = element_text(family = PLOT_FONT_FAMILY, size = 11.5),
    axis.text = element_text(
      family = PLOT_FONT_FAMILY,
      size = 10,
      color = "black"
    ),
    plot.margin = margin(10, 14, 10, 10),
    axis.line = element_line(linewidth = 0.45),
    aspect.ratio = 0.72
  )

save_plot(
  plot_logo_dmc,
  "Figure3_sequence_panel_B_DMC_centered_logo",
  7.2,
  6.0
)

# A DMR midpoint has no strand or invariant central CpG. This supplemental
# logo is descriptive only and is not used for the enrichment tests.
dmr[, midpoint := as.integer(floor((start + end) / 2))]
dmr_sequences <- extract_centered_sequences(
  dmr$chr,
  dmr$midpoint,
  LOGO_LEFT,
  LOGO_RIGHT
)
dmr_sequences <- dmr_sequences[grepl("^[ACGT]+$", dmr_sequences)]
dmr_logo_matrix <- build_logo_matrix(dmr_sequences, logo_positions)
fwrite(
  dmr_logo_matrix,
  file.path(RESULT_DIR, "Supplement_DMR_midpoint_logo_matrix.tsv"),
  sep = "\t"
)

plot_logo_dmr <- ggseqlogo(
  dmr_sequences,
  method = "bits",
  seq_type = "dna"
) +
  scale_x_continuous(
    breaks = seq_along(logo_positions),
    labels = logo_positions,
    expand = expansion(mult = c(0.015, 0.015))
  ) +
  labs(
    title = "Sequence context around formal DMR midpoints",
    subtitle = paste0(
      format(length(dmr_sequences), big.mark = ","),
      " minCG5 DMRs; descriptive midpoint alignment without strand orientation"
    ),
    x = "Position relative to DMR midpoint (bp)",
    y = "Information content (bits)"
  )

save_plot(
  plot_logo_dmr,
  "Supplement_DMR_midpoint_sequence_logo",
  8.2,
  5.2
)

# ---- 3. Panel C: pooled motif-enrichment effect sizes ----

residuals <- fread(RESIDUAL_FILE)
primary_residuals <- residuals[window_offset == PRIMARY_WINDOW]
primary_residuals[, direction := factor(direction, levels = DIRECTION_LEVELS)]

case_columns <- unname(MOTIF_COLUMNS)
case_matrix <- as.matrix(primary_residuals[, ..case_columns])
background_columns <- paste0(case_columns, "_background")
background_matrix <- as.matrix(primary_residuals[, ..background_columns])
colnames(case_matrix) <- MOTIF_LEVELS
colnames(background_matrix) <- MOTIF_LEVELS

set.seed(RNG_SEED)
direction_indices <- lapply(
  DIRECTION_LEVELS,
  function(direction_name) which(primary_residuals$direction == direction_name)
)
bootstrap_fold <- matrix(
  NA_real_,
  nrow = BOOTSTRAP_ITERATIONS,
  ncol = length(MOTIF_LEVELS),
  dimnames = list(NULL, MOTIF_LEVELS)
)
for (iteration in seq_len(BOOTSTRAP_ITERATIONS)) {
  sampled_indices <- unlist(lapply(direction_indices, function(index) {
    sample(index, length(index), replace = TRUE)
  }))
  bootstrap_fold[iteration, ] <-
    colMeans(case_matrix[sampled_indices, , drop = FALSE]) /
    colMeans(background_matrix[sampled_indices, , drop = FALSE])
}

pooled_enrichment <- rbindlist(lapply(seq_along(MOTIF_LEVELS), function(index) {
  motif_name <- MOTIF_LEVELS[[index]]
  case_value <- case_matrix[, index]
  background_value <- background_matrix[, index]
  data.table(
    window_offset = PRIMARY_WINDOW,
    motif = motif_name,
    n_DMC = length(case_value),
    DMC_mean_per100bp = mean(case_value),
    background_mean_per100bp = mean(background_value),
    mean_difference_per100bp = mean(case_value - background_value),
    fold_enrichment = mean(case_value) / mean(background_value),
    fold_CI_lower = quantile(
      bootstrap_fold[, index],
      0.025,
      names = FALSE,
      type = 6
    ),
    fold_CI_upper = quantile(
      bootstrap_fold[, index],
      0.975,
      names = FALSE,
      type = 6
    ),
    paired_wilcoxon_p = safe_paired_wilcoxon(
      case_value,
      background_value
    )
  )
}))
pooled_enrichment[, BH_adjusted_p := p.adjust(
  paired_wilcoxon_p,
  method = "BH"
)]
pooled_enrichment[, log2_fold_enrichment := log2(fold_enrichment)]
pooled_enrichment[, log2_CI_lower := log2(fold_CI_lower)]
pooled_enrichment[, log2_CI_upper := log2(fold_CI_upper)]
fwrite(
  pooled_enrichment,
  file.path(RESULT_DIR, "Figure3C_pooled_DMC_motif_enrichment.tsv"),
  sep = "\t"
)

plot_c_data <- copy(pooled_enrichment)
plot_c_data[, motif := factor(motif, levels = rev(MOTIF_LEVELS))]
plot_c_data[, result_label := paste0(
  sprintf("%.4fx", fold_enrichment),
  "; BH P ",
  vapply(BH_adjusted_p, format_p, character(1))
)]
plot_c_range <- range(
  c(plot_c_data$log2_CI_lower, plot_c_data$log2_CI_upper),
  finite = TRUE
)
plot_c_padding <- max(diff(plot_c_range) * 0.35, 0.0015)

plot_motif_effect <- ggplot(
  plot_c_data,
  aes(x = log2_fold_enrichment, y = motif, color = motif)
) +
  geom_vline(
    xintercept = 0,
    color = "grey45",
    linewidth = 0.55,
    linetype = "dashed"
  ) +
  geom_errorbar(
    aes(xmin = log2_CI_lower, xmax = log2_CI_upper),
    orientation = "y",
    width = 0.16,
    linewidth = 0.75
  ) +
  geom_point(size = 3.3) +
  geom_text(
    aes(label = result_label),
    x = plot_c_range[[2]] + plot_c_padding * 0.25,
    hjust = 0,
    color = "black",
    size = 3.0
  ) +
  scale_color_manual(values = MOTIF_COLORS, guide = "none") +
  coord_cartesian(
    xlim = c(
      plot_c_range[[1]] - plot_c_padding,
      plot_c_range[[2]] + plot_c_padding * 3.0
    )
  ) +
  labs(
    tag = "C",
    title = "Pre-specified sequence-context enrichment",
    subtitle = paste0(
      "All formal DMCs; +/-", PRIMARY_WINDOW,
      " bp; matched DMLtest-detectable background"
    ),
    x = "log2 fold enrichment versus matched background",
    y = NULL
  ) +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.y = element_blank()
  )

save_plot(
  plot_motif_effect,
  "Figure3_sequence_panel_C_DMC_motif_effect_size",
  8.2,
  5.2
)

# ---- 4. Panel D: hyper-DMC versus hypo-DMC ----

direction_enrichment <- fread(ENRICHMENT_FILE)[
  window_offset == PRIMARY_WINDOW
]
direction_contrast <- fread(CONTRAST_FILE)[
  window_offset == PRIMARY_WINDOW
]
direction_enrichment[, direction := factor(
  direction,
  levels = DIRECTION_LEVELS
)]
direction_enrichment[, motif := factor(motif, levels = MOTIF_LEVELS)]
direction_contrast[, motif := factor(motif, levels = MOTIF_LEVELS)]

plot_d_lower <- min(direction_enrichment$fold_CI_lower) - 0.002
plot_d_upper <- max(direction_enrichment$fold_CI_upper) + 0.006
direction_contrast[, annotation_y := plot_d_upper - 0.0008]
direction_contrast[, contrast_label := paste0(
  "direction BH P ",
  vapply(BH_adjusted_p, format_p, character(1))
)]

plot_direction <- ggplot(
  direction_enrichment,
  aes(
    x = motif,
    y = fold_enrichment,
    color = direction,
    group = direction
  )
) +
  geom_hline(
    yintercept = 1,
    color = "grey45",
    linewidth = 0.55,
    linetype = "dashed"
  ) +
  geom_errorbar(
    aes(ymin = fold_CI_lower, ymax = fold_CI_upper),
    width = 0.13,
    linewidth = 0.75,
    position = position_dodge(width = 0.34)
  ) +
  geom_point(
    size = 3.1,
    position = position_dodge(width = 0.34)
  ) +
  geom_text(
    data = direction_contrast,
    aes(x = motif, y = annotation_y, label = contrast_label),
    inherit.aes = FALSE,
    color = "black",
    size = 2.7
  ) +
  scale_color_manual(
    values = DIRECTION_COLORS,
    labels = DIRECTION_LABELS,
    drop = FALSE
  ) +
  coord_cartesian(ylim = c(plot_d_lower, plot_d_upper)) +
  labs(
    tag = "D",
    title = "Direction-specific sequence enrichment",
    subtitle = paste0(
      "Formal DMCs; +/-", PRIMARY_WINDOW,
      " bp; points are fold enrichment and bars are bootstrap 95% CIs"
    ),
    x = NULL,
    y = "Fold enrichment versus matched background",
    color = NULL
  ) +
  theme(
    legend.position = "top",
    panel.grid.major.x = element_blank()
  )

save_plot(
  plot_direction,
  "Figure3_sequence_panel_D_hyper_hypo_enrichment",
  8.2,
  5.2
)

# ---- 5. Combined B-C-D preview ----

plot_bcd <- plot_logo_dmc /
  (plot_motif_effect | plot_direction) +
  plot_layout(heights = c(0.95, 1.05))

save_plot(
  plot_bcd,
  "Figure3_sequence_panels_BCD_combined",
  15.8,
  10.0
)

completion <- data.table(
  item = c(
    "completed_at",
    "formal_DMCs",
    "formal_DMRs",
    "primary_window_bp_each_side",
    "DMC_anchor_CG_fraction",
    "bootstrap_iterations",
    "figure_resolution_dpi",
    "font"
  ),
  value = c(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    nrow(dmc),
    nrow(dmr),
    PRIMARY_WINDOW,
    mean(center_is_c & partner_is_g),
    BOOTSTRAP_ITERATIONS,
    600,
    PLOT_FONT_FAMILY
  )
)
fwrite(
  completion,
  file.path(RESULT_DIR, "Figure3_BCD_plot_completion_status.tsv"),
  sep = "\t"
)

message("Completed Figure 3 sequence-context panels B, C, and D.")
