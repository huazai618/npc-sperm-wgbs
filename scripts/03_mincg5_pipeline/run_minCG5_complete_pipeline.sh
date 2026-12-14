#!/usr/bin/env bash
set -Eeuo pipefail

PROJECT="$PWD"
SCRIPTS="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
DMR_ROOT="$PROJECT/05_dmr_dss_nondirectional"
RESULTS="$DMR_ROOT/minCG5_main_analysis"
FORCE=0

usage() {
  cat <<'EOF'
Usage:
  bash run_minCG5_complete_pipeline.sh
  bash run_minCG5_complete_pipeline.sh --force
  bash run_minCG5_complete_pipeline.sh --check

Default:
  Run only stages whose expected result is missing.

--force:
  Rerun and overwrite every minCG=5 analysis stage.

--check:
  Check required inputs and final outputs without running analysis.
EOF
}

case "${1:-}" in
  "") ;;
  --force) FORCE=1 ;;
  --check) ;;
  --help|-h) usage; exit 0 ;;
  *) echo "ERROR: unknown option: $1" >&2; usage >&2; exit 2 ;;
esac

stamp() {
  date '+%F %T'
}

log() {
  echo "[$(stamp)] $*"
}

die() {
  echo "[$(stamp)] ERROR: $*" >&2
  exit 1
}

require_command() {
  command -v "$1" >/dev/null 2>&1 || die "missing command: $1"
}

require_file() {
  [[ -s "$1" ]] || die "missing or empty file: $1"
}

run_stage() {
  local stage="$1"
  local sentinel="$2"
  shift 2

  if [[ "$FORCE" -eq 0 && -s "$sentinel" ]]; then
    log "SKIP $stage: output exists: $sentinel"
    return 0
  fi

  log "START $stage"
  "$@"
  require_file "$sentinel"
  log "DONE  $stage"
}

check_inputs() {
  require_command Rscript
  require_command python3

  require_file "$PROJECT/sample_metadata.tsv"
  require_file "$DMR_ROOT/Before_vs_After_minCG3/Before_vs_After_DMLtest.tsv.gz"
  require_file "$DMR_ROOT/Control_vs_Before_minCG3/Control_vs_Before_DMLtest.tsv.gz"
  require_file "$DMR_ROOT/Control_vs_After_minCG3/Control_vs_After_DMLtest.tsv.gz"

  local script
  for script in \
    16_dss_call_dmr_minCG5.R \
    17_annotate_minCG5_dmrs.py \
    18_analyze_minCG5_dmrs.py \
    19_enrich_minCG5_genes.R \
    20_dmr_genomic_feature_distribution_minCG5.py \
    21_imprinted_minCG5_analysis.py \
    22_dmr_region_pca_minCG5.py \
    23_plot_imprinted_cluster_minCG5_figs.py \
    24_targeted_H19_MEST_minCG5.py \
    10b_kegg_rest_enrichment.R
  do
    require_file "$SCRIPTS/$script"
  done
}

check_outputs() {
  require_file "$DMR_ROOT/Before_vs_After_minCG5/Before_vs_After_DMR_minCG5.tsv"
  require_file "$DMR_ROOT/Control_vs_Before_minCG5/Control_vs_Before_DMR_minCG5.tsv"
  require_file "$DMR_ROOT/Control_vs_After_minCG5/Control_vs_After_DMR_minCG5.tsv"

  require_file "$RESULTS/Before_vs_After/Before_vs_After.minCG5.annotated.cleaned.tsv"
  require_file "$RESULTS/Control_vs_Before/Control_vs_Before.minCG5.annotated.cleaned.tsv"
  require_file "$RESULTS/Control_vs_After/Control_vs_After.minCG5.annotated.cleaned.tsv"

  require_file "$RESULTS/enrichment/enrichment_summary.tsv"
  require_file "$RESULTS/enrichment/kegg_enrichment_summary.tsv"
  require_file "$RESULTS/genomic_feature_distribution/all_comparisons.genomic_feature_distribution.tsv"
  require_file "$RESULTS/imprinted_gene_analysis/minCG5_imprinted_DMR_overlap_summary.tsv"
  require_file "$RESULTS/dmr_pca/minCG5_DMR_PCA_summary.tsv"
  require_file "$RESULTS/H19_MEST_regulatory_target_analysis/H19_MEST_target_region_group_summary.tsv"
}

check_inputs

if [[ "${1:-}" == "--check" ]]; then
  check_outputs
  log "CHECK OK: required minCG=5 inputs and outputs are complete"
  exit 0
fi

cd "$PROJECT"
mkdir -p "$RESULTS"

log "Unified minCG=5 pipeline started (force=$FORCE)"
log "The DMLtest files stored under *_minCG3 are shared DSS inputs, not minCG=3-only results."

run_stage \
  "01 call minCG=5 DMRs" \
  "$DMR_ROOT/dmr_minCG5_summary.tsv" \
  Rscript "$SCRIPTS/16_dss_call_dmr_minCG5.R"

run_stage \
  "02 annotate DMRs" \
  "$DMR_ROOT/dmr_annotation_minCG5_summary.tsv" \
  python3 "$SCRIPTS/17_annotate_minCG5_dmrs.py"

run_stage \
  "03 build cleaned DMR tables and gene lists" \
  "$RESULTS/minCG5_main_dmr_summary.tsv" \
  python3 "$SCRIPTS/18_analyze_minCG5_dmrs.py"

run_stage \
  "04 GO Biological Process enrichment" \
  "$RESULTS/enrichment/Before_vs_After__promoter__all/GO_BP_enrichment.tsv" \
  Rscript "$SCRIPTS/19_enrich_minCG5_genes.R"

run_stage \
  "05 genomic feature distribution" \
  "$RESULTS/genomic_feature_distribution/all_comparisons.genomic_feature_distribution.tsv" \
  python3 "$SCRIPTS/20_dmr_genomic_feature_distribution_minCG5.py"

run_stage \
  "06 imprinted gene analysis" \
  "$RESULTS/imprinted_gene_analysis/minCG5_imprinted_DMR_overlap_summary.tsv" \
  python3 "$SCRIPTS/21_imprinted_minCG5_analysis.py"

run_stage \
  "07 DMR-region PCA" \
  "$RESULTS/dmr_pca/minCG5_DMR_PCA_summary.tsv" \
  python3 "$SCRIPTS/22_dmr_region_pca_minCG5.py"

run_stage \
  "08 imprinted cluster figures" \
  "$RESULTS/imprinted_gene_analysis/publication_style_classic_cluster_plots/classic_imprinted_clusters_group_methylation_heatmap.png" \
  python3 "$SCRIPTS/23_plot_imprinted_cluster_minCG5_figs.py"

run_stage \
  "09 H19/MEST targeted analysis" \
  "$RESULTS/H19_MEST_regulatory_target_analysis/H19_MEST_target_region_group_summary.tsv" \
  python3 "$SCRIPTS/24_targeted_H19_MEST_minCG5.py"

run_stage \
  "10 KEGG enrichment" \
  "$RESULTS/enrichment/kegg_enrichment_summary.tsv" \
  Rscript "$SCRIPTS/10b_kegg_rest_enrichment.R" 5

check_outputs
log "DONE: unified minCG=5 pipeline completed and all required outputs passed checks"
