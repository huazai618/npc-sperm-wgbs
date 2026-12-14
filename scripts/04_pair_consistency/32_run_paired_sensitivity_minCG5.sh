#!/usr/bin/env bash
set -euo pipefail

PROJECT="$PWD"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
ROOT_OUT="${PROJECT}/05_dmr_dss_nondirectional/minCG5_paired_cisplatin_analysis"

Rscript "${SCRIPT_DIR}/31_paired_dmr_threshold_sensitivity_minCG5.R"

for tier in primary_p1e5 sensitivity_p1e4 exploratory_p1e3 exploratory_p1e2; do
  tier_dir="${ROOT_OUT}/${tier}"
  wide_file="${tier_dir}/paired_DMR_region_methylation_wide.tsv"
  if [[ -s "${wide_file}" ]] && [[ $(wc -l < "${wide_file}") -gt 1 ]]; then
    PAIRED_OUT_DIR="${tier_dir}" \
      python3 "${SCRIPT_DIR}/29_annotate_plot_paired_cisplatin_minCG5.py"
  fi
done

date '+completed_at=%Y-%m-%d %H:%M:%S %z' > "${ROOT_OUT}/sensitivity_pipeline_complete.txt"
echo "DONE: ${ROOT_OUT}"
