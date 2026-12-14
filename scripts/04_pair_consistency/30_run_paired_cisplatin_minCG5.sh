#!/usr/bin/env bash
set -euo pipefail

PROJECT="$PWD"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
OUT_DIR="${PROJECT}/05_dmr_dss_nondirectional/minCG5_paired_cisplatin_analysis"

mkdir -p "${OUT_DIR}"

Rscript "${SCRIPT_DIR}/28_dss_paired_cisplatin_minCG5.R"
python3 "${SCRIPT_DIR}/29_annotate_plot_paired_cisplatin_minCG5.py"

date '+completed_at=%Y-%m-%d %H:%M:%S %z' > "${OUT_DIR}/pipeline_complete.txt"
echo "DONE: ${OUT_DIR}"
