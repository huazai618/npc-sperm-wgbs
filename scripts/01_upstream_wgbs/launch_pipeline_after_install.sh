#!/usr/bin/env bash
set -euo pipefail
# Historical directional branch. For the study alignment use run_02_04_bismark_nondirectional.sh.
PROJECT="$PWD"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$PROJECT"

ts() {
  date '+%F %T'
}

INSTALL_PID_FILE=logs/conda_install_qc_tools.pid
PIPELINE_LOG=logs/run_01_04_wgbs_pipeline.log
PIPELINE_PID=logs/run_01_04_wgbs_pipeline.pid

if [ -s "$INSTALL_PID_FILE" ]; then
  ipid=$(cat "$INSTALL_PID_FILE")
  while ps -p "$ipid" >/dev/null 2>&1; do
    echo "[$(ts)] Waiting for conda install pid=$ipid"
    sleep 60
  done
fi

missing=0
for tool in trim_galore cutadapt multiqc fastqc bismark deduplicate_bismark bismark_methylation_extractor bismark2summary; do
  if ! command -v "$tool" >/dev/null 2>&1; then
    echo "[$(ts)] ERROR: missing tool after install: $tool" >&2
    missing=1
  else
    echo "[$(ts)] OK: $tool -> $(command -v "$tool")"
  fi
done

if [ "$missing" -ne 0 ]; then
  echo "[$(ts)] Tool check failed. Pipeline not started." >&2
  exit 127
fi

if [ -s "$PIPELINE_PID" ] && ps -p "$(cat "$PIPELINE_PID")" >/dev/null 2>&1; then
  echo "[$(ts)] Pipeline already running pid=$(cat "$PIPELINE_PID")"
  exit 0
fi

nohup bash "${SCRIPT_DIR}/run_01_04_wgbs_pipeline.sh" > "$PIPELINE_LOG" 2>&1 &
echo $! > "$PIPELINE_PID"
echo "[$(ts)] Started pipeline pid=$(cat "$PIPELINE_PID") log=$PIPELINE_LOG"
