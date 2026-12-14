#!/usr/bin/env bash
set -euo pipefail
PROJECT="$PWD"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$PROJECT"

pid_file=logs/06_dss_dmr_minCG_sensitivity.pid
if [ -s "$pid_file" ]; then
  pid=$(cat "$pid_file")
  while ps -p "$pid" >/dev/null 2>&1; do
    echo "[$(date '+%F %T')] waiting for DMR pid=$pid"
    tail -n 5 logs/06_dss_dmr_minCG_sensitivity.log || true
    sleep 60
  done
fi

if ! grep -q "DONE" logs/06_dss_dmr_minCG_sensitivity.log; then
  echo "ERROR: DMR script did not finish cleanly" >&2
  tail -n 50 logs/06_dss_dmr_minCG_sensitivity.log >&2
  exit 1
fi

python3 "${SCRIPT_DIR}/07_annotate_dss_dmrs.py" > logs/07_annotate_dss_dmrs.log 2>&1
