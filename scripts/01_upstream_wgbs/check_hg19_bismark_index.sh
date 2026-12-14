#!/usr/bin/env bash
set -euo pipefail
REF_DIR="$PWD/reference/hg19_bismark"
LOG="$PWD/logs/01_prepare_hg19_bismark.log"
PID_FILE="$PWD/logs/01_prepare_hg19_bismark.pid"
if [ -s "$PID_FILE" ] && ps -p "$(cat "$PID_FILE")" >/dev/null 2>&1; then
  echo "RUNNING pid=$(cat "$PID_FILE") elapsed=$(ps -p "$(cat "$PID_FILE")" -o etime= | tr -d " ")"
else
  if grep -q "Bismark Genome Preparation is complete" "$LOG" 2>/dev/null || find "$REF_DIR/Bisulfite_Genome" -name "*.bt2" | grep -q .; then
    echo "DONE"
  else
    echo "FAILED_OR_STOPPED"
    tail -n 80 "$LOG" 2>/dev/null || true
  fi
fi
find "$REF_DIR/Bisulfite_Genome" -maxdepth 3 -type f 2>/dev/null | wc -l
find "$REF_DIR/Bisulfite_Genome" -name "*.bt2" 2>/dev/null | wc -l
du -sh "$REF_DIR/Bisulfite_Genome" 2>/dev/null || true
