#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 2 ]]; then
  echo "Usage: bash 00b_fastqc_single.sh READ1.fastq.gz READ2.fastq.gz" >&2
  exit 2
fi
mkdir -p 00_raw_qc logs
fastqc -t 2 -o 00_raw_qc "$1" "$2"
