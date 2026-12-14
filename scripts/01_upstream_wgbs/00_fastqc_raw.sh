#!/usr/bin/env bash
set -euo pipefail
THREADS=${THREADS:-8}
FASTQC=fastqc
mkdir -p 00_raw_qc logs
"$FASTQC" -t "$THREADS" -o 00_raw_qc *.fastq.gz
