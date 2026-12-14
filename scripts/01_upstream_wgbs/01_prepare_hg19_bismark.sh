#!/usr/bin/env bash
set -euo pipefail
SRC_FA="$PWD/reference/hg19.fa"
REF_DIR="$PWD/reference/hg19_bismark"
BISMARK=bismark_genome_preparation
mkdir -p "$REF_DIR"
cd "$REF_DIR"
if [ ! -s hg19.fa ]; then
  ln -s "$SRC_FA" hg19.fa
fi
"$BISMARK" --bowtie2 "$REF_DIR"
