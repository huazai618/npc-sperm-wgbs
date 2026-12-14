#!/usr/bin/env bash
set -euo pipefail


REF_DIR="$PWD/reference/hg19_bismark"
THREADS_BISMARK=4
THREADS_EXTRACT=4
BISMARK_DIR=02_bismark_nondirectional
METH_DIR=03_methylation_nondirectional
REPORT_DIR=04_reports_nondirectional
LOG_DIR=logs

mkdir -p "$BISMARK_DIR" "$METH_DIR" "$REPORT_DIR" "$LOG_DIR"

log() { echo "[$(date '+%F %T')] $*"; }
need_tool() { command -v "$1" >/dev/null 2>&1 || { echo "ERROR: missing tool: $1" >&2; exit 1; }; }

need_tool bismark
need_tool deduplicate_bismark
need_tool bismark_methylation_extractor
need_tool bismark2summary
need_tool multiqc

shopt -s nullglob
r1_files=(01_trimmed/*R1_val_1.fq.gz)
if [ ${#r1_files[@]} -eq 0 ]; then
  echo "ERROR: no trimmed R1 files found in 01_trimmed" >&2
  exit 1
fi

for tr1 in "${r1_files[@]}"; do
  tr2=${tr1/R1_val_1/R2_val_2}
  if [ ! -s "$tr2" ]; then
    echo "ERROR: missing paired R2 for $tr1" >&2
    exit 1
  fi

  sample=$(basename "$tr1" .R1_val_1.fq.gz)
  bam="$BISMARK_DIR/${sample}.R1_val_1_bismark_bt2_pe.bam"
  dedup_bam="$BISMARK_DIR/${sample}.R1_val_1_bismark_bt2_pe.deduplicated.bam"
  cov="$METH_DIR/${sample}.R1_val_1_bismark_bt2_pe.deduplicated.bismark.cov.gz"

  log "START sample=$sample"

  if [ ! -s "$bam" ] && [ ! -s "$dedup_bam" ]; then
    log "Bismark non-directional alignment: $sample"
    bismark --genome "$REF_DIR" --bowtie2 --non_directional -p "$THREADS_BISMARK" -1 "$tr1" -2 "$tr2" -o "$BISMARK_DIR"
  else
    log "SKIP alignment exists: $sample"
  fi

  if [ ! -s "$dedup_bam" ]; then
    if [ ! -s "$bam" ]; then
      echo "ERROR: BAM not found for $sample: $bam" >&2
      exit 1
    fi
    log "Deduplicate: $sample"
    deduplicate_bismark --paired --bam "$bam" --output_dir "$BISMARK_DIR"
  else
    log "SKIP dedup exists: $sample"
  fi

  if [ ! -s "$cov" ]; then
    if [ ! -s "$dedup_bam" ]; then
      echo "ERROR: deduplicated BAM not found for $sample: $dedup_bam" >&2
      exit 1
    fi
    log "Methylation extractor CpG only: $sample"
    bismark_methylation_extractor --paired-end --bedGraph --comprehensive --multicore "$THREADS_EXTRACT" --genome_folder "$REF_DIR" -o "$METH_DIR" "$dedup_bam"
  else
    log "SKIP methylation exists: $sample"
  fi

  log "DONE sample=$sample"
done

log "Bismark summary"
bismark2summary "$BISMARK_DIR"/*.txt "$METH_DIR"/*.txt -o "$REPORT_DIR" || true

log "MultiQC"
multiqc "$BISMARK_DIR" "$METH_DIR" 01_trimmed 00_raw_qc -o "$REPORT_DIR" -n wgbs_pipeline_nondirectional_multiqc.html --force

log "DONE all non-directional pipeline"
