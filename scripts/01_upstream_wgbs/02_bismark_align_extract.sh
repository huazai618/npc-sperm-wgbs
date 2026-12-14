#!/usr/bin/env bash
set -euo pipefail
# Historical directional branch. For the study alignment use run_02_04_bismark_nondirectional.sh.
THREADS=${THREADS:-4}
REF_DIR="$PWD/reference/hg19_bismark"
BISMARK=bismark
DEDUP=deduplicate_bismark
EXTRACT=bismark_methylation_extractor
SUMMARY=bismark2summary
mkdir -p 02_bismark 03_methylation 04_reports logs
while IFS=$'\t' read -r sample subject group pair_type r1 r2; do
  [ "$sample" = sample_id ] && continue
  echo "[$(date +%F %T)] Bismark align: $sample, threads=$THREADS"
  "$BISMARK" --genome "$REF_DIR" --bowtie2 -p "$THREADS" -1 "$r1" -2 "$r2" -o 02_bismark
  bam="02_bismark/$(basename "$r1" .fastq.gz)_bismark_bt2_pe.bam"
  echo "[$(date +%F %T)] Deduplicate: $sample"
  "$DEDUP" --paired --bam "$bam" --output_dir 02_bismark
  dedup_bam="02_bismark/$(basename "$bam" .bam).deduplicated.bam"
  echo "[$(date +%F %T)] Extract methylation: $sample"
  "$EXTRACT" --paired-end --bedGraph --comprehensive --CX_context --genome_folder "$REF_DIR" -o 03_methylation "$dedup_bam"
done < sample_metadata.tsv
"$SUMMARY" 02_bismark/*.txt 03_methylation/*.txt -o 04_reports || true
