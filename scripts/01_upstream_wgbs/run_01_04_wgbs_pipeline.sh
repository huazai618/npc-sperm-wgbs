#!/usr/bin/env bash
set -euo pipefail
# Historical directional branch. For the study alignment use run_02_04_bismark_nondirectional.sh.

ts() {
  date '+%F %T'
}

THREADS_FASTQC=${THREADS_FASTQC:-8}
THREADS_TRIM=${THREADS_TRIM:-8}
THREADS_BISMARK=${THREADS_BISMARK:-16}
REF_DIR="$PWD/reference/hg19_bismark"
META=sample_metadata.tsv

mkdir -p 00_raw_qc 01_trimmed 02_bismark 03_methylation 04_reports logs

need_tool() {
  command -v "$1" >/dev/null 2>&1 || { echo "ERROR: missing tool: $1" >&2; exit 127; }
}

need_tool fastqc
need_tool trim_galore
need_tool cutadapt
need_tool bismark
need_tool deduplicate_bismark
need_tool bismark_methylation_extractor
need_tool bismark2summary

if command -v multiqc >/dev/null 2>&1; then
  HAVE_MULTIQC=1
else
  HAVE_MULTIQC=0
fi

if [ ! -d "$REF_DIR/Bisulfite_Genome/CT_conversion" ] || [ ! -d "$REF_DIR/Bisulfite_Genome/GA_conversion" ]; then
  echo "ERROR: Bismark index not found under $REF_DIR" >&2
  exit 2
fi

echo "[$(ts)] STEP 1: FastQC raw"
expected_fastq=$(find . -maxdepth 1 -name "*.fastq.gz" | wc -l)
existing_fastqc=$(find 00_raw_qc -maxdepth 1 -name "*_fastqc.zip" | wc -l)
if [ "$existing_fastqc" -ge "$expected_fastq" ]; then
  echo "[$(ts)] Skip FastQC: $existing_fastqc/$expected_fastq reports already exist"
else
  fastqc -t "$THREADS_FASTQC" -o 00_raw_qc *.fastq.gz
fi
if [ "$HAVE_MULTIQC" = 1 ]; then
  multiqc 00_raw_qc -o 04_reports -n raw_fastqc_multiqc.html || true
fi

echo "[$(ts)] STEP 2: Trim Galore"
while IFS=$'\t' read -r sample subject group pair_type r1 r2; do
  [ "$sample" = sample_id ] && continue
  out1="01_trimmed/${r1%.fastq.gz}_val_1.fq.gz"
  out2="01_trimmed/${r2%.fastq.gz}_val_2.fq.gz"
  if [ -s "$out1" ] && [ -s "$out2" ]; then
    echo "[$(ts)] Skip trim: $sample"
  else
    echo "[$(ts)] Trim: $sample"
    trim_galore --paired --quality 20 --phred33 --gzip --cores "$THREADS_TRIM" -o 01_trimmed "$r1" "$r2"
  fi
done < "$META"
if [ "$HAVE_MULTIQC" = 1 ]; then
  multiqc 01_trimmed -o 04_reports -n trim_galore_multiqc.html || true
fi

echo "[$(ts)] STEP 3-4: Bismark align, deduplicate, methylation extraction"
while IFS=$'\t' read -r sample subject group pair_type r1 r2; do
  [ "$sample" = sample_id ] && continue
  tr1="01_trimmed/${r1%.fastq.gz}_val_1.fq.gz"
  tr2="01_trimmed/${r2%.fastq.gz}_val_2.fq.gz"
  dedup_bam="02_bismark/${r1%.fastq.gz}_val_1_bismark_bt2_pe.deduplicated.bam"
  if [ -s "$dedup_bam" ]; then
    echo "[$(ts)] Skip existing deduplicated BAM: $sample"
  else
    echo "[$(ts)] Bismark align: $sample"
    bismark --genome "$REF_DIR" --bowtie2 -p "$THREADS_BISMARK" -1 "$tr1" -2 "$tr2" -o 02_bismark
    bam="02_bismark/${r1%.fastq.gz}_val_1_bismark_bt2_pe.bam"
    echo "[$(ts)] Deduplicate: $sample"
    deduplicate_bismark --paired --bam "$bam" --output_dir 02_bismark
  fi
  dedup_bam="02_bismark/${r1%.fastq.gz}_val_1_bismark_bt2_pe.deduplicated.bam"
  echo "[$(ts)] Methylation extractor: $sample"
  bismark_methylation_extractor --paired-end --bedGraph --comprehensive --CX_context --genome_folder "$REF_DIR" -o 03_methylation "$dedup_bam"
done < "$META"

bismark2summary 02_bismark/*.txt 03_methylation/*.txt -o 04_reports || true
if [ "$HAVE_MULTIQC" = 1 ]; then
  multiqc . -o 04_reports -n wgbs_pipeline_multiqc.html || true
fi

echo "[$(ts)] DONE"
