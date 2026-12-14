# Sperm DNA methylation in nasopharyngeal carcinoma

Analysis scripts for human sperm whole-genome bisulfite sequencing (WGBS) in four healthy controls and four men with nasopharyngeal carcinoma sampled before and after treatment. The patients received cisplatin-based chemotherapy with concurrent radiotherapy. The longitudinal contrast estimates treatment-associated differences.

This repository accompanies Supplementary Tables S5 and S7. It includes 33 R, Python and Bash scripts. Sequence data, participant records, identifying sample keys, genome annotations and fitted model objects are outside the repository.

## Guide for reviewers

| Question | Code | Output or interpretation |
| --- | --- | --- |
| How were reads processed? | [Non-directional Bismark run](scripts/01_upstream_wgbs/run_02_04_bismark_nondirectional.sh) and [1-Mb PCA](scripts/01_upstream_wgbs/05_pca_window_methylation.py) | Paired-end alignment, deduplication, CpG extraction and window-level PCA |
| How were the group comparisons calculated? | [Site tests](scripts/02_legacy_dss_sensitivity/06_dss_dmr_minCG_sensitivity.R) and [region calling](scripts/03_mincg5_pipeline/16_dss_call_dmr_minCG5.R) | Three exploratory candidate DMR lists in Table S7 |
| How did the paired model account for patient identity? | [Model fit](scripts/04_pair_consistency/28_dss_paired_cisplatin_minCG5.R) and [threshold analysis](scripts/04_pair_consistency/31_paired_dmr_threshold_sensitivity_minCG5.R) | Paired candidate regions in Table S5 |
| How was consistency across patients assessed? | [Within-patient direction](scripts/04_pair_consistency/33_all_group_DMR_pair_consistency_minCG5.R) | Descriptive re-evaluation of the group-level Pre-CT vs. Post-CT regions |
| Which CpGs entered the sequence-context analysis? | [DMC selection and background matching](scripts/05_motif/05_cisplatin_DMC_sequence_preference_analysis.R) | Separate eight-specimen analysis with five matched background CpGs per selected DMC |
| How can the coverage and counts be checked? | [Coverage and DMC counts](scripts/06_verification/reviewer_qc_audit.py) and [DMR coordinate verification](scripts/06_verification/verify_candidate_DMRs.R) | Recalculation from coverage files and saved site statistics |

### Interpreting the outputs

The group-level comparisons use `DMLtest` with a 500-bp smoothing span. Candidate regions are called with `callDMR` using a nominal CpG-level threshold of 10⁻⁵, a 50-bp minimum length, at least five CpGs, a 100-bp merge distance and `pct.sig = 0.5`. No region-level FDR criterion was applied. Coordinates are 1-based and inclusive on GRCh37/hg19.

| Table S7 comparison | Candidate DMRs | Higher in first group | Higher in second group |
| --- | ---: | ---: | ---: |
| Control vs. Pre-CT | 7,196 | 3,581 | 3,615 |
| Pre-CT vs. Post-CT | 4,996 | 3,082 | 1,914 |
| Control vs. Post-CT | 7,241 | 4,158 | 3,083 |

The table includes all sequences in the regional output. Restricting the longitudinal group comparison to chromosomes 1–22, X and Y gives 4,978 regions. The sign of `diff.Methy` denotes the first group minus the second. In the public version, script 16 and the DMR verification script display these direction counts alongside the original `areaStat` sign counts. The latter summarize site test statistics and can differ from the regional mean direction. This reporting change leaves the region calls and coordinates unchanged.

The paired analysis fits `~ Treatment + Pair` and tests the Post-CT vs. Pre-CT coefficient. It calls regions separately from the paired site statistics. It identified four exploratory candidates at the nominal CpG threshold of 0.01. No paired CpG met an FDR threshold of 0.05. Script 33 examines the group-level regions separately and uses study-specific checks on the number of regions.

The motif analysis rebuilds a BSseq object using the eight longitudinal specimens and primary chromosomes. It runs `callDML(delta = 0.10, p.threshold = 0.001)`, followed by site FDR < 0.05 and an absolute methylation difference ≥ 0.10. With a nonzero delta the threshold is applied to the probability score for exceeding that difference. The motif branch yielded 39,556 DMCs. Applying the selection rule to the original group-level output yielded 41,764. The two branches use different CpG inputs.

## Running the analyses

Use a Linux environment with Bash. Run the commands from a separate local analysis directory, with `CODE` pointing to the absolute path of this repository. The scripts use the current working directory for project files and the active environment for executables and R packages. Start with a clean working directory because some stages reuse existing outputs.

- **Upstream** uses FastQC, MultiQC, Trim Galore, Cutadapt, Bismark, Bowtie 2 and SAMtools. The study reported FastQC 0.12.1, MultiQC 1.35 and Bismark 0.25.1.
- **R** uses DSS, bsseq, GenomicRanges, Biostrings, Rsamtools, rtracklayer, data.table, RANN, clusterProfiler, org.Hs.eg.db, enrichplot, ggplot2, ggseqlogo, patchwork and ragg. Gzip input with data.table may also require R.utils. The reported analysis environment included R 4.5.3, DSS 2.58.0 and bsseq 1.46.0.
- **Python 3** requires NumPy, pandas, SciPy, matplotlib and scikit-learn. KEGG enrichment uses curl and the KEGG REST service. Reference database updates may affect enrichment results.

### Input layout

Use a tab-separated `sample_metadata.tsv` with a header. The example below uses synthetic file names. Use C1 through C4 for controls and P1 through P4 for the paired subjects. The plotting code expects Q for Pre-CT and H for Post-CT. Each paired subject must have both visits. The archive uses the group strings shown here.

```text
sample_id	subject_id	group	pair_type	R1	R2
C1	C1	Control	control	C1.R1.fastq.gz	C1.R2.fastq.gz
P1Q	P1	Before chemotherapy	paired	P1Q.R1.fastq.gz	P1Q.R2.fastq.gz
P1H	P1	After chemotherapy	paired	P1H.R1.fastq.gz	P1H.R2.fastq.gz
```

For analysis from coverage, provide all 12 files in `03_methylation_nondirectional/` with the naming pattern `<stem>.R1_val_1_bismark_bt2_pe.deduplicated.bismark.cov.gz`. Each file contains chromosome, start, end, methylation percentage, methylated count and unmethylated count. The stem must match the R1 field before `.R1.fastq.gz`.

| Reference file in the analysis directory | Use |
| --- | --- |
| `reference/hg19.fa` | Source for the Bismark index preparation script |
| `reference/hg19_bismark/hg19.fa` | Alignment and reference CpG dyad coverage |
| `reference/hg19.gtf` | Ensembl gene, promoter and feature annotation |
| `reference/ucsc.hg19.fasta` and matching `.fai.gz` | Sequence-context analysis |
| `reference/imprints/` | The four hg19 BED inputs listed in [script 21](scripts/03_mincg5_pipeline/21_imprinted_minCG5_analysis.py) for the additional imprint annotation analysis |

### Starting from reads

Place the paired FASTQ files in the analysis directory. Replace the example code path. Skip this stage if coverage files are available.

```bash
export CODE=/absolute/path/to/npc-sperm-wgbs
bash "$CODE/scripts/01_upstream_wgbs/00_fastqc_raw.sh"
bash "$CODE/scripts/01_upstream_wgbs/01_prepare_hg19_bismark.sh"
mkdir -p 01_trimmed
while IFS=$'\t' read -r sample subject group pair_type r1 r2
do
  [[ "$sample" == sample_id ]] && continue
  trim_galore --paired --quality 20 --phred33 --gzip --cores 8 -o 01_trimmed "$r1" "$r2"
done < sample_metadata.tsv
bash "$CODE/scripts/01_upstream_wgbs/run_02_04_bismark_nondirectional.sh"
```

The directional alignment scripts `02_bismark_align_extract.sh`, `launch_pipeline_after_install.sh` and `run_01_04_wgbs_pipeline.sh` are retained for provenance. The study used the non-directional alignment command above.

### From coverage to the regional and paired results

```bash
export CODE=/absolute/path/to/npc-sperm-wgbs
python3 "$CODE/scripts/01_upstream_wgbs/05_pca_window_methylation.py"
Rscript "$CODE/scripts/02_legacy_dss_sensitivity/06_dss_dmr_minCG_sensitivity.R"
Rscript "$CODE/scripts/03_mincg5_pipeline/16_dss_call_dmr_minCG5.R"
Rscript "$CODE/scripts/04_pair_consistency/28_dss_paired_cisplatin_minCG5.R"
Rscript "$CODE/scripts/04_pair_consistency/31_paired_dmr_threshold_sensitivity_minCG5.R"
```

Script 06 creates the common BSseq object and group-level site tests. Its historical `*_minCG3/` directories hold the site statistics used by script 16 for the ≥5-CpG calls. Scripts 28 and 31 use the paired model and its own site statistics. For paired plots, run `32_run_paired_sensitivity_minCG5.sh` after script 28 with the GTF available.

For annotation and gene lists, run scripts 17 and 18 in order. Script 33 then evaluates all 4,996 group-level longitudinal candidates. The earlier top-region summary in script 18 has a narrower scope.

```bash
python3 "$CODE/scripts/03_mincg5_pipeline/17_annotate_minCG5_dmrs.py"
python3 "$CODE/scripts/03_mincg5_pipeline/18_analyze_minCG5_dmrs.py"
Rscript "$CODE/scripts/04_pair_consistency/33_all_group_DMR_pair_consistency_minCG5.R"
Rscript "$CODE/scripts/05_motif/05_cisplatin_DMC_sequence_preference_analysis.R"
```

With all annotation inputs available, [the full group-level wrapper](scripts/03_mincg5_pipeline/run_minCG5_complete_pipeline.sh) also runs GO, genomic annotation, imprint-related analyses and KEGG. For a standalone KEGG run, pass `5` to script 10b. Script 22 performs additional DMR-region PCA. Script 24 examines human H19 and MEST intervals. Mouse pyrosequencing and the clinical analyses fall outside this code collection.

### Verification from stored results

```bash
python3 "$CODE/scripts/06_verification/reviewer_qc_audit.py" "$PWD" "$PWD/checks/qc"
Rscript "$CODE/scripts/06_verification/verify_candidate_DMRs.R" "$PWD" "$PWD/checks/dmr"
```

The Python audit uses the 12 coverage files, the alignment FASTA, three group-level site tables and the motif site table. It combines opposite strands for the reference CpG metrics. The denominator includes uncovered dyads across chromosomes 1–22, X and Y. The R check re-calls candidate regions from stored site tests and compares their coordinates with existing minCG5 lists. These checks rely on archived inputs and do not re-fit the models.

Private paths and identifiers have been removed. This release preserves the study's analysis parameters and includes historical alternatives for transparency. The public scripts have been syntax-checked. Synthetic inputs were used to test coverage, DMC counting, group-level region calling and coordinate verification. A complete rerun requires the study inputs and the corresponding reference resources.
