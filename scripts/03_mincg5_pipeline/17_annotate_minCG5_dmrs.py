#!/usr/bin/env python3
import csv
import glob
import os
from collections import defaultdict

GTF = os.path.join(os.getcwd(), "reference", "hg19.gtf")
PROJECT = os.getcwd()
DMR_ROOT = os.path.join(PROJECT, "05_dmr_dss_nondirectional")
MINCG = 5
COMPARISONS = ["Control_vs_Before", "Control_vs_After", "Before_vs_After"]
PROMOTER_UP = 2000
PROMOTER_DOWN = 500


def parse_attrs(s):
    d = {}
    for part in s.strip().split(";"):
        part = part.strip()
        if not part or " " not in part:
            continue
        k, v = part.split(" ", 1)
        d[k] = v.strip().strip('"')
    return d


def load_genes(gtf):
    genes_by_chr = defaultdict(list)
    with open(gtf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            chrom, start, end, strand = p[0], int(p[3]), int(p[4]), p[6]
            a = parse_attrs(p[8])
            gene_id = a.get("gene_id", "")
            gene_name = a.get("gene_name", gene_id)
            gene_biotype = a.get("gene_biotype", a.get("gene_type", ""))
            tss = start if strand == "+" else end
            if strand == "+":
                ps, pe = max(1, tss - PROMOTER_UP), tss + PROMOTER_DOWN
            else:
                ps, pe = max(1, tss - PROMOTER_DOWN), tss + PROMOTER_UP
            genes_by_chr[chrom].append(
                {
                    "chr": chrom,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "gene_id": gene_id,
                    "gene_name": gene_name,
                    "gene_biotype": gene_biotype,
                    "tss": tss,
                    "promoter_start": ps,
                    "promoter_end": pe,
                }
            )
    for chrom in genes_by_chr:
        genes_by_chr[chrom].sort(key=lambda x: x["start"])
    return genes_by_chr


def overlaps(a1, a2, b1, b2):
    return a1 <= b2 and b1 <= a2


def annotate_file(path, genes_by_chr):
    out = path.replace(".tsv", ".annotated_genes.tsv")
    gene_list_out = path.replace(".tsv", ".gene_list.tsv")
    promoter_gene_list_out = path.replace(".tsv", ".promoter_gene_list.tsv")
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)
        fieldnames = reader.fieldnames or []

    extra = [
        "overlap_gene_symbols",
        "overlap_gene_ids",
        "promoter_gene_symbols",
        "promoter_gene_ids",
        "nearest_gene_symbol",
        "nearest_gene_id",
        "nearest_tss_distance",
    ]
    gene_hits = {}
    promoter_hits = {}
    annotated = []
    for row in rows:
        chrom = row.get("chr") or row.get("Chromosome") or row.get("seqnames")
        start = int(float(row.get("start") or row.get("Start") or row.get("pos", 0)))
        end = int(float(row.get("end") or row.get("End") or start))
        candidates = genes_by_chr.get(chrom, [])
        overlap = []
        promoter = []
        nearest = None
        nearest_dist = None
        center = (start + end) // 2
        for g in candidates:
            if g["start"] > end + 1000000:
                break
            if g["end"] < start - 1000000:
                continue
            if overlaps(start, end, g["start"], g["end"]):
                overlap.append(g)
            if overlaps(start, end, g["promoter_start"], g["promoter_end"]):
                promoter.append(g)
            dist = center - g["tss"]
            if nearest_dist is None or abs(dist) < abs(nearest_dist):
                nearest = g
                nearest_dist = dist
        for g in overlap:
            gene_hits[g["gene_id"]] = g
        for g in promoter:
            promoter_hits[g["gene_id"]] = g
        row["overlap_gene_symbols"] = ";".join(sorted(set(g["gene_name"] for g in overlap)))
        row["overlap_gene_ids"] = ";".join(sorted(set(g["gene_id"] for g in overlap)))
        row["promoter_gene_symbols"] = ";".join(sorted(set(g["gene_name"] for g in promoter)))
        row["promoter_gene_ids"] = ";".join(sorted(set(g["gene_id"] for g in promoter)))
        row["nearest_gene_symbol"] = nearest["gene_name"] if nearest else ""
        row["nearest_gene_id"] = nearest["gene_id"] if nearest else ""
        row["nearest_tss_distance"] = nearest_dist if nearest is not None else ""
        annotated.append(row)

    with open(out, "w", newline="") as f:
        writer = csv.DictWriter(
            f, delimiter="\t", fieldnames=fieldnames + extra, extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(annotated)

    def write_gene_list(outfile, hits):
        with open(outfile, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["gene_id", "gene_name", "gene_biotype", "chr", "start", "end", "strand"])
            for gid, g in sorted(hits.items(), key=lambda kv: (kv[1]["gene_name"], kv[0])):
                w.writerow([gid, g["gene_name"], g["gene_biotype"], g["chr"], g["start"], g["end"], g["strand"]])

    write_gene_list(gene_list_out, gene_hits)
    write_gene_list(promoter_gene_list_out, promoter_hits)
    return out, len(rows), len(gene_hits), len(promoter_hits)


def main():
    genes = load_genes(GTF)
    dmr_files = [
        os.path.join(
            DMR_ROOT,
            f"{comp}_minCG{MINCG}",
            f"{comp}_DMR_minCG{MINCG}.tsv",
        )
        for comp in COMPARISONS
    ]
    missing = [path for path in dmr_files if not os.path.exists(path)]
    if missing:
        raise FileNotFoundError("Missing minCG5 DMR files: " + ", ".join(missing))
    summary = []
    for path in dmr_files:
        out, n_dmr, n_gene, n_prom = annotate_file(path, genes)
        summary.append((path, out, n_dmr, n_gene, n_prom))
        print(path, "DMR", n_dmr, "genes", n_gene, "promoter_genes", n_prom, flush=True)
    with open(os.path.join(DMR_ROOT, "dmr_annotation_minCG5_summary.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["dmr_file", "annotated_file", "n_dmr", "n_overlap_genes", "n_promoter_genes"])
        w.writerows(summary)


if __name__ == "__main__":
    main()
