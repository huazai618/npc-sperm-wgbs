#!/usr/bin/env python3
import csv
import glob
import os
from collections import defaultdict, Counter

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

GTF = os.path.join(os.getcwd(), "reference", "hg19.gtf")
PROJECT = os.getcwd()
os.chdir(PROJECT)
ROOT = "05_dmr_dss_nondirectional"
OUT = os.path.join(ROOT, "minCG5_main_analysis", "genomic_feature_distribution")
PROMOTER_UP = 2000
PROMOTER_DOWN = 500
DOWNSTREAM = 2000


def parse_attrs(s):
    d = {}
    for part in s.strip().split(";"):
        part = part.strip()
        if not part or " " not in part:
            continue
        k, v = part.split(" ", 1)
        d[k] = v.strip().strip('"')
    return d


def overlaps(a1, a2, b1, b2):
    return a1 <= b2 and b1 <= a2


def load_features():
    genes = defaultdict(list)
    exons = defaultdict(list)
    utr5 = defaultdict(list)
    utr3 = defaultdict(list)
    with open(GTF) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            chrom, feature, start, end, strand = p[0], p[2], int(p[3]), int(p[4]), p[6]
            attrs = parse_attrs(p[8])
            gid = attrs.get("gene_id", "")
            gname = attrs.get("gene_name", gid)
            rec = (start, end, strand, gid, gname)
            if feature == "gene":
                genes[chrom].append(rec)
            elif feature == "exon":
                exons[chrom].append(rec)
            elif feature in ("five_prime_utr", "5UTR", "5'UTR"):
                utr5[chrom].append(rec)
            elif feature in ("three_prime_utr", "3UTR", "3'UTR"):
                utr3[chrom].append(rec)
    for d in (genes, exons, utr5, utr3):
        for chrom in d:
            d[chrom].sort()
    return genes, exons, utr5, utr3


def promoter_interval(g):
    start, end, strand, gid, gname = g
    tss = start if strand == "+" else end
    if strand == "+":
        return max(1, tss - PROMOTER_UP), tss + PROMOTER_DOWN
    return max(1, tss - PROMOTER_DOWN), tss + PROMOTER_UP


def downstream_interval(g):
    start, end, strand, gid, gname = g
    if strand == "+":
        return end + 1, end + DOWNSTREAM
    return max(1, start - DOWNSTREAM), max(1, start - 1)


def any_overlap(records, start, end):
    for r in records:
        if r[0] > end:
            break
        if r[1] < start:
            continue
        if overlaps(start, end, r[0], r[1]):
            return True
    return False


def classify(chrom, start, end, genes, exons, utr5, utr3):
    glist = genes.get(chrom, [])
    if any(overlaps(start, end, *promoter_interval(g)) for g in glist):
        return "Promoter"
    if any_overlap(utr5.get(chrom, []), start, end):
        return "5' UTR"
    if any_overlap(utr3.get(chrom, []), start, end):
        return "3' UTR"
    if any_overlap(exons.get(chrom, []), start, end):
        return "Exon"
    if any(overlaps(start, end, g[0], g[1]) for g in glist):
        return "Intron"
    if any(overlaps(start, end, *downstream_interval(g)) for g in glist):
        return "Downstream"
    return "Intergenic"


def plot_distribution(summary, comp):
    order = ["Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Intergenic"]
    df = pd.DataFrame(summary)
    df["feature"] = pd.Categorical(df["feature"], categories=order, ordered=True)
    df = df.sort_values("feature")
    colors = {
        "Promoter": "#3489a8",
        "5' UTR": "#55b6b2",
        "3' UTR": "#9ed9cf",
        "Exon": "#f39a08",
        "Intron": "#e9ad32",
        "Downstream": "#cfcfcf",
        "Intergenic": "#808080",
    }
    fig, ax = plt.subplots(figsize=(9, 4.8))
    y = range(len(df))
    ax.barh(y, df["percent"], color=[colors[x] for x in df["feature"]], edgecolor="black", linewidth=0.5)
    ax.set_yticks(list(y))
    ax.set_yticklabels(df["feature"])
    ax.invert_yaxis()
    ax.set_xlabel("DMRs (%)")
    ax.set_title(f"{comp} DMR genomic feature distribution (minCG=5)")
    for i, val in enumerate(df["percent"]):
        ax.text(val + 0.5, i, f"{val:.1f}%", va="center", fontsize=9)
    ax.set_xlim(0, max(df["percent"].max() * 1.15, 5))
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"{comp}.genomic_feature_distribution.png"), dpi=220)
    fig.savefig(os.path.join(OUT, f"{comp}.genomic_feature_distribution.pdf"))
    plt.close(fig)


def main():
    os.makedirs(OUT, exist_ok=True)
    genes, exons, utr5, utr3 = load_features()
    all_rows = []
    for path in sorted(glob.glob(os.path.join(ROOT, "*_minCG5", "*_DMR_minCG5.tsv"))):
        comp = os.path.basename(os.path.dirname(path)).replace("_minCG5", "")
        rows = []
        counts = Counter()
        with open(path, newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for r in reader:
                chrom = r["chr"]
                start = int(float(r["start"]))
                end = int(float(r["end"]))
                feature = classify(chrom, start, end, genes, exons, utr5, utr3)
                r["genomic_feature"] = feature
                rows.append(r)
                counts[feature] += 1
        total = sum(counts.values())
        annotated_path = os.path.join(OUT, f"{comp}.minCG5.with_genomic_feature.tsv")
        with open(annotated_path, "w", newline="") as f:
            fieldnames = list(rows[0].keys()) if rows else []
            writer = csv.DictWriter(f, delimiter="\t", fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)
        summary = []
        for feature in ["Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Intergenic"]:
            n = counts.get(feature, 0)
            summary.append({"comparison": comp, "feature": feature, "n_DMR": n, "percent": 100 * n / total if total else 0})
            all_rows.append(summary[-1])
        pd.DataFrame(summary).to_csv(os.path.join(OUT, f"{comp}.genomic_feature_distribution.tsv"), sep="\t", index=False)
        plot_distribution(summary, comp)
        print(comp, total, dict(counts), flush=True)
    pd.DataFrame(all_rows).to_csv(os.path.join(OUT, "all_comparisons.genomic_feature_distribution.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    main()
