#!/usr/bin/env python3
import csv
import gzip
import glob
import os
from collections import defaultdict, Counter

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT = os.getcwd()
IMPRINT_DIR = os.path.join(PROJECT, "reference", "imprints")
ROOT = os.path.join(PROJECT, "05_dmr_dss_nondirectional")
MAIN = os.path.join(ROOT, "minCG5_main_analysis")
OUT = os.path.join(MAIN, "imprinted_gene_analysis")

BED_SETS = {
    "imprinted_genes": os.path.join(IMPRINT_DIR, "imprinted_genes_hg19.bed"),
    "imprinted_promoters": os.path.join(IMPRINT_DIR, "imprinted_promoters_hg19.bed"),
    "classic_clusters": os.path.join(IMPRINT_DIR, "classic_imprinted_clusters_hg19.bed"),
    "classic_cluster_genes": os.path.join(IMPRINT_DIR, "classic_imprinted_clusters_with_genes_hg19.bed"),
}

COMPARISONS = ["Before_vs_After", "Control_vs_Before", "Control_vs_After"]
GROUP_ORDER = ["Control", "Before chemotherapy", "After chemotherapy"]
GROUP_COLORS = {
    "Control": "#2f6f9f",
    "Before chemotherapy": "#d08b20",
    "After chemotherapy": "#4f9d5d",
}


def norm_chr(chrom):
    chrom = str(chrom)
    return chrom if chrom.startswith("chr") else "chr" + chrom


def load_bed(path):
    rows = []
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            name = p[3] if len(p) > 3 else f"{p[0]}:{p[1]}-{p[2]}"
            strand = p[5] if len(p) > 5 else "."
            rows.append(
                {
                    "chr": norm_chr(p[0]),
                    "start0": int(p[1]),
                    "end": int(p[2]),
                    "start": int(p[1]) + 1,
                    "name": name,
                    "strand": strand,
                }
            )
    by_chr = defaultdict(list)
    for r in rows:
        by_chr[r["chr"]].append(r)
    for chrom in by_chr:
        by_chr[chrom].sort(key=lambda x: x["start"])
    return rows, by_chr


def overlaps(a1, a2, b1, b2):
    return a1 <= b2 and b1 <= a2


def find_overlaps(chrom, start, end, by_chr):
    hits = []
    for r in by_chr.get(norm_chr(chrom), []):
        if r["start"] > end:
            break
        if r["end"] < start:
            continue
        if overlaps(start, end, r["start"], r["end"]):
            hits.append(r)
    return hits


def dmr_file(comp):
    return os.path.join(ROOT, f"{comp}_minCG5", f"{comp}_DMR_minCG5.tsv")


def load_dmrs(comp):
    df = pd.read_csv(dmr_file(comp), sep="\t")
    df["comparison"] = comp
    df["chr"] = df["chr"].map(norm_chr)
    df["abs_diff"] = df["diff.Methy"].abs()
    if comp == "Before_vs_After":
        df["direction_interpreted"] = np.where(df["diff.Methy"] > 0, "higher_before_lower_after", "lower_before_higher_after")
    elif comp == "Control_vs_Before":
        df["direction_interpreted"] = np.where(df["diff.Methy"] > 0, "higher_control_lower_before", "lower_control_higher_before")
    else:
        df["direction_interpreted"] = np.where(df["diff.Methy"] > 0, "higher_control_lower_after", "lower_control_higher_after")
    return df


def annotate_dmr_overlap():
    bed_data = {k: load_bed(v) for k, v in BED_SETS.items()}
    summary_rows = []
    all_hit_rows = []
    for comp in COMPARISONS:
        df = load_dmrs(comp)
        comp_dir = os.path.join(OUT, comp)
        os.makedirs(comp_dir, exist_ok=True)
        for set_name, (bed_rows, by_chr) in bed_data.items():
            hit_rows = []
            hit_dmr_ids = set()
            hit_names = set()
            direction_counter = Counter()
            for idx, r in df.iterrows():
                hits = find_overlaps(r["chr"], int(r["start"]), int(r["end"]), by_chr)
                if not hits:
                    continue
                hit_dmr_ids.add(idx)
                direction_counter[r["direction_interpreted"]] += 1
                for h in hits:
                    hit_names.add(h["name"])
                    hit_rows.append(
                        {
                            "comparison": comp,
                            "set": set_name,
                            "dmr_chr": r["chr"],
                            "dmr_start": int(r["start"]),
                            "dmr_end": int(r["end"]),
                            "nCG": int(r["nCG"]),
                            "meanMethy1": r["meanMethy1"],
                            "meanMethy2": r["meanMethy2"],
                            "diff.Methy": r["diff.Methy"],
                            "abs_diff": r["abs_diff"],
                            "areaStat": r["areaStat"],
                            "direction": r["direction_interpreted"],
                            "feature_chr": h["chr"],
                            "feature_start": h["start"],
                            "feature_end": h["end"],
                            "feature_name": h["name"],
                            "feature_strand": h["strand"],
                        }
                    )
            out_hits = os.path.join(comp_dir, f"{comp}.{set_name}.DMR_overlaps.tsv")
            pd.DataFrame(hit_rows).to_csv(out_hits, sep="\t", index=False)
            if hit_rows:
                top = pd.DataFrame(hit_rows).sort_values("abs_diff", ascending=False).head(100)
                top.to_csv(os.path.join(comp_dir, f"{comp}.{set_name}.top100_by_absdiff.tsv"), sep="\t", index=False)
            summary_rows.append(
                {
                    "comparison": comp,
                    "set": set_name,
                    "n_DMR_total": len(df),
                    "n_DMR_overlap": len(hit_dmr_ids),
                    "pct_DMR_overlap": 100 * len(hit_dmr_ids) / len(df) if len(df) else 0,
                    "n_features_overlap": len(hit_names),
                    "n_hit_rows": len(hit_rows),
                    "direction_counts": ";".join(f"{k}:{v}" for k, v in sorted(direction_counter.items())),
                    "overlap_file": out_hits,
                }
            )
            all_hit_rows.extend(hit_rows)
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(os.path.join(OUT, "minCG5_imprinted_DMR_overlap_summary.tsv"), sep="\t", index=False)
    pd.DataFrame(all_hit_rows).to_csv(os.path.join(OUT, "all_minCG5_imprinted_DMR_overlaps.tsv"), sep="\t", index=False)
    plot_overlap_summary(summary)


def plot_overlap_summary(summary):
    for metric, ylabel, suffix in [
        ("n_DMR_overlap", "DMR count overlapping feature set", "count"),
        ("pct_DMR_overlap", "DMRs overlapping feature set (%)", "percent"),
    ]:
        pivot = summary.pivot(index="set", columns="comparison", values=metric).loc[list(BED_SETS.keys())]
        fig, ax = plt.subplots(figsize=(8.5, 4.8))
        pivot.plot(kind="bar", ax=ax, width=0.78)
        ax.set_xlabel("")
        ax.set_ylabel(ylabel)
        ax.set_title(f"Imprinted region overlap of minCG=5 DMRs ({suffix})")
        ax.tick_params(axis="x", rotation=25)
        ax.legend(frameon=False, fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(OUT, f"minCG5_imprinted_DMR_overlap_{suffix}.png"), dpi=220)
        fig.savefig(os.path.join(OUT, f"minCG5_imprinted_DMR_overlap_{suffix}.pdf"))
        plt.close(fig)


def sample_from_cov(path, meta):
    base = os.path.basename(path)
    for _, row in meta.iterrows():
        stem = row["R1"].replace(".R1.fastq.gz", "")
        if base.startswith(stem):
            return row["sample_id"]
    raise ValueError(path)


def aggregate_region_methylation():
    meta = pd.read_csv(os.path.join(PROJECT, "sample_metadata.tsv"), sep="\t")
    selected_sets = {
        "imprinted_genes": load_bed(BED_SETS["imprinted_genes"])[0],
        "imprinted_promoters": load_bed(BED_SETS["imprinted_promoters"])[0],
        "classic_clusters": load_bed(BED_SETS["classic_clusters"])[0],
    }
    region_rows = []
    for set_name, rows in selected_sets.items():
        for r in rows:
            region_rows.append({"set": set_name, **r})
    regions_by_chr = defaultdict(list)
    for i, r in enumerate(region_rows):
        regions_by_chr[r["chr"]].append((r["start"], r["end"], i))
    for chrom in regions_by_chr:
        regions_by_chr[chrom].sort()
    cov_files = sorted(glob.glob(os.path.join(PROJECT, "03_methylation_nondirectional", "*.bismark.cov.gz")))
    out_rows = []
    for cov in cov_files:
        sample = sample_from_cov(cov, meta)
        print("Aggregating imprinted methylation", sample, flush=True)
        meth = np.zeros(len(region_rows), dtype=np.int64)
        total = np.zeros(len(region_rows), dtype=np.int64)
        with gzip.open(cov, "rt") as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    continue
                chrom = norm_chr(p[0])
                if chrom not in regions_by_chr:
                    continue
                pos = int(p[1])
                m = int(float(p[4]))
                u = int(float(p[5]))
                for s, e, idx in regions_by_chr[chrom]:
                    if s > pos:
                        break
                    if e < pos:
                        continue
                    meth[idx] += m
                    total[idx] += m + u
        for i, r in enumerate(region_rows):
            out_rows.append(
                {
                    "sample_id": sample,
                    "set": r["set"],
                    "name": r["name"],
                    "chr": r["chr"],
                    "start": r["start"],
                    "end": r["end"],
                    "strand": r["strand"],
                    "meth": int(meth[i]),
                    "total": int(total[i]),
                    "meth_ratio": meth[i] / total[i] if total[i] > 0 else np.nan,
                }
            )
    methyl = pd.DataFrame(out_rows)
    methyl = methyl.merge(meta[["sample_id", "subject_id", "group", "pair_type"]], on="sample_id", how="left")
    methyl.to_csv(os.path.join(OUT, "imprinted_region_sample_methylation.tsv"), sep="\t", index=False)
    group = (
        methyl.dropna(subset=["meth_ratio"])
        .groupby(["set", "name", "group"])
        .agg(mean_meth=("meth_ratio", "mean"), median_meth=("meth_ratio", "median"), n_samples=("sample_id", "nunique"), total_cov=("total", "sum"))
        .reset_index()
    )
    group.to_csv(os.path.join(OUT, "imprinted_region_group_methylation_summary.tsv"), sep="\t", index=False)
    plot_region_set_summary(methyl)


def plot_region_set_summary(methyl):
    set_summary = (
        methyl.dropna(subset=["meth_ratio"])
        .groupby(["set", "sample_id", "group"])
        .agg(mean_meth=("meth_ratio", "mean"))
        .reset_index()
    )
    set_summary.to_csv(os.path.join(OUT, "imprinted_set_sample_mean_methylation.tsv"), sep="\t", index=False)
    for set_name in set_summary["set"].unique():
        df = set_summary[set_summary["set"] == set_name]
        fig, ax = plt.subplots(figsize=(6.2, 4.2))
        data = [df[df["group"] == g]["mean_meth"].dropna().values * 100 for g in GROUP_ORDER]
        bp = ax.boxplot(data, labels=["Control", "Before", "After"], patch_artist=True, showfliers=False)
        for patch, g in zip(bp["boxes"], GROUP_ORDER):
            patch.set_facecolor(GROUP_COLORS[g])
            patch.set_alpha(0.55)
        for i, g in enumerate(GROUP_ORDER, 1):
            vals = data[i - 1]
            ax.scatter(np.repeat(i, len(vals)) + np.linspace(-0.08, 0.08, len(vals)), vals, color=GROUP_COLORS[g], edgecolor="black", linewidth=0.4, zorder=3)
        ax.set_ylabel("Mean methylation (%)")
        ax.set_title(f"{set_name} methylation across samples")
        fig.tight_layout()
        fig.savefig(os.path.join(OUT, f"{set_name}.sample_mean_methylation.png"), dpi=220)
        fig.savefig(os.path.join(OUT, f"{set_name}.sample_mean_methylation.pdf"))
        plt.close(fig)


def main():
    os.makedirs(OUT, exist_ok=True)
    annotate_dmr_overlap()
    aggregate_region_methylation()
    print("DONE", OUT)


if __name__ == "__main__":
    main()
