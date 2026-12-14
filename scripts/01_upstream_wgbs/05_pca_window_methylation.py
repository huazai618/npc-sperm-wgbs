#!/usr/bin/env python3
import gzip
import os
import re
import csv
import glob
import argparse
from collections import defaultdict

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

GROUP_COLORS = {
    "Control": "#2f6f9f",
    "Before chemotherapy": "#d08b20",
    "After chemotherapy": "#4f9d5d",
}
GROUP_MARKERS = {
    "Control": "o",
    "Before chemotherapy": "s",
    "After chemotherapy": "^",
}

def load_metadata(path):
    meta = pd.read_csv(path, sep="\t")
    return meta

def sample_from_cov(path, meta):
    base = os.path.basename(path)
    for _, row in meta.iterrows():
        stem = row["R1"].replace(".R1.fastq.gz", "")
        if base.startswith(stem):
            return row["sample_id"]
    raise ValueError(f"Cannot map coverage file to sample_id: {base}")

def aggregate_cov(path, window):
    agg = defaultdict(lambda: [0, 0])  # methylated, total
    with gzip.open(path, "rt") as f:
        for line in f:
            if not line.strip():
                continue
            chrom, start, end, pct, meth, unmeth = line.rstrip("\n").split("\t")[:6]
            if chrom == "chrM":
                continue
            pos = int(start)
            m = int(float(meth)); u = int(float(unmeth))
            cov = m + u
            if cov <= 0:
                continue
            win_start = ((pos - 1) // window) * window + 1
            win_end = win_start + window - 1
            key = f"{chrom}:{win_start}-{win_end}"
            agg[key][0] += m
            agg[key][1] += cov
    return agg

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--window", type=int, default=1000000)
    ap.add_argument("--min-total-cov", type=int, default=10)
    ap.add_argument("--min-samples", type=int, default=8)
    ap.add_argument("--outdir", default="04_reports_nondirectional/pca")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    meta = load_metadata("sample_metadata.tsv")
    cov_files = sorted(glob.glob("03_methylation_nondirectional/*.bismark.cov.gz"))
    sample_aggs = {}
    for path in cov_files:
        sample = sample_from_cov(path, meta)
        print(f"Aggregating {sample} from {path}", flush=True)
        sample_aggs[sample] = aggregate_cov(path, args.window)

    all_windows = sorted(set().union(*(a.keys() for a in sample_aggs.values())))
    samples = meta["sample_id"].tolist()
    mat = pd.DataFrame(index=all_windows, columns=samples, dtype=float)
    covmat = pd.DataFrame(index=all_windows, columns=samples, dtype=float)
    for sample in samples:
        agg = sample_aggs[sample]
        for key, (meth, total) in agg.items():
            if total >= args.min_total_cov:
                mat.at[key, sample] = meth / total
                covmat.at[key, sample] = total

    keep = mat.notna().sum(axis=1) >= args.min_samples
    mat2 = mat.loc[keep].copy()
    mat_imp = mat2.apply(lambda row: row.fillna(row.mean()), axis=1)

    X = mat_imp.T.values
    X = StandardScaler(with_mean=True, with_std=True).fit_transform(X)
    pca = PCA(n_components=2)
    coords = pca.fit_transform(X)

    meta2 = meta.set_index("sample_id").loc[samples].reset_index()
    pc_df = meta2.copy()
    pc_df["PC1"] = coords[:,0]
    pc_df["PC2"] = coords[:,1]
    pc_df["explained_PC1"] = pca.explained_variance_ratio_[0]
    pc_df["explained_PC2"] = pca.explained_variance_ratio_[1]

    prefix = os.path.join(args.outdir, f"window_{args.window//1000}kb_minCov{args.min_total_cov}_minSamples{args.min_samples}")
    pc_df.to_csv(prefix + "_pca_coordinates.tsv", sep="\t", index=False)
    mat2.to_csv(prefix + "_window_methylation_matrix.tsv.gz", sep="\t", compression="gzip")
    covmat.loc[keep].to_csv(prefix + "_window_coverage_matrix.tsv.gz", sep="\t", compression="gzip")

    fig, ax = plt.subplots(figsize=(7, 5.5))
    for _, row in pc_df.iterrows():
        group = row["group"]
        ax.scatter(row["PC1"], row["PC2"], s=80, c=GROUP_COLORS.get(group, "#666666"), marker=GROUP_MARKERS.get(group, "o"), edgecolor="black", linewidth=0.6)
        ax.text(row["PC1"], row["PC2"], " " + row["sample_id"], fontsize=8, va="center")
    ax.axhline(0, color="#cccccc", linewidth=0.8)
    ax.axvline(0, color="#cccccc", linewidth=0.8)
    ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)")
    ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)")
    ax.set_title(f"WGBS window methylation PCA ({args.window//1000} kb windows, n={mat2.shape[0]})")
    handles=[]
    for g,c in GROUP_COLORS.items():
        handles.append(plt.Line2D([0],[0], marker=GROUP_MARKERS.get(g,"o"), color="w", label=g, markerfacecolor=c, markeredgecolor="black", markersize=8))
    ax.legend(handles=handles, loc="best", frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(prefix + "_pca.png", dpi=200)
    fig.savefig(prefix + "_pca.pdf")
    print("windows_kept", mat2.shape[0])
    print("explained", pca.explained_variance_ratio_[0], pca.explained_variance_ratio_[1])
    print("outputs_prefix", prefix)

if __name__ == "__main__":
    main()
