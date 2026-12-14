#!/usr/bin/env python3
import argparse
import gzip
import glob
import os
from collections import defaultdict

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

PROJECT = os.getcwd()
os.chdir(PROJECT)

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

COMPARISONS = ["Before_vs_After", "Control_vs_Before", "Control_vs_After"]


def load_metadata(path):
    return pd.read_csv(path, sep="\t")


def sample_from_cov(path, meta):
    base = os.path.basename(path)
    for _, row in meta.iterrows():
        stem = row["R1"].replace(".R1.fastq.gz", "")
        if base.startswith(stem):
            return row["sample_id"]
    raise ValueError(f"Cannot map coverage file to sample_id: {base}")


def load_dmr_file(path, label):
    df = pd.read_csv(path, sep="\t")
    required = {"chr", "start", "end"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"{path} missing columns: {missing}")
    out = df.copy()
    out["region_id"] = (
        label + "|" + out["chr"].astype(str) + ":" +
        out["start"].astype(int).astype(str) + "-" +
        out["end"].astype(int).astype(str)
    )
    out["source_comparison"] = label
    return out


def load_dmr_sets(base_dir):
    sets = {}
    for comp in COMPARISONS:
        path = os.path.join(base_dir, comp, f"{comp}.minCG5.annotated.cleaned.tsv")
        sets[comp] = load_dmr_file(path, comp)

    merged = pd.concat(sets.values(), ignore_index=True)
    merged = merged.drop_duplicates(subset=["chr", "start", "end"]).copy()
    merged["source_comparison"] = "Union_minCG5_DMRs"
    merged["region_id"] = (
        "Union_minCG5_DMRs|" + merged["chr"].astype(str) + ":" +
        merged["start"].astype(int).astype(str) + "-" +
        merged["end"].astype(int).astype(str)
    )
    sets["Union_minCG5_DMRs"] = merged
    return sets


def build_intervals(dmrs):
    intervals = defaultdict(list)
    for idx, row in dmrs.reset_index(drop=True).iterrows():
        intervals[str(row["chr"])].append((int(row["start"]), int(row["end"]), idx))
    for chrom in intervals:
        intervals[chrom].sort()
    return intervals


def aggregate_sample_to_dmrs(cov_path, dmrs):
    intervals = build_intervals(dmrs)
    meth = np.zeros(len(dmrs), dtype=np.float64)
    total = np.zeros(len(dmrs), dtype=np.float64)
    active = defaultdict(list)
    pointer = defaultdict(int)

    with gzip.open(cov_path, "rt") as fh:
        for line in fh:
            if not line.strip():
                continue
            chrom, start, _end, _pct, m, u = line.rstrip("\n").split("\t")[:6]
            if chrom not in intervals:
                continue
            pos = int(start)
            m = int(float(m))
            u = int(float(u))
            cov = m + u
            if cov <= 0:
                continue

            ivals = intervals[chrom]
            p = pointer[chrom]
            while p < len(ivals) and ivals[p][0] <= pos:
                active[chrom].append(ivals[p])
                p += 1
            pointer[chrom] = p

            kept = []
            for s, e, idx in active[chrom]:
                if e < pos:
                    continue
                kept.append((s, e, idx))
                if s <= pos <= e:
                    meth[idx] += m
                    total[idx] += cov
            active[chrom] = kept
    return meth, total


def make_pca(dmrs, cov_files, meta, outdir, label, min_region_cov, min_samples):
    os.makedirs(outdir, exist_ok=True)
    samples = meta["sample_id"].tolist()
    methyl = pd.DataFrame(index=dmrs["region_id"], columns=samples, dtype=float)
    coverage = pd.DataFrame(index=dmrs["region_id"], columns=samples, dtype=float)

    for cov_path in cov_files:
        sample = sample_from_cov(cov_path, meta)
        print(f"[{label}] aggregating {sample}", flush=True)
        m, t = aggregate_sample_to_dmrs(cov_path, dmrs)
        vals = np.full(len(dmrs), np.nan)
        ok = t >= min_region_cov
        vals[ok] = m[ok] / t[ok]
        methyl.loc[:, sample] = vals
        coverage.loc[:, sample] = t

    keep = methyl.notna().sum(axis=1) >= min_samples
    mat = methyl.loc[keep].copy()
    covmat = coverage.loc[keep].copy()
    if mat.shape[0] < 2:
        raise ValueError(f"{label}: fewer than 2 DMRs passed filters")
    mat_imp = mat.apply(lambda row: row.fillna(row.mean()), axis=1)

    x = mat_imp.T.values
    x = StandardScaler(with_mean=True, with_std=True).fit_transform(x)
    pca = PCA(n_components=2)
    coords = pca.fit_transform(x)

    meta2 = meta.set_index("sample_id").loc[samples].reset_index()
    pc_df = meta2.copy()
    pc_df["PC1"] = coords[:, 0]
    pc_df["PC2"] = coords[:, 1]
    pc_df["explained_PC1"] = pca.explained_variance_ratio_[0]
    pc_df["explained_PC2"] = pca.explained_variance_ratio_[1]
    pc_df["dmr_regions_used"] = mat.shape[0]
    pc_df["min_region_cov"] = min_region_cov
    pc_df["min_samples"] = min_samples

    prefix = os.path.join(outdir, f"{label}.minCG5_DMR_minCov{min_region_cov}_minSamples{min_samples}")
    pc_df.to_csv(prefix + ".pca_coordinates.tsv", sep="\t", index=False)
    mat.to_csv(prefix + ".methylation_matrix.tsv.gz", sep="\t", compression="gzip")
    covmat.to_csv(prefix + ".coverage_matrix.tsv.gz", sep="\t", compression="gzip")

    fig, ax = plt.subplots(figsize=(7.2, 5.6))
    for _, row in pc_df.iterrows():
        group = row["group"]
        ax.scatter(
            row["PC1"], row["PC2"], s=82,
            c=GROUP_COLORS.get(group, "#666666"),
            marker=GROUP_MARKERS.get(group, "o"),
            edgecolor="black", linewidth=0.6,
        )
        ax.text(row["PC1"], row["PC2"], " " + row["sample_id"], fontsize=8, va="center")
    ax.axhline(0, color="#cccccc", linewidth=0.8)
    ax.axvline(0, color="#cccccc", linewidth=0.8)
    ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0] * 100:.1f}%)")
    ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1] * 100:.1f}%)")
    ax.set_title(f"{label} minCG=5 DMR methylation PCA (n={mat.shape[0]})")
    handles = [
        plt.Line2D(
            [0], [0], marker=GROUP_MARKERS.get(g, "o"), color="w", label=g,
            markerfacecolor=c, markeredgecolor="black", markersize=8,
        )
        for g, c in GROUP_COLORS.items()
    ]
    ax.legend(handles=handles, loc="best", frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(prefix + ".pca.png", dpi=220)
    fig.savefig(prefix + ".pca.pdf")
    plt.close(fig)

    return {
        "dmr_set": label,
        "input_dmrs": len(dmrs),
        "dmrs_used": mat.shape[0],
        "min_region_cov": min_region_cov,
        "min_samples": min_samples,
        "PC1_explained": pca.explained_variance_ratio_[0],
        "PC2_explained": pca.explained_variance_ratio_[1],
        "prefix": prefix,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dmr-base", default="05_dmr_dss_nondirectional/minCG5_main_analysis")
    ap.add_argument("--cov-glob", default="03_methylation_nondirectional/*.bismark.cov.gz")
    ap.add_argument("--metadata", default="sample_metadata.tsv")
    ap.add_argument("--outdir", default="05_dmr_dss_nondirectional/minCG5_main_analysis/dmr_pca")
    ap.add_argument("--min-region-cov", type=int, default=3)
    ap.add_argument("--min-samples", type=int, default=8)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    meta = load_metadata(args.metadata)
    cov_files = sorted(glob.glob(args.cov_glob))
    if not cov_files:
        raise ValueError(f"No cov files matched {args.cov_glob}")

    dmr_sets = load_dmr_sets(args.dmr_base)
    summaries = []
    for label, dmrs in dmr_sets.items():
        summaries.append(
            make_pca(dmrs, cov_files, meta, args.outdir, label, args.min_region_cov, args.min_samples)
        )
    pd.DataFrame(summaries).to_csv(
        os.path.join(args.outdir, "minCG5_DMR_PCA_summary.tsv"),
        sep="\t", index=False,
    )
    print("DONE", args.outdir, flush=True)


if __name__ == "__main__":
    main()
