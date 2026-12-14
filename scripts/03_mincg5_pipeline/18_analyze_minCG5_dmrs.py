#!/usr/bin/env python3
import os
import csv
import gzip
import glob
from collections import defaultdict, Counter

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT = os.getcwd()
os.chdir(PROJECT)
ROOT = "05_dmr_dss_nondirectional"
MINCG = 5
OUT = os.path.join(ROOT, f"minCG{MINCG}_main_analysis")
os.makedirs(OUT, exist_ok=True)

COMPARISONS = ["Before_vs_After", "Control_vs_Before", "Control_vs_After"]
PRIMARY = "Before_vs_After"
PROMOTER_UP = 2000
PROMOTER_DOWN = 500


def dmr_path(comp):
    return os.path.join(ROOT, f"{comp}_minCG{MINCG}", f"{comp}_DMR_minCG{MINCG}.annotated_genes.tsv")


def clean_symbols(s):
    if pd.isna(s) or not str(s).strip():
        return []
    return sorted(set(x for x in str(s).split(";") if x))


def load_dmrs(comp):
    df = pd.read_csv(dmr_path(comp), sep="\t")
    df["comparison"] = comp
    df["direction"] = np.where(df["diff.Methy"] > 0, "hyper_in_group1", "hypo_in_group1")
    # DSS group1-group2. For Before_vs_After, positive means Before > After.
    if comp == "Before_vs_After":
        df["direction_interpreted"] = np.where(df["diff.Methy"] > 0, "higher_before_lower_after", "lower_before_higher_after")
    elif comp == "Control_vs_Before":
        df["direction_interpreted"] = np.where(df["diff.Methy"] > 0, "higher_control_lower_before", "lower_control_higher_before")
    elif comp == "Control_vs_After":
        df["direction_interpreted"] = np.where(df["diff.Methy"] > 0, "higher_control_lower_after", "lower_control_higher_after")
    df["abs_diff"] = df["diff.Methy"].abs()
    df["has_promoter_gene"] = df["promoter_gene_symbols"].fillna("").astype(str).str.len() > 0
    df["has_overlap_gene"] = df["overlap_gene_symbols"].fillna("").astype(str).str.len() > 0
    return df


def write_gene_lists(df, prefix):
    rows = []
    prom_rows = []
    nearest_rows = []
    for _, r in df.iterrows():
        for g in clean_symbols(r.get("overlap_gene_symbols", "")):
            rows.append((g, r["direction_interpreted"], r["chr"], int(r["start"]), int(r["end"]), float(r["diff.Methy"]), float(r["abs_diff"]), int(r["nCG"])))
        for g in clean_symbols(r.get("promoter_gene_symbols", "")):
            prom_rows.append((g, r["direction_interpreted"], r["chr"], int(r["start"]), int(r["end"]), float(r["diff.Methy"]), float(r["abs_diff"]), int(r["nCG"])))
        if isinstance(r.get("nearest_gene_symbol", ""), str) and r.get("nearest_gene_symbol", ""):
            nearest_rows.append((r["nearest_gene_symbol"], r["direction_interpreted"], r["chr"], int(r["start"]), int(r["end"]), float(r["diff.Methy"]), float(r["abs_diff"]), int(r["nCG"]), int(r["nearest_tss_distance"])))
    cols = ["gene", "direction", "chr", "start", "end", "diff.Methy", "abs_diff", "nCG"]
    pd.DataFrame(rows, columns=cols).to_csv(prefix + ".overlap_gene_occurrences.tsv", sep="\t", index=False)
    pd.DataFrame(prom_rows, columns=cols).to_csv(prefix + ".promoter_gene_occurrences.tsv", sep="\t", index=False)
    pd.DataFrame(nearest_rows, columns=cols + ["nearest_tss_distance"]).to_csv(prefix + ".nearest_gene_occurrences.tsv", sep="\t", index=False)
    def collapse(rows, outfile):
        if not rows:
            pd.DataFrame(columns=["gene", "n_DMR", "mean_abs_diff", "max_abs_diff", "directions"]).to_csv(outfile, sep="\t", index=False)
            return
        d = pd.DataFrame(rows, columns=cols if len(rows[0]) == 8 else cols + ["nearest_tss_distance"])
        agg = d.groupby("gene").agg(n_DMR=("gene","size"), mean_abs_diff=("abs_diff","mean"), max_abs_diff=("abs_diff","max"), directions=("direction", lambda x: ";".join(sorted(set(x))))).reset_index()
        agg.sort_values(["n_DMR", "max_abs_diff"], ascending=[False, False]).to_csv(outfile, sep="\t", index=False)
    collapse(rows, prefix + ".overlap_gene_summary.tsv")
    collapse(prom_rows, prefix + ".promoter_gene_summary.tsv")
    collapse(nearest_rows, prefix + ".nearest_gene_summary.tsv")


def plot_basic(df, comp, outdir):
    fig, ax = plt.subplots(figsize=(6,4))
    ax.hist(df["diff.Methy"], bins=80, color="#4f6f8f", edgecolor="white", linewidth=0.2)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("Methylation difference (group1 - group2)")
    ax.set_ylabel("DMR count")
    ax.set_title(f"{comp} minCG={MINCG} diff distribution")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, f"{comp}.diff_hist.png"), dpi=200); plt.close(fig)

    fig, ax = plt.subplots(figsize=(6,4))
    ax.scatter(df["nCG"], df["abs_diff"], s=6, alpha=0.35, color="#2b7a78")
    ax.set_xlabel("CpG count in DMR")
    ax.set_ylabel("abs methylation difference")
    ax.set_title(f"{comp} DMR CpG support")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, f"{comp}.nCG_vs_absdiff.png"), dpi=200); plt.close(fig)

    chrom_counts = df["chr"].value_counts().sort_index()
    fig, ax = plt.subplots(figsize=(8,4))
    ax.bar(chrom_counts.index, chrom_counts.values, color="#7a5195")
    ax.tick_params(axis="x", rotation=90)
    ax.set_ylabel("DMR count")
    ax.set_title(f"{comp} DMR chromosome distribution")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, f"{comp}.chrom_distribution.png"), dpi=200); plt.close(fig)


def load_cov_for_regions(cov_path, regions):
    # regions list of (chr,start,end); returns methylated,total arrays
    bychr = defaultdict(list)
    for i,(c,s,e) in enumerate(regions): bychr[c].append((s,e,i))
    meth = np.zeros(len(regions), dtype=np.int64)
    total = np.zeros(len(regions), dtype=np.int64)
    with gzip.open(cov_path, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6: continue
            c = p[0]
            if c not in bychr: continue
            pos = int(p[1]); m = int(float(p[4])); u = int(float(p[5]))
            for s,e,i in bychr[c]:
                if s <= pos <= e:
                    meth[i] += m; total[i] += m+u
    return meth, total


def paired_consistency(primary_df):
    meta = pd.read_csv("sample_metadata.tsv", sep="\t")
    pairs = [("P1Q","P1H"),("P2Q","P2H"),("P3Q","P3H"),("P4Q","P4H")]
    cov_map = {}
    for _, r in meta.iterrows():
        stem = r["R1"].replace(".R1.fastq.gz", "")
        cov_map[r["sample_id"]] = f"03_methylation_nondirectional/{stem}.R1_val_1_bismark_bt2_pe.deduplicated.bismark.cov.gz"
    top = primary_df.sort_values("abs_diff", ascending=False).head(1000).copy().reset_index(drop=True)
    regions = list(zip(top["chr"], top["start"].astype(int), top["end"].astype(int)))
    vals = {}
    covs = {}
    for sample in sorted(set(sum(([a,b] for a,b in pairs), []))):
        m,t = load_cov_for_regions(cov_map[sample], regions)
        vals[sample] = np.where(t>0, m/t, np.nan)
        covs[sample] = t
    res = top[["chr","start","end","nCG","diff.Methy","abs_diff","direction_interpreted","overlap_gene_symbols","promoter_gene_symbols","nearest_gene_symbol"]].copy()
    for b,a in pairs:
        res[f"{b}_meth"] = vals[b]; res[f"{a}_meth"] = vals[a]; res[f"{a}_minus_{b}"] = vals[a]-vals[b]
        res[f"{b}_cov"] = covs[b]; res[f"{a}_cov"] = covs[a]
    diffs = np.vstack([res[f"{a}_minus_{b}"].values for b,a in pairs]).T
    expected = np.where(res["diff.Methy"].values < 0, 1, -1)  # diff before-after; after-before expected sign opposite
    ok = np.sign(diffs) == expected[:,None]
    ok[np.isnan(diffs)] = False
    res["pairs_direction_consistent"] = ok.sum(axis=1)
    res.to_csv(os.path.join(OUT, "Before_vs_After.top1000_pair_consistency.tsv"), sep="\t", index=False)
    return res


def main():
    summary_rows = []
    dfs = {}
    for comp in COMPARISONS:
        df = load_dmrs(comp)
        dfs[comp] = df
        comp_dir = os.path.join(OUT, comp)
        os.makedirs(comp_dir, exist_ok=True)
        df.to_csv(os.path.join(comp_dir, f"{comp}.minCG{MINCG}.annotated.cleaned.tsv"), sep="\t", index=False)
        df.sort_values("abs_diff", ascending=False).head(200).to_csv(os.path.join(comp_dir, f"{comp}.top200_by_absdiff.tsv"), sep="\t", index=False)
        df[df["has_promoter_gene"]].sort_values("abs_diff", ascending=False).head(200).to_csv(os.path.join(comp_dir, f"{comp}.promoter_top200_by_absdiff.tsv"), sep="\t", index=False)
        write_gene_lists(df, os.path.join(comp_dir, comp))
        plot_basic(df, comp, comp_dir)
        summary_rows.append({
            "comparison": comp,
            "n_DMR": len(df),
            "n_hyper_group1": int((df["diff.Methy"]>0).sum()),
            "n_hypo_group1": int((df["diff.Methy"]<0).sum()),
            "median_nCG": float(df["nCG"].median()),
            "median_length": float(df["length"].median()),
            "median_abs_diff": float(df["abs_diff"].median()),
            "n_promoter_DMR": int(df["has_promoter_gene"].sum()),
            "n_overlap_gene_DMR": int(df["has_overlap_gene"].sum()),
        })
    pd.DataFrame(summary_rows).to_csv(os.path.join(OUT, f"minCG{MINCG}_main_dmr_summary.tsv"), sep="\t", index=False)
    pc = paired_consistency(dfs[PRIMARY])
    pc_summary = pc["pairs_direction_consistent"].value_counts().sort_index().reset_index()
    pc_summary.columns = ["n_consistent_pairs", "n_top1000_DMR"]
    pc_summary.to_csv(os.path.join(OUT, "Before_vs_After.top1000_pair_consistency_summary.tsv"), sep="\t", index=False)
    print("DONE", OUT)

if __name__ == "__main__":
    main()
