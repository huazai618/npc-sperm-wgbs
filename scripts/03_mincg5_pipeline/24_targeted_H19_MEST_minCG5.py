#!/usr/bin/env python3
import gzip
import glob
import os
from collections import defaultdict

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats


PROJECT = os.getcwd()
os.chdir(PROJECT)
OUTDIR = "05_dmr_dss_nondirectional/minCG5_main_analysis/H19_MEST_regulatory_target_analysis"
METADATA = "sample_metadata.tsv"
COV_GLOB = "03_methylation_nondirectional/*.bismark.cov.gz"
DMR_OVERLAP = "05_dmr_dss_nondirectional/minCG5_main_analysis/imprinted_gene_analysis/all_minCG5_imprinted_DMR_overlaps.tsv"

TARGETS = [
    {
        "target": "H19_5prime_ICR_2p5kb",
        "gene": "H19",
        "basis": "Human H19 is on minus strand; this is the 2.5 kb 5-prime/upstream regulatory region immediately downstream of the H19 gene end, containing the detected H19/IGF2 ICR DMR.",
        "chrom": "chr11",
        "start": 2022701,
        "end": 2025200,
    },
    {
        "target": "H19_detected_ICR_DMR",
        "gene": "H19",
        "basis": "H19/IGF2 ICR region evaluated against the minCG=5 DMR results.",
        "chrom": "chr11",
        "start": 2023277,
        "end": 2023455,
    },
    {
        "target": "MEST_TSS_pm500bp",
        "gene": "MEST",
        "basis": "MEST is on plus strand; this is the TSS-centered promoter/5-prime DMR proxy region analogous to the mouse targeted amplicons around the 5-prime region.",
        "chrom": "chr7",
        "start": 130125512,
        "end": 130126511,
    },
    {
        "target": "MEST_promoter_2p5kb",
        "gene": "MEST",
        "basis": "Imprinted promoter annotation: 2.5 kb immediately upstream of MEST gene start.",
        "chrom": "chr7",
        "start": 130124012,
        "end": 130126511,
    },
    {
        "target": "MEST_5prime_promoter_exon1_4p5kb",
        "gene": "MEST",
        "basis": "Promoter plus 2 kb into the 5-prime gene region, matching the mouse design where one amplicon enters exon 1.",
        "chrom": "chr7",
        "start": 130124012,
        "end": 130128511,
    },
]

GROUP_ORDER = ["Control", "Before chemotherapy", "After chemotherapy"]
GROUP_LABELS = {
    "Control": "Control",
    "Before chemotherapy": "Before",
    "After chemotherapy": "After",
}
GROUP_COLORS = {
    "Control": "#2f6f9f",
    "Before chemotherapy": "#d08b20",
    "After chemotherapy": "#4f9d5d",
}


def sample_from_cov(path, meta):
    base = os.path.basename(path)
    for _, row in meta.iterrows():
        stem = row["R1"].replace(".R1.fastq.gz", "")
        if base.startswith(stem):
            return row["sample_id"]
    raise ValueError(f"Cannot map coverage file to sample_id: {base}")


def collect_cov_for_targets(cov_path, targets):
    by_region = {t["target"]: [0, 0] for t in targets}
    cpg_rows = []
    by_chrom = defaultdict(list)
    for t in targets:
        by_chrom[t["chrom"]].append(t)

    with gzip.open(cov_path, "rt") as fh:
        for line in fh:
            if not line.strip():
                continue
            chrom, start, _end, _pct, m, u = line.rstrip("\n").split("\t")[:6]
            if chrom not in by_chrom:
                continue
            pos = int(start)
            m = int(float(m))
            u = int(float(u))
            total = m + u
            if total <= 0:
                continue
            for t in by_chrom[chrom]:
                if t["start"] <= pos <= t["end"]:
                    by_region[t["target"]][0] += m
                    by_region[t["target"]][1] += total
                    cpg_rows.append({
                        "target": t["target"],
                        "gene": t["gene"],
                        "chrom": chrom,
                        "pos": pos,
                        "meth": m,
                        "total": total,
                        "meth_ratio": m / total,
                    })
    return by_region, cpg_rows


def test_groups(sample_df):
    rows = []
    for target, sub in sample_df.dropna(subset=["meth_ratio"]).groupby("target"):
        vals = {g: sub.loc[sub["group"] == g, "meth_ratio"].astype(float).values for g in GROUP_ORDER}
        control = vals["Control"]
        before = vals["Before chemotherapy"]
        after = vals["After chemotherapy"]

        def welch(a, b):
            if len(a) < 2 or len(b) < 2:
                return np.nan
            return stats.ttest_ind(a, b, equal_var=False, nan_policy="omit").pvalue

        paired = sub[sub["pair_type"] == "paired"].pivot_table(
            index="subject_id", columns="group", values="meth_ratio", aggfunc="mean"
        )
        paired_p = np.nan
        paired_delta = np.nan
        if {"Before chemotherapy", "After chemotherapy"}.issubset(paired.columns):
            pair_sub = paired[["Before chemotherapy", "After chemotherapy"]].dropna()
            if pair_sub.shape[0] >= 2:
                paired_p = stats.ttest_rel(pair_sub["After chemotherapy"], pair_sub["Before chemotherapy"]).pvalue
                paired_delta = (pair_sub["After chemotherapy"] - pair_sub["Before chemotherapy"]).mean()
            elif pair_sub.shape[0] == 1:
                paired_delta = (pair_sub["After chemotherapy"] - pair_sub["Before chemotherapy"]).iloc[0]

        rows.append({
            "target": target,
            "control_vs_before_welch_p": welch(control, before),
            "control_vs_after_welch_p": welch(control, after),
            "before_vs_after_paired_p": paired_p,
            "paired_after_minus_before": paired_delta,
        })
    return pd.DataFrame(rows)


def summarize(sample_df):
    group = (
        sample_df.groupby(["target", "gene", "group"], dropna=False)
        .agg(
            n_samples=("meth_ratio", lambda x: x.notna().sum()),
            total_meth=("meth", "sum"),
            total_cov=("total", "sum"),
            mean_meth=("meth_ratio", "mean"),
            median_meth=("meth_ratio", "median"),
            sd_meth=("meth_ratio", "std"),
        )
        .reset_index()
    )
    group["weighted_meth"] = group["total_meth"] / group["total_cov"]
    for col in ["mean_meth", "median_meth", "sd_meth", "weighted_meth"]:
        group[col + "_percent"] = group[col] * 100
    return group


def overlap_dmrs_with_targets(targets):
    if not os.path.exists(DMR_OVERLAP):
        return pd.DataFrame()
    dmr = pd.read_csv(DMR_OVERLAP, sep="\t")
    rows = []
    for _, d in dmr.iterrows():
        for t in targets:
            if d["dmr_chr"] == t["chrom"] and int(d["dmr_start"]) <= t["end"] and int(d["dmr_end"]) >= t["start"]:
                row = d.to_dict()
                row.update({
                    "target": t["target"],
                    "target_start": t["start"],
                    "target_end": t["end"],
                })
                rows.append(row)
    return pd.DataFrame(rows)


def plot_region_summary(group_summary, sample_df):
    os.makedirs(OUTDIR, exist_ok=True)
    targets = [t["target"] for t in TARGETS]
    plot_df = group_summary.copy()
    plot_df["target"] = pd.Categorical(plot_df["target"], categories=targets, ordered=True)
    plot_df = plot_df.sort_values(["target", "group"])

    fig, axes = plt.subplots(len(targets), 1, figsize=(8.2, 11.5), sharex=False)
    for ax, target in zip(axes, targets):
        sub = plot_df[plot_df["target"] == target].set_index("group").reindex(GROUP_ORDER)
        sample_sub = sample_df[(sample_df["target"] == target) & sample_df["meth_ratio"].notna()]
        x = np.arange(len(GROUP_ORDER))
        means = sub["mean_meth_percent"].values
        sds = sub["sd_meth_percent"].values
        ax.bar(
            x, means, yerr=sds, capsize=4,
            color=[GROUP_COLORS[g] for g in GROUP_ORDER],
            edgecolor="#333333", linewidth=0.5, alpha=0.86,
        )
        for i, g in enumerate(GROUP_ORDER):
            vals = sample_sub.loc[sample_sub["group"] == g, "meth_ratio"].astype(float).values * 100
            jitter = np.linspace(-0.08, 0.08, len(vals)) if len(vals) else []
            ax.scatter(np.full(len(vals), i) + jitter, vals, s=32, color="white", edgecolor="#333333", zorder=3)
        ax.set_title(target, loc="left", fontsize=10, fontweight="bold")
        ax.set_ylabel("Methylation (%)")
        ax.set_xticks(x)
        ax.set_xticklabels([GROUP_LABELS[g] for g in GROUP_ORDER])
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ymax = max(20, np.nanmax(means + np.nan_to_num(sds, nan=0)) + 10)
        ax.set_ylim(0, min(100, ymax))
    fig.tight_layout()
    fig.savefig(os.path.join(OUTDIR, "H19_MEST_target_region_group_methylation.png"), dpi=300)
    fig.savefig(os.path.join(OUTDIR, "H19_MEST_target_region_group_methylation.pdf"))
    plt.close(fig)


def plot_cpg_profiles(cpg_df):
    if cpg_df.empty:
        return
    group_cpg = (
        cpg_df.groupby(["target", "gene", "chrom", "pos", "group"])
        .agg(mean_meth=("meth_ratio", "mean"), n_samples=("meth_ratio", "size"), total_cov=("total", "sum"))
        .reset_index()
    )
    group_cpg.to_csv(os.path.join(OUTDIR, "H19_MEST_target_CpG_group_methylation.tsv"), sep="\t", index=False)
    for target, sub in group_cpg.groupby("target"):
        pivot = sub.pivot_table(index="pos", columns="group", values="mean_meth").reindex(columns=GROUP_ORDER)
        if pivot.shape[0] < 2:
            continue
        fig, ax = plt.subplots(figsize=(8.5, 4.2))
        x = np.arange(pivot.shape[0])
        for g in GROUP_ORDER:
            if g in pivot:
                ax.plot(x, pivot[g] * 100, marker="o", linewidth=1.5, color=GROUP_COLORS[g], label=GROUP_LABELS[g])
        ax.set_title(f"{target} CpG-level methylation", loc="left", fontweight="bold")
        ax.set_ylabel("Methylation (%)")
        ax.set_xlabel("CpG position in target region")
        ax.set_xticks(x)
        ax.set_xticklabels([str(p) for p in pivot.index], rotation=60, ha="right", fontsize=7)
        ax.legend(frameon=False, ncol=3)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        fig.tight_layout()
        safe = target.replace("/", "_")
        fig.savefig(os.path.join(OUTDIR, f"{safe}.CpG_group_profile.png"), dpi=300)
        fig.savefig(os.path.join(OUTDIR, f"{safe}.CpG_group_profile.pdf"))
        plt.close(fig)


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    meta = pd.read_csv(METADATA, sep="\t")
    cov_files = sorted(glob.glob(COV_GLOB))
    target_df = pd.DataFrame(TARGETS)
    target_df.to_csv(os.path.join(OUTDIR, "H19_MEST_target_regions.tsv"), sep="\t", index=False)

    sample_rows = []
    cpg_rows_all = []
    for cov_path in cov_files:
        sample = sample_from_cov(cov_path, meta)
        print("Aggregating", sample, flush=True)
        region_counts, cpg_rows = collect_cov_for_targets(cov_path, TARGETS)
        sample_info = meta.set_index("sample_id").loc[sample].to_dict()
        for t in TARGETS:
            meth, total = region_counts[t["target"]]
            sample_rows.append({
                "sample_id": sample,
                "target": t["target"],
                "gene": t["gene"],
                "chrom": t["chrom"],
                "start": t["start"],
                "end": t["end"],
                "meth": meth,
                "total": total,
                "meth_ratio": meth / total if total > 0 else np.nan,
                **sample_info,
            })
        for row in cpg_rows:
            row.update({
                "sample_id": sample,
                **sample_info,
            })
            cpg_rows_all.append(row)

    sample_df = pd.DataFrame(sample_rows)
    cpg_df = pd.DataFrame(cpg_rows_all)
    sample_df.to_csv(os.path.join(OUTDIR, "H19_MEST_target_region_sample_methylation.tsv"), sep="\t", index=False)
    cpg_df.to_csv(os.path.join(OUTDIR, "H19_MEST_target_CpG_sample_methylation.tsv"), sep="\t", index=False)

    group_summary = summarize(sample_df)
    tests = test_groups(sample_df)
    out_summary = group_summary.merge(tests, on="target", how="left")
    out_summary.to_csv(os.path.join(OUTDIR, "H19_MEST_target_region_group_summary.tsv"), sep="\t", index=False)

    dmr_hits = overlap_dmrs_with_targets(TARGETS)
    dmr_hits.to_csv(os.path.join(OUTDIR, "H19_MEST_target_region_DMR_overlaps.tsv"), sep="\t", index=False)

    plot_region_summary(group_summary, sample_df)
    plot_cpg_profiles(cpg_df)
    print("DONE", OUTDIR, flush=True)


if __name__ == "__main__":
    main()
