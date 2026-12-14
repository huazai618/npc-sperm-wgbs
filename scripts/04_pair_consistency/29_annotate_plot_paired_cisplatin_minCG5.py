#!/usr/bin/env python3

import csv
import os
from collections import defaultdict

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


PROJECT = os.getcwd()
OUT_DIR = os.environ.get(
    "PAIRED_OUT_DIR",
    os.path.join(
        PROJECT,
        "05_dmr_dss_nondirectional",
        "minCG5_paired_cisplatin_analysis",
    ),
)
GTF = os.path.join(os.getcwd(), "reference", "hg19.gtf")
WIDE_FILE = os.path.join(OUT_DIR, "paired_DMR_region_methylation_wide.tsv")
LONG_FILE = os.path.join(OUT_DIR, "paired_DMR_region_methylation_long.tsv")
PROMOTER_UP = 2000
PROMOTER_DOWN = 500
SUBJECTS = ["P1", "P2", "P3", "P4"]
GROUP_COLORS = {"Before": "#D97706", "After": "#0072B2"}
DIRECTION_COLORS = {"hyper_after": "#D55E00", "hypo_after": "#0072B2"}


def parse_attrs(text):
    attrs = {}
    for part in text.strip().split(";"):
        part = part.strip()
        if not part or " " not in part:
            continue
        key, value = part.split(" ", 1)
        attrs[key] = value.strip().strip('"')
    return attrs


def load_genes(path):
    genes_by_chr = defaultdict(list)
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            chrom, start, end, strand = parts[0], int(parts[3]), int(parts[4]), parts[6]
            attrs = parse_attrs(parts[8])
            gene_id = attrs.get("gene_id", "")
            gene_name = attrs.get("gene_name", gene_id)
            gene_biotype = attrs.get("gene_biotype", attrs.get("gene_type", ""))
            tss = start if strand == "+" else end
            if strand == "+":
                promoter_start, promoter_end = max(1, tss - PROMOTER_UP), tss + PROMOTER_DOWN
            else:
                promoter_start, promoter_end = max(1, tss - PROMOTER_DOWN), tss + PROMOTER_UP
            genes_by_chr[chrom].append(
                {
                    "gene_id": gene_id,
                    "gene_name": gene_name,
                    "gene_biotype": gene_biotype,
                    "start": start,
                    "end": end,
                    "tss": tss,
                    "promoter_start": promoter_start,
                    "promoter_end": promoter_end,
                }
            )
    for chrom in genes_by_chr:
        genes_by_chr[chrom].sort(key=lambda gene: gene["start"])
    return genes_by_chr


def interval_overlap(a_start, a_end, b_start, b_end):
    return a_start <= b_end and b_start <= a_end


def annotate_dmrs(dmrs, genes_by_chr):
    annotations = []
    for row in dmrs.itertuples(index=False):
        candidates = genes_by_chr.get(row.chr, [])
        overlap_genes = []
        promoter_genes = []
        nearest_gene = None
        nearest_distance = None
        center = (int(row.start) + int(row.end)) // 2
        for gene in candidates:
            if gene["start"] > row.end + 1_000_000:
                break
            if gene["end"] < row.start - 1_000_000:
                continue
            if interval_overlap(row.start, row.end, gene["start"], gene["end"]):
                overlap_genes.append(gene)
            if interval_overlap(
                row.start,
                row.end,
                gene["promoter_start"],
                gene["promoter_end"],
            ):
                promoter_genes.append(gene)
            distance = center - gene["tss"]
            if nearest_distance is None or abs(distance) < abs(nearest_distance):
                nearest_gene = gene
                nearest_distance = distance

        def join_unique(items, field):
            return ";".join(sorted({item[field] for item in items if item[field]}))

        annotations.append(
            {
                "overlap_gene_symbols": join_unique(overlap_genes, "gene_name"),
                "overlap_gene_ids": join_unique(overlap_genes, "gene_id"),
                "promoter_gene_symbols": join_unique(promoter_genes, "gene_name"),
                "promoter_gene_ids": join_unique(promoter_genes, "gene_id"),
                "nearest_gene_symbol": nearest_gene["gene_name"] if nearest_gene else "",
                "nearest_gene_id": nearest_gene["gene_id"] if nearest_gene else "",
                "nearest_tss_distance": nearest_distance if nearest_gene else np.nan,
            }
        )
    return pd.concat([dmrs.reset_index(drop=True), pd.DataFrame(annotations)], axis=1)


def split_symbols(value):
    if pd.isna(value) or not str(value).strip():
        return []
    return sorted({item for item in str(value).split(";") if item})


def write_gene_outputs(dmrs, label, symbol_column):
    rows = []
    for _, row in dmrs.iterrows():
        for gene in split_symbols(row[symbol_column]):
            rows.append(
                {
                    "gene": gene,
                    "dmr_id": row["dmr_id"],
                    "chr": row["chr"],
                    "start": row["start"],
                    "end": row["end"],
                    "model_direction": row["model_direction"],
                    "mean_delta_beta": row["mean_delta_beta"],
                    "abs_mean_delta_beta": row["abs_mean_delta_beta"],
                    "n_pairs_evaluable": row["n_pairs_evaluable"],
                    "n_pairs_same_direction": row["n_pairs_same_direction"],
                    "n_pairs_same_direction_abs_delta_ge_0.05": row[
                        "n_pairs_same_direction_abs_delta_ge_0.05"
                    ],
                    "consensus_3of4": row["consensus_3of4"],
                    "consensus_4of4": row["consensus_4of4"],
                }
            )
    occurrences = pd.DataFrame(rows)
    occurrences_path = os.path.join(OUT_DIR, f"{label}_gene_occurrences.tsv")
    occurrences.to_csv(occurrences_path, sep="\t", index=False)

    summary_columns = [
        "gene",
        "n_DMR",
        "n_hyper_after_DMR",
        "n_hypo_after_DMR",
        "mean_abs_delta_beta",
        "max_abs_delta_beta",
        "DMR_ids",
    ]
    if occurrences.empty:
        pd.DataFrame(columns=summary_columns).to_csv(
            os.path.join(OUT_DIR, f"{label}_gene_summary.tsv"), sep="\t", index=False
        )
        return

    summary = (
        occurrences.groupby("gene")
        .agg(
            n_DMR=("dmr_id", "size"),
            n_hyper_after_DMR=(
                "model_direction",
                lambda values: int((values == "hyper_after").sum()),
            ),
            n_hypo_after_DMR=(
                "model_direction",
                lambda values: int((values == "hypo_after").sum()),
            ),
            mean_abs_delta_beta=("abs_mean_delta_beta", "mean"),
            max_abs_delta_beta=("abs_mean_delta_beta", "max"),
            DMR_ids=("dmr_id", lambda values: ";".join(sorted(set(values)))),
        )
        .reset_index()
        .sort_values(["n_DMR", "max_abs_delta_beta", "gene"], ascending=[False, False, True])
    )
    summary.to_csv(
        os.path.join(OUT_DIR, f"{label}_gene_summary.tsv"), sep="\t", index=False
    )


def save_figure(fig, stem):
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, f"{stem}.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(OUT_DIR, f"{stem}.pdf"), bbox_inches="tight")
    plt.close(fig)


def plot_direction_counts(dmrs):
    counts = dmrs["model_direction"].value_counts().reindex(
        ["hyper_after", "hypo_after"], fill_value=0
    )
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    bars = ax.bar(
        ["Hypermethylated\nafter chemotherapy", "Hypomethylated\nafter chemotherapy"],
        counts.values,
        color=[DIRECTION_COLORS[key] for key in counts.index],
        width=0.62,
    )
    ax.bar_label(bars, padding=3, fontsize=10)
    ax.set_ylabel("Paired-model DMR count")
    ax.spines[["top", "right"]].set_visible(False)
    save_figure(fig, "paired_DMR_direction_counts")


def plot_consensus_counts(dmrs):
    first_label = (
        "Exploratory DMRs\n(P <= 0.01)"
        if os.path.basename(OUT_DIR) == "exploratory_p1e2"
        else "Paired-model DMRs"
    )
    labels = [
        first_label,
        "All 4 evaluable",
        "Supported 3/3\nevaluable",
        "Consistent 3/4",
        "Consistent 4/4",
    ]
    values = [
        len(dmrs),
        int((dmrs["n_pairs_evaluable"] == 4).sum()),
        int(dmrs["supported_3of3_evaluable"].sum()),
        int(dmrs["consensus_3of4"].sum()),
        int(dmrs["consensus_4of4"].sum()),
    ]
    colors = ["#6B7280", "#4B5563", "#CC79A7", "#009E73", "#0072B2"]
    fig, ax = plt.subplots(figsize=(7.2, 4.3))
    bars = ax.bar(labels, values, color=colors, width=0.65)
    ax.bar_label(bars, padding=3, fontsize=10)
    ax.set_ylabel("DMR count")
    ax.tick_params(axis="x", rotation=18)
    ax.spines[["top", "right"]].set_visible(False)
    save_figure(fig, "paired_DMR_consensus_counts")


def plot_subject_delta_distributions(dmrs):
    delta_columns = [f"{subject}_After_minus_Before" for subject in SUBJECTS]
    subject_values = [
        (subject, dmrs[column].dropna().values)
        for subject, column in zip(SUBJECTS, delta_columns)
    ]
    subject_values = [(subject, values) for subject, values in subject_values if len(values)]
    if not subject_values:
        return
    labels = [item[0] for item in subject_values]
    values = [item[1] for item in subject_values]
    fig, ax = plt.subplots(figsize=(6.0, 4.4))
    positions = np.arange(1, len(values) + 1)
    violin = ax.violinplot(values, positions=positions, showmedians=True, widths=0.75)
    for body in violin["bodies"]:
        body.set_facecolor("#56B4E9")
        body.set_edgecolor("#1F2937")
        body.set_alpha(0.75)
    ax.axhline(0, color="#4B5563", linewidth=0.9, linestyle="--")
    ax.set_xticks(positions, labels)
    ax.set_xlabel("Participant")
    ax.set_ylabel("DMR methylation change (After - Before)")
    ax.spines[["top", "right"]].set_visible(False)
    save_figure(fig, "paired_DMR_subject_delta_distributions")


def plot_top_consensus_heatmap(dmrs, long_data):
    selected = dmrs[dmrs["consensus_3of4"]].copy()
    if selected.empty:
        selected = dmrs[dmrs["supported_3of3_evaluable"]].copy()
    if selected.empty:
        selected = dmrs[
            (dmrs["n_pairs_evaluable"] == 4) & dmrs["mean_direction_matches_model"]
        ].copy()
    selected = selected.sort_values("abs_mean_delta_beta", ascending=False).head(50)
    if selected.empty:
        return

    sample_order = []
    for subject in SUBJECTS:
        sample_order.extend([f"{subject}Q", f"{subject}H"])
    matrix = (
        long_data[long_data["dmr_id"].isin(selected["dmr_id"])]
        .pivot(index="dmr_id", columns="sample_id", values="methylation")
        .reindex(index=selected["dmr_id"], columns=sample_order)
    )
    row_labels = []
    selected_by_id = selected.set_index("dmr_id")
    for dmr_id in matrix.index:
        row = selected_by_id.loc[dmr_id]
        for subject in SUBJECTS:
            value = row[f"{subject}_evaluable"]
            evaluable = value if isinstance(value, (bool, np.bool_)) else str(value).upper() == "TRUE"
            if not evaluable:
                matrix.loc[dmr_id, [f"{subject}Q", f"{subject}H"]] = np.nan
        if isinstance(row["promoter_gene_symbols"], str) and row["promoter_gene_symbols"]:
            gene_label = f"Promoter: {row['promoter_gene_symbols'].split(';')[0]}"
        elif isinstance(row["overlap_gene_symbols"], str) and row["overlap_gene_symbols"]:
            gene_label = f"Overlap: {row['overlap_gene_symbols'].split(';')[0]}"
        elif isinstance(row["nearest_gene_symbol"], str) and row["nearest_gene_symbol"]:
            gene_label = f"Nearest: {row['nearest_gene_symbol'].split(';')[0]}"
        else:
            gene_label = dmr_id
        row_labels.append(gene_label)
    fig_height = max(2.8, 0.28 * len(matrix))
    fig, ax = plt.subplots(figsize=(7.2, fig_height))
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("#E5E7EB")
    image = ax.imshow(matrix.values, aspect="auto", cmap=cmap, vmin=0, vmax=1)
    ax.set_xticks(np.arange(len(sample_order)), sample_order, rotation=45, ha="right")
    ax.set_yticks(np.arange(len(row_labels)), row_labels)
    ax.set_ylabel("Supported DMR")
    colorbar = fig.colorbar(image, ax=ax, fraction=0.035, pad=0.02)
    colorbar.set_label("Methylation proportion")
    save_figure(fig, "paired_top_consensus_DMR_heatmap")


def plot_top_candidate_pairs(dmrs, long_data):
    selected = dmrs[dmrs["consensus_3of4"]].copy()
    if selected.empty:
        selected = dmrs[dmrs["supported_3of3_evaluable"]].copy()
    selected = selected.sort_values("abs_mean_delta_beta", ascending=False).head(6)
    if selected.empty:
        return

    ncols = min(3, len(selected))
    nrows = int(np.ceil(len(selected) / ncols))
    fig, axes = plt.subplots(
        nrows,
        ncols,
        figsize=(4.6 * ncols, 4.2 * nrows),
        sharex=True,
        sharey=True,
        squeeze=False,
    )
    axes = axes.ravel()
    for ax, (_, row) in zip(axes, selected.iterrows()):
        region = long_data[long_data["dmr_id"] == row["dmr_id"]]
        unavailable = []
        for subject in SUBJECTS:
            value = row[f"{subject}_evaluable"]
            evaluable = value if isinstance(value, (bool, np.bool_)) else str(value).upper() == "TRUE"
            if not evaluable:
                unavailable.append(subject)
                continue
            pair = region[region["subject_id"].astype(str) == subject].set_index("treatment")
            if not {"Before", "After"}.issubset(pair.index):
                continue
            y = [pair.loc["Before", "methylation"], pair.loc["After", "methylation"]]
            ax.plot([0, 1], y, color="#6B7280", linewidth=1.0, alpha=0.85)
            ax.scatter([0, 1], y, color=[GROUP_COLORS["Before"], GROUP_COLORS["After"]], s=24)
            ax.text(1.025, y[1], subject, fontsize=7, va="center", clip_on=False)
        if isinstance(row["promoter_gene_symbols"], str) and row["promoter_gene_symbols"]:
            gene_label = f"Promoter: {row['promoter_gene_symbols'].split(';')[0]}"
        elif isinstance(row["overlap_gene_symbols"], str) and row["overlap_gene_symbols"]:
            gene_label = f"Overlap: {row['overlap_gene_symbols'].split(';')[0]}"
        elif isinstance(row["nearest_gene_symbol"], str) and row["nearest_gene_symbol"]:
            gene_label = f"Nearest: {row['nearest_gene_symbol'].split(';')[0]}"
        else:
            gene_label = row["dmr_id"]
        ax.set_title(
            f"{gene_label}\n{row['chr']}:{row['start']}-{row['end']}",
            fontsize=9,
        )
        if unavailable:
            ax.text(
                0.02,
                0.03,
                "Insufficient coverage: " + ", ".join(unavailable),
                transform=ax.transAxes,
                fontsize=7,
                color="#4B5563",
            )
        ax.set_xticks([0, 1], ["Before", "After"])
        ax.set_ylim(0, 1)
        ax.spines[["top", "right"]].set_visible(False)
    for ax in axes[len(selected) :]:
        ax.axis("off")
    fig.supylabel("Methylation proportion")
    save_figure(fig, "paired_top_consensus_DMR_trajectories")


def main():
    if not os.path.exists(WIDE_FILE):
        raise FileNotFoundError(WIDE_FILE)
    dmrs = pd.read_csv(WIDE_FILE, sep="\t")
    if dmrs.empty:
        print("No paired DMRs to annotate or plot")
        return

    # R column names contain a decimal point; pandas namedtuples normalize it to an underscore.
    bool_columns = ["consensus_3of4", "consensus_4of4", "mean_direction_matches_model"]
    for column in bool_columns:
        dmrs[column] = dmrs[column].astype(str).str.upper().eq("TRUE")
    dmrs["supported_3of3_evaluable"] = (
        (dmrs["n_pairs_evaluable"] == 3)
        & (dmrs["n_pairs_same_direction_abs_delta_ge_0.05"] == 3)
        & (dmrs["abs_mean_delta_beta"] >= 0.10)
        & dmrs["mean_direction_matches_model"]
    )

    genes_by_chr = load_genes(GTF)
    annotated = annotate_dmrs(dmrs, genes_by_chr)
    annotated.to_csv(
        os.path.join(OUT_DIR, "paired_DMR_region_methylation_annotated.tsv"),
        sep="\t",
        index=False,
    )
    annotated[annotated["consensus_3of4"]].to_csv(
        os.path.join(OUT_DIR, "paired_consensus_DMR_3of4_annotated.tsv"),
        sep="\t",
        index=False,
    )
    annotated[annotated["consensus_4of4"]].to_csv(
        os.path.join(OUT_DIR, "paired_consensus_DMR_4of4_annotated.tsv"),
        sep="\t",
        index=False,
    )
    annotated[annotated["supported_3of3_evaluable"]].to_csv(
        os.path.join(OUT_DIR, "paired_supported_DMR_3of3_evaluable_annotated.tsv"),
        sep="\t",
        index=False,
    )

    sets = {
        "paired_all_overlap": (annotated, "overlap_gene_symbols"),
        "paired_all_promoter": (annotated, "promoter_gene_symbols"),
        "paired_all_nearest": (annotated, "nearest_gene_symbol"),
        "paired_consensus3_overlap": (
            annotated[annotated["consensus_3of4"]],
            "overlap_gene_symbols",
        ),
        "paired_consensus3_promoter": (
            annotated[annotated["consensus_3of4"]],
            "promoter_gene_symbols",
        ),
        "paired_consensus3_nearest": (
            annotated[annotated["consensus_3of4"]],
            "nearest_gene_symbol",
        ),
        "paired_consensus4_overlap": (
            annotated[annotated["consensus_4of4"]],
            "overlap_gene_symbols",
        ),
        "paired_consensus4_promoter": (
            annotated[annotated["consensus_4of4"]],
            "promoter_gene_symbols",
        ),
        "paired_consensus4_nearest": (
            annotated[annotated["consensus_4of4"]],
            "nearest_gene_symbol",
        ),
        "paired_supported3_overlap": (
            annotated[annotated["supported_3of3_evaluable"]],
            "overlap_gene_symbols",
        ),
        "paired_supported3_promoter": (
            annotated[annotated["supported_3of3_evaluable"]],
            "promoter_gene_symbols",
        ),
        "paired_supported3_nearest": (
            annotated[annotated["supported_3of3_evaluable"]],
            "nearest_gene_symbol",
        ),
    }
    for label, (subset, symbol_column) in sets.items():
        write_gene_outputs(subset, label, symbol_column)

    gene_summary = []
    for set_name, subset in [
        ("paired_model", annotated),
        (
            "supported_3of3_evaluable",
            annotated[annotated["supported_3of3_evaluable"]],
        ),
        ("consensus_3of4", annotated[annotated["consensus_3of4"]]),
        ("consensus_4of4", annotated[annotated["consensus_4of4"]]),
    ]:
        gene_summary.append(
            {
                "DMR_set": set_name,
                "n_DMR": len(subset),
                "n_overlap_genes": len(
                    {gene for value in subset["overlap_gene_symbols"] for gene in split_symbols(value)}
                ),
                "n_promoter_genes": len(
                    {gene for value in subset["promoter_gene_symbols"] for gene in split_symbols(value)}
                ),
                "n_nearest_genes": len(
                    {gene for value in subset["nearest_gene_symbol"] for gene in split_symbols(value)}
                ),
            }
        )
    pd.DataFrame(gene_summary).to_csv(
        os.path.join(OUT_DIR, "paired_consensus_gene_count_summary.tsv"),
        sep="\t",
        index=False,
    )

    long_data = pd.read_csv(LONG_FILE, sep="\t", dtype={"subject_id": str})
    plot_direction_counts(annotated)
    plot_consensus_counts(annotated)
    plot_subject_delta_distributions(annotated)
    plot_top_consensus_heatmap(annotated, long_data)
    plot_top_candidate_pairs(annotated, long_data)
    print("Paired cisplatin annotation and figures complete:", OUT_DIR)


if __name__ == "__main__":
    main()
