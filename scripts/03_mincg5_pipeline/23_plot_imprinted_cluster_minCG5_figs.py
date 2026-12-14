#!/usr/bin/env python3
import os
import re

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import pdist


PROJECT = os.getcwd()
os.chdir(PROJECT)
BASE = "05_dmr_dss_nondirectional/minCG5_main_analysis/imprinted_gene_analysis"
INFILE = os.path.join(BASE, "imprinted_region_group_methylation_summary.tsv")
OUTDIR = os.path.join(BASE, "publication_style_classic_cluster_plots")

GROUP_ORDER = ["Control", "Before chemotherapy", "After chemotherapy"]
GROUP_LABELS = {
    "Control": "Control",
    "Before chemotherapy": "Before",
    "After chemotherapy": "After",
}


def short_name(name):
    first = str(name).split("|")[0]
    first = re.sub(r"^(chr)?", "", first)
    return first.replace("_", "\n", 1)


def load_classic_matrix():
    df = pd.read_csv(INFILE, sep="\t")
    df = df[df["set"] == "classic_clusters"].copy()
    mat = (
        df.pivot_table(index="name", columns="group", values="mean_meth", aggfunc="mean")
        .reindex(columns=GROUP_ORDER)
    )
    mat = mat.dropna(how="any")
    order_key = mat[GROUP_ORDER].mean(axis=1).sort_values(ascending=False).index
    mat = mat.loc[order_key]
    mat.index = [short_name(x) for x in mat.index]
    return mat


def plot_delta_bar(mat):
    os.makedirs(OUTDIR, exist_ok=True)
    delta = pd.DataFrame({
        "Before - Control": (mat["Before chemotherapy"] - mat["Control"]) * 100,
        "After - Control": (mat["After chemotherapy"] - mat["Control"]) * 100,
        "After - Before": (mat["After chemotherapy"] - mat["Before chemotherapy"]) * 100,
    }, index=mat.index)

    colors = {
        "Before - Control": "#4DB6CF",
        "After - Control": "#059E83",
        "After - Before": "#F39A7A",
    }
    fig, ax = plt.subplots(figsize=(12.6, 4.6))
    x = np.arange(delta.shape[0])
    width = 0.24
    for i, col in enumerate(delta.columns):
        ax.bar(
            x + (i - 1) * width, delta[col].values, width=width,
            color=colors[col], edgecolor="#555555", linewidth=0.4, label=col,
        )

    ax.axhline(0, color="#777777", linewidth=0.9, linestyle=(0, (4, 4)))
    ax.set_ylabel("Delta methylation (% points)")
    ax.set_xticks(x)
    ax.set_xticklabels(delta.index, rotation=45, ha="right", fontsize=8)
    ax.set_title("Differential methylation in classic imprinted clusters", loc="left", fontweight="bold")
    ax.legend(frameon=False, ncol=3, loc="upper right")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.margins(x=0.015)
    fig.tight_layout()
    prefix = os.path.join(OUTDIR, "classic_imprinted_clusters_delta_methylation")
    fig.savefig(prefix + ".png", dpi=300)
    fig.savefig(prefix + ".pdf")
    plt.close(fig)
    delta.to_csv(prefix + ".tsv", sep="\t")


def plot_heatmap(mat):
    pct = mat[GROUP_ORDER] * 100
    if pct.shape[0] > 2:
        dist = pdist(pct.values, metric="euclidean")
        z = linkage(dist, method="average")
        row_order = dendrogram(z, no_plot=True)["leaves"]
        pct = pct.iloc[row_order]
    else:
        z = None

    cmap = LinearSegmentedColormap.from_list(
        "methylation_blue_white_red",
        ["#2F77B5", "#F5F5F5", "#C51B36"],
    )

    fig = plt.figure(figsize=(6.8, 6.4))
    gs = fig.add_gridspec(
        nrows=1, ncols=3, width_ratios=[0.8, 3.0, 0.22],
        left=0.08, right=0.94, top=0.90, bottom=0.12, wspace=0.04,
    )
    ax_den = fig.add_subplot(gs[0, 0])
    ax_hm = fig.add_subplot(gs[0, 1])
    ax_cb = fig.add_subplot(gs[0, 2])

    if z is not None:
        dendrogram(
            z, orientation="left", ax=ax_den, color_threshold=0,
            above_threshold_color="#333333", no_labels=True,
        )
    ax_den.invert_yaxis()
    ax_den.axis("off")

    im = ax_hm.imshow(pct.values, aspect="auto", cmap=cmap, vmin=25, vmax=80)
    ax_hm.set_xticks(np.arange(len(GROUP_ORDER)))
    ax_hm.set_xticklabels([GROUP_LABELS[g] for g in GROUP_ORDER], fontsize=10)
    ax_hm.set_yticks(np.arange(pct.shape[0]))
    ax_hm.set_yticklabels(pct.index, fontsize=8)
    ax_hm.yaxis.tick_right()
    ax_hm.tick_params(axis="both", length=0)
    ax_hm.set_title("Methylation (%) in classic imprinted clusters", loc="left", fontweight="bold", pad=12)

    for i in range(pct.shape[0]):
        for j in range(pct.shape[1]):
            value = pct.iloc[i, j]
            text_color = "white" if value < 38 or value > 68 else "black"
            ax_hm.text(j, i, f"{value:.1f}", ha="center", va="center", fontsize=8, color=text_color)

    ax_hm.set_xticks(np.arange(-0.5, len(GROUP_ORDER), 1), minor=True)
    ax_hm.set_yticks(np.arange(-0.5, pct.shape[0], 1), minor=True)
    ax_hm.grid(which="minor", color="white", linewidth=1.0)
    for spine in ax_hm.spines.values():
        spine.set_visible(False)

    cb = fig.colorbar(im, cax=ax_cb)
    cb.set_label("Methylation (%)", rotation=90)
    prefix = os.path.join(OUTDIR, "classic_imprinted_clusters_group_methylation_heatmap")
    fig.savefig(prefix + ".png", dpi=300)
    fig.savefig(prefix + ".pdf")
    plt.close(fig)
    pct.to_csv(prefix + ".tsv", sep="\t")


def main():
    mat = load_classic_matrix()
    plot_delta_bar(mat)
    plot_heatmap(mat)
    print("DONE", OUTDIR)


if __name__ == "__main__":
    main()
