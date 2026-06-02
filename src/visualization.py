"""Visualization: tree plots, runtime comparison charts, RF distance charts."""

import os
import matplotlib
matplotlib.use("Agg")  # non-interactive backend for saving to file
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
import pandas as pd
import numpy as np
from io import StringIO
from Bio import Phylo


COLORS = {
    "upgma": "#4C72B0",
    "nj":    "#DD8452",
    "ml":    "#55A868",
}


def draw_tree(newick: str, title: str, output_path: str) -> None:
    """Render a phylogenetic tree from a Newick string and save as PNG."""
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    tree = Phylo.read(StringIO(newick), "newick")
    fig, ax = plt.subplots(figsize=(10, max(6, len(list(tree.get_terminals())) * 0.3)))
    Phylo.draw(tree, axes=ax, do_show=False)
    ax.set_title(title, fontsize=13, fontweight="bold")
    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Tree saved to {output_path}")


def plot_runtime_comparison(df: pd.DataFrame, output_path: str) -> None:
    """Grouped bar chart of runtime per algorithm across dataset sizes."""
    os.makedirs(os.path.dirname(output_path), exist_ok=True)

    datasets = df["dataset"].tolist()
    x = np.arange(len(datasets))
    width = 0.25

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.bar(x - width, df["upgma_runtime_s"], width, label="UPGMA", color=COLORS["upgma"])
    ax.bar(x,         df["nj_runtime_s"],    width, label="NJ",    color=COLORS["nj"])
    ax.bar(x + width, df["ml_runtime_s"],    width, label="ML (FastTree)", color=COLORS["ml"])

    ax.set_xlabel("Dataset Size", fontsize=12)
    ax.set_ylabel("Runtime (seconds)", fontsize=12)
    ax.set_title("Runtime Comparison: UPGMA vs NJ vs ML", fontsize=13, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(datasets)
    ax.legend()
    ax.grid(axis="y", linestyle="--", alpha=0.5)
    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Runtime chart saved to {output_path}")


def plot_rf_distances(df: pd.DataFrame, output_path: str) -> None:
    """Grouped bar chart of Robinson-Foulds distances across dataset sizes."""
    os.makedirs(os.path.dirname(output_path), exist_ok=True)

    datasets = df["dataset"].tolist()
    x = np.arange(len(datasets))
    width = 0.28

    fig, ax = plt.subplots(figsize=(9, 5))

    rf_cols = {
        "RF(UPGMA, NJ)": ("rf_upgma_vs_nj", "#7FB3D3"),
        "RF(UPGMA, ML)": ("rf_upgma_vs_ml", "#A9D18E"),
        "RF(NJ, ML)":    ("rf_nj_vs_ml",    "#F4A460"),
    }

    offsets = [-width, 0, width]
    for (label, (col, color)), offset in zip(rf_cols.items(), offsets):
        vals = pd.to_numeric(df[col], errors="coerce").fillna(0).tolist()
        ax.bar(x + offset, vals, width, label=label, color=color)

    ax.set_xlabel("Dataset Size", fontsize=12)
    ax.set_ylabel("Robinson-Foulds Distance", fontsize=12)
    ax.set_title("Tree Topology Similarity: Robinson-Foulds Distances", fontsize=13, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(datasets)
    ax.legend()
    ax.grid(axis="y", linestyle="--", alpha=0.5)
    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  RF distance chart saved to {output_path}")


def plot_scalability(df: pd.DataFrame, output_path: str) -> None:
    """Line chart showing how runtime scales with number of sequences."""
    os.makedirs(os.path.dirname(output_path), exist_ok=True)

    fig, ax = plt.subplots(figsize=(8, 5))
    ns = df["n_sequences"].tolist()

    ax.plot(ns, df["upgma_runtime_s"], "o-", label="UPGMA", color=COLORS["upgma"])
    ax.plot(ns, df["nj_runtime_s"],    "s-", label="NJ",    color=COLORS["nj"])
    ax.plot(ns, df["ml_runtime_s"],    "^-", label="ML (FastTree)", color=COLORS["ml"])

    ax.set_xlabel("Number of Sequences", fontsize=12)
    ax.set_ylabel("Runtime (seconds)", fontsize=12)
    ax.set_title("Runtime Scalability by Dataset Size", fontsize=13, fontweight="bold")
    ax.legend()
    ax.grid(linestyle="--", alpha=0.5)
    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Scalability chart saved to {output_path}")


def plot_bootstrap_comparison(df: pd.DataFrame, output_path: str) -> None:
    """Grouped bar chart of mean bootstrap support (UPGMA vs NJ) per dataset size."""
    os.makedirs(os.path.dirname(output_path), exist_ok=True)

    datasets = df["dataset"].tolist()
    x = np.arange(len(datasets))
    width = 0.3

    upgma_vals = pd.to_numeric(df["upgma_mean_bootstrap"], errors="coerce").fillna(0).tolist()
    nj_vals    = pd.to_numeric(df["nj_mean_bootstrap"],    errors="coerce").fillna(0).tolist()

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.bar(x - width / 2, upgma_vals, width, label="UPGMA", color=COLORS["upgma"])
    ax.bar(x + width / 2, nj_vals,    width, label="NJ",    color=COLORS["nj"])

    ax.axhline(0.7, linestyle="--", color="gray", linewidth=1, label="0.70 threshold")
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("Dataset Size", fontsize=12)
    ax.set_ylabel("Mean Bootstrap Support", fontsize=12)
    ax.set_title("Bootstrap Support: UPGMA vs NJ", fontsize=13, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(datasets)
    ax.legend()
    ax.grid(axis="y", linestyle="--", alpha=0.5)
    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Bootstrap chart saved to {output_path}")


def plot_summary_table(df: pd.DataFrame, output_path: str) -> None:
    """Render the metrics DataFrame as a table image."""
    os.makedirs(os.path.dirname(output_path), exist_ok=True)

    display_cols = [
        "dataset", "n_sequences",
        "upgma_runtime_s", "nj_runtime_s", "ml_runtime_s",
        "rf_upgma_vs_nj", "rf_upgma_vs_ml", "rf_nj_vs_ml",
    ]
    col_labels = [
        "Dataset", "N Seqs",
        "UPGMA (s)", "NJ (s)", "ML (s)",
        "RF(UPGMA,NJ)", "RF(UPGMA,ML)", "RF(NJ,ML)",
    ]

    sub = df[display_cols].copy()
    for col in ["upgma_runtime_s", "nj_runtime_s", "ml_runtime_s"]:
        sub[col] = sub[col].map(lambda x: f"{x:.4f}")

    fig, ax = plt.subplots(figsize=(12, max(2, len(df) + 1)))
    ax.axis("off")
    tbl = ax.table(
        cellText=sub.values,
        colLabels=col_labels,
        cellLoc="center",
        loc="center",
    )
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(10)
    tbl.scale(1.2, 1.6)
    ax.set_title("Performance Summary", fontsize=13, fontweight="bold", pad=20)
    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Summary table saved to {output_path}")
