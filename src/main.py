"""
CS123A Bioinformatics Project — Main Pipeline Runner

Usage (from project root directory):
    python src/main.py
    python src/main.py --skip-download
    python src/main.py --datasets small medium
    python src/main.py --skip-ml

IMPORTANT: Run from the project root, not from inside src/.
All output paths are relative to the working directory.
"""

from __future__ import annotations

import argparse
import os
import sys

# Allow imports from src/ when running as: python src/main.py
sys.path.insert(0, os.path.join(os.path.dirname(__file__)))

from data_acquisition import download_datasets
from alignment import align_with_mafft, load_alignment, compute_distance_matrix, biopython_distance_matrix
from upgma import build_upgma_tree, build_upgma_tree_biopython, save_tree as save_upgma
from neighbor_joining import build_nj_tree, build_nj_tree_biopython, save_tree as save_nj
from maximum_likelihood import build_ml_tree, save_tree as save_ml
from evaluation import run_full_evaluation, measure_runtime, compute_rf_distance, compute_bootstrap_support
from visualization import (
    draw_tree,
    plot_runtime_comparison,
    plot_rf_distances,
    plot_scalability,
    plot_bootstrap_comparison,
    plot_summary_table,
)

# Directories — all relative to working directory (project root)
RAW_DIR     = os.path.join("data", "raw")
ALIGNED_DIR = os.path.join("data", "aligned")
TREES_DIR   = os.path.join("results", "trees")
FIGURES_DIR = os.path.join("results", "figures")
METRICS_DIR = os.path.join("results", "metrics")

ALL_DATASETS = ["small", "medium", "large"]


def parse_args():
    parser = argparse.ArgumentParser(description="Phylogenetic Tree Building Algorithm Comparison")
    parser.add_argument(
        "--datasets", nargs="+", choices=ALL_DATASETS, default=ALL_DATASETS,
        help="Which dataset sizes to process (default: all three)",
    )
    parser.add_argument(
        "--skip-download", action="store_true",
        help="Skip NCBI download; use existing files in data/raw/",
    )
    parser.add_argument(
        "--skip-ml", action="store_true",
        help="Skip Maximum Likelihood step (FastTree)",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    selected = args.datasets

    print("=" * 60)
    print("CS123A Phylogenetic Tree Building — Full Pipeline")
    print("=" * 60)

    # ------------------------------------------------------------------ #
    # Step 1: Download data
    # ------------------------------------------------------------------ #
    print("\n[1/5] Data Acquisition")
    if args.skip_download:
        print("  Skipping download (--skip-download flag set)")
        raw_paths = {s: os.path.join(RAW_DIR, f"{s}.fasta") for s in selected}
    else:
        all_raw = download_datasets(RAW_DIR)
        raw_paths = {s: all_raw[s] for s in selected if s in all_raw}

    # ------------------------------------------------------------------ #
    # Step 2: Align sequences
    # ------------------------------------------------------------------ #
    print("\n[2/5] Sequence Alignment (MAFFT)")
    aligned_paths: dict[str, str] = {}
    for size in selected:
        raw = raw_paths.get(size)
        if not raw or not os.path.exists(raw):
            print(f"  WARNING: raw FASTA not found for '{size}', skipping")
            continue
        try:
            aligned_paths[size] = align_with_mafft(raw, ALIGNED_DIR)
        except RuntimeError as e:
            print(f"  ERROR: {e}")
            sys.exit(1)

    if not aligned_paths:
        print("ERROR: No aligned datasets available. Exiting.")
        sys.exit(1)

    # ------------------------------------------------------------------ #
    # Step 3: Build trees
    # ------------------------------------------------------------------ #
    print("\n[3/5] Building Trees")
    ml_results: dict[str, tuple] = {}

    for size, aligned_path in aligned_paths.items():
        print(f"\n  Dataset: {size}")
        alignment = load_alignment(aligned_path)
        names_list = [r.id for r in alignment]
        _, matrix = compute_distance_matrix(alignment)
        bp_dm = biopython_distance_matrix(alignment)

        # UPGMA
        upgma_newick, upgma_t = measure_runtime(build_upgma_tree, names_list, matrix)
        upgma_path = save_upgma(upgma_newick, TREES_DIR, size)
        print(f"    UPGMA ({upgma_t:.4f}s) → {upgma_path}")

        # UPGMA validation (BioPython reference)
        upgma_ref = build_upgma_tree_biopython(bp_dm)
        rf_val = compute_rf_distance(upgma_newick, upgma_ref)
        print(f"    UPGMA validation RF vs BioPython reference: {rf_val}")

        # NJ
        nj_newick, nj_t = measure_runtime(build_nj_tree, names_list, matrix)
        nj_path = save_nj(nj_newick, TREES_DIR, size)
        print(f"    NJ    ({nj_t:.4f}s) → {nj_path}")

        # NJ validation
        nj_ref = build_nj_tree_biopython(bp_dm)
        rf_nj_val = compute_rf_distance(nj_newick, nj_ref)
        print(f"    NJ    validation RF vs BioPython reference: {rf_nj_val}")

        # ML
        if not args.skip_ml:
            ml_newick, ml_t = build_ml_tree(aligned_path)
            if ml_newick:
                ml_path = save_ml(ml_newick, TREES_DIR, size)
                print(f"    ML    ({ml_t:.4f}s) → {ml_path}")
                ml_results[size] = (ml_newick, ml_t)
            else:
                ml_results[size] = (None, 0.0)
        else:
            ml_results[size] = (None, 0.0)

    # ------------------------------------------------------------------ #
    # Step 3.5: Bootstrap Support
    # ------------------------------------------------------------------ #
    print("\n[3.5/5] Bootstrap Support (this may take a few minutes...)")
    bootstrap_results: dict[str, dict] = {}
    for size, aligned_path in aligned_paths.items():
        # Use fewer replicates on larger datasets to keep runtime reasonable
        n_reps = 100 if size == "small" else 50
        print(f"  {size}: UPGMA bootstrap ({n_reps} replicates)...")
        bootstrap_results[f"{size}_upgma"] = compute_bootstrap_support(aligned_path, "upgma", n_reps)
        print(f"  {size}: NJ bootstrap ({n_reps} replicates)...")
        bootstrap_results[f"{size}_nj"] = compute_bootstrap_support(aligned_path, "nj", n_reps)

    # ------------------------------------------------------------------ #
    # Step 4: Evaluate
    # ------------------------------------------------------------------ #
    print("\n[4/5] Evaluation")
    df = run_full_evaluation(
        dataset_paths=raw_paths,
        aligned_paths=aligned_paths,
        ml_results=ml_results,
        trees_dir=TREES_DIR,
        metrics_dir=METRICS_DIR,
        bootstrap_results=bootstrap_results,
    )

    if df.empty:
        print("  No evaluation results to plot. Exiting.")
        return

    # ------------------------------------------------------------------ #
    # Step 5: Visualize
    # ------------------------------------------------------------------ #
    print("\n[5/5] Visualizations")

    # Tree diagrams
    for size, aligned_path in aligned_paths.items():
        alignment = load_alignment(aligned_path)
        names_list = [r.id for r in alignment]
        _, matrix = compute_distance_matrix(alignment)

        upgma_nwk = build_upgma_tree(names_list, matrix)
        draw_tree(
            upgma_nwk,
            f"UPGMA Tree — {size} dataset ({len(names_list)} sequences)",
            os.path.join(FIGURES_DIR, f"tree_upgma_{size}.png"),
        )

        nj_nwk = build_nj_tree(names_list, matrix)
        draw_tree(
            nj_nwk,
            f"NJ Tree — {size} dataset ({len(names_list)} sequences)",
            os.path.join(FIGURES_DIR, f"tree_nj_{size}.png"),
        )

        ml_nwk, _ = ml_results.get(size, (None, 0.0))
        if ml_nwk:
            draw_tree(
                ml_nwk,
                f"ML Tree — {size} dataset ({len(names_list)} sequences)",
                os.path.join(FIGURES_DIR, f"tree_ml_{size}.png"),
            )

    # Comparison charts
    plot_runtime_comparison(df, os.path.join(FIGURES_DIR, "runtime_comparison.png"))
    plot_rf_distances(df, os.path.join(FIGURES_DIR, "rf_distances.png"))
    plot_scalability(df, os.path.join(FIGURES_DIR, "scalability.png"))
    plot_bootstrap_comparison(df, os.path.join(FIGURES_DIR, "bootstrap_comparison.png"))
    plot_summary_table(df, os.path.join(FIGURES_DIR, "summary_table.png"))

    print("\n" + "=" * 60)
    print("Pipeline complete.")
    print(f"  Trees   → {TREES_DIR}/")
    print(f"  Figures → {FIGURES_DIR}/")
    print(f"  Metrics → {METRICS_DIR}/")
    print("=" * 60)


if __name__ == "__main__":
    main()
