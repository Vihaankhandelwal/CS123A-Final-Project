"""Evaluation framework: runtime measurement, Robinson-Foulds distance, bootstrap support."""
from __future__ import annotations

import os
import time
import random
import numpy as np
import pandas as pd
import dendropy
from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

from alignment import compute_distance_matrix, biopython_distance_matrix, load_alignment
from upgma import build_upgma_tree
from neighbor_joining import build_nj_tree


# ---------------------------------------------------------------------------
# Runtime measurement
# ---------------------------------------------------------------------------

def measure_runtime(func, *args, **kwargs) -> tuple:
    """
    Call func(*args, **kwargs) and return (result, elapsed_seconds).
    """
    t0 = time.perf_counter()
    result = func(*args, **kwargs)
    elapsed = time.perf_counter() - t0
    return result, elapsed


# ---------------------------------------------------------------------------
# Robinson-Foulds distance
# ---------------------------------------------------------------------------

def compute_rf_distance(newick1: str, newick2: str) -> int:
    """
    Compute the symmetric (Robinson-Foulds) distance between two trees.
    Trees must share the same leaf labels.
    Returns the RF distance (number of non-shared bipartitions).
    """
    try:
        # Both trees must share a TaxonNamespace for DendroPy comparison
        tns = dendropy.TaxonNamespace()
        t1 = dendropy.Tree.get(data=newick1, schema="newick", taxon_namespace=tns)
        t2 = dendropy.Tree.get(data=newick2, schema="newick", taxon_namespace=tns)
        t1.encode_bipartitions()
        t2.encode_bipartitions()
        return dendropy.calculate.treecompare.symmetric_difference(t1, t2)
    except Exception as e:
        print(f"  WARNING: RF distance computation failed: {e}")
        return -1


# ---------------------------------------------------------------------------
# Bootstrap support
# ---------------------------------------------------------------------------

def _resample_alignment(alignment: MultipleSeqAlignment) -> MultipleSeqAlignment:
    """Generate one bootstrap replicate by sampling columns with replacement."""
    length = alignment.get_alignment_length()
    cols = [random.randint(0, length - 1) for _ in range(length)]
    new_seqs = []
    for record in alignment:
        new_seq = "".join(str(record.seq)[c] for c in cols)
        new_seqs.append(SeqRecord(Seq(new_seq), id=record.id, description=""))
    return MultipleSeqAlignment(new_seqs)


def compute_bootstrap_support(
    aligned_fasta: str,
    algorithm: str = "nj",
    n_replicates: int = 100,
) -> dict[frozenset, float]:
    """
    Estimate bootstrap support for each bipartition in a tree.

    Parameters
    ----------
    aligned_fasta : path to aligned FASTA
    algorithm     : 'nj' or 'upgma'
    n_replicates  : number of bootstrap replicates

    Returns
    -------
    Dict mapping frozenset of leaf names to bootstrap proportion [0, 1]
    """
    alignment = load_alignment(aligned_fasta)
    bipartition_counts: dict[frozenset, int] = {}

    for rep in range(n_replicates):
        resampled = _resample_alignment(alignment)
        names_list = [r.id for r in resampled]
        _, matrix = compute_distance_matrix(resampled)

        if algorithm == "upgma":
            newick = build_upgma_tree(names_list, matrix)
        else:
            newick = build_nj_tree(names_list, matrix)

        try:
            tree = dendropy.Tree.get(data=newick, schema="newick")
            tree.encode_bipartitions()
            for edge in tree.edges():
                if edge.bipartition is None:
                    continue
                leaf_set = frozenset(
                    t.taxon.label for t in tree.leaf_node_iter()
                    if edge.bipartition.is_compatible_with(t.edge.bipartition)
                )
                bipartition_counts[leaf_set] = bipartition_counts.get(leaf_set, 0) + 1
        except Exception:
            continue

    return {bp: count / n_replicates for bp, count in bipartition_counts.items()}


# ---------------------------------------------------------------------------
# Full evaluation run
# ---------------------------------------------------------------------------

def _bootstrap_summary(bp_dict: dict) -> tuple[float, float]:
    """Return (mean_support, pct_high_support>=0.7) for a bootstrap result dict."""
    if not bp_dict:
        return 0.0, 0.0
    vals = list(bp_dict.values())
    mean_support = sum(vals) / len(vals)
    pct_high = sum(1 for v in vals if v >= 0.7) / len(vals)
    return round(mean_support, 4), round(pct_high, 4)


def run_full_evaluation(
    dataset_paths: dict[str, str],
    aligned_paths: dict[str, str],
    ml_results: dict[str, tuple[str | None, float]],
    trees_dir: str,
    metrics_dir: str,
    bootstrap_results: dict[str, dict] | None = None,
) -> pd.DataFrame:
    """
    Run UPGMA and NJ on each dataset, measure runtimes, compute RF distances vs ML,
    and summarise bootstrap support if provided.
    Returns a DataFrame and saves CSV to metrics_dir.

    bootstrap_results keys: "{size}_upgma" and "{size}_nj"
    """
    os.makedirs(metrics_dir, exist_ok=True)
    bootstrap_results = bootstrap_results or {}
    rows = []

    for size, aligned_path in aligned_paths.items():
        if not os.path.exists(aligned_path):
            print(f"  Skipping {size}: aligned file not found at {aligned_path}")
            continue

        print(f"\n  Evaluating on '{size}' dataset...")
        alignment = load_alignment(aligned_path)
        names_list = [r.id for r in alignment]
        _, matrix = compute_distance_matrix(alignment)
        bp_dm = biopython_distance_matrix(alignment)

        # UPGMA
        upgma_newick, upgma_time = measure_runtime(build_upgma_tree, names_list, matrix)
        print(f"    UPGMA runtime: {upgma_time:.4f}s")

        # NJ
        nj_newick, nj_time = measure_runtime(build_nj_tree, names_list, matrix)
        print(f"    NJ    runtime: {nj_time:.4f}s")

        # ML
        ml_newick, ml_time = ml_results.get(size, (None, 0.0))
        print(f"    ML    runtime: {ml_time:.4f}s" if ml_newick else "    ML: skipped")

        # RF distances
        rf_upgma_ml = compute_rf_distance(upgma_newick, ml_newick) if ml_newick else None
        rf_nj_ml = compute_rf_distance(nj_newick, ml_newick) if ml_newick else None
        rf_upgma_nj = compute_rf_distance(upgma_newick, nj_newick)

        # Bootstrap summaries
        upgma_mean_bs, upgma_pct_high = _bootstrap_summary(bootstrap_results.get(f"{size}_upgma", {}))
        nj_mean_bs, nj_pct_high = _bootstrap_summary(bootstrap_results.get(f"{size}_nj", {}))

        row = {
            "dataset": size,
            "n_sequences": len(names_list),
            "upgma_runtime_s": round(upgma_time, 6),
            "nj_runtime_s": round(nj_time, 6),
            "ml_runtime_s": round(ml_time, 6),
            "rf_upgma_vs_nj": rf_upgma_nj,
            "rf_upgma_vs_ml": rf_upgma_ml,
            "rf_nj_vs_ml": rf_nj_ml,
            "upgma_mean_bootstrap": upgma_mean_bs,
            "nj_mean_bootstrap": nj_mean_bs,
            "upgma_pct_high_support": upgma_pct_high,
            "nj_pct_high_support": nj_pct_high,
        }
        rows.append(row)
        print(f"    RF(UPGMA,NJ)={rf_upgma_nj}  RF(UPGMA,ML)={rf_upgma_ml}  RF(NJ,ML)={rf_nj_ml}")
        print(f"    Bootstrap — UPGMA mean={upgma_mean_bs:.2f} (≥0.7: {upgma_pct_high:.0%})  "
              f"NJ mean={nj_mean_bs:.2f} (≥0.7: {nj_pct_high:.0%})")

    df = pd.DataFrame(rows)
    csv_path = os.path.join(metrics_dir, "comparison_results.csv")
    df.to_csv(csv_path, index=False)
    print(f"\n  Results saved to {csv_path}")
    return df
