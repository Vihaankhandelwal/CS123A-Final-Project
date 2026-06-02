"""Maximum Likelihood tree construction using FastTree."""
from __future__ import annotations

import os
import shutil
import subprocess
import time


def build_ml_tree(aligned_fasta_path: str) -> tuple[str | None, float]:
    """
    Run FastTree on an aligned FASTA file to produce an ML tree.

    Returns
    -------
    (newick_string, elapsed_seconds)
    Returns (None, 0.0) if FastTree is not installed.
    """
    if shutil.which("FastTree") is None and shutil.which("fasttree") is None:
        print(
            "  WARNING: FastTree not found on PATH. Skipping ML tree.\n"
            "  Install with: brew install fasttree  OR  conda install -c bioconda fasttree"
        )
        return None, 0.0

    cmd = shutil.which("FastTree") or shutil.which("fasttree")
    args = [cmd, "-nt", "-gtr", "-quiet", aligned_fasta_path]

    print(f"  Running FastTree on {aligned_fasta_path}...")
    t0 = time.perf_counter()
    result = subprocess.run(args, capture_output=True, text=True, check=True)
    elapsed = time.perf_counter() - t0

    newick = result.stdout.strip()
    return newick, elapsed


def save_tree(newick: str, trees_dir: str, dataset_name: str) -> str:
    """Write the ML Newick string to results/trees/ and return the file path."""
    os.makedirs(trees_dir, exist_ok=True)
    path = os.path.join(trees_dir, f"ml_{dataset_name}.nwk")
    with open(path, "w") as f:
        f.write(newick)
    return path
