"""Sequence alignment and distance matrix construction."""

import os
import subprocess
import shutil
import numpy as np
from Bio import SeqIO, AlignIO
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceMatrix


def align_with_mafft(fasta_path: str, aligned_dir: str) -> str:
    """Run MAFFT on fasta_path; write aligned FASTA to aligned_dir. Returns output path."""
    os.makedirs(aligned_dir, exist_ok=True)
    basename = os.path.basename(fasta_path)
    out_path = os.path.join(aligned_dir, basename)

    if os.path.exists(out_path):
        print(f"  [skip] alignment already exists at {out_path}")
        return out_path

    if shutil.which("mafft") is None:
        raise RuntimeError(
            "MAFFT is not installed or not on PATH.\n"
            "Install with: brew install mafft  OR  conda install -c bioconda mafft"
        )

    print(f"  Aligning {fasta_path} with MAFFT...")
    with open(out_path, "w") as out_f:
        subprocess.run(
            ["mafft", "--auto", "--quiet", fasta_path],
            stdout=out_f,
            check=True,
        )
    print(f"  Aligned FASTA written to {out_path}")
    return out_path


def load_alignment(aligned_fasta: str):
    """Return a MultipleSeqAlignment object."""
    return AlignIO.read(aligned_fasta, "fasta")


def compute_distance_matrix(alignment) -> tuple[list[str], np.ndarray]:
    """
    Compute a pairwise distance matrix from an alignment.
    Returns (names, matrix) where matrix[i][j] is the fractional distance.
    Uses the 'identity' model (fraction of differing sites).
    """
    calculator = DistanceCalculator("identity")
    dm = calculator.get_distance(alignment)
    names = dm.names
    n = len(names)
    matrix = np.zeros((n, n))
    for i in range(n):
        for j in range(i):
            matrix[i][j] = dm[names[i], names[j]]
            matrix[j][i] = matrix[i][j]
    return names, matrix


def biopython_distance_matrix(alignment) -> DistanceMatrix:
    """Return BioPython DistanceMatrix for use with built-in constructors."""
    calculator = DistanceCalculator("identity")
    return calculator.get_distance(alignment)
