"""UPGMA (Unweighted Pair Group Method with Arithmetic Mean) implementation."""
from __future__ import annotations

import os
import numpy as np
from io import StringIO
from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceTreeConstructor


# ---------------------------------------------------------------------------
# From-scratch implementation
# ---------------------------------------------------------------------------

class _Node:
    """Internal node for the UPGMA dendrogram."""
    def __init__(self, name: str | None, left=None, right=None, height: float = 0.0, size: int = 1):
        self.name = name
        self.left = left
        self.right = right
        self.height = height
        self.size = size


def _to_newick(node: _Node, parent_height: float = None) -> str:
    if parent_height is None:
        parent_height = node.height
    branch_len = parent_height - node.height
    if node.left is None:
        return f"{node.name}:{branch_len:.6f}"
    left_str = _to_newick(node.left, node.height)
    right_str = _to_newick(node.right, node.height)
    return f"({left_str},{right_str}):{branch_len:.6f}"


def build_upgma_tree(names: list[str], matrix: np.ndarray) -> str:
    """
    Build a UPGMA tree from scratch.

    Parameters
    ----------
    names  : sequence labels corresponding to matrix rows/columns
    matrix : symmetric n×n distance matrix (diagonal = 0)

    Returns
    -------
    Newick string of the resulting rooted tree
    """
    n = len(names)
    nodes = [_Node(name=names[i], size=1) for i in range(n)]
    dist = matrix.copy().astype(float)

    active = list(range(n))

    while len(active) > 1:
        # Find pair with minimum distance
        min_d = np.inf
        min_i = min_j = -1
        for a_idx, i in enumerate(active):
            for b_idx, j in enumerate(active):
                if b_idx <= a_idx:
                    continue
                if dist[i][j] < min_d:
                    min_d = dist[i][j]
                    min_i, min_j = i, j

        height = min_d / 2.0
        new_node = _Node(
            name=None,
            left=nodes[min_i],
            right=nodes[min_j],
            height=height,
            size=nodes[min_i].size + nodes[min_j].size,
        )

        # Add new row/column with weighted average distances
        new_idx = len(nodes)
        nodes.append(new_node)

        new_row = np.zeros(new_idx + 1)
        si = nodes[min_i].size
        sj = nodes[min_j].size
        for k in active:
            if k == min_i or k == min_j:
                continue
            new_row[k] = (si * dist[min_i][k] + sj * dist[min_j][k]) / (si + sj)

        # Expand distance matrix
        dist = np.pad(dist, ((0, 1), (0, 1)))
        dist[new_idx, :new_idx] = new_row[:new_idx]
        dist[:new_idx, new_idx] = new_row[:new_idx]

        active.remove(min_i)
        active.remove(min_j)
        active.append(new_idx)

    root = nodes[active[0]]
    newick = _to_newick(root, root.height) + ";"
    return newick


# ---------------------------------------------------------------------------
# BioPython reference implementation (for validation)
# ---------------------------------------------------------------------------

def build_upgma_tree_biopython(bp_distance_matrix) -> str:
    """Build UPGMA tree using BioPython's DistanceTreeConstructor. Returns Newick string."""
    constructor = DistanceTreeConstructor()
    tree = constructor.upgma(bp_distance_matrix)
    handle = StringIO()
    Phylo.write(tree, handle, "newick")
    return handle.getvalue().strip()


# ---------------------------------------------------------------------------
# Save helper
# ---------------------------------------------------------------------------

def save_tree(newick: str, trees_dir: str, dataset_name: str, suffix: str = "") -> str:
    """Write a Newick string to results/trees/ and return the file path."""
    os.makedirs(trees_dir, exist_ok=True)
    tag = f"_{suffix}" if suffix else ""
    path = os.path.join(trees_dir, f"upgma{tag}_{dataset_name}.nwk")
    with open(path, "w") as f:
        f.write(newick)
    return path
