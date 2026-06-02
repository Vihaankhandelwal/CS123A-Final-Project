"""Neighbor-Joining (NJ) algorithm implementation."""
from __future__ import annotations

import os
import numpy as np
from io import StringIO
from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceTreeConstructor


# ---------------------------------------------------------------------------
# From-scratch implementation
# ---------------------------------------------------------------------------

class _NJNode:
    """Node in the NJ tree."""
    def __init__(self, name: str | None):
        self.name = name
        self.children: list[tuple["_NJNode", float]] = []  # (child, branch_length)


def _to_newick_nj(node: _NJNode) -> str:
    if not node.children:
        return node.name
    parts = []
    for child, bl in node.children:
        child_str = _to_newick_nj(child)
        parts.append(f"{child_str}:{bl:.6f}")
    label = node.name if node.name else ""
    return f"({','.join(parts)}){label}"


def build_nj_tree(names: list[str], matrix: np.ndarray) -> str:
    """
    Build a Neighbor-Joining tree from scratch.

    Parameters
    ----------
    names  : sequence labels corresponding to matrix rows/columns
    matrix : symmetric n×n distance matrix (diagonal = 0)

    Returns
    -------
    Newick string of the resulting unrooted tree
    """
    n = len(names)
    nodes = [_NJNode(name=n_) for n_ in names]
    dist = matrix.copy().astype(float)
    active = list(range(n))

    while len(active) > 3:
        n_active = len(active)
        # Compute row sums and Q-matrix
        row_sum = np.array([sum(dist[i][j] for j in active) for i in active])
        # Q[a_idx][b_idx] = (n-2)*d(i,j) - row_sum[a_idx] - row_sum[b_idx]
        min_q = np.inf
        min_a = min_b = -1
        for a_idx in range(n_active):
            for b_idx in range(a_idx + 1, n_active):
                i = active[a_idx]
                j = active[b_idx]
                q = (n_active - 2) * dist[i][j] - row_sum[a_idx] - row_sum[b_idx]
                if q < min_q:
                    min_q = q
                    min_a, min_b = a_idx, b_idx

        i = active[min_a]
        j = active[min_b]

        # Branch lengths from i and j to new node u
        d_ij = dist[i][j]
        if n_active > 2:
            bl_i = d_ij / 2 + (row_sum[min_a] - row_sum[min_b]) / (2 * (n_active - 2))
            bl_j = d_ij - bl_i
        else:
            bl_i = bl_j = d_ij / 2

        bl_i = max(bl_i, 0.0)
        bl_j = max(bl_j, 0.0)

        # Create new internal node
        new_node = _NJNode(name=None)
        new_node.children.append((nodes[i], bl_i))
        new_node.children.append((nodes[j], bl_j))
        new_idx = len(nodes)
        nodes.append(new_node)

        # Update distances: d(u, k) = (d(i,k) + d(j,k) - d(i,j)) / 2
        new_row = np.zeros(new_idx + 1)
        for k in active:
            if k == i or k == j:
                continue
            new_row[k] = (dist[i][k] + dist[j][k] - dist[i][j]) / 2.0

        dist = np.pad(dist, ((0, 1), (0, 1)))
        dist[new_idx, :new_idx] = new_row[:new_idx]
        dist[:new_idx, new_idx] = new_row[:new_idx]

        active.remove(i)
        active.remove(j)
        active.append(new_idx)

    # Connect the final 3 nodes
    if len(active) == 3:
        a, b, c = active
        d_ab = dist[a][b]
        d_ac = dist[a][c]
        d_bc = dist[b][c]
        bl_a = (d_ab + d_ac - d_bc) / 2
        bl_b = (d_ab + d_bc - d_ac) / 2
        bl_c = (d_ac + d_bc - d_ab) / 2
        root = _NJNode(name=None)
        root.children = [
            (nodes[a], max(bl_a, 0.0)),
            (nodes[b], max(bl_b, 0.0)),
            (nodes[c], max(bl_c, 0.0)),
        ]
    elif len(active) == 2:
        a, b = active
        root = _NJNode(name=None)
        root.children = [
            (nodes[a], dist[a][b] / 2),
            (nodes[b], dist[a][b] / 2),
        ]
    else:
        root = nodes[active[0]]

    newick = _to_newick_nj(root) + ";"
    return newick


# ---------------------------------------------------------------------------
# BioPython reference implementation (for validation)
# ---------------------------------------------------------------------------

def build_nj_tree_biopython(bp_distance_matrix) -> str:
    """Build NJ tree using BioPython's DistanceTreeConstructor. Returns Newick string."""
    constructor = DistanceTreeConstructor()
    tree = constructor.nj(bp_distance_matrix)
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
    path = os.path.join(trees_dir, f"nj{tag}_{dataset_name}.nwk")
    with open(path, "w") as f:
        f.write(newick)
    return path
