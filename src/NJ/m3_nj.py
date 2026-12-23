"""M3 module: Neighbor-Joining & UPGMA-vs-NJ comparison (extracted from M3/neighbor-joining-and-compare.ipynb).

Preserves M3's exact self-implemented Saitou-Nei (1987) Neighbor-Joining
algorithm and unrooted-split vs rooted-clade comparison logic.
"""

from __future__ import annotations

import math
from typing import Dict, FrozenSet, List, Optional, Set
import numpy as np

from ..UPGMA.m2_upgma import normalize_alignment, pairwise_distances


class NJNode:
    __slots__ = ("name", "children", "branch_length")

    def __init__(
        self,
        name: Optional[str] = None,
        children: Optional[List["NJNode"]] = None,
        branch_length: float = 0.0,
    ):
        self.name = name
        self.children = children if children is not None else []
        self.branch_length = branch_length

    def is_leaf(self) -> bool:
        return len(self.children) == 0

    def leaves(self) -> List["NJNode"]:
        if self.is_leaf():
            return [self]
        out: List[NJNode] = []
        for c in self.children:
            out.extend(c.leaves())
        return out

    def to_newick(self) -> str:
        if self.is_leaf():
            return f"{self.name}:{self.branch_length:.6f}"
        inner = ",".join(c.to_newick() for c in self.children)
        return f"({inner}):{self.branch_length:.6f}"


def neighbor_joining(dist_matrix: np.ndarray, labels: List[str]) -> NJNode:
    """Construct unrooted Neighbor-Joining tree (exact M3 implementation)."""
    n = len(labels)
    if n < 2:
        raise ValueError("NJ need at least two sequences.")
    if dist_matrix.shape != (n, n):
        raise ValueError("The shape of distance matrix does not match the number of labels.")

    D_arr = dist_matrix.astype(float).copy()
    np.fill_diagonal(D_arr, 0.0)
    active: List[NJNode] = [NJNode(name=lab) for lab in labels]
    D = D_arr.tolist()

    while len(active) > 2:
        m = len(active)
        r = [sum(D[i][j] for j in range(m) if j != i) for i in range(m)]
        best = (0, 1)
        best_q = math.inf
        for i in range(m):
            for j in range(i + 1, m):
                q = (m - 2) * D[i][j] - r[i] - r[j]
                if q < best_q:
                    best_q, best = q, (i, j)
        i, j = best

        d_iu = 0.5 * D[i][j] + (r[i] - r[j]) / (2 * (m - 2))
        d_ju = D[i][j] - d_iu

        node_i, node_j = active[i], active[j]
        node_i.branch_length = d_iu
        node_j.branch_length = d_ju
        u = NJNode(children=[node_i, node_j])

        remaining = [k for k in range(m) if k not in (i, j)]
        new_row = [0.5 * (D[i][k] + D[j][k] - D[i][j]) for k in remaining]

        new_D = [[0.0] * (m - 1) for _ in range(m - 1)]
        for a_idx, a in enumerate(remaining):
            for b_idx, b in enumerate(remaining):
                new_D[a_idx][b_idx] = 0.0 if a_idx == b_idx else D[a][b]
        for a_idx in range(m - 2):
            new_D[a_idx][m - 2] = new_row[a_idx]
            new_D[m - 2][a_idx] = new_row[a_idx]

        active = [active[k] for k in remaining] + [u]
        D = new_D

    if len(active) == 2:
        a, b = active
        d_ab = D[0][1]
        a.branch_length = d_ab / 2.0
        b.branch_length = d_ab / 2.0
        root = NJNode(children=[a, b])
    else:
        a = active[0]
        a.branch_length = 0.0
        root = a
    return root


def splits_of_unrooted(root: NJNode) -> Set[FrozenSet[str]]:
    all_leaves = frozenset(l.name for l in root.leaves() if l.name is not None)
    n = len(all_leaves)
    out: Set[FrozenSet[str]] = set()

    def canon(side: FrozenSet[str]) -> FrozenSet[str]:
        other = all_leaves - side
        if len(side) < len(other):
            return side
        if len(other) < len(side):
            return other
        small = min(all_leaves)
        return side if small in side else other

    def dfs(u: NJNode) -> None:
        for c in u.children:
            side = frozenset(l.name for l in c.leaves() if l.name is not None)
            if 1 < len(side) < n - 1:
                out.add(canon(side))
            dfs(c)

    dfs(root)
    return out


def compare_upgma_vs_nj(
    upgma_clades: Set[FrozenSet[str]],
    nj_splits: Set[FrozenSet[str]],
) -> Dict[str, List[FrozenSet[str]]]:
    """Compare rooted UPGMA clades against unrooted NJ splits (exact M3 logic)."""
    all_leaves_set = set()
    for s in upgma_clades | nj_splits:
        all_leaves_set |= set(s)
    all_leaves = frozenset(all_leaves_set)

    def canon(side: FrozenSet[str]) -> FrozenSet[str]:
        other = all_leaves - side
        if len(side) < len(other):
            return side
        if len(other) < len(side):
            return other
        small = min(all_leaves)
        return side if small in side else other

    up_splits = {canon(c) for c in upgma_clades}
    nj_c = {canon(s) for s in nj_splits}
    sort_key = lambda s: (len(s), sorted(s))
    return {
        "common": sorted(up_splits & nj_c, key=sort_key),
        "upgma_only": sorted(up_splits - nj_c, key=sort_key),
        "nj_only": sorted(nj_c - up_splits, key=sort_key),
    }


def build_nj_newick(aln: Dict[str, str]) -> str:
    """M3 -> M4 interface: compute M2 p-distance (8-decimal handoff) and build M3 NJ Newick."""
    norm_aln = normalize_alignment(aln)
    labels, D_list = pairwise_distances(norm_aln, kind="p")
    # Match M2/dist.csv float_format='%.8f' handoff so NJ ties break identically to M3/nj.nwk
    D_arr = np.round(np.array(D_list, dtype=float), 8)
    root = neighbor_joining(D_arr, labels)
    return root.to_newick() + ";"
