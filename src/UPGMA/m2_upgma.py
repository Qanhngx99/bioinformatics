"""M2 module: p-distance matrix & UPGMA tree construction (extracted from M2/M2_UPGMA.ipynb).

Preserves M2's exact self-implemented algorithm, deterministic lexicographic
tie-breaking (TOL = 1e-9), and label normalization convention ('.' -> '_').
"""

from __future__ import annotations

from dataclasses import dataclass, field
from math import isfinite
import re
from typing import Dict, FrozenSet, List, Optional, Tuple

TOL = 1e-9
_LABEL_RE = re.compile(r"[A-Za-z0-9_]+")


def normalize_label(raw_label: str) -> str:
    """Normalize NCBI accession labels per M2/M3 convention ('.' -> '_')."""
    return raw_label.strip().replace(".", "_")


def normalize_alignment(aln: Dict[str, str]) -> Dict[str, str]:
    """Return a copy of alignment with M2/M3 normalized labels."""
    out: Dict[str, str] = {}
    for k, v in aln.items():
        nk = normalize_label(k)
        if nk in out:
            raise ValueError(f"DUPLICATE_LABEL after normalization: {nk}")
        out[nk] = v.upper()
    return out


@dataclass
class UPGMANode:
    name: Optional[str] = None
    length: Optional[float] = None
    children: List["UPGMANode"] = field(default_factory=list)
    height: float = 0.0

    def is_leaf(self) -> bool:
        return not self.children


def preorder(node: UPGMANode) -> List[UPGMANode]:
    out = [node]
    for c in node.children:
        out.extend(preorder(c))
    return out


def leaf_set(node: UPGMANode) -> FrozenSet[str]:
    if node.is_leaf():
        assert node.name is not None
        return frozenset([node.name])
    return frozenset().union(*(leaf_set(c) for c in node.children))


def fmt_length(x: float, decimals: int = 8) -> str:
    s = f"{x:.{decimals}f}".rstrip("0").rstrip(".")
    return "0" if s in ("", "-0") else s


def to_newick(root: UPGMANode, decimals: int = 8) -> str:
    """Serialize M2 UPGMA tree to Newick string (exact format as M2/upgma.nwk)."""
    out: List[str] = []

    def emit(v: UPGMANode, is_root: bool) -> None:
        if v.children:
            out.append("(")
            for i, c in enumerate(v.children):
                if i:
                    out.append(",")
                emit(c, False)
            out.append(")")
        if v.name:
            out.append(v.name)
        if not is_root and v.length is not None:
            out.append(":" + fmt_length(v.length, decimals=decimals))

    emit(root, True)
    out.append(";")
    return "".join(out)


def pair(x: str, y: str) -> Tuple[str, str]:
    return (x, y) if x < y else (y, x)


def check_matrix(labels: List[str], D: List[List[float]]) -> None:
    n = len(labels)
    if n < 2 or len(set(labels)) != n:
        raise ValueError("BAD_MATRIX: cần >= 2 nhãn duy nhất")
    if len(D) != n or any(len(row) != n for row in D):
        raise ValueError("BAD_MATRIX: D phải là n x n")
    for i in range(n):
        if abs(D[i][i]) > TOL:
            raise ValueError("BAD_MATRIX: đường chéo phải bằng 0")
        for j in range(n):
            x = D[i][j]
            if not isfinite(x) or x < 0:
                raise ValueError("BAD_MATRIX: phần tử phải hữu hạn và >= 0")
            if abs(x - D[j][i]) > TOL:
                raise ValueError("BAD_MATRIX: D phải đối xứng")


def make_table(labels: List[str], D: List[List[float]]) -> Dict[Tuple[str, str], float]:
    return {
        pair(labels[i], labels[j]): float(D[i][j])
        for i in range(len(labels))
        for j in range(i + 1, len(labels))
    }


def pairwise_distances(
    seqs: Dict[str, str],
    kind: str = "p",
) -> Tuple[List[str], List[List[float]]]:
    """Compute pairwise Hamming count or p-distance matrix (exact M2 logic)."""
    if kind not in ("count", "p"):
        raise ValueError("BAD_KIND: kind phải là 'count' hoặc 'p'")
    if len(seqs) < 2:
        raise ValueError("TOO_FEW_SEQUENCES: cần ít nhất 2 trình tự")

    labels = sorted(seqs)
    lengths = []

    for label in labels:
        seq = seqs[label]
        if not _LABEL_RE.fullmatch(label):
            raise ValueError(f"BAD_LABEL: {label}")
        if seq == "":
            raise ValueError(f"EMPTY_SEQUENCE: {label}")
        if any(ch not in "ACGT" for ch in seq):
            raise ValueError(f"INVALID_SYMBOL: {label}")
        lengths.append(len(seq))

    if len(set(lengths)) != 1:
        raise ValueError("UNEQUAL_LENGTH: các chuỗi phải cùng độ dài")

    L = lengths[0]
    n = len(labels)
    D: List[List[float]] = [[0.0 if kind == "p" else 0] * n for _ in range(n)]

    for i in range(n):
        s1 = seqs[labels[i]]
        for j in range(i + 1, n):
            s2 = seqs[labels[j]]
            d = sum(a != b for a, b in zip(s1, s2))
            value = (d / L) if kind == "p" else d
            D[i][j] = value
            D[j][i] = value

    return labels, D


def closest_pair(dist: Dict[Tuple[str, str], float]) -> Tuple[str, str, float]:
    """Select minimum-distance pair with M2's deterministic lexicographic tie-breaking."""
    if not dist:
        raise ValueError("EMPTY_TABLE: bảng khoảng cách rỗng")

    best_pair: Optional[Tuple[str, str]] = None
    best_dist: float = 0.0

    for key in sorted(dist):
        d = dist[key]
        if best_pair is None or d < best_dist - TOL:
            best_pair = key
            best_dist = d

    assert best_pair is not None
    a, b = best_pair
    return a, b, best_dist


def merged_distance(d_ac: float, d_bc: float, size_a: int, size_b: int) -> float:
    return (size_a * d_ac + size_b * d_bc) / (size_a + size_b)


def update_table(
    dist: Dict[Tuple[str, str], float],
    sizes: Dict[str, int],
    a: str,
    b: str,
) -> Dict[Tuple[str, str], float]:
    if not (a < b) or (a, b) not in dist:
        raise ValueError("BAD_MERGE: cần a < b và (a, b) phải có trong dist")

    clusters = set()
    for x, y in dist:
        clusters.add(x)
        clusters.add(y)
    others = clusters - {a, b}

    new = {
        key: value
        for key, value in dist.items()
        if a not in key and b not in key
    }

    for c in others:
        d_ac = dist[pair(a, c)]
        d_bc = dist[pair(b, c)]
        new[pair(a, c)] = merged_distance(d_ac, d_bc, sizes[a], sizes[b])

    return new


def upgma(labels: List[str], D: List[List[float]]) -> Tuple[UPGMANode, List[dict]]:
    """Construct rooted UPGMA tree (exact M2 implementation)."""
    check_matrix(labels, D)

    clusters = {x: frozenset([x]) for x in labels}
    nodes = {x: UPGMANode(x) for x in labels}
    table = make_table(labels, D)

    steps = []
    k = 0

    while len(clusters) > 1:
        a, b, delta = closest_pair(table)
        k += 1

        sizes = {x: len(clusters[x]) for x in clusters}
        left = nodes[a]
        right = nodes[b]
        h = delta / 2.0

        z = UPGMANode(name=f"N{k}", length=None, children=[left, right], height=h)
        left.length = h - left.height
        right.length = h - right.height

        steps.append({
            "step": k,
            "left": tuple(sorted(clusters[a])),
            "right": tuple(sorted(clusters[b])),
            "distance": delta,
            "height": h,
        })

        table = update_table(table, sizes, a, b)
        clusters[a] = clusters[a] | clusters.pop(b)
        nodes[a] = z
        del nodes[b]

    root = nodes[next(iter(nodes))]
    root.length = None
    return root, steps


def is_ultrametric(root: UPGMANode, tol: float = TOL) -> bool:
    leaf_depths: List[float] = []

    def visit(node: UPGMANode, depth: float) -> None:
        if node.is_leaf():
            leaf_depths.append(depth)
            return
        for child in node.children:
            edge = 0.0 if child.length is None else child.length
            visit(child, depth + edge)

    visit(root, 0.0)
    if len(leaf_depths) <= 1:
        return True
    ref = leaf_depths[0]
    return bool(all(abs(d - ref) <= tol for d in leaf_depths[1:]))


def tree_distances(root: UPGMANode, labels: List[str]) -> List[List[float]]:
    leaf_paths: Dict[str, List[Tuple[int, float]]] = {}

    def visit(node: UPGMANode, depth: float, path: List[Tuple[int, float]]) -> None:
        current_path = path + [(id(node), depth)]
        if node.is_leaf():
            assert node.name is not None
            leaf_paths[node.name] = current_path
            return
        for child in node.children:
            edge = 0.0 if child.length is None else child.length
            visit(child, depth + edge, current_path)

    visit(root, 0.0, [])

    n = len(labels)
    W = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            path_i = leaf_paths[labels[i]]
            path_j = leaf_paths[labels[j]]
            depth_i = path_i[-1][1]
            depth_j = path_j[-1][1]
            mrca_depth = 0.0
            for (node_i, dep_i), (node_j, _) in zip(path_i, path_j):
                if node_i != node_j:
                    break
                mrca_depth = dep_i
            dist = depth_i + depth_j - 2.0 * mrca_depth
            W[i][j] = dist
            W[j][i] = dist
    return W


def sse(D: List[List[float]], W: List[List[float]]) -> float:
    total = 0.0
    for i in range(len(D)):
        for j in range(i + 1, len(D)):
            diff = D[i][j] - W[i][j]
            total += diff * diff
    return total


def build_upgma_newick(aln: Dict[str, str]) -> str:
    """M2 -> M4 interface: compute p-distance and build UPGMA Newick string."""
    norm_aln = normalize_alignment(aln)
    labels, D = pairwise_distances(norm_aln, kind="p")
    root, _ = upgma(labels, D)
    return to_newick(root, decimals=8)
