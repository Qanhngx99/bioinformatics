"""M4: Bootstrap analysis and Majority-Rule Consensus Tree (self-implemented).

This module implements phylogenetic bootstrap resampling, branch frequency
counting (clades for rooted UPGMA trees; canonical splits for unrooted NJ
trees), majority-rule (>50%) consensus tree construction, and Newick
parsing/serialization in pure Python without external phylogenetic libraries.

Conventions agreed across M1-M4:
- Leaf labels are NCBI accession IDs (e.g., ``KX078485.1``).
- Default random seed is 42; default number of bootstrap replicates B = 100.
- UPGMA trees are treated as rooted (branches represented as clades).
- NJ trees are treated as unrooted (branches represented as canonical splits).
- Tree building is decoupled via ``build_tree(aln, method) -> newick_str``.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field
import random
from typing import Callable, Dict, FrozenSet, Iterable, List, Optional, Sequence, Set, Tuple

Alignment = Dict[str, str]
Branch = FrozenSet[str]
BuildTreeFn = Callable[[Alignment, str], str]

VALID_DNA = frozenset("ACGT")


# ---------------------------------------------------------------------------
# 1. FASTA I/O & Alignment Validation (Gap / Ambiguous Character Policy)
# ---------------------------------------------------------------------------

def read_fasta(path: str) -> Alignment:
    """Read a FASTA alignment file into an ordered dict {accession: sequence}.

    Headers are stripped to the first whitespace token (NCBI accession ID).
    Sequences are uppercased.
    """
    alignment: Alignment = {}
    current_id: Optional[str] = None
    chunks: List[str] = []

    with open(path, "r", encoding="utf-8") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    alignment[current_id] = "".join(chunks).upper()
                seq_id = line[1:].strip().split()[0]
                if not seq_id:
                    raise ValueError("Empty FASTA header encountered.")
                if seq_id in alignment:
                    raise ValueError(f"Duplicate sequence accession in FASTA: {seq_id}")
                current_id = seq_id
                chunks = []
            else:
                chunks.append(line)

        if current_id is not None:
            alignment[current_id] = "".join(chunks).upper()

    if not alignment:
        raise ValueError(f"No sequences found in FASTA file: {path}")
    return alignment


def validate_alignment(
    aln: Alignment,
    policy: str = "keep",
) -> Tuple[Alignment, Dict[str, object]]:
    """Validate alignment dimensions and apply an explicit gap/ambiguous policy.

    Parameters
    ----------
    aln : dict[str, str]
        Mapping of accession ID to aligned nucleotide sequence.
    policy : {'keep', 'drop_columns', 'strict_acgt'}
        - 'keep': preserve all columns as-is (default; data/aln.fasta has 0 gaps
          and 0 ambiguous bases, so all policies yield identical alignments).
        - 'drop_columns': remove any column containing a character outside A/C/G/T.
        - 'strict_acgt': raise ValueError if any character outside A/C/G/T exists.

    Returns
    -------
    (processed_aln, report)
    """
    if not aln:
        raise ValueError("Alignment is empty.")

    lengths = {len(seq) for seq in aln.values()}
    if len(lengths) != 1:
        raise ValueError(f"Sequences in alignment do not share equal length: {sorted(lengths)}")

    seq_len = next(iter(lengths))
    if seq_len == 0:
        raise ValueError("Alignment sequences have length 0.")

    seqs = list(aln.values())
    bad_columns: List[int] = []
    non_acgt_counts: Counter[str] = Counter()

    for col in range(seq_len):
        col_bad = False
        for seq in seqs:
            ch = seq[col].upper()
            if ch not in VALID_DNA:
                non_acgt_counts[ch] += 1
                col_bad = True
        if col_bad:
            bad_columns.append(col)

    report: Dict[str, object] = {
        "n_sequences": len(aln),
        "original_length": seq_len,
        "non_acgt_char_counts": dict(non_acgt_counts),
        "n_bad_columns": len(bad_columns),
        "policy": policy,
    }

    if policy == "strict_acgt":
        if bad_columns:
            raise ValueError(
                f"Found {len(bad_columns)} columns with non-ACGT characters: "
                f"{dict(non_acgt_counts)}"
            )
        processed = {k: v.upper() for k, v in aln.items()}
    elif policy == "drop_columns":
        bad_set = set(bad_columns)
        kept_indices = [i for i in range(seq_len) if i not in bad_set]
        if not kept_indices:
            raise ValueError("All alignment columns were dropped under 'drop_columns' policy.")
        processed = {
            k: "".join(v[i].upper() for i in kept_indices)
            for k, v in aln.items()
        }
    elif policy == "keep":
        processed = {k: v.upper() for k, v in aln.items()}
    else:
        raise ValueError(f"Unknown gap/ambiguous policy: {policy!r}")

    report["final_length"] = len(next(iter(processed.values())))
    return processed, report


# ---------------------------------------------------------------------------
# 2. Pure-Python Tree Data Structure & Newick Parser / Serializer
# ---------------------------------------------------------------------------

@dataclass
class TreeNode:
    """Node in a phylogenetic tree (supports binary trees and polytomies)."""

    name: Optional[str] = None
    length: Optional[float] = None
    children: List["TreeNode"] = field(default_factory=list)

    @property
    def is_leaf(self) -> bool:
        return len(self.children) == 0

    def leaves(self) -> List[str]:
        """Return all leaf names in traversal order."""
        if self.is_leaf:
            if self.name is None:
                raise ValueError("Leaf node is missing a taxon name.")
            return [self.name]
        result: List[str] = []
        for child in self.children:
            result.extend(child.leaves())
        return result

    def leaf_set(self) -> FrozenSet[str]:
        """Return the frozenset of leaf names descending from this node."""
        return frozenset(self.leaves())


def parse_newick(newick: str) -> TreeNode:
    """Parse a Newick string into a TreeNode hierarchy.

    Handles:
    - Quoted and unquoted node labels
    - Optional branch lengths (including negative and scientific notation)
    - Internal node labels / support values
    - Arbitrary multifurcations (polytomies)
    """
    text = newick.strip()
    if not text:
        raise ValueError("Empty Newick string.")
    if text.endswith(";"):
        text = text[:-1].strip()

    n = len(text)
    pos = 0

    def skip_ws() -> None:
        nonlocal pos
        while pos < n and text[pos].isspace():
            pos += 1

    def parse_label() -> Optional[str]:
        nonlocal pos
        skip_ws()
        if pos >= n:
            return None
        if text[pos] in ("'", '"'):
            quote = text[pos]
            pos += 1
            buf: List[str] = []
            while pos < n:
                ch = text[pos]
                if ch == quote:
                    if pos + 1 < n and text[pos + 1] == quote:
                        buf.append(quote)
                        pos += 2
                    else:
                        pos += 1
                        break
                else:
                    buf.append(ch)
                    pos += 1
            return "".join(buf)

        start = pos
        while pos < n and text[pos] not in "(),:;":
            pos += 1
        raw = text[start:pos].strip()
        return raw if raw else None

    def parse_length() -> Optional[float]:
        nonlocal pos
        skip_ws()
        if pos < n and text[pos] == ":":
            pos += 1
            skip_ws()
            start = pos
            while pos < n and text[pos] not in "(),;":
                pos += 1
            val_str = text[start:pos].strip()
            if not val_str:
                raise ValueError(f"Expected branch length after ':' at position {start}.")
            return float(val_str)
        return None

    def parse_subtree() -> TreeNode:
        nonlocal pos
        skip_ws()
        node = TreeNode()
        if pos < n and text[pos] == "(":
            pos += 1  # consume '('
            while True:
                node.children.append(parse_subtree())
                skip_ws()
                if pos < n and text[pos] == ",":
                    pos += 1
                    continue
                if pos < n and text[pos] == ")":
                    pos += 1
                    break
                raise ValueError(f"Unexpected character in Newick at position {pos}: {text[pos:pos+10]!r}")
        node.name = parse_label()
        node.length = parse_length()
        return node

    root = parse_subtree()
    skip_ws()
    if pos != n:
        raise ValueError(f"Trailing unparsed characters in Newick at position {pos}: {text[pos:]!r}")
    return root


def _format_label(label: Optional[str]) -> str:
    if label is None or label == "":
        return ""
    if any(ch in label for ch in "(),:; \t\n'\""):
        escaped = label.replace("'", "''")
        return f"'{escaped}'"
    return label


def to_newick(root: TreeNode, include_lengths: bool = True, decimals: int = 6) -> str:
    """Serialize a TreeNode hierarchy to a standard Newick string ending with ';'."""

    def _serialize(node: TreeNode) -> str:
        if node.children:
            inner = ",".join(_serialize(child) for child in node.children)
            s = f"({inner})"
        else:
            s = ""
        if node.name is not None and node.name != "":
            s += _format_label(node.name)
        if include_lengths and node.length is not None:
            s += f":{node.length:.{decimals}f}"
        return s

    return _serialize(root) + ";"


# ---------------------------------------------------------------------------
# 3. Clade (Rooted) and Canonical Split (Unrooted) Extraction
# ---------------------------------------------------------------------------

def canonical_split(subset: Branch, all_leaves: Branch) -> Branch:
    """Return a canonical representation of the bipartition {subset, all_leaves \\ subset}.

    Chooses the smaller side of the bipartition; if both sides have equal size,
    breaks ties deterministically by selecting the side containing the
    lexicographically smallest taxon label.
    """
    complement = all_leaves - subset
    if len(subset) < len(complement):
        return subset
    if len(complement) < len(subset):
        return complement
    anchor = min(all_leaves)
    return subset if anchor in subset else complement


def extract_clades(root: TreeNode) -> Set[Branch]:
    """Extract all non-trivial rooted clades (2 <= |clade| < n) from a tree.

    Returns a ``set`` so duplicate degree-2 internal nodes cannot cause double counting.
    """
    all_leaves = root.leaf_set()
    n = len(all_leaves)
    clades: Set[Branch] = set()

    def _visit(node: TreeNode) -> FrozenSet[str]:
        if node.is_leaf:
            assert node.name is not None
            return frozenset([node.name])
        sub_leaves: Set[str] = set()
        for child in node.children:
            sub_leaves.update(_visit(child))
        clade = frozenset(sub_leaves)
        if 2 <= len(clade) < n:
            clades.add(clade)
        return clade

    _visit(root)
    return clades


def extract_splits(root: TreeNode) -> Set[Branch]:
    """Extract all non-trivial unrooted canonical splits (2 <= |A| <= n - 2).

    Completely invariant to where the Newick representation happens to be rooted
    (whether trifurcating or arbitrarily bifurcating at the top node).
    Returns a ``set`` so duplicate root-adjacent edges cannot be double counted.
    """
    all_leaves = root.leaf_set()
    n = len(all_leaves)
    if n < 4:
        # Unrooted trees with <= 3 taxa have no non-trivial internal splits.
        return set()

    splits: Set[Branch] = set()

    def _visit(node: TreeNode) -> FrozenSet[str]:
        if node.is_leaf:
            assert node.name is not None
            return frozenset([node.name])
        sub_leaves: Set[str] = set()
        for child in node.children:
            sub_leaves.update(_visit(child))
        clade = frozenset(sub_leaves)
        if 2 <= len(clade) <= n - 2:
            splits.add(canonical_split(clade, all_leaves))
        return clade

    _visit(root)
    return splits


def is_rooted_method(method: str) -> bool:
    """Return True for rooted methods (UPGMA) and False for unrooted methods (NJ)."""
    m = method.strip().lower()
    if m == "upgma":
        return True
    if m == "nj":
        return False
    raise ValueError(f"Unsupported phylogenetic method: {method!r}. Expected 'upgma' or 'nj'.")


def extract_branches(newick: str, method: str) -> Tuple[FrozenSet[str], Set[Branch]]:
    """Parse Newick and extract non-trivial branches (clades for UPGMA, splits for NJ)."""
    root = parse_newick(newick)
    all_leaves = root.leaf_set()
    if is_rooted_method(method):
        return all_leaves, extract_clades(root)
    return all_leaves, extract_splits(root)


# ---------------------------------------------------------------------------
# 4. Bootstrap Column Resampling
# ---------------------------------------------------------------------------

def resample_alignment(aln: Alignment, rng: random.Random) -> Alignment:
    """Generate one bootstrap replicate alignment by sampling L columns with replacement.

    Sequence order, accession keys, and alignment length L are strictly preserved.
    """
    if not aln:
        raise ValueError("Cannot resample an empty alignment.")

    seq_ids = list(aln.keys())
    seqs = [aln[k] for k in seq_ids]
    seq_len = len(seqs[0])
    if any(len(s) != seq_len for s in seqs):
        raise ValueError("All sequences in alignment must have identical length.")

    # Draw L column indices with replacement from [0, L-1]
    col_indices = rng.choices(range(seq_len), k=seq_len)

    resampled: Alignment = {}
    for seq_id, seq in zip(seq_ids, seqs):
        resampled[seq_id] = "".join(seq[idx] for idx in col_indices)
    return resampled


def generate_bootstrap_trees(
    aln: Alignment,
    method: str,
    build_tree_fn: BuildTreeFn,
    B: int = 100,
    seed: int = 42,
    progress_every: int = 0,
) -> List[str]:
    """Generate B bootstrap trees in Newick format by column resampling."""
    if B < 1:
        raise ValueError(f"Number of bootstrap replicates B must be >= 1, got {B}.")

    rng = random.Random(seed)
    bootstrap_nwks: List[str] = []
    for idx in range(1, B + 1):
        rep_aln = resample_alignment(aln, rng)
        rep_nwk = build_tree_fn(rep_aln, method)
        bootstrap_nwks.append(rep_nwk)
        if progress_every > 0 and (idx % progress_every == 0 or idx == B):
            print(f"  [{method.upper()}] bootstrap replicate {idx}/{B}", flush=True)
    return bootstrap_nwks


# ---------------------------------------------------------------------------
# 5. Branch Support Counting (No Double Counting)
# ---------------------------------------------------------------------------

@dataclass
class BranchSupportRecord:
    """Support statistics for a single internal branch of the original tree."""

    method: str
    branch_type: str  # "clade" (UPGMA) or "split" (NJ)
    branch: Branch
    size: int
    count: int
    B: int
    support: float
    in_consensus: bool

    def branch_str(self) -> str:
        return ";".join(sorted(self.branch))


def count_all_branch_frequencies(
    bootstrap_nwks: Sequence[str],
    method: str,
) -> Tuple[FrozenSet[str], Counter[Branch]]:
    """Count how many bootstrap trees contain each unique internal clade/split.

    Each bootstrap tree contributes at most +1 to any branch (deduplicated via set).
    """
    if not bootstrap_nwks:
        raise ValueError("bootstrap_nwks must contain at least one tree.")

    counts: Counter[Branch] = Counter()
    expected_leaves: Optional[FrozenSet[str]] = None

    for idx, nwk in enumerate(bootstrap_nwks):
        leaves, branches = extract_branches(nwk, method)
        if expected_leaves is None:
            expected_leaves = leaves
        elif leaves != expected_leaves:
            raise ValueError(
                f"Bootstrap tree #{idx} has mismatched leaf set: "
                f"missing={expected_leaves - leaves}, extra={leaves - expected_leaves}"
            )
        # Because ``branches`` is a set, each branch is incremented at most once per tree.
        for br in branches:
            counts[br] += 1

    assert expected_leaves is not None
    return expected_leaves, counts


def count_branch_support(
    original_nwk: str,
    bootstrap_nwks: Sequence[str],
    method: str,
    threshold: float = 0.5,
) -> List[BranchSupportRecord]:
    """Compute bootstrap support for every internal branch of the original tree.

    support = count / B, where count is the number of bootstrap trees containing
    the exact clade (UPGMA) or canonical split (NJ).
    """
    B = len(bootstrap_nwks)
    if B < 1:
        raise ValueError("bootstrap_nwks must be non-empty.")

    orig_leaves, orig_branches = extract_branches(original_nwk, method)
    boot_leaves, boot_counts = count_all_branch_frequencies(bootstrap_nwks, method)
    if orig_leaves != boot_leaves:
        raise ValueError("Original tree and bootstrap trees do not share the same leaf set.")

    branch_type = "clade" if is_rooted_method(method) else "split"
    records: List[BranchSupportRecord] = []

    # Sort deterministically by (-support, -size, sorted_taxa)
    for br in orig_branches:
        cnt = boot_counts.get(br, 0)
        sup = cnt / B
        records.append(
            BranchSupportRecord(
                method=method.lower(),
                branch_type=branch_type,
                branch=br,
                size=len(br),
                count=cnt,
                B=B,
                support=sup,
                in_consensus=(sup > threshold),
            )
        )

    records.sort(key=lambda r: (-r.support, -r.size, sorted(r.branch)))
    return records


# ---------------------------------------------------------------------------
# 6. Majority-Rule (>50%) Consensus Tree Construction
# ---------------------------------------------------------------------------

def _build_hierarchy_from_compatible_clades(
    all_leaves: FrozenSet[str],
    clade_supports: Dict[Branch, float],
    include_support_labels: bool = True,
) -> TreeNode:
    """Build a rooted TreeNode from pairwise-compatible clades over ``all_leaves``.

    Regions where no clade exceeds the majority threshold naturally remain
    unresolved (polytomies: internal nodes with >2 children).
    """
    root_clade = all_leaves
    nodes: Dict[Branch, TreeNode] = {root_clade: TreeNode(name=None)}

    # Sort clades from largest to smallest so every parent is created before its children
    sorted_clades = sorted(
        clade_supports.keys(),
        key=lambda c: (-len(c), sorted(c)),
    )

    for clade in sorted_clades:
        # Find the smallest existing clade that strictly contains ``clade``
        parent_clade: Optional[Branch] = None
        for existing in nodes:
            if clade < existing:
                if parent_clade is None or len(existing) < len(parent_clade):
                    parent_clade = existing
        if parent_clade is None:
            raise RuntimeError("Incompatible clades detected while building consensus tree.")

        sup = clade_supports[clade]
        label = f"{sup * 100:.0f}" if include_support_labels else None
        child_node = TreeNode(name=label)
        nodes[parent_clade].children.append(child_node)
        nodes[clade] = child_node

    # Attach each leaf to the smallest clade containing it
    for taxon in sorted(all_leaves):
        parent_clade = None
        for existing in nodes:
            if taxon in existing:
                if parent_clade is None or len(existing) < len(parent_clade):
                    parent_clade = existing
        assert parent_clade is not None
        nodes[parent_clade].children.append(TreeNode(name=taxon))

    # Deterministic child ordering for clean, reproducible Newick output
    def _sort_children(node: TreeNode) -> Tuple[int, str]:
        if node.is_leaf:
            return (0, node.name or "")
        node.children.sort(key=_sort_children)
        return (1, min(node.leaves()))

    _sort_children(nodes[root_clade])
    return nodes[root_clade]


def build_majority_rule_consensus(
    bootstrap_nwks: Sequence[str],
    method: str,
    threshold: float = 0.5,
    include_support_labels: bool = True,
) -> Tuple[str, Dict[Branch, float]]:
    """Construct the strict majority-rule consensus tree (keeping support > threshold).

    For threshold = 0.5, keeps all branches appearing in strictly more than 50%
    of bootstrap trees (count > B / 2). By the Majority-Rule Theorem (Margush &
    McMorris 1981), all branches with frequency > 50% are pairwise compatible,
    guaranteeing a unique consensus tree with polytomies wherever no branch
    passes the threshold.

    - For UPGMA (rooted): builds rooted hierarchy directly from majority clades.
    - For NJ (unrooted): converts each majority split to its anchor-excluding
      subset over (V \\ {anchor}), builds the containment tree, and attaches
      ``anchor`` at the top unrooted multifurcation.

    Returns
    -------
    (consensus_newick, kept_branch_supports)
    """
    if not (0.5 <= threshold < 1.0):
        raise ValueError(
            f"Majority-rule threshold must be in [0.5, 1.0) to guarantee compatibility; got {threshold}."
        )

    B = len(bootstrap_nwks)
    all_leaves, counts = count_all_branch_frequencies(bootstrap_nwks, method)

    # Strict majority: support > threshold (e.g. count > B/2 for threshold=0.5)
    kept_supports: Dict[Branch, float] = {
        br: cnt / B
        for br, cnt in counts.items()
        if (cnt / B) > threshold
    }

    if is_rooted_method(method):
        consensus_root = _build_hierarchy_from_compatible_clades(
            all_leaves=all_leaves,
            clade_supports=kept_supports,
            include_support_labels=include_support_labels,
        )
        return to_newick(consensus_root, include_lengths=False), kept_supports

    # Unrooted majority-rule consensus tree (for NJ)
    if len(all_leaves) <= 3:
        star_root = TreeNode(children=[TreeNode(name=t) for t in sorted(all_leaves)])
        return to_newick(star_root, include_lengths=False), {}

    anchor = min(all_leaves)
    remaining_leaves = all_leaves - {anchor}

    # Map each canonical split to the unique half that does NOT contain ``anchor``
    anchor_excluding_clades: Dict[Branch, float] = {}
    for split_side, sup in kept_supports.items():
        non_anchor_side = (all_leaves - split_side) if (anchor in split_side) else split_side
        anchor_excluding_clades[non_anchor_side] = sup

    sub_root = _build_hierarchy_from_compatible_clades(
        all_leaves=remaining_leaves,
        clade_supports=anchor_excluding_clades,
        include_support_labels=include_support_labels,
    )
    # Attach anchor directly to the top unrooted root so the tree is properly unrooted
    sub_root.children.insert(0, TreeNode(name=anchor))
    return to_newick(sub_root, include_lengths=False), kept_supports


# ---------------------------------------------------------------------------
# 7. Annotating Original Tree with Bootstrap Support
# ---------------------------------------------------------------------------

def annotate_tree_with_support(
    original_nwk: str,
    support_records: Sequence[BranchSupportRecord],
    method: str,
    as_percent: bool = True,
) -> str:
    """Attach bootstrap support values as internal node labels on the original tree."""
    root = parse_newick(original_nwk)
    all_leaves = root.leaf_set()
    rooted = is_rooted_method(method)
    support_map = {rec.branch: rec.support for rec in support_records}

    def _annotate(node: TreeNode) -> FrozenSet[str]:
        if node.is_leaf:
            assert node.name is not None
            return frozenset([node.name])
        sub_leaves: Set[str] = set()
        for child in node.children:
            sub_leaves.update(_annotate(child))
        clade = frozenset(sub_leaves)
        n = len(all_leaves)
        if rooted:
            if 2 <= len(clade) < n and clade in support_map:
                sup = support_map[clade]
                node.name = f"{sup * 100:.0f}" if as_percent else f"{sup:.4f}"
            else:
                node.name = None
        else:
            if 2 <= len(clade) <= n - 2:
                sp = canonical_split(clade, all_leaves)
                if sp in support_map:
                    sup = support_map[sp]
                    node.name = f"{sup * 100:.0f}" if as_percent else f"{sup:.4f}"
                else:
                    node.name = None
            else:
                node.name = None
        return clade

    _annotate(root)
    return to_newick(root, include_lengths=True)


# ---------------------------------------------------------------------------
# 8. End-to-End M4 Pipeline
# ---------------------------------------------------------------------------

@dataclass
class BootstrapResult:
    """Container for complete M4 bootstrap and consensus outputs."""

    method: str
    B: int
    seed: int
    threshold: float
    original_newick: str
    supported_newick: str
    consensus_newick: str
    bootstrap_newicks: List[str]
    support_records: List[BranchSupportRecord]
    consensus_branches: Dict[Branch, float]


def run_bootstrap(
    aln: Alignment,
    method: str,
    build_tree_fn: BuildTreeFn,
    B: int = 100,
    seed: int = 42,
    threshold: float = 0.5,
    progress_every: int = 0,
) -> BootstrapResult:
    """Run full M4 workflow: original tree -> B bootstrap trees -> support -> consensus."""
    original_nwk = build_tree_fn(aln, method)
    bootstrap_nwks = generate_bootstrap_trees(
        aln=aln,
        method=method,
        build_tree_fn=build_tree_fn,
        B=B,
        seed=seed,
        progress_every=progress_every,
    )
    support_records = count_branch_support(
        original_nwk=original_nwk,
        bootstrap_nwks=bootstrap_nwks,
        method=method,
        threshold=threshold,
    )
    consensus_nwk, consensus_branches = build_majority_rule_consensus(
        bootstrap_nwks=bootstrap_nwks,
        method=method,
        threshold=threshold,
        include_support_labels=True,
    )
    supported_nwk = annotate_tree_with_support(
        original_nwk=original_nwk,
        support_records=support_records,
        method=method,
        as_percent=True,
    )
    return BootstrapResult(
        method=method.lower(),
        B=B,
        seed=seed,
        threshold=threshold,
        original_newick=original_nwk,
        supported_newick=supported_nwk,
        consensus_newick=consensus_nwk,
        bootstrap_newicks=bootstrap_nwks,
        support_records=support_records,
        consensus_branches=consensus_branches,
    )
