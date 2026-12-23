"""Tree builder interface ``build_tree(aln, method)`` integrating M2 (UPGMA) and M3 (NJ).

Integrated pipeline architecture (M1 -> M2 -> M3 -> M4):
- Default backend uses M2's self-implemented ``pairwise_distances`` + ``upgma``
  (``src/m2_upgma.py``) and M3's self-implemented ``neighbor_joining``
  (``src/m3_nj.py``), with zero phylogenetic library dependency in production.
- Biopython's ``DistanceCalculator('identity')`` + ``DistanceTreeConstructor``
  is retained strictly as an optional reference backend (``build_tree_biopython``)
  for independent verification against library outputs.
"""

from __future__ import annotations

from io import StringIO
from typing import Callable, Dict

from Bio import Phylo
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from ..UPGMA.m2_upgma import build_upgma_newick
from ..NJ.m3_nj import build_nj_newick
from .m4_bootstrap import Alignment

CustomBuilder = Callable[[Alignment], str]

# Default production builders: M2's UPGMA and M3's NJ
_DEFAULT_BUILDERS: Dict[str, CustomBuilder] = {
    "upgma": build_upgma_newick,
    "nj": build_nj_newick,
}

# Optional runtime overrides (e.g., for testing or switching to Biopython reference)
_CUSTOM_BUILDERS: Dict[str, CustomBuilder] = {}


def register_tree_builder(method: str, builder_fn: CustomBuilder) -> None:
    """Override the tree builder for ``method`` ('upgma' or 'nj')."""
    m = method.strip().lower()
    if m not in ("upgma", "nj"):
        raise ValueError(f"Unsupported method {method!r}; expected 'upgma' or 'nj'.")
    _CUSTOM_BUILDERS[m] = builder_fn


def clear_custom_builders() -> None:
    """Revert to the integrated M2 (UPGMA) and M3 (NJ) tree builders."""
    _CUSTOM_BUILDERS.clear()


def alignment_to_biopython_msa(aln: Alignment) -> MultipleSeqAlignment:
    """Convert dict {accession: seq} into a Biopython MultipleSeqAlignment."""
    records = [
        SeqRecord(Seq(seq), id=acc, name=acc, description="")
        for acc, seq in aln.items()
    ]
    return MultipleSeqAlignment(records)


def build_tree_biopython(aln: Alignment, method: str) -> str:
    """Biopython reference implementation (for independent library verification)."""
    m = method.strip().lower()
    if m not in ("upgma", "nj"):
        raise ValueError(f"Unsupported method {method!r}; expected 'upgma' or 'nj'.")

    msa = alignment_to_biopython_msa(aln)
    calculator = DistanceCalculator("identity")
    distance_matrix = calculator.get_distance(msa)
    constructor = DistanceTreeConstructor()

    if m == "upgma":
        tree = constructor.upgma(distance_matrix)
    else:
        tree = constructor.nj(distance_matrix)

    buf = StringIO()
    Phylo.write(tree, buf, "newick")
    return buf.getvalue().strip()


def build_tree(aln: Alignment, method: str) -> str:
    """Unified M2/M3 -> M4 interface: take an alignment dict, return a Newick string.

    Uses integrated M2 UPGMA and M3 NJ by default (or any registered override).
    """
    m = method.strip().lower()
    if m not in ("upgma", "nj"):
        raise ValueError(f"Unsupported method {method!r}; expected 'upgma' or 'nj'.")
    if m in _CUSTOM_BUILDERS:
        return _CUSTOM_BUILDERS[m](aln)
    return _DEFAULT_BUILDERS[m](aln)
