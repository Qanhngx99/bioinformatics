"""Unit tests for M4: Bootstrap resampling, branch support counting, and majority-rule consensus."""

from __future__ import annotations

from collections import Counter
from io import StringIO
from pathlib import Path
import random
import pytest
from Bio import Phylo
from Bio.Phylo import Consensus as BioConsensus
from Bio.Phylo.Consensus import get_support as bio_get_support
from Bio.Phylo.Consensus import majority_consensus as bio_majority_consensus

from src.UPGMA.m2_upgma import normalize_alignment
from src.bootstrap.m4_bootstrap import (
    annotate_tree_with_support,
    build_majority_rule_consensus,
    canonical_split,
    count_all_branch_frequencies,
    count_branch_support,
    extract_branches,
    parse_newick,
    read_fasta,
    resample_alignment,
    run_bootstrap,
    to_newick,
    validate_alignment,
)
from src.bootstrap.m4_tree_builders import (
    build_tree,
    clear_custom_builders,
    register_tree_builder,
)

# Agreed toy alignment A-E (20 nt) with clear phylogenetic structure:
# (A, B) close pair; (C, D) close pair; E outgroup
TOY_AE_20NT = {
    "A": "ACGTACGTACGTAAAAAAAA",
    "B": "ACGTACGTACGTAAAAAAAT",
    "C": "ACGTACGTACGTCCCCCCCC",
    "D": "ACGTACGTACGTCCCCCCCG",
    "E": "TTTTTTTTTTTTTTTTTTTT",
}

TOY_3SEQ = {
    "S1": "AAAAAAAAAA",
    "S2": "AAAAAAAAAT",
    "S3": "GGGGGGGGGG",
}


def test_reproducibility_same_seed():
    """Requirement: same seed produces identical bootstrap results."""
    res1_u = run_bootstrap(TOY_AE_20NT, "upgma", build_tree, B=20, seed=42)
    res2_u = run_bootstrap(TOY_AE_20NT, "upgma", build_tree, B=20, seed=42)
    assert res1_u.bootstrap_newicks == res2_u.bootstrap_newicks
    assert res1_u.consensus_newick == res2_u.consensus_newick
    assert [(r.branch, r.count, r.support) for r in res1_u.support_records] == [
        (r.branch, r.count, r.support) for r in res2_u.support_records
    ]

    res1_n = run_bootstrap(TOY_AE_20NT, "nj", build_tree, B=20, seed=42)
    res2_n = run_bootstrap(TOY_AE_20NT, "nj", build_tree, B=20, seed=42)
    assert res1_n.bootstrap_newicks == res2_n.bootstrap_newicks
    assert res1_n.consensus_newick == res2_n.consensus_newick


def test_edge_case_B_equals_1():
    """Edge case: B = 1 => support can only be 0.0 or 1.0."""
    for method in ("upgma", "nj"):
        res = run_bootstrap(TOY_AE_20NT, method, build_tree, B=1, seed=42)
        assert len(res.bootstrap_newicks) == 1
        for rec in res.support_records:
            assert rec.count in (0, 1)
            assert rec.support in (0.0, 1.0)
        # Consensus keeps exactly branches appearing in that 1 tree (1.0 > 0.5)
        _, cons_branches = extract_branches(res.consensus_newick, method)
        _, boot0_branches = extract_branches(res.bootstrap_newicks[0], method)
        assert cons_branches == boot0_branches


def test_edge_case_three_sequences():
    """Edge case: 3 sequences (smallest tree) runs without error for UPGMA and NJ."""
    res_u = run_bootstrap(TOY_3SEQ, "upgma", build_tree, B=10, seed=42)
    assert len(res_u.support_records) == 1  # rooted 3-leaf tree has 1 internal clade {S1, S2}
    assert res_u.support_records[0].branch == frozenset({"S1", "S2"})
    assert res_u.support_records[0].support == 1.0

    res_n = run_bootstrap(TOY_3SEQ, "nj", build_tree, B=10, seed=42)
    assert len(res_n.support_records) == 0  # unrooted 3-leaf tree has 0 non-trivial splits
    cons_root = parse_newick(res_n.consensus_newick)
    assert cons_root.leaf_set() == frozenset({"S1", "S2", "S3"})


def test_no_double_counting_duplicate_branches():
    """Edge case: duplicate clades/splits inside a tree or across trees are never double-counted."""
    # Rooted tree with redundant unary internal node around (A, B)
    orig_rooted = "(((A,B),C),D);"
    boot_rooted = [
        "((((A,B)),C),D);",  # redundant unary wrapper around (A,B)
        "(((A,B),C),D);",
        "((A,B),(C,D));",
    ]
    records = count_branch_support(orig_rooted, boot_rooted, method="upgma")
    sup_map = {r.branch: (r.count, r.support) for r in records}
    assert sup_map[frozenset({"A", "B"})] == (3, 1.0)
    assert sup_map[frozenset({"A", "B", "C"})] == (2, pytest.approx(2 / 3))
    for r in records:
        assert 0 <= r.count <= len(boot_rooted)

    # Unrooted bifurcating NJ tree ((A,B),(C,D)) induces the SAME split {A,B}|{C,D} on both sides
    orig_unrooted = "((A:0.1,B:0.1):0.1,C:0.1,D:0.1);"
    boot_unrooted = [
        "((A:0.1,B:0.1):0.05,(C:0.1,D:0.1):0.05);",  # both children yield split {A,B}|{C,D}!
        "((C:0.1,D:0.1):0.1,A:0.1,B:0.1);",           # different rooting of the SAME split
        "((A:0.1,C:0.1):0.1,B:0.1,D:0.1);",           # different topology: {A,C}|{B,D}
    ]
    records_nj = count_branch_support(orig_unrooted, boot_unrooted, method="nj")
    assert len(records_nj) == 1
    assert records_nj[0].branch == frozenset({"A", "B"})
    assert records_nj[0].count == 2  # NOT 3 (no double count on tree 0)!
    assert records_nj[0].support == pytest.approx(2 / 3)


def test_majority_rule_strict_50_percent_and_polytomy():
    """Branches with support > 50% are kept; branches with support <= 50% (including 50%) collapse to polytomy."""
    # 4 bootstrap trees:
    # {A,B} appears in 3/4 = 75% (KEPT)
    # {C,D} appears in 2/4 = 50% (EXCLUDED - strict majority > 50%)
    # {C,E} appears in 2/4 = 50% (EXCLUDED)
    boot_rooted = [
        "((A,B),((C,D),E));",
        "((A,B),((C,D),E));",
        "((A,B),((C,E),D));",
        "(A,(B,((C,E),D)));",
    ]
    cons_nwk, kept = build_majority_rule_consensus(boot_rooted, method="upgma", threshold=0.5)
    assert frozenset({"A", "B"}) in kept
    assert frozenset({"C", "D", "E"}) in kept  # appears in 3/4 = 75%
    assert frozenset({"C", "D"}) not in kept   # 2/4 = 50%, must be excluded
    assert frozenset({"C", "E"}) not in kept   # 2/4 = 50%, must be excluded

    # Verify parsed consensus tree matches kept clades exactly and has polytomy for {C,D,E}
    _, cons_clades = extract_branches(cons_nwk, method="upgma")
    assert cons_clades == set(kept.keys())
    root = parse_newick(cons_nwk)
    cde_nodes = [
        node for node in [root, *root.children]
        if not node.is_leaf and node.leaf_set() == frozenset({"C", "D", "E"})
    ]
    assert len(cde_nodes) == 1
    assert len(cde_nodes[0].children) == 3  # polytomy (C, D, E)


def test_unrooted_majority_consensus_nj():
    """Unrooted majority-rule consensus retains splits > 50% and collapses unresolved regions."""
    # 5 unrooted trees over A, B, C, D, E:
    # Split {A,B}|{C,D,E} appears 4/5 = 80% (KEPT)
    # Split {D,E}|{A,B,C} appears 3/5 = 60% (KEPT)
    # Split {C,D}|{A,B,E} appears 2/5 = 40% (EXCLUDED)
    boot_unrooted = [
        "(A,B,(C,(D,E)));",
        "((D,E),C,(A,B));",
        "(E,D,(C,(B,A)));",
        "(A,B,(E,(C,D)));",
        "(A,C,(B,(C,D)));".replace("(B,(C,D))", "(E,(B,D))"),  # valid 5-leaf tree
    ]
    cons_nwk, kept = build_majority_rule_consensus(boot_unrooted, method="nj", threshold=0.5)
    assert kept == {
        frozenset({"A", "B"}): pytest.approx(4 / 5),
        frozenset({"D", "E"}): pytest.approx(3 / 5),
    }
    leaves, extracted = extract_branches(cons_nwk, method="nj")
    assert leaves == frozenset({"A", "B", "C", "D", "E"})
    assert extracted == set(kept.keys())


def test_resample_alignment_preserves_ids_and_length():
    """Column resampling preserves sequence IDs, ordering, and length L."""
    rng = random.Random(42)
    rep = resample_alignment(TOY_AE_20NT, rng)
    assert list(rep.keys()) == list(TOY_AE_20NT.keys())
    for k, seq in rep.items():
        assert len(seq) == len(TOY_AE_20NT[k])


def test_verify_against_biopython_consensus():
    """Cross-verify our support & consensus tree against Biopython Bio.Phylo.Consensus."""
    # Run UPGMA on toy A-E dataset
    res_u = run_bootstrap(TOY_AE_20NT, "upgma", build_tree, B=30, seed=42)
    bio_trees_u = [Phylo.read(StringIO(nwk), "newick") for nwk in res_u.bootstrap_newicks]
    for t in bio_trees_u:
        t.rooted = True
    bio_orig_u = Phylo.read(StringIO(res_u.original_newick), "newick")
    bio_orig_u.rooted = True

    bio_cons_u = bio_majority_consensus(bio_trees_u, cutoff=0.5)
    buf = StringIO()
    Phylo.write(bio_cons_u, buf, "newick")
    _, bio_cons_clades = extract_branches(buf.getvalue(), "upgma")
    _, our_cons_clades = extract_branches(res_u.consensus_newick, "upgma")
    assert our_cons_clades == bio_cons_clades

    bio_sup_u = bio_get_support(bio_orig_u, bio_trees_u)
    our_sup_map = {r.branch: r.support * 100.0 for r in res_u.support_records}
    for clade in bio_sup_u.get_nonterminals():
        terms = frozenset(t.name for t in clade.get_terminals())
        if 2 <= len(terms) < len(TOY_AE_20NT):
            assert clade.confidence == pytest.approx(our_sup_map[terms], abs=1e-6)

    # Run NJ on toy A-E dataset and verify consensus splits via Biopython canonical bitstrings
    # (anchored at shared outgroup + sorted taxon order to avoid Biopython 1.88 _tree_to_bitstrs bug)
    res_n = run_bootstrap(TOY_AE_20NT, "nj", build_tree, B=30, seed=42)
    sorted_terms = sorted(TOY_AE_20NT.keys())
    anchor = sorted_terms[0]
    all_leaves = frozenset(sorted_terms)
    bio_nj_counts: Counter = Counter()
    for nwk in res_n.bootstrap_newicks:
        t = Phylo.read(StringIO(nwk), "newick")
        t.root_with_outgroup(anchor)
        seen = set()
        for cl in t.find_clades(terminal=False):
            bs = BioConsensus._clade_to_bitstr(cl, sorted_terms)
            if 2 <= bs.count("1") <= len(sorted_terms) - 2:
                seen.add(canonical_split(frozenset(sorted_terms[i] for i in bs.index_one()), all_leaves))
        for sp in seen:
            bio_nj_counts[sp] += 1
    bio_cons_splits = {k for k, v in bio_nj_counts.items() if (v / res_n.B) > 0.5}
    _, our_cons_splits = extract_branches(res_n.consensus_newick, "nj")
    assert our_cons_splits == bio_cons_splits


def test_integrated_m2_upgma_matches_deliverable():
    """Integration test: integrated build_tree('upgma') matches M2/upgma.nwk bit-for-bit."""
    m2_path = Path("results/UPGMA/upgma.nwk")
    if not m2_path.exists():
        pytest.skip("M2/upgma.nwk not present")
    aln = normalize_alignment(read_fasta("data/aln.fasta"))
    actual = build_tree(aln, "upgma")
    expected = m2_path.read_text(encoding="utf-8").strip()
    assert actual == expected


def test_integrated_m3_nj_matches_deliverable():
    """Integration test: integrated build_tree('nj') matches M3/nj.nwk bit-for-bit."""
    m3_path = Path("results/NJ/nj.nwk")
    if not m3_path.exists():
        pytest.skip("M3/nj.nwk not present")
    aln = normalize_alignment(read_fasta("data/aln.fasta"))
    actual = build_tree(aln, "nj")
    expected = m3_path.read_text(encoding="utf-8").strip()
    assert actual == expected


def test_alignment_validation_policies():
    """Verify gap/ambiguous character policy handling."""
    aln_with_gap = {
        "A": "AC-GT",
        "B": "ACNGT",
        "C": "ACAGT",
    }
    kept, rep_k = validate_alignment(aln_with_gap, policy="keep")
    assert rep_k["n_bad_columns"] == 1
    assert rep_k["final_length"] == 5
    assert kept["A"] == "AC-GT"

    dropped, rep_d = validate_alignment(aln_with_gap, policy="drop_columns")
    assert rep_d["final_length"] == 4
    assert dropped["A"] == "ACGT"
    assert dropped["B"] == "ACGT"

    with pytest.raises(ValueError):
        validate_alignment(aln_with_gap, policy="strict_acgt")


def test_custom_tree_builder_hook():
    """Verify M2/M3 tree builders can be plugged in without changing M4 code."""
    called = []

    def mock_m2_upgma(aln):
        called.append(len(aln))
        return "((S1:0.1,S2:0.1):0.2,S3:0.3);"

    try:
        register_tree_builder("upgma", mock_m2_upgma)
        res = run_bootstrap(TOY_3SEQ, "upgma", build_tree, B=3, seed=42)
        assert len(called) == 4  # 1 original + 3 bootstrap
        assert res.support_records[0].support == 1.0
    finally:
        clear_custom_builders()


def test_newick_roundtrip_and_negative_lengths():
    """Newick parser handles negative NJ branch lengths and scientific notation."""
    nwk = "((A:-0.000120,B:1.5e-04)85:0.002300,C:0.001000,D:0.004000);"
    tree = parse_newick(nwk)
    assert tree.leaf_set() == frozenset({"A", "B", "C", "D"})
    out = to_newick(tree, include_lengths=True, decimals=6)
    reparsed = parse_newick(out)
    assert reparsed.leaf_set() == frozenset({"A", "B", "C", "D"})
    assert extract_branches(out, "nj")[1] == {frozenset({"A", "B"})}
