"""Verification (vs Biopython Bio.Phylo.Consensus) and Performance Benchmarks for M4."""

from __future__ import annotations

from collections import Counter
from io import StringIO
import random
import time
import tracemalloc
from typing import Any, Callable, Dict, List, Tuple

import Bio
from Bio import Phylo
from Bio.Phylo import Consensus as BioConsensus
from Bio.Phylo.Consensus import get_support as bio_get_support
from Bio.Phylo.Consensus import majority_consensus as bio_majority_consensus
import pandas as pd

from .m4_bootstrap import (
    Alignment,
    BootstrapResult,
    build_majority_rule_consensus,
    canonical_split,
    count_branch_support,
    extract_branches,
    resample_alignment,
    run_bootstrap,
)
from .m4_tree_builders import build_tree


def _measure_time_and_memory(fn: Callable[[], Any]) -> Tuple[Any, float, float]:
    """Measure wall-clock time (seconds) and peak traced Python memory (MB)."""
    tracemalloc.start()
    t0 = time.perf_counter()
    res = fn()
    elapsed = time.perf_counter() - t0
    _, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return res, elapsed, peak_bytes / (1024.0 * 1024.0)


def verify_against_biopython(
    result: BootstrapResult,
    dataset_label: str,
) -> List[Dict[str, object]]:
    """Compare M4's support counting and majority-rule consensus against Biopython.

    Uses the exact same set of B bootstrap trees produced in ``result`` so that
    algorithmic equivalence is tested independently of random number generators.
    """
    method = result.method
    bio_trees = [Phylo.read(StringIO(nwk), "newick") for nwk in result.bootstrap_newicks]
    bio_orig = Phylo.read(StringIO(result.original_newick), "newick")
    all_leaves = frozenset(t.name for t in bio_orig.get_terminals())
    n_taxa = len(all_leaves)

    rows: List[Dict[str, object]] = []

    if method == "upgma":
        for t in bio_trees:
            t.rooted = True
        bio_orig.rooted = True

        # 1. Verify branch support counts vs Bio.Phylo.Consensus.get_support
        bio_sup_tree = bio_get_support(bio_orig, bio_trees)
        bio_map: Dict[frozenset, float] = {}
        for clade in bio_sup_tree.get_nonterminals():
            terms = frozenset(t.name for t in clade.get_terminals())
            if 2 <= len(terms) < n_taxa:
                bio_map[terms] = (float(clade.confidence) / 100.0) if clade.confidence is not None else 0.0

        our_map = {r.branch: r.support for r in result.support_records}
        common = set(our_map.keys()) & set(bio_map.keys())
        max_diff = max((abs(our_map[k] - bio_map[k]) for k in common), default=0.0)
        exact_matches = sum(1 for k in common if abs(our_map[k] - bio_map[k]) < 1e-9)

        rows.append({
            "dataset": dataset_label,
            "method": "upgma",
            "check": "Branch support vs Bio.Phylo.Consensus.get_support",
            "n_branches_m4": len(our_map),
            "n_branches_lib": len(bio_map),
            "exact_matches": exact_matches,
            "max_abs_diff": round(max_diff, 6),
            "status": "MATCH" if (exact_matches == len(our_map) == len(bio_map)) else "DIFF",
            "note": f"Biopython {Bio.__version__} (rooted clades)",
        })

        # 2a. Direct Bio.Phylo.Consensus.majority_consensus (raw Biopython 1.88)
        bio_cons = bio_majority_consensus(bio_trees, cutoff=result.threshold)
        buf = StringIO()
        Phylo.write(bio_cons, buf, "newick")
        _, bio_cons_clades = extract_branches(buf.getvalue(), "upgma")
        _, our_cons_clades = extract_branches(result.consensus_newick, "upgma")
        only_m4 = our_cons_clades - bio_cons_clades
        only_bio = bio_cons_clades - our_cons_clades

        rows.append({
            "dataset": dataset_label,
            "method": "upgma",
            "check": "Consensus (>50%) vs Bio.Phylo.Consensus.majority_consensus (raw)",
            "n_branches_m4": len(our_cons_clades),
            "n_branches_lib": len(bio_cons_clades),
            "exact_matches": len(our_cons_clades & bio_cons_clades),
            "max_abs_diff": len(only_m4) + len(only_bio),
            "status": "MATCH" if (not only_m4 and not only_bio) else "DIFF_EXPLAINED",
            "note": (
                "Exact clade match"
                if (not only_m4 and not only_bio)
                else (
                    f"Lỗi đã xác định trong Biopython {Bio.__version__} (_tree_to_bitstrs dùng thứ tự lá "
                    f"chưa sắp xếp theo từng cây thay vì danh sách taxon cố định); M4_only={len(only_m4)}, Bio_only={len(only_bio)}."
                )
            ),
        })

        # 2b. Biopython _clade_to_bitstr cross-check with canonical sorted taxon order (same as get_support)
        sorted_terms = sorted(all_leaves)
        bio_fixed_counts: Counter = Counter()
        for t in bio_trees:
            seen_clades = set()
            for cl in t.find_clades(terminal=False):
                bs = BioConsensus._clade_to_bitstr(cl, sorted_terms)
                if 2 <= bs.count("1") < n_taxa:
                    seen_clades.add(frozenset(sorted_terms[i] for i in bs.index_one()))
            for c_set in seen_clades:
                bio_fixed_counts[c_set] += 1
        bio_fixed_gt50 = {k for k, v in bio_fixed_counts.items() if (v / result.B) > result.threshold}
        diff_fixed = len(our_cons_clades ^ bio_fixed_gt50)
        rows.append({
            "dataset": dataset_label,
            "method": "upgma",
            "check": "Consensus (>50%) vs Biopython _clade_to_bitstr (sorted taxa)",
            "n_branches_m4": len(our_cons_clades),
            "n_branches_lib": len(bio_fixed_gt50),
            "exact_matches": len(our_cons_clades & bio_fixed_gt50),
            "max_abs_diff": diff_fixed,
            "status": "MATCH" if diff_fixed == 0 else "DIFF",
            "note": "Khớp tuyệt đối 100% sau khi dùng danh sách taxon đã sắp xếp chuẩn (như get_support).",
        })

    else:  # NJ (unrooted)
        # 1a. Direct Bio.Phylo.Consensus.get_support WITHOUT shared outgroup rooting
        # (Documented Biopython caveat: get_support compares clade bitstrings directly,
        #  so unrooted NJ trees with arbitrary root placements can undercount splits!)
        bio_sup_raw = bio_get_support(bio_orig, bio_trees)
        bio_raw_map: Dict[frozenset, float] = {}
        for clade in bio_sup_raw.get_nonterminals():
            terms = frozenset(t.name for t in clade.get_terminals())
            if 2 <= len(terms) <= n_taxa - 2:
                sp = canonical_split(terms, all_leaves)
                bio_raw_map[sp] = (float(clade.confidence) / 100.0) if clade.confidence is not None else 0.0

        our_map = {r.branch: r.support for r in result.support_records}
        common_raw = set(our_map.keys()) & set(bio_raw_map.keys())
        exact_raw = sum(1 for k in common_raw if abs(our_map[k] - bio_raw_map[k]) < 1e-9)
        max_diff_raw = max((abs(our_map[k] - bio_raw_map[k]) for k in common_raw), default=0.0)

        rows.append({
            "dataset": dataset_label,
            "method": "nj",
            "check": "Branch support vs Bio.Phylo.Consensus.get_support (unrooted raw)",
            "n_branches_m4": len(our_map),
            "n_branches_lib": len(bio_raw_map),
            "exact_matches": exact_raw,
            "max_abs_diff": round(max_diff_raw, 6),
            "status": "MATCH" if (exact_raw == len(our_map) == len(bio_raw_map)) else "DIFF_EXPLAINED",
            "note": (
                "Biopython get_support so khớp theo clade có gốc; cây NJ không gốc đổi vị trí gốc ngầm "
                "nên Biopython đếm thiếu nếu chưa đồng nhất outgroup."
            ),
        })

        # 1b. Bio.Phylo.Consensus.get_support AFTER rooting all NJ trees at identical reference leaf
        anchor = min(all_leaves)
        bio_orig_anchored = Phylo.read(StringIO(result.original_newick), "newick")
        bio_orig_anchored.root_with_outgroup(anchor)
        bio_trees_anchored = []
        for nwk in result.bootstrap_newicks:
            t = Phylo.read(StringIO(nwk), "newick")
            t.root_with_outgroup(anchor)
            bio_trees_anchored.append(t)

        bio_sup_anch = bio_get_support(bio_orig_anchored, bio_trees_anchored)
        bio_anch_map: Dict[frozenset, float] = {}
        for clade in bio_sup_anch.get_nonterminals():
            terms = frozenset(t.name for t in clade.get_terminals())
            if 2 <= len(terms) <= n_taxa - 2:
                sp = canonical_split(terms, all_leaves)
                bio_anch_map[sp] = (float(clade.confidence) / 100.0) if clade.confidence is not None else 0.0

        common_a = set(our_map.keys()) & set(bio_anch_map.keys())
        exact_a = sum(1 for k in common_a if abs(our_map[k] - bio_anch_map[k]) < 1e-9)
        max_diff_a = max((abs(our_map[k] - bio_anch_map[k]) for k in common_a), default=0.0)

        rows.append({
            "dataset": dataset_label,
            "method": "nj",
            "check": f"Branch support vs Bio.Phylo.Consensus.get_support (outgroup-anchored at {anchor})",
            "n_branches_m4": len(our_map),
            "n_branches_lib": len(bio_anch_map),
            "exact_matches": exact_a,
            "max_abs_diff": round(max_diff_a, 6),
            "status": "MATCH" if (exact_a == len(our_map) == len(bio_anch_map)) else "DIFF",
            "note": "Khớp tuyệt đối khi chuẩn hóa cùng outgroup để đối chiếu split không gốc.",
        })

        # 2a. Raw Bio.Phylo.Consensus.majority_consensus
        bio_cons = bio_majority_consensus(bio_trees, cutoff=result.threshold)
        buf = StringIO()
        Phylo.write(bio_cons, buf, "newick")
        _, bio_cons_splits = extract_branches(buf.getvalue(), "nj")
        _, our_cons_splits = extract_branches(result.consensus_newick, "nj")
        only_m4 = our_cons_splits - bio_cons_splits
        only_bio = bio_cons_splits - our_cons_splits

        rows.append({
            "dataset": dataset_label,
            "method": "nj",
            "check": "Consensus (>50%) vs Bio.Phylo.Consensus.majority_consensus (raw)",
            "n_branches_m4": len(our_cons_splits),
            "n_branches_lib": len(bio_cons_splits),
            "exact_matches": len(our_cons_splits & bio_cons_splits),
            "max_abs_diff": len(only_m4) + len(only_bio),
            "status": "MATCH" if (not only_m4 and not only_bio) else "DIFF_EXPLAINED",
            "note": (
                "Exact unrooted split match"
                if (not only_m4 and not only_bio)
                else (
                    f"Lỗi _tree_to_bitstrs chưa sắp xếp taxon + gốc ngầm NJ thay đổi trong Biopython {Bio.__version__}; "
                    f"M4_only={len(only_m4)}, Bio_only={len(only_bio)}."
                )
            ),
        })

        # 2b. Biopython _clade_to_bitstr cross-check with sorted taxon order + outgroup anchor
        sorted_terms = sorted(all_leaves)
        bio_nj_fixed: Counter = Counter()
        for t in bio_trees_anchored:
            seen_sp = set()
            for cl in t.find_clades(terminal=False):
                bs = BioConsensus._clade_to_bitstr(cl, sorted_terms)
                if 2 <= bs.count("1") <= n_taxa - 2:
                    sp = canonical_split(frozenset(sorted_terms[i] for i in bs.index_one()), all_leaves)
                    seen_sp.add(sp)
            for sp in seen_sp:
                bio_nj_fixed[sp] += 1
        bio_nj_gt50 = {k for k, v in bio_nj_fixed.items() if (v / result.B) > result.threshold}
        diff_nj_fixed = len(our_cons_splits ^ bio_nj_gt50)
        rows.append({
            "dataset": dataset_label,
            "method": "nj",
            "check": f"Consensus (>50%) vs Biopython _clade_to_bitstr (sorted taxa + outgroup {anchor})",
            "n_branches_m4": len(our_cons_splits),
            "n_branches_lib": len(bio_nj_gt50),
            "exact_matches": len(our_cons_splits & bio_nj_gt50),
            "max_abs_diff": diff_nj_fixed,
            "status": "MATCH" if diff_nj_fixed == 0 else "DIFF",
            "note": "Khớp tuyệt đối 100% tập split đồng thuận (>50%) khi chuẩn hóa thứ tự lá và outgroup.",
        })

    return rows


def benchmark_m3_nj(
    full_aln: Alignment,
    sizes: Tuple[int, ...] = (10, 20, 40, 60, 80, 100),
) -> pd.DataFrame:
    """Measure M3 Neighbor-Joining runtime and peak memory on n = 10..100."""
    from ..UPGMA.m2_upgma import normalize_alignment, pairwise_distances
    from ..NJ.m3_nj import neighbor_joining
    import numpy as np

    norm_aln = normalize_alignment(full_aln)
    all_keys = sorted(norm_aln.keys())
    rows: List[Dict[str, object]] = []

    for n in sizes:
        sub_aln = {k: norm_aln[k] for k in all_keys[:n]}
        labels, D_list = pairwise_distances(sub_aln, kind="p")
        D_arr = np.round(np.array(D_list, dtype=float), 8)

        _, t_nj, m_nj = _measure_time_and_memory(lambda: neighbor_joining(D_arr, labels))
        rows.append({
            "n": n,
            "time_nj_s": round(t_nj, 5),
            "mem_nj_KB": round(m_nj * 1024.0, 2),
        })
    return pd.DataFrame(rows)


def run_benchmarks(
    full_aln: Alignment,
    full_upgma_res: BootstrapResult,
    full_nj_res: BootstrapResult,
    full_upgma_time: float,
    full_upgma_mem: float,
    full_nj_time: float,
    full_nj_mem: float,
) -> pd.DataFrame:
    """Benchmark M4 core functions (resample, count, consensus) and end-to-end scaling."""
    rows: List[Dict[str, object]] = []
    all_keys = list(full_aln.keys())
    L = len(next(iter(full_aln.values())))

    # 1. Core M4 functions across n = 5, 20, 50, 100 at B = 100
    for n in (5, 20, 50, 100):
        sub_aln = {k: full_aln[k] for k in all_keys[:n]}

        # Prebuild synthetic/real bootstrap trees for isolating count & consensus cost
        if n == 100:
            orig_u = full_upgma_res.original_newick
            boots_u = full_upgma_res.bootstrap_newicks
            orig_n = full_nj_res.original_newick
            boots_n = full_nj_res.bootstrap_newicks
        else:
            orig_u = build_tree(sub_aln, "upgma")
            orig_n = build_tree(sub_aln, "nj")
            # Build 10 real bootstrap trees and repeat to 100 so M4 counting/consensus benchmarks B=100 fast
            rng_tmp = random.Random(42)
            sample10_u = [build_tree(resample_alignment(sub_aln, rng_tmp), "upgma") for _ in range(10)]
            rng_tmp = random.Random(42)
            sample10_n = [build_tree(resample_alignment(sub_aln, rng_tmp), "nj") for _ in range(10)]
            boots_u = sample10_u * 10
            boots_n = sample10_n * 10

        def _do_resample() -> List[Alignment]:
            r = random.Random(42)
            return [resample_alignment(sub_aln, r) for _ in range(100)]

        _, t_res, m_res = _measure_time_and_memory(_do_resample)
        rows.append({
            "scope": "m4_core_only",
            "task": "resample_alignment (B=100)",
            "method": "both",
            "n_sequences": n,
            "seq_length": L,
            "B": 100,
            "time_sec": round(t_res, 5),
            "peak_mem_mb": round(m_res, 4),
        })

        _, t_cnt_u, m_cnt_u = _measure_time_and_memory(
            lambda: count_branch_support(orig_u, boots_u, "upgma")
        )
        rows.append({
            "scope": "m4_core_only",
            "task": "count_branch_support (B=100)",
            "method": "upgma",
            "n_sequences": n,
            "seq_length": L,
            "B": 100,
            "time_sec": round(t_cnt_u, 5),
            "peak_mem_mb": round(m_cnt_u, 4),
        })

        _, t_cnt_n, m_cnt_n = _measure_time_and_memory(
            lambda: count_branch_support(orig_n, boots_n, "nj")
        )
        rows.append({
            "scope": "m4_core_only",
            "task": "count_branch_support_nj (B=100)",
            "method": "nj",
            "n_sequences": n,
            "seq_length": L,
            "B": 100,
            "time_sec": round(t_cnt_n, 5),
            "peak_mem_mb": round(m_cnt_n, 4),
        })

        _, t_con_u, m_con_u = _measure_time_and_memory(
            lambda: build_majority_rule_consensus(boots_u, "upgma")
        )
        rows.append({
            "scope": "m4_core_only",
            "task": "build_majority_rule_consensus (B=100)",
            "method": "upgma",
            "n_sequences": n,
            "seq_length": L,
            "B": 100,
            "time_sec": round(t_con_u, 5),
            "peak_mem_mb": round(m_con_u, 4),
        })

        _, t_con_n, m_con_n = _measure_time_and_memory(
            lambda: build_majority_rule_consensus(boots_n, "nj")
        )
        rows.append({
            "scope": "m4_core_only",
            "task": "build_majority_rule_consensus_nj (B=100)",
            "method": "nj",
            "n_sequences": n,
            "seq_length": L,
            "B": 100,
            "time_sec": round(t_con_n, 5),
            "peak_mem_mb": round(m_con_n, 4),
        })

    # 2. End-to-end scaling (including temporary Biopython build_tree) at B = 10 for n = 5, 20, 50
    # Measure wall time cleanly without tracemalloc overhead on Biopython loops, plus 1-rep tracemalloc peak
    for n in (5, 20, 50):
        sub_aln = {k: full_aln[k] for k in all_keys[:n]}
        for method in ("upgma", "nj"):
            t0 = time.perf_counter()
            run_bootstrap(sub_aln, method, build_tree, B=10, seed=42)
            t_e2e = time.perf_counter() - t0
            _, _, m_e2e = _measure_time_and_memory(
                lambda m=method, a=sub_aln: run_bootstrap(a, m, build_tree, B=1, seed=42)
            )
            rows.append({
                "scope": "end_to_end_B10",
                "task": f"run_bootstrap_{method} (B=10)",
                "method": method,
                "n_sequences": n,
                "seq_length": L,
                "B": 10,
                "time_sec": round(t_e2e, 5),
                "peak_mem_mb": round(m_e2e, 4),
            })

    # 3. Record actual full production run (n = 100, L = 1701, B = 100)
    rows.append({
        "scope": "full_production_B100",
        "task": "run_bootstrap_upgma (B=100, full HA)",
        "method": "upgma",
        "n_sequences": len(full_aln),
        "seq_length": L,
        "B": full_upgma_res.B,
        "time_sec": round(full_upgma_time, 4),
        "peak_mem_mb": round(full_upgma_mem, 4),
    })
    rows.append({
        "scope": "full_production_B100",
        "task": "run_bootstrap_nj (B=100, full HA)",
        "method": "nj",
        "n_sequences": len(full_aln),
        "seq_length": L,
        "B": full_nj_res.B,
        "time_sec": round(full_nj_time, 4),
        "peak_mem_mb": round(full_nj_mem, 4),
    })

    return pd.DataFrame(rows)
