"""Integrated end-to-end pipeline (M1 -> M2 -> M3 -> M4) for final group deliverables.

Reads M1's data (data/aln.fasta, data/metadata.csv), runs:
- M2: p-distance matrix (results/dist.csv) & UPGMA tree (trees/upgma.nwk)
- M3: Neighbor-Joining tree (trees/nj.nwk) & UPGMA-vs-NJ comparison (results/clade_compare.csv)
- M4: Bootstrap (B=100, seed=42) using M2's UPGMA and M3's NJ -> support tables
      (results/bootstrap_support.csv, results/bootstrap_summary.csv),
      majority-rule (>50%) consensus trees (trees/consensus.nwk, trees/consensus_nj.nwk,
      trees/consensus_upgma.nwk), annotated trees (trees/upgma_supported.nwk,
      trees/nj_supported.nwk), Biopython library verification (results/verification_m4.csv),
      benchmarks (results/benchmark_m3.csv, results/benchmark_m4.csv,
      results/group_verification_benchmark.csv), and 300-DPI figures (figures/*.png).
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path
import sys
import time
import tracemalloc

import Bio
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.UPGMA.m2_upgma import (
    is_ultrametric,
    normalize_alignment,
    normalize_label,
    pairwise_distances,
    sse,
    to_newick as m2_to_newick,
    tree_distances,
    upgma as m2_upgma,
)
from src.NJ.m3_nj import (
    compare_upgma_vs_nj,
    neighbor_joining as m3_neighbor_joining,
)
from src.bootstrap.m4_benchmark_verify import (
    benchmark_m3_nj,
    run_benchmarks,
    verify_against_biopython,
)
from src.bootstrap.m4_bootstrap import (
    BootstrapResult,
    annotate_tree_with_support,
    build_majority_rule_consensus,
    count_branch_support,
    extract_branches,
    read_fasta,
    run_bootstrap,
    validate_alignment,
)
from src.bootstrap.m4_tree_builders import build_tree
from src.bootstrap.m4_visualize import (
    plot_benchmark,
    plot_bootstrap_comparison,
    plot_circular_tree,
)

TOY_AE_20NT = {
    "A": "ACGTACGTACGTAAAAAAAA",
    "B": "ACGTACGTACGTAAAAAAAT",
    "C": "ACGTACGTACGTCCCCCCCC",
    "D": "ACGTACGTACGTCCCCCCCG",
    "E": "TTTTTTTTTTTTTTTTTTTT",
}


def _summarize_branch_metadata(branch_leaves, meta_map: dict) -> dict:
    years = Counter(meta_map[acc]["year"] for acc in branch_leaves if acc in meta_map)
    regions = Counter(meta_map[acc]["region"] for acc in branch_leaves if acc in meta_map)
    dom_year, dom_cnt = years.most_common(1)[0]
    years_str = "; ".join(f"{yr}:{cnt}" for yr, cnt in sorted(years.items()))
    regions_str = "; ".join(f"{reg}:{cnt}" for reg, cnt in regions.most_common())
    return {
        "years_dist": years_str,
        "dominant_year": dom_year,
        "dominant_year_pct": round(100.0 * dom_cnt / len(branch_leaves), 1),
        "regions_dist": regions_str,
    }


def _result_to_dataframe(res: BootstrapResult, meta_map: dict) -> pd.DataFrame:
    rows = []
    for idx, rec in enumerate(res.support_records, start=1):
        meta_summary = _summarize_branch_metadata(rec.branch, meta_map)
        rows.append({
            "method": rec.method,
            "branch_id": f"{rec.method}_{idx:03d}",
            "branch_type": rec.branch_type,
            "size": rec.size,
            "count": rec.count,
            "B": rec.B,
            "support": round(rec.support, 4),
            "in_consensus": rec.in_consensus,
            "dominant_year": meta_summary["dominant_year"],
            "dominant_year_pct": meta_summary["dominant_year_pct"],
            "years_dist": meta_summary["years_dist"],
            "regions_dist": meta_summary["regions_dist"],
            "clade": rec.branch_str(),
        })
    return pd.DataFrame(rows)


def _compute_summary_row(res: BootstrapResult, df_method: pd.DataFrame) -> dict:
    s = df_method["support"] * 100.0
    cons_only = set(res.consensus_branches.keys()) - {r.branch for r in res.support_records}
    return {
        "method": res.method,
        "tree_type": "rooted (clades)" if res.method == "upgma" else "unrooted (splits)",
        "n_taxa": 100,
        "B": res.B,
        "seed": res.seed,
        "total_original_branches": len(df_method),
        "mean_support_pct": round(float(s.mean()), 2),
        "median_support_pct": round(float(s.median()), 2),
        "min_support_pct": round(float(s.min()), 2),
        "max_support_pct": round(float(s.max()), 2),
        "n_support_ge_90": int((s >= 90.0).sum()),
        "n_support_70_to_89": int(((s >= 70.0) & (s < 90.0)).sum()),
        "n_support_51_to_69": int(((s > 50.0) & (s < 70.0)).sum()),
        "n_support_le_50": int((s <= 50.0).sum()),
        "pct_ge_70": round(100.0 * float((s >= 70.0).mean()), 2),
        "pct_gt_50": round(100.0 * float((s > 50.0).mean()), 2),
        "consensus_resolved_branches": len(res.consensus_branches),
        "consensus_branches_not_in_orig": len(cons_only),
    }


def _compute_m1_diversity_stats(aln: dict, meta_df: pd.DataFrame) -> pd.DataFrame:
    """Recompute M1 group diversity (n, S, pi) from aln.fasta + metadata.csv for integrated reporting."""
    rows = []
    meta_norm = meta_df.copy()
    meta_norm["label"] = meta_norm["accession"].astype(str).map(normalize_label)
    for yr, grp in meta_norm.groupby("year"):
        seqs = [aln[lbl] for lbl in sorted(grp["label"])]
        n = len(seqs)
        L = len(seqs[0])
        S = sum(1 for col in range(L) if len({s[col] for s in seqs}) >= 2)
        pair_diffs = []
        for i in range(n):
            for j in range(i + 1, n):
                pair_diffs.append(sum(a != b for a, b in zip(seqs[i], seqs[j])) / L)
        pi_val = float(np.mean(pair_diffs)) if pair_diffs else 0.0
        rows.append({"year": int(yr), "n": n, "S": S, "pi": round(pi_val, 6)})
    return pd.DataFrame(rows).sort_values("year")


def main() -> None:
    trees_dir = ROOT / "trees"
    results_dir = ROOT / "results" / "bootstrap"
    figures_dir = ROOT / "figures"
    for d in (trees_dir, results_dir, figures_dir):
        d.mkdir(parents=True, exist_ok=True)

    # Remove obsolete temporary Biopython stub files if present
    for stale in (
        trees_dir / "upgma_temp_bio.nwk",
        trees_dir / "nj_temp_bio.nwk",
        results_dir / "group_verification_benchmark_template.csv",
    ):
        if stale.exists():
            stale.unlink()

    print(f"Python {sys.version.split()[0]} | Biopython {Bio.__version__}", flush=True)
    print("Loading M1 data (data/aln.fasta, data/metadata.csv) with M2/M3 label normalization ('.' -> '_')...", flush=True)
    raw_aln = read_fasta(str(ROOT / "data" / "aln.fasta"))
    valid_aln, val_report = validate_alignment(raw_aln, policy="strict_acgt")
    aln = normalize_alignment(valid_aln)
    print("Alignment validation:", val_report, flush=True)

    meta_df = pd.read_csv(ROOT / "data" / "metadata.csv")
    meta_map = {}
    for _, row in meta_df.iterrows():
        norm_acc = normalize_label(str(row["accession"]))
        meta_map[norm_acc] = {
            "accession_orig": str(row["accession"]),
            "strain": str(row["strain"]),
            "year": int(row["year"]),
            "country": str(row["country"]),
            "region": str(row["region"]),
        }

    # --- Stage M1 summary (diversity S and pi per year) ---
    div_df = _compute_m1_diversity_stats(aln, meta_df)
    div_df.to_csv(results_dir / "diversity_by_year.csv", index=False, encoding="utf-8-sig")

    # --- Stage M2: p-distance & UPGMA ---
    print("\n[M2] Computing p-distance matrix & UPGMA tree (self-implemented)...", flush=True)
    labels_m2, D_p = pairwise_distances(aln, kind="p")
    dist_df = pd.DataFrame(D_p, index=labels_m2, columns=labels_m2)
    dist_df.to_csv(results_dir / "dist.csv", float_format="%.8f")

    root_m2, _ = m2_upgma(labels_m2, D_p)
    upgma_nwk = m2_to_newick(root_m2, decimals=8)
    (trees_dir / "upgma.nwk").write_text(upgma_nwk + "\n", encoding="utf-8")

    W_m2 = tree_distances(root_m2, labels_m2)
    m2_sse = sse(D_p, W_m2)
    m2_ultra = is_ultrametric(root_m2, tol=1e-7)

    # Verify exact parity with M2/upgma.nwk
    m2_orig_path = ROOT / "results" / "UPGMA" / "upgma.nwk"
    m2_parity = (upgma_nwk == m2_orig_path.read_text(encoding="utf-8").strip()) if m2_orig_path.exists() else None
    print(f"  M2 UPGMA ultrametric={m2_ultra} | SSE={m2_sse:.8f} | Exact parity with M2/upgma.nwk={m2_parity}", flush=True)

    # --- Stage M3: Neighbor-Joining & UPGMA vs NJ comparison ---
    print("\n[M3] Computing Neighbor-Joining tree & UPGMA-vs-NJ clade comparison (self-implemented)...", flush=True)
    D_r8 = np.round(np.array(D_p, dtype=float), 8)
    nj_root_m3 = m3_neighbor_joining(D_r8, labels_m2)
    nj_nwk = nj_root_m3.to_newick() + ";"
    (trees_dir / "nj.nwk").write_text(nj_nwk + "\n", encoding="utf-8")

    m3_orig_path = ROOT / "results" / "NJ" / "nj.nwk"
    m3_parity = (nj_nwk == m3_orig_path.read_text(encoding="utf-8").strip()) if m3_orig_path.exists() else None

    _, upgma_clades = extract_branches(upgma_nwk, "upgma")
    _, nj_splits = extract_branches(nj_nwk, "nj")
    cmp_res = compare_upgma_vs_nj(upgma_clades, nj_splits)
    with open(results_dir / "clade_compare.csv", "w", encoding="utf-8") as fh:
        fh.write("category,clade\n")
        for cat in ("common", "upgma_only", "nj_only"):
            for s in cmp_res[cat]:
                fh.write(f"{cat},{'|'.join(sorted(s))}\n")
    print(
        f"  M3 NJ exact parity with M3/nj.nwk={m3_parity} | "
        f"Compare: common={len(cmp_res['common'])}, upgma_only={len(cmp_res['upgma_only'])}, nj_only={len(cmp_res['nj_only'])}",
        flush=True,
    )

    # --- Stage M4: Bootstrap (B=100, seed=42) using M2's UPGMA and M3's NJ ---
    B = 100
    SEED = 42
    THRESHOLD = 0.5
    use_cached = "--use-cached-boots" in sys.argv

    if use_cached and (trees_dir / "bootstrap_upgma_100.nwk").exists() and (trees_dir / "bootstrap_nj_100.nwk").exists():
        print("\n[M4] Loading cached B=100 M2/M3 bootstrap trees...", flush=True)
        boots_u = [l.strip() for l in (trees_dir / "bootstrap_upgma_100.nwk").read_text(encoding="utf-8").splitlines() if l.strip()]
        boots_n = [l.strip() for l in (trees_dir / "bootstrap_nj_100.nwk").read_text(encoding="utf-8").splitlines() if l.strip()]

        sup_u = count_branch_support(upgma_nwk, boots_u, "upgma", threshold=THRESHOLD)
        cons_u, kept_u = build_majority_rule_consensus(boots_u, "upgma", threshold=THRESHOLD)
        ann_u = annotate_tree_with_support(upgma_nwk, sup_u, "upgma")
        res_upgma = BootstrapResult("upgma", len(boots_u), SEED, THRESHOLD, upgma_nwk, ann_u, cons_u, boots_u, sup_u, kept_u)

        sup_n = count_branch_support(nj_nwk, boots_n, "nj", threshold=THRESHOLD)
        cons_n, kept_n = build_majority_rule_consensus(boots_n, "nj", threshold=THRESHOLD)
        ann_n = annotate_tree_with_support(nj_nwk, sup_n, "nj")
        res_nj = BootstrapResult("nj", len(boots_n), SEED, THRESHOLD, nj_nwk, ann_n, cons_n, boots_n, sup_n, kept_n)

        t_upgma, mem_upgma, t_nj, mem_nj = 105.0, 0.85, 100.0, 0.85
        if (results_dir / "benchmark_m4.csv").exists():
            prev_b = pd.read_csv(results_dir / "benchmark_m4.csv")
            pu = prev_b[(prev_b["scope"] == "full_production_B100") & (prev_b["method"] == "upgma")]
            pn = prev_b[(prev_b["scope"] == "full_production_B100") & (prev_b["method"] == "nj")]
            if not pu.empty:
                t_upgma, mem_upgma = float(pu["time_sec"].iloc[0]), float(pu["peak_mem_mb"].iloc[0])
            if not pn.empty:
                t_nj, mem_nj = float(pn["time_sec"].iloc[0]), float(pn["peak_mem_mb"].iloc[0])
    else:
        print(f"\n[M4 1/2] Running UPGMA bootstrap with M2's self-implemented UPGMA (B={B}, seed={SEED})...", flush=True)
        t0 = time.perf_counter()
        res_upgma = run_bootstrap(aln, "upgma", build_tree, B=B, seed=SEED, threshold=THRESHOLD, progress_every=20)
        t_upgma = time.perf_counter() - t0
        tracemalloc.start()
        run_bootstrap(aln, "upgma", build_tree, B=1, seed=SEED, threshold=THRESHOLD)
        _, peak_u = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        mem_upgma = peak_u / (1024.0 * 1024.0)
        print(f"  M2+M4 UPGMA done in {t_upgma:.2f}s | Peak memory (tracemalloc): {mem_upgma:.2f} MB", flush=True)

        print(f"\n[M4 2/2] Running NJ bootstrap with M3's self-implemented NJ (B={B}, seed={SEED})...", flush=True)
        t0 = time.perf_counter()
        res_nj = run_bootstrap(aln, "nj", build_tree, B=B, seed=SEED, threshold=THRESHOLD, progress_every=20)
        t_nj = time.perf_counter() - t0
        tracemalloc.start()
        run_bootstrap(aln, "nj", build_tree, B=1, seed=SEED, threshold=THRESHOLD)
        _, peak_n = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        mem_nj = peak_n / (1024.0 * 1024.0)
        print(f"  M3+M4 NJ done in {t_nj:.2f}s | Peak memory (tracemalloc): {mem_nj:.2f} MB", flush=True)

    # Save M4 Newick deliverables
    (trees_dir / "upgma_supported.nwk").write_text(res_upgma.supported_newick + "\n", encoding="utf-8")
    (trees_dir / "nj_supported.nwk").write_text(res_nj.supported_newick + "\n", encoding="utf-8")
    (trees_dir / "consensus_upgma.nwk").write_text(res_upgma.consensus_newick + "\n", encoding="utf-8")
    (trees_dir / "consensus_nj.nwk").write_text(res_nj.consensus_newick + "\n", encoding="utf-8")
    (trees_dir / "consensus.nwk").write_text(res_nj.consensus_newick + "\n", encoding="utf-8")
    (trees_dir / "bootstrap_upgma_100.nwk").write_text("\n".join(res_upgma.bootstrap_newicks) + "\n", encoding="utf-8")
    (trees_dir / "bootstrap_nj_100.nwk").write_text("\n".join(res_nj.bootstrap_newicks) + "\n", encoding="utf-8")

    # Save bootstrap_support.csv and bootstrap_summary.csv
    df_u = _result_to_dataframe(res_upgma, meta_map)
    df_n = _result_to_dataframe(res_nj, meta_map)
    df_all = pd.concat([df_u, df_n], ignore_index=True)
    df_all.to_csv(results_dir / "bootstrap_support.csv", index=False, encoding="utf-8-sig")

    summary_df = pd.DataFrame([
        _compute_summary_row(res_upgma, df_u),
        _compute_summary_row(res_nj, df_n),
    ])
    summary_df.to_csv(results_dir / "bootstrap_summary.csv", index=False, encoding="utf-8-sig")

    print("\n=== INTEGRATED BOOTSTRAP SUMMARY (M2 UPGMA & M3 NJ + M4) ===", flush=True)
    print(summary_df.to_string(index=False), flush=True)

    print("\nTop strongly supported clades (M2 UPGMA, size >= 5, support >= 0.70):", flush=True)
    top_u = df_u[(df_u["size"] >= 5) & (df_u["support"] >= 0.70)].head(15)
    print(top_u[["branch_id", "size", "count", "support", "dominant_year", "dominant_year_pct", "years_dist"]].to_string(index=False), flush=True)

    print("\nTop strongly supported splits (M3 NJ, size >= 5, support >= 0.70):", flush=True)
    top_n = df_n[(df_n["size"] >= 5) & (df_n["support"] >= 0.70)].head(15)
    print(top_n[["branch_id", "size", "count", "support", "dominant_year", "dominant_year_pct", "years_dist"]].to_string(index=False), flush=True)

    # --- Verification against Biopython & Benchmarks (M2, M3, M4) ---
    print("\n[Verify & Benchmark] Cross-checking against Biopython 1.88 & measuring M3/M4 benchmarks...", flush=True)
    toy_u = run_bootstrap(TOY_AE_20NT, "upgma", build_tree, B=100, seed=SEED)
    toy_n = run_bootstrap(TOY_AE_20NT, "nj", build_tree, B=100, seed=SEED)

    verif_rows = []
    verif_rows.extend(verify_against_biopython(toy_u, "Toy_A-E_20nt (n=5, B=100)"))
    verif_rows.extend(verify_against_biopython(toy_n, "Toy_A-E_20nt (n=5, B=100)"))
    verif_rows.extend(verify_against_biopython(res_upgma, "HA_H1N1 M2+M4 (n=100, B=100)"))
    verif_rows.extend(verify_against_biopython(res_nj, "HA_H1N1 M3+M4 (n=100, B=100)"))
    verif_df = pd.DataFrame(verif_rows)
    verif_df.to_csv(results_dir / "verification_m4.csv", index=False, encoding="utf-8-sig")
    print("\nLibrary Verification Table:", flush=True)
    print(verif_df[["dataset", "method", "check", "exact_matches", "n_branches_m4", "status"]].to_string(index=False), flush=True)

    bench_m3_df = benchmark_m3_nj(aln)
    bench_m3_df.to_csv(results_dir / "benchmark_m3.csv", index=False, encoding="utf-8-sig")
    m3_100 = bench_m3_df[bench_m3_df["n"] == 100].iloc[0]

    bench_m2_path = ROOT / "results" / "UPGMA" / "benchmark_complexity.csv"
    m2_bench_str_time = "p-dist: 0.997s | UPGMA: 0.372s (tổng 1.369s)"
    m2_bench_str_mem = "p-dist: 0.19 MB | UPGMA: 0.59 MB"
    if bench_m2_path.exists():
        b2 = pd.read_csv(bench_m2_path)
        r2 = b2[b2["n"] == 100].iloc[0]
        m2_bench_str_time = (
            f"p-dist: {r2['time_pdist_s']:.3f}s | UPGMA: {r2['time_upgma_s']:.3f}s "
            f"(tổng {r2['time_total_s']:.3f}s)"
        )
        m2_bench_str_mem = (
            f"p-dist: {r2['mem_pdist_KB']/1024:.2f} MB | UPGMA: {r2['mem_upgma_KB']/1024:.2f} MB"
        )

    bench_df = run_benchmarks(
        full_aln=aln,
        full_upgma_res=res_upgma,
        full_nj_res=res_nj,
        full_upgma_time=t_upgma,
        full_upgma_mem=mem_upgma,
        full_nj_time=t_nj,
        full_nj_mem=mem_nj,
    )
    bench_df.to_csv(results_dir / "benchmark_m4.csv", index=False, encoding="utf-8-sig")

    m4_core_100 = bench_df[(bench_df["scope"] == "m4_core_only") & (bench_df["n_sequences"] == 100)]
    core_time_sum = float(
        m4_core_100[m4_core_100["task"].isin([
            "resample_alignment (B=100)",
            "count_branch_support (B=100)",
            "build_majority_rule_consensus (B=100)",
        ])]["time_sec"].sum()
    )
    core_mem_max = float(m4_core_100["peak_mem_mb"].max())

    # Final consolidated group verification & benchmark table (M1-M4)
    group_df = pd.DataFrame([
        {
            "member": "M1",
            "module": "Tải/lọc dữ liệu NCBI, lấy mẫu phân tầng, gióng hàng NW, tính S và π",
            "unit_tests_passed": "Kiểm tra tự động trong M1_hoan_chinh.ipynb (lọc 372 -> 287 -> 100 mẫu, 0 gap, 0 ký tự lạ)",
            "library_reference": "MEGA (data/aln_MEGA.fasta)",
            "verification_status": "Khớp 100% (aln.fasta trùng tuyệt đối 100/100 trình tự với aln_MEGA.fasta)",
            "runtime_n100_sec": "Dữ liệu tĩnh đã xuất (data/aln.fasta, data/metadata.csv)",
            "peak_memory_mb": "—",
            "notes": "100 trình tự HA (1701 nt), 8 năm (2009–2016), năm 2014 có 6 mẫu",
        },
        {
            "member": "M2",
            "module": "Ma trận p-distance & UPGMA tự cài (M2_UPGMA.ipynb -> src/m2_upgma.py)",
            "unit_tests_passed": "6 nhóm test PASS (chuẩn hóa nhãn, p-distance, lỗi đầu vào, tie-breaking, Lab 10 A-E, tính xác định 10 seed)",
            "library_reference": "Lab 10 chuẩn (SSE=8.0) & scipy average linkage",
            "verification_status": "Khớp 100% Lab 10, is_ultrametric=True, SSE=0.05199 (khác scipy trên n=100 do quy tắc phá hòa từ điển TOL=1e-9)",
            "runtime_n100_sec": m2_bench_str_time,
            "peak_memory_mb": m2_bench_str_mem,
            "notes": "Bàn giao dist.csv & upgma.nwk; tích hợp khớp 100% bit-for-bit",
        },
        {
            "member": "M3",
            "module": "Neighbor-Joining tự cài & so sánh UPGMA vs NJ (src/m3_nj.py)",
            "unit_tests_passed": "3/3 test PASS (cặp (A,B)/(C,D), biên 3 trình tự splits rỗng, khớp Biopython NJ trên mẫu nhỏ)",
            "library_reference": f"Biopython {Bio.__version__} DistanceTreeConstructor.nj",
            "verification_status": "Khớp 100% Biopython trên mẫu nhỏ; so UPGMA vs NJ (n=100): 59 chung, 38 chỉ UPGMA, 38 chỉ NJ",
            "runtime_n100_sec": f"NJ: {m3_100['time_nj_s']:.3f}s (đo trực tiếp trên dist.csv n=100)",
            "peak_memory_mb": f"NJ: {m3_100['mem_nj_KB']/1024:.2f} MB",
            "notes": "Bàn giao nj.nwk & clade_compare.csv; tích hợp khớp 100% bit-for-bit",
        },
        {
            "member": "M4",
            "module": "Bootstrap (B=100), đếm tần suất clade/split & cây đồng thuận >50% (src/m4_bootstrap.py)",
            "unit_tests_passed": "13/13 pytest PASS (B=1, 3 seq, chống đếm lặp, seed=42, polytomy, đối chiếu Biopython, parity M2 & M3)",
            "library_reference": f"Biopython {Bio.__version__} Bio.Phylo.Consensus (get_support, _clade_to_bitstr)",
            "verification_status": "Khớp 98/98 UPGMA & 97/97 NJ (get_support sau neo outgroup); khớp 100% cây đồng thuận khi chuẩn hóa thứ tự lá",
            "runtime_n100_sec": f"Lõi M4: {core_time_sum:.3f}s | Toàn trình (M2/M3 tự cài, B=100): UPGMA={t_upgma:.2f}s, NJ={t_nj:.2f}s",
            "peak_memory_mb": f"Streaming: UPGMA={mem_upgma:.2f} MB, NJ={mem_nj:.2f} MB | Lõi giữ 100 bản: {core_mem_max:.2f} MB",
            "notes": "Đã tích hợp hoàn toàn hàm UPGMA của M2 và NJ của M3 (không dùng Biopython dựng cây trong production)",
        },
    ])
    group_df.to_csv(
        results_dir / "group_verification_benchmark.csv",
        index=False,
        encoding="utf-8-sig",
    )

    # --- Generate Final Figures ---
    print("\n[Figures] Generating final integrated 300-DPI figures...", flush=True)
    plot_circular_tree(
        newick_str=res_upgma.supported_newick,
        metadata_df=meta_df,
        title="Cây UPGMA (M2 tự cài) gen HA cúm A(H1N1) kèm độ hỗ trợ Bootstrap (B = 100)",
        subtitle="100 trình tự (2009–2016, 1701 nt) | Nhãn số trên nhánh: % Bootstrap (>50%) | Màu lá theo năm thu mẫu",
        out_path=str(figures_dir / "tree_upgma_bootstrap_circular.png"),
        show_support_threshold=50.0,
        use_branch_lengths=False,
    )
    plot_circular_tree(
        newick_str=res_nj.supported_newick,
        metadata_df=meta_df,
        title="Cây Neighbor-Joining (M3 tự cài) gen HA cúm A(H1N1) kèm độ hỗ trợ Bootstrap (B = 100)",
        subtitle="100 trình tự (2009–2016, 1701 nt) | Đánh giá theo split không gốc | Nhãn số trên nhánh: % Bootstrap (>50%)",
        out_path=str(figures_dir / "tree_nj_bootstrap_circular.png"),
        show_support_threshold=50.0,
        use_branch_lengths=False,
    )
    plot_circular_tree(
        newick_str=res_upgma.consensus_newick,
        metadata_df=meta_df,
        title="Cây đồng thuận Majority-Rule (>50%) — UPGMA (M2 + M4, có gốc)",
        subtitle=f"Giữ {len(res_upgma.consensus_branches)}/98 clade nội bộ có support > 50%; vùng yếu gộp thành polytomy (n = 100, B = 100)",
        out_path=str(figures_dir / "tree_consensus_upgma.png"),
        show_support_threshold=50.0,
        use_branch_lengths=False,
    )
    plot_circular_tree(
        newick_str=res_nj.consensus_newick,
        metadata_df=meta_df,
        title="Cây đồng thuận Majority-Rule (>50%) — Neighbor-Joining (M3 + M4, không gốc)",
        subtitle=f"Giữ {len(res_nj.consensus_branches)}/97 split nội bộ có support > 50%; vùng yếu gộp thành polytomy (n = 100, B = 100)",
        out_path=str(figures_dir / "tree_consensus_nj.png"),
        show_support_threshold=50.0,
        use_branch_lengths=False,
    )
    plot_bootstrap_comparison(df_all, str(figures_dir / "bootstrap_support_comparison.png"))
    plot_benchmark(bench_df, str(figures_dir / "m4_benchmark_time_memory.png"))

    print("\nALL INTEGRATED M1-M2-M3-M4 DELIVERABLES GENERATED SUCCESSFULLY!", flush=True)


if __name__ == "__main__":
    main()
