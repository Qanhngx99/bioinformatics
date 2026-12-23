"""Publication-quality tree and statistical visualizations for M4.

Implements custom matplotlib circular (radial) cladogram/phylogram rendering
optimized for 100-leaf trees, color-coded by collection year (2009-2016) with
bootstrap support annotations directly on internal branches, plus support
distribution and performance benchmark charts.
"""

from __future__ import annotations

import math
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from .m4_bootstrap import TreeNode, parse_newick

# Chronological colorblind-aware palette for years 2009-2016
YEAR_COLORS: Dict[int, str] = {
    2009: "#1f4e79",  # deep navy
    2010: "#2b8cbe",  # steel blue
    2011: "#1b9e77",  # teal
    2012: "#66a61e",  # olive green
    2013: "#d9a404",  # goldenrod
    2014: "#e67e22",  # warm orange
    2015: "#d95f02",  # burnt orange
    2016: "#b2182b",  # crimson red
}


def _support_color(val: float) -> str:
    if val >= 70.0:
        return "#1b7837"  # strong support (dark green)
    if val > 50.0:
        return "#e66101"  # moderate majority support (orange)
    return "#999999"      # weak support (gray)


def _compute_tree_layout(
    root: TreeNode,
    use_branch_lengths: bool = False,
) -> Tuple[Dict[int, float], Dict[int, float], List[TreeNode]]:
    """Compute angular coordinate (theta in [0, 2*pi)) and radial depth for each node.

    For cladogram mode (``use_branch_lengths=False``), all leaves sit on a clean
    outer circle (radius = 1.0) and internal nodes are spaced evenly by topological
    depth so 100-leaf trees and polytomies remain highly legible.
    """
    leaves_order: List[TreeNode] = []

    def _collect_leaves(node: TreeNode) -> None:
        if node.is_leaf:
            leaves_order.append(node)
        else:
            for ch in node.children:
                _collect_leaves(ch)

    _collect_leaves(root)
    n_leaves = len(leaves_order)

    # Assign angular positions with a small gap at 0 deg for readability
    angles: Dict[int, float] = {}
    span = 2.0 * math.pi * 0.96
    start_angle = 0.02 * math.pi
    for i, leaf in enumerate(leaves_order):
        angles[id(leaf)] = start_angle + (i / max(n_leaves, 1)) * span

    def _assign_internal_angles(node: TreeNode) -> float:
        if node.is_leaf:
            return angles[id(node)]
        child_angles = [_assign_internal_angles(ch) for ch in node.children]
        ang = 0.5 * (min(child_angles) + max(child_angles))
        angles[id(node)] = ang
        return ang

    _assign_internal_angles(root)

    radii: Dict[int, float] = {}
    if use_branch_lengths:
        raw_r: Dict[int, float] = {}

        def _walk_len(node: TreeNode, cur: float) -> None:
            raw_r[id(node)] = cur
            for ch in node.children:
                bl = max(ch.length if ch.length is not None else 0.0, 0.0)
                _walk_len(ch, cur + bl)

        _walk_len(root, 0.0)
        max_r = max(raw_r.values()) or 1.0
        for k, v in raw_r.items():
            radii[k] = 0.08 + 0.92 * (v / max_r)
    else:
        # Compute height from leaves so all tips align on radius = 1.0
        heights: Dict[int, int] = {}

        def _height(node: TreeNode) -> int:
            if node.is_leaf:
                heights[id(node)] = 0
                return 0
            h = 1 + max(_height(ch) for ch in node.children)
            heights[id(node)] = h
            return h

        max_h = max(_height(root), 1)

        def _assign_r(node: TreeNode) -> None:
            if node.is_leaf:
                radii[id(node)] = 1.0
            else:
                radii[id(node)] = 0.08 + 0.92 * (1.0 - heights[id(node)] / max_h)
                for ch in node.children:
                    _assign_r(ch)

        _assign_r(root)

    return angles, radii, leaves_order


def plot_circular_tree(
    newick_str: str,
    metadata_df: pd.DataFrame,
    title: str,
    subtitle: str,
    out_path: str,
    show_support_threshold: float = 50.0,
    use_branch_lengths: bool = False,
) -> None:
    """Render a high-resolution circular phylogenetic tree colored by year with bootstrap support."""
    root = parse_newick(newick_str)
    angles, radii, _ = _compute_tree_layout(root, use_branch_lengths=use_branch_lengths)

    year_map = {}
    for _, row in metadata_df.iterrows():
        raw_acc = str(row["accession"]).strip()
        yr = int(row["year"])
        year_map[raw_acc] = yr
        year_map[raw_acc.replace(".", "_")] = yr

    fig = plt.figure(figsize=(14.5, 14.5), dpi=300)
    ax = fig.add_subplot(111)
    ax.set_aspect("equal")
    ax.axis("off")

    def _pol2cart(r: float, theta: float) -> Tuple[float, float]:
        return r * math.cos(theta), r * math.sin(theta)

    # Draw branches (arc at parent radius + radial spoke to child radius)
    def _draw_edges(node: TreeNode) -> None:
        if node.is_leaf:
            return
        r_p = radii[id(node)]
        child_thetas = [angles[id(ch)] for ch in node.children]
        t_min, t_max = min(child_thetas), max(child_thetas)
        arc_thetas = np.linspace(t_min, t_max, max(12, int((t_max - t_min) * 80)))
        ax.plot(
            r_p * np.cos(arc_thetas),
            r_p * np.sin(arc_thetas),
            color="#444444",
            linewidth=0.85,
            zorder=1,
        )

        for ch in node.children:
            t_c = angles[id(ch)]
            r_c = radii[id(ch)]
            x0, y0 = _pol2cart(r_p, t_c)
            x1, y1 = _pol2cart(r_c, t_c)
            edge_color = "#444444"
            lw = 0.85
            if ch.is_leaf and ch.name in year_map:
                edge_color = YEAR_COLORS.get(year_map[ch.name], "#444444")
                lw = 1.0
            ax.plot([x0, x1], [y0, y1], color=edge_color, linewidth=lw, zorder=2)
            _draw_edges(ch)

    _draw_edges(root)

    # Draw leaves (colored dots + radial labels) and internal bootstrap support nodes
    def _draw_nodes(node: TreeNode, is_root: bool = False) -> None:
        r = radii[id(node)]
        theta = angles[id(node)]
        x, y = _pol2cart(r, theta)

        if node.is_leaf:
            acc = node.name or ""
            yr = year_map.get(acc, 0)
            col = YEAR_COLORS.get(yr, "#333333")
            ax.scatter([x], [y], s=18, color=col, edgecolors="white", linewidths=0.35, zorder=4)

            # Place label slightly outside max radius = 1.0 for clean ring alignment
            r_lbl = max(r, 1.0) + 0.025
            lx, ly = _pol2cart(r_lbl, theta)
            deg = math.degrees(theta) % 360.0
            if 90.0 < deg < 270.0:
                rot = deg + 180.0
                ha = "right"
            else:
                rot = deg
                ha = "left"
            label_text = f"{acc} ({yr})" if yr else acc
            ax.text(
                lx,
                ly,
                label_text,
                fontsize=6.2,
                color=col,
                rotation=rot,
                rotation_mode="anchor",
                ha=ha,
                va="center",
                fontfamily="DejaVu Sans",
            )
            return

        # Internal node: check if numeric bootstrap support is attached
        if not is_root and node.name is not None:
            try:
                sup_val = float(node.name)
            except ValueError:
                sup_val = None
            if sup_val is not None:
                scol = _support_color(sup_val)
                dot_size = 22 if sup_val >= 70 else (15 if sup_val > 50 else 8)
                ax.scatter(
                    [x], [y], s=dot_size, color=scol, edgecolors="white",
                    linewidths=0.35, zorder=5
                )
                if sup_val > show_support_threshold:
                    # Place small support badge slightly inward/offset
                    ax.text(
                        x,
                        y,
                        f"{int(round(sup_val))}",
                        fontsize=5.4,
                        fontweight="bold" if sup_val >= 70 else "normal",
                        color="#111111",
                        ha="center",
                        va="center",
                        bbox=dict(
                            boxstyle="round,pad=0.12",
                            facecolor="white",
                            edgecolor=scol,
                            linewidth=0.55,
                            alpha=0.88,
                        ),
                        zorder=6,
                    )

        for ch in node.children:
            _draw_nodes(ch, is_root=False)

    _draw_nodes(root, is_root=True)

    # Set limits with room for radial labels
    ax.set_xlim(-1.38, 1.38)
    ax.set_ylim(-1.38, 1.38)

    # Title and subtitle
    fig.suptitle(title, fontsize=15, fontweight="bold", y=0.975)
    ax.set_title(subtitle, fontsize=10.5, color="#444444", pad=6)

    # Legends: Year colors + Bootstrap support tiers
    year_handles = [
        Patch(facecolor=YEAR_COLORS[yr], edgecolor="none", label=str(yr))
        for yr in sorted(YEAR_COLORS.keys())
    ]
    sup_handles = [
        Line2D([0], [0], marker="o", color="w", label="Bootstrap ≥ 70% (Mạnh)",
               markerfacecolor="#1b7837", markersize=7.5),
        Line2D([0], [0], marker="o", color="w", label="Bootstrap 51–69% (Trung bình)",
               markerfacecolor="#e66101", markersize=6.5),
        Line2D([0], [0], marker="o", color="w", label="Bootstrap ≤ 50% (Yếu)",
               markerfacecolor="#999999", markersize=5.0),
    ]

    leg1 = ax.legend(
        handles=year_handles,
        title="Năm thu mẫu (HA H1N1)",
        loc="upper left",
        bbox_to_anchor=(0.01, 1.01),
        frameon=True,
        facecolor="white",
        edgecolor="#cccccc",
        fontsize=8.5,
        title_fontsize=9,
        ncol=2,
    )
    ax.add_artist(leg1)
    ax.legend(
        handles=sup_handles,
        title="Độ hỗ trợ nhánh (B = 100)",
        loc="upper right",
        bbox_to_anchor=(0.99, 1.01),
        frameon=True,
        facecolor="white",
        edgecolor="#cccccc",
        fontsize=8.5,
        title_fontsize=9,
    )

    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.955])
    fig.savefig(out_path, dpi=300, bbox_inches="tight", pad_inches=0.25, facecolor="white")
    plt.close(fig)


def plot_bootstrap_comparison(
    support_df: pd.DataFrame,
    out_path: str,
) -> None:
    """Plot UPGMA vs NJ bootstrap support distribution and support-by-branch-size."""
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=300)

    # Panel A: Tiered bar comparison (<=50%, 51-69%, 70-89%, >=90%)
    tiers = ["≤ 50%", "51–69%", "70–89%", "≥ 90%"]

    def _tier_counts(sub: pd.DataFrame) -> List[int]:
        s = sub["support"] * 100.0
        return [
            int((s <= 50.0).sum()),
            int(((s > 50.0) & (s < 70.0)).sum()),
            int(((s >= 70.0) & (s < 90.0)).sum()),
            int((s >= 90.0).sum()),
        ]

    upgma_df = support_df[support_df["method"] == "upgma"]
    nj_df = support_df[support_df["method"] == "nj"]
    c_u = _tier_counts(upgma_df)
    c_n = _tier_counts(nj_df)

    x = np.arange(len(tiers))
    width = 0.36
    bars1 = axes[0].bar(x - width / 2, c_u, width, label=f"UPGMA (n={len(upgma_df)} clades)", color="#2b8cbe")
    bars2 = axes[0].bar(x + width / 2, c_n, width, label=f"NJ (n={len(nj_df)} splits)", color="#e66101")

    for bars in (bars1, bars2):
        for b in bars:
            h = b.get_height()
            axes[0].text(
                b.get_x() + b.get_width() / 2,
                h + 0.8,
                str(int(h)),
                ha="center",
                va="bottom",
                fontsize=9,
                fontweight="bold",
            )

    axes[0].set_xticks(x)
    axes[0].set_xticklabels(tiers, fontsize=10)
    axes[0].set_ylabel("Số lượng nhánh nội bộ", fontsize=10.5)
    axes[0].set_xlabel("Ngưỡng độ hỗ trợ Bootstrap (%)", fontsize=10.5)
    axes[0].set_title("A. Phân bố độ hỗ trợ nhánh: UPGMA vs NJ", fontsize=11.5, fontweight="bold")
    axes[0].legend(frameon=True)
    axes[0].grid(axis="y", linestyle="--", alpha=0.35)
    axes[0].set_ylim(0, max(c_u + c_n) * 1.18)

    # Panel B: Support vs Branch Size
    axes[1].scatter(
        upgma_df["size"],
        upgma_df["support"] * 100.0,
        alpha=0.72,
        s=36,
        color="#2b8cbe",
        edgecolors="white",
        linewidths=0.4,
        label="UPGMA (clade size)",
    )
    axes[1].scatter(
        nj_df["size"],
        nj_df["support"] * 100.0,
        alpha=0.72,
        s=36,
        marker="^",
        color="#e66101",
        edgecolors="white",
        linewidths=0.4,
        label="NJ (smaller split size)",
    )
    axes[1].axhline(50.0, color="#555555", linestyle="--", linewidth=1.0, label="Ngưỡng đồng thuận (50%)")
    axes[1].axhline(70.0, color="#1b7837", linestyle=":", linewidth=1.2, label="Ngưỡng hỗ trợ mạnh (70%)")
    axes[1].set_xlabel("Kích thước nhánh (số lá)", fontsize=10.5)
    axes[1].set_ylabel("Độ hỗ trợ Bootstrap (%)", fontsize=10.5)
    axes[1].set_title("B. Quan hệ giữa kích thước nhánh và độ hỗ trợ", fontsize=11.5, fontweight="bold")
    axes[1].legend(frameon=True, fontsize=8.5, loc="lower right")
    axes[1].grid(True, linestyle="--", alpha=0.35)
    axes[1].set_ylim(-3, 105)

    fig.suptitle(
        "Đánh giá độ tin cậy cây phát sinh gen HA cúm A(H1N1) (n = 100, L = 1701 nt, B = 100, seed = 42)",
        fontsize=12.5,
        fontweight="bold",
        y=1.01,
    )
    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_benchmark(benchmark_df: pd.DataFrame, out_path: str) -> None:
    """Plot runtime and peak memory scaling of M4 functions vs number of sequences n."""
    sub_m4 = benchmark_df[benchmark_df["scope"] == "m4_core_only"].copy()
    sub_e2e = benchmark_df[benchmark_df["scope"] == "end_to_end_B10"].copy()

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.0), dpi=300)

    # Panel A: Core M4 functions runtime (ms) vs n (B=100)
    for func_name, color, marker in [
        ("resample_alignment (B=100)", "#2b8cbe", "o"),
        ("count_branch_support (B=100)", "#1b9e77", "s"),
        ("build_majority_rule_consensus (B=100)", "#d95f02", "^"),
    ]:
        df_f = sub_m4[sub_m4["task"] == func_name].sort_values("n_sequences")
        if not df_f.empty:
            axes[0].plot(
                df_f["n_sequences"],
                df_f["time_sec"] * 1000.0,
                marker=marker,
                linewidth=2.0,
                color=color,
                label=func_name,
            )

    axes[0].set_xlabel("Số trình tự (n)", fontsize=10.5)
    axes[0].set_ylabel("Thời gian thực thi (ms)", fontsize=10.5)
    axes[0].set_title("A. Thời gian phần code M4 (B = 100, L = 1701)", fontsize=11.5, fontweight="bold")
    axes[0].legend(frameon=True, fontsize=8.5)
    axes[0].grid(True, linestyle="--", alpha=0.35)

    # Panel B: Peak memory (MB) vs n
    for func_name, disp_label, color, marker in [
        ("resample_alignment (B=100)", "resample_alignment (giữ cả 100 bản)", "#2b8cbe", "o"),
        ("count_branch_support (B=100)", "count_branch_support (B=100)", "#1b9e77", "s"),
        ("build_majority_rule_consensus (B=100)", "build_majority_rule_consensus (B=100)", "#d95f02", "^"),
    ]:
        df_f = sub_m4[sub_m4["task"] == func_name].sort_values("n_sequences")
        if not df_f.empty:
            axes[1].plot(
                df_f["n_sequences"],
                df_f["peak_mem_mb"],
                marker=marker,
                linewidth=2.0,
                color=color,
                label=disp_label,
            )

    sub_full = benchmark_df[benchmark_df["scope"].isin(["end_to_end_B10", "full_production_B100"])].copy()
    if not sub_full.empty:
        for method_key, disp_label, color, marker in [
            ("upgma", "run_bootstrap UPGMA (streaming)", "#7570b3", "D"),
            ("nj", "run_bootstrap NJ (streaming)", "#e7298a", "v"),
        ]:
            df_e = sub_full[sub_full["method"] == method_key].sort_values("n_sequences")
            if not df_e.empty:
                axes[1].plot(
                    df_e["n_sequences"],
                    df_e["peak_mem_mb"],
                    marker=marker,
                    linestyle="--",
                    linewidth=1.8,
                    color=color,
                    label=disp_label,
                )

    axes[1].set_xlabel("Số trình tự (n)", fontsize=10.5)
    axes[1].set_ylabel("Bộ nhớ đỉnh (MB, tracemalloc)", fontsize=10.5)
    axes[1].set_title("B. Bộ nhớ đỉnh (Peak Memory) theo cỡ mẫu n", fontsize=11.5, fontweight="bold")
    axes[1].legend(frameon=True, fontsize=8.0)
    axes[1].grid(True, linestyle="--", alpha=0.35)

    fig.suptitle("Đánh giá hiệu năng (Thời gian & Bộ nhớ) — Mảng M4", fontsize=12.5, fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
