#!/usr/bin/env python3
"""Generate publication-quality 300 DPI Matplotlib figures for Bounds & Diagnosis reports."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["mathtext.fontset"] = "stix"
plt.rcParams["axes.edgecolor"] = "#334155"
plt.rcParams["axes.linewidth"] = 0.8

GROUP_LABELS_VN = {
    "samples": "Samples",
    "gain": "Gain-dom",
    "tight_budget": "Tight Budget",
    "risk": "Risk-dom",
    "dense_dag": "Dense DAG",
    "mixed": "Mixed",
}

PALETTE = {
    "ub1": "#94A3B8",
    "ub2": "#3B82F6",
    "ub3": "#0F4C81",
    "score": "#10B981",
    "gap_g": "#2563EB",
    "gap_c": "#F59E0B",
    "gap_e": "#EF4444",
    "accent": "#6366F1",
}


def plot_group_bounds_comparison(
    group_stats: List[Dict],
    mode: str,
    out_path: Path,
) -> Path:
    """Figure 1: Compare UB1 vs UB2 vs UB3 (and Score in Mode 2) across test families."""
    labels = [GROUP_LABELS_VN.get(g["group"], g["group"]) for g in group_stats]
    x = np.arange(len(labels))

    ub1 = [g["avg_UB1"] for g in group_stats]
    ub2 = [g["avg_UB2"] for g in group_stats]
    ub3 = [g["avg_UB_tight"] for g in group_stats]

    fig, ax = plt.subplots(figsize=(8.6, 4.3), dpi=300)
    if mode == "full":
        scores = [g["avg_score"] for g in group_stats]
        w = 0.20
        bars = [
            ax.bar(x - 1.5 * w, ub1, w, label=r"$\mathrm{UB}_1$ (Nhanh $O(N^2)$)", color=PALETTE["ub1"]),
            ax.bar(x - 0.5 * w, ub2, w, label=r"$\mathrm{UB}_2$ (Gán tách rời)", color=PALETTE["ub2"]),
            ax.bar(x + 0.5 * w, ub3, w, label=r"$\mathrm{UB}_{\mathrm{tight}}$ (Trần gộp chặt)", color=PALETTE["ub3"]),
            ax.bar(x + 1.5 * w, scores, w, label="Điểm thực tế Solver", color=PALETTE["score"]),
        ]
        for b_set in bars[2:]:
            for rect in b_set:
                h = rect.get_height()
                ax.annotate(
                    f"{h:.1f}",
                    xy=(rect.get_x() + rect.get_width() / 2.0, h),
                    xytext=(0, 2.5),
                    textcoords="offset points",
                    ha="center",
                    va="bottom",
                    fontsize=7.2,
                    fontweight="bold",
                    color="#1E293B",
                )
        ax.set_title("Biểu đồ 1: So sánh các tầng trần lý thuyết và điểm thực tế theo nhóm test", fontsize=10.5, fontweight="bold", pad=10)
    else:
        w = 0.25
        bars = [
            ax.bar(x - w, ub1, w, label=r"$\mathrm{UB}_1$ (Nhanh $O(N^2)$)", color=PALETTE["ub1"]),
            ax.bar(x, ub2, w, label=r"$\mathrm{UB}_2$ (Gán tách rời $O(N^3)$)", color=PALETTE["ub2"]),
            ax.bar(x + w, ub3, w, label=r"$\mathrm{UB}_{\mathrm{tight}} = \min(\mathrm{UB}_2, \mathrm{UB}_3)$", color=PALETTE["ub3"]),
        ]
        for b_set in bars:
            for rect in b_set:
                h = rect.get_height()
                ax.annotate(
                    f"{h:.1f}",
                    xy=(rect.get_x() + rect.get_width() / 2.0, h),
                    xytext=(0, 2.5),
                    textcoords="offset points",
                    ha="center",
                    va="bottom",
                    fontsize=7.2,
                    color="#1E293B",
                )
        ax.set_title("Biểu đồ 1: So sánh các tầng trần lý thuyết (UB1, UB2, UB_tight) theo nhóm test", fontsize=10.5, fontweight="bold", pad=10)

    ax.set_ylabel("Điểm trung bình (thang 0 – 100)", fontsize=9)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_ylim(0, max(ub1) * 1.18 + 2.0)
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8, loc="upper right")

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def plot_secondary_diagnosis(
    group_stats: List[Dict],
    mode: str,
    out_path: Path,
) -> Path:
    """Figure 2: Stacked Log-Gap Decomposition (Mode 2) OR Budget Tightness & Arc Pruning (Mode 1)."""
    labels = [GROUP_LABELS_VN.get(g["group"], g["group"]) for g in group_stats]
    x = np.arange(len(labels))

    if mode == "full":
        gap_g = np.array([g["avg_gap_G"] for g in group_stats])
        gap_c = np.array([g["avg_gap_Cost"] for g in group_stats])
        gap_e = np.array([g["avg_gap_E"] for g in group_stats])
        ratios = [g["avg_ratio_pct"] for g in group_stats]

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 4.1), dpi=300, gridspec_kw={"width_ratios": [1.35, 1.0]})

        ax1.bar(x, gap_g, width=0.55, label=r"$\mathrm{Gap}_G$ (Cộng tác $S$)", color=PALETTE["gap_g"])
        ax1.bar(x, gap_c, width=0.55, bottom=gap_g, label=r"$\mathrm{Gap}_{Cost}$ (Chi phí $Cost/B$)", color=PALETTE["gap_c"])
        ax1.bar(x, gap_e, width=0.55, bottom=gap_g + gap_c, label=r"$\mathrm{Gap}_E$ (Rủi ro $0.002E$)", color=PALETTE["gap_e"])

        totals = gap_g + gap_c + gap_e
        for i, tot in enumerate(totals):
            ax1.annotate(
                f"{tot:.3f}",
                xy=(x[i], tot),
                xytext=(0, 3),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=7.5,
                fontweight="bold",
                color="#1E293B",
            )
        ax1.set_title("Phân rã nguồn mất điểm Log-Gap (so với UB2)", fontsize=9.5, fontweight="bold")
        ax1.set_ylabel(r"$\ln(\mathrm{UB}_2 / \mathrm{Points})$", fontsize=9)
        ax1.set_xticks(x)
        ax1.set_xticklabels(labels, fontsize=7.8, rotation=15, ha="right")
        ax1.set_ylim(0, max(float(np.max(totals)) * 1.22, 0.05))
        ax1.grid(axis="y", linestyle="--", alpha=0.4)
        ax1.set_axisbelow(True)
        ax1.spines["top"].set_visible(False)
        ax1.spines["right"].set_visible(False)
        ax1.legend(fontsize=7.5, frameon=True, facecolor="white", edgecolor="#CBD5E1", loc="upper right")

        bar_colors = ["#10B981" if r >= 85 else ("#F59E0B" if r >= 70 else "#EF4444") for r in ratios]
        bars2 = ax2.barh(x, ratios, color=bar_colors, height=0.55)
        ax2.axvline(85.0, color="#0F766E", linestyle="--", linewidth=1.1, alpha=0.85)
        ax2.text(85.0, -0.52, "Mốc 85%", fontsize=7.0, fontweight="bold", color="#0F766E", ha="center", va="bottom")
        for rect in bars2:
            w_val = rect.get_width()
            ax2.annotate(
                f"{w_val:.1f}%",
                xy=(w_val, rect.get_y() + rect.get_height() / 2.0),
                xytext=(4, 0),
                textcoords="offset points",
                ha="left",
                va="center",
                fontsize=7.8,
                fontweight="bold",
                color="#1E293B",
            )
        ax2.set_title("Tỷ lệ đạt trần Score / UB_tight (%)", fontsize=9.5, fontweight="bold", pad=12)
        ax2.set_xlabel("Tỷ lệ đạt trần (%)", fontsize=8.5)
        ax2.set_yticks(x)
        ax2.set_yticklabels(labels, fontsize=8)
        ax2.set_ylim(len(labels) - 0.35, -0.78)
        ax2.set_xlim(0, 118)
        ax2.grid(axis="x", linestyle="--", alpha=0.4)
        ax2.set_axisbelow(True)
        ax2.spines["top"].set_visible(False)
        ax2.spines["right"].set_visible(False)

        fig.suptitle("Biểu đồ 2: Chẩn đoán nguồn mất điểm (Định lý 4) & hiệu suất đạt trần theo nhóm", fontsize=10.5, fontweight="bold", y=0.99)
    else:
        clb_pct = [100.0 * g["avg_C_LB_over_B"] for g in group_stats]
        pruned_pct = [g["avg_pruned_arcs_pct"] for g in group_stats]
        tight_pct = [g["avg_tightening_pct"] for g in group_stats]

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 4.1), dpi=300)
        bars1 = ax1.bar(x, clb_pct, width=0.55, color="#F59E0B")
        ax1.axhline(90.0, color="#DC2626", linestyle="--", linewidth=1.0, alpha=0.75, label="Ngưỡng ngân sách chặt (90%)")
        for rect in bars1:
            h = rect.get_height()
            ax1.annotate(
                f"{h:.1f}%",
                xy=(rect.get_x() + rect.get_width() / 2.0, h),
                xytext=(0, 3),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=7.8,
                fontweight="bold",
            )
        ax1.set_title(r"Độ chặt ngân sách trung bình ($C_{\mathrm{LB}} / B$)", fontsize=9.5, fontweight="bold")
        ax1.set_ylabel(r"$C_{\mathrm{LB}} / B$ (%)", fontsize=8.5)
        ax1.set_xticks(x)
        ax1.set_xticklabels(labels, fontsize=8, rotation=15, ha="right")
        ax1.set_ylim(0, 125)
        ax1.grid(axis="y", linestyle="--", alpha=0.4)
        ax1.set_axisbelow(True)
        ax1.spines["top"].set_visible(False)
        ax1.spines["right"].set_visible(False)
        ax1.legend(fontsize=7.5, loc="upper left")

        w = 0.36
        b_p = ax2.bar(x - w / 2.0, pruned_pct, w, label="Cung chuyển tiếp bị loại (%)", color="#0F4C81")
        b_t = ax2.bar(x + w / 2.0, tight_pct, w, label="Thu hẹp khoảng [l, r] (%)", color="#14B8A6")
        for rect in b_p:
            h = rect.get_height()
            ax2.annotate(f"{h:.1f}%", xy=(rect.get_x() + rect.get_width() / 2.0, h), xytext=(-1, 2.5), textcoords="offset points", ha="center", va="bottom", fontsize=6.6)
        for rect in b_t:
            h = rect.get_height()
            ax2.annotate(f"{h:.1f}%", xy=(rect.get_x() + rect.get_width() / 2.0, h), xytext=(1, 2.5), textcoords="offset points", ha="center", va="bottom", fontsize=6.6)

        ax2.set_title("Hiệu quả tiền xử lý (Domain Prop. & Cắt cung A)", fontsize=9.5, fontweight="bold")
        ax2.set_ylabel("Tỷ lệ loại bỏ / thu hẹp (%)", fontsize=8.5)
        ax2.set_xticks(x)
        ax2.set_xticklabels(labels, fontsize=8, rotation=15, ha="right")
        ax2.set_ylim(0, 125)
        ax2.grid(axis="y", linestyle="--", alpha=0.4)
        ax2.set_axisbelow(True)
        ax2.spines["top"].set_visible(False)
        ax2.spines["right"].set_visible(False)
        ax2.legend(fontsize=7.5, loc="upper left")

        fig.suptitle("Biểu đồ 2: Độ chặt ngân sách C_LB/B và mức thu hẹp không gian tìm kiếm sau tiền xử lý", fontsize=10.5, fontweight="bold", y=0.99)

    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def plot_stress_convergence(stress_results: List[Dict], out_path: Path) -> Optional[Path]:
    """Figure 3: Score convergence curve over time vs UB_tight."""
    if not stress_results:
        return None

    fig, ax = plt.subplots(figsize=(8.6, 4.2), dpi=300)
    colors = ["#2563EB", "#10B981", "#F59E0B", "#EF4444", "#8B5CF6"]

    for idx, item in enumerate(stress_results):
        col = colors[idx % len(colors)]
        xs = [pt["time_limit"] for pt in item["curve"]]
        ys = [pt["ratio_pct"] for pt in item["curve"]]
        lbl = f"{item['group']} (N={item['N']}, UB={item['UB_tight']:.1f})"
        ax.plot(xs, ys, marker="o", linewidth=2.0, markersize=5.5, color=col, label=lbl)
        ax.annotate(
            f"{ys[-1]:.1f}%",
            xy=(xs[-1], ys[-1]),
            xytext=(5, 0),
            textcoords="offset points",
            va="center",
            fontsize=7.5,
            fontweight="bold",
            color=col,
        )

    ax.axvline(4.65, color="#334155", linestyle=":", linewidth=1.2, label="Mốc chuẩn CF (4.65s)")
    ax.axhline(100.0, color="#94A3B8", linestyle="--", linewidth=1.0, label="Trần lý thuyết (100%)")

    ax.set_title("Biểu đồ 3: Đường cong hội tụ tỷ lệ đạt trần (Score / UB_tight %) theo ngân sách thời gian", fontsize=10.2, fontweight="bold", pad=10)
    ax.set_xlabel("Ngưỡng thời gian chạy thuật toán (giây)", fontsize=9)
    ax.set_ylabel(r"Tỷ lệ đạt trần $\mathrm{Score} / \mathrm{UB}_{\mathrm{tight}}$ (%)", fontsize=9)
    ax.set_ylim(0, 108)
    ax.grid(True, linestyle="--", alpha=0.4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(fontsize=7.5, frameon=True, facecolor="white", edgecolor="#CBD5E1", loc="lower right")

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path
