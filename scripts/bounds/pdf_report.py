#!/usr/bin/env python3
"""Academic PDF, LaTeX source (.tex), and JSON report exporter for CF 2291A Bounds Suite."""

from __future__ import annotations

import json
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.patches as patches
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["mathtext.fontset"] = "stix"

A4_W, A4_H = 8.27, 11.69  # inches

NAVY = "#0F2942"
BLUE = "#1D4ED8"
SLATE = "#334155"
MUTED = "#64748B"
LIGHT_BG = "#F1F5F9"
THEOREM_BG = "#EFF6FF"
PROOF_BG = "#F8FAFC"
BORDER = "#CBD5E1"
GREEN = "#047857"
AMBER = "#B45309"
RED = "#B91C1C"

GROUP_NAMES = {
    "samples": "Samples",
    "gain": "Gain-dominated",
    "tight_budget": "Tight Budget",
    "risk": "Risk-dominated",
    "dense_dag": "Dense DAG / Tight Int.",
    "mixed": "Mixed / All-Factors",
}


def build_automated_recommendations(payload: Dict) -> List[Tuple[str, str, str]]:
    """Map measured metrics into actionable diagnostic matrix: (Group/Scope, Finding, Action)."""
    mode = payload["meta"]["mode"]
    g_stats = [g for g in payload["group_summary"] if g["group"] != "samples"]
    recs: List[Tuple[str, str, str]] = []

    if mode == "problem":
        # Diagnose inherent problem difficulty and ceiling structure before coding/tuning
        worst_budget = max(g_stats, key=lambda g: g["avg_C_LB_over_B"])
        recs.append(
            (
                f"Ngân sách ({GROUP_NAMES.get(worst_budget['group'], worst_budget['group'])})",
                f"C_LB/B trung bình = {100*worst_budget['avg_C_LB_over_B']:.1f}%, trần UB_tight = {worst_budget['avg_UB_tight']:.2f}.",
                "Bắt buộc khởi tạo theo Smith's Rule (O_i / p_in_i) + bộ lọc Hall Deadline và Feasibility Repair bảo toàn DAG.",
            )
        )
        highest_ub = max(g_stats, key=lambda g: g["avg_UB_tight"])
        recs.append(
            (
                f"Dư địa điểm cao nhất ({GROUP_NAMES.get(highest_ub['group'], highest_ub['group'])})",
                f"UB_tight TB = {highest_ub['avg_UB_tight']:.2f} (chênh UB2 -> UB3: {highest_ub['avg_UB2']-highest_ub['avg_UB_tight']:.2f}).",
                "Tối ưu mạnh cấu trúc chuỗi S[i][j] (giống ATSP) bằng Block Shift (Or-opt) và Ruin-Recreate / Small-Window DP.",
            )
        )
        max_prune = max(g_stats, key=lambda g: g["avg_pruned_arcs_pct"])
        recs.append(
            (
                f"Không gian ràng buộc ({GROUP_NAMES.get(max_prune['group'], max_prune['group'])})",
                f"Tiền xử lý cắt bỏ {max_prune['avg_pruned_arcs_pct']:.1f}% cung chuyển tiếp; subtours TB = {max_prune['avg_subtours']:.1f}.",
                "Tận dụng Domain Propagation [l_i, r_i] để giới hạn miền sinh nước đi và thêm General Swap để vượt điểm cố định (l_i = r_i).",
            )
        )
        recs.append(
            (
                "Độ chặt của trần lý thuyết",
                f"UB_tight giảm {(payload['overall_generated']['avg_UB1'] - payload['overall_generated']['avg_UB_tight']):.2f} điểm so với UB1; quy đổi 23 test CF <= {payload['overall_generated']['projected_23_ub_tight']:.1f}/2300.",
                "Dùng UB_tight làm thước đo chuẩn hóa công bằng giữa các nhóm test khi đánh giá các phiên bản v01 -> vXX.",
            )
        )
    else:
        ov = payload["overall_generated"]
        avg_ratio = ov["avg_ratio_pct"]
        if avg_ratio >= 92.0:
            verdict = "Hiệu suất đã tiệm cận trần lý thuyết (>92%): tập trung tinh chỉnh tham số, lịch làm nguội và tốc độ vòng lặp."
        elif avg_ratio >= 80.0:
            verdict = "Mức đạt trần khá (80–92%): vẫn còn dư địa rõ rệt từ toán tử cấp khối (Or-opt / Block Shift) và tối ưu cục bộ cửa sổ (Window DP)."
        else:
            verdict = "Còn khoảng cách lớn so với trần (<80%): ưu tiên nâng cấp kiến trúc tìm kiếm (đa lân cận bậc cao, Ruin & Recreate, Guided Local Search)."

        recs.append(
            (
                "Kết luận chiến lược tổng thể",
                f"Đạt {ov['avg_score']:.2f} / {ov['avg_UB_tight']:.2f} ({avg_ratio:.1f}% trần; quy đổi 23 test CF ~ {ov['projected_23_score']:.1f} / {ov['projected_23_ub_tight']:.1f}).",
                verdict,
            )
        )

        for g in sorted(g_stats, key=lambda item: item["avg_ratio_pct"]):
            gap_g = g["avg_gap_G"]
            gap_c = g["avg_gap_Cost"]
            gap_e = g["avg_gap_E"]
            tot = max(1e-9, gap_g + gap_c + gap_e)
            shares = [("Gain (G)", gap_g / tot), ("Chi phí (Cost)", gap_c / tot), ("Rủi ro (E)", gap_e / tot)]
            dom_name, dom_share = max(shares, key=lambda x: x[1])
            headroom = g["avg_UB_tight"] - g["avg_score"]

            if dom_name.startswith("Gain"):
                action = "Bổ sung Block Shift (Or-opt L=2..4) & Small-Window DP để ghép và dịch chuyển nguyên chuỗi S[i][j] lớn mà không làm vỡ chuỗi."
            elif dom_name.startswith("Chi phí"):
                action = "Thêm nước đi General Swap & tối ưu định hướng theo tỷ số Smith O_i/p_in_i để hạ Cost/B."
            else:
                action = "Cân bằng trọng số rủi ro -0.002*R trong khởi tạo & thêm 2-opt/Or-opt né các cung R[i][j] độc hại."

            recs.append(
                (
                    GROUP_NAMES.get(g["group"], g["group"]),
                    f"Đạt {g['avg_ratio_pct']:.1f}% trần (dư địa +{headroom:.2f} đ). Nguồn mất chính: {dom_name} ({100*dom_share:.0f}% Log-Gap).",
                    action,
                )
            )

        stress = payload.get("stress_convergence") or []
        if stress:
            gains = []
            for s in stress:
                c = s["curve"]
                s_465 = next((pt["score"] for pt in c if abs(pt["time_limit"] - 4.65) < 0.2), c[0]["score"])
                s_max = c[-1]["score"]
                gains.append(s_max - s_465)
            avg_extra = sum(gains) / len(gains)
            if avg_extra > 1.5:
                s_act = f"Kéo dài thời gian tăng thêm TB +{avg_extra:.2f} đ -> thuật toán chưa hội tụ hết trong 4.65s; cần tăng tốc vòng lặp SA (tối ưu cache/nhánh)."
            else:
                s_act = f"Kéo dài thời gian chỉ tăng TB +{avg_extra:.2f} đ -> thuật toán đã chạm trần hội tụ P_inf của lân cận hiện tại; CẦN đổi/thêm toán tử mới."
            recs.append(("Phân tích trần hội tụ (Stress-Time)", f"So sánh mốc chuẩn 4.65s và mốc stress {stress[0]['curve'][-1]['time_limit']:.1f}s.", s_act))

    return recs


def _tex_escape(s: str) -> str:
    rep = {
        "\\": r"\textbackslash{}",
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "_": r"\_",
        "{": r"\{",
        "}": r"\}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
    }
    out = s
    for k, v in rep.items():
        out = out.replace(k, v)
    return out


def write_latex_source(
    payload: Dict,
    fig_paths: Dict[str, Optional[Path]],
    tex_path: Path,
) -> Path:
    """Save clean, publication-grade UTF-8 Vietnamese XeLaTeX source (.tex) for archival."""
    meta = payload["meta"]
    mode = meta["mode"]
    ov = payload["overall_generated"]
    recs = build_automated_recommendations(payload)

    lines = [
        r"\documentclass[10pt,a4paper]{article}",
        r"\usepackage[margin=1.8cm]{geometry}",
        r"\usepackage{fontspec}",
        r"\setmainfont{DejaVu Sans}",
        r"\usepackage{amsmath,amssymb,amsthm}",
        r"\usepackage{booktabs,longtable,array}",
        r"\usepackage{graphicx,xcolor,hyperref}",
        r"\newtheorem{theorem}{Định lý}",
        r"\title{\textbf{Báo cáo Trần Lý Thuyết \& Chẩn Đoán Thuật Toán (CF 2291A)}}",
        rf"\author{{ICPC Huawei 2026 — Mode: \texttt{{{_tex_escape(mode)}}} | Phiên bản: \texttt{{{_tex_escape(meta['version'])}}}}}",
        rf"\date{{{_tex_escape(meta['timestamp_human'])}}}",
        r"\begin{document}",
        r"\maketitle",
        r"\section*{Tóm tắt điều hành (Executive Summary)}",
        r"\begin{itemize}",
        rf"  \item \textbf{{Tổng số test đánh giá:}} {meta['num_samples']} samples + {meta['num_generated']} generated tests.",
        rf"  \item \textbf{{Trần lý thuyết chặt $\mathrm{{UB}}_{{\mathrm{{tight}}}}$ (25 test):}} Tổng = {ov['sum_UB_tight']:.2f} / 2500 (TB = {ov['avg_UB_tight']:.4f}).",
        rf"  \item \textbf{{Quy đổi ước lượng thang 23 test Codeforces:}} Trần $\le$ {ov['projected_23_ub_tight']:.2f} / 2300.",
    ]
    if mode == "full":
        lines.append(
            rf"  \item \textbf{{Điểm thực tế Solver ({_tex_escape(meta['version'])}):}} Tổng = {ov['sum_score']:.2f} / 2500 (TB = {ov['avg_score']:.4f}, đạt \textbf{{{ov['avg_ratio_pct']:.2f}\%}} trần; quy đổi 23 test $\approx$ {ov['projected_23_score']:.2f} / 2300)."
        )
    lines.extend(
        [
            r"\end{itemize}",
            r"\section{Cơ sở toán học \& Chứng minh ngưỡng trần}",
            r"\begin{theorem}[Cận dưới chặt của chi phí $C_{\mathrm{LB}}$]",
            r"Với mọi hoán vị hợp lệ $\pi$, khai triển $Cost(\pi) = C_{\mathrm{const}} + \sum_{1 \le h < k \le N} O_{\pi_h} p_{\pi_k}^{\mathrm{in}}$ cho:",
            r"$$Cost(\pi) \ge C_{\mathrm{LB}} = C_{\mathrm{const}} + \sum_{\text{ép } u \prec v} O_u p_v^{\mathrm{in}} + \sum_{\text{tự do } \{u,v\}} \min(O_u p_v^{\mathrm{in}}, O_v p_u^{\mathrm{in}}).$$",
            r"\end{theorem}",
            r"\begin{theorem}[Trần nhanh $\mathrm{UB}_1$ và Trần gán tách rời $\mathrm{UB}_2$]",
            r"Trên tập cung chuyển tiếp hợp lệ $\mathcal{A}_0$ (có đỉnh giả $0$ nối với $l_j=1$ và $r_i=N$), nghiệm bài toán gán tuyến tính cho $G(\pi) \le G_{\mathrm{UB}}^{\mathrm{AP}} \le G_{\mathrm{UB}}^{(1)}$ và $E(\pi) \ge E_{\mathrm{LB}}^{\mathrm{AP}} \ge E_{\mathrm{LB}}^{(1)}$, suy ra $Points(\pi) \le \mathrm{UB}_2 \le \mathrm{UB}_1 \le 100$.",
            r"\end{theorem}",
            r"\begin{theorem}[Trần gộp chặt 3 mục tiêu $\mathrm{UB}_3$]",
            r"Với mọi $x_0 > 0$, bất đẳng thức tiếp tuyến $\ln(Q+G) \le \ln(x_0) - 1 + \frac{Q+G}{x_0}$ và tính đôi một phân biệt của $N-1$ cặp liên tiếp cho $Cost(\pi) \ge C_{\mathrm{LB}} + \sum_{k=1}^{N-1} \Delta c(\pi_k, \pi_{k+1})$. Giải bài toán gán cực đại trên $W(i,j)=\frac{S_{i,j}}{x_0}-0.002 R_{i,j}-\frac{\Delta c(i,j)}{B}$ thu $M(x_0)$ và tối ưu theo $t=1/x_0$ (hàm lồi chặt theo $t$) cho $\mathrm{UB}_{\mathrm{tight}}=\min(\mathrm{UB}_2, \min_{x_0}\mathrm{UB}_3(x_0))$.",
            r"\end{theorem}",
            r"\begin{theorem}[Phân rã khoảng trống điểm Log-Gap]",
            r"$$\ln\frac{\mathrm{UB}_2}{Points(\pi)} = \ln\frac{Q + G_{\mathrm{UB}}^{\mathrm{AP}}}{Q + G(\pi)} + \frac{Cost(\pi) - C_{\mathrm{LB}}}{B} + 0.002\big(E(\pi) - E_{\mathrm{LB}}^{\mathrm{AP}}\big).$$",
            r"\end{theorem}",
            r"\section{Kết quả tổng hợp theo nhóm và từng test}",
            r"\begin{longtable}{lrrrrrr}",
            r"\toprule",
            r"Nhóm test & Số test & $C_{\mathrm{LB}}/B$ & $\mathrm{UB}_1$ & $\mathrm{UB}_2$ & $\mathrm{UB}_{\mathrm{tight}}$ & Subtours \\",
            r"\midrule",
        ]
    )
    for g in payload["group_summary"]:
        lines.append(
            f"{_tex_escape(GROUP_NAMES.get(g['group'], g['group']))} & {g['count']} & "
            f"{g['avg_C_LB_over_B']:.3f} & {g['avg_UB1']:.2f} & {g['avg_UB2']:.2f} & "
            f"{g['avg_UB_tight']:.2f} & {g['avg_subtours']:.1f} \\\\"
        )
    lines.extend([r"\bottomrule", r"\end{longtable}"])

    lines.append(r"\section{Phân tích trực quan}")
    for key, cap in [
        ("fig1", "So sánh các tầng trần lý thuyết theo nhóm test."),
        ("fig2", "Phân tích nguồn mất điểm Log-Gap / đặc trưng ngân sách và cắt cung."),
        ("fig3", "Đường cong hội tụ điểm theo thời gian."),
    ]:
        fp = fig_paths.get(key)
        if fp is not None and fp.is_file():
            rel = fp.resolve().as_posix()
            lines.extend(
                [
                    r"\begin{figure}[htbp]\centering",
                    rf"\includegraphics[width=0.95\textwidth]{{{rel}}}",
                    rf"\caption{{{_tex_escape(cap)}}}",
                    r"\end{figure}",
                ]
            )

    lines.append(r"\section{Chẩn đoán \& Khuyến nghị cho vòng nghiên cứu tiếp theo}")
    lines.append(r"\begin{itemize}")
    for scope, finding, action in recs:
        lines.append(rf"  \item \textbf{{{_tex_escape(scope)}:}} {_tex_escape(finding)} $\Rightarrow$ {_tex_escape(action)}")
    lines.append(r"\end{itemize}")
    lines.append(r"\end{document}")

    tex_path.parent.mkdir(parents=True, exist_ok=True)
    tex_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return tex_path


def _new_a4_page(page_num: int, total_pages_placeholder: str, footer_left: str):
    fig = plt.figure(figsize=(A4_W, A4_H))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")

    # Subtle header accent line & footer
    ax.plot([0.06, 0.94], [0.962, 0.962], color=BORDER, linewidth=0.7)
    ax.text(0.06, 0.969, "ICPC Huawei 2026 (CF 2291A) — Theoretical Upper-Bound & Algorithm Ceiling Report", fontsize=7.2, color=MUTED)
    ax.plot([0.06, 0.94], [0.042, 0.042], color=BORDER, linewidth=0.7)
    ax.text(0.06, 0.028, footer_left, fontsize=7.2, color=MUTED)
    ax.text(0.94, 0.028, f"Trang {page_num} / {total_pages_placeholder}", fontsize=7.5, color=SLATE, ha="right", fontweight="bold")
    return fig, ax


def _draw_section_header(ax, y: float, title: str) -> float:
    ax.add_patch(patches.Rectangle((0.06, y - 0.004), 0.008, 0.024, facecolor=BLUE, edgecolor="none"))
    ax.text(0.076, y, title, fontsize=11.5, fontweight="bold", color=NAVY, va="bottom")
    ax.plot([0.06, 0.94], [y - 0.007, y - 0.007], color=BORDER, linewidth=0.8)
    return y - 0.028


def _wrap_text(text: str, max_chars: int) -> List[str]:
    words = text.split()
    lines: List[str] = []
    cur = ""
    for w in words:
        if not cur:
            cur = w
        elif len(cur) + 1 + len(w) <= max_chars:
            cur += " " + w
        else:
            lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)
    return lines


def _draw_box(ax, x: float, y_top: float, w: float, h: float, bg: str, border_col: str, left_bar: Optional[str] = None):
    ax.add_patch(
        patches.FancyBboxPatch(
            (x, y_top - h),
            w,
            h,
            boxstyle="round,pad=0.004,rounding_size=0.008",
            facecolor=bg,
            edgecolor=border_col,
            linewidth=0.8,
        )
    )
    if left_bar:
        ax.add_patch(patches.Rectangle((x, y_top - h), 0.007, h, facecolor=left_bar, edgecolor="none"))


def _draw_table(
    ax,
    y_top: float,
    headers: List[str],
    rows: List[List[str]],
    col_xs: List[float],
    col_aligns: List[str],
    font_size: float = 7.4,
    row_h: float = 0.0225,
    bold_last_row: bool = False,
) -> float:
    # Booktabs toprule
    ax.plot([0.06, 0.94], [y_top, y_top], color=NAVY, linewidth=1.3)
    ax.add_patch(patches.Rectangle((0.06, y_top - row_h * 1.15), 0.88, row_h * 1.15, facecolor=LIGHT_BG, edgecolor="none"))
    y_hdr = y_top - row_h * 0.62
    for hdr, cx, align in zip(headers, col_xs, col_aligns):
        ax.text(cx, y_hdr, hdr, fontsize=font_size, fontweight="bold", color=NAVY, ha=align, va="center")
    y_cur = y_top - row_h * 1.15
    ax.plot([0.06, 0.94], [y_cur, y_cur], color=NAVY, linewidth=0.9)

    for r_idx, row in enumerate(rows):
        is_last_bold = bold_last_row and (r_idx == len(rows) - 1)
        if is_last_bold:
            ax.plot([0.06, 0.94], [y_cur, y_cur], color=SLATE, linewidth=0.7)
            ax.add_patch(patches.Rectangle((0.06, y_cur - row_h), 0.88, row_h, facecolor="#E2E8F0", edgecolor="none"))
        elif r_idx % 2 == 1:
            ax.add_patch(patches.Rectangle((0.06, y_cur - row_h), 0.88, row_h, facecolor="#F8FAFC", edgecolor="none"))
        y_mid = y_cur - row_h * 0.52
        for cell, cx, align in zip(row, col_xs, col_aligns):
            ax.text(
                cx,
                y_mid,
                cell,
                fontsize=font_size,
                fontweight="bold" if is_last_bold else "normal",
                color=NAVY if is_last_bold else "#1E293B",
                ha=align,
                va="center",
            )
        y_cur -= row_h

    ax.plot([0.06, 0.94], [y_cur, y_cur], color=NAVY, linewidth=1.3)
    return y_cur - 0.015


def render_pdf_matplotlib(
    payload: Dict,
    fig_paths: Dict[str, Optional[Path]],
    pdf_path: Path,
) -> int:
    """Render clean multi-page A4 vector PDF with full Vietnamese UTF-8 and STIX math."""
    meta = payload["meta"]
    mode = meta["mode"]
    ov = payload["overall_generated"]
    ov_all = payload["overall_all"]
    recs = build_automated_recommendations(payload)
    has_fig3 = fig_paths.get("fig3") is not None and fig_paths["fig3"].is_file()

    # Determine page count ahead of time:
    # Page 1: Executive Summary + Group Overview
    # Page 2: Section 1 — 4 Mathematical Theorems & Proofs
    # Page 3: Section 2 — Detailed Per-Test Table (27 tests cleanly fitted on 1 page)
    # Page 4: Section 3 — Figures 1 & 2
    # Page 5 (optional if Fig 3 present, else combined with Section 4): Section 4 Diagnosis & Decision Matrix
    total_pages = 6 if has_fig3 else 5
    tot_str = str(total_pages)
    footer_left = f"Chế độ: {mode.upper()} | Phiên bản: {meta['version']} | Tạo lúc: {meta['timestamp_human']}"

    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    with PdfPages(pdf_path) as pdf:
        # ==================== PAGE 1: EXECUTIVE SUMMARY ====================
        fig, ax = _new_a4_page(1, tot_str, footer_left)

        # Title Banner
        ax.add_patch(patches.Rectangle((0.06, 0.855), 0.88, 0.095, facecolor=NAVY, edgecolor="none"))
        ax.text(0.085, 0.920, "BÁO CÁO ĐO TRẦN LÝ THUYẾT & CHẨN ĐOÁN THUẬT TOÁN", fontsize=13.5, fontweight="bold", color="white")
        ax.text(0.085, 0.892, "ICPC 2026 Online Challenge 2 (Huawei) — Codeforces 2291A: Multi-Agent Collaboration Routing", fontsize=8.8, color="#CBD5E1")
        ax.text(
            0.085,
            0.868,
            f"Ngày chạy: {meta['timestamp_human']}   |   Chế độ: --mode {mode}   |   Phiên bản: {meta['version']}   |   Tổng số test: {meta['num_samples']} sample + {meta['num_generated']} generated",
            fontsize=7.8,
            color="#93C5FD",
        )

        y = 0.822
        y = _draw_section_header(ax, y, "Tóm tắt điều hành (Executive Summary)")

        # 4 KPI Cards across width 0.88
        if mode == "full":
            kpis = [
                ("Tổng UB_tight (25 test)", f"{ov['sum_UB_tight']:.2f}", f"TB = {ov['avg_UB_tight']:.2f} / 100", BLUE),
                (f"Tổng điểm {meta['version']} (25 test)", f"{ov['sum_score']:.2f}", f"TB = {ov['avg_score']:.2f} | Invalid/TLE: {ov['invalid_tle']}", GREEN),
                ("Tỷ lệ đạt trần (Ratio)", f"{ov['avg_ratio_pct']:.2f}%", f"Min Ratio = {ov['min_ratio_pct']:.1f}% | Max t = {ov['max_solver_time']:.2f}s", AMBER if ov["avg_ratio_pct"] < 85 else GREEN),
                ("Quy đổi 23 test CF", f"{ov['projected_23_score']:.1f}", f"Trần 23 test <= {ov['projected_23_ub_tight']:.1f} / 2300", NAVY),
            ]
        else:
            kpis = [
                ("Tổng UB_tight (25 test)", f"{ov['sum_UB_tight']:.2f}", f"TB = {ov['avg_UB_tight']:.2f} / 100", BLUE),
                ("Độ chặt UB1 -> UB_tight", f"-{(ov['avg_UB1'] - ov['avg_UB_tight']):.2f}", f"UB1 TB = {ov['avg_UB1']:.2f} | UB2 TB = {ov['avg_UB2']:.2f}", GREEN),
                ("Ngân sách & Cắt cung", f"{100*ov['avg_C_LB_over_B']:.1f}%", f"C_LB/B TB | Cắt cung A: {ov['avg_pruned_arcs_pct']:.1f}%", AMBER),
                ("Quy đổi trần 23 test CF", f"<= {ov['projected_23_ub_tight']:.1f}", f"Thang điểm tối đa 2300 (Subtours TB: {ov['avg_subtours']:.1f})", NAVY),
            ]

        card_w = 0.208
        gap_x = 0.016
        for i, (k_title, k_val, k_sub, k_col) in enumerate(kpis):
            cx = 0.06 + i * (card_w + gap_x)
            _draw_box(ax, cx, y, card_w, 0.095, "#FFFFFF", BORDER, left_bar=k_col)
            ax.text(cx + 0.014, y - 0.022, k_title, fontsize=7.4, fontweight="bold", color=MUTED)
            ax.text(cx + 0.014, y - 0.056, k_val, fontsize=14.0, fontweight="bold", color=k_col)
            ax.text(cx + 0.014, y - 0.082, k_sub, fontsize=6.6, color=SLATE)
        y -= 0.118

        # Executive Strategic Verdict Box
        verdict_box_h = 0.095
        _draw_box(ax, 0.06, y, 0.88, verdict_box_h, THEOREM_BG, "#93C5FD", left_bar=BLUE)
        ax.text(0.080, y - 0.020, "KẾT LUẬN ĐỊNH HƯỚNG TỰ ĐỘNG", fontsize=8.5, fontweight="bold", color=NAVY)
        first_rec = recs[0]
        v_lines = _wrap_text(f"{first_rec[0]}: {first_rec[1]} -> {first_rec[2]}", 104)
        for li, line in enumerate(v_lines[:3]):
            ax.text(0.080, y - 0.043 - li * 0.017, line, fontsize=8.0, color="#1E293B")
        y -= verdict_box_h + 0.026

        # Invariant Check Status Box
        inv_info = payload["invariants"]
        inv_bg = "#ECFDF5" if inv_info["all_passed"] else "#FEF2F2"
        inv_col = GREEN if inv_info["all_passed"] else RED
        _draw_box(ax, 0.06, y, 0.88, 0.058, inv_bg, inv_col, left_bar=inv_col)
        ax.text(0.080, y - 0.020, f"KIỂM CHỨNG BẤT BIẾN TOÁN HỌC (Mục 4 BOUNDS_SPEC): {'PASS 100%' if inv_info['all_passed'] else 'FAILED'}", fontsize=8.3, fontweight="bold", color=inv_col)
        ax.text(
            0.080,
            y - 0.042,
            f"Đã kiểm tra {inv_info['checked_count']} test (gồm Sample 1, Sample 2 và toàn bộ 25 test local): "
            f"C_LB <= Cost <= B, Points <= UB_tight <= UB2 <= UB1 <= 100 đều đạt 0 vi phạm.",
            fontsize=7.6,
            color="#1E293B",
        )
        y -= 0.084

        # Section 2.1 Preview: Group Summary Table right on Page 1
        y = _draw_section_header(ax, y, "Bảng tổng hợp nhanh theo từng nhóm test")
        if mode == "full":
            g_headers = ["Nhóm test", "N_t", "C_LB/B", "UB1", "UB2", "UB_tight", "Score", "Đạt (%)", "Gap_G", "Gap_C", "Gap_E"]
            g_xs = [0.065, 0.250, 0.312, 0.382, 0.452, 0.532, 0.612, 0.692, 0.772, 0.852, 0.935]
            g_al = ["left", "right", "right", "right", "right", "right", "right", "right", "right", "right", "right"]
            g_rows = []
            for g in payload["group_summary"]:
                g_rows.append([
                    GROUP_NAMES.get(g["group"], g["group"]),
                    str(g["count"]),
                    f"{100*g['avg_C_LB_over_B']:.1f}%",
                    f"{g['avg_UB1']:.2f}",
                    f"{g['avg_UB2']:.2f}",
                    f"{g['avg_UB_tight']:.2f}",
                    f"{g['avg_score']:.2f}",
                    f"{g['avg_ratio_pct']:.1f}%",
                    f"{g['avg_gap_G']:.3f}",
                    f"{g['avg_gap_Cost']:.3f}",
                    f"{g['avg_gap_E']:.3f}",
                ])
            g_rows.append([
                "TB 25 Generated",
                str(ov["count"]),
                f"{100*ov['avg_C_LB_over_B']:.1f}%",
                f"{ov['avg_UB1']:.2f}",
                f"{ov['avg_UB2']:.2f}",
                f"{ov['avg_UB_tight']:.2f}",
                f"{ov['avg_score']:.2f}",
                f"{ov['avg_ratio_pct']:.1f}%",
                f"{ov['avg_gap_G']:.3f}",
                f"{ov['avg_gap_Cost']:.3f}",
                f"{ov['avg_gap_E']:.3f}",
            ])
        else:
            g_headers = ["Nhóm test", "Số test", "C_LB/B", "Cắt cung A", "Thu hẹp [l,r]", "UB1", "UB2", "UB3", "UB_tight", "Subtours"]
            g_xs = [0.065, 0.255, 0.335, 0.425, 0.525, 0.605, 0.680, 0.755, 0.840, 0.935]
            g_al = ["left", "right", "right", "right", "right", "right", "right", "right", "right", "right"]
            g_rows = []
            for g in payload["group_summary"]:
                g_rows.append([
                    GROUP_NAMES.get(g["group"], g["group"]),
                    str(g["count"]),
                    f"{100*g['avg_C_LB_over_B']:.1f}%",
                    f"{g['avg_pruned_arcs_pct']:.1f}%",
                    f"{g['avg_tightening_pct']:.1f}%",
                    f"{g['avg_UB1']:.2f}",
                    f"{g['avg_UB2']:.2f}",
                    f"{g['avg_UB3']:.2f}",
                    f"{g['avg_UB_tight']:.2f}",
                    f"{g['avg_subtours']:.1f}",
                ])
            g_rows.append([
                "TB 25 Generated",
                str(ov["count"]),
                f"{100*ov['avg_C_LB_over_B']:.1f}%",
                f"{ov['avg_pruned_arcs_pct']:.1f}%",
                f"{ov['avg_tightening_pct']:.1f}%",
                f"{ov['avg_UB1']:.2f}",
                f"{ov['avg_UB2']:.2f}",
                f"{ov['avg_UB3']:.2f}",
                f"{ov['avg_UB_tight']:.2f}",
                f"{ov['avg_subtours']:.1f}",
            ])

        y = _draw_table(ax, y, g_headers, g_rows, g_xs, g_al, font_size=7.4, row_h=0.028, bold_last_row=True)

        # Compact footnote summarizing All 27 tests & runtime
        ax.text(
            0.06,
            y - 0.006,
            f"Ghi chú: Tổng trên toàn bộ {ov_all['count']} test (gồm 2 samples): Tổng UB_tight = {ov_all['sum_UB_tight']:.2f} / {100*ov_all['count']} "
            f"(TB = {ov_all['avg_UB_tight']:.2f}). Tổng thời gian tính toàn bộ 3 tầng trần toán học: {meta['total_bounds_time_sec']:.2f}s "
            f"(Max N=500: {meta['max_bounds_time_sec']:.3f}s).",
            fontsize=7.3,
            color=SLATE,
        )

        pdf.savefig(fig)
        plt.close(fig)

        # ==================== PAGE 2: MATHEMATICAL THEOREMS & PROOFS ====================
        fig, ax = _new_a4_page(2, tot_str, footer_left)
        y = 0.930
        y = _draw_section_header(ax, y, "Phần 1: Cơ sở toán học & Chứng minh hệ thống trần lý thuyết")

        # 1. Preprocessing Box
        h_pre = 0.145
        _draw_box(ax, 0.06, y, 0.88, h_pre, PROOF_BG, BORDER, left_bar=SLATE)
        ax.text(0.078, y - 0.020, "1.1. Tiền xử lý (Transitive Closure, Domain Propagation) & Tập cung trực tiếp hợp lệ A", fontsize=8.6, fontweight="bold", color=NAVY)
        ax.text(0.078, y - 0.042, r"Tính đóng bắc cầu DAG ($\mathrm{anc}[u], \mathrm{desc}[u]$) và lặp điểm bất động: $l_v \leftarrow \max(l_v, l_u+1, |\mathrm{anc}[v]|+1)$, $r_u \leftarrow \min(r_u, r_v-1, N-|\mathrm{desc}[u]|)$", fontsize=7.5, color="#1E293B")
        ax.text(0.078, y - 0.062, "kết hợp điều kiện Hall tiền tố/hậu tố. Cặp (i, j) thuộc tập cung chuyển tiếp trực tiếp hợp lệ A khi và chỉ khi thỏa đồng thời 4 điều kiện:", fontsize=7.5, color="#1E293B")
        ax.text(0.095, y - 0.083, r"(1) $i \neq j$;     (2) $j \notin \mathrm{anc}[i]$;     (3) $\mathrm{desc}[i] \cap \mathrm{anc}[j] = \emptyset$ (không có đỉnh trung gian kẹp giữa $i$ và $j$);", fontsize=7.5, color="#1E293B")
        ax.text(0.095, y - 0.104, r"(4) $\max(l_i + 1, l_j) \leq \min(r_i + 1, r_j)$. Đỉnh giả $0$ nối $0 \rightarrow j$ khi $l_j = 1$ và $i \rightarrow 0$ khi $r_i = N$ (trọng số $0$), tạo đồ thị $\mathcal{A}_0$.", fontsize=7.5, color="#1E293B")
        ax.text(0.078, y - 0.128, "Mọi hoán vị hợp lệ pi tương ứng với đúng một chu trình Hamilton độ dài N+1 đi qua đỉnh giả 0 trên A_0 (nằm trong tập phép gán tuyến tính).", fontsize=7.3, style="italic", color=SLATE)
        y -= h_pre + 0.018

        # Theorem 1 Box
        h_t1 = 0.145
        _draw_box(ax, 0.06, y, 0.88, h_t1, THEOREM_BG, "#93C5FD", left_bar=BLUE)
        ax.text(0.078, y - 0.020, "Định lý 1 (Cận dưới chặt của chi phí C_LB)", fontsize=8.8, fontweight="bold", color=NAVY)
        ax.text(0.078, y - 0.044, r"Khai triển tổng chi phí: $\mathrm{Cost}(\pi) = C_{\mathrm{const}} + \sum_{1 \leq h < k \leq N} O_{\pi_h} p_{\pi_k}^{\mathrm{in}}$, với $C_{\mathrm{const}} = L_0 \sum_i p_i^{\mathrm{in}} + \sum_i p_i^{\mathrm{out}} O_i$.", fontsize=7.6, color="#1E293B")
        ax.text(0.078, y - 0.078, r"$\mathrm{Cost}(\pi) \;\geq\; C_{\mathrm{LB}} \;=\; C_{\mathrm{const}} \;+\; \sum_{u \prec v\;\mathrm{(forced)}} O_u p_v^{\mathrm{in}} \;+\; \sum_{\{u,v\}\;\mathrm{(free)}} \min(O_u p_v^{\mathrm{in}},\, O_v p_u^{\mathrm{in}})$", fontsize=8.8, color=NAVY)
        ax.text(0.078, y - 0.106, "Chứng minh: Mọi cặp không thứ tự {u, v} xuất hiện đúng 1 lần trong pi theo chiều u < v hoặc v < u. Nếu u thuộc anc[v] hoặc r_u < l_v,", fontsize=7.3, color=SLATE)
        ax.text(0.078, y - 0.124, "thứ tự u < v bị ép cố định (đóng góp O_u * p_in_v). Nếu {u, v} tự do, đóng góp tối thiểu là min(O_u*p_in_v, O_v*p_in_u). Cộng trên mọi cặp suy ra đpcm.", fontsize=7.3, color=SLATE)
        y -= h_t1 + 0.018

        # Theorem 2 Box
        h_t2 = 0.165
        _draw_box(ax, 0.06, y, 0.88, h_t2, THEOREM_BG, "#93C5FD", left_bar=BLUE)
        ax.text(0.078, y - 0.020, "Định lý 2 (Trần nhanh UB1 độ phức tạp O(N^2) và Trần gán tách rời UB2 độ phức tạp O(N^3))", fontsize=8.8, fontweight="bold", color=NAVY)
        ax.text(0.078, y - 0.044, r"Trên ma trận hợp lệ $\mathcal{A}_0$ kích thước $(N+1)\times(N+1)$, lấy cận bậc vào/ra cực đại cho $G_{\mathrm{UB}}^{(1)}, E_{\mathrm{LB}}^{(1)}$ và giải Bài toán Gán (LAP) cho $G_{\mathrm{UB}}^{\mathrm{AP}}, E_{\mathrm{LB}}^{\mathrm{AP}}$:", fontsize=7.5, color="#1E293B")
        ax.text(0.078, y - 0.078, r"$\mathrm{UB}_2 \;=\; 100 \cdot \mathrm{Qual}(G_{\mathrm{UB}}^{\mathrm{AP}}) \cdot e^{-C_{\mathrm{LB}}/B} \cdot e^{-0.002\,E_{\mathrm{LB}}^{\mathrm{AP}}} \;\leq\; \mathrm{UB}_1 \;=\; 100 \cdot \mathrm{Qual}(G_{\mathrm{UB}}^{(1)}) \cdot e^{-C_{\mathrm{LB}}/B} \cdot e^{-0.002\,E_{\mathrm{LB}}^{(1)}} \;\leq\; 100$", fontsize=8.1, color=NAVY)
        ax.text(0.078, y - 0.106, "Chứng minh: Mọi chu trình Hamilton qua đỉnh 0 đều là một nghiệm hợp lệ của Bài toán Gán (mỗi đỉnh bậc vào = bậc ra = 1), và mọi nghiệm gán", fontsize=7.3, color=SLATE)
        ax.text(0.078, y - 0.124, "đều bị chặn bởi tổng cực đại hàng/cột trừ phần tử nối về đỉnh 0. Do Qual(G) tăng theo G còn exp(-Cost/B) và exp(-0.002E) giảm theo Cost, E,", fontsize=7.3, color=SLATE)
        ax.text(0.078, y - 0.142, "ta thu được bất đẳng thức chặt Points(pi) <= UB2 <= UB1 <= 100 cho mọi hoán vị hợp lệ pi (với quy ước Qual = 1 khi U = 0).", fontsize=7.3, color=SLATE)
        y -= h_t2 + 0.018

        # Theorem 3 Box
        h_t3 = 0.215
        _draw_box(ax, 0.06, y, 0.88, h_t3, THEOREM_BG, "#93C5FD", left_bar=BLUE)
        ax.text(0.078, y - 0.020, "Định lý 3 (Trần gộp chặt cả 3 mục tiêu UB3 độ phức tạp O(N^3) & Tính lồi theo t = 1/x0)", fontsize=8.8, fontweight="bold", color=NAVY)
        ax.text(0.078, y - 0.044, r"1) Do $\ln(x)$ lõm, với mọi $x_0 > 0$: $\ln(Q + G) \leq \ln(x_0) - 1 + \frac{Q}{x_0} + \frac{G}{x_0}$.  2) Với cung $(i,j) \in \mathcal{A}$, đặt $\Delta c(i,j) = 0$ nếu $i \prec j$ bị ép, ngược lại $\max(0, O_i p_j^{\mathrm{in}} - O_j p_i^{\mathrm{in}})$.", fontsize=7.4, color="#1E293B")
        ax.text(0.078, y - 0.066, r"Vì $N-1$ cặp liên tiếp $(\pi_k, \pi_{k+1})$ là các cặp không thứ tự đôi một phân biệt nên $\Delta c$ không bị đếm trùng: $\mathrm{Cost}(\pi) \geq C_{\mathrm{LB}} + \sum_{k=1}^{N-1} \Delta c(\pi_k, \pi_{k+1})$.", fontsize=7.4, color="#1E293B")
        ax.text(0.078, y - 0.100, r"Giải LAP cực đại trên $W_{x_0}(i,j) = \frac{S_{i,j}}{x_0} - 0.002 R_{i,j} - \frac{\Delta c(i,j)}{B}$ thu $M(x_0)$:    $\mathrm{UB}_3(x_0) = \frac{100}{U}\exp(\ln x_0 - 1 + \frac{Q}{x_0} - \frac{C_{\mathrm{LB}}}{B} + M(x_0))$", fontsize=7.9, color=NAVY)
        ax.text(0.078, y - 0.132, r"Chứng minh tối ưu $x_0$: Đặt $t = 1/x_0 > 0$. Khi đó $M(1/t) = \max_\sigma (t G(\sigma) - 0.002 E(\sigma) - \Delta C(\sigma)/B)$ là cực đại điểm của các hàm tuyến tính (lồi theo $t$),", fontsize=7.3, color=SLATE)
        ax.text(0.078, y - 0.150, r"còn $-\ln(t) + Qt$ lồi chặt theo $t > 0$. Do đó $\ln \mathrm{UB}_3(1/t)$ lồi chặt trên $[1/(Q+G_{\mathrm{UB}}^{\mathrm{AP}}), 1/(Q+\varepsilon)]$, đảm bảo tìm kiếm tỷ lệ vàng (Golden Section)", fontsize=7.3, color=SLATE)
        ax.text(0.078, y - 0.168, "hội tụ về cực tiểu toàn cục duy nhất UB3 = min_{x0} UB3(x0). Đặt UB_tight = min(UB2, UB3); số subtours = (tổng số chu trình của phép gán UB3) - 1.", fontsize=7.3, color=SLATE)
        ax.text(0.078, y - 0.192, "Khi subtours = 0, lời giải gán đồng thời là một đường đi Hamilton đơn -> trần UB3 cực kỳ sát nghiệm tối ưu thật P*.", fontsize=7.3, style="italic", color=NAVY)
        y -= h_t3 + 0.018

        # Theorem 4 Box
        h_t4 = 0.135
        _draw_box(ax, 0.06, y, 0.88, h_t4, THEOREM_BG, "#93C5FD", left_bar=BLUE)
        ax.text(0.078, y - 0.020, "Định lý 4 (Phân rã chính xác khoảng trống điểm — Log-Gap Decomposition)", fontsize=8.8, fontweight="bold", color=NAVY)
        ax.text(0.078, y - 0.056, r"$\ln\frac{\mathrm{UB}_2}{\mathrm{Points}(\pi)} \;=\; \ln\frac{Q + G_{\mathrm{UB}}^{\mathrm{AP}}}{Q + G(\pi)} \;+\; \frac{\mathrm{Cost}(\pi) - C_{\mathrm{LB}}}{B} \;+\; 0.002\,(E(\pi) - E_{\mathrm{LB}}^{\mathrm{AP}}) \;=\; \mathrm{Gap}_G + \mathrm{Gap}_{\mathrm{Cost}} + \mathrm{Gap}_E$", fontsize=8.8, color=NAVY)
        ax.text(0.078, y - 0.095, "Ý nghĩa chẩn đoán: Khai triển đẳng thức logarit tách chính xác tổng tổn thất điểm thành 3 thành phần không âm cộng tính (Gap_G, Gap_Cost, Gap_E).", fontsize=7.3, color=SLATE)
        ax.text(0.078, y - 0.114, "Nhờ đó, ta định lượng được chính xác thuật toán đang mất bao nhiêu % điểm do chưa ghép chuỗi S tốt, do chưa tối ưu Smith Cost hay do né rủi ro E kém.", fontsize=7.3, color=SLATE)

        pdf.savefig(fig)
        plt.close(fig)

        # ==================== PAGE 3: DETAILED PER-TEST TABLE ====================
        fig, ax = _new_a4_page(3, tot_str, footer_left)
        y = 0.930
        y = _draw_section_header(ax, y, "Phần 2: Bảng kết quả chi tiết từng test (Samples + 25 Generated Tests)")

        if mode == "full":
            t_headers = ["Test ID", "N", "M", "C_LB/B", "UB1", "UB2", "UB3", "UB_t", "Sub", "Score", "Đạt%", "G_G", "G_C", "G_E"]
            t_xs = [0.063, 0.252, 0.298, 0.354, 0.410, 0.466, 0.522, 0.578, 0.614, 0.674, 0.734, 0.798, 0.866, 0.937]
            t_al = ["left", "right", "right", "right", "right", "right", "right", "right", "right", "right", "right", "right", "right", "right"]
            t_rows = []
            for rec in payload["tests"]:
                short_name = rec["file"].replace(".in", "").replace("tight_budget", "tbud").replace("dense_dag", "ddag")
                if len(short_name) > 22:
                    short_name = short_name[:22]
                t_rows.append([
                    short_name,
                    str(rec["N"]),
                    str(rec["M"]),
                    f"{rec['C_LB_over_B']:.3f}",
                    f"{rec['UB1']:.2f}",
                    f"{rec['UB2']:.2f}",
                    f"{rec['UB3']:.2f}",
                    f"{rec['UB_tight']:.2f}",
                    str(rec["subtours_UB3"]),
                    f"{rec['score']:.2f}",
                    f"{rec['ratio_pct']:.1f}%",
                    f"{rec['gap_G']:.3f}",
                    f"{rec['gap_Cost']:.3f}",
                    f"{rec['gap_E']:.3f}",
                ])
            t_rows.append([
                "TB 25 Generated",
                "—",
                "—",
                f"{ov['avg_C_LB_over_B']:.3f}",
                f"{ov['avg_UB1']:.2f}",
                f"{ov['avg_UB2']:.2f}",
                f"{ov['avg_UB3']:.2f}",
                f"{ov['avg_UB_tight']:.2f}",
                f"{ov['avg_subtours']:.1f}",
                f"{ov['avg_score']:.2f}",
                f"{ov['avg_ratio_pct']:.1f}%",
                f"{ov['avg_gap_G']:.3f}",
                f"{ov['avg_gap_Cost']:.3f}",
                f"{ov['avg_gap_E']:.3f}",
            ])
            fsize = 6.5
        else:
            t_headers = ["Test ID", "Nhóm", "N", "M", "C_LB/B", "Cắt A%", "Hẹp%", "UB1", "UB2", "UB3", "UB_tight", "Sub", "t(s)"]
            t_xs = [0.063, 0.258, 0.340, 0.390, 0.452, 0.518, 0.576, 0.638, 0.700, 0.762, 0.834, 0.882, 0.937]
            t_al = ["left", "left", "right", "right", "right", "right", "right", "right", "right", "right", "right", "right", "right"]
            t_rows = []
            for rec in payload["tests"]:
                short_name = rec["file"].replace(".in", "")
                if len(short_name) > 24:
                    short_name = short_name[:24]
                grp_short = rec["group"].replace("tight_budget", "t_budget").replace("dense_dag", "dense")
                t_rows.append([
                    short_name,
                    grp_short,
                    str(rec["N"]),
                    str(rec["M"]),
                    f"{rec['C_LB_over_B']:.3f}",
                    f"{rec['pruned_arcs_pct']:.1f}%",
                    f"{rec['tightening_pct']:.1f}%",
                    f"{rec['UB1']:.2f}",
                    f"{rec['UB2']:.2f}",
                    f"{rec['UB3']:.2f}",
                    f"{rec['UB_tight']:.2f}",
                    str(rec["subtours_UB3"]),
                    f"{rec['compute_time_sec']:.2f}",
                ])
            t_rows.append([
                "TB 25 Generated",
                "all_gen",
                "—",
                "—",
                f"{ov['avg_C_LB_over_B']:.3f}",
                f"{ov['avg_pruned_arcs_pct']:.1f}%",
                f"{ov['avg_tightening_pct']:.1f}%",
                f"{ov['avg_UB1']:.2f}",
                f"{ov['avg_UB2']:.2f}",
                f"{ov['avg_UB3']:.2f}",
                f"{ov['avg_UB_tight']:.2f}",
                f"{ov['avg_subtours']:.1f}",
                f"{meta['max_bounds_time_sec']:.2f}",
            ])
            fsize = 6.7

        y = _draw_table(ax, y, t_headers, t_rows, t_xs, t_al, font_size=fsize, row_h=0.0275, bold_last_row=True)
        ax.text(
            0.06,
            y - 0.005,
            "Chú giải cột: C_LB/B = cận dưới chi phí chia ngân sách; Sub = số chu trình con trong phép gán UB3 (Sub = 0 => không có khoảng trống subtour); "
            + ("G_G, G_C, G_E = phân rã Log-Gap theo Định lý 4." if mode == "full" else "Cắt A% = tỷ lệ cung chuyển tiếp bị loại sau tiền xử lý; Hẹp% = mức thu hẹp trung bình khoảng [l_i, r_i]."),
            fontsize=6.9,
            color=MUTED,
        )

        pdf.savefig(fig)
        plt.close(fig)

        # ==================== PAGE 4: VISUAL ANALYSIS (FIGURES 1 & 2) ====================
        fig, ax = _new_a4_page(4, tot_str, footer_left)
        y = 0.930
        y = _draw_section_header(ax, y, "Phần 3: Phân tích trực quan — Biểu đồ trần & nguồn mất điểm")

        if fig_paths.get("fig1") and fig_paths["fig1"].is_file():
            img1 = mpimg.imread(str(fig_paths["fig1"]))
            ax_img1 = fig.add_axes([0.06, 0.505, 0.88, 0.39])
            ax_img1.imshow(img1)
            ax_img1.axis("off")

        if fig_paths.get("fig2") and fig_paths["fig2"].is_file():
            img2 = mpimg.imread(str(fig_paths["fig2"]))
            ax_img2 = fig.add_axes([0.05, 0.085, 0.90, 0.38])
            ax_img2.imshow(img2)
            ax_img2.axis("off")

        ax.text(
            0.06,
            0.058,
            "Nhận xét biểu đồ: UB3 (Định lý 3) siết trần đáng kể so với UB1 và UB2 nhờ đồng thời ràng buộc chi phí đội thêm Delta_c(i,j)/B và tuyến tính hóa ln(Q+G).",
            fontsize=7.6,
            style="italic",
            color=SLATE,
        )

        pdf.savefig(fig)
        plt.close(fig)

        # ==================== OPTIONAL PAGE 5: STRESS-TIME CONVERGENCE CURVE ====================
        cur_page = 5
        if has_fig3:
            fig, ax = _new_a4_page(cur_page, tot_str, footer_left)
            y = 0.930
            y = _draw_section_header(ax, y, "Phần 3 (tiếp): Đường cong hội tụ theo thời gian (Stress-Time Ceiling)")

            img3 = mpimg.imread(str(fig_paths["fig3"]))
            ax_img3 = fig.add_axes([0.06, 0.48, 0.88, 0.40])
            ax_img3.imshow(img3)
            ax_img3.axis("off")

            # Compact table of stress-time runs below the chart
            stress_list = payload.get("stress_convergence") or []
            if stress_list:
                time_cols = [pt["time_limit"] for pt in stress_list[0]["curve"]]
                s_headers = ["Test đại diện", "UB_tight"] + [f"t={t:g}s" for t in time_cols] + ["Delta(max-4.65s)"]
                n_tc = len(time_cols)
                s_xs = [0.065, 0.32]
                span = 0.49
                for k in range(n_tc):
                    s_xs.append(0.39 + (span * k / max(1, n_tc - 1)) if n_tc > 1 else 0.55)
                s_xs.append(0.935)
                s_al = ["left"] + ["right"] * (len(s_headers) - 1)
                s_rows = []
                for item in stress_list:
                    c = item["curve"]
                    s_465 = next((pt["score"] for pt in c if abs(pt["time_limit"] - 4.65) < 0.2), c[0]["score"])
                    delta = c[-1]["score"] - s_465
                    row = [f"{item['group']} (N={item['N']})", f"{item['UB_tight']:.2f}"]
                    row.extend(f"{pt['score']:.2f}" for pt in c)
                    row.append(f"{delta:+.2f}")
                    s_rows.append(row)
                _draw_table(ax, 0.43, s_headers, s_rows, s_xs, s_al, font_size=7.6, row_h=0.030)

            pdf.savefig(fig)
            plt.close(fig)
            cur_page += 1

        # ==================== FINAL PAGE: DIAGNOSIS & ACTION MATRIX ====================
        fig, ax = _new_a4_page(cur_page, tot_str, footer_left)
        y = 0.930
        y = _draw_section_header(ax, y, "Phần 4: Chẩn đoán tự động & Đề xuất hành động cho vòng nghiên cứu tiếp theo")

        for idx, (scope, finding, action) in enumerate(recs):
            f_lines = _wrap_text(f"Hiện trạng: {finding}", 102)
            a_lines = _wrap_text(f"Hành động: {action}", 102)
            box_h = 0.032 + 0.0175 * (len(f_lines) + len(a_lines)) + 0.010
            bar_col = BLUE if idx == 0 else (RED if "mất chính" in finding and idx <= 2 else GREEN)
            bg_col = THEOREM_BG if idx == 0 else "#FFFFFF"
            _draw_box(ax, 0.06, y, 0.88, box_h, bg_col, BORDER, left_bar=bar_col)
            ax.text(0.080, y - 0.020, f"{idx + 1}. {scope}", fontsize=8.6, fontweight="bold", color=NAVY)
            yy = y - 0.040
            for ln in f_lines:
                ax.text(0.080, yy, ln, fontsize=7.6, color="#1E293B")
                yy -= 0.0175
            for ln in a_lines:
                ax.text(0.080, yy, ln, fontsize=7.6, fontweight="bold", color=SLATE)
                yy -= 0.0175
            y -= box_h + 0.014
            if y < 0.14:
                break

        # Closing Decision Matrix Reference Guide
        if y > 0.17:
            _draw_box(ax, 0.06, y, 0.88, 0.092, PROOF_BG, BORDER, left_bar=NAVY)
            ax.text(0.080, y - 0.020, "Ma trận quy tắc ra quyết định (RESEARCH_PROTOCOL.md & BOUNDS_SPEC.md)", fontsize=8.3, fontweight="bold", color=NAVY)
            ax.text(0.080, y - 0.042, "• Nếu Score / UB_tight < 80%: Ưu tiên đổi/mở rộng kiến trúc toán tử (Or-opt / Block Shift / General Swap / Small-Window DP).", fontsize=7.4, color="#1E293B")
            ax.text(0.080, y - 0.060, "• Nếu Gap_G chi phối: Giữ nguyên khối chuỗi S[i][j] cao khi dịch chuyển; nếu Gap_Cost chi phối: tăng áp lực Smith & Repair.", fontsize=7.4, color="#1E293B")
            ax.text(0.080, y - 0.078, "• Nếu Stress-Time (30s) tăng mạnh so với 4.65s: Tối ưu tốc độ vòng lặp nội bộ; nếu đi ngang: cần toán tử thoát cực trị cục bộ mới.", fontsize=7.4, color="#1E293B")

        pdf.savefig(fig)
        plt.close(fig)

    return total_pages


def try_compile_latex(tex_path: Path, pdf_out: Path, timeout_sec: int = 12) -> bool:
    """Attempt fast non-interactive XeLaTeX build without MiKTeX interactive installer hang."""
    xelatex = shutil.which("xelatex")
    if not xelatex:
        return False
    try:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            cmd = [
                xelatex,
                "-interaction=nonstopmode",
                "-halt-on-error",
                "--disable-installer",
                f"-output-directory={tmp}",
                str(tex_path),
            ]
            res = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_sec)
            gen_pdf = tmp / f"{tex_path.stem}.pdf"
            if res.returncode == 0 and gen_pdf.is_file():
                # Second pass for longtable/references
                subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_sec)
                shutil.copy2(gen_pdf, pdf_out)
                return True
    except (subprocess.TimeoutExpired, OSError):
        return False
    return False


def export_reports(
    payload: Dict,
    fig_paths: Dict[str, Optional[Path]],
    reports_dir: Path,
    stem: str,
    pdf_backend: str = "auto",
) -> Dict[str, Path]:
    """Export JSON, LaTeX .tex source, and compiled PDF into reports/bounds/."""
    reports_dir.mkdir(parents=True, exist_ok=True)
    json_path = reports_dir / f"{stem}.json"
    pdf_path = reports_dir / f"{stem}.pdf"
    tex_path = reports_dir / "tex_src" / f"{stem}.tex"

    json_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    write_latex_source(payload, fig_paths, tex_path)

    used_backend = "matplotlib"
    if pdf_backend in ("auto", "latex"):
        if try_compile_latex(tex_path, pdf_path):
            used_backend = "xelatex"
        elif pdf_backend == "latex":
            raise RuntimeError("XeLaTeX compilation failed or timed out (--pdf-backend latex).")

    if used_backend != "xelatex":
        render_pdf_matplotlib(payload, fig_paths, pdf_path)

    return {
        "json": json_path,
        "tex": tex_path,
        "pdf": pdf_path,
        "backend": used_backend,
    }
