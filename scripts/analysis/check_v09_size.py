#!/usr/bin/env python3
"""Measure exact minified bundle byte size (using scripts/bundle.py logic) for any subset of v09 levers.
Does NOT touch src/ or submit/."""
import importlib.util
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
V06_HPP = ROOT / "experiments" / "archive" / "solver_v06.hpp"

# Import scripts/bundle.py dynamically
spec = importlib.util.spec_from_file_location("bundle_mod", ROOT / "scripts" / "bundle.py")
bundle_mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bundle_mod)

# Import build_v09_probes.py dynamically
spec2 = importlib.util.spec_from_file_location("build_v09", ANALYSIS / "build_v09_probes.py")
build_v09 = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(build_v09)


def bundle_custom_solver(solver_text: str, minify: bool = True) -> bytes:
    with tempfile.TemporaryDirectory() as td:
        tmp_hpp = Path(td) / "solver.hpp"
        tmp_hpp.write_text(solver_text, encoding="utf-8", newline="\n")
        std_headers = set()
        sections = []
        for p in [ROOT / "src" / "input.hpp", tmp_hpp, ROOT / "src" / "output.hpp", ROOT / "src" / "main.cpp"]:
            body = bundle_mod.process_source_file(p, std_headers)
            sections.append((p.name, body))
        out_lines = [f"#include <{hdr}>" for hdr in sorted(std_headers)]
        for _, body in sections:
            out_lines.append(body)
        text = "\n".join(out_lines)
        if minify:
            text = bundle_mod.strip_cpp_comments(text)
            lines = [bundle_mod.compact_code_line(ln) for ln in text.splitlines()]
            lines = bundle_mod.collapse_blank_lines(lines, drop_all_blanks=True)
            text = "\n".join(lines) + "\n"
        return text.replace("\r\n", "\n").encode("utf-8")


def measure_combo(name: str, levers: list, verify_compile: bool = False):
    src = V06_HPP.read_text(encoding="utf-8")
    if "M1" in levers:
        src = build_v09.apply_m1(src)
    if "M2a" in levers:
        src = build_v09.apply_m2a(src)
    if "M2b" in levers:
        # Handle cleanly if M2a is already applied (reuse EliteSol, edge_diff, c_valids)
        if "M2a" not in levers:
            src = build_v09.apply_m2b(src)
        else:
            src = build_v09.must_replace(
                src,
                "if (vi == 0 && em.cost <= data.B) { if (do_mb) c_valids.push_back({c, em}); reg(std::move(c), em); }",
                "if (vi == 0 && em.cost <= data.B) { c_valids.push_back({c, em}); reg(std::move(c), em); }",
                "combo_m2ab_collect",
            )
            src = build_v09.must_replace(
                src,
                """            if (!do_mb) {
                if (ctx.elap() < 4.19) {
                    Vi cpi = bpi; EvalMetrics cm = bm;
                    ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
                }
            }""",
                """            if (!do_mb) {
                if (!ctx.is_r2a && !ctx.is_r2b && !c_valids.empty() && ctx.elap() < 3.60) {
                    std::vector<EliteSol> sp;
                    sp.push_back({bpi, bm});
                    sort(c_valids.begin(), c_valids.end(), [](const EliteSol& a, const EliteSol& b) { return a.m.F > b.m.F; });
                    int min_ed = int(0.15 * double(max(1, data.N - 1)));
                    for (const auto& cv : c_valids) {
                        if (sp.size() >= 3U) break;
                        bool far_ok = true;
                        for (const auto& s : sp) if (ctx.edge_diff(s.pi, cv.pi) <= min_ed) { far_ok = false; break; }
                        if (far_ok) sp.push_back(cv);
                    }
                    if (sp.size() >= 2U) {
                        for (int k = 0; k < int(sp.size()) && ctx.elap() < 3.90; ++k) {
                            double se = min(3.90, ctx.elap() + 0.08);
                            if (se <= ctx.elap() + 0.008) break;
                            Rng sr(0x20262291CAFEBEEFULL ^ (u64(k + 11) * 0x9E3779B97F4A7C15ULL));
                            Vi cpi = sp[k].pi, lp = cpi; EvalMetrics cm = sp[k].m, lm = cm;
                            ctx.run_sa(cpi, cm, lp, lm, sp[k].pi, sp[k].m, sr, se, true, 0.65, 0.015);
                            if (lm.cost <= data.B && lm.F > bm.F) { bm = lm; bpi = lp; if (ctx.verify_valid(bpi)) lvp = bpi; }
                        }
                    }
                }
                if (ctx.elap() < 4.19) {
                    Vi cpi = bpi; EvalMetrics cm = bm;
                    ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
                }
            }""",
                "combo_m2ab_sprint",
            )
    if "M3" in levers:
        src = build_v09.apply_m3(src, ctrl_mode=False)
        # Strip probe-only WdpStats/force_step/ignore_tl overhead for true submission size
        src = src.replace("    struct WdpStats { int wins = 0, imps = 0, K_used = 0, step_used = 0; double ms = 0.0; };\n\n", "")
        src = src.replace("void wdp(Vi& bpi, EvalMetrics& bm, int req_K, double max_sec, int force_step = 0, WdpStats* ws = nullptr, bool ignore_tl = false) const {",
                          "void wdp(Vi& bpi, EvalMetrics& bm, int req_K, double max_sec) const {")
        src = src.replace("double t_st = elap();\n        double sw_end = ignore_tl ? (t_st + max_sec) : min(TL, t_st + max_sec);\n        if (N < 2 || mov.empty() || t_st >= sw_end) return;",
                          "double sw_end = min(TL, elap() + max_sec);\n        if (N < 2 || mov.empty() || elap() >= sw_end) return;")
        src = src.replace("        else if (force_step > 0) {\n            K = min(N, min(14, req_K));\n            step = force_step;\n        } ", "        ")
        src = src.replace("        if (ws) { ws->K_used = K; ws->step_used = step; }\n", "")
        src = src.replace("                if (ws) ++ws->wins;\n", "")
        src = src.replace("                            if (ws) ++ws->imps;\n", "")
        src = src.replace("        if (ws) ws->ms = (elap() - t_st) * 1000.0;\n", "")

    b = bundle_custom_solver(src, minify=True)
    n_bytes = len(b)
    has_i128 = b"__int128" in b
    comp_ok = "skip"
    if verify_compile:
        bundle_mod.verify_compilation_text(b, label=name)
        comp_ok = "OK (0 warn)"
    delta = n_bytes - 57137
    print(f"  {name:<26}: {n_bytes:6d} / 65535 B ({100.0*n_bytes/65535:5.2f}%)  d_v06={delta:+5d} B  <=59.8KB:{n_bytes<=59800}  i128:{has_i128}  compile:{comp_ok}")
    return n_bytes


def main():
    print("=== Minified Bundle Size Audit (keeping selective_eject25 & K_cand=14/10/8) ===")
    measure_combo("v06_base", [])
    measure_combo("v06 + M1", ["M1"])
    measure_combo("v06 + M2a", ["M2a"])
    measure_combo("v06 + M2b", ["M2b"])
    measure_combo("v06 + M3", ["M3"])
    measure_combo("v06 + M1 + M3", ["M1", "M3"], verify_compile=True)
    measure_combo("v06 + M1 + M2a", ["M1", "M2a"], verify_compile=True)
    measure_combo("v06 + M1 + M2a + M3", ["M1", "M2a", "M3"], verify_compile=True)
    measure_combo("v06 + M1 + M2a + M2b + M3", ["M1", "M2a", "M2b", "M3"], verify_compile=True)


if __name__ == "__main__":
    main()
