#!/usr/bin/env python3
"""
V10 Confirmation & Synergy Probe (Strictly 1-worker interleaved vs v09_base on 8 tests):
1. v09_base
2. post_cwdp               : CWDP cascade strictly AFTER Tail Reheat (0 ms stolen from Main SA or Tail Reheat)
3. weak1_cool3             : weak1_randend + cool_3seg_phase
4. weak1_cool3_post_cwdp   : weak1_randend + cool_3seg_phase + post_reheat CWDP
Also computes exact minified byte delta via scripts/bundle.py logic!
Does NOT touch src/ or submit/.
"""

import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")
sys.path.insert(0, str(ROOT / "scripts"))
import bundle  # type: ignore

TESTS_8 = [
    ("test_03_gain_n360.in", "gain", ROOT / "tests/generated/test_03_gain_n360.in"),
    ("test_05_gain_n500.in", "gain", ROOT / "tests/generated/test_05_gain_n500.in"),
    ("test_15_risk_n500.in", "risk", ROOT / "tests/generated/test_15_risk_n500.in"),
    ("test_22_mixed_n340.in", "mixed", ROOT / "tests/generated/test_22_mixed_n340.in"),
    ("test_08_tight_budget_n350.in", "tight_budget", ROOT / "tests/generated/test_08_tight_budget_n350.in"),
    ("test_19_dense_dag_n430.in", "dense_dag", ROOT / "tests/generated/test_19_dense_dag_n430.in"),
    ("stress_02_sparse_n350.in", "sparse_path", ROOT / "scripts/analysis/stress_tests/stress_02_sparse_n350.in"),
    ("stress_08_heavytail_n500.in", "heavy_tail", ROOT / "scripts/analysis/stress_tests/stress_08_heavytail_n500.in"),
]


def measure_minified_bytes(solver_code: str) -> int:
    # Mimic bundle.build_bundled_text(..., minify=True) with custom solver text
    std_headers = set()
    sections = []
    for p in [ROOT / "src/input.hpp", None, ROOT / "src/output.hpp", ROOT / "src/main.cpp"]:
        if p is None:
            with tempfile.NamedTemporaryFile("w", suffix=".hpp", delete=False, encoding="utf-8") as tf:
                tf.write(solver_code)
                tp = Path(tf.name)
            try:
                body = bundle.process_source_file(tp, std_headers)
            finally:
                tp.unlink(missing_ok=True)
            sections.append(("solver.hpp", body))
        else:
            body = bundle.process_source_file(p, std_headers)
            sections.append((p.name, body))
    out_lines = [f"#include <{h}>" for h in sorted(std_headers)]
    for _, body in sections:
        out_lines.append(body)
    text = "\n".join(out_lines)
    text = bundle.strip_cpp_comments(text)
    lines = [bundle.compact_code_line(ln) for ln in text.splitlines()]
    lines = bundle.collapse_blank_lines(lines, drop_all_blanks=True)
    final_bytes = ("\n".join(lines) + "\n").replace("\r\n", "\n").encode("utf-8")
    return len(final_bytes)


def build():
    base_exe = ANALYSIS / "v10_base_v09.exe"
    # Build from v10_arm2b_post_solver.hpp (which already has cwdp_stage + post-reheat placement)
    code = (ANALYSIS / "v10_arm2b_solver.hpp").read_text(encoding="utf-8")

    # Add env-switchable weak1_randend, cool_3seg_phase, and post_cwdp
    old_tp = (
        "        double dmed = 0.0;\n"
        "        auto tp = calib_T(pi, aux, cur, cap0, r, Ts, T1_rat, dmed);\n"
        "        double T0 = tp.first, T1 = tp.second, trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;"
    )
    assert old_tp in code
    new_tp = (
        "        double dmed = 0.0;\n"
        "        auto tp = calib_T(pi, aux, cur, cap0, r, Ts, T1_rat, dmed);\n"
        "        double T0 = tp.first, T1 = tp.second, trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;\n"
        "        const char* sw1 = std::getenv(\"V10_W1\"); const int use_w1 = (sw1 && *sw1) ? std::atoi(sw1) : 0;\n"
        "        const char* sc3 = std::getenv(\"V10_C3\"); const int use_c3 = (sc3 && *sc3) ? std::atoi(sc3) : 0;\n"
        "        double eff_dmed = T0 / max(1e-9, Ts);\n"
        "        double Tm = clamp(0.12 * eff_dmed, T1 * 2.0, T0 * 0.90);\n"
        "        double Tc = clamp(0.008 * eff_dmed, T1 * 1.1, Tm * 0.50);"
    )
    code = code.replace(old_tp, new_tp, 1)

    old_cool = "                T = T0 * std::pow(trat, pr); inv_T = 1.0 / T; cut = -12.0 * T;"
    assert old_cool in code
    new_cool = (
        "                if (use_c3) {\n"
        "                    if (pr < 0.12) T = T0 * std::pow(Tm / T0, pr / 0.12);\n"
        "                    else if (pr < 0.88) T = Tm * std::pow(Tc / Tm, (pr - 0.12) / 0.76);\n"
        "                    else T = Tc * std::pow(T1 / Tc, (pr - 0.88) / 0.12);\n"
        "                } else T = T0 * std::pow(trat, pr);\n"
        "                inv_T = 1.0 / T; cut = -12.0 * T;"
    )
    code = code.replace(old_cool, new_cool, 1)

    old_oid1 = (
        "            } else if (oid == 1) {\n"
        "                int u = r.rng(1, N); bool uf = (L[u] == Rb[u]), od = (r.u(2) == 0);"
    )
    assert old_oid1 in code
    new_oid1 = (
        "            } else if (oid == 1) {\n"
        "                int u = (use_w1 && nw > 0 && r.u(2) == 0) ? pi[wpos[r.u(u32(nw))] + int(r.u(2))] : r.rng(1, N);\n"
        "                bool uf = (L[u] == Rb[u]), od = (r.u(2) == 0);"
    )
    code = code.replace(old_oid1, new_oid1, 1)

    old_post = """            const char* ms = std::getenv("V10_ARM2B");
            int mode = (ms && *ms) ? std::atoi(ms) : 1;
            double sa_end = (mode == 2) ? 4.16 : 4.24;
            if (ctx.elap() < sa_end - 0.05) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, sa_end, true, 0.42, 0.0045);
            }
            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 14, 0.12);
            ctx.polish(bpi, bm);
            if (ctx.cwdp_cascade(bpi, bm, (mode == 2) ? 0.12 : 0.10)) ctx.polish(bpi, bm);
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);

            if (TL - ctx.elap() > 0.12) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.08, true, 0.16, 0.003);
                ctx.polish(bpi, bm);
                double re = TL - ctx.elap();
                if (re > 0.03) {
                    if (ctx.cwdp_stage(bpi, bm, 0.45, 4, 13, min(0.05, re * 0.6))) ctx.polish(bpi, bm);
                    double re2 = TL - ctx.elap();
                    if (re2 > 0.02) ctx.wdp(bpi, bm, 14, min(0.06, re2));
                }
            }"""
    assert old_post in code
    new_post = """            const char* scw = std::getenv("V10_CWDP");
            const int use_cwdp = (scw && *scw) ? std::atoi(scw) : 0;
            if (ctx.elap() < 4.19) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
            }
            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 14, 0.15);
            ctx.polish(bpi, bm);
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);

            if (TL - ctx.elap() > 0.12) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - (use_cwdp ? 0.08 : 0.06), true, 0.16, 0.003);
                ctx.polish(bpi, bm);
                double re = TL - ctx.elap();
                if (use_cwdp && re > 0.02) {
                    if (ctx.cwdp_cascade(bpi, bm, min(0.08, re))) ctx.polish(bpi, bm);
                } else if (!use_cwdp && re > 0.03) {
                    ctx.wdp(bpi, bm, 14, min(0.10, re));
                }
            } else if (use_cwdp) {
                double re = TL - ctx.elap();
                if (re > 0.02 && ctx.cwdp_cascade(bpi, bm, re)) ctx.polish(bpi, bm);
            }"""
    code = code.replace(old_post, new_post, 1)

    hpp = ANALYSIS / "v10_combo_solver.hpp"
    drv = ANALYSIS / "v10_combo_driver.cpp"
    exe = ANALYSIS / "v10_combo.exe"
    hpp.write_text(code, encoding="utf-8")
    drv.write_text(
        '#include <vector>\n#include "input.hpp"\n#include "output.hpp"\n#include "v10_combo_solver.hpp"\n'
        'int main() {\n    const ProblemData data = read_input();\n'
        '    const std::vector<int> order = solve(data);\n    write_output(order);\n    return 0;\n}\n',
        encoding="utf-8",
    )
    r = subprocess.run(
        ["g++", "-O2", "-std=c++17", "-I", str(ROOT / "src"), "-I", str(ANALYSIS), str(drv), "-o", str(exe)],
        capture_output=True, text=True,
    )
    if r.returncode != 0:
        raise RuntimeError(f"Compile failed:\n{r.stderr}")

    # Measure exact minified bytes of v09 vs clean feature additions
    v09_src = (ROOT / "src/solver.hpp").read_text(encoding="utf-8")
    sz_v09 = measure_minified_bytes(v09_src)
    # Clean weak1 + cool3 only
    s_w1c3 = v09_src.replace(
        "        double T0 = tp.first, T1 = tp.second, trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;",
        "        double T0 = tp.first, T1 = tp.second, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;\n"
        "        double ed = T0 / max(1e-9, Ts), Tm = clamp(0.12 * ed, T1 * 2.0, T0 * 0.90), Tc = clamp(0.008 * ed, T1 * 1.1, Tm * 0.50);",
        1,
    ).replace(
        "                T = T0 * std::pow(trat, pr); inv_T = 1.0 / T; cut = -12.0 * T;",
        "                T = (pr < 0.12) ? (T0 * std::pow(Tm / T0, pr / 0.12)) : ((pr < 0.88) ? (Tm * std::pow(Tc / Tm, (pr - 0.12) / 0.76)) : (Tc * std::pow(T1 / Tc, (pr - 0.88) / 0.12)));\n"
        "                inv_T = 1.0 / T; cut = -12.0 * T;",
        1,
    ).replace(
        "                int u = r.rng(1, N); bool uf = (L[u] == Rb[u]), od = (r.u(2) == 0);",
        "                int u = (nw > 0 && r.u(2) == 0) ? pi[wpos[r.u(u32(nw))] + int(r.u(2))] : r.rng(1, N);\n"
        "                bool uf = (L[u] == Rb[u]), od = (r.u(2) == 0);",
        1,
    )
    sz_w1c3 = measure_minified_bytes(s_w1c3)
    sz_full_sep = measure_minified_bytes(code)
    print(f"[SIZE] v09={sz_v09} B | +weak1+cool3={sz_w1c3} B ({sz_w1c3-sz_v09:+d} B) | +separate_CWDP={sz_full_sep} B ({sz_full_sep-sz_v09:+d} B)", flush=True)
    return base_exe, exe, {"v09": sz_v09, "weak1_cool3": sz_w1c3, "with_sep_cwdp": sz_full_sep}


def run_one(exe: Path, test_path: Path, env_extra=None):
    env = os.environ.copy()
    if env_extra:
        env.update(env_extra)
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        out_path = Path(tf.name)
    try:
        t0 = time.perf_counter()
        with open(test_path, "rb") as fin:
            proc = subprocess.Popen([str(exe)], stdin=fin, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
            out_b, _ = proc.communicate(timeout=25.0)
        wt = time.perf_counter() - t0
        if proc.returncode != 0:
            return {"ok": False, "pts": 0.0, "wt": wt}
        out_path.write_bytes(out_b)
        sc = subprocess.run([str(SCORER), str(test_path), str(out_path)], capture_output=True, text=True)
        if sc.returncode != 0 or not sc.stderr.strip().startswith("VALID"):
            return {"ok": False, "pts": 0.0, "wt": wt}
        return {"ok": True, "pts": float(sc.stdout.strip()), "wt": round(wt, 3)}
    finally:
        out_path.unlink(missing_ok=True)


def main():
    base_exe, exe, sizes = build()
    configs = [
        ("v09_base", base_exe, None),
        ("post_cwdp", exe, {"V10_W1": "0", "V10_C3": "0", "V10_CWDP": "1"}),
        ("weak1_cool3", exe, {"V10_W1": "1", "V10_C3": "1", "V10_CWDP": "0"}),
        ("w1_c3_post_cwdp", exe, {"V10_W1": "1", "V10_C3": "1", "V10_CWDP": "1"}),
    ]
    results = {c[0]: [] for c in configs}
    print("Running V10 Confirmation & Synergy Probe (8 tests x 4 configs, 1-worker interleaved)", flush=True)
    for tname, fam, tpath in TESTS_8:
        print(f"\n--- {tname} ({fam}) ---", flush=True)
        base_pts = None
        for cname, use_exe, env_extra in configs:
            res = run_one(use_exe, tpath, env_extra)
            if cname == "v09_base":
                base_pts = res["pts"]
            diff = res["pts"] - base_pts
            results[cname].append({"file": tname, "family": fam, "pts": res["pts"], "diff": diff, "ok": res["ok"], "wt": res["wt"]})
            print(f"  {cname:16s}: {res['pts']:.6f} ({diff:+.6f}) [{res['wt']:.2f}s] {'OK' if res['ok'] else 'FAIL'}", flush=True)

    print("\n=== CONFIRMATION SUMMARY (8 tests, 1-worker interleaved vs v09_base) ===")
    summary = {}
    for cname, _, _ in configs:
        rows = results[cname]
        tot = sum(r["pts"] for r in rows)
        dtot = sum(r["diff"] for r in rows)
        wins = sum(1 for r in rows if r["diff"] > 1e-9)
        losses = sum(1 for r in rows if r["diff"] < -1e-9)
        ties = len(rows) - wins - losses
        ok_all = all(r["ok"] for r in rows)
        summary[cname] = {"sum": tot, "diff_sum": dtot, "W": wins, "T": ties, "L": losses, "all_ok": ok_all}
        print(f"{cname:16s}: sum={tot:.6f}  dSum={dtot:+.6f}  W/T/L={wins}/{ties}/{losses}  all_ok={ok_all}")

    (ANALYSIS / "v10_probe_combo_confirm.json").write_text(
        json.dumps({"sizes": sizes, "results": results, "summary": summary}, indent=2),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
