#!/usr/bin/env python3
"""
V10 Arm 1 Measurement (Strictly 1-worker, head-to-head interleaved with v09):
Sweep bd_base in {0.10, 0.16, 0.24, 0.35} x ac_base in {1.00, 1.15} + rho_eff at Hungarian #2
on 8 representative tests spanning all 7 families.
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


def build_binaries():
    base_exe = ANALYSIS / "v10_base_v09.exe"
    arm1_hpp = ANALYSIS / "v10_arm1_solver.hpp"
    arm1_drv = ANALYSIS / "v10_arm1_driver.cpp"
    arm1_exe = ANALYSIS / "v10_arm1.exe"

    # 1. Exact unmodified v09 binary directly from src/main.cpp
    cmd_base = [
        "g++", "-O2", "-std=c++17", "-I", str(ROOT / "src"),
        str(ROOT / "src" / "main.cpp"), "-o", str(base_exe)
    ]
    r = subprocess.run(cmd_base, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"Base compile failed:\n{r.stderr}")

    # 2. Parameterized Arm 1 copy of src/solver.hpp (read-only on src/)
    code = (ROOT / "src" / "solver.hpp").read_text(encoding="utf-8")

    # Add <cstdlib> for getenv/atof
    assert "#include <cstdio>" in code
    code = code.replace("#include <cstdio>", "#include <cstdio>\n#include <cstdlib>", 1)

    # Add runtime config helper in solver_detail
    cfg_code = """
inline double env_dbl(const char* name, double defv) noexcept {
    const char* s = std::getenv(name);
    return (s && *s) ? std::atof(s) : defv;
}
inline int env_int(const char* name, int defv) noexcept {
    const char* s = std::getenv(name);
    return (s && *s) ? std::atoi(s) : defv;
}
"""
    code = code.replace("static constexpr int K_RAW = 8;", "static constexpr int K_RAW = 8;\n" + cfg_code, 1)

    # Parameterize alpha_cost(rho) and beta_disp(rho)
    old_ab = (
        "    inline double alpha_cost() const noexcept { double t = clamp((rho_B - 0.50) / 0.45, 0.0, 1.0); return 1.00 + 1.00 * t * t; }\n"
        "    inline double beta_disp() const noexcept { double t = clamp((rho_B - 0.65) / 0.33, 0.0, 1.0); return 0.10 + 0.18 * t * t; }"
    )
    assert old_ab in code, "Could not locate alpha_cost/beta_disp"
    new_ab = (
        "    double ac_base = env_dbl(\"V10_AC\", 1.00);\n"
        "    double bd_base = env_dbl(\"V10_BD\", 0.10);\n"
        "    int use_rho_eff = env_int(\"V10_RHOEFF\", 0);\n"
        "    inline double alpha_cost_r(double rho) const noexcept { double t = clamp((rho - 0.50) / 0.45, 0.0, 1.0); return ac_base + 1.00 * t * t; }\n"
        "    inline double beta_disp_r(double rho) const noexcept { double t = clamp((rho - 0.65) / 0.33, 0.0, 1.0); return bd_base + 0.18 * t * t; }\n"
        "    inline double alpha_cost() const noexcept { return alpha_cost_r(rho_B); }\n"
        "    inline double beta_disp() const noexcept { return beta_disp_r(rho_B); }"
    )
    code = code.replace(old_ab, new_ab, 1)

    # Parameterize rebuild_candidates(double G_ref, double rho_use = -1.0)
    old_rc = (
        "    void rebuild_candidates(double G_ref) {\n"
        "        double inv_qg = 1.0 / max(10.0, Q_sum + G_ref), ac = alpha_cost(), bd = beta_disp();"
    )
    assert old_rc in code, "Could not locate rebuild_candidates"
    new_rc = (
        "    void rebuild_candidates(double G_ref, double rho_use = -1.0) {\n"
        "        double ru = (rho_use >= 0.0) ? rho_use : rho_B;\n"
        "        double inv_qg = 1.0 / max(10.0, Q_sum + G_ref), ac = alpha_cost_r(ru), bd = beta_disp_r(ru);"
    )
    code = code.replace(old_rc, new_rc, 1)

    # Update Hungarian #2 call to optionally use rho_eff
    old_h2 = (
        "            // Conditional Hungarian #2 with 0.85*G_ap floor\n"
        "            double g_seed = double(bm.G_int) * 1e-3, g_ref = max(g_seed, 0.85 * ctx.G_ap);\n"
        "            if (ctx.elap() < TL - 1.0 && abs(g_ref - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.05) {\n"
        "                ctx.rebuild_candidates(g_ref);\n"
        "            }"
    )
    assert old_h2 in code, "Could not locate Hungarian #2"
    new_h2 = (
        "            // Conditional Hungarian #2 with 0.85*G_ap floor (+ optional rho_eff)\n"
        "            double g_seed = double(bm.G_int) * 1e-3, g_ref = max(g_seed, 0.85 * ctx.G_ap);\n"
        "            double rho_eff = ctx.use_rho_eff ? max(ctx.rho_B, double(bm.cost) * ctx.inv_B) : ctx.rho_B;\n"
        "            bool trig_g = abs(g_ref - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.05;\n"
        "            bool trig_r = ctx.use_rho_eff && (rho_eff - ctx.rho_B > 0.02);\n"
        "            if (ctx.elap() < TL - 1.0 && (trig_g || trig_r)) {\n"
        "                ctx.rebuild_candidates(g_ref, rho_eff);\n"
        "            }"
    )
    code = code.replace(old_h2, new_h2, 1)

    arm1_hpp.write_text(code, encoding="utf-8")
    arm1_drv.write_text(
        '#include <vector>\n#include "input.hpp"\n#include "output.hpp"\n#include "v10_arm1_solver.hpp"\n'
        'int main() {\n    const ProblemData data = read_input();\n'
        '    const std::vector<int> order = solve(data);\n    write_output(order);\n    return 0;\n}\n',
        encoding="utf-8",
    )

    cmd_arm1 = [
        "g++", "-O2", "-std=c++17", "-I", str(ROOT / "src"), "-I", str(ANALYSIS),
        str(arm1_drv), "-o", str(arm1_exe)
    ]
    r2 = subprocess.run(cmd_arm1, capture_output=True, text=True)
    if r2.returncode != 0:
        raise RuntimeError(f"Arm1 compile failed:\n{r2.stderr}")
    return base_exe, arm1_exe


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
            out_b, err_b = proc.communicate(timeout=25.0)
        wt = time.perf_counter() - t0
        if proc.returncode != 0:
            return {"ok": False, "pts": 0.0, "wt": wt, "detail": f"RTE rc={proc.returncode}"}
        out_path.write_bytes(out_b)
        sc = subprocess.run([str(SCORER), str(test_path), str(out_path)], capture_output=True, text=True)
        if sc.returncode != 0 or not sc.stderr.strip().startswith("VALID"):
            return {"ok": False, "pts": 0.0, "wt": wt, "detail": sc.stderr.strip()}
        return {"ok": True, "pts": float(sc.stdout.strip()), "wt": round(wt, 3), "detail": sc.stderr.strip()}
    finally:
        out_path.unlink(missing_ok=True)


def main():
    base_exe, arm1_exe = build_binaries()
    configs = [
        ("v09_base", None, None),
        ("ac1.00_bd0.16", arm1_exe, {"V10_AC": "1.00", "V10_BD": "0.16", "V10_RHOEFF": "0"}),
        ("ac1.00_bd0.24", arm1_exe, {"V10_AC": "1.00", "V10_BD": "0.24", "V10_RHOEFF": "0"}),
        ("ac1.00_bd0.35", arm1_exe, {"V10_AC": "1.00", "V10_BD": "0.35", "V10_RHOEFF": "0"}),
        ("ac1.15_bd0.10", arm1_exe, {"V10_AC": "1.15", "V10_BD": "0.10", "V10_RHOEFF": "0"}),
        ("ac1.15_bd0.16", arm1_exe, {"V10_AC": "1.15", "V10_BD": "0.16", "V10_RHOEFF": "0"}),
        ("ac1.15_bd0.24", arm1_exe, {"V10_AC": "1.15", "V10_BD": "0.24", "V10_RHOEFF": "0"}),
        ("ac1.15_bd0.35", arm1_exe, {"V10_AC": "1.15", "V10_BD": "0.35", "V10_RHOEFF": "0"}),
        ("ac1.00_bd0.10_rhoEff", arm1_exe, {"V10_AC": "1.00", "V10_BD": "0.10", "V10_RHOEFF": "1"}),
        ("ac1.00_bd0.16_rhoEff", arm1_exe, {"V10_AC": "1.00", "V10_BD": "0.16", "V10_RHOEFF": "1"}),
    ]

    results = {name: [] for name, _, _ in configs}
    print(f"Running Arm 1: {len(TESTS_8)} tests x {len(configs)} configs (strictly 1-worker interleaved per test)", flush=True)
    for tname, fam, tpath in TESTS_8:
        print(f"\n--- {tname} ({fam}) ---", flush=True)
        base_pts = None
        for cname, exe, env_extra in configs:
            use_exe = base_exe if exe is None else exe
            res = run_one(use_exe, tpath, env_extra)
            if cname == "v09_base":
                base_pts = res["pts"]
            diff = res["pts"] - base_pts
            results[cname].append({"file": tname, "family": fam, "pts": res["pts"], "diff": diff, "ok": res["ok"], "wt": res["wt"]})
            print(f"  {cname:22s}: {res['pts']:.6f} ({diff:+.6f}) [{res['wt']:.2f}s] {'OK' if res['ok'] else 'FAIL'}", flush=True)

    print("\n=== ARM 1 SUMMARY (8 tests, 1-worker interleaved vs v09_base) ===")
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
        print(f"{cname:22s}: sum={tot:.6f}  dSum={dtot:+.6f}  W/T/L={wins}/{ties}/{losses}  all_ok={ok_all}")

    out_json = ANALYSIS / "v10_probe_arm1.json"
    out_json.write_text(json.dumps({"tests": [t[0] for t in TESTS_8], "results": results, "summary": summary}, indent=2), encoding="utf-8")
    print(f"\nSaved -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
