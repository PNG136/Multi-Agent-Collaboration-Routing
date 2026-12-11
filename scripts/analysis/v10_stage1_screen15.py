#!/usr/bin/env python3
"""
V10 Stage 1 — Arm 3 Screening on ALL 15 G+R+M tests (5 gain + 5 risk + 5 mixed).
Strictly 1-worker, head-to-head interleaved directly with unmodified v09_base on each test.
Configs:
  - v09_base : unmodified src/solver.hpp
  - C1       : cool_3seg_phase (Main SA only: Ts > 0.25)
  - C2       : weak1_randend (50%)
  - C3       : cool_3seg_phase (Ts > 0.25) + weak1_randend (30%)
  - C4       : cool_3seg_phase (Ts > 0.25) + weak1_randend (50%)
Gate: BEST_M3 must satisfy BOTH dSum >= +0.35 pts AND wins >= 10/15 vs v09_base.
Does NOT touch src/ or submit/.
"""

import json
import os
import subprocess
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")

TESTS_15 = [
    ("test_01_gain_n185.in", "gain", ROOT / "tests/generated/test_01_gain_n185.in"),
    ("test_02_gain_n295.in", "gain", ROOT / "tests/generated/test_02_gain_n295.in"),
    ("test_03_gain_n360.in", "gain", ROOT / "tests/generated/test_03_gain_n360.in"),
    ("test_04_gain_n440.in", "gain", ROOT / "tests/generated/test_04_gain_n440.in"),
    ("test_05_gain_n500.in", "gain", ROOT / "tests/generated/test_05_gain_n500.in"),
    ("test_11_risk_n175.in", "risk", ROOT / "tests/generated/test_11_risk_n175.in"),
    ("test_12_risk_n300.in", "risk", ROOT / "tests/generated/test_12_risk_n300.in"),
    ("test_13_risk_n385.in", "risk", ROOT / "tests/generated/test_13_risk_n385.in"),
    ("test_14_risk_n460.in", "risk", ROOT / "tests/generated/test_14_risk_n460.in"),
    ("test_15_risk_n500.in", "risk", ROOT / "tests/generated/test_15_risk_n500.in"),
    ("test_21_mixed_n230.in", "mixed", ROOT / "tests/generated/test_21_mixed_n230.in"),
    ("test_22_mixed_n340.in", "mixed", ROOT / "tests/generated/test_22_mixed_n340.in"),
    ("test_23_mixed_n410.in", "mixed", ROOT / "tests/generated/test_23_mixed_n410.in"),
    ("test_24_mixed_n465.in", "mixed", ROOT / "tests/generated/test_24_mixed_n465.in"),
    ("test_25_mixed_n500.in", "mixed", ROOT / "tests/generated/test_25_mixed_n500.in"),
]


def build_binaries():
    base_exe = ANALYSIS / "v10_base_v09.exe"
    s1_hpp = ANALYSIS / "v10_s1_solver.hpp"
    s1_drv = ANALYSIS / "v10_s1_driver.cpp"
    s1_exe = ANALYSIS / "v10_s1.exe"

    r0 = subprocess.run(
        ["g++", "-O2", "-std=c++17", "-I", str(ROOT / "src"), str(ROOT / "src/main.cpp"), "-o", str(base_exe)],
        capture_output=True, text=True,
    )
    if r0.returncode != 0:
        raise RuntimeError(f"Base compile failed:\n{r0.stderr}")

    code = (ROOT / "src/solver.hpp").read_text(encoding="utf-8")
    code = code.replace("#include <cstdio>", "#include <cstdio>\n#include <cstdlib>", 1)

    helper = """
inline int env_int(const char* name, int defv) noexcept {
    const char* s = std::getenv(name);
    return (s && *s) ? std::atoi(s) : defv;
}
"""
    code = code.replace("static constexpr int K_RAW = 8;", "static constexpr int K_RAW = 8;\n" + helper, 1)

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
        "        const bool use_c3 = (env_int(\"V10_C3\", 0) != 0) && (Ts > 0.25);\n"
        "        const int w1_pct = env_int(\"V10_W1PCT\", 0);\n"
        "        double ed = T0 / max(1e-9, Ts);\n"
        "        double Tm = clamp(0.12 * ed, T1 * 2.0, T0 * 0.90);\n"
        "        double Tc = clamp(0.008 * ed, T1 * 1.1, Tm * 0.50);"
    )
    code = code.replace(old_tp, new_tp, 1)

    old_cool = "                T = T0 * std::pow(trat, pr); inv_T = 1.0 / T; cut = -12.0 * T;"
    assert old_cool in code
    new_cool = (
        "                if (use_c3) {\n"
        "                    if (pr < 0.12) T = T0 * std::pow(Tm / T0, pr / 0.12);\n"
        "                    else if (pr < 0.88) T = Tm * std::pow(Tc / Tm, (pr - 0.12) / 0.76);\n"
        "                    else T = Tc * std::pow(T1 / Tc, (pr - 0.88) / 0.12);\n"
        "                } else {\n"
        "                    T = T0 * std::pow(trat, pr);\n"
        "                }\n"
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
        "                int u = (w1_pct > 0 && nw > 0 && int(r.u(100)) < w1_pct)\n"
        "                        ? pi[wpos[r.u(u32(nw))] + int(r.u(2))]\n"
        "                        : r.rng(1, N);\n"
        "                bool uf = (L[u] == Rb[u]), od = (r.u(2) == 0);"
    )
    code = code.replace(old_oid1, new_oid1, 1)

    s1_hpp.write_text(code, encoding="utf-8")
    s1_drv.write_text(
        '#include <vector>\n#include "input.hpp"\n#include "output.hpp"\n#include "v10_s1_solver.hpp"\n'
        'int main() {\n    const ProblemData data = read_input();\n'
        '    const std::vector<int> order = solve(data);\n    write_output(order);\n    return 0;\n}\n',
        encoding="utf-8",
    )
    r1 = subprocess.run(
        ["g++", "-O2", "-std=c++17", "-I", str(ROOT / "src"), "-I", str(ANALYSIS), str(s1_drv), "-o", str(s1_exe)],
        capture_output=True, text=True,
    )
    if r1.returncode != 0:
        raise RuntimeError(f"S1 compile failed:\n{r1.stderr}")
    return base_exe, s1_exe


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
            return {"ok": False, "pts": 0.0, "wt": round(wt, 3)}
        out_path.write_bytes(out_b)
        sc = subprocess.run([str(SCORER), str(test_path), str(out_path)], capture_output=True, text=True)
        if sc.returncode != 0 or not sc.stderr.strip().startswith("VALID"):
            return {"ok": False, "pts": 0.0, "wt": round(wt, 3)}
        return {"ok": True, "pts": float(sc.stdout.strip()), "wt": round(wt, 3)}
    finally:
        out_path.unlink(missing_ok=True)


def main():
    base_exe, s1_exe = build_binaries()
    configs = [
        ("v09_base", base_exe, None),
        ("C1_cool3_main", s1_exe, {"V10_C3": "1", "V10_W1PCT": "0"}),
        ("C2_weak1_50", s1_exe, {"V10_C3": "0", "V10_W1PCT": "50"}),
        ("C3_cool3_w1_30", s1_exe, {"V10_C3": "1", "V10_W1PCT": "30"}),
        ("C4_cool3_w1_50", s1_exe, {"V10_C3": "1", "V10_W1PCT": "50"}),
    ]

    results = {c[0]: [] for c in configs}
    print(f"Stage 1 Screening: {len(TESTS_15)} G+R+M tests x {len(configs)} configs (1-worker interleaved)", flush=True)
    for tname, fam, tpath in TESTS_15:
        print(f"\n--- {tname} ({fam}) ---", flush=True)
        base_pts = None
        for cname, use_exe, env_extra in configs:
            res = run_one(use_exe, tpath, env_extra)
            if cname == "v09_base":
                base_pts = res["pts"]
            diff = res["pts"] - base_pts
            results[cname].append({"file": tname, "family": fam, "pts": res["pts"], "diff": diff, "ok": res["ok"], "wt": res["wt"]})
            print(f"  {cname:16s}: {res['pts']:.6f} ({diff:+.6f}) [{res['wt']:.2f}s] {'OK' if res['ok'] else 'FAIL'}", flush=True)

    print("\n=== STAGE 1 SUMMARY (15 G+R+M tests, 1-worker interleaved vs v09_base) ===")
    summary = {}
    for cname, _, _ in configs:
        rows = results[cname]
        tot = sum(r["pts"] for r in rows)
        dtot = sum(r["diff"] for r in rows)
        wins = sum(1 for r in rows if r["diff"] > 1e-9)
        losses = sum(1 for r in rows if r["diff"] < -1e-9)
        ties = len(rows) - wins - losses
        fam_d = {}
        for f in ("gain", "risk", "mixed"):
            fam_d[f] = sum(r["diff"] for r in rows if r["family"] == f)
        ok_all = all(r["ok"] for r in rows)
        summary[cname] = {
            "sum": tot, "diff_sum": dtot, "W": wins, "T": ties, "L": losses,
            "fam_diff": fam_d, "all_ok": ok_all,
            "pass_gate": (dtot >= 0.35 and wins >= 10 and ok_all),
        }
        print(
            f"{cname:16s}: sum={tot:.6f}  dSum={dtot:+.6f}  W/T/L={wins:2d}/{ties}/{losses:2d}  "
            f"[G={fam_d['gain']:+.4f} R={fam_d['risk']:+.4f} M={fam_d['mixed']:+.4f}]  "
            f"gate={'PASS' if summary[cname]['pass_gate'] else 'FAIL'}"
        )

    cands = [c[0] for c in configs[1:]]
    best_c = max(cands, key=lambda c: summary[c]["sum"])
    print(f"\nBEST_M3 = {best_c} | dSum={summary[best_c]['diff_sum']:+.6f} | W={summary[best_c]['W']}/15 | GATE={'PASS' if summary[best_c]['pass_gate'] else 'STOP'}", flush=True)

    out_json = ANALYSIS / "v10_stage1_screen15.json"
    out_json.write_text(
        json.dumps({"tests": [t[0] for t in TESTS_15], "results": results, "summary": summary, "best": best_c}, indent=2),
        encoding="utf-8",
    )
    print(f"Saved -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
