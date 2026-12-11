#!/usr/bin/env python3
"""
V10 Arm 3 Measurement (Strictly 1-worker, head-to-head interleaved with v09):
(a) Weak-Edge Biased oid == 1:
    - weak_oid1_aligned: 50% pick weak edge k in wpos, u = od ? pi[k] : pi[k+1]
    - weak_oid1_randend: 50% pick weak edge k in wpos, u = pi[k + r.u(2)]
(b) SA Cooling Schedule shape (Ts = 0.42 -> T1_rat = 0.0045):
    - cool_hyperbolic: Lundy-Mees T = T0 / (1 + (T0/T1 - 1) * pr)
    - cool_2seg_slow:  pr < 0.15: exp(T0 -> 0.12*eff_dmed); pr >= 0.15: exp(0.12*eff_dmed -> T1)
    - cool_2seg_mid:   pr < 0.12: exp(T0 -> 0.12*eff_dmed); pr < 0.88: exp(0.12 -> 0.008); else exp(0.008 -> T1)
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


def build_arm3():
    base_exe = ANALYSIS / "v10_base_v09.exe"
    arm3_hpp = ANALYSIS / "v10_arm3_solver.hpp"
    arm3_drv = ANALYSIS / "v10_arm3_driver.cpp"
    arm3_exe = ANALYSIS / "v10_arm3.exe"

    if not base_exe.exists():
        r = subprocess.run(
            ["g++", "-O2", "-std=c++17", "-I", str(ROOT / "src"), str(ROOT / "src" / "main.cpp"), "-o", str(base_exe)],
            capture_output=True, text=True,
        )
        if r.returncode != 0:
            raise RuntimeError(f"Base compile failed:\n{r.stderr}")

    code = (ROOT / "src" / "solver.hpp").read_text(encoding="utf-8")
    code = code.replace("#include <cstdio>", "#include <cstdio>\n#include <cstdlib>", 1)

    cfg_code = """
inline int env_int(const char* name, int defv) noexcept {
    const char* s = std::getenv(name);
    return (s && *s) ? std::atoi(s) : defv;
}
"""
    code = code.replace("static constexpr int K_RAW = 8;", "static constexpr int K_RAW = 8;\n" + cfg_code, 1)

    # Read modes once in run_sa
    old_tp = (
        "        double dmed = 0.0;\n"
        "        auto tp = calib_T(pi, aux, cur, cap0, r, Ts, T1_rat, dmed);\n"
        "        double T0 = tp.first, T1 = tp.second, trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;"
    )
    assert old_tp in code, "Could not locate calib_T block"
    new_tp = (
        "        double dmed = 0.0;\n"
        "        auto tp = calib_T(pi, aux, cur, cap0, r, Ts, T1_rat, dmed);\n"
        "        double T0 = tp.first, T1 = tp.second, trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;\n"
        "        const int weak_oid1_mode = env_int(\"V10_WEAK1\", 0);\n"
        "        const int cool_mode = env_int(\"V10_COOL\", 0);\n"
        "        double eff_dmed = T0 / max(1e-9, Ts);\n"
        "        double Tm = clamp(0.12 * eff_dmed, T1 * 2.0, T0 * 0.90);\n"
        "        double Tc = clamp(0.008 * eff_dmed, T1 * 1.1, Tm * 0.50);"
    )
    code = code.replace(old_tp, new_tp, 1)

    # Cooling schedule switch
    old_cool = "                T = T0 * std::pow(trat, pr); inv_T = 1.0 / T; cut = -12.0 * T;"
    assert old_cool in code, "Could not locate cooling line"
    new_cool = (
        "                if (cool_mode == 1) {\n"
        "                    T = T0 / (1.0 + (T0 / T1 - 1.0) * pr);\n"
        "                } else if (cool_mode == 2) {\n"
        "                    if (pr < 0.15) T = T0 * std::pow(Tm / T0, pr / 0.15);\n"
        "                    else T = Tm * std::pow(T1 / Tm, (pr - 0.15) / 0.85);\n"
        "                } else if (cool_mode == 3) {\n"
        "                    if (pr < 0.12) T = T0 * std::pow(Tm / T0, pr / 0.12);\n"
        "                    else if (pr < 0.88) T = Tm * std::pow(Tc / Tm, (pr - 0.12) / 0.76);\n"
        "                    else T = Tc * std::pow(T1 / Tc, (pr - 0.88) / 0.12);\n"
        "                } else {\n"
        "                    T = T0 * std::pow(trat, pr);\n"
        "                }\n"
        "                inv_T = 1.0 / T; cut = -12.0 * T;"
    )
    code = code.replace(old_cool, new_cool, 1)

    # Weak-edge biased oid == 1 switch
    old_oid1 = (
        "            } else if (oid == 1) {\n"
        "                int u = r.rng(1, N); bool uf = (L[u] == Rb[u]), od = (r.u(2) == 0);"
    )
    assert old_oid1 in code, "Could not locate oid == 1"
    new_oid1 = (
        "            } else if (oid == 1) {\n"
        "                bool od = (r.u(2) == 0);\n"
        "                int u = 0;\n"
        "                if (weak_oid1_mode == 1 && nw > 0 && r.u(2) == 0) {\n"
        "                    int k = wpos[r.u(u32(nw))];\n"
        "                    u = od ? pi[k] : pi[k + 1];\n"
        "                } else if (weak_oid1_mode == 2 && nw > 0 && r.u(2) == 0) {\n"
        "                    int k = wpos[r.u(u32(nw))];\n"
        "                    u = pi[k + int(r.u(2))];\n"
        "                } else {\n"
        "                    u = r.rng(1, N);\n"
        "                }\n"
        "                bool uf = (L[u] == Rb[u]);"
    )
    code = code.replace(old_oid1, new_oid1, 1)

    arm3_hpp.write_text(code, encoding="utf-8")
    arm3_drv.write_text(
        '#include <vector>\n#include "input.hpp"\n#include "output.hpp"\n#include "v10_arm3_solver.hpp"\n'
        'int main() {\n    const ProblemData data = read_input();\n'
        '    const std::vector<int> order = solve(data);\n    write_output(order);\n    return 0;\n}\n',
        encoding="utf-8",
    )
    r2 = subprocess.run(
        ["g++", "-O2", "-std=c++17", "-I", str(ROOT / "src"), "-I", str(ANALYSIS), str(arm3_drv), "-o", str(arm3_exe)],
        capture_output=True, text=True,
    )
    if r2.returncode != 0:
        raise RuntimeError(f"Arm3 compile failed:\n{r2.stderr}")
    return base_exe, arm3_exe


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
            return {"ok": False, "pts": 0.0, "wt": wt, "detail": f"RTE rc={proc.returncode}"}
        out_path.write_bytes(out_b)
        sc = subprocess.run([str(SCORER), str(test_path), str(out_path)], capture_output=True, text=True)
        if sc.returncode != 0 or not sc.stderr.strip().startswith("VALID"):
            return {"ok": False, "pts": 0.0, "wt": wt, "detail": sc.stderr.strip()}
        return {"ok": True, "pts": float(sc.stdout.strip()), "wt": round(wt, 3), "detail": sc.stderr.strip()}
    finally:
        out_path.unlink(missing_ok=True)


def main():
    base_exe, arm3_exe = build_arm3()
    configs = [
        ("v09_base", None, None),
        ("weak1_aligned", arm3_exe, {"V10_WEAK1": "1", "V10_COOL": "0"}),
        ("weak1_randend", arm3_exe, {"V10_WEAK1": "2", "V10_COOL": "0"}),
        ("cool_hyperbolic", arm3_exe, {"V10_WEAK1": "0", "V10_COOL": "1"}),
        ("cool_2seg_slow", arm3_exe, {"V10_WEAK1": "0", "V10_COOL": "2"}),
        ("cool_3seg_phase", arm3_exe, {"V10_WEAK1": "0", "V10_COOL": "3"}),
    ]

    results = {name: [] for name, _, _ in configs}
    print(f"Running Arm 3: {len(TESTS_8)} tests x {len(configs)} configs (strictly 1-worker interleaved per test)", flush=True)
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
            print(f"  {cname:18s}: {res['pts']:.6f} ({diff:+.6f}) [{res['wt']:.2f}s] {'OK' if res['ok'] else 'FAIL'}", flush=True)

    print("\n=== ARM 3 SUMMARY (8 tests, 1-worker interleaved vs v09_base) ===")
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
        print(f"{cname:18s}: sum={tot:.6f}  dSum={dtot:+.6f}  W/T/L={wins}/{ties}/{losses}  all_ok={ok_all}")

    out_json = ANALYSIS / "v10_probe_arm3.json"
    out_json.write_text(json.dumps({"tests": [t[0] for t in TESTS_8], "results": results, "summary": summary}, indent=2), encoding="utf-8")
    print(f"\nSaved -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
