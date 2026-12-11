#!/usr/bin/env python3
"""
V11 Step 1 — Fast 1-Worker Interleaved Screening on 10 Representative Tests:
  v11_base  : v09 + WALL_TL=16.00 + lock_struct (is_dense || is_sparse || is_ht) + C4_cool3_w1_50 when !lock_struct
  v11_smith : v11_base + Smith-Chain-Or (50% tgt +/- 24 via lower_bound(sr_s[1..N], chain_ratio) in oid==5 non-cand branch)
Selection Rule:
  Choose v11_smith iff Delta >= +0.15 pts AND wins >= 6/10; else choose clean v11_base.
Does NOT modify src/ or submit/.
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

TESTS_10 = [
    ("test_02_gain_n295.in", "gain", ROOT / "tests/generated/test_02_gain_n295.in"),
    ("test_04_gain_n440.in", "gain", ROOT / "tests/generated/test_04_gain_n440.in"),
    ("test_12_risk_n300.in", "risk", ROOT / "tests/generated/test_12_risk_n300.in"),
    ("test_15_risk_n500.in", "risk", ROOT / "tests/generated/test_15_risk_n500.in"),
    ("test_22_mixed_n340.in", "mixed", ROOT / "tests/generated/test_22_mixed_n340.in"),
    ("test_24_mixed_n465.in", "mixed", ROOT / "tests/generated/test_24_mixed_n465.in"),
    ("test_08_tight_budget_n350.in", "tight_budget", ROOT / "tests/generated/test_08_tight_budget_n350.in"),
    ("test_19_dense_dag_n430.in", "dense_dag", ROOT / "tests/generated/test_19_dense_dag_n430.in"),
    ("stress_02_sparse_n350.in", "sparse_path", ANALYSIS / "stress_tests/stress_02_sparse_n350.in"),
    ("stress_08_heavytail_n500.in", "heavy_tail", ANALYSIS / "stress_tests/stress_08_heavytail_n500.in"),
]


def patch_solver(base_code: str, enable_smith: bool) -> str:
    code = base_code

    # 1. WALL_TL = 16.00
    old_wtl = "static constexpr double WALL_TL = 12.50;"
    assert old_wtl in code, "WALL_TL not found"
    code = code.replace(old_wtl, "static constexpr double WALL_TL = 16.00;", 1)

    # 2. Add lock_struct field in Ctx
    old_hd = "    bool has_dag = false;"
    assert old_hd in code, "has_dag not found"
    code = code.replace(old_hd, "    bool has_dag = false, lock_struct = false;", 1)

    # 3. Compute lock_struct in preprocess() right after Enhanced Domain Propagation (avg_w updated)
    old_mov = "        mov.reserve(N);"
    assert old_mov in code, "mov.reserve not found"
    lock_code = (
        "        i64 c80 = 0;\n"
        "        for (int u = 1; u <= N; ++u) {\n"
        "            int row = u * st;\n"
        "            for (int v = 1; v <= N; ++v) if (u != v && (SR[row + v] >> 10U) > 80000U) ++c80;\n"
        "        }\n"
        "        double frac_s80 = (N > 1) ? (double(c80) / double(N * (N - 1))) : 1.0;\n"
        "        std::vector<i64> o_tmp(O_ + 1, O_ + N + 1), p_tmp(Pi_ + 1, Pi_ + N + 1);\n"
        "        sort(o_tmp.begin(), o_tmp.end());\n"
        "        sort(p_tmp.begin(), p_tmp.end());\n"
        "        int i50 = (N - 1) / 2, i95 = (95 * (N - 1)) / 100;\n"
        "        bool is_dense = (has_dag && avg_w < 0.25 * double(N));\n"
        "        bool is_sparse = (frac_s80 < 0.025 && avg_w < 0.55 * double(N));\n"
        "        bool is_ht = (N >= 2) && (o_tmp[i95] > 8 * max<i64>(1, o_tmp[i50]) || p_tmp[i95] > 8 * max<i64>(1, p_tmp[i50]));\n"
        "        lock_struct = is_dense || is_sparse || is_ht;\n"
        "#ifdef V11_DUMP_LOCK\n"
        "        std::fprintf(stderr, \"LOCK=%d dense=%d sparse=%d ht=%d awN=%.4f fs80=%.5f Or=%.2f Pr=%.2f\\n\",\n"
        "                     int(lock_struct), int(is_dense), int(is_sparse), int(is_ht),\n"
        "                     N > 0 ? avg_w / double(N) : 0.0, frac_s80,\n"
        "                     double(o_tmp[i95]) / double(max<i64>(1, o_tmp[i50])),\n"
        "                     double(p_tmp[i95]) / double(max<i64>(1, p_tmp[i50])));\n"
        "#endif\n\n"
        "        mov.reserve(N);"
    )
    code = code.replace(old_mov, lock_code, 1)

    # 4. C4_cool3_w1_50 conditional on !lock_struct inside run_sa
    old_tp = (
        "        double dmed = 0.0;\n"
        "        auto tp = calib_T(pi, aux, cur, cap0, r, Ts, T1_rat, dmed);\n"
        "        double T0 = tp.first, T1 = tp.second, trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;"
    )
    assert old_tp in code, "calib_T block not found"
    new_tp = (
        "        double dmed = 0.0;\n"
        "        auto tp = calib_T(pi, aux, cur, cap0, r, Ts, T1_rat, dmed);\n"
        "        double T0 = tp.first, T1 = tp.second, trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;\n"
        "        const bool use_c3 = (!lock_struct) && (Ts > 0.25);\n"
        "        const bool use_w1 = (!lock_struct);\n"
        "        double ed = T0 / max(1e-9, Ts);\n"
        "        double Tm = clamp(0.12 * ed, min(T1 * 2.0, T0 * 0.90), T0 * 0.90);\n"
        "        double Tc = clamp(0.008 * ed, min(T1 * 1.1, Tm * 0.50), Tm * 0.50);"
    )
    code = code.replace(old_tp, new_tp, 1)

    old_cool = "                T = T0 * std::pow(trat, pr); inv_T = 1.0 / T; cut = -12.0 * T;"
    assert old_cool in code, "cooling line not found"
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
    assert old_oid1 in code, "oid==1 line not found"
    new_oid1 = (
        "            } else if (oid == 1) {\n"
        "                int u = (use_w1 && nw > 0 && r.u(2) == 0) ? pi[wpos[r.u(u32(nw))] + int(r.u(2))] : r.rng(1, N);\n"
        "                bool uf = (L[u] == Rb[u]), od = (r.u(2) == 0);"
    )
    code = code.replace(old_oid1, new_oid1, 1)

    # 5. Optional Smith-Chain-Or in oid==5 non-candidate branch
    if enable_smith:
        old_oid5 = (
            "                    if (b == a || b < 1 || b + Lb - 1 > N) {\n"
            "                        int lo = max(1, a - 48), hi = min(N - Lb + 1, a + 48);\n"
            "                        if (lo < hi) { b = r.rng(lo, hi - 1); if (b >= a) ++b; }\n"
            "                    }"
        )
        assert old_oid5 in code, "oid==5 block not found"
        new_oid5 = (
            "                    if (b == a || b < 1 || b + Lb - 1 > N) {\n"
            "                        if (r.u(2) == 0) {\n"
            "                            int rr = a + Lb - 1;\n"
            "                            double cr = double(aux.pO[rr] - aux.pO[a - 1]) / double(max<i64>(1, aux.pP[rr] - aux.pP[a - 1]));\n"
            "                            int tgt = clamp(int(std::lower_bound(sr_s.begin() + 1, sr_s.begin() + N + 1, cr) - sr_s.begin()), 1, N - Lb + 1);\n"
            "                            int lo = max(1, tgt - 24), hi = min(N - Lb + 1, tgt + 24);\n"
            "                            if (a >= lo && a <= hi) { if (lo < hi) { b = r.rng(lo, hi - 1); if (b >= a) ++b; } }\n"
            "                            else if (lo <= hi) b = r.rng(lo, hi);\n"
            "                        } else {\n"
            "                            int lo = max(1, a - 48), hi = min(N - Lb + 1, a + 48);\n"
            "                            if (lo < hi) { b = r.rng(lo, hi - 1); if (b >= a) ++b; }\n"
            "                        }\n"
            "                    }"
        )
        code = code.replace(old_oid5, new_oid5, 1)

    return code


def build_variant(tag: str, base_code: str, enable_smith: bool) -> Path:
    hpp = ANALYSIS / f"{tag}_solver.hpp"
    drv = ANALYSIS / f"{tag}_driver.cpp"
    exe = ANALYSIS / (f"{tag}.exe" if os.name == "nt" else tag)
    hpp.write_text(patch_solver(base_code, enable_smith), encoding="utf-8")
    drv.write_text(
        f'#include <vector>\n#include "input.hpp"\n#include "output.hpp"\n#include "{hpp.name}"\n'
        'int main() {\n'
        '    const ProblemData data = read_input();\n'
        '    const std::vector<int> order = solve(data);\n'
        '    write_output(order);\n'
        '    return 0;\n'
        '}\n',
        encoding="utf-8",
    )
    cmd = ["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", "-DV11_DUMP_LOCK",
           "-I", str(ROOT / "src"), "-I", str(ANALYSIS), str(drv), "-o", str(exe)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or res.stderr.strip():
        raise RuntimeError(f"Compile {tag} failed/warned (rc={res.returncode}):\n{res.stderr}")
    return exe


def run_one(exe: Path, test_path: Path):
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        out_path = Path(tf.name)
    try:
        t0 = time.perf_counter()
        with open(test_path, "rb") as fin:
            proc = subprocess.Popen([str(exe)], stdin=fin, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            out_b, err_b = proc.communicate(timeout=25.0)
        wt = time.perf_counter() - t0
        err_s = err_b.decode("utf-8", errors="replace").strip()
        if proc.returncode != 0:
            return {"ok": False, "pts": 0.0, "wt": round(wt, 3), "err": err_s}
        out_path.write_bytes(out_b)
        sc = subprocess.run([str(SCORER), str(test_path), str(out_path)], capture_output=True, text=True)
        if sc.returncode != 0 or not sc.stderr.strip().startswith("VALID"):
            return {"ok": False, "pts": 0.0, "wt": round(wt, 3), "err": err_s}
        return {"ok": True, "pts": float(sc.stdout.strip()), "wt": round(wt, 3), "err": err_s}
    finally:
        out_path.unlink(missing_ok=True)


def main():
    base_code = (ROOT / "experiments" / "archive" / "solver_v09.hpp").read_text(encoding="utf-8")
    exe_base = build_variant("v11_s1_base", base_code, enable_smith=False)
    exe_smith = build_variant("v11_s1_smith", base_code, enable_smith=True)
    print("Compiled v11_s1_base & v11_s1_smith cleanly (0 warnings).", flush=True)

    rows = []
    print(f"\n{'Test':<30} {'Fam':<12} {'Base':>9} {'Smith':>9} {'Delta':>8} {'LockInfo'}", flush=True)
    print("-" * 110, flush=True)
    for idx, (nm, fam, p) in enumerate(TESTS_10):
        if idx % 2 == 0:
            rb = run_one(exe_base, p)
            rs = run_one(exe_smith, p)
        else:
            rs = run_one(exe_smith, p)
            rb = run_one(exe_base, p)
        d = rs["pts"] - rb["pts"]
        lock_line = rb["err"].splitlines()[0] if rb["err"] else ""
        rows.append({
            "file": nm, "family": fam,
            "base": rb["pts"], "smith": rs["pts"], "delta": d,
            "ok_base": rb["ok"], "ok_smith": rs["ok"],
            "wt_base": rb["wt"], "wt_smith": rs["wt"],
            "lock_info": lock_line,
        })
        print(f"{nm:<30} {fam:<12} {rb['pts']:>9.4f} {rs['pts']:>9.4f} {d:>+8.4f} {lock_line}", flush=True)

    tot_b = sum(r["base"] for r in rows)
    tot_s = sum(r["smith"] for r in rows)
    dtot = tot_s - tot_b
    wins = sum(1 for r in rows if r["delta"] > 1e-6)
    losses = sum(1 for r in rows if r["delta"] < -1e-6)
    ties = len(rows) - wins - losses
    ok_all = all(r["ok_base"] and r["ok_smith"] for r in rows)
    pick_smith = ok_all and (dtot >= 0.15) and (wins >= 6)
    winner = "v11_smith" if pick_smith else "v11_base"

    # Sub-breakdown: 6 !lock_struct vs 4 others
    d_6 = sum(r["delta"] for r in rows[:6])
    w_6 = sum(1 for r in rows[:6] if r["delta"] > 1e-6)
    d_4 = sum(r["delta"] for r in rows[6:])
    w_4 = sum(1 for r in rows[6:] if r["delta"] > 1e-6)

    print("-" * 110, flush=True)
    print(f"TOTAL 10: base={tot_b:.4f}  smith={tot_s:.4f}  Delta={dtot:+.4f}  W/T/L={wins}W/{ties}T/{losses}L  ok={ok_all}", flush=True)
    print(f"  6 !lock tests: Delta={d_6:+.4f} ({w_6}/6 W) | 4 other tests: Delta={d_4:+.4f} ({w_4}/4 W)", flush=True)
    print(f"SELECTION RULE (Delta >= +0.15 AND >= 6/10 W): WINNER = {winner}", flush=True)

    out_json = ANALYSIS / "v11_step1_screen.json"
    out_json.write_text(
        json.dumps({
            "rows": rows,
            "tot_base": tot_b, "tot_smith": tot_s, "delta": dtot,
            "W": wins, "T": ties, "L": losses,
            "d_6": d_6, "w_6": w_6, "d_4": d_4, "w_4": w_4,
            "ok_all": ok_all, "winner": winner,
        }, indent=2),
        encoding="utf-8",
    )
    print(f"[SAVED] {out_json}", flush=True)


if __name__ == "__main__":
    main()
