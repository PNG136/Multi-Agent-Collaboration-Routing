#!/usr/bin/env python3
"""
v13 Research Phase A — Direction 4: 2-Run Equal-Budget (2 x 2.05s) ONLY for N <= 260
100% 1-worker single-threaded interleaved directly with v12 on ALL 7 tests with N <= 260
in STD_25 + STRESS_8: (t01, t06, t11, t16, t17, t21, s01).
"""

from __future__ import annotations

import ctypes
import json
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")
SRC_SOLVER = ROOT / "src" / "solver.hpp"

TESTS_N260: List[Tuple[str, int, Path]] = [
    ("t01_n185", 185, ROOT / "tests" / "generated" / "test_01_gain_n185.in"),
    ("t06_n180", 180, ROOT / "tests" / "generated" / "test_06_tight_budget_n180.in"),
    ("t11_n175", 175, ROOT / "tests" / "generated" / "test_11_risk_n175.in"),
    ("t16_n160", 160, ROOT / "tests" / "generated" / "test_16_dense_dag_n160.in"),
    ("t17_n250", 250, ROOT / "tests" / "generated" / "test_17_dense_dag_n250.in"),
    ("t21_n230", 230, ROOT / "tests" / "generated" / "test_21_mixed_n230.in"),
    ("s01_n260", 260, ROOT / "scripts" / "analysis" / "stress_tests" / "stress_01_sparse_n260.in"),
]


class FILETIME(ctypes.Structure):
    _fields_ = [("dwLowDateTime", ctypes.c_uint32), ("dwHighDateTime", ctypes.c_uint32)]


def make_m4_hpp(enable_2run: bool) -> str:
    src = SRC_SOLVER.read_text(encoding="utf-8")
    if not enable_2run:
        return src

    # 1. Extend BeamOut to also return a diverse 2nd valid path when N <= 260
    old_bo = """    struct BeamOut {
        bool has_valid = false, has_near = false;
        Vi best_valid, best_near;
        EvalMetrics best_valid_m, best_near_m;
    };"""
    new_bo = """    struct BeamOut {
        bool has_valid = false, has_valid2 = false, has_near = false;
        Vi best_valid, best_valid2, best_near;
        EvalMetrics best_valid_m, best_valid2_m, best_near_m;
    };"""
    assert src.count(old_bo) == 1
    src = src.replace(old_bo, new_bo, 1)

    old_b_ext = """        const int max_iv = max(4, N / 20);
        const i64 max_ov = B + B / 12;
        for (int bi = 0; bi < int(cb.size()); ++bi) {
            Vi pi(N + 2, 0);
            int ci = bi; bool ok = true;
            for (int k = N; k >= 1; --k) {
                if (ci < 0 || ci >= W) { ok = false; break; }
                pi[k] = bn[k * W + ci];
                ci = bp[k * W + ci];
            }
            if (!ok) continue;
            int vi = iv_viol(pi);
            EvalMetrics em = eval_ex(pi);
            if (vi == 0 && em.cost <= B && verify_valid(pi)) {
                if (!out.has_valid || em.F > out.best_valid_m.F) {
                    out.has_valid = true; out.best_valid = std::move(pi); out.best_valid_m = em;
                }
            } else if (vi <= max_iv && em.cost <= max_ov) {
                if (!out.has_near || em.F > out.best_near_m.F) {
                    out.has_near = true; out.best_near = std::move(pi); out.best_near_m = em;
                }
            }
        }
        return out;"""
    new_b_ext = """        const int max_iv = max(4, N / 20);
        const i64 max_ov = B + B / 12;
        std::vector<std::pair<Vi, EvalMetrics>> vbeam;
        for (int bi = 0; bi < int(cb.size()); ++bi) {
            Vi pi(N + 2, 0);
            int ci = bi; bool ok = true;
            for (int k = N; k >= 1; --k) {
                if (ci < 0 || ci >= W) { ok = false; break; }
                pi[k] = bn[k * W + ci];
                ci = bp[k * W + ci];
            }
            if (!ok) continue;
            int vi = iv_viol(pi);
            EvalMetrics em = eval_ex(pi);
            if (vi == 0 && em.cost <= B && verify_valid(pi)) {
                if (N <= 260) vbeam.push_back({pi, em});
                if (!out.has_valid || em.F > out.best_valid_m.F) {
                    out.has_valid = true; out.best_valid = std::move(pi); out.best_valid_m = em;
                }
            } else if (vi <= max_iv && em.cost <= max_ov) {
                if (!out.has_near || em.F > out.best_near_m.F) {
                    out.has_near = true; out.best_near = std::move(pi); out.best_near_m = em;
                }
            }
        }
        if (N <= 260 && out.has_valid && vbeam.size() > 1U) {
            Vi nx(N + 1, 0);
            for (int k = 1; k < N; ++k) nx[out.best_valid[k]] = out.best_valid[k + 1];
            int best_d = -1; double best_f = -1e100; std::size_t best_i = 0;
            for (std::size_t i = 0; i < vbeam.size(); ++i) {
                int d = 0;
                for (int k = 1; k < N; ++k) if (nx[vbeam[i].first[k]] != vbeam[i].first[k + 1]) ++d;
                if (d > best_d || (d == best_d && vbeam[i].second.F > best_f)) { best_d = d; best_f = vbeam[i].second.F; best_i = i; }
            }
            if (best_d > 0) {
                out.has_valid2 = true;
                out.best_valid2 = std::move(vbeam[best_i].first);
                out.best_valid2_m = vbeam[best_i].second;
            }
        }
        return out;"""
    assert src.count(old_b_ext) == 1
    src = src.replace(old_b_ext, new_b_ext, 1)

    # 2. Collect valid seeds in solve_impl and run 2 x 2.05s equal-budget when N <= 260
    old_reg = """    auto reg = [&](Vi c, const EvalMetrics& m) {
        if (!has_v || m.F > bm.F) { has_v = true; bpi = std::move(c); bm = m; if (ctx.verify_valid(bpi)) lvp = bpi; }
    };"""
    new_reg = """    std::vector<std::pair<Vi, EvalMetrics>> vpool;
    auto reg = [&](Vi c, const EvalMetrics& m) {
        if (data.N <= 260 && m.cost <= data.B) vpool.push_back({c, m});
        if (!has_v || m.F > bm.F) { has_v = true; bpi = std::move(c); bm = m; if (ctx.verify_valid(bpi)) lvp = bpi; }
    };"""
    assert src.count(old_reg) == 1
    src = src.replace(old_reg, new_reg, 1)

    old_b_use = "        if (bo.has_valid) reg(std::move(bo.best_valid), bo.best_valid_m);"
    new_b_use = (
        "        if (bo.has_valid) reg(std::move(bo.best_valid), bo.best_valid_m);\n"
        "        if (bo.has_valid2) reg(std::move(bo.best_valid2), bo.best_valid2_m);"
    )
    assert src.count(old_b_use) == 1
    src = src.replace(old_b_use, new_b_use, 1)

    old_sa = """            // Phase 2: Direct Single Uninterrupted Deep SA to 4.24s (No Short Tournament)
            if (ctx.elap() < 4.19) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
            }"""
    new_sa = """            // Phase 2: 2-Run Equal-Budget (2 x 2.05s) for N <= 260, Single Deep SA for N > 260
            if (data.N <= 260 && ctx.elap() < 4.14) {
                Vi s1 = bpi, s2 = bpi;
                EvalMetrics m1 = bm, m2 = bm;
                int best_d = 0;
                if (vpool.size() > 1U) {
                    Vi nx(data.N + 1, 0);
                    for (int k = 1; k < data.N; ++k) nx[s1[k]] = s1[k + 1];
                    int max_d = 0;
                    std::vector<int> dists(vpool.size(), 0);
                    for (std::size_t i = 0; i < vpool.size(); ++i) {
                        int d = 0;
                        for (int k = 1; k < data.N; ++k) if (nx[vpool[i].first[k]] != vpool[i].first[k + 1]) ++d;
                        dists[i] = d;
                        if (d > max_d) max_d = d;
                    }
                    int thresh = max(1, (max_d * 75) / 100);
                    double bf2 = -1e100;
                    for (std::size_t i = 0; i < vpool.size(); ++i) {
                        if (dists[i] >= thresh && vpool[i].second.F > bf2) {
                            bf2 = vpool[i].second.F;
                            s2 = vpool[i].first;
                            m2 = vpool[i].second;
                            best_d = dists[i];
                        }
                    }
                }
                double t0 = ctx.elap();
                double half = min(2.05, 0.5 * (4.24 - t0));
                double end1 = t0 + half, end2 = min(4.24, end1 + half);

                Vi c1 = s1, b1 = s1; EvalMetrics cm1 = m1, bm1 = m1;
                ctx.run_sa(c1, cm1, b1, bm1, s1, m1, r, end1, true, 0.42, 0.0045);

                Vi c2 = s2, b2 = s2; EvalMetrics cm2 = m2, bm2 = m2;
                ctx.run_sa(c2, cm2, b2, bm2, s2, m2, r, end2, true, 0.42, 0.0045);

                int win = 1;
                if (bm1.F > bm.F) { bpi = b1; bm = bm1; win = 1; }
                if (bm2.F > bm.F) { bpi = b2; bm = bm2; win = 2; }
                std::fprintf(stderr, "M4_STAT pool=%zu diff=%.1f%% s1F=%.5f s2F=%.5f r1F=%.5f r2F=%.5f win=%d half=%.3f\\n",
                             vpool.size(), 100.0 * double(best_d) / double(max(1, data.N - 1)),
                             m1.F, m2.F, bm1.F, bm2.F, win, half);
            } else if (ctx.elap() < 4.19) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
            }"""
    assert src.count(old_sa) == 1
    src = src.replace(old_sa, new_sa, 1)
    return src


def build_exe(name: str, hpp_text: str) -> Path:
    hpp_path = ANALYSIS / f"v13_m4_{name}.hpp"
    cpp_path = ANALYSIS / f"v13_m4_{name}.cpp"
    exe_path = ANALYSIS / (f"v13_m4_{name}.exe" if os.name == "nt" else f"v13_m4_{name}")
    hpp_path.write_text(hpp_text.replace('#include "input.hpp"', '#include "../../src/input.hpp"'), encoding="utf-8")
    cpp_path.write_text(
        '#include <vector>\n#include "../../src/input.hpp"\n#include "../../src/output.hpp"\n'
        f'#include "{hpp_path.name}"\n'
        'int main() { const ProblemData data = read_input(); write_output(solve(data)); return 0; }\n',
        encoding="utf-8",
    )
    res = subprocess.run(["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", str(cpp_path), "-o", str(exe_path)], capture_output=True, text=True)
    if res.returncode != 0 or res.stderr.strip():
        print(f"[BUILD {name}] rc={res.returncode} stderr={res.stderr}", file=sys.stderr)
        if res.returncode != 0:
            raise SystemExit(1)
    return exe_path


def run_one(exe: Path, inst_path: Path) -> Dict:
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        out_path = Path(tf.name)
    try:
        t0 = time.perf_counter()
        with open(inst_path, "rb") as fin:
            proc = subprocess.Popen([str(exe)], stdin=fin, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            out_b, err_b = proc.communicate(timeout=25.0)
            wall_s = time.perf_counter() - t0
            cpu_s = wall_s
            if os.name == "nt":
                ct, et, kt, ut = FILETIME(), FILETIME(), FILETIME(), FILETIME()
                if ctypes.windll.kernel32.GetProcessTimes(int(proc._handle), ctypes.byref(ct), ctypes.byref(et), ctypes.byref(kt), ctypes.byref(ut)):
                    cpu_s = (((kt.dwHighDateTime << 32) | kt.dwLowDateTime) + ((ut.dwHighDateTime << 32) | ut.dwLowDateTime)) * 1e-7
        out_path.write_bytes(out_b)
        sc = subprocess.run([str(SCORER), str(inst_path), str(out_path)], capture_output=True, text=True)
        pts = float(sc.stdout.strip()) if sc.returncode == 0 else 0.0
        ok = (sc.returncode == 0) and sc.stderr.strip().startswith("VALID")
        return {"ok": ok, "pts": pts, "cpu_s": round(cpu_s, 3), "stderr": err_b.decode("utf-8", errors="replace").strip()}
    finally:
        out_path.unlink(missing_ok=True)


def main() -> None:
    exe_v12 = build_exe("v12", make_m4_hpp(False))
    exe_2r = build_exe("2run", make_m4_hpp(True))
    print("Compiled v12 and 2run cleanly (0 warnings).", flush=True)
    print(f"{'Test':<10} {'N':>3} | {'1x4.24s':>8} {'CPU':>5} | {'2x2.05s':>8} {'CPU':>5} | {'Delta':>8} | Info", flush=True)
    print("-" * 100, flush=True)

    rows = []
    for idx, (tname, nval, tpath) in enumerate(TESTS_N260):
        if idx % 2 == 0:
            r0 = run_one(exe_v12, tpath)
            r1 = run_one(exe_2r, tpath)
        else:
            r1 = run_one(exe_2r, tpath)
            r0 = run_one(exe_v12, tpath)
        assert r0["ok"] and r1["ok"], f"INVALID on {tname}"
        d = r1["pts"] - r0["pts"]
        info = r1["stderr"].replace("M4_STAT ", "")
        rows.append({"test": tname, "N": nval, "v12": r0["pts"], "run2": r1["pts"], "delta": d, "info": info})
        print(f"{tname:<10} {nval:>3} | {r0['pts']:>8.4f} {r0['cpu_s']:>5.2f} | {r1['pts']:>8.4f} {r1['cpu_s']:>5.2f} | {d:>+8.4f} | {info}", flush=True)

    s0 = sum(x["v12"] for x in rows)
    s1 = sum(x["run2"] for x in rows)
    w = sum(1 for x in rows if x["delta"] > 1e-6)
    l = sum(1 for x in rows if x["delta"] < -1e-6)
    print("-" * 100, flush=True)
    print(f"{'SUM':<10} {'':>3} | {s0:>8.4f} {'':>5} | {s1:>8.4f} {'':>5} | {s1-s0:>+8.4f} | {w}W/{len(rows)-w-l}T/{l}L", flush=True)
    (ANALYSIS / "v13_m4_results.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
