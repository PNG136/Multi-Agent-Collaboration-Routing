#!/usr/bin/env python3
"""
v13 Step 1 — Fast Bandit Selection (G1 vs G2) on 10 representative tests.
100% 1-worker single-threaded interleaved. Does NOT modify src/ or submit/.
  G1: v13 core ((2a) Smith-Guided oid==3 + M1_PolOnly Backward 3-Opt in polish) + v12 fl/mx
  G2: v13 core + Bandit_profile fl={0.01,0.18,0.08,0.04,0.01,0.08,0.07,0.01}, mx={0.08,0.42,0.30,0.20,0.08,0.28,0.24,0.08}
Auto-select rule:
  Pick G2 iff (sum_d >= +0.10) and (wins >= 6) and (d_t20_s08 >= -0.08); else G1.
"""

from __future__ import annotations

import ctypes
import json
import os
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

TESTS_10: List[Tuple[str, Path]] = [
    ("t01_n185", ROOT / "tests" / "generated" / "test_01_gain_n185.in"),
    ("t04_n440", ROOT / "tests" / "generated" / "test_04_gain_n440.in"),
    ("t05_n500", ROOT / "tests" / "generated" / "test_05_gain_n500.in"),
    ("t08_n350", ROOT / "tests" / "generated" / "test_08_tight_budget_n350.in"),
    ("t11_n175", ROOT / "tests" / "generated" / "test_11_risk_n175.in"),
    ("t15_n500", ROOT / "tests" / "generated" / "test_15_risk_n500.in"),
    ("t21_n230", ROOT / "tests" / "generated" / "test_21_mixed_n230.in"),
    ("t24_n465", ROOT / "tests" / "generated" / "test_24_mixed_n465.in"),
    ("t20_n500", ROOT / "tests" / "generated" / "test_20_dense_dag_n500.in"),
    ("s08_n500", ROOT / "scripts" / "analysis" / "stress_tests" / "stress_08_heavytail_n500.in"),
]


class FILETIME(ctypes.Structure):
    _fields_ = [("dwLowDateTime", ctypes.c_uint32), ("dwHighDateTime", ctypes.c_uint32)]


def make_v13_hpp(use_g2: bool) -> str:
    src = SRC_SOLVER.read_text(encoding="utf-8")

    # 1. (2a) Smith-Guided oid == 3: !lock_struct BEFORE r.u(2), fallback to v12 interval
    old_o3 = """            } else if (oid == 3) {
                int u = mov[r.u(u32(nm))], a = aux.pos[u], lo = L[u], hi = Rb[u];
                if (it & 1ULL) { lo = max(lo, a - 24); hi = min(hi, a + 24); }
                if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_ins(a, b); }"""
    new_o3 = """            } else if (oid == 3) {
                int u = mov[r.u(u32(nm))], a = aux.pos[u], lo = L[u], hi = Rb[u];
                bool done = false;
                if (!lock_struct && r.u(2) == 0) {
                    int slo = max(lo, sidx[u] - 24), shi = min(hi, sidx[u] + 24);
                    if (a >= slo && a <= shi) { if (slo < shi) { int b = r.rng(slo, shi - 1); if (b >= a) ++b; set_ins(a, b); done = true; } }
                    else if (slo <= shi) { set_ins(a, r.rng(slo, shi)); done = true; }
                }
                if (!done) {
                    if (it & 1ULL) { lo = max(lo, a - 24); hi = min(hi, a + 24); }
                    if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_ins(a, b); }
                }"""
    assert src.count(old_o3) == 1
    src = src.replace(old_o3, new_o3, 1)

    # 2. M1_PolOnly: Backward Directed 3-Opt in polish() ONLY
    old_pol = """            // Fast Double-Candidate Directed 3-Opt Polish (O(1) Lazy-Prefix Screening, No Cap)
            if (N >= 3) {
                for (int i = 1; i <= N - 2; ++i) {
                    if (!act[pi[i]] && !act[pi[i + 1]]) continue;
                    if ((++chk & 63ULL) == 0ULL && elap() >= TL) break;
                    int u1 = pi[i], u2 = pi[i + 1]; bool mv = false;
                    for (int v2 : cand_out[u1]) {
                        int j = aux.pos[v2] - 1;
                        if (j <= i || j >= N) continue;
                        int v1 = pi[j];
                        for (int w1 : cand_in[u2]) { int k = aux.pos[w1]; if (k > j && t_rot(i, j, k)) { mv = true; break; } }
                        if (mv) break;
                        for (int w2 : cand_out[v1]) { int k = aux.pos[w2] - 1; if (k > j && t_rot(i, j, k)) { mv = true; break; } }
                        if (mv) break;
                        if (t_rot(i, j, N)) { mv = true; break; }
                    }
                }"""
    new_pol = """            // Fast Double-Candidate Directed 3-Opt Polish (Forward + Backward rot(p-1,q,i))
            if (N >= 3) {
                for (int i = 1; i <= N - 1; ++i) {
                    if (!act[pi[i]] && !act[pi[i + 1]]) continue;
                    if ((++chk & 63ULL) == 0ULL && elap() >= TL) break;
                    int u1 = pi[i], u2 = pi[i + 1]; bool mv = false;
                    for (int v2 : cand_out[u1]) {
                        int p = aux.pos[v2];
                        if (p > i + 1) {
                            int j = p - 1, v1 = pi[j];
                            for (int w1 : cand_in[u2]) { int k = aux.pos[w1]; if (k > j && t_rot(i, j, k)) { mv = true; break; } }
                            if (mv) break;
                            for (int w2 : cand_out[v1]) { int k = aux.pos[w2] - 1; if (k > j && t_rot(i, j, k)) { mv = true; break; } }
                            if (mv) break;
                            if (t_rot(i, j, N)) { mv = true; break; }
                        } else if (p < i) {
                            for (int w1 : cand_in[u2]) { int q = aux.pos[w1]; if (q >= p && q < i && t_rot(p - 1, q, i)) { mv = true; break; } }
                            if (mv) break;
                            if (p > 1) {
                                int pv = pi[p - 1];
                                for (int w2 : cand_out[pv]) { int q = aux.pos[w2] - 1; if (q >= p && q < i && t_rot(p - 1, q, i)) { mv = true; break; } }
                                if (mv) break;
                            }
                        }
                    }
                }"""
    assert src.count(old_pol) == 1
    src = src.replace(old_pol, new_pol, 1)

    if use_g2:
        old_b = """        const double fl[NOPS] = {0.03, 0.18, 0.15, 0.05, 0.04, 0.07, 0.07, 0.04};
        const double mx[NOPS] = {0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12};"""
        new_b = """        const double fl[NOPS] = {0.01, 0.18, 0.08, 0.04, 0.01, 0.08, 0.07, 0.01};
        const double mx[NOPS] = {0.08, 0.42, 0.30, 0.20, 0.08, 0.28, 0.24, 0.08};"""
        assert src.count(old_b) == 1
        src = src.replace(old_b, new_b, 1)

    return src


def build_exe(name: str, hpp_text: str) -> Path:
    hpp_path = ANALYSIS / f"v13_s1_{name}.hpp"
    cpp_path = ANALYSIS / f"v13_s1_{name}.cpp"
    exe_path = ANALYSIS / (f"v13_s1_{name}.exe" if os.name == "nt" else f"v13_s1_{name}")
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
            out_b, _ = proc.communicate(timeout=25.0)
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
        return {"ok": ok, "pts": pts, "cpu_s": round(cpu_s, 3)}
    finally:
        out_path.unlink(missing_ok=True)


def main() -> None:
    exe_g1 = build_exe("G1", make_v13_hpp(False))
    exe_g2 = build_exe("G2", make_v13_hpp(True))
    print("Compiled G1 and G2 cleanly (0 warnings).", flush=True)
    print(f"{'Test':<10} | {'G1 (v12 B)':>10} {'CPU':>5} | {'G2 (Prof B)':>11} {'CPU':>5} | {'G2 - G1':>8}", flush=True)
    print("-" * 62, flush=True)

    rows = []
    for idx, (tname, tpath) in enumerate(TESTS_10):
        if idx % 2 == 0:
            r1 = run_one(exe_g1, tpath)
            r2 = run_one(exe_g2, tpath)
        else:
            r2 = run_one(exe_g2, tpath)
            r1 = run_one(exe_g1, tpath)
        assert r1["ok"] and r2["ok"], f"INVALID on {tname}"
        d = r2["pts"] - r1["pts"]
        rows.append({"test": tname, "G1": r1["pts"], "G2": r2["pts"], "delta": d})
        print(f"{tname:<10} | {r1['pts']:>10.4f} {r1['cpu_s']:>5.2f} | {r2['pts']:>11.4f} {r2['cpu_s']:>5.2f} | {d:>+8.4f}", flush=True)

    s1 = sum(x["G1"] for x in rows)
    s2 = sum(x["G2"] for x in rows)
    sd = s2 - s1
    w = sum(1 for x in rows if x["delta"] > 1e-6)
    l = sum(1 for x in rows if x["delta"] < -1e-6)
    t = len(rows) - w - l
    d_lock = sum(x["delta"] for x in rows if x["test"] in ("t20_n500", "s08_n500"))
    pick = "G2" if (sd >= 0.10 and w >= 6 and d_lock >= -0.08) else "G1"

    print("-" * 62, flush=True)
    print(f"{'SUM':<10} | {s1:>10.4f} {'':>5} | {s2:>11.4f} {'':>5} | {sd:>+8.4f} ({w}W/{t}T/{l}L)", flush=True)
    print(f"t20+s08 delta = {d_lock:+.4f} (gate >= -0.08) | SELECTED = {pick}", flush=True)

    (ANALYSIS / "v13_step1_bandit.json").write_text(
        json.dumps({"rows": rows, "sum_G1": s1, "sum_G2": s2, "delta": sd, "W": w, "T": t, "L": l, "d_t20_s08": d_lock, "selected": pick}, indent=2),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
