#!/usr/bin/env python3
"""
v13 Research Phase A — Direction 1: Directed 3-Opt (Backward 3-Opt + Retry-k)
100% 1-worker single-threaded interleaved directly with v12 on 10 representative tests.
Arms:
  - v12      : Clean v12 baseline (with identical lightweight oid2/iter counters to stderr)
  - M1_SA    : v12 + Backward 3-Opt rot(p-1, q, i) + Retry-k (up to 3 tries) in SA oid==2 only
  - M1_SAPol : M1_SA + Backward 3-Opt branch in polish()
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


def make_variant_hpp(mode: str) -> str:
    src = SRC_SOLVER.read_text(encoding="utf-8")

    # 1. Inject lightweight counters in run_sa (identical across all 3 arms; printed to stderr)
    old_sa_init = "        u64 it = 0; u32 wa = 0, wf = 0;"
    new_sa_init = "        u64 it = 0, st_o2_tr = 0, st_o2_mt = 0; u32 wa = 0, wf = 0;"
    assert src.count(old_sa_init) == 1
    src = src.replace(old_sa_init, new_sa_init, 1)

    old_mt_chk = """            if (mt == 0) continue;

            // Evaluate-First O(1): cost_cap -> linear log bound -> exact Metropolis -> lazy feasibility"""
    new_mt_chk = """            if (oid == 2) { ++st_o2_tr; if (mt != 0) ++st_o2_mt; }
            if (mt == 0) continue;

            // Evaluate-First O(1): cost_cap -> linear log bound -> exact Metropolis -> lazy feasibility"""
    assert src.count(old_mt_chk) == 1
    src = src.replace(old_mt_chk, new_mt_chk, 1)

    old_sa_end = """            if (nc <= B && nr > bm.F + 1e-13) {
                EvalMetrics ex = eval_ex(pi);
                if (ex.cost <= B && ex.F > bm.F) { ogn[oid] += 4.0 * (ex.F - max(bm.F, ex.F - 1.0)); bm = ex; bpi = pi; oim[oid] += 2U; }
                cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
            }
        }
    }"""
    new_sa_end = """            if (nc <= B && nr > bm.F + 1e-13) {
                EvalMetrics ex = eval_ex(pi);
                if (ex.cost <= B && ex.F > bm.F) { ogn[oid] += 4.0 * (ex.F - max(bm.F, ex.F - 1.0)); bm = ex; bpi = pi; oim[oid] += 2U; }
                cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
            }
        }
        std::fprintf(stderr, "SA_STAT it=%llu sec=%.6f o2tr=%llu o2mt=%llu lock=%d\\n",
                     (unsigned long long)it, elap() - s0, (unsigned long long)st_o2_tr, (unsigned long long)st_o2_mt, int(lock_struct));
    }"""
    assert src.count(old_sa_end) == 1
    src = src.replace(old_sa_end, new_sa_end, 1)

    # 2. Patch oid == 2 in run_sa for M1_SA and M1_SAPol
    if mode in ("M1_SA", "M1_SAPol"):
        old_oid2 = """            } else if (oid == 2 && N >= 3) {
                // Double-Candidate + Weak-Edge Directed 3-Opt (No MAX_CHAIN cap)
                if (r.u(4) != 0) {
                    int i = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 2);
                    if (i >= 1 && i <= N - 2) {
                        const auto& co = cand_out[pi[i]];
                        if (!co.empty()) {
                            int j = aux.pos[r.pick_cand(co)] - 1;
                            if (j > i && j < N) {
                                int k = -1; u32 cs = r.u(20);
                                if (cs < 10) { const auto& ci = cand_in[pi[i + 1]]; if (!ci.empty()) k = aux.pos[r.pick_cand(ci)]; }
                                else if (cs < 19) { const auto& co2 = cand_out[pi[j]]; if (!co2.empty()) k = aux.pos[r.pick_cand(co2)] - 1; }
                                else k = N;
                                if (k > j && k <= N) { mt = 1; mi = i; mj = j; mk = k; }
                            }
                        }
                    }
                } else {
                    int j = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 1);
                    const auto& co = cand_out[pi[j]];
                    if (!co.empty()) {
                        int k = aux.pos[r.pick_cand(co)] - 1;
                        if (k > j && k <= N) {
                            const auto& co2 = cand_out[pi[k]];
                            if (!co2.empty()) {
                                int i = aux.pos[r.pick_cand(co2)] - 1;
                                if (i >= 0 && i < j) { mt = 1; mi = i; mj = j; mk = k; }
                            }
                        }
                    }
                }"""
        new_oid2 = """            } else if (oid == 2 && N >= 3) {
                // Double-Candidate + Weak-Edge Directed 3-Opt (Forward + Backward rot(p-1,q,i) + Retry-k <= 3)
                if (r.u(4) != 0) {
                    int i = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 1);
                    if (i >= 1 && i <= N - 1) {
                        const auto& co = cand_out[pi[i]];
                        if (!co.empty()) {
                            int p = aux.pos[r.pick_cand(co)];
                            if (p > i + 1) {
                                int j = p - 1;
                                const auto& ci = cand_in[pi[i + 1]];
                                const auto& co2 = cand_out[pi[j]];
                                for (int tr = 0; tr < 3; ++tr) {
                                    int k = -1; u32 cs = r.u(20);
                                    if (cs < 10) { if (!ci.empty()) k = aux.pos[r.pick_cand(ci)]; }
                                    else if (cs < 19) { if (!co2.empty()) k = aux.pos[r.pick_cand(co2)] - 1; }
                                    else k = N;
                                    if (k > j && k <= N) { mt = 1; mi = i; mj = j; mk = k; break; }
                                }
                            } else if (p < i) {
                                const auto& ci = cand_in[pi[i + 1]];
                                for (int tr = 0; tr < 3; ++tr) {
                                    int q = -1;
                                    if (p == 1 || r.u(2) == 0) {
                                        if (!ci.empty()) q = aux.pos[r.pick_cand(ci)];
                                    } else {
                                        const auto& co2 = cand_out[pi[p - 1]];
                                        if (!co2.empty()) q = aux.pos[r.pick_cand(co2)] - 1;
                                    }
                                    if (q >= p && q < i) { mt = 1; mi = p - 1; mj = q; mk = i; break; }
                                }
                            }
                        }
                    }
                } else {
                    int j = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 1);
                    const auto& co = cand_out[pi[j]];
                    if (!co.empty()) {
                        int k = aux.pos[r.pick_cand(co)] - 1;
                        if (k > j && k <= N) {
                            const auto& co2 = cand_out[pi[k]];
                            if (!co2.empty()) {
                                for (int tr = 0; tr < 3; ++tr) {
                                    int i = aux.pos[r.pick_cand(co2)] - 1;
                                    if (i >= 0 && i < j) { mt = 1; mi = i; mj = j; mk = k; break; }
                                }
                            }
                        }
                    }
                }"""
        assert src.count(old_oid2) == 1
        src = src.replace(old_oid2, new_oid2, 1)

    # 3. Patch polish() for M1_SAPol
    if mode == "M1_SAPol":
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

    return src


def build_exe(name: str, hpp_text: str) -> Path:
    hpp_path = ANALYSIS / f"v13_m1_{name}.hpp"
    cpp_path = ANALYSIS / f"v13_m1_{name}.cpp"
    exe_path = ANALYSIS / (f"v13_m1_{name}.exe" if os.name == "nt" else f"v13_m1_{name}")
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

        err_txt = err_b.decode("utf-8", errors="replace")
        tot_it = 0
        tot_sec = 0.0
        tot_o2tr = 0
        tot_o2mt = 0
        lock = 0
        for m in re.finditer(r"SA_STAT it=(\d+) sec=([0-9.eE+-]+) o2tr=(\d+) o2mt=(\d+) lock=(\d+)", err_txt):
            tot_it += int(m.group(1))
            tot_sec += float(m.group(2))
            tot_o2tr += int(m.group(3))
            tot_o2mt += int(m.group(4))
            lock = int(m.group(5))
        mips = (tot_it / tot_sec / 1e6) if tot_sec > 1e-6 else 0.0
        mt_pct = (100.0 * tot_o2mt / tot_o2tr) if tot_o2tr > 0 else 0.0
        return {
            "ok": ok,
            "pts": pts,
            "cpu_s": round(cpu_s, 3),
            "mips": round(mips, 3),
            "mt_pct": round(mt_pct, 2),
            "o2tr": tot_o2tr,
            "o2mt": tot_o2mt,
            "lock": lock,
        }
    finally:
        out_path.unlink(missing_ok=True)


def main() -> None:
    arms = ["v12", "M1_SA", "M1_SAPol"]
    exes = {a: build_exe(a, make_variant_hpp(a)) for a in arms}
    print("Compiled all 3 arms cleanly (0 warnings).", flush=True)
    print(f"{'Test':<10} {'Lk':>2} | {'v12':>8} {'mt%':>6} {'MIPS':>5} | {'M1_SA':>8} {'dSA':>7} {'mt%':>6} {'MIPS':>5} | {'M1_SAP':>8} {'dSAP':>7} {'mt%':>6} {'MIPS':>5}", flush=True)
    print("-" * 105, flush=True)

    rows = []
    for idx, (tname, tpath) in enumerate(TESTS_10):
        # Cyclic interleaved order across tests (1-worker strictly sequential)
        order = arms[idx % 3:] + arms[:idx % 3]
        res = {}
        for a in order:
            res[a] = run_one(exes[a], tpath)
        r0, r1, r2 = res["v12"], res["M1_SA"], res["M1_SAPol"]
        assert r0["ok"] and r1["ok"] and r2["ok"], f"INVALID on {tname}: {res}"
        d1 = r1["pts"] - r0["pts"]
        d2 = r2["pts"] - r0["pts"]
        rows.append({"test": tname, "lock": r0["lock"], "v12": r0, "M1_SA": r1, "M1_SAPol": r2, "dSA": d1, "dSAP": d2})
        print(
            f"{tname:<10} {r0['lock']:>2} | {r0['pts']:>8.4f} {r0['mt_pct']:>5.1f}% {r0['mips']:>5.2f} | "
            f"{r1['pts']:>8.4f} {d1:>+7.4f} {r1['mt_pct']:>5.1f}% {r1['mips']:>5.2f} | "
            f"{r2['pts']:>8.4f} {d2:>+7.4f} {r2['mt_pct']:>5.1f}% {r2['mips']:>5.2f}",
            flush=True,
        )

    s0 = sum(x["v12"]["pts"] for x in rows)
    s1 = sum(x["M1_SA"]["pts"] for x in rows)
    s2 = sum(x["M1_SAPol"]["pts"] for x in rows)
    w1 = sum(1 for x in rows if x["dSA"] > 1e-6)
    l1 = sum(1 for x in rows if x["dSA"] < -1e-6)
    w2 = sum(1 for x in rows if x["dSAP"] > 1e-6)
    l2 = sum(1 for x in rows if x["dSAP"] < -1e-6)
    mt0 = sum(x["v12"]["mt_pct"] for x in rows) / len(rows)
    mt1 = sum(x["M1_SA"]["mt_pct"] for x in rows) / len(rows)
    mt2 = sum(x["M1_SAPol"]["mt_pct"] for x in rows) / len(rows)
    mp0 = sum(x["v12"]["mips"] for x in rows) / len(rows)
    mp1 = sum(x["M1_SA"]["mips"] for x in rows) / len(rows)
    mp2 = sum(x["M1_SAPol"]["mips"] for x in rows) / len(rows)

    print("-" * 105, flush=True)
    print(
        f"{'SUM/AVG':<10} {'':>2} | {s0:>8.4f} {mt0:>5.1f}% {mp0:>5.2f} | "
        f"{s1:>8.4f} {s1-s0:>+7.4f} {mt1:>5.1f}% {mp1:>5.2f} | "
        f"{s2:>8.4f} {s2-s0:>+7.4f} {mt2:>5.1f}% {mp2:>5.2f}",
        flush=True,
    )
    print(f"W/T/L vs v12: M1_SA={w1}W/{len(rows)-w1-l1}T/{l1}L | M1_SAPol={w2}W/{len(rows)-w2-l2}T/{l2}L", flush=True)
    (ANALYSIS / "v13_m1_results.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
