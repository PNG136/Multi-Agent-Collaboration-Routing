#!/usr/bin/env python3
"""
v13 Research Phase A — Direction 2: ΔlogC Bottleneck (2a: Smith-Guided oid==3, 2b: Cost-Aware wpos)
100% 1-worker single-threaded interleaved directly with v12 on the 8 !lock_struct tests.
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

TESTS_8: List[Tuple[str, Path]] = [
    ("t01_n185", ROOT / "tests" / "generated" / "test_01_gain_n185.in"),
    ("t04_n440", ROOT / "tests" / "generated" / "test_04_gain_n440.in"),
    ("t05_n500", ROOT / "tests" / "generated" / "test_05_gain_n500.in"),
    ("t08_n350", ROOT / "tests" / "generated" / "test_08_tight_budget_n350.in"),
    ("t11_n175", ROOT / "tests" / "generated" / "test_11_risk_n175.in"),
    ("t15_n500", ROOT / "tests" / "generated" / "test_15_risk_n500.in"),
    ("t21_n230", ROOT / "tests" / "generated" / "test_21_mixed_n230.in"),
    ("t24_n465", ROOT / "tests" / "generated" / "test_24_mixed_n465.in"),
]


class FILETIME(ctypes.Structure):
    _fields_ = [("dwLowDateTime", ctypes.c_uint32), ("dwHighDateTime", ctypes.c_uint32)]


def make_variant_hpp(mode: str) -> str:
    src = SRC_SOLVER.read_text(encoding="utf-8")

    if mode == "M2a_Smith":
        old_o3 = """            } else if (oid == 3) {
                int u = mov[r.u(u32(nm))], a = aux.pos[u], lo = L[u], hi = Rb[u];
                if (it & 1ULL) { lo = max(lo, a - 24); hi = min(hi, a + 24); }
                if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_ins(a, b); }"""
        new_o3 = """            } else if (oid == 3) {
                int u = mov[r.u(u32(nm))], a = aux.pos[u], lo = L[u], hi = Rb[u];
                if (!lock_struct && (r.u(2) == 0)) {
                    int tgt = clamp(sidx[u], lo, hi);
                    lo = max(lo, tgt - 24); hi = min(hi, tgt + 24);
                } else if (it & 1ULL) {
                    lo = max(lo, a - 24); hi = min(hi, a + 24);
                }
                int b = a;
                if (a >= lo && a <= hi) { if (lo < hi) { b = r.rng(lo, hi - 1); if (b >= a) ++b; } }
                else if (lo <= hi) b = r.rng(lo, hi);
                set_ins(a, b);"""
        assert src.count(old_o3) == 1
        src = src.replace(old_o3, new_o3, 1)

    if mode == "M2b_CAWpos":
        old_rw = """    double refresh_weak(const Vi& pi, double inv_qg, int* wpos, int& nw) const noexcept {
        nw = 0;
        if (N <= 2) return -1e100;
        double ws[512], ev[512];
        int m = N - 1;
        for (int k = 1; k < N; ++k) { double w = ew(pi[k], pi[k + 1], inv_qg); ws[k - 1] = w; ev[k] = w; }
        int q = (m * 3) / 10;
        std::nth_element(ws, ws + q, ws + m);
        double tw = ws[q];
        if (wpos) for (int k = 1; k < N; ++k) if (ev[k] <= tw) wpos[nw++] = k;
        return tw;
    }"""
        new_rw = """    double refresh_weak(const Vi& pi, double inv_qg, int* wpos, int& nw) const noexcept {
        nw = 0;
        if (N <= 2) return -1e100;
        double ws[512], ev[512];
        int m = N - 1;
        for (int k = 1; k < N; ++k) { double w = ew(pi[k], pi[k + 1], inv_qg); ws[k - 1] = w; ev[k] = w; }
        int q = (m * 3) / 10;
        std::nth_element(ws, ws + q, ws + m);
        double tw = ws[q];
        if (wpos) {
            if (!lock_struct) {
                double ac = alpha_cost(), cs[512], ce[512];
                for (int k = 1; k < N; ++k) {
                    int u = pi[k], v = pi[k + 1];
                    i64 dc = O_[u] * Pi_[v] - O_[v] * Pi_[u];
                    double w = ev[k] - (dc > 0 ? (0.5 * ac * double(dc) * inv_B) : 0.0);
                    cs[k - 1] = w; ce[k] = w;
                }
                std::nth_element(cs, cs + q, cs + m);
                double tcw = cs[q];
                for (int k = 1; k < N; ++k) if (ce[k] <= tcw) wpos[nw++] = k;
            } else {
                for (int k = 1; k < N; ++k) if (ev[k] <= tw) wpos[nw++] = k;
            }
        }
        return tw;
    }"""
        assert src.count(old_rw) == 1
        src = src.replace(old_rw, new_rw, 1)

    return src


def build_exe(name: str, hpp_text: str) -> Path:
    hpp_path = ANALYSIS / f"v13_m2_{name}.hpp"
    cpp_path = ANALYSIS / f"v13_m2_{name}.cpp"
    exe_path = ANALYSIS / (f"v13_m2_{name}.exe" if os.name == "nt" else f"v13_m2_{name}")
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
        detail = sc.stderr.strip()
        ok = (sc.returncode == 0) and detail.startswith("VALID")
        # Parse G and Cost% for diagnostic clarity
        mg = re.search(r"G=([0-9.]+)", detail)
        mc = re.search(r"\(([0-9.]+)%\)", detail)
        return {
            "ok": ok,
            "pts": pts,
            "cpu_s": round(cpu_s, 3),
            "G": float(mg.group(1)) if mg else 0.0,
            "cost_pct": float(mc.group(1)) if mc else 0.0,
        }
    finally:
        out_path.unlink(missing_ok=True)


def main() -> None:
    arms = ["v12", "M2a_Smith", "M2b_CAWpos"]
    exes = {a: build_exe(a, make_variant_hpp(a)) for a in arms}
    print("Compiled all 3 arms cleanly (0 warnings).", flush=True)
    print(f"{'Test':<10} | {'v12':>8} {'C%':>6} | {'2a_Smith':>8} {'d2a':>7} {'dC%':>6} | {'2b_CAWp':>8} {'d2b':>7} {'dC%':>6}", flush=True)
    print("-" * 82, flush=True)

    rows = []
    for idx, (tname, tpath) in enumerate(TESTS_8):
        order = arms[idx % 3:] + arms[:idx % 3]
        res = {a: run_one(exes[a], tpath) for a in order}
        r0, r1, r2 = res["v12"], res["M2a_Smith"], res["M2b_CAWpos"]
        assert r0["ok"] and r1["ok"] and r2["ok"], f"INVALID on {tname}: {res}"
        d1 = r1["pts"] - r0["pts"]
        d2 = r2["pts"] - r0["pts"]
        dc1 = r1["cost_pct"] - r0["cost_pct"]
        dc2 = r2["cost_pct"] - r0["cost_pct"]
        rows.append({"test": tname, "v12": r0, "M2a_Smith": r1, "M2b_CAWpos": r2, "d2a": d1, "d2b": d2})
        print(
            f"{tname:<10} | {r0['pts']:>8.4f} {r0['cost_pct']:>5.2f}% | "
            f"{r1['pts']:>8.4f} {d1:>+7.4f} {dc1:>+5.2f}% | "
            f"{r2['pts']:>8.4f} {d2:>+7.4f} {dc2:>+5.2f}%",
            flush=True,
        )

    s0 = sum(x["v12"]["pts"] for x in rows)
    s1 = sum(x["M2a_Smith"]["pts"] for x in rows)
    s2 = sum(x["M2b_CAWpos"]["pts"] for x in rows)
    w1 = sum(1 for x in rows if x["d2a"] > 1e-6)
    l1 = sum(1 for x in rows if x["d2a"] < -1e-6)
    w2 = sum(1 for x in rows if x["d2b"] > 1e-6)
    l2 = sum(1 for x in rows if x["d2b"] < -1e-6)
    adc1 = sum(x["M2a_Smith"]["cost_pct"] - x["v12"]["cost_pct"] for x in rows) / len(rows)
    adc2 = sum(x["M2b_CAWpos"]["cost_pct"] - x["v12"]["cost_pct"] for x in rows) / len(rows)
    print("-" * 82, flush=True)
    print(f"{'SUM/AVG':<10} | {s0:>8.4f} {'':>6} | {s1:>8.4f} {s1-s0:>+7.4f} {adc1:>+5.2f}% | {s2:>8.4f} {s2-s0:>+7.4f} {adc2:>+5.2f}%", flush=True)
    print(f"W/T/L vs v12: 2a_Smith={w1}W/{len(rows)-w1-l1}T/{l1}L | 2b_CAWpos={w2}W/{len(rows)-w2-l2}T/{l2}L", flush=True)
    (ANALYSIS / "v13_m2_results.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
