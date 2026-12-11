#!/usr/bin/env python3
"""
Full 51-Test 100% 1-Worker Interleaved Pre-Submit Gate & Acceptance Verification for Bundled v13.
- Exports scripts/analysis/v13_bundled_check.cpp via bundle.build_bundled_text("v13", minify=True)
- Checks: size <= 59,600 B, 0 __int128, #ifdef _WIN32 < NOMINMAX < windows.h,
  clean g++ -O2 -std=c++17 -Wall -Wextra (0 error / 0 warning).
- Runs ALL 51 tests strictly sequentially (1 worker):
    * 16 exact_mini (2 samples + 14 mini_tests N=14..16) vs exact_mini.json
    * 2 edge cases (N=1 Q_1=0 M=0, and N=5 M=0)
    * 33 tests (25 STD_25 + 8 STRESS_8) INTERLEAVED head-to-head: v13_bundled vs submit/solution.cpp (v12)
- Measures exact CPU time (GetProcessTimes) and Peak Working Set (MB, GetProcessMemoryInfo).
- Evaluates v13 Technical Gate + Score Gate.
"""

from __future__ import annotations

import ctypes
import json
import os
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import bundle  # type: ignore

SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")
BKS_DB = json.loads((ROOT / "reports" / "oracle" / "bks_db.json").read_text(encoding="utf-8"))["tests"]
EXACT_MINI = json.loads((ROOT / "reports" / "oracle" / "exact_mini.json").read_text(encoding="utf-8"))["tests"]

V12_CPP = ROOT / "submit" / "solution.cpp"
V12_EXE = ROOT / "scripts" / "analysis" / ("v13_gate_v12.exe" if os.name == "nt" else "v13_gate_v12")
OUT_CPP = ROOT / "scripts" / "analysis" / "v13_bundled_check.cpp"
OUT_EXE = ROOT / "scripts" / "analysis" / ("v13_bundled_check.exe" if os.name == "nt" else "v13_bundled_check")
OUT_JSON = ROOT / "scripts" / "analysis" / "bench_v13_bun.json"


class PROCESS_MEMORY_COUNTERS(ctypes.Structure):
    _fields_ = [
        ("cb", ctypes.c_ulong),
        ("PageFaultCount", ctypes.c_ulong),
        ("PeakWorkingSetSize", ctypes.c_size_t),
        ("WorkingSetSize", ctypes.c_size_t),
        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
        ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
        ("PagefileUsage", ctypes.c_size_t),
        ("PeakPagefileUsage", ctypes.c_size_t),
    ]


class FILETIME(ctypes.Structure):
    _fields_ = [("dwLowDateTime", ctypes.c_uint32), ("dwHighDateTime", ctypes.c_uint32)]


def run_one_file(exe: Path, inst_path: Path, name: str, fam: str) -> Dict:
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        out_path = Path(tf.name)
    try:
        t0 = time.perf_counter()
        with open(inst_path, "rb") as fin:
            proc = subprocess.Popen([str(exe)], stdin=fin, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            try:
                out_b, _ = proc.communicate(timeout=25.0)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.communicate()
                return {"file": name, "family": fam, "status": "TLE", "points": 0.0, "cpu_s": 25.0, "wall_s": 25.0, "peak_mb": -1.0}
            wall_s = time.perf_counter() - t0
            peak_mb = -1.0
            cpu_s = wall_s
            if os.name == "nt":
                pmc = PROCESS_MEMORY_COUNTERS()
                pmc.cb = ctypes.sizeof(pmc)
                if ctypes.windll.psapi.GetProcessMemoryInfo(int(proc._handle), ctypes.byref(pmc), pmc.cb):
                    peak_mb = pmc.PeakWorkingSetSize / (1024.0 * 1024.0)
                ct, et, kt, ut = FILETIME(), FILETIME(), FILETIME(), FILETIME()
                if ctypes.windll.kernel32.GetProcessTimes(
                    int(proc._handle), ctypes.byref(ct), ctypes.byref(et), ctypes.byref(kt), ctypes.byref(ut)
                ):
                    k = (kt.dwHighDateTime << 32) | kt.dwLowDateTime
                    u = (ut.dwHighDateTime << 32) | ut.dwLowDateTime
                    cpu_s = (k + u) * 1e-7
        if proc.returncode != 0:
            return {"file": name, "family": fam, "status": "RTE", "points": 0.0, "cpu_s": cpu_s, "wall_s": wall_s, "peak_mb": peak_mb}
        out_path.write_bytes(out_b)
        sc = subprocess.run([str(SCORER), str(inst_path), str(out_path)], capture_output=True, text=True)
        if sc.returncode != 0:
            return {"file": name, "family": fam, "status": "INVALID", "points": 0.0, "cpu_s": cpu_s, "wall_s": wall_s, "peak_mb": peak_mb, "detail": sc.stderr.strip()}
        pts = float(sc.stdout.strip())
        sc_err = sc.stderr.strip()
        ok = sc_err.startswith("VALID")
        return {
            "file": name,
            "family": fam,
            "status": "OK" if ok else "INVALID",
            "points": pts,
            "cpu_s": round(cpu_s, 4),
            "wall_s": round(wall_s, 4),
            "peak_mb": round(peak_mb, 2),
            "detail": sc_err,
        }
    finally:
        out_path.unlink(missing_ok=True)


def main() -> None:
    text = bundle.build_bundled_text(version="v13", minify=True).replace("\r\n", "\n")
    raw = text.encode("utf-8")
    OUT_CPP.write_bytes(raw)
    sz = len(raw)
    pct = 100.0 * sz / 65535.0
    int128_hits = text.count("__int128")
    idx_win = text.find("#ifdef _WIN32")
    idx_nom = text.find("#define NOMINMAX")
    idx_wh = text.find("#include <windows.h>")
    win_order_ok = (0 <= idx_win < idx_nom < idx_wh)

    print("=== STEP 2: BUNDLED v13 STATIC & COMPILE GATE ===", flush=True)
    print(f"Size         : {sz} / 65535 bytes ({pct:.2f}%) | Limit <= 59,600 B: {'PASS' if sz <= 59600 else 'FAIL'}", flush=True)
    print(f"__int128 hits: {int128_hits} | {'PASS' if int128_hits == 0 else 'FAIL'}", flush=True)
    print(f"Win32 order  : #ifdef _WIN32@{idx_win} < NOMINMAX@{idx_nom} < windows.h@{idx_wh} | {'PASS' if win_order_ok else 'FAIL'}", flush=True)

    res = subprocess.run(["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", str(OUT_CPP), "-o", str(OUT_EXE)], capture_output=True, text=True)
    warn_str = res.stderr.strip()
    print(f"Compile v13  : rc={res.returncode} warnings={'NONE' if not warn_str else warn_str}", flush=True)
    if res.returncode != 0:
        raise SystemExit(1)

    res12 = subprocess.run(["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", str(V12_CPP), "-o", str(V12_EXE)], capture_output=True, text=True)
    if res12.returncode != 0:
        sys.stderr.write(f"Compile v12 failed:\n{res12.stderr}\n")
        raise SystemExit(1)
    print(f"Compile v12  : rc={res12.returncode} (reference submit/solution.cpp = {V12_CPP.stat().st_size} B)", flush=True)

    # 1. Exact Mini Suite (16 tests, 1-worker sequential)
    mini_tasks: List[Tuple[Path, str, str]] = [
        (ROOT / "tests" / "samples" / "sample1.in", "sample1.in", "samples"),
        (ROOT / "tests" / "samples" / "sample2.in", "sample2.in", "samples"),
    ]
    mini_manifest = json.loads((ROOT / "scripts" / "oracle" / "mini_tests" / "manifest.json").read_text(encoding="utf-8"))
    for m in mini_manifest:
        mini_tasks.append((ROOT / "scripts" / "oracle" / "mini_tests" / m["file"], m["file"], m["family"]))

    print("\n=== RUNNING 16 EXACT MINI TESTS (1-worker sequential) ===", flush=True)
    mini_res = []
    mini_exact_hits = 0
    for p, nm, fam in mini_tasks:
        r = run_one_file(OUT_EXE, p, nm, fam)
        ex_pts = EXACT_MINI[nm]["points"]
        gap = ex_pts - r["points"]
        is_opt = (r["status"] == "OK") and (abs(gap) <= 1e-6)
        if is_opt:
            mini_exact_hits += 1
        r["exact_points"] = ex_pts
        r["pct_opt"] = 100.0 * r["points"] / ex_pts if ex_pts > 0 else 100.0
        mini_res.append(r)
    print(f"Exact Mini Result: {mini_exact_hits} / 16 Global Optimum | Invalid={sum(1 for r in mini_res if r['status']!='OK')} | MaxCPU={max(r['cpu_s'] for r in mini_res):.3f}s", flush=True)

    # 2. Edge cases (N=1 Q_1=0 M=0, and N=5 M=0)
    edge1_txt = "1 100 100000\n0 10 5 5\n0\n0\n0\n1 1\n"
    edge2_txt = (
        "5 100 1000000\n"
        "10 50 10 5\n20 100 20 5\n30 20 50 5\n40 10 100 5\n50 0 10 5\n"
        "0 50 10 10 10\n10 0 60 10 10\n10 10 0 70 10\n10 10 10 0 80\n90 10 10 10 0\n"
        "0 0.1 0.2 0.2 0.2\n0.2 0 0.1 0.2 0.2\n0.2 0.2 0 0.1 0.2\n0.2 0.2 0.2 0 0.1\n0.05 0.2 0.2 0.2 0\n"
        "0\n1 5\n1 5\n1 5\n1 5\n1 5\n"
    )
    edge_res = []
    for ename, etxt in [("edge_n1_q0_m0.in", edge1_txt), ("edge_n5_m0.in", edge2_txt)]:
        with tempfile.NamedTemporaryFile("w", suffix=".in", delete=False, encoding="ascii") as tf:
            tf.write(etxt)
            ep = Path(tf.name)
        try:
            edge_res.append(run_one_file(OUT_EXE, ep, ename, "edge"))
        finally:
            ep.unlink(missing_ok=True)
    print("Edge Cases:", [(r["file"], r["status"], round(r["points"], 4), r["cpu_s"], r["peak_mb"]) for r in edge_res], flush=True)

    # 3. 33 Standard + Stress Tests (100% 1-worker INTERLEAVED v13 vs v12)
    main_tasks: List[Tuple[Path, str, str]] = []
    gen_manifest = json.loads((ROOT / "tests" / "generated" / "manifest.json").read_text(encoding="utf-8"))
    for m in gen_manifest:
        main_tasks.append((ROOT / "tests" / "generated" / m["file"], m["file"], m["family"]))
    stress_manifest = json.loads((ROOT / "scripts" / "analysis" / "stress_tests" / "manifest.json").read_text(encoding="utf-8"))
    for m in stress_manifest:
        main_tasks.append((ROOT / "scripts" / "analysis" / "stress_tests" / m["file"], m["file"], m["family"]))

    print(f"\n=== RUNNING 33 STANDARD + STRESS TESTS (1-worker INTERLEAVED v13 vs v12) ===", flush=True)
    print(f"{'Test':<30} {'Fam':<12} {'v12':>9} {'v13':>9} {'d_v12':>8} {'BKS':>9} {'%BKS':>7} {'CPU13':>6} {'MB13':>5} {'St':<4}", flush=True)
    print("-" * 108, flush=True)

    main_res = []
    by_fam = defaultdict(list)
    bks_beaten = []
    for idx, (p, nm, fam) in enumerate(main_tasks):
        if idx % 2 == 0:
            r12 = run_one_file(V12_EXE, p, nm, fam)
            r13 = run_one_file(OUT_EXE, p, nm, fam)
        else:
            r13 = run_one_file(OUT_EXE, p, nm, fam)
            r12 = run_one_file(V12_EXE, p, nm, fam)
        v12 = r12["points"]
        bks = BKS_DB[nm]["points"]
        r13["v12_points"] = v12
        r13["v12_cpu_s"] = r12["cpu_s"]
        r13["v12_peak_mb"] = r12["peak_mb"]
        r13["delta_v12"] = r13["points"] - v12
        r13["bks_points"] = bks
        r13["pct_bks"] = 100.0 * r13["points"] / bks if bks > 0 else 100.0
        r13["delta_bks"] = r13["points"] - bks
        main_res.append(r13)
        by_fam[fam].append(r13)
        if r13["delta_bks"] > 1e-6:
            bks_beaten.append((nm, round(r13["points"], 4), round(bks, 4), round(r13["delta_bks"], 4)))
        mark = "*" if r13["delta_bks"] > 1e-6 else ""
        print(
            f"{nm:<30} {fam:<12} {v12:>9.4f} {r13['points']:>9.4f} {r13['delta_v12']:>+8.4f} "
            f"{bks:>9.4f} {r13['pct_bks']:>6.2f}% {r13['cpu_s']:>6.2f} {r13['peak_mb']:>5.1f} {r13['status']:<4}{mark}",
            flush=True,
        )

    fam_order = ["gain", "tight_budget", "risk", "dense_dag", "mixed", "sparse_path", "heavy_tail"]
    print("\n=== PER-FAMILY COMPARISON (1-worker interleaved v13 vs v12 vs BKS) ===", flush=True)
    print(f"{'Family':<14} {'N#':>3} {'v12_Sum':>9} {'v13_Sum':>9} {'Delta':>8} {'BKS_Sum':>9} {'%BKS':>7} {'W/T/L':>9}", flush=True)
    print("-" * 76, flush=True)
    fam_summary = {}
    for fam in fam_order:
        grp = by_fam[fam]
        s12 = sum(x["v12_points"] for x in grp)
        s13 = sum(x["points"] for x in grp)
        sb = sum(x["bks_points"] for x in grp)
        w = sum(1 for x in grp if x["delta_v12"] > 1e-6)
        l = sum(1 for x in grp if x["delta_v12"] < -1e-6)
        t = len(grp) - w - l
        fam_summary[fam] = {"v12_sum": s12, "v13_sum": s13, "delta": s13 - s12, "bks_sum": sb, "pct_bks": 100.0 * s13 / sb, "W": w, "T": t, "L": l}
        print(f"{fam:<14} {len(grp):>3d} {s12:>9.4f} {s13:>9.4f} {s13-s12:>+8.4f} {sb:>9.4f} {100.0*s13/sb:>6.2f}% {f'{w}W/{t}T/{l}L':>9}", flush=True)

    std_grp = [r for r in main_res if r["family"] in ("gain", "tight_budget", "risk", "dense_dag", "mixed")]
    str_grp = [r for r in main_res if r["family"] in ("sparse_path", "heavy_tail")]
    print("-" * 76, flush=True)
    suite_summary = {}
    for lbl, grp in [("STD_25", std_grp), ("STRESS_8", str_grp), ("ALL_33", main_res)]:
        s12 = sum(x["v12_points"] for x in grp)
        s13 = sum(x["points"] for x in grp)
        sb = sum(x["bks_points"] for x in grp)
        w = sum(1 for x in grp if x["delta_v12"] > 1e-6)
        l = sum(1 for x in grp if x["delta_v12"] < -1e-6)
        t = len(grp) - w - l
        suite_summary[lbl] = {"v12_sum": s12, "v13_sum": s13, "delta": s13 - s12, "bks_sum": sb, "pct_bks": 100.0 * s13 / sb, "W": w, "T": t, "L": l}
        print(f"{lbl:<14} {len(grp):>3d} {s12:>9.4f} {s13:>9.4f} {s13-s12:>+8.4f} {sb:>9.4f} {100.0*s13/sb:>6.2f}% {f'{w}W/{t}T/{l}L':>9}", flush=True)

    all51 = mini_res + edge_res + main_res
    inv_cnt = sum(1 for r in all51 if r["status"] != "OK")
    max_cpu = max(r["cpu_s"] for r in all51)
    max_mb = max(r["peak_mb"] for r in all51)
    min_open_fam_delta = min(fam_summary[f]["delta"] for f in ("gain", "tight_budget", "risk", "mixed"))
    dense_delta = fam_summary["dense_dag"]["delta"]

    tech_gates = {
        "size_le_59600": sz <= 59600,
        "zero_int128": int128_hits == 0,
        "win32_order": win_order_ok,
        "zero_warnings": (res.returncode == 0 and not warn_str),
        "zero_invalid_51": inv_cnt == 0,
        "max_cpu_le_473": max_cpu <= 4.73,
        "peak_ws_le_16mb": max_mb <= 16.0,
        "exact_mini_16_16": mini_exact_hits == 16,
    }
    tech_pass = all(tech_gates.values())

    std_ok = (
        (suite_summary["STD_25"]["delta"] >= 0.40 and suite_summary["STD_25"]["W"] >= 15)
        or (suite_summary["STD_25"]["delta"] >= 0.70 and suite_summary["STD_25"]["W"] >= 13)
    ) and (min_open_fam_delta >= -0.10) and (dense_delta >= -0.15)
    str_ok = suite_summary["STRESS_8"]["delta"] >= -0.08
    all_ok = (suite_summary["ALL_33"]["delta"] >= 0.45) and (suite_summary["ALL_33"]["W"] >= 18)
    score_pass = std_ok and str_ok and all_ok
    go_verdict = tech_pass and score_pass

    print("\n=== PRE-SUBMIT ACCEPTANCE GATE (proposal_v13.md) ===", flush=True)
    for k, v in tech_gates.items():
        print(f"  {k:<24}: {'PASS' if v else 'FAIL'}", flush=True)
    print(f"  std25_gate              : {'PASS' if std_ok else 'FAIL'} (STD25={suite_summary['STD_25']['delta']:+.4f} {suite_summary['STD_25']['W']}W, minOpenFam={min_open_fam_delta:+.4f}, dense={dense_delta:+.4f})", flush=True)
    print(f"  stress8_gate            : {'PASS' if str_ok else 'FAIL'} (STR8={suite_summary['STRESS_8']['delta']:+.4f} >= -0.08)", flush=True)
    print(f"  all33_gate              : {'PASS' if all_ok else 'FAIL'} (ALL33={suite_summary['ALL_33']['delta']:+.4f} {suite_summary['ALL_33']['W']}W >= +0.45 & 18W)", flush=True)
    print(f"Max CPU: {max_cpu:.4f}s | Peak WS: {max_mb:.2f} MB | Invalid/51: {inv_cnt} | >BKS hits ({len(bks_beaten)}): {bks_beaten}", flush=True)
    print(f"FINAL VERDICT: {'GO' if go_verdict else 'NO-GO'}", flush=True)

    OUT_JSON.write_text(
        json.dumps(
            {
                "size_bytes": sz,
                "size_pct": round(pct, 2),
                "int128_hits": int128_hits,
                "win_order_ok": win_order_ok,
                "zero_warnings": (res.returncode == 0 and not warn_str),
                "max_cpu": max_cpu,
                "max_mb": max_mb,
                "invalid_51": inv_cnt,
                "mini_exact_hits": mini_exact_hits,
                "tech_gates": tech_gates,
                "score_gates": {"std25": std_ok, "stress8": str_ok, "all33": all_ok},
                "verdict": "GO" if go_verdict else "NO-GO",
                "bks_beaten": bks_beaten,
                "fam_summary": fam_summary,
                "suite_summary": suite_summary,
                "mini": mini_res,
                "edge": edge_res,
                "main": main_res,
            },
            indent=2,
        ),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
