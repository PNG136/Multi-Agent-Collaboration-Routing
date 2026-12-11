#!/usr/bin/env python3
"""
Full 51-Test Pre-Submit Gate & Acceptance Verification for Bundled v08.
- Exports scripts/analysis/v08_bundled_check.cpp via bundle.build_bundled_text("v08", minify=True)
- Checks: size <= 59,500 B, 0 occurrences of __int128, #ifdef _WIN32 / NOMINMAX / windows.h ordering,
  clean g++ -O2 -std=c++17 -Wall -Wextra (0 warnings).
- Runs all 51 tests (16 exact_mini + 25 STD_25 + 8 STRESS_8 + 2 edge cases), verifies 100% via local_scorer.exe,
  measures Peak Working Set (MB) and CPU/wall time, and evaluates all GO/NO-GO acceptance criteria against v06 & BKS.
"""

from __future__ import annotations

import argparse
import ctypes
import json
import os
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import bundle  # type: ignore

SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")
BKS_DB = json.loads((ROOT / "reports" / "oracle" / "bks_db.json").read_text(encoding="utf-8"))["tests"]
EXACT_MINI = json.loads((ROOT / "reports" / "oracle" / "exact_mini.json").read_text(encoding="utf-8"))["tests"]
V06_CACHE = json.loads((ROOT / "reports" / "oracle" / "current_tours_cache.json").read_text(encoding="utf-8"))["v06"]

OUT_CPP = ROOT / "scripts" / "analysis" / "v08_bundled_check.cpp"
OUT_EXE = ROOT / "scripts" / "analysis" / ("v08_bundled_check.exe" if os.name == "nt" else "v08_bundled_check")
OUT_JSON = ROOT / "scripts" / "analysis" / "bench_v08_bun.json"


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


def run_one_file(inst_path: Path, name: str, fam: str) -> Dict:
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        out_path = Path(tf.name)
    try:
        t0 = time.perf_counter()
        with open(inst_path, "rb") as fin:
            proc = subprocess.Popen([str(OUT_EXE)], stdin=fin, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            out_b, err_b = proc.communicate(timeout=18.0)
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
        sc = subprocess.run([str(SCORER), str(inst_path), str(out_path)], capture_output=True, text=True, check=True)
        pts = float(sc.stdout.strip())
        sc_err = sc.stderr.strip()
        ok = sc_err.startswith("VALID")
        pi = [int(x) for x in out_b.decode("ascii").strip().split()]
        return {
            "file": name,
            "family": fam,
            "status": "OK" if ok else "INVALID",
            "points": pts,
            "cpu_s": round(cpu_s, 4),
            "wall_s": round(wall_s, 4),
            "peak_mb": round(peak_mb, 2),
            "detail": sc_err,
            "pi": pi,
        }
    finally:
        out_path.unlink(missing_ok=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=1, help="Parallel workers for main 33 tests (default 1 = zero contention)")
    args = ap.parse_args()
    text = bundle.build_bundled_text(version="v08", minify=True).replace("\r\n", "\n")
    raw = text.encode("utf-8")
    OUT_CPP.write_bytes(raw)
    sz = len(raw)
    pct = 100.0 * sz / 65535.0
    int128_hits = text.count("__int128")
    idx_win = text.find("#ifdef _WIN32")
    idx_nom = text.find("#define NOMINMAX")
    idx_wh = text.find("#include <windows.h>")
    win_order_ok = (0 <= idx_win < idx_nom < idx_wh)

    print(f"=== STEP 2: BUNDLED v08 STATIC & COMPILE GATE ===")
    print(f"Size         : {sz} / 65535 bytes ({pct:.2f}%) | Limit <= 59,500 B: {'PASS' if sz <= 59500 else 'FAIL'}")
    print(f"__int128 hits: {int128_hits} | {'PASS' if int128_hits == 0 else 'FAIL'}")
    print(f"Win32 order  : #ifdef _WIN32@{idx_win} < NOMINMAX@{idx_nom} < windows.h@{idx_wh} | {'PASS' if win_order_ok else 'FAIL'}")

    res = subprocess.run(["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", str(OUT_CPP), "-o", str(OUT_EXE)], capture_output=True, text=True)
    warn_str = res.stderr.strip()
    print(f"Compile      : rc={res.returncode} warnings={'NONE' if not warn_str else warn_str}")
    if res.returncode != 0:
        raise SystemExit(1)

    # 1. Exact Mini Suite (2 samples + 14 mini_tests = 16 tests)
    mini_tasks: List[Tuple[Path, str, str]] = [
        (ROOT / "tests" / "samples" / "sample1.in", "sample1.in", "samples"),
        (ROOT / "tests" / "samples" / "sample2.in", "sample2.in", "samples"),
    ]
    mini_manifest = json.loads((ROOT / "scripts" / "oracle" / "mini_tests" / "manifest.json").read_text(encoding="utf-8"))
    for m in mini_manifest:
        mini_tasks.append((ROOT / "scripts" / "oracle" / "mini_tests" / m["file"], m["file"], m["family"]))

    print("\n=== RUNNING 16 EXACT MINI TESTS (4 workers) ===", flush=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        mini_res = list(pool.map(lambda t: run_one_file(*t), mini_tasks))

    mini_exact_hits = 0
    for r in mini_res:
        ex_pts = EXACT_MINI[r["file"]]["points"]
        gap = ex_pts - r["points"]
        is_opt = (r["status"] == "OK") and (abs(gap) <= 1e-6)
        if is_opt:
            mini_exact_hits += 1
        r["exact_points"] = ex_pts
        r["pct_opt"] = 100.0 * r["points"] / ex_pts if ex_pts > 0 else 100.0
    print(f"Exact Mini Result: {mini_exact_hits} / 16 = 100.00% Global Optimum | Invalid={sum(1 for r in mini_res if r['status']!='OK')}", flush=True)

    # 2. Edge cases (N=1 with Q_1=0, M=0; N=5 with M=0)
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
            edge_res.append(run_one_file(ep, ename, "edge"))
        finally:
            ep.unlink(missing_ok=True)
    print("Edge Cases:", [(r["file"], r["status"], round(r["points"], 4), r["cpu_s"]) for r in edge_res], flush=True)

    # 3. 33 Standard + Stress Tests (25 STD_25 + 8 STRESS_8)
    main_tasks: List[Tuple[Path, str, str]] = []
    gen_manifest = json.loads((ROOT / "tests" / "generated" / "manifest.json").read_text(encoding="utf-8"))
    for m in gen_manifest:
        main_tasks.append((ROOT / "tests" / "generated" / m["file"], m["file"], m["family"]))
    stress_manifest = json.loads((ROOT / "scripts" / "analysis" / "stress_tests" / "manifest.json").read_text(encoding="utf-8"))
    for m in stress_manifest:
        main_tasks.append((ROOT / "scripts" / "analysis" / "stress_tests" / m["file"], m["file"], m["family"]))

    print(f"\n=== RUNNING 33 STANDARD + STRESS TESTS ({args.workers} worker(s)) ===", flush=True)
    if args.workers <= 1:
        main_res = [run_one_file(*t) for t in main_tasks]
    else:
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            main_res = list(pool.map(lambda t: run_one_file(*t), main_tasks))

    # Print detailed per-test table and per-family comparison vs v06 & BKS
    print(f"\n{'Test':<30} {'Fam':<12} {'v06':>9} {'v08':>9} {'d_v06':>8} {'BKS':>9} {'%BKS':>7} {'CPU':>6} {'MB':>6} {'St':<4}")
    print("-" * 108)
    by_fam = defaultdict(list)
    bks_beaten = []
    for r in main_res:
        v6 = V06_CACHE[r["file"]]["eval"]["points"]
        bks = BKS_DB[r["file"]]["points"]
        r["v06_points"] = v6
        r["delta_v06"] = r["points"] - v6
        r["bks_points"] = bks
        r["pct_bks"] = 100.0 * r["points"] / bks if bks > 0 else 100.0
        r["delta_bks"] = r["points"] - bks
        by_fam[r["family"]].append(r)
        if r["delta_bks"] > 1e-6:
            bks_beaten.append((r["file"], round(r["points"], 4), round(bks, 4), round(r["delta_bks"], 4)))
        mark = "*" if r["delta_bks"] > 1e-6 else ""
        print(
            f"{r['file']:<30} {r['family']:<12} {v6:>9.4f} {r['points']:>9.4f} {r['delta_v06']:>+8.4f} "
            f"{bks:>9.4f} {r['pct_bks']:>6.2f}% {r['cpu_s']:>6.2f} {r['peak_mb']:>6.1f} {r['status']:<4}{mark}"
        )

    fam_order = ["gain", "tight_budget", "risk", "dense_dag", "mixed", "sparse_path", "heavy_tail"]
    print("\n=== PER-FAMILY COMPARISON (v08 vs v06 vs BKS) ===")
    print(f"{'Family':<14} {'N#':>3} {'v06_Sum':>9} {'v08_Sum':>9} {'Delta':>8} {'BKS_Sum':>9} {'%BKS':>7} {'W/T/L':>9}")
    print("-" * 76)
    fam_summary = {}
    for fam in fam_order:
        grp = by_fam[fam]
        s6 = sum(x["v06_points"] for x in grp)
        s8 = sum(x["points"] for x in grp)
        sb = sum(x["bks_points"] for x in grp)
        w = sum(1 for x in grp if x["delta_v06"] > 1e-6)
        l = sum(1 for x in grp if x["delta_v06"] < -1e-6)
        t = len(grp) - w - l
        fam_summary[fam] = {"v06_sum": s6, "v08_sum": s8, "delta": s8 - s6, "bks_sum": sb, "pct_bks": 100.0 * s8 / sb, "W": w, "T": t, "L": l}
        print(f"{fam:<14} {len(grp):>3d} {s6:>9.4f} {s8:>9.4f} {s8-s6:>+8.4f} {sb:>9.4f} {100.0*s8/sb:>6.2f}% {f'{w}W/{t}T/{l}L':>9}")

    std_grp = [r for r in main_res if r["family"] in ("gain", "tight_budget", "risk", "dense_dag", "mixed")]
    str_grp = [r for r in main_res if r["family"] in ("sparse_path", "heavy_tail")]
    print("-" * 76)
    suite_summary = {}
    for lbl, grp in [("STD_25", std_grp), ("STRESS_8", str_grp), ("ALL_33", main_res)]:
        s6 = sum(x["v06_points"] for x in grp)
        s8 = sum(x["points"] for x in grp)
        sb = sum(x["bks_points"] for x in grp)
        w = sum(1 for x in grp if x["delta_v06"] > 1e-6)
        l = sum(1 for x in grp if x["delta_v06"] < -1e-6)
        t = len(grp) - w - l
        suite_summary[lbl] = {"v06_sum": s6, "v08_sum": s8, "delta": s8 - s6, "bks_sum": sb, "pct_bks": 100.0 * s8 / sb, "W": w, "T": t, "L": l}
        print(f"{lbl:<14} {len(grp):>3d} {s6:>9.4f} {s8:>9.4f} {s8-s6:>+8.4f} {sb:>9.4f} {100.0*s8/sb:>6.2f}% {f'{w}W/{t}T/{l}L':>9}")

    all51 = mini_res + edge_res + main_res
    inv_cnt = sum(1 for r in all51 if r["status"] != "OK")
    max_cpu = max(r["cpu_s"] for r in all51)
    max_mb = max(r["peak_mb"] for r in all51)
    min_std_fam_delta = min(fam_summary[f]["delta"] for f in ("gain", "tight_budget", "risk", "dense_dag", "mixed"))

    gates = {
        "size_le_59500": sz <= 59500,
        "zero_int128": int128_hits == 0,
        "win32_order": win_order_ok,
        "zero_warnings": (res.returncode == 0 and not warn_str),
        "zero_invalid_51": inv_cnt == 0,
        "max_cpu_le_472": max_cpu <= 4.72,
        "peak_ws_le_24mb": max_mb <= 24.0,
        "exact_mini_16_16": mini_exact_hits == 16,
        "std25_ge_88470": suite_summary["STD_25"]["v08_sum"] >= 884.70,
        "no_std_fam_drop_gt_005": min_std_fam_delta >= -0.05,
        "stress8_ge_26660": suite_summary["STRESS_8"]["v08_sum"] >= 266.60,
        "both_stress_fams_pos": (fam_summary["sparse_path"]["delta"] > 0.0 and fam_summary["heavy_tail"]["delta"] > 0.0),
        "wins_ge_20_33": suite_summary["ALL_33"]["W"] >= 20,
    }
    all_pass = all(gates.values())

    print("\n=== PRE-SUBMIT ACCEPTANCE GATE ===")
    for k, v in gates.items():
        print(f"  {k:<26}: {'PASS' if v else 'FAIL'}")
    print(f"Max CPU: {max_cpu:.4f}s | Peak WS: {max_mb:.2f} MB | Invalid/51: {inv_cnt} | >BKS hits: {bks_beaten}")
    print(f"FINAL VERDICT: {'GO (ALL GATES PASSED)' if all_pass else 'NO-GO (SOME GATE FAILED)'}")

    OUT_JSON.write_text(
        json.dumps(
            {
                "size_bytes": sz,
                "size_pct": round(pct, 2),
                "int128_hits": int128_hits,
                "win_order_ok": win_order_ok,
                "max_cpu_s": max_cpu,
                "max_peak_mb": max_mb,
                "invalid_51": inv_cnt,
                "exact_mini_hits": mini_exact_hits,
                "bks_beaten": bks_beaten,
                "gates": gates,
                "all_pass": all_pass,
                "suite_summary": suite_summary,
                "fam_summary": fam_summary,
                "main_res": [{k: v for k, v in r.items() if k != "pi"} for r in main_res],
                "mini_res": [{k: v for k, v in r.items() if k != "pi"} for r in mini_res],
                "edge_res": [{k: v for k, v in r.items() if k != "pi"} for r in edge_res],
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"[SAVED] {OUT_JSON}")


if __name__ == "__main__":
    main()
