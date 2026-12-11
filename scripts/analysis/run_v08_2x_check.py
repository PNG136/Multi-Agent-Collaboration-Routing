#!/usr/bin/env python3
"""Focused Branch-2A check: 2xSA + Common-Cut Crossover vs 1xSA_Beam384 (on Lever 1 base) + test_04_gain guard + Peak RAM."""

from __future__ import annotations

import ctypes
import json
import os
import re
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List

ROOT = Path(__file__).resolve().parent.parent.parent
HARNESS = ROOT / "scripts" / "analysis" / ("probe_v08_harness.exe" if os.name == "nt" else "probe_v08_harness")
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")
BKS = json.loads((ROOT / "reports" / "oracle" / "bks_db.json").read_text(encoding="utf-8"))["tests"]

STATS_RE = re.compile(
    r"STATS iters=(\d+) sa_sec=([0-9.]+) mips=([0-9.]+) logs=(\d+) exps=(\d+) "
    r"beam_pts=([0-9.]+) beam_ms=([0-9.]+) xwins=(\d+) xgain=([-0-9.]+)"
)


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


def run_one(test_name: str, extra_args: List[str]) -> Dict:
    rec = BKS[test_name]
    inst_path = ROOT / rec["path"]
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        out_path = Path(tf.name)
    try:
        with open(inst_path, "rb") as fin:
            proc = subprocess.Popen([str(HARNESS)] + extra_args, stdin=fin, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            out_b, err_b = proc.communicate(timeout=25.0)
            peak_mb = -1.0
            if os.name == "nt":
                pmc = PROCESS_MEMORY_COUNTERS()
                pmc.cb = ctypes.sizeof(pmc)
                if ctypes.windll.psapi.GetProcessMemoryInfo(int(proc._handle), ctypes.byref(pmc), pmc.cb):
                    peak_mb = pmc.PeakWorkingSetSize / (1024.0 * 1024.0)
        if proc.returncode != 0:
            raise RuntimeError(f"Harness failed on {test_name}: rc={proc.returncode} err={err_b.decode(errors='replace')}")
        out_path.write_bytes(out_b)
        sc = subprocess.run([str(SCORER), str(inst_path), str(out_path)], capture_output=True, text=True, check=True)
        pts = float(sc.stdout.strip())
        assert sc.stderr.startswith("VALID"), f"INVALID on {test_name}: {sc.stderr}"
        m = STATS_RE.search(err_b.decode(errors="replace"))
        st = {}
        if m:
            st = {
                "iters": int(m.group(1)),
                "mips": float(m.group(3)),
                "beam_pts": float(m.group(6)),
                "beam_ms": float(m.group(7)),
                "xwins": int(m.group(8)),
                "xgain": float(m.group(9)),
            }
        return {
            "file": test_name,
            "family": rec["family"],
            "points": pts,
            "bks": rec["points"],
            "vs_bks": pts - rec["points"],
            "peak_ws_mb": round(peak_mb, 2),
            "stats": st,
        }
    finally:
        out_path.unlink(missing_ok=True)


def main() -> None:
    l1_base = ["--ac-floor", "1.00", "--bd-floor", "0.10", "--k-mode", "1", "--sharp-pick", "1", "--gap-floor", "1", "--fast-metro", "0", "--eq4", "0", "--eject", "0"]
    b2a_tests = [
        "test_18_dense_dag_n350.in",
        "test_20_dense_dag_n500.in",
        "test_09_tight_budget_n410.in",
        "test_23_mixed_n410.in",
        "stress_06_heavytail_n380.in",
        "stress_07_heavytail_n450.in",
    ]
    with ThreadPoolExecutor(max_workers=4) as pool:
        r_1x = list(pool.map(lambda t: run_one(t, l1_base + ["--r2-runs", "1", "--beam-w", "384", "--beam-ms", "220"]), b2a_tests))
        r_2x = list(pool.map(lambda t: run_one(t, l1_base + ["--r2-runs", "2", "--beam-w", "384", "--beam-ms", "220"]), b2a_tests))

    print("=== BRANCH 2A CHECK (6 TESTS, LEVER-1 BASE, 4.65s): 1xSA_Beam384 vs 2xSA (~2.0s) + Common-Cut Xover ===")
    print(f"{'Test':<28} {'Fam':<12} {'1x_B384':>9} {'2x_Xov':>9} {'Delta':>8} {'Xgain':>8} {'BKS':>9} {'PeakMB_1x':>9} {'PeakMB_2x':>9}")
    print("-" * 112)
    s1 = s2 = 0.0
    wins = 0
    for a, b in zip(r_1x, r_2x):
        d = b["points"] - a["points"]
        s1 += a["points"]; s2 += b["points"]
        if d > 1e-9: wins += 1
        print(
            f"{a['file']:<28} {a['family']:<12} {a['points']:>9.4f} {b['points']:>9.4f} {d:>+8.4f} "
            f"{b['stats'].get('xgain',0):>+8.4f} {a['bks']:>9.4f} {a['peak_ws_mb']:>9.2f} {b['peak_ws_mb']:>9.2f}"
        )
    print("-" * 112)
    print(f"Summary Branch 2A: 1x_B384={s1:.4f} vs 2x_Xov={s2:.4f} | Delta={s2-s1:+.4f} ({wins}/6 wins for 2x_Xov)")

    # Check test_04_gain_n440 guard (avg_w/N = 0.299)
    t4_96 = run_one("test_04_gain_n440.in", l1_base + ["--r2-runs", "1", "--beam-w", "0"])
    t4_384 = run_one("test_04_gain_n440.in", l1_base + ["--r2-runs", "1", "--beam-w", "384", "--beam-ms", "220"])
    print("\n=== GUARD CHECK: test_04_gain_n440.in (avg_w/N = 0.299 <= 0.50) ===")
    print(f"  v06Beam (W=96) : {t4_96['points']:.4f} (beam_pts={t4_96['stats']['beam_pts']:.4f}, beam_ms={t4_96['stats']['beam_ms']:.1f}, peak={t4_96['peak_ws_mb']:.2f}MB)")
    print(f"  Beam384 (W=384): {t4_384['points']:.4f} (beam_pts={t4_384['stats']['beam_pts']:.4f}, beam_ms={t4_384['stats']['beam_ms']:.1f}, peak={t4_384['peak_ws_mb']:.2f}MB) | Delta={t4_384['points']-t4_96['points']:+.4f}")

    # Also check sparse_path 3xSA+Xover on Lever-1 base (stress_01..04)
    sp_tests = ["stress_01_sparse_n260.in", "stress_02_sparse_n350.in", "stress_03_sparse_n440.in", "stress_04_sparse_n500.in"]
    with ThreadPoolExecutor(max_workers=4) as pool:
        sp_1x = list(pool.map(lambda t: run_one(t, l1_base + ["--r2-runs", "1", "--beam-w", "384", "--beam-ms", "220"]), sp_tests))
        sp_3x = list(pool.map(lambda t: run_one(t, l1_base + ["--r2-runs", "3", "--beam-w", "384", "--beam-ms", "220"]), sp_tests))
    print("\n=== BRANCH 2B CHECK (4 SPARSE_PATH TESTS, LEVER-1 BASE): 1xSA_Beam384 vs 3xSA_Xov_Beam384 ===")
    sp_d = 0.0
    for a, b in zip(sp_1x, sp_3x):
        d = b["points"] - a["points"]
        sp_d += d
        print(f"  {a['file']:<28} 1x={a['points']:.4f} 3x={b['points']:.4f} Delta={d:+.4f} Xgain={b['stats'].get('xgain',0):+.4f} BKS={a['bks']:.4f}")
    print(f"  Sparse Total Delta (3x vs 1x) = {sp_d:+.4f}")

    out = {"b2a_1x": r_1x, "b2a_2x": r_2x, "t4_96": t4_96, "t4_384": t4_384, "sp_1x": sp_1x, "sp_3x": sp_3x}
    (ROOT / "scripts" / "analysis" / "v08_2x_check.json").write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
