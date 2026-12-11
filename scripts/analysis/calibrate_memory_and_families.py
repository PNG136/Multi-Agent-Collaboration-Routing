#!/usr/bin/env python3
"""
Empirical calibration of solution_v01.cpp and solution_v02.cpp:
1. Measures exact peak memory (Windows PeakWorkingSet / PeakPagefile) vs N and valid_out density.
2. Evaluates theoretical & empirical score decomposition (Q, G, Cost/B, E) to match CF 25-test logs.
Read-only with respect to src/ and append-only archives.
"""

from __future__ import annotations

import ctypes
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from ctypes import wintypes
from pathlib import Path
from typing import Dict, List, Tuple

ROOT_DIR = Path(__file__).resolve().parent.parent.parent
SOL_V01 = ROOT_DIR / "submit" / "history" / "solution_v01.cpp"
SOL_V02 = ROOT_DIR / "submit" / "history" / "solution_v02.cpp"
SCORER_EXE = ROOT_DIR / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")


def find_gpp() -> str:
    found = shutil.which("g++")
    if found:
        return found
    if os.name == "nt":
        import winreg

        for root, subkey in [
            (winreg.HKEY_CURRENT_USER, r"Environment"),
            (winreg.HKEY_LOCAL_MACHINE, r"SYSTEM\CurrentControlSet\Control\Session Manager\Environment"),
        ]:
            try:
                with winreg.OpenKey(root, subkey) as key:
                    val, _ = winreg.QueryValueEx(key, "Path")
                    for entry in val.split(";"):
                        cand = Path(entry.strip()) / "g++.exe"
                        if cand.is_file():
                            os.environ["PATH"] = entry.strip() + os.pathsep + os.environ.get("PATH", "")
                            return str(cand)
            except OSError:
                pass
    raise RuntimeError("g++ not found")


class PROCESS_MEMORY_COUNTERS(ctypes.Structure):
    _fields_ = [
        ("cb", wintypes.DWORD),
        ("PageFaultCount", wintypes.DWORD),
        ("PeakWorkingSetSize", ctypes.c_size_t),
        ("WorkingSetSize", ctypes.c_size_t),
        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
        ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
        ("PagefileUsage", ctypes.c_size_t),
        ("PeakPagefileUsage", ctypes.c_size_t),
    ]


def run_with_mem_and_score(exe: Path, in_path: Path, out_path: Path, timeout_s: float = 6.0) -> Dict:
    t0 = time.perf_counter()
    with in_path.open("rb") as fin, out_path.open("wb") as fout:
        proc = subprocess.Popen([str(exe)], stdin=fin, stdout=fout, stderr=subprocess.PIPE)
        peak_ws = 0
        peak_pf = 0
        if os.name == "nt":
            psapi = ctypes.WinDLL("Psapi.dll")
            pmc = PROCESS_MEMORY_COUNTERS()
            pmc.cb = ctypes.sizeof(pmc)
            handle = int(proc._handle)
            while proc.poll() is None:
                if psapi.GetProcessMemoryInfo(handle, ctypes.byref(pmc), pmc.cb):
                    peak_ws = max(peak_ws, pmc.PeakWorkingSetSize)
                    peak_pf = max(peak_pf, pmc.PeakPagefileUsage)
                if time.perf_counter() - t0 > timeout_s:
                    proc.kill()
                    return {"status": "TLE", "score": 0.0, "time_s": time.perf_counter() - t0, "peak_ws_mb": 0.0, "peak_pf_mb": 0.0}
                time.sleep(0.01)
            if psapi.GetProcessMemoryInfo(handle, ctypes.byref(pmc), pmc.cb):
                peak_ws = max(peak_ws, pmc.PeakWorkingSetSize)
                peak_pf = max(peak_pf, pmc.PeakPagefileUsage)
        else:
            proc.wait(timeout=timeout_s)
    elapsed = time.perf_counter() - t0
    sc = subprocess.run([str(SCORER_EXE), str(in_path), str(out_path)], capture_output=True, text=True)
    ok = sc.returncode == 0 and sc.stderr.strip().startswith("VALID")
    score = float(sc.stdout.strip()) if ok else 0.0
    return {
        "status": "OK" if ok else "INVALID",
        "score": score,
        "time_s": elapsed,
        "peak_ws_mb": peak_ws / (1024 * 1024),
        "peak_pf_mb": peak_pf / (1024 * 1024),
        "detail": sc.stderr.strip(),
    }


def main() -> None:
    gpp = find_gpp()
    gen_dir = ROOT_DIR / "tests" / "generated"
    manifest = {m["file"]: m for m in json.loads((gen_dir / "manifest.json").read_text(encoding="utf-8"))}

    # Test representative subset spanning N=20..500 and loose vs dense_dag to calibrate exact memory curve!
    probe_files = [
        "test_01_gain_n020.in",
        "test_03_gain_n150.in",
        "test_04_gain_n320.in",
        "test_05_gain_n500.in",
        "test_10_tight_budget_n500.in",
        "test_15_risk_n500.in",
        "test_19_dense_dag_n350.in",
        "test_20_dense_dag_n500.in",
        "test_24_mixed_n420.in",
        "test_25_mixed_n500.in",
    ]

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        e1 = tmp_dir / "sol_v01.exe"
        e2 = tmp_dir / "sol_v02.exe"
        for src, exe in [(SOL_V01, e1), (SOL_V02, e2)]:
            cmd = [gpp, "-O2", "-std=c++17", "-static", str(src), "-o", str(exe)]
            subprocess.run(cmd, check=True)

        print(
            f"{'File':<30} {'N':>3} {'M':>4} | "
            f"{'v01 Sc':>7} {'v01 WS':>6} {'v01 PF':>6} | "
            f"{'v02 Sc':>7} {'v02 WS':>6} {'v02 PF':>6} | {'ΔPF':>6} {'ΔSc':>7}"
        )
        print("-" * 112)
        for fn in probe_files:
            in_path = gen_dir / fn
            meta = manifest[fn]
            r1 = run_with_mem_and_score(e1, in_path, tmp_dir / "o1.out")
            r2 = run_with_mem_and_score(e2, in_path, tmp_dir / "o2.out")
            print(
                f"{fn:<30} {meta['N']:>3} {meta['M']:>4} | "
                f"{r1['score']:>7.3f} {r1['peak_ws_mb']:>6.2f} {r1['peak_pf_mb']:>6.2f} | "
                f"{r2['score']:>7.3f} {r2['peak_ws_mb']:>6.2f} {r2['peak_pf_mb']:>6.2f} | "
                f"{r2['peak_pf_mb'] - r1['peak_pf_mb']:>+6.2f} {r2['score'] - r1['score']:>+7.3f}"
            )


if __name__ == "__main__":
    main()
