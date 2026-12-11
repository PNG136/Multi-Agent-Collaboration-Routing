#!/usr/bin/env python3
"""Measure exact PeakWorkingSetSize / PeakPagefileUsage (MB) of test_v05_bun.exe on N=500 tests."""

from __future__ import annotations

import ctypes
import subprocess
import time
from ctypes import wintypes
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
EXE = ROOT / "scripts" / "analysis" / "test_v05_bun.exe"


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


def run_with_mem(in_path: Path):
    data = in_path.read_bytes()
    t0 = time.perf_counter()
    p = subprocess.Popen([str(EXE)], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    out, err = p.communicate(input=data, timeout=15)
    dt = time.perf_counter() - t0

    pmc = PROCESS_MEMORY_COUNTERS()
    pmc.cb = ctypes.sizeof(pmc)
    psapi = ctypes.WinDLL("psapi.dll")
    ok = psapi.GetProcessMemoryInfo(int(p._handle), ctypes.byref(pmc), pmc.cb)
    peak_ws = pmc.PeakWorkingSetSize / (1024 * 1024) if ok else -1.0
    peak_pf = pmc.PeakPagefileUsage / (1024 * 1024) if ok else -1.0
    print(f"{in_path.name:<30} rc={p.returncode} time={dt:.3f}s PeakWS={peak_ws:.2f}MB PeakPF={peak_pf:.2f}MB")


def main():
    for fn in ["test_05_gain_n500.in", "test_15_risk_n500.in", "test_20_dense_dag_n500.in"]:
        run_with_mem(ROOT / "tests" / "generated" / fn)


if __name__ == "__main__":
    main()
