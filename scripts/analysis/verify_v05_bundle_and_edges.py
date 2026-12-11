#!/usr/bin/env python3
"""Verify v05 bundled file structure (#ifdef _WIN32), independent compilation, and edge cases."""

from __future__ import annotations

import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import bundle  # noqa: E402

TMP_CPP = ROOT / "scripts" / "analysis" / "v05_bundled_test.cpp"
TMP_EXE = ROOT / "scripts" / "analysis" / "test_v05_bun.exe"
SCORER = ROOT / "tools" / "local_scorer.exe"


def main():
    txt = bundle.build_bundled_text("v05", minify=True)
    data = txt.replace("\r\n", "\n").encode("utf-8")
    TMP_CPP.write_bytes(data)
    print(f"[BUNDLE] {TMP_CPP.name}: {len(data)} / 65535 bytes ({100.0 * len(data) / 65535:.1f}%)")
    assert len(data) <= 60000, f"Exceeds 60,000 byte safety threshold: {len(data)}"

    # Inspect header + #ifdef _WIN32 block
    lines = txt.splitlines()
    print("\n--- First 20 lines of bundled file ---")
    for idx, ln in enumerate(lines[:20], 1):
        print(f"{idx:3d}: {ln}")

    win_idx = next((i for i, l in enumerate(lines) if "_WIN32" in l), -1)
    assert win_idx != -1, "Missing #ifdef _WIN32 block!"
    print(f"\n--- #ifdef _WIN32 block around line {win_idx + 1} ---")
    for idx in range(max(0, win_idx - 1), min(len(lines), win_idx + 14)):
        print(f"{idx + 1:3d}: {lines[idx]}")
    # Ensure windows.h and time.h were NOT hoisted to top-level before #ifdef _WIN32
    top_headers = "\n".join(lines[:win_idx])
    assert "<windows.h>" not in top_headers, "<windows.h> was hoisted outside #ifdef _WIN32!"
    assert "<time.h>" not in top_headers, "<time.h> was hoisted outside #ifdef _WIN32!"
    print("[OK] #ifdef _WIN32 / NOMINMAX / WIN32_LEAN_AND_MEAN / <windows.h> / #else / <time.h> preserved intact!")

    # Independent compilation
    gpp = bundle.find_gpp()
    cmd = [gpp, "-O2", "-std=c++17", "-Wall", "-Wextra", "-static", str(TMP_CPP), "-o", str(TMP_EXE)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    assert res.returncode == 0, f"Compile failed:\n{res.stderr}"
    assert not res.stderr.strip(), f"Compiler warnings:\n{res.stderr}"
    print("[OK] Independent bundled compile clean (0 errors, 0 warnings).")

    # Edge cases
    edges = {}
    # 1. N=1, Q1=0 (U=0)
    edges["N=1_Q0_U0"] = "1 10 1000\n0.0 5 2 3\n0\n0\n0\n1 1\n"
    # 2. N=15, all pinned l_i = r_i = i
    N = 15
    ls = [f"{N} 100 1000000000"]
    for i in range(1, N + 1):
        ls.append(f"50.0 {100*i} {10+i} {20+i}")
    for i in range(N):
        ls.append(" ".join("0" if i == j else "50.0" for j in range(N)))
    for i in range(N):
        ls.append(" ".join("0" if i == j else "0.1" for j in range(N)))
    ls.append("0")
    for i in range(1, N + 1):
        ls.append(f"{i} {i}")
    edges["N=15_all_pinned"] = "\n".join(ls) + "\n"
    # 3. N=40, M=0 (no DAG)
    N = 40
    ls = [f"{N} 1000 100000000000"]
    for i in range(1, N + 1):
        ls.append(f"40.0 {500*(i%7)} {100+10*i} {50+i}")
    for i in range(N):
        ls.append(" ".join("0" if i == j else f"{((i*37+j*17)%100):.1f}" for j in range(N)))
    for i in range(N):
        ls.append(" ".join("0" if i == j else f"{((i*13+j*29)%100)/100.0:.2f}" for j in range(N)))
    ls.append("0")
    for i in range(1, N + 1):
        ls.append(f"1 {N}")
    edges["N=40_M0_noDAG"] = "\n".join(ls) + "\n"

    print("\n--- Edge-Case Verification ---")
    for name, content in edges.items():
        with tempfile.NamedTemporaryFile("w", suffix=".in", delete=False, encoding="utf-8") as fi:
            fi.write(content)
            in_p = Path(fi.name)
        t0 = time.perf_counter()
        r = subprocess.run([str(TMP_EXE)], input=content.encode("utf-8"), capture_output=True, timeout=12)
        dt = time.perf_counter() - t0
        assert r.returncode == 0, f"RTE on {name}: {r.stderr}"
        with tempfile.NamedTemporaryFile("wb", suffix=".out", delete=False) as fo:
            fo.write(r.stdout)
            out_p = Path(fo.name)
        try:
            sc = subprocess.run([str(SCORER), str(in_p), str(out_p)], capture_output=True, text=True)
            assert sc.returncode == 0 and "VALID" in sc.stderr, f"INVALID on {name}: {sc.stderr}"
            print(f"  [OK] {name:<18} score={sc.stdout.strip():<14} time={dt:.3f}s | {sc.stderr.strip()}")
        finally:
            in_p.unlink(missing_ok=True)
            out_p.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
