#!/usr/bin/env python3
"""
Controlled probe: test different synthetic S/R/DAG/interval structures against
solution_v01.cpp, solution_v02.cpp, and solution_v03.cpp to discover which
instance structures faithfully reproduce the actual CF v01 -> v02 -> v03 scores,
deltas (including v03's 12W/1T/12L split vs v02), and 2D memory signatures.
"""

from __future__ import annotations

import ctypes
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
from ctypes import wintypes
from pathlib import Path
from typing import Dict, List, Tuple

ROOT_DIR = Path(__file__).resolve().parent.parent.parent
SCORER_EXE = ROOT_DIR / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")
SOLS = {
    "v01": ROOT_DIR / "submit" / "history" / "solution_v01.cpp",
    "v02": ROOT_DIR / "submit" / "history" / "solution_v02.cpp",
    "v03": ROOT_DIR / "submit" / "history" / "solution_v03.cpp",
}


class PMC(ctypes.Structure):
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


def find_gpp() -> str:
    p = shutil.which("g++")
    if p:
        return p
    import winreg
    for r, k in [
        (winreg.HKEY_CURRENT_USER, r"Environment"),
        (winreg.HKEY_LOCAL_MACHINE, r"SYSTEM\CurrentControlSet\Control\Session Manager\Environment"),
    ]:
        try:
            with winreg.OpenKey(r, k) as key:
                for e in winreg.QueryValueEx(key, "Path")[0].split(";"):
                    c = Path(e.strip()) / "g++.exe"
                    if c.is_file():
                        os.environ["PATH"] = e.strip() + os.pathsep + os.environ.get("PATH", "")
                        return str(c)
        except OSError:
            pass
    raise RuntimeError("g++ not found")


def fmt_milli(m: int) -> str:
    m = max(0, min(100000, int(m)))
    if m == 0:
        return "0"
    w, f = m // 1000, m % 1000
    if f == 0:
        return str(w)
    return f"{w}.{f:03d}".rstrip("0")


def exact_cost(L0: int, O: List[int], pin: List[int], pout: List[int], pi: List[int]) -> int:
    t, tot = L0, 0
    for a in pi:
        tot += pin[a] * t + pout[a] * O[a]
        t += O[a]
    return tot


def make_probe_instance(mode: str, N: int, seed: int) -> str:
    rng = random.Random(seed)
    L0 = rng.randint(5000, 120000)
    Q = [0] + [rng.randint(35000, 75000) for _ in range(N)]
    O = [0] * (N + 1)
    pin = [0] * (N + 1)
    pout = [0] * (N + 1)
    for i in range(1, N + 1):
        O[i] = rng.randint(200, 35000) if rng.random() > 0.05 else 0
        pin[i] = rng.randint(200, 9000)
        pout[i] = rng.randint(100, 9000)

    smith_ord = sorted(range(1, N + 1), key=lambda u: (O[u] / pin[u], u))
    smith_c = exact_cost(L0, O, pin, pout, smith_ord)

    pi_star = list(smith_ord)
    if mode.startswith("pruned"):
        for _ in range(N // 5):
            a = rng.randint(0, N - 2)
            b = min(N - 1, a + rng.randint(1, max(3, N // 12)))
            pi_star[a], pi_star[b] = pi_star[b], pi_star[a]
    else:
        pi_star.sort(key=lambda u: (O[u] / pin[u]) * rng.uniform(0.55, 1.85))
    pos_star = [0] * (N + 1)
    for idx, u in enumerate(pi_star, 1):
        pos_star[u] = idx

    S = [[0] * (N + 1) for _ in range(N + 1)]
    R = [[0] * (N + 1) for _ in range(N + 1)]

    if mode in ("uniform_med", "uniform_large"):
        # Smooth continuous S in [0, 100] (no artificial planted sparse chains!)
        for i in range(1, N + 1):
            for j in range(1, N + 1):
                if i == j:
                    continue
                S[i][j] = int(100000 * (rng.random() ** 1.15))
                R[i][j] = int(1000 * (rng.random() ** 1.5))
    elif mode in ("cluster_med", "cluster_large"):
        # Latent cluster / feature compatibility + noise (realistic multi-agent roles)
        K_cl = 8
        role = [0] + [rng.randint(0, K_cl - 1) for _ in range(N)]
        compat = [[rng.uniform(0.15, 0.85) for _ in range(K_cl)] for _ in range(K_cl)]
        r_compat = [[rng.uniform(0.05, 0.55) for _ in range(K_cl)] for _ in range(K_cl)]
        for i in range(1, N + 1):
            ri = role[i]
            for j in range(1, N + 1):
                if i == j:
                    continue
                sv = compat[ri][role[j]] + rng.gauss(0.0, 0.22)
                S[i][j] = int(max(0.0, min(1.0, sv)) * 100000)
                rv = r_compat[ri][role[j]] + rng.gauss(0.0, 0.18)
                R[i][j] = int(max(0.0, min(1.0, rv)) * 1000)
    elif mode == "correl_risk_large":
        # S and R positively correlated (higher gain = higher risk, continuous tradeoff)
        for i in range(1, N + 1):
            for j in range(1, N + 1):
                if i == j:
                    continue
                base = rng.random()
                sv = min(1.0, max(0.0, 0.75 * base + 0.25 * rng.random()))
                rv = min(1.0, max(0.0, 0.55 * base + 0.45 * rng.random()))
                S[i][j] = int(sv * 100000)
                R[i][j] = int(rv * 1000)
    elif mode == "pruned_large":
        # Heavily pruned DAG + tight intervals, continuous/noisy S and moderate R
        for i in range(1, N + 1):
            for j in range(1, N + 1):
                if i == j:
                    continue
                S[i][j] = int(100000 * (rng.random() ** 1.0))
                R[i][j] = int(1000 * (rng.random() ** 1.2))
    else:  # sparse_spike_large (like #23 where v03 surges +0.84)
        for i in range(1, N + 1):
            for j in range(1, N + 1):
                if i == j:
                    continue
                if rng.random() < 0.04:
                    S[i][j] = rng.randint(75000, 100000)
                    R[i][j] = rng.randint(0, 120) if rng.random() < 0.5 else rng.randint(600, 1000)
                else:
                    S[i][j] = rng.randint(5000, 45000)
                    R[i][j] = rng.randint(150, 750)

    # DAG
    edges = set()
    if mode == "pruned_large":
        target_M = min(4500, N * 8)
        for k in range(N - 1):
            if rng.random() < 0.35:
                edges.add((pi_star[k], pi_star[min(N - 1, k + rng.randint(1, 8))]))
        while len(edges) < target_M:
            a = rng.randint(0, N - 2)
            b = min(N - 1, a + rng.randint(1, max(3, N // 4))) if rng.random() < 0.7 else rng.randint(a + 1, N - 1)
            edges.add((pi_star[a], pi_star[b]))
    else:
        target_M = int(N * 0.8)
        while len(edges) < target_M:
            a = rng.randint(0, N - 2)
            b = rng.randint(a + 1, N - 1)
            edges.add((pi_star[a], pi_star[b]))
    edge_list = list(edges)

    # Intervals
    l_arr = [1] * (N + 1)
    r_arr = [N] * (N + 1)
    for i in range(1, N + 1):
        p = pos_star[i]
        if mode == "pruned_large":
            w = max(5, N // 12)
            hl, hr = rng.randint(1, w), rng.randint(1, w)
        else:
            hl, hr = N, N
        l_arr[i] = max(1, p - hl)
        r_arr[i] = min(N, p + hr)

    pc = exact_cost(L0, O, pin, pout, pi_star)
    if mode == "pruned_large":
        B = int(pc * 1.12)
    elif mode in ("uniform_med", "cluster_med"):
        B = max(int(pc * 1.05), int(smith_c * 1.55))
    else:
        B = max(int(pc * 1.05), int(smith_c * 1.25))

    lines = [f"{N} {L0} {B}"]
    for i in range(1, N + 1):
        lines.append(f"{fmt_milli(Q[i])} {O[i]} {pin[i]} {pout[i]}")
    for i in range(1, N + 1):
        lines.append(" ".join(fmt_milli(S[i][j]) for j in range(1, N + 1)))
    for i in range(1, N + 1):
        lines.append(" ".join(fmt_milli(R[i][j]) for j in range(1, N + 1)))
    lines.append(str(len(edge_list)))
    for u, v in edge_list:
        lines.append(f"{u} {v}")
    for i in range(1, N + 1):
        lines.append(f"{l_arr[i]} {r_arr[i]}")
    return "\n".join(lines) + "\n"


def run_sol(exe: Path, inp: Path, outp: Path) -> Tuple[float, float, float]:
    psapi = ctypes.WinDLL("Psapi.dll")
    pmc = PMC()
    pmc.cb = ctypes.sizeof(pmc)
    peak_pf = 0
    t0 = time.perf_counter()
    with inp.open("rb") as fin, outp.open("wb") as fout:
        proc = subprocess.Popen([str(exe)], stdin=fin, stdout=fout, stderr=subprocess.PIPE)
        h = int(proc._handle)
        while proc.poll() is None:
            if psapi.GetProcessMemoryInfo(h, ctypes.byref(pmc), pmc.cb):
                peak_pf = max(peak_pf, pmc.PeakPagefileUsage)
            if time.perf_counter() - t0 > 6.0:
                proc.kill()
                return 0.0, 6.0, 0.0
            time.sleep(0.01)
        if psapi.GetProcessMemoryInfo(h, ctypes.byref(pmc), pmc.cb):
            peak_pf = max(peak_pf, pmc.PeakPagefileUsage)
    dt = time.perf_counter() - t0
    sc = subprocess.run([str(SCORER_EXE), str(inp), str(outp)], capture_output=True, text=True)
    ok = sc.returncode == 0 and sc.stderr.strip().startswith("VALID")
    return (float(sc.stdout.strip()) if ok else 0.0), dt, peak_pf / (1024 * 1024)


def main() -> None:
    gpp = find_gpp()
    probes = [
        ("uniform_med", 340, 101),
        ("uniform_large", 500, 102),
        ("cluster_med", 340, 103),
        ("cluster_large", 500, 104),
        ("correl_risk_large", 500, 105),
        ("pruned_large", 475, 106),
        ("sparse_spike_large", 500, 107),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        td = Path(tmp)
        exes = {}
        for k, src in SOLS.items():
            exes[k] = td / f"{k}.exe"
            subprocess.run([gpp, "-O2", "-std=c++17", "-static", str(src), "-o", str(exes[k])], check=True)

        print(f"{'Mode':<20} {'N':>3} | {'v01':>7} {'v02':>7} {'v03':>7} | {'d12':>7} {'d23':>7} | {'M2':>4} {'M3':>4}")
        print("-" * 82)
        for mode, N, seed in probes:
            inp = td / f"{mode}.in"
            inp.write_text(make_probe_instance(mode, N, seed), encoding="ascii")
            s1, _, _ = run_sol(exes["v01"], inp, td / "o1.out")
            s2, _, pf2 = run_sol(exes["v02"], inp, td / "o2.out")
            s3, _, pf3 = run_sol(exes["v03"], inp, td / "o3.out")
            m2 = max(0, int(round(pf2 - 4.8)))
            m3 = max(0, int(round(pf3 - 4.8)))
            print(f"{mode:<20} {N:>3} | {s1:7.3f} {s2:7.3f} {s3:7.3f} | {s2-s1:+7.3f} {s3-s2:+7.3f} | {m2:3d}M {m3:3d}M")


if __name__ == "__main__":
    main()
