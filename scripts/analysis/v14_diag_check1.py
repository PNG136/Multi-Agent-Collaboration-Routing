#!/usr/bin/env python3
"""
Diagnostic Check 1:
  (1a) Controlled scaling probe N in {16, 64, 185, 500} (M=0, l=1, r=N, rho_B=0.75, S~U[0,100], R~U[0,1]): v12(-O3) vs UB3
  (1b) Pure ATSP (N=500, M=0, B=1e15) & ext_01_atsp_loose_n500 (rho_B=0.333): v12(-O3) vs Karp-Steele AP Patching + Polish vs UB3
All binaries compiled with g++ -O3 -funroll-loops -std=c++20 (64-bit), 1-worker sequential.
"""
from __future__ import annotations

import json
import os
import random
import re
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
PROBE_DIR = ANALYSIS / "v14_diag_probes"
PROBE_DIR.mkdir(parents=True, exist_ok=True)
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")
CFLAGS = ["g++", "-O3", "-funroll-loops", "-std=c++20", "-Wall", "-Wextra"]


def gen_instance(path: Path, N: int, seed: int, target_rho: float | None = 0.75, fixed_B: int | None = None) -> None:
    rng = random.Random(seed)
    L0 = 1000
    Q = [round(rng.uniform(20.0, 100.0), 3) for _ in range(N)]
    O = [rng.randint(100, 1000) for _ in range(N)]
    Pi = [rng.randint(50, 500) for _ in range(N)]
    Po = [rng.randint(50, 500) for _ in range(N)]
    # Compute exact C_lb (Smith order cost) for M=0, l=1, r=N
    ord_s = sorted(range(N), key=lambda i: (O[i] / Pi[i], -Pi[i], i))
    t = L0
    c_lb = 0
    for i in ord_s:
        c_lb += Pi[i] * t + Po[i] * O[i]
        t += O[i]
    if fixed_B is not None:
        B = fixed_B
    else:
        assert target_rho is not None
        B = int(round(c_lb / target_rho))

    lines = [f"{N} {L0} {B}"]
    for i in range(N):
        lines.append(f"{Q[i]:.3f} {O[i]} {Pi[i]} {Po[i]}")
    for i in range(N):
        row = ["0" if i == j else f"{rng.uniform(0.0, 100.0):.3f}" for j in range(N)]
        lines.append(" ".join(row))
    for i in range(N):
        row = ["0" if i == j else f"{rng.uniform(0.0, 1.0):.3f}" for j in range(N)]
        lines.append(" ".join(row))
    lines.append("0")
    for _ in range(N):
        lines.append(f"1 {N}")
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def compile_bin(src: Path, exe: Path) -> None:
    res = subprocess.run(CFLAGS + [str(src), "-o", str(exe)], capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Compile failed {src}:\n{res.stderr}")


def run_v12(exe: Path, inst: Path) -> dict:
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        out_p = Path(tf.name)
    try:
        with open(inst, "rb") as fin, open(out_p, "wb") as fout:
            p = subprocess.run([str(exe)], stdin=fin, stdout=fout, stderr=subprocess.PIPE, timeout=25.0)
        sc = subprocess.run([str(SCORER), str(inst), str(out_p)], capture_output=True, text=True)
        pts = float(sc.stdout.strip()) if sc.returncode == 0 else 0.0
        ok = (p.returncode == 0) and sc.stderr.strip().startswith("VALID")
        return {"ok": ok, "pts": pts, "detail": sc.stderr.strip()}
    finally:
        out_p.unlink(missing_ok=True)


def run_ub3(exe: Path, inst: Path) -> dict:
    p = subprocess.run([str(exe), str(inst)], capture_output=True, text=True, check=True)
    s = p.stdout.strip()
    m_ub = re.search(r"UB3=([0-9.]+)", s)
    m_rho = re.search(r"rho_B=([0-9.]+)", s)
    m_sub = re.search(r"subt=(\d+)", s)
    return {"ub3": float(m_ub.group(1)), "rho_B": float(m_rho.group(1)), "subt": int(m_sub.group(1)), "raw": s}


def run_ks(exe: Path, inst: Path, mode: str) -> dict:
    p = subprocess.run([str(exe), str(inst), mode], capture_output=True, text=True, check=True)
    s = p.stdout.strip()
    d = {"raw_line": s, "mode": mode}
    for k in ["subt", "ap_ms", "raw_valid", "raw_pts", "pol_ms", "pol_valid", "pol_pts", "cost_pct", "G"]:
        m = re.search(rf"{k}=(-?[0-9.]+)", s)
        if m:
            d[k] = float(m.group(1))
    return d


def main() -> None:
    v12_exe = ANALYSIS / "v14_diag_v12_o3.exe"
    ub3_exe = ANALYSIS / "v14_diag_ub3_o3.exe"
    ks_exe = ANALYSIS / "v14_ks_ap.exe"
    compile_bin(ROOT / "src" / "main.cpp", v12_exe)
    compile_bin(ANALYSIS / "v14_fast_ub3.cpp", ub3_exe)
    compile_bin(ANALYSIS / "v14_ks_ap.cpp", ks_exe)
    print("Compiled v12 (-O3), ub3 (-O3), ks_ap (-O3) cleanly.", flush=True)

    # 1a: Scaling N in {16, 64, 185, 500}
    print("\n=== CHECK 1a: Controlled Scaling N in {16, 64, 185, 500} (M=0, rho_B=0.75) ===", flush=True)
    res_1a = []
    for N, seed in [(16, 1016), (64, 1064), (185, 1185), (500, 1500)]:
        p = PROBE_DIR / f"scale_n{N}_rho75.in"
        gen_instance(p, N, seed, target_rho=0.75)
        u = run_ub3(ub3_exe, p)
        v = run_v12(v12_exe, p)
        assert v["ok"], f"v12 INVALID on N={N}"
        ratio = 100.0 * v["pts"] / u["ub3"]
        res_1a.append({"N": N, "rho_B": u["rho_B"], "v12": v["pts"], "ub3": u["ub3"], "pct_ub3": ratio, "gap": u["ub3"] - v["pts"], "subt": u["subt"]})
        print(f"  N={N:3d} | rho_B={u['rho_B']:.3f} | v12={v['pts']:8.4f} | UB3={u['ub3']:8.4f} | v12/UB3={ratio:6.2f}% | gap={u['ub3']-v['pts']:+7.4f} | subt={u['subt']}", flush=True)

    # 1b: Pure ATSP (N=500, B=1e15) + ext_01_atsp_loose_n500 (rho_B=0.333)
    print("\n=== CHECK 1b: Pure ATSP (N=500, B=1e15) & ext_01_atsp_loose_n500 (rho_B=0.333) ===", flush=True)
    pure_p = PROBE_DIR / "pure_atsp_n500.in"
    gen_instance(pure_p, 500, 2500, fixed_B=10**15)
    ext01_p = ANALYSIS / "ext_tests" / "ext_01_atsp_loose_n500.in"

    res_1b = []
    for tag, inst, modes in [
        ("pure_atsp_n500 (B=1e15)", pure_p, ["pure"]),
        ("ext_01_atsp_loose (rho=0.333)", ext01_p, ["pure", "0.1", "0.3", "1.0"]),
    ]:
        u = run_ub3(ub3_exe, inst)
        v = run_v12(v12_exe, inst)
        assert v["ok"], f"v12 INVALID on {tag}"
        ks_runs = [run_ks(ks_exe, inst, m) for m in modes]
        res_1b.append({"name": tag, "rho_B": u["rho_B"], "v12": v["pts"], "ub3": u["ub3"], "subt": u["subt"], "ks": ks_runs})
        print(f"\n  [{tag}] rho_B={u['rho_B']:.4f} | v12={v['pts']:.4f} | UB3={u['ub3']:.4f} (v12/UB3={100*v['pts']/u['ub3']:.2f}%, gap={u['ub3']-v['pts']:+.4f})", flush=True)
        for k in ks_runs:
            d_pol = k["pol_pts"] - v["pts"]
            print(f"    KS-AP(mode={k['mode']:>4s}): subt={int(k['subt']):2d} | raw={k['raw_pts']:8.4f} ({k['ap_ms']:.0f}ms) | +pol={k['pol_pts']:8.4f} ({k['pol_ms']:.0f}ms) | Delta vs v12={d_pol:+8.4f} | pct_UB3={100*k['pol_pts']/u['ub3']:6.2f}%", flush=True)

    out = ANALYSIS / "v14_diag_check1.json"
    out.write_text(json.dumps({"check1a": res_1a, "check1b": res_1b}, indent=2), encoding="utf-8")
    print(f"\nSaved {out}", flush=True)


if __name__ == "__main__":
    main()
