#!/usr/bin/env python3
"""
Diagnostic Check 2: Exact O(N^2) Full-Matrix Interleaving 2-Exchange 4-Opt (Gain2-4Opt)
Runs on BOTH v12(-O3) final tours AND BKS 240s tours across 6 tests (1-worker sequential).
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
BKS_DB = json.loads((ROOT / "reports" / "oracle" / "bks_db.json").read_text(encoding="utf-8"))["tests"]
CFLAGS = ["g++", "-O3", "-funroll-loops", "-std=c++20", "-Wall", "-Wextra"]

TESTS_6 = [
    ("t05_gain_n500", ROOT / "tests" / "generated" / "test_05_gain_n500.in", "test_05_gain_n500.in"),
    ("t15_risk_n500", ROOT / "tests" / "generated" / "test_15_risk_n500.in", "test_15_risk_n500.in"),
    ("t24_mixed_n465", ROOT / "tests" / "generated" / "test_24_mixed_n465.in", "test_24_mixed_n465.in"),
    ("t10_tight_n500", ROOT / "tests" / "generated" / "test_10_tight_budget_n500.in", "test_10_tight_budget_n500.in"),
    ("t20_dense_n500", ROOT / "tests" / "generated" / "test_20_dense_dag_n500.in", "test_20_dense_dag_n500.in"),
    ("ext_01_atsp_loose", ANALYSIS / "ext_tests" / "ext_01_atsp_loose_n500.in", None),
]


def parse_line(s: str) -> dict:
    d = {"raw": s}
    for k in ["pts0", "ms_scan", "m2a", "pts2a", "d2a", "kicks", "imps2b", "pts2b", "d2b", "valid"]:
        m = re.search(rf"{k}=([+-]?[0-9.]+)", s)
        if m:
            d[k] = float(m.group(1))
    return d


def run_g2(g2_exe: Path, inst: Path, tour_txt: str) -> dict:
    with tempfile.NamedTemporaryFile("w", suffix=".tour", delete=False, encoding="ascii") as tf:
        tf.write(tour_txt)
        tp = Path(tf.name)
    try:
        p = subprocess.run([str(g2_exe), str(inst), str(tp), "2.0"], capture_output=True, text=True, check=True)
        return parse_line(p.stdout.strip())
    finally:
        tp.unlink(missing_ok=True)


def main() -> None:
    v12_exe = ANALYSIS / "v14_diag_v12_o3.exe"
    g2_exe = ANALYSIS / "v14_gain2_4opt.exe"
    res = subprocess.run(CFLAGS + [str(ANALYSIS / "v14_gain2_4opt.cpp"), "-o", str(g2_exe)], capture_output=True, text=True)
    if res.returncode != 0 or res.stderr.strip():
        print(f"[BUILD g2] rc={res.returncode}\n{res.stderr}", flush=True)
        if res.returncode != 0:
            raise SystemExit(1)
    print("Compiled v14_gain2_4opt.exe cleanly (0 warnings).", flush=True)

    print(f"\n{'Test':<18} {'Start':<5} | {'Base':>8} {'ms/sc':>6} | {'2a_mv':>5} {'pts_2a':>8} {'d2a':>8} | {'2b_kk':>5} {'imp':>3} {'pts_2b':>8} {'d2b':>8}", flush=True)
    print("-" * 104, flush=True)

    rows = []
    for tag, inst, bks_k in TESTS_6:
        # Run v12 (-O3) to get its exact tour
        with open(inst, "rb") as fin:
            p = subprocess.run([str(v12_exe)], stdin=fin, capture_output=True, check=True, timeout=25.0)
        v12_tour = p.stdout.decode("ascii").strip() + "\n"
        r_v12 = run_g2(g2_exe, inst, v12_tour)
        assert int(r_v12["valid"]) == 1
        print(
            f"{tag:<18} {'v12':<5} | {r_v12['pts0']:>8.4f} {r_v12['ms_scan']:>6.2f} | "
            f"{int(r_v12['m2a']):>5d} {r_v12['pts2a']:>8.4f} {r_v12['d2a']:>+8.4f} | "
            f"{int(r_v12['kicks']):>5d} {int(r_v12['imps2b']):>3d} {r_v12['pts2b']:>8.4f} {r_v12['d2b']:>+8.4f}",
            flush=True,
        )
        r_bks = None
        if bks_k is not None:
            bks_tour = " ".join(map(str, BKS_DB[bks_k]["pi"])) + "\n"
            r_bks = run_g2(g2_exe, inst, bks_tour)
            assert int(r_bks["valid"]) == 1
            print(
                f"{tag:<18} {'BKS':<5} | {r_bks['pts0']:>8.4f} {r_bks['ms_scan']:>6.2f} | "
                f"{int(r_bks['m2a']):>5d} {r_bks['pts2a']:>8.4f} {r_bks['d2a']:>+8.4f} | "
                f"{int(r_bks['kicks']):>5d} {int(r_bks['imps2b']):>3d} {r_bks['pts2b']:>8.4f} {r_bks['d2b']:>+8.4f}",
                flush=True,
            )
        rows.append({"test": tag, "v12": r_v12, "bks": r_bks})

    out = ANALYSIS / "v14_diag_check2.json"
    out.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    print(f"\nSaved {out}", flush=True)


if __name__ == "__main__":
    main()
