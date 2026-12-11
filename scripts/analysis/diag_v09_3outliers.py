#!/usr/bin/env python3
"""Quick 1-worker diagnostic separating v06 vs M1 vs M3 vs v09 on the 3 outlier tests (test_07, test_22, test_23)."""
import subprocess, tempfile, time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
SCORER = ROOT / "tools" / "local_scorer.exe"

EXES = [
    ("v06", ANALYSIS / "v09_gate_v06.exe"),
    ("M1",  ANALYSIS / "v09_m1.exe"),
    ("M3",  ANALYSIS / "v09_m3_e2e.exe"),
    ("v09", ANALYSIS / "v09_bundled_check.exe"),
]
TESTS = [
    ROOT / "tests" / "generated" / "test_07_tight_budget_n280.in",
    ROOT / "tests" / "generated" / "test_22_mixed_n340.in",
    ROOT / "tests" / "generated" / "test_23_mixed_n410.in",
]

def run_one(exe: Path, inp: Path):
    t0 = time.perf_counter()
    with open(inp, "rb") as f:
        res = subprocess.run([str(exe)], stdin=f, capture_output=True, timeout=20.0, check=True)
    wt = time.perf_counter() - t0
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        tf.write(res.stdout.decode("ascii"))
        tmp = Path(tf.name)
    try:
        sc = subprocess.run([str(SCORER), str(inp), str(tmp)], capture_output=True, text=True, check=True)
        return float(sc.stdout.strip()), wt
    finally:
        tmp.unlink(missing_ok=True)

print(f"{'Test':<30} {'v06':>9} {'M1':>9} {'M3':>9} {'v09':>9} {'M1-v06':>8} {'M3-v06':>8} {'v09-v06':>8}", flush=True)
for tp in TESTS:
    pts = {}
    for nm, ex in EXES:
        p, _ = run_one(ex, tp)
        pts[nm] = p
    print(
        f"{tp.name:<30} {pts['v06']:>9.4f} {pts['M1']:>9.4f} {pts['M3']:>9.4f} {pts['v09']:>9.4f} "
        f"{pts['M1']-pts['v06']:>+8.4f} {pts['M3']-pts['v06']:>+8.4f} {pts['v09']-pts['v06']:>+8.4f}",
        flush=True,
    )
