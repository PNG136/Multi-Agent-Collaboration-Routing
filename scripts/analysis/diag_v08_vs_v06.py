#!/usr/bin/env python3
"""Head-to-head interleaved diagnostic: v06 (submit/solution.cpp) vs v08 (v08_bundled_check.cpp)
under IDENTICAL CPU conditions (1-worker sequential on 10 key tests + 4-worker full 33 tests)."""
import json, os, subprocess, tempfile, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
SCORER = ROOT / "tools" / "local_scorer.exe"
V06_SRC = ROOT / "submit" / "solution.cpp"
V08_SRC = ROOT / "scripts" / "analysis" / "v08_bundled_check.cpp"
V06_EXE = ROOT / "scripts" / "analysis" / "diag_v06.exe"
V08_EXE = ROOT / "scripts" / "analysis" / "diag_v08.exe"

subprocess.run(["g++", "-O2", "-std=c++17", str(V06_SRC), "-o", str(V06_EXE)], check=True)
subprocess.run(["g++", "-O2", "-std=c++17", str(V08_SRC), "-o", str(V08_EXE)], check=True)

def run_one(exe: Path, inp: Path):
    t0 = time.perf_counter()
    with open(inp, "rb") as f:
        res = subprocess.run([str(exe)], stdin=f, capture_output=True, timeout=20.0)
    wt = time.perf_counter() - t0
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        tf.write(res.stdout.decode("ascii"))
        tmp = Path(tf.name)
    try:
        sc = subprocess.run([str(SCORER), str(inp), str(tmp)], capture_output=True, text=True, check=True)
        pts = float(sc.stdout.strip())
    finally:
        tmp.unlink(missing_ok=True)
    return pts, wt

bks_db = json.loads((ROOT / "reports" / "oracle" / "bks_db.json").read_text(encoding="utf-8"))["tests"]
v06_cache = json.loads((ROOT / "reports" / "oracle" / "current_tours_cache.json").read_text(encoding="utf-8"))["v06"]

# Interleaved 1-worker on 8 representative tests (no parallel contention at all)
rep = [
    "test_04_gain_n440.in",
    "test_05_gain_n500.in",
    "test_11_risk_n175.in",
    "test_14_risk_n460.in",
    "test_15_risk_n500.in",
    "test_20_dense_dag_n500.in",
    "test_24_mixed_n465.in",
    "stress_05_heavytail_n280.in",
]

print("=== INTERLEAVED 1-THREAD HEAD-TO-HEAD (ZERO CONTENTION) ===")
print(f"{'Test':<28} {'v06_old':>9} {'v06_now':>9} {'v08_now':>9} {'now_diff':>9} {'wt06':>6} {'wt08':>6}")
s_old = s_v06 = s_v08 = 0.0
for nm in rep:
    ip = ROOT / bks_db[nm]["path"]
    p_old = v06_cache[nm]["eval"]["points"]
    p06, w06 = run_one(V06_EXE, ip)
    p08, w08 = run_one(V08_EXE, ip)
    s_old += p_old; s_v06 += p06; s_v08 += p08
    print(f"{nm:<28} {p_old:>9.4f} {p06:>9.4f} {p08:>9.4f} {p08-p06:>+9.4f} {w06:>6.2f} {w08:>6.2f}", flush=True)
print(f"{'SUM(8)':<28} {s_old:>9.4f} {s_v06:>9.4f} {s_v08:>9.4f} {s_v08-s_v06:>+9.4f}")
