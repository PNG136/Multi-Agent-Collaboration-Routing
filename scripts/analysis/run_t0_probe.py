#!/usr/bin/env python3
"""Quick T0 calibration check (0.42 vs 0.36 vs 0.34) starting from Adaptive Beam seeds."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parent.parent.parent
src = (ROOT / "scripts/analysis/probe_v06_p1_beam_width.cpp").read_text(encoding="utf-8")
src = src.replace(
    "if (argc < 3) return 1;\n    int W = std::atoi(argv[2]);",
    "if (argc < 4) return 1;\n    int W = std::atoi(argv[2]);\n    double Ts_arg = std::atof(argv[3]);",
)
src = src.replace(
    "ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, sa_end, true, 0.42, 0.0045);",
    "ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, Ts_arg, 0.0045);",
)
src = src.replace(
    'std::printf("%s | W=%3d |',
    'std::printf("%s | W=%3d Ts=%.2f |',
)
src = src.replace("argv[1], W, bc_pts,", "argv[1], W, Ts_arg, bc_pts,")

cpp = ROOT / "scripts/analysis/probe_v06_t0.cpp"
exe = ROOT / "scripts/analysis/probe_v06_t0.exe"
cpp.write_text(src, encoding="utf-8")
subprocess.run(["g++", "-O2", "-std=c++17", str(cpp), "-o", str(exe), "-lpsapi"], check=True)

tests = [
    ("tests/generated/test_05_gain_n500.in", 96),
    ("tests/generated/test_15_risk_n500.in", 96),
    ("scripts/analysis/stress_tests/stress_08_heavytail_n500.in", 96),
    ("tests/generated/test_07_tight_budget_n280.in", 192),
]
jobs = [(t, w, ts) for t, w in tests for ts in ("0.42", "0.36", "0.34")]


def run_j(j):
    t, w, ts = j
    return subprocess.run([str(exe), t, str(w), ts], capture_output=True, text=True, timeout=30).stdout.strip()


with ThreadPoolExecutor(max_workers=2) as ex:
    outs = list(ex.map(run_j, jobs))

by_ts = {"0.42": [], "0.36": [], "0.34": []}
for o in outs:
    print(o)
    ts = o.split("Ts=")[1].split()[0]
    fn = float(o.split("final=")[1].split()[0])
    by_ts[ts].append(fn)

print("\n--- T0 CALIBRATION SUMMARY (4 tests) ---")
base = sum(by_ts["0.42"])
for ts in ("0.42", "0.36", "0.34"):
    s = sum(by_ts[ts])
    wins = sum(1 for a, b in zip(by_ts[ts], by_ts["0.42"]) if a > b + 1e-9)
    print(f"  Ts={ts}: sum={s:.4f} | d_vs_0.42={s - base:+.4f} | wins_vs_0.42={wins}/4")
