#!/usr/bin/env python3
"""Compare bench_v04_mod.json vs bench_v03_fix_bun.json per test and per group."""

import json
import re
import statistics
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
V3F = json.loads((ROOT / "scripts/analysis/bench_v03_fix_bun.json").read_text(encoding="utf-8"))["records"]
V4M = json.loads((ROOT / "scripts/analysis/bench_v04_mod.json").read_text(encoding="utf-8"))["records"]

RE_DET = re.compile(r"G=([0-9.]+)\s*\|\s*Cost=(\d+)/(\d+).*?\|\s*E=([0-9.]+)")

def parse_det(s):
    m = RE_DET.search(s)
    return (float(m.group(1)), int(m.group(2)), int(m.group(3)), float(m.group(4))) if m else (0, 0, 1, 0)

print(f"{'#':>2} | {'File':<28} | {'Grp':<12} | {'v03_fix':>8} | {'v04_mod':>8} | {'Delta':>8} | {'dG':>7} | {'dC/B%':>7} | {'dE':>6} | {'T3f':>5} {'T4m':>5}")
print("-" * 118)
by_g = defaultdict(list)
w = l = t = 0
for i, (r3, r4) in enumerate(zip(V3F, V4M), 1):
    s3, s4 = r3["score"], r4["score"]
    d = s4 - s3
    g3, c3, b3, e3 = parse_det(r3["detail"])
    g4, c4, b4, e4 = parse_det(r4["detail"])
    dcb = 100.0 * (c4 - c3) / b3
    by_g[r3["group"]].append((s3, s4, d, g4 - g3, dcb, e4 - e3))
    if r3["group"] != "samples":
        if d > 1e-6: w += 1
        elif d < -1e-6: l += 1
        else: t += 1
    print(f"{i:2d} | {r3['file']:<28} | {r3['group']:<12} | {s3:8.4f} | {s4:8.4f} | {d:+8.4f} | {g4-g3:+7.1f} | {dcb:+6.3f}% | {e4-e3:+6.2f} | {r3['time_sec']:5.3f} {r4['time_sec']:5.3f}")

print("\n=== GROUP BREAKDOWN ===")
for g in ["samples", "gain", "tight_budget", "risk", "dense_dag", "mixed"]:
    xs = by_g[g]
    a3 = statistics.mean(x[0] for x in xs)
    a4 = statistics.mean(x[1] for x in xs)
    gw = sum(1 for x in xs if x[2] > 1e-6)
    gl = sum(1 for x in xs if x[2] < -1e-6)
    print(f"{g:<13} | v03f={a3:7.4f} v04m={a4:7.4f} dAvg={a4-a3:+7.4f} dSum={sum(x[2] for x in xs):+7.4f} | W/L={gw}/{gl} | avg_dG={statistics.mean(x[3] for x in xs):+7.1f} avg_dC/B={statistics.mean(x[4] for x in xs):+.3f}% avg_dE={statistics.mean(x[5] for x in xs):+.2f}")

gen3 = sum(r["score"] for r in V3F if r["group"] != "samples")
gen4 = sum(r["score"] for r in V4M if r["group"] != "samples")
print(f"\nGEN(25): v03_fix={gen3:.4f} vs v04_mod={gen4:.4f} | Delta={gen4-gen3:+.4f} | W/L/T = {w}/{l}/{t}")
