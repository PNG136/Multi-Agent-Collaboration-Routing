#!/usr/bin/env python3
"""
Apples-to-apples comparison of submit/history/solution_v03.cpp vs submit/history/solution_v03_fix.cpp
on the CURRENT tests/samples/ and tests/generated/.
Uses scripts/analysis/bench_v03_fix_bun.json (already run on current tests) and runs solution_v03.cpp
on the exact same 27 tests sequentially. Strictly read-only on src/, submit/, and tests/.
"""

import json
import os
import statistics
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import bundle  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent.parent
SOL_V03 = ROOT / "submit" / "history" / "solution_v03.cpp"
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")
FIX_JSON = Path(__file__).resolve().parent / "bench_v03_fix_bun.json"
V03_CUR_JSON = Path(__file__).resolve().parent / "bench_v03_cur_bun.json"


def main():
    fix_data = json.loads(FIX_JSON.read_text(encoding="utf-8"))
    fix_recs = fix_data["records"]

    gpp = bundle.find_gpp()
    v03_recs = []
    with tempfile.TemporaryDirectory() as tmp:
        tdir = Path(tmp)
        exe = tdir / "sol_v03.exe"
        cmd = [gpp, "-O2", "-std=c++17", "-static", str(SOL_V03), "-o", str(exe)]
        subprocess.run(cmd, check=True)

        for r in fix_recs:
            fn = r["file"]
            grp = r["group"]
            in_path = (ROOT / "tests" / "samples" / fn) if grp == "samples" else (ROOT / "tests" / "generated" / fn)
            out_path = tdir / (fn + ".out")

            t0 = time.perf_counter()
            with in_path.open("rb") as fi, out_path.open("wb") as fo:
                try:
                    proc = subprocess.run([str(exe)], stdin=fi, stdout=fo, stderr=subprocess.PIPE, timeout=5.0)
                    elapsed = time.perf_counter() - t0
                    if proc.returncode != 0:
                        status, score = "RTE", 0.0
                    else:
                        sc = subprocess.run([str(SCORER), str(in_path), str(out_path)], capture_output=True, text=True)
                        ok = sc.returncode == 0 and sc.stderr.strip().startswith("VALID")
                        status = "OK" if ok else "INVALID"
                        score = float(sc.stdout.strip()) if ok else 0.0
                except subprocess.TimeoutExpired:
                    elapsed = time.perf_counter() - t0
                    status, score = "TLE", 0.0

            v03_recs.append({
                "file": fn,
                "group": grp,
                "N": r["N"],
                "M": r["M"],
                "status": status,
                "score": score,
                "time_sec": elapsed,
            })

    V03_CUR_JSON.write_text(json.dumps({"records": v03_recs}, indent=2), encoding="utf-8")

    # Print per-test comparison
    print(f"{'#':>2} | {'File':<28} | {'Group':<12} | {'N':>3} {'M':>4} | {'v03':>8} | {'v03_fix':>8} | {'Delta':>8} | {'t_v03':>5} {'t_fix':>5}")
    print("-" * 105)
    by_g = defaultdict(list)
    tot_v3 = tot_fix = 0.0
    tot_v3_all = tot_fix_all = 0.0
    wins = losses = ties = 0
    v3_inv = fix_inv = 0

    for idx, (r3, rf) in enumerate(zip(v03_recs, fix_recs), 1):
        s3, sf = r3["score"], rf["score"]
        d = sf - s3
        tot_v3_all += s3
        tot_fix_all += sf
        if r3["status"] != "OK": v3_inv += 1
        if rf["status"] != "OK": fix_inv += 1
        by_g[r3["group"]].append((s3, sf, d, r3["time_sec"], rf["time_sec"]))
        if r3["group"] != "samples":
            tot_v3 += s3
            tot_fix += sf
            if d > 1e-6: wins += 1
            elif d < -1e-6: losses += 1
            else: ties += 1
        print(f"{idx:>2} | {r3['file']:<28} | {r3['group']:<12} | {r3['N']:>3} {r3['M']:>4} | {s3:>8.4f} | {sf:>8.4f} | {d:>+8.4f} | {r3['time_sec']:>5.3f} {rf['time_sec']:>5.3f}")

    print("\n=== GROUP COMPARISON (v03 vs v03_fix on CURRENT 27 TESTS) ===")
    print(f"{'Group':<13} | {'Cnt':>3} | {'v03 Avg':>8} {'fix Avg':>8} {'dAvg':>8} | {'v03 Sum':>8} {'fix Sum':>8} {'dSum':>8} | {'W/L/T':>7} | {'MaxT3':>5} {'MaxTF':>5}")
    print("-" * 112)
    for g in ["samples", "gain", "tight_budget", "risk", "dense_dag", "mixed"]:
        items = by_g[g]
        if not items: continue
        a3 = statistics.mean(x[0] for x in items)
        af = statistics.mean(x[1] for x in items)
        sm3 = sum(x[0] for x in items)
        smf = sum(x[1] for x in items)
        w = sum(1 for x in items if x[2] > 1e-6)
        l = sum(1 for x in items if x[2] < -1e-6)
        t = len(items) - w - l
        mt3 = max(x[3] for x in items)
        mtf = max(x[4] for x in items)
        print(f"{g:<13} | {len(items):>3} | {a3:>8.4f} {af:>8.4f} {af-a3:>+8.4f} | {sm3:>8.4f} {smf:>8.4f} {smf-sm3:>+8.4f} | {w:>2}/{l:<2}/{t:<1} | {mt3:>5.3f} {mtf:>5.3f}")

    print("-" * 112)
    print(f"GENERATED(25) |  25 | {tot_v3/25:>8.4f} {tot_fix/25:>8.4f} {(tot_fix-tot_v3)/25:>+8.4f} | {tot_v3:>8.4f} {tot_fix:>8.4f} {tot_fix-tot_v3:>+8.4f} | {wins:>2}/{losses:<2}/{ties:<1} | Inv: v03={v3_inv}, fix={fix_inv}")
    print(f"ALL     (27)  |  27 | {tot_v3_all/27:>8.4f} {tot_fix_all/27:>8.4f} {(tot_fix_all-tot_v3_all)/27:>+8.4f} | {tot_v3_all:>8.4f} {tot_fix_all:>8.4f} {tot_fix_all-tot_v3_all:>+8.4f} |")


if __name__ == "__main__":
    main()
