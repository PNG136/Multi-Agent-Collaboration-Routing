#!/usr/bin/env python3
"""Full GO/NO-GO Benchmark for v05 (exact minified bundled binary) on:
  1) 27 standard tests (2 samples + 25 generated) vs v04_clean (bench_v04_clean_bun.json)
  2) 8 stress tests (scripts/analysis/stress_tests/) vs v04_clean (stress_v04_clean_baseline.json)
"""

from __future__ import annotations

import json
import re
import statistics
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
SAMPLES_DIR = ROOT / "tests" / "samples"
GEN_DIR = ROOT / "tests" / "generated"
STRESS_DIR = ROOT / "scripts" / "analysis" / "stress_tests"
V05_EXE = ROOT / "scripts" / "analysis" / "test_v05_bun.exe"
SCORER = ROOT / "tools" / "local_scorer.exe"

V04_GEN_JSON = ROOT / "scripts" / "analysis" / "bench_v04_clean_bun.json"
V04_STRESS_JSON = ROOT / "scripts" / "analysis" / "stress_v04_clean_baseline.json"
OUT_GEN_JSON = ROOT / "scripts" / "analysis" / "bench_v05_bun.json"
OUT_STRESS_JSON = ROOT / "scripts" / "analysis" / "stress_v05_bun.json"


def run_one(in_path: Path):
    in_bytes = in_path.read_bytes()
    t0 = time.perf_counter()
    res = subprocess.run([str(V05_EXE)], input=in_bytes, capture_output=True, timeout=15)
    dt = time.perf_counter() - t0
    if res.returncode != 0:
        return "RTE", 0.0, dt, res.stderr.decode("utf-8", errors="replace")
    with tempfile.NamedTemporaryFile("wb", suffix=".out", delete=False) as tf:
        tf.write(res.stdout)
        out_p = Path(tf.name)
    try:
        sc = subprocess.run([str(SCORER), str(in_path), str(out_p)], capture_output=True, text=True)
        err = sc.stderr.strip()
        if sc.returncode == 0 and "VALID" in err:
            score = float(sc.stdout.strip())
            status = "TLE" if dt > 5.0 else "OK"
            return status, score, dt, err
        return "INVALID", 0.0, dt, err
    finally:
        out_p.unlink(missing_ok=True)


def main():
    assert V05_EXE.is_file(), f"Missing {V05_EXE}"
    v04_gen = json.loads(V04_GEN_JSON.read_text(encoding="utf-8"))["records"]
    v04_stress = json.loads(V04_STRESS_JSON.read_text(encoding="utf-8"))["records"]

    print("======================================================================================================")
    print("1. BENCHMARK 27 STANDARD TESTS (v05 Bundled Minified vs v04_clean Bundled)")
    print("======================================================================================================")
    print(f"{'#':>2} | {'File':<28} | {'Group':<12} | {'N':>3} | {'v04_cln':>8} | {'v05_bun':>8} | {'Delta':>8} | {'Time':>6} | {'Status'}")
    print("-" * 102)

    gen_recs = []
    inv_tle_std = 0
    for r4 in v04_gen:
        fn = r4["file"]
        grp = r4["group"]
        in_p = (SAMPLES_DIR / fn) if grp == "samples" else (GEN_DIR / fn)
        status, score, dt, detail = run_one(in_p)
        if status != "OK":
            inv_tle_std += 1
        d = score - r4["score"]
        rec = {
            "index": r4["index"],
            "file": fn,
            "group": grp,
            "N": r4["N"],
            "M": r4["M"],
            "status": status,
            "score": score,
            "time_sec": dt,
            "detail": detail,
            "v04_score": r4["score"],
            "delta": d,
        }
        gen_recs.append(rec)
        print(f"{r4['index']:>2} | {fn:<28} | {grp:<12} | {r4['N']:>3} | {r4['score']:8.4f} | {score:8.4f} | {d:+8.4f} | {dt:5.3f}s | {status}")
        sys.stdout.flush()

    OUT_GEN_JSON.write_text(json.dumps({"mode": "BUNDLED_TEST_V05", "records": gen_recs, "invalid_tle": inv_tle_std}, indent=2), encoding="utf-8")

    # Summary 25 generated tests
    gen_only = [x for x in gen_recs if x["group"] != "samples"]
    samp_only = [x for x in gen_recs if x["group"] == "samples"]
    print("\n--- Per-Group Summary (27 Standard Tests) ---")
    print(f"{'Group':<14} | {'Cnt':>3} | {'v04 Avg':>8} | {'v05 Avg':>8} | {'dAvg':>8} | {'dSum':>8} | {'W/L/T':>7} | {'MaxT':>6}")
    print("-" * 82)
    for g in ["samples", "gain", "tight_budget", "risk", "dense_dag", "mixed"]:
        sub = [x for x in gen_recs if x["group"] == g]
        a4 = statistics.mean(x["v04_score"] for x in sub)
        a5 = statistics.mean(x["score"] for x in sub)
        ds = sum(x["delta"] for x in sub)
        w = sum(1 for x in sub if x["delta"] > 1e-6)
        l = sum(1 for x in sub if x["delta"] < -1e-6)
        t = len(sub) - w - l
        mt = max(x["time_sec"] for x in sub)
        print(f"{g:<14} | {len(sub):>3} | {a4:8.4f} | {a5:8.4f} | {a5-a4:+8.4f} | {ds:+8.4f} | {w:2d}/{l:2d}/{t:1d} | {mt:5.3f}s")

    tot4 = sum(x["v04_score"] for x in gen_only)
    tot5 = sum(x["score"] for x in gen_only)
    w_all = sum(1 for x in gen_only if x["delta"] > 1e-6)
    l_all = sum(1 for x in gen_only if x["delta"] < -1e-6)
    t_all = len(gen_only) - w_all - l_all
    big = [x for x in gen_only if x["N"] >= 400]
    d_big = sum(x["delta"] for x in big)
    small = [x for x in gen_only if x["N"] < 250]
    d_small = sum(x["delta"] for x in small)
    worst = min(gen_only, key=lambda x: x["delta"])
    best = max(gen_only, key=lambda x: x["delta"])
    max_t_all = max(x["time_sec"] for x in gen_recs)

    print("-" * 82)
    print(f"25 GENERATED TOTAL : v04={tot4:8.4f} -> v05={tot5:8.4f} (Delta={tot5-tot4:+8.4f}, Avg={tot5/25:.4f}) | W/L/T={w_all}/{l_all}/{t_all}")
    print(f"2 SAMPLES TOTAL    : v04={sum(x['v04_score'] for x in samp_only):8.4f} -> v05={sum(x['score'] for x in samp_only):8.4f}")
    print(f"400<=N<=500 (11)   : Delta={d_big:+8.4f} | N<250 (5): Delta={d_small:+8.4f}")
    print(f"Best gain          : {best['file']} ({best['delta']:+.4f}) | Worst delta: {worst['file']} ({worst['delta']:+.4f})")
    print(f"Invalid/TLE (27)   : {inv_tle_std} | Max Time: {max_t_all:.3f}s")

    print("\n======================================================================================================")
    print("2. BENCHMARK 8 STRESS TESTS (v05 Bundled Minified vs v04_clean)")
    print("======================================================================================================")
    print(f"{'File':<28} | {'Fam':<11} | {'N':>3} | {'v04_cln':>8} | {'v05_bun':>8} | {'Delta':>8} | {'UB_ti':>7} | {'v04%':>6} | {'v05%':>6} | {'Time':>6} | {'St'}")
    print("-" * 120)

    stress_recs = []
    inv_tle_str = 0
    for r4 in v04_stress:
        fn = r4["file"]
        in_p = STRESS_DIR / fn
        status, score, dt, detail = run_one(in_p)
        if status != "OK":
            inv_tle_str += 1
        d = score - r4["v04_score"]
        ub = r4["UB_tight"]
        rec = {
            **r4,
            "v05_status": status,
            "v05_score": score,
            "v05_time_s": dt,
            "v05_detail": detail,
            "delta": d,
            "v05_ratio_pct": 100.0 * score / ub,
        }
        stress_recs.append(rec)
        print(
            f"{fn:<28} | {r4['family']:<11} | {r4['N']:>3} | {r4['v04_score']:8.4f} | {score:8.4f} | {d:+8.4f} | "
            f"{ub:7.3f} | {r4['ratio_pct']:5.2f}% | {rec['v05_ratio_pct']:5.2f}% | {dt:5.3f}s | {status}"
        )
        sys.stdout.flush()

    OUT_STRESS_JSON.write_text(json.dumps({"records": stress_recs, "invalid_tle": inv_tle_str}, indent=2), encoding="utf-8")

    print("-" * 120)
    for fam in ["sparse_path", "heavy_tail"]:
        sub = [x for x in stress_recs if x["family"] == fam]
        s4 = sum(x["v04_score"] for x in sub)
        s5 = sum(x["v05_score"] for x in sub)
        su = sum(x["UB_tight"] for x in sub)
        print(f"  {fam:<12} (4): v04={s4:8.4f} ({100*s4/su:5.2f}%) -> v05={s5:8.4f} ({100*s5/su:5.2f}%) | Delta={s5-s4:+8.4f}")
    st4 = sum(x["v04_score"] for x in stress_recs)
    st5 = sum(x["v05_score"] for x in stress_recs)
    stu = sum(x["UB_tight"] for x in stress_recs)
    print(f"  ALL 8 STRESS  : v04={st4:8.4f} ({100*st4/stu:5.2f}%) -> v05={st5:8.4f} ({100*st5/stu:5.2f}%) | Delta={st5-st4:+8.4f} | Inv/TLE={inv_tle_str}")


if __name__ == "__main__":
    main()
