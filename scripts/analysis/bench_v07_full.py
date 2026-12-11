#!/usr/bin/env python3
"""Full Pre-Submit Verification & GO/NO-GO Benchmark for v07 (exact minified bundled binary):
  1) Build temporary bundled scripts/analysis/v07_bundled_test.cpp (without touching submit/ or archive/)
     Verify exact byte size <= 60,000 B, #ifdef _WIN32/NOMINMAX/<windows.h> block, 0 warnings on g++ -O2 -std=c++17 -Wall -Wextra
  2) 27 standard tests (2 samples + 25 generated) vs v06 (bench_v06_bun.json) using tools/local_scorer.exe
  3) 8 stress tests (scripts/analysis/stress_tests/) vs v06 (stress_v06_bun.json)
  4) Edge cases (N=1 Q1=0, M=0, all-pinned l_i=r_i) + Peak RAM check across all 35 tests
"""

from __future__ import annotations

import argparse
import ctypes
import ctypes.wintypes
import json
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import bundle  # noqa: E402

SAMPLES_DIR = ROOT / "tests" / "samples"
GEN_DIR = ROOT / "tests" / "generated"
STRESS_DIR = ROOT / "scripts" / "analysis" / "stress_tests"
SCORER = ROOT / "tools" / "local_scorer.exe"

V07_CPP = ROOT / "scripts" / "analysis" / "v07_bundled_test.cpp"
V07_EXE = ROOT / "scripts" / "analysis" / "test_v07_bun.exe"

V06_GEN_JSON = ROOT / "scripts" / "analysis" / "bench_v06_bun.json"
V06_STRESS_JSON = ROOT / "scripts" / "analysis" / "stress_v06_bun.json"


class PROCESS_MEMORY_COUNTERS(ctypes.Structure):
    _fields_ = [
        ("cb", ctypes.wintypes.DWORD),
        ("PageFaultCount", ctypes.wintypes.DWORD),
        ("PeakWorkingSetSize", ctypes.c_size_t),
        ("WorkingSetSize", ctypes.c_size_t),
        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
        ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
        ("PagefileUsage", ctypes.c_size_t),
        ("PeakPagefileUsage", ctypes.c_size_t),
    ]


def run_one(in_path: Path):
    in_bytes = in_path.read_bytes()
    t0 = time.perf_counter()
    proc = subprocess.Popen(
        [str(V07_EXE)],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    try:
        stdout, stderr = proc.communicate(input=in_bytes, timeout=15)
    except subprocess.TimeoutExpired:
        proc.kill()
        proc.communicate()
        return "TLE", 0.0, 15.0, 0.0, 0.0, "TIMEOUT"
    dt = time.perf_counter() - t0

    peak_ws_mb = 0.0
    peak_pf_mb = 0.0
    try:
        psapi = ctypes.windll.psapi
        pmc = PROCESS_MEMORY_COUNTERS()
        pmc.cb = ctypes.sizeof(pmc)
        if psapi.GetProcessMemoryInfo(int(proc._handle), ctypes.byref(pmc), pmc.cb):
            peak_ws_mb = pmc.PeakWorkingSetSize / (1024.0 * 1024.0)
            peak_pf_mb = pmc.PeakPagefileUsage / (1024.0 * 1024.0)
    except Exception:
        pass

    if proc.returncode != 0:
        return "RTE", 0.0, dt, peak_ws_mb, peak_pf_mb, stderr.decode("utf-8", errors="replace")

    with tempfile.NamedTemporaryFile("wb", suffix=".out", delete=False) as tf:
        tf.write(stdout)
        out_p = Path(tf.name)
    try:
        sc = subprocess.run([str(SCORER), str(in_path), str(out_p)], capture_output=True, text=True)
        err = sc.stderr.strip()
        if sc.returncode == 0 and "VALID" in err:
            score = float(sc.stdout.strip())
            status = "TLE" if dt > 5.0 else "OK"
            return status, score, dt, peak_ws_mb, peak_pf_mb, err
        return "INVALID", 0.0, dt, peak_ws_mb, peak_pf_mb, err
    finally:
        out_p.unlink(missing_ok=True)


def build_and_verify_bundle():
    print("======================================================================================================")
    print("0. BUILD & STATIC VERIFICATION OF MINIFIED BUNDLE (v07)")
    print("======================================================================================================")
    bundled_text = bundle.build_bundled_text(version="v07", minify=True)
    bundled_bytes = bundled_text.replace("\r\n", "\n").encode("utf-8")
    V07_CPP.write_bytes(bundled_bytes)
    sz = len(bundled_bytes)
    print(f"  Minified size : {sz} / 65535 bytes ({100.0 * sz / 65535.0:.2f}%) | Safety <= 60000: {'PASS' if sz <= 60000 else 'FAIL'}")

    lines = bundled_text.splitlines()
    win_idx = next((i for i, l in enumerate(lines) if "#ifdef _WIN32" in l), -1)
    assert win_idx >= 0, "Missing #ifdef _WIN32 block!"
    win_block = "\n".join(lines[win_idx : win_idx + 12])
    assert "NOMINMAX" in win_block and "<windows.h>" in win_block and "<time.h>" in win_block, f"Broken _WIN32 block:\n{win_block}"
    assert "using namespace std" not in bundled_text, "Forbidden global using namespace std!"
    print(f"  Header check  : PASS (#ifdef _WIN32 + NOMINMAX + <windows.h> + <time.h> intact at line {win_idx+1})")

    gpp = bundle.find_gpp()
    res = subprocess.run(
        [gpp, "-O2", "-std=c++17", "-Wall", "-Wextra", str(V07_CPP), "-o", str(V07_EXE)],
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, f"Compile failed:\n{res.stderr}"
    assert not res.stderr.strip(), f"Compiler warnings emitted:\n{res.stderr}"
    print("  Compilation   : PASS (g++ -O2 -std=c++17 -Wall -Wextra -> 0 errors, 0 warnings)")
    return sz


def run_edge_cases():
    print("\n======================================================================================================")
    print("3. EDGE CASES VERIFICATION (N=1 Q=0, M=0, ALL-PINNED l_i=r_i)")
    print("======================================================================================================")
    cases = []
    cases.append(("edge_n1_q0", "1 100 1000000\n0.0 10 5 5\n0\n0\n0\n1 1\n"))
    n2 = 25
    lines2 = [f"{n2} 500 50000000000"]
    for i in range(1, n2 + 1):
        lines2.append(f"50.0 {100*i} {10+i} {20+i}")
    for i in range(1, n2 + 1):
        lines2.append(" ".join("0" if i == j else str((i * 7 + j * 13) % 97) for j in range(1, n2 + 1)))
    for i in range(1, n2 + 1):
        lines2.append(" ".join("0" if i == j else f"{((i*3+j*5)%10)/100:.2f}" for j in range(1, n2 + 1)))
    lines2.append("0")
    for i in range(1, n2 + 1):
        lines2.append(f"1 {n2}")
    cases.append(("edge_m0_n25", "\n".join(lines2) + "\n"))
    n3 = 15
    lines3 = [f"{n3} 100 50000000000"]
    for i in range(1, n3 + 1):
        lines3.append(f"40.0 {50*i} {10} {10}")
    for i in range(1, n3 + 1):
        lines3.append(" ".join("0" if i == j else "10" for j in range(1, n3 + 1)))
    for i in range(1, n3 + 1):
        lines3.append(" ".join("0" if i == j else "0.05" for j in range(1, n3 + 1)))
    lines3.append("0")
    for i in range(1, n3 + 1):
        lines3.append(f"{i} {i}")
    cases.append(("edge_all_pinned_n15", "\n".join(lines3) + "\n"))

    all_ok = True
    for name, content in cases:
        with tempfile.NamedTemporaryFile("w", suffix=".in", delete=False, encoding="utf-8") as tf:
            tf.write(content)
            in_p = Path(tf.name)
        try:
            st, sc, dt, ws, pf, det = run_one(in_p)
            print(f"  {name:<22} | {st:<7} | score={sc:8.4f} | {dt:5.3f}s | WS={ws:4.1f}MB | {det}")
            if st != "OK":
                all_ok = False
        finally:
            in_p.unlink(missing_ok=True)
    return all_ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suffix", default="", help="Optional suffix for JSON outputs (e.g. _r2)")
    ap.add_argument("--skip-build", action="store_true")
    args = ap.parse_args()

    out_gen_json = ROOT / "scripts" / "analysis" / f"bench_v07_bun{args.suffix}.json"
    out_stress_json = ROOT / "scripts" / "analysis" / f"stress_v07_bun{args.suffix}.json"

    sz = V07_CPP.stat().st_size if args.skip_build else build_and_verify_bundle()
    v06_gen = json.loads(V06_GEN_JSON.read_text(encoding="utf-8"))["records"]
    v06_stress = json.loads(V06_STRESS_JSON.read_text(encoding="utf-8"))["records"]

    print("\n======================================================================================================")
    print(f"1. BENCHMARK 27 STANDARD TESTS (v07 Bundled Minified vs v06 Bundled) {args.suffix}")
    print("======================================================================================================")
    print(f"{'#':>2} | {'File':<28} | {'Group':<12} | {'N':>3} | {'v06_bun':>8} | {'v07_bun':>8} | {'Delta':>8} | {'Time':>6} | {'WS':>5} | {'St'}")
    print("-" * 108)

    gen_recs = []
    inv_tle_std = 0
    max_ws_all = 0.0
    max_pf_all = 0.0
    for r6 in v06_gen:
        fn = r6["file"]
        grp = r6["group"]
        in_p = (SAMPLES_DIR / fn) if grp == "samples" else (GEN_DIR / fn)
        status, score, dt, ws, pf, detail = run_one(in_p)
        if status != "OK":
            inv_tle_std += 1
        max_ws_all = max(max_ws_all, ws)
        max_pf_all = max(max_pf_all, pf)
        d = score - r6["score"]
        rec = {
            "index": r6["index"],
            "file": fn,
            "group": grp,
            "N": r6["N"],
            "M": r6["M"],
            "status": status,
            "score": score,
            "time_sec": dt,
            "peak_ws_mb": ws,
            "peak_pf_mb": pf,
            "detail": detail,
            "v06_score": r6["score"],
            "delta": d,
        }
        gen_recs.append(rec)
        print(f"{r6['index']:>2} | {fn:<28} | {grp:<12} | {r6['N']:>3} | {r6['score']:8.4f} | {score:8.4f} | {d:+8.4f} | {dt:5.3f}s | {ws:4.1f}M | {status}")
        sys.stdout.flush()

    out_gen_json.write_text(json.dumps({"mode": "BUNDLED_TEST_V07", "size_bytes": sz, "records": gen_recs, "invalid_tle": inv_tle_std}, indent=2), encoding="utf-8")

    gen_only = [x for x in gen_recs if x["group"] != "samples"]
    samp_only = [x for x in gen_recs if x["group"] == "samples"]
    print("\n--- Per-Group Summary (27 Standard Tests) ---")
    print(f"{'Group':<14} | {'Cnt':>3} | {'v06 Avg':>8} | {'v07 Avg':>8} | {'dAvg':>8} | {'dSum':>8} | {'W/L/T':>7} | {'MaxT':>6}")
    print("-" * 82)
    for g in ["samples", "gain", "tight_budget", "risk", "dense_dag", "mixed"]:
        sub = [x for x in gen_recs if x["group"] == g]
        a6 = statistics.mean(x["v06_score"] for x in sub)
        a7 = statistics.mean(x["score"] for x in sub)
        ds = sum(x["delta"] for x in sub)
        w = sum(1 for x in sub if x["delta"] > 1e-6)
        l = sum(1 for x in sub if x["delta"] < -1e-6)
        t = len(sub) - w - l
        mt = max(x["time_sec"] for x in sub)
        print(f"{g:<14} | {len(sub):>3} | {a6:8.4f} | {a7:8.4f} | {a7-a6:+8.4f} | {ds:+8.4f} | {w:2d}/{l:2d}/{t:1d} | {mt:5.3f}s")

    tot6 = sum(x["v06_score"] for x in gen_only)
    tot7 = sum(x["score"] for x in gen_only)
    w_all = sum(1 for x in gen_only if x["delta"] > 1e-6)
    l_all = sum(1 for x in gen_only if x["delta"] < -1e-6)
    t_all = len(gen_only) - w_all - l_all
    b_small = [x for x in gen_only if x["N"] < 250]
    b_mid = [x for x in gen_only if 250 <= x["N"] < 400]
    b_big = [x for x in gen_only if x["N"] >= 400]
    worst = min(gen_only, key=lambda x: x["delta"])
    best = max(gen_only, key=lambda x: x["delta"])
    max_t_std = max(x["time_sec"] for x in gen_recs)

    print("-" * 82)
    print(f"25 GENERATED TOTAL : v06={tot6:8.4f} -> v07={tot7:8.4f} (Delta={tot7-tot6:+8.4f}, Avg={tot7/25:.4f}) | W/L/T={w_all}/{l_all}/{t_all}")
    print(f"2 SAMPLES TOTAL    : v06={sum(x['v06_score'] for x in samp_only):8.4f} -> v07={sum(x['score'] for x in samp_only):8.4f}")
    print(f"By Size            : N<250 ({len(b_small)}): {sum(x['delta'] for x in b_small):+.4f} | 250<=N<400 ({len(b_mid)}): {sum(x['delta'] for x in b_mid):+.4f} | 400<=N<=500 ({len(b_big)}): {sum(x['delta'] for x in b_big):+.4f}")
    print(f"Best gain          : {best['file']} ({best['delta']:+.4f}) | Worst delta: {worst['file']} ({worst['delta']:+.4f})")
    print(f"Invalid/TLE (27)   : {inv_tle_std} | Max Time: {max_t_std:.3f}s")

    print("\n======================================================================================================")
    print(f"2. BENCHMARK 8 STRESS TESTS (v07 Bundled Minified vs v06 Bundled) {args.suffix}")
    print("======================================================================================================")
    print(f"{'File':<28} | {'Fam':<11} | {'N':>3} | {'v06_bun':>8} | {'v07_bun':>8} | {'Delta':>8} | {'UB_ti':>7} | {'v06%':>6} | {'v07%':>6} | {'Time':>6} | {'WS':>5} | {'St'}")
    print("-" * 126)

    stress_recs = []
    inv_tle_str = 0
    for r6 in v06_stress:
        fn = r6["file"]
        in_p = STRESS_DIR / fn
        status, score, dt, ws, pf, detail = run_one(in_p)
        if status != "OK":
            inv_tle_str += 1
        max_ws_all = max(max_ws_all, ws)
        max_pf_all = max(max_pf_all, pf)
        d = score - r6["v06_score"]
        ub = r6["UB_tight"]
        rec = {
            **r6,
            "v07_status": status,
            "v07_score": score,
            "v07_time_s": dt,
            "v07_ws_mb": ws,
            "v07_pf_mb": pf,
            "v07_detail": detail,
            "delta_76": d,
            "v07_ratio_pct": 100.0 * score / ub,
        }
        stress_recs.append(rec)
        print(
            f"{fn:<28} | {r6['family']:<11} | {r6['N']:>3} | {r6['v06_score']:8.4f} | {score:8.4f} | {d:+8.4f} | "
            f"{ub:7.3f} | {r6['v06_ratio_pct']:5.2f}% | {rec['v07_ratio_pct']:5.2f}% | {dt:5.3f}s | {ws:4.1f}M | {status}"
        )
        sys.stdout.flush()

    out_stress_json.write_text(json.dumps({"records": stress_recs, "invalid_tle": inv_tle_str}, indent=2), encoding="utf-8")

    print("-" * 126)
    for fam in ["sparse_path", "heavy_tail"]:
        sub = [x for x in stress_recs if x["family"] == fam]
        s6 = sum(x["v06_score"] for x in sub)
        s7 = sum(x["v07_score"] for x in sub)
        su = sum(x["UB_tight"] for x in sub)
        w = sum(1 for x in sub if x["delta_76"] > 1e-6)
        print(f"  {fam:<12} (4): v06={s6:8.4f} ({100*s6/su:5.2f}%) -> v07={s7:8.4f} ({100*s7/su:5.2f}%) | Delta={s7-s6:+8.4f} | W={w}/4")
    st6 = sum(x["v06_score"] for x in stress_recs)
    st7 = sum(x["v07_score"] for x in stress_recs)
    stu = sum(x["UB_tight"] for x in stress_recs)
    print(f"  ALL 8 STRESS  : v06={st6:8.4f} ({100*st6/stu:5.2f}%) -> v07={st7:8.4f} ({100*st7/stu:5.2f}%) | Delta={st7-st6:+8.4f} | Inv/TLE={inv_tle_str}")

    edge_ok = run_edge_cases()
    print(f"\nPEAK RAM ACROSS ALL 35 TESTS: PeakWS={max_ws_all:.2f} MB | PeakPF={max_pf_all:.2f} MB | EdgeCases={'PASS' if edge_ok else 'FAIL'}")


if __name__ == "__main__":
    main()
