#!/usr/bin/env python3
"""
Master Quantitative Experiment Runner for v08 Phase A & B (Levers 1, 2, 3, 4).
- Lever 3 runs STRICTLY SEQUENTIALLY (1 thread) on 6 N=500 tests to measure pure CPU throughput (M iter/s) & 4.65s score.
- Lever 1 runs Equal-Time 4.65s on all 15 tests (5 gain + 5 risk + 5 mixed) across alpha_cost / beta_disp / K_cand / sharp_pick.
- Lever 2 runs Equal-Time 4.65s on 10 Regime-2 & borderline tests (dense_dag, sparse_path, tight_budget, heavy_tail, mixed)
  comparing 1x Deep SA vs Wide Beam (W=384/512) + 3x SA + Crossover vs 4x SA + Crossover.
- Lever 4 runs Equal-Time 4.65s on 12 tests (6 Regime-1 + 6 Regime-2) testing Eq4 (without Cyc3 / without eject25) on top of Lever 1+3.
- Every single output is verified via tools/local_scorer.exe and checked against reports/oracle/bks_db.json for BKS breakthroughs!
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent.parent.parent
HARNESS = ROOT / "scripts" / "analysis" / ("probe_v08_harness.exe" if os.name == "nt" else "probe_v08_harness")
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")
BKS = json.loads((ROOT / "reports" / "oracle" / "bks_db.json").read_text(encoding="utf-8"))["tests"]
OUT_DIR = ROOT / "scripts" / "analysis"

STATS_RE = re.compile(
    r"STATS iters=(\d+) sa_sec=([0-9.]+) mips=([0-9.]+) logs=(\d+) exps=(\d+) "
    r"beam_pts=([0-9.]+) beam_ms=([0-9.]+) xwins=(\d+) xgain=([-0-9.]+)"
)


def run_one(test_name: str, extra_args: List[str]) -> Dict:
    rec = BKS[test_name]
    inst_path = ROOT / rec["path"]
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        out_path = Path(tf.name)
    try:
        with open(inst_path, "rb") as fin:
            res = subprocess.run([str(HARNESS)] + extra_args, stdin=fin, capture_output=True, timeout=25.0)
        if res.returncode != 0:
            raise RuntimeError(f"Harness failed on {test_name} {extra_args}: rc={res.returncode} err={res.stderr.decode(errors='replace')}")
        out_path.write_bytes(res.stdout)
        sc = subprocess.run([str(SCORER), str(inst_path), str(out_path)], capture_output=True, text=True, check=True)
        pts = float(sc.stdout.strip())
        err_sc = sc.stderr.strip()
        if not err_sc.startswith("VALID"):
            raise RuntimeError(f"INVALID output on {test_name} {extra_args}: {err_sc}")
        stderr_txt = res.stderr.decode(errors="replace")
        m = STATS_RE.search(stderr_txt)
        st = {}
        if m:
            st = {
                "iters": int(m.group(1)),
                "sa_sec": float(m.group(2)),
                "mips": float(m.group(3)),
                "logs": int(m.group(4)),
                "exps": int(m.group(5)),
                "beam_pts": float(m.group(6)),
                "beam_ms": float(m.group(7)),
                "xwins": int(m.group(8)),
                "xgain": float(m.group(9)),
            }
        return {
            "file": test_name,
            "family": rec["family"],
            "points": pts,
            "bks": rec["points"],
            "vs_bks": pts - rec["points"],
            "detail": err_sc,
            "stats": st,
        }
    finally:
        out_path.unlink(missing_ok=True)


def run_batch(tests: List[str], extra_args: List[str], workers: int) -> List[Dict]:
    if workers <= 1:
        return [run_one(t, extra_args) for t in tests]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(lambda t: run_one(t, extra_args), tests))


def run_lever3() -> Dict:
    tests = [
        "test_05_gain_n500.in",
        "test_10_tight_budget_n500.in",
        "test_15_risk_n500.in",
        "test_20_dense_dag_n500.in",
        "stress_04_sparse_n500.in",
        "stress_08_heavytail_n500.in",
    ]
    print("\n=== LEVER 3: PRE-SAMPLED METROPOLIS (STRICTLY SEQUENTIAL 1-THREAD, 6 N=500 TESTS) ===", flush=True)
    base = run_batch(tests, ["--fast-metro", "0"], workers=1)
    fast = run_batch(tests, ["--fast-metro", "1"], workers=1)
    print(f"{'Test':<28} {'v06_MIPS':>9} {'FM_MIPS':>9} {'Speedup':>8} {'LogSkip%':>9} {'Exp':>5} | {'v06_Pts':>9} {'FM_Pts':>9} {'Delta':>8} {'vsBKS':>8}")
    print("-" * 116)
    tot_d = 0.0
    sp_list = []
    for b, f in zip(base, fast):
        sp = f["stats"]["mips"] / max(1e-6, b["stats"]["mips"])
        sp_list.append(sp)
        log_skip = 100.0 * (1.0 - f["stats"]["logs"] / max(1, b["stats"]["logs"]))
        d = f["points"] - b["points"]
        tot_d += d
        mark = " *BKS*" if f["vs_bks"] > 1e-6 else ""
        print(
            f"{b['file']:<28} {b['stats']['mips']:>9.2f} {f['stats']['mips']:>9.2f} {sp:>7.2f}x {log_skip:>8.1f}% {f['stats']['exps']:>5d} | "
            f"{b['points']:>9.4f} {f['points']:>9.4f} {d:>+8.4f} {f['vs_bks']:>+8.4f}{mark}",
            flush=True,
        )
    print("-" * 116)
    print(f"Summary Lever 3: Avg Speedup={sum(sp_list)/len(sp_list):.2f}x | Total Delta={tot_d:+.4f} ({sum(1 for b,f in zip(base,fast) if f['points']>b['points'])}/6 wins)", flush=True)
    out = {"base": base, "fast": fast}
    (OUT_DIR / "v08_lever3.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def run_lever1() -> Dict:
    # 15 tests: 5 gain + 5 risk + 5 mixed
    tests = sorted([k for k, v in BKS.items() if v["family"] in ("gain", "risk", "mixed")])
    # First run 6 representative G+R+M tests across full alpha_floor grid to pick best floor, then full 15 tests on top variants!
    rep6_grm = [
        "test_02_gain_n295.in", "test_05_gain_n500.in",
        "test_14_risk_n460.in", "test_15_risk_n500.in",
        "test_21_mixed_n230.in", "test_25_mixed_n500.in",
    ]
    print("\n=== LEVER 1A: ALPHA_COST / BETA_DISP FLOOR SWEEP (6 REP G+R+M TESTS, 4.65s) ===", flush=True)
    sweep_cfgs = [
        ("v06_clean",       ["--fast-metro", "0"]),
        ("ac085_bd08",      ["--ac-floor", "0.85", "--bd-floor", "0.08"]),
        ("ac100_bd10",      ["--ac-floor", "1.00", "--bd-floor", "0.10"]),
        ("ac115_bd12",      ["--ac-floor", "1.15", "--bd-floor", "0.12"]),
        ("ac100_bd14_ad24", ["--ac-floor", "1.00", "--bd-floor", "0.14", "--k-mode", "2"]),
        ("ac100_bd14_ad24_sh", ["--ac-floor", "1.00", "--bd-floor", "0.14", "--k-mode", "2", "--sharp-pick", "1"]),
        ("ac100_bd10_ad20_sh", ["--ac-floor", "1.00", "--bd-floor", "0.10", "--k-mode", "1", "--sharp-pick", "1"]),
        ("ac115_bd14_ad24_sh", ["--ac-floor", "1.15", "--bd-floor", "0.14", "--k-mode", "2", "--sharp-pick", "1"]),
    ]
    sweep_res = {}
    for cname, cargs in sweep_cfgs:
        res = run_batch(rep6_grm, cargs, workers=4)
        sweep_res[cname] = res
        tot = sum(r["points"] for r in res)
        d0 = tot - sum(r["points"] for r in sweep_res["v06_clean"])
        beats_bks = [r["file"] for r in res if r["vs_bks"] > 1e-6]
        print(f"  {cname:<22} Sum6={tot:8.4f} Delta={d0:+7.4f} | BKS_beats={beats_bks}", flush=True)

    # Pick top 2 Lever-1 configs + v06_clean and run on ALL 15 (gain + risk + mixed) tests!
    ranked = sorted(
        [(cn, sum(r["points"] for r in rs)) for cn, rs in sweep_res.items() if cn != "v06_clean"],
        key=lambda x: -x[1],
    )
    top2 = [ranked[0][0], ranked[1][0]]
    cfg_map = dict(sweep_cfgs)
    print(f"\n=== LEVER 1B: FULL 15-TEST CONFIRMATION (5 gain + 5 risk + 5 mixed) FOR v06_clean vs {top2} ===", flush=True)
    full15 = {}
    for cname in ["v06_clean"] + top2:
        res = run_batch(tests, cfg_map[cname], workers=4)
        full15[cname] = res
        tot = sum(r["points"] for r in res)
        g_s = sum(r["points"] for r in res if r["family"] == "gain")
        r_s = sum(r["points"] for r in res if r["family"] == "risk")
        m_s = sum(r["points"] for r in res if r["family"] == "mixed")
        bks_hits = [(r["file"], round(r["vs_bks"], 4)) for r in res if r["vs_bks"] > 1e-6]
        d0 = tot - sum(r["points"] for r in full15["v06_clean"])
        print(f"  {cname:<22} Total15={tot:8.4f} (d={d0:+7.4f}) | gain={g_s:7.3f} risk={r_s:7.3f} mixed={m_s:7.3f} | >BKS={bks_hits}", flush=True)

    out = {"sweep6": sweep_res, "full15": full15, "top2": top2}
    (OUT_DIR / "v08_lever1.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def run_lever2() -> Dict:
    # 10 representative Regime-2 + borderline tests:
    # 3 dense_dag + 2 sparse_path + 2 tight_budget + 2 heavy_tail + 2 mixed (with cuts) -> 10 tests
    tests = [
        "test_18_dense_dag_n350.in",
        "test_19_dense_dag_n430.in",
        "test_20_dense_dag_n500.in",
        "stress_02_sparse_n350.in",
        "stress_04_sparse_n500.in",
        "test_09_tight_budget_n410.in",
        "test_10_tight_budget_n500.in",
        "stress_06_heavytail_n380.in",
        "stress_07_heavytail_n450.in",
        "test_21_mixed_n230.in",
        "test_23_mixed_n410.in",
    ]
    cfgs = [
        ("1xSA_v06Beam",       ["--r2-runs", "1"]),
        ("1xSA_Beam384",       ["--r2-runs", "1", "--beam-w", "384", "--beam-ms", "220"]),
        ("3xSA_Xov_Beam384",   ["--r2-runs", "3", "--beam-w", "384", "--beam-ms", "220"]),
        ("3xSA_Xov_Beam512",   ["--r2-runs", "3", "--beam-w", "512", "--beam-ms", "240"]),
        ("4xSA_Xov_Beam384",   ["--r2-runs", "4", "--beam-w", "384", "--beam-ms", "220"]),
    ]
    print("\n=== LEVER 2: REGIME 2 (WIDE BEAM + MULTI-BASIN + COMMON-CUT CROSSOVER, 11 TESTS, 4.65s) ===", flush=True)
    res_map = {}
    for cname, cargs in cfgs:
        res = run_batch(tests, cargs, workers=4)
        res_map[cname] = res
        tot = sum(r["points"] for r in res)
        d0 = tot - sum(r["points"] for r in res_map["1xSA_v06Beam"])
        xsum = sum(r["stats"].get("xgain", 0.0) for r in res)
        bms = max(r["stats"].get("beam_ms", 0.0) for r in res)
        bks_hits = [(r["file"], round(r["vs_bks"], 4)) for r in res if r["vs_bks"] > 1e-6]
        print(f"  {cname:<20} Sum11={tot:8.4f} (d={d0:+7.4f}) | XovSum={xsum:+.4f} MaxBeamMs={bms:5.1f} | >BKS={bks_hits}", flush=True)

    print(f"\n{'Test':<28} {'Fam':<12} {'1x_v06':>8} {'1x_B384':>8} {'3x_B384':>8} {'3x_B512':>8} {'4x_B384':>8} | {'BestD':>7} {'Xov3_384':>8} {'BKS':>8}")
    print("-" * 124)
    for i, t in enumerate(tests):
        r0 = res_map["1xSA_v06Beam"][i]
        r1 = res_map["1xSA_Beam384"][i]
        r3a = res_map["3xSA_Xov_Beam384"][i]
        r3b = res_map["3xSA_Xov_Beam512"][i]
        r4 = res_map["4xSA_Xov_Beam384"][i]
        best_d = max(r1["points"], r3a["points"], r3b["points"], r4["points"]) - r0["points"]
        print(
            f"{t:<28} {r0['family']:<12} {r0['points']:>8.4f} {r1['points']:>8.4f} {r3a['points']:>8.4f} "
            f"{r3b['points']:>8.4f} {r4['points']:>8.4f} | {best_d:>+7.4f} {r3a['stats'].get('xgain',0):>+8.4f} {r0['bks']:>8.4f}",
            flush=True,
        )

    (OUT_DIR / "v08_lever2.json").write_text(json.dumps(res_map, indent=2), encoding="utf-8")
    return res_map


def run_lever4(best_l1_args: List[str]) -> Dict:
    # 12 tests: 6 Regime-1 (2 gain + 2 risk + 2 loose mixed) + 6 Regime-2 (2 dense_dag + 2 sparse + 1 tight_pruned + 1 heavy_tail)
    r1_tests = [
        "test_02_gain_n295.in", "test_05_gain_n500.in",
        "test_14_risk_n460.in", "test_15_risk_n500.in",
        "test_24_mixed_n465.in", "test_25_mixed_n500.in",
    ]
    r2_tests = [
        "test_18_dense_dag_n350.in", "test_20_dense_dag_n500.in",
        "stress_02_sparse_n350.in", "stress_04_sparse_n500.in",
        "test_09_tight_budget_n410.in", "stress_06_heavytail_n380.in",
    ]
    tests = r1_tests + r2_tests
    base_args = best_l1_args + ["--fast-metro", "1", "--eject", "0"]
    print(f"\n=== LEVER 4: Eq4 (NO Cyc3, NO eject25) ON TOP OF LEVER 1 + LEVER 3 (12 TESTS, 4.65s) ===", flush=True)
    print(f"  Base args: {base_args}", flush=True)
    no_eq4_r1 = run_batch(r1_tests, base_args + ["--eq4", "0", "--r2-runs", "1"], workers=4)
    eq4_r1 = run_batch(r1_tests, base_args + ["--eq4", "1", "--r2-runs", "1"], workers=4)
    no_eq4_r2 = run_batch(r2_tests, base_args + ["--eq4", "0", "--r2-runs", "3", "--beam-w", "384", "--beam-ms", "220"], workers=4)
    eq4_r2 = run_batch(r2_tests, base_args + ["--eq4", "1", "--r2-runs", "3", "--beam-w", "384", "--beam-ms", "220"], workers=4)

    print(f"{'Test':<28} {'Reg':<4} {'NoEq4':>9} {'WithEq4':>9} {'Delta':>8} {'vsBKS_No':>9} {'vsBKS_Eq4':>9} | {'MIPS_No':>7} {'MIPS_Eq4':>8}")
    print("-" * 108)
    for reg, a_list, b_list in [("R1", no_eq4_r1, eq4_r1), ("R2", no_eq4_r2, eq4_r2)]:
        for a, b in zip(a_list, b_list):
            d = b["points"] - a["points"]
            print(
                f"{a['file']:<28} {reg:<4} {a['points']:>9.4f} {b['points']:>9.4f} {d:>+8.4f} "
                f"{a['vs_bks']:>+9.4f} {b['vs_bks']:>+9.4f} | {a['stats']['mips']:>7.2f} {b['stats']['mips']:>8.2f}",
                flush=True,
            )
    d_r1 = sum(b["points"] - a["points"] for a, b in zip(no_eq4_r1, eq4_r1))
    d_r2 = sum(b["points"] - a["points"] for a, b in zip(no_eq4_r2, eq4_r2))
    print("-" * 108)
    print(f"Summary Lever 4: R1 Delta={d_r1:+.4f} | R2 Delta={d_r2:+.4f} | Total12 Delta={d_r1+d_r2:+.4f}", flush=True)
    out = {"base_args": base_args, "no_eq4_r1": no_eq4_r1, "eq4_r1": eq4_r1, "no_eq4_r2": no_eq4_r2, "eq4_r2": eq4_r2}
    (OUT_DIR / "v08_lever4.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--lever", choices=["1", "2", "3", "4", "all"], default="all")
    args = parser.parse_args()

    if args.lever in ("3", "all"):
        run_lever3()
    l1_best = ["--ac-floor", "1.00", "--bd-floor", "0.14", "--k-mode", "2", "--sharp-pick", "1"]
    if args.lever in ("1", "all"):
        l1 = run_lever1()
        cfg_lookup = {
            "ac085_bd08": ["--ac-floor", "0.85", "--bd-floor", "0.08"],
            "ac100_bd10": ["--ac-floor", "1.00", "--bd-floor", "0.10"],
            "ac115_bd12": ["--ac-floor", "1.15", "--bd-floor", "0.12"],
            "ac100_bd14_ad24": ["--ac-floor", "1.00", "--bd-floor", "0.14", "--k-mode", "2"],
            "ac100_bd14_ad24_sh": ["--ac-floor", "1.00", "--bd-floor", "0.14", "--k-mode", "2", "--sharp-pick", "1"],
            "ac100_bd10_ad20_sh": ["--ac-floor", "1.00", "--bd-floor", "0.10", "--k-mode", "1", "--sharp-pick", "1"],
            "ac115_bd14_ad24_sh": ["--ac-floor", "1.15", "--bd-floor", "0.14", "--k-mode", "2", "--sharp-pick", "1"],
        }
        best_name = max(l1["top2"], key=lambda cn: sum(r["points"] for r in l1["full15"][cn]))
        l1_best = cfg_lookup[best_name]
    if args.lever in ("2", "all"):
        run_lever2()
    if args.lever in ("4", "all"):
        run_lever4(l1_best)


if __name__ == "__main__":
    main()
