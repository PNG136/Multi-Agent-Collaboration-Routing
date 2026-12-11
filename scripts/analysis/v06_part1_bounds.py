#!/usr/bin/env python3
"""v06 Phase A (Part 1.1): Full bounds & log-gap decomposition of v05 vs v04_clean
on 25 standard generated tests, 8 stress tests, and 25 CF preliminary logs."""

from __future__ import annotations

import json
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "scripts" / "bounds"))
import math_bounds as mb  # noqa: E402

CF_DIR = ROOT / "reports" / "cf_logs"
BENCH_V04 = ROOT / "scripts" / "analysis" / "bench_v04_clean_bun.json"
BENCH_V05 = ROOT / "scripts" / "analysis" / "bench_v05_bun.json"
STRESS_V05 = ROOT / "scripts" / "analysis" / "stress_v05_bun.json"
BOUNDS_V05 = ROOT / "reports" / "bounds" / "20261209_2222_v05_bounds.json"
OUT_JSON = ROOT / "scripts" / "analysis" / "v06_part1_bounds.json"

RE_CF_LINE = re.compile(
    r"^#(\d+):\s+(\S+)\s+\[(\d+)ms,\s+(\d+)MB\]:\s+points\s+([0-9.]+)\s+score\s+([0-9.]+)"
)
RE_DETAIL = re.compile(
    r"Points=([0-9.]+)\s*\|\s*Q=([0-9.]+)\s*\|\s*G=([0-9.]+)\s*\|\s*Cost=(\d+)/(\d+).*?\|\s*E=([0-9.]+)"
)


def parse_cf_log(path: Path):
    res = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        m = RE_CF_LINE.match(line.strip())
        if m:
            tid = int(m.group(1))
            res[tid] = {
                "status": m.group(2),
                "time_ms": int(m.group(3)),
                "mem_mb": int(m.group(4)),
                "score": float(m.group(6)),
            }
    return res


def parse_detail(detail: str, U: float):
    m = RE_DETAIL.search(detail)
    assert m, f"Cannot parse detail: {detail}"
    return {
        "points": float(m.group(1)),
        "Q": float(m.group(2)),
        "G": float(m.group(3)),
        "cost": int(m.group(4)),
        "B": int(m.group(5)),
        "E": float(m.group(6)),
        "U": U,
    }


def analyze_cf():
    logs = {
        "v01": parse_cf_log(CF_DIR / "sub_v01_857.241.txt"),
        "v02": parse_cf_log(CF_DIR / "sub_v02_874.314.txt"),
        "v03_fix": parse_cf_log(CF_DIR / "sub_v03_fix_878.222.txt"),
        "v04_clean": parse_cf_log(CF_DIR / "sub_v04_clean_878.91.txt"),
        "v05": parse_cf_log(CF_DIR / "sub_v05_889.673.txt"),
    }
    print("=== 1. CF PRELIMINARY 25-TEST SUMMARY (v04_clean -> v05) ===")
    v4 = logs["v04_clean"]
    v5 = logs["v05"]
    tot4 = sum(v4[t]["score"] for t in range(1, 26))
    tot5 = sum(v5[t]["score"] for t in range(1, 26))
    wins5 = sum(1 for t in range(1, 26) if v5[t]["score"] > v4[t]["score"] + 1e-9)
    ties = sum(1 for t in range(1, 26) if abs(v5[t]["score"] - v4[t]["score"]) <= 1e-9)
    losses5 = 25 - wins5 - ties
    print(f"  v04_clean: {tot4:.4f} | v05: {tot5:.4f} | Delta={tot5 - tot4:+.4f} | W/L/T={wins5}/{losses5}/{ties}")
    early = [(t, v5[t]["time_ms"], v5[t]["score"] - v4[t]["score"]) for t in range(1, 26) if v5[t]["time_ms"] < 4500]
    print(f"  v05 early (<4500ms CPU): {early}")
    top_gains = sorted([(v5[t]["score"] - v4[t]["score"], t) for t in range(1, 26)], reverse=True)
    print("  Top 5 CF gains:", [(f"#{t}", f"{d:+.4f}") for d, t in top_gains[:5]])
    print("  Bottom 5 CF deltas:", [(f"#{t}", f"{d:+.4f}") for d, t in top_gains[-5:]])
    return {"v04_total": tot4, "v05_total": tot5, "delta": tot5 - tot4, "early": early}


def analyze_generated():
    b4 = {r["file"]: r for r in json.loads(BENCH_V04.read_text(encoding="utf-8"))["records"]}
    b5 = json.loads(BENCH_V05.read_text(encoding="utf-8"))["records"]
    # Also load modular v05 bounds JSON if available for comparison
    mod_bounds = json.loads(BOUNDS_V05.read_text(encoding="utf-8"))
    mod_tot = mod_bounds["overall_generated"]["sum_score"]

    print("\n=== 2. 25 GENERATED TESTS: v05 (Bundled) vs v04_clean (Bundled) + UB_tight & LOG-GAP ===")
    print(f"  (Note: Modular v05 bounds report sum_score = {mod_tot:.4f})")
    print(f"{'#':>2} | {'File':<28} | {'Grp':<12} | {'N':>3} | {'v04':>7} | {'v05':>7} | {'d54':>6} | {'UB_ti':>7} | {'Rat5%':>6} | {'Gap5':>6} | {'Gap_G':>6} | {'Gap_C':>6} | {'Gap_E':>6} | {'TotLg':>6} | {'Dom':<4}")
    print("-" * 145)

    per_test = []
    by_grp = defaultdict(list)

    for rec5 in b5:
        fn = rec5["file"]
        grp = rec5["group"]
        if grp == "samples":
            continue
        rec4 = b4[fn]
        in_path = ROOT / "tests" / "generated" / fn
        inst = mb.parse_instance(in_path)
        ub = mb.compute_problem_bounds(inst)

        s4 = parse_detail(rec4["detail"], inst.U)
        s5 = parse_detail(rec5["detail"], inst.U)
        g4 = mb.compute_log_gap_decomposition(ub, s4)
        g5 = mb.compute_log_gap_decomposition(ub, s5)

        gaps5 = {"G": g5["gap_G"], "Cost": g5["gap_Cost"], "E": g5["gap_E"]}
        dom5 = max(gaps5, key=gaps5.get) if g5["total_log_gap"] > 1e-6 else "OPT"

        entry = {
            "file": fn,
            "group": grp,
            "N": inst.N,
            "M": inst.M,
            "UB_tight": ub["UB_tight"],
            "subtours_UB3": ub["subtours_UB3"],
            "C_LB_over_B": ub["C_LB_over_B"],
            "pruned_arcs_pct": ub["pruned_arcs_pct"],
            "v04_score": rec4["score"],
            "v05_score": rec5["score"],
            "delta": rec5["score"] - rec4["score"],
            "v04_ratio_pct": g4["ratio_pct"],
            "v05_ratio_pct": g5["ratio_pct"],
            "v04_abs_gap": ub["UB_tight"] - rec4["score"],
            "v05_abs_gap": ub["UB_tight"] - rec5["score"],
            "v04_gap_G": g4["gap_G"],
            "v04_gap_Cost": g4["gap_Cost"],
            "v04_gap_E": g4["gap_E"],
            "v04_tot_lg": g4["total_log_gap"],
            "v05_gap_G": g5["gap_G"],
            "v05_gap_Cost": g5["gap_Cost"],
            "v05_gap_E": g5["gap_E"],
            "v05_tot_lg": g5["total_log_gap"],
            "v05_cost_pct": 100.0 * s5["cost"] / float(inst.B),
            "dom": dom5,
        }
        per_test.append(entry)
        by_grp[grp].append(entry)

        print(
            f"{rec5['index']-2:>2} | {fn:<28} | {grp:<12} | {inst.N:>3} | {rec4['score']:7.3f} | {rec5['score']:7.3f} | "
            f"{entry['delta']:+6.3f} | {ub['UB_tight']:7.3f} | {g5['ratio_pct']:5.2f}% | {entry['v05_abs_gap']:6.3f} | "
            f"{g5['gap_G']:6.4f} | {g5['gap_Cost']:6.4f} | {g5['gap_E']:6.4f} | {g5['total_log_gap']:6.4f} | {dom5:<4}"
        )

    print("\n=== 2b. PER-GROUP BREAKDOWN (25 GENERATED TESTS) ===")
    print(f"{'Group':<13} | {'v04':>7} | {'v05':>7} | {'d54':>7} | {'UB_ti':>7} | {'Rat4%':>6} | {'Rat5%':>6} | {'SumGap5':>7} | {'Share%':>6} | {'G5':>6}({'dG':>7}) | {'C5':>6}({'dC':>7}) | {'E5':>6}({'dE':>7})")
    print("-" * 136)
    tot_gap5 = sum(x["v05_abs_gap"] for x in per_test)
    grp_summary = {}
    for g in ["gain", "tight_budget", "risk", "dense_dag", "mixed"]:
        items = by_grp[g]
        s4m = statistics.mean(x["v04_score"] for x in items)
        s5m = statistics.mean(x["v05_score"] for x in items)
        dsum = sum(x["delta"] for x in items)
        ubm = statistics.mean(x["UB_tight"] for x in items)
        r4 = statistics.mean(x["v04_ratio_pct"] for x in items)
        r5 = statistics.mean(x["v05_ratio_pct"] for x in items)
        sg5 = sum(x["v05_abs_gap"] for x in items)
        sh = 100.0 * sg5 / tot_gap5
        gg5 = statistics.mean(x["v05_gap_G"] for x in items)
        gc5 = statistics.mean(x["v05_gap_Cost"] for x in items)
        ge5 = statistics.mean(x["v05_gap_E"] for x in items)
        dgg = gg5 - statistics.mean(x["v04_gap_G"] for x in items)
        dgc = gc5 - statistics.mean(x["v04_gap_Cost"] for x in items)
        dge = ge5 - statistics.mean(x["v04_gap_E"] for x in items)
        grp_summary[g] = {
            "v04_avg": s4m, "v05_avg": s5m, "delta_sum": dsum, "ub_avg": ubm,
            "v04_ratio": r4, "v05_ratio": r5, "sum_abs_gap": sg5, "gap_share_pct": sh,
            "gap_G": gg5, "gap_Cost": gc5, "gap_E": ge5,
            "d_gap_G": dgg, "d_gap_Cost": dgc, "d_gap_E": dge,
        }
        print(
            f"{g:<13} | {s4m:7.3f} | {s5m:7.3f} | {dsum:+7.3f} | {ubm:7.3f} | {r4:5.2f}% | {r5:5.2f}% | "
            f"{sg5:7.3f} | {sh:5.1f}% | {gg5:6.4f}({dgg:+7.4f}) | {gc5:6.4f}({dgc:+7.4f}) | {ge5:6.4f}({dge:+7.4f})"
        )

    tot4 = sum(x["v04_score"] for x in per_test)
    tot5 = sum(x["v05_score"] for x in per_test)
    tot_ub = sum(x["UB_tight"] for x in per_test)
    gg5 = statistics.mean(x["v05_gap_G"] for x in per_test)
    gc5 = statistics.mean(x["v05_gap_Cost"] for x in per_test)
    ge5 = statistics.mean(x["v05_gap_E"] for x in per_test)
    dgg = gg5 - statistics.mean(x["v04_gap_G"] for x in per_test)
    dgc = gc5 - statistics.mean(x["v04_gap_Cost"] for x in per_test)
    dge = ge5 - statistics.mean(x["v04_gap_E"] for x in per_test)
    print("-" * 136)
    print(
        f"{'ALL GEN (25)':<13} | {tot4/25:7.3f} | {tot5/25:7.3f} | {tot5-tot4:+7.3f} | {tot_ub/25:7.3f} | "
        f"{statistics.mean(x['v04_ratio_pct'] for x in per_test):5.2f}% | "
        f"{statistics.mean(x['v05_ratio_pct'] for x in per_test):5.2f}% | "
        f"{tot_gap5:7.3f} | 100.0% | {gg5:6.4f}({dgg:+7.4f}) | {gc5:6.4f}({dgc:+7.4f}) | {ge5:6.4f}({dge:+7.4f})"
    )
    print(f"  Sum(v04)={tot4:.4f}, Sum(v05)={tot5:.4f} ({tot5-tot4:+.4f}), Sum(UB_tight)={tot_ub:.4f}, Headroom={tot_ub-tot5:.4f} pts ({100*tot5/tot_ub:.2f}% of sum UB)")

    print("\n=== 2c. BY SIZE BUCKET (25 GENERATED TESTS) ===")
    for label, cond in [("N < 250", lambda x: x["N"] < 250), ("250 <= N < 400", lambda x: 250 <= x["N"] < 400), ("400 <= N <= 500", lambda x: 400 <= x["N"] <= 500)]:
        items = [x for x in per_test if cond(x)]
        sg = sum(x["v05_abs_gap"] for x in items)
        print(
            f"  {label:<16} (n={len(items):2d}): d54={sum(x['delta'] for x in items):+6.3f} | "
            f"Rat5={statistics.mean(x['v05_ratio_pct'] for x in items):5.2f}% | "
            f"SumGap5={sg:6.3f} ({100*sg/tot_gap5:4.1f}%) | "
            f"G5={statistics.mean(x['v05_gap_G'] for x in items):.4f}, "
            f"C5={statistics.mean(x['v05_gap_Cost'] for x in items):.4f}, "
            f"E5={statistics.mean(x['v05_gap_E'] for x in items):.4f}"
        )

    return {"per_test": per_test, "group_summary": grp_summary, "tot4": tot4, "tot5": tot5, "tot_ub": tot_ub}


def analyze_stress():
    recs = json.loads(STRESS_V05.read_text(encoding="utf-8"))["records"]
    print("\n=== 3. 8 STRESS TESTS (sparse_path + heavy_tail): v05 vs v04_clean + UB_tight & LOG-GAP ===")
    print(f"{'#':>2} | {'File':<28} | {'Family':<11} | {'N':>3} | {'v04':>7} | {'v05':>7} | {'d54':>6} | {'UB_ti':>7} | {'Rat5%':>6} | {'Gap5':>6} | {'Gap_G':>6} | {'Gap_C':>6} | {'Gap_E':>6} | {'TotLg':>6} | {'Dom':<4}")
    print("-" * 145)

    per_test = []
    by_fam = defaultdict(list)

    for idx, rec in enumerate(recs, 1):
        fn = rec["file"]
        fam = rec["family"]
        in_path = ROOT / "scripts" / "analysis" / "stress_tests" / fn
        inst = mb.parse_instance(in_path)
        ub = mb.compute_problem_bounds(inst)

        s4 = parse_detail(rec["v04_detail"], inst.U)
        s5 = parse_detail(rec["v05_detail"], inst.U)
        g4 = mb.compute_log_gap_decomposition(ub, s4)
        g5 = mb.compute_log_gap_decomposition(ub, s5)

        gaps5 = {"G": g5["gap_G"], "Cost": g5["gap_Cost"], "E": g5["gap_E"]}
        dom5 = max(gaps5, key=gaps5.get)

        entry = {
            "file": fn,
            "family": fam,
            "N": inst.N,
            "M": inst.M,
            "UB_tight": ub["UB_tight"],
            "subtours_UB3": ub["subtours_UB3"],
            "C_LB_over_B": ub["C_LB_over_B"],
            "v04_score": rec["v04_score"],
            "v05_score": rec["v05_score"],
            "delta": rec["v05_score"] - rec["v04_score"],
            "v04_ratio_pct": g4["ratio_pct"],
            "v05_ratio_pct": g5["ratio_pct"],
            "v04_abs_gap": ub["UB_tight"] - rec["v04_score"],
            "v05_abs_gap": ub["UB_tight"] - rec["v05_score"],
            "v04_gap_G": g4["gap_G"],
            "v04_gap_Cost": g4["gap_Cost"],
            "v04_gap_E": g4["gap_E"],
            "v05_gap_G": g5["gap_G"],
            "v05_gap_Cost": g5["gap_Cost"],
            "v05_gap_E": g5["gap_E"],
            "v05_tot_lg": g5["total_log_gap"],
            "dom": dom5,
        }
        per_test.append(entry)
        by_fam[fam].append(entry)

        print(
            f"{idx:>2} | {fn:<28} | {fam:<11} | {inst.N:>3} | {rec['v04_score']:7.3f} | {rec['v05_score']:7.3f} | "
            f"{entry['delta']:+6.3f} | {ub['UB_tight']:7.3f} | {g5['ratio_pct']:5.2f}% | {entry['v05_abs_gap']:6.3f} | "
            f"{g5['gap_G']:6.4f} | {g5['gap_Cost']:6.4f} | {g5['gap_E']:6.4f} | {g5['total_log_gap']:6.4f} | {dom5:<4}"
        )

    tot_gap5 = sum(x["v05_abs_gap"] for x in per_test)
    print("\n=== 3b. PER-FAMILY SUMMARY (8 STRESS TESTS) ===")
    fam_summary = {}
    for fam in ["sparse_path", "heavy_tail"]:
        items = by_fam[fam]
        s4m = statistics.mean(x["v04_score"] for x in items)
        s5m = statistics.mean(x["v05_score"] for x in items)
        dsum = sum(x["delta"] for x in items)
        ubm = statistics.mean(x["UB_tight"] for x in items)
        r4 = statistics.mean(x["v04_ratio_pct"] for x in items)
        r5 = statistics.mean(x["v05_ratio_pct"] for x in items)
        sg5 = sum(x["v05_abs_gap"] for x in items)
        gg5 = statistics.mean(x["v05_gap_G"] for x in items)
        gc5 = statistics.mean(x["v05_gap_Cost"] for x in items)
        ge5 = statistics.mean(x["v05_gap_E"] for x in items)
        dgg = gg5 - statistics.mean(x["v04_gap_G"] for x in items)
        dgc = gc5 - statistics.mean(x["v04_gap_Cost"] for x in items)
        dge = ge5 - statistics.mean(x["v04_gap_E"] for x in items)
        fam_summary[fam] = {
            "v04_avg": s4m, "v05_avg": s5m, "delta_sum": dsum, "ub_avg": ubm,
            "v04_ratio": r4, "v05_ratio": r5, "sum_abs_gap": sg5,
            "gap_G": gg5, "gap_Cost": gc5, "gap_E": ge5,
        }
        print(
            f"  {fam:<12}: v04={s4m:6.3f} -> v05={s5m:6.3f} (sum d={dsum:+6.3f}) | UB={ubm:6.3f} | "
            f"Rat={r4:5.2f}%->{r5:5.2f}% | SumGap={sg5:6.3f} ({100*sg5/tot_gap5:4.1f}%) | "
            f"G={gg5:.4f}({dgg:+.4f}), C={gc5:.4f}({dgc:+.4f}), E={ge5:.4f}({dge:+.4f})"
        )
    tot4 = sum(x["v04_score"] for x in per_test)
    tot5 = sum(x["v05_score"] for x in per_test)
    tot_ub = sum(x["UB_tight"] for x in per_test)
    print(f"  ALL STRESS (8): v04={tot4:.4f} -> v05={tot5:.4f} ({tot5-tot4:+.4f}) | UB={tot_ub:.4f} ({100*tot5/tot_ub:.2f}%) | Headroom={tot_ub-tot5:.4f}")

    return {"per_test": per_test, "family_summary": fam_summary, "tot4": tot4, "tot5": tot5, "tot_ub": tot_ub}


def main():
    cf = analyze_cf()
    gen = analyze_generated()
    stress = analyze_stress()
    OUT_JSON.write_text(json.dumps({"cf": cf, "generated": gen, "stress": stress}, indent=2), encoding="utf-8")
    print(f"\nSaved to {OUT_JSON}")


if __name__ == "__main__":
    main()
