#!/usr/bin/env python3
"""Part 1A: Exact UB_tight + Log-Gap Decomposition for v03_fix on calibrated local suite + CF logs analysis."""

from __future__ import annotations

import json
import math
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "scripts" / "bounds"))
import math_bounds as mb  # noqa: E402

CF_DIR = ROOT / "reports" / "cf_logs"
BENCH_FIX = ROOT / "scripts" / "analysis" / "bench_v03_fix_bun.json"
OUT_JSON = ROOT / "scripts" / "analysis" / "v04_part1_bounds_cf.json"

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


def analyze_cf():
    logs = {
        "v01": parse_cf_log(CF_DIR / "sub_v01_857.241.txt"),
        "v02": parse_cf_log(CF_DIR / "sub_v02_874.314.txt"),
        "v03": parse_cf_log(CF_DIR / "sub_v03_847.806.txt"),
        "v03_fix": parse_cf_log(CF_DIR / "sub_v03_fix_878.222.txt"),
    }
    vers = ["v01", "v02", "v03", "v03_fix"]
    print("=== CF PRELIMINARY 25-TEST COMPARISON (v01, v02, v03, v03_fix) ===")
    vbs = {}
    vbs_ver = {}
    for t in range(1, 26):
        best_s = -1.0
        bvs = []
        for v in vers:
            s = logs[v][t]["score"]
            if s > best_s + 1e-9:
                best_s = s
                bvs = [v]
            elif abs(s - best_s) <= 1e-9:
                bvs.append(v)
        vbs[t] = best_s
        vbs_ver[t] = "/".join(bvs)

    vbs_tot = sum(vbs.values())
    for v in vers:
        tot = sum(logs[v][t]["score"] for t in range(1, 26))
        wins = sum(1 for t in range(1, 26) if abs(logs[v][t]["score"] - vbs[t]) <= 1e-9)
        avg_t = statistics.mean(logs[v][t]["time_ms"] for t in range(1, 26))
        max_t = max(logs[v][t]["time_ms"] for t in range(1, 26))
        print(f"  {v:<8}: Total={tot:8.4f} | Gap_to_VBS={tot - vbs_tot:+7.4f} | VBS_Wins={wins:2d}/25 | AvgT={avg_t:6.1f}ms | MaxT={max_t:4d}ms")
    print(f"  {'VBS':<8}: Total={vbs_tot:8.4f}")

    print("\n--- Per-Test CF Table (sorted by v03_fix - VBS) ---")
    print(f"{'T#':>3} | {'v02':>8} | {'v03':>8} | {'v03_fix':>8} | {'VBS':>8} | {'fix-VBS':>8} | {'fix-v02':>8} | {'fix-v03':>8} | {'BestVer':<10} | {'Mem(v2/v3/fx)':<13} | {'T_fx':>5}")
    rows = []
    for t in range(1, 26):
        s2 = logs["v02"][t]["score"]
        s3 = logs["v03"][t]["score"]
        sf = logs["v03_fix"][t]["score"]
        vb = vbs[t]
        rows.append((sf - vb, t, s2, s3, sf, vb))
    rows.sort()
    for diff_vbs, t, s2, s3, sf, vb in rows:
        m2, m3, mf = logs["v02"][t]["mem_mb"], logs["v03"][t]["mem_mb"], logs["v03_fix"][t]["mem_mb"]
        tf = logs["v03_fix"][t]["time_ms"]
        print(f"#{t:>2} | {s2:8.4f} | {s3:8.4f} | {sf:8.4f} | {vb:8.4f} | {diff_vbs:+8.4f} | {sf-s2:+8.4f} | {sf-s3:+8.4f} | {vbs_ver[t]:<10} | {m2:2d}/{m3:2d}/{mf:2d}MB     | {tf:4d}ms")

    # Summary wins/losses of v03_fix vs v02 and vs v03
    w2 = sum(1 for t in range(1, 26) if logs["v03_fix"][t]["score"] > logs["v02"][t]["score"] + 1e-6)
    l2 = sum(1 for t in range(1, 26) if logs["v03_fix"][t]["score"] < logs["v02"][t]["score"] - 1e-6)
    w3 = sum(1 for t in range(1, 26) if logs["v03_fix"][t]["score"] > logs["v03"][t]["score"] + 1e-6)
    l3 = sum(1 for t in range(1, 26) if logs["v03_fix"][t]["score"] < logs["v03"][t]["score"] - 1e-6)
    print(f"\nv03_fix vs v02: W={w2}, L={l2}, T={25-w2-l2}, net={sum(logs['v03_fix'][t]['score']-logs['v02'][t]['score'] for t in range(1,26)):+.4f}")
    print(f"v03_fix vs v03: W={w3}, L={l3}, T={25-w3-l3}, net={sum(logs['v03_fix'][t]['score']-logs['v03'][t]['score'] for t in range(1,26)):+.4f}")
    return {"logs": logs, "vbs": vbs, "vbs_ver": vbs_ver, "vbs_total": vbs_tot}


def analyze_local_bounds():
    bench = json.loads(BENCH_FIX.read_text(encoding="utf-8"))
    recs = bench["records"]

    print("\n=== LOCAL CALIBRATED SUITE: v03_fix vs UB_tight & LOG-GAP DECOMPOSITION ===")
    print(f"{'#':>2} | {'File':<28} | {'Grp':<12} | {'N':>3} | {'Score':>7} | {'UB_ti':>7} | {'Ratio%':>6} | {'Gap_G':>6} | {'Gap_C':>6} | {'Gap_E':>6} | {'TotGap':>6} | {'Dom':<5} | {'Subt':>4}")
    print("-" * 128)

    per_test = []
    by_grp = defaultdict(list)

    for rec in recs:
        fn = rec["file"]
        grp = rec["group"]
        in_path = (ROOT / "tests" / "samples" / fn) if grp == "samples" else (ROOT / "tests" / "generated" / fn)
        inst = mb.parse_instance(in_path)
        b = mb.compute_problem_bounds(inst)

        md = RE_DETAIL.search(rec["detail"])
        assert md, f"Cannot parse detail: {rec['detail']}"
        sol_eval = {
            "points": rec["score"],
            "Q": float(md.group(2)),
            "G": float(md.group(3)),
            "cost": int(md.group(4)),
            "E": float(md.group(6)),
            "U": inst.U,
        }
        gap = mb.compute_log_gap_decomposition(b, sol_eval)
        gaps = {"G": gap["gap_G"], "Cost": gap["gap_Cost"], "E": gap["gap_E"]}
        dom = max(gaps, key=gaps.get) if gap["total_log_gap"] > 1e-6 else "OPT"

        entry = {
            "file": fn,
            "group": grp,
            "N": inst.N,
            "M": inst.M,
            "score": rec["score"],
            "UB1": b["UB1"],
            "UB2": b["UB2"],
            "UB3": b["UB3"],
            "UB_tight": b["UB_tight"],
            "ratio_pct": gap["ratio_pct"],
            "gap_G": gap["gap_G"],
            "gap_Cost": gap["gap_Cost"],
            "gap_E": gap["gap_E"],
            "total_log_gap": gap["total_log_gap"],
            "dom": dom,
            "C_LB_over_B": b["C_LB_over_B"],
            "cost_over_B": sol_eval["cost"] / float(inst.B),
            "pruned_arcs_pct": b["pruned_arcs_pct"],
            "tightening_pct": b["tightening_pct"],
            "pinned_nodes": b["pinned_nodes"],
            "subtours_UB3": b["subtours_UB3"],
            "subtours_G_AP": b["subtours_G_AP"],
            "abs_gap_ub_tight": b["UB_tight"] - rec["score"],
        }
        per_test.append(entry)
        by_grp[grp].append(entry)

        print(
            f"{rec['index']:>2} | {fn:<28} | {grp:<12} | {inst.N:>3} | {rec['score']:7.3f} | {b['UB_tight']:7.3f} | "
            f"{gap['ratio_pct']:5.2f}% | {gap['gap_G']:6.4f} | {gap['gap_Cost']:6.4f} | {gap['gap_E']:6.4f} | "
            f"{gap['total_log_gap']:6.4f} | {dom:<5} | {b['subtours_UB3']:>4}"
        )

    print("\n=== PER-GROUP SUMMARY (25 GENERATED TESTS) ===")
    print(f"{'Group':<13} | {'Score':>7} | {'UB_ti':>7} | {'Ratio%':>6} | {'AbsGap':>6} | {'Gap_G':>6} ({'%G':>4}) | {'Gap_C':>6} ({'%C':>4}) | {'Gap_E':>6} ({'%E':>4}) | {'TotGap':>6}")
    print("-" * 105)
    grp_summary = {}
    for g in ["gain", "tight_budget", "risk", "dense_dag", "mixed"]:
        items = by_grp[g]
        avg_sc = statistics.mean(x["score"] for x in items)
        avg_ub = statistics.mean(x["UB_tight"] for x in items)
        avg_rat = statistics.mean(x["ratio_pct"] for x in items)
        avg_abs = statistics.mean(x["abs_gap_ub_tight"] for x in items)
        gg = statistics.mean(x["gap_G"] for x in items)
        gc = statistics.mean(x["gap_Cost"] for x in items)
        ge = statistics.mean(x["gap_E"] for x in items)
        gt = statistics.mean(x["total_log_gap"] for x in items)
        pg = 100.0 * gg / gt if gt > 0 else 0.0
        pc = 100.0 * gc / gt if gt > 0 else 0.0
        pe = 100.0 * ge / gt if gt > 0 else 0.0
        grp_summary[g] = {
            "avg_score": avg_sc, "avg_ub_tight": avg_ub, "avg_ratio_pct": avg_rat,
            "avg_abs_gap": avg_abs, "gap_G": gg, "gap_Cost": gc, "gap_E": ge, "total_log_gap": gt,
            "pct_G": pg, "pct_Cost": pc, "pct_E": pe,
        }
        print(f"{g:<13} | {avg_sc:7.3f} | {avg_ub:7.3f} | {avg_rat:5.2f}% | {avg_abs:6.3f} | {gg:6.4f} ({pg:4.1f}) | {gc:6.4f} ({pc:4.1f}) | {ge:6.4f} ({pe:4.1f}) | {gt:6.4f}")

    gen_items = [x for x in per_test if x["group"] != "samples"]
    avg_sc = statistics.mean(x["score"] for x in gen_items)
    avg_ub = statistics.mean(x["UB_tight"] for x in gen_items)
    avg_rat = statistics.mean(x["ratio_pct"] for x in gen_items)
    avg_abs = statistics.mean(x["abs_gap_ub_tight"] for x in gen_items)
    gg = statistics.mean(x["gap_G"] for x in gen_items)
    gc = statistics.mean(x["gap_Cost"] for x in gen_items)
    ge = statistics.mean(x["gap_E"] for x in gen_items)
    gt = statistics.mean(x["total_log_gap"] for x in gen_items)
    print("-" * 105)
    print(f"{'ALL GEN (25)':<13} | {avg_sc:7.3f} | {avg_ub:7.3f} | {avg_rat:5.2f}% | {avg_abs:6.3f} | {gg:6.4f} ({100*gg/gt:4.1f}) | {gc:6.4f} ({100*gc/gt:4.1f}) | {ge:6.4f} ({100*ge/gt:4.1f}) | {gt:6.4f}")
    print(f"Total Score (25 gen) = {sum(x['score'] for x in gen_items):.4f} / Total UB_tight = {sum(x['UB_tight'] for x in gen_items):.4f} ({100*sum(x['score'] for x in gen_items)/sum(x['UB_tight'] for x in gen_items):.2f}%)")

    # Size bucket breakdown
    print("\n=== BY SIZE BUCKET (25 GENERATED TESTS) ===")
    for label, cond in [("N < 350", lambda x: x["N"] < 350), ("350 <= N <= 450", lambda x: 350 <= x["N"] <= 450), ("N > 450", lambda x: x["N"] > 450)]:
        items = [x for x in gen_items if cond(x)]
        print(
            f"  {label:<16} (cnt={len(items):2d}): Ratio={statistics.mean(x['ratio_pct'] for x in items):5.2f}%, "
            f"AbsGap={statistics.mean(x['abs_gap_ub_tight'] for x in items):5.2f}, "
            f"Gap_G={statistics.mean(x['gap_G'] for x in items):.4f}, "
            f"Gap_C={statistics.mean(x['gap_Cost'] for x in items):.4f}, "
            f"Gap_E={statistics.mean(x['gap_E'] for x in items):.4f}"
        )

    return {"per_test": per_test, "group_summary": grp_summary}


def main():
    cf = analyze_cf()
    loc = analyze_local_bounds()
    OUT_JSON.write_text(json.dumps({"cf": cf, "local": loc}, indent=2), encoding="utf-8")
    print(f"\nSaved JSON to {OUT_JSON}")


if __name__ == "__main__":
    main()
