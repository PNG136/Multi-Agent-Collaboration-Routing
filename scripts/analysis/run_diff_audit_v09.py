#!/usr/bin/env python3
"""Append-only 1-worker Diff Audit for v09 (writes ONLY reports/oracle/diff_audit_v09.json).
Does NOT overwrite diff_audit_report.json, diff_audit_v06.json, diff_audit_v07.json, or current_tours_cache.json."""
import json
import os
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "scripts" / "oracle"))
import diff_audit as da  # type: ignore

ANALYSIS = ROOT / "scripts" / "analysis"
OUT_PATH = ROOT / "reports" / "oracle" / "diff_audit_v09.json"


def main() -> None:
    if OUT_PATH.exists():
        sys.stderr.write(f"[ERROR] Append-only guard: {OUT_PATH} already exists.\n")
        sys.exit(1)

    exe_v09 = ANALYSIS / "v09_final_verify.exe"
    if not exe_v09.is_file():
        subprocess.run(
            ["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", str(ROOT / "submit" / "solution.cpp"), "-o", str(exe_v09)],
            check=True,
        )

    cand_exe = ANALYSIS / "v09_cand_dump.exe"
    subprocess.run(
        ["g++", "-O2", "-std=c++17", f"-I{ROOT / 'src'}", str(ROOT / "scripts" / "oracle" / "cand_dump.cpp"), "-o", str(cand_exe)],
        check=True,
    )
    # Point diff_audit's CAND_EXE to our freshly compiled v09 cand_dump
    da.CAND_EXE = cand_exe

    bks_db = json.loads(da.BKS_DB_PATH.read_text(encoding="utf-8"))
    bks_tests = bks_db.get("tests", {})
    sorted_items = sorted(bks_tests.items())

    print(f"[EVAL] Running v09 (1-worker sequential) on {len(sorted_items)} tests for Diff Audit...", flush=True)
    rows = []
    for name, bks_rec in sorted_items:
        inst_path = ROOT / bks_rec["path"]
        cur_pi, dt = da.run_solver(exe_v09, inst_path)
        cur_eval = da.verify_and_parse(inst_path, cur_pi)
        cur_eval["time_sec"] = round(dt, 4)
        cand_out, cand_in = da.dump_v07_candidates(inst_path, cur_eval["G"])
        row = da.analyze_pair(inst_path, bks_rec, cur_pi, cur_eval, cand_out, cand_in)
        rows.append(row)
        print(
            f"  {name:<30} v09={row['cur_points']:8.4f} BKS={row['bks_points']:8.4f} "
            f"gap={row['gap_points']:+7.4f} !Out={row['blindness']['blind_out_pct']:5.1f}% "
            f"!Both={row['blindness']['blind_both_pct']:5.1f}% t={dt:.2f}s",
            flush=True,
        )

    fam_order = ["gain", "tight_budget", "risk", "dense_dag", "mixed", "sparse_path", "heavy_tail"]
    by_fam = defaultdict(list)
    for r in rows:
        by_fam[r["family"]].append(r)

    def summarize_group(grp):
        k = len(grp)
        cur_sum = sum(r["cur_points"] for r in grp)
        bks_sum = sum(r["bks_points"] for r in grp)
        return {
            "count": k,
            "cur_sum": round(cur_sum, 4),
            "bks_sum": round(bks_sum, 4),
            "gap_sum": round(bks_sum - cur_sum, 4),
            "cur_avg": round(cur_sum / k, 4),
            "bks_avg": round(bks_sum / k, 4),
            "gap_avg": round((bks_sum - cur_sum) / k, 4),
            "pct_bks": round(100.0 * cur_sum / bks_sum, 3) if bks_sum > 0 else 100.0,
            "avg_seed_std": round(sum(r["seed_disp"]["std"] for r in grp) / k, 4),
            "avg_seed_rng": round(sum(r["seed_disp"]["range"] for r in grp) / k, 4),
            "sum_xover_gain": round(sum(r["xover_gain"] for r in grp), 4),
            "avg_blind_out_pct": round(sum(r["blindness"]["blind_out_pct"] for r in grp) / k, 2),
            "avg_blind_both_pct": round(sum(r["blindness"]["blind_both_pct"] for r in grp) / k, 2),
            "avg_dG": round(sum(r["tradeoff"]["dG"] for r in grp) / k, 2),
            "avg_dCost_pct_B": round(sum(r["tradeoff"]["dCost_pct_B"] for r in grp) / k, 4),
            "avg_dE": round(sum(r["tradeoff"]["dE"] for r in grp) / k, 3),
            "avg_dlog_G": round(sum(r["tradeoff"]["dlog_G"] for r in grp) / k, 5),
            "avg_dlog_Cost": round(sum(r["tradeoff"]["dlog_Cost"] for r in grp) / k, 5),
            "avg_dlog_E": round(sum(r["tradeoff"]["dlog_E"] for r in grp) / k, 5),
            "avg_shared_pct": round(sum(r["structure"]["shared_pct"] for r in grp) / k, 2),
            "avg_max_k": round(sum(r["structure"]["max_k"] for r in grp) / k, 1),
            "avg_cuts": round(sum(r["structure"]["common_cuts"]["num_common_cuts"] for r in grp) / k, 1),
            "avg_mean_disp": round(sum(r["structure"]["common_cuts"]["mean_disp"] for r in grp) / k, 2),
        }

    fam_summaries = {f: summarize_group(by_fam[f]) for f in fam_order if f in by_fam}
    std_rows = [r for r in rows if r["family"] in ("gain", "tight_budget", "risk", "dense_dag", "mixed")]
    str_rows = [r for r in rows if r["family"] in ("sparse_path", "heavy_tail")]
    suite_summaries = {
        "STD_25": summarize_group(std_rows),
        "STRESS_8": summarize_group(str_rows),
        "ALL_33": summarize_group(rows),
    }

    print("\n=== DIFF AUDIT v09 SUMMARY ===", flush=True)
    for f in fam_order:
        s = fam_summaries[f]
        print(f"  {f:<14}: sum={s['cur_sum']:8.4f} BKS={s['bks_sum']:8.4f} gap={s['gap_sum']:+7.4f} ({s['pct_bks']:6.2f}%) !Out={s['avg_blind_out_pct']:5.1f}% !Both={s['avg_blind_both_pct']:5.1f}%", flush=True)
    for k in ("STD_25", "STRESS_8", "ALL_33"):
        s = suite_summaries[k]
        print(f"  {k:<14}: sum={s['cur_sum']:8.4f} BKS={s['bks_sum']:8.4f} gap={s['gap_sum']:+7.4f} ({s['pct_bks']:6.2f}%) !Out={s['avg_blind_out_pct']:5.1f}% !Both={s['avg_blind_both_pct']:5.1f}%", flush=True)

    payload = {
        "current_version": "v09",
        "suite_summaries": suite_summaries,
        "family_summaries": fam_summaries,
        "rows": rows,
    }
    with OUT_PATH.open("x", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"[SAVED] {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
