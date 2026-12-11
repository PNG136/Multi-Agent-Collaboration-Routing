#!/usr/bin/env python3
"""CLI entrypoint for CF 2291A Theoretical Upper-Bound & Algorithm Ceiling Suite."""

from __future__ import annotations

import argparse
import datetime
import json
import sys
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT_DIR = SCRIPT_DIR.parent.parent
sys.path.insert(0, str(SCRIPT_DIR))

from charts import plot_group_bounds_comparison, plot_secondary_diagnosis, plot_stress_convergence
from math_bounds import (
    ProblemInstance,
    compute_log_gap_decomposition,
    compute_problem_bounds,
    evaluate_permutation_exact,
    parse_instance,
)
from pdf_report import export_reports
from solver_runner import compile_readonly_solver, run_solver_on_instance, run_stress_convergence

SAMPLES_DIR = ROOT_DIR / "tests" / "samples"
GENERATED_DIR = ROOT_DIR / "tests" / "generated"
REPORTS_DIR = ROOT_DIR / "reports" / "bounds"
FIGURES_DIR = REPORTS_DIR / "figures"

# Known optimal reference solutions for Sample 1 & Sample 2 (for automatic Section 4 invariant verification)
SAMPLE_REF_PERMS: Dict[str, List[int]] = {
    "sample1.in": [2, 1, 3, 4],
    "sample2.in": [4, 3, 5, 6, 1, 2],
}

GROUP_ORDER = ["samples", "gain", "tight_budget", "risk", "dense_dag", "mixed"]


def collect_instances(filter_sub: Optional[str] = None) -> List[Tuple[str, ProblemInstance, Dict]]:
    manifest_map: Dict[str, Dict] = {}
    manifest_file = GENERATED_DIR / "manifest.json"
    if manifest_file.is_file():
        for entry in json.loads(manifest_file.read_text(encoding="utf-8")):
            manifest_map[entry["file"]] = entry

    items: List[Tuple[str, ProblemInstance, Dict]] = []
    if SAMPLES_DIR.is_dir():
        for p in sorted(SAMPLES_DIR.glob("*.in")):
            if filter_sub and filter_sub.lower() not in p.name.lower():
                continue
            items.append(("samples", parse_instance(p), {}))
    if GENERATED_DIR.is_dir():
        for p in sorted(GENERATED_DIR.glob("*.in")):
            if filter_sub and filter_sub.lower() not in p.name.lower():
                continue
            meta = manifest_map.get(p.name, {})
            grp = meta.get("family", "generated")
            items.append((grp, parse_instance(p), meta))
    return items


def summarize_records(records: List[Dict], mode: str) -> Dict:
    cnt = len(records)
    if cnt == 0:
        return {"count": 0}
    sum_ub1 = sum(r["UB1"] for r in records)
    sum_ub2 = sum(r["UB2"] for r in records)
    sum_ub3 = sum(r["UB3"] for r in records)
    sum_ubt = sum(r["UB_tight"] for r in records)
    avg_ubt = sum_ubt / cnt

    out = {
        "count": cnt,
        "sum_UB1": sum_ub1,
        "sum_UB2": sum_ub2,
        "sum_UB3": sum_ub3,
        "sum_UB_tight": sum_ubt,
        "avg_UB1": sum_ub1 / cnt,
        "avg_UB2": sum_ub2 / cnt,
        "avg_UB3": sum_ub3 / cnt,
        "avg_UB_tight": avg_ubt,
        "min_UB_tight": min(r["UB_tight"] for r in records),
        "avg_C_LB_over_B": sum(r["C_LB_over_B"] for r in records) / cnt,
        "avg_pruned_arcs_pct": sum(r["pruned_arcs_pct"] for r in records) / cnt,
        "avg_tightening_pct": sum(r["tightening_pct"] for r in records) / cnt,
        "avg_subtours": sum(r["subtours_UB3"] for r in records) / cnt,
        "projected_23_ub_tight": avg_ubt * 23.0,
    }
    if mode == "full":
        sum_sc = sum(r["score"] for r in records)
        avg_sc = sum_sc / cnt
        out.update(
            {
                "sum_score": sum_sc,
                "avg_score": avg_sc,
                "min_score": min(r["score"] for r in records),
                "avg_ratio_pct": sum(r["ratio_pct"] for r in records) / cnt,
                "min_ratio_pct": min(r["ratio_pct"] for r in records),
                "avg_gap_G": sum(r["gap_G"] for r in records) / cnt,
                "avg_gap_Cost": sum(r["gap_Cost"] for r in records) / cnt,
                "avg_gap_E": sum(r["gap_E"] for r in records) / cnt,
                "max_solver_time": max(r["solver_time_sec"] for r in records),
                "invalid_tle": sum(1 for r in records if r["solver_status"] != "OK"),
                "projected_23_score": avg_sc * 23.0,
            }
        )
    return out


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute CF 2291A Theoretical Upper Bounds & Algorithm Ceiling and export PDF/JSON report."
    )
    parser.add_argument("--mode", choices=["problem", "full"], default="problem", help="problem = UB only; full = UB + solver.hpp diagnosis")
    parser.add_argument("--version", type=str, default="v01", help="Solver version label for Mode 2 (e.g., v01)")
    parser.add_argument("--tag", type=str, default=None, help="Output filename tag (default: problem_bounds or <version>_bounds)")
    parser.add_argument("--stress-time", type=float, default=None, help="Optional stress-time ceiling in seconds (e.g., 15 or 30) in --mode full")
    parser.add_argument("--filter", type=str, default=None, help="Optional filename filter")
    parser.add_argument("--pdf-backend", choices=["auto", "latex", "matplotlib"], default="matplotlib", help="PDF rendering backend")
    args = parser.parse_args()

    mode = args.mode
    version = args.version if mode == "full" else "problem_only"
    tag = args.tag or (f"{args.version}_bounds" if mode == "full" else "problem_bounds")

    items = collect_instances(args.filter)
    if not items:
        sys.stderr.write("[ERROR] No instances found in tests/samples/ or tests/generated/.\n")
        sys.exit(1)

    print(f"=== BOUNDS & CEILING SUITE (mode={mode}, version={version}, tests={len(items)}) ===")

    records: List[Dict] = []
    bounds_by_file: Dict[str, Dict] = {}
    checked_invariants = 0

    # Step 1: Compute problem theoretical bounds (UB1, UB2, UB3, UB_tight, C_LB, subtours)
    for grp, inst, meta in items:
        b = compute_problem_bounds(inst)
        bounds_by_file[inst.path.name] = b

        # Cross-check known reference solutions for Samples and planted_score for Generated tests (Section 4)
        if inst.path.name in SAMPLE_REF_PERMS:
            ev = evaluate_permutation_exact(inst, SAMPLE_REF_PERMS[inst.path.name])
            compute_log_gap_decomposition(b, ev)
            checked_invariants += 1
        elif "planted_score" in meta:
            assert meta["planted_cost"] >= b["C_LB"] and meta["planted_cost"] <= b["B"], (
                f"Planted cost invariant failed on {inst.path.name}"
            )
            assert meta["planted_score"] <= b["UB_tight"] + 1e-4, (
                f"Planted score {meta['planted_score']} > UB_tight {b['UB_tight']} on {inst.path.name}"
            )
            checked_invariants += 1

        rec = {
            "file": inst.path.name,
            "group": grp,
            **b,
        }
        records.append(rec)
        print(
            f"[UB] {inst.path.name:<32} | N={b['N']:>3} | C_LB/B={b['C_LB_over_B']:.3f} | "
            f"UB1={b['UB1']:>6.2f} | UB2={b['UB2']:>6.2f} | UB3={b['UB3']:>6.2f} | "
            f"UB_t={b['UB_tight']:>6.2f} | sub={b['subtours_UB3']:>2} | t={b['compute_time_sec']:.3f}s"
        )

    # Step 2 (Mode 2): Run compiled read-only src/main.cpp and compute Log-Gap Decomposition
    if mode == "full":
        print(f"\n=== RUNNING READ-ONLY SOLVER ({version}) FOR MODE 2 DIAGNOSIS ===")
        with tempfile.TemporaryDirectory() as tmpdir_str:
            tmp_dir = Path(tmpdir_str)
            solver_exe = compile_readonly_solver(tmp_dir, exe_name=f"solver_{version}")
            # Warmup binary load
            run_solver_on_instance(solver_exe, items[0][1], tmp_dir, hard_timeout=5.0)

            for rec, (_, inst, _) in zip(records, items):
                sol = run_solver_on_instance(solver_exe, inst, tmp_dir, hard_timeout=5.0)
                rec["solver_status"] = sol["status"]
                rec["solver_time_sec"] = sol["elapsed_sec"]
                if sol["status"] == "OK":
                    lg = compute_log_gap_decomposition(bounds_by_file[inst.path.name], sol)
                    rec.update(lg)
                    checked_invariants += 1
                    print(
                        f"[SOL] {inst.path.name:<32} | Score={lg['score']:>7.3f} / {rec['UB_tight']:>6.2f} "
                        f"({lg['ratio_pct']:>5.1f}%) | GapG={lg['gap_G']:.3f} GapC={lg['gap_Cost']:.3f} GapE={lg['gap_E']:.3f} | t={sol['elapsed_sec']:.3f}s"
                    )
                else:
                    rec.update(
                        {
                            "score": 0.0,
                            "ratio_pct": 0.0,
                            "gap_G": 0.0,
                            "gap_Cost": 0.0,
                            "gap_E": 0.0,
                            "total_log_gap": 0.0,
                        }
                    )
                    print(f"[SOL] {inst.path.name:<32} | STATUS={sol['status']} | t={sol['elapsed_sec']:.3f}s")

    # Optional Step 3: Stress-time convergence ceiling test
    stress_results = None
    if mode == "full" and args.stress_time is not None and args.stress_time > 0:
        print(f"\n=== RUNNING STRESS-TIME CONVERGENCE CURVE (up to {args.stress_time:g}s) ===")
        # Select 1 representative large instance per generated family (5 instances)
        rep_by_group: Dict[str, Tuple[str, ProblemInstance, Dict]] = {}
        for grp, inst, _ in items:
            if grp == "samples":
                continue
            if grp not in rep_by_group or inst.N > rep_by_group[grp][1].N:
                rep_by_group[grp] = (grp, inst, bounds_by_file[inst.path.name])
        reps = [rep_by_group[g] for g in GROUP_ORDER if g in rep_by_group]
        stress_results = run_stress_convergence(reps, args.stress_time)
        for item in stress_results:
            pts_str = ", ".join(f"{c['time_limit']:g}s:{c['score']:.2f}" for c in item["curve"])
            print(f"[STRESS] {item['file']:<30} | UB_t={item['UB_tight']:.2f} | {pts_str}")

    # Group & Overall Aggregations
    by_group: Dict[str, List[Dict]] = defaultdict(list)
    for r in records:
        by_group[r["group"]].append(r)

    group_summary = []
    for g in GROUP_ORDER:
        if g in by_group:
            s = summarize_records(by_group[g], mode)
            s["group"] = g
            group_summary.append(s)

    gen_records = [r for r in records if r["group"] != "samples"]
    overall_generated = summarize_records(gen_records if gen_records else records, mode)
    overall_all = summarize_records(records, mode)

    now = datetime.datetime.now()
    stem = f"{now.strftime('%Y%m%d_%H%M')}_{tag}"

    payload = {
        "meta": {
            "timestamp_iso": now.isoformat(timespec="seconds"),
            "timestamp_human": now.strftime("%Y-%m-%d %H:%M"),
            "mode": mode,
            "version": version,
            "tag": tag,
            "num_samples": len(by_group.get("samples", [])),
            "num_generated": len(gen_records),
            "stress_time_sec": args.stress_time,
            "total_bounds_time_sec": sum(r["compute_time_sec"] for r in records),
            "max_bounds_time_sec": max(r["compute_time_sec"] for r in records),
        },
        "invariants": {
            "all_passed": True,
            "checked_count": checked_invariants,
        },
        "overall_generated": overall_generated,
        "overall_all": overall_all,
        "group_summary": group_summary,
        "tests": records,
        "stress_convergence": stress_results,
    }

    # Step 4: Generate Charts & Export PDF + JSON + LaTeX source
    fig1_path = plot_group_bounds_comparison(group_summary, mode, FIGURES_DIR / f"{stem}_fig1_bounds.png")
    fig2_path = plot_secondary_diagnosis(group_summary, mode, FIGURES_DIR / f"{stem}_fig2_diagnosis.png")
    fig3_path = (
        plot_stress_convergence(stress_results, FIGURES_DIR / f"{stem}_fig3_stress.png")
        if stress_results
        else None
    )

    exported = export_reports(
        payload,
        {"fig1": fig1_path, "fig2": fig2_path, "fig3": fig3_path},
        REPORTS_DIR,
        stem,
        pdf_backend=args.pdf_backend,
    )

    print("\n=== SUMMARY ===")
    print(f"Invariants verified : {checked_invariants} checks — ALL PASSED (0 violations)")
    print(
        f"25 Generated Tests  : Sum UB_tight = {overall_generated['sum_UB_tight']:.2f} / 2500 "
        f"(Avg = {overall_generated['avg_UB_tight']:.4f}) | Projected 23 CF <= {overall_generated['projected_23_ub_tight']:.2f}"
    )
    if mode == "full":
        print(
            f"Solver ({version:<4})       : Sum Score    = {overall_generated['sum_score']:.2f} / 2500 "
            f"(Avg = {overall_generated['avg_score']:.4f}, Ratio = {overall_generated['avg_ratio_pct']:.2f}%) | "
            f"Invalid/TLE = {overall_generated['invalid_tle']}"
        )
    print(f"PDF Report ({exported['backend']}) : {exported['pdf']}")
    print(f"JSON Archive        : {exported['json']}")
    print(f"LaTeX Source        : {exported['tex']}")


if __name__ == "__main__":
    main()
