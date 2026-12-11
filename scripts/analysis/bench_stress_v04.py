#!/usr/bin/env python3
"""Run v04_clean baseline + UB_tight + Log-Gap Decomposition on the 8 stress tests."""

from __future__ import annotations

import json
import re
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
STRESS_DIR = ROOT / "scripts" / "analysis" / "stress_tests"
SOLVER_EXE = ROOT / "scripts" / "analysis" / "v04_clean_ref.exe"
SCORER_EXE = ROOT / "tools" / "local_scorer.exe"
OUT_JSON = ROOT / "scripts" / "analysis" / "stress_v04_clean_baseline.json"

sys.path.insert(0, str(ROOT / "scripts" / "bounds"))
import math_bounds as mb  # noqa: E402

RE_DETAIL = re.compile(
    r"Points=([0-9.]+)\s*\|\s*Q=([0-9.]+)\s*\|\s*G=([0-9.]+)\s*\|\s*Cost=(\d+)/(\d+).*?\|\s*E=([0-9.]+)"
)


def main():
    manifest = json.loads((STRESS_DIR / "manifest.json").read_text(encoding="utf-8"))
    assert SOLVER_EXE.is_file(), f"Missing {SOLVER_EXE}"
    assert SCORER_EXE.is_file(), f"Missing {SCORER_EXE}"

    print("=== v04_clean BASELINE + UB_tight ON 8 STRESS TESTS ===")
    print(f"{'File':<28} | {'Fam':<11} | {'N':>3} | {'M':>4} | {'rhoB':>5} | {'Score':>7} | {'UB_ti':>7} | {'Rat%':>6} | {'AbsG':>5} | {'GapG':>6} | {'GapC':>6} | {'GapE':>6} | {'Time':>5} | {'Status'}")
    print("-" * 140)

    records = []
    for item in manifest:
        fn = item["file"]
        in_path = STRESS_DIR / fn
        in_bytes = in_path.read_bytes()

        t0 = time.perf_counter()
        res = subprocess.run([str(SOLVER_EXE)], input=in_bytes, capture_output=True, timeout=15)
        elapsed = time.perf_counter() - t0
        assert res.returncode == 0, f"Solver failed on {fn}: {res.stderr.decode()}"

        with tempfile.NamedTemporaryFile("wb", suffix=".out", delete=False) as tf:
            tf.write(res.stdout)
            out_path = Path(tf.name)
        try:
            sc_res = subprocess.run([str(SCORER_EXE), str(in_path), str(out_path)], capture_output=True, text=True)
            err_line = sc_res.stderr.strip()
            valid = (sc_res.returncode == 0 and "VALID" in err_line)
            score = float(sc_res.stdout.strip()) if valid else 0.0
        finally:
            out_path.unlink(missing_ok=True)

        inst = mb.parse_instance(in_path)
        b = mb.compute_problem_bounds(inst)

        md = RE_DETAIL.search(err_line)
        if valid and md:
            sol_eval = {
                "points": score,
                "Q": float(md.group(2)),
                "G": float(md.group(3)),
                "cost": int(md.group(4)),
                "E": float(md.group(6)),
                "U": inst.U,
            }
            gap = mb.compute_log_gap_decomposition(b, sol_eval)
            cost_pct = 100.0 * sol_eval["cost"] / float(inst.B)
        else:
            gap = {"ratio_pct": 0.0, "gap_G": 0.0, "gap_Cost": 0.0, "gap_E": 0.0, "total_log_gap": 0.0}
            cost_pct = 0.0

        rec = {
            **item,
            "status": "OK" if valid else "INVALID",
            "v04_score": score,
            "v04_time_s": round(elapsed, 3),
            "v04_cost_pct": round(cost_pct, 2),
            "v04_detail": err_line,
            "UB1": b["UB1"],
            "UB2": b["UB2"],
            "UB3": b["UB3"],
            "UB_tight": b["UB_tight"],
            "subtours_UB3": b["subtours_UB3"],
            "ratio_pct": gap["ratio_pct"],
            "abs_gap": b["UB_tight"] - score,
            "gap_G": gap["gap_G"],
            "gap_Cost": gap["gap_Cost"],
            "gap_E": gap["gap_E"],
            "total_log_gap": gap["total_log_gap"],
        }
        records.append(rec)
        print(
            f"{fn:<28} | {item['family']:<11} | {item['N']:>3} | {item['M']:>4} | {b['C_LB_over_B']:5.3f} | "
            f"{score:7.3f} | {b['UB_tight']:7.3f} | {gap['ratio_pct']:5.2f}% | {b['UB_tight']-score:5.2f} | "
            f"{gap['gap_G']:6.4f} | {gap['gap_Cost']:6.4f} | {gap['gap_E']:6.4f} | {elapsed:4.2f}s | {rec['status']}"
        )

    print("-" * 140)
    for fam in ["sparse_path", "heavy_tail"]:
        sub = [r for r in records if r["family"] == fam]
        print(
            f"  Family {fam:<11} (4): AvgScore={statistics.mean(r['v04_score'] for r in sub):7.4f} | "
            f"Sum={sum(r['v04_score'] for r in sub):8.4f} / UB_ti={sum(r['UB_tight'] for r in sub):8.4f} "
            f"({100*sum(r['v04_score'] for r in sub)/sum(r['UB_tight'] for r in sub):5.2f}%) | "
            f"AvgAbsGap={statistics.mean(r['abs_gap'] for r in sub):5.3f} | "
            f"GapG={statistics.mean(r['gap_G'] for r in sub):.4f} GapC={statistics.mean(r['gap_Cost'] for r in sub):.4f} GapE={statistics.mean(r['gap_E'] for r in sub):.4f}"
        )
    tot_sc = sum(r["v04_score"] for r in records)
    tot_ub = sum(r["UB_tight"] for r in records)
    inv = sum(1 for r in records if r["status"] != "OK")
    print(f"  ALL 8 STRESS TESTS : AvgScore={tot_sc/8:7.4f} | Total={tot_sc:8.4f} / UB_ti={tot_ub:8.4f} ({100*tot_sc/tot_ub:5.2f}%) | Headroom=+{tot_ub-tot_sc:.4f} | Invalid={inv}")

    OUT_JSON.write_text(json.dumps({"records": records, "total_score": tot_sc, "total_ub_tight": tot_ub, "invalid": inv}, indent=2), encoding="utf-8")
    print(f"Saved JSON to {OUT_JSON}")


if __name__ == "__main__":
    main()
