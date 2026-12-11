#!/usr/bin/env python3
"""
Offline Super-Oracle Batch Runner & Append/Upgrade-Only BKS Database Manager.

- Runs scripts/oracle/super_oracle.exe on selected test suites (rep6, all33, all35, or specific files).
- Verifies EVERY output permutation via tools/local_scorer.exe before accepting.
- Updates reports/oracle/bks_db.json atomically after each test (resume-safe, upgrade-only:
  never overwrites an existing BKS with a worse score; preserves run history).
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent.parent.parent
ORACLE_DIR = ROOT / "scripts" / "oracle"
REPORTS_DIR = ROOT / "reports" / "oracle"
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")
ORACLE_EXE = ORACLE_DIR / ("super_oracle.exe" if os.name == "nt" else "super_oracle")
BKS_DB_PATH = REPORTS_DIR / "bks_db.json"

REP6_SPECS = [
    ("test_05_gain_n500.in", "gain", ROOT / "tests" / "generated" / "test_05_gain_n500.in"),
    ("test_10_tight_budget_n500.in", "tight_budget", ROOT / "tests" / "generated" / "test_10_tight_budget_n500.in"),
    ("test_15_risk_n500.in", "risk", ROOT / "tests" / "generated" / "test_15_risk_n500.in"),
    ("test_20_dense_dag_n500.in", "dense_dag", ROOT / "tests" / "generated" / "test_20_dense_dag_n500.in"),
    ("stress_04_sparse_n500.in", "sparse_path", ROOT / "scripts" / "analysis" / "stress_tests" / "stress_04_sparse_n500.in"),
    ("stress_08_heavytail_n500.in", "heavy_tail", ROOT / "scripts" / "analysis" / "stress_tests" / "stress_08_heavytail_n500.in"),
]


def get_suite_tests(suite: str) -> List[Tuple[str, str, Path]]:
    if suite == "rep6":
        return list(REP6_SPECS)

    tests: List[Tuple[str, str, Path]] = []
    if suite == "all35":
        tests.append(("sample1.in", "samples", ROOT / "tests" / "samples" / "sample1.in"))
        tests.append(("sample2.in", "samples", ROOT / "tests" / "samples" / "sample2.in"))

    gen_manifest = json.loads((ROOT / "tests" / "generated" / "manifest.json").read_text(encoding="utf-8"))
    for m in gen_manifest:
        tests.append((m["file"], m["family"], ROOT / "tests" / "generated" / m["file"]))

    stress_manifest = json.loads((ROOT / "scripts" / "analysis" / "stress_tests" / "manifest.json").read_text(encoding="utf-8"))
    for m in stress_manifest:
        tests.append((m["file"], m["family"], ROOT / "scripts" / "analysis" / "stress_tests" / m["file"]))

    return tests


def verify_with_scorer(inst_path: Path, sol_path: Path) -> Tuple[bool, float, str]:
    res = subprocess.run([str(SCORER), str(inst_path), str(sol_path)], capture_output=True, text=True, check=True)
    pts = float(res.stdout.strip())
    err = res.stderr.strip()
    return err.startswith("VALID"), pts, err


def load_bks_db() -> Dict:
    if BKS_DB_PATH.is_file():
        return json.loads(BKS_DB_PATH.read_text(encoding="utf-8"))
    return {"schema": "bks_db_v1", "tests": {}}


def save_bks_db_atomic(db: Dict) -> None:
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    tmp_path = REPORTS_DIR / "bks_db.json.tmp"
    tmp_path.write_text(json.dumps(db, indent=2), encoding="utf-8")
    os.replace(tmp_path, BKS_DB_PATH)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Offline Super-Oracle and update reports/oracle/bks_db.json")
    parser.add_argument("--suite", choices=["rep6", "all33", "all35"], default="rep6")
    parser.add_argument("--seeds", type=int, default=8)
    parser.add_argument("--sec", type=float, default=30.0)
    parser.add_argument("--threads", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    parser.add_argument("--beam", type=int, default=512)
    parser.add_argument("--wdp", type=int, default=14)
    parser.add_argument("--resume", action="store_true", help="Skip tests already recorded in bks_db.json")
    parser.add_argument("--only", nargs="*", default=None, help="Filter to specific filenames")
    args = parser.parse_args()

    if not ORACLE_EXE.is_file():
        print("[BUILD] Compiling super_oracle.cpp...")
        subprocess.run(
            ["g++", "-O3", "-std=c++17", "-pthread", "-Wall", "-Wextra", str(ORACLE_DIR / "super_oracle.cpp"), "-o", str(ORACLE_EXE)],
            check=True,
        )

    tests = get_suite_tests(args.suite)
    if args.only:
        only_set = set(args.only)
        tests = [t for t in tests if t[0] in only_set]

    db = load_bks_db()
    records: Dict[str, Dict] = db.setdefault("tests", {})

    print(
        f"=== SUPER-ORACLE RUN | suite={args.suite} ({len(tests)} tests) | "
        f"seeds={args.seeds} sec={args.sec}s/seed threads={args.threads} beam={args.beam} wdp={args.wdp} ==="
    )
    print(f"{'Test':<30} {'Fam':<12} {'Beam':>8} {'SeedMin':>8} {'SeedMax':>8} {'Xover':>8} {'BKS_Pts':>10} {'Wall(s)':>7} {'Action':<10}")
    print("-" * 112)

    for name, fam, path in tests:
        if args.resume and name in records:
            r = records[name]
            print(f"{name:<30} {fam:<12} {'(skip)':>8} {'-':>8} {'-':>8} {'-':>8} {r['points']:>10.6f} {'-':>7} RESUMED")
            continue

        with tempfile.NamedTemporaryFile("w", suffix=".sol", delete=False) as tf_sol, \
             tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as tf_js:
            sol_path = Path(tf_sol.name)
            js_path = Path(tf_js.name)

        try:
            cmd = [
                str(ORACLE_EXE),
                "--input", str(path),
                "--output", str(sol_path),
                "--json", str(js_path),
                "--seeds", str(args.seeds),
                "--sec", str(args.sec),
                "--threads", str(args.threads),
                "--beam", str(args.beam),
                "--wdp", str(args.wdp),
            ]
            res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode != 0:
                raise RuntimeError(f"super_oracle failed on {name}: rc={res.returncode} stderr={res.stderr}")

            ok, sc_pts, sc_err = verify_with_scorer(path, sol_path)
            if not ok:
                raise RuntimeError(f"SUPER-ORACLE OUTPUT INVALID BY LOCAL_SCORER on {name}: {sc_err}")

            meta = json.loads(js_path.read_text(encoding="utf-8"))
            pi = [int(x) for x in sol_path.read_text(encoding="ascii").strip().split()]
            if abs(sc_pts - meta["points"]) > 1e-5:
                raise RuntimeError(f"Scorer mismatch on {name}: oracle={meta['points']} vs scorer={sc_pts}")

            seed_pts = [s["points"] for s in meta["seed_results"]]
            s_min, s_max = min(seed_pts), max(seed_pts)
            xover_gain = meta["post_xover_points"] - meta["pre_xover_points"]

            run_stamp = {
                "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
                "points": sc_pts,
                "F": meta["F"],
                "G": meta["G"],
                "cost": meta["cost"],
                "E": meta["E"],
                "seeds": args.seeds,
                "sa_sec_per_seed": args.sec,
                "beam_W": args.beam,
                "wdp_K": args.wdp,
                "beam_best_points": meta["beam_best_points"],
                "pre_xover_points": meta["pre_xover_points"],
                "post_xover_points": meta["post_xover_points"],
                "xover_wins": meta["xover_wins"],
                "xover_max_cuts": meta["xover_max_cuts"],
                "wdp_imps": meta["wdp_imps"],
                "seed_results": meta["seed_results"],
                "total_wall_sec": meta["total_wall_sec"],
            }

            prev = records.get(name)
            if prev is None:
                action = "NEW_BKS"
                entry = {
                    "file": name,
                    "family": fam,
                    "path": str(path.relative_to(ROOT)).replace("\\", "/"),
                    "N": meta["N"],
                    "M": meta["M"],
                    "Q": meta["Q"],
                    "B": meta["B"],
                    "rho_B": meta["rho_B"],
                    "points": sc_pts,
                    "F": meta["F"],
                    "G": meta["G"],
                    "cost": meta["cost"],
                    "E": meta["E"],
                    "scorer_detail": sc_err,
                    "pi": pi,
                    "best_run": run_stamp,
                    "history": [run_stamp],
                }
                records[name] = entry
            else:
                hist = prev.get("history", [])
                hist.append(run_stamp)
                prev["history"] = hist
                if sc_pts > prev["points"] + 1e-12:
                    action = f"UP+{sc_pts - prev['points']:.4f}"
                    prev["points"] = sc_pts
                    prev["F"] = meta["F"]
                    prev["G"] = meta["G"]
                    prev["cost"] = meta["cost"]
                    prev["E"] = meta["E"]
                    prev["scorer_detail"] = sc_err
                    prev["pi"] = pi
                    prev["best_run"] = run_stamp
                else:
                    action = "KEPT_OLD"

            save_bks_db_atomic(db)
            print(
                f"{name:<30} {fam:<12} {meta['beam_best_points']:>8.4f} {s_min:>8.4f} {s_max:>8.4f} "
                f"{xover_gain:>+8.4f} {records[name]['points']:>10.6f} {meta['total_wall_sec']:>7.1f} {action:<10}",
                flush=True,
            )
        finally:
            sol_path.unlink(missing_ok=True)
            js_path.unlink(missing_ok=True)

    print(f"\n[SAVED] {BKS_DB_PATH} ({len(records)} total verified BKS entries)")


if __name__ == "__main__":
    main()
