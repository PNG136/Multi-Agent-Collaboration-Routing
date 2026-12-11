#!/usr/bin/env python3
"""
Stage 1 Runner:
  1. Run C++ Exact Solver on 2 samples + 14 mini_tests (timeout 30s/test), verify via tools/local_scorer.exe.
  2. Save/upgrade reports/oracle/exact_mini.json (append/upgrade-only, never downgrades).
  3. Compile read-only current v07 (src/main.cpp) and v06 (submit/solution.cpp) into scripts/oracle/bin/,
     run on all 16 tests, compute % Global Optimum and structural error breakdown for any test < 100%.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent.parent.parent
ORACLE_DIR = ROOT / "scripts" / "oracle"
MINI_DIR = ORACLE_DIR / "mini_tests"
BIN_DIR = ORACLE_DIR / "bin"
REPORTS_DIR = ROOT / "reports" / "oracle"
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")
EXACT_EXE = ORACLE_DIR / ("exact_solver.exe" if os.name == "nt" else "exact_solver")
EXACT_JSON = REPORTS_DIR / "exact_mini.json"
EVAL_JSON = REPORTS_DIR / "mini_eval_current.json"


def verify_with_scorer(inst_path: Path, pi: List[int]) -> Tuple[bool, float, str]:
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        tf.write(" ".join(map(str, pi)) + "\n")
        tmp_out = Path(tf.name)
    try:
        res = subprocess.run([str(SCORER), str(inst_path), str(tmp_out)], capture_output=True, text=True, check=True)
        pts = float(res.stdout.strip())
        err = res.stderr.strip()
        ok = err.startswith("VALID")
        return ok, pts, err
    finally:
        tmp_out.unlink(missing_ok=True)


def run_solver_exe(exe: Path, inst_path: Path, timeout_s: float = 15.0) -> Tuple[List[int], float]:
    t0 = time.perf_counter()
    with open(inst_path, "rb") as fin:
        res = subprocess.run([str(exe)], stdin=fin, capture_output=True, timeout=timeout_s)
    dt = time.perf_counter() - t0
    if res.returncode != 0:
        raise RuntimeError(f"{exe.name} failed on {inst_path.name}: rc={res.returncode} stderr={res.stderr.decode(errors='replace')}")
    toks = res.stdout.decode("ascii").strip().split()
    return [int(x) for x in toks], dt


def edge_set(pi: List[int]) -> set:
    return {(pi[i], pi[i + 1]) for i in range(len(pi) - 1)}


def load_json_if_exists(path: Path) -> Dict:
    if path.is_file():
        return json.loads(path.read_text(encoding="utf-8"))
    return {}


def main() -> None:
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    BIN_DIR.mkdir(parents=True, exist_ok=True)

    # Ensure exact_solver is compiled
    if not EXACT_EXE.is_file():
        subprocess.run(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", str(ORACLE_DIR / "exact_solver.cpp"), "-o", str(EXACT_EXE)],
            check=True,
        )

    # Compile read-only current v07 (src/main.cpp) and v06 (submit/solution.cpp) into scripts/oracle/bin/
    v07_exe = BIN_DIR / ("solver_v07.exe" if os.name == "nt" else "solver_v07")
    v06_exe = BIN_DIR / ("solver_v06.exe" if os.name == "nt" else "solver_v06")
    print("[BUILD] Compiling read-only solver_v07 (src/main.cpp) and solver_v06 (submit/solution.cpp)...")
    subprocess.run(["g++", "-O2", "-std=c++17", str(ROOT / "src" / "main.cpp"), "-o", str(v07_exe)], check=True)
    subprocess.run(["g++", "-O2", "-std=c++17", str(ROOT / "submit" / "solution.cpp"), "-o", str(v06_exe)], check=True)

    # Build test list: 2 samples + 14 mini tests
    tests: List[Tuple[str, str, Path]] = [
        ("sample1.in", "samples", ROOT / "tests" / "samples" / "sample1.in"),
        ("sample2.in", "samples", ROOT / "tests" / "samples" / "sample2.in"),
    ]
    manifest = json.loads((MINI_DIR / "manifest.json").read_text(encoding="utf-8"))
    for m in manifest:
        tests.append((m["file"], m["family"], MINI_DIR / m["file"]))

    # Load existing exact DB (append/upgrade-only)
    db = load_json_if_exists(EXACT_JSON)
    records: Dict[str, Dict] = db.get("tests", {})

    print("\n=== STAGE 1A: EXACT SOLVER (100% PROVEN GLOBAL OPTIMUM) ===")
    print(f"{'Test':<28} {'Fam':<12} {'N':>2} {'Status':<14} {'ExactPts':>10} {'DualUB':>10} {'Time(s)':>8} {'States':>8}")
    print("-" * 102)

    for name, fam, path in tests:
        cmd = [str(EXACT_EXE), "--input", str(path), "--timeout", "30"]
        if fam == "samples":
            cmd.append("--brutecheck")
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode not in (0, 1):
            raise RuntimeError(f"exact_solver error on {name}: rc={res.returncode} stderr={res.stderr}")
        out = json.loads(res.stdout.strip())
        ok, sc_pts, sc_err = verify_with_scorer(path, out["pi"])
        if not ok:
            raise RuntimeError(f"EXACT OUTPUT INVALID BY LOCAL_SCORER on {name}: {sc_err}")
        if abs(sc_pts - out["points"]) > 1e-6:
            raise RuntimeError(f"Scorer mismatch on {name}: exact={out['points']} vs scorer={sc_pts}")

        out["family"] = fam
        out["file"] = name
        out["scorer_points"] = sc_pts
        out["scorer_detail"] = sc_err

        # Append/upgrade-only rule
        prev = records.get(name)
        if (prev is None) or (out["points"] > prev.get("points", -1.0) + 1e-12) or (
            out["status"] == "PROVEN_OPTIMAL" and prev.get("status") != "PROVEN_OPTIMAL"
        ):
            records[name] = out

        print(
            f"{name:<28} {fam:<12} {out['N']:>2} {out['status']:<14} "
            f"{out['points']:>10.6f} {out['dual_ub_points']:>10.6f} "
            f"{out['elapsed_sec']:>8.4f} {out['states_explored']:>8d}"
        )

    EXACT_JSON.write_text(
        json.dumps({"schema": "exact_mini_v1", "tests": records}, indent=2),
        encoding="utf-8",
    )
    print(f"\n[SAVED] {EXACT_JSON}")

    # Stage 1B: Evaluate v07 (src/main.cpp) and v06 (submit/solution.cpp) vs Exact
    print("\n=== STAGE 1B: CURRENT SOLVERS (v07 & v06) vs EXACT OPTIMUM ===")
    print(
        f"{'Test':<28} {'Fam':<12} {'Exact':>10} {'v07':>10} {'v07%Opt':>8} {'v06':>10} {'v06%Opt':>8} {'v07_dE_edges':>12}"
    )
    print("-" * 108)

    def eval_one(item: Tuple[str, str, Path]) -> Dict:
        name, fam, path = item
        ex = records[name]
        ex_pts = ex["points"]
        ex_edges = edge_set(ex["pi"])

        pi07, t07 = run_solver_exe(v07_exe, path, timeout_s=20.0)
        ok07, pts07, err07 = verify_with_scorer(path, pi07)
        assert ok07, f"v07 invalid on {name}: {err07}"
        pct07 = 100.0 * pts07 / ex_pts if ex_pts > 0 else 100.0
        diff07 = len(ex_edges - edge_set(pi07))

        pi06, t06 = run_solver_exe(v06_exe, path, timeout_s=20.0)
        ok06, pts06, err06 = verify_with_scorer(path, pi06)
        assert ok06, f"v06 invalid on {name}: {err06}"
        pct06 = 100.0 * pts06 / ex_pts if ex_pts > 0 else 100.0
        diff06 = len(ex_edges - edge_set(pi06))

        return {
            "file": name,
            "family": fam,
            "N": ex["N"],
            "exact_points": ex_pts,
            "exact_G": ex["G"],
            "exact_cost": ex["cost"],
            "exact_B": ex["B"],
            "exact_E": ex["E"],
            "v07_points": pts07,
            "v07_pct_opt": pct07,
            "v07_gap": ex_pts - pts07,
            "v07_time_sec": round(t07, 4),
            "v07_missing_edges": diff07,
            "v07_detail": err07,
            "v07_pi": pi07,
            "v06_points": pts06,
            "v06_pct_opt": pct06,
            "v06_gap": ex_pts - pts06,
            "v06_time_sec": round(t06, 4),
            "v06_missing_edges": diff06,
            "v06_detail": err06,
            "v06_pi": pi06,
        }

    with ThreadPoolExecutor(max_workers=4) as pool:
        eval_rows = list(pool.map(eval_one, tests))

    for r in eval_rows:
        print(
            f"{r['file']:<28} {r['family']:<12} {r['exact_points']:>10.6f} {r['v07_points']:>10.6f} {r['v07_pct_opt']:>7.3f}% "
            f"{r['v06_points']:>10.6f} {r['v06_pct_opt']:>7.3f}% {r['v07_missing_edges']:>5d}/{r['N']-1:<2d}"
        )

    mini_only = [r for r in eval_rows if r["family"] != "samples"]
    avg_v07 = sum(r["v07_pct_opt"] for r in mini_only) / len(mini_only)
    avg_v06 = sum(r["v06_pct_opt"] for r in mini_only) / len(mini_only)
    n100_v07 = sum(1 for r in mini_only if r["v07_gap"] <= 1e-6)
    n100_v06 = sum(1 for r in mini_only if r["v06_gap"] <= 1e-6)
    print("-" * 108)
    print(f"14 Mini-Tests Summary: v07 Avg={avg_v07:.4f}% ({n100_v07}/14 exact 100%) | v06 Avg={avg_v06:.4f}% ({n100_v06}/14 exact 100%)")

    subopt = [r for r in mini_only if r["v07_gap"] > 1e-6 or r["v06_gap"] > 1e-6]
    if subopt:
        print("\n=== SUBOPTIMAL CASES (<100% OPT) BREAKDOWN ===")
        for r in subopt:
            print(
                f"  {r['file']} ({r['family']}): Exact={r['exact_points']:.6f} | "
                f"v07={r['v07_points']:.6f} (gap={r['v07_gap']:.6f}, {r['v07_pct_opt']:.4f}%) | "
                f"v06={r['v06_points']:.6f} (gap={r['v06_gap']:.6f}, {r['v06_pct_opt']:.4f}%)"
            )
            print(f"    Exact: G={r['exact_G']:.3f} Cost={r['exact_cost']}/{r['exact_B']} ({100*r['exact_cost']/r['exact_B']:.3f}%) E={r['exact_E']:.3f}")
            print(f"    v07  : {r['v07_detail']}")
            print(f"    v06  : {r['v06_detail']}")

    EVAL_JSON.write_text(
        json.dumps(
            {
                "summary_mini14": {
                    "v07_avg_pct_opt": avg_v07,
                    "v07_exact_count": n100_v07,
                    "v06_avg_pct_opt": avg_v06,
                    "v06_exact_count": n100_v06,
                },
                "rows": eval_rows,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"[SAVED] {EVAL_JSON}")


if __name__ == "__main__":
    main()
