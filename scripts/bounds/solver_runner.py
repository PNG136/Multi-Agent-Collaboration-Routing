#!/usr/bin/env python3
"""Read-only compiler & runner for src/main.cpp (standard mode and --stress-time convergence)."""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from math_bounds import ProblemInstance, evaluate_permutation_exact, find_gpp

ROOT_DIR = Path(__file__).resolve().parent.parent.parent
SRC_DIR = ROOT_DIR / "src"
SCORER_CPP = ROOT_DIR / "tools" / "local_scorer.cpp"
SCORER_EXE = ROOT_DIR / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")


def ensure_scorer(gpp: str) -> Path:
    if SCORER_EXE.is_file() and SCORER_EXE.stat().st_mtime >= SCORER_CPP.stat().st_mtime:
        return SCORER_EXE
    cmd = [gpp, "-O2", "-std=c++17", "-Wall", "-Wextra", str(SCORER_CPP), "-o", str(SCORER_EXE)]
    if os.name == "nt":
        cmd.insert(3, "-static")
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Failed compiling local_scorer:\n{res.stderr}")
    return SCORER_EXE


def compile_readonly_solver(
    tmp_dir: Path,
    override_time_limit: Optional[float] = None,
    override_seed: Optional[int] = None,
    exe_name: str = "solver_ro",
) -> Path:
    """Compile src/main.cpp into tmp_dir without ever touching the real src/ directory."""
    gpp = find_gpp()
    ensure_scorer(gpp)

    suffix = ".exe" if os.name == "nt" else ""
    exe_path = tmp_dir / f"{exe_name}{suffix}"

    if override_time_limit is None and override_seed is None:
        src_main = SRC_DIR / "main.cpp"
    else:
        # Copy src/ into an isolated subdirectory inside tmp_dir to apply stress-time / seed overrides
        staged_src = tmp_dir / f"staged_{exe_name}"
        if staged_src.exists():
            shutil.rmtree(staged_src)
        shutil.copytree(SRC_DIR, staged_src)

        solver_hpp = staged_src / "solver.hpp"
        code = solver_hpp.read_text(encoding="utf-8")
        if override_time_limit is not None:
            new_code, n_sub = re.subn(
                r"(TIME_LIMIT_SEC\s*=\s*)[0-9]+(?:\.[0-9]+)?",
                rf"\g<1>{override_time_limit:.4f}",
                code,
                count=1,
            )
            if n_sub == 0:
                raise RuntimeError("Could not locate TIME_LIMIT_SEC constant in temporary solver.hpp copy.")
            code = new_code
        if override_seed is not None:
            code = re.sub(
                r"Xoshiro256SS\s+rng\s*\(\s*0x[0-9A-Fa-f]+ULL\s*\)",
                f"Xoshiro256SS rng(0x{override_seed:016X}ULL)",
                code,
                count=1,
            )
        solver_hpp.write_text(code, encoding="utf-8")
        src_main = staged_src / "main.cpp"

    cmd = [gpp, "-O2", "-std=c++17", "-Wall", "-Wextra", str(src_main), "-o", str(exe_path)]
    if os.name == "nt":
        cmd.insert(3, "-static")
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Failed compiling solver:\n{res.stderr}")
    return exe_path


def run_solver_on_instance(
    solver_exe: Path,
    inst: ProblemInstance,
    tmp_dir: Path,
    hard_timeout: float = 5.0,
) -> Dict:
    """Execute compiled solver on one instance, verify with local_scorer & exact evaluator."""
    out_path = tmp_dir / f"{inst.path.stem}.out"
    t0 = time.perf_counter()
    try:
        with inst.path.open("rb") as fin, out_path.open("wb") as fout:
            proc = subprocess.run(
                [str(solver_exe)],
                stdin=fin,
                stdout=fout,
                stderr=subprocess.PIPE,
                timeout=hard_timeout,
            )
        elapsed = time.perf_counter() - t0
    except subprocess.TimeoutExpired:
        return {"status": "TLE", "elapsed_sec": time.perf_counter() - t0, "points": 0.0}

    if proc.returncode != 0:
        return {"status": "RTE", "elapsed_sec": elapsed, "points": 0.0}

    sc_res = subprocess.run(
        [str(SCORER_EXE), str(inst.path), str(out_path)],
        capture_output=True,
        text=True,
    )
    if sc_res.returncode != 0 or sc_res.stderr.strip().startswith("INVALID"):
        return {
            "status": "INVALID",
            "elapsed_sec": elapsed,
            "points": 0.0,
            "reason": sc_res.stderr.strip(),
        }

    scorer_pts = float(sc_res.stdout.strip())
    pi = [int(x) for x in out_path.read_text(encoding="ascii").split()]
    exact = evaluate_permutation_exact(inst, pi)
    assert abs(scorer_pts - exact["points"]) < 1e-6, (
        f"Scorer mismatch on {inst.path.name}: local_scorer={scorer_pts} vs exact={exact['points']}"
    )

    return {
        "status": "OK",
        "elapsed_sec": elapsed,
        "points": scorer_pts,
        "cost": exact["cost"],
        "G": exact["G"],
        "E": exact["E"],
        "Q": exact["Q"],
        "U": exact["U"],
    }


def run_stress_convergence(
    instances: List[Tuple[str, ProblemInstance, Dict]],
    max_stress_sec: float,
) -> List[Dict]:
    """Measure score convergence curve across time budgets up to max_stress_sec."""
    base_times = [0.5, 1.5, 4.65, 10.0, 15.0, 30.0]
    schedule = [t for t in base_times if t < max_stress_sec - 1e-6]
    schedule.append(float(max_stress_sec))
    schedule = sorted(set(round(t, 2) for t in schedule))

    results: List[Dict] = []
    with tempfile.TemporaryDirectory() as tmpdir_str:
        tmp_dir = Path(tmpdir_str)
        exes: Dict[float, Path] = {}
        for t_lim in schedule:
            tag = f"stress_{str(t_lim).replace('.', '_')}"
            exes[t_lim] = compile_readonly_solver(tmp_dir, override_time_limit=t_lim, exe_name=tag)

        for group, inst, bounds in instances:
            curve = []
            for t_lim in schedule:
                res = run_solver_on_instance(
                    exes[t_lim],
                    inst,
                    tmp_dir,
                    hard_timeout=max(t_lim + 3.0, 5.0),
                )
                curve.append(
                    {
                        "time_limit": t_lim,
                        "elapsed_sec": res["elapsed_sec"],
                        "status": res["status"],
                        "score": res["points"],
                        "ratio_pct": (100.0 * res["points"] / bounds["UB_tight"])
                        if bounds["UB_tight"] > 0
                        else 100.0,
                    }
                )
            results.append(
                {
                    "file": inst.path.name,
                    "group": group,
                    "N": inst.N,
                    "M": inst.M,
                    "UB_tight": bounds["UB_tight"],
                    "curve": curve,
                }
            )
    return results
