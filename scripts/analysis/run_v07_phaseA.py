#!/usr/bin/env python3
"""Master Orchestrator for v07 Phase A Diagnosis & 3 Breakthrough Levers:
  Part 1: Stress-Time (4.65s vs 15s vs 45s) on 6 representative N=500 tests (+ dumps converged 4.65s v06 tours)
  Part 2: Risk group Ts diagnosis (0.25 vs 0.32 vs 0.42) on all 5 risk tests (test_11..15)
  Part 3: Lever A (FastSA Pade+FastExp+DynMask vs v06 Exact), Lever B (Eq-Len Directed 4-Opt in SA & Polish),
          Lever C (ALNS Destroy K=15..30 + Exact-Scan Regret-2 on converged v06 tours).
"""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parent.parent.parent
ANA = ROOT / "scripts" / "analysis"
TOUR_DIR = ANA / "v07_v06_tours"
TOUR_DIR.mkdir(exist_ok=True)

EXE_ST = str(ANA / "probe_v07_stress_time.exe")
EXE_LA = str(ANA / "probe_v07_leverA_fastsa.exe")
EXE_LB = str(ANA / "probe_v07_leverB_4opt.exe")
EXE_LC = str(ANA / "probe_v07_leverC_alns.exe")

TESTS_6 = [
    ("test_05_gain_n500", "tests/generated/test_05_gain_n500.in"),
    ("test_10_tight_budget_n500", "tests/generated/test_10_tight_budget_n500.in"),
    ("test_15_risk_n500", "tests/generated/test_15_risk_n500.in"),
    ("test_20_dense_dag_n500", "tests/generated/test_20_dense_dag_n500.in"),
    ("stress_04_sparse_n500", "scripts/analysis/stress_tests/stress_04_sparse_n500.in"),
    ("stress_08_heavytail_n500", "scripts/analysis/stress_tests/stress_08_heavytail_n500.in"),
]

RISK_5 = [
    "tests/generated/test_11_risk_n175.in",
    "tests/generated/test_12_risk_n300.in",
    "tests/generated/test_13_risk_n385.in",
    "tests/generated/test_14_risk_n460.in",
    "tests/generated/test_15_risk_n500.in",
]


def run_cmd(cmd, timeout=180):
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        return f"ERR({r.returncode}): {r.stderr.strip()}"
    return r.stdout.strip()


def main():
    print("========================================================================================================")
    print("PART 1: STRESS-TIME SCALING (4.65s vs 15.0s vs 45.0s) ON 6 REPRESENTATIVE N=500 TESTS")
    print("========================================================================================================")
    st_jobs = []
    for name, p in TESTS_6:
        sol_p = str(TOUR_DIR / f"{name}.sol")
        st_jobs.append([EXE_ST, p, "4.65", "0.42", sol_p])
        st_jobs.append([EXE_ST, p, "15.00", "0.42"])
        st_jobs.append([EXE_ST, p, "45.00", "0.42"])

    with ThreadPoolExecutor(max_workers=4) as ex:
        st_outs = list(ex.map(lambda c: run_cmd(c, timeout=240), st_jobs))
    for o in st_outs:
        print(o, flush=True)

    print("\n========================================================================================================")
    print("PART 2: RISK GROUP (test_11..15) Ts MELTDOWN DIAGNOSIS (Ts = 0.25 vs 0.32 vs 0.42)")
    print("========================================================================================================")
    rk_jobs = [[EXE_ST, p, "4.65", ts] for p in RISK_5 for ts in ("0.25", "0.32", "0.42")]
    with ThreadPoolExecutor(max_workers=4) as ex:
        rk_outs = list(ex.map(lambda c: run_cmd(c, timeout=45), rk_jobs))
    for o in rk_outs:
        print(o, flush=True)

    print("\n========================================================================================================")
    print("PART 3A: LEVER A — 2x HOT-LOOP SA SPEEDUP (Pade ln(1+y) + FastExp + DynBitmask vs v06 Exact)")
    print("========================================================================================================")
    la_tests = [p for _, p in TESTS_6] + ["tests/generated/test_01_gain_n185.in"]
    la_jobs = [[EXE_LA, p, str(m)] for p in la_tests for m in (0, 1)]
    with ThreadPoolExecutor(max_workers=3) as ex:
        la_outs = list(ex.map(lambda c: run_cmd(c, timeout=45), la_jobs))
    for o in la_outs:
        print(o, flush=True)

    print("\n========================================================================================================")
    print("PART 3B: LEVER B — EQUAL-LENGTH CANDIDATE-GUIDED DIRECTED 4-OPT (L1=L2 in {2,3,4})")
    print("========================================================================================================")
    lb_sa_jobs = [[EXE_LB, p, str(m)] for _, p in TESTS_6 for m in (0, 1)]
    with ThreadPoolExecutor(max_workers=3) as ex:
        lb_outs = list(ex.map(lambda c: run_cmd(c, timeout=45), lb_sa_jobs))
    for o in lb_outs:
        print(o, flush=True)
    print("--- Lever B Post-v06 Deterministic Equal-Length 4-Opt Polish Sweep ---")
    for name, p in TESTS_6:
        sol_p = str(TOUR_DIR / f"{name}.sol")
        print(run_cmd([EXE_LB, p, "2", sol_p], timeout=30), flush=True)

    print("\n========================================================================================================")
    print("PART 3C: LEVER C — ALNS (Destroy K=15..30 + Exact-Scan Regret-2 + Quick Polish on converged v06 tours)")
    print("========================================================================================================")
    for name, p in TESTS_6:
        sol_p = str(TOUR_DIR / f"{name}.sol")
        print(run_cmd([EXE_LC, p, sol_p], timeout=30), flush=True)


if __name__ == "__main__":
    main()
