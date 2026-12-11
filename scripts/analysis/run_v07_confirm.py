import concurrent.futures
import json
import os
import re
import subprocess
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
EXE = os.path.join(ROOT, "scripts", "analysis", "probe_v07_q1_q2.exe")

TESTS_6 = [
    ("gain_n500",      os.path.join(ROOT, "tests", "generated", "test_05_gain_n500.in")),
    ("tight_n500",     os.path.join(ROOT, "tests", "generated", "test_10_tight_budget_n500.in")),
    ("risk_n500",      os.path.join(ROOT, "tests", "generated", "test_15_risk_n500.in")),
    ("dense_n500",     os.path.join(ROOT, "tests", "generated", "test_20_dense_dag_n500.in")),
    ("sparse_n500",    os.path.join(ROOT, "scripts", "analysis", "stress_tests", "stress_04_sparse_n500.in")),
    ("heavytail_n500", os.path.join(ROOT, "scripts", "analysis", "stress_tests", "stress_08_heavytail_n500.in")),
]

MODES = [
    (0, "V06_8op"),
    (2, "Eq4_2..4"),
    (3, "Eq4_2..6"),
    (4, "10op_C3"),
    (5, "HM_8op"),
    (7, "2x2s_Eq4"),
]
SEEDS = [0, 1, 2]

def run_one(tn, tp, mode, seed):
    p = subprocess.run([EXE, tp, str(mode), str(seed)], capture_output=True, text=True, timeout=60)
    if p.returncode != 0:
        raise RuntimeError(f"Failed {tn} m={mode} s={seed}: {p.stderr}")
    line = p.stdout.strip().splitlines()[-1]
    m = re.search(r"pts=([0-9.]+)\s*\|\s*its=\s*([0-9.]+)M\s*\(\s*([0-9.]+)M/s\).*ok=(\d+)", line)
    if not m:
        raise ValueError(line)
    ok = int(m.group(4))
    assert ok == 1, f"INVALID tour: {line}"
    return tn, mode, seed, float(m.group(1)), float(m.group(3))

def main():
    t0 = time.time()
    jobs = [(tn, tp, m, s) for s in SEEDS for tn, tp in TESTS_6 for (m, _) in MODES]
    res = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(run_one, tn, tp, m, s) for (tn, tp, m, s) in jobs]
        for f in concurrent.futures.as_completed(futs):
            tn, m, s, pts, rate = f.result()
            res[(tn, m, s)] = (pts, rate)

    print("=== 3-SEED MEAN (18 RUNS/MODE) EQUAL-TIME CONFIRMATION ON 6 N=500 TESTS ===", flush=True)
    hdr = f"  {'Test':15s} | " + " | ".join(f"{nm:>10s}" for _, nm in MODES)
    print(hdr, flush=True)
    sums = {m: 0.0 for m, _ in MODES}
    seed_sums = {m: [0.0, 0.0, 0.0] for m, _ in MODES}
    rates = {m: 0.0 for m, _ in MODES}
    wins = {m: 0 for m, _ in MODES}
    for tn, _ in TESTS_6:
        row = f"  {tn:15s} | "
        vals = []
        base_avg = sum(res[(tn, 0, s)][0] for s in SEEDS) / len(SEEDS)
        for m, _ in MODES:
            avg = sum(res[(tn, m, s)][0] for s in SEEDS) / len(SEEDS)
            for s in SEEDS:
                seed_sums[m][s] += res[(tn, m, s)][0]
                rates[m] += res[(tn, m, s)][1]
            sums[m] += avg
            if avg > base_avg + 1e-6:
                wins[m] += 1
            vals.append(f"{avg:10.5f}")
        print(row + " | ".join(vals), flush=True)
    print("  " + "-" * (len(hdr) - 2), flush=True)
    print(f"  {'MEAN SUM (6t)':15s} | " + " | ".join(f"{sums[m]:10.5f}" for m, _ in MODES), flush=True)
    print(f"  {'Delta vs V06':15s} | " + " | ".join(f"{sums[m]-sums[0]:+10.5f}" for m, _ in MODES), flush=True)
    print(f"  {'Seed0 Sum':15s} | " + " | ".join(f"{seed_sums[m][0]:10.5f}" for m, _ in MODES), flush=True)
    print(f"  {'Seed1 Sum':15s} | " + " | ".join(f"{seed_sums[m][1]:10.5f}" for m, _ in MODES), flush=True)
    print(f"  {'Seed2 Sum':15s} | " + " | ".join(f"{seed_sums[m][2]:10.5f}" for m, _ in MODES), flush=True)
    print(f"  {'Wins vs V06':15s} | " + " | ".join(f"{wins[m]:>7d}/6 " for m, _ in MODES), flush=True)
    print(f"  {'Avg M iter/s':15s} | " + " | ".join(f"{rates[m]/18:10.2f}" for m, _ in MODES), flush=True)
    out_p = os.path.join(ROOT, "scripts", "analysis", "v07_confirm_3seed.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump({f"{tn}_{m}_{s}": {"pts": v[0], "rate": v[1]} for (tn, m, s), v in res.items()}, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s -> {out_p}", flush=True)

if __name__ == "__main__":
    main()
