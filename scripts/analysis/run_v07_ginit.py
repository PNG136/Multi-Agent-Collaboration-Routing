import concurrent.futures
import os
import re
import subprocess
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
EXE = os.path.join(ROOT, "scripts", "analysis", "probe_v07_q1_q2.exe")
G = os.path.join(ROOT, "tests", "generated")
TESTS = [
    ("risk_11_n175", "test_11_risk_n175.in"),
    ("risk_12_n300", "test_12_risk_n300.in"),
    ("risk_13_n385", "test_13_risk_n385.in"),
    ("risk_14_n460", "test_14_risk_n460.in"),
    ("risk_15_n500", "test_15_risk_n500.in"),
    ("gain_04_n440", "test_04_gain_n440.in"),
    ("tight_08_n350", "test_08_tight_budget_n350.in"),
    ("dense_18_n350", "test_18_dense_dag_n350.in"),
]
VARS = ["g70", "g85"]
SEEDS = [0, 1]
RE = re.compile(r"pts=([0-9.]+) \| seed=([0-9.]+) \| gH1=(\d+) gSeed=(\d+) Gap85=(\d+) gFin=(\d+) \| ok=(\d)")


def run(tn, fn, var, s):
    p = subprocess.run([EXE, os.path.join(G, fn), "4", str(s), var], capture_output=True, text=True, timeout=60)
    m = RE.search(p.stdout)
    if p.returncode != 0 or not m:
        raise RuntimeError(f"{tn} {var} {s}: rc={p.returncode} out={p.stdout} err={p.stderr}")
    assert m.group(7) == "1", f"INVALID {tn} {var} {s}"
    return tn, var, s, [float(m.group(i)) for i in range(1, 7)]


def main():
    t0 = time.time()
    res = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(run, tn, fn, v, s) for s in SEEDS for tn, fn in TESTS for v in VARS]
        for f in concurrent.futures.as_completed(futs):
            tn, v, s, vals = f.result()
            res[(tn, v, s)] = vals
    print("=== g_init_ref 0.70*est_S vs 0.85*est_S (Hungarian #1 only; Beam avg_step_S unchanged) | 10op_C3 + G_ap floor, no eject25 | 2 seeds ===")
    print(f"  {'Test':14s} | {'seed70':>9s} {'seed85':>9s} {'dSeed':>8s} | {'gH1_70':>7s} {'gH1_85':>7s} {'gSd70':>7s} {'gSd85':>7s} | {'fin70':>9s} {'fin85':>9s} {'dFin':>8s} | s0/s1 dFin")
    tot = {"seed70": 0, "seed85": 0, "fin70": 0, "fin85": 0}
    fam = {}
    for tn, _ in TESTS:
        a = [res[(tn, "g70", s)] for s in SEEDS]
        b = [res[(tn, "g85", s)] for s in SEEDS]
        avg = lambda L, i: sum(x[i] for x in L) / len(L)
        s70, s85, f70, f85 = avg(a, 1), avg(b, 1), avg(a, 0), avg(b, 0)
        tot["seed70"] += s70; tot["seed85"] += s85; tot["fin70"] += f70; tot["fin85"] += f85
        fk = tn.split("_")[0]
        fam[fk] = fam.get(fk, 0.0) + (f85 - f70)
        per = " / ".join(f"{b[i][0]-a[i][0]:+.4f}" for i in range(len(SEEDS)))
        print(f"  {tn:14s} | {s70:9.4f} {s85:9.4f} {s85-s70:+8.4f} | {avg(a,2):7.0f} {avg(b,2):7.0f} {avg(a,3):7.0f} {avg(b,3):7.0f} | {f70:9.4f} {f85:9.4f} {f85-f70:+8.4f} | {per}")
    print(f"  >> SEED SUM: g70={tot['seed70']:.4f} g85={tot['seed85']:.4f} d={tot['seed85']-tot['seed70']:+.4f}")
    print(f"  >> FINAL SUM (mean of 2 seeds): g70={tot['fin70']:.4f} g85={tot['fin85']:.4f} d={tot['fin85']-tot['fin70']:+.4f}")
    print("  >> Per-family dFin: " + ", ".join(f"{k}={v:+.4f}" for k, v in fam.items()))
    print(f"Done in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
