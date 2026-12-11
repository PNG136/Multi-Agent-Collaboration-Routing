#!/usr/bin/env python3
"""Side-by-side 33-test ablation (25 generated + 8 stress) + SA throughput (M iter/s):
  - V06       : submit/history/solution_v06.cpp (exact v06)
  - A2_8op    : V06 without selective_eject25
  - A1_9op    : V07 without 3-Cycle (9-op: Eq4 + Dir3Opt i=0 + G_ap, no eject25)
  - V07_10op  : scripts/analysis/v07_bundled_test.cpp (exact v07 Package B)
Strictly READ-ONLY on src/, submit/, and archive/.
"""

import concurrent.futures
import json
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
GEN_DIR = ROOT / "tests" / "generated"
STRESS_DIR = ROOT / "scripts" / "analysis" / "stress_tests"
SCORER = ROOT / "tools" / "local_scorer.exe"
OUT_DIR = ROOT / "scripts" / "analysis"

V06_SRC = (ROOT / "submit" / "history" / "solution_v06.cpp").read_text(encoding="utf-8")
V07_SRC = (OUT_DIR / "v07_bundled_test.cpp").read_text(encoding="utf-8")


def instrument_rate(src: str) -> str:
    anchor = "if(ns>=end_s||ns>=TL)break;"
    assert anchor in src, "Missing run_sa loop anchor!"
    rep = 'if(ns>=end_s||ns>=TL){if(bud>1.0)std::fprintf(stderr,"SA_RATE=%.4f\\n",double(it)*1e-6/max(1e-6,ns-s0));break;}'
    return src.replace(anchor, rep, 1)


def build_variants():
    # 1. V06
    s_v06 = instrument_rate(V06_SRC)

    # 2. A2_8op: V06 minus selective_eject25 call
    ej_call = "if(ctx.selective_eject25(bpi,bm))ctx.polish(bpi,bm);"
    assert ej_call in V06_SRC, "Missing eject25 call in v06!"
    s_a2 = instrument_rate(V06_SRC.replace(ej_call, "", 1))

    # 3. V07_10op
    s_v07 = instrument_rate(V07_SRC)

    # 4. A1_9op: V07 with NOPS=9 (drops oid==9 3-Cycle)
    nops10 = (
        "static constexpr int NOPS=10;\n"
        "const double fl[NOPS]={0.03,0.17,0.15,0.05,0.04,0.06,0.06,0.04,0.02,0.02};\n"
        "const double mx[NOPS]={0.10,0.35,0.34,0.14,0.10,0.20,0.18,0.12,0.16,0.14};\n"
        "double ow[NOPS]={0.06,0.24,0.20,0.09,0.05,0.11,0.10,0.06,0.05,0.04};"
    )
    nops9 = (
        "static constexpr int NOPS=9;\n"
        "const double fl[NOPS]={0.03,0.17,0.15,0.05,0.04,0.06,0.06,0.04,0.02};\n"
        "const double mx[NOPS]={0.10,0.35,0.34,0.14,0.10,0.20,0.18,0.12,0.16};\n"
        "double ow[NOPS]={0.06,0.25,0.20,0.09,0.06,0.12,0.10,0.06,0.06};"
    )
    assert nops10 in V07_SRC, "Missing NOPS=10 block in v07!"
    s_a1 = instrument_rate(V07_SRC.replace(nops10, nops9, 1))

    variants = [("V06", s_v06), ("A2_8op", s_a2), ("A1_9op", s_a1), ("V07_10op", s_v07)]
    exes = {}
    for name, code in variants:
        cpp = OUT_DIR / f"ablate_v07_{name}.cpp"
        exe = OUT_DIR / f"ablate_v07_{name}.exe"
        cpp.write_text(code, encoding="utf-8")
        res = subprocess.run(["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", str(cpp), "-o", str(exe)],
                             capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"Compile {name} failed:\n{res.stderr}")
        exes[name] = exe
    print("Compiled all 4 ablation binaries cleanly.", flush=True)
    return exes


def run_one(vname, exe, tname, in_path):
    in_bytes = in_path.read_bytes()
    proc = subprocess.run([str(exe)], input=in_bytes, capture_output=True, timeout=20)
    if proc.returncode != 0:
        raise RuntimeError(f"{vname} RTE on {tname}")
    err_txt = proc.stderr.decode("utf-8", errors="replace")
    m = re.search(r"SA_RATE=([0-9.]+)", err_txt)
    rate = float(m.group(1)) if m else 0.0
    with tempfile.NamedTemporaryFile("wb", suffix=".out", delete=False) as tf:
        tf.write(proc.stdout)
        out_p = Path(tf.name)
    try:
        sc = subprocess.run([str(SCORER), str(in_path), str(out_p)], capture_output=True, text=True)
        if sc.returncode != 0 or "VALID" not in sc.stderr:
            raise RuntimeError(f"{vname} INVALID on {tname}: {sc.stderr}")
        score = float(sc.stdout.strip())
    finally:
        out_p.unlink(missing_ok=True)
    return vname, tname, score, rate


def main():
    t0 = time.time()
    exes = build_variants()
    vnames = ["V06", "A2_8op", "A1_9op", "V07_10op"]

    gen_tests = sorted(GEN_DIR.glob("test_*.in"))
    stress_tests = sorted(STRESS_DIR.glob("stress_*.in"))
    all_tests = [(p.name, p, "gen") for p in gen_tests] + [(p.name, p, "stress") for p in stress_tests]

    jobs = [(vn, exes[vn], tn, p) for (tn, p, _) in all_tests for vn in vnames]
    res = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(run_one, vn, exe, tn, p) for (vn, exe, tn, p) in jobs]
        for f in concurrent.futures.as_completed(futs):
            vn, tn, sc, rt = f.result()
            res[(vn, tn)] = (sc, rt)

    print("\n=== SIDE-BY-SIDE 33-TEST ABLATION (V06 vs A2_8op_noEj vs A1_9op_Eq4 vs V07_10op) ===")
    print(f"  {'File':<28} | {'V06':>8} | {'A2_8op':>8} | {'A1_9op':>8} | {'V07_10':>8} | {'d9-6':>7} | {'d10-6':>7} | {'r6/r9/r10':>14}")
    print("  " + "-" * 105)

    def grp_of(fn):
        if "gain" in fn: return "gain"
        if "tight" in fn: return "tight_budget"
        if "risk" in fn: return "risk"
        if "dense" in fn: return "dense_dag"
        if "mixed" in fn: return "mixed"
        if "sparse" in fn: return "sparse_path"
        return "heavy_tail"

    sums = {k: {vn: 0.0 for vn in vnames} for k in ["gen", "stress", "all", "gain", "tight_budget", "risk", "dense_dag", "mixed", "sparse_path", "heavy_tail"]}
    rates = {vn: [] for vn in vnames}
    wins = {vn: {"gen": 0, "stress": 0} for vn in vnames}

    for tn, _, kind in all_tests:
        g = grp_of(tn)
        sc = {vn: res[(vn, tn)][0] for vn in vnames}
        rt = {vn: res[(vn, tn)][1] for vn in vnames}
        for vn in vnames:
            sums[kind][vn] += sc[vn]
            sums["all"][vn] += sc[vn]
            sums[g][vn] += sc[vn]
            if rt[vn] > 0: rates[vn].append(rt[vn])
            if sc[vn] > sc["V06"] + 1e-6: wins[vn][kind] += 1
        print(f"  {tn:<28} | {sc['V06']:8.4f} | {sc['A2_8op']:8.4f} | {sc['A1_9op']:8.4f} | {sc['V07_10op']:8.4f} | {sc['A1_9op']-sc['V06']:+7.4f} | {sc['V07_10op']-sc['V06']:+7.4f} | {rt['V06']:4.1f}/{rt['A1_9op']:4.1f}/{rt['V07_10op']:4.1f}")

    print("\n--- SUMMARY BY FAMILY ---")
    print(f"  {'Family':<14} | {'V06':>9} | {'A2_8op (d)':>16} | {'A1_9op (d)':>16} | {'V07_10op (d)':>16}")
    print("  " + "-" * 80)
    for k in ["gain", "tight_budget", "risk", "dense_dag", "mixed", "gen", "sparse_path", "heavy_tail", "stress", "all"]:
        b = sums[k]["V06"]
        print(f"  {k:<14} | {b:9.4f} | {sums[k]['A2_8op']:8.4f} ({sums[k]['A2_8op']-b:+6.3f}) | {sums[k]['A1_9op']:8.4f} ({sums[k]['A1_9op']-b:+6.3f}) | {sums[k]['V07_10op']:8.4f} ({sums[k]['V07_10op']-b:+6.3f})")

    print("\n--- THROUGHPUT (M iter/s) & WINS VS FRESH V06 ---")
    for vn in vnames:
        avg_r = sum(rates[vn]) / max(1, len(rates[vn]))
        print(f"  {vn:<10}: avg_rate={avg_r:5.2f} M/s | gen_wins={wins[vn]['gen']:2d}/25 | stress_wins={wins[vn]['stress']}/8")

    out_p = OUT_DIR / "ablate_v07_33_results.json"
    out_p.write_text(json.dumps({"sums": sums, "wins": wins, "rates": {k: sum(v)/len(v) for k, v in rates.items()},
                                 "per_test": {tn: {vn: {"score": res[(vn, tn)][0], "rate": res[(vn, tn)][1]} for vn in vnames} for tn, _, _ in all_tests}}, indent=2), encoding="utf-8")
    print(f"\nDone in {time.time()-t0:.1f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
