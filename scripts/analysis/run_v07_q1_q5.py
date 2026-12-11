import concurrent.futures
import json
import os
import re
import subprocess
import sys
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
EXE_Q12 = os.path.join(ROOT, "scripts", "analysis", "probe_v07_q1_q2.exe")
EXE_Q35 = os.path.join(ROOT, "scripts", "analysis", "probe_v07_q3_q5.exe")

TESTS_6 = [
    ("gain_n500",      os.path.join(ROOT, "tests", "generated", "test_05_gain_n500.in")),
    ("tight_n500",     os.path.join(ROOT, "tests", "generated", "test_10_tight_budget_n500.in")),
    ("risk_n500",      os.path.join(ROOT, "tests", "generated", "test_15_risk_n500.in")),
    ("dense_n500",     os.path.join(ROOT, "tests", "generated", "test_20_dense_dag_n500.in")),
    ("sparse_n500",    os.path.join(ROOT, "scripts", "analysis", "stress_tests", "stress_04_sparse_n500.in")),
    ("heavytail_n500", os.path.join(ROOT, "scripts", "analysis", "stress_tests", "stress_08_heavytail_n500.in")),
]

TESTS_RISK5 = [
    ("risk_11_n175", os.path.join(ROOT, "tests", "generated", "test_11_risk_n175.in")),
    ("risk_12_n300", os.path.join(ROOT, "tests", "generated", "test_12_risk_n300.in")),
    ("risk_13_n385", os.path.join(ROOT, "tests", "generated", "test_13_risk_n385.in")),
    ("risk_14_n460", os.path.join(ROOT, "tests", "generated", "test_14_risk_n460.in")),
    ("risk_15_n500", os.path.join(ROOT, "tests", "generated", "test_15_risk_n500.in")),
]

TESTS_HT4 = [
    ("ht_05_n280", os.path.join(ROOT, "scripts", "analysis", "stress_tests", "stress_05_heavytail_n280.in")),
    ("ht_06_n380", os.path.join(ROOT, "scripts", "analysis", "stress_tests", "stress_06_heavytail_n380.in")),
    ("ht_07_n450", os.path.join(ROOT, "scripts", "analysis", "stress_tests", "stress_07_heavytail_n450.in")),
    ("ht_08_n500", os.path.join(ROOT, "scripts", "analysis", "stress_tests", "stress_08_heavytail_n500.in")),
]

TESTS_HM_EXTRA = [
    ("risk_14_n460",  os.path.join(ROOT, "tests", "generated", "test_14_risk_n460.in")),
    ("dense_18_n350", os.path.join(ROOT, "tests", "generated", "test_18_dense_dag_n350.in")),
    ("mixed_25_n500", os.path.join(ROOT, "tests", "generated", "test_25_mixed_n500.in")),
]

SAVED_TOURS_DIR = os.path.join(ROOT, "scripts", "analysis", "v07_v06_tours")


def run_one(exe, test_name, test_path, mode, extra_arg=None):
    cmd = [exe, test_path, str(mode)]
    if extra_arg:
        cmd.append(extra_arg)
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    if p.returncode != 0:
        raise RuntimeError(f"Failed {cmd}: {p.stderr}")
    line = p.stdout.strip().splitlines()[-1]
    return test_name, mode, line


def parse_q12(line):
    m = re.search(
        r"pts=([0-9.]+)\s*\|\s*its=\s*([0-9.]+)M\s*\(\s*([0-9.]+)M/s\)\s*\|\s*a4=\s*(\d+)\s*i4=\s*(\d+)\s*aC3=\s*(\d+)\s*iC3=\s*(\d+)\s*\|\s*ok=(\d+)",
        line,
    )
    if not m:
        raise ValueError(f"Cannot parse q12 line: {line}")
    return {
        "pts": float(m.group(1)),
        "its_M": float(m.group(2)),
        "rate_Ms": float(m.group(3)),
        "a4": int(m.group(4)),
        "i4": int(m.group(5)),
        "aC3": int(m.group(6)),
        "iC3": int(m.group(7)),
        "ok": int(m.group(8)),
        "raw": line,
    }


def parse_pts_ok(line):
    m_pts = re.search(r"pts=([0-9.]+)", line)
    m_ok = re.search(r"ok=(\d+)", line)
    return {"pts": float(m_pts.group(1)), "ok": int(m_ok.group(1)), "raw": line}


def run_batch(jobs, max_workers):
    res = {}
    if max_workers == 1:
        for exe, tn, tp, md, ex in jobs:
            tname, mode, line = run_one(exe, tn, tp, md, ex)
            res[(tname, mode)] = line
    else:
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
            futs = [pool.submit(run_one, exe, tn, tp, md, ex) for (exe, tn, tp, md, ex) in jobs]
            for f in concurrent.futures.as_completed(futs):
                tname, mode, line = f.result()
                res[(tname, mode)] = line
    return res


def main():
    t_all = time.time()
    out = {}

    # 1. Q1 already completed cleanly (0.989x); skip if --skip-q1 passed
    if "--skip-q1" not in sys.argv:
        print("=== [Q1] SEQUENTIAL (1-WORKER) L1 cur_sr[512] + FlatCand THROUGHPUT & SCORE ===", flush=True)
        jobs_q1 = []
        for tn, tp in TESTS_6:
            jobs_q1.append((EXE_Q12, tn, tp, 0, None))
            jobs_q1.append((EXE_Q12, tn, tp, 1, None))
        raw_q1 = run_batch(jobs_q1, max_workers=1)
        q1_data = {}
        sum_m0 = sum_m1 = 0.0
        sum_r0 = sum_r1 = 0.0
        for tn, _ in TESTS_6:
            d0 = parse_q12(raw_q1[(tn, 0)])
            d1 = parse_q12(raw_q1[(tn, 1)])
            q1_data[tn] = {"M0": d0, "M1": d1}
            sum_m0 += d0["pts"]; sum_m1 += d1["pts"]
            sum_r0 += d0["rate_Ms"]; sum_r1 += d1["rate_Ms"]
            sp = d1["rate_Ms"] / max(1e-6, d0["rate_Ms"])
            print(f"  {tn:15s} | V06={d0['pts']:8.5f} ({d0['rate_Ms']:5.2f}M/s) | L1={d1['pts']:8.5f} ({d1['rate_Ms']:5.2f}M/s) | dPts={d1['pts']-d0['pts']:+.5f} | speedup={sp:.3f}x | ok={d0['ok']}{d1['ok']}", flush=True)
        print(f"  >> Q1 TOTAL: V06={sum_m0:.5f} | L1={sum_m1:.5f} (dPts={sum_m1-sum_m0:+.5f}) | AvgRate: {sum_r0/6:.2f} -> {sum_r1/6:.2f} M/s ({sum_r1/sum_r0:.3f}x)", flush=True)
        out["Q1"] = q1_data

    # 2. Q2 & Q4a: Equal-Time (3 workers) on 6 N=500 tests across modes 1, 2, 3, 4, 5, 6
    print("\n=== [Q2 & Q4a] EQUAL-TIME (3-WORKERS) OPERATORS & HOT-MELT ON 6 N=500 TESTS ===", flush=True)
    modes_q2 = [1, 2, 3, 4, 5, 6]
    mnames = {1: "L1_8op", 2: "Eq4_2..4", 3: "Eq4_2..6", 4: "10op_C3", 5: "HM_8op", 6: "HM_10op"}
    jobs_q2 = [(EXE_Q12, tn, tp, m, None) for tn, tp in TESTS_6 for m in modes_q2]
    raw_q2 = run_batch(jobs_q2, max_workers=3)
    q2_data = {tn: {mnames[m]: parse_q12(raw_q2[(tn, m)]) for m in modes_q2} for tn, _ in TESTS_6}
    hdr = f"  {'Test':15s} | " + " | ".join(f"{mnames[m]:>9s}" for m in modes_q2)
    print(hdr, flush=True)
    sums = {m: 0.0 for m in modes_q2}
    rates = {m: 0.0 for m in modes_q2}
    for tn, _ in TESTS_6:
        row = f"  {tn:15s} | "
        vals = []
        for m in modes_q2:
            d = q2_data[tn][mnames[m]]
            assert d["ok"] == 1, f"INVALID tour in {tn} mode {mnames[m]}!"
            sums[m] += d["pts"]; rates[m] += d["rate_Ms"]
            vals.append(f"{d['pts']:9.5f}")
        print(row + " | ".join(vals), flush=True)
    print("  " + "-" * (len(hdr) - 2), flush=True)
    print(f"  {'SUM (6 tests)':15s} | " + " | ".join(f"{sums[m]:9.5f}" for m in modes_q2), flush=True)
    print(f"  {'Delta vs L1_8':15s} | " + " | ".join(f"{sums[m]-sums[1]:+9.5f}" for m in modes_q2), flush=True)
    print(f"  {'Avg M iter/s':15s} | " + " | ".join(f"{rates[m]/6:9.2f}" for m in modes_q2), flush=True)
    print("  -- Eq4 & 3-Cycle Accept/Improve counts (M4 10op_C3):", flush=True)
    for tn, _ in TESTS_6:
        d = q2_data[tn]["10op_C3"]
        print(f"     {tn:15s}: Eq4 acc={d['a4']:5d} imp={d['i4']:4d} | Cyc3 acc={d['aC3']:5d} imp={d['iC3']:4d} | ok={d['ok']}", flush=True)
    out["Q2_Q4a"] = q2_data

    # Extra Hot-Melt check on 3 medium/dense/risk tests
    print("\n=== [Q4a-Extra] HOT-MELT CHECK ON RISK_14 / DENSE_18 / MIXED_25 ===", flush=True)
    jobs_hme = [(EXE_Q12, tn, tp, m, None) for tn, tp in TESTS_HM_EXTRA for m in (1, 4, 5, 6)]
    raw_hme = run_batch(jobs_hme, max_workers=3)
    hme_data = {tn: {mnames[m]: parse_q12(raw_hme[(tn, m)]) for m in (1, 4, 5, 6)} for tn, _ in TESTS_HM_EXTRA}
    for tn, _ in TESTS_HM_EXTRA:
        d1, d4, d5, d6 = hme_data[tn]["L1_8op"], hme_data[tn]["10op_C3"], hme_data[tn]["HM_8op"], hme_data[tn]["HM_10op"]
        print(f"  {tn:15s} | L1_8={d1['pts']:.5f} | 10op={d4['pts']:.5f} ({d4['pts']-d1['pts']:+.5f}) | HM8={d5['pts']:.5f} ({d5['pts']-d1['pts']:+.5f}) | HM10={d6['pts']:.5f} ({d6['pts']-d4['pts']:+.5f})", flush=True)
    out["Q4a_extra"] = hme_data

    # 3. Q3a: G_ap_match on all 5 risk tests
    print("\n=== [Q3a] G_ref = max(g_seed, 0.85 * G_ap_match) ON ALL 5 RISK TESTS ===", flush=True)
    jobs_q3a = [(EXE_Q35, tn, tp, m, None) for tn, tp in TESTS_RISK5 for m in (0, 1)]
    raw_q3a = run_batch(jobs_q3a, max_workers=3)
    q3a_data = {}
    s_r0 = s_r1 = 0.0
    for tn, _ in TESTS_RISK5:
        d0 = parse_pts_ok(raw_q3a[(tn, 0)])
        d1 = parse_pts_ok(raw_q3a[(tn, 1)])
        q3a_data[tn] = {"Base": d0, "Gap85": d1}
        s_r0 += d0["pts"]; s_r1 += d1["pts"]
        print(f"  {tn:13s} | Base={d0['pts']:.6f} | Gap85={d1['pts']:.6f} | dPts={d1['pts']-d0['pts']:+.6f}", flush=True)
        print(f"      Base : {d0['raw'].split('|', 2)[-1].strip()}", flush=True)
        print(f"      Gap85: {d1['raw'].split('|', 2)[-1].strip()}", flush=True)
    print(f"  >> Q3a RISK5 TOTAL: Base={s_r0:.6f} | Gap85={s_r1:.6f} | dPts={s_r1-s_r0:+.6f}", flush=True)
    out["Q3a"] = q3a_data

    # 4. Q3b: Candidate Recall (16/14/14 vs 14/10/8) + Heavy-Tail Equal-Time (stress_05..08)
    print("\n=== [Q3b-Recall] EDGE RECALL (16/14/14 vs 14/10/8) ON SAVED v06 TOURS ===", flush=True)
    q3b_rec = {}
    for tn, tp in TESTS_6:
        base = os.path.splitext(os.path.basename(tp))[0]
        sol = os.path.join(SAVED_TOURS_DIR, base + ".sol")
        if os.path.exists(sol):
            _, _, line = run_one(EXE_Q35, tn, tp, 19, sol)
            q3b_rec[tn] = line
            print(f"  {tn:15s} | {line.split('|', 1)[1].strip()}", flush=True)
    out["Q3b_recall"] = q3b_rec

    print("\n=== [Q3b-HT] EQUAL-TIME CANDIDATES (16/14/14) & eps0 (0.10 / 0.15) ON 4 HEAVY-TAIL TESTS ===", flush=True)
    jobs_q3b = [(EXE_Q35, tn, tp, m, None) for tn, tp in TESTS_HT4 for m in (10, 11, 12, 13)]
    raw_q3b = run_batch(jobs_q3b, max_workers=3)
    ht_names = {10: "14_def", 11: "16_def", 12: "16_e10", 13: "16_e15"}
    q3b_data = {tn: {ht_names[m]: parse_pts_ok(raw_q3b[(tn, m)]) for m in (10, 11, 12, 13)} for tn, _ in TESTS_HT4}
    ht_sums = {m: 0.0 for m in (10, 11, 12, 13)}
    for tn, _ in TESTS_HT4:
        vals = []
        for m in (10, 11, 12, 13):
            p = q3b_data[tn][ht_names[m]]["pts"]
            ht_sums[m] += p
            vals.append(f"{ht_names[m]}={p:.5f}")
        print(f"  {tn:11s} | " + " | ".join(vals), flush=True)
    print(f"  >> Q3b HT4 SUM: " + " | ".join(f"{ht_names[m]}={ht_sums[m]:.5f} ({ht_sums[m]-ht_sums[10]:+.5f})" for m in (10, 11, 12, 13)), flush=True)
    out["Q3b_HT"] = q3b_data

    # 5. Q5: Chain-ALNS + 25ms Micro-SA Equal-Time (4.65s) vs Deep SA + L1 + Eq4
    print("\n=== [Q5] EQUAL-TIME CHAIN-ALNS + 25ms MICRO-SA (last 0.35s) vs DEEP SA (L1+Eq4) ===", flush=True)
    jobs_q5 = [(EXE_Q35, tn, tp, m, None) for tn, tp in TESTS_6 for m in (20, 21)]
    raw_q5 = run_batch(jobs_q5, max_workers=3)
    q5_data = {}
    s_b = s_a = 0.0
    for tn, _ in TESTS_6:
        db = parse_pts_ok(raw_q5[(tn, 20)])
        da = parse_pts_ok(raw_q5[(tn, 21)])
        q5_data[tn] = {"Base": db, "ALNS": da}
        s_b += db["pts"]; s_a += da["pts"]
        print(f"  {tn:15s} | Base={db['pts']:.6f} | ALNS={da['pts']:.6f} | dPts={da['pts']-db['pts']:+.6f} | {da['raw'].split('|', 2)[-1].strip()}", flush=True)
    print(f"  >> Q5 TOTAL (6 tests): Base={s_b:.6f} | ALNS={s_a:.6f} | dPts={s_a-s_b:+.6f}", flush=True)
    out["Q5"] = q5_data

    out_path = os.path.join(ROOT, "scripts", "analysis", "v07_q1_q5_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {time.time() - t_all:.1f}s -> saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
