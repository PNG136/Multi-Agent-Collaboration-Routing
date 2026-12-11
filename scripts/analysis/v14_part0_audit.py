import glob
import json
import os
import statistics

b = json.load(open("scripts/analysis/bench_v12_bun.json"))
res = b["main_res"]
rmap = {r["file"]: r for r in res}
std_v12 = sorted([r["points"] for r in res if r["file"].startswith("test_")])
cf_v12 = sorted([float(l.split("score ")[1]) for l in open("reports/cf_logs/sub_v12_892.488.txt") if "score " in l])

print(f"STD25 v12: sum={sum(std_v12):.3f} min={min(std_v12):.3f} q25={statistics.quantiles(std_v12)[0]:.3f} med={statistics.median(std_v12):.3f} q75={statistics.quantiles(std_v12)[2]:.3f} max={max(std_v12):.3f}")
print(f"CF25  v12: sum={sum(cf_v12):.3f} min={min(cf_v12):.3f} q25={statistics.quantiles(cf_v12)[0]:.3f} med={statistics.median(cf_v12):.3f} q75={statistics.quantiles(cf_v12)[2]:.3f} max={max(cf_v12):.3f}")
print("Sorted STD25:", [round(x, 2) for x in std_v12])
print("Sorted CF25 :", [round(x, 2) for x in cf_v12])
print("Diff CF-STD :", [round(c - s, 2) for c, s in zip(cf_v12, std_v12)])

# Compare score band histograms
bins = [(20, 26), (26, 30), (30, 35), (35, 40), (40, 45), (45, 50)]
print("\nScore band counts (CF25 vs STD25):")
for lo, hi in bins:
    cc = sum(lo <= x < hi for x in cf_v12)
    sc = sum(lo <= x < hi for x in std_v12)
    print(f"  [{lo:2d},{hi:2d}): CF={cc:2d}  STD={sc:2d}")

bks = json.load(open("reports/oracle/bks_db.json"))["tests"]
targets = [
    "test_05_gain_n500.in",
    "test_15_risk_n500.in",
    "test_24_mixed_n465.in",
    "test_10_tight_budget_n500.in",
    "test_20_dense_dag_n500.in",
    "stress_08_heavytail_n500.in",
    "test_01_gain_n185.in",
    "test_11_risk_n175.in",
]
print("\nTarget tests (v12 vs BKS):")
for t in targets:
    r = rmap[t]
    bk = bks[t]
    v = r["points"]
    p = bk["points"]
    print(f"  {t:30s}: v12={v:.4f}  BKS={p:.4f}  gap={v-p:+.4f}  N={bk['N']} M={bk['M']} rho={bk['rho_B']:.3f} cost/B={bk['cost']/bk['B']:.3f} E={bk['E']:.1f} G={bk['G']:.1f}")

# Check latest bounds json
bjs = sorted(glob.glob("reports/bounds/*.json"))
if bjs:
    print("\nLatest bounds json:", bjs[-1])
    bd = json.load(open(bjs[-1]))
    tests_b = bd.get("tests", bd.get("results", []))
    if isinstance(tests_b, list):
        for item in tests_b:
            fn = item.get("file", item.get("name", ""))
            if fn in targets:
                print(f"  BOUNDS {fn:30s}: UB1={item.get('ub1', item.get('UB1'))} UB2={item.get('ub2', item.get('UB2'))} UB3={item.get('ub3', item.get('UB3'))} UB_tight={item.get('ub_tight', item.get('UB_tight'))} subtours={item.get('subtours')}")
    elif isinstance(tests_b, dict):
        for fn in targets:
            if fn in tests_b:
                print(f"  BOUNDS {fn:30s}:", tests_b[fn])
