#!/usr/bin/env python3
"""Q4b & Q3b Audit across ALL 33 tests (25 generated + 8 stress):
  1) Exact NOISE-FREE direct contribution of selective_eject25 (+ closing polish) on v06!
  2) Heavy-tail detector check (O_p95/O_med > 8 || p_p95/p_med > 8) across all 33 tests (verify 0 false positives!).
"""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "scripts" / "bounds"))
import math_bounds as mb  # noqa: E402

# 1. Heavy-tail detector audit across all 33 tests
print("=== 1. HEAVY-TAIL DETECTOR AUDIT (O_p95/O_med > 8 || p_p95/p_med > 8) ON ALL 33 TESTS ===")
tests_all = sorted((ROOT / "tests/generated").glob("*.in")) + sorted((ROOT / "scripts/analysis/stress_tests").glob("*.in"))
ht_hits = []
for p in tests_all:
    inst = mb.parse_instance(p)
    O_s = sorted(inst.O[1:])
    P_s = sorted(inst.p_in[1:])
    n = inst.N
    o_med = max(1, O_s[n // 2])
    o_p95 = O_s[int(0.95 * (n - 1))]
    p_med = max(1, P_s[n // 2])
    p_p95 = P_s[int(0.95 * (n - 1))]
    ro, rp = o_p95 / o_med, p_p95 / p_med
    det = (ro > 8.0) or (rp > 8.0)
    if det or "heavytail" in p.name:
        ht_hits.append((p.name, ro, rp, det))
        print(f"  {p.name:<30} | O_p95/med={ro:6.2f} | P_p95/med={rp:6.2f} | DETECTED={det}")
fp = sum(1 for nm, _, _, d in ht_hits if d and "heavytail" not in nm)
tp = sum(1 for nm, _, _, d in ht_hits if d and "heavytail" in nm)
print(f"  >> Heavy-tail detector summary: TP={tp}/4, FP={fp}/29")

# 2. Instrument v06 bundled copy in scripts/analysis to measure EXACT noise-free dPts of selective_eject25
src = (ROOT / "submit/history/solution_v06.cpp").read_text(encoding="utf-8")
old_line = "if(ctx.selective_eject25(bpi,bm))ctx.polish(bpi,bm);"
new_line = (
    "double _f0=bm.F;i64 _c0=bm.cost,_g0=bm.G_int,_e0=bm.E_int;"
    "bool _trig=(ctx.N>12&&!ctx.mov.empty()&&(ctx.rho_B>=0.88||double(bm.cost)*ctx.inv_B>=0.96));"
    "double _t0=ctx.elap();"
    "bool _ej=ctx.selective_eject25(bpi,bm);"
    "double _ems=(ctx.elap()-_t0)*1e3;"
    "if(_ej)ctx.polish(bpi,bm);"
    "double _U=ctx.Q_sum+100.0*double(ctx.N-1);"
    "auto _pts=[&](i64 c,i64 g,i64 e){return 100.0*((ctx.Q_sum+double(g)*1e-3)/_U)*std::exp(-double(c)*ctx.inv_B)*std::exp(-2e-6*double(e));};"
    "double _dp=_pts(bm.cost,bm.G_int,bm.E_int)-_pts(_c0,_g0,_e0);"
    'std::fprintf(stderr,"EJ trig=%d imp=%d ms=%.1f dPts=%+.6f\\n",int(_trig),int(_ej),_ems,_dp);'
)
assert old_line in src, "Cannot find selective_eject25 call in solution_v06.cpp!"
cpp_p = ROOT / "scripts/analysis/audit_v06_eject.cpp"
exe_p = ROOT / "scripts/analysis/audit_v06_eject.exe"
cpp_p.write_text(src.replace(old_line, new_line), encoding="utf-8")
subprocess.run(["g++", "-O2", "-std=c++17", str(cpp_p), "-o", str(exe_p)], check=True)

print("\n=== 2. EXACT NOISE-FREE CONTRIBUTION OF selective_eject25 ON ALL 33 TESTS ===")
def run_one(p):
    r = subprocess.run([str(exe_p)], input=p.read_bytes(), capture_output=True, timeout=20)
    err = r.stderr.decode("utf-8", errors="replace").strip()
    return p.name, err

with ThreadPoolExecutor(max_workers=4) as ex:
    outs = list(ex.map(run_one, tests_all))

trig_cnt = imp_cnt = 0
tot_dp_gen = tot_dp_str = 0.0
tot_ms = 0.0
for nm, err in outs:
    m = re.search(r"trig=(\d+) imp=(\d+) ms=([0-9.]+) dPts=([+-][0-9.]+)", err)
    if not m:
        print(f"  {nm:<30} | {err}")
        continue
    tr, im, ms, dp = int(m.group(1)), int(m.group(2)), float(m.group(3)), float(m.group(4))
    trig_cnt += tr; imp_cnt += im; tot_ms += ms
    if nm.startswith("stress_"):
        tot_dp_str += dp
    else:
        tot_dp_gen += dp
    if im > 0 or tr > 0:
        print(f"  {nm:<30} | trig={tr} imp={im} | {ms:4.1f}ms | dPts={dp:+.6f}")

print(f"  >> SUMMARY (33 tests): triggered={trig_cnt}/33 | improved={imp_cnt}/33 | sum_dPts_25gen={tot_dp_gen:+.6f} | sum_dPts_8stress={tot_dp_str:+.6f} | total_sum={tot_dp_gen+tot_dp_str:+.6f}")
