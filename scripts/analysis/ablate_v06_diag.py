#!/usr/bin/env python3
"""Targeted Ablation for v06 NO-GO Diagnosis:
Separates (1) Beam vs Selective Eject25, and (2) Hungarian #2 G_ref behavior (g_seed vs g_init_ref)
on the borderline/loss tests: test_14_risk, test_15_risk, and all 8 stress tests (or key 6)."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent.parent.parent
SCORER = ROOT / "tools" / "local_scorer.exe"
BASE_CPP = ROOT / "scripts" / "analysis" / "v06_bundled_test.cpp"

src = BASE_CPP.read_text(encoding="utf-8")

# Variant A0: exact current v06 (with stderr diag print for g_init_ref, g_seed, did_h2, ej_hit)
src_diag = src.replace(
    "if(ctx.elap()<TL-1.0&&abs(g_seed-ctx.g_init_ref)/max(1.0,ctx.g_init_ref)>0.05){ctx.rebuild_candidates(g_seed);}",
    'bool dh2=(ctx.elap()<TL-1.0&&abs(g_seed-ctx.g_init_ref)/max(1.0,ctx.g_init_ref)>0.05);if(dh2){ctx.rebuild_candidates(g_seed);}std::fprintf(stderr,"DIAG g_init=%.0f g_seed=%.0f dh2=%d rho=%.3f cB=%.3f ",ctx.g_init_ref,g_seed,int(dh2),ctx.rho_B,double(bm.cost)*ctx.inv_B);',
)
src_diag = src_diag.replace(
    "if(ctx.selective_eject25(bpi,bm))ctx.polish(bpi,bm);",
    'bool ej=ctx.selective_eject25(bpi,bm);if(ej)ctx.polish(bpi,bm);std::fprintf(stderr,"ej=%d g_fin=%.0f\\n",int(ej),double(bm.G_int)*1e-3);',
)

# Variant A1: Beam ONLY (disable selective_eject25)
src_no_ej = src.replace("if(ctx.selective_eject25(bpi,bm))ctx.polish(bpi,bm);", "")

# Variant A2: Beam + Eject25, but Hungarian #2 uses max(g_init_ref, g_seed) (never downgrade G_ref below 0.7*est_S!)
src_max_g = src.replace(
    "if(ctx.elap()<TL-1.0&&abs(g_seed-ctx.g_init_ref)/max(1.0,ctx.g_init_ref)>0.05){ctx.rebuild_candidates(g_seed);}",
    "if(ctx.elap()<TL-1.0&&g_seed>ctx.g_init_ref*1.05){ctx.rebuild_candidates(g_seed);}",
)

exes = {}
for tag, code in [("A0_v06", src_diag), ("A1_noEj", src_no_ej), ("A2_maxG", src_max_g)]:
    p_cpp = ROOT / "scripts" / "analysis" / f"ablate_v06_{tag}.cpp"
    p_exe = ROOT / "scripts" / "analysis" / f"ablate_v06_{tag}.exe"
    p_cpp.write_text(code, encoding="utf-8")
    subprocess.run(["g++", "-O2", "-std=c++17", str(p_cpp), "-o", str(p_exe)], check=True)
    exes[tag] = p_exe

tests = [
    ("test_14_risk_n460", ROOT / "tests/generated/test_14_risk_n460.in", 38.5228),
    ("test_15_risk_n500", ROOT / "tests/generated/test_15_risk_n500.in", 34.0110),
    ("stress_01_sparse_n260", ROOT / "scripts/analysis/stress_tests/stress_01_sparse_n260.in", 39.7965),
    ("stress_02_sparse_n350", ROOT / "scripts/analysis/stress_tests/stress_02_sparse_n350.in", 36.7761),
    ("stress_04_sparse_n500", ROOT / "scripts/analysis/stress_tests/stress_04_sparse_n500.in", 37.7820),
    ("stress_06_heavytail_n380", ROOT / "scripts/analysis/stress_tests/stress_06_heavytail_n380.in", 28.2734),
    ("stress_07_heavytail_n450", ROOT / "scripts/analysis/stress_tests/stress_07_heavytail_n450.in", 24.9062),
    ("stress_08_heavytail_n500", ROOT / "scripts/analysis/stress_tests/stress_08_heavytail_n500.in", 28.9964),
]

def run_one(args):
    name, in_p, v05, tag = args
    r = subprocess.run([str(exes[tag])], input=in_p.read_bytes(), capture_output=True, timeout=15)
    with tempfile.NamedTemporaryFile("wb", suffix=".out", delete=False) as tf:
        tf.write(r.stdout)
        op = Path(tf.name)
    try:
        sc = subprocess.run([str(SCORER), str(in_p), str(op)], capture_output=True, text=True)
        pts = float(sc.stdout.strip())
    finally:
        op.unlink(missing_ok=True)
    return name, tag, v05, pts, r.stderr.decode("utf-8", errors="replace").strip()

jobs = [(n, p, v5, t) for n, p, v5 in tests for t in ("A0_v06", "A1_noEj", "A2_maxG")]
with ThreadPoolExecutor(max_workers=2) as ex:
    res = list(ex.map(run_one, jobs))

by_t = {}
for name, tag, v05, pts, err in res:
    by_t.setdefault(name, {"v05": v05})[tag] = (pts, err)

print(f"{'Test':<25} | {'v05':>7} | {'A0_v06':>8} | {'A1_noEj':>8} | {'A2_maxG':>8} | Diag (A0)")
print("-" * 118)
sums = {"v05": 0.0, "A0_v06": 0.0, "A1_noEj": 0.0, "A2_maxG": 0.0}
for name, _, v05 in tests:
    row = by_t[name]
    sums["v05"] += v05
    for k in ("A0_v06", "A1_noEj", "A2_maxG"):
        sums[k] += row[k][0]
    print(f"{name:<25} | {v05:7.4f} | {row['A0_v06'][0]:8.4f} | {row['A1_noEj'][0]:8.4f} | {row['A2_maxG'][0]:8.4f} | {row['A0_v06'][1]}")
print("-" * 118)
print(f"{'SUM (8 target tests)':<25} | {sums['v05']:7.4f} | {sums['A0_v06']:8.4f} ({sums['A0_v06']-sums['v05']:+.4f}) | {sums['A1_noEj']:8.4f} ({sums['A1_noEj']-sums['v05']:+.4f}) | {sums['A2_maxG']:8.4f} ({sums['A2_maxG']-sums['v05']:+.4f})")
