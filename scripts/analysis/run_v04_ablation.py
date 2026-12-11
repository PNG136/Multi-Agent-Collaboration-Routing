#!/usr/bin/env python3
"""Read-only controlled ablation of v04: Mode 0 (exact v04), Mode 1 (no Dual-Basin split -> 2.75s single DeepSA), Mode 2 (v03_fix bandit)."""

import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
src = (ROOT / "src" / "solver.hpp").read_text(encoding="utf-8")

src = src.replace(
    '#include "input.hpp"',
    '#include "../../src/input.hpp"\n#include <cstdlib>\nstatic int ABL_MODE = 0;',
)
src = src.replace(
    "int e2 = -1;",
    "int e2 = -1; int e2_trig = 0; double f_p1 = 0, f_p2 = 0, f_ils = 0;",
)
src = src.replace(
    "if (e2 >= 0) {",
    "if (ABL_MODE == 1) e2 = -1;\n            e2_trig = (e2 >= 0) ? 1 : 0;\n            if (e2 >= 0) {",
)
src = src.replace(
    "ctx.polish(bpi, bm); ctx.wdp(bpi, bm, 12, 0.15); ctx.push_elite(arch, bpi, bm);\n                if (ctx.elap() < 3.68) {",
    "ctx.polish(bpi, bm); ctx.wdp(bpi, bm, 12, 0.15); ctx.push_elite(arch, bpi, bm); f_p1 = bm.F;\n                if (ctx.elap() < 3.68) {",
)
src = src.replace(
    "if (b2m.F > bm.F) { bm = b2m; bpi = b2p; }",
    "if (b2m.F > bm.F) { bm = b2m; bpi = b2p; } f_p2 = bm.F;",
)
src = src.replace(
    "ctx.polish(bpi, bm); ctx.wdp(bpi, bm, 12, 0.15); ctx.push_elite(arch, bpi, bm);\n            }",
    "ctx.polish(bpi, bm); ctx.wdp(bpi, bm, 12, 0.15); ctx.push_elite(arch, bpi, bm); f_p1 = f_p2 = bm.F;\n            }",
)
src = src.replace(
    "if (ils_imp && re > 0.03) { ctx.polish(bpi, bm); ctx.wdp(bpi, bm, 12, min(0.15, re)); }",
    'if (ils_imp && re > 0.03) { ctx.polish(bpi, bm); ctx.wdp(bpi, bm, 12, min(0.15, re)); }\n            f_ils = bm.F;\n            std::fprintf(stderr, "mode=%d arch=%d e2=%d dP2=%+.6f dILS=%+.6f", ABL_MODE, int(arch.size()), e2_trig, f_p2 - f_p1, f_ils - max(f_p1, f_p2));',
)
src = src.replace(
    "if (tsig >= 8ULL) {",
    "if (ABL_MODE == 2) { double sc[NOPS], ss = 0; for (int i = 0; i < NOPS; ++i) { sc[i] = double(oac[i] + 5U * oim[i] + 1U) / double(otr[i] + 16U); ss += sc[i]; } if (ss > 0) { for (int i = 0; i < NOPS; ++i) ow[i] = max(fl[i], 0.75 * ow[i] + 0.25 * (sc[i] / ss)); reb_cdf(); } } else if (tsig >= 8ULL) {",
)
src += """
int main(int argc, char** argv) {
    ABL_MODE = (argc > 1) ? std::atoi(argv[1]) : 0;
    ProblemData d = read_input();
    auto ord = solve(d);
    double Q = 0; for (int i = 1; i <= d.N; ++i) Q += d.Q[i];
    double U = Q + 100.0 * (d.N - 1);
    int64_t t = d.L0, c = 0; double G = 0, E = 0;
    for (int k = 0; k < d.N; ++k) {
        int a = ord[k];
        c += d.p_in[a] * t + d.p_out[a] * d.O[a];
        t += d.O[a];
        if (k + 1 < d.N) { G += d.S[a * (d.N + 1) + ord[k + 1]]; E += d.R[a * (d.N + 1) + ord[k + 1]]; }
    }
    double pts = 100.0 * ((Q + G) / U) * std::exp(-double(c) / double(d.B) - 0.002 * E);
    std::printf("%.4f", pts);
    return 0;
}
"""

cpp = ROOT / "scripts/analysis/probe_v04_ablate.cpp"
exe = ROOT / "scripts/analysis/probe_v04_ablate.exe"
cpp.write_text(src, encoding="utf-8")
subprocess.run(["g++", "-O2", "-std=c++17", str(cpp), "-o", str(exe)], check=True)

tests = [
    ("test_01_gain_n185.in", 46.9103),
    ("test_05_gain_n500.in", 42.2989),
    ("test_13_risk_n385.in", 34.9679),
    ("test_15_risk_n500.in", 33.0627),
]
print(f"{'Test':<25} | {'v03_fix':>7} | {'M0:v04':>7} | {'M1:NoDual':>9} | {'M2:OldBnd':>9} | Traces")
print("-" * 105)
for fn, ref in tests:
    path = ROOT / "tests/generated" / fn
    res = []
    trs = []
    for m in [0, 1, 2]:
        with path.open("rb") as fi:
            p = subprocess.run([str(exe), str(m)], stdin=fi, capture_output=True, text=True, check=True)
        res.append(float(p.stdout.strip()))
        trs.append(p.stderr.strip())
    print(f"{fn:<25} | {ref:7.4f} | {res[0]:7.4f} | {res[1]:9.4f} | {res[2]:9.4f} | {trs[0]} || {trs[1]}")
