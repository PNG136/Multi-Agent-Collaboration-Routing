#!/usr/bin/env python3
"""Quick A/B probe on the 5 calibrated tests with N < 250:
Mode 0: Short Tournament (~0.36s) -> Single continuous Deep SA to 4.15s -> DLB Polish + WDP(K=12) + DLB + Reheat(0.25) + DLB
Mode 1: Short Tournament (~0.36s) -> Equal-Budget 2-Run (~1.75s each on 2 most distant seeds) + DLB Polish + WDP(K=12) + Reheat(0.25)
"""

import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
src = (ROOT / "src" / "solver.hpp").read_text(encoding="utf-8")

# Replace the Phase 2 block in solve_impl cleanly in a standalone probe copy
marker_start = "            // Phase 2a: Tournament"
marker_end = "    if (!ctx.verify_valid(bpi)) {"
i1 = src.index(marker_start)
i2 = src.index(marker_end)

new_p2 = """            // Phase 2a: Short Tournament (~0.36s, up to 3 distinct seeds)
            std::vector<std::pair<Vi, EvalMetrics>> t_res;
            if (tid.size() > 3U) tid.resize(3U);
            double rt = TL - ctx.elap();
            if (tid.size() >= 2 && rt > 1.5) {
                double slot = min(0.13, 0.36 / double(tid.size()));
                for (std::size_t id : tid) {
                    double se = min(TL - 1.5, ctx.elap() + slot);
                    if (se <= ctx.elap() + 0.01) break;
                    Vi cpi = vpool[id].pi, bp = cpi; EvalMetrics cm = vpool[id].m, em = cm;
                    ctx.run_sa(cpi, cm, bp, em, bpi, bm, r, se, true, 1.2);
                    if (em.cost <= data.B) {
                        t_res.push_back({bp, em});
                        if (em.F > bm.F) { bm = em; bpi = bp; }
                    }
                }
            }
            if (ctx.elap() < TL - 1.0) ctx.rebuild_candidates(double(bm.G_int) * 1e-3);

            if (AB_MODE == 0) {
                // Single continuous Deep SA to 4.15s
                if (ctx.elap() < 4.10) {
                    Vi cpi = bpi; EvalMetrics cm = bm;
                    ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.15, true, 0.65);
                }
                ctx.polish(bpi, bm);
                ctx.wdp(bpi, bm, 12, 0.15);
                ctx.polish(bpi, bm);
            } else {
                // Equal-Budget 2-Run (~1.75s each) on 2 most distant seeds after Tournament
                Vi s2_pi = bpi; EvalMetrics s2_m = bm;
                double best_d = -1.0;
                for (const auto& tr : t_res) {
                    double d = ctx.edge_dist(bpi, tr.first);
                    if (d > best_d) { best_d = d; s2_pi = tr.first; s2_m = tr.second; }
                }
                if (best_d < 0.10) {
                    for (const auto& vp : vpool) {
                        double d = ctx.edge_dist(bpi, vp.pi);
                        if (d > best_d) { best_d = d; s2_pi = vp.pi; s2_m = vp.m; }
                    }
                }
                double t_mid = min(4.05, ctx.elap() + 1.75);
                if (ctx.elap() < t_mid - 0.05) {
                    Vi cpi = bpi; EvalMetrics cm = bm;
                    ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, t_mid, true, 0.65);
                }
                ctx.polish(bpi, bm);
                ctx.wdp(bpi, bm, 12, 0.12);
                ctx.polish(bpi, bm);

                double t_r2 = min(4.18, ctx.elap() + 1.75);
                if (ctx.elap() < t_r2 - 0.05) {
                    Vi cpi = s2_pi, b2p = s2_pi; EvalMetrics cm = s2_m, b2m = s2_m;
                    ctx.run_sa(cpi, cm, b2p, b2m, bpi, bm, r, t_r2, true, 0.65);
                    if (b2m.cost <= data.B) {
                        ctx.polish(b2p, b2m);
                        ctx.wdp(b2p, b2m, 12, 0.12);
                        ctx.polish(b2p, b2m);
                        if (b2m.F > bm.F) { bm = b2m; bpi = b2p; }
                    }
                }
            }

            // Tail Reheat (if > 0.25s left) + Polish + final WDP
            if (TL - ctx.elap() > 0.25) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                double se = TL - 0.08;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, se, true, 0.25);
                ctx.polish(bpi, bm);
                double re = TL - ctx.elap();
                if (re > 0.03) ctx.wdp(bpi, bm, 12, min(0.10, re));
            }
        }
    }

"""

probe_src = src[:i1] + new_p2 + src[i2:]
probe_src = probe_src.replace(
    '#include "input.hpp"',
    '#include "../../src/input.hpp"\n#include <cstdlib>\nstatic int AB_MODE = 0;',
)
probe_src += """
int main(int argc, char** argv) {
    AB_MODE = (argc > 1) ? std::atoi(argv[1]) : 0;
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

cpp = ROOT / "scripts/analysis/probe_ab_smallN.cpp"
exe = ROOT / "scripts/analysis/probe_ab_smallN.exe"
cpp.write_text(probe_src, encoding="utf-8")
subprocess.run(["g++", "-O2", "-std=c++17", str(cpp), "-o", str(exe)], check=True)

v3f_recs = {r["file"]: r["score"] for r in json.loads((ROOT / "scripts/analysis/bench_v03_fix_bun.json").read_text())["records"]}
small_tests = [
    "test_01_gain_n185.in",
    "test_06_tight_budget_n180.in",
    "test_11_risk_n175.in",
    "test_16_dense_dag_n160.in",
    "test_21_mixed_n230.in",
]
print(f"{'Test (N < 250)':<30} | {'v03_fix':>8} | {'1-Run SA':>8} | {'2-Run Eq':>8} | {'2R - 1R':>8} | {'Best-v3f':>8}")
print("-" * 88)
s3 = s0 = s1 = 0.0
for fn in small_tests:
    p = ROOT / "tests/generated" / fn
    vals = []
    for m in [0, 1]:
        with p.open("rb") as fi:
            out = subprocess.run([str(exe), str(m)], stdin=fi, capture_output=True, text=True, check=True).stdout.strip()
        vals.append(float(out))
    ref = v3f_recs[fn]
    s3 += ref; s0 += vals[0]; s1 += vals[1]
    print(f"{fn:<30} | {ref:8.4f} | {vals[0]:8.4f} | {vals[1]:8.4f} | {vals[1]-vals[0]:+8.4f} | {max(vals)-ref:+8.4f}")
print("-" * 88)
print(f"{'SUM (5 tests N < 250)':<30} | {s3:8.4f} | {s0:8.4f} | {s1:8.4f} | {s1-s0:+8.4f} | {max(s0,s1)-s3:+8.4f}")
