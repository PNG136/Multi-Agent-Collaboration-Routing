#!/usr/bin/env python3
"""
Diagnostic Check 3: Directed ATSP-EAX + Generalized Internal IPT + Polish on 4 Deep-Converged (4.65s) v12(-O3) Parents.
Tests: t05_gain_n500, t15_risk_n500, t24_mixed_n465, t20_dense_n500.
1-worker sequential execution; all binaries compiled with g++ -O3 -funroll-loops -std=c++20.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
sys.path.insert(0, str(ANALYSIS))
import v14_build_xyz as xyz

BKS_DB = json.loads((ROOT / "reports" / "oracle" / "bks_db.json").read_text(encoding="utf-8"))["tests"]
CFLAGS = ["g++", "-O3", "-funroll-loops", "-std=c++20", "-Wall", "-Wextra"]

TESTS_4 = [
    ("t05_gain_n500", ROOT / "tests" / "generated" / "test_05_gain_n500.in", "test_05_gain_n500.in"),
    ("t15_risk_n500", ROOT / "tests" / "generated" / "test_15_risk_n500.in", "test_15_risk_n500.in"),
    ("t24_mixed_n465", ROOT / "tests" / "generated" / "test_24_mixed_n465.in", "test_24_mixed_n465.in"),
    ("t20_dense_n500", ROOT / "tests" / "generated" / "test_20_dense_dag_n500.in", "test_20_dense_dag_n500.in"),
]

EAX_MAIN = r"""
#include <cassert>
#include <cstdlib>
#include <fstream>
#include <string>

static double score_pts(const ProblemData& d, const solver_detail::EvalMetrics& em, double Q_sum) {
    double U = Q_sum + 100.0 * double(d.N - 1);
    return (100.0 / U) * std::exp(em.F);
}

int main(int argc, char** argv) {
    using namespace solver_detail;
    if (argc < 6) return 1;
    if (!std::freopen(argv[1], "rb", stdin)) return 2;
    ProblemData data = read_input();
    Ctx ctx(data);
    ctx.preprocess();

    struct Ind { Vi pi; EvalMetrics m; };
    std::vector<Ind> pop;
    double best_p_pts = -1e100;
    double p_pts[4] = {0};
    for (int k = 0; k < 4; ++k) {
        Vi pi(data.N + 2, 0);
        std::ifstream fin(argv[2 + k]);
        for (int i = 1; i <= data.N; ++i) fin >> pi[i];
        assert(ctx.verify_valid(pi));
        EvalMetrics em = ctx.eval_ex(pi);
        p_pts[k] = score_pts(data, em, ctx.Q_sum);
        if (p_pts[k] > best_p_pts) best_p_pts = p_pts[k];
        pop.push_back({std::move(pi), em});
    }

    // Best parent incumbent
    Vi bpi = pop[0].pi;
    EvalMetrics bm = pop[0].m;
    for (const auto& ind : pop) if (ind.m.F > bm.F) { bm = ind.m; bpi = ind.pi; }

    Rng r(0x2026EA412345ULL);
    double t0 = ctx.elap();
    double dl = std::min(TL - 0.15, t0 + 1.00);
    int ipt_wins = 0, eax_wins = 0, ipt_new_best = 0, eax_new_best = 0;
    double best_ipt_only_pts = best_p_pts;

    // Pass 1: All 6 pairs (A,B) + (B,A) for Generalized Internal IPT
    for (int a = 0; a < 4 && ctx.elap() < dl; ++a) {
        for (int b = a + 1; b < 4 && ctx.elap() < dl; ++b) {
            double pmax = std::max(pop[a].m.F, pop[b].m.F);
            Vi ch; EvalMetrics cm;
            if (ctx.cross_ipt(pop[a].pi, pop[b].pi, ch, cm, r)) {
                ctx.polish(ch, cm);
                assert(ctx.verify_valid(ch));
                if (cm.F > pmax + 1e-12) ++ipt_wins;
                double pts = score_pts(data, cm, ctx.Q_sum);
                if (pts > best_ipt_only_pts) best_ipt_only_pts = pts;
                if (cm.F > bm.F + 1e-12 && cm.cost <= data.B) { bm = cm; bpi = ch; ++ipt_new_best; pop.push_back({ch, cm}); }
            }
        }
    }

    // Pass 2: All 6 pairs (both directions!) for Directed ATSP-EAX + Polish, then iterate on improved pool until 1.0s
    int rounds = 0;
    while (ctx.elap() < dl && rounds < 4) {
        ++rounds;
        int np = int(pop.size());
        bool any_new = false;
        for (int a = 0; a < np && ctx.elap() < dl; ++a) {
            for (int b = 0; b < np && ctx.elap() < dl; ++b) {
                if (a == b) continue;
                if (rounds == 1 && (a >= 4 || b >= 4)) continue;
                double pmax = std::max(pop[a].m.F, pop[b].m.F);
                Vi ch; EvalMetrics cm;
                if (ctx.cross_eax(pop[a].pi, pop[b].pi, ch, cm, r, 6)) {
                    ctx.polish(ch, cm);
                    assert(ctx.verify_valid(ch));
                    if (cm.F > pmax + 1e-12) ++eax_wins;
                    if (cm.F > bm.F + 1e-12 && cm.cost <= data.B) {
                        bm = cm; bpi = ch; ++eax_new_best; any_new = true;
                        if (pop.size() < 12U) pop.push_back({ch, cm});
                    }
                }
                if (rounds >= 2 && a < b && ctx.elap() < dl) {
                    Vi ci; EvalMetrics cmi;
                    if (ctx.cross_ipt(pop[a].pi, pop[b].pi, ci, cmi, r)) {
                        ctx.polish(ci, cmi);
                        assert(ctx.verify_valid(ci));
                        if (cmi.F > pmax + 1e-12) ++ipt_wins;
                        if (cmi.F > bm.F + 1e-12 && cmi.cost <= data.B) {
                            bm = cmi; bpi = ci; ++ipt_new_best; any_new = true;
                            if (pop.size() < 12U) pop.push_back({ci, cmi});
                        }
                    }
                }
            }
        }
        if (!any_new && rounds >= 2) break;
    }

    assert(ctx.verify_valid(bpi));
    double final_pts = score_pts(data, bm, ctx.Q_sum);
    double dt_ms = (ctx.elap() - t0) * 1000.0;
    std::printf("p0=%.6f p1=%.6f p2=%.6f p3=%.6f best_p=%.6f ipt_pts=%.6f final_pts=%.6f delta=%+.6f ipt_w=%d eax_w=%d ipt_nb=%d eax_nb=%d ms=%.1f valid=1\n",
                p_pts[0], p_pts[1], p_pts[2], p_pts[3], best_p_pts, best_ipt_only_pts,
                final_pts, final_pts - best_p_pts, ipt_wins, eax_wins, ipt_new_best, eax_new_best, dt_ms);
    return 0;
}
"""


def build_tools() -> tuple[Path, Path]:
    src = (ROOT / "src" / "solver.hpp").read_text(encoding="utf-8").replace('#include "input.hpp"', '#include "../../src/input.hpp"')

    # 1. Seedable v12 (-O3)
    s_seed = src.replace(
        "Rng r(0x20262291CAFEBEEFULL);",
        "Rng r(0x20262291CAFEBEEFULL ^ (u64(G_SEED_IDX) * 0x9E3779B97F4A7C15ULL));",
        1,
    )
    assert "G_SEED_IDX" in s_seed
    seed_cpp = ANALYSIS / "v14_v12_seedable.cpp"
    seed_exe = ANALYSIS / "v14_v12_seedable.exe"
    seed_cpp.write_text(
        "#include <cstdlib>\nstatic int G_SEED_IDX = 0;\n" + s_seed +
        '\n#include "../../src/output.hpp"\nint main(int argc, char** argv) { if (argc >= 2) G_SEED_IDX = std::atoi(argv[1]); ProblemData d = read_input(); write_output(solve(d)); return 0; }\n',
        encoding="utf-8",
    )
    res = subprocess.run(CFLAGS + [str(seed_cpp), "-o", str(seed_exe)], capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Compile seedable failed:\n{res.stderr}")

    # 2. EAX + IPT deep crossover tool
    s_eax = xyz.must_replace(
        src,
        "        return false;\n    }\n};",
        "        return false;\n    }\n" + xyz.IPT_EAX_METHODS + "};",
        "eax_inject",
    )
    eax_cpp = ANALYSIS / "v14_eax_deep.cpp"
    eax_exe = ANALYSIS / "v14_eax_deep.exe"
    eax_cpp.write_text(s_eax + "\n" + EAX_MAIN, encoding="utf-8")
    res2 = subprocess.run(CFLAGS + [str(eax_cpp), "-o", str(eax_exe)], capture_output=True, text=True)
    if res2.returncode != 0:
        raise RuntimeError(f"Compile eax_deep failed:\n{res2.stderr}")
    return seed_exe, eax_exe


def main() -> None:
    seed_exe, eax_exe = build_tools()
    print("Compiled v14_v12_seedable.exe and v14_eax_deep.exe cleanly.", flush=True)

    print(f"\n{'Test':<18} | {'BKS 240s':>8} | {'Best4P':>8} | {'+IPT':>8} | {'+EAX+IPT':>8} {'dBestP':>8} {'vsBKS':>8} | {'iptW/eaxW':>9} {'ms':>6}", flush=True)
    print("-" * 102, flush=True)

    rows = []
    for tag, inst, bks_k in TESTS_4:
        bks = BKS_DB[bks_k]["points"]
        tpaths = []
        try:
            for s in range(4):
                with tempfile.NamedTemporaryFile("w", suffix=".tour", delete=False, encoding="ascii") as tf:
                    tp = Path(tf.name)
                with open(inst, "rb") as fin, open(tp, "wb") as fout:
                    subprocess.run([str(seed_exe), str(s)], stdin=fin, stdout=fout, stderr=subprocess.PIPE, check=True, timeout=25.0)
                tpaths.append(tp)
            p = subprocess.run([str(eax_exe), str(inst)] + [str(tp) for tp in tpaths], capture_output=True, text=True, check=True, timeout=20.0)
            line = p.stdout.strip()
            d = {"test": tag, "bks": bks, "raw": line}
            for k in ["p0", "p1", "p2", "p3", "best_p", "ipt_pts", "final_pts", "delta", "ipt_w", "eax_w", "ipt_nb", "eax_nb", "ms"]:
                m = re.search(rf"{k}=([+-]?[0-9.]+)", line)
                if m:
                    d[k] = float(m.group(1))
            d["breaks_bks"] = d["final_pts"] > bks + 1e-6
            rows.append(d)
            mark = "!!" if d["breaks_bks"] else "  "
            print(
                f"{tag:<18} | {bks:>8.4f} | {d['best_p']:>8.4f} | {d['ipt_pts']:>8.4f} | "
                f"{d['final_pts']:>8.4f} {d['delta']:>+8.4f} {d['final_pts']-bks:>+7.4f}{mark}| "
                f"{int(d['ipt_w']):>4d}/{int(d['eax_w']):<4d} {d['ms']:>6.1f}",
                flush=True,
            )
        finally:
            for tp in tpaths:
                tp.unlink(missing_ok=True)

    out = ANALYSIS / "v14_diag_check3.json"
    out.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    print(f"\nSaved {out}", flush=True)


if __name__ == "__main__":
    main()
