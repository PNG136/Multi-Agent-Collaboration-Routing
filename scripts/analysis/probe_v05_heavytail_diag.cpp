// Quick read-only diagnostic of v05:
// 1. Measure actual SA iter/s & 8-op Bandit final weights on N=500 & heavy_tail stress tests
// 2. Quick ablation on stress_06 & stress_08 (heavy_tail): T0/T1 & beta_disp & cand channel mix

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#include "../../src/input.hpp"
#include "../../src/solver.hpp"

using namespace solver_detail;

static ProblemData read_from_file(const std::string& path) {
    std::ifstream in(path);
    ProblemData d;
    in >> d.N >> d.L0 >> d.B;
    int N = d.N, st = N + 1;
    d.Q.assign(N + 1, 0.0); d.O.assign(N + 1, 0);
    d.p_in.assign(N + 1, 0); d.p_out.assign(N + 1, 0);
    for (int i = 1; i <= N; ++i) in >> d.Q[i] >> d.O[i] >> d.p_in[i] >> d.p_out[i];
    d.S.assign(st * st, 0.0); d.R.assign(st * st, 0.0);
    for (int i = 1; i <= N; ++i) for (int j = 1; j <= N; ++j) in >> d.S[i * st + j];
    for (int i = 1; i <= N; ++i) for (int j = 1; j <= N; ++j) in >> d.R[i * st + j];
    in >> d.M;
    d.edges.resize(d.M);
    for (int i = 0; i < d.M; ++i) in >> d.edges[i].first >> d.edges[i].second;
    d.l.assign(N + 1, 1); d.r.assign(N + 1, N);
    for (int i = 1; i <= N; ++i) in >> d.l[i] >> d.r[i];
    return d;
}

static double calc_pts(const ProblemData& d, const EvalMetrics& m, double Q_sum) {
    double U = Q_sum + 100.0 * double(d.N - 1);
    return 100.0 * ((Q_sum + double(m.G_int) * 1e-3) / U) * std::exp(-double(m.cost) / double(d.B)) * std::exp(-2e-6 * double(m.E_int));
}

// Measure throughput and T0/T1/dmed of exact v05 SA logic for 1.5s
static void probe_one(const std::string& name, const std::string& path) {
    ProblemData d = read_from_file(path);
    Ctx ctx(d);
    ctx.preprocess();
    Rng r(0x20262291CAFEBEEFULL);

    Vi bpi; EvalMetrics bm; bool hv = false;
    for (int m = 0; m < 30; ++m) {
        Vi c = ctx.build_c(m, r);
        if (ctx.iv_viol(c) == 0) {
            EvalMetrics em = ctx.eval_ex(c);
            if (em.cost <= d.B && (!hv || em.F > bm.F)) { hv = true; bpi = c; bm = em; }
        }
    }
    StateAux aux; aux.init(bpi, ctx.O_, ctx.Pi_, d.N);
    double dmed = 0.0;
    auto tp = ctx.calib_T(bpi, aux, bm, d.B, r, 0.42, 0.0045, dmed);
    double qg = max(10.0, ctx.Q_sum + double(bm.G_int) * 1e-3);

    // Count exact iterations in 1.0s of v05 Evaluate-First O(1) loop
    double t0 = std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
    u64 it = 0, acc = 0, d3_acc = 0;
    Vi pi = bpi; EvalMetrics cur = bm;
    double T = tp.first * 0.15, inv_T = 1.0 / T, cut = -12.0 * T;
    double c_qg = qg, iqg = 1.0 / c_qg;
    int wpos[512], nw = 0;
    ctx.refresh_weak(pi, iqg, wpos, nw);
    int nm = int(ctx.mov.size());

    while (true) {
        if ((it & 4095ULL) == 0ULL) {
            double ns = std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
            if (ns - t0 >= 1.0) break;
        }
        ++it;
        int mt = 0, mi = 0, mj = 0, mk = 0;
        u32 op = r.u(100);
        bool is3 = false;
        if (op < 18 && d.N >= 3) {
            int i = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, d.N - 2);
            if (i >= 1 && i <= d.N - 2 && !ctx.cand_out[pi[i]].empty()) {
                int j = aux.pos[r.pick_cand(ctx.cand_out[pi[i]])] - 1;
                if (j > i && j < d.N) {
                    int k = -1;
                    if (r.u(2) == 0 && !ctx.cand_in[pi[i + 1]].empty()) k = aux.pos[r.pick_cand(ctx.cand_in[pi[i + 1]])];
                    else if (!ctx.cand_out[pi[j]].empty()) k = aux.pos[r.pick_cand(ctx.cand_out[pi[j]])] - 1;
                    if (k > j && k <= d.N) { mt = 1; mi = i; mj = j; mk = k; is3 = true; }
                }
            }
        } else if (op < 55) {
            int u = ctx.mov[r.u(u32(nm))], a = aux.pos[u], lo = max(ctx.L[u], a - 24), hi = min(ctx.Rb[u], a + 24);
            if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; mt = 1; if (a < b) { mi = a - 1; mj = a; mk = b; } else { mi = b - 1; mj = a - 1; mk = a; } }
        } else {
            int k = r.rng(1, d.N - 1); mt = 1; mi = k - 1; mj = k; mk = k + 1;
        }
        if (mt == 0) continue;
        i64 dC = ctx.rot_dC(aux, mi, mj, mk);
        if (cur.cost + dC > d.B) continue;
        i64 dG = 0, dE = 0; ctx.rot_dGE(pi, mi, mj, mk, dG, dE);
        double dG_d = double(dG) * 1e-3;
        if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * ctx.inv_B - double(dE) * 2e-6) <= cut) continue;
        double nr = ctx.calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE), dF = nr - cur.F;
        if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;
        if (!ctx.feas_rot(pi, mi, mj, mk)) continue;
        aux.apply_rot(pi, mi, mj, mk, ctx.O_, ctx.Pi_);
        cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nr;
        c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
        ++acc; if (is3) ++d3_acc;
    }

    // Check candidate list stats on this instance
    int wide = 0, tot = 0;
    for (int u = 1; u <= d.N; ++u) for (int v : ctx.cand_out[u]) { ++tot; if (abs(ctx.srank[u] - ctx.srank[v]) > 0.35) ++wide; }

    std::printf("%-26s N=%3d rhoB=%.3f ac=%.2f bd=%.3f | dmed=%.3e (10/qg=%.3e) | T0=%.3e->T1=%.3e | %.2fM it/s (acc=%llu, 3opt=%llu) | wide>0.35=%4.1f%% | P0=%.3f\n",
                name.c_str(), d.N, ctx.rho_B, ctx.alpha_cost(), ctx.beta_disp(),
                dmed, 10.0 / qg, tp.first, tp.second, double(it) * 1e-6,
                (unsigned long long)acc, (unsigned long long)d3_acc,
                100.0 * double(wide) / max(1, tot), calc_pts(d, bm, ctx.Q_sum));
}

int main() {
    probe_one("test_05_gain_n500", "tests/generated/test_05_gain_n500.in");
    probe_one("test_15_risk_n500", "tests/generated/test_15_risk_n500.in");
    probe_one("stress_04_sparse_n500", "scripts/analysis/stress_tests/stress_04_sparse_n500.in");
    probe_one("stress_06_heavytail_n380", "scripts/analysis/stress_tests/stress_06_heavytail_n380.in");
    probe_one("stress_08_heavytail_n500", "scripts/analysis/stress_tests/stress_08_heavytail_n500.in");
    return 0;
}
