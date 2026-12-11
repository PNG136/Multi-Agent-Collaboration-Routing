// Deep Diagnostic Probe:
// 1. Inspect Hungarian LNS internals (actual K, feasible cell density, lin-vs-exact rejection rate)
// 2. Test in-loop breakthroughs (same 2.5s budget vs converged 4.65s v04_clean!) on 4 diverse N=500/465 tests:
//    (a) v04_clean baseline (saved 4.65s score)
//    (b) Better SA Schedule (Fixed T1 = 0.60/qg + Smooth Reheat / Multi-Cycle SA)
//    (c) Better SA Schedule + O(1) Lazy-Prefix Directed 3-Opt operator (no MAX_CHAIN cap) + SmithDisp Biased Cand
//    (d) (c) + Interleaved Independent-Slot Hungarian LNS + Double-Candidate 3-Opt Polish
//    (e) 3-run / 10s Upper-Achievable Probe on test_05 & test_15 to measure real headroom vs v04_clean

#include <algorithm>
#include <array>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

#include "../../src/input.hpp"
#include "../../src/solver.hpp"

using namespace solver_detail;

static double now_sec() {
    using clk = std::chrono::steady_clock;
    static const auto t0 = clk::now();
    return std::chrono::duration<double>(clk::now() - t0).count();
}

static ProblemData read_from_file(const std::string& path) {
    std::ifstream in(path);
    if (!in) { std::fprintf(stderr, "Cannot open %s\n", path.c_str()); std::exit(1); }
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

static Vi read_sol_file(const std::string& path, int N) {
    std::ifstream in(path);
    if (!in) { std::fprintf(stderr, "Cannot open sol %s\n", path.c_str()); std::exit(1); }
    Vi pi(N + 2, 0);
    for (int k = 1; k <= N; ++k) in >> pi[k];
    return pi;
}

static double calc_points(const ProblemData& d, const EvalMetrics& m, double Q_sum) {
    double U = Q_sum + 100.0 * double(d.N - 1);
    double G = double(m.G_int) * 1e-3;
    double E = double(m.E_int) * 1e-3;
    return 100.0 * ((Q_sum + G) / U) * std::exp(-double(m.cost) / double(d.B)) * std::exp(-0.002 * E);
}

static bool hungarian_min(int K, const std::vector<double>& C, Vi& row2col) {
    const double INF = std::numeric_limits<double>::infinity();
    std::vector<double> u(K + 1, 0.0), v(K + 1, 0.0), minv(K + 1, 0.0);
    Vi p(K + 1, 0), way(K + 1, 0);
    std::vector<uint8_t> used(K + 1, 0);
    for (int i = 1; i <= K; ++i) {
        p[0] = i; int j0 = 0;
        std::fill(minv.begin(), minv.end(), INF);
        std::fill(used.begin(), used.end(), 0);
        do {
            used[j0] = 1;
            int i0 = p[j0], j1 = 0;
            const double* rp = C.data() + (i0 - 1) * K;
            double ui0 = u[i0], delta = INF;
            for (int j = 1; j <= K; ++j) if (!used[j]) {
                double cur = rp[j - 1] - ui0 - v[j];
                if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
                if (minv[j] < delta) { delta = minv[j]; j1 = j; }
            }
            if (j1 == 0) return false;
            for (int j = 0; j <= K; ++j) {
                if (used[j]) { u[p[j]] += delta; v[j] -= delta; }
                else minv[j] -= delta;
            }
            j0 = j1;
        } while (p[j0] != 0);
        do { int j1 = way[j0]; p[j0] = p[j1]; j0 = j1; } while (j0 != 0);
    }
    row2col.assign(K, -1);
    for (int j = 1; j <= K; ++j) if (p[j] >= 1 && p[j] <= K) row2col[p[j] - 1] = j - 1;
    return true;
}

// Diagnostic on Hungarian LNS internals
static void diag_hungarian(const Ctx& ctx, const Vi& pi, const char* name) {
    int N = ctx.N;
    EvalMetrics cur = ctx.eval_ex(pi);
    double iqg = 1.0 / max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
    Rng r(42ULL);
    int total_rds = 100;
    double sum_K = 0, sum_feas_pct = 0;
    int non_id = 0, exact_imp = 0, cost_over = 0, lin_drift_rej = 0;

    std::vector<i64> prefO(N + 2, 0), suffP(N + 3, 0);
    for (int k = 1; k <= N; ++k) prefO[k] = prefO[k - 1] + ctx.O_[pi[k]];
    for (int k = N; k >= 1; --k) suffP[k] = suffP[k + 1] + ctx.Pi_[pi[k]];
    Vi pos(N + 1, 0);
    for (int k = 1; k <= N; ++k) pos[pi[k]] = k;

    for (int rd = 0; rd < total_rds; ++rd) {
        int K_max = 36;
        int win = min(N, K_max * 3);
        int lo = (N > win) ? r.rng(1, N - win + 1) : 1;
        int hi = min(N, lo + win - 1);
        std::vector<std::pair<double, int>> cands;
        for (int p = lo; p <= hi; ++p) {
            double sc = ((p > 1) ? ctx.ew(pi[p - 1], pi[p], iqg) : 0.0) + ((p < N) ? ctx.ew(pi[p], pi[p + 1], iqg) : 0.0);
            cands.push_back({sc + (r.dbl() - 0.5) * 0.002, p});
        }
        std::sort(cands.begin(), cands.end());
        std::vector<uint8_t> blocked(N + 2, 0);
        Bs forb;
        Vi chosen;
        for (auto& kv : cands) {
            if (int(chosen.size()) >= K_max) break;
            int p = kv.second;
            if (blocked[p] || (p > 1 && blocked[p - 1]) || (p < N && blocked[p + 1])) continue;
            if (ctx.L[pi[p]] == ctx.Rb[pi[p]]) continue;
            if (ctx.has_dag && forb.test(pi[p])) continue;
            chosen.push_back(p);
            blocked[p] = 1;
            if (ctx.has_dag) { forb.set(pi[p]); forb |= ctx.anc[pi[p]]; forb |= ctx.desc[pi[p]]; }
        }
        std::sort(chosen.begin(), chosen.end());
        int K = int(chosen.size());
        sum_K += K;
        if (K < 2) continue;

        Bs in_c;
        for (int p : chosen) in_c.set(pi[p]);
        Vi Ldyn(K), Rdyn(K);
        for (int i = 0; i < K; ++i) {
            int u = pi[chosen[i]], lu = ctx.L[u], ru = ctx.Rb[u];
            if (ctx.has_dag) {
                Bs fa = ctx.anc[u] & (~in_c);
                for (std::size_t w = fa._Find_first(); w < fa.size(); w = fa._Find_next(w)) lu = max(lu, pos[int(w)] + 1);
                Bs fd = ctx.desc[u] & (~in_c);
                for (std::size_t w = fd._Find_first(); w < fd.size(); w = fd._Find_next(w)) ru = min(ru, pos[int(w)] - 1);
            }
            Ldyn[i] = lu; Rdyn[i] = ru;
        }
        int feas_cnt = 0;
        const double BIG = 1e6;
        std::vector<double> C(K * K, BIG);
        for (int i = 0; i < K; ++i) {
            int u = pi[chosen[i]];
            for (int j = 0; j < K; ++j) {
                int pj = chosen[j];
                if (pj < Ldyn[i] || pj > Rdyn[i]) continue;
                ++feas_cnt;
                int aj = (pj > 1) ? pi[pj - 1] : 0, bj = (pj < N) ? pi[pj + 1] : 0;
                double ew_v = (aj ? ctx.ew(aj, u, iqg) : 0.0) + (bj ? ctx.ew(u, bj, iqg) : 0.0);
                double cl_v = (double(ctx.Pi_[u]) * double(prefO[pj - 1]) + double(ctx.O_[u]) * double(suffP[pj + 1])) * ctx.inv_B;
                C[i * K + j] = -(ew_v - cl_v);
            }
        }
        sum_feas_pct += 100.0 * double(feas_cnt) / double(K * K);
        Vi r2c;
        if (hungarian_min(K, C, r2c)) {
            bool ch = false;
            for (int i = 0; i < K; ++i) if (r2c[i] != i) ch = true;
            if (ch) {
                ++non_id;
                Vi np = pi;
                for (int i = 0; i < K; ++i) np[chosen[r2c[i]]] = pi[chosen[i]];
                EvalMetrics nm = ctx.eval_ex(np);
                if (nm.cost > ctx.data.B) ++cost_over;
                else if (nm.F > cur.F + 1e-13) ++exact_imp;
                else ++lin_drift_rej;
            }
        }
    }
    std::printf("  [HungDiag %-20s] avgK=%4.1f | feasCells=%5.1f%% | nonId=%3d/100 (imp=%d, costOver=%d, linDriftRej=%d)\n",
                name, sum_K / total_rds, sum_feas_pct / total_rds, non_id, exact_imp, cost_over, lin_drift_rej);
}

// Fast O(1) lazy-prefix-sum SA engine with:
// - Configurable T1 multiplier & reheat cycles
// - Optional Directed 3-Opt move operator (double-candidate, no MAX_CHAIN cap)
// - Optional Biased candidate sampling (quadratic rank bias: floor(u^2 * sz))
// - Optional Periodic Hungarian LNS + 3-Opt Polish between cycles
static bool check_3opt_feas_fast(const Ctx& ctx, const Vi& pi, int i, int j, int k) noexcept {
    int L1 = j - i, L2 = k - j;
    const int *Lp = ctx.L.data(), *Rp = ctx.Rb.data();
    for (int t = i + 1; t <= j; ++t) if (t + L2 > Rp[pi[t]]) return false;
    for (int t = j + 1; t <= k; ++t) if (t - L1 < Lp[pi[t]]) return false;
    if (ctx.has_dag) {
        if (L1 <= L2) {
            Bs DB;
            for (int t = i + 1; t <= j; ++t) DB |= ctx.desc[pi[t]];
            for (int t = j + 1; t <= k; ++t) if (DB.test(pi[t])) return false;
        } else {
            Bs AB;
            for (int t = j + 1; t <= k; ++t) AB |= ctx.anc[pi[t]];
            for (int t = i + 1; t <= j; ++t) if (AB.test(pi[t])) return false;
        }
    }
    return true;
}

static bool check_swp_feas_fast(const Ctx& ctx, const Vi& pi, int a, int b) noexcept {
    int u = pi[a], v = pi[b];
    if (a < ctx.L[v] || a > ctx.Rb[v] || b < ctx.L[u] || b > ctx.Rb[u]) return false;
    if (!ctx.has_dag) return true;
    const auto& du = ctx.desc[u];
    if (du.test(v)) return false;
    const auto& av = ctx.anc[v];
    for (int t = a + 1; t < b; ++t) {
        int w = pi[t];
        if (du.test(w) || av.test(w)) return false;
    }
    return true;
}

static void run_sa_v5_proto(const Ctx& ctx, Vi& pi, EvalMetrics& cur, Vi& bpi, EvalMetrics& bm,
                            Rng& r, double dur, double Ts, double T1_mult,
                            bool use_3opt_op, bool biased_cand, u64& out_iters, u64& out_3opt_acc) {
    int N = ctx.N;
    Vi pos(N + 1, 0);
    std::vector<i64> prefO(N + 1, 0), prefP(N + 1, 0);
    auto rebuild_all = [&]() {
        for (int k = 1; k <= N; ++k) {
            int w = pi[k]; pos[w] = k;
            prefO[k] = prefO[k - 1] + ctx.O_[w];
            prefP[k] = prefP[k - 1] + ctx.Pi_[w];
        }
    };
    auto rebuild_range = [&](int lo, int hi) {
        for (int k = lo; k <= hi; ++k) {
            int w = pi[k]; pos[w] = k;
            prefO[k] = prefO[k - 1] + ctx.O_[w];
            prefP[k] = prefP[k - 1] + ctx.Pi_[w];
        }
    };
    rebuild_all();

    i64 B = ctx.data.B;
    bool uo = (ctx.rho_B >= 0.65 || cur.cost > (B * 88) / 100);
    double eps0 = uo ? ((ctx.rho_B > 0.92) ? 0.040 : 0.025) : 0.0;
    i64 cap0 = uo ? (B + i64(double(B) * eps0)) : B;

    double dmed = 0.0;
    auto tp = ctx.calib_T(pi, pos, cur, cap0, r, Ts, dmed);
    double T0 = tp.first;
    double T1 = tp.second * T1_mult;
    if (T1 >= T0 * 0.5) T1 = T0 * 0.05;
    double trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;
    double lam_B = clamp(max(2.0, 4.0 * (dmed / 0.005)), 2.0, 40.0), eps = eps0, mu_B = uo ? (0.5 * T) : 0.0;
    i64 ccap = cap0; bool tight = !uo;
    auto cpen = [&](i64 c) noexcept { return (!uo || c <= B) ? 0.0 : (lam_B * double(c - B) * ctx.inv_B + mu_B); };

    double c_pen = cpen(cur.cost), c_eff = cur.F - c_pen;
    double c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3), iqg = 1.0 / c_qg;
    double tw = ctx.weak_tau(pi, iqg);
    int nm = int(ctx.mov.size());
    const u32* sr = ctx.SR.data();
    const int strd = ctx.st;

    auto pick_cand = [&](const Vi& cl) noexcept -> int {
        u32 sz = u32(cl.size());
        if (!biased_cand || sz <= 2) return cl[r.u(sz)];
        // 50% biased (power-law toward top), 50% uniform
        if (r.u(2) == 0) {
            double x = r.dbl();
            u32 idx = min<u32>(sz - 1, u32(x * x * double(sz)));
            return cl[idx];
        }
        return cl[r.u(sz)];
    };

    double t_start = now_sec();
    u64 it = 0; u32 wa = 0, wf = 0;

    while (true) {
        if ((it & 2047ULL) == 0ULL) {
            double ns = now_sec() - t_start;
            if (ns >= dur) break;
            double pr = min(1.0, ns / dur);
            T = T0 * std::pow(trat, pr); inv_T = 1.0 / T; cut = -12.0 * T;
            if ((it & 8191ULL) == 0ULL) tw = ctx.weak_tau(pi, iqg);
            if (uo) {
                if (wa > 0) {
                    double fr = double(wf) / double(wa);
                    if (fr < 0.50) lam_B = min(500.0, lam_B * 1.25);
                    else if (fr > 0.85 && ctx.rho_B > 0.70 && pr < 0.88) lam_B = max(1.0, lam_B * 0.85);
                } else if (cur.cost > B) lam_B = min(500.0, lam_B * 1.25);
                wa = wf = 0;
                if (pr < 0.88) { eps = eps0 * (1.0 - pr / 0.88); ccap = B + i64(double(B) * eps); mu_B = 0.5 * T; }
                else {
                    eps = 0.0; ccap = B; mu_B = 0.0;
                    if (!tight) {
                        tight = true;
                        if (cur.cost > B && bm.F > -1e90 && bm.cost <= B) {
                            pi = bpi; cur = bm; rebuild_all();
                            c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg; tw = ctx.weak_tau(pi, iqg);
                        }
                    }
                }
                c_pen = cpen(cur.cost); c_eff = cur.F - c_pen;
            }
        }
        ++it;

        // Unified O(1) lazy-prefix move generation:
        // Move type 1: Rotation (i, j, k) with 0 <= i < j < k <= N (unifies ins, or-opt, block-swap, AND directed 3-opt!)
        // Move type 2: General Swap (a, b) with 1 <= a < b <= N
        int mtype = 0, mi = 0, mj = 0, mk = 0;
        bool is_3opt_dc = false;
        u32 op = r.u(100);

        if (use_3opt_op && op < 22) {
            // Double-Candidate Directed 3-Opt (NO chain length cap!)
            int i = r.rng(1, N - 2);
            const auto& co = ctx.cand_out[pi[i]];
            if (!co.empty()) {
                int v2 = pick_cand(co);
                int j = pos[v2] - 1;
                if (j > i && j < N) {
                    int k = -1;
                    if (r.u(2) == 0) {
                        const auto& ci = ctx.cand_in[pi[i + 1]];
                        if (!ci.empty()) k = pos[pick_cand(ci)];
                    } else {
                        const auto& co2 = ctx.cand_out[pi[j]];
                        if (!co2.empty()) k = pos[pick_cand(co2)] - 1;
                    }
                    if (k > j && k <= N) { mtype = 1; mi = i; mj = j; mk = k; is_3opt_dc = true; }
                }
            }
        } else if (op < 52) {
            // Candidate-guided single-node or short-block insertion/swap
            int u = r.rng(1, N);
            bool od = (r.u(2) == 0);
            const auto& cl = od ? ctx.cand_out[u] : ctx.cand_in[u];
            if (!cl.empty()) {
                int v = pick_cand(cl), a = pos[u], p = pos[v];
                u32 sub = r.u(100);
                if (ctx.L[u] < ctx.Rb[u]) {
                    if (sub < 55) {
                        int b = od ? ((a < p) ? (p - 1) : p) : ((a < p) ? p : (p + 1));
                        if (b != a && b >= 1 && b <= N) {
                            mtype = 1;
                            if (a < b) { mi = a - 1; mj = a; mk = b; }
                            else { mi = b - 1; mj = a - 1; mk = a; }
                        }
                    } else if (sub < 80 && N >= 4) {
                        int Lb = r.rng(2, min(4, N - 1)), bs = od ? (a - Lb + 1) : a, be = bs + Lb - 1;
                        if (bs >= 1 && be <= N && (p < bs || p > be)) {
                            int b = od ? ((be < p) ? (p - Lb) : p) : ((be < p) ? (p - Lb + 1) : (p + 1));
                            if (b != bs && b >= 1 && b + Lb - 1 <= N) {
                                mtype = 1;
                                if (bs < b) { mi = bs - 1; mj = be; mk = b + Lb - 1; }
                                else { mi = b - 1; mj = bs - 1; mk = be; }
                            }
                        }
                    } else if (N >= 3) {
                        int tp = od ? (p - 1) : (p + 1);
                        if (tp >= 1 && tp <= N && a != tp && a != p) { mtype = 2; mi = min(a, tp); mj = max(a, tp); }
                    }
                }
            }
        } else if (op < 64) {
            // Adjacent swap -> rotation (k-1, k, k+1)
            int k = r.rng(1, N - 1);
            mtype = 1; mi = k - 1; mj = k; mk = k + 1;
        } else if (op < 76) {
            // Random insertion (50% local +-24, 50% full)
            int u = ctx.mov[r.u(u32(nm))], a = pos[u], lo = ctx.L[u], hi = ctx.Rb[u];
            if (it & 1ULL) { lo = max(lo, a - 24); hi = min(hi, a + 24); }
            if (lo < hi) {
                int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                mtype = 1;
                if (a < b) { mi = a - 1; mj = a; mk = b; }
                else { mi = b - 1; mj = a - 1; mk = a; }
            }
        } else if (op < 88) {
            // Weak-edge chain shift (NO MAX_CHAIN cap! up to N/2)
            int a = 1, Lb = 1;
            ctx.find_chain(pi, r.rng(1, N), tw, iqg, min(N / 2, N - 1), a, Lb);
            if (Lb >= 2 && Lb < N) {
                int b = a;
                if (r.u(2) == 0) {
                    bool ue = (r.u(2) == 0);
                    const auto& cl = ue ? ctx.cand_out[pi[a + Lb - 1]] : ctx.cand_in[pi[a]];
                    if (!cl.empty()) {
                        int p = pos[pick_cand(cl)];
                        if (p < a || p > a + Lb - 1) b = ue ? ((a + Lb - 1 < p) ? (p - Lb) : p) : ((a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1));
                    }
                }
                if (b == a || b < 1 || b + Lb - 1 > N) {
                    int lo = max(1, a - 48), hi = min(N - Lb + 1, a + 48);
                    if (lo < hi) { b = r.rng(lo, hi - 1); if (b >= a) ++b; }
                }
                if (b != a && b >= 1 && b + Lb - 1 <= N) {
                    mtype = 1;
                    if (a < b) { mi = a - 1; mj = a + Lb - 1; mk = b + Lb - 1; }
                    else { mi = b - 1; mj = a - 1; mk = a + Lb - 1; }
                }
            }
        } else {
            // General 2-swap (70% local +-32, 30% full)
            int u = ctx.mov[r.u(u32(nm))], a = pos[u], lo = ctx.L[u], hi = ctx.Rb[u];
            if (lo < hi) {
                if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                mtype = 2; mi = min(a, b); mj = max(a, b);
            }
        }

        if (mtype == 0) continue;

        // O(1) DELTA EVALUATION BEFORE ANY LOOPING FEASIBILITY CHECK!
        i64 dC = 0, dG = 0, dE = 0;
        if (mtype == 1) {
            i64 OX = prefO[mj] - prefO[mi], PX = prefP[mj] - prefP[mi];
            i64 OY = prefO[mk] - prefO[mj], PY = prefP[mk] - prefP[mj];
            dC = OY * PX - OX * PY;
            if (cur.cost + dC > ccap) continue;
            sr_diff3(sr, strd, pi[mi], pi[mj + 1], pi[mk], pi[mi + 1], pi[mj], pi[mk + 1],
                     pi[mi], pi[mi + 1], pi[mj], pi[mj + 1], pi[mk], pi[mk + 1], dG, dE);
        } else {
            int a = mi, b = mj;
            int u = pi[a], v = pi[b];
            if (a < ctx.L[v] || a > ctx.Rb[v] || b < ctx.L[u] || b > ctx.Rb[u]) continue;
            if (b == a + 1) {
                dC = ctx.O_[v] * ctx.Pi_[u] - ctx.O_[u] * ctx.Pi_[v];
                if (cur.cost + dC > ccap) continue;
                sr_diff3(sr, strd, pi[a - 1], v, v, u, u, pi[b + 1], pi[a - 1], u, u, v, v, pi[b + 1], dG, dE);
            } else {
                i64 mO = prefO[b - 1] - prefO[a], mP = prefP[b - 1] - prefP[a];
                dC = (ctx.O_[v] - ctx.O_[u]) * mP + mO * (ctx.Pi_[u] - ctx.Pi_[v]) + (ctx.O_[v] * ctx.Pi_[u] - ctx.O_[u] * ctx.Pi_[v]);
                if (cur.cost + dC > ccap) continue;
                u32 x1 = sr[pi[a - 1] * strd + v], x2 = sr[v * strd + pi[a + 1]], x3 = sr[pi[b - 1] * strd + u], x4 = sr[u * strd + pi[b + 1]];
                u32 y1 = sr[pi[a - 1] * strd + u], y2 = sr[u * strd + pi[a + 1]], y3 = sr[pi[b - 1] * strd + v], y4 = sr[v * strd + pi[b + 1]];
                dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
                dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
            }
        }

        i64 nc = cur.cost + dC;
        double dG_d = double(dG) * 1e-3, np = cpen(nc);
        if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * ctx.inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) continue;
        i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
        double nr = ctx.calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
        if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;

        // LAZY FEASIBILITY CHECK (only after Metropolis accepts!)
        bool feas = (mtype == 1) ? check_3opt_feas_fast(ctx, pi, mi, mj, mk) : check_swp_feas_fast(ctx, pi, mi, mj);
        if (!feas) continue;

        // Apply + lazy prefix update
        if (mtype == 1) {
            std::rotate(pi.begin() + mi + 1, pi.begin() + mj + 1, pi.begin() + mk + 1);
            rebuild_range(mi + 1, mk);
            if (is_3opt_dc) ++out_3opt_acc;
        } else {
            std::swap(pi[mi], pi[mj]);
            rebuild_range(mi, mj);
        }
        cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nr;
        c_pen = np; c_eff = ne; c_qg = max(1e-12, ctx.Q_sum + double(nG) * 1e-3); iqg = 1.0 / c_qg;
        if (uo) { ++wa; if (nc <= B) ++wf; }
        if (nc <= B && nr > bm.F + 1e-13) {
            EvalMetrics ex = ctx.eval_ex(pi);
            if (ex.cost <= B && ex.F > bm.F) { bm = ex; bpi = pi; }
            cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
        }
    }
    out_iters = it;
}

int main() {
    struct Case { std::string name; std::string in_path; std::string sol_path; };
    std::vector<Case> cases = {
        {"test_05_gain_n500",      "tests/generated/test_05_gain_n500.in",        "scripts/analysis/v04_sol_test_05_gain_n500.txt"},
        {"test_10_tight_n500",     "tests/generated/test_10_tight_budget_n500.in","scripts/analysis/v04_sol_test_10_tight_budget_n500.txt"},
        {"test_15_risk_n500",      "tests/generated/test_15_risk_n500.in",        "scripts/analysis/v04_sol_test_15_risk_n500.txt"},
        {"test_20_dense_dag_n500", "tests/generated/test_20_dense_dag_n500.in",   "scripts/analysis/v04_sol_test_20_dense_dag_n500.txt"},
        {"test_24_mixed_n465",     "tests/generated/test_24_mixed_n465.in",       "scripts/analysis/v04_sol_test_24_mixed_n465.txt"},
    };

    std::printf("=== 1. HUNGARIAN LNS INTERNAL DIAGNOSTICS ON CONVERGED v04_clean ===\n");
    for (const auto& tc : cases) {
        ProblemData d = read_from_file(tc.in_path);
        Ctx ctx(d); ctx.preprocess();
        Vi base_pi = read_sol_file(tc.sol_path, d.N);
        diag_hungarian(ctx, base_pi, tc.name.c_str());
    }

    std::printf("\n=== 2. IN-LOOP SA ARCHITECTURE COMPARISON (3.8s BUDGET vs v04_clean 4.65s) ===\n");
    double sum_base = 0, sum_fixT = 0, sum_3opt = 0, sum_cyc = 0;

    for (const auto& tc : cases) {
        ProblemData d = read_from_file(tc.in_path);
        Ctx ctx(d); ctx.preprocess();
        Vi base_pi = read_sol_file(tc.sol_path, d.N);
        EvalMetrics base_m = ctx.eval_ex(base_pi);
        double p_v04 = calc_points(d, base_m, ctx.Q_sum);
        sum_base += p_v04;

        // Starting seed (same constructive best as v04_clean)
        Rng r0(0x20262291CAFEBEEFULL);
        Vi s0; EvalMetrics m0; bool hv = false;
        for (int m = 0; m < 30; ++m) {
            Vi c = ctx.build_c(m, r0);
            if (ctx.iv_viol(c) == 0) {
                EvalMetrics em = ctx.eval_ex(c);
                if (em.cost <= d.B && (!hv || em.F > m0.F)) { hv = true; s0 = c; m0 = em; }
            }
        }
        // Warmup 0.25s + Hungarian #2
        {
            Vi c = s0, b = s0; EvalMetrics cm = m0, bm = m0; u64 it = 0, a3 = 0;
            Rng rw(0xAAAA1111ULL);
            run_sa_v5_proto(ctx, c, cm, b, bm, rw, 0.25, 1.2, 20.0, false, false, it, a3);
            s0 = b; m0 = bm;
            ctx.rebuild_candidates(double(m0.G_int) * 1e-3);
        }

        // Config A: Lazy-Prefix SA + Fixed T1 (x25) — NO 3-Opt op, NO biased cand (3.8s)
        Vi piA = s0, bA = s0; EvalMetrics mA = m0, bmA = m0; u64 itA = 0, a3A = 0;
        Rng rA(0x1111111122222222ULL);
        run_sa_v5_proto(ctx, piA, mA, bA, bmA, rA, 3.8, 0.65, 25.0, false, false, itA, a3A);
        double pA = calc_points(d, bmA, ctx.Q_sum);

        // Config B: Lazy-Prefix SA + Fixed T1 (x25) + Double-Cand 3-Opt (NoCap) + Biased Cand (3.8s)
        Vi piB = s0, bB = s0; EvalMetrics mB = m0, bmB = m0; u64 itB = 0, a3B = 0;
        Rng rB(0x1111111122222222ULL);
        run_sa_v5_proto(ctx, piB, mB, bB, bmB, rB, 3.8, 0.65, 25.0, true, true, itB, a3B);
        double pB = calc_points(d, bmB, ctx.Q_sum);

        // Config C: Multi-Cycle Reheat SA (2.0s + 1.0s reheat 0.35 + 0.8s reheat 0.18) with 3-Opt + Biased + T1 x25 (3.8s total)
        Vi piC = s0, bC = s0; EvalMetrics mC = m0, bmC = m0; u64 itC1 = 0, itC2 = 0, itC3 = 0, a3C = 0;
        Rng rC(0x1111111122222222ULL);
        run_sa_v5_proto(ctx, piC, mC, bC, bmC, rC, 2.0, 0.65, 25.0, true, true, itC1, a3C);
        piC = bC; mC = bmC;
        run_sa_v5_proto(ctx, piC, mC, bC, bmC, rC, 1.0, 0.25, 15.0, true, true, itC2, a3C);
        piC = bC; mC = bmC;
        run_sa_v5_proto(ctx, piC, mC, bC, bmC, rC, 0.8, 0.12, 8.0, true, true, itC3, a3C);
        double pC = calc_points(d, bmC, ctx.Q_sum);

        if (!ctx.verify_valid(bA) || !ctx.verify_valid(bB) || !ctx.verify_valid(bC)) {
            std::fprintf(stderr, "INVALID output in proto!\n"); return 2;
        }
        sum_fixT += pA; sum_3opt += pB; sum_cyc += pC;

        std::printf("  %-22s | v04(4.65s)=%7.4f | A(Lazy+T1x25)=%7.4f (%+.4f, %.1fM it) | B(+3Opt+Bias)=%7.4f (%+.4f, %.1fM it, 3optAcc=%llu) | C(3-Cycle)=%7.4f (%+.4f)\n",
                    tc.name.c_str(), p_v04,
                    pA, pA - p_v04, double(itA) * 1e-6,
                    pB, pB - p_v04, double(itB) * 1e-6, (unsigned long long)a3B,
                    pC, pC - p_v04);
    }
    std::printf("\n  TOTAL (5 N~500 tests)  | v04(4.65s)=%8.4f | A=%8.4f (%+.4f) | B=%8.4f (%+.4f) | C=%8.4f (%+.4f)\n",
                sum_base, sum_fixT, sum_fixT - sum_base, sum_3opt, sum_3opt - sum_base, sum_cyc, sum_cyc - sum_base);
    return 0;
}
