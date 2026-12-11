// Probe 2(c): Independent & Combined Benchmarking of 3 New Structural Levers
// directly on the EXACT CONVERGED solutions of v04_clean across 6 representative tests.
//
// Lever 1: Independent-Slot Hungarian LNS (Node-Band, Node-WeakGlobal, Block L=2, Block L=3)
// Lever 2: Directed 3-Opt (Double-Candidate LKH, no MAX_CHAIN cap) + O(1) Lazy Prefix-Sum + Directed 4-Opt (Double-Bridge)
// Lever 3: Bridge 2-hop (top_bridge[u][v], Top-8, ~4 MB RAM) — Bridge-Insert + Bridge-Swap

#include <algorithm>
#include <array>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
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

// ==================== Fast Small-K Hungarian (K <= 48) ====================
// Minimizes sum_i C[i * K + assign[i]], returns row->col assignment (0-indexed)
static bool hungarian_min(int K, const std::vector<double>& C, Vi& row2col) {
    const double INF = std::numeric_limits<double>::infinity();
    std::vector<double> u(K + 1, 0.0), v(K + 1, 0.0), minv(K + 1, 0.0);
    Vi p(K + 1, 0), way(K + 1, 0);
    std::vector<uint8_t> used(K + 1, 0);

    for (int i = 1; i <= K; ++i) {
        p[0] = i;
        int j0 = 0;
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
        do {
            int j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
        } while (j0 != 0);
    }
    row2col.assign(K, -1);
    for (int j = 1; j <= K; ++j) {
        if (p[j] >= 1 && p[j] <= K) row2col[p[j] - 1] = j - 1;
    }
    return true;
}

// ==================== LEVER 1: Independent-Slot Hungarian LNS (Node & Block) ====================
struct LnsStats {
    int rounds = 0;
    int improved_rounds = 0;
    double total_ms = 0.0;
    double delta_pts = 0.0;
};

static bool run_hungarian_lns_step(const Ctx& ctx, Vi& pi, EvalMetrics& cur, int L,
                                   const Vi& chosen_starts, double& ms_accum) {
    int K = int(chosen_starts.size());
    if (K < 2) return false;
    int N = ctx.N;
    double t0 = now_sec();

    // Prefix O and Suffix P of current pi
    std::vector<i64> prefO(N + 2, 0), suffP(N + 3, 0);
    for (int k = 1; k <= N; ++k) prefO[k] = prefO[k - 1] + ctx.O_[pi[k]];
    for (int k = N; k >= 1; --k) suffP[k] = suffP[k + 1] + ctx.Pi_[pi[k]];

    Bs in_chosen;
    for (int p : chosen_starts) for (int t = 0; t < L; ++t) in_chosen.set(pi[p + t]);

    // Fixed background positions list (faster if has_dag)
    Vi pos(N + 1, 0);
    for (int k = 1; k <= N; ++k) pos[pi[k]] = k;

    // Dynamic bounds [L_dyn, R_dyn] for each chosen block i
    Vi Ldyn(K, 1), Rdyn(K, N - L + 1);
    std::vector<i64> Ob(K, 0), Pb(K, 0);
    Vi head(K, 0), tail(K, 0);

    for (int i = 0; i < K; ++i) {
        int p = chosen_starts[i];
        head[i] = pi[p];
        tail[i] = pi[p + L - 1];
        int l_b = 1, r_b = N - L + 1;
        for (int t = 0; t < L; ++t) {
            int u = pi[p + t];
            Ob[i] += ctx.O_[u];
            Pb[i] += ctx.Pi_[u];
            int lu = ctx.L[u], ru = ctx.Rb[u];
            if (ctx.has_dag) {
                Bs fa = ctx.anc[u] & (~in_chosen);
                for (std::size_t w = fa._Find_first(); w < fa.size(); w = fa._Find_next(w)) {
                    int pw = pos[int(w)];
                    if (pw + 1 > lu) lu = pw + 1;
                }
                Bs fd = ctx.desc[u] & (~in_chosen);
                for (std::size_t w = fd._Find_first(); w < fd.size(); w = fd._Find_next(w)) {
                    int pw = pos[int(w)];
                    if (pw - 1 < ru) ru = pw - 1;
                }
            }
            l_b = max(l_b, lu - t);
            r_b = min(r_b, ru - t);
        }
        Ldyn[i] = l_b;
        Rdyn[i] = r_b;
    }

    // Slot boundary fixed neighbors & linearized cost vectors
    Vi Aj(K, 0), Bj(K, 0);
    std::vector<double> Tbef(K, 0.0), Paft(K, 0.0);
    for (int j = 0; j < K; ++j) {
        int pj = chosen_starts[j];
        Aj[j] = (pj > 1) ? pi[pj - 1] : 0;
        Bj[j] = (pj + L <= N) ? pi[pj + L] : 0;
        Tbef[j] = double(prefO[pj - 1]);
        Paft[j] = double(suffP[pj + L]);
    }

    double iqg = 1.0 / max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
    std::vector<double> edge_val(K * K, 0.0), cost_lin(K * K, 0.0);
    std::vector<uint8_t> feas(K * K, 0);
    double max_abs_w = 1e-6;

    for (int i = 0; i < K; ++i) {
        for (int j = 0; j < K; ++j) {
            int pj = chosen_starts[j];
            if (pj < Ldyn[i] || pj > Rdyn[i]) continue;
            feas[i * K + j] = 1;
            double ew_v = (Aj[j] ? ctx.ew(Aj[j], head[i], iqg) : 0.0) +
                          (Bj[j] ? ctx.ew(tail[i], Bj[j], iqg) : 0.0);
            double cl_v = (double(Pb[i]) * Tbef[j] + double(Ob[i]) * Paft[j]) * ctx.inv_B;
            edge_val[i * K + j] = ew_v;
            cost_lin[i * K + j] = cl_v;
            max_abs_w = max(max_abs_w, abs(ew_v) + abs(cl_v));
        }
    }

    const double BIG = max(1e3, 100.0 * max_abs_w * double(K));
    std::vector<double> C(K * K, BIG);
    Vi r2c;

    auto try_lam = [&](double lam, Vi& out_pi, EvalMetrics& out_m) -> bool {
        for (int i = 0; i < K; ++i) {
            for (int j = 0; j < K; ++j) {
                int idx = i * K + j;
                C[idx] = feas[idx] ? -(edge_val[idx] - lam * cost_lin[idx]) : BIG;
            }
        }
        if (!hungarian_min(K, C, r2c)) return false;
        bool changed = false;
        for (int i = 0; i < K; ++i) {
            if (r2c[i] < 0 || !feas[i * K + r2c[i]]) return false;
            if (r2c[i] != i) changed = true;
        }
        if (!changed) return false;
        out_pi = pi;
        for (int i = 0; i < K; ++i) {
            int src_p = chosen_starts[i];
            int dst_p = chosen_starts[r2c[i]];
            for (int t = 0; t < L; ++t) out_pi[dst_p + t] = pi[src_p + t];
        }
        out_m = ctx.eval_ex(out_pi);
        return true;
    };

    Vi cand_pi; EvalMetrics cand_m;
    bool improved = false;
    double lams[5] = {1.0, 2.0, 6.0, 20.0, 80.0};
    for (int li = 0; li < 5; ++li) {
        if (!try_lam(lams[li], cand_pi, cand_m)) {
            if (li == 0) break; // identity optimal even at lam=1.0
            continue;
        }
        if (cand_m.cost <= ctx.data.B && cand_m.F > cur.F + 1e-13) {
            pi = std::move(cand_pi);
            cur = cand_m;
            improved = true;
            break;
        }
        if (cand_m.cost <= ctx.data.B && li == 0) {
            // Feasible but slight quadratic cost drift? Try once with lam=1.15
            if (try_lam(1.15, cand_pi, cand_m) && cand_m.cost <= ctx.data.B && cand_m.F > cur.F + 1e-13) {
                pi = std::move(cand_pi);
                cur = cand_m;
                improved = true;
            }
            break;
        }
    }

    ms_accum += (now_sec() - t0) * 1000.0;
    return improved;
}

static Vi select_slots(const Ctx& ctx, const Vi& pi, int L, int K_max, int mode, Rng& r, double iqg) {
    // mode 0: Band (random window of width ~3*K_max*L)
    // mode 1: Global weak-edge priority with noise
    int N = ctx.N;
    std::vector<std::pair<double, int>> cands;
    if (mode == 0) {
        int win = min(N - L + 1, max(L * 12, K_max * (L + 2)));
        int lo = (N - L + 1 > win) ? r.rng(1, N - L + 1 - win + 1) : 1;
        int hi = min(N - L + 1, lo + win - 1);
        cands.reserve(hi - lo + 1);
        for (int p = lo; p <= hi; ++p) {
            double sc = ((p > 1) ? ctx.ew(pi[p - 1], pi[p], iqg) : 0.0) +
                        ((p + L <= N) ? ctx.ew(pi[p + L - 1], pi[p + L], iqg) : 0.0);
            // Lower boundary edge weight = weaker boundary = higher priority to re-assign
            cands.push_back({sc + (r.dbl() - 0.5) * 0.002, p});
        }
    } else {
        cands.reserve(N - L + 1);
        for (int p = 1; p <= N - L + 1; ++p) {
            double sc = ((p > 1) ? ctx.ew(pi[p - 1], pi[p], iqg) : 0.0) +
                        ((p + L <= N) ? ctx.ew(pi[p + L - 1], pi[p + L], iqg) : 0.0);
            cands.push_back({sc + (r.dbl() - 0.5) * 0.0015, p});
        }
    }
    std::sort(cands.begin(), cands.end());

    std::vector<uint8_t> blocked(N + 2, 0);
    Bs forb;
    Vi chosen;
    chosen.reserve(K_max);

    for (const auto& kv : cands) {
        if (int(chosen.size()) >= K_max) break;
        int p = kv.second;
        bool ok = true;
        // Must have at least 1 fixed node gap from any already chosen slot
        for (int t = max(1, p - 1); t <= min(N, p + L); ++t) if (blocked[t]) { ok = false; break; }
        if (!ok) continue;
        // Skip completely fixed singletons if L==1
        if (L == 1 && ctx.L[pi[p]] == ctx.Rb[pi[p]]) continue;
        // Antichain check
        if (ctx.has_dag) {
            for (int t = 0; t < L; ++t) if (forb.test(pi[p + t])) { ok = false; break; }
            if (!ok) continue;
        }
        chosen.push_back(p);
        for (int t = p; t < p + L; ++t) blocked[t] = 1;
        if (ctx.has_dag) {
            for (int t = 0; t < L; ++t) {
                int u = pi[p + t];
                forb.set(u);
                forb |= ctx.anc[u];
                forb |= ctx.desc[u];
            }
        }
    }
    std::sort(chosen.begin(), chosen.end());
    return chosen;
}

static LnsStats bench_hungarian_lns(const Ctx& ctx, Vi pi, int L, int K_max, int mode, double budget_s) {
    LnsStats st;
    EvalMetrics cur = ctx.eval_ex(pi);
    double p0 = calc_points(ctx.data, cur, ctx.Q_sum);
    Rng r(0x5555AAAA12340000ULL + u64(L * 100 + mode));
    double t_end = now_sec() + budget_s;
    while (now_sec() < t_end) {
        double iqg = 1.0 / max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
        Vi slots = select_slots(ctx, pi, L, K_max, mode, r, iqg);
        if (slots.size() < 2) break;
        ++st.rounds;
        if (run_hungarian_lns_step(ctx, pi, cur, L, slots, st.total_ms)) {
            ++st.improved_rounds;
        }
    }
    if (!ctx.verify_valid(pi)) {
        std::fprintf(stderr, "[ERROR] Hungarian LNS produced invalid pi!\n");
        std::exit(2);
    }
    st.delta_pts = calc_points(ctx.data, cur, ctx.Q_sum) - p0;
    return st;
}

// ==================== LEVER 2: Directed 3-Opt (LKH Double-Candidate, No Cap) + O(1) Lazy Prefix + 4-Opt Double-Bridge ====================
struct Opt34Stats {
    u64 evals = 0;
    int moves = 0;
    int moves_gt24 = 0;
    double ms = 0.0;
    double delta_pts = 0.0;
};

static inline bool check_3opt_feas(const Ctx& ctx, const Vi& pi, int i, int j, int k) noexcept {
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

static Opt34Stats run_directed_3opt(const Ctx& ctx, Vi& pi, EvalMetrics& cur,
                                    const std::vector<Vi>& co, const std::vector<Vi>& ci, double max_s) {
    Opt34Stats st;
    int N = ctx.N;
    double p0 = calc_points(ctx.data, cur, ctx.Q_sum);
    double t0 = now_sec(), t_end = t0 + max_s;

    Vi pos(N + 1, 0);
    std::vector<i64> prefO(N + 1, 0), prefP(N + 1, 0);
    auto rebuild_aux = [&](int lo, int hi) {
        for (int t = lo; t <= hi; ++t) {
            int w = pi[t];
            pos[w] = t;
            prefO[t] = prefO[t - 1] + ctx.O_[w];
            prefP[t] = prefP[t - 1] + ctx.Pi_[w];
        }
    };
    rebuild_aux(1, N);

    const u32* sr = ctx.SR.data();
    const int strd = ctx.st;
    const i64 B = ctx.data.B;

    auto try_ijk = [&](int i, int j, int k) -> bool {
        if (!(0 <= i && i < j && j < k && k <= N)) return false;
        ++st.evals;
        i64 OX = prefO[j] - prefO[i], PX = prefP[j] - prefP[i];
        i64 OY = prefO[k] - prefO[j], PY = prefP[k] - prefP[j];
        i64 dC = OY * PX - OX * PY;
        if (cur.cost + dC > B) return false;
        i64 dG = 0, dE = 0;
        int u1 = pi[i], u2 = pi[i + 1], v1 = pi[j], v2 = pi[j + 1], w1 = pi[k], w2 = pi[k + 1];
        sr_diff3(sr, strd, u1, v2, w1, u2, v1, w2,  u1, u2, v1, v2, w1, w2, dG, dE);
        double nF = ctx.calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
        if (nF <= cur.F + 1e-13) return false;
        if (!check_3opt_feas(ctx, pi, i, j, k)) return false;

        // Apply rotation (A, X, Y, D) -> (A, Y, X, D)
        std::rotate(pi.begin() + i + 1, pi.begin() + j + 1, pi.begin() + k + 1);
        rebuild_aux(i + 1, k);
        cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nF;
        ++st.moves;
        if (j - i > 24 || k - j > 24) ++st.moves_gt24;
        return true;
    };

    bool imp = true;
    while (imp && now_sec() < t_end) {
        imp = false;
        // Pass A: Anchor cut i -> cand_out[pi[i]] gives j -> cand_in[pi[i+1]] / cand_out[pi[j]] / N gives k
        for (int i = 0; i <= N - 2 && now_sec() < t_end; ++i) {
            if (i >= 1) {
                int u1 = pi[i], u2 = pi[i + 1];
                bool moved = false;
                for (int v2 : co[u1]) {
                    int j = pos[v2] - 1;
                    if (j <= i || j >= N) continue;
                    int v1 = pi[j];
                    for (int w1 : ci[u2]) {
                        int k = pos[w1];
                        if (k > j && try_ijk(i, j, k)) { imp = moved = true; break; }
                    }
                    if (moved) break;
                    for (int w2 : co[v1]) {
                        int k = pos[w2] - 1;
                        if (k > j && try_ijk(i, j, k)) { imp = moved = true; break; }
                    }
                    if (moved) break;
                    if (try_ijk(i, j, N)) { imp = moved = true; break; }
                }
            } else {
                // i == 0: anchor k from cand_in[pi[1]], then j from cand_in[pi[k+1]]
                int u2 = pi[1];
                bool moved = false;
                for (int w1 : ci[u2]) {
                    int k = pos[w1];
                    if (k <= 1 || k > N) continue;
                    if (k < N) {
                        int w2 = pi[k + 1];
                        for (int v1 : ci[w2]) {
                            int j = pos[v1];
                            if (j > 0 && j < k && try_ijk(0, j, k)) { imp = moved = true; break; }
                        }
                    }
                    if (moved) break;
                }
            }
        }
        // Pass B: Anchor cut j -> cand_out[pi[j]] gives k -> cand_out[pi[k]] gives i+1 (covers missing 2-of-3 edge case)
        for (int j = 1; j < N && now_sec() < t_end; ++j) {
            int v1 = pi[j];
            bool moved = false;
            for (int w2 : co[v1]) {
                int k = pos[w2] - 1;
                if (k <= j || k > N) continue;
                int w1 = pi[k];
                for (int u2 : co[w1]) {
                    int i = pos[u2] - 1;
                    if (i >= 0 && i < j && try_ijk(i, j, k)) { imp = moved = true; break; }
                }
                if (moved) break;
            }
        }
    }
    cur = ctx.eval_ex(pi);
    if (!ctx.verify_valid(pi)) { std::fprintf(stderr, "[ERROR] 3-Opt invalid!\n"); std::exit(2); }
    st.ms = (now_sec() - t0) * 1000.0;
    st.delta_pts = calc_points(ctx.data, cur, ctx.Q_sum) - p0;
    return st;
}

static inline bool check_4opt_feas(const Ctx& ctx, const Vi& pi, int a, int b, int c, int d) noexcept {
    int L1 = b - a, L2 = c - b, L3 = d - c;
    const int *Lp = ctx.L.data(), *Rp = ctx.Rb.data();
    // S1 [a+1..b] shifts +(L2+L3), S2 [b+1..c] shifts +(L3-L1), S3 [c+1..d] shifts -(L1+L2)
    for (int t = a + 1; t <= b; ++t) if (t + L2 + L3 > Rp[pi[t]]) return false;
    for (int t = c + 1; t <= d; ++t) if (t - L1 - L2 < Lp[pi[t]]) return false;
    int sh2 = L3 - L1;
    for (int t = b + 1; t <= c; ++t) {
        int np = t + sh2, w = pi[t];
        if (np < Lp[w] || np > Rp[w]) return false;
    }
    if (ctx.has_dag) {
        Bs DB1, DB2;
        for (int t = a + 1; t <= b; ++t) DB1 |= ctx.desc[pi[t]];
        for (int t = b + 1; t <= c; ++t) { int w = pi[t]; if (DB1.test(w)) return false; DB2 |= ctx.desc[w]; }
        for (int t = c + 1; t <= d; ++t) { int w = pi[t]; if (DB1.test(w) || DB2.test(w)) return false; }
    }
    return true;
}

static Opt34Stats run_directed_4opt(const Ctx& ctx, Vi& pi, EvalMetrics& cur,
                                    const std::vector<Vi>& co, const std::vector<Vi>& ci, double max_s) {
    Opt34Stats st;
    int N = ctx.N;
    double p0 = calc_points(ctx.data, cur, ctx.Q_sum);
    double t0 = now_sec(), t_end = t0 + max_s;

    Vi pos(N + 1, 0);
    std::vector<i64> prefO(N + 1, 0), prefP(N + 1, 0);
    auto rebuild_aux = [&]() {
        for (int t = 1; t <= N; ++t) {
            int w = pi[t]; pos[w] = t;
            prefO[t] = prefO[t - 1] + ctx.O_[w];
            prefP[t] = prefP[t - 1] + ctx.Pi_[w];
        }
    };
    rebuild_aux();
    const u32* sr = ctx.SR.data();
    const int strd = ctx.st;
    const i64 B = ctx.data.B;

    auto try_abcd = [&](int a, int b, int c, int d) -> bool {
        if (!(0 <= a && a < b && b < c && c < d && d <= N)) return false;
        ++st.evals;
        i64 O1 = prefO[b] - prefO[a], P1 = prefP[b] - prefP[a];
        i64 O2 = prefO[c] - prefO[b], P2 = prefP[c] - prefP[b];
        i64 O3 = prefO[d] - prefO[c], P3 = prefP[d] - prefP[c];
        i64 dC = (O3 * P2 - O2 * P3) + (O3 * P1 - O1 * P3) + (O2 * P1 - O1 * P2);
        if (cur.cost + dC > B) return false;
        // Removed: (a,a+1), (b,b+1), (c,c+1), (d,d+1)
        // Added:   (a,c+1), (d,b+1), (c,a+1), (b,d+1)
        u32 x1 = sr[pi[a] * strd + pi[c + 1]], x2 = sr[pi[d] * strd + pi[b + 1]],
            x3 = sr[pi[c] * strd + pi[a + 1]], x4 = sr[pi[b] * strd + pi[d + 1]];
        u32 y1 = sr[pi[a] * strd + pi[a + 1]], y2 = sr[pi[b] * strd + pi[b + 1]],
            y3 = sr[pi[c] * strd + pi[c + 1]], y4 = sr[pi[d] * strd + pi[d + 1]];
        i64 dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U)) -
                 i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
        i64 dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U)) -
                 i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
        double nF = ctx.calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
        if (nF <= cur.F + 1e-13) return false;
        if (!check_4opt_feas(ctx, pi, a, b, c, d)) return false;

        // Apply (S1, S2, S3) -> (S3, S2, S1)
        Vi tmp; tmp.reserve(d - a);
        for (int t = c + 1; t <= d; ++t) tmp.push_back(pi[t]);
        for (int t = b + 1; t <= c; ++t) tmp.push_back(pi[t]);
        for (int t = a + 1; t <= b; ++t) tmp.push_back(pi[t]);
        for (int t = 0; t < int(tmp.size()); ++t) pi[a + 1 + t] = tmp[t];
        rebuild_aux();
        cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nF;
        ++st.moves;
        return true;
    };

    bool imp = true;
    while (imp && now_sec() < t_end) {
        imp = false;
        double iqg = 1.0 / max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
        double tw = ctx.weak_tau(pi, iqg);
        Vi weak_cuts;
        for (int k = 1; k < N; ++k) if (ctx.ew(pi[k], pi[k + 1], iqg) <= tw) weak_cuts.push_back(k);

        // Guide (a, c) via cand_out[pi[a]] and cand_in[pi[a+1]], then scan weak b in (a, c), and d via cand_out[pi[b]]
        for (int a : weak_cuts) {
            if (now_sec() >= t_end) break;
            bool moved = false;
            Vi c_list;
            for (int v : co[pi[a]]) { int c = pos[v] - 1; if (c >= a + 2 && c < N) c_list.push_back(c); }
            for (int v : ci[pi[a + 1]]) { int c = pos[v]; if (c >= a + 2 && c < N) c_list.push_back(c); }
            std::sort(c_list.begin(), c_list.end());
            c_list.erase(std::unique(c_list.begin(), c_list.end()), c_list.end());

            for (int c : c_list) {
                if (now_sec() >= t_end) break;
                // Scan weak cuts b in (a, c) plus a+1 and c-1
                auto it_b = std::upper_bound(weak_cuts.begin(), weak_cuts.end(), a);
                for (; it_b != weak_cuts.end() && *it_b < c; ++it_b) {
                    int b = *it_b;
                    for (int v : co[pi[b]]) {
                        int d = pos[v] - 1;
                        if (d > c && d <= N && try_abcd(a, b, c, d)) { imp = moved = true; break; }
                    }
                    if (moved) break;
                    for (int v : ci[pi[b + 1]]) {
                        int d = pos[v];
                        if (d > c && d <= N && try_abcd(a, b, c, d)) { imp = moved = true; break; }
                    }
                    if (moved) break;
                }
                if (moved) break;
            }
        }
    }
    cur = ctx.eval_ex(pi);
    if (!ctx.verify_valid(pi)) { std::fprintf(stderr, "[ERROR] 4-Opt invalid!\n"); std::exit(2); }
    st.ms = (now_sec() - t0) * 1000.0;
    st.delta_pts = calc_points(ctx.data, cur, ctx.Q_sum) - p0;
    return st;
}

// ==================== LEVER 3: Bridge 2-hop (top_bridge[u][v], Top-8) ====================
struct BridgeStats {
    double precomp_ms = 0.0;
    double ram_mb = 0.0;
    double scan_ms = 0.0;
    int ins_moves = 0;
    int swp_moves = 0;
    double delta_pts = 0.0;
};

static BridgeStats run_bridge_2hop(const Ctx& ctx, Vi& pi, EvalMetrics& cur, int M_filter = 80) {
    BridgeStats st;
    int N = ctx.N, stride = N + 1;
    double p0 = calc_points(ctx.data, cur, ctx.Q_sum);
    double iqg = 1.0 / max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);

    double t0 = now_sec();
    static constexpr int KB = 8;
    std::vector<uint16_t> top_w(std::size_t(stride) * stride * KB, 0);
    std::vector<float> top_sc(std::size_t(stride) * stride * KB, -1e30f);
    st.ram_mb = double(top_w.size() * sizeof(uint16_t)) / (1024.0 * 1024.0);

    // Precompute top M_filter incoming and outgoing neighbors per w
    std::vector<Vi> vin(N + 1);
    for (int u = 1; u <= N; ++u) for (int v : ctx.valid_out[u]) vin[v].push_back(u);

    std::vector<std::pair<float, int>> bufin, bufout;
    bufin.reserve(N); bufout.reserve(N);

    for (int w = 1; w <= N; ++w) {
        bufin.clear();
        for (int u : vin[w]) bufin.push_back({float(ctx.ew(u, w, iqg)), u});
        int ki = min<int>(int(bufin.size()), M_filter);
        if (int(bufin.size()) > ki) std::partial_sort(bufin.begin(), bufin.begin() + ki, bufin.end(), [](auto a, auto b) { return a.first > b.first; });
        bufin.resize(ki);

        bufout.clear();
        for (int v : ctx.valid_out[w]) bufout.push_back({float(ctx.ew(w, v, iqg)), v});
        int ko = min<int>(int(bufout.size()), M_filter);
        if (int(bufout.size()) > ko) std::partial_sort(bufout.begin(), bufout.begin() + ko, bufout.end(), [](auto a, auto b) { return a.first > b.first; });
        bufout.resize(ko);

        for (int ii = 0; ii < ki; ++ii) {
            int u = bufin[ii].second;
            float wu = bufin[ii].first;
            std::size_t base_u = std::size_t(u) * stride;
            for (int oo = 0; oo < ko; ++oo) {
                int v = bufout[oo].second;
                if (u == v) continue;
                float sc = wu + bufout[oo].first;
                std::size_t off = (base_u + std::size_t(v)) * KB;
                if (sc <= top_sc[off + KB - 1]) continue;
                int pos_ins = KB - 1;
                while (pos_ins > 0 && sc > top_sc[off + pos_ins - 1]) {
                    top_sc[off + pos_ins] = top_sc[off + pos_ins - 1];
                    top_w[off + pos_ins] = top_w[off + pos_ins - 1];
                    --pos_ins;
                }
                top_sc[off + pos_ins] = sc;
                top_w[off + pos_ins] = uint16_t(w);
            }
        }
    }
    st.precomp_ms = (now_sec() - t0) * 1000.0;

    // Scan passes on converged pi: Bridge-Insert + Bridge-Swap
    double t1 = now_sec();
    Vi pos; build_pos(pi, pos, N);
    const i64 B = ctx.data.B;
    bool imp = true;
    while (imp) {
        imp = false;
        // 1. Bridge-Insert: insert w between pi[k] and pi[k+1]
        for (int k = 1; k < N; ++k) {
            int u = pi[k], v = pi[k + 1];
            std::size_t off = (std::size_t(u) * stride + std::size_t(v)) * KB;
            for (int r = 0; r < KB; ++r) {
                int w = int(top_w[off + r]);
                if (w == 0) break;
                int pw = pos[w];
                if (pw == k || pw == k + 1) continue;
                int dst = (pw < k) ? k : (k + 1);
                i64 dC = 0, dG = 0, dE = 0;
                if (ctx.ev_ins(pi, pw, dst, dC, dG, dE) && cur.cost + dC <= B) {
                    double nF = ctx.calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
                    if (nF > cur.F + 1e-13) {
                        ap_ins(pi, pos, pw, dst);
                        cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nF;
                        ++st.ins_moves; imp = true;
                        break;
                    }
                }
            }
        }
        // 2. Bridge-Swap: replace pi[k] between pi[k-1] and pi[k+1] with w
        for (int k = 2; k < N; ++k) {
            int u = pi[k - 1], v = pi[k + 1];
            std::size_t off = (std::size_t(u) * stride + std::size_t(v)) * KB;
            for (int r = 0; r < KB; ++r) {
                int w = int(top_w[off + r]);
                if (w == 0) break;
                int pw = pos[w];
                if (pw == k || pw == k - 1 || pw == k + 1) continue;
                i64 dC = 0, dG = 0, dE = 0;
                if (ctx.ev_swp(pi, k, pw, dC, dG, dE) && cur.cost + dC <= B) {
                    double nF = ctx.calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
                    if (nF > cur.F + 1e-13) {
                        ap_swp(pi, pos, min(k, pw), max(k, pw));
                        cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nF;
                        ++st.swp_moves; imp = true;
                        break;
                    }
                }
            }
        }
    }
    cur = ctx.eval_ex(pi);
    if (!ctx.verify_valid(pi)) { std::fprintf(stderr, "[ERROR] Bridge 2-hop invalid!\n"); std::exit(2); }
    st.scan_ms = (now_sec() - t1) * 1000.0;
    st.delta_pts = calc_points(ctx.data, cur, ctx.Q_sum) - p0;
    return st;
}

int main() {
    struct Case { std::string name; std::string in_path; std::string sol_path; };
    std::vector<Case> cases = {
        {"test_01_gain_n185",        "tests/generated/test_01_gain_n185.in",        "scripts/analysis/v04_sol_test_01_gain_n185.txt"},
        {"test_05_gain_n500",        "tests/generated/test_05_gain_n500.in",        "scripts/analysis/v04_sol_test_05_gain_n500.txt"},
        {"test_10_tight_n500",       "tests/generated/test_10_tight_budget_n500.in","scripts/analysis/v04_sol_test_10_tight_budget_n500.txt"},
        {"test_15_risk_n500",        "tests/generated/test_15_risk_n500.in",        "scripts/analysis/v04_sol_test_15_risk_n500.txt"},
        {"test_20_dense_dag_n500",   "tests/generated/test_20_dense_dag_n500.in",   "scripts/analysis/v04_sol_test_20_dense_dag_n500.txt"},
        {"test_24_mixed_n465",       "tests/generated/test_24_mixed_n465.in",       "scripts/analysis/v04_sol_test_24_mixed_n465.txt"},
    };

    double sum_l1a = 0, sum_l1b = 0, sum_l1c2 = 0, sum_l1c3 = 0;
    double sum_l2_3opt = 0, sum_l2_4opt = 0, sum_l3 = 0, sum_combo = 0;

    for (const auto& tc : cases) {
        ProblemData d = read_from_file(tc.in_path);
        Ctx ctx(d);
        ctx.preprocess();
        Vi base_pi = read_sol_file(tc.sol_path, d.N);
        if (!ctx.verify_valid(base_pi)) {
            std::fprintf(stderr, "Invalid base sol on %s\n", tc.name.c_str());
            return 1;
        }
        EvalMetrics base_m = ctx.eval_ex(base_pi);
        double base_pts = calc_points(d, base_m, ctx.Q_sum);
        ctx.rebuild_candidates(double(base_m.G_int) * 1e-3);

        std::printf("\n==================================================================================================\n");
        std::printf("[%s] N=%d M=%d rho_B=%.3f | v04_clean Converged = %.4f pts (Cost=%.2f%% B)\n",
                    tc.name.c_str(), d.N, d.M, ctx.rho_B, base_pts, 100.0 * double(base_m.cost) / double(d.B));
        std::printf("==================================================================================================\n");

        // Lever 1a: Hungarian LNS Node-Band (K=36, 0.25s)
        auto s1a = bench_hungarian_lns(ctx, base_pi, 1, 36, 0, 0.25);
        std::printf("  [L1a Hung-Node-Band K=36]   +%7.4f pts | %4d rds (%3d imp) | %.3f ms/rd\n",
                    s1a.delta_pts, s1a.rounds, s1a.improved_rounds, s1a.total_ms / max(1, s1a.rounds));

        // Lever 1b: Hungarian LNS Node-WeakGlobal (K=36, 0.25s)
        auto s1b = bench_hungarian_lns(ctx, base_pi, 1, 36, 1, 0.25);
        std::printf("  [L1b Hung-Node-Weak K=36]   +%7.4f pts | %4d rds (%3d imp) | %.3f ms/rd\n",
                    s1b.delta_pts, s1b.rounds, s1b.improved_rounds, s1b.total_ms / max(1, s1b.rounds));

        // Lever 1c: Hungarian LNS Block L=2 (K=32, 0.25s) & Block L=3 (K=28, 0.25s)
        auto s1c2 = bench_hungarian_lns(ctx, base_pi, 2, 32, 0, 0.25);
        std::printf("  [L1c Hung-Blk-L2    K=32]   +%7.4f pts | %4d rds (%3d imp) | %.3f ms/rd\n",
                    s1c2.delta_pts, s1c2.rounds, s1c2.improved_rounds, s1c2.total_ms / max(1, s1c2.rounds));

        auto s1c3 = bench_hungarian_lns(ctx, base_pi, 3, 28, 0, 0.25);
        std::printf("  [L1d Hung-Blk-L3    K=28]   +%7.4f pts | %4d rds (%3d imp) | %.3f ms/rd\n",
                    s1c3.delta_pts, s1c3.rounds, s1c3.improved_rounds, s1c3.total_ms / max(1, s1c3.rounds));

        // Lever 2a: Directed 3-Opt (Double-Candidate LKH, No Cap, O(1) Lazy Prefix)
        Vi pi2 = base_pi; EvalMetrics m2 = base_m;
        auto s2a = run_directed_3opt(ctx, pi2, m2, ctx.cand_out, ctx.cand_in, 0.50);
        double meps = (s2a.ms > 1e-6) ? (double(s2a.evals) / (s2a.ms * 1000.0)) : 0.0;
        std::printf("  [L2a Directed 3-Opt LKH]    +%7.4f pts | %4d moves (>24: %3d) | %8llu evals in %6.2f ms (%.1f M eval/s)\n",
                    s2a.delta_pts, s2a.moves, s2a.moves_gt24, (unsigned long long)s2a.evals, s2a.ms, meps);

        // Lever 2b: Directed 4-Opt (Double-Bridge) directly on base_pi
        Vi pi2b = base_pi; EvalMetrics m2b = base_m;
        auto s2b = run_directed_4opt(ctx, pi2b, m2b, ctx.cand_out, ctx.cand_in, 0.50);
        std::printf("  [L2b Directed 4-Opt DBr]    +%7.4f pts | %4d moves | %8llu evals in %6.2f ms\n",
                    s2b.delta_pts, s2b.moves, (unsigned long long)s2b.evals, s2b.ms);

        // Lever 3: Bridge 2-hop (Top-8, ~4 MB RAM)
        Vi pi3 = base_pi; EvalMetrics m3 = base_m;
        auto s3 = run_bridge_2hop(ctx, pi3, m3, 80);
        std::printf("  [L3  Bridge 2-hop Top-8]    +%7.4f pts | ins=%3d swp=%3d | pre=%5.1fms scan=%5.1fms RAM=%.2fMB\n",
                    s3.delta_pts, s3.ins_moves, s3.swp_moves, s3.precomp_ms, s3.scan_ms, s3.ram_mb);

        // Combined Synergy Pipeline on top of converged v04_clean (~0.6s total)
        Vi pic = base_pi; EvalMetrics mc = base_m;
        double tc0 = now_sec();
        run_bridge_2hop(ctx, pic, mc, 80);
        double p_after_b = calc_points(d, mc, ctx.Q_sum);
        run_directed_3opt(ctx, pic, mc, ctx.cand_out, ctx.cand_in, 0.25);
        run_directed_4opt(ctx, pic, mc, ctx.cand_out, ctx.cand_in, 0.15);
        double p_after_34 = calc_points(d, mc, ctx.Q_sum);
        Rng rc(0x9999888877776666ULL);
        double lns_ms = 0.0;
        double lns_end = now_sec() + 0.30;
        for (int rd = 0; now_sec() < lns_end; ++rd) {
            double iqg = 1.0 / max(10.0, ctx.Q_sum + double(mc.G_int) * 1e-3);
            int L = (rd % 4 == 2) ? 2 : ((rd % 4 == 3) ? 3 : 1);
            int mode = (rd % 4 == 1) ? 1 : 0;
            int K = (L == 1) ? 36 : ((L == 2) ? 32 : 28);
            Vi sl = select_slots(ctx, pic, L, K, mode, rc, iqg);
            run_hungarian_lns_step(ctx, pic, mc, L, sl, lns_ms);
        }
        run_directed_3opt(ctx, pic, mc, ctx.cand_out, ctx.cand_in, 0.15);
        double p_final = calc_points(d, mc, ctx.Q_sum);
        double combo_ms = (now_sec() - tc0) * 1000.0;
        if (!ctx.verify_valid(pic)) { std::fprintf(stderr, "[ERROR] Combo invalid!\n"); return 2; }
        std::printf("  [COMBO ALL 3 on v04_clean]  +%7.4f pts (%.4f -> %.4f) | stage: Brg %+.4f -> 3/4Opt %+.4f -> Hung+3Opt %+.4f | %.0fms\n",
                    p_final - base_pts, base_pts, p_final,
                    p_after_b - base_pts, p_after_34 - p_after_b, p_final - p_after_34, combo_ms);

        sum_l1a += s1a.delta_pts; sum_l1b += s1b.delta_pts;
        sum_l1c2 += s1c2.delta_pts; sum_l1c3 += s1c3.delta_pts;
        sum_l2_3opt += s2a.delta_pts; sum_l2_4opt += s2b.delta_pts;
        sum_l3 += s3.delta_pts; sum_combo += (p_final - base_pts);
    }

    std::printf("\n==================================================================================================\n");
    std::printf("SUMMARY TOTAL +PTS GAINED DIRECTLY ON TOP OF CONVERGED v04_clean (6 REPRESENTATIVE TESTS)\n");
    std::printf("==================================================================================================\n");
    std::printf("  L1a Hungarian Node-Band (K=36)  : +%7.4f pts (avg +%6.4f/test)\n", sum_l1a, sum_l1a / 6.0);
    std::printf("  L1b Hungarian Node-Weak (K=36)  : +%7.4f pts (avg +%6.4f/test)\n", sum_l1b, sum_l1b / 6.0);
    std::printf("  L1c Hungarian Block L=2 (K=32)  : +%7.4f pts (avg +%6.4f/test)\n", sum_l1c2, sum_l1c2 / 6.0);
    std::printf("  L1d Hungarian Block L=3 (K=28)  : +%7.4f pts (avg +%6.4f/test)\n", sum_l1c3, sum_l1c3 / 6.0);
    std::printf("  L2a Directed 3-Opt LKH (NoCap)  : +%7.4f pts (avg +%6.4f/test)\n", sum_l2_3opt, sum_l2_3opt / 6.0);
    std::printf("  L2b Directed 4-Opt DoubleBridge : +%7.4f pts (avg +%6.4f/test)\n", sum_l2_4opt, sum_l2_4opt / 6.0);
    std::printf("  L3  Bridge 2-hop (Top-8)        : +%7.4f pts (avg +%6.4f/test)\n", sum_l3, sum_l3 / 6.0);
    std::printf("  COMBO ALL 3 ON v04_clean        : +%7.4f pts (avg +%6.4f/test -> ~+%.2f pts projected on 25 tests)\n",
                sum_combo, sum_combo / 6.0, (sum_combo / 6.0) * 25.0);
    return 0;
}
