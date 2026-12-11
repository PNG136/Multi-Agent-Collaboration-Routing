// Exact 100%-Optimal Solver for CF 2291A (N <= 20)
// Method:
//   1. Exact DAG + Interval Domain Propagation
//   2. Exact Backward Min-Cost Bitmask DP (min_rem_cost[mask])
//   3. Exact Backward Linearized Lagrangian DP H[mask][last] optimizing (t, lambda)
//      using ln(Q+G) <= ln(1/t) - 1 + t*(Q+G) and -Cost/B <= (lam-1) - lam*Cost/B
//   4. Exact Forward Layer-by-Layer Pareto Bitmask DP with dual-UB & min-cost pruning
//      (guarantees 100% mathematically proven global optimality on nonlinear F + Cost <= B)
//
// Compile: g++ -O3 -std=c++17 -Wall -Wextra scripts/oracle/exact_solver.cpp -o scripts/oracle/exact_solver.exe
// Usage:   exact_solver.exe --input <in> [--output <sol>] [--timeout 30] [--brutecheck]

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

using i64 = int64_t;
using u32 = uint32_t;
using u64 = uint64_t;

struct Instance {
    int N = 0;
    i64 L0 = 0, B = 0;
    std::vector<double> Q;
    std::vector<i64> O, p_in, p_out;
    std::vector<i64> S_milli, R_milli; // N x N, 0-based
    int M = 0;
    std::vector<std::pair<int, int>> edges; // 0-based
    std::vector<int> l, r; // 0-based nodes, 1-based positions [1..N]
    double Q_sum = 0.0;
    double U = 0.0;
};

static Instance read_instance(const std::string& path) {
    std::ifstream fin(path);
    if (!fin) {
        std::cerr << "ERROR: cannot open " << path << "\n";
        std::exit(2);
    }
    Instance inst;
    fin >> inst.N >> inst.L0 >> inst.B;
    int N = inst.N;
    inst.Q.resize(N);
    inst.O.resize(N);
    inst.p_in.resize(N);
    inst.p_out.resize(N);
    for (int i = 0; i < N; ++i) {
        fin >> inst.Q[i] >> inst.O[i] >> inst.p_in[i] >> inst.p_out[i];
        inst.Q_sum += inst.Q[i];
    }
    inst.U = inst.Q_sum + 100.0 * double(N - 1);
    inst.S_milli.assign(N * N, 0);
    inst.R_milli.assign(N * N, 0);
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            double v; fin >> v;
            inst.S_milli[i * N + j] = std::llround(v * 1000.0);
        }
    }
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            double v; fin >> v;
            inst.R_milli[i * N + j] = std::llround(v * 1000.0);
        }
    }
    fin >> inst.M;
    inst.edges.resize(inst.M);
    for (int k = 0; k < inst.M; ++k) {
        int u, v; fin >> u >> v;
        inst.edges[k] = {u - 1, v - 1};
    }
    inst.l.resize(N);
    inst.r.resize(N);
    for (int i = 0; i < N; ++i) fin >> inst.l[i] >> inst.r[i];
    return inst;
}

struct EvalResult {
    bool valid = false;
    i64 cost = 0;
    i64 G_milli = 0;
    i64 E_milli = 0;
    double F = -1e100;
    double points = 0.0;
};

static EvalResult evaluate_perm(const Instance& inst, const std::vector<int>& pi) {
    int N = inst.N;
    EvalResult res;
    if (int(pi.size()) != N) return res;
    std::vector<int> pos(N, 0);
    for (int k = 0; k < N; ++k) {
        int u = pi[k];
        if (u < 0 || u >= N || pos[u] != 0) return res;
        int p = k + 1;
        if (p < inst.l[u] || p > inst.r[u]) return res;
        pos[u] = p;
    }
    for (const auto& e : inst.edges) {
        if (!(pos[e.first] < pos[e.second])) return res;
    }
    __int128 c128 = 0;
    i64 T = inst.L0;
    for (int k = 0; k < N; ++k) {
        int u = pi[k];
        c128 += static_cast<__int128>(inst.p_in[u]) * T + static_cast<__int128>(inst.p_out[u]) * inst.O[u];
        T += inst.O[u];
    }
    if (c128 > static_cast<__int128>(inst.B)) return res;
    res.cost = static_cast<i64>(c128);
    i64 Gm = 0, Em = 0;
    for (int k = 0; k + 1 < N; ++k) {
        int idx = pi[k] * N + pi[k + 1];
        Gm += inst.S_milli[idx];
        Em += inst.R_milli[idx];
    }
    res.G_milli = Gm;
    res.E_milli = Em;
    double qg = inst.Q_sum + double(Gm) * 1e-3;
    res.F = std::log(std::max(1e-12, qg)) - double(res.cost) / double(inst.B) - 0.002 * double(Em) * 1e-3;
    double qual = (inst.U > 0.0) ? (qg / inst.U) : 1.0;
    res.points = 100.0 * qual * std::exp(-double(res.cost) / double(inst.B)) * std::exp(-0.002 * double(Em) * 1e-3);
    res.valid = true;
    return res;
}

struct ExactSolver {
    const Instance& inst;
    int N = 0;
    int full = 0;
    double inv_B = 0.0;
    std::vector<int> L, R;
    std::vector<u32> anc, desc;
    std::vector<i64> T_mask;
    std::vector<int> popc;
    std::vector<uint8_t> closed_mask;
    std::vector<std::vector<int>> masks_by_k;
    std::vector<i64> min_rem_cost;

    static constexpr i64 INF_COST = (1LL << 62);
    static constexpr double NEG_INF = -1e100;

    std::vector<int> best_pi;
    EvalResult best_eval;

    explicit ExactSolver(const Instance& in) : inst(in), N(in.N), full((1 << in.N) - 1), inv_B(1.0 / double(in.B)) {
        anc.assign(N, 0);
        desc.assign(N, 0);
        std::vector<std::vector<int>> adj(N);
        std::vector<int> indeg(N, 0);
        for (const auto& e : inst.edges) {
            adj[e.first].push_back(e.second);
            ++indeg[e.second];
        }
        std::vector<int> topo;
        for (int i = 0; i < N; ++i) if (indeg[i] == 0) topo.push_back(i);
        for (size_t h = 0; h < topo.size(); ++h) {
            int u = topo[h];
            for (int v : adj[u]) if (--indeg[v] == 0) topo.push_back(v);
        }
        for (int u : topo) {
            for (int v : adj[u]) {
                anc[v] |= (1U << u) | anc[u];
            }
        }
        for (int i = N - 1; i >= 0; --i) {
            int u = topo[i];
            for (int v : adj[u]) {
                desc[u] |= (1U << v) | desc[v];
            }
        }
        L = inst.l;
        R = inst.r;
        for (int i = 0; i < N; ++i) {
            L[i] = std::max(L[i], __builtin_popcount(anc[i]) + 1);
            R[i] = std::min(R[i], N - __builtin_popcount(desc[i]));
        }
        bool ch = true;
        for (int it = 0; ch && it < N + 5; ++it) {
            ch = false;
            for (int u : topo) for (int v : adj[u]) if (L[u] + 1 > L[v]) { L[v] = L[u] + 1; ch = true; }
            for (int i = N - 1; i >= 0; --i) {
                int u = topo[i];
                for (int v : adj[u]) if (R[v] - 1 < R[u]) { R[u] = R[v] - 1; ch = true; }
            }
            // Prefix Hall
            std::vector<int> cnt(N + 2, 0);
            for (int i = 0; i < N; ++i) ++cnt[std::clamp(R[i], 1, N)];
            for (int p = 1, c = 0; p < N; ++p) {
                c += cnt[p];
                if (c == p) for (int y = 0; y < N; ++y) if (R[y] > p && L[y] <= p) { L[y] = p + 1; ch = true; }
            }
            std::fill(cnt.begin(), cnt.end(), 0);
            for (int i = 0; i < N; ++i) ++cnt[std::clamp(L[i], 1, N)];
            for (int p = N, c = 0; p > 1; --p) {
                c += cnt[p];
                if (c == N - p + 1) for (int y = 0; y < N; ++y) if (L[y] < p && R[y] >= p) { R[y] = p - 1; ch = true; }
            }
        }

        int S = 1 << N;
        T_mask.assign(S, inst.L0);
        popc.assign(S, 0);
        closed_mask.assign(S, 0);
        masks_by_k.assign(N + 1, {});
        std::vector<u32> anc_union(S, 0);
        closed_mask[0] = 1;
        masks_by_k[0].push_back(0);
        for (int m = 1; m < S; ++m) {
            int b = __builtin_ctz(unsigned(m));
            int pm = m ^ (1 << b);
            T_mask[m] = T_mask[pm] + inst.O[b];
            popc[m] = popc[pm] + 1;
            anc_union[m] = anc_union[pm] | anc[b];
            if ((anc_union[m] & u32(m)) == anc_union[m]) {
                closed_mask[m] = 1;
                masks_by_k[popc[m]].push_back(m);
            }
        }
    }

    inline void try_update_incumbent(const std::vector<int>& pi) {
        EvalResult ev = evaluate_perm(inst, pi);
        if (ev.valid && (!best_eval.valid || ev.F > best_eval.F)) {
            best_eval = ev;
            best_pi = pi;
        }
    }

    void compute_min_rem_cost() {
        int S = 1 << N;
        min_rem_cost.assign(S, INF_COST);
        std::vector<int> next_u(S, -1);
        min_rem_cost[full] = 0;
        for (int k = N - 1; k >= 0; --k) {
            int pos = k + 1;
            for (int m : masks_by_k[k]) {
                i64 best = INF_COST;
                int bu = -1;
                i64 Tm = T_mask[m];
                u32 rem = u32(full ^ m);
                while (rem) {
                    int u = __builtin_ctz(rem); rem ^= (1U << u);
                    if ((anc[u] & u32(m)) != anc[u]) continue;
                    if (pos < L[u] || pos > R[u]) continue;
                    int nm = m | (1 << u);
                    if (min_rem_cost[nm] >= INF_COST) continue;
                    i64 sc = inst.p_in[u] * Tm + inst.p_out[u] * inst.O[u];
                    i64 tot = sc + min_rem_cost[nm];
                    if (tot < best) { best = tot; bu = u; }
                }
                min_rem_cost[m] = best;
                next_u[m] = bu;
            }
        }
        if (min_rem_cost[0] <= inst.B) {
            std::vector<int> pi;
            pi.reserve(N);
            int m = 0;
            while (m != full) {
                int u = next_u[m];
                if (u < 0) break;
                pi.push_back(u);
                m |= (1 << u);
            }
            if (int(pi.size()) == N) try_update_incumbent(pi);
        }
    }

    struct BackDPResult {
        double t = 0.0;
        double lam = 1.0;
        double const_term = 0.0;
        double ub_root = 1e100;
        std::vector<double> H; // size (1<<N)*N
        std::vector<int> pi_star;
        i64 pi_cost = 0;
    };

    BackDPResult solve_back_dp(double t, double lam) {
        BackDPResult res;
        res.t = t;
        res.lam = lam;
        res.const_term = std::log(1.0 / t) - 1.0 + t * inst.Q_sum + (lam - 1.0);
        int S = 1 << N;
        res.H.assign(size_t(S) * size_t(N), NEG_INF);
        std::vector<int8_t> arg(size_t(S) * size_t(N), -1);

        // Precompute edge weight matrix: t * S - 0.002 * R
        std::vector<double> ew(N * N, 0.0);
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                ew[i * N + j] = t * (double(inst.S_milli[i * N + j]) * 1e-3)
                              - 0.002 * (double(inst.R_milli[i * N + j]) * 1e-3);
            }
        }
        double lam_invB = lam * inv_B;

        for (int last = 0; last < N; ++last) res.H[size_t(full) * N + last] = 0.0;

        for (int k = N - 1; k >= 1; --k) {
            int pos = k + 1;
            for (int m : masks_by_k[k]) {
                if (min_rem_cost[m] >= INF_COST) continue;
                i64 Tm = T_mask[m];
                // Gather valid next nodes u for this mask
                int nexts[20], nn = 0;
                double base_val[20];
                u32 rem = u32(full ^ m);
                while (rem) {
                    int u = __builtin_ctz(rem); rem ^= (1U << u);
                    if ((anc[u] & u32(m)) != anc[u]) continue;
                    if (pos < L[u] || pos > R[u]) continue;
                    int nm = m | (1 << u);
                    double hn = res.H[size_t(nm) * N + u];
                    if (hn <= -1e90) continue;
                    i64 sc = inst.p_in[u] * Tm + inst.p_out[u] * inst.O[u];
                    nexts[nn] = u;
                    base_val[nn] = hn - double(sc) * lam_invB;
                    ++nn;
                }
                if (nn == 0) continue;
                double* Hrow = &res.H[size_t(m) * N];
                int8_t* Arow = &arg[size_t(m) * N];
                u32 mm = u32(m);
                while (mm) {
                    int last = __builtin_ctz(mm); mm ^= (1U << last);
                    // Only last that could legally be placed at position k
                    if (k < L[last] || k > R[last]) continue;
                    const double* ew_row = &ew[last * N];
                    double bv = NEG_INF;
                    int8_t bu = -1;
                    for (int idx = 0; idx < nn; ++idx) {
                        int u = nexts[idx];
                        double v = ew_row[u] + base_val[idx];
                        if (v > bv) { bv = v; bu = int8_t(u); }
                    }
                    Hrow[last] = bv;
                    Arow[last] = bu;
                }
            }
        }

        // Root k = 0
        double best0 = NEG_INF;
        int first_u = -1;
        i64 T0 = T_mask[0];
        for (int u = 0; u < N; ++u) {
            if (anc[u] != 0 || 1 < L[u] || 1 > R[u]) continue;
            int nm = 1 << u;
            double hn = res.H[size_t(nm) * N + u];
            if (hn <= -1e90) continue;
            i64 sc = inst.p_in[u] * T0 + inst.p_out[u] * inst.O[u];
            double v = hn - double(sc) * lam_invB;
            if (v > best0) { best0 = v; first_u = u; }
        }
        res.ub_root = res.const_term + best0;
        if (first_u >= 0) {
            res.pi_star.clear();
            res.pi_star.reserve(N);
            int m = 1 << first_u;
            int last = first_u;
            res.pi_star.push_back(first_u);
            while (m != full) {
                int nu = arg[size_t(m) * N + last];
                if (nu < 0) break;
                res.pi_star.push_back(nu);
                m |= (1 << nu);
                last = nu;
            }
            if (int(res.pi_star.size()) == N) {
                i64 c = 0, Tc = inst.L0;
                for (int u : res.pi_star) { c += inst.p_in[u] * Tc + inst.p_out[u] * inst.O[u]; Tc += inst.O[u]; }
                res.pi_cost = c;
                if (c <= inst.B) try_update_incumbent(res.pi_star);
            }
        }
        return res;
    }

    struct SolveReport {
        bool proven_optimal = false;
        double dual_ub_F = 1e100;
        double dual_ub_points = 100.0;
        double elapsed_sec = 0.0;
        u64 states_explored = 0;
        u64 states_pruned = 0;
        int max_layer_states = 0;
    };

    SolveReport solve(double timeout_sec) {
        auto t_start = std::chrono::steady_clock::now();
        auto elap = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count(); };

        SolveReport rep;
        if (N == 1) {
            best_pi = {0};
            best_eval = evaluate_perm(inst, best_pi);
            rep.proven_optimal = true;
            rep.dual_ub_F = best_eval.F;
            rep.dual_ub_points = best_eval.points;
            rep.elapsed_sec = elap();
            return rep;
        }

        compute_min_rem_cost();
        if (!best_eval.valid) {
            std::cerr << "ERROR: no valid permutation found by min_rem_cost!\n";
            std::exit(3);
        }

        auto calc_t = [&]() {
            double qg = inst.Q_sum + double(best_eval.G_milli) * 1e-3;
            return 1.0 / std::max(1e-6, qg);
        };

        // 1. Solve at lambda = 1.0 (unconstrained budget relaxation)
        BackDPResult dp_lam1 = solve_back_dp(calc_t(), 1.0);
        // If incumbent improved, refine t once
        double t_ref = calc_t();
        if (std::abs(t_ref - dp_lam1.t) / dp_lam1.t > 1e-5) {
            BackDPResult dp2 = solve_back_dp(t_ref, 1.0);
            if (dp2.ub_root < dp_lam1.ub_root) dp_lam1 = std::move(dp2);
        }

        BackDPResult dp_best = dp_lam1;
        // 2. If lambda=1 solution exceeds budget B, optimize lambda >= 1 via bracketing + golden section
        if (dp_lam1.pi_cost > inst.B && dp_best.ub_root > best_eval.F + 1e-11) {
            double lo = 1.0, hi = 2.0;
            while (hi <= 2048.0 && elap() < timeout_sec * 0.35) {
                BackDPResult cand = solve_back_dp(calc_t(), hi);
                if (cand.ub_root < dp_best.ub_root) dp_best = cand;
                if (cand.pi_cost <= inst.B) break;
                lo = hi;
                hi *= 2.0;
            }
            // Golden section search on [max(1.0, lo*0.5), hi*1.5]
            double a = std::max(1.0, lo * 0.5), b = hi * 1.5;
            const double phi = (std::sqrt(5.0) - 1.0) * 0.5;
            double c = b - phi * (b - a), d = a + phi * (b - a);
            BackDPResult fc = solve_back_dp(calc_t(), c);
            BackDPResult fd = solve_back_dp(calc_t(), d);
            if (fc.ub_root < dp_best.ub_root) dp_best = fc;
            if (fd.ub_root < dp_best.ub_root) dp_best = fd;
            for (int it = 0; it < 10 && elap() < timeout_sec * 0.40; ++it) {
                if (fc.ub_root <= fd.ub_root) {
                    b = d; d = c; fd = std::move(fc);
                    c = b - phi * (b - a);
                    fc = solve_back_dp(calc_t(), c);
                    if (fc.ub_root < dp_best.ub_root) dp_best = fc;
                } else {
                    a = c; c = d; fc = std::move(fd);
                    d = a + phi * (b - a);
                    fd = solve_back_dp(calc_t(), d);
                    if (fd.ub_root < dp_best.ub_root) dp_best = fd;
                }
            }
            // One final refinement of t at best lambda
            double t_fin = calc_t();
            if (std::abs(t_fin - dp_best.t) / dp_best.t > 1e-6) {
                BackDPResult cand = solve_back_dp(t_fin, dp_best.lam);
                if (cand.ub_root < dp_best.ub_root) dp_best = std::move(cand);
            }
        }

        rep.dual_ub_F = std::min(dp_lam1.ub_root, dp_best.ub_root);
        rep.dual_ub_points = (inst.U > 0.0) ? (100.0 / inst.U * std::exp(rep.dual_ub_F)) : (100.0 * std::exp(rep.dual_ub_F));

        if (rep.dual_ub_F <= best_eval.F + 1e-11) {
            rep.proven_optimal = true;
            rep.elapsed_sec = elap();
            return rep;
        }

        // 3. Exact Forward Layer-by-Layer Pareto Bitmask DP with Exact Dual UB & Min-Cost Pruning
        struct FState {
            i64 cost;
            i64 G_milli;
            i64 E_milli;
            double pen; // cost/B + 0.002 * E
            int prev_idx;
        };

        // Store per-layer state pool for path reconstruction
        // Each layer k has buckets indexed by (mask, last) -> vector<FState>
        // To keep memory clean, flatten active states per layer into vector<NodeRec>
        struct NodeRec {
            int mask;
            int8_t last;
            i64 cost;
            i64 G_milli;
            i64 E_milli;
            double pen;
            int prev_rec;
        };

        std::vector<std::vector<NodeRec>> layers(N + 1);
        const double PRUNE_EPS = 1e-10; // conservative: never prune anything within 1e-10 of best_F
        const double t_b = dp_best.t, lam_b = dp_best.lam, c_b = dp_best.const_term;
        const double t_1 = dp_lam1.t, c_1 = dp_lam1.const_term;
        const bool has_two_duals = (std::abs(lam_b - 1.0) > 1e-9);

        // Layer 1
        for (int u = 0; u < N; ++u) {
            if (anc[u] != 0 || 1 < L[u] || 1 > R[u]) continue;
            int nm = 1 << u;
            if (min_rem_cost[nm] >= INF_COST) continue;
            i64 sc = inst.p_in[u] * inst.L0 + inst.p_out[u] * inst.O[u];
            if (sc + min_rem_cost[nm] > inst.B) { ++rep.states_pruned; continue; }
            double hb = dp_best.H[size_t(nm) * N + u];
            if (hb <= -1e90) continue;
            double ub_b = c_b - lam_b * (double(sc) * inv_B) + hb;
            if (ub_b < best_eval.F - PRUNE_EPS) { ++rep.states_pruned; continue; }
            if (has_two_duals) {
                double h1 = dp_lam1.H[size_t(nm) * N + u];
                if (h1 <= -1e90) continue;
                double ub_1 = c_1 - (double(sc) * inv_B) + h1;
                if (ub_1 < best_eval.F - PRUNE_EPS) { ++rep.states_pruned; continue; }
            }
            layers[1].push_back({nm, int8_t(u), sc, 0, 0, double(sc) * inv_B, -1});
        }
        rep.states_explored += layers[1].size();
        rep.max_layer_states = std::max<int>(rep.max_layer_states, int(layers[1].size()));

        bool timed_out = false;
        std::vector<NodeRec> cand_next;
        for (int k = 1; k < N; ++k) {
            if (elap() >= timeout_sec) { timed_out = true; break; }
            int pos = k + 1;
            const auto& cur_layer = layers[k];
            if (cur_layer.empty()) break;
            cand_next.clear();
            cand_next.reserve(cur_layer.size() * 4);

            for (int idx = 0; idx < int(cur_layer.size()); ++idx) {
                if ((idx & 4095) == 0 && elap() >= timeout_sec) { timed_out = true; break; }
                const NodeRec& st = cur_layer[idx];
                int m = st.mask;
                int last = st.last;
                i64 Tm = T_mask[m];
                u32 rem = u32(full ^ m);
                while (rem) {
                    int u = __builtin_ctz(rem); rem ^= (1U << u);
                    if ((anc[u] & u32(m)) != anc[u]) continue;
                    if (pos < L[u] || pos > R[u]) continue;
                    int nm = m | (1 << u);
                    if (min_rem_cost[nm] >= INF_COST) continue;
                    i64 ncost = st.cost + inst.p_in[u] * Tm + inst.p_out[u] * inst.O[u];
                    if (ncost + min_rem_cost[nm] > inst.B) { ++rep.states_pruned; continue; }
                    int eidx = last * N + u;
                    i64 nG = st.G_milli + inst.S_milli[eidx];
                    i64 nE = st.E_milli + inst.R_milli[eidx];
                    double hb = dp_best.H[size_t(nm) * N + u];
                    if (hb <= -1e90) { ++rep.states_pruned; continue; }
                    double ub_b = c_b + t_b * (double(nG) * 1e-3) - lam_b * (double(ncost) * inv_B) - 2e-6 * double(nE) + hb;
                    if (ub_b < best_eval.F - PRUNE_EPS) { ++rep.states_pruned; continue; }
                    if (has_two_duals) {
                        double h1 = dp_lam1.H[size_t(nm) * N + u];
                        if (h1 <= -1e90) { ++rep.states_pruned; continue; }
                        double ub_1 = c_1 + t_1 * (double(nG) * 1e-3) - (double(ncost) * inv_B) - 2e-6 * double(nE) + h1;
                        if (ub_1 < best_eval.F - PRUNE_EPS) { ++rep.states_pruned; continue; }
                    }
                    double npen = double(ncost) * inv_B + 2e-6 * double(nE);
                    cand_next.push_back({nm, int8_t(u), ncost, nG, nE, npen, idx});
                }
            }
            if (timed_out) break;

            // Group by (mask, last) and apply exact 3D Pareto dominance filtering:
            // A dominates B iff A.cost <= B.cost && A.G_milli >= B.G_milli && A.pen <= B.pen - 1e-14 (or exact duplicate)
            std::sort(cand_next.begin(), cand_next.end(), [](const NodeRec& a, const NodeRec& b) {
                if (a.mask != b.mask) return a.mask < b.mask;
                if (a.last != b.last) return a.last < b.last;
                if (a.cost != b.cost) return a.cost < b.cost;
                if (a.G_milli != b.G_milli) return a.G_milli > b.G_milli;
                return a.pen < b.pen;
            });

            auto& next_layer = layers[k + 1];
            next_layer.reserve(cand_next.size());
            size_t i = 0, sz = cand_next.size();
            while (i < sz) {
                size_t j = i + 1;
                while (j < sz && cand_next[j].mask == cand_next[i].mask && cand_next[j].last == cand_next[i].last) ++j;
                // Keep non-dominated subset within [i, j)
                size_t kept_start = next_layer.size();
                for (size_t p = i; p < j; ++p) {
                    const NodeRec& cur = cand_next[p];
                    bool dominated = false;
                    // Every previous kept item in this group already has prev.cost <= cur.cost
                    for (size_t q = kept_start; q < next_layer.size(); ++q) {
                        const NodeRec& prev = next_layer[q];
                        if (prev.G_milli >= cur.G_milli) {
                            if ((prev.cost == cur.cost && prev.G_milli == cur.G_milli && prev.E_milli == cur.E_milli) ||
                                (prev.pen <= cur.pen - 1e-13) ||
                                (prev.E_milli <= cur.E_milli)) {
                                dominated = true;
                                break;
                            }
                        }
                    }
                    if (!dominated) {
                        next_layer.push_back(cur);
                    } else {
                        ++rep.states_pruned;
                    }
                }
                i = j;
            }
            rep.states_explored += next_layer.size();
            rep.max_layer_states = std::max<int>(rep.max_layer_states, int(next_layer.size()));
        }

        if (!timed_out) {
            // Check all surviving terminal states at layer N
            int best_term = -1;
            double best_term_F = best_eval.F;
            for (int idx = 0; idx < int(layers[N].size()); ++idx) {
                const NodeRec& st = layers[N][idx];
                if (st.cost > inst.B) continue;
                double qg = inst.Q_sum + double(st.G_milli) * 1e-3;
                double F = std::log(std::max(1e-12, qg)) - double(st.cost) * inv_B - 2e-6 * double(st.E_milli);
                if (F > best_term_F) {
                    best_term_F = F;
                    best_term = idx;
                }
            }
            if (best_term >= 0) {
                std::vector<int> pi(N);
                int cur = best_term;
                for (int k = N; k >= 1; --k) {
                    pi[k - 1] = layers[k][cur].last;
                    cur = layers[k][cur].prev_rec;
                }
                try_update_incumbent(pi);
            }
            rep.proven_optimal = true;
        }
        rep.elapsed_sec = elap();
        return rep;
    }
};

// Optional N! brute-force checker for tiny instances (N <= 10)
static EvalResult brute_force_exact(const Instance& inst) {
    int N = inst.N;
    std::vector<int> p(N);
    for (int i = 0; i < N; ++i) p[i] = i;
    EvalResult best;
    do {
        EvalResult ev = evaluate_perm(inst, p);
        if (ev.valid && (!best.valid || ev.F > best.F)) best = ev;
    } while (std::next_permutation(p.begin(), p.end()));
    return best;
}

int main(int argc, char** argv) {
    std::string in_path, out_path;
    double timeout_sec = 30.0;
    bool brute_check = false;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--input" && i + 1 < argc) in_path = argv[++i];
        else if (a == "--output" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--timeout" && i + 1 < argc) timeout_sec = std::stod(argv[++i]);
        else if (a == "--brutecheck") brute_check = true;
    }
    if (in_path.empty()) {
        std::cerr << "Usage: exact_solver --input <in> [--output <sol>] [--timeout 30] [--brutecheck]\n";
        return 2;
    }

    Instance inst = read_instance(in_path);
    if (inst.N > 20) {
        std::cerr << "ERROR: exact_solver supports N <= 20, got N=" << inst.N << "\n";
        return 2;
    }

    ExactSolver solver(inst);
    auto rep = solver.solve(timeout_sec);

    if (brute_check && inst.N <= 10) {
        EvalResult bf = brute_force_exact(inst);
        if (!bf.valid || std::abs(bf.points - solver.best_eval.points) > 1e-8) {
            std::cerr << "BRUTECHECK MISMATCH! Exact=" << std::setprecision(10) << solver.best_eval.points
                      << " vs Brute=" << bf.points << "\n";
            return 4;
        }
    }

    if (!out_path.empty()) {
        std::ofstream fout(out_path);
        for (int i = 0; i < inst.N; ++i) {
            if (i) fout << ' ';
            fout << (solver.best_pi[i] + 1);
        }
        fout << '\n';
    }

    // Print JSON result line to stdout
    std::cout << std::fixed << std::setprecision(10)
              << "{"
              << "\"status\":\"" << (rep.proven_optimal ? "PROVEN_OPTIMAL" : "TIMEOUT") << "\","
              << "\"N\":" << inst.N << ","
              << "\"M\":" << inst.M << ","
              << "\"points\":" << solver.best_eval.points << ","
              << "\"F\":" << solver.best_eval.F << ","
              << "\"Q\":" << inst.Q_sum << ","
              << "\"G\":" << (double(solver.best_eval.G_milli) * 1e-3) << ","
              << "\"cost\":" << solver.best_eval.cost << ","
              << "\"B\":" << inst.B << ","
              << "\"E\":" << (double(solver.best_eval.E_milli) * 1e-3) << ","
              << "\"dual_ub_points\":" << rep.dual_ub_points << ","
              << "\"elapsed_sec\":" << std::setprecision(6) << rep.elapsed_sec << ","
              << "\"states_explored\":" << rep.states_explored << ","
              << "\"states_pruned\":" << rep.states_pruned << ","
              << "\"max_layer_states\":" << rep.max_layer_states << ","
              << "\"pi\":[";
    for (int i = 0; i < inst.N; ++i) {
        if (i) std::cout << ",";
        std::cout << (solver.best_pi[i] + 1);
    }
    std::cout << "]}\n";
    return rep.proven_optimal ? 0 : 1;
}
