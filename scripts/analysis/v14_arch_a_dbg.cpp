#include <algorithm>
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

static double calc_points(const ProblemData& d, const Ctx& ctx, const EvalMetrics& m) {
    double U = ctx.Q_sum + 100.0 * double(d.N - 1);
    double qual = (U > 0.0) ? ((ctx.Q_sum + double(m.G_int) * 1e-3) / U) : 1.0;
    return 100.0 * qual * std::exp(-double(m.cost) * ctx.inv_B) * std::exp(-double(m.E_int) * 2e-6);
}

// Fast O(K^3) Hungarian minimizing K x K matrix C (0-indexed row*K + col).
// Returns assignment col_of_row[0..K-1].
static std::vector<int> hungarian_min(int K, const std::vector<double>& C) {
    const double INF = 1e100;
    std::vector<double> u(K + 1, 0.0), v(K + 1, 0.0), minv(K + 1, 0.0);
    std::vector<int> p(K + 1, 0), way(K + 1, 0);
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
            for (int j = 1; j <= K; ++j) {
                if (!used[j]) {
                    double cur = rp[j - 1] - ui0 - v[j];
                    if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
                    if (minv[j] < delta) { delta = minv[j]; j1 = j; }
                }
            }
            if (j1 == 0) break;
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

    std::vector<int> col_of_row(K, -1);
    for (int j = 1; j <= K; ++j) {
        if (p[j] >= 1 && p[j] <= K) col_of_row[p[j] - 1] = j - 1;
    }
    return col_of_row;
}

static void analyze_cycles(const std::vector<int>& perm, int& n_moved, int& max_cyc, int& n_cyc) {
    int K = int(perm.size());
    std::vector<uint8_t> vis(K, 0);
    n_moved = 0; max_cyc = 0; n_cyc = 0;
    for (int i = 0; i < K; ++i) {
        if (vis[i] || perm[i] == i) { vis[i] = 1; continue; }
        int c = 0, x = i;
        while (!vis[x]) { vis[x] = 1; x = perm[x]; ++c; }
        n_moved += c;
        max_cyc = std::max(max_cyc, c);
        ++n_cyc;
    }
}

struct Stats {
    int iters = 0;
    int hun_calls = 0;
    int jumps = 0;
    int jumps_direct = 0;
    int jumps_repaired = 0;
    int max_cyc_seen = 0;
    int sum_moved = 0;
    int sum_max_cyc = 0;
    double sum_iter_ms = 0.0;
    double pts_05 = 0.0;
    double pts_20 = 0.0;
    double pts_init = 0.0;
};

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: v14_arch_a <instance.in> <start_tour.out> <mode:single|pair|both> [time_sec=2.0]\n";
        return 1;
    }
    const char* inst_path = argv[1];
    const char* tour_path = argv[2];
    std::string mode = argv[3];
    double time_lim = (argc >= 5) ? std::stod(argv[4]) : 2.0;

    if (!std::freopen(inst_path, "rb", stdin)) {
        std::cerr << "Cannot open instance\n"; return 2;
    }
    ProblemData data = read_input();
    Ctx ctx(data);
    ctx.preprocess();

    Vi pi(data.N + 2, 0);
    {
        std::ifstream ft(tour_path);
        for (int k = 1; k <= data.N; ++k) ft >> pi[k];
    }
    if (!ctx.verify_valid(pi)) {
        std::cerr << "Start tour invalid!\n"; return 3;
    }

    EvalMetrics cur = ctx.eval_ex(pi);
    const int N = data.N;
    const i64 B = data.B;
    const u32* sr = ctx.SR.data();
    const int st = ctx.st;

    Stats stats;
    stats.pts_init = calc_points(data, ctx, cur);
    stats.pts_05 = stats.pts_init;
    bool rec_05 = false;

    Rng rng(0x14A2026CAFEULL);
    const double lambdas[5] = {0.85, 1.00, 1.15, 1.40, 2.00};

    // Auxiliary arrays
    std::vector<i64> T_cur(N + 2, 0), P_suf(N + 3, 0);
    auto rebuild_TP = [&]() {
        i64 t = data.L0;
        for (int k = 1; k <= N; ++k) { T_cur[k] = t; t += ctx.O_[pi[k]]; }
        P_suf[N + 1] = 0; P_suf[N + 2] = 0;
        for (int k = N; k >= 1; --k) P_suf[k] = P_suf[k + 1] + ctx.Pi_[pi[k]];
    };
    rebuild_TP();

    auto t_start = std::chrono::steady_clock::now();
    auto elapsed = [&]() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    };

    // Single Independent-Slot LNS step
    auto run_single_slot = [&](int strat, int target_K) {
        auto ts0 = std::chrono::steady_clock::now();
        Vi cand_pos;
        cand_pos.reserve(N);

        if (strat == 0) {
            // Odd or Even parity
            int par = int(rng.u(2));
            for (int p = 1 + par; p <= N; p += 2) cand_pos.push_back(p);
            if (target_K < int(cand_pos.size())) {
                for (int i = int(cand_pos.size()) - 1; i > 0; --i) std::swap(cand_pos[i], cand_pos[rng.u(u32(i + 1))]);
            }
        } else if (strat == 1) {
            // Random
            for (int p = 1; p <= N; ++p) cand_pos.push_back(p);
            for (int i = N - 1; i > 0; --i) std::swap(cand_pos[i], cand_pos[rng.u(u32(i + 1))]);
        } else if (strat == 2) {
            // Weak-edge clustered
            double iqg = 1.0 / std::max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
            std::vector<std::pair<double, int>> ews;
            ews.reserve(N - 1);
            for (int k = 1; k < N; ++k) ews.push_back({ctx.ew(pi[k], pi[k + 1], iqg), k});
            std::sort(ews.begin(), ews.end());
            std::vector<uint8_t> seen(N + 2, 0);
            int nw = std::min<int>(int(ews.size()), std::max(15, target_K / 2));
            // Shuffle top weak edges slightly
            int pool = std::min<int>(int(ews.size()), nw * 2);
            for (int i = 0; i < pool; ++i) {
                int k = ews[rng.u(u32(pool))].second;
                for (int d = -2; d <= 3; ++d) {
                    int p = k + d;
                    if (p >= 1 && p <= N && !seen[p]) { seen[p] = 1; cand_pos.push_back(p); }
                }
            }
            for (int p = 1; p <= N; ++p) if (!seen[p]) cand_pos.push_back(p);
        } else {
            // Same-O_u (or Same-p_in_u) band -> minimizes 2nd-order cross-term!
            int pivot = pi[rng.rng(1, N)];
            bool by_O = (rng.u(3) != 0);
            i64 pv = by_O ? ctx.O_[pivot] : ctx.Pi_[pivot];
            std::vector<std::pair<double, int>> ord;
            ord.reserve(N);
            for (int p = 1; p <= N; ++p) {
                i64 val = by_O ? ctx.O_[pi[p]] : ctx.Pi_[pi[p]];
                double dist = std::abs(double(val - pv)) * (0.85 + 0.30 * rng.dbl());
                ord.push_back({dist, p});
            }
            std::sort(ord.begin(), ord.end());
            for (auto& pr : ord) cand_pos.push_back(pr.second);
        }

        // Greedily build non-adjacent DAG antichain of size <= target_K
        Vi slots;
        slots.reserve(target_K);
        std::vector<uint8_t> used_pos(N + 2, 0);
        Bs blocked;
        for (int p : cand_pos) {
            if (int(slots.size()) >= target_K) break;
            if (used_pos[p] || used_pos[p - 1] || used_pos[p + 1]) continue;
            int u = pi[p];
            if (ctx.L[u] == ctx.Rb[u]) continue; // fixed agent cannot move
            if (ctx.has_dag && blocked.test(u)) continue;
            slots.push_back(p);
            used_pos[p] = 1;
            if (ctx.has_dag) {
                blocked.set(u);
                blocked |= ctx.anc[u];
                blocked |= ctx.desc[u];
            }
        }

        int K = int(slots.size());
        if (K < 4) return;
        std::sort(slots.begin(), slots.end());

        Vi agents(K);
        for (int i = 0; i < K; ++i) agents[i] = pi[slots[i]];

        // Compute exact [Leff, Reff] against FIXED nodes
        Vi Leff(K), Reff(K);
        for (int i = 0; i < K; ++i) {
            int u = agents[i];
            int le = ctx.L[u], re = ctx.Rb[u];
            if (ctx.has_dag) {
                const auto& au = ctx.anc[u];
                const auto& du = ctx.desc[u];
                for (int t = 1; t <= N; ++t) {
                    if (used_pos[t]) continue;
                    int w = pi[t];
                    if (au.test(w)) le = std::max(le, t + 1);
                    if (du.test(w)) re = std::min(re, t - 1);
                }
            }
            Leff[i] = le;
            Reff[i] = re;
        }

        // Precompute W_edge[i][j] and C_lin[i][j] over FULL S, R matrix (zero candidate blindness!)
        double iqg = 1.0 / std::max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
        std::vector<double> Wed(K * K, 0.0), Clin(K * K, 0.0);
        std::vector<uint8_t> okm(K * K, 0);
        double max_abs = 1.0;

        for (int i = 0; i < K; ++i) {
            int u = agents[i];
            i64 Ou = ctx.O_[u], Pu = ctx.Pi_[u];
            int le = Leff[i], re = Reff[i];
            for (int j = 0; j < K; ++j) {
                int p = slots[j];
                if (p < le || p > re) continue;
                okm[i * K + j] = 1;
                int ln = pi[p - 1], rn = pi[p + 1];
                u32 pk1 = (p > 1) ? sr[ln * st + u] : 0U;
                u32 pk2 = (p < N) ? sr[u * st + rn] : 0U;
                double w = double((pk1 >> 10U) + (pk2 >> 10U)) * (1e-3 * iqg)
                         - double((pk1 & 1023U) + (pk2 & 1023U)) * 2e-6;
                // First-order cost term: p_in[u] * T_cur[p] + O[u] * P_suf[p + 1]
                double cl = double(Pu * T_cur[p] + Ou * P_suf[p + 1]) * ctx.inv_B;
                Wed[i * K + j] = w;
                Clin[i * K + j] = cl;
                max_abs = std::max(max_abs, std::abs(w) + 2.5 * std::abs(cl));
            }
        }
        const double BIG = std::max(1e4, 100.0 * max_abs * double(K));
        std::vector<double> mat(K * K);

        Vi best_cand_pi;
        EvalMetrics best_cand_m = cur;
        bool found_imp = false;
        int best_moved = 0, best_max_cyc = 0;
        bool best_was_repaired = false;

        // Sweep lambdas
        for (int li = 0; li < 5; ++li) {
            if (elapsed() >= time_lim) break;
            double lam = lambdas[li];
            for (int i = 0; i < K; ++i) {
                for (int j = 0; j < K; ++j) {
                    int idx = i * K + j;
                    mat[idx] = okm[idx] ? (-(Wed[idx] - lam * Clin[idx])) : BIG;
                }
            }
            auto assign = hungarian_min(K, mat);
            ++stats.hun_calls;

            int nm = 0, mc = 0, nc = 0;
            analyze_cycles(assign, nm, mc, nc);
            if (stats.iters < 12 && li == 1) { int okc=0; for(auto x:okm) okc+=x; std::fprintf(stderr, "DBG it=%d strat=%d K=%d ok_avg=%.1f nm=%d mc=%d\n", stats.iters, strat, K, double(okc)/K, nm, mc); } if (nm == 0) continue;

            Vi cand_pi = pi;
            bool ok_a = true;
            for (int i = 0; i < K; ++i) {
                int j = assign[i];
                if (j < 0 || !okm[i * K + j]) { ok_a = false; break; }
                cand_pi[slots[j]] = agents[i];
            }
            if (!ok_a) continue;

            EvalMetrics em = ctx.eval_ex(cand_pi); if (stats.iters < 12 && li == 1) { double lin_df=0; for(int i=0;i<K;++i){ int j=assign[i]; lin_df += (Wed[i*K+j]-lam*Clin[i*K+j]) - (Wed[i*K+i]-lam*Clin[i*K+i]); } std::fprintf(stderr, "  EVAL it=%d K=%d nm=%d mc=%d lin_dF=%+.6f real_dF=%+.6f dC/B=%+.5f valid=%d\n", stats.iters, K, nm, mc, lin_df, em.F-cur.F, double(em.cost-cur.cost)*ctx.inv_B, int(ctx.verify_valid(cand_pi))); }
            bool repaired = false;
            if (em.cost > B) {
                // Allow slight budget repair (1ms) if within +3% of B
                if (em.cost <= B + B / 30) {
                    StateAux aux; aux.init(cand_pi, ctx.O_, ctx.Pi_, N);
                    if (ctx.repair_cost(cand_pi, aux, em, rng, 0.001)) {
                        repaired = true;
                    }
                }
            }
            if (em.cost <= B && em.F > best_cand_m.F + 1e-12 && ctx.verify_valid(cand_pi)) {
                best_cand_pi = std::move(cand_pi);
                best_cand_m = em;
                found_imp = true;
                best_moved = nm;
                best_max_cyc = mc;
                best_was_repaired = repaired;
            }
        }

        double dt_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - ts0).count();
        stats.sum_iter_ms += dt_ms;
        ++stats.iters;

        if (found_imp) {
            pi = std::move(best_cand_pi);
            cur = best_cand_m;
            ++stats.jumps;
            if (best_was_repaired) ++stats.jumps_repaired; else ++stats.jumps_direct;
            stats.sum_moved += best_moved;
            stats.sum_max_cyc += best_max_cyc;
            stats.max_cyc_seen = std::max(stats.max_cyc_seen, best_max_cyc);
            // Quick polish on accepted jump (only if time permits)
            if (elapsed() < time_lim - 0.05) {
                ctx.polish(pi, cur);
            }
            rebuild_TP();
        }
    };

    // Pair-Slot Independent Hungarian-LNS (K = 40..60 disjoint pairs, gap >= 1 fixed node)
    auto run_pair_slot = [&](int target_K) {
        auto ts0 = std::chrono::steady_clock::now();
        Vi cand_p;
        cand_p.reserve(N - 1);
        int pmode = int(rng.u(3));
        if (pmode == 0) {
            for (int p = 1; p < N; ++p) cand_p.push_back(p);
            for (int i = int(cand_p.size()) - 1; i > 0; --i) std::swap(cand_p[i], cand_p[rng.u(u32(i + 1))]);
        } else if (pmode == 1) {
            // Weak-boundary pairs
            double iqg = 1.0 / std::max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
            std::vector<std::pair<double, int>> ord;
            ord.reserve(N - 1);
            for (int p = 1; p < N; ++p) {
                double bw = (p > 1 ? ctx.ew(pi[p - 1], pi[p], iqg) : 0.0)
                          + (p + 2 <= N ? ctx.ew(pi[p + 1], pi[p + 2], iqg) : 0.0);
                ord.push_back({bw + 0.0005 * rng.dbl(), p});
            }
            std::sort(ord.begin(), ord.end());
            for (auto& pr : ord) cand_p.push_back(pr.second);
        } else {
            // Same-(O_a + O_b) band
            int pp = rng.rng(1, N - 1);
            i64 pv = ctx.O_[pi[pp]] + ctx.O_[pi[pp + 1]];
            std::vector<std::pair<double, int>> ord;
            ord.reserve(N - 1);
            for (int p = 1; p < N; ++p) {
                i64 v = ctx.O_[pi[p]] + ctx.O_[pi[p + 1]];
                ord.push_back({std::abs(double(v - pv)) * (0.85 + 0.30 * rng.dbl()), p});
            }
            std::sort(ord.begin(), ord.end());
            for (auto& pr : ord) cand_p.push_back(pr.second);
        }

        Vi slots;
        slots.reserve(target_K);
        std::vector<uint8_t> used_pos(N + 3, 0);
        Bs blocked;
        for (int p : cand_p) {
            if (int(slots.size()) >= target_K) break;
            // Need p-1, p, p+1, p+2 free from other pairs so left/right neighbors are fixed
            if (used_pos[p - 1] || used_pos[p] || used_pos[p + 1] || used_pos[p + 2]) continue;
            int a = pi[p], b = pi[p + 1];
            if (ctx.L[a] == ctx.Rb[a] && ctx.L[b] == ctx.Rb[b]) continue;
            if (ctx.has_dag && (blocked.test(a) || blocked.test(b))) continue;
            slots.push_back(p);
            used_pos[p] = 1; used_pos[p + 1] = 1;
            if (ctx.has_dag) {
                blocked.set(a); blocked.set(b);
                blocked |= ctx.anc[a]; blocked |= ctx.desc[a];
                blocked |= ctx.anc[b]; blocked |= ctx.desc[b];
            }
        }

        int K = int(slots.size());
        if (K < 4) return;
        std::sort(slots.begin(), slots.end());

        Vi agA(K), agB(K), LeA(K), ReA(K), LeB(K), ReB(K);
        std::vector<uint8_t> can_flip(K, 0);
        for (int i = 0; i < K; ++i) {
            int a = pi[slots[i]], b = pi[slots[i] + 1];
            agA[i] = a; agB[i] = b;
            can_flip[i] = (!ctx.has_dag || !ctx.desc[a].test(b)) ? 1 : 0;
            int lea = ctx.L[a], rea = ctx.Rb[a], leb = ctx.L[b], reb = ctx.Rb[b];
            if (ctx.has_dag) {
                for (int t = 1; t <= N; ++t) {
                    if (used_pos[t]) continue;
                    int w = pi[t];
                    if (ctx.anc[a].test(w)) lea = std::max(lea, t + 1);
                    if (ctx.desc[a].test(w)) rea = std::min(rea, t - 1);
                    if (ctx.anc[b].test(w)) leb = std::max(leb, t + 1);
                    if (ctx.desc[b].test(w)) reb = std::min(reb, t - 1);
                }
            }
            LeA[i] = lea; ReA[i] = rea; LeB[i] = leb; ReB[i] = reb;
        }

        double iqg = 1.0 / std::max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
        // Store both normal (0) and flipped (1) edge+cost for each (i, j)
        std::vector<double> Wed0(K * K, 0.0), Clin0(K * K, 0.0), Wed1(K * K, 0.0), Clin1(K * K, 0.0);
        std::vector<uint8_t> ok0(K * K, 0), ok1(K * K, 0);
        double max_abs = 1.0;

        for (int i = 0; i < K; ++i) {
            int a = agA[i], b = agB[i];
            i64 Oa = ctx.O_[a], Ob = ctx.O_[b], Pa = ctx.Pi_[a], Pb = ctx.Pi_[b];
            for (int j = 0; j < K; ++j) {
                int p = slots[j];
                int ln = pi[p - 1], rn = pi[p + 2];
                i64 Tp = T_cur[p], Ps = P_suf[p + 2];
                int idx = i * K + j;
                if (p >= LeA[i] && p <= ReA[i] && p + 1 >= LeB[i] && p + 1 <= ReB[i]) {
                    ok0[idx] = 1;
                    u32 k1 = (p > 1) ? sr[ln * st + a] : 0U;
                    u32 k2 = sr[a * st + b];
                    u32 k3 = (p + 2 <= N) ? sr[b * st + rn] : 0U;
                    double w = double((k1 >> 10U) + (k2 >> 10U) + (k3 >> 10U)) * (1e-3 * iqg)
                             - double((k1 & 1023U) + (k2 & 1023U) + (k3 & 1023U)) * 2e-6;
                    double cl = double((Pa + Pb) * Tp + Oa * Pb + (Oa + Ob) * Ps) * ctx.inv_B;
                    Wed0[idx] = w; Clin0[idx] = cl;
                    max_abs = std::max(max_abs, std::abs(w) + 2.5 * std::abs(cl));
                }
                if (can_flip[i] && p >= LeB[i] && p <= ReB[i] && p + 1 >= LeA[i] && p + 1 <= ReA[i]) {
                    ok1[idx] = 1;
                    u32 k1 = (p > 1) ? sr[ln * st + b] : 0U;
                    u32 k2 = sr[b * st + a];
                    u32 k3 = (p + 2 <= N) ? sr[a * st + rn] : 0U;
                    double w = double((k1 >> 10U) + (k2 >> 10U) + (k3 >> 10U)) * (1e-3 * iqg)
                             - double((k1 & 1023U) + (k2 & 1023U) + (k3 & 1023U)) * 2e-6;
                    double cl = double((Pa + Pb) * Tp + Ob * Pa + (Oa + Ob) * Ps) * ctx.inv_B;
                    Wed1[idx] = w; Clin1[idx] = cl;
                    max_abs = std::max(max_abs, std::abs(w) + 2.5 * std::abs(cl));
                }
            }
        }
        const double BIG = std::max(1e4, 100.0 * max_abs * double(K));
        std::vector<double> mat(K * K);
        std::vector<uint8_t> use_flip(K * K, 0);

        Vi best_cand_pi;
        EvalMetrics best_cand_m = cur;
        bool found_imp = false;
        int best_moved = 0, best_max_cyc = 0;
        bool best_was_repaired = false;

        for (int li = 0; li < 5; ++li) {
            if (elapsed() >= time_lim) break;
            double lam = lambdas[li];
            for (int idx = 0; idx < K * K; ++idx) {
                double c0 = ok0[idx] ? (-(Wed0[idx] - lam * Clin0[idx])) : BIG;
                double c1 = ok1[idx] ? (-(Wed1[idx] - lam * Clin1[idx])) : BIG;
                if (c1 < c0) { mat[idx] = c1; use_flip[idx] = 1; }
                else { mat[idx] = c0; use_flip[idx] = 0; }
            }
            auto assign = hungarian_min(K, mat);
            ++stats.hun_calls;

            int nm = 0, mc = 0, nc = 0;
            analyze_cycles(assign, nm, mc, nc);
            bool any_flip = false;
            for (int i = 0; i < K; ++i) if (assign[i] >= 0 && use_flip[i * K + assign[i]]) any_flip = true;
            if (nm == 0 && !any_flip) continue;

            Vi cand_pi = pi;
            bool ok_a = true;
            for (int i = 0; i < K; ++i) {
                int j = assign[i];
                int idx = i * K + j;
                if (j < 0 || (!ok0[idx] && !ok1[idx])) { ok_a = false; break; }
                if (use_flip[idx]) { cand_pi[slots[j]] = agB[i]; cand_pi[slots[j] + 1] = agA[i]; }
                else { cand_pi[slots[j]] = agA[i]; cand_pi[slots[j] + 1] = agB[i]; }
            }
            if (!ok_a) continue;

            EvalMetrics em = ctx.eval_ex(cand_pi);
            bool repaired = false;
            if (em.cost > B && em.cost <= B + B / 30) {
                StateAux aux; aux.init(cand_pi, ctx.O_, ctx.Pi_, N);
                if (ctx.repair_cost(cand_pi, aux, em, rng, 0.001)) repaired = true;
            }
            if (em.cost <= B && em.F > best_cand_m.F + 1e-12 && ctx.verify_valid(cand_pi)) {
                best_cand_pi = std::move(cand_pi);
                best_cand_m = em;
                found_imp = true;
                best_moved = nm * 2;
                best_max_cyc = mc;
                best_was_repaired = repaired;
            }
        }

        double dt_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - ts0).count();
        stats.sum_iter_ms += dt_ms;
        ++stats.iters;

        if (found_imp) {
            pi = std::move(best_cand_pi);
            cur = best_cand_m;
            ++stats.jumps;
            if (best_was_repaired) ++stats.jumps_repaired; else ++stats.jumps_direct;
            stats.sum_moved += best_moved;
            stats.sum_max_cyc += best_max_cyc;
            stats.max_cyc_seen = std::max(stats.max_cyc_seen, best_max_cyc);
            if (elapsed() < time_lim - 0.05) ctx.polish(pi, cur);
            rebuild_TP();
        }
    };

    const int K_list[4] = {40, 80, 150, 250};
    int step = 0;
    while (elapsed() < time_lim) {
        if (!rec_05 && elapsed() >= 0.5) {
            stats.pts_05 = calc_points(data, ctx, cur);
            rec_05 = true;
        }
        if (mode == "single") {
            int strat = step % 4;
            int tK = (strat == 0) ? 250 : K_list[step % 3];
            run_single_slot(strat, tK);
        } else if (mode == "pair") {
            int tK = (step % 2 == 0) ? 45 : 60;
            run_pair_slot(tK);
        } else {
            // both: 70% single, 30% pair
            if (step % 10 < 7) {
                int strat = (step / 2) % 4;
                int tK = (strat == 0) ? 250 : K_list[step % 3];
                run_single_slot(strat, tK);
            } else {
                run_pair_slot((step % 2 == 0) ? 45 : 60);
            }
        }
        ++step;
    }
    if (!rec_05) stats.pts_05 = calc_points(data, ctx, cur);
    stats.pts_20 = calc_points(data, ctx, cur);

    bool valid = ctx.verify_valid(pi);
    double avg_ms = stats.iters > 0 ? stats.sum_iter_ms / stats.iters : 0.0;
    double avg_cyc = stats.jumps > 0 ? double(stats.sum_max_cyc) / stats.jumps : 0.0;
    double avg_mov = stats.jumps > 0 ? double(stats.sum_moved) / stats.jumps : 0.0;

    std::printf(
        "RESULT mode=%s valid=%d init=%.6f p05=%.6f p20=%.6f d05=%+.6f d20=%+.6f "
        "iters=%d hun=%d jumps=%d(dir=%d,rep=%d) avg_mov=%.1f avg_cyc=%.1f max_cyc=%d avg_ms=%.2f\n",
        mode.c_str(), int(valid), stats.pts_init, stats.pts_05, stats.pts_20,
        stats.pts_05 - stats.pts_init, stats.pts_20 - stats.pts_init,
        stats.iters, stats.hun_calls, stats.jumps, stats.jumps_direct, stats.jumps_repaired,
        avg_mov, avg_cyc, stats.max_cyc_seen, avg_ms
    );
    return 0;
}
