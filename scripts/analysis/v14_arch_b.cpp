#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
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

// =========================================================================
// (B1) LKH Variable-Depth 0-Shift Node-Ejection Chain (depth <= 14)
// =========================================================================
static void run_b1_ejection(const ProblemData& data, const Ctx& ctx, Vi& pi, EvalMetrics& cur, double time_lim) {
    const int N = data.N;
    const i64 B = data.B;
    const u32* sr = ctx.SR.data();
    const int st = ctx.st;
    const double pts_init = calc_points(data, ctx, cur);

    // Precompute top-40 unfiltered raw_out and raw_in by pure ew(u, v) (Zero Smith bias!)
    const int K_TOP = 40;
    double iqg = 1.0 / std::max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
    std::vector<Vi> raw_out(N + 1), raw_in(N + 1);
    {
        std::vector<std::pair<double, int>> buf;
        buf.reserve(N);
        for (int u = 1; u <= N; ++u) {
            buf.clear();
            for (int v : ctx.valid_out[u]) buf.push_back({-ctx.ew(u, v, iqg), v});
            int k = std::min<int>(K_TOP, int(buf.size()));
            if (int(buf.size()) > k) {
                std::partial_sort(buf.begin(), buf.begin() + k, buf.end());
                buf.resize(k);
            } else std::sort(buf.begin(), buf.end());
            raw_out[u].reserve(k);
            for (auto& pr : buf) raw_out[u].push_back(pr.second);
        }
        std::vector<Vi> vin(N + 1);
        for (int u = 1; u <= N; ++u) for (int v : ctx.valid_out[u]) vin[v].push_back(u);
        for (int v = 1; v <= N; ++v) {
            buf.clear();
            for (int u : vin[v]) buf.push_back({-ctx.ew(u, v, iqg), u});
            int k = std::min<int>(K_TOP, int(buf.size()));
            if (int(buf.size()) > k) {
                std::partial_sort(buf.begin(), buf.begin() + k, buf.end());
                buf.resize(k);
            } else std::sort(buf.begin(), buf.end());
            raw_in[v].reserve(k);
            for (auto& pr : buf) raw_in[v].push_back(pr.second);
        }
    }

    Vi pos(N + 1, 0), max_anc(N + 1, 0), min_desc(N + 1, N + 1);
    std::vector<i64> T_cur(N + 2, 0), P_suf(N + 3, 0);
    auto rebuild = [&]() {
        i64 t = data.L0;
        for (int k = 1; k <= N; ++k) {
            pos[pi[k]] = k;
            T_cur[k] = t;
            t += ctx.O_[pi[k]];
        }
        P_suf[N + 1] = 0; P_suf[N + 2] = 0;
        for (int k = N; k >= 1; --k) P_suf[k] = P_suf[k + 1] + ctx.Pi_[pi[k]];
        if (ctx.has_dag) {
            for (int u = 1; u <= N; ++u) {
                int ma = 0, md = N + 1;
                const auto& au = ctx.anc[u];
                const auto& du = ctx.desc[u];
                for (int k = 1; k <= N; ++k) {
                    int w = pi[k];
                    if (au.test(w)) ma = k;
                    if (md == N + 1 && du.test(w)) md = k;
                }
                max_anc[u] = ma;
                min_desc[u] = md;
            }
        }
        iqg = 1.0 / std::max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
    };
    rebuild();

    // Helper: delta G, E when placing u at slot p (replacing pi[p]), assuming non-adjacent slots
    auto slot_dGE = [&](int u, int p, i64& dG, i64& dE) noexcept {
        int old_u = pi[p], ln = pi[p - 1], rn = pi[p + 1];
        u32 a1 = (p > 1) ? sr[ln * st + u] : 0U;
        u32 a2 = (p < N) ? sr[u * st + rn] : 0U;
        u32 r1 = (p > 1) ? sr[ln * st + old_u] : 0U;
        u32 r2 = (p < N) ? sr[old_u * st + rn] : 0U;
        dG = i64((a1 >> 10U) + (a2 >> 10U)) - i64((r1 >> 10U) + (r2 >> 10U));
        dE = i64((a1 & 1023U) + (a2 & 1023U)) - i64((r1 & 1023U) + (r2 & 1023U));
    };

    const int MAX_D = 14;
    int ch_p[MAX_D + 1];     // ch_p[0..d-1] = slots in chain
    int ch_u[MAX_D + 1];     // ch_u[m] = pi[ch_p[m]]
    i64 ch_dO[MAX_D + 1];    // ch_dO[m] for filled slot ch_p[m] (m >= 1): O[u_{m-1}] - O[u_m]
    i64 ch_dP[MAX_D + 1];    // ch_dP[m] for filled slot ch_p[m] (m >= 1): Pi[u_{m-1}] - Pi[u_m]
    uint8_t used_slot[512] = {0};

    auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };

    int total_trees = 0, total_nodes = 0, jumps = 0, max_d_imp = 0, sum_d_imp = 0;

    // Best improving cycle found in current DFS tree
    bool found_cycle = false;
    double best_F = cur.F;
    EvalMetrics best_m = cur;
    int best_len = 0;
    int best_p[MAX_D + 1];

    auto check_dag_fast = [&](int u, int target_p, int cur_len) noexcept -> bool {
        if (!ctx.has_dag) return true;
        // Fast check: if target_p is strictly between max_anc[u] and min_desc[u] AND
        // no already-in-chain node conflicts, it's definitely valid.
        // We allow exact check if target_p violates old max_anc/min_desc ONLY if those nodes might be in chain (rare) —
        // for speed, require strict fixed bounds during open search + check pairwise with chain!
        if (target_p <= max_anc[u] || target_p >= min_desc[u]) return false;
        const auto& au = ctx.anc[u];
        const auto& du = ctx.desc[u];
        for (int m = 0; m < cur_len; ++m) {
            int w = ch_u[m];
            if (au.test(w) || du.test(w)) return false; // antichain guarantee!
        }
        return true;
    };

    // DFS over 0-shift ejection chain:
    // Currently we have slots ch_p[0..d-1], with ch_p[1..d-1] filled by ch_u[0..d-2],
    // and ch_u[d-1] is ejected in hand; ch_p[0] is empty waiting for closure.
    std::vector<std::pair<double, int>> step_cands[MAX_D + 1];
    for (int i = 0; i <= MAX_D; ++i) step_cands[i].reserve(96);
    int seen_p[512] = {0};
    int seen_ts = 0;

    auto dfs = [&](auto& self, int d, i64 acc_dG, i64 acc_dE, i64 acc_dC, double open_gain) -> void {
        ++total_nodes;
        if (found_cycle) return; // first-improvement per root tree for speed
        if ((total_nodes & 1023) == 0 && elapsed() >= time_lim) return;

        int u_hand = ch_u[d - 1];
        int p0 = ch_p[0];

        // 1. Try O(d) closure: put u_hand into ch_p[0]
        if (d >= 2 && p0 >= ctx.L[u_hand] && p0 <= ctx.Rb[u_hand]) {
            bool dag_ok = true;
            if (ctx.has_dag) {
                if (p0 <= max_anc[u_hand] || p0 >= min_desc[u_hand]) dag_ok = false;
            }
            if (dag_ok) {
                i64 cdG = 0, cdE = 0;
                slot_dGE(u_hand, p0, cdG, cdE);
                i64 dO0 = ctx.O_[u_hand] - ctx.O_[ch_u[0]];
                i64 dP0 = ctx.Pi_[u_hand] - ctx.Pi_[ch_u[0]];
                i64 cdC = dP0 * T_cur[p0] + dO0 * P_suf[p0 + 1];
                for (int m = 1; m < d; ++m) {
                    if (p0 < ch_p[m]) cdC += dO0 * ch_dP[m];
                    else cdC += ch_dO[m] * dP0;
                }
                i64 nC = cur.cost + acc_dC + cdC;
                if (nC <= B) {
                    i64 nG = cur.G_int + acc_dG + cdG;
                    i64 nE = cur.E_int + acc_dE + cdE;
                    double nF = ctx.calc_F(nC, nG, nE);
                    if (nF > best_F + 1e-12) {
                        // Verify full validity directly on trial tour
                        Vi cand_pi = pi;
                        for (int m = 0; m < d; ++m) cand_pi[ch_p[(m + 1) % d]] = ch_u[m];
                        if (ctx.verify_valid(cand_pi)) {
                            EvalMetrics em = ctx.eval_ex(cand_pi);
                            if (em.cost <= B && em.F > best_F + 1e-12) {
                                best_F = em.F;
                                best_m = em;
                                best_len = d;
                                for (int m = 0; m < d; ++m) best_p[m] = ch_p[m];
                                found_cycle = true;
                                return;
                            }
                        }
                    }
                }
            }
        }

        if (d >= MAX_D) return;

        // 2. Generate candidate target slots p for u_hand using top-40 unfiltered raw_out & raw_in
        auto& cands = step_cands[d];
        cands.clear();
        ++seen_ts;

        auto consider_slot = [&](int p) {
            if (p < 1 || p > N || seen_p[p] == seen_ts) return;
            seen_p[p] = seen_ts;
            if (used_slot[p] || used_slot[p - 1] || used_slot[p + 1]) return;
            if (p < ctx.L[u_hand] || p > ctx.Rb[u_hand]) return;
            int ej = pi[p];
            if (ctx.L[ej] == ctx.Rb[ej]) return; // cannot eject a fixed node
            if (!check_dag_fast(u_hand, p, d)) return;
            // Also check antichain of ej with existing chain
            if (ctx.has_dag) {
                const auto& aej = ctx.anc[ej];
                const auto& dej = ctx.desc[ej];
                for (int m = 0; m < d; ++m) {
                    if (aej.test(ch_u[m]) || dej.test(ch_u[m])) return;
                }
            }

            i64 sdG = 0, sdE = 0;
            slot_dGE(u_hand, p, sdG, sdE);
            i64 sdO = ctx.O_[u_hand] - ctx.O_[ej];
            i64 sdP = ctx.Pi_[u_hand] - ctx.Pi_[ej];
            i64 sdC = sdP * T_cur[p] + sdO * P_suf[p + 1];
            for (int m = 1; m < d; ++m) {
                if (p < ch_p[m]) sdC += sdO * ch_dP[m];
                else sdC += ch_dO[m] * sdP;
            }
            double sg = double(sdG) * (1e-3 * iqg) - double(sdE) * 2e-6 - double(sdC) * ctx.inv_B;
            double ng = open_gain + sg;
            // Gain criterion: positive cumulative partial gain (small slack -0.0005 for cost-saving closure)
            if (ng > -0.0005) {
                cands.push_back({ng, p});
            }
        };

        for (int v : raw_out[u_hand]) {
            int p = pos[v] - 1;
            consider_slot(p);
        }
        for (int w : raw_in[u_hand]) {
            int p = pos[w] + 1;
            consider_slot(p);
        }

        if (cands.empty()) return;

        int br = (d <= 2) ? 3 : ((d <= 5) ? 2 : 1);
        if (int(cands.size()) > br) {
            std::partial_sort(cands.begin(), cands.begin() + br, cands.end(),
                              [](const auto& a, const auto& b) { return a.first > b.first; });
            cands.resize(br);
        } else {
            std::sort(cands.begin(), cands.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        }

        for (auto& pr : cands) {
            if (found_cycle) return;
            int p = pr.second;
            int ej = pi[p];
            i64 sdG = 0, sdE = 0;
            slot_dGE(u_hand, p, sdG, sdE);
            i64 sdO = ctx.O_[u_hand] - ctx.O_[ej];
            i64 sdP = ctx.Pi_[u_hand] - ctx.Pi_[ej];
            i64 sdC = sdP * T_cur[p] + sdO * P_suf[p + 1];
            for (int m = 1; m < d; ++m) {
                if (p < ch_p[m]) sdC += sdO * ch_dP[m];
                else sdC += ch_dO[m] * sdP;
            }

            ch_p[d] = p;
            ch_u[d] = ej;
            ch_dO[d] = sdO;
            ch_dP[d] = sdP;
            used_slot[p] = 1;

            self(self, d + 1, acc_dG + sdG, acc_dE + sdE, acc_dC + sdC, pr.first);

            used_slot[p] = 0;
        }
    };

    // Outer loop: sort root slots by weakness of incident edges (weakest first!)
    bool improved = true;
    int pass = 0;
    while (improved && elapsed() < time_lim) {
        improved = false;
        ++pass;
        std::vector<std::pair<double, int>> roots;
        roots.reserve(N);
        for (int p = 1; p <= N; ++p) {
            int u = pi[p];
            if (ctx.L[u] == ctx.Rb[u]) continue;
            double w = (p > 1 ? ctx.ew(pi[p - 1], u, iqg) : 0.0)
                     + (p < N ? ctx.ew(u, pi[p + 1], iqg) : 0.0);
            roots.push_back({w, p});
        }
        std::sort(roots.begin(), roots.end());

        for (auto& rp : roots) {
            if (elapsed() >= time_lim) break;
            int p0 = rp.second;
            int u0 = pi[p0];
            if (ctx.L[u0] == ctx.Rb[u0]) continue;

            found_cycle = false;
            best_F = cur.F;
            ch_p[0] = p0;
            ch_u[0] = u0;
            used_slot[p0] = 1;
            ++total_trees;

            dfs(dfs, 1, 0, 0, 0, 0.0);

            used_slot[p0] = 0;

            if (found_cycle) {
                Vi next_pi = pi;
                for (int m = 0; m < best_len; ++m) next_pi[best_p[(m + 1) % best_len]] = pi[best_p[m]];
                pi = std::move(next_pi);
                cur = best_m;
                ++jumps;
                sum_d_imp += best_len;
                max_d_imp = std::max(max_d_imp, best_len);
                improved = true;
                if (elapsed() < time_lim - 0.05) ctx.polish(pi, cur);
                rebuild();
            }
        }
    }

    double el_ms = elapsed() * 1000.0;
    double pts_end = calc_points(data, ctx, cur);
    bool valid = ctx.verify_valid(pi);
    double avg_d = jumps > 0 ? double(sum_d_imp) / jumps : 0.0;
    double ms_per_tree = total_trees > 0 ? el_ms / total_trees : 0.0;
    std::printf(
        "RESULT mode=B1_eject valid=%d init=%.6f end=%.6f delta=%+.6f "
        "passes=%d trees=%d dfs_nodes=%d jumps=%d avg_d=%.2f max_d=%d time_ms=%.1f ms_per_tree=%.3f\n",
        int(valid), pts_init, pts_end, pts_end - pts_init,
        pass, total_trees, total_nodes, jumps, avg_d, max_d_imp, el_ms, ms_per_tree
    );
}

// =========================================================================
// (B2) Non-Adjacent Segment-Cut Exact 10-Opt Bitmask DP (span 80..N, 100 cuts, <= 0.5s)
// =========================================================================
static void run_b2_segdp(const ProblemData& data, const Ctx& ctx, Vi& pi, EvalMetrics& cur, double time_lim, int max_cuts) {
    const int N = data.N;
    const i64 B = data.B;
    const u32* sr = ctx.SR.data();
    const int st = ctx.st;
    const double pts_init = calc_points(data, ctx, cur);
    Rng rng(0x14B22026CAFEULL);

    auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };

    std::vector<i64> pT(N + 2, 0);
    auto rebT = [&]() {
        i64 t = data.L0;
        for (int k = 1; k <= N; ++k) { pT[k] = t; t += ctx.O_[pi[k]]; }
    };
    rebT();

    int cuts_done = 0, jumps = 0, sum_K = 0;
    double sum_cut_ms = 0.0;

    static constexpr int MAXK = 10;
    std::vector<double> dp((1 << MAXK) * MAXK);
    std::vector<int8_t> par((1 << MAXK) * MAXK);

    for (int ci = 0; ci < max_cuts && elapsed() < time_lim; ++ci) {
        auto tc0 = std::chrono::steady_clock::now();
        int K = (ci % 2 == 0) ? 10 : 9;
        if (N < K * 2) continue;

        // Pick wide span [a, b] with length in [min(80, N), N]
        int min_span = std::min(N, 80);
        int span = (ci % 3 == 0) ? N : rng.rng(min_span, N);
        int a = rng.rng(1, N - span + 1);
        int b = a + span - 1;

        // Pick K-1 non-adjacent cut positions c_1 < ... < c_{K-1} in [a, b-1]
        // (non-adjacent: c_{r+1} >= c_r + 2 so each internal block has len >= 2 if possible)
        double iqg = 1.0 / std::max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
        std::vector<std::pair<double, int>> edges;
        edges.reserve(span);
        for (int k = a; k < b; ++k) {
            double w = ctx.ew(pi[k], pi[k + 1], iqg);
            // Mix weak-edge priority with noise / random
            double key = (ci % 4 == 3) ? rng.dbl() : (w + 0.002 * rng.dbl());
            edges.push_back({key, k});
        }
        std::sort(edges.begin(), edges.end());

        Vi cuts;
        cuts.reserve(K - 1);
        for (auto& pr : edges) {
            if (int(cuts.size()) >= K - 1) break;
            int k = pr.second;
            bool ok = true;
            for (int c : cuts) if (std::abs(c - k) < 2) { ok = false; break; }
            if (ok) cuts.push_back(k);
        }
        if (int(cuts.size()) < K - 1) continue;
        std::sort(cuts.begin(), cuts.end());

        // Build K blocks: B_i = [bs[i]..be[i]]
        int bs[MAXK], be[MAXK], blen[MAXK], bhead[MAXK], btail[MAXK];
        int Lblk[MAXK], Rblk[MAXK], anc_mask[MAXK] = {0};
        i64 Ob[MAXK], Pb[MAXK], Cint[MAXK];
        Bs b_nodes[MAXK], b_anc[MAXK];

        for (int i = 0; i < K; ++i) {
            bs[i] = (i == 0) ? a : (cuts[i - 1] + 1);
            be[i] = (i == K - 1) ? b : cuts[i];
            blen[i] = be[i] - bs[i] + 1;
            bhead[i] = pi[bs[i]];
            btail[i] = pi[be[i]];
            int lb = 1, rb = N;
            i64 ob = 0, pb = 0, ci_cost = 0, t_loc = 0;
            for (int r = 0; r < blen[i]; ++r) {
                int u = pi[bs[i] + r];
                lb = std::max(lb, ctx.L[u] - r);
                rb = std::min(rb, ctx.Rb[u] - r);
                ci_cost += ctx.Pi_[u] * t_loc + ctx.Po_[u] * ctx.O_[u];
                t_loc += ctx.O_[u];
                ob += ctx.O_[u];
                pb += ctx.Pi_[u];
                if (ctx.has_dag) {
                    b_nodes[i].set(u);
                    b_anc[i] |= ctx.anc[u];
                }
            }
            Lblk[i] = lb; Rblk[i] = rb;
            Ob[i] = ob; Pb[i] = pb; Cint[i] = ci_cost;
        }
        if (ctx.has_dag) {
            for (int i = 0; i < K; ++i) {
                for (int j = 0; j < K; ++j) {
                    if (i != j && (b_anc[i] & b_nodes[j]).any()) anc_mask[i] |= (1 << j);
                }
            }
        }

        // Precompute mask total length & total O
        int full = (1 << K) - 1;
        int mPos[1 << MAXK];
        i64 mT[1 << MAXK];
        mPos[0] = a;
        mT[0] = pT[a];
        for (int m = 1; m <= full; ++m) {
            int bit = __builtin_ctz(unsigned(m));
            int pm = m ^ (1 << bit);
            mPos[m] = mPos[pm] + blen[bit];
            mT[m] = mT[pm] + Ob[bit];
        }

        // Boundary edge weights
        int pnd = pi[a - 1], nnd = pi[b + 1];
        double wp[MAXK], wn[MAXK], we[MAXK][MAXK];
        for (int i = 0; i < K; ++i) {
            wp[i] = pnd ? ctx.ew(pnd, bhead[i], iqg) : 0.0;
            wn[i] = nnd ? ctx.ew(btail[i], nnd, iqg) : 0.0;
            for (int j = 0; j < K; ++j) {
                we[i][j] = (i == j) ? 0.0 : ctx.ew(btail[i], bhead[j], iqg);
            }
        }

        // Current span cost (excluding Cint which cancels out, wait include Cint for exactness)
        i64 cur_span_c = 0, tc = pT[a];
        for (int i = 0; i < K; ++i) { cur_span_c += Cint[i] + Pb[i] * tc; tc += Ob[i]; }
        i64 max_span_c = cur_span_c + (B - cur.cost);

        auto solve_dp = [&](double mult, int ord[MAXK], i64& nsc) -> bool {
            double lam = mult * ctx.inv_B;
            int nst = (1 << K) * K;
            std::fill(dp.begin(), dp.begin() + nst, -1e100);
            for (int i = 0; i < K; ++i) {
                if (anc_mask[i] == 0 && Lblk[i] <= a && a <= Rblk[i]) {
                    dp[(1 << i) * K + i] = wp[i] - double(Pb[i] * pT[a]) * lam;
                    par[(1 << i) * K + i] = -1;
                }
            }
            for (int m = 1; m < full; ++m) {
                int bm = m * K;
                bool rch = false;
                for (int l = 0; l < K; ++l) if (dp[bm + l] > -1e90) { rch = true; break; }
                if (!rch) continue;
                int pnext = mPos[m];
                i64 Tnext = mT[m];
                for (int rem = full ^ m; rem;) {
                    int nx = __builtin_ctz(unsigned(rem));
                    rem ^= (1 << nx);
                    if ((anc_mask[nx] & m) != anc_mask[nx] || pnext < Lblk[nx] || pnext > Rblk[nx]) continue;
                    double cpen = double(Pb[nx] * Tnext) * lam;
                    double bv = -1e100;
                    int8_t bl = -1;
                    for (int mm = m; mm;) {
                        int ls = __builtin_ctz(unsigned(mm));
                        mm ^= (1 << ls);
                        double pv = dp[bm + ls];
                        if (pv <= -1e90) continue;
                        double v = pv + we[ls][nx] - cpen;
                        if (v > bv) { bv = v; bl = int8_t(ls); }
                    }
                    if (bl >= 0) {
                        int idx = (m | (1 << nx)) * K + nx;
                        if (bv > dp[idx]) { dp[idx] = bv; par[idx] = bl; }
                    }
                }
            }
            double be_val = -1e100; int bl = -1;
            for (int l = 0; l < K; ++l) {
                double v = dp[full * K + l];
                if (v > -1e90 && v + wn[l] > be_val) { be_val = v + wn[l]; bl = l; }
            }
            if (bl < 0) return false;
            for (int i = K - 1, cm = full, cl = bl; i >= 0; --i) {
                ord[i] = cl;
                int pl = par[cm * K + cl];
                cm ^= (1 << cl);
                cl = pl;
            }
            nsc = 0; i64 t2 = pT[a];
            for (int i = 0; i < K; ++i) { nsc += Cint[ord[i]] + Pb[ord[i]] * t2; t2 += Ob[ord[i]]; }
            return true;
        };

        auto eval_ord = [&](const int ord[MAXK], i64 nsc, i64& nc, i64& nG, i64& nE) -> double {
            i64 og = 0, oe = 0, ng = 0, ne = 0;
            auto ae = [&](int u, int v, i64& g, i64& e) { u32 pk = sr[u * st + v]; g += i64(pk >> 10U); e += i64(pk & 1023U); };
            if (pnd) { ae(pnd, bhead[0], og, oe); ae(pnd, bhead[ord[0]], ng, ne); }
            for (int i = 0; i + 1 < K; ++i) {
                ae(btail[i], bhead[i + 1], og, oe);
                ae(btail[ord[i]], bhead[ord[i + 1]], ng, ne);
            }
            if (nnd) { ae(btail[K - 1], nnd, og, oe); ae(btail[ord[K - 1]], nnd, ng, ne); }
            nc = cur.cost + (nsc - cur_span_c);
            nG = cur.G_int + (ng - og);
            nE = cur.E_int + (ne - oe);
            return ctx.calc_F(nc, nG, nE);
        };

        int ord[MAXK], bord[MAXK];
        i64 nsc = 0, bnsc = 0;
        double best_f = cur.F + 1e-12;
        bool has_best = false;

        auto try_mult = [&](double mult) -> bool {
            if (!solve_dp(mult, ord, nsc)) return false;
            if (nsc <= max_span_c) {
                i64 nc = 0, nG = 0, nE = 0;
                double f = eval_ord(ord, nsc, nc, nG, nE);
                if (nc <= B && f > best_f) {
                    best_f = f; bnsc = nsc; has_best = true;
                    for (int i = 0; i < K; ++i) bord[i] = ord[i];
                }
                return true;
            }
            return false;
        };

        if (!try_mult(1.0)) {
            double lo = 1.0, hi = 2.0;
            bool fd = false;
            while (hi <= 256.0 && elapsed() < time_lim) {
                if (try_mult(hi)) { fd = true; break; }
                lo = hi; hi *= 4.0;
            }
            if (fd) {
                for (int bi = 0; bi < 3 && elapsed() < time_lim; ++bi) {
                    double mid = std::sqrt(lo * hi);
                    if (try_mult(mid)) hi = mid; else lo = mid;
                }
            }
        }

        double dt_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tc0).count();
        sum_cut_ms += dt_ms;
        ++cuts_done;
        sum_K += K;

        if (has_best) {
            Vi cand_pi = pi;
            int idx = a;
            for (int i = 0; i < K; ++i) {
                int bi = bord[i];
                for (int t = bs[bi]; t <= be[bi]; ++t) cand_pi[idx++] = pi[t];
            }
            EvalMetrics ex = ctx.eval_ex(cand_pi);
            if (ex.cost <= B && ex.F > cur.F + 1e-12 && ctx.verify_valid(cand_pi)) {
                pi = std::move(cand_pi);
                cur = ex;
                ++jumps;
                if (elapsed() < time_lim - 0.05) ctx.polish(pi, cur);
                rebT();
            }
        }
    }

    double el_ms = elapsed() * 1000.0;
    double pts_end = calc_points(data, ctx, cur);
    bool valid = ctx.verify_valid(pi);
    double avg_ms = cuts_done > 0 ? sum_cut_ms / cuts_done : 0.0;
    std::printf(
        "RESULT mode=B2_segdp valid=%d init=%.6f end=%.6f delta=%+.6f "
        "cuts=%d jumps=%d avg_K=%.1f time_ms=%.1f avg_ms_per_cut=%.3f\n",
        int(valid), pts_init, pts_end, pts_end - pts_init,
        cuts_done, jumps, cuts_done ? double(sum_K) / cuts_done : 0.0, el_ms, avg_ms
    );
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: v14_arch_b <instance.in> <start_tour.out> <mode:B1|B2> [time_sec]\n";
        return 1;
    }
    const char* inst_path = argv[1];
    const char* tour_path = argv[2];
    std::string mode = argv[3];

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

    if (mode == "B1") {
        double tl = (argc >= 5) ? std::stod(argv[4]) : 1.0;
        run_b1_ejection(data, ctx, pi, cur, tl);
    } else if (mode == "B2") {
        double tl = (argc >= 5) ? std::stod(argv[4]) : 0.5;
        int mc = (argc >= 6) ? std::stoi(argv[5]) : 100;
        run_b2_segdp(data, ctx, pi, cur, tl, mc);
    }
    return 0;
}
