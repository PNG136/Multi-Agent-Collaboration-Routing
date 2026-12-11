// Standalone Prototype Probe for v06 Lever 1 (Multi-Spot Exact Bitmask DP, K=12/13)
// and Lever 3 (Sequential Ejection Chain: 2-Step Compound Insertion)
// Evaluated directly on converged v05 tours. Strictly READ-ONLY on src/.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "../../src/input.hpp"
#include "../../src/solver.hpp"

#ifdef _WIN32
#include <psapi.h>
#endif

using namespace solver_detail;

static double calc_points(const ProblemData& data, const EvalMetrics& m) {
    double Q = 0.0;
    for (int i = 1; i <= data.N; ++i) Q += data.Q[i];
    double U = Q + 100.0 * double(data.N - 1);
    double qf = (U > 0.0) ? ((Q + double(m.G_int) * 1e-3) / U) : 1.0;
    return 100.0 * qf * std::exp(-double(m.cost) / double(data.B)) * std::exp(-0.002 * double(m.E_int) * 1e-3);
}

static double peak_mem_mb() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS pmc;
    if (GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof(pmc))) {
        return double(pmc.PeakWorkingSetSize) / (1024.0 * 1024.0);
    }
#endif
    return 0.0;
}

static ProblemData read_instance_file(const std::string& path) {
    std::FILE* fp = std::freopen(path.c_str(), "rb", stdin);
    if (!fp) {
        std::fprintf(stderr, "Cannot open instance %s\n", path.c_str());
        std::exit(1);
    }
    return read_input();
}

static Vi read_tour_file(const std::string& path, int N) {
    std::ifstream ifs(path);
    if (!ifs) {
        std::fprintf(stderr, "Cannot open tour %s\n", path.c_str());
        std::exit(1);
    }
    Vi pi(N + 2, 0);
    for (int k = 1; k <= N; ++k) ifs >> pi[k];
    return pi;
}

// ============================================================================
// LEVER 1: Multi-Spot Exact Bitmask DP (Non-Contiguous K=12 / K=13 slots)
// ============================================================================
struct MultiSpotStats {
    int solves = 0;
    int improved_calls = 0;
    double elapsed_ms = 0.0;
    double dp_mem_mb = 0.0;
    double delta_pts = 0.0;
    double final_pts = 0.0;
    bool valid = true;
};

static bool solve_multispot_slots(
    const Ctx& ctx, Vi& pi, EvalMetrics& cur,
    const std::vector<int>& slots_in, // sorted unique 1-based positions, size K <= 13
    std::vector<double>& dp, std::vector<int8_t>& par,
    std::vector<i64>& mO, const Vi& pc,
    double deadline_s, int& solves_cnt
) {
    const int N = ctx.N;
    const int K = int(slots_in.size());
    if (K < 2 || K > 13) return false;
    const int full = (1 << K) - 1;

    int pos_s[14], nd[14];
    std::array<uint8_t, 512> is_slot;
    is_slot.fill(0);
    bool all_fixed = true;
    for (int s = 0; s < K; ++s) {
        pos_s[s] = slots_in[s];
        nd[s] = pi[pos_s[s]];
        is_slot[pos_s[s]] = 1;
        if (ctx.L[nd[s]] < ctx.Rb[nd[s]]) all_fixed = false;
    }
    if (all_fixed) return false;

    // 1. Exact internal DAG bitmasks + external DAG/interval feasible slot masks
    int am[14] = {0};
    int allow_slot[14] = {0};
    for (int x = 0; x < K; ++x) {
        int u = nd[x];
        int lo = ctx.L[u], hi = ctx.Rb[u];
        if (ctx.has_dag) {
            for (int y = 0; y < K; ++y) {
                if (x != y && ctx.anc[u].test(nd[y])) am[x] |= (1 << y);
            }
            const auto& au = ctx.anc[u];
            const auto& du = ctx.desc[u];
            for (int t = 1; t <= N; ++t) {
                if (is_slot[t]) continue;
                int w = pi[t];
                if (au.test(w) && t + 1 > lo) lo = t + 1;
                if (du.test(w) && t - 1 < hi) hi = t - 1;
            }
        }
        int mask_s = 0;
        for (int s = 0; s < K; ++s) {
            if (pos_s[s] >= lo && pos_s[s] <= hi) mask_s |= (1 << s);
        }
        if (mask_s == 0) return false;
        allow_slot[x] = mask_s;
    }

    // 2. Exact fixed prefix O and fixed suffix P for each slot s
    i64 FO[14] = {0}, FP[14] = {0};
    {
        i64 runO = 0;
        int si = 0;
        for (int t = 1; t <= N; ++t) {
            if (si < K && t == pos_s[si]) {
                FO[si] = runO;
                ++si;
            } else {
                runO += ctx.O_[pi[t]];
            }
        }
        i64 runP = 0;
        si = K - 1;
        for (int t = N; t >= 1; --t) {
            if (si >= 0 && t == pos_s[si]) {
                FP[si] = runP;
                --si;
            } else {
                runP += ctx.Pi_[pi[t]];
            }
        }
    }

    // Current variable cost involving moved nodes (for exact delta C)
    auto calc_moved_var_cost = [&](const int ord[14]) -> i64 {
        i64 c = 0, preO = 0;
        for (int s = 0; s < K; ++s) {
            int u = ord[s];
            c += (FO[s] + preO) * ctx.Pi_[u] + ctx.O_[u] * FP[s];
            preO += ctx.O_[u];
        }
        return c;
    };
    const i64 cur_mc = calc_moved_var_cost(nd);
    const i64 max_mc = cur_mc + (ctx.data.B - cur.cost);

    // 3. Spot topology: which slots start/end a contiguous run?
    bool spot_start[14], spot_end[14];
    int left_fix[14], right_fix[14];
    for (int s = 0; s < K; ++s) {
        spot_start[s] = (s == 0 || pos_s[s] > pos_s[s - 1] + 1);
        spot_end[s] = (s == K - 1 || pos_s[s + 1] > pos_s[s] + 1);
        left_fix[s] = spot_start[s] ? pi[pos_s[s] - 1] : 0;
        right_fix[s] = spot_end[s] ? pi[pos_s[s] + 1] : 0;
    }

    // Precompute edge weights
    double iqg = 1.0 / max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
    double we[14][14], w_fix[14][14]; // w_fix[s][x] = fixed boundary ew when placing nd[x] at slot s
    for (int x = 0; x < K; ++x) {
        for (int y = 0; y < K; ++y) {
            we[x][y] = (x == y) ? 0.0 : ctx.ew(nd[x], nd[y], iqg);
        }
        for (int s = 0; s < K; ++s) {
            double w = 0.0;
            if (spot_start[s] && left_fix[s] > 0) w += ctx.ew(left_fix[s], nd[x], iqg);
            if (spot_end[s] && right_fix[s] > 0) w += ctx.ew(nd[x], right_fix[s], iqg);
            w_fix[s][x] = w;
        }
    }

    mO[0] = 0;
    for (int m = 1; m <= full; ++m) {
        int b = __builtin_ctz(unsigned(m));
        mO[m] = mO[m ^ (1 << b)] + ctx.O_[nd[b]];
    }

    const u32* sr = ctx.SR.data();
    const int st = ctx.st;

    auto eval_ord = [&](const int ord[14], i64 nmc, i64& nc, i64& nG, i64& nE) -> double {
        i64 og = 0, oe = 0, ng = 0, ne = 0;
        auto ae = [&](int u, int v, i64& g, i64& e) noexcept {
            if (u <= 0 || v <= 0) return;
            u32 pk = sr[u * st + v];
            g += i64(pk >> 10U);
            e += i64(pk & 1023U);
        };
        for (int s = 0; s < K; ++s) {
            if (spot_start[s]) {
                ae(left_fix[s], nd[s], og, oe);
                ae(left_fix[s], ord[s], ng, ne);
            } else {
                ae(nd[s - 1], nd[s], og, oe);
                ae(ord[s - 1], ord[s], ng, ne);
            }
            if (spot_end[s]) {
                ae(nd[s], right_fix[s], og, oe);
                ae(ord[s], right_fix[s], ng, ne);
            }
        }
        nc = cur.cost + (nmc - cur_mc);
        nG = cur.G_int + (ng - og);
        nE = cur.E_int + (ne - oe);
        return ctx.calc_F(nc, nG, nE);
    };

    auto solve_lam = [&](double mult, int ord[14], i64& nmc) -> bool {
        if (ctx.elap() >= deadline_s) return false;
        ++solves_cnt;
        double lam = mult * ctx.inv_B;
        std::fill(dp.begin(), dp.begin() + (full + 1) * K, -1e100);

        // Slot 0
        for (int x = 0; x < K; ++x) {
            if (am[x] == 0 && (allow_slot[x] & 1)) {
                i64 sc = FO[0] * ctx.Pi_[nd[x]] + ctx.O_[nd[x]] * FP[0];
                dp[(1 << x) * K + x] = w_fix[0][x] - double(sc) * lam;
                par[(1 << x) * K + x] = -1;
            }
        }

        for (int m = 1; m < full; ++m) {
            int s = pc[m]; // next slot to fill
            int bm = m * K;

            if (spot_start[s]) {
                // SPOT BOUNDARY COLLAPSE: independent of last node in previous spot! O(K) instead of O(K^2)!
                double bprev = -1e100;
                int8_t bl = -1;
                for (int mm = m; mm;) {
                    int ls = __builtin_ctz(unsigned(mm));
                    mm ^= (1 << ls);
                    double pv = dp[bm + ls];
                    if (pv > bprev) { bprev = pv; bl = int8_t(ls); }
                }
                if (bl < 0) continue;
                i64 curFO = FO[s] + mO[m];
                i64 curFP = FP[s];
                for (int rem = full ^ m; rem;) {
                    int nx = __builtin_ctz(unsigned(rem));
                    rem ^= (1 << nx);
                    if ((am[nx] & m) != am[nx] || !(allow_slot[nx] & (1 << s))) continue;
                    int u = nd[nx];
                    double sc = double(curFO * ctx.Pi_[u] + ctx.O_[u] * curFP) * lam;
                    double v = bprev + w_fix[s][nx] - sc;
                    int idx = (m | (1 << nx)) * K + nx;
                    if (v > dp[idx]) { dp[idx] = v; par[idx] = bl; }
                }
            } else {
                // Inside a contiguous spot: depends on previous slot's node `ls`
                bool rch = false;
                for (int mm = m; mm;) {
                    int ls = __builtin_ctz(unsigned(mm));
                    mm ^= (1 << ls);
                    if (dp[bm + ls] > -1e90) { rch = true; break; }
                }
                if (!rch) continue;
                i64 curFO = FO[s] + mO[m];
                i64 curFP = FP[s];
                for (int rem = full ^ m; rem;) {
                    int nx = __builtin_ctz(unsigned(rem));
                    rem ^= (1 << nx);
                    if ((am[nx] & m) != am[nx] || !(allow_slot[nx] & (1 << s))) continue;
                    int u = nd[nx];
                    double base_add = w_fix[s][nx] - double(curFO * ctx.Pi_[u] + ctx.O_[u] * curFP) * lam;
                    double bv = -1e100;
                    int8_t bl = -1;
                    for (int mm = m; mm;) {
                        int ls = __builtin_ctz(unsigned(mm));
                        mm ^= (1 << ls);
                        double pv = dp[bm + ls];
                        if (pv <= -1e90) continue;
                        double v = pv + we[ls][nx] + base_add;
                        if (v > bv) { bv = v; bl = int8_t(ls); }
                    }
                    if (bl >= 0) {
                        int idx = (m | (1 << nx)) * K + nx;
                        if (bv > dp[idx]) { dp[idx] = bv; par[idx] = bl; }
                    }
                }
            }
        }

        double be = -1e100;
        int bl = -1;
        for (int l = 0; l < K; ++l) {
            if (dp[full * K + l] > be) { be = dp[full * K + l]; bl = l; }
        }
        if (bl < 0 || be <= -1e90) return false;
        for (int i = K - 1, cm = full, cl = bl; i >= 0; --i) {
            ord[i] = nd[cl];
            int pl = par[cm * K + cl];
            cm ^= (1 << cl);
            cl = pl;
        }
        nmc = calc_moved_var_cost(ord);
        return true;
    };

    auto commit = [&](const int ord[14], i64 nmc) -> bool {
        i64 nc = 0, nG = 0, nE = 0;
        double nF = eval_ord(ord, nmc, nc, nG, nE);
        if (nc <= ctx.data.B && nF > cur.F + 1e-12) {
            for (int s = 0; s < K; ++s) pi[pos_s[s]] = ord[s];
            cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nF;
            return true;
        }
        return false;
    };

    int ord[14], bord[14];
    i64 nmc = 0, bnmc = 0;
    if (solve_lam(1.0, ord, nmc)) {
        if (nmc <= max_mc) return commit(ord, nmc);
        double lo = 1.0, hi = 2.0, bf = -1e100;
        bool fd = false;
        while (hi <= 512.0 && ctx.elap() < deadline_s) {
            if (!solve_lam(hi, ord, nmc)) break;
            if (nmc <= max_mc) {
                i64 c1 = 0, g1 = 0, e1 = 0;
                bf = eval_ord(ord, nmc, c1, g1, e1);
                bnmc = nmc;
                for (int s = 0; s < K; ++s) bord[s] = ord[s];
                fd = true;
                break;
            }
            lo = hi; hi *= 4.0;
        }
        if (fd) {
            for (int bi = 0; bi < 3 && ctx.elap() < deadline_s; ++bi) {
                double mid = std::sqrt(lo * hi);
                if (!solve_lam(mid, ord, nmc)) break;
                if (nmc <= max_mc) {
                    hi = mid;
                    i64 c1 = 0, g1 = 0, e1 = 0;
                    double f = eval_ord(ord, nmc, c1, g1, e1);
                    if (f > bf) { bf = f; bnmc = nmc; for (int s = 0; s < K; ++s) bord[s] = ord[s]; }
                } else lo = mid;
            }
            return commit(bord, bnmc);
        }
    }
    return false;
}

// Build non-contiguous multi-spot clusters around weakest edges (mode 0 = global worst, mode 1 = regional sliding, mode 2 = cand-coupled)
static MultiSpotStats run_lever1_multispot(const Ctx& ctx, Vi pi, int K, int strategy, double cap_sec) {
    MultiSpotStats st;
    EvalMetrics cur = ctx.eval_ex(pi);
    double base_pts = calc_points(ctx.data, cur);
    int N = ctx.N;
    int full = (1 << K) - 1;

    std::vector<double> dp((1 << K) * K, -1e100);
    std::vector<int8_t> par((1 << K) * K, -1);
    std::vector<i64> mO(1 << K, 0);
    Vi pc(1 << K, 0);
    for (int m = 1; m <= full; ++m) pc[m] = pc[m >> 1] + (m & 1);
    st.dp_mem_mb = double(dp.size() * sizeof(double) + par.size() * sizeof(int8_t) + mO.size() * sizeof(i64) + pc.size() * sizeof(int)) / (1024.0 * 1024.0);

    auto t0 = std::chrono::steady_clock::now();
    double dl = ctx.elap() + cap_sec;

    auto get_weak_edges = [&](int lo_p, int hi_p) {
        double iqg = 1.0 / max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
        std::vector<std::pair<double, int>> we;
        for (int k = max(1, lo_p); k <= min(N - 1, hi_p); ++k) {
            we.push_back({ctx.ew(pi[k], pi[k + 1], iqg), k});
        }
        std::sort(we.begin(), we.end());
        return we;
    };

    auto pick_clusters = [&](const std::vector<std::pair<double, int>>& we, int num_spots, int offset_skip) -> std::vector<int> {
        std::vector<int> centers;
        std::array<uint8_t, 512> used;
        used.fill(0);
        int base_sz = K / num_spots;
        int extra = K % num_spots;
        int skipped = 0;
        for (auto& kv : we) {
            int k = kv.second;
            if (skipped < offset_skip) { ++skipped; continue; }
            bool clash = false;
            for (int c : centers) if (std::abs(c - k) <= base_sz + 1) { clash = true; break; }
            if (clash) continue;
            centers.push_back(k);
            if (int(centers.size()) == num_spots) break;
        }
        std::vector<int> slots;
        for (int i = 0; i < int(centers.size()); ++i) {
            int sz = base_sz + (i < extra ? 1 : 0);
            int c = centers[i];
            int stp = clamp(c - (sz - 1) / 2, 1, N - sz + 1);
            for (int d = 0; d < sz; ++d) {
                int p = stp + d;
                if (!used[p]) { used[p] = 1; slots.push_back(p); }
            }
        }
        // Fill if fewer than K
        for (auto& kv : we) {
            if (int(slots.size()) >= K) break;
            for (int p : {kv.second, kv.second + 1}) {
                if (int(slots.size()) < K && p >= 1 && p <= N && !used[p]) { used[p] = 1; slots.push_back(p); }
            }
        }
        std::sort(slots.begin(), slots.end());
        return slots;
    };

    if (strategy == 0) {
        // Strategy 0: Global worst 3-4 clusters (repeated passes with shifting offsets)
        for (int round = 0; round < 12 && ctx.elap() < dl; ++round) {
            auto we = get_weak_edges(1, N - 1);
            int nspots = (round % 2 == 0) ? 4 : 3;
            int off = (round / 2) * 2;
            auto slots = pick_clusters(we, nspots, off);
            if (solve_multispot_slots(ctx, pi, cur, slots, dp, par, mO, pc, dl, st.solves)) {
                ++st.improved_calls;
            }
        }
    } else if (strategy == 1) {
        // Strategy 1: Regional/Smith-band 3-4 weak clusters (sliding bands of width ~100 across tour!)
        int band = min(N, max(60, N / 4));
        int stride = max(25, band / 2);
        for (int pass = 0; pass < 2 && ctx.elap() < dl; ++pass) {
            bool any = false;
            for (int lo = 1; lo <= N - 20 && ctx.elap() < dl; lo += stride) {
                int hi = min(N - 1, lo + band - 1);
                auto we = get_weak_edges(lo, hi);
                int nspots = (pass == 0) ? 4 : 3;
                auto slots = pick_clusters(we, nspots, 0);
                if (solve_multispot_slots(ctx, pi, cur, slots, dp, par, mO, pc, dl, st.solves)) {
                    ++st.improved_calls;
                    any = true;
                }
                if (hi >= N - 1) break;
            }
            if (!any) break;
        }
    } else if (strategy == 2) {
        // Strategy 2: Candidate-Coupled Multi-Spot!
        // Start from a weak edge (pi[k], pi[k+1]), pull in positions of top candidates of pi[k] and pi[k+1]
        // (and their adjacent nodes) to form 3-4 clusters of total size K!
        Vi pos(N + 1, 0);
        auto reb_pos = [&]() { for (int t = 1; t <= N; ++t) pos[pi[t]] = t; };
        reb_pos();
        auto we = get_weak_edges(1, N - 1);
        int tries = min<int>(int(we.size()), 24);
        for (int ti = 0; ti < tries && ctx.elap() < dl; ++ti) {
            int k = we[ti].second;
            std::array<uint8_t, 512> used;
            used.fill(0);
            std::vector<int> slots;
            auto add_spot = [&](int c, int sz) {
                int stp = clamp(c - sz / 2, 1, N - sz + 1);
                for (int d = 0; d < sz && int(slots.size()) < K; ++d) {
                    int p = stp + d;
                    if (!used[p]) { used[p] = 1; slots.push_back(p); }
                }
            };
            add_spot(k, 3); // anchor around weak edge k
            int u = pi[k], v = pi[k + 1];
            // Pull top candidates of u (out) and v (in) whose current positions are NOT adjacent
            for (int c : ctx.cand_out[u]) {
                if (int(slots.size()) >= K) break;
                int p = pos[c];
                if (!used[p] && std::abs(p - k) > 2) add_spot(p, 3);
            }
            for (int c : ctx.cand_in[v]) {
                if (int(slots.size()) >= K) break;
                int p = pos[c];
                if (!used[p] && std::abs(p - k) > 2) add_spot(p, 3);
            }
            // Fallback fill from other weak edges within +/-120
            for (auto& kv : we) {
                if (int(slots.size()) >= K) break;
                if (std::abs(kv.second - k) <= 120 && !used[kv.second]) add_spot(kv.second, 2);
            }
            if (int(slots.size()) < K) continue;
            std::sort(slots.begin(), slots.end());
            if (solve_multispot_slots(ctx, pi, cur, slots, dp, par, mO, pc, dl, st.solves)) {
                ++st.improved_calls;
                reb_pos();
            }
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    EvalMetrics ex = ctx.eval_ex(pi);
    st.valid = ctx.verify_valid(pi);
    st.final_pts = calc_points(ctx.data, ex);
    st.delta_pts = st.final_pts - base_pts;
    return st;
}

// ============================================================================
// LEVER 3: Sequential Ejection Chain (2-Step Compound Insertion)
// ============================================================================
struct EjectStats {
    u64 step1_tried = 0;
    u64 step2_tried = 0;
    int improved_moves = 0;
    double elapsed_ms = 0.0;
    double ns_per_eval = 0.0;
    double delta_pts = 0.0;
    double final_pts = 0.0;
    bool valid = true;
};

static EjectStats run_lever3_ejection(const Ctx& ctx, Vi pi, int mode, double cap_sec) {
    // mode 0: Disrupted-Neighbor Ejection Chain (ins1: candidate-guided -> eject neighbor of a1/b1 to its candidates)
    // mode 1: Budget-Compensating + Near-Miss Compound Pair (ins1: top budget-blocked/near-miss cand ins + ins2: cost-saver / cand ins)
    EjectStats st;
    const int N = ctx.N;
    const i64 B = ctx.data.B;
    EvalMetrics cur = ctx.eval_ex(pi);
    double base_pts = calc_points(ctx.data, cur);
    StateAux aux;
    aux.init(pi, ctx.O_, ctx.Pi_, N);

    auto t0 = std::chrono::steady_clock::now();
    double dl = ctx.elap() + cap_sec;

    auto ins_to_rot = [](int a, int b, int& i, int& j, int& k) {
        if (a < b) { i = a - 1; j = a; k = b; }
        else { i = b - 1; j = a - 1; k = a; }
    };

    if (mode == 0) {
        // Mode 0: Disrupted-Neighbor Ejection Chain (2-step compound insertion)
        // Step 1: try candidate-guided insertion a1 -> b1 (feasible in DAG/interval, may exceed B up to +2% or have dF1 in [-0.015, +inf])
        // Apply temporarily, then try ejecting disrupted neighbors {b1-1, b1+1, a1-1, a1, a1+1} to their candidate targets!
        bool any = true;
        for (int pass = 0; pass < 3 && any && ctx.elap() < dl; ++pass) {
            any = false;
            for (int u = 1; u <= N && ctx.elap() < dl; ++u) {
                if (ctx.L[u] == ctx.Rb[u]) continue;
                int a1 = aux.pos[u];
                // Gather up to 12 top candidate target positions for u
                int b1_list[24], nb1 = 0;
                int lim_o = min<int>(8, int(ctx.cand_out[u].size()));
                for (int ci = 0; ci < lim_o; ++ci) {
                    int p = aux.pos[ctx.cand_out[u][ci]];
                    int b = (a1 < p) ? (p - 1) : p;
                    if (b != a1 && b >= ctx.L[u] && b <= ctx.Rb[u]) b1_list[nb1++] = b;
                }
                int lim_i = min<int>(8, int(ctx.cand_in[u].size()));
                for (int ci = 0; ci < lim_i; ++ci) {
                    int p = aux.pos[ctx.cand_in[u][ci]];
                    int b = (a1 < p) ? p : (p + 1);
                    if (b != a1 && b >= ctx.L[u] && b <= ctx.Rb[u]) b1_list[nb1++] = b;
                }

                bool moved_u = false;
                for (int bi = 0; bi < nb1 && !moved_u && ctx.elap() < dl; ++bi) {
                    int b1 = b1_list[bi];
                    if (b1 == a1) continue;
                    int i1, j1, k1;
                    ins_to_rot(a1, b1, i1, j1, k1);
                    ++st.step1_tried;
                    i64 dC1 = ctx.rot_dC(aux, i1, j1, k1);
                    if (cur.cost + dC1 > B + B / 30) continue; // allow up to +3.3% temporary budget overshoot
                    i64 dG1 = 0, dE1 = 0;
                    ctx.rot_dGE(pi, i1, j1, k1, dG1, dE1);
                    double f1 = ctx.calc_F(cur.cost + dC1, cur.G_int + dG1, cur.E_int + dE1);
                    // Only expand promising step-1 (either budget-blocked positive, or slightly negative near-miss)
                    if (f1 - cur.F < -0.012) continue;
                    if (!ctx.feas_rot(pi, i1, j1, k1)) continue;

                    // Temporarily apply step 1
                    aux.apply_rot(pi, i1, j1, k1, ctx.O_, ctx.Pi_);
                    i64 c1 = cur.cost + dC1, g1 = cur.G_int + dG1, e1 = cur.E_int + dE1;

                    // Candidate ejected positions: disrupted neighborhood around b1 and a1
                    int cand_e[6] = {b1 - 1, b1 + 1, a1 - 1, a1, a1 + 1, b1};
                    int best_i2 = -1, best_j2 = -1, best_k2 = -1;
                    double best_f2 = cur.F + 1e-12;
                    i64 best_c2 = 0, best_g2 = 0, best_e2 = 0;

                    for (int ei = 0; ei < 5; ++ei) {
                        int a2 = cand_e[ei];
                        if (a2 < 1 || a2 > N || a2 == b1) continue;
                        int w = pi[a2];
                        if (ctx.L[w] == ctx.Rb[w]) continue;

                        // Try inserting w to its top cand_out / cand_in targets
                        int lo_lim = min<int>(10, int(ctx.cand_out[w].size()));
                        for (int ci = 0; ci < lo_lim; ++ci) {
                            int p = aux.pos[ctx.cand_out[w][ci]];
                            int b2 = (a2 < p) ? (p - 1) : p;
                            if (b2 == a2 || b2 < ctx.L[w] || b2 > ctx.Rb[w]) continue;
                            int i2, j2, k2;
                            ins_to_rot(a2, b2, i2, j2, k2);
                            ++st.step2_tried;
                            i64 dC2 = ctx.rot_dC(aux, i2, j2, k2);
                            if (c1 + dC2 > B) continue;
                            i64 dG2 = 0, dE2 = 0;
                            ctx.rot_dGE(pi, i2, j2, k2, dG2, dE2);
                            double f2 = ctx.calc_F(c1 + dC2, g1 + dG2, e1 + dE2);
                            if (f2 > best_f2 && ctx.feas_rot(pi, i2, j2, k2)) {
                                best_f2 = f2; best_i2 = i2; best_j2 = j2; best_k2 = k2;
                                best_c2 = c1 + dC2; best_g2 = g1 + dG2; best_e2 = e1 + dE2;
                            }
                        }
                        int li_lim = min<int>(10, int(ctx.cand_in[w].size()));
                        for (int ci = 0; ci < li_lim; ++ci) {
                            int p = aux.pos[ctx.cand_in[w][ci]];
                            int b2 = (a2 < p) ? p : (p + 1);
                            if (b2 == a2 || b2 < ctx.L[w] || b2 > ctx.Rb[w]) continue;
                            int i2, j2, k2;
                            ins_to_rot(a2, b2, i2, j2, k2);
                            ++st.step2_tried;
                            i64 dC2 = ctx.rot_dC(aux, i2, j2, k2);
                            if (c1 + dC2 > B) continue;
                            i64 dG2 = 0, dE2 = 0;
                            ctx.rot_dGE(pi, i2, j2, k2, dG2, dE2);
                            double f2 = ctx.calc_F(c1 + dC2, g1 + dG2, e1 + dE2);
                            if (f2 > best_f2 && ctx.feas_rot(pi, i2, j2, k2)) {
                                best_f2 = f2; best_i2 = i2; best_j2 = j2; best_k2 = k2;
                                best_c2 = c1 + dC2; best_g2 = g1 + dG2; best_e2 = e1 + dE2;
                            }
                        }
                    }

                    if (best_i2 >= 0) {
                        aux.apply_rot(pi, best_i2, best_j2, best_k2, ctx.O_, ctx.Pi_);
                        cur.cost = best_c2; cur.G_int = best_g2; cur.E_int = best_e2; cur.F = best_f2;
                        ++st.improved_moves;
                        any = true;
                        moved_u = true;
                    } else {
                        // Undo step 1: reverse rotation of (i1, j1, k1) is (i1, i1 + k1 - j1, k1)
                        aux.apply_rot(pi, i1, i1 + (k1 - j1), k1, ctx.O_, ctx.Pi_);
                    }
                }
            }
        }
    } else if (mode == 1) {
        // Mode 1: Global Budget-Compensating / Decoupled 2-Step Compound Insertion
        // 1) Collect top-40 feasible DAG/interval "Gain/Near-Miss" insertions (including budget-blocked ones with dF1 > 0!)
        // 2) Collect top-60 feasible DAG/interval "Cost-Saving" insertions (dC2 < 0, minimal dF2 loss per unit cost saved!)
        // 3) Pair them and test exact 2-step sequential execution!
        struct Move1 { int u, a, b; i64 dC, dG, dE; double dF; };
        for (int round = 0; round < 20 && ctx.elap() < dl; ++round) {
            std::vector<Move1> g_moves, c_moves;
            g_moves.reserve(2000);
            c_moves.reserve(2000);
            for (int u = 1; u <= N; ++u) {
                if (ctx.L[u] == ctx.Rb[u]) continue;
                int a = aux.pos[u];
                // Candidate targets for gain/budget-blocked moves
                auto scan_b = [&](int b, bool check_cost_saver) {
                    if (b == a || b < ctx.L[u] || b > ctx.Rb[u]) return;
                    int i1, j1, k1;
                    ins_to_rot(a, b, i1, j1, k1);
                    ++st.step1_tried;
                    i64 dC = ctx.rot_dC(aux, i1, j1, k1);
                    i64 dG = 0, dE = 0;
                    ctx.rot_dGE(pi, i1, j1, k1, dG, dE);
                    double dF = ctx.calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE) - cur.F;
                    if (cur.cost + dC > B && dF > 1e-12 && cur.cost + dC <= B + B / 20) {
                        if (ctx.feas_rot(pi, i1, j1, k1)) g_moves.push_back({u, a, b, dC, dG, dE, dF});
                    }
                    if (check_cost_saver && dC < 0 && dF > -0.025) {
                        if (ctx.feas_rot(pi, i1, j1, k1)) c_moves.push_back({u, a, b, dC, dG, dE, dF});
                    }
                };
                for (int v : ctx.cand_out[u]) {
                    int p = aux.pos[v];
                    scan_b((a < p) ? (p - 1) : p, true);
                }
                for (int v : ctx.cand_in[u]) {
                    int p = aux.pos[v];
                    scan_b((a < p) ? p : (p + 1), true);
                }
                // Also scan local window +/- 16 for cost-saving insertions (towards Smith rank!)
                int lo = max(ctx.L[u], a - 16), hi = min(ctx.Rb[u], a + 16);
                for (int b = lo; b <= hi; ++b) {
                    if (b == a) continue;
                    int i1, j1, k1;
                    ins_to_rot(a, b, i1, j1, k1);
                    i64 dC = ctx.rot_dC(aux, i1, j1, k1);
                    if (dC >= 0) continue;
                    ++st.step1_tried;
                    i64 dG = 0, dE = 0;
                    ctx.rot_dGE(pi, i1, j1, k1, dG, dE);
                    double dF = ctx.calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE) - cur.F;
                    if (dF > -0.02 && ctx.feas_rot(pi, i1, j1, k1)) {
                        c_moves.push_back({u, a, b, dC, dG, dE, dF});
                    }
                }
            }
            if (g_moves.empty() || c_moves.empty()) break;

            std::sort(g_moves.begin(), g_moves.end(), [](const Move1& x, const Move1& y) { return x.dF > y.dF; });
            if (g_moves.size() > 60) g_moves.resize(60);
            // Sort cost-savers by smallest loss per cost saved: (-dF) / (-dC)
            std::sort(c_moves.begin(), c_moves.end(), [](const Move1& x, const Move1& y) {
                double rx = max(0.0, -x.dF) / double(-x.dC);
                double ry = max(0.0, -y.dF) / double(-y.dC);
                return rx < ry;
            });
            if (c_moves.size() > 100) c_moves.resize(100);

            bool found_pair = false;
            for (const auto& m1 : g_moves) {
                if (ctx.elap() >= dl || found_pair) break;
                int a1 = aux.pos[m1.u], b1 = m1.b;
                if (a1 == b1) continue;
                int i1, j1, k1;
                ins_to_rot(a1, b1, i1, j1, k1);
                if (!ctx.feas_rot(pi, i1, j1, k1)) continue;
                i64 dC1 = ctx.rot_dC(aux, i1, j1, k1), dG1 = 0, dE1 = 0;
                ctx.rot_dGE(pi, i1, j1, k1, dG1, dE1);
                aux.apply_rot(pi, i1, j1, k1, ctx.O_, ctx.Pi_);
                i64 c1 = cur.cost + dC1, g1 = cur.G_int + dG1, e1 = cur.E_int + dE1;

                int bi2 = -1, bj2 = -1, bk2 = -1;
                double bf2 = cur.F + 1e-12;
                i64 bc2 = 0, bg2 = 0, be2 = 0;
                for (const auto& m2 : c_moves) {
                    if (m2.u == m1.u) continue;
                    int a2 = aux.pos[m2.u];
                    // Try original target b2 and adjusted +/-1
                    int b2 = clamp(m2.b, ctx.L[m2.u], ctx.Rb[m2.u]);
                    if (a2 == b2) continue;
                    int i2, j2, k2;
                    ins_to_rot(a2, b2, i2, j2, k2);
                    ++st.step2_tried;
                    i64 dC2 = ctx.rot_dC(aux, i2, j2, k2);
                    if (c1 + dC2 > B) continue;
                    i64 dG2 = 0, dE2 = 0;
                    ctx.rot_dGE(pi, i2, j2, k2, dG2, dE2);
                    double f2 = ctx.calc_F(c1 + dC2, g1 + dG2, e1 + dE2);
                    if (f2 > bf2 && ctx.feas_rot(pi, i2, j2, k2)) {
                        bf2 = f2; bi2 = i2; bj2 = j2; bk2 = k2;
                        bc2 = c1 + dC2; bg2 = g1 + dG2; be2 = e1 + dE2;
                    }
                }
                if (bi2 >= 0) {
                    aux.apply_rot(pi, bi2, bj2, bk2, ctx.O_, ctx.Pi_);
                    cur.cost = bc2; cur.G_int = bg2; cur.E_int = be2; cur.F = bf2;
                    ++st.improved_moves;
                    found_pair = true;
                } else {
                    aux.apply_rot(pi, i1, i1 + (k1 - j1), k1, ctx.O_, ctx.Pi_);
                }
            }
            if (!found_pair) break;
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    u64 tot_evals = st.step1_tried + st.step2_tried;
    st.ns_per_eval = (tot_evals > 0) ? (st.elapsed_ms * 1e6 / double(tot_evals)) : 0.0;
    EvalMetrics ex = ctx.eval_ex(pi);
    st.valid = ctx.verify_valid(pi);
    st.final_pts = calc_points(ctx.data, ex);
    st.delta_pts = st.final_pts - base_pts;
    return st;
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::fprintf(stderr, "Usage: %s <instance.in> <v05_tour.sol>\n", argv[0]);
        return 1;
    }
    ProblemData data = read_instance_file(argv[1]);
    Vi pi0 = read_tour_file(argv[2], data.N);

    Ctx ctx(data);
    ctx.preprocess();
    EvalMetrics m0 = ctx.eval_ex(pi0);
    // Rebuild candidates using v05's actual G (same as Hungarian #2)
    ctx.rebuild_candidates(double(m0.G_int) * 1e-3);
    double pts0 = calc_points(data, m0);

    std::printf("INSTANCE=%s N=%d M=%d rho_B=%.4f cost/B=%.4f v05_pts=%.6f valid=%d\n",
                argv[1], data.N, data.M, ctx.rho_B, double(m0.cost) / double(data.B), pts0, int(ctx.verify_valid(pi0)));

    // Lever 1: Multi-Spot DP tests (K=12 & K=13, strategies 0=GlobalWeak, 1=RegionalBand, 2=CandCoupled)
    for (int K : {12, 13}) {
        for (int strat = 0; strat <= 2; ++strat) {
            auto st = run_lever1_multispot(ctx, pi0, K, strat, 0.35);
            const char* sname = (strat == 0) ? "GlobalWeak" : (strat == 1 ? "RegionalBand" : "CandCoupled");
            std::printf("  L1_MSDP K=%2d %-12s | dPts=%+8.5f | imp=%2d | solves=%3d | time=%6.1fms | dpRAM=%.2fMB | ok=%d\n",
                        K, sname, st.delta_pts, st.improved_calls, st.solves, st.elapsed_ms, st.dp_mem_mb, int(st.valid));
        }
    }

    // Lever 3: Ejection Chain tests (mode 0 = NeighborEject, mode 1 = BudgetCompPair)
    for (int mode = 0; mode <= 1; ++mode) {
        auto st = run_lever3_ejection(ctx, pi0, mode, 0.35);
        const char* mname = (mode == 0) ? "NeighborEject" : "BudgetCompPair";
        std::printf("  L3_EJECT %-14s   | dPts=%+8.5f | imp=%2d | s1=%6llu s2=%7llu | %5.1fns/ev | time=%6.1fms | ok=%d\n",
                    mname, st.delta_pts, st.improved_moves,
                    (unsigned long long)st.step1_tried, (unsigned long long)st.step2_tried,
                    st.ns_per_eval, st.elapsed_ms, int(st.valid));
    }

    std::printf("  PEAK_WS_MB=%.2f\n", peak_mem_mb());
    return 0;
}
