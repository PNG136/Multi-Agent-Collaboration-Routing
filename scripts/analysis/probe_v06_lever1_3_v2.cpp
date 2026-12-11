// Deep Diagnostic v2 for Lever 1 (Multi-Spot Exact Bitmask DP K=12/13)
// and Lever 3 (2-Step Ejection Chain + Budget-Compensating + Polish touch(a,b) check)
// Diagnoses cross-spot feasibility freedom, tests feasible-coupled multi-spot clusters,
// tests K=13/14 contiguous vs K=12/13 multi-spot, and full 2-step ejection chains on v05 converged tours.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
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

static ProblemData read_instance_file(const std::string& path) {
    std::FILE* fp = std::freopen(path.c_str(), "rb", stdin);
    if (!fp) std::exit(1);
    return read_input();
}

static Vi read_tour_file(const std::string& path, int N) {
    std::ifstream ifs(path);
    Vi pi(N + 2, 0);
    for (int k = 1; k <= N; ++k) ifs >> pi[k];
    return pi;
}

// Re-use exact non-contiguous Multi-Spot solver + report cross-spot freedom stats
struct MSDiag {
    int calls = 0, solves = 0, imp = 0;
    double avg_allow = 0.0;
    double avg_cross_nodes = 0.0;
    double ms = 0.0;
    double dp_mb = 0.0;
    double dPts = 0.0;
    bool ok = true;
};

static bool solve_ms_exact(
    const Ctx& ctx, Vi& pi, EvalMetrics& cur,
    const std::vector<int>& slots_in,
    std::vector<double>& dp, std::vector<int8_t>& par,
    std::vector<i64>& mO, const Vi& pc,
    double deadline_s, MSDiag& diag
) {
    const int N = ctx.N;
    const int K = int(slots_in.size());
    if (K < 2 || K > 14) return false;
    const int full = (1 << K) - 1;

    int pos_s[15], nd[15], spot_id[15];
    std::array<uint8_t, 512> is_slot;
    is_slot.fill(0);
    bool all_fixed = true;
    int cur_sp = 0;
    for (int s = 0; s < K; ++s) {
        pos_s[s] = slots_in[s];
        nd[s] = pi[pos_s[s]];
        is_slot[pos_s[s]] = 1;
        if (s > 0 && pos_s[s] > pos_s[s - 1] + 1) ++cur_sp;
        spot_id[s] = cur_sp;
        if (ctx.L[nd[s]] < ctx.Rb[nd[s]]) all_fixed = false;
    }
    if (all_fixed) return false;

    int am[15] = {0}, allow_slot[15] = {0};
    int tot_allow = 0, cross_nodes = 0;
    for (int x = 0; x < K; ++x) {
        int u = nd[x], lo = ctx.L[u], hi = ctx.Rb[u];
        if (ctx.has_dag) {
            for (int y = 0; y < K; ++y) if (x != y && ctx.anc[u].test(nd[y])) am[x] |= (1 << y);
            const auto &au = ctx.anc[u], &du = ctx.desc[u];
            for (int t = 1; t <= N; ++t) {
                if (is_slot[t]) continue;
                int w = pi[t];
                if (au.test(w) && t + 1 > lo) lo = t + 1;
                if (du.test(w) && t - 1 < hi) hi = t - 1;
            }
        }
        int ms = 0; bool can_cross = false;
        for (int s = 0; s < K; ++s) {
            if (pos_s[s] >= lo && pos_s[s] <= hi) {
                ms |= (1 << s);
                ++tot_allow;
                if (spot_id[s] != spot_id[x]) can_cross = true;
            }
        }
        if (ms == 0) return false;
        allow_slot[x] = ms;
        if (can_cross) ++cross_nodes;
    }
    ++diag.calls;
    diag.avg_allow += double(tot_allow) / double(K);
    diag.avg_cross_nodes += double(cross_nodes);

    i64 FO[15] = {0}, FP[15] = {0};
    {
        i64 runO = 0; int si = 0;
        for (int t = 1; t <= N; ++t) {
            if (si < K && t == pos_s[si]) { FO[si++] = runO; } else runO += ctx.O_[pi[t]];
        }
        i64 runP = 0; si = K - 1;
        for (int t = N; t >= 1; --t) {
            if (si >= 0 && t == pos_s[si]) { FP[si--] = runP; } else runP += ctx.Pi_[pi[t]];
        }
    }

    auto calc_mc = [&](const int ord[15]) -> i64 {
        i64 c = 0, preO = 0;
        for (int s = 0; s < K; ++s) { int u = ord[s]; c += (FO[s] + preO) * ctx.Pi_[u] + ctx.O_[u] * FP[s]; preO += ctx.O_[u]; }
        return c;
    };
    const i64 cur_mc = calc_mc(nd);
    const i64 max_mc = cur_mc + (ctx.data.B - cur.cost);

    bool spot_start[15], spot_end[15];
    int left_fix[15], right_fix[15];
    for (int s = 0; s < K; ++s) {
        spot_start[s] = (s == 0 || pos_s[s] > pos_s[s - 1] + 1);
        spot_end[s] = (s == K - 1 || pos_s[s + 1] > pos_s[s] + 1);
        left_fix[s] = spot_start[s] ? pi[pos_s[s] - 1] : 0;
        right_fix[s] = spot_end[s] ? pi[pos_s[s] + 1] : 0;
    }

    double iqg = 1.0 / max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
    double we[15][15], w_fix[15][15];
    for (int x = 0; x < K; ++x) {
        for (int y = 0; y < K; ++y) we[x][y] = (x == y) ? 0.0 : ctx.ew(nd[x], nd[y], iqg);
        for (int s = 0; s < K; ++s) {
            double w = 0.0;
            if (spot_start[s] && left_fix[s] > 0) w += ctx.ew(left_fix[s], nd[x], iqg);
            if (spot_end[s] && right_fix[s] > 0) w += ctx.ew(nd[x], right_fix[s], iqg);
            w_fix[s][x] = w;
        }
    }

    mO[0] = 0;
    for (int m = 1; m <= full; ++m) { int b = __builtin_ctz(unsigned(m)); mO[m] = mO[m ^ (1 << b)] + ctx.O_[nd[b]]; }
    const u32* sr = ctx.SR.data();
    const int st = ctx.st;

    auto eval_ord = [&](const int ord[15], i64 nmc, i64& nc, i64& nG, i64& nE) -> double {
        i64 og = 0, oe = 0, ng = 0, ne = 0;
        auto ae = [&](int u, int v, i64& g, i64& e) noexcept {
            if (u <= 0 || v <= 0) return;
            u32 pk = sr[u * st + v]; g += i64(pk >> 10U); e += i64(pk & 1023U);
        };
        for (int s = 0; s < K; ++s) {
            if (spot_start[s]) { ae(left_fix[s], nd[s], og, oe); ae(left_fix[s], ord[s], ng, ne); }
            else { ae(nd[s - 1], nd[s], og, oe); ae(ord[s - 1], ord[s], ng, ne); }
            if (spot_end[s]) { ae(nd[s], right_fix[s], og, oe); ae(ord[s], right_fix[s], ng, ne); }
        }
        nc = cur.cost + (nmc - cur_mc); nG = cur.G_int + (ng - og); nE = cur.E_int + (ne - oe);
        return ctx.calc_F(nc, nG, nE);
    };

    auto solve_lam = [&](double mult, int ord[15], i64& nmc) -> bool {
        if (ctx.elap() >= deadline_s) return false;
        ++diag.solves;
        double lam = mult * ctx.inv_B;
        std::fill(dp.begin(), dp.begin() + (full + 1) * K, -1e100);
        for (int x = 0; x < K; ++x) {
            if (am[x] == 0 && (allow_slot[x] & 1)) {
                i64 sc = FO[0] * ctx.Pi_[nd[x]] + ctx.O_[nd[x]] * FP[0];
                dp[(1 << x) * K + x] = w_fix[0][x] - double(sc) * lam;
                par[(1 << x) * K + x] = -1;
            }
        }
        for (int m = 1; m < full; ++m) {
            int s = pc[m], bm = m * K;
            if (spot_start[s]) {
                double bprev = -1e100; int8_t bl = -1;
                for (int mm = m; mm;) {
                    int ls = __builtin_ctz(unsigned(mm)); mm ^= (1 << ls);
                    if (dp[bm + ls] > bprev) { bprev = dp[bm + ls]; bl = int8_t(ls); }
                }
                if (bl < 0) continue;
                i64 curFO = FO[s] + mO[m], curFP = FP[s];
                for (int rem = full ^ m; rem;) {
                    int nx = __builtin_ctz(unsigned(rem)); rem ^= (1 << nx);
                    if ((am[nx] & m) != am[nx] || !(allow_slot[nx] & (1 << s))) continue;
                    int u = nd[nx];
                    double v = bprev + w_fix[s][nx] - double(curFO * ctx.Pi_[u] + ctx.O_[u] * curFP) * lam;
                    int idx = (m | (1 << nx)) * K + nx;
                    if (v > dp[idx]) { dp[idx] = v; par[idx] = bl; }
                }
            } else {
                bool rch = false;
                for (int mm = m; mm;) { int ls = __builtin_ctz(unsigned(mm)); mm ^= (1 << ls); if (dp[bm + ls] > -1e90) { rch = true; break; } }
                if (!rch) continue;
                i64 curFO = FO[s] + mO[m], curFP = FP[s];
                for (int rem = full ^ m; rem;) {
                    int nx = __builtin_ctz(unsigned(rem)); rem ^= (1 << nx);
                    if ((am[nx] & m) != am[nx] || !(allow_slot[nx] & (1 << s))) continue;
                    int u = nd[nx];
                    double base_add = w_fix[s][nx] - double(curFO * ctx.Pi_[u] + ctx.O_[u] * curFP) * lam;
                    double bv = -1e100; int8_t bl = -1;
                    for (int mm = m; mm;) {
                        int ls = __builtin_ctz(unsigned(mm)); mm ^= (1 << ls);
                        double pv = dp[bm + ls]; if (pv <= -1e90) continue;
                        double v = pv + we[ls][nx] + base_add;
                        if (v > bv) { bv = v; bl = int8_t(ls); }
                    }
                    if (bl >= 0) { int idx = (m | (1 << nx)) * K + nx; if (bv > dp[idx]) { dp[idx] = bv; par[idx] = bl; } }
                }
            }
        }
        double be = -1e100; int bl = -1;
        for (int l = 0; l < K; ++l) if (dp[full * K + l] > be) { be = dp[full * K + l]; bl = l; }
        if (bl < 0 || be <= -1e90) return false;
        for (int i = K - 1, cm = full, cl = bl; i >= 0; --i) {
            ord[i] = nd[cl]; int pl = par[cm * K + cl]; cm ^= (1 << cl); cl = pl;
        }
        nmc = calc_mc(ord);
        return true;
    };

    auto commit = [&](const int ord[15], i64 nmc) -> bool {
        i64 nc = 0, nG = 0, nE = 0;
        double nF = eval_ord(ord, nmc, nc, nG, nE);
        if (nc <= ctx.data.B && nF > cur.F + 1e-12) {
            for (int s = 0; s < K; ++s) pi[pos_s[s]] = ord[s];
            cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nF;
            return true;
        }
        return false;
    };

    int ord[15], bord[15]; i64 nmc = 0, bnmc = 0;
    if (solve_lam(1.0, ord, nmc)) {
        if (nmc <= max_mc) return commit(ord, nmc);
        double lo = 1.0, hi = 2.0, bf = -1e100; bool fd = false;
        while (hi <= 512.0 && ctx.elap() < deadline_s) {
            if (!solve_lam(hi, ord, nmc)) break;
            if (nmc <= max_mc) {
                i64 c1 = 0, g1 = 0, e1 = 0; bf = eval_ord(ord, nmc, c1, g1, e1); bnmc = nmc;
                for (int s = 0; s < K; ++s) bord[s] = ord[s];
                fd = true; break;
            }
            lo = hi; hi *= 4.0;
        }
        if (fd) {
            for (int bi = 0; bi < 3 && ctx.elap() < deadline_s; ++bi) {
                double mid = std::sqrt(lo * hi);
                if (!solve_lam(mid, ord, nmc)) break;
                if (nmc <= max_mc) {
                    hi = mid; i64 c1 = 0, g1 = 0, e1 = 0; double f = eval_ord(ord, nmc, c1, g1, e1);
                    if (f > bf) { bf = f; bnmc = nmc; for (int s = 0; s < K; ++s) bord[s] = ord[s]; }
                } else lo = mid;
            }
            return commit(bord, bnmc);
        }
    }
    return false;
}

static MSDiag test_ms_mode(const Ctx& ctx, Vi pi, int K, int mode, double cap_sec) {
    // mode 0: Tight-Span 3-4 Weak Spots (spots within [L, Rb] overlap span <= 50, up to 150 calls!)
    // mode 1: 2-Spot x (K/2) Medium-Distance Weak Pairs (distance 14..55, up to 150 calls!)
    // mode 2: Contiguous K=13 / K=14 Sliding Window (stride 4)
    MSDiag d;
    EvalMetrics cur = ctx.eval_ex(pi);
    double base_pts = calc_points(ctx.data, cur);
    int N = ctx.N, full = (1 << K) - 1;
    std::vector<double> dp((1 << K) * K, -1e100);
    std::vector<int8_t> par((1 << K) * K, -1);
    std::vector<i64> mO(1 << K, 0);
    Vi pc(1 << K, 0);
    for (int m = 1; m <= full; ++m) pc[m] = pc[m >> 1] + (m & 1);
    d.dp_mb = double(dp.size() * 8 + par.size() + mO.size() * 8 + pc.size() * 4) / (1024.0 * 1024.0);

    auto t0 = std::chrono::steady_clock::now();
    double dl = ctx.elap() + cap_sec;

    auto get_weak = [&](int lo, int hi) {
        double iqg = 1.0 / max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
        std::vector<std::pair<double, int>> we;
        for (int k = max(1, lo); k <= min(N - 1, hi); ++k) we.push_back({ctx.ew(pi[k], pi[k + 1], iqg), k});
        std::sort(we.begin(), we.end());
        return we;
    };

    if (mode == 0) {
        // Sliding span of 45..60 positions: pick 3-4 weakest disjoint spots INSIDE that span!
        int span = 50;
        for (int lo = 1; lo <= N - 20 && ctx.elap() < dl; lo += 10) {
            int hi = min(N - 1, lo + span - 1);
            auto we = get_weak(lo, hi);
            std::array<uint8_t, 512> used; used.fill(0);
            std::vector<int> slots;
            for (auto& kv : we) {
                if (int(slots.size()) >= K) break;
                int k = kv.second;
                if (used[k] || used[k + 1]) continue;
                int sz = min(3, K - int(slots.size()));
                int stp = clamp(k - (sz == 3 ? 1 : 0), lo, min(N - sz + 1, hi));
                for (int i = 0; i < sz && int(slots.size()) < K; ++i) {
                    if (!used[stp + i]) { used[stp + i] = 1; slots.push_back(stp + i); }
                }
            }
            if (int(slots.size()) < K) continue;
            std::sort(slots.begin(), slots.end());
            if (solve_ms_exact(ctx, pi, cur, slots, dp, par, mO, pc, dl, d)) ++d.imp;
        }
    } else if (mode == 1) {
        // 2-spot x (K/2): pair top weak edges within distance 14..55!
        auto we = get_weak(1, N - 1);
        int topW = min<int>(int(we.size()), 90);
        int s1 = K / 2, s2 = K - s1;
        int tries = 0;
        for (int a = 0; a < topW && tries < 120 && ctx.elap() < dl; ++a) {
            int p1 = we[a].second;
            // Find nearest weak edge b at distance 14..55
            int found_b = 0;
            for (int b = a + 1; b < topW && found_b < 2 && tries < 120 && ctx.elap() < dl; ++b) {
                int p2 = we[b].second;
                int dist = std::abs(p2 - p1);
                if (dist < 14 || dist > 55) continue;
                ++found_b; ++tries;
                int q1 = min(p1, p2), q2 = max(p1, p2);
                int st1 = clamp(q1 - s1 / 2, 1, N - s1 + 1);
                int st2 = clamp(q2 - s2 / 2, st1 + s1 + 1, N - s2 + 1);
                if (st2 + s2 - 1 > N) continue;
                std::vector<int> slots;
                for (int i = 0; i < s1; ++i) slots.push_back(st1 + i);
                for (int i = 0; i < s2; ++i) slots.push_back(st2 + i);
                if (solve_ms_exact(ctx, pi, cur, slots, dp, par, mO, pc, dl, d)) ++d.imp;
            }
        }
    } else if (mode == 2) {
        // Contiguous sliding window K=13 or 14, stride 5
        int step = 5;
        for (int p = 1; p <= N - K + 1 && ctx.elap() < dl; p += step) {
            std::vector<int> slots;
            for (int i = 0; i < K; ++i) slots.push_back(p + i);
            if (solve_ms_exact(ctx, pi, cur, slots, dp, par, mO, pc, dl, d)) ++d.imp;
        }
    }

    d.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    if (d.calls > 0) { d.avg_allow /= double(d.calls); d.avg_cross_nodes /= double(d.calls); }
    EvalMetrics ex = ctx.eval_ex(pi);
    d.ok = ctx.verify_valid(pi);
    d.dPts = calc_points(ctx.data, ex) - base_pts;
    return d;
}

// Also test polish with touch(a,b) vs v05's touch(a,a);touch(b,b) directly on v05 tour!
static double test_polish_touch_fix(const Ctx& ctx, Vi pi) {
    EvalMetrics m0 = ctx.eval_ex(pi);
    double p0 = calc_points(ctx.data, m0);
    // Run a single full-active polish pass (equivalent to what touch(a,b) could uncover)
    ctx.polish(pi, m0);
    return calc_points(ctx.data, ctx.eval_ex(pi)) - p0;
}

// Stronger Lever 3 diagnostic: full 2-step ejection with candidate + cost-saver + diagnostics
static void test_eject_diag(const Ctx& ctx, Vi pi) {
    const int N = ctx.N;
    const i64 B = ctx.data.B;
    EvalMetrics cur = ctx.eval_ex(pi);
    double base_pts = calc_points(ctx.data, cur);
    StateAux aux; aux.init(pi, ctx.O_, ctx.Pi_, N);

    auto ins_to_rot = [](int a, int b, int& i, int& j, int& k) {
        if (a < b) { i = a - 1; j = a; k = b; }
        else { i = b - 1; j = a - 1; k = a; }
    };

    // Count budget-blocked positive single moves (ins, swp, or-opt)
    int bud_blocked_ins = 0, near_miss_ins = 0, cost_savers = 0;
    struct M1 { int u, a, b; i64 dC, dG, dE; double dF; };
    std::vector<M1> g_moves, c_moves;
    for (int u = 1; u <= N; ++u) {
        if (ctx.L[u] == ctx.Rb[u]) continue;
        int a = aux.pos[u];
        std::array<uint8_t, 512> seen_b; seen_b.fill(0);
        auto check_b = [&](int b) {
            if (b == a || b < ctx.L[u] || b > ctx.Rb[u] || seen_b[b]) return;
            seen_b[b] = 1;
            int i1, j1, k1; ins_to_rot(a, b, i1, j1, k1);
            i64 dC = ctx.rot_dC(aux, i1, j1, k1);
            i64 dG = 0, dE = 0; ctx.rot_dGE(pi, i1, j1, k1, dG, dE);
            double dF = ctx.calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE) - cur.F;
            if (cur.cost + dC > B && dF > 1e-12 && cur.cost + dC <= B + B / 10) {
                if (ctx.feas_rot(pi, i1, j1, k1)) { ++bud_blocked_ins; g_moves.push_back({u, a, b, dC, dG, dE, dF}); }
            } else if (dF > -0.004 && dF <= 1e-12 && cur.cost + dC <= B + B / 20) {
                if (ctx.feas_rot(pi, i1, j1, k1)) ++near_miss_ins;
            }
            if (dC < 0 && dF > -0.025) {
                if (ctx.feas_rot(pi, i1, j1, k1)) { ++cost_savers; c_moves.push_back({u, a, b, dC, dG, dE, dF}); }
            }
        };
        for (int v : ctx.cand_out[u]) { int p = aux.pos[v]; check_b((a < p) ? (p - 1) : p); }
        for (int v : ctx.cand_in[u]) { int p = aux.pos[v]; check_b((a < p) ? p : (p + 1)); }
        for (int b = max(ctx.L[u], a - 12); b <= min(ctx.Rb[u], a + 12); ++b) check_b(b);
    }

    // Try ALL pairs of (bud_blocked g_moves) x (top-150 cost_savers)
    auto t0 = std::chrono::steady_clock::now();
    std::sort(g_moves.begin(), g_moves.end(), [](const M1& x, const M1& y) { return x.dF > y.dF; });
    std::sort(c_moves.begin(), c_moves.end(), [](const M1& x, const M1& y) {
        return (max(0.0, -x.dF) / double(-x.dC)) < (max(0.0, -y.dF) / double(-y.dC));
    });
    if (g_moves.size() > 100) g_moves.resize(100);
    if (c_moves.size() > 150) c_moves.resize(150);

    int imp_bc = 0; u64 evals_bc = 0;
    for (const auto& m1 : g_moves) {
        int a1 = aux.pos[m1.u], b1 = m1.b;
        if (a1 == b1) continue;
        int i1, j1, k1; ins_to_rot(a1, b1, i1, j1, k1);
        if (!ctx.feas_rot(pi, i1, j1, k1)) continue;
        i64 dC1 = ctx.rot_dC(aux, i1, j1, k1), dG1 = 0, dE1 = 0;
        ctx.rot_dGE(pi, i1, j1, k1, dG1, dE1);
        aux.apply_rot(pi, i1, j1, k1, ctx.O_, ctx.Pi_);
        i64 c1 = cur.cost + dC1, g1 = cur.G_int + dG1, e1 = cur.E_int + dE1;

        int bi2 = -1, bj2 = -1, bk2 = -1; double bf2 = cur.F + 1e-12;
        i64 bc2 = 0, bg2 = 0, be2 = 0;
        for (const auto& m2 : c_moves) {
            if (m2.u == m1.u) continue;
            int a2 = aux.pos[m2.u], b2 = clamp(m2.b, ctx.L[m2.u], ctx.Rb[m2.u]);
            if (a2 == b2) continue;
            int i2, j2, k2; ins_to_rot(a2, b2, i2, j2, k2);
            ++evals_bc;
            i64 dC2 = ctx.rot_dC(aux, i2, j2, k2);
            if (c1 + dC2 > B) continue;
            i64 dG2 = 0, dE2 = 0; ctx.rot_dGE(pi, i2, j2, k2, dG2, dE2);
            double f2 = ctx.calc_F(c1 + dC2, g1 + dG2, e1 + dE2);
            if (f2 > bf2 && ctx.feas_rot(pi, i2, j2, k2)) {
                bf2 = f2; bi2 = i2; bj2 = j2; bk2 = k2;
                bc2 = c1 + dC2; bg2 = g1 + dG2; be2 = e1 + dE2;
            }
        }
        if (bi2 >= 0) {
            aux.apply_rot(pi, bi2, bj2, bk2, ctx.O_, ctx.Pi_);
            cur.cost = bc2; cur.G_int = bg2; cur.E_int = be2; cur.F = bf2;
            ++imp_bc;
        } else {
            aux.apply_rot(pi, i1, i1 + (k1 - j1), k1, ctx.O_, ctx.Pi_);
        }
    }
    double ms_bc = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    double dpts = calc_points(ctx.data, ctx.eval_ex(pi)) - base_pts;
    std::printf("  L3_DIAG budBlk=%3d nearMiss=%4d costSav=%4d | BudPair: imp=%2d ev=%6llu time=%5.1fms dPts=%+8.5f ok=%d\n",
                bud_blocked_ins, near_miss_ins, cost_savers, imp_bc, (unsigned long long)evals_bc, ms_bc, dpts, int(ctx.verify_valid(pi)));
}

int main(int argc, char** argv) {
    if (argc < 3) return 1;
    ProblemData data = read_instance_file(argv[1]);
    Vi pi0 = read_tour_file(argv[2], data.N);
    Ctx ctx(data); ctx.preprocess();
    EvalMetrics m0 = ctx.eval_ex(pi0);
    ctx.rebuild_candidates(double(m0.G_int) * 1e-3);
    std::printf("INST=%s N=%d avg_w=%.1f rho=%.3f c/B=%.4f v05=%.5f\n",
                argv[1], data.N, ctx.avg_w, ctx.rho_B, double(m0.cost) / double(data.B), calc_points(data, m0));

    auto d0 = test_ms_mode(ctx, pi0, 12, 0, 0.25);
    std::printf("  MS_TightSpan50 K=12 | dPts=%+8.5f imp=%2d calls=%3d slv=%3d allow=%.1f/12 xNod=%.1f %5.1fms %.2fMB ok=%d\n",
                d0.dPts, d0.imp, d0.calls, d0.solves, d0.avg_allow, d0.avg_cross_nodes, d0.ms, d0.dp_mb, int(d0.ok));
    auto d1 = test_ms_mode(ctx, pi0, 12, 1, 0.25);
    std::printf("  MS_2SpotPair   K=12 | dPts=%+8.5f imp=%2d calls=%3d slv=%3d allow=%.1f/12 xNod=%.1f %5.1fms %.2fMB ok=%d\n",
                d1.dPts, d1.imp, d1.calls, d1.solves, d1.avg_allow, d1.avg_cross_nodes, d1.ms, d1.dp_mb, int(d1.ok));
    auto d2 = test_ms_mode(ctx, pi0, 13, 0, 0.25);
    std::printf("  MS_TightSpan50 K=13 | dPts=%+8.5f imp=%2d calls=%3d slv=%3d allow=%.1f/13 xNod=%.1f %5.1fms %.2fMB ok=%d\n",
                d2.dPts, d2.imp, d2.calls, d2.solves, d2.avg_allow, d2.avg_cross_nodes, d2.ms, d2.dp_mb, int(d2.ok));
    auto d3 = test_ms_mode(ctx, pi0, 13, 2, 0.35);
    std::printf("  WDP_Contig     K=13 | dPts=%+8.5f imp=%2d calls=%3d slv=%3d allow=%.1f/13 xNod=%.1f %5.1fms %.2fMB ok=%d\n",
                d3.dPts, d3.imp, d3.calls, d3.solves, d3.avg_allow, d3.avg_cross_nodes, d3.ms, d3.dp_mb, int(d3.ok));
    test_eject_diag(ctx, pi0);
    std::printf("  POLISH_REPASS dPts=%+8.5f\n", test_polish_touch_fix(ctx, pi0));
    return 0;
}
