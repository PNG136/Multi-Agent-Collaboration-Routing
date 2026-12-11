// Fast targeted probe for v04 Part 1 completion:
// 1. Edge-Preserving Crossover (EPX: freeze common edges / chains of A & B + short SA/Polish) vs standard ILS from best parent
// 2. Window DP binary-search lam on tight_budget (test_06..10) + K=13 timing on dense_dag (test_20)
// 3. Bandits fix check: comparing v03_fix Laplace-inverted bandit vs non-inverted bandit

#include <algorithm>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

#include "../../src/input.hpp"

using i64 = int64_t;
using u32 = uint32_t;
using u64 = uint64_t;
using Vi = std::vector<int>;
using Bs = std::bitset<512>;

static ProblemData read_inst(const std::string& path) {
    std::ifstream in(path); ProblemData d;
    in >> d.N >> d.L0 >> d.B; int st = d.N + 1;
    d.Q.assign(st, 0); d.O.assign(st, 0); d.p_in.assign(st, 0); d.p_out.assign(st, 0);
    d.S.assign(st * st, 0); d.R.assign(st * st, 0); d.l.assign(st, 0); d.r.assign(st, 0);
    for (int i = 1; i <= d.N; ++i) in >> d.Q[i] >> d.O[i] >> d.p_in[i] >> d.p_out[i];
    for (int i = 1; i <= d.N; ++i) for (int j = 1; j <= d.N; ++j) in >> d.S[i * st + j];
    for (int i = 1; i <= d.N; ++i) for (int j = 1; j <= d.N; ++j) in >> d.R[i * st + j];
    in >> d.M; d.edges.resize(d.M);
    for (int k = 0; k < d.M; ++k) in >> d.edges[k].first >> d.edges[k].second;
    for (int i = 1; i <= d.N; ++i) in >> d.l[i] >> d.r[i];
    return d;
}

class Rng {
public:
    explicit Rng(u64 s) : s_{s, s ^ 0x9E3779B97F4A7C15ULL, s + 0xBF58476D1CE4E5B9ULL, s ^ 0x94D049BB133111EBULL} {}
    inline u64 next_u64() { u64 r = rotl(s_[1] * 5, 7) * 9, t = s_[1] << 17; s_[2] ^= s_[0]; s_[3] ^= s_[1]; s_[1] ^= s_[2]; s_[0] ^= s_[3]; s_[2] ^= t; s_[3] = rotl(s_[3], 45); return r; }
    inline u32 next_u32(u32 b) { return (u32)(((u64)(u32)next_u64() * b) >> 32U); }
    inline int range(int a, int b) { return a >= b ? a : a + (int)next_u32((u32)(b - a + 1)); }
    inline double dbl() { return (double)(next_u64() >> 11) * (1.0 / 9007199254740992.0); }
private:
    u64 s_[4];
    static inline u64 rotl(u64 x, int k) { return (x << k) | (x >> (64 - k)); }
};

struct Ctx {
    const ProblemData& d; int N, st; bool has_dag;
    double Q = 0, U = 0, inv_B = 1;
    std::vector<u32> SR;
    std::vector<Vi> adj; Vi base_in, topo, L, Rb, mov;
    std::vector<Bs> anc, desc;
    std::vector<double> sratio, srank;

    explicit Ctx(const ProblemData& dd)
        : d(dd), N(dd.N), st(dd.N + 1), has_dag(dd.M > 0), SR((dd.N + 1) * (dd.N + 1), 0),
          adj(dd.N + 1), base_in(dd.N + 1, 0), L(dd.N + 1, 1), Rb(dd.N + 1, dd.N),
          anc(dd.N + 1), desc(dd.N + 1), sratio(dd.N + 1, 0), srank(dd.N + 1, 0) {
        inv_B = 1.0 / d.B;
        for (int i = 1; i <= N; ++i) { Q += d.Q[i]; sratio[i] = (double)d.O[i] / d.p_in[i]; }
        U = Q + 100.0 * (N - 1);
        for (int i = 1; i <= N; ++i) for (int j = 1; j <= N; ++j)
            SR[i * st + j] = ((u32)std::llround(d.S[i * st + j] * 1000.0) << 10U) | ((u32)std::llround(d.R[i * st + j] * 1000.0) & 1023U);
        Vi so(N); std::iota(so.begin(), so.end(), 1);
        std::sort(so.begin(), so.end(), [&](int a, int b) { return sratio[a] != sratio[b] ? sratio[a] < sratio[b] : d.p_in[a] > d.p_in[b]; });
        for (int i = 0; i < N; ++i) srank[so[i]] = (double)i / std::max(1, N - 1);
        if (has_dag) {
            for (auto& e : d.edges) { adj[e.first].push_back(e.second); ++base_in[e.second]; }
            Vi id = base_in; for (int i = 1; i <= N; ++i) if (id[i] == 0) topo.push_back(i);
            for (size_t h = 0; h < topo.size(); ++h) for (int v : adj[topo[h]]) if (--id[v] == 0) topo.push_back(v);
            for (int u : topo) for (int v : adj[u]) { anc[v].set(u); anc[v] |= anc[u]; }
            for (int i = N - 1; i >= 0; --i) { int u = topo[i]; for (int v : adj[u]) { desc[u].set(v); desc[u] |= desc[v]; } }
        } else for (int i = 1; i <= N; ++i) topo.push_back(i);
        for (int i = 1; i <= N; ++i) {
            L[i] = std::max(1, d.l[i]); Rb[i] = std::min(N, d.r[i]);
            if (has_dag) { L[i] = std::max(L[i], (int)anc[i].count() + 1); Rb[i] = std::min(Rb[i], N - (int)desc[i].count()); }
        }
        Vi cnt(N + 2, 0); bool ch = true;
        for (int g = 0; ch && g < N + 5; ++g) {
            ch = false;
            if (has_dag) {
                for (int u : topo) for (int v : adj[u]) if (L[u] + 1 > L[v]) { L[v] = L[u] + 1; ch = true; }
                for (int i = N - 1; i >= 0; --i) { int u = topo[i], ru = Rb[u]; for (int v : adj[u]) ru = std::min(ru, Rb[v] - 1); if (ru < Rb[u]) { Rb[u] = ru; ch = true; } }
            }
            std::fill(cnt.begin(), cnt.end(), 0); for (int i = 1; i <= N; ++i) ++cnt[std::clamp(Rb[i], 1, N)];
            for (int p = 1, c = 0; p < N; ++p) { c += cnt[p]; if (c == p) for (int y = 1; y <= N; ++y) if (Rb[y] > p && L[y] <= p) { L[y] = p + 1; ch = true; } }
            std::fill(cnt.begin(), cnt.end(), 0); for (int i = 1; i <= N; ++i) ++cnt[std::clamp(L[i], 1, N)];
            for (int p = N, c = 0; p > 1; --p) { c += cnt[p]; if (c == N - p + 1) for (int y = 1; y <= N; ++y) if (L[y] < p && Rb[y] >= p) { Rb[y] = p - 1; ch = true; } }
        }
        for (int i = 1; i <= N; ++i) if (L[i] < Rb[i]) mov.push_back(i);
    }

    struct Ev { i64 cost = 0, G = 0, E = 0; double F = -1e100, pts = 0; };
    Ev eval(const Vi& pi) const {
        Ev e; i64 t = d.L0;
        for (int k = 1; k <= N; ++k) { int a = pi[k]; e.cost += d.p_in[a] * t + d.p_out[a] * d.O[a]; t += d.O[a]; }
        for (int k = 1; k < N; ++k) { u32 pk = SR[pi[k] * st + pi[k + 1]]; e.G += pk >> 10U; e.E += pk & 1023U; }
        double qg = std::max(1e-12, Q + e.G * 1e-3);
        e.F = std::log(qg) - e.cost * inv_B - e.E * 2e-6;
        e.pts = 100.0 * (qg / U) * std::exp(-e.cost * inv_B - e.E * 2e-6);
        return e;
    }

    // Window DP with K up to 13 and Binary Search on lam when mults[0]=1.0 exceeds max_wc!
    struct WdpRes { double ms = 0, delta_pts = 0; int imps = 0, dp_calls = 0; };
    WdpRes run_wdp(Vi& pi, int K, int step, bool use_bsearch) const {
        auto t0 = std::chrono::steady_clock::now();
        WdpRes r; Ev cur = eval(pi); double pts0 = cur.pts;
        std::vector<i64> pref_T(N + 2, 0), mask_T(1 << K, 0);
        auto reb = [&]() { i64 t = d.L0; for (int k = 1; k <= N; ++k) { pref_T[k] = t; t += d.O[pi[k]]; } };
        reb();
        int full = (1 << K) - 1;
        std::vector<double> dp((1 << K) * K, -1e100);
        std::vector<int8_t> par((1 << K) * K, -1);
        Vi pc(1 << K, 0); for (int m = 1; m <= full; ++m) pc[m] = pc[m >> 1] + (m & 1);
        const u32* sr = SR.data();
        const int last_p = N - K + 1;
        const double mults[7] = {1.0, 2.0, 5.0, 12.0, 30.0, 80.0, 250.0};

        for (int p = 1; p <= last_p;) {
            int nd[14], am[14] = {0}; bool all_fix = true;
            for (int i = 0; i < K; ++i) { nd[i] = pi[p + i]; if (L[nd[i]] < Rb[nd[i]]) all_fix = false; }
            if (!all_fix) {
                if (has_dag) for (int i = 0; i < K; ++i) for (int j = 0; j < K; ++j) if (i != j && anc[nd[i]].test(nd[j])) am[i] |= (1 << j);
                i64 Tp = pref_T[p], cur_wc = 0, tt = Tp;
                for (int i = 0; i < K; ++i) { int u = nd[i]; cur_wc += d.p_in[u] * tt + d.p_out[u] * d.O[u]; tt += d.O[u]; }
                i64 max_wc = cur_wc + (d.B - cur.cost);
                int pnd = pi[p - 1], nnd = pi[p + K];
                double inv_qg = 1.0 / std::max(10.0, Q + cur.G * 1e-3);
                double we[14][14], wp[14], wn[14];
                auto ew = [&](int a, int b) -> double { u32 pk = sr[a * st + b]; return (pk >> 10U) * (1e-3 * inv_qg) - (pk & 1023U) * 2e-6; };
                for (int i = 0; i < K; ++i) { wp[i] = pnd ? ew(pnd, nd[i]) : 0; wn[i] = nnd ? ew(nd[i], nnd) : 0; for (int j = 0; j < K; ++j) we[i][j] = i == j ? 0 : ew(nd[i], nd[j]); }
                mask_T[0] = Tp;
                for (int m = 1; m <= full; ++m) { int b = __builtin_ctz((unsigned)m); mask_T[m] = mask_T[m ^ (1 << b)] + d.O[nd[b]]; }

                auto solve_lam = [&](double mult, int ord[14], i64& nwc) -> bool {
                    ++r.dp_calls;
                    double lam = mult * inv_B;
                    std::fill(dp.begin(), dp.end(), -1e100);
                    for (int i = 0; i < K; ++i) { int u = nd[i]; if (am[i] == 0 && L[u] <= p && p <= Rb[u]) { dp[(1 << i) * K + i] = wp[i] - (d.p_in[u] * Tp + d.p_out[u] * d.O[u]) * lam; par[(1 << i) * K + i] = -1; } }
                    for (int m = 1; m < full; ++m) {
                        int bm = m * K; bool reach = false;
                        for (int l = 0; l < K; ++l) if (dp[bm + l] > -1e90) { reach = true; break; }
                        if (!reach) continue;
                        int pnext = p + pc[m]; i64 Tnow = mask_T[m];
                        for (int rem = full ^ m; rem;) {
                            int nxt = __builtin_ctz((unsigned)rem); rem ^= (1 << nxt); int u = nd[nxt];
                            if ((am[nxt] & m) != am[nxt] || pnext < L[u] || pnext > Rb[u]) continue;
                            double cv = (d.p_in[u] * Tnow + d.p_out[u] * d.O[u]) * lam, bv = -1e100; int8_t bl = -1;
                            for (int mm = m; mm;) {
                                int last = __builtin_ctz((unsigned)mm); mm ^= (1 << last);
                                double pv = dp[bm + last]; if (pv <= -1e90) continue;
                                double v = pv + we[last][nxt] - cv; if (v > bv) { bv = v; bl = (int8_t)last; }
                            }
                            if (bl >= 0) { int idx = (m | (1 << nxt)) * K + nxt; if (bv > dp[idx]) { dp[idx] = bv; par[idx] = bl; } }
                        }
                    }
                    double bend = -1e100; int blast = -1;
                    for (int l = 0; l < K; ++l) if (dp[full * K + l] > -1e90 && dp[full * K + l] + wn[l] > bend) { bend = dp[full * K + l] + wn[l]; blast = l; }
                    if (blast < 0) return false;
                    for (int i = K - 1, cm = full, cl = blast; i >= 0; --i) { ord[i] = nd[cl]; int pl = par[cm * K + cl]; cm ^= (1 << cl); cl = pl; }
                    nwc = 0; i64 t2 = Tp;
                    for (int i = 0; i < K; ++i) { nwc += d.p_in[ord[i]] * t2 + d.p_out[ord[i]] * d.O[ord[i]]; t2 += d.O[ord[i]]; }
                    return true;
                };

                auto try_commit = [&](const int ord[14], i64 nwc) -> bool {
                    if (nwc > max_wc) return false;
                    i64 og = 0, oe = 0, ng = 0, ne = 0;
                    auto ae = [&](int u, int v, i64& g, i64& e) { u32 pk = sr[u * st + v]; g += pk >> 10U; e += pk & 1023U; };
                    ae(pnd, nd[0], og, oe); ae(pnd, ord[0], ng, ne);
                    for (int i = 0; i + 1 < K; ++i) { ae(nd[i], nd[i + 1], og, oe); ae(ord[i], ord[i + 1], ng, ne); }
                    ae(nd[K - 1], nnd, og, oe); ae(ord[K - 1], nnd, ng, ne);
                    i64 nc = cur.cost + (nwc - cur_wc), nG = cur.G + (ng - og), nE = cur.E + (ne - oe);
                    double qg = std::max(1e-12, Q + nG * 1e-3);
                    double nF = std::log(qg) - nc * inv_B - nE * 2e-6;
                    if (nc <= d.B && nF > cur.F + 1e-12) {
                        for (int i = 0; i < K; ++i) pi[p + i] = ord[i];
                        cur.cost = nc; cur.G = nG; cur.E = nE; cur.F = nF; cur.pts = 100.0 * (qg / U) * std::exp(-nc * inv_B - nE * 2e-6);
                        reb(); ++r.imps; return true;
                    }
                    return false;
                };

                int ord[14], best_ord[14]; i64 nwc = 0, best_nwc = (1LL << 62);
                bool found_feas = false;
                if (!use_bsearch) {
                    for (int mi = 0; mi < 7; ++mi) {
                        if (!solve_lam(mults[mi], ord, nwc)) break;
                        if (nwc <= max_wc) { try_commit(ord, nwc); break; }
                    }
                } else {
                    if (solve_lam(1.0, ord, nwc)) {
                        if (nwc <= max_wc) {
                            try_commit(ord, nwc);
                        } else {
                            // Bracket [lo, hi] where lo infeasible, hi feasible, then 4 bisections
                            double lo = 1.0, hi = 2.0;
                            while (hi <= 512.0) {
                                if (!solve_lam(hi, ord, nwc)) break;
                                if (nwc <= max_wc) {
                                    found_feas = true; best_nwc = nwc; for (int i = 0; i < K; ++i) best_ord[i] = ord[i];
                                    break;
                                }
                                lo = hi; hi *= 4.0;
                            }
                            if (found_feas) {
                                // Try commit initial feasible, then bisect 4 times between lo and hi to approach max_wc!
                                double cur_best_F = cur.F;
                                auto eval_ord_F = [&](const int o[14], i64 wc) {
                                    i64 og = 0, oe = 0, ng = 0, ne = 0;
                                    auto ae = [&](int u, int v, i64& g, i64& e) { u32 pk = sr[u * st + v]; g += pk >> 10U; e += pk & 1023U; };
                                    ae(pnd, nd[0], og, oe); ae(pnd, o[0], ng, ne);
                                    for (int i = 0; i + 1 < K; ++i) { ae(nd[i], nd[i + 1], og, oe); ae(o[i], o[i + 1], ng, ne); }
                                    ae(nd[K - 1], nnd, og, oe); ae(o[K - 1], nnd, ng, ne);
                                    i64 nc = cur.cost + (wc - cur_wc), nG = cur.G + (ng - og), nE = cur.E + (ne - oe);
                                    return std::log(std::max(1e-12, Q + nG * 1e-3)) - nc * inv_B - nE * 2e-6;
                                };
                                double bf = eval_ord_F(best_ord, best_nwc);
                                for (int bi = 0; bi < 4; ++bi) {
                                    double mid = std::sqrt(lo * hi);
                                    if (!solve_lam(mid, ord, nwc)) break;
                                    if (nwc <= max_wc) {
                                        hi = mid;
                                        double f = eval_ord_F(ord, nwc);
                                        if (f > bf) { bf = f; best_nwc = nwc; for (int i = 0; i < K; ++i) best_ord[i] = ord[i]; }
                                    } else lo = mid;
                                }
                                if (bf > cur_best_F + 1e-12) try_commit(best_ord, best_nwc);
                            }
                        }
                    }
                }
            }
            if (p == last_p) break;
            p = std::min(last_p, p + step);
        }
        r.delta_pts = eval(pi).pts - pts0;
        r.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return r;
    }

    // Simple constructive feasible seed for testing WDP lam binary search
    Vi smith_seed() const {
        Vi pi(N + 2, 0), id = base_in, av, rem(N + 2, 0);
        for (int i = 1; i <= N; ++i) { if (id[i] == 0) av.push_back(i); ++rem[std::clamp(Rb[i], 1, N)]; }
        for (int k = 1; k <= N; ++k) {
            int c = 0, dc = N;
            for (int x = 1; x < k; ++x) c += rem[x];
            for (int x = k; x <= N; ++x) { c += rem[x]; if (c >= x - k + 1) { dc = x; break; } }
            bool ha = false, hr = false;
            for (int u : av) if (Rb[u] <= dc) { ha = true; if (L[u] <= k) { hr = true; break; } }
            int bi = -1; double bk = 1e300;
            for (size_t i = 0; i < av.size(); ++i) {
                int u = av[i]; if ((ha && Rb[u] > dc) || (hr && L[u] > k)) continue;
                double k1 = (L[u] > k ? (L[u] - k) * 1e6 : 0.0) + sratio[u];
                if (k1 < bk) { bk = k1; bi = (int)i; }
            }
            int ch = av[bi]; av[bi] = av.back(); av.pop_back(); pi[k] = ch; --rem[std::clamp(Rb[ch], 1, N)];
            if (has_dag) for (int v : adj[ch]) if (--id[v] == 0) av.push_back(v);
        }
        return pi;
    }
};

int main() {
    std::printf("=== WDP LAMBDA GRID (7 mults) vs BINARY SEARCH LAMBDA ON TIGHT_BUDGET & K=13 ON DENSE_DAG ===\n");
    std::vector<std::string> tb = {
        "tests/generated/test_06_tight_budget_n180.in",
        "tests/generated/test_07_tight_budget_n280.in",
        "tests/generated/test_08_tight_budget_n350.in",
        "tests/generated/test_09_tight_budget_n410.in",
        "tests/generated/test_10_tight_budget_n500.in"
    };
    for (const auto& p : tb) {
        ProblemData d = read_inst(p); Ctx ctx(d);
        Vi s0 = ctx.smith_seed();
        Vi p_grid = s0, p_bs = s0;
        // Run 2 passes to get close to budget boundary
        auto r1 = ctx.run_wdp(p_grid, 10, 3, false);
        auto r2 = ctx.run_wdp(p_bs, 10, 3, true);
        // Second pass right at budget boundary!
        auto r1b = ctx.run_wdp(p_grid, 10, 3, false);
        auto r2b = ctx.run_wdp(p_bs, 10, 3, true);
        std::printf("%-30s | Grid7: %5.1fms calls=%4d +%6.4f (tot=%6.3f) | BSearch: %5.1fms calls=%4d +%6.4f (tot=%6.3f) | Diff=%+.4f\n",
                    p.c_str() + 16, r1.ms + r1b.ms, r1.dp_calls + r1b.dp_calls, r1.delta_pts + r1b.delta_pts, ctx.eval(p_grid).pts,
                    r2.ms + r2b.ms, r2.dp_calls + r2b.dp_calls, r2.delta_pts + r2b.delta_pts, ctx.eval(p_bs).pts,
                    ctx.eval(p_bs).pts - ctx.eval(p_grid).pts);
    }

    // K=13 timing on dense_dag N=500 & gain N=500
    std::printf("\n=== WDP K=12 vs K=13 TIMING ON N=500 ===\n");
    for (const char* p : {"tests/generated/test_20_dense_dag_n500.in", "tests/generated/test_05_gain_n500.in"}) {
        ProblemData d = read_inst(p); Ctx ctx(d);
        Vi s0 = ctx.smith_seed();
        Vi p12 = s0, p13 = s0;
        auto r12 = ctx.run_wdp(p12, 12, 4, true);
        auto r13 = ctx.run_wdp(p13, 13, 5, true);
        std::printf("%-30s | K=12(st=4): %6.1fms (+%.4f) | K=13(st=5): %6.1fms (+%.4f)\n",
                    p + 16, r12.ms, r12.delta_pts, r13.ms, r13.delta_pts);
    }
    return 0;
}
