#include <algorithm>
#include <array>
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

struct APResult {
    std::vector<double> alpha; // 1..N+1 (row dual max bound: W(i,j) <= alpha[i] + beta[j])
    std::vector<double> beta;  // 1..N+1 (col dual max bound)
    Vi match_next;             // 1..N -> 1..N or 0 (dummy)
    int start_node = 0;        // node matched from dummy
    double total_w = 0.0;
    int n_subtours = 0;
};

// Solve maximization AP on (N+1)x(N+1) matrix using weight function wf(u, v) for valid_out[u].
// Dummy node is index N+1 (0-based index N).
template <typename WeightFn>
static APResult solve_ap_max(const Ctx& ctx, WeightFn wf) {
    const int N = ctx.N;
    const int sz = N + 1;
    const double INF = 1e100;
    std::vector<double> C(sz * sz, INF);
    double maw = 1.0;
    for (int u = 1; u <= N; ++u) {
        double* row = C.data() + (u - 1) * sz;
        for (int v : ctx.valid_out[u]) {
            double w = wf(u, v);
            row[v - 1] = -w;
            maw = std::max(maw, std::abs(w));
        }
    }
    const double BIG = std::max(100.0, 50.0 * maw * double(N));
    for (double& x : C) if (x >= INF * 0.5) x = BIG;

    bool as = false, ae = false;
    for (int i = 1; i <= N; ++i) {
        if (ctx.Rb[i] == N) { C[(i - 1) * sz + N] = 0.0; ae = true; }
        if (ctx.L[i] == 1) { C[N * sz + (i - 1)] = 0.0; as = true; }
    }
    if (!ae) for (int i = 1; i <= N; ++i) C[(i - 1) * sz + N] = 0.0;
    if (!as) for (int i = 1; i <= N; ++i) C[N * sz + (i - 1)] = 0.0;
    C[N * sz + N] = BIG;

    std::vector<double> up(sz + 1, 0.0), vp(sz + 1, 0.0), mv(sz + 1, 0.0);
    Vi pc(sz + 1, 0), way(sz + 1, 0);
    std::vector<uint8_t> us(sz + 1, 0);

    for (int i = 1; i <= sz; ++i) {
        pc[0] = i; int j0 = 0;
        std::fill(mv.begin(), mv.end(), INF);
        std::fill(us.begin(), us.end(), 0);
        do {
            us[j0] = 1;
            int i0 = pc[j0], j1 = 0;
            const double* rp = C.data() + (i0 - 1) * sz;
            double ui0 = up[i0], delta = INF;
            for (int j = 1; j <= sz; ++j) if (!us[j]) {
                double cv = rp[j - 1] - ui0 - vp[j];
                if (cv < mv[j]) { mv[j] = cv; way[j] = j0; }
                if (mv[j] < delta) { delta = mv[j]; j1 = j; }
            }
            if (j1 == 0) break;
            for (int j = 0; j <= sz; ++j) {
                if (us[j]) { up[pc[j]] += delta; vp[j] -= delta; }
                else mv[j] -= delta;
            }
            j0 = j1;
        } while (pc[j0] != 0);
        while (j0 != 0) { int j1 = way[j0]; pc[j0] = pc[j1]; j0 = j1; }
    }

    APResult res;
    res.alpha.assign(sz + 1, 0.0);
    res.beta.assign(sz + 1, 0.0);
    for (int i = 1; i <= sz; ++i) {
        res.alpha[i] = -up[i]; // since up[i] + vp[j] <= C[i,j] = -W(i,j) => W(i,j) <= -up[i] - vp[j]
        res.beta[i] = -vp[i];
    }
    res.match_next.assign(N + 1, 0);
    for (int j = 1; j <= sz; ++j) {
        int r = pc[j];
        if (r >= 1 && r <= N) {
            if (j <= N) {
                res.match_next[r] = j;
                res.total_w -= C[(r - 1) * sz + (j - 1)];
            } else {
                res.match_next[r] = 0;
            }
        } else if (r == sz && j <= N) {
            res.start_node = j;
        }
    }

    // Count subtour cycles (excluding the open path starting at start_node)
    std::vector<uint8_t> vis(N + 1, 0);
    int cur = res.start_node;
    while (cur >= 1 && cur <= N && !vis[cur]) { vis[cur] = 1; cur = res.match_next[cur]; }
    int cyc = 0;
    for (int i = 1; i <= N; ++i) {
        if (!vis[i]) {
            ++cyc;
            int x = i;
            while (x >= 1 && x <= N && !vis[x]) { vis[x] = 1; x = res.match_next[x]; }
        }
    }
    res.n_subtours = cyc;
    return res;
}

// =========================================================================
// (C1) Dual-Potential Lookahead Beam Search (O(1) dual potential update)
// mode_c1 == 0: Exact v12 Beam baseline (rem_G = (N-k)*const)
// mode_c1 == 1: Dual-S + Dual-R exact lookahead inside safe_log
// mode_c1 == 2: Dual-Combined W(u,v) = ew(u,v) exact A* lookahead
// mode_c1 == 3: Dual-SmithDisp cand_w(u,v) exact A* lookahead (with Smith cost LB)
// =========================================================================
static Ctx::BeamOut run_dual_beam(const ProblemData& data, const Ctx& ctx, int mode_c1, double& elapsed_ms) {
    Ctx::BeamOut out;
    const int N = ctx.N;
    if (N <= 12 || ctx.mov.empty()) return out;

    const auto t0 = std::chrono::steady_clock::now();
    const u32* sr = ctx.SR.data();
    const int st = ctx.st;

    double iqg_ref = 1.0 / std::max(10.0, ctx.Q_sum + std::max(ctx.g_init_ref, 0.85 * ctx.G_ap));
    double ac = ctx.alpha_cost(), bd = ctx.beta_disp();

    // Compute Hungarian dual potentials according to mode_c1
    std::vector<double> aS(N + 2, 0.0), bS(N + 2, 0.0);
    std::vector<double> aR(N + 2, 0.0), bR(N + 2, 0.0);
    std::vector<double> aW(N + 2, 0.0), bW(N + 2, 0.0);
    double init_sumS = 0.0, init_sumR = 0.0, init_sumW = 0.0;

    if (mode_c1 == 1) {
        // Max S AP (in real units) and Min R AP (maximize -R)
        auto apS = solve_ap_max(ctx, [&](int u, int v) { return double(sr[u * st + v] >> 10U) * 1e-3; });
        auto apR = solve_ap_max(ctx, [&](int u, int v) { return -double(sr[u * st + v] & 1023U) * 1e-3; });
        aS = std::move(apS.alpha); bS = std::move(apS.beta);
        aR = std::move(apR.alpha); bR = std::move(apR.beta);
        for (int i = 1; i <= N; ++i) { init_sumS += aS[i] + bS[i]; init_sumR += aR[i] + bR[i]; }
    } else if (mode_c1 == 2) {
        auto apW = solve_ap_max(ctx, [&](int u, int v) { return ctx.ew(u, v, iqg_ref); });
        aW = std::move(apW.alpha); bW = std::move(apW.beta);
        for (int i = 1; i <= N; ++i) init_sumW += aW[i] + bW[i];
    } else if (mode_c1 == 3) {
        auto apW = solve_ap_max(ctx, [&](int u, int v) { return ctx.cand_w(u, v, iqg_ref, ac, bd); });
        aW = std::move(apW.alpha); bW = std::move(apW.beta);
        for (int i = 1; i <= N; ++i) init_sumW += aW[i] + bW[i];
    }

    const int W = (N < 400) ? 192 : 96;
    const int br_lim = 14;
    const double cap_ms = (N < 400) ? 300.0 : 250.0; // generous cap for fair comparison including AP time
    const int nwords = (N + 64) / 64;
    const i64 B = data.B;

    struct BState {
        u64 pl[8] = {0}, rd[8] = {0};
        uint16_t idg[502] = {0}, rR[502] = {0};
        int16_t last = 0;
        i64 c_lb = 0, G = 0, E = 0;
        int iv = 0;
        u64 hv = 0;
        double remS = 0.0, remR = 0.0, remW = 0.0, curW = 0.0;
    };
    struct BCand {
        int si, u;
        i64 clb, nG, nE;
        int niv;
        double sc, nremS, nremR, nremW, ncurW;
        u64 nh;
    };

    Vi s_ord(N + 1, 0), edf_ord(N);
    for (int u = 1; u <= N; ++u) { s_ord[ctx.sidx[u]] = u; edf_ord[u - 1] = u; }
    std::sort(edf_ord.begin(), edf_ord.end(), [&](int a, int b) {
        if (ctx.Rb[a] != ctx.Rb[b]) return ctx.Rb[a] < ctx.Rb[b];
        if (ctx.sratio[a] != ctx.sratio[b]) return ctx.sratio[a] < ctx.sratio[b];
        return a < b;
    });

    i64 C_sm = 0, t_sm = data.L0;
    for (int s = 1; s <= N; ++s) { int u = s_ord[s]; C_sm += ctx.Pi_[u] * t_sm + ctx.Po_[u] * ctx.O_[u]; t_sm += ctx.O_[u]; }

    Rng zr(0x9E3779B97F4A7C15ULL);
    u64 zh[502];
    for (int i = 0; i <= N; ++i) zh[i] = zr.next_u64();

    const double avg_step_S = (N > 1) ? ((0.75 / 0.70) * ctx.g_init_ref / double(N - 1)) : 0.0;
    const double cost_w = 1.0 + 0.6 * clamp((ctx.rho_B - 0.85) / 0.14, 0.0, 1.0);

    Vi bp((N + 1) * W, -1);
    std::vector<int16_t> bn((N + 1) * W, 0);
    std::vector<BState> cb, nb;
    cb.reserve(W); nb.reserve(W);

    BState init{};
    for (int u = 1; u <= N; ++u) {
        init.idg[u] = uint16_t(ctx.base_in[u]);
        if (init.idg[u] == 0) init.rd[u >> 6] |= (1ULL << (u & 63));
        ++init.rR[clamp(ctx.Rb[u], 1, N)];
    }
    init.c_lb = C_sm;
    init.remS = init_sumS;
    init.remR = init_sumR;
    init.remW = init_sumW;
    init.curW = 0.0;
    cb.push_back(init);

    std::vector<BCand> cands;
    cands.reserve(std::size_t(W) * std::size_t(br_lim + 10));
    i64 remO[502], remP[502];
    int pbuf[64];
    std::array<int, 502> pmk; pmk.fill(0);
    int pts = 0;
    std::vector<u64> htk(2048, 0ULL);
    Vi htt(2048, 0);
    int hts = 0;

    bool completed = true;
    for (int k = 1; k <= N; ++k) {
        double el_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        if (el_ms >= cap_ms * 2.0) { completed = false; break; }
        int eW = W, eB = br_lim;
        double rem_G_const = double(N - k) * avg_step_S;
        cands.clear();

        for (int si = 0; si < int(cb.size()); ++si) {
            const BState& stt = cb[si];
            int dc = N;
            for (int d = 1, c = 0; d <= N; ++d) { c += stt.rR[d]; if (d >= k && c >= d - k + 1) { dc = d; break; } }

            remO[0] = 0; remP[0] = 0;
            for (int s = 1; s <= N; ++s) {
                int w = s_ord[s];
                bool is_p = (stt.pl[w >> 6] >> (w & 63)) & 1ULL;
                remO[s] = remO[s - 1] + (is_p ? 0 : ctx.O_[w]);
                remP[s] = remP[s - 1] + (is_p ? 0 : ctx.Pi_[w]);
            }

            bool ha = false, hr = false;
            for (int w = 0; w < nwords; ++w) {
                u64 rw = stt.rd[w];
                while (rw) {
                    int b = __builtin_ctzll(rw); rw ^= (1ULL << b);
                    int u = (w << 6) | b;
                    if (ctx.Rb[u] <= dc) { ha = true; if (ctx.L[u] <= k) { hr = true; break; } }
                }
                if (hr) break;
            }

            int np = 0; ++pts;
            auto add_u = [&](int u) noexcept {
                if (u < 1 || u > N || pmk[u] == pts) return;
                if (!((stt.rd[u >> 6] >> (u & 63)) & 1ULL)) return;
                if ((ha && ctx.Rb[u] > dc) || (hr && ctx.L[u] > k)) return;
                pmk[u] = pts; pbuf[np++] = u;
            };
            if (stt.last > 0) for (int v : ctx.cand_out[stt.last]) { if (np >= eB) break; add_u(v); }
            for (int s = 1, a = 0; s <= N && a < 4 && np < eB + 6; ++s) { int p0 = np; add_u(s_ord[s]); if (np > p0) ++a; }
            for (int i = 0, a = 0; i < N && a < 3 && np < eB + 9; ++i) { int p0 = np; add_u(edf_ord[i]); if (np > p0) ++a; }
            if (np == 0) {
                for (int w = 0; w < nwords && np < 16; ++w) {
                    u64 rw = stt.rd[w];
                    while (rw && np < 16) {
                        int b = __builtin_ctzll(rw); rw ^= (1ULL << b);
                        int u = (w << 6) | b;
                        if ((ha && ctx.Rb[u] > dc) || (hr && ctx.L[u] > k)) continue;
                        pmk[u] = pts; pbuf[np++] = u;
                    }
                }
            }

            for (int i = 0; i < np; ++i) {
                int u = pbuf[i], su = ctx.sidx[u];
                i64 nclb = stt.c_lb + (ctx.O_[u] * remP[su - 1] - ctx.Pi_[u] * remO[su - 1]);
                i64 nG = stt.G, nE = stt.E;
                if (stt.last > 0) { u32 pk = sr[stt.last * st + u]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                int niv = stt.iv + ctx.pviol(u, k);
                double bp_ = (nclb > B) ? (50.0 + 100.0 * double(nclb - B) * ctx.inv_B) : 0.0;

                double nremS = stt.remS, nremR = stt.remR, nremW = stt.remW, ncurW = stt.curW;
                double sc = 0.0;
                if (mode_c1 == 0) {
                    sc = safe_log(ctx.Q_sum + double(nG) * 1e-3 + rem_G_const)
                       - cost_w * double(nclb) * ctx.inv_B - double(nE) * 2e-6 - bp_ - 5.0 * double(niv);
                } else if (mode_c1 == 1) {
                    nremS = stt.remS - (aS[u] + bS[u]);
                    nremR = stt.remR - (aR[u] + bR[u]);
                    double rem_G_ub = std::max(0.0, nremS + aS[u] + bS[N + 1]);
                    // Recall apR maximized -R, so rem_negR_ub >= -rem_R => rem_R_lb = -rem_negR_ub
                    double rem_E_lb = std::max(0.0, -(nremR + aR[u] + bR[N + 1]));
                    sc = safe_log(ctx.Q_sum + double(nG) * 1e-3 + rem_G_ub)
                       - cost_w * double(nclb) * ctx.inv_B - 0.002 * (double(nE) * 1e-3 + rem_E_lb) - bp_ - 5.0 * double(niv);
                } else {
                    nremW = stt.remW - (aW[u] + bW[u]);
                    if (stt.last > 0) ncurW += (mode_c1 == 2) ? ctx.ew(stt.last, u, iqg_ref) : ctx.cand_w(stt.last, u, iqg_ref, ac, bd);
                    double rem_W_ub = nremW + aW[u] + bW[N + 1];
                    double cw_use = (mode_c1 == 3) ? (0.5 * cost_w) : cost_w;
                    sc = ncurW + rem_W_ub - cw_use * double(nclb) * ctx.inv_B - bp_ - 5.0 * double(niv);
                }
                cands.push_back({si, u, nclb, nG, nE, niv, sc, nremS, nremR, nremW, ncurW, stt.hv ^ zh[u]});
            }
        }
        if (cands.empty()) { completed = false; break; }

        int keep = std::min<int>(int(cands.size()), eW * 3);
        if (int(cands.size()) > keep) {
            std::partial_sort(cands.begin(), cands.begin() + keep, cands.end(),
                              [](const BCand& a, const BCand& b) { return a.sc > b.sc; });
            cands.resize(std::size_t(keep));
        } else {
            std::sort(cands.begin(), cands.end(), [](const BCand& a, const BCand& b) { return a.sc > b.sc; });
        }

        nb.clear();
        std::array<uint8_t, 502> lc; lc.fill(0);
        ++hts;
        int dcap = std::max(3, eW / 24);
        auto push_c = [&](const BCand& c, bool div) -> bool {
            if (div && lc[c.u] >= dcap) return false;
            u64 key = (c.nh ^ (u64(c.u) * 0x9E3779B97F4A7C15ULL)) | 1ULL;
            u32 h = u32((key ^ (key >> 33U)) & 2047ULL);
            while (htt[h] == hts) { if (htk[h] == key) return false; h = (h + 1U) & 2047U; }
            htt[h] = hts; htk[h] = key; ++lc[c.u];
            int idx = int(nb.size());
            nb.push_back(cb[c.si]);
            BState& ns = nb.back();
            int u = c.u;
            ns.pl[u >> 6] |= (1ULL << (u & 63));
            ns.rd[u >> 6] &= ~(1ULL << (u & 63));
            --ns.rR[clamp(ctx.Rb[u], 1, N)];
            if (ctx.has_dag) for (int v : ctx.adj[u]) if (--ns.idg[v] == 0) ns.rd[v >> 6] |= (1ULL << (v & 63));
            ns.last = int16_t(u); ns.c_lb = c.clb; ns.G = c.nG; ns.E = c.nE; ns.iv = c.niv; ns.hv = c.nh;
            ns.remS = c.nremS; ns.remR = c.nremR; ns.remW = c.nremW; ns.curW = c.ncurW;
            bp[k * W + idx] = c.si; bn[k * W + idx] = int16_t(u);
            return true;
        };
        for (const auto& c : cands) { if (int(nb.size()) >= eW) break; push_c(c, true); }
        if (int(nb.size()) < eW) for (const auto& c : cands) { if (int(nb.size()) >= eW) break; push_c(c, false); }
        cb.swap(nb);
    }

    elapsed_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    if (!completed) return out;

    const int max_iv = std::max(4, N / 20);
    const i64 max_ov = B + B / 12;
    for (int bi = 0; bi < int(cb.size()); ++bi) {
        Vi pi(N + 2, 0);
        int ci = bi; bool ok = true;
        for (int k = N; k >= 1; --k) {
            if (ci < 0 || ci >= W) { ok = false; break; }
            pi[k] = bn[k * W + ci];
            ci = bp[k * W + ci];
        }
        if (!ok) continue;
        int vi = ctx.iv_viol(pi);
        EvalMetrics em = ctx.eval_ex(pi);
        if (vi == 0 && em.cost <= B && ctx.verify_valid(pi)) {
            if (!out.has_valid || em.F > out.best_valid_m.F) {
                out.has_valid = true; out.best_valid = std::move(pi); out.best_valid_m = em;
            }
        } else if (vi <= max_iv && em.cost <= max_ov) {
            if (!out.has_near || em.F > out.best_near_m.F) {
                out.has_near = true; out.best_near = std::move(pi); out.best_near_m = em;
            }
        }
    }
    return out;
}

// =========================================================================
// (C2) Global AP Cycle-Patching + DAG/Interval/Budget Repair
// =========================================================================
static void run_c2_ap_patch(const ProblemData& data, const Ctx& ctx, double cost_mult, const char* tag) {
    const int N = ctx.N;
    auto t0 = std::chrono::steady_clock::now();
    double iqg_ref = 1.0 / std::max(10.0, ctx.Q_sum + std::max(ctx.g_init_ref, 0.85 * ctx.G_ap));
    double ac = ctx.alpha_cost() * cost_mult, bd = ctx.beta_disp() * cost_mult;

    auto wfn = [&](int u, int v) { return ctx.cand_w(u, v, iqg_ref, ac, bd); };
    APResult ap = solve_ap_max(ctx, wfn);

    // Build directed successor array nxt[1..N] (0 = end of open path) and start_node
    Vi nxt = ap.match_next;
    int start_nd = ap.start_node;
    if (start_nd < 1 || start_nd > N) {
        std::vector<uint8_t> has_in(N + 1, 0);
        for (int i = 1; i <= N; ++i) if (nxt[i] >= 1) has_in[nxt[i]] = 1;
        for (int i = 1; i <= N; ++i) if (!has_in[i]) { start_nd = i; break; }
        if (start_nd < 1) start_nd = 1;
    }

    // Karp-Steele Minimum-Loss Cycle Patching into the open path
    int merges = 0;
    while (true) {
        // Identify open path nodes and cycles
        std::vector<int> comp(N + 1, -1);
        Vi path_nodes;
        int cur = start_nd;
        while (cur >= 1 && cur <= N && comp[cur] == -1) {
            comp[cur] = 0;
            path_nodes.push_back(cur);
            cur = nxt[cur];
        }
        std::vector<Vi> cycles;
        for (int i = 1; i <= N; ++i) {
            if (comp[i] == -1) {
                Vi cyc;
                int x = i;
                int cid = int(cycles.size()) + 1;
                while (x >= 1 && x <= N && comp[x] == -1) {
                    comp[x] = cid;
                    cyc.push_back(x);
                    x = nxt[x];
                }
                cycles.push_back(std::move(cyc));
            }
        }
        if (cycles.empty()) break;

        // Pick smallest cycle to patch into open path (or merge 2 cycles with min loss)
        // Even better: check patching EVERY remaining cycle directly into the open path (path + cycle)
        // and pick the globally minimum-loss patch!
        double best_loss = 1e100;
        int best_type = -1; // 0: interior patch (u->y, x->v), 1: append at end (end->y, x->0), 2: prepend at start (x->start, start=y)
        int bu = -1, bx = -1;
        int path_end = path_nodes.back();

        for (const auto& cyc : cycles) {
            int cs = int(cyc.size());
            for (int ci = 0; ci < cs; ++ci) {
                int x = cyc[ci], y = nxt[x]; // cycle arc x -> y
                double wxy = wfn(x, y);
                // Option 1: append at path_end: break x->y, add path_end->y, x->0
                {
                    double loss = wxy - wfn(path_end, y);
                    if (ctx.has_dag && ctx.desc[y].test(path_end)) loss += 1.0;
                    if (loss < best_loss) { best_loss = loss; best_type = 1; bx = x; }
                }
                // Option 2: prepend before start_nd: break x->y, add x->start_nd, new start = y
                {
                    double loss = wxy - wfn(x, start_nd);
                    if (ctx.has_dag && ctx.desc[start_nd].test(x)) loss += 1.0;
                    if (loss < best_loss) { best_loss = loss; best_type = 2; bx = x; }
                }
                // Option 0: interior patch with arc u -> v on path
                for (int pi_idx = 0; pi_idx + 1 < int(path_nodes.size()); ++pi_idx) {
                    int u = path_nodes[pi_idx], v = path_nodes[pi_idx + 1];
                    double loss = (wfn(u, v) + wxy) - (wfn(u, y) + wfn(x, v));
                    if (ctx.has_dag) {
                        if (ctx.desc[y].test(u) || ctx.desc[v].test(x)) loss += 1.0;
                    }
                    if (loss < best_loss) { best_loss = loss; best_type = 0; bu = u; bx = x; }
                }
            }
        }
        int y = nxt[bx];
        if (best_type == 0) {
            int v = nxt[bu];
            nxt[bu] = y;
            nxt[bx] = v;
        } else if (best_type == 1) {
            nxt[path_end] = y;
            nxt[bx] = 0;
        } else {
            nxt[bx] = start_nd;
            start_nd = y;
        }
        ++merges;
    }

    // Extract patched permutation
    Vi raw_pi(N + 2, 0);
    {
        int cur = start_nd;
        for (int k = 1; k <= N; ++k) { raw_pi[k] = cur; cur = nxt[cur]; }
    }

    // Count DAG violations and arcs preserved
    Vi raw_pos(N + 1, 0);
    for (int k = 1; k <= N; ++k) raw_pos[raw_pi[k]] = k;
    int dag_v = 0;
    for (const auto& e : data.edges) if (!(raw_pos[e.first] < raw_pos[e.second])) ++dag_v;
    int iv_v = ctx.iv_viol(raw_pi);
    EvalMetrics raw_m = ctx.eval_ex(raw_pi);

    // Step 2: DAG Projection preserving patched-tour arcs as strongly as possible (Kahn with arc-continuation priority)
    Vi pi = raw_pi;
    if (dag_v > 0) {
        Vi indeg = ctx.base_in;
        Vi avail;
        avail.reserve(N);
        Vi remR(N + 2, 0);
        for (int i = 1; i <= N; ++i) {
            if (indeg[i] == 0) avail.push_back(i);
            ++remR[clamp(ctx.Rb[i], 1, N)];
        }
        pi.assign(N + 2, 0);
        int prev = 0;
        for (int k = 1; k <= N; ++k) {
            int dc = ctx.dcrit(k, remR);
            bool ha = false, hr = false;
            for (int u : avail) if (ctx.Rb[u] <= dc) { ha = true; if (ctx.L[u] <= k) { hr = true; break; } }
            int best_i = -1;
            double best_key = 1e100;
            for (int idx = 0; idx < int(avail.size()); ++idx) {
                int u = avail[idx];
                if ((ha && ctx.Rb[u] > dc) || (hr && ctx.L[u] > k)) continue;
                double ep = (ctx.L[u] > k) ? double(ctx.L[u] - k) * 1e6 : 0.0;
                // Huge bonus if u is exact AP/patched successor of prev!
                double arc_bonus = (prev > 0 && nxt[prev] == u) ? -1e4 : ((prev > 0 && ap.match_next[prev] == u) ? -5e3 : 0.0);
                double key = ep + arc_bonus + double(raw_pos[u]);
                if (key < best_key) { best_key = key; best_i = idx; }
            }
            if (best_i < 0) best_i = 0;
            int ch = avail[best_i];
            avail[best_i] = avail.back(); avail.pop_back();
            pi[k] = ch;
            --remR[clamp(ctx.Rb[ch], 1, N)];
            prev = ch;
            for (int v : ctx.adj[ch]) if (--indeg[v] == 0) avail.push_back(v);
        }
    }

    // Step 3: Repair interval & budget violations using v12's repair_feas (up to 150ms)
    Rng rng(0x14C22026CAFEULL);
    EvalMetrics em;
    bool feas = ctx.repair_feas(pi, em, rng, 0.15);
    bool valid = feas && ctx.verify_valid(pi);
    double ms_seed = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    double pts_seed = valid ? calc_points(data, ctx, em) : 0.0;

    // Also measure after polish
    Vi ppi = pi;
    EvalMetrics pem = em;
    if (valid) ctx.polish(ppi, pem);
    double pts_pol = valid ? calc_points(data, ctx, pem) : 0.0;
    double ms_pol = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

    std::printf(
        "RESULT mode=%s subtours=%d merges=%d raw_dagv=%d raw_ivv=%d raw_cB=%.3f raw_G=%.1f "
        "valid=%d seed_pts=%.4f seed_F=%.5f seed_G=%.1f seed_cB=%.3f seed_E=%.1f "
        "pol_pts=%.4f ms_seed=%.1f ms_pol=%.1f\n",
        tag, ap.n_subtours, merges, dag_v, iv_v, double(raw_m.cost) * ctx.inv_B, double(raw_m.G_int) * 1e-3,
        int(valid), pts_seed, em.F, double(em.G_int) * 1e-3, double(em.cost) * ctx.inv_B, double(em.E_int) * 1e-3,
        pts_pol, ms_seed, ms_pol
    );
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: v14_arch_c <instance.in>\n";
        return 1;
    }
    if (!std::freopen(argv[1], "rb", stdin)) {
        std::cerr << "Cannot open instance\n"; return 2;
    }
    ProblemData data = read_input();
    Ctx ctx(data);
    ctx.preprocess();
    Rng rng(0x14C12026CAFEULL);

    // Run C1: 4 Beam modes (v12 baseline vs Dual-S/R vs Dual-ew vs Dual-SmithDisp)
    const char* names[4] = {"C1_v12_beam", "C1_dual_SR", "C1_dual_ew", "C1_dual_SD"};
    for (int m = 0; m < 4; ++m) {
        double ms = 0.0;
        auto bo = run_dual_beam(data, ctx, m, ms);
        bool valid = bo.has_valid;
        Vi pi = bo.best_valid;
        EvalMetrics em = bo.best_valid_m;
        if (!valid && bo.has_near) {
            pi = bo.best_near;
            if (ctx.repair_feas(pi, em, rng, 0.035) && ctx.verify_valid(pi)) valid = true;
        }
        double pts_seed = valid ? calc_points(data, ctx, em) : 0.0;
        Vi ppi = pi; EvalMetrics pem = em;
        if (valid) ctx.polish(ppi, pem);
        double pts_pol = valid ? calc_points(data, ctx, pem) : 0.0;
        std::printf(
            "RESULT mode=%s valid=%d has_direct=%d seed_pts=%.4f seed_F=%.5f seed_G=%.1f seed_cB=%.3f seed_E=%.1f "
            "pol_pts=%.4f ms=%.1f\n",
            names[m], int(valid), int(bo.has_valid), pts_seed, em.F,
            double(em.G_int) * 1e-3, double(em.cost) * ctx.inv_B, double(em.E_int) * 1e-3,
            pts_pol, ms
        );
    }

    // Run C2: Global AP Cycle-Patching at cost_mult = 0.0 (pure ew), 1.0 (SmithDisp), 2.0 (tight SmithDisp)
    run_c2_ap_patch(data, ctx, 0.0, "C2_ap_pure");
    run_c2_ap_patch(data, ctx, 1.0, "C2_ap_SD1");
    run_c2_ap_patch(data, ctx, 2.0, "C2_ap_SD2");
    return 0;
}
