// Probe 2(a) & 2(b):
// 2(a): Log SA acceptance rate of worsening moves (dF < 0) across 10 progress deciles (0%->100%)
//       on 4 representative tests (N=100 synthetic, N=185, N=295, N=500).
// 2(b): Measure fraction of cand_out/cand_in edges with |srank[u] - srank[v]| > 0.35 under current cand_w,
//       and compare edge coverage / SA+Polish quality against Smith-Band Displacement Cost cand_w.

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
#include <string>
#include <vector>

#include "../../src/input.hpp"
#include "../../src/solver.hpp"

using namespace solver_detail;

static ProblemData read_from_file(const std::string& path) {
    std::ifstream in(path);
    if (!in) {
        std::fprintf(stderr, "Cannot open %s\n", path.c_str());
        std::exit(1);
    }
    ProblemData d;
    in >> d.N >> d.L0 >> d.B;
    int N = d.N, st = N + 1;
    d.Q.assign(N + 1, 0.0);
    d.O.assign(N + 1, 0);
    d.p_in.assign(N + 1, 0);
    d.p_out.assign(N + 1, 0);
    for (int i = 1; i <= N; ++i) in >> d.Q[i] >> d.O[i] >> d.p_in[i] >> d.p_out[i];
    d.S.assign(st * st, 0.0);
    d.R.assign(st * st, 0.0);
    for (int i = 1; i <= N; ++i)
        for (int j = 1; j <= N; ++j) in >> d.S[i * st + j];
    for (int i = 1; i <= N; ++i)
        for (int j = 1; j <= N; ++j) in >> d.R[i * st + j];
    in >> d.M;
    d.edges.resize(d.M);
    for (int i = 0; i < d.M; ++i) in >> d.edges[i].first >> d.edges[i].second;
    d.l.assign(N + 1, 1);
    d.r.assign(N + 1, N);
    for (int i = 1; i <= N; ++i) in >> d.l[i] >> d.r[i];
    return d;
}

static ProblemData make_synthetic_n100() {
    Rng rng(123456789ULL);
    ProblemData d;
    d.N = 100;
    d.L0 = 25000;
    int N = d.N, st = N + 1;
    d.Q.assign(N + 1, 0.0);
    d.O.assign(N + 1, 0);
    d.p_in.assign(N + 1, 0);
    d.p_out.assign(N + 1, 0);
    for (int i = 1; i <= N; ++i) {
        d.Q[i] = 20.0 + rng.dbl() * 70.0;
        d.O[i] = rng.rng(500, 40000);
        d.p_in[i] = rng.rng(200, 9000);
        d.p_out[i] = rng.rng(200, 9000);
    }
    d.S.assign(st * st, 0.0);
    d.R.assign(st * st, 0.0);
    for (int i = 1; i <= N; ++i) {
        for (int j = 1; j <= N; ++j) {
            if (i == j) continue;
            d.S[i * st + j] = (rng.dbl() < 0.12) ? (75.0 + rng.dbl() * 25.0) : (rng.dbl() * 60.0);
            d.R[i * st + j] = rng.dbl() * 0.4;
        }
    }
    // Sort by Smith to get planted order and budget
    Vi ord(N);
    for (int i = 0; i < N; ++i) ord[i] = i + 1;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) {
        return double(d.O[a]) / double(d.p_in[a]) < double(d.O[b]) / double(d.p_in[b]);
    });
    i64 t = d.L0, sc = 0;
    for (int a : ord) { sc += d.p_in[a] * t + d.p_out[a] * d.O[a]; t += d.O[a]; }
    d.B = i64(double(sc) * 1.15);
    d.M = 90;
    d.edges.clear();
    std::vector<std::vector<uint8_t>> seen(N + 1, std::vector<uint8_t>(N + 1, 0));
    while (int(d.edges.size()) < d.M) {
        int a = rng.rng(0, N - 2), b = rng.rng(a + 1, min(N - 1, a + 25));
        int u = ord[a], v = ord[b];
        if (!seen[u][v]) { seen[u][v] = 1; d.edges.push_back({u, v}); }
    }
    d.l.assign(N + 1, 1);
    d.r.assign(N + 1, N);
    for (int k = 0; k < N; ++k) {
        int u = ord[k];
        d.l[u] = max(1, k + 1 - rng.rng(15, 40));
        d.r[u] = min(N, k + 1 + rng.rng(15, 40));
    }
    return d;
}

static double calc_points(const ProblemData& d, const EvalMetrics& m, double Q_sum) {
    double U = Q_sum + 100.0 * double(d.N - 1);
    double G = double(m.G_int) * 1e-3;
    double E = double(m.E_int) * 1e-3;
    return 100.0 * ((Q_sum + G) / U) * std::exp(-double(m.cost) / double(d.B)) * std::exp(-0.002 * E);
}

// Compute exact Smith-band displacement cost D(u, v) for all valid pairs using prefix sums
struct SmithDisp {
    Vi sidx;
    std::vector<i64> SO, SP;
    std::vector<double> sr;
    int N = 0;

    void init(const Ctx& ctx) {
        N = ctx.N;
        Vi ord(N);
        for (int i = 0; i < N; ++i) ord[i] = i + 1;
        std::sort(ord.begin(), ord.end(), [&](int a, int b) {
            if (ctx.sratio[a] != ctx.sratio[b]) return ctx.sratio[a] < ctx.sratio[b];
            if (ctx.Pi_[a] != ctx.Pi_[b]) return ctx.Pi_[a] > ctx.Pi_[b];
            return a < b;
        });
        sidx.assign(N + 1, 0);
        SO.assign(N + 1, 0);
        SP.assign(N + 1, 0);
        sr.assign(N + 1, 0.0);
        for (int i = 1; i <= N; ++i) {
            int u = ord[i - 1];
            sidx[u] = i;
            SO[i] = SO[i - 1] + ctx.O_[u];
            SP[i] = SP[i - 1] + ctx.Pi_[u];
            sr[i] = ctx.sratio[u];
        }
    }

    // Exact minimum total cost increase over unconstrained Smith order when forcing pos[v] = pos[u] + 1
    inline i64 disp_cost(const Ctx& ctx, int u, int v) const noexcept {
        int a = sidx[u], b = sidx[v];
        i64 dc = ctx.O_[u] * ctx.Pi_[v] - ctx.O_[v] * ctx.Pi_[u];
        int lo = min(a, b), hi = max(a, b);
        i64 d_meet = 0;
        if (hi - lo > 1) {
            double r_uv = double(ctx.O_[u] + ctx.O_[v]) / double(ctx.Pi_[u] + ctx.Pi_[v]);
            // Binary search last m in [lo, hi-1] with sr[m] <= r_uv
            int l = lo, r = hi - 1, m = lo;
            while (l <= r) {
                int mid = (l + r) >> 1;
                if (sr[mid] <= r_uv) { m = mid; l = mid + 1; }
                else r = mid - 1;
            }
            int u_lo = (a < b) ? u : v;
            int u_hi = (a < b) ? v : u;
            i64 left_cost = (SO[m] - SO[lo]) * ctx.Pi_[u_lo] - ctx.O_[u_lo] * (SP[m] - SP[lo]);
            i64 right_cost = ctx.O_[u_hi] * (SP[hi - 1] - SP[m]) - (SO[hi - 1] - SO[m]) * ctx.Pi_[u_hi];
            d_meet = max<i64>(0, left_cost) + max<i64>(0, right_cost);
        }
        return max<i64>(0, dc) + d_meet;
    }
};

// Rebuild candidates with custom weight function
static void rebuild_candidates_custom(Ctx& ctx, const SmithDisp& sd, double G_ref, double beta_disp,
                                      std::vector<Vi>& out_co, std::vector<Vi>& out_ci) {
    int N = ctx.N, sz = N + 1;
    double inv_qg = 1.0 / max(10.0, ctx.Q_sum + G_ref), ac = ctx.alpha_cost();
    const double INF = std::numeric_limits<double>::infinity();
    std::vector<double> C(sz * sz, INF);
    double maw = 0.0;
    for (int u = 1; u <= N; ++u) {
        double* row = C.data() + (u - 1) * sz;
        for (int v : ctx.valid_out[u]) {
            double w = ctx.ew(u, v, inv_qg);
            if ((!ctx.has_dag || !ctx.desc[u].test(v)) && ctx.Rb[u] >= ctx.L[v]) {
                i64 dc = ctx.O_[u] * ctx.Pi_[v] - ctx.O_[v] * ctx.Pi_[u];
                i64 d_tot = sd.disp_cost(ctx, u, v);
                i64 d_meet = d_tot - max<i64>(0, dc);
                // Exact direct inversion + scaled Smith-band displacement cost
                w -= ac * double(max<i64>(0, dc)) * ctx.inv_B;
                w -= (beta_disp * ac) * double(d_meet) * ctx.inv_B;
            }
            row[v - 1] = -w;
            maw = max(maw, abs(w));
        }
    }
    const double BIG = max(100.0, 50.0 * maw * double(N));
    for (double& x : C) if (!std::isfinite(x)) x = BIG;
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
        fill(mv.begin(), mv.end(), INF); fill(us.begin(), us.end(), 0);
        do {
            us[j0] = 1; int i0 = pc[j0], j1 = 0;
            const double* rp = C.data() + (i0 - 1) * sz;
            double ui0 = up[i0], delta = INF;
            for (int j = 1; j <= sz; ++j) if (!us[j]) {
                double cv = rp[j - 1] - ui0 - vp[j];
                if (cv < mv[j]) { mv[j] = cv; way[j] = j0; }
                if (mv[j] < delta) { delta = mv[j]; j1 = j; }
            }
            if (j1 == 0) break;
            for (int j = 0; j <= sz; ++j) { if (us[j]) { up[pc[j]] += delta; vp[j] -= delta; } else mv[j] -= delta; }
            j0 = j1;
        } while (pc[j0] != 0);
        while (j0 != 0) { int j1 = way[j0]; pc[j0] = pc[j1]; j0 = j1; }
    }

    using Pdi = std::pair<double, int>;
    auto merge_h = [](std::vector<Pdi>& rb, std::vector<Pdi>& rcb, Vi& dst, Vi& mk, int ts) {
        auto tk = [](std::vector<Pdi>& b, int lim) {
            std::size_t k = min<std::size_t>(b.size(), std::size_t(lim));
            if (b.size() > k) { std::partial_sort(b.begin(), b.begin() + std::ptrdiff_t(k), b.end()); b.resize(k); }
            else sort(b.begin(), b.end());
        };
        tk(rb, K_RAW); tk(rcb, K_RC);
        dst.clear(); dst.reserve(rb.size() + rcb.size());
        for (const auto& x : rb) if (mk[x.second] != ts) { mk[x.second] = ts; dst.push_back(x.second); }
        for (const auto& x : rcb) if (mk[x.second] != ts) { mk[x.second] = ts; dst.push_back(x.second); }
    };

    out_co.assign(N + 1, {});
    out_ci.assign(N + 1, {});
    Vi mk(N + 1, 0); int ts = 0;
    std::vector<Pdi> rb, rcb; rb.reserve(N); rcb.reserve(N);
    std::vector<Vi> vin(N + 1);
    for (int u = 1; u <= N; ++u) {
        const double* rp = C.data() + (u - 1) * sz;
        double ui = up[u]; rb.clear(); rcb.clear();
        for (int v : ctx.valid_out[u]) { double cij = rp[v - 1]; rb.push_back({cij, v}); rcb.push_back({cij - ui - vp[v], v}); vin[v].push_back(u); }
        merge_h(rb, rcb, out_co[u], mk, ++ts);
    }
    for (int v = 1; v <= N; ++v) {
        double vj = vp[v]; rb.clear(); rcb.clear();
        for (int u : vin[v]) { double cij = C[(u - 1) * sz + (v - 1)]; rb.push_back({cij, u}); rcb.push_back({cij - up[u] - vj, u}); }
        merge_h(rb, rcb, out_ci[v], mk, ++ts);
    }
}

struct SALog {
    u64 eval_neg[10] = {0};
    u64 acc_neg[10] = {0};
    u64 acc_pos[10] = {0};
    u64 new_best[10] = {0};
    u64 iters[10] = {0};
    double T_start = 0, T_end = 0;
    double best_pts[10] = {0};
};

// Instrumented clone of run_sa with exact same logic as v04_clean, running for `dur` seconds
static SALog run_sa_logged(const Ctx& ctx, Vi& pi, EvalMetrics& cur, Vi& bpi, EvalMetrics& bm,
                           Rng& r, double dur, bool en_osc, double Ts, double T1_mult = 1.0) {
    SALog lg;
    int N = ctx.N;
    Vi pos; build_pos(pi, pos, N);
    i64 B = ctx.data.B;
    bool uo = en_osc && (ctx.rho_B >= 0.65 || cur.cost > (B * 88) / 100);
    double eps0 = uo ? ((ctx.rho_B > 0.92) ? 0.040 : 0.025) : 0.0;
    i64 cap0 = uo ? (B + i64(double(B) * eps0)) : B;

    double dmed = 0.0;
    auto tp = ctx.calib_T(pi, pos, cur, cap0, r, Ts, dmed);
    double T0 = tp.first;
    double T1 = tp.second * T1_mult;
    if (T1 >= T0) T1 = T0 * 0.01;
    lg.T_start = T0; lg.T_end = T1;
    double trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;
    double lam_B = clamp(max(2.0, 4.0 * (dmed / 0.005)), 2.0, 40.0), eps = eps0, mu_B = uo ? (0.5 * T) : 0.0;
    i64 ccap = cap0; bool tight = !uo;
    auto cpen = [&](i64 c) noexcept { return (!uo || c <= B) ? 0.0 : (lam_B * double(c - B) * ctx.inv_B + mu_B); };

    double c_pen = cpen(cur.cost), c_eff = cur.F - c_pen;
    double c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3), iqg = 1.0 / c_qg;
    double tw = ctx.weak_tau(pi, iqg);
    int nm = int(ctx.mov.size());

    static constexpr int NOPS = 7;
    const double fl[NOPS] = {0.04, 0.20, 0.06, 0.04, 0.06, 0.06, 0.04};
    double ow[NOPS] = {0.11, 0.34, 0.14, 0.09, 0.14, 0.11, 0.07};
    u32 cdf[NOPS];
    auto reb_cdf = [&]() {
        double s = 0.0; for (int i = 0; i < NOPS; ++i) s += ow[i];
        u32 a = 0;
        for (int i = 0; i < NOPS - 1; ++i) { a += u32(std::llround((ow[i] / s) * 1024.0)); cdf[i] = min<u32>(1023U, a); }
        cdf[NOPS - 1] = 1024U;
    };
    reb_cdf();
    u32 otr[NOPS] = {0}, oac[NOPS] = {0}, oim[NOPS] = {0};
    double ogn[NOPS] = {0.0};
    u64 it = 0; u32 wa = 0, wf = 0;

    auto t_start = std::chrono::steady_clock::now();
    auto now_s = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count(); };
    int cur_bin = 0;
    for (int i = 0; i < 10; ++i) lg.best_pts[i] = calc_points(ctx.data, bm, ctx.Q_sum);

    while (true) {
        if ((it & 2047ULL) == 0ULL) {
            double ns = now_s();
            if (ns >= dur) break;
            double pr = min(1.0, ns / dur);
            cur_bin = min(9, int(pr * 10.0));
            lg.best_pts[cur_bin] = calc_points(ctx.data, bm, ctx.Q_sum);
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
                        if (cur.cost > B) {
                            if (bm.F > -1e90 && bm.cost <= B) { pi = bpi; cur = bm; build_pos(pi, pos, N); }
                            c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg; tw = ctx.weak_tau(pi, iqg);
                        }
                    }
                }
                c_pen = cpen(cur.cost); c_eff = cur.F - c_pen;
            }
            if (it > 0 && (it & 8191ULL) == 0ULL) {
                u64 tsig = 0;
                for (int i = 0; i < NOPS; ++i) tsig += u64(oac[i]) + 5ULL * u64(oim[i]);
                if (tsig >= 8ULL) {
                    double rv[NOPS], gv[NOPS], sr = 0.0, sg = 0.0;
                    for (int i = 0; i < NOPS; ++i) {
                        double tr = max(1.0, double(otr[i]));
                        rv[i] = double(oac[i] + 5U * oim[i]) / tr; gv[i] = ogn[i] / tr;
                        sr += rv[i]; sg += gv[i];
                    }
                    if (sr > 0.0) {
                        for (int i = 0; i < NOPS; ++i) {
                            double rn = rv[i] / sr, gn = (sg > 0.0) ? (gv[i] / sg) : rn;
                            ow[i] = max(fl[i], 0.80 * ow[i] + 0.20 * (0.5 * rn + 0.5 * gn));
                        }
                        reb_cdf();
                    }
                }
                for (int i = 0; i < NOPS; ++i) { otr[i] = oac[i] = oim[i] = 0; ogn[i] = 0.0; }
            }
        }
        ++it;
        ++lg.iters[cur_bin];

        i64 dC = 0, dG = 0, dE = 0; bool ok = false;
        int mt = 0, ma = 0, mb = 0, mL1 = 0, mL2 = 0;
        u32 rop = r.u(1024); int oid = 0;
        while (oid < NOPS - 1 && rop >= cdf[oid]) ++oid;
        ++otr[oid];

        auto set_swp = [&](int x, int y) noexcept {
            ma = min(x, y); mb = max(x, y); mt = (mb == ma + 1) ? 1 : 5;
            ok = (mt == 1) ? ctx.ev_adj(pi, ma, dC, dG, dE) : ctx.ev_swp(pi, ma, mb, dC, dG, dE);
        };

        if (oid == 0) { ma = r.rng(1, N - 1); mt = 1; ok = ctx.ev_adj(pi, ma, dC, dG, dE); }
        else if (oid == 1) {
            int u = r.rng(1, N); bool uf = (ctx.L[u] == ctx.Rb[u]), od = (r.u(2) == 0);
            const auto& cl = od ? ctx.cand_out[u] : ctx.cand_in[u];
            if (!cl.empty()) {
                int v = cl[r.u(u32(cl.size()))], a = pos[u], p = pos[v]; u32 sub = r.u(100);
                if (!uf) {
                    if (sub < 55) {
                        int b = od ? ((a < p) ? (p - 1) : p) : ((a < p) ? p : (p + 1));
                        if (b != a && b >= 1 && b <= N) { mt = 2; ma = a; mb = b; ok = ctx.ev_ins(pi, ma, mb, dC, dG, dE); }
                    } else if (sub < 80 && N >= 4) {
                        int Lb = r.rng(2, min(4, N - 1)), bs = od ? (a - Lb + 1) : a, be = bs + Lb - 1;
                        if (bs >= 1 && be <= N && (p < bs || p > be)) {
                            int b = od ? ((be < p) ? (p - Lb) : p) : ((be < p) ? (p - Lb + 1) : (p + 1));
                            if (b != bs && b >= 1 && b + Lb - 1 <= N) { mt = 3; ma = bs; mL1 = Lb; mb = b; ok = ctx.ev_or(pi, ma, mL1, mb, dC, dG, dE); }
                        }
                    } else if (N >= 3) {
                        int tp = od ? (p - 1) : (p + 1);
                        if (tp >= 1 && tp <= N && a != tp && a != p) set_swp(a, tp);
                    }
                } else if (ctx.L[v] < ctx.Rb[v]) {
                    int tp = od ? (a + 1) : (a - 1);
                    if (tp >= 1 && tp <= N && p != tp) {
                        if ((od ? (p > a) : (p < a)) && sub < 65) { mt = 2; ma = p; mb = tp; ok = ctx.ev_ins(pi, ma, mb, dC, dG, dE); }
                        else if (N >= 3) set_swp(p, tp);
                    }
                }
            }
        } else if (oid == 2) {
            int u = ctx.mov[r.u(u32(nm))], a = pos[u], lo = ctx.L[u], hi = ctx.Rb[u];
            if (it & 1ULL) { lo = max(lo, a - 24); hi = min(hi, a + 24); }
            if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; mt = 2; ma = a; mb = b; ok = ctx.ev_ins(pi, ma, mb, dC, dG, dE); }
        } else if (oid == 3 && N >= 3) {
            int Lb = r.rng(2, min(5, N - 1)), a = r.rng(1, N - Lb + 1), lo = 1, hi = N - Lb + 1;
            for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = max(lo, ctx.L[w] - i); hi = min(hi, ctx.Rb[w] - i); }
            if (it & 1ULL) { lo = max(lo, a - 32); hi = min(hi, a + 32); }
            if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; mt = 3; ma = a; mL1 = Lb; mb = b; ok = ctx.ev_or(pi, ma, mL1, mb, dC, dG, dE); }
        } else if (oid == 4 && N >= 4) {
            int a = 1, Lb = 1; ctx.find_chain(pi, r.rng(1, N), tw, iqg, min(MAX_CHAIN, N - 1), a, Lb);
            if (Lb >= 2 && Lb < N) {
                int lo = 1, hi = N - Lb + 1;
                for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = max(lo, ctx.L[w] - i); hi = min(hi, ctx.Rb[w] - i); }
                if (lo < hi) {
                    int b = a;
                    if (r.u(2) == 0) {
                        bool ue = (r.u(2) == 0); const auto& cl = ue ? ctx.cand_out[pi[a + Lb - 1]] : ctx.cand_in[pi[a]];
                        if (!cl.empty()) { int p = pos[cl[r.u(u32(cl.size()))]]; if (p < a || p > a + Lb - 1) b = ue ? ((a + Lb - 1 < p) ? (p - Lb) : p) : ((a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1)); }
                    }
                    if (b == a || b < lo || b > hi) {
                        int wl = max(lo, a - 48), wh = min(hi, a + 48), rl = (wl < wh) ? wl : lo, rh = (wl < wh) ? wh : hi;
                        b = r.rng(rl, rh - 1); if (b >= a) ++b;
                    }
                    if (b != a && b >= lo && b <= hi) { mt = 3; ma = a; mL1 = Lb; mb = b; ok = ctx.ev_or(pi, ma, mL1, mb, dC, dG, dE); }
                }
            }
        } else if (oid == 5 && N >= 3) {
            if (r.u(100) < 60 || N < 5) {
                int ms = min(8, N), L1 = r.rng(1, min(4, ms - 1)), mn2 = (L1 == 1) ? 2 : 1, mx2 = min(4, ms - L1);
                if (mn2 <= mx2) { int L2 = r.rng(mn2, mx2), a = r.rng(1, N - L1 - L2 + 1); mt = 4; ma = a; mL1 = L1; mL2 = L2; ok = ctx.ev_bsw(pi, ma, mL1, mL2, dC, dG, dE); }
            } else {
                int k = r.rng(1, N - 1), l1 = k, r2 = k + 1;
                while (l1 > 1 && (k - l1 + 1) < 12 && ctx.ew(pi[l1 - 1], pi[l1], iqg) > tw) --l1;
                while (r2 < N && (r2 - k) < 12 && ctx.ew(pi[r2], pi[r2 + 1], iqg) > tw) ++r2;
                int L1 = k - l1 + 1, L2 = r2 - k;
                if (L1 + L2 >= 3 && L1 + L2 <= MAX_CHAIN) { mt = 4; ma = l1; mL1 = L1; mL2 = L2; ok = ctx.ev_bsw(pi, ma, mL1, mL2, dC, dG, dE); }
            }
        } else if (N >= 3) {
            int u = ctx.mov[r.u(u32(nm))], a = pos[u], lo = ctx.L[u], hi = ctx.Rb[u];
            if (lo < hi) {
                if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                set_swp(a, b);
            }
        }

        if (!ok) continue;
        i64 nc = cur.cost + dC;
        if (nc > ccap) continue;
        double dG_d = double(dG) * 1e-3, np = cpen(nc);
        i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
        double nr = ctx.calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
        if (dF < -1e-12) ++lg.eval_neg[cur_bin];

        bool accept = (dF >= 0.0) || (dF > cut && r.dbl() < std::exp(dF * inv_T));
        if (accept) {
            if (dF < -1e-12) ++lg.acc_neg[cur_bin];
            else if (dF > 1e-12) ++lg.acc_pos[cur_bin];

            if (mt == 1) ap_swp(pi, pos, ma, ma + 1);
            else if (mt == 2) ap_ins(pi, pos, ma, mb);
            else if (mt == 3) ap_or(pi, pos, ma, mL1, mb);
            else if (mt == 4) ap_bsw(pi, pos, ma, mL1, mL2);
            else ap_swp(pi, pos, ma, mb);

            cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nr;
            c_pen = np; c_eff = ne; c_qg = max(1e-12, ctx.Q_sum + double(nG) * 1e-3); iqg = 1.0 / c_qg;
            ++oac[oid];
            if (dF > 1e-12) { ++oim[oid]; ogn[oid] += dF; }
            if (uo) { ++wa; if (nc <= B) ++wf; }

            if (nc <= B && nr > bm.F + 1e-13) {
                EvalMetrics ex = ctx.eval_ex(pi);
                if (ex.cost <= B && ex.F > bm.F) {
                    ogn[oid] += 2.0 * (ex.F - max(bm.F, ex.F - 1.0));
                    bm = ex; bpi = pi; ++oim[oid];
                    ++lg.new_best[cur_bin];
                }
                cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
            }
        }
    }
    lg.best_pts[9] = calc_points(ctx.data, bm, ctx.Q_sum);
    return lg;
}

static void cand_stats(const Ctx& ctx, const std::vector<Vi>& co, const std::vector<Vi>& ci,
                       const Vi& ref_pi, const char* label) {
    int N = ctx.N;
    u64 tot_out = 0, wide_out = 0, neg_wide_out = 0;
    u64 tot_in = 0, wide_in = 0;
    double sum_diff = 0.0;
    for (int u = 1; u <= N; ++u) {
        for (int v : co[u]) {
            ++tot_out;
            double df = abs(ctx.srank[u] - ctx.srank[v]);
            sum_diff += df;
            if (df > 0.35) {
                ++wide_out;
                if (ctx.O_[u] * ctx.Pi_[v] - ctx.O_[v] * ctx.Pi_[u] < 0) ++neg_wide_out;
            }
        }
        for (int u2 : ci[u]) {
            ++tot_in;
            if (abs(ctx.srank[u2] - ctx.srank[u]) > 0.35) ++wide_in;
        }
    }
    // Check recall of edges in ref_pi (high-quality solution)
    int hit_out = 0, hit_either = 0;
    for (int k = 1; k < N; ++k) {
        int u = ref_pi[k], v = ref_pi[k + 1];
        bool ho = std::find(co[u].begin(), co[u].end(), v) != co[u].end();
        bool hi = std::find(ci[v].begin(), ci[v].end(), u) != ci[v].end();
        if (ho) ++hit_out;
        if (ho || hi) ++hit_either;
    }
    std::printf("  %-24s | |ds|>0.35 out=%5.1f%% (dc<0: %5.1f%%) in=%5.1f%% | avg|ds|=%.3f | RefEdgeRecall(out/any)=%5.1f%%/%5.1f%%\n",
                label,
                100.0 * double(wide_out) / max<u64>(1, tot_out),
                100.0 * double(neg_wide_out) / max<u64>(1, wide_out),
                100.0 * double(wide_in) / max<u64>(1, tot_in),
                sum_diff / max<u64>(1, tot_out),
                100.0 * double(hit_out) / double(N - 1),
                100.0 * double(hit_either) / double(N - 1));
}

int main() {
    struct Case { std::string name; std::string path; bool synth; };
    std::vector<Case> cases = {
        {"synth_N100", "", true},
        {"test_01_gain_n185", "tests/generated/test_01_gain_n185.in", false},
        {"test_06_tight_n180", "tests/generated/test_06_tight_budget_n180.in", false},
        {"test_05_gain_n500", "tests/generated/test_05_gain_n500.in", false},
        {"test_10_tight_n500", "tests/generated/test_10_tight_budget_n500.in", false},
        {"test_15_risk_n500", "tests/generated/test_15_risk_n500.in", false},
        {"test_20_dense_n500", "tests/generated/test_20_dense_dag_n500.in", false},
    };

    std::printf("========================================================================================================\n");
    std::printf("PART 2(a): SA ACCEPTANCE CURVE BY PROGRESS DECILE (0%% -> 100%%) | Deep SA (Ts=0.65, T1=0.02/qg, dur=2.0s)\n");
    std::printf("========================================================================================================\n");

    std::vector<std::pair<std::string, Vi>> ref_sols;

    for (size_t ci = 0; ci < cases.size(); ++ci) {
        ProblemData d = cases[ci].synth ? make_synthetic_n100() : read_from_file(cases[ci].path);
        Ctx ctx(d);
        ctx.preprocess();
        Rng r(0x20262291CAFEBEEFULL);

        // Find best valid constructive seed
        Vi bpi; EvalMetrics bm; bool hv = false;
        for (int m = 0; m < 30; ++m) {
            Vi c = ctx.build_c(m, r);
            if (ctx.iv_viol(c) == 0) {
                EvalMetrics em = ctx.eval_ex(c);
                if (em.cost <= d.B && (!hv || em.F > bm.F)) { hv = true; bpi = c; bm = em; }
            }
        }
        if (!hv) {
            Vi c = ctx.build_c(0, r);
            EvalMetrics em;
            ctx.repair_feas(c, em, r, 0.5);
            bpi = c; bm = em;
        }
        // Short warmup (0.2s) + rebuild candidates like v04_clean
        Vi wpi = bpi; EvalMetrics wm = bm;
        run_sa_logged(ctx, wpi, wm, bpi, bm, r, 0.20, true, 1.2, 1.0);
        ctx.rebuild_candidates(double(bm.G_int) * 1e-3);

        // Run SA curve on 4 representative cases: synth_N100, test_01_gain_n185, test_10_tight_n500, test_15_risk_n500
        if (ci == 0 || ci == 1 || ci == 4 || ci == 5) {
            Vi cpi = bpi, bp = bpi; EvalMetrics cm = bm, em = bm;
            Rng r1(0x1111222233334444ULL);
            SALog lg = run_sa_logged(ctx, cpi, cm, bp, em, r1, 2.0, true, 0.65, 1.0);
            std::printf("\n[%s] N=%d rho_B=%.3f | T0=%.3e -> T1=%.3e | Final=%.4f pts\n",
                        cases[ci].name.c_str(), d.N, ctx.rho_B, lg.T_start, lg.T_end, calc_points(d, em, ctx.Q_sum));
            std::printf("  Decile |   Iters | NegEval | NegAcc | AccRate%% | PosAcc | NewBest | BestPts\n");
            for (int b = 0; b < 10; ++b) {
                double rate = 100.0 * double(lg.acc_neg[b]) / max<u64>(1, lg.eval_neg[b]);
                std::printf("  %2d-%3d%%| %7llu | %7llu | %6llu |  %6.2f%% | %6llu |  %6llu | %7.4f\n",
                            b * 10, (b + 1) * 10,
                            (unsigned long long)lg.iters[b], (unsigned long long)lg.eval_neg[b],
                            (unsigned long long)lg.acc_neg[b], rate,
                            (unsigned long long)lg.acc_pos[b], (unsigned long long)lg.new_best[b],
                            lg.best_pts[b]);
            }

            // Compare T1_mult = 15x and 30x on same starting point and seed!
            for (double mult : {10.0, 25.0, 50.0}) {
                Vi c2 = bpi, bp2 = bpi; EvalMetrics cm2 = bm, em2 = bm;
                Rng r2(0x1111222233334444ULL);
                SALog lg2 = run_sa_logged(ctx, c2, cm2, bp2, em2, r2, 2.0, true, 0.65, mult);
                double r_last4 = 100.0 * double(lg2.acc_neg[6] + lg2.acc_neg[7] + lg2.acc_neg[8] + lg2.acc_neg[9]) /
                                 max<u64>(1, lg2.eval_neg[6] + lg2.eval_neg[7] + lg2.eval_neg[8] + lg2.eval_neg[9]);
                double p_pts = calc_points(d, em2, ctx.Q_sum);
                std::printf("  -> T1 x%4.0f (T1=%.2e): Last40%% NegAcc=%5.2f%% | Final=%.4f (d=%+.4f)\n",
                            mult, lg2.T_end, r_last4, p_pts, p_pts - calc_points(d, em, ctx.Q_sum));
            }
            ref_sols.push_back({cases[ci].name, bp});
        } else {
            Vi cpi = bpi, bp = bpi; EvalMetrics cm = bm, em = bm;
            Rng r1(0x1111222233334444ULL);
            run_sa_logged(ctx, cpi, cm, bp, em, r1, 1.0, true, 0.65, 1.0);
            ref_sols.push_back({cases[ci].name, bp});
        }
    }

    std::printf("\n========================================================================================================\n");
    std::printf("PART 2(b): CANDIDATE LIST SMITH-RANK DISTORTION (dc < 0 BUG) & SMITH-BAND DISPLACEMENT FIX\n");
    std::printf("========================================================================================================\n");
    for (size_t ci = 0; ci < cases.size(); ++ci) {
        ProblemData d = cases[ci].synth ? make_synthetic_n100() : read_from_file(cases[ci].path);
        Ctx ctx(d);
        ctx.preprocess();
        SmithDisp sd;
        sd.init(ctx);
        const Vi& ref_pi = ref_sols[ci].second;
        EvalMetrics ref_m = ctx.eval_ex(ref_pi);
        double G_ref = double(ref_m.G_int) * 1e-3;
        ctx.rebuild_candidates(G_ref);

        std::printf("\n[%s] N=%d rho_B=%.3f alpha_cost=%.2f (RefScore=%.4f)\n",
                    cases[ci].name.c_str(), d.N, ctx.rho_B, ctx.alpha_cost(), calc_points(d, ref_m, ctx.Q_sum));
        cand_stats(ctx, ctx.cand_out, ctx.cand_in, ref_pi, "v04_clean (dc<0 bug)");

        std::vector<Vi> co, ci_list;
        for (double beta : {0.0, 0.05, 0.15, 0.30}) {
            rebuild_candidates_custom(ctx, sd, G_ref, beta, co, ci_list);
            char buf[64];
            std::snprintf(buf, sizeof(buf), "SmithDisp beta=%.2f", beta);
            cand_stats(ctx, co, ci_list, ref_pi, buf);
        }

        // Direct A/B SA test (1.5s) on tight/risk/gain N=500 comparing v04_clean cand vs SmithDisp beta=0.15
        if (d.N >= 400 || ci == 2) {
            Rng r0(0x20262291CAFEBEEFULL);
            Vi s0; EvalMetrics m0; bool hv = false;
            for (int m = 0; m < 30; ++m) {
                Vi c = ctx.build_c(m, r0);
                if (ctx.iv_viol(c) == 0) {
                    EvalMetrics em = ctx.eval_ex(c);
                    if (em.cost <= d.B && (!hv || em.F > m0.F)) { hv = true; s0 = c; m0 = em; }
                }
            }
            // Baseline cand
            ctx.rebuild_candidates(G_ref);
            Vi c1 = s0, b1 = s0; EvalMetrics cm1 = m0, bm1 = m0;
            Rng ra(0xABCDEF1234567890ULL);
            run_sa_logged(ctx, c1, cm1, b1, bm1, ra, 1.5, true, 0.65, 1.0);
            double p_base = calc_points(d, bm1, ctx.Q_sum);

            // SmithDisp beta=0.15
            rebuild_candidates_custom(ctx, sd, G_ref, 0.15, ctx.cand_out, ctx.cand_in);
            Vi c2 = s0, b2 = s0; EvalMetrics cm2 = m0, bm2 = m0;
            Rng rb(0xABCDEF1234567890ULL);
            run_sa_logged(ctx, c2, cm2, b2, bm2, rb, 1.5, true, 0.65, 1.0);
            double p_fix = calc_points(d, bm2, ctx.Q_sum);

            // SmithDisp beta=0.05
            rebuild_candidates_custom(ctx, sd, G_ref, 0.05, ctx.cand_out, ctx.cand_in);
            Vi c3 = s0, b3 = s0; EvalMetrics cm3 = m0, bm3 = m0;
            Rng rc(0xABCDEF1234567890ULL);
            run_sa_logged(ctx, c3, cm3, b3, bm3, rc, 1.5, true, 0.65, 1.0);
            double p_fix05 = calc_points(d, bm3, ctx.Q_sum);

            std::printf("  [SA 1.5s A/B] v04_cand=%.4f | SmithDisp(0.05)=%.4f (%+.4f) | SmithDisp(0.15)=%.4f (%+.4f)\n",
                        p_base, p_fix05, p_fix05 - p_base, p_fix, p_fix - p_base);
        }
    }
    return 0;
}
