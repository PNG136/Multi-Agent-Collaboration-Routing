// Targeted Ablation & Diagnostics for v05 on heavy_tail (stress_05..08) + guardrails (stress_04, test_05, test_10)
// Measures:
// 1) Exact 10-decile SA trace (NegAcc%, Feas%, lam_B, NewBest, BestPts) + 8-op Bandit weights on stress_06 & stress_08
// 2) Head-to-head A/B of 5 clean hypotheses (all <= 4.65s full pipeline, identical to v05):
//    H0: v05 baseline (Ts=0.42, T1r=0.0045, dmed=p50, beta_max=0.28, osc_end=0.88)
//    H1: Lower T1r (Ts=0.42, T1r=0.0018) -> colder finish for bimodal heavy_tail
//    H2: Outlier-resistant calib_T (p30 instead of p50, Ts=0.50, T1r=0.0040)
//    H3: Gentler beta_disp (0.04 + 0.14*t^2 -> max 0.18) + keep K_SD=14,K_RC=10,K_RAW=8
//    H4: Adaptive Log-Linear Thermostat + osc_end=0.82 (gives 18% strictly-feasible cooling at low T!)
//    H5: osc_end=0.82 + T1r=0.0025 + p35 calib_T (clean combination)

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

static double now_s() {
    static const auto t0 = std::chrono::steady_clock::now();
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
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

static double calc_pts(const ProblemData& d, const EvalMetrics& m, double Q_sum) {
    double U = Q_sum + 100.0 * double(d.N - 1);
    return 100.0 * ((Q_sum + double(m.G_int) * 1e-3) / U) * std::exp(-double(m.cost) / double(d.B)) * std::exp(-2e-6 * double(m.E_int));
}

struct Cfg {
    const char* name;
    double Ts;
    double T1r;
    double pct;      // percentile in calib_T (0.50 = median)
    double osc_end;  // progress when eps hits 0 (0.88 default)
    double beta_hi;  // max beta_disp (0.28 default)
    double eps_hi;   // eps0 when rho_B > 0.92 (0.040 default)
    bool verbose;
};

static void rebuild_cands_cfg(Ctx& ctx, double G_ref, double beta_hi) {
    int N = ctx.N, sz = N + 1;
    double inv_qg = 1.0 / max(10.0, ctx.Q_sum + G_ref);
    double ac = ctx.alpha_cost();
    double t = clamp((ctx.rho_B - 0.65) / 0.33, 0.0, 1.0);
    double bd = 0.05 + (beta_hi - 0.05) * t * t;
    const double INF = std::numeric_limits<double>::infinity();
    std::vector<double> C(sz * sz, INF);
    double maw = 0.0;
    for (int u = 1; u <= N; ++u) {
        double* row = C.data() + (u - 1) * sz;
        for (int v : ctx.valid_out[u]) {
            double w = ctx.cand_w(u, v, inv_qg, ac, bd);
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
    auto merge_3ch = [](std::vector<Pdi>& sdb, std::vector<Pdi>& rcb, std::vector<Pdi>& rawb, Vi& dst, Vi& mk, int ts) {
        auto tk = [](std::vector<Pdi>& b, int lim) {
            std::size_t k = min<std::size_t>(b.size(), std::size_t(lim));
            if (b.size() > k) { std::partial_sort(b.begin(), b.begin() + std::ptrdiff_t(k), b.end()); b.resize(k); }
            else sort(b.begin(), b.end());
        };
        tk(sdb, K_SD); tk(rcb, K_RC); tk(rawb, K_RAW);
        dst.clear(); dst.reserve(sdb.size() + rcb.size() + rawb.size());
        std::size_t mx = max({sdb.size(), rcb.size(), rawb.size()});
        for (std::size_t i = 0; i < mx; ++i) {
            if (i < sdb.size() && mk[sdb[i].second] != ts) { mk[sdb[i].second] = ts; dst.push_back(sdb[i].second); }
            if (i < rcb.size() && mk[rcb[i].second] != ts) { mk[rcb[i].second] = ts; dst.push_back(rcb[i].second); }
            if (i < rawb.size() && mk[rawb[i].second] != ts) { mk[rawb[i].second] = ts; dst.push_back(rawb[i].second); }
        }
    };
    Vi mk(N + 1, 0); int ts = 0;
    std::vector<Pdi> sdb, rcb, rawb; sdb.reserve(N); rcb.reserve(N); rawb.reserve(N);
    std::vector<Vi> vin(N + 1);
    for (int u = 1; u <= N; ++u) {
        const double* rp = C.data() + (u - 1) * sz;
        double ui = up[u]; sdb.clear(); rcb.clear(); rawb.clear();
        for (int v : ctx.valid_out[u]) {
            double cij = rp[v - 1];
            sdb.push_back({cij, v}); rcb.push_back({cij - ui - vp[v], v}); rawb.push_back({-ctx.ew(u, v, inv_qg), v});
            vin[v].push_back(u);
        }
        merge_3ch(sdb, rcb, rawb, ctx.cand_out[u], mk, ++ts);
    }
    for (int v = 1; v <= N; ++v) {
        double vj = vp[v]; sdb.clear(); rcb.clear(); rawb.clear();
        for (int u : vin[v]) {
            double cij = C[(u - 1) * sz + (v - 1)];
            sdb.push_back({cij, u}); rcb.push_back({cij - up[u] - vj, u}); rawb.push_back({-ctx.ew(u, v, inv_qg), u});
        }
        merge_3ch(sdb, rcb, rawb, ctx.cand_in[v], mk, ++ts);
    }
}

static double run_sa_cfg(const Ctx& ctx, Vi& pi, EvalMetrics& cur, Vi& bpi, EvalMetrics& bm,
                         Rng& r, double dur, const Cfg& cfg) {
    int N = ctx.N;
    StateAux aux; aux.init(pi, ctx.O_, ctx.Pi_, N);
    i64 B = ctx.data.B;
    bool uo = (ctx.rho_B >= 0.65 || cur.cost > (B * 88) / 100);
    double eps0 = uo ? ((ctx.rho_B > 0.92) ? cfg.eps_hi : 0.025) : 0.0;
    i64 cap0 = uo ? (B + i64(double(B) * eps0)) : B;

    // Sample negs with configurable percentile
    std::vector<double> negs; negs.reserve(512);
    int nm = int(ctx.mov.size());
    for (int tr = 0; tr < 4096 && negs.size() < 512; ++tr) {
        int mt = 0, mi = 0, mj = 0, mk = 0; u32 op = r.u(100);
        if (op < 25) { int k = r.rng(1, N - 1); mt = 1; mi = k - 1; mj = k; mk = k + 1; }
        else if (op < 60) {
            int u = ctx.mov[r.u(u32(nm))], a = aux.pos[u], lo = max(ctx.L[u], a - 24), hi = min(ctx.Rb[u], a + 24);
            if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; mt = 1; if (a < b) { mi = a - 1; mj = a; mk = b; } else { mi = b - 1; mj = a - 1; mk = a; } }
        } else if (op < 80) {
            int u = ctx.mov[r.u(u32(nm))]; const auto& cl = ctx.cand_out[u];
            if (!cl.empty()) { int v = r.pick_cand(cl), a = aux.pos[u], p = aux.pos[v], b = (a < p) ? (p - 1) : p; if (b != a && b >= 1 && b <= N) { mt = 1; if (a < b) { mi = a - 1; mj = a; mk = b; } else { mi = b - 1; mj = a - 1; mk = a; } } }
        } else if (N >= 3) {
            int u = ctx.mov[r.u(u32(nm))], a = aux.pos[u], lo = max(ctx.L[u], a - 32), hi = min(ctx.Rb[u], a + 32);
            if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; int x = min(a, b), y = max(a, b); if (y == x + 1) { mt = 1; mi = x - 1; mj = x; mk = y; } else if (x >= ctx.L[pi[y]] && x <= ctx.Rb[pi[y]] && y >= ctx.L[pi[x]] && y <= ctx.Rb[pi[x]]) { mt = 2; mi = x; mj = y; } }
        }
        if (mt == 0) continue;
        i64 dC = (mt == 1) ? ctx.rot_dC(aux, mi, mj, mk) : ctx.swp_dC(aux, pi, mi, mj);
        if (cur.cost + dC > cap0) continue;
        i64 dG = 0, dE = 0; if (mt == 1) ctx.rot_dGE(pi, mi, mj, mk, dG, dE); else ctx.swp_dGE(pi, mi, mj, dG, dE);
        double dF = ctx.calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE) - cur.F;
        if (dF >= -1e-12) continue;
        if ((mt == 1) ? ctx.feas_rot(pi, mi, mj, mk) : ctx.feas_swp(pi, mi, mj)) negs.push_back(-dF);
    }
    double dpct = 0.0;
    if (!negs.empty()) {
        std::size_t idx = min(negs.size() - 1, std::size_t(double(negs.size()) * cfg.pct));
        std::nth_element(negs.begin(), negs.begin() + std::ptrdiff_t(idx), negs.end());
        dpct = negs[idx];
    }
    double qg = max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
    double eff_d = max(dpct, max(10.0 / qg, 0.0003));
    double T0 = cfg.Ts * eff_d, T1 = max(1e-8, cfg.T1r * eff_d);
    if (T1 >= T0 * 0.5) T1 = T0 * 0.05;
    double trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;

    double lam_B = clamp(max(2.0, 4.0 * (dpct / 0.005)), 2.0, 40.0), eps = eps0, mu_B = uo ? (0.5 * T) : 0.0;
    i64 ccap = cap0; bool tight = !uo;
    auto cpen = [&](i64 c) noexcept { return (!uo || c <= B) ? 0.0 : (lam_B * double(c - B) * ctx.inv_B + mu_B); };

    double c_pen = cpen(cur.cost), c_eff = cur.F - c_pen;
    double c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3), iqg = 1.0 / c_qg;
    int wpos[512], nw = 0;
    double tw = ctx.refresh_weak(pi, iqg, wpos, nw);
    int max_ch = max(2, min(N / 2, N - 1));

    static constexpr int NOPS = 8;
    const double fl[NOPS] = {0.03, 0.16, 0.10, 0.05, 0.04, 0.06, 0.06, 0.04};
    double ow[NOPS] = {0.08, 0.26, 0.18, 0.11, 0.07, 0.12, 0.11, 0.07};
    u32 cdf[NOPS];
    auto reb_cdf = [&]() {
        double s = 0.0; for (int i = 0; i < NOPS; ++i) s += ow[i];
        u32 a = 0;
        for (int i = 0; i < NOPS - 1; ++i) { a += u32(std::llround((ow[i] / s) * 1024.0)); cdf[i] = min<u32>(1023U, a); }
        cdf[NOPS - 1] = 1024U;
    };
    reb_cdf();
    u32 otr[NOPS] = {0}, oac[NOPS] = {0}, oim[NOPS] = {0}; double ogn[NOPS] = {0.0};
    u64 it = 0; u32 wa = 0, wf = 0;

    u64 d_eval[10] = {0}, d_acc[10] = {0}, d_feas[10] = {0}, d_nb[10] = {0};
    double d_lam[10] = {0}, d_bpts[10] = {0};
    int bin = 0;
    double s0 = now_s();

    while (true) {
        if ((it & 2047ULL) == 0ULL) {
            double ns = now_s() - s0;
            if (ns >= dur) break;
            double pr = min(1.0, ns / dur);
            bin = min(9, int(pr * 10.0));
            d_lam[bin] = lam_B;
            d_bpts[bin] = calc_pts(ctx.data, bm, ctx.Q_sum);
            T = T0 * std::pow(trat, pr); inv_T = 1.0 / T; cut = -12.0 * T;
            if ((it & 8191ULL) == 0ULL) tw = ctx.refresh_weak(pi, iqg, wpos, nw);
            if (uo) {
                if (wa > 0) {
                    double fr = double(wf) / double(wa);
                    if (fr < 0.50) lam_B = min(500.0, lam_B * 1.25);
                    else if (fr > 0.85 && ctx.rho_B > 0.70 && pr < cfg.osc_end) lam_B = max(1.0, lam_B * 0.85);
                } else if (cur.cost > B) lam_B = min(500.0, lam_B * 1.25);
                wa = wf = 0;
                if (pr < cfg.osc_end) { eps = eps0 * (1.0 - pr / cfg.osc_end); ccap = B + i64(double(B) * eps); mu_B = 0.5 * T; }
                else {
                    eps = 0.0; ccap = B; mu_B = 0.0;
                    if (!tight) {
                        tight = true;
                        if (cur.cost > B && bm.F > -1e90 && bm.cost <= B) {
                            pi = bpi; cur = bm; aux.rebuild(1, N, pi, ctx.O_, ctx.Pi_);
                            c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
                            tw = ctx.refresh_weak(pi, iqg, wpos, nw);
                        }
                    }
                }
                c_pen = cpen(cur.cost); c_eff = cur.F - c_pen;
            }
            if (it > 0 && (it & 8191ULL) == 0ULL) {
                u64 tsig = 0; for (int i = 0; i < NOPS; ++i) tsig += u64(oac[i]) + 5ULL * u64(oim[i]);
                if (tsig >= 8ULL) {
                    double rv[NOPS], gv[NOPS], sr = 0.0, sg = 0.0;
                    for (int i = 0; i < NOPS; ++i) { double tr = max(1.0, double(otr[i])); rv[i] = double(oac[i] + 5U * oim[i]) / tr; gv[i] = ogn[i] / tr; sr += rv[i]; sg += gv[i]; }
                    if (sr > 0.0) {
                        for (int i = 0; i < NOPS; ++i) { double rn = rv[i] / sr, gn = (sg > 0.0) ? (gv[i] / sg) : rn; ow[i] = max(fl[i], 0.80 * ow[i] + 0.20 * (0.5 * rn + 0.5 * gn)); }
                        reb_cdf();
                    }
                }
                for (int i = 0; i < NOPS; ++i) { otr[i] = oac[i] = oim[i] = 0; ogn[i] = 0.0; }
            }
        }
        ++it;
        int mt = 0, mi = 0, mj = 0, mk = 0;
        u32 rop = r.u(1024); int oid = 0;
        while (oid < NOPS - 1 && rop >= cdf[oid]) ++oid;
        ++otr[oid];

        auto set_ins = [&](int a, int b) noexcept { if (a != b && b >= 1 && b <= N) { mt = 1; if (a < b) { mi = a - 1; mj = a; mk = b; } else { mi = b - 1; mj = a - 1; mk = a; } } };
        auto set_or = [&](int a, int Lb, int b) noexcept { if (a != b && a >= 1 && b >= 1 && Lb >= 1 && a + Lb - 1 <= N && b + Lb - 1 <= N) { mt = 1; if (a < b) { mi = a - 1; mj = a + Lb - 1; mk = b + Lb - 1; } else { mi = b - 1; mj = a - 1; mk = a + Lb - 1; } } };
        auto set_swp = [&](int x, int y) noexcept {
            int a = min(x, y), b = max(x, y); if (a == b || a < 1 || b > N) return;
            if (b == a + 1) { mt = 1; mi = a - 1; mj = a; mk = b; }
            else if (a >= ctx.L[pi[b]] && a <= ctx.Rb[pi[b]] && b >= ctx.L[pi[a]] && b <= ctx.Rb[pi[a]]) { mt = 2; mi = a; mj = b; }
        };

        if (oid == 0) { int k = r.rng(1, N - 1); mt = 1; mi = k - 1; mj = k; mk = k + 1; }
        else if (oid == 1) {
            int u = r.rng(1, N); bool uf = (ctx.L[u] == ctx.Rb[u]), od = (r.u(2) == 0);
            const auto& cl = od ? ctx.cand_out[u] : ctx.cand_in[u];
            if (!cl.empty()) {
                int v = r.pick_cand(cl), a = aux.pos[u], p = aux.pos[v]; u32 sub = r.u(100);
                if (!uf) {
                    if (sub < 55) set_ins(a, od ? ((a < p) ? (p - 1) : p) : ((a < p) ? p : (p + 1)));
                    else if (sub < 80 && N >= 4) { int Lb = r.rng(2, min(4, N - 1)), bs = od ? (a - Lb + 1) : a, be = bs + Lb - 1; if (bs >= 1 && be <= N && (p < bs || p > be)) set_or(bs, Lb, od ? ((be < p) ? (p - Lb) : p) : ((be < p) ? (p - Lb + 1) : (p + 1))); }
                    else if (N >= 3) { int tp = od ? (p - 1) : (p + 1); if (tp >= 1 && tp <= N && a != tp && a != p) set_swp(a, tp); }
                } else if (ctx.L[v] < ctx.Rb[v]) {
                    int tp = od ? (a + 1) : (a - 1); if (tp >= 1 && tp <= N && p != tp) { if ((od ? (p > a) : (p < a)) && sub < 65) set_ins(p, tp); else if (N >= 3) set_swp(p, tp); }
                }
            }
        } else if (oid == 2 && N >= 3) {
            if (r.u(4) != 0) {
                int i = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 2);
                if (i >= 1 && i <= N - 2 && !ctx.cand_out[pi[i]].empty()) {
                    int j = aux.pos[r.pick_cand(ctx.cand_out[pi[i]])] - 1;
                    if (j > i && j < N) {
                        int k = -1; u32 cs = r.u(20);
                        if (cs < 10) { if (!ctx.cand_in[pi[i + 1]].empty()) k = aux.pos[r.pick_cand(ctx.cand_in[pi[i + 1]])]; }
                        else if (cs < 19) { if (!ctx.cand_out[pi[j]].empty()) k = aux.pos[r.pick_cand(ctx.cand_out[pi[j]])] - 1; }
                        else k = N;
                        if (k > j && k <= N) { mt = 1; mi = i; mj = j; mk = k; }
                    }
                }
            } else {
                int j = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 1);
                if (!ctx.cand_out[pi[j]].empty()) {
                    int k = aux.pos[r.pick_cand(ctx.cand_out[pi[j]])] - 1;
                    if (k > j && k <= N && !ctx.cand_out[pi[k]].empty()) {
                        int i = aux.pos[r.pick_cand(ctx.cand_out[pi[k]])] - 1;
                        if (i >= 0 && i < j) { mt = 1; mi = i; mj = j; mk = k; }
                    }
                }
            }
        } else if (oid == 3) {
            int u = ctx.mov[r.u(u32(nm))], a = aux.pos[u], lo = ctx.L[u], hi = ctx.Rb[u];
            if (it & 1ULL) { lo = max(lo, a - 24); hi = min(hi, a + 24); }
            if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_ins(a, b); }
        } else if (oid == 4 && N >= 3) {
            int Lb = r.rng(2, min(5, N - 1)), a = r.rng(1, N - Lb + 1), lo = 1, hi = N - Lb + 1;
            for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = max(lo, ctx.L[w] - i); hi = min(hi, ctx.Rb[w] - i); }
            if (it & 1ULL) { lo = max(lo, a - 32); hi = min(hi, a + 32); }
            if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_or(a, Lb, b); }
        } else if (oid == 5 && N >= 4) {
            int a = 1, Lb = 1; ctx.find_chain(pi, r.rng(1, N), tw, iqg, max_ch, a, Lb);
            if (Lb >= 2 && Lb < N) {
                int b = a;
                if (r.u(2) == 0) { bool ue = (r.u(2) == 0); const auto& cl = ue ? ctx.cand_out[pi[a + Lb - 1]] : ctx.cand_in[pi[a]]; if (!cl.empty()) { int p = aux.pos[r.pick_cand(cl)]; if (p < a || p > a + Lb - 1) b = ue ? ((a + Lb - 1 < p) ? (p - Lb) : p) : ((a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1)); } }
                if (b == a || b < 1 || b + Lb - 1 > N) { int lo = max(1, a - 48), hi = min(N - Lb + 1, a + 48); if (lo < hi) { b = r.rng(lo, hi - 1); if (b >= a) ++b; } }
                set_or(a, Lb, b);
            }
        } else if (oid == 6 && N >= 3) {
            if (r.u(100) < 60 || N < 5) {
                int ms = min(8, N), L1 = r.rng(1, min(4, ms - 1)), mn2 = (L1 == 1) ? 2 : 1, mx2 = min(4, ms - L1);
                if (mn2 <= mx2) { int L2 = r.rng(mn2, mx2), a = r.rng(1, N - L1 - L2 + 1); mt = 1; mi = a - 1; mj = a + L1 - 1; mk = a + L1 + L2 - 1; }
            } else {
                int k = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 1);
                int l1 = k, r2 = k + 1, cap2 = min(max_ch, 64), half = max(2, cap2 / 2);
                while (l1 > 1 && (k - l1 + 1) < half && ctx.ew(pi[l1 - 1], pi[l1], iqg) > tw) --l1;
                while (r2 < N && (r2 - k) < half && ctx.ew(pi[r2], pi[r2 + 1], iqg) > tw) ++r2;
                int L1 = k - l1 + 1, L2 = r2 - k;
                if (L1 + L2 >= 3 && L1 + L2 <= cap2) { mt = 1; mi = l1 - 1; mj = k; mk = r2; }
            }
        } else if (N >= 3) {
            int u = ctx.mov[r.u(u32(nm))], a = aux.pos[u], lo = ctx.L[u], hi = ctx.Rb[u];
            if (lo < hi) { if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } } int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_swp(a, b); }
        }
        if (mt == 0) continue;

        i64 dC = (mt == 1) ? ctx.rot_dC(aux, mi, mj, mk) : ctx.swp_dC(aux, pi, mi, mj);
        i64 nc = cur.cost + dC;
        if (nc > ccap) continue;
        i64 dG = 0, dE = 0; if (mt == 1) ctx.rot_dGE(pi, mi, mj, mk, dG, dE); else ctx.swp_dGE(pi, mi, mj, dG, dE);
        double dG_d = double(dG) * 1e-3, np = cpen(nc);
        if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * ctx.inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) { ++d_eval[bin]; continue; }
        i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
        double nr = ctx.calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
        if (dF < -1e-12) ++d_eval[bin];
        if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;
        if (!((mt == 1) ? ctx.feas_rot(pi, mi, mj, mk) : ctx.feas_swp(pi, mi, mj))) continue;

        if (dF < -1e-12) ++d_acc[bin];
        if (nc <= B) ++d_feas[bin];
        if (mt == 1) aux.apply_rot(pi, mi, mj, mk, ctx.O_, ctx.Pi_); else aux.apply_swp(pi, mi, mj, ctx.O_, ctx.Pi_);
        cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nr;
        c_pen = np; c_eff = ne; c_qg = max(1e-12, ctx.Q_sum + double(nG) * 1e-3); iqg = 1.0 / c_qg;
        ++oac[oid]; if (dF > 1e-12) { ++oim[oid]; ogn[oid] += dF; }
        if (uo) { ++wa; if (nc <= B) ++wf; }
        if (nc <= B && nr > bm.F + 1e-13) {
            EvalMetrics ex = ctx.eval_ex(pi);
            if (ex.cost <= B && ex.F > bm.F) { ogn[oid] += 2.0 * (ex.F - max(bm.F, ex.F - 1.0)); bm = ex; bpi = pi; ++oim[oid]; ++d_nb[bin]; }
            cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
        }
    }
    d_bpts[9] = calc_pts(ctx.data, bm, ctx.Q_sum);
    if (cfg.verbose) {
        std::printf("  [TRACE %s] T0=%.2e->T1=%.2e (dpct=%.2e) | FinalBandit=[%.2f %.2f %.2f %.2f %.2f %.2f %.2f %.2f]\n",
                    cfg.name, T0, T1, dpct, ow[0], ow[1], ow[2], ow[3], ow[4], ow[5], ow[6], ow[7]);
        for (int b = 0; b < 10; ++b) {
            std::printf("    %2d-%3d%%: NegAcc=%5.2f%% (%6llu/%7llu) | lam=%5.1f | NB=%3llu | Best=%.4f\n",
                        b * 10, (b + 1) * 10, 100.0 * double(d_acc[b]) / max<u64>(1, d_eval[b]),
                        (unsigned long long)d_acc[b], (unsigned long long)d_eval[b], d_lam[b],
                        (unsigned long long)d_nb[b], d_bpts[b]);
        }
    }
    return calc_pts(ctx.data, bm, ctx.Q_sum);
}

int main() {
    struct Case { std::string name; std::string path; double v04_ref; };
    std::vector<Case> cases = {
        {"stress_05_ht_n280",  "scripts/analysis/stress_tests/stress_05_heavytail_n280.in", 33.3974},
        {"stress_06_ht_n380",  "scripts/analysis/stress_tests/stress_06_heavytail_n380.in", 28.2453},
        {"stress_07_ht_n450",  "scripts/analysis/stress_tests/stress_07_heavytail_n450.in", 24.8412},
        {"stress_08_ht_n500",  "scripts/analysis/stress_tests/stress_08_heavytail_n500.in", 28.7088},
        {"stress_04_sp_n500",  "scripts/analysis/stress_tests/stress_04_sparse_n500.in",    37.3798},
        {"test_10_tight_n500", "tests/generated/test_10_tight_budget_n500.in",              22.9725},
        {"test_15_risk_n500",  "tests/generated/test_15_risk_n500.in",                      33.0362},
    };

    std::vector<Cfg> cfgs = {
        {"H0_v05_base",      0.42, 0.0045, 0.50, 0.88, 0.28, 0.040, false},
        {"H1_T1_0018",       0.42, 0.0018, 0.50, 0.88, 0.28, 0.040, false},
        {"H2_p30_calib",     0.45, 0.0040, 0.30, 0.88, 0.28, 0.040, false},
        {"H3_beta18_eps02",  0.42, 0.0045, 0.50, 0.88, 0.18, 0.020, false},
        {"H4_osc80_T1_0025", 0.42, 0.0025, 0.50, 0.80, 0.28, 0.025, false},
        {"H5_p35_osc80_b20", 0.45, 0.0030, 0.35, 0.80, 0.20, 0.025, false},
    };

    double sum_ht[6] = {0}, sum_gd[6] = {0};

    for (size_t ci = 0; ci < cases.size(); ++ci) {
        ProblemData d = read_from_file(cases[ci].path);
        Ctx ctx(d); ctx.preprocess();
        Rng r0(0x20262291CAFEBEEFULL);
        Vi s0; EvalMetrics m0; bool hv = false;
        for (int m = 0; m < 30; ++m) {
            Vi c = ctx.build_c(m, r0);
            if (ctx.iv_viol(c) == 0) { EvalMetrics em = ctx.eval_ex(c); if (em.cost <= d.B && (!hv || em.F > m0.F)) { hv = true; s0 = c; m0 = em; } }
        }
        // Short warmup 0.20s
        { Vi c = s0, b = s0; EvalMetrics cm = m0, bm = m0; Rng rw(0xAAAA1111ULL); run_sa_cfg(ctx, c, cm, b, bm, rw, 0.20, cfgs[0]); s0 = b; m0 = bm; }

        std::printf("\n[%s] v04_ref=%.4f\n", cases[ci].name.c_str(), cases[ci].v04_ref);
        for (size_t hi = 0; hi < cfgs.size(); ++hi) {
            Cfg c = cfgs[hi];
            if (hi == 0 && (ci == 1 || ci == 3)) c.verbose = true;
            rebuild_cands_cfg(ctx, double(m0.G_int) * 1e-3, c.beta_hi);
            Vi pi = s0, bp = s0; EvalMetrics cm = m0, bm = m0;
            Rng rs(0x1111222233334444ULL);
            double pts = run_sa_cfg(ctx, pi, cm, bp, bm, rs, 2.0, c);
            if (ci < 4) sum_ht[hi] += pts; else sum_gd[hi] += pts;
            std::printf("  %-18s: %7.4f (vs v04: %+.4f)\n", c.name, pts, pts - cases[ci].v04_ref);
        }
    }
    std::printf("\n=== ABLATION SUMMARY (2.0s SA each) ===\n");
    double v04_ht = 33.3974 + 28.2453 + 24.8412 + 28.7088;
    double v04_gd = 37.3798 + 22.9725 + 33.0362;
    for (size_t hi = 0; hi < cfgs.size(); ++hi) {
        std::printf("  %-18s | 4 HeavyTail = %8.4f (%+.4f vs v04, %+.4f vs H0) | 3 Guardrails = %8.4f (%+.4f vs v04, %+.4f vs H0)\n",
                    cfgs[hi].name, sum_ht[hi], sum_ht[hi] - v04_ht, sum_ht[hi] - sum_ht[0],
                    sum_gd[hi], sum_gd[hi] - v04_gd, sum_gd[hi] - sum_gd[0]);
    }
    return 0;
}
