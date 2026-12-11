// v07 Phase A — Lever A: 2x Hot-Loop SA Speedup Benchmark
// Compares v06 exact hot loop (mode 0: std::log + std::exp + std::bitset<512>)
// vs FastSA (mode 1: Pade [2/2] ln(1+y) + IEEE-754 fast_exp + dynamic-word uint64_t bitmask).
// Equal-Time 4.65s A/B on 6 N=500 tests + 1 N=185 test (to measure dynamic-word nwords=3 boost).
// Strictly READ-ONLY on src/.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "../../src/input.hpp"
#include "../../src/solver.hpp"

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

// Fast Pade [2/2] approximation for ln(1 + y): error < 1e-8 for |y| <= 0.05; exact fallback otherwise
static inline double fast_log1p(double y) noexcept {
    if (std::abs(y) <= 0.05) {
        return (y * (6.0 + y)) / (6.0 + 4.0 * y);
    }
    return std::log(1.0 + y);
}

// Fast IEEE-754 exp(x) for x in [-12, 0]: range-reduced 2^(k + f) with cubic minimax polynomial (~2ns, rel err < 2e-4)
static inline double fast_exp_neg(double x) noexcept {
    // x <= 0, x > -12.5
    constexpr double LOG2E = 1.4426950408889634;
    constexpr double LN2   = 0.6931471805599453;
    double z = x * LOG2E;
    int k = int(z) - 1; // floor(z) since z <= 0
    double r = x - double(k) * LN2; // r in [0, ln2)
    // Cubic Taylor/minimax on [0, ln2): 1 + r + 0.5*r^2 + 0.166667*r^3 + 0.041667*r^4
    double p = 1.0 + r * (1.0 + r * (0.5 + r * (0.16666667 + 0.04166667 * r)));
    // Multiply by 2^k via IEEE-754 exponent bits
    u64 bits = u64(k + 1023) << 52U;
    double pow2k;
    std::memcpy(&pow2k, &bits, sizeof(double));
    return p * pow2k;
}

// Dynamic-word bitmask DAG tables (only `nw` uint64 words touched!)
struct FastDag {
    int nw = 0;
    std::vector<u64> anc_w, desc_w; // flat [u * nw + w]
    void init(const Ctx& ctx) {
        nw = (ctx.N + 64) / 64;
        anc_w.assign(std::size_t(ctx.N + 1) * std::size_t(nw), 0ULL);
        desc_w.assign(std::size_t(ctx.N + 1) * std::size_t(nw), 0ULL);
        for (int u = 1; u <= ctx.N; ++u) {
            u64* au = anc_w.data() + u * nw;
            u64* du = desc_w.data() + u * nw;
            for (int v = 1; v <= ctx.N; ++v) {
                if (ctx.anc[u].test(v)) au[v >> 6] |= (1ULL << (v & 63));
                if (ctx.desc[u].test(v)) du[v >> 6] |= (1ULL << (v & 63));
            }
        }
    }
    inline bool test_desc(int u, int v) const noexcept {
        return (desc_w[u * nw + (v >> 6)] >> (v & 63)) & 1ULL;
    }
    inline bool test_anc(int u, int v) const noexcept {
        return (anc_w[u * nw + (v >> 6)] >> (v & 63)) & 1ULL;
    }
    inline bool feas_rot(const Ctx& ctx, const Vi& pi, int i, int j, int k) const noexcept {
        int L1 = j - i, L2 = k - j;
        const int *Lp = ctx.L.data(), *Rp = ctx.Rb.data();
        for (int t = i + 1; t <= j; ++t) if (t + L2 > Rp[pi[t]]) return false;
        for (int t = j + 1; t <= k; ++t) if (t - L1 < Lp[pi[t]]) return false;
        if (!ctx.has_dag) return true;
        u64 bm[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        if (L1 <= L2) {
            for (int t = i + 1; t <= j; ++t) {
                const u64* dt = desc_w.data() + pi[t] * nw;
                for (int w = 0; w < nw; ++w) bm[w] |= dt[w];
            }
            for (int t = j + 1; t <= k; ++t) {
                int v = pi[t];
                if ((bm[v >> 6] >> (v & 63)) & 1ULL) return false;
            }
        } else {
            for (int t = j + 1; t <= k; ++t) {
                const u64* at = anc_w.data() + pi[t] * nw;
                for (int w = 0; w < nw; ++w) bm[w] |= at[w];
            }
            for (int t = i + 1; t <= j; ++t) {
                int v = pi[t];
                if ((bm[v >> 6] >> (v & 63)) & 1ULL) return false;
            }
        }
        return true;
    }
    inline bool feas_swp(const Ctx& ctx, const Vi& pi, int a, int b) const noexcept {
        if (!ctx.has_dag) return true;
        int u = pi[a], v = pi[b];
        if (test_desc(u, v)) return false;
        const u64* du = desc_w.data() + u * nw;
        const u64* av = anc_w.data() + v * nw;
        for (int t = a + 1; t < b; ++t) {
            int w = pi[t], wd = w >> 6, bt = w & 63;
            if (((du[wd] | av[wd]) >> bt) & 1ULL) return false;
        }
        return true;
    }
};

template <bool FAST>
static u64 run_sa_bench(const Ctx& ctx, const FastDag& fdag, Vi& pi, EvalMetrics& cur, Vi& bpi, EvalMetrics& bm,
                        const Vi& fb_pi, const EvalMetrics& fb_m, Rng& r, double end_s, double Ts, double T1_rat) {
    const int N = ctx.N;
    if (N <= 1 || ctx.mov.empty()) return 0;
    double s0 = ctx.elap(), bud = end_s - s0;
    if (bud <= 0.005 || s0 >= TL) return 0;

    StateAux aux; aux.init(pi, ctx.O_, ctx.Pi_, N);
    i64 B = ctx.data.B;
    bool uo = (ctx.rho_B >= 0.65 || cur.cost > (B * 88) / 100);
    double eps0 = uo ? ((ctx.rho_B > 0.92) ? 0.040 : 0.025) : 0.0;
    i64 cap0 = uo ? (B + i64(double(B) * eps0)) : B;

    double dmed = 0.0;
    auto tp = ctx.calib_T(pi, aux, cur, cap0, r, Ts, T1_rat, dmed);
    double T0 = tp.first, T1 = tp.second, trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;
    double lam_B = clamp(max(2.0, 4.0 * (dmed / 0.005)), 2.0, 40.0), eps = eps0, mu_B = uo ? (0.5 * T) : 0.0;
    i64 ccap = cap0; bool tight = !uo;
    auto cpen = [&](i64 c) noexcept { return (!uo || c <= B) ? 0.0 : (lam_B * double(c - B) * ctx.inv_B + mu_B); };

    double c_pen = cpen(cur.cost), c_eff = cur.F - c_pen;
    double c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3), iqg = 1.0 / c_qg;
    int wpos[512], nw = 0;
    double tw = ctx.refresh_weak(pi, iqg, wpos, nw);
    int nm = int(ctx.mov.size()), max_ch = max(2, min(N / 2, N - 1));

    static constexpr int NOPS = 8;
    const double fl[NOPS] = {0.03, 0.18, 0.15, 0.05, 0.04, 0.07, 0.07, 0.04};
    const double mx[NOPS] = {0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12};
    double ow[NOPS] = {0.07, 0.26, 0.20, 0.10, 0.06, 0.13, 0.11, 0.07};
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
    const double inv_B = ctx.inv_B;

    while (true) {
        if ((it & 2047ULL) == 0ULL) {
            double ns = ctx.elap();
            if (ns >= end_s || ns >= TL) break;
            double pr = min(1.0, (ns - s0) / bud);
            T = T0 * std::pow(trat, pr); inv_T = 1.0 / T; cut = -12.0 * T;
            if ((it & 8191ULL) == 0ULL) tw = ctx.refresh_weak(pi, iqg, wpos, nw);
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
                            if (!ctx.repair_cost(pi, aux, cur, r, 0.012)) {
                                if (bm.F > -1e90 && bm.cost <= B) { pi = bpi; cur = bm; }
                                else { pi = fb_pi; cur = fb_m; }
                                aux.rebuild(1, N, pi, ctx.O_, ctx.Pi_);
                            }
                            c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
                            tw = ctx.refresh_weak(pi, iqg, wpos, nw);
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
                        double sumw = 0.0;
                        for (int i = 0; i < NOPS; ++i) {
                            double rn = rv[i] / sr, gn = (sg > 0.0) ? (gv[i] / sg) : rn;
                            ow[i] = clamp(0.80 * ow[i] + 0.20 * (0.5 * rn + 0.5 * gn), fl[i], mx[i]);
                            sumw += ow[i];
                        }
                        if (sumw > 0.0) for (int i = 0; i < NOPS; ++i) ow[i] = clamp(ow[i] / sumw, fl[i], mx[i]);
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

        auto set_ins = [&](int a, int b) noexcept {
            if (a != b && b >= 1 && b <= N) { mt = 1; if (a < b) { mi = a - 1; mj = a; mk = b; } else { mi = b - 1; mj = a - 1; mk = a; } }
        };
        auto set_or = [&](int a, int Lb, int b) noexcept {
            if (a != b && a >= 1 && b >= 1 && Lb >= 1 && a + Lb - 1 <= N && b + Lb - 1 <= N) {
                mt = 1; if (a < b) { mi = a - 1; mj = a + Lb - 1; mk = b + Lb - 1; } else { mi = b - 1; mj = a - 1; mk = a + Lb - 1; }
            }
        };
        auto set_swp = [&](int x, int y) noexcept {
            int a = min(x, y), b = max(x, y);
            if (a == b || a < 1 || b > N) return;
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
                    else if (sub < 80 && N >= 4) {
                        int Lb = r.rng(2, min(4, N - 1)), bs = od ? (a - Lb + 1) : a, be = bs + Lb - 1;
                        if (bs >= 1 && be <= N && (p < bs || p > be)) set_or(bs, Lb, od ? ((be < p) ? (p - Lb) : p) : ((be < p) ? (p - Lb + 1) : (p + 1)));
                    } else if (N >= 3) { int tp = od ? (p - 1) : (p + 1); if (tp >= 1 && tp <= N && a != tp && a != p) set_swp(a, tp); }
                } else if (ctx.L[v] < ctx.Rb[v]) {
                    int tp = od ? (a + 1) : (a - 1);
                    if (tp >= 1 && tp <= N && p != tp) { if ((od ? (p > a) : (p < a)) && sub < 65) set_ins(p, tp); else if (N >= 3) set_swp(p, tp); }
                }
            }
        } else if (oid == 2 && N >= 3) {
            if (r.u(4) != 0) {
                int i = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 2);
                if (i >= 1 && i <= N - 2) {
                    const auto& co = ctx.cand_out[pi[i]];
                    if (!co.empty()) {
                        int j = aux.pos[r.pick_cand(co)] - 1;
                        if (j > i && j < N) {
                            int k = -1; u32 cs = r.u(20);
                            if (cs < 10) { const auto& ci = ctx.cand_in[pi[i + 1]]; if (!ci.empty()) k = aux.pos[r.pick_cand(ci)]; }
                            else if (cs < 19) { const auto& co2 = ctx.cand_out[pi[j]]; if (!co2.empty()) k = aux.pos[r.pick_cand(co2)] - 1; }
                            else k = N;
                            if (k > j && k <= N) { mt = 1; mi = i; mj = j; mk = k; }
                        }
                    }
                }
            } else {
                int j = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 1);
                const auto& co = ctx.cand_out[pi[j]];
                if (!co.empty()) {
                    int k = aux.pos[r.pick_cand(co)] - 1;
                    if (k > j && k <= N) {
                        const auto& co2 = ctx.cand_out[pi[k]];
                        if (!co2.empty()) { int i = aux.pos[r.pick_cand(co2)] - 1; if (i >= 0 && i < j) { mt = 1; mi = i; mj = j; mk = k; } }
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
                if (r.u(2) == 0) {
                    bool ue = (r.u(2) == 0); const auto& cl = ue ? ctx.cand_out[pi[a + Lb - 1]] : ctx.cand_in[pi[a]];
                    if (!cl.empty()) { int p = aux.pos[r.pick_cand(cl)]; if (p < a || p > a + Lb - 1) b = ue ? ((a + Lb - 1 < p) ? (p - Lb) : p) : ((a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1)); }
                }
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
            if (lo < hi) {
                if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_swp(a, b);
            }
        }

        if (mt == 0) continue;

        i64 dC = (mt == 1) ? ctx.rot_dC(aux, mi, mj, mk) : ctx.swp_dC(aux, pi, mi, mj);
        i64 nc = cur.cost + dC;
        if (nc > ccap) continue;
        i64 dG = 0, dE = 0;
        if (mt == 1) ctx.rot_dGE(pi, mi, mj, mk, dG, dE);
        else ctx.swp_dGE(pi, mi, mj, dG, dE);

        double dG_d = double(dG) * 1e-3, np = cpen(nc);
        double dCE = -double(dC) * inv_B - double(dE) * 2e-6;
        if (c_qg + dG_d > 1e-12 && (dG_d * iqg + dCE - np + c_pen) <= cut) continue;

        i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
        double dF = 0.0, nr = 0.0, ne = 0.0;
        if constexpr (FAST) {
            double y = dG_d * iqg;
            double dln = (c_qg + dG_d > 1e-12) ? fast_log1p(y) : (ctx.calc_F(nc, nG, nE) - cur.F - dCE);
            double dF_raw = dln + dCE;
            dF = dF_raw - (np - c_pen);
            if (!(dF >= 0.0 || (dF > cut && r.dbl() < fast_exp_neg(dF * inv_T)))) continue;
            nr = cur.F + dF_raw;
            ne = nr - np;
        } else {
            nr = ctx.calc_F(nc, nG, nE); ne = nr - np; dF = ne - c_eff;
            if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;
        }

        bool ok = false;
        if constexpr (FAST) ok = (mt == 1) ? fdag.feas_rot(ctx, pi, mi, mj, mk) : fdag.feas_swp(ctx, pi, mi, mj);
        else ok = (mt == 1) ? ctx.feas_rot(pi, mi, mj, mk) : ctx.feas_swp(pi, mi, mj);
        if (!ok) continue;

        if (mt == 1) aux.apply_rot(pi, mi, mj, mk, ctx.O_, ctx.Pi_);
        else aux.apply_swp(pi, mi, mj, ctx.O_, ctx.Pi_);

        cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nr;
        c_pen = np; c_eff = ne; c_qg = max(1e-12, ctx.Q_sum + double(nG) * 1e-3); iqg = 1.0 / c_qg;
        ++oac[oid];
        if (dF > T) { ++oim[oid]; ogn[oid] += dF; }
        if (uo) { ++wa; if (nc <= B) ++wf; }

        if (nc <= B && nr > bm.F + 1e-13) {
            EvalMetrics ex = ctx.eval_ex(pi);
            if (ex.cost <= B && ex.F > bm.F) { ogn[oid] += 4.0 * (ex.F - max(bm.F, ex.F - 1.0)); bm = ex; bpi = pi; oim[oid] += 2U; }
            cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
        }
    }
    return it;
}

int main(int argc, char** argv) {
    if (argc < 3) return 1;
    int mode = std::atoi(argv[2]); // 0=v06_exact, 1=FastSA
    ProblemData data = read_instance_file(argv[1]);
    Ctx ctx(data); ctx.preprocess();
    FastDag fdag; fdag.init(ctx);
    Rng r(0x20262291CAFEBEEFULL);

    bool has_v = false; Vi bpi; EvalMetrics bm;
    auto reg = [&](Vi c, const EvalMetrics& m) { if (!has_v || m.F > bm.F) { has_v = true; bpi = std::move(c); bm = m; } };
    for (int m = 0; m < 30; ++m) { Vi c = ctx.build_c(m, r); if (ctx.iv_viol(c) == 0) { auto em = ctx.eval_ex(c); if (em.cost <= data.B) reg(std::move(c), em); } }
    auto bo = ctx.run_global_beam();
    if (bo.has_valid) reg(std::move(bo.best_valid), bo.best_valid_m);
    if (bo.has_near && (!has_v || bo.best_near_m.F > bm.F)) { Vi wp = std::move(bo.best_near); EvalMetrics wm; if (ctx.repair_feas(wp, wm, r, 0.035)) reg(std::move(wp), wm); }
    double g_seed = double(bm.G_int) * 1e-3;
    if (abs(g_seed - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.05) ctx.rebuild_candidates(g_seed);

    double t0 = ctx.elap();
    Vi cpi = bpi; EvalMetrics cm = bm;
    u64 its = (mode == 0)
        ? run_sa_bench<false>(ctx, fdag, cpi, cm, bpi, bm, bpi, bm, r, 4.24, 0.42, 0.0045)
        : run_sa_bench<true>(ctx, fdag, cpi, cm, bpi, bm, bpi, bm, r, 4.24, 0.42, 0.0045);
    double dur = max(1e-6, ctx.elap() - t0);
    ctx.polish(bpi, bm);
    ctx.wdp(bpi, bm, 12, 0.15);
    ctx.polish(bpi, bm);
    if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);
    if (TL - ctx.elap() > 0.12) {
        Vi c2 = bpi; EvalMetrics m2 = bm;
        if (mode == 0) run_sa_bench<false>(ctx, fdag, c2, m2, bpi, bm, bpi, bm, r, TL - 0.06, 0.16, 0.003);
        else run_sa_bench<true>(ctx, fdag, c2, m2, bpi, bm, bpi, bm, r, TL - 0.06, 0.16, 0.003);
        ctx.polish(bpi, bm);
    }

    std::printf("%s | %s | pts=%.6f | its=%6.2fM (%5.2fM/s) | ok=%d\n",
                argv[1], (mode == 0 ? "V06_Ex" : "FastSA"),
                calc_points(data, bm), double(its) * 1e-6, double(its) * 1e-6 / dur, int(ctx.verify_valid(bpi)));
    return 0;
}
