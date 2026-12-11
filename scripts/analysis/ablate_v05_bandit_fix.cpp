// Focused Ablation: Fix AdjSwap Bandit Hijack (ow[0]=1.00 stealing 66% of SA on heavy_tail!)
// Compares B0 (current v05), B1 (Capped + Normalized Bandit), B2 (Capped + Anti-Jitter dF > 2.5*T), B3 (Fixed weights)
// on 4 heavy_tail stress tests + 4 guardrails (stress_04, test_05, test_10, test_15).

#include <algorithm>
#include <array>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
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

// mode: 0 = B0 (current v05), 1 = B1 (capped+norm), 2 = B2 (capped+norm+anti-jitter), 3 = B3 (fixed)
static double run_sa_mode(const Ctx& ctx, Vi& pi, EvalMetrics& cur, Vi& bpi, EvalMetrics& bm,
                          Rng& r, double dur, int mode, double out_ow[8]) {
    int N = ctx.N;
    StateAux aux; aux.init(pi, ctx.O_, ctx.Pi_, N);
    i64 B = ctx.data.B;
    bool uo = (ctx.rho_B >= 0.65 || cur.cost > (B * 88) / 100);
    double eps0 = uo ? ((ctx.rho_B > 0.92) ? 0.040 : 0.025) : 0.0;
    i64 cap0 = uo ? (B + i64(double(B) * eps0)) : B;

    double dmed = 0.0;
    auto tp = ctx.calib_T(pi, aux, cur, cap0, r, 0.42, 0.0045, dmed);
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
    const double fl[NOPS] = {0.03, 0.16, 0.12, 0.05, 0.04, 0.06, 0.06, 0.04};
    const double mx[NOPS] = {0.14, 0.36, 0.32, 0.16, 0.12, 0.20, 0.18, 0.14};
    double ow[NOPS] = {0.08, 0.26, 0.18, 0.11, 0.07, 0.12, 0.11, 0.07};
    if (mode == 3) {
        double fw[NOPS] = {0.07, 0.27, 0.22, 0.09, 0.06, 0.12, 0.11, 0.06};
        for (int i = 0; i < NOPS; ++i) ow[i] = fw[i];
    }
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
    double s0 = now_s();

    while (true) {
        if ((it & 2047ULL) == 0ULL) {
            double ns = now_s() - s0;
            if (ns >= dur) break;
            double pr = min(1.0, ns / dur);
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
                        if (cur.cost > B && bm.F > -1e90 && bm.cost <= B) {
                            pi = bpi; cur = bm; aux.rebuild(1, N, pi, ctx.O_, ctx.Pi_);
                            c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
                            tw = ctx.refresh_weak(pi, iqg, wpos, nw);
                        }
                    }
                }
                c_pen = cpen(cur.cost); c_eff = cur.F - c_pen;
            }
            if (mode != 3 && it > 0 && (it & 8191ULL) == 0ULL) {
                u64 tsig = 0; for (int i = 0; i < NOPS; ++i) tsig += u64(oac[i]) + 5ULL * u64(oim[i]);
                if (tsig >= 8ULL) {
                    double rv[NOPS], gv[NOPS], sr = 0.0, sg = 0.0;
                    for (int i = 0; i < NOPS; ++i) {
                        double tr = max(1.0, double(otr[i]));
                        rv[i] = double(oac[i] + 5U * oim[i]) / tr;
                        gv[i] = ogn[i] / tr;
                        sr += rv[i]; sg += gv[i];
                    }
                    if (sr > 0.0) {
                        double sumw = 0.0;
                        for (int i = 0; i < NOPS; ++i) {
                            double rn = rv[i] / sr, gn = (sg > 0.0) ? (gv[i] / sg) : rn;
                            double nw_i = 0.80 * ow[i] + 0.20 * (0.5 * rn + 0.5 * gn);
                            if (mode == 0) ow[i] = max(fl[i], nw_i);
                            else ow[i] = clamp(nw_i, fl[i], mx[i]);
                            sumw += ow[i];
                        }
                        if (mode >= 1 && sumw > 0.0) {
                            for (int i = 0; i < NOPS; ++i) ow[i] = clamp(ow[i] / sumw, fl[i], mx[i]);
                        }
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
        if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * ctx.inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) continue;
        i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
        double nr = ctx.calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
        if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;
        if (!((mt == 1) ? ctx.feas_rot(pi, mi, mj, mk) : ctx.feas_swp(pi, mi, mj))) continue;

        if (mt == 1) aux.apply_rot(pi, mi, mj, mk, ctx.O_, ctx.Pi_); else aux.apply_swp(pi, mi, mj, ctx.O_, ctx.Pi_);
        cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nr;
        c_pen = np; c_eff = ne; c_qg = max(1e-12, ctx.Q_sum + double(nG) * 1e-3); iqg = 1.0 / c_qg;

        if (mode == 2) {
            if (dF > 2.5 * T) { ++oac[oid]; ++oim[oid]; ogn[oid] += dF; }
            else if (dF < -0.5 * T) { ++oac[oid]; }
        } else {
            ++oac[oid];
            if (dF > 1e-12) { ++oim[oid]; ogn[oid] += dF; }
        }
        if (uo) { ++wa; if (nc <= B) ++wf; }
        if (nc <= B && nr > bm.F + 1e-13) {
            EvalMetrics ex = ctx.eval_ex(pi);
            if (ex.cost <= B && ex.F > bm.F) {
                double boost = (mode == 2) ? 8.0 : 2.0;
                ogn[oid] += boost * (ex.F - max(bm.F, ex.F - 1.0));
                bm = ex; bpi = pi; oim[oid] += (mode == 2 ? 3U : 1U);
            }
            cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
        }
    }
    double sw = 0.0; for (int i = 0; i < NOPS; ++i) sw += ow[i];
    for (int i = 0; i < NOPS; ++i) out_ow[i] = ow[i] / sw;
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
        {"test_05_gain_n500",  "tests/generated/test_05_gain_n500.in",                      42.4185},
        {"test_10_tight_n500", "tests/generated/test_10_tight_budget_n500.in",              22.9725},
        {"test_15_risk_n500",  "tests/generated/test_15_risk_n500.in",                      33.0362},
    };
    const char* mnames[4] = {"B0_v05_hijacked", "B1_CapNorm", "B2_CapAntiJit", "B3_Fixed"};
    double sum_ht[4] = {0}, sum_gd[4] = {0};

    for (size_t ci = 0; ci < cases.size(); ++ci) {
        ProblemData d = read_from_file(cases[ci].path);
        Ctx ctx(d); ctx.preprocess();
        Rng r0(0x20262291CAFEBEEFULL);
        Vi s0; EvalMetrics m0; bool hv = false;
        for (int m = 0; m < 30; ++m) {
            Vi c = ctx.build_c(m, r0);
            if (ctx.iv_viol(c) == 0) { EvalMetrics em = ctx.eval_ex(c); if (em.cost <= d.B && (!hv || em.F > m0.F)) { hv = true; s0 = c; m0 = em; } }
        }
        double dummy[8];
        { Vi c = s0, b = s0; EvalMetrics cm = m0, bm = m0; Rng rw(0xAAAA1111ULL); run_sa_mode(ctx, c, cm, b, bm, rw, 0.20, 1, dummy); s0 = b; m0 = bm; }
        ctx.rebuild_candidates(double(m0.G_int) * 1e-3);

        std::printf("\n[%s] v04_ref=%.4f\n", cases[ci].name.c_str(), cases[ci].v04_ref);
        for (int m = 0; m < 4; ++m) {
            Vi pi = s0, bp = s0; EvalMetrics cm = m0, bm = m0;
            Rng rs(0x1111222233334444ULL);
            double ow[8];
            double pts = run_sa_mode(ctx, pi, cm, bp, bm, rs, 2.5, m, ow);
            if (ci < 4) sum_ht[m] += pts; else sum_gd[m] += pts;
            std::printf("  %-16s: %7.4f (vs v04: %+.4f) | w=[%.2f %.2f %.2f %.2f %.2f %.2f %.2f %.2f]\n",
                        mnames[m], pts, pts - cases[ci].v04_ref,
                        ow[0], ow[1], ow[2], ow[3], ow[4], ow[5], ow[6], ow[7]);
        }
    }
    double v04_ht = 33.3974 + 28.2453 + 24.8412 + 28.7088;
    double v04_gd = 37.3798 + 42.4185 + 22.9725 + 33.0362;
    std::printf("\n=== BANDIT FIX SUMMARY (2.5s SA each) ===\n");
    for (int m = 0; m < 4; ++m) {
        std::printf("  %-16s | 4 HeavyTail = %8.4f (%+.4f vs v04, %+.4f vs B0) | 4 Guardrails = %8.4f (%+.4f vs v04, %+.4f vs B0)\n",
                    mnames[m], sum_ht[m], sum_ht[m] - v04_ht, sum_ht[m] - sum_ht[0],
                    sum_gd[m], sum_gd[m] - v04_gd, sum_gd[m] - sum_gd[0]);
    }
    return 0;
}
