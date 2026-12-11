// Macroscopic Barrier Diagnostic for v06:
// Answers the core scientific question for reaching CF 902+:
//   1) Does v05 hit an operator/basin ceiling or a time/throughput ceiling? (compare 4.65s vs 9.3s)
//   2) Does adding O(1) Lazy-Prefix Directed 4-Opt (Non-Adjacent Block Swap A-X-M-Y-D -> A-Y-M-X-D)
//      directly inside SA + Polish unlock macroscopic gains on the 6 representative tests?
// Strictly READ-ONLY on src/.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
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

// O(1) Lazy-Prefix Non-Adjacent Block Swap: X = [a..a+L1-1], M = [a+L1..b-1], Y = [b..b+L2-1]
// Requires 1 <= a, a + L1 < b (strictly non-adjacent, |M| >= 1), b + L2 - 1 <= N
static inline i64 bswp4_dC(const StateAux& aux, int a, int L1, int b, int L2) noexcept {
    i64 OX = aux.pO[a + L1 - 1] - aux.pO[a - 1], PX = aux.pP[a + L1 - 1] - aux.pP[a - 1];
    i64 OM = aux.pO[b - 1] - aux.pO[a + L1 - 1], PM = aux.pP[b - 1] - aux.pP[a + L1 - 1];
    i64 OY = aux.pO[b + L2 - 1] - aux.pO[b - 1], PY = aux.pP[b + L2 - 1] - aux.pP[b - 1];
    return (OY - OX) * PM + OM * (PX - PY) + (OY * PX - OX * PY);
}

static inline void bswp4_dGE(const Ctx& ctx, const Vi& pi, int a, int L1, int b, int L2, i64& dG, i64& dE) noexcept {
    const u32* sr = ctx.SR.data();
    const int st = ctx.st;
    int aL = pi[a - 1], x1 = pi[a], x2 = pi[a + L1 - 1], m1 = pi[a + L1];
    int m2 = pi[b - 1], y1 = pi[b], y2 = pi[b + L2 - 1], bR = pi[b + L2];
    u32 n1 = sr[aL * st + y1], n2 = sr[y2 * st + m1], n3 = sr[m2 * st + x1], n4 = sr[x2 * st + bR];
    u32 o1 = sr[aL * st + x1], o2 = sr[x2 * st + m1], o3 = sr[m2 * st + y1], o4 = sr[y2 * st + bR];
    dG = i64((n1 >> 10U) + (n2 >> 10U) + (n3 >> 10U) + (n4 >> 10U)) - i64((o1 >> 10U) + (o2 >> 10U) + (o3 >> 10U) + (o4 >> 10U));
    dE = i64((n1 & 1023U) + (n2 & 1023U) + (n3 & 1023U) + (n4 & 1023U)) - i64((o1 & 1023U) + (o2 & 1023U) + (o3 & 1023U) + (o4 & 1023U));
}

static inline bool feas_bswp4(const Ctx& ctx, const Vi& pi, int a, int L1, int b, int L2) noexcept {
    int dX = (b + L2) - (a + L1); // X moves right by dX = (b - a) + (L2 - L1) > 0
    int dM = L2 - L1;             // M shifts by L2 - L1 (0 when L1 == L2!)
    int dY = b - a;               // Y moves left by dY > 0
    const int *Lp = ctx.L.data(), *Rp = ctx.Rb.data();
    for (int t = a; t < a + L1; ++t) if (t + dX > Rp[pi[t]]) return false;
    for (int t = b; t < b + L2; ++t) if (t - dY < Lp[pi[t]]) return false;
    if (dM > 0) { for (int t = a + L1; t < b; ++t) if (t + dM > Rp[pi[t]]) return false; }
    else if (dM < 0) { for (int t = a + L1; t < b; ++t) if (t + dM < Lp[pi[t]]) return false; }
    if (ctx.has_dag) {
        Bs DX, AY;
        for (int t = a; t < a + L1; ++t) DX |= ctx.desc[pi[t]];
        for (int t = b; t < b + L2; ++t) {
            if (DX.test(pi[t])) return false;
            AY |= ctx.anc[pi[t]];
        }
        for (int t = a + L1; t < b; ++t) {
            int w = pi[t];
            if (DX.test(w) || AY.test(w)) return false;
        }
    }
    return true;
}

static inline void apply_bswp4(StateAux& aux, Vi& pi, int a, int L1, int b, int L2, const i64* O_, const i64* Pi_) noexcept {
    int tot = b + L2 - a;
    int buf[512];
    int p = 0;
    for (int t = b; t < b + L2; ++t) buf[p++] = pi[t];
    for (int t = a + L1; t < b; ++t) buf[p++] = pi[t];
    for (int t = a; t < a + L1; ++t) buf[p++] = pi[t];
    for (int i = 0; i < tot; ++i) pi[a + i] = buf[i];
    aux.rebuild(a, b + L2 - 1, pi, O_, Pi_);
}

static void run_sa_9op(const Ctx& ctx, Vi& pi, EvalMetrics& cur, Vi& bpi, EvalMetrics& bm,
                       const Vi& fb_pi, const EvalMetrics& fb_m, Rng& r,
                       double end_s, double Ts, double T1_rat, bool enable_4opt, u64& acc4_out, u64& it_out) {
    const int N = ctx.N;
    if (N <= 1 || ctx.mov.empty()) return;
    double s0 = ctx.elap(), bud = end_s - s0;
    if (bud <= 0.005) return;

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

    const int NOPS = enable_4opt ? 9 : 8;
    const double fl[9] = {0.03, 0.17, 0.15, 0.05, 0.04, 0.06, 0.06, 0.04, 0.04};
    const double mx[9] = {0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12, 0.18};
    double ow[9]       = {0.06, 0.24, 0.20, 0.09, 0.06, 0.12, 0.10, 0.06, 0.07};
    if (!enable_4opt) { ow[0]=0.07; ow[1]=0.26; ow[2]=0.20; ow[3]=0.10; ow[4]=0.06; ow[5]=0.13; ow[6]=0.11; ow[7]=0.07; }
    u32 cdf[9];
    auto reb_cdf = [&]() {
        double s = 0.0; for (int i = 0; i < NOPS; ++i) s += ow[i];
        u32 a = 0;
        for (int i = 0; i < NOPS - 1; ++i) { a += u32(std::llround((ow[i] / s) * 1024.0)); cdf[i] = min<u32>(1023U, a); }
        cdf[NOPS - 1] = 1024U;
    };
    reb_cdf();
    u32 otr[9] = {0}, oac[9] = {0}, oim[9] = {0};
    double ogn[9] = {0.0};
    u64 it = 0; u32 wa = 0, wf = 0;
    acc4_out = 0;

    while (true) {
        if ((it & 2047ULL) == 0ULL) {
            double ns = ctx.elap();
            if (ns >= end_s) break;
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
                            } else if (cur.F > bm.F + 1e-13) {
                                EvalMetrics ex = ctx.eval_ex(pi);
                                if (ex.cost <= B && ex.F > bm.F) { bm = ex; bpi = pi; }
                                cur = ex;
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
                    double rv[9], gv[9], sr = 0.0, sg = 0.0;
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

        int mt = 0, mi = 0, mj = 0, mk = 0, ml = 0;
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
        } else if (oid == 7 && N >= 3) {
            int u = ctx.mov[r.u(u32(nm))], a = aux.pos[u], lo = ctx.L[u], hi = ctx.Rb[u];
            if (lo < hi) {
                if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_swp(a, b);
            }
        } else if (oid == 8 && N >= 6) {
            // Directed 4-Opt: Non-Adjacent Block Swap (A-X-M-Y-D -> A-Y-M-X-D)
            // 50% Weak-Chain Swap, 50% Equal/Near-Equal Small Block Swap (candidate or local window)
            int a = 0, L1 = 0, b = 0, L2 = 0;
            if (r.u(2) == 0) {
                ctx.find_chain(pi, r.rng(1, N), tw, iqg, min(12, N / 4), a, L1);
                if (L1 >= 2) {
                    int sp2 = clamp(a + r.rng(-40, 40), 1, N);
                    ctx.find_chain(pi, sp2, tw, iqg, min(12, N / 4), b, L2);
                    if (b < a) { swap(a, b); swap(L1, L2); }
                }
            } else {
                L1 = r.rng(2, 4);
                L2 = (r.u(2) == 0) ? L1 : r.rng(2, 4);
                int a0 = r.rng(1, N - L1 + 1);
                // Candidate-guided second block or window +/-36
                int b0 = -1;
                if (r.u(2) == 0 && a0 > 1) {
                    const auto& co = ctx.cand_out[pi[a0 - 1]];
                    if (!co.empty()) b0 = aux.pos[r.pick_cand(co)];
                }
                if (b0 < 1 || b0 + L2 - 1 > N) {
                    int lo = max(1, a0 - 36), hi = min(N - L2 + 1, a0 + 36);
                    if (lo <= hi) b0 = r.rng(lo, hi);
                }
                if (b0 >= 1 && b0 + L2 - 1 <= N) {
                    if (a0 < b0) { a = a0; b = b0; } else { a = b0; b = a0; swap(L1, L2); }
                }
            }
            if (a >= 1 && L1 >= 1 && L2 >= 1 && a + L1 < b && b + L2 - 1 <= N) {
                mt = 3; mi = a; mj = L1; mk = b; ml = L2;
            }
        }

        if (mt == 0) continue;

        i64 dC = (mt == 1) ? ctx.rot_dC(aux, mi, mj, mk)
               : (mt == 2) ? ctx.swp_dC(aux, pi, mi, mj)
                           : bswp4_dC(aux, mi, mj, mk, ml);
        i64 nc = cur.cost + dC;
        if (nc > ccap) continue;
        i64 dG = 0, dE = 0;
        if (mt == 1) ctx.rot_dGE(pi, mi, mj, mk, dG, dE);
        else if (mt == 2) ctx.swp_dGE(pi, mi, mj, dG, dE);
        else bswp4_dGE(ctx, pi, mi, mj, mk, ml, dG, dE);

        double dG_d = double(dG) * 1e-3, np = cpen(nc);
        if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * ctx.inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) continue;

        i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
        double nr = ctx.calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
        if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;

        bool ok = (mt == 1) ? ctx.feas_rot(pi, mi, mj, mk)
                : (mt == 2) ? ctx.feas_swp(pi, mi, mj)
                            : feas_bswp4(ctx, pi, mi, mj, mk, ml);
        if (!ok) continue;

        if (mt == 1) aux.apply_rot(pi, mi, mj, mk, ctx.O_, ctx.Pi_);
        else if (mt == 2) aux.apply_swp(pi, mi, mj, ctx.O_, ctx.Pi_);
        else { apply_bswp4(aux, pi, mi, mj, mk, ml, ctx.O_, ctx.Pi_); ++acc4_out; }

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
    it_out = it;
}

int main(int argc, char** argv) {
    if (argc < 3) return 1;
    int mode = std::atoi(argv[2]); // 0=v05(4.2s), 1=v05+4opt(4.2s)
    ProblemData data = read_instance_file(argv[1]);
    Ctx ctx(data); ctx.preprocess();
    Rng r(0x20262291CAFEBEEFULL);

    struct Seed { Vi pi; int vi = 0; EvalMetrics m; };
    std::vector<Seed> vpool, infs;
    bool has_v = false; Vi bpi; EvalMetrics bm;
    auto reg = [&](Vi c, const EvalMetrics& m) {
        if (!has_v || m.F > bm.F) { has_v = true; bpi = c; bm = m; }
        vpool.push_back({std::move(c), 0, m});
    };
    for (int m = 0; m < 30; ++m) {
        Vi c = ctx.build_c(m, r); int vi = ctx.iv_viol(c); EvalMetrics em = ctx.eval_ex(c);
        if (vi == 0 && em.cost <= data.B) reg(std::move(c), em);
        else infs.push_back({std::move(c), vi, em});
    }
    // Tournament
    std::vector<std::size_t> tid;
    if (!vpool.empty()) {
        std::size_t bf = 0;
        for (std::size_t i = 1; i < vpool.size(); ++i) if (vpool[i].m.F > vpool[bf].m.F) bf = i;
        tid.push_back(bf);
        auto pd = [&](auto bt) {
            std::size_t bi = bf;
            for (std::size_t i = 0; i < vpool.size(); ++i) {
                bool dp = false; for (std::size_t p : tid) if (vpool[i].pi == vpool[p].pi) { dp = true; break; }
                if (!dp && (bi == bf || bt(vpool[i], vpool[bi]))) bi = i;
            }
            if (bi != bf) tid.push_back(bi);
        };
        pd([](const Seed& a, const Seed& b) { return a.m.cost < b.m.cost; });
        pd([](const Seed& a, const Seed& b) { return a.m.G_int > b.m.G_int; });
    }
    if (tid.size() >= 2) {
        double slot = min(0.13, 0.36 / double(tid.size()));
        for (std::size_t id : tid) {
            Vi cpi = vpool[id].pi, bp = cpi; EvalMetrics cm = vpool[id].m, em = cm;
            ctx.run_sa(cpi, cm, bp, em, bpi, bm, r, ctx.elap() + slot, true, 0.90, 0.015);
            if (em.cost <= data.B && em.F > bm.F) { bm = em; bpi = bp; }
        }
    }
    ctx.rebuild_candidates(double(bm.G_int) * 1e-3);

    u64 acc4 = 0, its = 0;
    Vi cpi = bpi; EvalMetrics cm = bm;
    run_sa_9op(ctx, cpi, cm, bpi, bm, bpi, bm, r, 4.20, 0.42, 0.0045, mode == 1, acc4, its);
    ctx.polish(bpi, bm);
    ctx.wdp(bpi, bm, 12, 0.15);
    ctx.polish(bpi, bm);
    if (TL - ctx.elap() > 0.18) {
        Vi c2 = bpi; EvalMetrics m2 = bm;
        u64 a4b = 0, it2 = 0;
        run_sa_9op(ctx, c2, m2, bpi, bm, bpi, bm, r, TL - 0.08, 0.16, 0.003, mode == 1, a4b, it2);
        acc4 += a4b; its += it2;
        ctx.polish(bpi, bm);
        double re = TL - ctx.elap();
        if (re > 0.03) ctx.wdp(bpi, bm, 12, min(0.10, re));
    }

    std::printf("%s | %s | pts=%.6f | its=%.1fM | acc4=%6llu | ok=%d\n",
                argv[1], (mode == 0 ? "B0_8op" : "M1_9op4"), calc_points(data, bm),
                double(its) * 1e-6, (unsigned long long)acc4, int(ctx.verify_valid(bpi)));
    return 0;
}
