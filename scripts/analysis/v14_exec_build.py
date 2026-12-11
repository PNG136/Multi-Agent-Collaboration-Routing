#!/usr/bin/env python3
"""
v14 execution package — compact variant builder (single source of truth for prototype == final src/solver.hpp).

make_v14(ewq=True, c1=False, re=False, inst=False, check=False) patches experiments/archive/solver_v12.hpp into:
  * T4      : flat StateAux arrays, LUT pick (256 levels), clz Metropolis, elap() every 8192, Smith oid==3 (!lock_struct),
              CPU-clock beam, selective_eject25 removed, int16 quantized EW cache EQ + ce[] with lossless prefilter.
  * T4_c1   : T4 + 0-ms dual-potential lookahead in beam (duals reused from rebuild_candidates) + Ts=0.28 if beam seed wins.
  * T4_re   : T4 + one-shot mid-run candidate re-rank (t_SA >= 1.6s) by bm.G_int and ac_eff.
inst=True adds MIPS counters (stderr); check=True adds abort-on-violation assertions for ce[] and filter losslessness.
NEVER writes src/ or submit/ by itself.
"""
from __future__ import annotations

import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
V12_HPP = ROOT / "experiments" / "archive" / "solver_v12.hpp"
PRAGMA = '#pragma GCC optimize("O3,unroll-loops")\n'
CFLAGS = ["g++", "-O3", "-funroll-loops", "-std=c++20", "-Wall", "-Wextra"]


def rep(s: str, old: str, new: str, tag: str) -> str:
    c = s.count(old)
    if c != 1:
        raise RuntimeError(f"anchor {tag}: count={c}\n{old[:300]}")
    return s.replace(old, new, 1)


RUN_SA = r'''    // ==================== Phase 2 SA: int16 Quantized-EW Lossless Prefilter + clz Metropolis + 8-Op Bandit ====================

    void run_sa(Vi& pi, EvalMetrics& cur, Vi& bpi, EvalMetrics& bm, const Vi& fb_pi, const EvalMetrics& fb_m,
                Rng& r, double end_s, bool en_osc, double Ts, double T1_rat) const {
        if (N <= 1 || mov.empty()) return;
        double s0 = elap(), bud = end_s - s0;
        if (bud <= 0.005 || s0 >= TL) return;

        pi.resize(N + 2);
        StateAux aux; aux.init(pi, O_, Pi_, N);
        i64 B = data.B;
        bool uo = en_osc && (rho_B >= 0.65 || cur.cost > (B * 88) / 100);
        double eps0 = uo ? ((rho_B > 0.92) ? 0.040 : 0.025) : 0.0;
        i64 cap0 = uo ? (B + i64(double(B) * eps0)) : B;

        double dmed = 0.0;
        auto tp = calib_T(pi, aux, cur, cap0, r, Ts, T1_rat, dmed);
        double T0 = tp.first, T1 = tp.second, trat = T1 / T0, T = T0, cut = -12.0 * T;
        const bool use_c3 = (!lock_struct) && (Ts > 0.25);
        double ed = T0 / max(1e-9, Ts);
        double Tm = clamp(0.12 * ed, min(T1 * 2.0, T0 * 0.90), T0 * 0.90);
        double Tc = clamp(0.008 * ed, min(T1 * 1.1, Tm * 0.50), Tm * 0.50);
        double lam_B = clamp(max(2.0, 4.0 * (dmed / 0.005)), 2.0, 40.0), eps = eps0, mu_B = uo ? (0.5 * T) : 0.0;
        i64 ccap = cap0; bool tight = !uo;
        auto cpen = [&](i64 c) noexcept { return (!uo || c <= B) ? 0.0 : (lam_B * double(c - B) * inv_B + mu_B); };

        double c_pen = cpen(cur.cost), c_eff = cur.F - c_pen;
        double c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3), iqg = 1.0 / c_qg;

        // EQ[u][v] = round(ew(u,v,iq0) / ies) (row/col 0 = 0), ce[k] = EQ[pi[k]][pi[k+1]] for k = 0..N
        std::vector<int16_t> EQ(st * st, 0);
        int16_t ce[512];
        int wpos[512], nw = 0, tq = 0;
        double iq0 = 0.0, ies = 1.0, mg = 0.0;
        u32 max_s = 1, max_r = 1;
        for (int u = 1; u <= N; ++u) {
            const u32* srow = SR.data() + u * st;
            for (int v = 1; v <= N; ++v) { max_s = max(max_s, srow[v] >> 10U); max_r = max(max_r, srow[v] & 1023U); }
        }
        int* const pi_p = pi.data();
        const int* const Lp = L.data();
        const int* const Rp = Rb.data();
        int16_t* const E = EQ.data();
        auto ceu = [&](int k) noexcept { ce[k] = E[pi_p[k] * st + pi_p[k + 1]]; };
        auto refw = [&]() noexcept {
            nw = 0; tq = -32768;
            if (N <= 2) return;
            int ws[512], m = N - 1, q = (m * 3) / 10;
            for (int k = 1; k < N; ++k) ws[k - 1] = ce[k];
            std::nth_element(ws, ws + q, ws + m);
            tq = ws[q];
            for (int k = 1; k < N; ++k) if (ce[k] <= tq) wpos[nw++] = k;
        };
        // Rebuild EQ when iqg drifts > 0.2%; margin = |dG|max * |iqg - iq0| + 8 half-units (100% lossless)
        auto syn = [&]() noexcept {
            if (abs(iqg - iq0) > 0.002 * iq0) {
                iq0 = iqg;
                double mx = max(1e-9, max(double(max_s) * (1e-3 * iq0), double(max_r) * 2e-6));
                ies = mx / 30000.0;
                double sc = 30000.0 / mx, ks = (1e-3 * iq0) * sc, kr = 2e-6 * sc;
                for (int u = 1; u <= N; ++u) {
                    const u32* srow = SR.data() + u * st;
                    int16_t* erow = E + u * st;
                    for (int v = 1; v <= N; ++v) {
                        u32 pkv = srow[v];
                        double w = double(pkv >> 10U) * ks - double(pkv & 1023U) * kr;
                        erow[v] = int16_t(w + (w >= 0.0 ? 0.5 : -0.5));
                    }
                }
                for (int k = 0; k <= N; ++k) ceu(k);
                refw();@@INST_RB@@
            }
            mg = 401.0 * abs(iqg - iq0) + 8.0 * ies + 1e-12;
        };
        syn();
        auto mlog = [&]() noexcept {
            u64 z = r.next_u64() | 1ULL;
            int lz = __builtin_clzll(z);
            return T * (double(lz) * -0.6931471805599453 + LF[(z << lz << 1) >> 56]);
        };
        auto fch = [&](int sp, int ml, int& oa, int& oL) noexcept {
            int lp = sp, rp = sp;
            while (lp > 1 && (rp - lp + 1) < ml && ce[lp - 1] > tq) --lp;
            while (rp < N && (rp - lp + 1) < ml && ce[rp] > tq) ++rp;
            oa = lp; oL = rp - lp + 1;
        };
        int nm = int(mov.size()), max_ch = max(2, min(N / 2, N - 1));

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
        u64 it = 0; u32 wa = 0, wf = 0;@@RE_DECL@@

        while (true) {
            if ((it & 8191ULL) == 0ULL) {
                double ns = elap();
                if (ns >= end_s || ns >= TL) break;
                double pr = min(1.0, (ns - s0) / bud);
                if (use_c3) {
                    if (pr < 0.12) T = T0 * std::pow(Tm / T0, pr / 0.12);
                    else if (pr < 0.88) T = Tm * std::pow(Tc / Tm, (pr - 0.12) / 0.76);
                    else T = Tc * std::pow(T1 / Tc, (pr - 0.88) / 0.12);
                } else {
                    T = T0 * std::pow(trat, pr);
                }
                cut = -12.0 * T;
                if ((it & 32767ULL) == 0ULL) syn();
                refw();@@RE_BLOCK@@

                if (uo) {
                    if (wa > 0) {
                        double fr = double(wf) / double(wa);
                        if (fr < 0.50) lam_B = min(500.0, lam_B * 1.25);
                        else if (fr > 0.85 && rho_B > 0.70 && pr < 0.88) lam_B = max(1.0, lam_B * 0.85);
                    } else if (cur.cost > B) lam_B = min(500.0, lam_B * 1.25);
                    wa = wf = 0;
                    if (pr < 0.88) { eps = eps0 * (1.0 - pr / 0.88); ccap = B + i64(double(B) * eps); mu_B = 0.5 * T; }
                    else {
                        eps = 0.0; ccap = B; mu_B = 0.0;
                        if (!tight) {
                            tight = true;
                            if (cur.cost > B) {
                                if (!repair_cost(pi, aux, cur, r, 0.012)) {
                                    if (bm.F > -1e90 && bm.cost <= B) { pi = bpi; cur = bm; }
                                    else { pi = fb_pi; cur = fb_m; }
                                    aux.rebuild(1, N, pi, O_, Pi_);
                                } else if (cur.F > bm.F + 1e-13) {
                                    EvalMetrics ex = eval_ex(pi);
                                    if (ex.cost <= B && ex.F > bm.F) { bm = ex; bpi = pi; }
                                    cur = ex;
                                }
                                c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
                                iq0 = 0.0; syn();
                            }
                        }
                    }
                    c_pen = cpen(cur.cost); c_eff = cur.F - c_pen;
                }

                // Gain-weighted non-inverting bandit update (guarded at low T)
                if (it > 0) {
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
                    mt = 1;
                    if (a < b) { mi = a - 1; mj = a + Lb - 1; mk = b + Lb - 1; }
                    else { mi = b - 1; mj = a - 1; mk = a + Lb - 1; }
                }
            };
            auto set_swp = [&](int x, int y) noexcept {
                int a = min(x, y), b = max(x, y);
                if (a == b || a < 1 || b > N) return;
                if (b == a + 1) { mt = 1; mi = a - 1; mj = a; mk = b; }
                else if (a >= L[pi[b]] && a <= Rb[pi[b]] && b >= L[pi[a]] && b <= Rb[pi[a]]) { mt = 2; mi = a; mj = b; }
            };

            if (oid == 0) {
                int k = r.rng(1, N - 1); mt = 1; mi = k - 1; mj = k; mk = k + 1;
            } else if (oid == 1) {
                int u = (!lock_struct && nw > 0 && r.u(2) == 0) ? pi[wpos[r.u(u32(nw))] + int(r.u(2))] : r.rng(1, N);
                bool uf = (L[u] == Rb[u]), od = (r.u(2) == 0);
                int v = pk(u, !od, r);
                if (v) {
                    int a = aux.pos[u], p = aux.pos[v]; u32 sub = r.u(100);
                    if (!uf) {
                        if (sub < 55) {
                            int b = od ? ((a < p) ? (p - 1) : p) : ((a < p) ? p : (p + 1));
                            set_ins(a, b);
                        } else if (sub < 80 && N >= 4) {
                            int Lb = r.rng(2, min(4, N - 1)), bs = od ? (a - Lb + 1) : a, be = bs + Lb - 1;
                            if (bs >= 1 && be <= N && (p < bs || p > be)) {
                                int b = od ? ((be < p) ? (p - Lb) : p) : ((be < p) ? (p - Lb + 1) : (p + 1));
                                set_or(bs, Lb, b);
                            }
                        } else if (N >= 3) {
                            int tp = od ? (p - 1) : (p + 1);
                            if (tp >= 1 && tp <= N && a != tp && a != p) set_swp(a, tp);
                        }
                    } else if (L[v] < Rb[v]) {
                        int tp = od ? (a + 1) : (a - 1);
                        if (tp >= 1 && tp <= N && p != tp) {
                            if ((od ? (p > a) : (p < a)) && sub < 65) set_ins(p, tp);
                            else if (N >= 3) set_swp(p, tp);
                        }
                    }
                }
            } else if (oid == 2 && N >= 3) {
                // Double-Candidate + Weak-Edge Directed 3-Opt (No MAX_CHAIN cap)
                if (r.u(4) != 0) {
                    int i = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 2);
                    if (i >= 1 && i <= N - 2) {
                        int v = pk(pi[i], 0, r);
                        if (v) {
                            int j = aux.pos[v] - 1;
                            if (j > i && j < N) {
                                int k = -1, w = 0; u32 cs = r.u(20);
                                if (cs < 10) { if ((w = pk(pi[i + 1], 1, r))) k = aux.pos[w]; }
                                else if (cs < 19) { if ((w = pk(pi[j], 0, r))) k = aux.pos[w] - 1; }
                                else k = N;
                                if (k > j && k <= N) { mt = 1; mi = i; mj = j; mk = k; }
                            }
                        }
                    }
                } else {
                    int j = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 1), v = pk(pi[j], 0, r);
                    if (v) {
                        int k = aux.pos[v] - 1, w = 0;
                        if (k > j && k <= N && (w = pk(pi[k], 0, r))) {
                            int i = aux.pos[w] - 1;
                            if (i >= 0 && i < j) { mt = 1; mi = i; mj = j; mk = k; }
                        }
                    }
                }
            } else if (oid == 3) {
                // Smith-Guided insertion window (structure-gated)
                int u = mov[r.u(u32(nm))], a = aux.pos[u], lo = L[u], hi = Rb[u];
                if (!lock_struct && r.u(2) == 0) { int tg = clamp(sidx[u], lo, hi); lo = max(lo, tg - 24); hi = min(hi, tg + 24); }
                else if (it & 1ULL) { lo = max(lo, a - 24); hi = min(hi, a + 24); }
                int b = a;
                if (a >= lo && a <= hi) { if (lo < hi) { b = r.rng(lo, hi - 1); if (b >= a) ++b; } }
                else if (lo <= hi) b = r.rng(lo, hi);
                set_ins(a, b);
            } else if (oid == 4 && N >= 3) {
                int Lb = r.rng(2, min(5, N - 1)), a = r.rng(1, N - Lb + 1), lo = 1, hi = N - Lb + 1;
                for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = max(lo, L[w] - i); hi = min(hi, Rb[w] - i); }
                if (it & 1ULL) { lo = max(lo, a - 32); hi = min(hi, a + 32); }
                if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_or(a, Lb, b); }
            } else if (oid == 5 && N >= 4) {
                int a = 1, Lb = 1; fch(r.rng(1, N), max_ch, a, Lb);
                if (Lb >= 2 && Lb < N) {
                    int b = a;
                    if (r.u(2) == 0) {
                        bool ue = (r.u(2) == 0); int v = pk(ue ? pi[a + Lb - 1] : pi[a], !ue, r);
                        if (v) { int p = aux.pos[v]; if (p < a || p > a + Lb - 1) b = ue ? ((a + Lb - 1 < p) ? (p - Lb) : p) : ((a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1)); }
                    }
                    if (b == a || b < 1 || b + Lb - 1 > N) {
                        int hb = N - Lb + 1, lo, hi;
                        if (!lock_struct && r.u(2) == 0) {
                            int rr = a + Lb - 1;
                            double cr = double(aux.pO[rr] - aux.pO[a - 1]) / double(max<i64>(1, aux.pP[rr] - aux.pP[a - 1]));
                            int tgt = clamp(int(std::lower_bound(sr_s.begin() + 1, sr_s.begin() + N + 1, cr) - sr_s.begin()), 1, hb);
                            lo = max(1, tgt - 24); hi = min(hb, tgt + 24);
                        } else {
                            lo = max(1, a - 48); hi = min(hb, a + 48);
                        }
                        if (a >= lo && a <= hi) { if (lo < hi) { b = r.rng(lo, hi - 1); if (b >= a) ++b; } }
                        else if (lo <= hi) b = r.rng(lo, hi);
                    }
                    set_or(a, Lb, b);
                }
            } else if (oid == 6 && N >= 3) {
                if (r.u(100) < 60 || N < 5) {
                    int ms = min(8, N), L1 = r.rng(1, min(4, ms - 1)), mn2 = (L1 == 1) ? 2 : 1, mx2 = min(4, ms - L1);
                    if (mn2 <= mx2) { int L2 = r.rng(mn2, mx2), a = r.rng(1, N - L1 - L2 + 1); mt = 1; mi = a - 1; mj = a + L1 - 1; mk = a + L1 + L2 - 1; }
                } else {
                    int k = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 1);
                    int l1 = k, r2 = k + 1, cap2 = min(max_ch, 64), half = max(2, cap2 / 2);
                    while (l1 > 1 && (k - l1 + 1) < half && ce[l1 - 1] > tq) --l1;
                    while (r2 < N && (r2 - k) < half && ce[r2] > tq) ++r2;
                    int L1 = k - l1 + 1, L2 = r2 - k;
                    if (L1 + L2 >= 3 && L1 + L2 <= cap2) { mt = 1; mi = l1 - 1; mj = k; mk = r2; }
                }
            } else if (N >= 3) {
                int u = mov[r.u(u32(nm))], a = aux.pos[u], lo = L[u], hi = Rb[u];
                if (lo < hi) {
                    if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                    int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                    set_swp(a, b);
                }
            }

            if (mt == 0) continue;
            // O(1) single-node interval pre-check -> cost cap -> int16 EW upper bound (+margin) -> exact Metropolis -> lazy feasibility
            if (mt == 1 && ((mj == mi + 1 && mk > Rp[pi_p[mj]]) || (mk == mj + 1 && mi + 1 < Lp[pi_p[mk]]))) continue;
            i64 dC = (mt == 1) ? rot_dC(aux, mi, mj, mk) : swp_dC(aux, pi, mi, mj);
            i64 nc = cur.cost + dC;
            if (nc > ccap) continue;
            int dq = (mt == 1)
                ? E[pi_p[mi] * st + pi_p[mj + 1]] + E[pi_p[mk] * st + pi_p[mi + 1]] + E[pi_p[mj] * st + pi_p[mk + 1]] - ce[mi] - ce[mj] - ce[mk]
                : E[pi_p[mi - 1] * st + pi_p[mj]] + E[pi_p[mj] * st + pi_p[mi + 1]] + E[pi_p[mj - 1] * st + pi_p[mi]] + E[pi_p[mi] * st + pi_p[mj + 1]] - ce[mi - 1] - ce[mi] - ce[mj - 1] - ce[mj];
            double np = cpen(nc), ub = double(dq) * ies - double(dC) * inv_B - np + c_pen + mg, req = 1.0;@@CHECK_UB@@
            if (ub <= cut || (ub < 0.0 && ub <= (req = mlog()))) continue;
            i64 dG = 0, dE = 0;@@INST_EX@@
            if (mt == 1) rot_dGE(pi, mi, mj, mk, dG, dE);
            else swp_dGE(pi, mi, mj, dG, dE);
            i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
            double nr = calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
            if (dF < 0.0 && (dF <= cut || dF <= (req > 0.0 ? mlog() : req))) continue;
            if (!((mt == 1) ? feas_rot(pi, mi, mj, mk) : feas_swp(pi, mi, mj))) continue;

            if (mt == 1) {
                aux.apply_rot(pi, mi, mj, mk, O_, Pi_);
                std::rotate(ce + mi + 1, ce + mj + 1, ce + mk + 1);
                ceu(mi); ceu(mi + mk - mj); ceu(mk);
            } else {
                aux.apply_swp(pi, mi, mj, O_, Pi_);
                ceu(mi - 1); ceu(mi); ceu(mj - 1); ceu(mj);
            }@@CHECK_CE@@

            cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nr;
            c_pen = np; c_eff = ne; c_qg = max(1e-12, Q_sum + double(nG) * 1e-3); iqg = 1.0 / c_qg;
            ++oac[oid];
            if (dF > T) { ++oim[oid]; ogn[oid] += dF; }
            if (uo) { ++wa; if (nc <= B) ++wf; }

            if (nc <= B && nr > bm.F + 1e-13) {
                EvalMetrics ex = eval_ex(pi);
                if (ex.cost <= B && ex.F > bm.F) { ogn[oid] += 4.0 * (ex.F - max(bm.F, ex.F - 1.0)); bm = ex; bpi = pi; oim[oid] += 2U; }
                cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
            }
            mg = 401.0 * abs(iqg - iq0) + 8.0 * ies + 1e-12;
        }@@INST_END@@
    }

'''

RE_DECL = "\n        bool rf = false;"
RE_BLOCK = r'''
                // One-shot mid-run candidate refresh at t_SA >= 1.6s (no Hungarian, ~5-10ms): re-rank from valid_out by bm.G_int & ac_eff
                if (!rf && ns - s0 >= 1.6 && bud > 2.5) {
                    rf = true;
                    double iq = 1.0 / max(10.0, Q_sum + double(bm.G_int) * 1e-3), bd = beta_disp();
                    double ac = uo ? clamp(max(alpha_cost(), 0.65 + 0.35 * lam_B), 1.0, 6.0) : alpha_cost();
                    using Pdi = std::pair<double, int>;
                    std::vector<std::vector<Pdi>> isd(N + 1), irw(N + 1);
                    std::vector<Pdi> osd, orw; osd.reserve(N); orw.reserve(N);
                    Vi mk_r(N + 1, 0); int ts_r = 0;
                    auto pack = [&](std::vector<Pdi>& sd, std::vector<Pdi>& rw, uint16_t* dst) {
                        auto tk = [](std::vector<Pdi>& b, int lim) {
                            std::size_t k = min<std::size_t>(b.size(), std::size_t(lim));
                            if (b.size() > k) { std::partial_sort(b.begin(), b.begin() + std::ptrdiff_t(k), b.end()); b.resize(k); }
                            else sort(b.begin(), b.end());
                        };
                        tk(sd, K_SD); tk(rw, K_RAW);
                        uint16_t old_c[32]; int on = dst[0];
                        for (int i = 0; i < on; ++i) old_c[i] = dst[i + 1];
                        ++ts_r; int cnt = 0;
                        std::size_t mxl = max({sd.size(), rw.size(), std::size_t(on)});
                        for (std::size_t i = 0; i < mxl && cnt < 32; ++i) {
                            if (i < sd.size() && mk_r[sd[i].second] != ts_r && cnt < 32) { mk_r[sd[i].second] = ts_r; dst[++cnt] = uint16_t(sd[i].second); }
                            if (i < std::size_t(on) && mk_r[old_c[i]] != ts_r && cnt < 32) { mk_r[old_c[i]] = ts_r; dst[++cnt] = old_c[i]; }
                            if (i < rw.size() && mk_r[rw[i].second] != ts_r && cnt < 32) { mk_r[rw[i].second] = ts_r; dst[++cnt] = uint16_t(rw[i].second); }
                        }
                        dst[0] = uint16_t(cnt);
                    };
                    for (int u = 1; u <= N; ++u) {
                        osd.clear(); orw.clear();
                        for (int v : valid_out[u]) {
                            double cw = -cand_w(u, v, iq, ac, bd), ew0 = -ew(u, v, iq);
                            osd.push_back({cw, v}); orw.push_back({ew0, v});
                            isd[v].push_back({cw, u}); irw[v].push_back({ew0, u});
                        }
                        pack(osd, orw, &CQ[u * 66]);
                    }
                    for (int v = 1; v <= N; ++v) pack(isd[v], irw[v], &CQ[v * 66 + 33]);
                }'''

CHECK_UB = r'''
            {
                i64 g0 = 0, e0 = 0;
                if (mt == 1) rot_dGE(pi, mi, mj, mk, g0, e0); else swp_dGE(pi, mi, mj, g0, e0);
                double lin = double(g0) * 1e-3 * iqg - double(e0) * 2e-6 - double(dC) * inv_B - np + c_pen;
                if (lin > ub + 1e-15) { std::fprintf(stderr, "[CHECK] filter not lossless: lin=%.12e ub=%.12e\n", lin, ub); std::abort(); }
                ++chk_ub;
            }'''

CHECK_CE = r'''
            for (int k = 0; k <= N; ++k) if (ce[k] != EQ[pi[k] * st + pi[k + 1]]) { std::fprintf(stderr, "[CHECK] ce mismatch k=%d\n", k); std::abort(); }
            ++chk_ce;'''


def make_v14(ewq: bool = True, c1: bool = False, re: bool = False, inst: bool = False, check: bool = False) -> str:
    assert ewq, "only the T4 (EWQ) family is built compactly"
    s = V12_HPP.read_text(encoding="utf-8")

    # 1. Remove float pick_cand from Rng (replaced by Ctx::pk 256-level LUT on flat candidate block CQ)
    s = rep(s, """    // Sharp candidate sampling: 20% uniform + 50% x^2 + 30% x^3
    inline int pick_cand(const Vi& cl) noexcept {
        u32 sz = u32(cl.size());
        if (sz <= 2U) return cl[u(sz)];
        u32 r10 = u(10U);
        if (r10 < 2U) return cl[u(sz)];
        double x = dbl(), p = (r10 < 7U) ? (x * x) : (x * x * x);
        return cl[min<u32>(sz - 1U, u32(p * double(sz)))];
    }
""", "", "pick_cand")

    # 2. Flat StateAux arrays
    s = rep(s, """struct StateAux {
    Vi pos;
    std::vector<i64> pO, pP;

    void init(const Vi& pi, const i64* O_, const i64* Pi_, int N) {
        pos.assign(N + 1, 0);
        pO.assign(N + 1, 0);
        pP.assign(N + 1, 0);
        rebuild(1, N, pi, O_, Pi_);
    }""", """struct StateAux {
    int pos[512];
    i64 pO[512], pP[512];

    void init(const Vi& pi, const i64* O_, const i64* Pi_, int N) {
        pos[0] = 0; pO[0] = pP[0] = 0;
        rebuild(1, N, pi, O_, Pi_);
    }""", "stateaux")

    # 3. Ctx members: flat candidate block, LUTs (+ dual potentials for C1, + instrumentation)
    extra = "\n    mutable std::vector<uint16_t> CQ;\n    uint8_t PL[33][64];\n    double LF[256];"
    if c1:
        extra += "\n    std::vector<double> AU, AD;\n    double AO = 0.0, AE = 0.0, AQ = 0.0, AC = 1.0, AB = 0.0;"
    if inst:
        extra += "\n    mutable u64 sa_it = 0, n_ex = 0, n_rb = 0, chk_ub = 0, chk_ce = 0;\n    mutable double sa_s = 0.0;"
    s = rep(s, "    std::vector<double> sratio, srank, sr_s;\n", "    std::vector<double> sratio, srank, sr_s;" + extra + "\n", "members")

    s = rep(s, """                SR[row + j] = (u32(std::llround(d.S[row + j] * 1000.0)) << 10U) | (u32(std::llround(d.R[row + j] * 1000.0)) & 1023U);
        }
    }
""", """                SR[row + j] = (u32(std::llround(d.S[row + j] * 1000.0)) << 10U) | (u32(std::llround(d.R[row + j] * 1000.0)) & 1023U);
        }
        // pick LUT: 20% uniform + 50% x^2 + 30% x^3 (inverse CDF, 64 levels); LF: ln(mantissa) table for clz Metropolis
        for (int s = 1; s <= 32; ++s) for (int q = 0; q < 64; ++q) {
            int k = 0;
            if (s <= 2) k = (q * s) >> 6;
            else for (double x = (q + 0.5) / 64.0; k < s - 1; ++k) { double p = double(k + 1) / s; if (0.2 * p + 0.5 * std::sqrt(p) + 0.3 * std::cbrt(p) >= x) break; }
            PL[s][q] = uint8_t(k);
        }
        for (int i = 0; i < 256; ++i) LF[i] = std::log(1.0 + (i + 0.5) / 256.0) - 0.6931471805599453;
    }
""", "ctor_lut")

    s = rep(s, """    inline double ew(int u, int v, double inv_qg) const noexcept {
        u32 pk = SR[u * st + v];
        return double(pk >> 10U) * (1e-3 * inv_qg) - double(pk & 1023U) * 2e-6;
    }
""", """    inline double ew(int u, int v, double inv_qg) const noexcept {
        u32 pk = SR[u * st + v];
        return double(pk >> 10U) * (1e-3 * inv_qg) - double(pk & 1023U) * 2e-6;
    }
    inline int pk(int u, int d, Rng& r) const noexcept {
        const uint16_t* c = &CQ[u * 66 + d * 33];
        return c[0] ? c[1 + PL[c[0]][r.next_u64() >> 58]] : 0;
    }
""", "pk")

    # 4. Fill CQ at end of rebuild_candidates (+ save duals for C1)
    s = rep(s, """            merge_3ch(sdb, rcb, rawb, cand_in[v], mk, ++ts);
        }
    }
""", """            merge_3ch(sdb, rcb, rawb, cand_in[v], mk, ++ts);
        }
        CQ.assign((N + 1) * 66, 0);
        for (int u = 1; u <= N; ++u) for (int d = 0; d < 2; ++d) {
            const Vi& l = d ? cand_in[u] : cand_out[u];
            uint16_t* c = &CQ[u * 66 + d * 33];
            c[0] = uint16_t(min<std::size_t>(32, l.size()));
            for (int k = 0; k < c[0]; ++k) c[k + 1] = uint16_t(l[k]);
        }
    }
""", "fill_cq")
    if c1:
        s = rep(s, "        match_next.assign(N + 1, 0);\n        double ap_g = 0.0;",
                "        AU.assign(sz + 1, 0.0); AD.assign(sz + 1, 0.0); AO = 0.0;\n"
                "        for (int i = 1; i <= sz; ++i) { AU[i] = -up[i]; AD[i] = -up[i] - vp[i]; AO += AD[i]; }\n"
                "        AE = -vp[sz]; AQ = inv_qg; AC = ac; AB = bd;\n"
                "        match_next.assign(N + 1, 0);\n        double ap_g = 0.0;", "c1_duals")

    # 5. Beam: CPU-clock elap() budget (+ C1 dual lookahead)
    s = rep(s, """        const double cap_ms = (N < 400) ? 180.0 : 120.0;
        const int nwords = (N + 64) / 64;
        const i64 B = data.B;
        const u32* sr = SR.data();
        const auto t0 = std::chrono::steady_clock::now();""", """        const double cap_s = (N < 400) ? 0.180 : 0.120;
        const int nwords = (N + 64) / 64;
        const i64 B = data.B;
        const u32* sr = SR.data();
        const double t0 = elap();""", "beam_clk0")
    s = rep(s, """            double el_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            if (el_ms >= cap_ms * 1.25 || elap() >= TL - 1.5) { completed = false; break; }
            int eW = (el_ms > cap_ms * 0.88) ? min(W, 24) : W;
            int eB = (el_ms > cap_ms * 0.88) ? min(br_lim, 8) : br_lim;""", """            double el = elap() - t0;
            if (el >= cap_s * 1.25 || elap() >= TL - 1.5) { completed = false; break; }
            int eW = (el > cap_s * 0.88) ? min(W, 24) : W;
            int eB = (el > cap_s * 0.88) ? min(br_lim, 8) : br_lim;""", "beam_clk1")
    if c1:
        s = rep(s, "            u64 hv = 0;\n        };", "            u64 hv = 0;\n            double rw = 0, cw = 0;\n        };", "c1_bstate")
        s = rep(s, "            double sc;\n            u64 nh;\n        };", "            double sc;\n            u64 nh;\n            double nrw, ncw;\n        };", "c1_bcand")
        s = rep(s, "        init.c_lb = C_sm;\n        cb.push_back(init);",
                "        init.c_lb = C_sm;\n        for (int i = 1; i <= N; ++i) init.rw += AD[i];\n        cb.push_back(init);", "c1_init")
        s = rep(s, """                    double sc = safe_log(Q_sum + double(nG) * 1e-3 + rem_G)
                              - cost_w * double(nclb) * inv_B - double(nE) * 2e-6 - bp_ - 5.0 * double(niv);
                    cands.push_back({si, u, nclb, nG, nE, niv, sc, stt.hv ^ zh[u]});""", """                    // 0-ms dual-potential lookahead (AP duals of rebuild_candidates): admissible remaining-weight bound
                    double nrw = stt.rw - AD[u], ncw = stt.cw + (stt.last > 0 ? cand_w(stt.last, u, AQ, AC, AB) : 0.0);
                    double sc = safe_log(Q_sum + double(nG) * 1e-3 + rem_G)
                              - cost_w * double(nclb) * inv_B - double(nE) * 2e-6 - bp_ - 5.0 * double(niv)
                              + (rho_B > 0.90 ? 0.35 : 0.65) * (ncw + nrw + AU[u] + AE - AO);
                    cands.push_back({si, u, nclb, nG, nE, niv, sc, stt.hv ^ zh[u], nrw, ncw});""", "c1_score")
        s = rep(s, "ns.iv = c.niv; ns.hv = c.nh;", "ns.iv = c.niv; ns.hv = c.nh; ns.rw = c.nrw; ns.cw = c.ncw;", "c1_push")

    # 6. calib_T uses LUT pick
    s = rep(s, """                int u = mov[r.u(u32(nm))]; const auto& cl = cand_out[u];
                if (!cl.empty()) {
                    int v = r.pick_cand(cl), a = aux.pos[u], p = aux.pos[v], b = (a < p) ? (p - 1) : p;""", """                int u = mov[r.u(u32(nm))], v = pk(u, 0, r);
                if (v) {
                    int a = aux.pos[u], p = aux.pos[v], b = (a < p) ? (p - 1) : p;""", "calib_pick")

    # 7. Remove ew-based find_chain (replaced by ce/tq chain scan inside run_sa)
    s = rep(s, """    inline void find_chain(const Vi& pi, int sp, double tw, double iqg, int ml, int& oa, int& oL) const noexcept {
        int lp = sp, rp = sp;
        while (lp > 1 && (rp - lp + 1) < ml && ew(pi[lp - 1], pi[lp], iqg) > tw) --lp;
        while (rp < N && (rp - lp + 1) < ml && ew(pi[rp], pi[rp + 1], iqg) > tw) ++rp;
        oa = lp; oL = rp - lp + 1;
    }

""", "", "find_chain")

    # 8. Replace run_sa wholesale
    a = s.index("    // ==================== Phase 2 SA Engine:")
    b = s.index("    // ==================== DLB + O(1) Lazy-Prefix Directed 3-Opt Polish")
    sa = RUN_SA
    sa = sa.replace("@@RE_DECL@@", RE_DECL if re else "").replace("@@RE_BLOCK@@", RE_BLOCK if re else "")
    sa = sa.replace("@@INST_RB@@", "\n                ++n_rb;" if inst else "")
    sa = sa.replace("@@INST_EX@@", "\n            ++n_ex;" if inst else "")
    sa = sa.replace("@@INST_END@@", "\n        sa_it += it; sa_s += max(0.0, elap() - s0);" if inst else "")
    sa = sa.replace("@@CHECK_UB@@", CHECK_UB if check else "").replace("@@CHECK_CE@@", CHECK_CE if check else "")
    s = s[:a] + sa + s[b:]

    # 9. Remove selective_eject25 (+ call)
    a = s.index("    // ==================== Selective 2-Step Neighbor Ejection Chain")
    b = s.index("inline Vi solve_impl(const ProblemData& data) {")
    tail = s[a:b]
    keep = tail[tail.rindex("};"):]
    s = s[:a].rstrip() + "\n" + keep + s[b:]
    s = rep(s, "            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);\n", "", "eject_call")

    # 10. C1: lower Ts when the beam seed becomes the incumbent
    if c1:
        s = rep(s, "    bool has_v = false;\n", "    bool has_v = false, bsd = false;\n", "c1_flag")
        s = rep(s, "        if (bo.has_valid) reg(std::move(bo.best_valid), bo.best_valid_m);",
                "        if (bo.has_valid) { double f0 = has_v ? bm.F : -1e100; reg(std::move(bo.best_valid), bo.best_valid_m); bsd = bm.F > f0; }", "c1_reg")
        s = rep(s, "ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);",
                "ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, bsd ? 0.28 : 0.42, 0.0045);", "c1_ts")

    if inst:
        s = rep(s, "    Vi ans(data.N);\n    for (int k = 1; k <= data.N; ++k) ans[k - 1] = bpi[k];",
                "    std::fprintf(stderr, \"[MIPS] iters=%llu sec=%.4f mips=%.3f exact=%llu rebuilds=%llu chk_ub=%llu chk_ce=%llu\\n\", "
                "(unsigned long long)ctx.sa_it, ctx.sa_s, ctx.sa_s > 1e-9 ? double(ctx.sa_it) / (ctx.sa_s * 1e6) : 0.0, "
                "(unsigned long long)ctx.n_ex, (unsigned long long)ctx.n_rb, (unsigned long long)ctx.chk_ub, (unsigned long long)ctx.chk_ce);\n"
                "    Vi ans(data.N);\n    for (int k = 1; k <= data.N; ++k) ans[k - 1] = bpi[k];", "inst_print")
    return s


def build_exe(tag: str, hpp_text: str, extra_flags=None) -> Path:
    hpp = ANALYSIS / f"v14x_{tag}.hpp"
    cpp = ANALYSIS / f"v14x_{tag}.cpp"
    exe = ANALYSIS / (f"v14x_{tag}.exe" if os.name == "nt" else f"v14x_{tag}")
    hpp.write_text(hpp_text.replace('#include "input.hpp"', '#include "../../src/input.hpp"'), encoding="utf-8")
    cpp.write_text(
        PRAGMA + '#include <vector>\n#include "../../src/input.hpp"\n#include "../../src/output.hpp"\n'
        f'#include "{hpp.name}"\n'
        'int main() { const ProblemData data = read_input(); write_output(solve(data)); return 0; }\n',
        encoding="utf-8",
    )
    res = subprocess.run(CFLAGS + (extra_flags or []) + [str(cpp), "-o", str(exe)], capture_output=True, text=True)
    if res.returncode != 0 or res.stderr.strip():
        sys.stderr.write(f"[BUILD {tag}] rc={res.returncode}\n{res.stderr}\n")
        if res.returncode != 0:
            raise SystemExit(1)
    return exe


def minified_size(solver_text: str, pragma: bool = True) -> int:
    sys.path.insert(0, str(ROOT / "scripts"))
    import bundle as bd  # type: ignore

    hdrs = set()
    bodies = []
    for p in bd.SRC_FILES:
        if p.name == "solver.hpp":
            with tempfile.NamedTemporaryFile("w", suffix=".hpp", delete=False, encoding="utf-8") as tf:
                tf.write(solver_text)
                tp = Path(tf.name)
            try:
                bodies.append(bd.process_source_file(tp, hdrs))
            finally:
                tp.unlink(missing_ok=True)
        else:
            bodies.append(bd.process_source_file(p, hdrs))
    txt = "\n".join([f"#include <{h}>" for h in sorted(hdrs)] + bodies)
    txt = bd.strip_cpp_comments(txt)
    lines = bd.collapse_blank_lines([bd.compact_code_line(l) for l in txt.splitlines()], drop_all_blanks=True)
    out = ("\n".join(lines) + "\n").encode("utf-8")
    return len(out) + (len(PRAGMA) if pragma else 0)


if __name__ == "__main__":
    for tag, kw in [("T4", {}), ("T4_c1", {"c1": True}), ("T4_re", {"re": True}), ("T4_c1_re", {"c1": True, "re": True})]:
        print(f"{tag}: minified+pragma = {minified_size(make_v14(**kw))} B")
