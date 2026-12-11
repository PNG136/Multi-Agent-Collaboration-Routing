#!/usr/bin/env python3
"""
V10 Arm 2a Controlled Measurement (Strictly 1-worker):
On the EXACT SAME final post-SA tour of v09 (after v09 completes its full 4.65s run),
test Chain-Contracted WDP(13/14) across multiple (tau_q, max_chain_len, K) settings
plus optional Macro-SA(0.25s) on the contracted chain graph.
Measures: M (super-nodes), avg_chain_len, #improvements, +pts over v09, +pts after polish,
runtime (ms), and 100% verify_valid().
Does NOT touch src/ or submit/.
"""

import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"

TESTS_8 = [
    ("test_03_gain_n360.in", "gain", ROOT / "tests/generated/test_03_gain_n360.in"),
    ("test_05_gain_n500.in", "gain", ROOT / "tests/generated/test_05_gain_n500.in"),
    ("test_15_risk_n500.in", "risk", ROOT / "tests/generated/test_15_risk_n500.in"),
    ("test_22_mixed_n340.in", "mixed", ROOT / "tests/generated/test_22_mixed_n340.in"),
    ("test_08_tight_budget_n350.in", "tight_budget", ROOT / "tests/generated/test_08_tight_budget_n350.in"),
    ("test_19_dense_dag_n430.in", "dense_dag", ROOT / "tests/generated/test_19_dense_dag_n430.in"),
    ("stress_02_sparse_n350.in", "sparse_path", ROOT / "scripts/analysis/stress_tests/stress_02_sparse_n350.in"),
    ("stress_08_heavytail_n500.in", "heavy_tail", ROOT / "scripts/analysis/stress_tests/stress_08_heavytail_n500.in"),
]

ARM2A_EXTRA_METHODS = r"""
    double calc_pts(const EvalMetrics& m) const noexcept {
        double U = Q_sum + 100.0 * double(N - 1);
        double q = (U > 0.0) ? ((Q_sum + double(m.G_int) * 1e-3) / U) : 1.0;
        return 100.0 * q * std::exp(-double(m.cost) * inv_B) * std::exp(-double(m.E_int) * 2e-6);
    }

    struct ChainGraph {
        int M = 0;
        std::vector<Vi> nodes;
        Vi head, tail, len, cL, cR;
        std::vector<i64> cO, cP;
        std::vector<Bs> raw_anc, raw_set, c_anc, c_desc;
    };

    ChainGraph build_chains(const Vi& pi, const EvalMetrics& cur, double tau_q, int max_clen) const {
        ChainGraph cg;
        double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);
        int m = N - 1;
        double tau = -1e100;
        if (m > 0) {
            std::vector<double> ws(m);
            for (int k = 1; k < N; ++k) ws[k - 1] = ew(pi[k], pi[k + 1], iqg);
            int qi = clamp(int(std::floor(tau_q * double(m))), 0, m - 1);
            std::nth_element(ws.begin(), ws.begin() + qi, ws.end());
            tau = ws[qi];
        }
        int pos = 1;
        while (pos <= N) {
            int r = pos;
            while (r < N && (r - pos + 1) < max_clen && ew(pi[r], pi[r + 1], iqg) > tau) ++r;
            Vi nd;
            nd.reserve(r - pos + 1);
            i64 so = 0, sp = 0;
            int cl = 1, cr = N;
            Bs ra, rs;
            for (int t = pos; t <= r; ++t) {
                int u = pi[t], off = t - pos;
                nd.push_back(u);
                so += O_[u];
                sp += Pi_[u];
                cl = max(cl, L[u] - off);
                cr = min(cr, Rb[u] - off);
                if (has_dag) { ra |= anc[u]; rs.set(u); }
            }
            cg.head.push_back(nd.front());
            cg.tail.push_back(nd.back());
            cg.len.push_back(int(nd.size()));
            cg.cL.push_back(cl);
            cg.cR.push_back(cr);
            cg.cO.push_back(so);
            cg.cP.push_back(sp);
            cg.raw_anc.push_back(ra);
            cg.raw_set.push_back(rs);
            cg.nodes.push_back(std::move(nd));
            pos = r + 1;
        }
        cg.M = int(cg.nodes.size());
        cg.c_anc.assign(cg.M, Bs());
        cg.c_desc.assign(cg.M, Bs());
        if (has_dag) {
            for (int i = 0; i < cg.M; ++i) {
                for (int j = 0; j < i; ++j) {
                    if ((cg.raw_anc[i] & cg.raw_set[j]).any()) {
                        cg.c_anc[i].set(j);
                        cg.c_anc[i] |= cg.c_anc[j];
                    }
                }
            }
            for (int i = cg.M - 1; i >= 0; --i) {
                for (int j = i + 1; j < cg.M; ++j) {
                    if (cg.c_anc[j].test(i)) {
                        cg.c_desc[i].set(j);
                        cg.c_desc[i] |= cg.c_desc[j];
                    }
                }
            }
        }
        return cg;
    }

    struct CwdpStat {
        int M = 0;
        int imps = 0;
        double ms = 0.0;
        double dpts = 0.0;
        double dpts_pol = 0.0;
        bool valid = true;
    };

    CwdpStat run_contracted_wdp_ctrl(Vi bpi, EvalMetrics bm, double tau_q, int max_clen, int req_K, double max_sec, bool do_polish) const {
        CwdpStat st_out;
        const auto t0 = std::chrono::steady_clock::now();
        auto loc_elap = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };

        double base_pts = calc_pts(bm);
        Vi pi = bpi;
        EvalMetrics cur = eval_ex(pi);
        if (cur.cost > data.B) return st_out;

        ChainGraph cg = build_chains(pi, cur, tau_q, max_clen);
        st_out.M = cg.M;
        int M = cg.M;
        if (M < 2) return st_out;

        int K = min(M, min(14, req_K));
        int step = max(1, (K >= 14) ? 5 : 4);
        Vi c_ord(M);
        for (int i = 0; i < M; ++i) c_ord[i] = i;

        std::vector<i64> pT(N + 2, 0), mT(1 << K, 0);
        Vi mLen(1 << K, 0);
        auto rebT = [&]() { i64 t = data.L0; for (int k = 1; k <= N; ++k) { pT[k] = t; t += O_[pi[k]]; } };
        rebT();

        int full = (1 << K) - 1;
        std::vector<double> dp((1 << K) * K, -1e100);
        std::vector<int8_t> par((1 << K) * K, -1);
        const u32* sr = SR.data();
        const int last_w = M - K;

        for (int pass = 0; pass < 2 && loc_elap() < max_sec; ++pass) {
            bool any_imp = false;
            Vi c_start(M + 1, 1);
            for (int i = 0; i < M; ++i) c_start[i + 1] = c_start[i] + cg.len[c_ord[i]];

            for (int w = 0; w <= last_w; ) {
                if (loc_elap() >= max_sec) break;
                int cid[14], am[14] = {0};
                int real_p0 = c_start[w];
                int real_len = c_start[w + K] - real_p0;
                for (int i = 0; i < K; ++i) cid[i] = c_ord[w + i];
                if (has_dag) {
                    for (int i = 0; i < K; ++i)
                        for (int j = 0; j < K; ++j)
                            if (i != j && cg.c_anc[cid[i]].test(cid[j])) am[i] |= (1 << j);
                }

                i64 Tp = pT[real_p0], cwc = 0, tt = Tp;
                for (int i = 0; i < K; ++i) { cwc += cg.cP[cid[i]] * tt; tt += cg.cO[cid[i]]; }
                i64 mwc = cwc + (data.B - cur.cost);
                int pnd = pi[real_p0 - 1], nnd = (real_p0 + real_len <= N) ? pi[real_p0 + real_len] : 0;
                double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);

                double we[14][14], wp[14], wn[14];
                for (int i = 0; i < K; ++i) {
                    wp[i] = pnd ? ew(pnd, cg.head[cid[i]], iqg) : 0.0;
                    wn[i] = nnd ? ew(cg.tail[cid[i]], nnd, iqg) : 0.0;
                    for (int j = 0; j < K; ++j) we[i][j] = (i == j) ? 0.0 : ew(cg.tail[cid[i]], cg.head[cid[j]], iqg);
                }
                mT[0] = Tp; mLen[0] = 0;
                for (int m = 1; m <= full; ++m) {
                    int b = __builtin_ctz(unsigned(m));
                    int pm = m ^ (1 << b);
                    mT[m] = mT[pm] + cg.cO[cid[b]];
                    mLen[m] = mLen[pm] + cg.len[cid[b]];
                }

                auto solve_l = [&](double mult, int ord[14], i64& nwc) -> bool {
                    if (loc_elap() >= max_sec) return false;
                    double lam = mult * inv_B;
                    fill(dp.begin(), dp.end(), -1e100);
                    for (int i = 0; i < K; ++i) {
                        int c = cid[i];
                        if (am[i] == 0 && cg.cL[c] <= real_p0 && real_p0 <= cg.cR[c]) {
                            dp[(1 << i) * K + i] = wp[i] - double(cg.cP[c] * Tp) * lam;
                            par[(1 << i) * K + i] = -1;
                        }
                    }
                    for (int m = 1; m < full; ++m) {
                        if ((m & 1023) == 0 && loc_elap() >= max_sec) return false;
                        int bm_ = m * K; bool rch = false;
                        for (int l = 0; l < K; ++l) if (dp[bm_ + l] > -1e90) { rch = true; break; }
                        if (!rch) continue;
                        int pn = real_p0 + mLen[m];
                        i64 Tn = mT[m];
                        for (int rem = full ^ m; rem; ) {
                            int nx = __builtin_ctz(unsigned(rem)); rem ^= (1 << nx);
                            int c = cid[nx];
                            if ((am[nx] & m) != am[nx] || pn < cg.cL[c] || pn > cg.cR[c]) continue;
                            double cv = double(cg.cP[c] * Tn) * lam, bv = -1e100;
                            int8_t bl = -1;
                            for (int mm = m; mm; ) {
                                int ls = __builtin_ctz(unsigned(mm)); mm ^= (1 << ls);
                                double pv = dp[bm_ + ls]; if (pv <= -1e90) continue;
                                double v = pv + we[ls][nx] - cv; if (v > bv) { bv = v; bl = int8_t(ls); }
                            }
                            if (bl >= 0) { int idx = (m | (1 << nx)) * K + nx; if (bv > dp[idx]) { dp[idx] = bv; par[idx] = bl; } }
                        }
                    }
                    double be = -1e100; int bl = -1;
                    for (int l = 0; l < K; ++l) if (dp[full * K + l] > -1e90 && dp[full * K + l] + wn[l] > be) { be = dp[full * K + l] + wn[l]; bl = l; }
                    if (bl < 0) return false;
                    int cm = full, cl = bl;
                    for (int i = K - 1; i >= 0; --i) { ord[i] = cl; int8_t pv = par[cm * K + cl]; cm ^= (1 << cl); cl = int(pv); }
                    nwc = 0; i64 t = Tp;
                    for (int i = 0; i < K; ++i) { int c = cid[ord[i]]; nwc += cg.cP[c] * t; t += cg.cO[c]; }
                    return true;
                };

                i64 oG = 0, oE = 0;
                if (pnd) { u32 pk = sr[pnd * st + cg.head[cid[0]]]; oG += i64(pk >> 10U); oE += i64(pk & 1023U); }
                for (int i = 0; i + 1 < K; ++i) { u32 pk = sr[cg.tail[cid[i]] * st + cg.head[cid[i + 1]]]; oG += i64(pk >> 10U); oE += i64(pk & 1023U); }
                if (nnd) { u32 pk = sr[cg.tail[cid[K - 1]] * st + nnd]; oG += i64(pk >> 10U); oE += i64(pk & 1023U); }

                auto ev_o = [&](const int ord[14], i64 nwc, i64& tc, i64& tg, i64& te) {
                    i64 nG = 0, nE = 0;
                    if (pnd) { u32 pk = sr[pnd * st + cg.head[cid[ord[0]]]]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                    for (int i = 0; i + 1 < K; ++i) { u32 pk = sr[cg.tail[cid[ord[i]]] * st + cg.head[cid[ord[i + 1]]]]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                    if (nnd) { u32 pk = sr[cg.tail[cid[ord[K - 1]]] * st + nnd]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                    tc = cur.cost + (nwc - cwc); tg = cur.G_int + (nG - oG); te = cur.E_int + (nE - oE);
                    return calc_F(tc, tg, te);
                };

                auto cmt = [&](const int ord[14], i64 nwc) {
                    i64 tc = 0, tg = 0, te = 0; double nF = ev_o(ord, nwc, tc, tg, te);
                    if (tc <= data.B && nF > cur.F + 1e-13) {
                        int ncid[14];
                        for (int i = 0; i < K; ++i) ncid[i] = cid[ord[i]];
                        for (int i = 0; i < K; ++i) c_ord[w + i] = ncid[i];
                        int pp = real_p0;
                        for (int i = 0; i < K; ++i) {
                            c_start[w + i] = pp;
                            for (int u : cg.nodes[ncid[i]]) pi[pp++] = u;
                        }
                        c_start[w + K] = pp;
                        i64 t = Tp;
                        for (int k = real_p0; k < real_p0 + real_len; ++k) { pT[k] = t; t += O_[pi[k]]; }
                        cur.cost = tc; cur.G_int = tg; cur.E_int = te; cur.F = nF;
                        any_imp = true;
                        ++st_out.imps;
                    }
                };

                int ord[14], bord[14]; i64 nwc = 0, bnwc = 0;
                if (solve_l(1.0, ord, nwc)) {
                    if (nwc <= mwc) cmt(ord, nwc);
                    else {
                        double lo = 1.0, hi = 2.0, bf = -1e100; bool fd = false;
                        while (hi <= 512.0 && loc_elap() < max_sec) {
                            if (!solve_l(hi, ord, nwc)) break;
                            if (nwc <= mwc) {
                                i64 c1 = 0, g1 = 0, e1 = 0; bf = ev_o(ord, nwc, c1, g1, e1); bnwc = nwc;
                                for (int i = 0; i < K; ++i) bord[i] = ord[i];
                                fd = true; break;
                            }
                            lo = hi; hi *= 4.0;
                        }
                        if (fd) {
                            for (int bi = 0; bi < 3 && loc_elap() < max_sec; ++bi) {
                                double mid = std::sqrt(lo * hi);
                                if (!solve_l(mid, ord, nwc)) break;
                                if (nwc <= mwc) {
                                    hi = mid; i64 c1 = 0, g1 = 0, e1 = 0; double f = ev_o(ord, nwc, c1, g1, e1);
                                    if (f > bf) { bf = f; bnwc = nwc; for (int i = 0; i < K; ++i) bord[i] = ord[i]; }
                                } else lo = mid;
                            }
                            cmt(bord, bnwc);
                        }
                    }
                }
                if (w == last_w) break;
                w = min(last_w, w + step);
            }
            if (!any_imp) break;
        }

        st_out.ms = loc_elap() * 1000.0;
        EvalMetrics ex = eval_ex(pi);
        st_out.valid = verify_valid(pi);
        if (st_out.valid && ex.cost <= data.B && ex.F > bm.F) { bm = ex; bpi = pi; }
        st_out.dpts = calc_pts(bm) - base_pts;
        st_out.dpts_pol = st_out.dpts;

        if (do_polish && st_out.imps > 0) {
            // Run lightweight polish with fresh local timer (ignore global TL)
            Vi pi2 = bpi; EvalMetrics cur2 = eval_ex(pi2);
            StateAux aux; aux.init(pi2, O_, Pi_, N);
            i64 B = data.B; bool imp = true;
            auto t_rot = [&](int i, int j, int k) noexcept -> bool {
                if (!(0 <= i && i < j && j < k && k <= N)) return false;
                i64 dC = rot_dC(aux, i, j, k);
                if (cur2.cost + dC > B) return false;
                i64 dG = 0, dE = 0; rot_dGE(pi2, i, j, k, dG, dE);
                double nF = calc_F(cur2.cost + dC, cur2.G_int + dG, cur2.E_int + dE);
                if (nF <= cur2.F + 1e-13 || !feas_rot(pi2, i, j, k)) return false;
                aux.apply_rot(pi2, i, j, k, O_, Pi_);
                cur2.cost += dC; cur2.G_int += dG; cur2.E_int += dE; cur2.F = nF;
                imp = true; return true;
            };
            auto t_ins = [&](int a, int b) noexcept -> bool {
                if (a == b || b < 1 || b > N) return false;
                return (a < b) ? t_rot(a - 1, a, b) : t_rot(b - 1, a - 1, a);
            };
            int sweeps = 0;
            while (imp && sweeps < 3) {
                imp = false; ++sweeps;
                for (int k = 1; k < N; ++k) t_rot(k - 1, k, k + 1);
                for (int u = 1; u <= N; ++u) if (L[u] < Rb[u]) {
                    for (int v : cand_out[u]) { int a = aux.pos[u], p = aux.pos[v]; if (a != p - 1) { int b = (a < p) ? (p - 1) : p; if (t_ins(a, b)) break; } }
                    for (int v : cand_in[u]) { int a = aux.pos[u], p = aux.pos[v]; if (a != p + 1) { int b = (a < p) ? p : (p + 1); if (t_ins(a, b)) break; } }
                }
                for (int i = 1; i <= N - 2; ++i) {
                    int u1 = pi2[i], u2 = pi2[i + 1]; bool mv = false;
                    for (int v2 : cand_out[u1]) {
                        int j = aux.pos[v2] - 1; if (j <= i || j >= N) continue;
                        int v1 = pi2[j];
                        for (int w1 : cand_in[u2]) { int k = aux.pos[w1]; if (k > j && t_rot(i, j, k)) { mv = true; break; } }
                        if (mv) break;
                        for (int w2 : cand_out[v1]) { int k = aux.pos[w2] - 1; if (k > j && t_rot(i, j, k)) { mv = true; break; } }
                        if (mv) break;
                    }
                }
            }
            EvalMetrics ex2 = eval_ex(pi2);
            if (verify_valid(pi2) && ex2.cost <= B && ex2.F > bm.F) bm = ex2;
            st_out.dpts_pol = calc_pts(bm) - base_pts;
        }
        return st_out;
    }

    // Macro-SA on contracted chains (0.25s controlled test on same v09 tour)
    CwdpStat run_macro_sa_ctrl(Vi bpi, EvalMetrics bm, double tau_q, int max_clen, double dur_s) const {
        CwdpStat st_out;
        const auto t0 = std::chrono::steady_clock::now();
        auto loc_elap = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };

        double base_pts = calc_pts(bm);
        Vi pi = bpi;
        EvalMetrics cur = eval_ex(pi);
        if (cur.cost > data.B) return st_out;

        ChainGraph cg = build_chains(pi, cur, tau_q, max_clen);
        int M = cg.M;
        st_out.M = M;
        if (M < 4) return st_out;

        Vi cpi(M + 2, -1);
        for (int i = 1; i <= M; ++i) cpi[i] = i - 1;
        Vi pLen(M + 1, 0), cpos(M, 0);
        std::vector<i64> pO(M + 1, 0), pP(M + 1, 0);
        auto reb = [&](int lo, int hi) {
            for (int t = lo; t <= hi; ++t) {
                int c = cpi[t];
                cpos[c] = t;
                pLen[t] = pLen[t - 1] + cg.len[c];
                pO[t] = pO[t - 1] + cg.cO[c];
                pP[t] = pP[t - 1] + cg.cP[c];
            }
        };
        reb(1, M);

        const u32* sr = SR.data();
        auto c_sr = [&](int a, int b) noexcept -> u32 {
            if (a < 0 || b < 0) return 0U;
            return sr[cg.tail[a] * st + cg.head[b]];
        };
        auto rot_dC_c = [&](int i, int j, int k) noexcept -> i64 {
            i64 OX = pO[j] - pO[i], PX = pP[j] - pP[i];
            i64 OY = pO[k] - pO[j], PY = pP[k] - pP[j];
            return OY * PX - OX * PY;
        };
        auto rot_dGE_c = [&](int i, int j, int k, i64& dG, i64& dE) noexcept {
            u32 x1 = c_sr(cpi[i], cpi[j + 1]), x2 = c_sr(cpi[k], cpi[i + 1]), x3 = c_sr(cpi[j], cpi[k + 1]);
            u32 y1 = c_sr(cpi[i], cpi[i + 1]), y2 = c_sr(cpi[j], cpi[j + 1]), y3 = c_sr(cpi[k], cpi[k + 1]);
            dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U));
            dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U));
        };
        auto feas_rot_c = [&](int i, int j, int k) noexcept -> bool {
            int RL1 = pLen[j] - pLen[i], RL2 = pLen[k] - pLen[j];
            for (int t = i + 1; t <= j; ++t) if (1 + pLen[t - 1] + RL2 > cg.cR[cpi[t]]) return false;
            for (int t = j + 1; t <= k; ++t) if (1 + pLen[t - 1] - RL1 < cg.cL[cpi[t]]) return false;
            if (has_dag) {
                Bs DB;
                for (int t = i + 1; t <= j; ++t) DB |= cg.c_desc[cpi[t]];
                for (int t = j + 1; t <= k; ++t) if (DB.test(cpi[t])) return false;
            }
            return true;
        };

        // Build chain-level candidate out/in from head/tail node candidates
        std::vector<Vi> cc_out(M), cc_in(M);
        Vi head_to_c(N + 1, -1), tail_to_c(N + 1, -1);
        for (int c = 0; c < M; ++c) { head_to_c[cg.head[c]] = c; tail_to_c[cg.tail[c]] = c; }
        for (int c = 0; c < M; ++c) {
            for (int v : cand_out[cg.tail[c]]) if (head_to_c[v] >= 0 && head_to_c[v] != c) cc_out[c].push_back(head_to_c[v]);
            for (int u : cand_in[cg.head[c]]) if (tail_to_c[u] >= 0 && tail_to_c[u] != c) cc_in[c].push_back(tail_to_c[u]);
        }

        Rng r(0x10C4A15A5AULL);
        i64 B = data.B;
        double T0 = 0.004, T1 = 0.00004, trat = T1 / T0, T = T0, inv_T = 1.0 / T;
        Vi best_cpi = cpi;
        EvalMetrics best_m = cur;

        u64 it = 0;
        while (true) {
            if ((it & 2047ULL) == 0ULL) {
                double el = loc_elap();
                if (el >= dur_s) break;
                double pr = min(1.0, el / dur_s);
                T = T0 * std::pow(trat, pr);
                inv_T = 1.0 / T;
            }
            ++it;
            int mi = -1, mj = -1, mk = -1;
            u32 op = r.u(100);
            if (op < 20) {
                int k = r.rng(1, M - 1); mi = k - 1; mj = k; mk = k + 1;
            } else if (op < 55) {
                // Single chain insert (guided or random)
                int a = r.rng(1, M), b = a;
                int c = cpi[a];
                if (r.u(2) == 0 && !cc_out[c].empty()) {
                    int p = cpos[r.pick_cand(cc_out[c])]; b = (a < p) ? (p - 1) : p;
                } else if (r.u(2) == 0 && !cc_in[c].empty()) {
                    int p = cpos[r.pick_cand(cc_in[c])]; b = (a < p) ? p : (p + 1);
                } else {
                    b = r.rng(1, M - 1); if (b >= a) ++b;
                }
                if (b != a && b >= 1 && b <= M) { if (a < b) { mi = a - 1; mj = a; mk = b; } else { mi = b - 1; mj = a - 1; mk = a; } }
            } else if (op < 80) {
                // Directed 3-opt on chains
                int i = r.rng(0, M - 2);
                int j = r.rng(i + 1, M - 1);
                int k = r.rng(j + 1, M);
                mi = i; mj = j; mk = k;
            } else {
                // Block of 2..4 chains insert
                int Lb = r.rng(2, min(4, M - 1)), a = r.rng(1, M - Lb + 1), b = r.rng(1, M - Lb);
                if (b >= a) ++b;
                if (a < b) { mi = a - 1; mj = a + Lb - 1; mk = b + Lb - 1; }
                else { mi = b - 1; mj = a - 1; mk = a + Lb - 1; }
            }
            if (mi < 0) continue;
            i64 dC = rot_dC_c(mi, mj, mk);
            i64 nc = cur.cost + dC;
            if (nc > B) continue;
            i64 dG = 0, dE = 0; rot_dGE_c(mi, mj, mk, dG, dE);
            double nF = calc_F(nc, cur.G_int + dG, cur.E_int + dE), dF = nF - cur.F;
            if (!(dF >= 0.0 || (dF > -12.0 * T && r.dbl() < std::exp(dF * inv_T)))) continue;
            if (!feas_rot_c(mi, mj, mk)) continue;
            std::rotate(cpi.begin() + mi + 1, cpi.begin() + mj + 1, cpi.begin() + mk + 1);
            reb(mi + 1, mk);
            cur.cost = nc; cur.G_int += dG; cur.E_int += dE; cur.F = nF;
            if (cur.F > best_m.F + 1e-13) {
                best_m = cur; best_cpi = cpi; ++st_out.imps;
            }
        }

        // Unpack best_cpi into full pi
        Vi out_pi(N + 2, 0);
        int pp = 1;
        for (int t = 1; t <= M; ++t) for (int u : cg.nodes[best_cpi[t]]) out_pi[pp++] = u;
        st_out.ms = loc_elap() * 1000.0;
        EvalMetrics ex = eval_ex(out_pi);
        st_out.valid = verify_valid(out_pi);
        if (st_out.valid && ex.cost <= B && ex.F > bm.F) bm = ex;
        st_out.dpts = calc_pts(bm) - base_pts;
        st_out.dpts_pol = st_out.dpts;
        return st_out;
    }
"""


def build_arm2a():
    hpp = ANALYSIS / "v10_arm2a_solver.hpp"
    drv = ANALYSIS / "v10_arm2a_driver.cpp"
    exe = ANALYSIS / "v10_arm2a.exe"

    code = (ROOT / "src" / "solver.hpp").read_text(encoding="utf-8")
    # Insert extra methods right before closing `};` of `struct Ctx`
    anchor = "        return false;\n    }\n};"
    assert anchor in code, "Could not locate end of struct Ctx"
    code = code.replace(anchor, "        return false;\n    }\n" + ARM2A_EXTRA_METHODS + "};", 1)

    # Inject controlled test hook right before returning `ans` in `solve_impl`
    hook_anchor = "    Vi ans(data.N);\n    for (int k = 1; k <= data.N; ++k) ans[k - 1] = bpi[k];\n    return ans;"
    assert hook_anchor in code, "Could not locate end of solve_impl"
    hook_code = r"""
    double v09_pts = ctx.calc_pts(bm);
    std::fprintf(stderr, "V09_BASE pts=%.6f cost_pct=%.3f\n", v09_pts, 100.0 * double(bm.cost) * ctx.inv_B);
    struct Cfg { const char* name; double tq; int ml; int K; bool is_msa; };
    Cfg cfgs[] = {
        {"CWDP_q25_L6_K13",  0.25,  6, 13, false},
        {"CWDP_q25_L10_K13", 0.25, 10, 13, false},
        {"CWDP_q35_L6_K13",  0.35,  6, 13, false},
        {"CWDP_q20_L10_K14", 0.20, 10, 14, false},
        {"CWDP_q30_L10_K14", 0.30, 10, 14, false},
        {"MSA_q25_L8_250ms", 0.25,  8, 13, true},
    };
    for (const auto& c : cfgs) {
        auto st = c.is_msa
            ? ctx.run_macro_sa_ctrl(bpi, bm, c.tq, c.ml, 0.25)
            : ctx.run_contracted_wdp_ctrl(bpi, bm, c.tq, c.ml, c.K, 0.60, true);
        std::fprintf(stderr, "CFG %s M=%d avgL=%.2f imps=%d dpts=%+.6f dpts_pol=%+.6f ms=%.1f valid=%d\n",
                     c.name, st.M, double(data.N) / max(1, st.M), st.imps, st.dpts, st.dpts_pol, st.ms, int(st.valid));
    }
    Vi ans(data.N);
    for (int k = 1; k <= data.N; ++k) ans[k - 1] = bpi[k];
    return ans;
"""
    code = code.replace(hook_anchor, hook_code, 1)

    hpp.write_text(code, encoding="utf-8")
    drv.write_text(
        '#include <vector>\n#include "input.hpp"\n#include "output.hpp"\n#include "v10_arm2a_solver.hpp"\n'
        'int main() {\n    const ProblemData data = read_input();\n'
        '    const std::vector<int> order = solve(data);\n    write_output(order);\n    return 0;\n}\n',
        encoding="utf-8",
    )
    cmd = [
        "g++", "-O2", "-std=c++17", "-I", str(ROOT / "src"), "-I", str(ANALYSIS),
        str(drv), "-o", str(exe)
    ]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"Arm2a compile failed:\n{r.stderr}")
    return exe


def main():
    exe = build_arm2a()
    all_rows = []
    agg = {}
    print(f"Running Arm 2a Controlled Test on {len(TESTS_8)} tests (1-worker sequential)", flush=True)
    for tname, fam, tpath in TESTS_8:
        print(f"\n--- {tname} ({fam}) ---", flush=True)
        with open(tpath, "rb") as fin:
            proc = subprocess.Popen([str(exe)], stdin=fin, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            _, err_b = proc.communicate(timeout=40.0)
        if proc.returncode != 0:
            raise RuntimeError(f"Arm2a failed on {tname}: rc={proc.returncode}")
        lines = err_b.decode("utf-8", errors="replace").splitlines()
        row = {"file": tname, "family": fam, "cfgs": {}}
        for ln in lines:
            print("  " + ln, flush=True)
            if ln.startswith("V09_BASE"):
                parts = dict(p.split("=") for p in ln.split()[1:])
                row["v09_pts"] = float(parts["pts"])
                row["cost_pct"] = float(parts["cost_pct"])
            elif ln.startswith("CFG "):
                toks = ln.split()
                cname = toks[1]
                kv = dict(p.split("=") for p in toks[2:])
                rec = {
                    "M": int(kv["M"]),
                    "avgL": float(kv["avgL"]),
                    "imps": int(kv["imps"]),
                    "dpts": float(kv["dpts"]),
                    "dpts_pol": float(kv["dpts_pol"]),
                    "ms": float(kv["ms"]),
                    "valid": bool(int(kv["valid"])),
                }
                row["cfgs"][cname] = rec
                a = agg.setdefault(cname, {"dpts": 0.0, "dpts_pol": 0.0, "imps": 0, "wins": 0, "ms": 0.0, "M": 0, "all_valid": True})
                a["dpts"] += rec["dpts"]
                a["dpts_pol"] += rec["dpts_pol"]
                a["imps"] += rec["imps"]
                a["wins"] += 1 if rec["dpts"] > 1e-9 else 0
                a["ms"] += rec["ms"]
                a["M"] += rec["M"]
                a["all_valid"] = a["all_valid"] and rec["valid"]
        all_rows.append(row)

    print("\n=== ARM 2a CONTROLLED SUMMARY (8 tests, on EXACT SAME post-SA v09 tour) ===")
    for cname, a in agg.items():
        n = len(TESTS_8)
        print(
            f"{cname:18s}: sum_dpts={a['dpts']:+.6f}  sum_dpts+pol={a['dpts_pol']:+.6f}  "
            f"wins={a['wins']}/{n}  tot_imps={a['imps']:3d}  avg_M={a['M']/n:5.1f}  "
            f"avg_ms={a['ms']/n:5.1f}  valid={a['all_valid']}"
        )

    out_json = ANALYSIS / "v10_probe_arm2a.json"
    out_json.write_text(json.dumps({"rows": all_rows, "summary": agg}, indent=2), encoding="utf-8")
    print(f"\nSaved -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
