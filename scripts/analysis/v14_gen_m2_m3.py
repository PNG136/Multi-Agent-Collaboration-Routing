#!/usr/bin/env python3
"""Generate v14_massive_beam.cpp (M2) and v14_reheat_audit.cpp (M3) from src/solver.hpp (read-only)."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOLVER_HPP = (ROOT / "src" / "solver.hpp").read_text(encoding="utf-8")


def must_replace(text: str, old: str, new: str, tag: str) -> str:
    if old not in text:
        raise RuntimeError(f"Replacement failed for tag={tag}")
    return text.replace(old, new, 1)


EXACT_POINTS_HELPER = r"""
static double exact_points(const ProblemData& data, const solver_detail::Vi& pi) {
    const int N = data.N, st = N + 1;
    __int128 cost = 0;
    int64_t T = data.L0;
    for (int k = 1; k <= N; ++k) {
        int a = pi[k];
        cost += __int128(data.p_in[a]) * __int128(T) + __int128(data.p_out[a]) * __int128(data.O[a]);
        T += data.O[a];
    }
    if (cost > __int128(data.B)) return 0.0;
    double Q_sum = 0.0;
    for (int i = 1; i <= N; ++i) Q_sum += data.Q[i];
    double G = 0.0, E = 0.0;
    for (int k = 1; k < N; ++k) {
        int flat = pi[k] * st + pi[k + 1];
        G += data.S[flat];
        E += data.R[flat];
    }
    double U = Q_sum + 100.0 * double(N - 1);
    double qual = (U > 0.0) ? ((Q_sum + G) / U) : 1.0;
    return 100.0 * qual * std::exp(-double(cost) / double(data.B)) * std::exp(-0.002 * E);
}
"""


def strip_pragma_and_input(src: str) -> str:
    src = src.replace("#pragma once\n", "")
    src = src.replace('#include "input.hpp"', '#include "../../src/input.hpp"')
    return src


def build_m2():
    s = strip_pragma_and_input(SOLVER_HPP)
    # Allow mutable TL for M2a (pure beam measurement) vs M2b (exact 4.65s)
    s = must_replace(
        s,
        "static constexpr double TL = 4.65;\nstatic constexpr double WALL_TL = 16.00;",
        "static double TL = 4.65;\nstatic double WALL_TL = 60.00;",
        "m2_tl",
    )
    # Add C1_dual fields + precomputed cand_w_mat to Ctx
    s = must_replace(
        s,
        "    std::vector<double> sratio, srank, sr_s;",
        "    std::vector<double> sratio, srank, sr_s, ap_alpha, ap_beta, cand_w_mat;\n    double ap_opt_w = 0.0, ap_iqg = 0.0, ap_ac = 1.0, ap_bd = 0.1;",
        "m2_fields",
    )
    # Save up/vp and cand_w_mat inside rebuild_candidates (0 extra AP)
    s = must_replace(
        s,
        "        match_next.assign(N + 1, 0);\n        double ap_g = 0.0;",
        """        ap_alpha.assign(sz + 1, 0.0);
        ap_beta.assign(sz + 1, 0.0);
        ap_opt_w = 0.0;
        for (int i = 1; i <= sz; ++i) { ap_alpha[i] = -up[i]; ap_beta[i] = -vp[i]; ap_opt_w += ap_alpha[i] + ap_beta[i]; }
        ap_iqg = inv_qg; ap_ac = ac; ap_bd = bd;
        cand_w_mat.assign(std::size_t((N + 1) * (N + 1)), 0.0);
        for (int u = 1; u <= N; ++u) {
            const double* rp = C.data() + (u - 1) * sz;
            double* dst = cand_w_mat.data() + u * st;
            for (int v : valid_out[u]) dst[v] = -rp[v - 1];
        }
        match_next.assign(N + 1, 0);
        double ap_g = 0.0;""",
        "m2_save_duals",
    )

    # Add run_fast_c1_beam right before run_global_beam
    fast_beam = r"""
    BeamOut run_fast_c1_beam(int W_req, double cap_s, double& beam_ms_out, bool& completed_out) const {
        BeamOut out;
        beam_ms_out = 0.0;
        completed_out = false;
        if (N <= 12 || mov.empty()) return out;

        const double t0_cpu = elap();
        const int W = max(16, W_req);
        const int br_lim = 14;
        const int nwords = (N + 64) / 64;
        const int NB = (N + 15) / 16;
        const i64 B = data.B;
        const u32* sr = SR.data();
        const bool use_dual = (int(ap_alpha.size()) >= N + 2);
        const double eta = (rho_B > 0.90) ? 0.35 : 0.65;

        double init_remW = 0.0;
        if (use_dual) for (int i = 1; i <= N; ++i) init_remW += ap_alpha[i] + ap_beta[i];

        struct FastBState {
            u64 rem_s[8] = {0}; // bit s0 (0..N-1) = 1 iff s_ord[s0+1] is unplaced
            u64 rd[8] = {0};
            i64 bO[32] = {0}, bP[32] = {0};
            uint16_t idg[502] = {0}, rR[502] = {0}, rR_blk[32] = {0};
            int16_t last = 0;
            i64 c_lb = 0, G = 0, E = 0;
            int iv = 0;
            u64 hv = 0;
            double remW = 0.0, curW = 0.0;
        };
        struct FastBCand {
            int si, u;
            i64 clb, nG, nE;
            int niv;
            double sc, nremW, ncurW;
            u64 nh;
        };

        Vi s_ord(N + 1, 0), edf_ord(N);
        i64 O_s[512] = {0}, P_s[512] = {0};
        for (int u = 1; u <= N; ++u) { s_ord[sidx[u]] = u; edf_ord[u - 1] = u; }
        for (int s0 = 0; s0 < N; ++s0) { int u = s_ord[s0 + 1]; O_s[s0] = O_[u]; P_s[s0] = Pi_[u]; }
        sort(edf_ord.begin(), edf_ord.end(), [&](int a, int b) {
            if (Rb[a] != Rb[b]) return Rb[a] < Rb[b];
            if (sratio[a] != sratio[b]) return sratio[a] < sratio[b];
            return a < b;
        });

        i64 C_sm = 0, t_sm = data.L0;
        for (int s = 1; s <= N; ++s) { int u = s_ord[s]; C_sm += Pi_[u] * t_sm + Po_[u] * O_[u]; t_sm += O_[u]; }

        Rng zr(0x9E3779B97F4A7C15ULL);
        u64 zh[502];
        for (int i = 0; i <= N; ++i) zh[i] = zr.next_u64();

        const double avg_step_S = (N > 1) ? ((0.75 / 0.70) * g_init_ref / double(N - 1)) : 0.0;
        const double cost_w = 1.0 + 0.6 * clamp((rho_B - 0.85) / 0.14, 0.0, 1.0);

        Vi bp((N + 1) * W, -1);
        std::vector<int16_t> bn((N + 1) * W, 0);
        std::vector<FastBState> cb, nb;
        cb.reserve(W); nb.reserve(W);

        FastBState init{};
        for (int u = 1; u <= N; ++u) {
            int s0 = sidx[u] - 1;
            init.rem_s[s0 >> 6] |= (1ULL << (s0 & 63));
            init.bO[s0 >> 4] += O_[u];
            init.bP[s0 >> 4] += Pi_[u];
            init.idg[u] = uint16_t(base_in[u]);
            if (init.idg[u] == 0) init.rd[u >> 6] |= (1ULL << (u & 63));
            int d = clamp(Rb[u], 1, N);
            ++init.rR[d];
            ++init.rR_blk[(d - 1) >> 4];
        }
        init.c_lb = C_sm;
        init.remW = init_remW;
        init.curW = 0.0;
        cb.push_back(init);

        std::vector<FastBCand> cands;
        cands.reserve(std::size_t(W) * std::size_t(br_lim + 10));
        i64 pref_bO[33], pref_bP[33];
        int pbuf[64];
        std::array<int, 502> pmk; pmk.fill(0);
        int pts = 0;

        int ht_sz = 1;
        while (ht_sz < W * 4) ht_sz <<= 1;
        const u32 ht_mask = u32(ht_sz - 1);
        std::vector<u64> htk(ht_sz, 0ULL);
        Vi htt(ht_sz, 0);
        int hts = 0;

        bool completed = true;
        for (int k = 1; k <= N; ++k) {
            double el_s = elap() - t0_cpu;
            if (el_s >= cap_s * 1.25 || elap() >= TL - 0.5) { completed = false; break; }
            int eW = (el_s > cap_s * 0.88) ? min(W, 64) : W;
            int eB = (el_s > cap_s * 0.88) ? min(br_lim, 8) : br_lim;
            double rem_G = double(N - k) * avg_step_S;
            cands.clear();

            for (int si = 0; si < int(cb.size()); ++si) {
                const FastBState& stt = cb[si];

                // Block-accelerated exact dcrit
                int dc = N;
                for (int b = 0, c = 0; b < NB; ++b) {
                    int d_lo = (b << 4) + 1;
                    int d_hi = min(N, d_lo + 15);
                    int rbs = stt.rR_blk[b];
                    if (d_hi < k || (d_lo >= k && c + rbs < d_lo - k + 1)) { c += rbs; continue; }
                    for (int d = d_lo; d <= d_hi; ++d) {
                        c += stt.rR[d];
                        if (d >= k && c >= d - k + 1) { dc = d; goto dc_done_fast; }
                    }
                }
            dc_done_fast:

                // Block prefix sums (NB <= 32 additions!)
                pref_bO[0] = 0; pref_bP[0] = 0;
                for (int b = 0; b < NB; ++b) {
                    pref_bO[b + 1] = pref_bO[b] + stt.bO[b];
                    pref_bP[b + 1] = pref_bP[b] + stt.bP[b];
                }

                bool ha = false, hr = false;
                for (int w = 0; w < nwords; ++w) {
                    u64 rw = stt.rd[w];
                    while (rw) {
                        int b = __builtin_ctzll(rw); rw ^= (1ULL << b);
                        int u = (w << 6) | b;
                        if (Rb[u] <= dc) { ha = true; if (L[u] <= k) { hr = true; break; } }
                    }
                    if (hr) break;
                }

                int np = 0; ++pts;
                auto add_u = [&](int u) noexcept {
                    if (u < 1 || u > N || pmk[u] == pts) return;
                    if (!((stt.rd[u >> 6] >> (u & 63)) & 1ULL)) return;
                    if ((ha && Rb[u] > dc) || (hr && L[u] > k)) return;
                    pmk[u] = pts; pbuf[np++] = u;
                };
                if (stt.last > 0) for (int v : cand_out[stt.last]) { if (np >= eB) break; add_u(v); }
                for (int s = 1, a = 0; s <= N && a < 4 && np < eB + 6; ++s) { int p0 = np; add_u(s_ord[s]); if (np > p0) ++a; }
                for (int i = 0, a = 0; i < N && a < 3 && np < eB + 9; ++i) { int p0 = np; add_u(edf_ord[i]); if (np > p0) ++a; }
                if (np == 0) {
                    for (int w = 0; w < nwords && np < 16; ++w) {
                        u64 rw = stt.rd[w];
                        while (rw && np < 16) {
                            int b = __builtin_ctzll(rw); rw ^= (1ULL << b);
                            int u = (w << 6) | b;
                            if ((ha && Rb[u] > dc) || (hr && L[u] > k)) continue;
                            pmk[u] = pts; pbuf[np++] = u;
                        }
                    }
                }

                const double* cw_row = (stt.last > 0 && use_dual) ? (cand_w_mat.data() + stt.last * st) : nullptr;
                for (int i = 0; i < np; ++i) {
                    int u = pbuf[i], s0 = sidx[u] - 1;
                    int blk = s0 >> 4, off = s0 & 15;
                    i64 rO = pref_bO[blk], rP = pref_bP[blk];
                    u32 m = u32((stt.rem_s[blk >> 2] >> ((blk & 3) << 4)) & ((1U << off) - 1U));
                    int bbase = blk << 4;
                    while (m) {
                        int b = __builtin_ctz(m);
                        m &= m - 1U;
                        rO += O_s[bbase + b];
                        rP += P_s[bbase + b];
                    }
                    i64 nclb = stt.c_lb + (O_[u] * rP - Pi_[u] * rO);
                    i64 nG = stt.G, nE = stt.E;
                    if (stt.last > 0) { u32 pk = sr[stt.last * st + u]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                    int niv = stt.iv + pviol(u, k);
                    double bp_ = (nclb > B) ? (50.0 + 100.0 * double(nclb - B) * inv_B) : 0.0;

                    double nremW = stt.remW, ncurW = stt.curW, dual_adj = 0.0;
                    if (use_dual) {
                        nremW = stt.remW - (ap_alpha[u] + ap_beta[u]);
                        if (cw_row) ncurW += cw_row[u];
                        double rem_ub = nremW + ap_alpha[u] + ap_beta[N + 1];
                        dual_adj = eta * ((ncurW + rem_ub) - ap_opt_w);
                    }
                    double sc = safe_log(Q_sum + double(nG) * 1e-3 + rem_G)
                              - cost_w * double(nclb) * inv_B - double(nE) * 2e-6 + dual_adj - bp_ - 5.0 * double(niv);
                    cands.push_back({si, u, nclb, nG, nE, niv, sc, nremW, ncurW, stt.hv ^ zh[u]});
                }
            }
            if (cands.empty()) { completed = false; break; }

            int keep = min<int>(int(cands.size()), eW * 3);
            if (int(cands.size()) > keep) {
                std::partial_sort(cands.begin(), cands.begin() + keep, cands.end(),
                                  [](const FastBCand& a, const FastBCand& b) { return a.sc > b.sc; });
                cands.resize(std::size_t(keep));
            } else {
                sort(cands.begin(), cands.end(), [](const FastBCand& a, const FastBCand& b) { return a.sc > b.sc; });
            }

            nb.clear();
            std::array<uint16_t, 502> lc; lc.fill(0);
            ++hts;
            int dcap = max(3, eW / 24);
            auto push_c = [&](const FastBCand& c, bool div) -> bool {
                if (div && lc[c.u] >= dcap) return false;
                u64 key = (c.nh ^ (u64(c.u) * 0x9E3779B97F4A7C15ULL)) | 1ULL;
                u32 h = u32(key ^ (key >> 33U)) & ht_mask;
                while (htt[h] == hts) { if (htk[h] == key) return false; h = (h + 1U) & ht_mask; }
                htt[h] = hts; htk[h] = key; ++lc[c.u];
                int idx = int(nb.size());
                nb.push_back(cb[c.si]);
                FastBState& ns = nb.back();
                int u = c.u, s0 = sidx[u] - 1;
                ns.rem_s[s0 >> 6] &= ~(1ULL << (s0 & 63));
                ns.bO[s0 >> 4] -= O_[u];
                ns.bP[s0 >> 4] -= Pi_[u];
                ns.rd[u >> 6] &= ~(1ULL << (u & 63));
                int d = clamp(Rb[u], 1, N);
                --ns.rR[d];
                --ns.rR_blk[(d - 1) >> 4];
                if (has_dag) for (int v : adj[u]) if (--ns.idg[v] == 0) ns.rd[v >> 6] |= (1ULL << (v & 63));
                ns.last = int16_t(u); ns.c_lb = c.clb; ns.G = c.nG; ns.E = c.nE; ns.iv = c.niv; ns.hv = c.nh;
                ns.remW = c.nremW; ns.curW = c.ncurW;
                bp[k * W + idx] = c.si; bn[k * W + idx] = int16_t(u);
                return true;
            };
            for (const auto& c : cands) { if (int(nb.size()) >= eW) break; push_c(c, true); }
            if (int(nb.size()) < eW) for (const auto& c : cands) { if (int(nb.size()) >= eW) break; push_c(c, false); }
            cb.swap(nb);
        }

        beam_ms_out = (elap() - t0_cpu) * 1000.0;
        completed_out = completed;
        if (!completed) return out;

        const int max_iv = max(4, N / 20);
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
            int vi = iv_viol(pi);
            EvalMetrics em = eval_ex(pi);
            if (vi == 0 && em.cost <= B && verify_valid(pi)) {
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
"""

    s = must_replace(s, "    BeamOut run_global_beam() const {", fast_beam + "\n    BeamOut run_global_beam() const {", "m2_insert_beam")

    # Append main driver
    driver = EXACT_POINTS_HELPER + r"""
#include <cstdlib>
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    using namespace solver_detail;
    if (argc < 4) {
        std::cerr << "Usage:\n"
                  << "  v14_massive_beam <inst.in> m2a <W>\n"
                  << "  v14_massive_beam <inst.in> m2b <W> <beam_cap_s> [Ts_cold=0.20]\n";
        return 1;
    }
    const std::string inst = argv[1];
    const std::string mode = argv[2];
    const int W = std::atoi(argv[3]);

    if (!std::freopen(inst.c_str(), "rb", stdin)) {
        std::cerr << "Cannot open " << inst << "\n";
        return 2;
    }
    ProblemData data = read_input();

    if (mode == "m2a") {
        TL = 60.0;
        WALL_TL = 120.0;
        Ctx ctx(data);
        ctx.preprocess();
        Rng r(0x20262291CAFEBEEFULL);

        double beam_ms = 0.0;
        bool comp = false;
        auto bo = ctx.run_fast_c1_beam(W, 30.0, beam_ms, comp);

        bool has_v = false;
        Vi bpi;
        EvalMetrics bm;
        if (bo.has_valid) { has_v = true; bpi = std::move(bo.best_valid); bm = bo.best_valid_m; }
        if (bo.has_near && (!has_v || bo.best_near_m.F > bm.F)) {
            Vi wp = std::move(bo.best_near); EvalMetrics wm;
            if (ctx.repair_feas(wp, wm, r, 0.05) && ctx.verify_valid(wp)) {
                if (!has_v || wm.F > bm.F) { has_v = true; bpi = std::move(wp); bm = wm; }
            }
        }
        double seed_pts = has_v ? exact_points(data, bpi) : 0.0;
        double t_pw0 = ctx.elap();
        if (has_v) {
            double g_ref = max(double(bm.G_int) * 1e-3, 0.85 * ctx.G_ap);
            if (abs(g_ref - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.05) ctx.rebuild_candidates(g_ref);
            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 14, 0.30);
            ctx.polish(bpi, bm);
        }
        double pw_ms = (ctx.elap() - t_pw0) * 1000.0;
        bool valid = has_v && ctx.verify_valid(bpi);
        double final_pts = valid ? exact_points(data, bpi) : 0.0;
        std::printf("M2A W=%d comp=%d valid=%d seed_pts=%.6f final_pts=%.6f beam_ms=%.1f pw_ms=%.1f tot_ms=%.1f cost_pct=%.3f G=%.3f E=%.3f\n",
                    W, int(comp), int(valid), seed_pts, final_pts, beam_ms, pw_ms, ctx.elap() * 1000.0,
                    valid ? (100.0 * double(bm.cost) / double(data.B)) : 0.0,
                    valid ? (double(bm.G_int) * 1e-3) : 0.0,
                    valid ? (double(bm.E_int) * 1e-3) : 0.0);
        return 0;
    } else if (mode == "m2b") {
        const double beam_cap = (argc >= 5) ? std::atof(argv[4]) : 1.35;
        const double Ts_cold = (argc >= 6) ? std::atof(argv[5]) : 0.20;
        TL = 4.65;
        WALL_TL = 16.00;

        Ctx ctx(data);
        ctx.preprocess();
        Rng r(0x20262291CAFEBEEFULL);

        struct Seed { Vi pi; int vi = 0; EvalMetrics m; };
        std::vector<Seed> infs;
        bool has_v = false;
        Vi bpi, lvp;
        EvalMetrics bm;
        auto reg = [&](Vi c, const EvalMetrics& m) {
            if (!has_v || m.F > bm.F) { has_v = true; bpi = std::move(c); bm = m; if (ctx.verify_valid(bpi)) lvp = bpi; }
        };

        for (int m = 0; m < 30 && ctx.elap() < TL; ++m) {
            Vi c = ctx.build_c(m, r);
            int vi = ctx.iv_viol(c); EvalMetrics em = ctx.eval_ex(c);
            if (vi == 0 && em.cost <= data.B) reg(std::move(c), em);
            else infs.push_back({std::move(c), vi, em});
        }

        double beam_ms = 0.0;
        bool comp = false;
        if (data.N > 12 && !ctx.mov.empty() && ctx.elap() < TL - 1.5) {
            auto bo = ctx.run_fast_c1_beam(W, beam_cap, beam_ms, comp);
            if (bo.has_valid) reg(std::move(bo.best_valid), bo.best_valid_m);
            if (bo.has_near && (!has_v || bo.best_near_m.F > bm.F)) {
                double rbud = min(0.035, TL - ctx.elap());
                if (rbud > 0.005) {
                    Vi wp = std::move(bo.best_near); EvalMetrics wm;
                    if (ctx.repair_feas(wp, wm, r, rbud)) reg(std::move(wp), wm);
                }
            }
        }

        if (!has_v && !infs.empty()) {
            sort(infs.begin(), infs.end(), [&](const Seed& a, const Seed& b) {
                double ea = (a.m.cost > data.B) ? double(a.m.cost - data.B) * ctx.inv_B : 0.0;
                double eb = (b.m.cost > data.B) ? double(b.m.cost - data.B) * ctx.inv_B : 0.0;
                return (double(a.vi) + 100.0 * ea) < (double(b.vi) + 100.0 * eb);
            });
            for (int att = 0; !has_v && ctx.elap() < TL; ++att) {
                Vi wp = infs[std::size_t(att) % infs.size()].pi; EvalMetrics wm;
                double sl = min(0.50, TL - ctx.elap());
                if (sl <= 0.0) break;
                if (ctx.repair_feas(wp, wm, r, sl)) { reg(std::move(wp), wm); break; }
            }
        } else if (has_v && !infs.empty() && ctx.elap() < TL - 1.0) {
            int mv = max(4, data.N / 20); i64 mc = data.B + data.B / 12;
            std::vector<std::size_t> pr;
            for (std::size_t i = 0; i < infs.size(); ++i) if (infs[i].vi <= mv && infs[i].m.cost <= mc && infs[i].m.F > bm.F) pr.push_back(i);
            sort(pr.begin(), pr.end(), [&](std::size_t a, std::size_t b) { return infs[a].m.F > infs[b].m.F; });
            double dl = min(TL - 1.0, ctx.elap() + 0.15);
            for (std::size_t t = 0; t < min<std::size_t>(pr.size(), 3U); ++t) {
                double rem = dl - ctx.elap(); if (rem <= 0.01) break;
                Vi wp = infs[pr[t]].pi; EvalMetrics wm;
                if (ctx.repair_feas(wp, wm, r, min(0.05, rem))) reg(std::move(wp), wm);
            }
        }

        double seed_pts = has_v ? exact_points(data, bpi) : 0.0;
        double sa_t0 = ctx.elap();
        if (has_v && !ctx.mov.empty() && ctx.elap() < TL) {
            double g_seed = double(bm.G_int) * 1e-3, g_ref = max(g_seed, 0.85 * ctx.G_ap);
            if (ctx.elap() < TL - 1.0 && abs(g_ref - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.05) {
                ctx.rebuild_candidates(g_ref);
            }
            if (ctx.elap() < 4.19) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, Ts_cold, 0.0045);
            }
            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 14, 0.15);
            ctx.polish(bpi, bm);
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);
            if (TL - ctx.elap() > 0.12) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.06, true, 0.16, 0.003);
                ctx.polish(bpi, bm);
                double re = TL - ctx.elap();
                if (re > 0.03) ctx.wdp(bpi, bm, 14, min(0.10, re));
            }
        }
        if (!ctx.verify_valid(bpi) && !lvp.empty()) bpi = lvp;
        bool valid = ctx.verify_valid(bpi);
        double final_pts = valid ? exact_points(data, bpi) : 0.0;
        std::printf("M2B W=%d cap=%.2f Ts=%.2f comp=%d valid=%d seed_pts=%.6f final_pts=%.6f beam_ms=%.1f sa_s=%.3f tot_s=%.3f\n",
                    W, beam_cap, Ts_cold, int(comp), int(valid), seed_pts, final_pts, beam_ms, 4.24 - sa_t0, ctx.elap());
        return 0;
    }
    return 1;
}
"""
    out_path = ROOT / "scripts" / "analysis" / "v14_massive_beam.cpp"
    out_path.write_text(s + "\n" + driver, encoding="utf-8")
    print(f"Wrote {out_path}")


def build_m3():
    s = strip_pragma_and_input(SOLVER_HPP)
    s = must_replace(
        s,
        "static constexpr double TL = 4.65;\nstatic constexpr double WALL_TL = 16.00;",
        "static double TL = 4.65;\nstatic double WALL_TL = 120.00;\nstatic bool g_smooth_lam = false;\nstatic bool g_force_geom = false;",
        "m3_globals",
    )
    # Hook force_geom into run_sa
    s = must_replace(
        s,
        "const bool use_c3 = (!lock_struct) && (Ts > 0.25);",
        "const bool use_c3 = (!g_force_geom) && (!lock_struct) && (Ts > 0.25);",
        "m3_force_geom",
    )
    # Hook smooth lam_B into run_sa
    old_lam = """                if (uo) {
                    if (wa > 0) {
                        double fr = double(wf) / double(wa);
                        if (fr < 0.50) lam_B = min(500.0, lam_B * 1.25);
                        else if (fr > 0.85 && rho_B > 0.70 && pr < 0.88) lam_B = max(1.0, lam_B * 0.85);
                    } else if (cur.cost > B) lam_B = min(500.0, lam_B * 1.25);
                    wa = wf = 0;"""
    new_lam = """                if (uo) {
                    if (!g_smooth_lam || (it & 16383ULL) == 0ULL) {
                        double up_f = g_smooth_lam ? 1.08 : 1.25;
                        double dn_f = g_smooth_lam ? 0.92 : 0.85;
                        if (wa > 0) {
                            double fr = double(wf) / double(wa);
                            if (fr < 0.50) lam_B = min(500.0, lam_B * up_f);
                            else if (fr > 0.85 && rho_B > 0.70 && pr < 0.88) lam_B = max(1.0, lam_B * dn_f);
                        } else if (cur.cost > B) lam_B = min(500.0, lam_B * up_f);
                        wa = wf = 0;
                    }"""
    s = must_replace(s, old_lam, new_lam, "m3_smooth_lam")

    driver = EXACT_POINTS_HELPER + r"""
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    using namespace solver_detail;
    if (argc < 3) {
        std::cerr << "Usage:\n"
                  << "  v14_reheat_audit <inst.in> m3a [save_best_out]\n"
                  << "  v14_reheat_audit <inst.in> m3_smooth\n"
                  << "  v14_reheat_audit <inst.in> m3_cyclic\n";
        return 1;
    }
    const std::string inst = argv[1];
    const std::string mode = argv[2];
    if (!std::freopen(inst.c_str(), "rb", stdin)) {
        std::cerr << "Cannot open " << inst << "\n";
        return 2;
    }
    ProblemData data = read_input();

    if (mode == "m3a") {
        // 20 independent high-temp starts (T0 = 2.0 * dmed, 1.5s each = 30s) + polish + wdp14
        TL = 120.0;
        WALL_TL = 180.0;
        g_smooth_lam = true;
        g_force_geom = true;

        Ctx ctx(data);
        ctx.preprocess();
        Rng r0(0x20262291CAFEBEEFULL);

        std::vector<Vi> valid_seeds;
        Vi best_pi;
        EvalMetrics best_m;
        bool has_v = false;
        for (int m = 0; m < 30; ++m) {
            Vi c = ctx.build_c(m, r0);
            int vi = ctx.iv_viol(c); EvalMetrics em = ctx.eval_ex(c);
            if (vi == 0 && em.cost <= data.B && ctx.verify_valid(c)) {
                valid_seeds.push_back(c);
                if (!has_v || em.F > best_m.F) { has_v = true; best_pi = c; best_m = em; }
            }
        }
        auto bo = ctx.run_global_beam();
        if (bo.has_valid) {
            valid_seeds.push_back(bo.best_valid);
            if (!has_v || bo.best_valid_m.F > best_m.F) { has_v = true; best_pi = bo.best_valid; best_m = bo.best_valid_m; }
        }
        if (!has_v) { std::cerr << "No valid seed for m3a\n"; return 3; }

        double g_ref = max(double(best_m.G_int) * 1e-3, 0.85 * ctx.G_ap);
        ctx.rebuild_candidates(g_ref);

        std::vector<double> run_pts;
        run_pts.reserve(20);
        Vi g_best_pi = best_pi;
        EvalMetrics g_best_m = best_m;

        for (int run = 0; run < 20; ++run) {
            Rng rr(0x20260001ULL + u64(run) * 0x9E3779B97F4A7C15ULL);
            Vi spi = valid_seeds[std::size_t(run) % valid_seeds.size()];
            EvalMetrics sm = ctx.eval_ex(spi);
            Vi r_bpi = spi; EvalMetrics r_bm = sm;
            double t_end = ctx.elap() + 1.50;
            ctx.run_sa(spi, sm, r_bpi, r_bm, r_bpi, r_bm, rr, t_end, true, 2.00, 0.002);
            ctx.polish(r_bpi, r_bm);
            ctx.wdp(r_bpi, r_bm, 14, 0.15);
            ctx.polish(r_bpi, r_bm);
            double pts = ctx.verify_valid(r_bpi) ? exact_points(data, r_bpi) : 0.0;
            run_pts.push_back(pts);
            if (r_bm.cost <= data.B && r_bm.F > g_best_m.F && ctx.verify_valid(r_bpi)) {
                g_best_pi = r_bpi;
                g_best_m = r_bm;
            }
        }

        if (argc >= 4) {
            std::ofstream fout(argv[3]);
            for (int k = 1; k <= data.N; ++k) { if (k > 1) fout << ' '; fout << g_best_pi[k]; }
            fout << '\n';
        }

        std::vector<double> sp = run_pts;
        sort(sp.begin(), sp.end());
        double mn = sp.front(), med = sp[sp.size() / 2], mx = sp.back(), sum = 0.0;
        for (double x : sp) sum += x;
        double mean = sum / double(sp.size());
        int n_gt_421 = 0, n_gt_422 = 0, n_gt_425 = 0;
        for (double x : sp) { if (x >= 42.10) ++n_gt_421; if (x >= 42.20) ++n_gt_422; if (x >= 42.50) ++n_gt_425; }
        std::printf("M3A runs=20 min=%.6f med=%.6f mean=%.6f max=%.6f ge42.1=%d ge42.2=%d ge42.5=%d tot_s=%.2f cost_pct=%.3f G=%.3f E=%.3f\n",
                    mn, med, mean, mx, n_gt_421, n_gt_422, n_gt_425, ctx.elap(),
                    100.0 * double(g_best_m.cost) / double(data.B), double(g_best_m.G_int) * 1e-3, double(g_best_m.E_int) * 1e-3);
        return 0;
    }

    // Equal-time 4.65s modes: m3_smooth and m3_cyclic
    TL = 4.65;
    WALL_TL = 16.00;
    g_smooth_lam = true;
    g_force_geom = (mode == "m3_cyclic");

    Ctx ctx(data);
    ctx.preprocess();
    Rng r(0x20262291CAFEBEEFULL);

    struct Seed { Vi pi; int vi = 0; EvalMetrics m; };
    std::vector<Seed> infs;
    bool has_v = false;
    Vi bpi, lvp;
    EvalMetrics bm;
    auto reg = [&](Vi c, const EvalMetrics& m) {
        if (!has_v || m.F > bm.F) { has_v = true; bpi = std::move(c); bm = m; if (ctx.verify_valid(bpi)) lvp = bpi; }
    };

    for (int m = 0; m < 30 && ctx.elap() < TL; ++m) {
        Vi c = ctx.build_c(m, r);
        int vi = ctx.iv_viol(c); EvalMetrics em = ctx.eval_ex(c);
        if (vi == 0 && em.cost <= data.B) reg(std::move(c), em);
        else infs.push_back({std::move(c), vi, em});
    }
    if (data.N > 12 && !ctx.mov.empty() && ctx.elap() < TL - 1.5) {
        auto bo = ctx.run_global_beam();
        if (bo.has_valid) reg(std::move(bo.best_valid), bo.best_valid_m);
        if (bo.has_near && (!has_v || bo.best_near_m.F > bm.F)) {
            double rbud = min(0.035, TL - ctx.elap());
            if (rbud > 0.005) {
                Vi wp = std::move(bo.best_near); EvalMetrics wm;
                if (ctx.repair_feas(wp, wm, r, rbud)) reg(std::move(wp), wm);
            }
        }
    }
    if (!has_v && !infs.empty()) {
        sort(infs.begin(), infs.end(), [&](const Seed& a, const Seed& b) {
            double ea = (a.m.cost > data.B) ? double(a.m.cost - data.B) * ctx.inv_B : 0.0;
            double eb = (b.m.cost > data.B) ? double(b.m.cost - data.B) * ctx.inv_B : 0.0;
            return (double(a.vi) + 100.0 * ea) < (double(b.vi) + 100.0 * eb);
        });
        for (int att = 0; !has_v && ctx.elap() < TL; ++att) {
            Vi wp = infs[std::size_t(att) % infs.size()].pi; EvalMetrics wm;
            double sl = min(0.50, TL - ctx.elap());
            if (sl <= 0.0) break;
            if (ctx.repair_feas(wp, wm, r, sl)) { reg(std::move(wp), wm); break; }
        }
    } else if (has_v && !infs.empty() && ctx.elap() < TL - 1.0) {
        int mv = max(4, data.N / 20); i64 mc = data.B + data.B / 12;
        std::vector<std::size_t> pr;
        for (std::size_t i = 0; i < infs.size(); ++i) if (infs[i].vi <= mv && infs[i].m.cost <= mc && infs[i].m.F > bm.F) pr.push_back(i);
        sort(pr.begin(), pr.end(), [&](std::size_t a, std::size_t b) { return infs[a].m.F > infs[b].m.F; });
        double dl = min(TL - 1.0, ctx.elap() + 0.15);
        for (std::size_t t = 0; t < min<std::size_t>(pr.size(), 3U); ++t) {
            double rem = dl - ctx.elap(); if (rem <= 0.01) break;
            Vi wp = infs[pr[t]].pi; EvalMetrics wm;
            if (ctx.repair_feas(wp, wm, r, min(0.05, rem))) reg(std::move(wp), wm);
        }
    }

    if (has_v && !ctx.mov.empty() && ctx.elap() < TL) {
        double g_seed = double(bm.G_int) * 1e-3, g_ref = max(g_seed, 0.85 * ctx.G_ap);
        if (ctx.elap() < TL - 1.0 && abs(g_ref - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.05) {
            ctx.rebuild_candidates(g_ref);
        }

        if (mode == "m3_smooth") {
            if (ctx.elap() < 4.19) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.90, 0.0045);
            }
        } else if (mode == "m3_cyclic") {
            double t_sa0 = ctx.elap();
            double bud = max(0.0, 4.24 - t_sa0);
            double e1 = t_sa0 + 0.45 * bud;
            double e2 = t_sa0 + 0.75 * bud;
            double e3 = 4.24;
            if (ctx.elap() < e1 - 0.02) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, e1, true, 1.20, 0.005);
                ctx.polish(bpi, bm);
            }
            if (ctx.elap() < e2 - 0.02) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, e2, true, 0.35, 0.004);
                ctx.polish(bpi, bm);
            }
            if (ctx.elap() < e3 - 0.02) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, e3, true, 0.15, 0.003);
            }
        }

        ctx.polish(bpi, bm);
        ctx.wdp(bpi, bm, 14, 0.15);
        ctx.polish(bpi, bm);
        if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);
        if (TL - ctx.elap() > 0.12) {
            Vi cpi = bpi; EvalMetrics cm = bm;
            ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.06, true, 0.16, 0.003);
            ctx.polish(bpi, bm);
            double re = TL - ctx.elap();
            if (re > 0.03) ctx.wdp(bpi, bm, 14, min(0.10, re));
        }
    }

    if (!ctx.verify_valid(bpi) && !lvp.empty()) bpi = lvp;
    bool valid = ctx.verify_valid(bpi);
    double pts = valid ? exact_points(data, bpi) : 0.0;
    std::printf("M3B mode=%s valid=%d pts=%.6f tot_s=%.3f cost_pct=%.3f G=%.3f E=%.3f\n",
                mode.c_str(), int(valid), pts, ctx.elap(),
                valid ? (100.0 * double(bm.cost) / double(data.B)) : 0.0,
                valid ? (double(bm.G_int) * 1e-3) : 0.0,
                valid ? (double(bm.E_int) * 1e-3) : 0.0);
    return 0;
}
"""
    out_path = ROOT / "scripts" / "analysis" / "v14_reheat_audit.cpp"
    out_path.write_text(s + "\n" + driver, encoding="utf-8")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    build_m2()
    build_m3()
