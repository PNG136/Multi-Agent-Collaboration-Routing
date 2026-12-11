#!/usr/bin/env python3
"""Generate and compile isolated v09 probe variants from clean v06 (experiments/archive/solver_v06.hpp).
Does NOT modify src/ or submit/."""
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
V06_HPP = ROOT / "experiments" / "archive" / "solver_v06.hpp"
V06_BUN = ROOT / "submit" / "solution.cpp"


def must_replace(text: str, old: str, new: str, label: str) -> str:
    cnt = text.count(old)
    if cnt != 1:
        raise RuntimeError(f"[{label}] Expected exactly 1 occurrence of target snippet, found {cnt}:\n{old[:200]}")
    return text.replace(old, new, 1)


def apply_m1(src: str) -> str:
    """Mũi 1: alpha_cost=1.00+1.00*t^2, beta_disp=0.10+0.18*t^2, sharp pick_cand (20/50/30), G_ap floor.
    Keeps K_cand = 14/10/8 and selective_eject25 verbatim."""
    # 1. Sharp pick_cand
    src = must_replace(
        src,
        """    inline int pick_cand(const Vi& cl) noexcept {
        u32 sz = u32(cl.size());
        if (sz <= 2U || (next_u64() & 1ULL)) return cl[u(sz)];
        double x = dbl();
        u32 idx = min<u32>(sz - 1U, u32(x * x * double(sz)));
        return cl[idx];
    }""",
        """    inline int pick_cand(const Vi& cl) noexcept {
        u32 sz = u32(cl.size());
        if (sz <= 2U) return cl[u(sz)];
        u32 r10 = u(10U);
        if (r10 < 2U) return cl[u(sz)];
        double x = dbl(), p = (r10 < 7U) ? (x * x) : (x * x * x);
        return cl[min<u32>(sz - 1U, u32(p * double(sz)))];
    }""",
        "m1_pick_cand",
    )
    # 2. G_ap member
    src = must_replace(
        src,
        "    double rho_B = 0.0, g_init_ref = 1.0;",
        "    double rho_B = 0.0, g_init_ref = 1.0, G_ap = 0.0;",
        "m1_G_ap_member",
    )
    # 3. alpha_cost and beta_disp
    src = must_replace(
        src,
        """    inline double alpha_cost() const noexcept { double t = clamp((rho_B - 0.50) / 0.45, 0.0, 1.0); return 0.25 + 1.75 * t * t; }
    inline double beta_disp() const noexcept { double t = clamp((rho_B - 0.65) / 0.33, 0.0, 1.0); return 0.05 + 0.23 * t * t; }""",
        """    inline double alpha_cost() const noexcept { double t = clamp((rho_B - 0.50) / 0.45, 0.0, 1.0); return 1.00 + 1.00 * t * t; }
    inline double beta_disp() const noexcept { double t = clamp((rho_B - 0.65) / 0.33, 0.0, 1.0); return 0.10 + 0.18 * t * t; }""",
        "m1_alpha_beta",
    )
    # 4. Compute G_ap after initial Hungarian
    src = must_replace(
        src,
        """        g_init_ref = max(1.0, 0.7 * est_S);
        rebuild_candidates(g_init_ref);
    }""",
        """        g_init_ref = max(1.0, 0.7 * est_S);
        rebuild_candidates(g_init_ref);
        G_ap = 0.0;
        for (int u = 1; u <= N; ++u) {
            int v = match_next[u];
            if (v >= 1 && v <= N) G_ap += double(SR[u * st + v] >> 10U) * 1e-3;
        }
    }""",
        "m1_compute_G_ap",
    )
    # 5. Floor g_ref = max(g_seed, 0.85 * G_ap)
    src = must_replace(
        src,
        """            // Conditional Hungarian #2 only if Beam/seed G diverges > 5% from initial estimate
            double g_seed = double(bm.G_int) * 1e-3;
            if (ctx.elap() < TL - 1.0 && abs(g_seed - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.05) {
                ctx.rebuild_candidates(g_seed);
            }""",
        """            // Conditional Hungarian #2 with 0.85*G_ap floor
            double g_seed = double(bm.G_int) * 1e-3, g_ref = max(g_seed, 0.85 * ctx.G_ap);
            if (ctx.elap() < TL - 1.0 && abs(g_ref - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.05) {
                ctx.rebuild_candidates(g_ref);
            }""",
        "m1_g_ref_floor",
    )
    return src


def apply_m2a(src: str) -> str:
    """Mũi 2a: Normalized Regime-2 on clean v06.
    - Multi-Basin (2xSA, or 3xSA for sparse_path) + Exact Common-Cut DP Crossover (2x uint64_t, NO __int128)
      ONLY when N <= 410 && (avg_w/N <= 0.16 || sparse_path).
    - Wide Beam (W=384, cap 220ms) when is_r2b || (awf <= 0.50 && rho_B >= 0.78);
      for N > 410 (i.e. N >= 420), uses Wide Beam W=384 + 1x Deep SA to 4.24s.
    - Keeps selective_eject25 and v06 cand_w verbatim."""
    # 1. Helper typedefs & EliteSol
    src = must_replace(
        src,
        "using Vi = std::vector<int>;",
        "using sz_t = std::size_t;\nusing Ai2 = std::array<i64, 2>;\nusing An2 = std::array<int, 2>;\nusing Ad2 = std::array<double, 2>;\nusing Vi = std::vector<int>;",
        "m2a_typedefs",
    )
    src = must_replace(
        src,
        "struct EvalMetrics { i64 cost = 0, G_int = 0, E_int = 0; double F = -1e100; };",
        "struct EvalMetrics { i64 cost = 0, G_int = 0, E_int = 0; double F = -1e100; };\nstruct EliteSol { Vi pi; EvalMetrics m; };",
        "m2a_elitesol",
    )
    # 2. Ctx fields & frac_s80
    src = must_replace(
        src,
        """    bool has_dag = false;
    double Q_sum = 0.0, inv_B = 1.0, avg_w = 0.0;""",
        """    bool has_dag = false, is_r2a = false, is_r2b = false, use_wide_beam = false, use_mb = false;
    double Q_sum = 0.0, inv_B = 1.0, avg_w = 0.0, frac_s80 = 0.0;""",
        "m2a_ctx_fields",
    )
    src = must_replace(
        src,
        """        for (int i = 1; i <= N; ++i) {
            int row = i * st;
            for (int j = 1; j <= N; ++j)
                SR[row + j] = (u32(std::llround(d.S[row + j] * 1000.0)) << 10U) | (u32(std::llround(d.R[row + j] * 1000.0)) & 1023U);
        }""",
        """        i64 c80 = 0;
        for (int i = 1; i <= N; ++i) {
            int row = i * st;
            for (int j = 1; j <= N; ++j) {
                u32 sm = u32(std::llround(d.S[row + j] * 1000.0));
                u32 rm = u32(std::llround(d.R[row + j] * 1000.0));
                SR[row + j] = (sm << 10U) | (rm & 1023U);
                if (i != j && sm > 80000U) ++c80;
            }
        }
        frac_s80 = (N > 1) ? double(c80) / double(N * (N - 1)) : 0.0;""",
        "m2a_frac_s80",
    )
    # 3. edge_diff helper
    src = must_replace(
        src,
        """    inline int dcrit(int k, const Vi& rem_R) const noexcept {
        int c = 0;
        for (int d = 1; d < k; ++d) c += rem_R[d];
        for (int d = k; d <= N; ++d) { c += rem_R[d]; if (c >= d - k + 1) return d; }
        return N;
    }""",
        """    inline int dcrit(int k, const Vi& rem_R) const noexcept {
        int c = 0;
        for (int d = 1; d < k; ++d) c += rem_R[d];
        for (int d = k; d <= N; ++d) { c += rem_R[d]; if (c >= d - k + 1) return d; }
        return N;
    }

    int edge_diff(const Vi& a, const Vi& b) const noexcept {
        Vi nxt(N + 1, 0);
        for (int k = 1; k < N; ++k) nxt[a[k]] = a[k + 1];
        int d = 0;
        for (int k = 1; k < N; ++k) if (nxt[b[k]] != b[k + 1]) ++d;
        return d;
    }""",
        "m2a_edge_diff",
    )
    # 4. Regime flags in preprocess
    src = must_replace(
        src,
        """        C_lb = cc + cv;
        rho_B = double(C_lb) * inv_B;""",
        """        C_lb = cc + cv;
        rho_B = double(C_lb) * inv_B;
        double awf = (N > 0) ? (avg_w / double(N)) : 1.0;
        is_r2a = (N > 12 && awf <= 0.16);
        is_r2b = (N > 12 && frac_s80 < 0.025 && awf < 0.55);
        use_wide_beam = is_r2b || (N > 12 && awf <= 0.50 && rho_B >= 0.78);
        use_mb = (N <= 410) && (is_r2a || is_r2b);""",
        "m2a_regime_flags",
    )
    # 5. Wide Beam + top-3 diverse valid extraction
    src = must_replace(
        src,
        """    struct BeamOut {
        bool has_valid = false, has_near = false;
        Vi best_valid, best_near;
        EvalMetrics best_valid_m, best_near_m;
    };

    BeamOut run_global_beam() const {
        BeamOut out;
        if (N <= 12 || mov.empty() || elap() >= TL - 1.5) return out;

        const int W = (N < 400) ? 192 : 96;
        const int br_lim = 14;
        const double cap_ms = (N < 400) ? 180.0 : 120.0;""",
        """    struct BeamOut {
        std::vector<EliteSol> div_valids;
        bool has_near = false;
        Vi best_near;
        EvalMetrics best_near_m;
    };

    BeamOut run_global_beam() const {
        BeamOut out;
        if (N <= 12 || mov.empty() || elap() >= TL - 1.5) return out;

        const int W = use_wide_beam ? 384 : ((N < 400) ? 192 : 96);
        const int br_lim = use_wide_beam ? 16 : 14;
        const double cap_ms = use_wide_beam ? 220.0 : ((N < 400) ? 180.0 : 120.0);""",
        "m2a_beam_hdr",
    )
    src = must_replace(
        src,
        """        std::vector<u64> htk(2048, 0ULL);
        Vi htt(2048, 0);
        int hts = 0;

        bool completed = true;
        for (int k = 1; k <= N; ++k) {
            double el_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            if (el_ms >= cap_ms * 1.25 || elap() >= TL - 1.5) { completed = false; break; }
            int eW = (el_ms > cap_ms * 0.88) ? min(W, 24) : W;""",
        """        const u32 ht_sz = use_wide_beam ? 4096U : 2048U, ht_mask = ht_sz - 1U;
        std::vector<u64> htk(ht_sz, 0ULL);
        Vi htt(ht_sz, 0);
        int hts = 0;

        bool completed = true;
        for (int k = 1; k <= N; ++k) {
            double el_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            if (el_ms >= cap_ms * 1.25 || elap() >= TL - 1.5) { completed = false; break; }
            int eW = (el_ms > cap_ms * 0.88) ? min(W, 32) : W;""",
        "m2a_beam_ht",
    )
    src = must_replace(
        src,
        """                u32 h = u32((key ^ (key >> 33U)) & 2047ULL);
                while (htt[h] == hts) { if (htk[h] == key) return false; h = (h + 1U) & 2047U; }""",
        """                u32 h = u32((key ^ (key >> 33U)) & u64(ht_mask));
                while (htt[h] == hts) { if (htk[h] == key) return false; h = (h + 1U) & ht_mask; }""",
        "m2a_beam_ht_mask",
    )
    src = must_replace(
        src,
        """        const int max_iv = max(4, N / 20);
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
        return out;""",
        """        const int max_iv = max(4, N / 20);
        const i64 max_ov = B + B / 12;
        std::vector<EliteSol> all_v;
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
                all_v.push_back({std::move(pi), em});
            } else if (vi <= max_iv && em.cost <= max_ov) {
                if (!out.has_near || em.F > out.best_near_m.F) {
                    out.has_near = true; out.best_near = std::move(pi); out.best_near_m = em;
                }
            }
        }
        sort(all_v.begin(), all_v.end(), [](const EliteSol& a, const EliteSol& b) { return a.m.F > b.m.F; });
        int min_d = max(6, N / 20);
        for (auto& e : all_v) {
            if (out.div_valids.size() >= 3U) break;
            bool far_ok = true;
            for (const auto& ch : out.div_valids) if (edge_diff(ch.pi, e.pi) < min_d) { far_ok = false; break; }
            if (far_ok) out.div_valids.push_back(std::move(e));
        }
        return out;""",
        "m2a_beam_extract",
    )
    # 6. Add cc_xover & optional deadline to polish
    src = must_replace(
        src,
        """    // ==================== DLB + O(1) Lazy-Prefix Directed 3-Opt Polish ====================

    void polish(Vi& bpi, EvalMetrics& bm) const {
        if (N <= 1 || mov.empty() || elap() >= TL) return;""",
        """    // ==================== Exact Common-Cut Partition DP Crossover (2x uint64_t Zobrist + Exact Set Check) ====================

    bool cc_xover(const Vi& A, const EvalMetrics& mA, const Vi& B, const EvalMetrics& mB,
                  const u64* z1, const u64* z2, Vi& opi, EvalMetrics& om) const {
        Vi cuts = {0}, mk(N + 1, 0);
        u64 h1 = 0, h2 = 0;
        int ts = 0;
        for (int k = 1; k <= N; ++k) {
            h1 ^= z1[A[k]] ^ z1[B[k]]; h2 ^= z2[A[k]] ^ z2[B[k]];
            if ((h1 | h2) == 0ULL) {
                ++ts; int pr = cuts.back(); bool eq = true;
                for (int t = pr + 1; t <= k; ++t) mk[A[t]] = ts;
                for (int t = pr + 1; t <= k; ++t) if (mk[B[t]] != ts) { eq = false; break; }
                if (eq) cuts.push_back(k);
            }
        }
        int ns = int(cuts.size()) - 1;
        if (ns < 2) return false;

        std::vector<Ai2> sC(ns), sG(ns), sE(ns);
        std::vector<An2> fs(ns), ls(ns);
        int ds = 0; i64 Tc = data.L0;
        const u32* sr = SR.data();
        const Vi* P[2] = {&A, &B};
        for (int s = 0; s < ns; ++s) {
            int lo = cuts[s] + 1, hi = cuts[s + 1]; bool sm = true;
            for (int t = lo; t <= hi; ++t) if (A[t] != B[t]) { sm = false; break; }
            if (!sm) ++ds;
            for (int p = 0; p < 2; ++p) {
                const Vi& V = *P[p];
                fs[s][p] = V[lo]; ls[s][p] = V[hi];
                i64 c = 0, g = 0, e = 0, T = Tc;
                for (int t = lo; t <= hi; ++t) {
                    int u = V[t]; c += Pi_[u] * T + Po_[u] * O_[u]; T += O_[u];
                    if (t < hi) { u32 pk = sr[u * st + V[t + 1]]; g += i64(pk >> 10U); e += i64(pk & 1023U); }
                }
                sC[s][p] = c; sG[s][p] = g; sE[s][p] = e;
            }
            for (int t = lo; t <= hi; ++t) Tc += O_[A[t]];
        }
        if (ds < 2) return false;

        double bF = max(mA.F, mB.F), iqg = 1.0 / max(10.0, Q_sum + double(max(mA.G_int, mB.G_int)) * 1e-3);
        const double lams[7] = {1.0, 1.15, 1.5, 2.5, 6.0, 20.0, 100.0};
        std::vector<Ad2> dp(ns);
        std::vector<An2> par(ns);
        Vi ch(ns), cand(N + 2, 0);
        bool imp = false;
        for (double lam : lams) {
            double li = lam * inv_B;
            for (int p = 0; p < 2; ++p) { dp[0][p] = double(sG[0][p]) * 1e-3 * iqg - double(sE[0][p]) * 2e-6 - double(sC[0][p]) * li; par[0][p] = -1; }
            for (int s = 1; s < ns; ++s) {
                for (int p = 0; p < 2; ++p) {
                    double sw = double(sG[s][p]) * 1e-3 * iqg - double(sE[s][p]) * 2e-6 - double(sC[s][p]) * li;
                    double v0 = dp[s - 1][0] + ew(ls[s - 1][0], fs[s][p], iqg) + sw, v1 = dp[s - 1][1] + ew(ls[s - 1][1], fs[s][p], iqg) + sw;
                    par[s][p] = (v1 > v0); dp[s][p] = (v1 > v0) ? v1 : v0;
                }
            }
            int cp = (dp[ns - 1][1] > dp[ns - 1][0]);
            for (int s = ns - 1; s >= 0; --s) { ch[s] = cp; cp = par[s][cp]; }
            for (int s = 0; s < ns; ++s) { const Vi& V = *P[ch[s]]; for (int t = cuts[s] + 1; t <= cuts[s + 1]; ++t) cand[t] = V[t]; }
            EvalMetrics em = eval_ex(cand);
            if (em.cost <= data.B && em.F > bF + 1e-12 && verify_valid(cand)) { bF = em.F; opi = cand; om = em; imp = true; }
        }
        return imp;
    }

    // ==================== DLB + O(1) Lazy-Prefix Directed 3-Opt Polish ====================

    void polish(Vi& bpi, EvalMetrics& bm, double max_dl = TL) const {
        double dl = min(TL, max_dl);
        if (N <= 1 || mov.empty() || elap() >= dl) return;""",
        "m2a_xover_and_polish",
    )
    # Replace TL with dl inside polish body only
    p_start = src.index("void polish(Vi& bpi, EvalMetrics& bm, double max_dl = TL) const {")
    p_end = src.index("// ==================== Adaptive Sliding-Window Exact DP")
    polish_body = src[p_start:p_end]
    polish_body = polish_body.replace("elap() < TL", "elap() < dl").replace("elap() >= TL", "elap() >= dl")
    src = src[:p_start] + polish_body + src[p_end:]

    # 7. Update solve_impl to collect c_valids/b_divs and run normalized Mode 2
    src = must_replace(
        src,
        """    struct Seed { Vi pi; int vi = 0; EvalMetrics m; };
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

    // Adaptive Global Beam Search (W = N < 400 ? 192 : 96, safe_quota = 0) in dedicated scope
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
    }""",
        """    struct Seed { Vi pi; int vi = 0; EvalMetrics m; };
    std::vector<Seed> infs;
    std::vector<EliteSol> c_valids, b_divs;
    bool has_v = false, do_mb = ctx.use_mb;
    Vi bpi, lvp;
    EvalMetrics bm;

    auto reg = [&](Vi c, const EvalMetrics& m) {
        if (!has_v || m.F > bm.F) { has_v = true; bpi = std::move(c); bm = m; if (ctx.verify_valid(bpi)) lvp = bpi; }
    };

    for (int m = 0; m < 30 && ctx.elap() < TL; ++m) {
        Vi c = ctx.build_c(m, r);
        int vi = ctx.iv_viol(c); EvalMetrics em = ctx.eval_ex(c);
        if (vi == 0 && em.cost <= data.B) { if (do_mb) c_valids.push_back({c, em}); reg(std::move(c), em); }
        else infs.push_back({std::move(c), vi, em});
    }

    if (data.N > 12 && !ctx.mov.empty() && ctx.elap() < TL - 1.5) {
        auto bo = ctx.run_global_beam();
        for (const auto& e : bo.div_valids) reg(e.pi, e.m);
        b_divs = std::move(bo.div_valids);
        if (bo.has_near && (!has_v || bo.best_near_m.F > bm.F)) {
            double rbud = min(0.035, TL - ctx.elap());
            if (rbud > 0.005) {
                Vi wp = std::move(bo.best_near); EvalMetrics wm;
                if (ctx.repair_feas(wp, wm, r, rbud)) { if (do_mb) c_valids.push_back({wp, wm}); reg(std::move(wp), wm); }
            }
        }
    }""",
        "m2a_phase1",
    )
    src = must_replace(
        src,
        "if (ctx.repair_feas(wp, wm, r, min(0.05, rem))) reg(std::move(wp), wm);",
        "if (ctx.repair_feas(wp, wm, r, min(0.05, rem))) { if (do_mb) c_valids.push_back({wp, wm}); reg(std::move(wp), wm); }",
        "m2a_repair_cvalid",
    )
    src = must_replace(
        src,
        """            // Phase 2: Direct Single Uninterrupted Deep SA to 4.24s (No Short Tournament)
            if (ctx.elap() < 4.19) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
            }""",
        """            if (!do_mb) {
                if (ctx.elap() < 4.19) {
                    Vi cpi = bpi; EvalMetrics cm = bm;
                    ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
                }
            } else {
                int kb = ctx.is_r2b ? 3 : 2, min_d = max(6, data.N / 20);
                std::vector<EliteSol> st, el;
                st.push_back({bpi, bm});
                auto add_d = [&](const std::vector<EliteSol>& src_v) {
                    for (const auto& e : src_v) {
                        if (int(st.size()) >= kb) break;
                        bool ok = true;
                        for (const auto& s : st) if (ctx.edge_diff(s.pi, e.pi) < min_d) { ok = false; break; }
                        if (ok) st.push_back(e);
                    }
                };
                add_d(b_divs);
                if (int(st.size()) < kb && !c_valids.empty()) {
                    sort(c_valids.begin(), c_valids.end(), [](const EliteSol& a, const EliteSol& b) { return a.m.F > b.m.F; });
                    add_d(c_valids);
                }
                while (int(st.size()) < kb) st.push_back({bpi, bm});

                const double ts_a[3] = {0.42, 0.56, 0.30};
                double sa_e = 4.18, per = max(0.15, (sa_e - ctx.elap()) / double(kb));
                for (int k = 0; k < kb && ctx.elap() < sa_e; ++k) {
                    double be = min(sa_e, ctx.elap() + per);
                    Rng br(0x20262291CAFEBEEFULL ^ (u64(k + 1) * 0x9E3779B97F4A7C15ULL));
                    Vi cpi = st[k].pi, lp = cpi; EvalMetrics cm = st[k].m, lm = cm;
                    ctx.run_sa(cpi, cm, lp, lm, st[k].pi, st[k].m, br, be - 0.03, true, ts_a[k], 0.0045);
                    ctx.polish(lp, lm, be);
                    if (lm.cost <= data.B && ctx.verify_valid(lp)) { el.push_back({lp, lm}); if (lm.F > bm.F) { bm = lm; bpi = lp; lvp = lp; } }
                }

                if (el.size() >= 2U && ctx.elap() < TL - 0.15) {
                    Rng zr(0x517CC1B727220A95ULL);
                    std::vector<u64> z1(data.N + 1, 0), z2(data.N + 1, 0);
                    for (int i = 1; i <= data.N; ++i) { z1[i] = zr.next_u64(); z2[i] = zr.next_u64(); }
                    int ne = int(el.size());
                    EliteSol bc; bool hc = false;
                    auto try_x = [&](const EliteSol& a, const EliteSol& b) {
                        Vi ch; EvalMetrics cm;
                        if (ctx.cc_xover(a.pi, a.m, b.pi, b.m, z1.data(), z2.data(), ch, cm)) {
                            if (!hc || cm.F > bc.m.F) { bc = {ch, cm}; hc = true; }
                            if (cm.F > bm.F) { bm = cm; bpi = ch; lvp = ch; }
                        }
                    };
                    for (int i = 0; i < ne; ++i) for (int j = i + 1; j < ne; ++j) try_x(el[i], el[j]);
                    if (hc && ne >= 3) for (int k = 0; k < ne; ++k) try_x(bc, el[k]);
                }
            }""",
        "m2a_phase2",
    )
    return src


def apply_m2b(src: str) -> str:
    """Mũi 2b: Ultra-Short 3-Seed Sprint (3 x 0.08s = 0.24s) on clean v06 before Deep SA to 4.24s.
    Seeds: Best Beam (or bpi) + up to 2 valid solutions from build_c(30) with edge_dist > 0.15.
    Logs sprint winner to stderr (only when PROBE_LOG is defined)."""
    src = must_replace(
        src,
        "struct EvalMetrics { i64 cost = 0, G_int = 0, E_int = 0; double F = -1e100; };",
        "struct EvalMetrics { i64 cost = 0, G_int = 0, E_int = 0; double F = -1e100; };\nstruct EliteSol { Vi pi; EvalMetrics m; };",
        "m2b_elitesol",
    )
    src = must_replace(
        src,
        """    inline int dcrit(int k, const Vi& rem_R) const noexcept {
        int c = 0;
        for (int d = 1; d < k; ++d) c += rem_R[d];
        for (int d = k; d <= N; ++d) { c += rem_R[d]; if (c >= d - k + 1) return d; }
        return N;
    }""",
        """    inline int dcrit(int k, const Vi& rem_R) const noexcept {
        int c = 0;
        for (int d = 1; d < k; ++d) c += rem_R[d];
        for (int d = k; d <= N; ++d) { c += rem_R[d]; if (c >= d - k + 1) return d; }
        return N;
    }

    int edge_diff(const Vi& a, const Vi& b) const noexcept {
        Vi nxt(N + 1, 0);
        for (int k = 1; k < N; ++k) nxt[a[k]] = a[k + 1];
        int d = 0;
        for (int k = 1; k < N; ++k) if (nxt[b[k]] != b[k + 1]) ++d;
        return d;
    }""",
        "m2b_edge_diff",
    )
    src = must_replace(
        src,
        """    struct Seed { Vi pi; int vi = 0; EvalMetrics m; };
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
    }""",
        """    struct Seed { Vi pi; int vi = 0; EvalMetrics m; };
    std::vector<Seed> infs;
    std::vector<EliteSol> c_valids;
    bool has_v = false;
    Vi bpi, lvp;
    EvalMetrics bm;

    auto reg = [&](Vi c, const EvalMetrics& m) {
        if (!has_v || m.F > bm.F) { has_v = true; bpi = std::move(c); bm = m; if (ctx.verify_valid(bpi)) lvp = bpi; }
    };

    for (int m = 0; m < 30 && ctx.elap() < TL; ++m) {
        Vi c = ctx.build_c(m, r);
        int vi = ctx.iv_viol(c); EvalMetrics em = ctx.eval_ex(c);
        if (vi == 0 && em.cost <= data.B) { c_valids.push_back({c, em}); reg(std::move(c), em); }
        else infs.push_back({std::move(c), vi, em});
    }""",
        "m2b_collect",
    )
    src = must_replace(
        src,
        """            // Phase 2: Direct Single Uninterrupted Deep SA to 4.24s (No Short Tournament)
            if (ctx.elap() < 4.19) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
            }""",
        """            // Ultra-Short 3-Seed Sprint (3 x 0.08s = 0.24s): Best Beam + up to 2 build_c(30) valid seeds with edge_dist > 0.15
            if (!c_valids.empty() && ctx.elap() < 3.60) {
                std::vector<EliteSol> sp;
                sp.push_back({bpi, bm});
                sort(c_valids.begin(), c_valids.end(), [](const EliteSol& a, const EliteSol& b) { return a.m.F > b.m.F; });
                int min_ed = int(0.15 * double(max(1, data.N - 1)));
                for (const auto& cv : c_valids) {
                    if (sp.size() >= 3U) break;
                    bool far_ok = true;
                    for (const auto& s : sp) if (ctx.edge_diff(s.pi, cv.pi) <= min_ed) { far_ok = false; break; }
                    if (far_ok) sp.push_back(cv);
                }
                if (sp.size() >= 2U) {
                    int winner = 0;
                    double best_sp_F = bm.F;
                    for (int k = 0; k < int(sp.size()) && ctx.elap() < 3.90; ++k) {
                        double se = min(3.90, ctx.elap() + 0.08);
                        if (se <= ctx.elap() + 0.008) break;
                        Rng sr(0x20262291CAFEBEEFULL ^ (u64(k + 11) * 0x9E3779B97F4A7C15ULL));
                        Vi cpi = sp[k].pi, lp = cpi; EvalMetrics cm = sp[k].m, lm = cm;
                        ctx.run_sa(cpi, cm, lp, lm, sp[k].pi, sp[k].m, sr, se, true, 0.65, 0.015);
                        if (lm.cost <= data.B && lm.F > best_sp_F) {
                            best_sp_F = lm.F; winner = k;
                            if (lm.F > bm.F) { bm = lm; bpi = lp; if (ctx.verify_valid(bpi)) lvp = bpi; }
                        }
                    }
#ifdef PROBE_LOG
                    std::fprintf(stderr, "SPRINT n_seeds=%d winner=%d best_F=%.6f elap=%.3f\\n", int(sp.size()), winner, bm.F, ctx.elap());
#endif
                }
            }

            // Main Deep SA to 4.24s (~4.00s for the sprint winner)
            if (ctx.elap() < 4.19) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
            }""",
        "m2b_sprint",
    )
    return src


def apply_m3(src: str, ctrl_mode: bool = False) -> str:
    """Mũi 3: WDP K = 13 / 14 within 150ms cap on clean v06.
    If ctrl_mode=True, runs v06 SA+polish once, then clones exact post-polish tour and benchmarks
    WDP(12) vs WDP(13) vs WDP(14_s6) vs WDP(14_s5) on the EXACT same tour."""
    old_wdp = """    void wdp(Vi& bpi, EvalMetrics& bm, int req_K, double max_sec) const {
        double sw_end = min(TL, elap() + max_sec);
        if (N < 2 || mov.empty() || elap() >= sw_end) return;

        int K = min(N, min(12, req_K)), step = max(1, K / 3);
        if (N <= 12) step = 1;
        else if (req_K >= 12) {
            if (has_dag && avg_w < 0.35 * double(N)) { K = 12; step = 4; }
            else if (has_dag) { K = 12; step = 6; }
            else { K = (N >= 350) ? 11 : 12; step = K / 2; }
        }
        if (K < 2) return;

        Vi pi = bpi;
        EvalMetrics cur = eval_ex(pi);
        if (cur.cost > data.B) return;

        std::vector<i64> pT(N + 2, 0), mT(1 << K, 0);
        auto rebT = [&]() { i64 t = data.L0; for (int k = 1; k <= N; ++k) { pT[k] = t; t += O_[pi[k]]; } };
        rebT();

        int full = (1 << K) - 1;
        std::vector<double> dp((1 << K) * K, -1e100);
        std::vector<int8_t> par((1 << K) * K, -1);
        Vi pc(1 << K, 0);
        for (int m = 1; m <= full; ++m) pc[m] = pc[m >> 1] + (m & 1);
        const u32* sr = SR.data();
        const int last_p = N - K + 1;

        for (int pass = 0; pass < 2 && elap() < sw_end; ++pass) {
            bool any_imp = false;
            for (int p = 1; p <= last_p; ) {
                if (elap() >= sw_end) break;
                int nd[12], am[12] = {0}; bool af = true;
                for (int i = 0; i < K; ++i) { nd[i] = pi[p + i]; if (L[nd[i]] < Rb[nd[i]]) af = false; }
                if (!af) {
                    if (has_dag) for (int i = 0; i < K; ++i) for (int j = 0; j < K; ++j) if (i != j && anc[nd[i]].test(nd[j])) am[i] |= (1 << j);
                    i64 Tp = pT[p], cwc = 0, tt = Tp;
                    for (int i = 0; i < K; ++i) { int u = nd[i]; cwc += Pi_[u] * tt + Po_[u] * O_[u]; tt += O_[u]; }
                    i64 mwc = cwc + (data.B - cur.cost);
                    int pnd = pi[p - 1], nnd = pi[p + K];
                    double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);
                    double we[12][12], wp[12], wn[12];
                    for (int i = 0; i < K; ++i) {
                        wp[i] = pnd ? ew(pnd, nd[i], iqg) : 0.0;
                        wn[i] = nnd ? ew(nd[i], nnd, iqg) : 0.0;
                        for (int j = 0; j < K; ++j) we[i][j] = (i == j) ? 0.0 : ew(nd[i], nd[j], iqg);
                    }
                    mT[0] = Tp;
                    for (int m = 1; m <= full; ++m) { int b = __builtin_ctz(unsigned(m)); mT[m] = mT[m ^ (1 << b)] + O_[nd[b]]; }

                    auto solve_l = [&](double mult, int ord[12], i64& nwc) -> bool {
                        if (elap() >= sw_end) return false;
                        double lam = mult * inv_B;
                        fill(dp.begin(), dp.end(), -1e100);
                        for (int i = 0; i < K; ++i) {
                            int u = nd[i];
                            if (am[i] == 0 && L[u] <= p && p <= Rb[u]) { dp[(1 << i) * K + i] = wp[i] - double(Pi_[u] * Tp + Po_[u] * O_[u]) * lam; par[(1 << i) * K + i] = -1; }
                        }
                        for (int m = 1; m < full; ++m) {
                            int bm_ = m * K; bool rch = false;
                            for (int l = 0; l < K; ++l) if (dp[bm_ + l] > -1e90) { rch = true; break; }
                            if (!rch) continue;
                            int pn = p + pc[m]; i64 Tn = mT[m];
                            for (int rem = full ^ m; rem;) {
                                int nx = __builtin_ctz(unsigned(rem)); rem ^= (1 << nx);
                                int u = nd[nx];
                                if ((am[nx] & m) != am[nx] || pn < L[u] || pn > Rb[u]) continue;
                                double cv = double(Pi_[u] * Tn + Po_[u] * O_[u]) * lam, bv = -1e100;
                                int8_t bl = -1;
                                for (int mm = m; mm;) {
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
                        for (int i = K - 1, cm = full, cl = bl; i >= 0; --i) { ord[i] = nd[cl]; int pl = par[cm * K + cl]; cm ^= (1 << cl); cl = pl; }
                        nwc = 0; i64 t2 = Tp;
                        for (int i = 0; i < K; ++i) { nwc += Pi_[ord[i]] * t2 + Po_[ord[i]] * O_[ord[i]]; t2 += O_[ord[i]]; }
                        return true;
                    };

                    auto ev_o = [&](const int ord[12], i64 nwc, i64& nc, i64& nG, i64& nE) noexcept {
                        i64 og = 0, oe = 0, ng = 0, ne = 0;
                        auto ae = [&](int u, int v, i64& g, i64& e) noexcept { u32 pk = sr[u * st + v]; g += i64(pk >> 10U); e += i64(pk & 1023U); };
                        ae(pnd, nd[0], og, oe); ae(pnd, ord[0], ng, ne);
                        for (int i = 0; i + 1 < K; ++i) { ae(nd[i], nd[i + 1], og, oe); ae(ord[i], ord[i + 1], ng, ne); }
                        ae(nd[K - 1], nnd, og, oe); ae(ord[K - 1], nnd, ng, ne);
                        nc = cur.cost + (nwc - cwc); nG = cur.G_int + (ng - og); nE = cur.E_int + (ne - oe);
                        return calc_F(nc, nG, nE);
                    };

                    auto cmt = [&](const int ord[12], i64 nwc) {
                        i64 nc = 0, nG = 0, nE = 0;
                        double nF = ev_o(ord, nwc, nc, nG, nE);
                        if (nc <= data.B && nF > cur.F + 1e-12) {
                            for (int i = 0; i < K; ++i) pi[p + i] = ord[i];
                            cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nF;
                            rebT(); any_imp = true;
                        }
                    };

                    int ord[12], bord[12]; i64 nwc = 0, bnwc = 0;"""

    new_wdp = """    struct WdpStats { int wins = 0, imps = 0, K_used = 0, step_used = 0; double ms = 0.0; };

    void wdp(Vi& bpi, EvalMetrics& bm, int req_K, double max_sec, int force_step = 0, WdpStats* ws = nullptr, bool ignore_tl = false) const {
        double t_st = elap();
        double sw_end = ignore_tl ? (t_st + max_sec) : min(TL, t_st + max_sec);
        if (N < 2 || mov.empty() || t_st >= sw_end) return;

        int K = min(N, min(14, req_K)), step = max(1, K / 3);
        if (N <= 12) step = 1;
        else if (force_step > 0) {
            K = min(N, min(14, req_K));
            step = force_step;
        } else if (req_K >= 13) {
            if (req_K >= 14 && has_dag && avg_w < 0.25 * double(N)) { K = min(N, 14); step = 5; }
            else if (has_dag && avg_w < 0.35 * double(N)) { K = min(N, 13); step = 5; }
            else if (has_dag) { K = min(N, 13); step = 6; }
            else { K = (N >= 350) ? 12 : min(N, 13); step = 6; }
        } else if (req_K == 12) {
            if (has_dag && avg_w < 0.35 * double(N)) { K = 12; step = 4; }
            else if (has_dag) { K = 12; step = 6; }
            else { K = (N >= 350) ? 11 : 12; step = K / 2; }
        }
        if (K < 2) return;
        if (ws) { ws->K_used = K; ws->step_used = step; }

        Vi pi = bpi;
        EvalMetrics cur = eval_ex(pi);
        if (cur.cost > data.B) return;

        std::vector<i64> pT(N + 2, 0), mT(1 << K, 0);
        auto rebT = [&]() { i64 t = data.L0; for (int k = 1; k <= N; ++k) { pT[k] = t; t += O_[pi[k]]; } };
        rebT();

        int full = (1 << K) - 1;
        std::vector<double> dp((1 << K) * K, -1e100);
        std::vector<int8_t> par((1 << K) * K, -1);
        Vi pc(1 << K, 0);
        for (int m = 1; m <= full; ++m) pc[m] = pc[m >> 1] + (m & 1);
        const u32* sr = SR.data();
        const int last_p = N - K + 1;

        for (int pass = 0; pass < 2 && elap() < sw_end; ++pass) {
            bool any_imp = false;
            for (int p = 1; p <= last_p; ) {
                if (elap() >= sw_end) break;
                if (ws) ++ws->wins;
                int nd[14], am[14] = {0}; bool af = true;
                for (int i = 0; i < K; ++i) { nd[i] = pi[p + i]; if (L[nd[i]] < Rb[nd[i]]) af = false; }
                if (!af) {
                    if (has_dag) for (int i = 0; i < K; ++i) for (int j = 0; j < K; ++j) if (i != j && anc[nd[i]].test(nd[j])) am[i] |= (1 << j);
                    i64 Tp = pT[p], cwc = 0, tt = Tp;
                    for (int i = 0; i < K; ++i) { int u = nd[i]; cwc += Pi_[u] * tt + Po_[u] * O_[u]; tt += O_[u]; }
                    i64 mwc = cwc + (data.B - cur.cost);
                    int pnd = pi[p - 1], nnd = pi[p + K];
                    double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);
                    double we[14][14], wp[14], wn[14];
                    for (int i = 0; i < K; ++i) {
                        wp[i] = pnd ? ew(pnd, nd[i], iqg) : 0.0;
                        wn[i] = nnd ? ew(nd[i], nnd, iqg) : 0.0;
                        for (int j = 0; j < K; ++j) we[i][j] = (i == j) ? 0.0 : ew(nd[i], nd[j], iqg);
                    }
                    mT[0] = Tp;
                    for (int m = 1; m <= full; ++m) { int b = __builtin_ctz(unsigned(m)); mT[m] = mT[m ^ (1 << b)] + O_[nd[b]]; }

                    auto solve_l = [&](double mult, int ord[14], i64& nwc) -> bool {
                        if (elap() >= sw_end) return false;
                        double lam = mult * inv_B;
                        fill(dp.begin(), dp.end(), -1e100);
                        for (int i = 0; i < K; ++i) {
                            int u = nd[i];
                            if (am[i] == 0 && L[u] <= p && p <= Rb[u]) { dp[(1 << i) * K + i] = wp[i] - double(Pi_[u] * Tp + Po_[u] * O_[u]) * lam; par[(1 << i) * K + i] = -1; }
                        }
                        for (int m = 1; m < full; ++m) {
                            if ((m & 1023) == 0 && elap() >= sw_end) return false;
                            int bm_ = m * K; bool rch = false;
                            for (int l = 0; l < K; ++l) if (dp[bm_ + l] > -1e90) { rch = true; break; }
                            if (!rch) continue;
                            int pn = p + pc[m]; i64 Tn = mT[m];
                            for (int rem = full ^ m; rem;) {
                                int nx = __builtin_ctz(unsigned(rem)); rem ^= (1 << nx);
                                int u = nd[nx];
                                if ((am[nx] & m) != am[nx] || pn < L[u] || pn > Rb[u]) continue;
                                double cv = double(Pi_[u] * Tn + Po_[u] * O_[u]) * lam, bv = -1e100;
                                int8_t bl = -1;
                                for (int mm = m; mm;) {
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
                        for (int i = K - 1, cm = full, cl = bl; i >= 0; --i) { ord[i] = nd[cl]; int pl = par[cm * K + cl]; cm ^= (1 << cl); cl = pl; }
                        nwc = 0; i64 t2 = Tp;
                        for (int i = 0; i < K; ++i) { nwc += Pi_[ord[i]] * t2 + Po_[ord[i]] * O_[ord[i]]; t2 += O_[ord[i]]; }
                        return true;
                    };

                    auto ev_o = [&](const int ord[14], i64 nwc, i64& nc, i64& nG, i64& nE) noexcept {
                        i64 og = 0, oe = 0, ng = 0, ne = 0;
                        auto ae = [&](int u, int v, i64& g, i64& e) noexcept { u32 pk = sr[u * st + v]; g += i64(pk >> 10U); e += i64(pk & 1023U); };
                        ae(pnd, nd[0], og, oe); ae(pnd, ord[0], ng, ne);
                        for (int i = 0; i + 1 < K; ++i) { ae(nd[i], nd[i + 1], og, oe); ae(ord[i], ord[i + 1], ng, ne); }
                        ae(nd[K - 1], nnd, og, oe); ae(ord[K - 1], nnd, ng, ne);
                        nc = cur.cost + (nwc - cwc); nG = cur.G_int + (ng - og); nE = cur.E_int + (ne - oe);
                        return calc_F(nc, nG, nE);
                    };

                    auto cmt = [&](const int ord[14], i64 nwc) {
                        i64 nc = 0, nG = 0, nE = 0;
                        double nF = ev_o(ord, nwc, nc, nG, nE);
                        if (nc <= data.B && nF > cur.F + 1e-12) {
                            for (int i = 0; i < K; ++i) pi[p + i] = ord[i];
                            cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nF;
                            rebT(); any_imp = true;
                            if (ws) ++ws->imps;
                        }
                    };

                    int ord[14], bord[14]; i64 nwc = 0, bnwc = 0;"""

    src = must_replace(src, old_wdp, new_wdp, "m3_wdp_body")
    src = must_replace(
        src,
        """        EvalMetrics ex = eval_ex(pi);
        if (ex.cost <= data.B && ex.F > bm.F) { bm = ex; bpi = pi; }
    }""",
        """        EvalMetrics ex = eval_ex(pi);
        if (ex.cost <= data.B && ex.F > bm.F) { bm = ex; bpi = pi; }
        if (ws) ws->ms = (elap() - t_st) * 1000.0;
    }""",
        "m3_wdp_end",
    )

    if ctrl_mode:
        src = must_replace(
            src,
            """            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 12, 0.15);
            ctx.polish(bpi, bm);""",
            """            ctx.polish(bpi, bm);
            {
                auto run_cfg = [&](const char* tag, int rK, int fstep) {
                    Vi tp = bpi; EvalMetrics tm = bm; Ctx::WdpStats ws{};
                    ctx.wdp(tp, tm, rK, 0.15, fstep, &ws, true);
                    double dpts = (tm.F - bm.F) * 10.0;
                    bool ok = ctx.verify_valid(tp);
                    std::fprintf(stderr, "WDP_CTRL %s K=%d step=%d dpts=%+.6f ms=%.1f wins=%d imps=%d ok=%d\\n",
                                 tag, ws.K_used, ws.step_used, dpts, ws.ms, ws.wins, ws.imps, int(ok));
                };
                std::fprintf(stderr, "WDP_BASE N=%d has_dag=%d awf=%.3f base_pts=%.6f\\n",
                             data.N, int(ctx.has_dag), ctx.avg_w / double(data.N), bm.F * 10.0);
                run_cfg("WDP12_v06", 12, 0);
                run_cfg("WDP13_s5", 13, 5);
                run_cfg("WDP13_s6", 13, 6);
                run_cfg("WDP14_s5", 14, 5);
                run_cfg("WDP14_s6", 14, 6);
                run_cfg("WDP14_adp", 14, 0);
            }
            ctx.wdp(bpi, bm, 12, 0.15);
            ctx.polish(bpi, bm);""",
            "m3_ctrl_hook",
        )
    else:
        src = must_replace(
            src,
            """            ctx.wdp(bpi, bm, 12, 0.15);
            ctx.polish(bpi, bm);
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);

            // Natural-Remainder Tail Reheat (only if > 0.12s CPU remains)
            if (TL - ctx.elap() > 0.12) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.06, true, 0.16, 0.003);
                ctx.polish(bpi, bm);
                double re = TL - ctx.elap();
                if (re > 0.03) ctx.wdp(bpi, bm, 12, min(0.10, re));
            }""",
            """            ctx.wdp(bpi, bm, 14, 0.15);
            ctx.polish(bpi, bm);
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);

            // Natural-Remainder Tail Reheat (only if > 0.12s CPU remains)
            if (TL - ctx.elap() > 0.12) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.06, true, 0.16, 0.003);
                ctx.polish(bpi, bm);
                double re = TL - ctx.elap();
                if (re > 0.03) ctx.wdp(bpi, bm, 14, min(0.10, re));
            }""",
            "m3_e2e_hook",
        )
    return src


def write_and_compile(name: str, hpp_text: str, extra_flags=None):
    hpp_path = ANALYSIS / f"{name}_solver.hpp"
    cpp_path = ANALYSIS / f"{name}_driver.cpp"
    exe_path = ANALYSIS / f"{name}.exe"
    hpp_path.write_text(hpp_text, encoding="utf-8", newline="\n")
    cpp_path.write_text(
        f'#include <vector>\n#include "input.hpp"\n#include "output.hpp"\n#include "{hpp_path.name}"\n'
        "int main() {\n"
        "    const ProblemData data = read_input();\n"
        "    const std::vector<int> order = solve(data);\n"
        "    write_output(order);\n"
        "    return 0;\n"
        "}\n",
        encoding="utf-8",
        newline="\n",
    )
    cmd = ["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", f"-I{ROOT / 'src'}", f"-I{ANALYSIS}"]
    if extra_flags:
        cmd.extend(extra_flags)
    cmd.extend([str(cpp_path), "-o", str(exe_path)])
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        sys.stderr.write(f"[FAIL] {name}:\n{res.stderr}\n")
        sys.exit(1)
    warn = res.stderr.strip()
    print(f"[OK] Built {exe_path.name}" + (f" (WARN: {warn})" if warn else " (0 warnings)"))


def main():
    base = V06_HPP.read_text(encoding="utf-8")

    # 0. Reference v06 compiled directly from submit/solution.cpp
    ref_exe = ANALYSIS / "v09_ref_v06.exe"
    res = subprocess.run(
        ["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", str(V06_BUN), "-o", str(ref_exe)],
        capture_output=True,
        text=True,
    )
    if res.returncode != 0:
        sys.stderr.write(f"[FAIL] v09_ref_v06:\n{res.stderr}\n")
        sys.exit(1)
    print(f"[OK] Built {ref_exe.name} from submit/solution.cpp" + (f" (WARN: {res.stderr.strip()})" if res.stderr.strip() else " (0 warnings)"))

    # 1. M1
    write_and_compile("v09_m1", apply_m1(base))
    # 2a. M2a
    write_and_compile("v09_m2a", apply_m2a(base))
    # 2b. M2b
    write_and_compile("v09_m2b", apply_m2b(base), extra_flags=["-DPROBE_LOG"])
    # 3. M3 ctrl & e2e
    write_and_compile("v09_m3_ctrl", apply_m3(base, ctrl_mode=True))
    write_and_compile("v09_m3_e2e", apply_m3(base, ctrl_mode=False))


if __name__ == "__main__":
    main()
