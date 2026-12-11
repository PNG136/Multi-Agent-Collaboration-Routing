// Quick validation of phase-transition temperature span (T0/T1 ~ 100x-200x)
// + Lazy-Prefix O(1) SA + Double-Candidate 3-Opt + Biased Cand + SmithDisp + 3-Opt/DLB Polish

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

static double now_sec() {
    using clk = std::chrono::steady_clock;
    static const auto t0 = clk::now();
    return std::chrono::duration<double>(clk::now() - t0).count();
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

static Vi read_sol_file(const std::string& path, int N) {
    std::ifstream in(path);
    Vi pi(N + 2, 0);
    for (int k = 1; k <= N; ++k) in >> pi[k];
    return pi;
}

static double calc_points(const ProblemData& d, const EvalMetrics& m, double Q_sum) {
    double U = Q_sum + 100.0 * double(d.N - 1);
    double G = double(m.G_int) * 1e-3, E = double(m.E_int) * 1e-3;
    return 100.0 * ((Q_sum + G) / U) * std::exp(-double(m.cost) / double(d.B)) * std::exp(-0.002 * E);
}

static bool check_3opt_feas_fast(const Ctx& ctx, const Vi& pi, int i, int j, int k) noexcept {
    int L1 = j - i, L2 = k - j;
    const int *Lp = ctx.L.data(), *Rp = ctx.Rb.data();
    for (int t = i + 1; t <= j; ++t) if (t + L2 > Rp[pi[t]]) return false;
    for (int t = j + 1; t <= k; ++t) if (t - L1 < Lp[pi[t]]) return false;
    if (ctx.has_dag) {
        if (L1 <= L2) {
            Bs DB; for (int t = i + 1; t <= j; ++t) DB |= ctx.desc[pi[t]];
            for (int t = j + 1; t <= k; ++t) if (DB.test(pi[t])) return false;
        } else {
            Bs AB; for (int t = j + 1; t <= k; ++t) AB |= ctx.anc[pi[t]];
            for (int t = i + 1; t <= j; ++t) if (AB.test(pi[t])) return false;
        }
    }
    return true;
}

static bool check_swp_feas_fast(const Ctx& ctx, const Vi& pi, int a, int b) noexcept {
    int u = pi[a], v = pi[b];
    if (a < ctx.L[v] || a > ctx.Rb[v] || b < ctx.L[u] || b > ctx.Rb[u]) return false;
    if (!ctx.has_dag) return true;
    const auto& du = ctx.desc[u];
    if (du.test(v)) return false;
    const auto& av = ctx.anc[v];
    for (int t = a + 1; t < b; ++t) { int w = pi[t]; if (du.test(w) || av.test(w)) return false; }
    return true;
}

static void run_sa_band(const Ctx& ctx, Vi& pi, EvalMetrics& cur, Vi& bpi, EvalMetrics& bm,
                        Rng& r, double dur, double T0_dmed, double T1_dmed, double& out_last30_acc) {
    int N = ctx.N;
    Vi pos(N + 1, 0);
    std::vector<i64> prefO(N + 1, 0), prefP(N + 1, 0);
    auto rebuild_all = [&]() {
        for (int k = 1; k <= N; ++k) { int w = pi[k]; pos[w] = k; prefO[k] = prefO[k - 1] + ctx.O_[w]; prefP[k] = prefP[k - 1] + ctx.Pi_[w]; }
    };
    auto rebuild_range = [&](int lo, int hi) {
        for (int k = lo; k <= hi; ++k) { int w = pi[k]; pos[w] = k; prefO[k] = prefO[k - 1] + ctx.O_[w]; prefP[k] = prefP[k - 1] + ctx.Pi_[w]; }
    };
    rebuild_all();

    i64 B = ctx.data.B;
    bool uo = (ctx.rho_B >= 0.65 || cur.cost > (B * 88) / 100);
    double eps0 = uo ? ((ctx.rho_B > 0.92) ? 0.040 : 0.025) : 0.0;
    i64 cap0 = uo ? (B + i64(double(B) * eps0)) : B;

    double dmed = 0.0;
    ctx.calib_T(pi, pos, cur, cap0, r, 1.0, dmed);
    double qg = max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
    double base_d = max(dmed, max(10.0 / qg, 0.0003));
    double T0 = T0_dmed * base_d;
    double T1 = max(T1_dmed * base_d, 0.25 / qg);
    if (T1 >= T0 * 0.5) T1 = T0 * 0.05;
    double trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;

    double lam_B = clamp(max(2.0, 4.0 * (dmed / 0.005)), 2.0, 40.0), eps = eps0, mu_B = uo ? (0.5 * T) : 0.0;
    i64 ccap = cap0; bool tight = !uo;
    auto cpen = [&](i64 c) noexcept { return (!uo || c <= B) ? 0.0 : (lam_B * double(c - B) * ctx.inv_B + mu_B); };

    double c_pen = cpen(cur.cost), c_eff = cur.F - c_pen;
    double c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3), iqg = 1.0 / c_qg;
    double tw = ctx.weak_tau(pi, iqg);
    int nm = int(ctx.mov.size());
    const u32* sr = ctx.SR.data();
    const int strd = ctx.st;

    auto pick_cand = [&](const Vi& cl) noexcept -> int {
        u32 sz = u32(cl.size());
        if (sz <= 2) return cl[r.u(sz)];
        if (r.u(2) == 0) { double x = r.dbl(); return cl[min<u32>(sz - 1, u32(x * x * double(sz)))]; }
        return cl[r.u(sz)];
    };

    double t_start = now_sec(), pr = 0.0;
    u64 it = 0, l30_eval = 0, l30_acc = 0; u32 wa = 0, wf = 0;

    while (true) {
        if ((it & 2047ULL) == 0ULL) {
            double ns = now_sec() - t_start;
            if (ns >= dur) break;
            pr = min(1.0, ns / dur);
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
                        if (cur.cost > B && bm.F > -1e90 && bm.cost <= B) {
                            pi = bpi; cur = bm; rebuild_all();
                            c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg; tw = ctx.weak_tau(pi, iqg);
                        }
                    }
                }
                c_pen = cpen(cur.cost); c_eff = cur.F - c_pen;
            }
        }
        ++it;
        int mtype = 0, mi = 0, mj = 0, mk = 0;
        u32 op = r.u(100);
        if (op < 22) {
            int i = r.rng(1, N - 2);
            const auto& co = ctx.cand_out[pi[i]];
            if (!co.empty()) {
                int j = pos[pick_cand(co)] - 1;
                if (j > i && j < N) {
                    int k = -1;
                    if (r.u(2) == 0) { const auto& ci = ctx.cand_in[pi[i + 1]]; if (!ci.empty()) k = pos[pick_cand(ci)]; }
                    else { const auto& co2 = ctx.cand_out[pi[j]]; if (!co2.empty()) k = pos[pick_cand(co2)] - 1; }
                    if (k > j && k <= N) { mtype = 1; mi = i; mj = j; mk = k; }
                }
            }
        } else if (op < 52) {
            int u = r.rng(1, N); bool od = (r.u(2) == 0);
            const auto& cl = od ? ctx.cand_out[u] : ctx.cand_in[u];
            if (!cl.empty()) {
                int v = pick_cand(cl), a = pos[u], p = pos[v]; u32 sub = r.u(100);
                if (ctx.L[u] < ctx.Rb[u]) {
                    if (sub < 55) {
                        int b = od ? ((a < p) ? (p - 1) : p) : ((a < p) ? p : (p + 1));
                        if (b != a && b >= 1 && b <= N) { mtype = 1; if (a < b) { mi = a - 1; mj = a; mk = b; } else { mi = b - 1; mj = a - 1; mk = a; } }
                    } else if (sub < 80 && N >= 4) {
                        int Lb = r.rng(2, min(4, N - 1)), bs = od ? (a - Lb + 1) : a, be = bs + Lb - 1;
                        if (bs >= 1 && be <= N && (p < bs || p > be)) {
                            int b = od ? ((be < p) ? (p - Lb) : p) : ((be < p) ? (p - Lb + 1) : (p + 1));
                            if (b != bs && b >= 1 && b + Lb - 1 <= N) { mtype = 1; if (bs < b) { mi = bs - 1; mj = be; mk = b + Lb - 1; } else { mi = b - 1; mj = bs - 1; mk = be; } }
                        }
                    } else if (N >= 3) {
                        int tp = od ? (p - 1) : (p + 1);
                        if (tp >= 1 && tp <= N && a != tp && a != p) { mtype = 2; mi = min(a, tp); mj = max(a, tp); }
                    }
                }
            }
        } else if (op < 64) {
            int k = r.rng(1, N - 1); mtype = 1; mi = k - 1; mj = k; mk = k + 1;
        } else if (op < 76) {
            int u = ctx.mov[r.u(u32(nm))], a = pos[u], lo = ctx.L[u], hi = ctx.Rb[u];
            if (it & 1ULL) { lo = max(lo, a - 24); hi = min(hi, a + 24); }
            if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; mtype = 1; if (a < b) { mi = a - 1; mj = a; mk = b; } else { mi = b - 1; mj = a - 1; mk = a; } }
        } else if (op < 88) {
            int a = 1, Lb = 1; ctx.find_chain(pi, r.rng(1, N), tw, iqg, min(N / 2, N - 1), a, Lb);
            if (Lb >= 2 && Lb < N) {
                int b = a;
                if (r.u(2) == 0) {
                    bool ue = (r.u(2) == 0); const auto& cl = ue ? ctx.cand_out[pi[a + Lb - 1]] : ctx.cand_in[pi[a]];
                    if (!cl.empty()) { int p = pos[pick_cand(cl)]; if (p < a || p > a + Lb - 1) b = ue ? ((a + Lb - 1 < p) ? (p - Lb) : p) : ((a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1)); }
                }
                if (b == a || b < 1 || b + Lb - 1 > N) { int lo = max(1, a - 48), hi = min(N - Lb + 1, a + 48); if (lo < hi) { b = r.rng(lo, hi - 1); if (b >= a) ++b; } }
                if (b != a && b >= 1 && b + Lb - 1 <= N) { mtype = 1; if (a < b) { mi = a - 1; mj = a + Lb - 1; mk = b + Lb - 1; } else { mi = b - 1; mj = a - 1; mk = a + Lb - 1; } }
            }
        } else {
            int u = ctx.mov[r.u(u32(nm))], a = pos[u], lo = ctx.L[u], hi = ctx.Rb[u];
            if (lo < hi) {
                if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                int b = r.rng(lo, hi - 1); if (b >= a) ++b; mtype = 2; mi = min(a, b); mj = max(a, b);
            }
        }
        if (mtype == 0) continue;

        i64 dC = 0, dG = 0, dE = 0;
        if (mtype == 1) {
            i64 OX = prefO[mj] - prefO[mi], PX = prefP[mj] - prefP[mi];
            i64 OY = prefO[mk] - prefO[mj], PY = prefP[mk] - prefP[mj];
            dC = OY * PX - OX * PY;
            if (cur.cost + dC > ccap) continue;
            sr_diff3(sr, strd, pi[mi], pi[mj + 1], pi[mk], pi[mi + 1], pi[mj], pi[mk + 1],
                     pi[mi], pi[mi + 1], pi[mj], pi[mj + 1], pi[mk], pi[mk + 1], dG, dE);
        } else {
            int a = mi, b = mj, u = pi[a], v = pi[b];
            if (a < ctx.L[v] || a > ctx.Rb[v] || b < ctx.L[u] || b > ctx.Rb[u]) continue;
            if (b == a + 1) {
                dC = ctx.O_[v] * ctx.Pi_[u] - ctx.O_[u] * ctx.Pi_[v];
                if (cur.cost + dC > ccap) continue;
                sr_diff3(sr, strd, pi[a - 1], v, v, u, u, pi[b + 1], pi[a - 1], u, u, v, v, pi[b + 1], dG, dE);
            } else {
                i64 mO = prefO[b - 1] - prefO[a], mP = prefP[b - 1] - prefP[a];
                dC = (ctx.O_[v] - ctx.O_[u]) * mP + mO * (ctx.Pi_[u] - ctx.Pi_[v]) + (ctx.O_[v] * ctx.Pi_[u] - ctx.O_[u] * ctx.Pi_[v]);
                if (cur.cost + dC > ccap) continue;
                u32 x1 = sr[pi[a - 1] * strd + v], x2 = sr[v * strd + pi[a + 1]], x3 = sr[pi[b - 1] * strd + u], x4 = sr[u * strd + pi[b + 1]];
                u32 y1 = sr[pi[a - 1] * strd + u], y2 = sr[u * strd + pi[a + 1]], y3 = sr[pi[b - 1] * strd + v], y4 = sr[v * strd + pi[b + 1]];
                dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
                dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
            }
        }

        i64 nc = cur.cost + dC;
        double dG_d = double(dG) * 1e-3, np = cpen(nc);
        if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * ctx.inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) {
            if (pr >= 0.70) ++l30_eval;
            continue;
        }
        i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
        double nr = ctx.calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
        if (pr >= 0.70 && dF < -1e-12) ++l30_eval;
        if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;
        bool feas = (mtype == 1) ? check_3opt_feas_fast(ctx, pi, mi, mj, mk) : check_swp_feas_fast(ctx, pi, mi, mj);
        if (!feas) continue;
        if (pr >= 0.70 && dF < -1e-12) ++l30_acc;

        if (mtype == 1) { std::rotate(pi.begin() + mi + 1, pi.begin() + mj + 1, pi.begin() + mk + 1); rebuild_range(mi + 1, mk); }
        else { std::swap(pi[mi], pi[mj]); rebuild_range(mi, mj); }
        cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nr;
        c_pen = np; c_eff = ne; c_qg = max(1e-12, ctx.Q_sum + double(nG) * 1e-3); iqg = 1.0 / c_qg;
        if (uo) { ++wa; if (nc <= B) ++wf; }
        if (nc <= B && nr > bm.F + 1e-13) {
            EvalMetrics ex = ctx.eval_ex(pi);
            if (ex.cost <= B && ex.F > bm.F) { bm = ex; bpi = pi; }
            cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
        }
    }
    out_last30_acc = 100.0 * double(l30_acc) / max<u64>(1, l30_eval);
}

int main() {
    struct Case { std::string name; std::string in_path; std::string sol_path; };
    std::vector<Case> cases = {
        {"test_05_gain_n500",      "tests/generated/test_05_gain_n500.in",        "scripts/analysis/v04_sol_test_05_gain_n500.txt"},
        {"test_10_tight_n500",     "tests/generated/test_10_tight_budget_n500.in","scripts/analysis/v04_sol_test_10_tight_budget_n500.txt"},
        {"test_15_risk_n500",      "tests/generated/test_15_risk_n500.in",        "scripts/analysis/v04_sol_test_15_risk_n500.txt"},
        {"test_20_dense_dag_n500", "tests/generated/test_20_dense_dag_n500.in",   "scripts/analysis/v04_sol_test_20_dense_dag_n500.txt"},
        {"test_24_mixed_n465",     "tests/generated/test_24_mixed_n465.in",       "scripts/analysis/v04_sol_test_24_mixed_n465.txt"},
    };
    double s_v04 = 0, s_band1 = 0, s_band2 = 0;
    for (const auto& tc : cases) {
        ProblemData d = read_from_file(tc.in_path);
        Ctx ctx(d); ctx.preprocess();
        Vi base_pi = read_sol_file(tc.sol_path, d.N);
        double p0 = calc_points(d, ctx.eval_ex(base_pi), ctx.Q_sum);
        s_v04 += p0;

        Rng r0(0x20262291CAFEBEEFULL);
        Vi s0; EvalMetrics m0; bool hv = false;
        for (int m = 0; m < 30; ++m) {
            Vi c = ctx.build_c(m, r0);
            if (ctx.iv_viol(c) == 0) { EvalMetrics em = ctx.eval_ex(c); if (em.cost <= d.B && (!hv || em.F > m0.F)) { hv = true; s0 = c; m0 = em; } }
        }
        { Vi c = s0, b = s0; EvalMetrics cm = m0, bm = m0; double a = 0; Rng rw(0xAAAA1111ULL); run_sa_band(ctx, c, cm, b, bm, rw, 0.25, 1.0, 0.02, a); s0 = b; m0 = bm; ctx.rebuild_candidates(double(m0.G_int) * 1e-3); }

        // Band 1: T0 = 0.45*dmed -> T1 = 0.004*dmed (~112x span) + Polish
        Vi p1 = s0, b1 = s0; EvalMetrics m1 = m0, bm1 = m0; double acc1 = 0; Rng r1(0x1111111122222222ULL);
        run_sa_band(ctx, p1, m1, b1, bm1, r1, 3.8, 0.45, 0.004, acc1);
        double pts1 = calc_points(d, bm1, ctx.Q_sum);

        // Band 2: T0 = 0.35*dmed -> T1 = 0.008*dmed (~44x span — super focused phase transition!)
        Vi p2 = s0, b2 = s0; EvalMetrics m2 = m0, bm2 = m0; double acc2 = 0; Rng r2(0x1111111122222222ULL);
        run_sa_band(ctx, p2, m2, b2, bm2, r2, 3.8, 0.35, 0.008, acc2);
        double pts2 = calc_points(d, bm2, ctx.Q_sum);

        s_band1 += pts1; s_band2 += pts2;
        std::printf("  %-22s | v04=%7.4f | Band1(0.45->.004)=%7.4f (%+.4f, L30=%4.2f%%) | Band2(0.35->.008)=%7.4f (%+.4f, L30=%4.2f%%)\n",
                    tc.name.c_str(), p0, pts1, pts1 - p0, acc1, pts2, pts2 - p0, acc2);
    }
    std::printf("  TOTAL (5 tests)        | v04=%8.4f | Band1=%8.4f (%+.4f) | Band2=%8.4f (%+.4f)\n",
                s_v04, s_band1, s_band1 - s_v04, s_band2, s_band2 - s_v04);
    return 0;
}
