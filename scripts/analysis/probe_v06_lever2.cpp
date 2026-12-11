// Standalone Prototype Probe for v06 Lever 2: Mid-SA Tour-Aware Candidate Rebuild
// Controlled A/B comparison on exact v05 SA pipeline (4.65s CPU budget):
//   mode 0 (B0): Exact v05 baseline (Hungarian #2 after tournament, static candidates in Deep SA)
//   mode 1 (R_rho): Mid-SA rebuild at t=2.0s with G_ref=best_G & rho_eff=max(rho_B, best_cost/B)
//   mode 2 (R_tour): Mid-SA rebuild at t=2.0s with G_ref=best_G, rho_eff & tour-aware D_blend=0.5*D_meet+0.5*D_tour
// Also measures rebuild ms, % candidate churn, Edge Recall, Peak RAM, and polish touch(a,b) effect.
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

#ifdef _WIN32
#include <psapi.h>
#endif

using namespace solver_detail;

static double calc_points(const ProblemData& data, const EvalMetrics& m) {
    double Q = 0.0;
    for (int i = 1; i <= data.N; ++i) Q += data.Q[i];
    double U = Q + 100.0 * double(data.N - 1);
    double qf = (U > 0.0) ? ((Q + double(m.G_int) * 1e-3) / U) : 1.0;
    return 100.0 * qf * std::exp(-double(m.cost) / double(data.B)) * std::exp(-0.002 * double(m.E_int) * 1e-3);
}

static double peak_mem_mb() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS pmc;
    if (GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof(pmc))) {
        return double(pmc.PeakWorkingSetSize) / (1024.0 * 1024.0);
    }
#endif
    return 0.0;
}

static ProblemData read_instance_file(const std::string& path) {
    std::FILE* fp = std::freopen(path.c_str(), "rb", stdin);
    if (!fp) {
        std::fprintf(stderr, "Cannot open instance %s\n", path.c_str());
        std::exit(1);
    }
    return read_input();
}

// Compute edge recall of tour `pi` inside `cand_out`
static double edge_recall(const Ctx& ctx, const Vi& pi) {
    int hit = 0, tot = max(1, ctx.N - 1);
    for (int k = 1; k < ctx.N; ++k) {
        int u = pi[k], v = pi[k + 1];
        for (int x : ctx.cand_out[u]) if (x == v) { ++hit; break; }
    }
    return 100.0 * double(hit) / double(tot);
}

// Compute % churn between old and new candidate lists (1 - |A cap B| / |A cup B|)
static double cand_churn_pct(const std::vector<Vi>& old_c, const std::vector<Vi>& new_c, int N) {
    int inter = 0, uni = 0;
    std::array<uint8_t, 512> mk;
    for (int u = 1; u <= N; ++u) {
        mk.fill(0);
        for (int v : old_c[u]) mk[v] = 1;
        int sz_o = int(old_c[u].size()), sz_n = int(new_c[u].size()), c_in = 0;
        for (int v : new_c[u]) if (mk[v]) ++c_in;
        inter += c_in;
        uni += (sz_o + sz_n - c_in);
    }
    return uni > 0 ? 100.0 * double(uni - inter) / double(uni) : 0.0;
}

// Tour-aware candidate rebuild with explicit rho_eff and optional tour-displacement blend
static double rebuild_candidates_custom(Ctx& ctx, double G_ref, double rho_eff, const Vi* bpi, bool use_tour_disp) {
    auto t0 = std::chrono::steady_clock::now();
    const int N = ctx.N;
    double inv_qg = 1.0 / max(10.0, ctx.Q_sum + G_ref);
    double tc = clamp((rho_eff - 0.50) / 0.45, 0.0, 1.0);
    double ac = 0.25 + 1.75 * tc * tc;
    double tb = clamp((rho_eff - 0.65) / 0.33, 0.0, 1.0);
    double bd = 0.05 + 0.23 * tb * tb;

    StateAux taux;
    if (use_tour_disp && bpi) taux.init(*bpi, ctx.O_, ctx.Pi_, N);

    auto tour_disp = [&](int u, int v) noexcept -> i64 {
        int pu = taux.pos[u], pv = taux.pos[v];
        if (pu == pv - 1) return 0; // already adjacent in bpi!
        // Option 1: insert u right before v
        int bu = (pu < pv) ? (pv - 1) : pv;
        i64 dc1 = (pu < bu) ? ctx.rot_dC(taux, pu - 1, pu, bu) : ctx.rot_dC(taux, bu - 1, pu - 1, pu);
        // Option 2: insert v right after u
        int bv = (pv < pu) ? pu : (pu + 1);
        i64 dc2 = (pv < bv) ? ctx.rot_dC(taux, pv - 1, pv, bv) : ctx.rot_dC(taux, bv - 1, pv - 1, pv);
        return max<i64>(0, min(dc1, dc2));
    };

    int sz = N + 1;
    const double INF = std::numeric_limits<double>::infinity();
    std::vector<double> C(sz * sz, INF);
    double maw = 0.0;
    for (int u = 1; u <= N; ++u) {
        double* row = C.data() + (u - 1) * sz;
        for (int v : ctx.valid_out[u]) {
            double w = ctx.ew(u, v, inv_qg);
            if ((!ctx.has_dag || !ctx.desc[u].test(v)) && ctx.Rb[u] >= ctx.L[v]) {
                i64 dc = ctx.O_[u] * ctx.Pi_[v] - ctx.O_[v] * ctx.Pi_[u];
                if (dc > 0) w -= ac * double(dc) * ctx.inv_B;
                i64 dm = ctx.disp_meet(u, v);
                double disp = double(dm);
                if (use_tour_disp && bpi) disp = 0.5 * disp + 0.5 * double(tour_disp(u, v));
                w -= (bd * ac) * disp * ctx.inv_B;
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
            us[j0] = 1;
            int i0 = pc[j0], j1 = 0;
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
            sdb.push_back({cij, v});
            rcb.push_back({cij - ui - vp[v], v});
            rawb.push_back({-ctx.ew(u, v, inv_qg), v});
            vin[v].push_back(u);
        }
        merge_3ch(sdb, rcb, rawb, ctx.cand_out[u], mk, ++ts);
    }
    for (int v = 1; v <= N; ++v) {
        double vj = vp[v]; sdb.clear(); rcb.clear(); rawb.clear();
        for (int u : vin[v]) {
            double cij = C[(u - 1) * sz + (v - 1)];
            sdb.push_back({cij, u});
            rcb.push_back({cij - up[u] - vj, u});
            rawb.push_back({-ctx.ew(u, v, inv_qg), u});
        }
        merge_3ch(sdb, rcb, rawb, ctx.cand_in[v], mk, ++ts);
    }
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

// Run Deep SA with optional seamless Mid-SA candidate rebuild (exact same SA loop as v05, zero temperature jump!)
static void run_sa_with_mid_rebuild(
    Ctx& ctx, Vi& pi, EvalMetrics& cur, Vi& bpi, EvalMetrics& bm,
    const Vi& fb_pi, const EvalMetrics& fb_m, Rng& r,
    double end_s, double Ts, double T1_rat,
    int rebuild_mode, // 0=none, 1=R_rho, 2=R_tour
    double rebuild_frac,
    double& out_reb_ms, double& out_churn_out, double& out_churn_in, double& out_rho_eff,
    double& out_G_before, double& out_G_mid
) {
    const int N = ctx.N;
    if (N <= 1 || ctx.mov.empty()) return;
    double s0 = ctx.elap(), bud = end_s - s0;
    if (bud <= 0.005 || s0 >= TL) return;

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

    bool did_rebuild = (rebuild_mode == 0);
    out_G_before = double(bm.G_int) * 1e-3;

    while (true) {
        if ((it & 2047ULL) == 0ULL) {
            double ns = ctx.elap();
            if (ns >= end_s || ns >= TL) break;
            double pr = min(1.0, (ns - s0) / bud);

            if (!did_rebuild && pr >= rebuild_frac) {
                did_rebuild = true;
                std::vector<Vi> old_out = ctx.cand_out, old_in = ctx.cand_in;
                out_G_mid = double(bm.G_int) * 1e-3;
                out_rho_eff = max(ctx.rho_B, double(bm.cost) * ctx.inv_B);
                out_reb_ms = rebuild_candidates_custom(ctx, out_G_mid, out_rho_eff, &bpi, rebuild_mode == 2);
                out_churn_out = cand_churn_pct(old_out, ctx.cand_out, N);
                out_churn_in = cand_churn_pct(old_in, ctx.cand_in, N);
                ns = ctx.elap();
                if (ns >= end_s || ns >= TL) break;
                pr = min(1.0, (ns - s0) / bud);
            }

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
            else if (a >= ctx.L[pi[b]] && a <= ctx.Rb[pi[b]] && b >= ctx.L[pi[a]] && b <= ctx.Rb[pi[a]]) { mt = 2; mi = a; mj = b; }
        };

        if (oid == 0) {
            int k = r.rng(1, N - 1); mt = 1; mi = k - 1; mj = k; mk = k + 1;
        } else if (oid == 1) {
            int u = r.rng(1, N); bool uf = (ctx.L[u] == ctx.Rb[u]), od = (r.u(2) == 0);
            const auto& cl = od ? ctx.cand_out[u] : ctx.cand_in[u];
            if (!cl.empty()) {
                int v = r.pick_cand(cl), a = aux.pos[u], p = aux.pos[v]; u32 sub = r.u(100);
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
                } else if (ctx.L[v] < ctx.Rb[v]) {
                    int tp = od ? (a + 1) : (a - 1);
                    if (tp >= 1 && tp <= N && p != tp) {
                        if ((od ? (p > a) : (p < a)) && sub < 65) set_ins(p, tp);
                        else if (N >= 3) set_swp(p, tp);
                    }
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
                        if (!co2.empty()) {
                            int i = aux.pos[r.pick_cand(co2)] - 1;
                            if (i >= 0 && i < j) { mt = 1; mi = i; mj = j; mk = k; }
                        }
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
                if (b == a || b < 1 || b + Lb - 1 > N) {
                    int lo = max(1, a - 48), hi = min(N - Lb + 1, a + 48);
                    if (lo < hi) { b = r.rng(lo, hi - 1); if (b >= a) ++b; }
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
                while (l1 > 1 && (k - l1 + 1) < half && ctx.ew(pi[l1 - 1], pi[l1], iqg) > tw) --l1;
                while (r2 < N && (r2 - k) < half && ctx.ew(pi[r2], pi[r2 + 1], iqg) > tw) ++r2;
                int L1 = k - l1 + 1, L2 = r2 - k;
                if (L1 + L2 >= 3 && L1 + L2 <= cap2) { mt = 1; mi = l1 - 1; mj = k; mk = r2; }
            }
        } else if (N >= 3) {
            int u = ctx.mov[r.u(u32(nm))], a = aux.pos[u], lo = ctx.L[u], hi = ctx.Rb[u];
            if (lo < hi) {
                if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                set_swp(a, b);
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
        if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * ctx.inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) continue;

        i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
        double nr = ctx.calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
        if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;

        bool ok = (mt == 1) ? ctx.feas_rot(pi, mi, mj, mk) : ctx.feas_swp(pi, mi, mj);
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
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::fprintf(stderr, "Usage: %s <instance.in> <mode: 0=B0, 1=R_rho, 2=R_tour>\n", argv[0]);
        return 1;
    }
    int mode = std::atoi(argv[2]);
    ProblemData data = read_instance_file(argv[1]);
    Ctx ctx(data);
    ctx.preprocess();
    Rng r(0x20262291CAFEBEEFULL);

    struct Seed { Vi pi; int vi = 0; EvalMetrics m; };
    std::vector<Seed> vpool, infs;
    bool has_v = false;
    Vi bpi;
    EvalMetrics bm;
    auto reg = [&](Vi c, const EvalMetrics& m) {
        if (!has_v || m.F > bm.F) { has_v = true; bpi = c; bm = m; }
        vpool.push_back({std::move(c), 0, m});
    };
    for (int m = 0; m < 30 && ctx.elap() < TL; ++m) {
        Vi c = ctx.build_c(m, r);
        int vi = ctx.iv_viol(c); EvalMetrics em = ctx.eval_ex(c);
        if (vi == 0 && em.cost <= data.B) reg(std::move(c), em);
        else infs.push_back({std::move(c), vi, em});
    }
    if (!has_v && !infs.empty()) {
        sort(infs.begin(), infs.end(), [&](const Seed& a, const Seed& b) {
            double ea = (a.m.cost > data.B) ? double(a.m.cost - data.B) * ctx.inv_B : 0.0;
            double eb = (b.m.cost > data.B) ? double(b.m.cost - data.B) * ctx.inv_B : 0.0;
            return (double(a.vi) + 100.0 * ea) < (double(b.vi) + 100.0 * eb);
        });
        for (int att = 0; !has_v && ctx.elap() < TL; ++att) {
            Vi wp = infs[std::size_t(att) % infs.size()].pi; EvalMetrics wm;
            if (ctx.repair_feas(wp, wm, r, min(0.50, TL - ctx.elap()))) { reg(std::move(wp), wm); break; }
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

    // Short Tournament (identical to v05)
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
    if (tid.size() >= 2 && TL - ctx.elap() > 1.5) {
        double slot = min(0.13, 0.36 / double(tid.size()));
        for (std::size_t id : tid) {
            double se = min(TL - 1.5, ctx.elap() + slot);
            if (se <= ctx.elap() + 0.01) break;
            Vi cpi = vpool[id].pi, bp = cpi; EvalMetrics cm = vpool[id].m, em = cm;
            ctx.run_sa(cpi, cm, bp, em, bpi, bm, r, se, true, 0.90, 0.015);
            if (em.cost <= data.B && em.F > bm.F) { bm = em; bpi = bp; }
        }
    }

    // Hungarian #2 (identical to v05)
    if (ctx.elap() < TL - 1.0) ctx.rebuild_candidates(double(bm.G_int) * 1e-3);
    std::vector<Vi> cand_out_h2 = ctx.cand_out;

    double reb_ms = 0.0, ch_out = 0.0, ch_in = 0.0, rho_eff = ctx.rho_B, g_b = 0.0, g_m = 0.0;
    if (ctx.elap() < 4.15) {
        Vi cpi = bpi; EvalMetrics cm = bm;
        run_sa_with_mid_rebuild(ctx, cpi, cm, bpi, bm, bpi, bm, r, 4.20, 0.42, 0.0045,
                                mode, 0.45, reb_ms, ch_out, ch_in, rho_eff, g_b, g_m);
    }
    ctx.polish(bpi, bm);
    ctx.wdp(bpi, bm, 12, 0.15);
    ctx.polish(bpi, bm);
    if (TL - ctx.elap() > 0.18) {
        Vi cpi = bpi; EvalMetrics cm = bm;
        ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.08, true, 0.16, 0.003);
        ctx.polish(bpi, bm);
        double re = TL - ctx.elap();
        if (re > 0.03) ctx.wdp(bpi, bm, 12, min(0.10, re));
    }

    double rec_new = edge_recall(ctx, bpi);
    ctx.cand_out = cand_out_h2;
    double rec_old = edge_recall(ctx, bpi);
    double pts = calc_points(data, bm);
    const char* mname = (mode == 0) ? "B0_v05" : (mode == 1 ? "R1_rho" : "R2_tour");
    std::printf("%s | %-7s | pts=%.6f | ok=%d | rho=%.3f->%.3f | G=%.0f->%.0f | reb=%.1fms | churnOut=%.1f%% In=%.1f%% | recall=%.1f%%->%.1f%% | WS=%.1fMB\n",
                argv[1], mname, pts, int(ctx.verify_valid(bpi)),
                ctx.rho_B, rho_eff, g_b, g_m, reb_ms, ch_out, ch_in, rec_old, rec_new, peak_mem_mb());
    return 0;
}
