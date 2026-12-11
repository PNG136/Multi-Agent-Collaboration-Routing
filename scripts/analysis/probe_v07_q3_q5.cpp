// v07 Quantitative Probe for Q3a (G_ap_match on risk), Q3b (K=16/14/14 Recall + heavy_tail eps0),
// and Q5 (Equal-Time Chain-ALNS + 25ms Micro-SA vs Deep SA + L1 + Eq4).
// Strictly READ-ONLY on src/.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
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

static double calc_G_ap_match(const Ctx& ctx) {
    i64 sumG = 0;
    const u32* sr = ctx.SR.data();
    const int st = ctx.st;
    for (int u = 1; u <= ctx.N; ++u) {
        int v = ctx.match_next[u];
        if (v >= 1 && v <= ctx.N) sumG += i64(sr[u * st + v] >> 10U);
    }
    return double(sumG) * 1e-3;
}

static bool detect_heavy_tail(const ProblemData& data, double& o_rat, double& p_rat) {
    int N = data.N;
    std::vector<i64> os(N), ps(N);
    for (int i = 1; i <= N; ++i) { os[i - 1] = data.O[i]; ps[i - 1] = data.p_in[i]; }
    std::sort(os.begin(), os.end());
    std::sort(ps.begin(), ps.end());
    double o_med = max(1.0, double(os[N / 2]));
    double p_med = max(1.0, double(ps[N / 2]));
    int i95 = min(N - 1, int(0.95 * double(N)));
    o_rat = double(os[i95]) / o_med;
    p_rat = double(ps[i95]) / p_med;
    return (o_rat > 8.0 || p_rat > 8.0);
}

// Custom rebuild_candidates with configurable (k_sd, k_rc, k_raw)
static void rebuild_candidates_custom(Ctx& ctx, double G_ref, int k_sd, int k_rc, int k_raw) {
    int N = ctx.N;
    double inv_qg = 1.0 / max(10.0, ctx.Q_sum + G_ref), ac = ctx.alpha_cost(), bd = ctx.beta_disp();
    int sz = N + 1;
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
        std::fill(mv.begin(), mv.end(), INF); std::fill(us.begin(), us.end(), 0);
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

    ctx.match_next.assign(N + 1, 0);
    for (int j = 1; j <= N; ++j) {
        int r = pc[j];
        if (r >= 1 && r <= N && C[(r - 1) * sz + (j - 1)] < BIG * 0.5) ctx.match_next[r] = j;
    }

    using Pdi = std::pair<double, int>;
    auto merge_3ch = [&](std::vector<Pdi>& sdb, std::vector<Pdi>& rcb, std::vector<Pdi>& rawb, Vi& dst, Vi& mk, int ts) {
        auto tk = [](std::vector<Pdi>& b, int lim) {
            std::size_t k = min<std::size_t>(b.size(), std::size_t(lim));
            if (b.size() > k) { std::partial_sort(b.begin(), b.begin() + std::ptrdiff_t(k), b.end()); b.resize(k); }
            else std::sort(b.begin(), b.end());
        };
        tk(sdb, k_sd); tk(rcb, k_rc); tk(rawb, k_raw);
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
}

// ==================== L1 + FlatCand + Eq4 Engine ====================

struct FlatCand {
    uint16_t v;
    u32 sr;
};

struct FlatCandLists {
    static constexpr int MAX_C = 48;
    std::vector<FlatCand> out_arr, in_arr;
    std::array<uint8_t, 512> out_sz, in_sz;

    void build(const Ctx& ctx) {
        int N = ctx.N, st = ctx.st;
        const u32* SR = ctx.SR.data();
        out_arr.resize(std::size_t(N + 1) * MAX_C);
        in_arr.resize(std::size_t(N + 1) * MAX_C);
        out_sz.fill(0); in_sz.fill(0);
        for (int u = 1; u <= N; ++u) {
            int k = 0;
            FlatCand* dst = out_arr.data() + u * MAX_C;
            for (int v : ctx.cand_out[u]) { if (k >= MAX_C) break; dst[k++] = {uint16_t(v), SR[u * st + v]}; }
            out_sz[u] = uint8_t(k);
            k = 0;
            dst = in_arr.data() + u * MAX_C;
            for (int v : ctx.cand_in[u]) { if (k >= MAX_C) break; dst[k++] = {uint16_t(v), SR[v * st + u]}; }
            in_sz[u] = uint8_t(k);
        }
    }
    inline FlatCand pick_out(int u, Rng& r) const noexcept {
        u32 sz = out_sz[u]; const FlatCand* base = out_arr.data() + u * MAX_C;
        if (sz <= 2U || (r.next_u64() & 1ULL)) return base[r.u(sz)];
        double x = r.dbl(); return base[min<u32>(sz - 1U, u32(x * x * double(sz)))];
    }
    inline FlatCand pick_in(int u, Rng& r) const noexcept {
        u32 sz = in_sz[u]; const FlatCand* base = in_arr.data() + u * MAX_C;
        if (sz <= 2U || (r.next_u64() & 1ULL)) return base[r.u(sz)];
        double x = r.dbl(); return base[min<u32>(sz - 1U, u32(x * x * double(sz)))];
    }
};

struct L1Aux : public StateAux {
    u32 csr[512];
    void init_l1(const Vi& pi, const Ctx& ctx) { init(pi, ctx.O_, ctx.Pi_, ctx.N); rebuild_csr(0, ctx.N, pi, ctx); }
    inline void rebuild_csr(int lo, int hi, const Vi& pi, const Ctx& ctx) noexcept {
        const u32* sr = ctx.SR.data(); const int st = ctx.st;
        for (int t = lo; t <= hi; ++t) csr[t] = sr[pi[t] * st + pi[t + 1]];
    }
    inline void apply_rot_l1(Vi& pi, int i, int j, int k, const Ctx& ctx) noexcept {
        int L2 = k - j; apply_rot(pi, i, j, k, ctx.O_, ctx.Pi_);
        std::rotate(csr + i + 1, csr + j + 1, csr + k + 1);
        const u32* sr = ctx.SR.data(); const int st = ctx.st;
        csr[i] = sr[pi[i] * st + pi[i + 1]];
        csr[i + L2] = sr[pi[i + L2] * st + pi[i + L2 + 1]];
        csr[k] = sr[pi[k] * st + pi[k + 1]];
    }
    inline void apply_swp_l1(Vi& pi, int a, int b, const Ctx& ctx) noexcept {
        apply_swp(pi, a, b, ctx.O_, ctx.Pi_);
        const u32* sr = ctx.SR.data(); const int st = ctx.st;
        csr[a - 1] = sr[pi[a - 1] * st + pi[a]]; csr[a] = sr[pi[a] * st + pi[a + 1]];
        csr[b - 1] = sr[pi[b - 1] * st + pi[b]]; csr[b] = sr[pi[b] * st + pi[b + 1]];
    }
    inline void apply_eq4_l1(Vi& pi, int a, int b, int L, const Ctx& ctx) noexcept {
        for (int i = 0; i < L; ++i) std::swap(pi[a + i], pi[b + i]);
        rebuild(a, b + L - 1, pi, ctx.O_, ctx.Pi_);
        for (int i = 0; i < L - 1; ++i) std::swap(csr[a + i], csr[b + i]);
        const u32* sr = ctx.SR.data(); const int st = ctx.st;
        csr[a - 1] = sr[pi[a - 1] * st + pi[a]]; csr[a + L - 1] = sr[pi[a + L - 1] * st + pi[a + L]];
        csr[b - 1] = sr[pi[b - 1] * st + pi[b]]; csr[b + L - 1] = sr[pi[b + L - 1] * st + pi[b + L]];
    }
};

static inline i64 eq4_dC(const StateAux& aux, int a, int b, int L) noexcept {
    i64 OX = aux.pO[a + L - 1] - aux.pO[a - 1], PX = aux.pP[a + L - 1] - aux.pP[a - 1];
    i64 OM = aux.pO[b - 1] - aux.pO[a + L - 1], PM = aux.pP[b - 1] - aux.pP[a + L - 1];
    i64 OY = aux.pO[b + L - 1] - aux.pO[b - 1], PY = aux.pP[b + L - 1] - aux.pP[b - 1];
    return (OY - OX) * PM + OM * (PX - PY) + (OY * PX - OX * PY);
}

static inline bool feas_eq4(const Ctx& ctx, const Vi& pi, int a, int b, int L) noexcept {
    int d = b - a;
    const int *Lp = ctx.L.data(), *Rp = ctx.Rb.data();
    for (int i = 0; i < L; ++i)
        if (a + i + d > Rp[pi[a + i]] || b + i - d < Lp[pi[b + i]]) return false;
    if (ctx.has_dag) {
        Bs DX, AY;
        for (int i = 0; i < L; ++i) { DX |= ctx.desc[pi[a + i]]; AY |= ctx.anc[pi[b + i]]; }
        for (int i = 0; i < L; ++i) if (DX.test(pi[b + i])) return false;
        for (int t = a + L; t < b; ++t) { int w = pi[t]; if (DX.test(w) || AY.test(w)) return false; }
    }
    return true;
}

static u64 run_sa_l1_eq4(const Ctx& ctx, const FlatCandLists& fc, Vi& pi, EvalMetrics& cur,
                         Vi& bpi, EvalMetrics& bm, const Vi& fb_pi, const EvalMetrics& fb_m,
                         Rng& r, double end_s, bool en_eq4, double Ts, double Te, double eps_override) {
    const int N = ctx.N;
    if (N <= 1 || ctx.mov.empty()) return 0;
    double s0 = ctx.elap(), bud = end_s - s0;
    if (bud <= 0.002 || s0 >= TL) return 0;

    L1Aux aux; aux.init_l1(pi, ctx);
    i64 B = ctx.data.B;
    bool uo = (eps_override > 0.0) || (ctx.rho_B >= 0.65 || cur.cost > (B * 88) / 100);
    double eps0 = (eps_override >= 0.0) ? eps_override : (uo ? ((ctx.rho_B > 0.92) ? 0.040 : 0.025) : 0.0);
    if (eps0 <= 0.0) uo = false;
    i64 cap0 = uo ? (B + i64(double(B) * eps0)) : B;

    double dmed = 0.0;
    auto tp = ctx.calib_T(pi, aux, cur, cap0, r, Ts, Te, dmed);
    double T0 = tp.first, T1 = tp.second, trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;
    double lam_B = clamp(max(2.0, 4.0 * (dmed / 0.005)), 2.0, 40.0), eps = eps0, mu_B = uo ? (0.5 * T) : 0.0;
    i64 ccap = cap0; bool tight = !uo;
    auto cpen = [&](i64 c) noexcept { return (!uo || c <= B) ? 0.0 : (lam_B * double(c - B) * ctx.inv_B + mu_B); };

    double c_pen = cpen(cur.cost), c_eff = cur.F - c_pen;
    double c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3), iqg = 1.0 / c_qg;
    int wpos[512], nw = 0;
    double tw = ctx.refresh_weak(pi, iqg, wpos, nw);
    int nm = int(ctx.mov.size()), max_ch = max(2, min(N / 2, N - 1));

    const int NOPS = en_eq4 ? 9 : 8;
    const double fl[9] = {0.03, 0.17, 0.15, 0.05, 0.04, 0.06, 0.06, 0.04, 0.02};
    const double mx[9] = {0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12, 0.16};
    double ow[9]       = {0.06, 0.25, 0.20, 0.09, 0.06, 0.12, 0.10, 0.06, 0.06};
    if (NOPS == 8) { ow[0]=0.07; ow[1]=0.26; ow[2]=0.20; ow[3]=0.10; ow[4]=0.06; ow[5]=0.13; ow[6]=0.11; ow[7]=0.07; }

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
    const u32* SR = ctx.SR.data(); const int st = ctx.st;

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
                            aux.rebuild_csr(0, N, pi, ctx);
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
                    double rv[9], gv[9], sr = 0.0, sg = 0.0;
                    for (int i = 0; i < NOPS; ++i) { double tr = max(1.0, double(otr[i])); rv[i] = double(oac[i] + 5U * oim[i]) / tr; gv[i] = ogn[i] / tr; sr += rv[i]; sg += gv[i]; }
                    if (sr > 0.0) {
                        double sumw = 0.0;
                        for (int i = 0; i < NOPS; ++i) { double rn = rv[i] / sr, gn = (sg > 0.0) ? (gv[i] / sg) : rn; ow[i] = clamp(0.80 * ow[i] + 0.20 * (0.5 * rn + 0.5 * gn), fl[i], mx[i]); sumw += ow[i]; }
                        if (sumw > 0.0) for (int i = 0; i < NOPS; ++i) ow[i] = clamp(ow[i] / sumw, fl[i], mx[i]);
                        reb_cdf();
                    }
                }
                for (int i = 0; i < NOPS; ++i) { otr[i] = oac[i] = oim[i] = 0; ogn[i] = 0.0; }
            }
        }
        ++it;
        int mt = 0, mi = 0, mj = 0, mk = 0;
        u32 pre_x1 = 0, pre_x2 = 0, pre_x3 = 0; uint8_t pre_mask = 0;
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

        if (oid == 0) {
            int k = r.rng(1, N - 1); mt = 1; mi = k - 1; mj = k; mk = k + 1;
        } else if (oid == 1) {
            int u = r.rng(1, N); bool uf = (ctx.L[u] == ctx.Rb[u]), od = (r.u(2) == 0);
            if ((od ? fc.out_sz[u] : fc.in_sz[u]) > 0) {
                int v = (od ? fc.pick_out(u, r) : fc.pick_in(u, r)).v, a = aux.pos[u], p = aux.pos[v]; u32 sub = r.u(100);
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
                if (i >= 1 && i <= N - 2 && fc.out_sz[pi[i]] > 0) {
                    FlatCand c1 = fc.pick_out(pi[i], r); int j = aux.pos[c1.v] - 1;
                    if (j > i && j < N) {
                        int k = -1; u32 cs = r.u(20);
                        if (cs < 10) { if (fc.in_sz[pi[i + 1]] > 0) { FlatCand c2 = fc.pick_in(pi[i + 1], r); k = aux.pos[c2.v]; pre_x1 = c1.sr; pre_x2 = c2.sr; pre_mask = 3; } }
                        else if (cs < 19) { if (fc.out_sz[pi[j]] > 0) { FlatCand c3 = fc.pick_out(pi[j], r); k = aux.pos[c3.v] - 1; pre_x1 = c1.sr; pre_x3 = c3.sr; pre_mask = 5; } }
                        else { k = N; pre_x1 = c1.sr; pre_x3 = 0; pre_mask = 5; }
                        if (k > j && k <= N) { mt = 1; mi = i; mj = j; mk = k; }
                    }
                }
            } else {
                int j = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 1);
                if (fc.out_sz[pi[j]] > 0) {
                    FlatCand c3 = fc.pick_out(pi[j], r); int k = aux.pos[c3.v] - 1;
                    if (k > j && k <= N && fc.out_sz[pi[k]] > 0) {
                        FlatCand c2 = fc.pick_out(pi[k], r); int i = aux.pos[c2.v] - 1;
                        if (i >= 0 && i < j) { mt = 1; mi = i; mj = j; mk = k; pre_x2 = c2.sr; pre_x3 = c3.sr; pre_mask = 6; }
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
                    bool ue = (r.u(2) == 0); int key = ue ? pi[a + Lb - 1] : pi[a], p = -1;
                    if ((ue ? fc.out_sz[key] : fc.in_sz[key]) > 0) p = aux.pos[(ue ? fc.pick_out(key, r) : fc.pick_in(key, r)).v];
                    if (p > 0 && (p < a || p > a + Lb - 1)) b = ue ? ((a + Lb - 1 < p) ? (p - Lb) : p) : ((a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1));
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
            int L = r.rng(2, min(4, N / 3));
            int a0 = (nw > 0 && r.u(2) == 0) ? clamp(wpos[r.u(u32(nw))] + 1, 1, N - L + 1) : r.rng(1, N - L + 1);
            int b0 = -1; u32 m4 = r.u(4);
            if (m4 < 2 && a0 > 1 && fc.out_sz[pi[a0 - 1]] > 0) b0 = aux.pos[fc.pick_out(pi[a0 - 1], r).v];
            else if (m4 == 2 && a0 + L <= N && fc.in_sz[pi[a0 + L]] > 0) b0 = aux.pos[fc.pick_in(pi[a0 + L], r).v] - L + 1;
            if (b0 < 1 || b0 + L - 1 > N) { int lo = max(1, a0 - 32), hi = min(N - L + 1, a0 + 32); if (lo <= hi) b0 = r.rng(lo, hi); }
            if (b0 >= 1 && b0 + L - 1 <= N) { int a = min(a0, b0), b = max(a0, b0); if (a + L < b) { mt = 3; mi = a; mj = b; mk = L; } }
        }
        if (mt == 0) continue;

        i64 dC = (mt == 1) ? ctx.rot_dC(aux, mi, mj, mk) : (mt == 2) ? ctx.swp_dC(aux, pi, mi, mj) : eq4_dC(aux, mi, mj, mk);
        i64 nc = cur.cost + dC;
        if (nc > ccap) continue;

        i64 dG = 0, dE = 0;
        if (mt == 1) {
            u32 x1 = (pre_mask & 1) ? pre_x1 : SR[pi[mi] * st + pi[mj + 1]];
            u32 x2 = (pre_mask & 2) ? pre_x2 : SR[pi[mk] * st + pi[mi + 1]];
            u32 x3 = (pre_mask & 4) ? pre_x3 : SR[pi[mj] * st + pi[mk + 1]];
            u32 y1 = aux.csr[mi], y2 = aux.csr[mj], y3 = aux.csr[mk];
            dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U));
            dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U));
        } else if (mt == 2) {
            int u = pi[mi], v = pi[mj];
            u32 x1 = SR[pi[mi - 1] * st + v], x2 = SR[v * st + pi[mi + 1]];
            u32 x3 = SR[pi[mj - 1] * st + u], x4 = SR[u * st + pi[mj + 1]];
            u32 y1 = aux.csr[mi - 1], y2 = aux.csr[mi], y3 = aux.csr[mj - 1], y4 = aux.csr[mj];
            dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
            dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
        } else {
            int a = mi, b = mj, L = mk;
            u32 x1 = SR[pi[a - 1] * st + pi[b]], x2 = SR[pi[b + L - 1] * st + pi[a + L]];
            u32 x3 = SR[pi[b - 1] * st + pi[a]], x4 = SR[pi[a + L - 1] * st + pi[b + L]];
            u32 y1 = aux.csr[a - 1], y2 = aux.csr[a + L - 1], y3 = aux.csr[b - 1], y4 = aux.csr[b + L - 1];
            dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
            dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
        }
        double dG_d = double(dG) * 1e-3, np = cpen(nc);
        if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * ctx.inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) continue;
        i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
        double nr = ctx.calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
        if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;
        bool ok = (mt == 1) ? ctx.feas_rot(pi, mi, mj, mk) : (mt == 2) ? ctx.feas_swp(pi, mi, mj) : feas_eq4(ctx, pi, mi, mj, mk);
        if (!ok) continue;

        if (mt == 1) aux.apply_rot_l1(pi, mi, mj, mk, ctx);
        else if (mt == 2) aux.apply_swp_l1(pi, mi, mj, ctx);
        else aux.apply_eq4_l1(pi, mi, mj, mk, ctx);

        cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nr;
        c_pen = np; c_eff = ne; c_qg = max(1e-12, ctx.Q_sum + double(nG) * 1e-3); iqg = 1.0 / c_qg;
        ++oac[oid]; if (dF > T) { ++oim[oid]; ogn[oid] += dF; }
        if (uo) { ++wa; if (nc <= B) ++wf; }
        if (nc <= B && nr > bm.F + 1e-13) {
            EvalMetrics ex = ctx.eval_ex(pi);
            if (ex.cost <= B && ex.F > bm.F) { ogn[oid] += 4.0 * (ex.F - max(bm.F, ex.F - 1.0)); bm = ex; bpi = pi; oim[oid] += 2U; }
            cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
        }
    }
    return it;
}

// ==================== Q5: Chain-ALNS + 25ms Cold Micro-SA ====================
static void run_chain_alns_microsa(const Ctx& ctx, const FlatCandLists& fc, Vi& bpi, EvalMetrics& bm,
                                   Rng& r, double end_s, int& n_iters, int& n_imp) {
    const int N = ctx.N;
    const i64 B = ctx.data.B;
    const u32* SR = ctx.SR.data();
    const int st = ctx.st;
    n_iters = 0; n_imp = 0;

    std::vector<uint8_t> removed(N + 1, 0);
    Vi rem_seq, pool, s_ord(N);
    for (int i = 0; i < N; ++i) s_ord[i] = i + 1;
    std::sort(s_ord.begin(), s_ord.end(), [&](int a, int b) { return ctx.sratio[a] < ctx.sratio[b]; });

    while (ctx.elap() < end_s - 0.030 && ctx.elap() < TL - 0.06) {
        ++n_iters;
        int K = min(max(12, N / 20), r.rng(16, 26));
        std::fill(removed.begin(), removed.end(), 0);
        pool.clear();

        double iqg = 1.0 / max(10.0, ctx.Q_sum + double(bm.G_int) * 1e-3);
        int dtype = n_iters % 3;

        if (dtype == 0) {
            // Destroy 0: Weak-edge short chains (3-4 spots of length 4-6)
            std::vector<std::pair<double, int>> evs; evs.reserve(N - 1);
            for (int k = 1; k < N; ++k) evs.push_back({ctx.ew(bpi[k], bpi[k + 1], iqg), k});
            std::sort(evs.begin(), evs.end());
            int topw = min<int>(int(evs.size()), max(12, N / 10));
            for (int tries = 0; tries < 20 && int(pool.size()) < K; ++tries) {
                int center = evs[r.u(u32(topw))].second;
                int len = r.rng(3, 6);
                int lo = max(1, center - len / 2), hi = min(N, lo + len - 1);
                for (int p = lo; p <= hi && int(pool.size()) < K; ++p) {
                    int u = bpi[p];
                    if (!removed[u] && ctx.L[u] < ctx.Rb[u]) { removed[u] = 1; pool.push_back(u); }
                }
            }
        } else if (dtype == 1) {
            // Destroy 1: Smith-ratio band (nodes with similar O/Pi trade easily with low cost explosion)
            int s0 = r.rng(0, max(0, N - K - 8));
            int hi = min(N - 1, s0 + K + 8);
            for (int t = 0; t < 40 && int(pool.size()) < K; ++t) {
                int u = s_ord[r.rng(s0, hi)];
                if (!removed[u] && ctx.L[u] < ctx.Rb[u]) { removed[u] = 1; pool.push_back(u); }
            }
        } else {
            // Destroy 2: Contiguous window / random movable scatter
            int p0 = r.rng(1, max(1, N - K + 1));
            for (int p = p0; p <= N && int(pool.size()) < K; ++p) {
                int u = bpi[p];
                if (!removed[u] && ctx.L[u] < ctx.Rb[u]) { removed[u] = 1; pool.push_back(u); }
            }
        }
        if (pool.size() < 4) continue;

        rem_seq.clear(); rem_seq.reserve(N + 2);
        rem_seq.push_back(0);
        for (int k = 1; k <= N; ++k) if (!removed[bpi[k]]) rem_seq.push_back(bpi[k]);
        rem_seq.push_back(0); // sentinel

        // Exact-Scan Regret-2 Insertion Recreate
        int Kp = int(pool.size());
        std::vector<uint8_t> done(Kp, 0);
        std::vector<i64> pO(N + 2, 0), pP(N + 2, 0);
        Vi pos_r(N + 1, 0);

        bool rec_ok = true;
        for (int step = 0; step < Kp; ++step) {
            int m = int(rem_seq.size()) - 2; // current placed count
            i64 totO = 0, totP = 0;
            pO[0] = 0; pP[0] = 0;
            for (int k = 1; k <= m; ++k) {
                int w = rem_seq[k];
                pos_r[w] = k;
                totO += ctx.O_[w]; totP += ctx.Pi_[w];
                pO[k] = totO; pP[k] = totP;
            }
            // Current partial cost is not needed in absolute terms; exact insertion delta cost at slot p (before old rem_seq[p]):
            // dC(u, p) = Pi[u] * (L0 + pO[p-1]) + Po[u]*O[u] + O[u] * (totP - pP[p-1])
            int unplaced_rem = Kp - step - 1;
            int best_idx = -1, best_pos = -1;
            double best_regret = -1e300;
            double best_sc_tie = -1e300;

            for (int idx = 0; idx < Kp; ++idx) {
                if (done[idx]) continue;
                int u = pool[idx];
                int lo = 1, hi = m + 1;
                if (ctx.has_dag) {
                    for (int k = 1; k <= m; ++k) {
                        int w = rem_seq[k];
                        if (ctx.anc[u].test(w)) lo = max(lo, k + 1);
                        if (ctx.desc[u].test(w)) hi = min(hi, k);
                    }
                }
                if (lo > hi) { rec_ok = false; break; }
                // Softly clip to feasible interval range accounting for remaining unplaced nodes
                int ilo = max(lo, ctx.L[u] - unplaced_rem);
                int ihi = min(hi, ctx.Rb[u]);
                if (ilo <= ihi) { lo = ilo; hi = ihi; }

                double b1 = -1e300, b2 = -1e300;
                int bp1 = lo;
                i64 Ou = ctx.O_[u], Piu = ctx.Pi_[u], Pou = ctx.Po_[u];
                for (int p = lo; p <= hi; ++p) {
                    int prev = rem_seq[p - 1], nxt = rem_seq[p];
                    u32 x1 = SR[prev * st + u], x2 = SR[u * st + nxt], y = SR[prev * st + nxt];
                    i64 dG = i64((x1 >> 10U) + (x2 >> 10U)) - i64(y >> 10U);
                    i64 dE = i64((x1 & 1023U) + (x2 & 1023U)) - i64(y & 1023U);
                    i64 dC = Piu * (ctx.data.L0 + pO[p - 1]) + Pou * Ou + Ou * (totP - pP[p - 1]);
                    double sc = double(dG) * 1e-3 * iqg - double(dC) * ctx.inv_B - double(dE) * 2e-6;
                    // Small interval centering bonus
                    if (p < ctx.L[u]) sc -= 0.05 * double(ctx.L[u] - p);
                    else if (p > ctx.Rb[u]) sc -= 0.05 * double(p - ctx.Rb[u]);
                    sc += (r.dbl() - 0.5) * 1e-4;
                    if (sc > b1) { b2 = b1; b1 = sc; bp1 = p; }
                    else if (sc > b2) { b2 = sc; }
                }
                double reg = (hi > lo) ? (b1 - b2) : 1e6;
                if (reg > best_regret || (reg == best_regret && b1 > best_sc_tie)) {
                    best_regret = reg; best_sc_tie = b1; best_idx = idx; best_pos = bp1;
                }
            }
            if (!rec_ok || best_idx < 0) { rec_ok = false; break; }
            done[best_idx] = 1;
            rem_seq.insert(rem_seq.begin() + best_pos, pool[best_idx]);
        }
        if (!rec_ok || int(rem_seq.size()) != N + 2) continue;

        Vi cand = rem_seq;
        EvalMetrics cm = ctx.eval_ex(cand);
        bool valid = (ctx.iv_viol(cand) == 0 && cm.cost <= B);
        if (!valid) valid = ctx.repair_feas(cand, cm, r, 0.012);
        if (!valid) continue;

        // 25ms Cold Micro-SA (Ts = 0.08 -> 0.002)
        double msa_end = min(end_s - 0.005, ctx.elap() + 0.025);
        EvalMetrics loc_bm = cm; Vi loc_bpi = cand;
        if (msa_end > ctx.elap() + 0.003) {
            run_sa_l1_eq4(ctx, fc, cand, cm, loc_bpi, loc_bm, loc_bpi, loc_bm, r, msa_end, true, 0.08, 0.002, -1.0);
        }
        ctx.polish(loc_bpi, loc_bm);
        if (loc_bm.cost <= B && loc_bm.F > bm.F + 1e-13 && ctx.verify_valid(loc_bpi)) {
            bpi = std::move(loc_bpi);
            bm = loc_bm;
            ++n_imp;
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 3) return 1;
    int mode = std::atoi(argv[2]);
    ProblemData data = read_instance_file(argv[1]);
    Ctx ctx(data); ctx.preprocess();
    Rng r(0x20262291CAFEBEEFULL);

    double o_rat = 0.0, p_rat = 0.0;
    bool is_ht = detect_heavy_tail(data, o_rat, p_rat);
    double G_ap = calc_G_ap_match(ctx);

    if (mode == 19) {
        // Recall measurement against saved v06 tour file in argv[3]
        if (argc < 4) return 2;
        std::ifstream fin(argv[3]);
        Vi pi(data.N + 2, 0);
        for (int i = 1; i <= data.N; ++i) fin >> pi[i];

        auto calc_recall = [&]() {
            int hit_out = 0, hit_in = 0, hit_any = 0, tot = data.N - 1;
            int hi_tot = 0, hi_any = 0;
            double avg_sz = 0.0;
            for (int u = 1; u <= data.N; ++u) avg_sz += double(ctx.cand_out[u].size());
            avg_sz /= double(data.N);
            for (int k = 1; k < data.N; ++k) {
                int u = pi[k], v = pi[k + 1];
                bool fo = (std::find(ctx.cand_out[u].begin(), ctx.cand_out[u].end(), v) != ctx.cand_out[u].end());
                bool fi = (std::find(ctx.cand_in[v].begin(), ctx.cand_in[v].end(), u) != ctx.cand_in[v].end());
                if (fo) ++hit_out;
                if (fi) ++hit_in;
                if (fo || fi) ++hit_any;
                i64 sv = i64(ctx.SR[u * ctx.st + v] >> 10U);
                if (sv >= 50000) { ++hi_tot; if (fo || fi) ++hi_any; }
            }
            return std::array<double, 4>{100.0 * hit_out / tot, 100.0 * hit_in / tot, 100.0 * hit_any / tot, avg_sz};
        };

        auto r14 = calc_recall();
        rebuild_candidates_custom(ctx, ctx.g_init_ref, 16, 14, 14);
        auto r16 = calc_recall();
        std::printf("%s | 14/10/8: out=%.1f%% in=%.1f%% any=%.1f%% sz=%.1f | 16/14/14: out=%.1f%% in=%.1f%% any=%.1f%% sz=%.1f | dAny=+%.2f%%\n",
                    argv[1], r14[0], r14[1], r14[2], r14[3], r16[0], r16[1], r16[2], r16[3], r16[2] - r14[2]);
        return 0;
    }

    // Phase 1: Seed (identical to v06)
    bool has_v = false; Vi bpi; EvalMetrics bm;
    auto reg = [&](Vi c, const EvalMetrics& m) { if (!has_v || m.F > bm.F) { has_v = true; bpi = std::move(c); bm = m; } };
    for (int m = 0; m < 30; ++m) { Vi c = ctx.build_c(m, r); if (ctx.iv_viol(c) == 0) { auto em = ctx.eval_ex(c); if (em.cost <= data.B) reg(std::move(c), em); } }
    auto bo = ctx.run_global_beam();
    if (bo.has_valid) reg(std::move(bo.best_valid), bo.best_valid_m);
    if (bo.has_near && (!has_v || bo.best_near_m.F > bm.F)) { Vi wp = std::move(bo.best_near); EvalMetrics wm; if (ctx.repair_feas(wp, wm, r, 0.035)) reg(std::move(wp), wm); }
    double g_seed = double(bm.G_int) * 1e-3;
    double pts_seed = calc_points(data, bm);

    // Q3a modes (0 = v06 base, 1 = G_ap_match fix)
    if (mode == 0 || mode == 1) {
        double g_ref = (mode == 1) ? max(g_seed, 0.85 * G_ap) : g_seed;
        if (abs(g_ref - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.05) {
            ctx.rebuild_candidates(g_ref);
        }
        Vi cpi = bpi; EvalMetrics cm = bm;
        ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
        ctx.polish(bpi, bm);
        ctx.wdp(bpi, bm, 12, 0.15);
        ctx.polish(bpi, bm);
        if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);
        if (TL - ctx.elap() > 0.12) {
            Vi c2 = bpi; EvalMetrics m2 = bm;
            ctx.run_sa(c2, m2, bpi, bm, bpi, bm, r, TL - 0.06, true, 0.16, 0.003);
            ctx.polish(bpi, bm);
        }
        std::printf("%s | %-9s | pts=%.6f | seed=%.4f | gInit=%.0f Gap85=%.0f gSeed=%.0f gRef=%.0f gFin=%.0f | ok=%d\n",
                    argv[1], (mode == 0 ? "Q3a_Base" : "Q3a_Gap85"), calc_points(data, bm), pts_seed,
                    ctx.g_init_ref, 0.85 * G_ap, g_seed, g_ref, double(bm.G_int) * 1e-3, int(ctx.verify_valid(bpi)));
        return 0;
    }

    // Q3b modes (10 = B0 14/10/8 eps_def, 11 = C44 16/14/14 eps_def, 12 = E10 16/14/14 eps=0.10, 13 = E15 16/14/14 eps=0.15)
    if (mode >= 10 && mode <= 13) {
        double g_ref = max(g_seed, 0.85 * G_ap);
        if (mode == 10) {
            if (abs(g_ref - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.05) ctx.rebuild_candidates(g_ref);
        } else {
            rebuild_candidates_custom(ctx, g_ref, 16, 14, 14);
        }
        FlatCandLists fc; fc.build(ctx);
        double eps_ov = -1.0;
        if (mode == 12 && is_ht) eps_ov = 0.10;
        if (mode == 13 && is_ht) eps_ov = 0.15;
        Vi cpi = bpi; EvalMetrics cm = bm;
        u64 its = run_sa_l1_eq4(ctx, fc, cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045, eps_ov);
        ctx.polish(bpi, bm);
        ctx.wdp(bpi, bm, 12, 0.15);
        ctx.polish(bpi, bm);
        if (TL - ctx.elap() > 0.12) {
            Vi c2 = bpi; EvalMetrics m2 = bm;
            run_sa_l1_eq4(ctx, fc, c2, m2, bpi, bm, bpi, bm, r, TL - 0.06, true, 0.16, 0.003, -1.0);
            ctx.polish(bpi, bm);
        }
        const char* nm[4] = {"HT_14_def", "HT_16_def", "HT_16_e10", "HT_16_e15"};
        std::printf("%s | %-9s | pts=%.6f | its=%.2fM | isHT=%d(O=%.1f,P=%.1f) rho=%.3f | ok=%d\n",
                    argv[1], nm[mode - 10], calc_points(data, bm), double(its) * 1e-6,
                    int(is_ht), o_rat, p_rat, ctx.rho_B, int(ctx.verify_valid(bpi)));
        return 0;
    }

    // Q5 modes (20 = Base L1+Eq4 Deep SA + Tail Reheat, 21 = Deep SA to 3.95s + Chain-ALNS + 25ms Micro-SA to 4.59s)
    if (mode == 20 || mode == 21) {
        double g_ref = max(g_seed, 0.85 * G_ap);
        if (abs(g_ref - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.05) ctx.rebuild_candidates(g_ref);
        FlatCandLists fc; fc.build(ctx);
        Vi cpi = bpi; EvalMetrics cm = bm;
        if (mode == 20) {
            u64 its = run_sa_l1_eq4(ctx, fc, cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045, -1.0);
            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 12, 0.15);
            ctx.polish(bpi, bm);
            if (TL - ctx.elap() > 0.12) {
                Vi c2 = bpi; EvalMetrics m2 = bm;
                run_sa_l1_eq4(ctx, fc, c2, m2, bpi, bm, bpi, bm, r, TL - 0.06, true, 0.16, 0.003, -1.0);
                ctx.polish(bpi, bm);
            }
            std::printf("%s | Q5_Base   | pts=%.6f | its=%.2fM | alns=0/0 | ok=%d\n",
                        argv[1], calc_points(data, bm), double(its) * 1e-6, int(ctx.verify_valid(bpi)));
        } else {
            u64 its = run_sa_l1_eq4(ctx, fc, cpi, cm, bpi, bm, bpi, bm, r, 3.95, true, 0.42, 0.0045, -1.0);
            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 12, 0.15);
            ctx.polish(bpi, bm);
            double pre_alns = calc_points(data, bm);
            int ni = 0, nimp = 0;
            run_chain_alns_microsa(ctx, fc, bpi, bm, r, TL - 0.06, ni, nimp);
            std::printf("%s | Q5_ALNS   | pts=%.6f (pre=%.6f, d=+%.6f) | its=%.2fM | alns=%d/%d | ok=%d\n",
                        argv[1], calc_points(data, bm), pre_alns, calc_points(data, bm) - pre_alns,
                        double(its) * 1e-6, nimp, ni, int(ctx.verify_valid(bpi)));
        }
        return 0;
    }

    return 0;
}
