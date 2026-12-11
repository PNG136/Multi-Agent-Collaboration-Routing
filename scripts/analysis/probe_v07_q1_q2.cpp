// v07 Quantitative Probe for Q1 (L1-Cached cur_sr[512] + Flat Cand{v, sr}),
// Q2 (8-op vs 9-op Eq4{2..4} vs 9-op Eq4{2..6} vs 10-op + 3-Cycle + Dir3Opt i=0),
// and Q4a (2-Stage Hot-Melt 0.85->0.35 [15%] -> 0.004 [85%] vs 0.42->0.0045).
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

// Flat candidate struct embedding SR value directly (8 bytes, zero pointer chasing!)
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
            for (int v : ctx.cand_out[u]) {
                if (k >= MAX_C) break;
                dst[k++] = {uint16_t(v), SR[u * st + v]};
            }
            out_sz[u] = uint8_t(k);

            k = 0;
            dst = in_arr.data() + u * MAX_C;
            for (int v : ctx.cand_in[u]) {
                if (k >= MAX_C) break;
                dst[k++] = {uint16_t(v), SR[v * st + u]}; // directed edge v -> u!
            }
            in_sz[u] = uint8_t(k);
        }
    }

    inline FlatCand pick_out(int u, Rng& r) const noexcept {
        u32 sz = out_sz[u];
        const FlatCand* base = out_arr.data() + u * MAX_C;
        if (sz <= 2U || (r.next_u64() & 1ULL)) return base[r.u(sz)];
        double x = r.dbl();
        u32 idx = min<u32>(sz - 1U, u32(x * x * double(sz)));
        return base[idx];
    }
    inline FlatCand pick_in(int u, Rng& r) const noexcept {
        u32 sz = in_sz[u];
        const FlatCand* base = in_arr.data() + u * MAX_C;
        if (sz <= 2U || (r.next_u64() & 1ULL)) return base[r.u(sz)];
        double x = r.dbl();
        u32 idx = min<u32>(sz - 1U, u32(x * x * double(sz)));
        return base[idx];
    }
};

// L1-cached tour edge array cur_sr[512] (2 KB!)
struct L1Aux : public StateAux {
    u32 csr[512]; // csr[k] = SR[pi[k] * st + pi[k+1]] for k = 0..N

    void init_l1(const Vi& pi, const Ctx& ctx) {
        init(pi, ctx.O_, ctx.Pi_, ctx.N);
        rebuild_csr(0, ctx.N, pi, ctx);
    }
    inline void rebuild_csr(int lo, int hi, const Vi& pi, const Ctx& ctx) noexcept {
        const u32* sr = ctx.SR.data();
        const int st = ctx.st;
        for (int t = lo; t <= hi; ++t) csr[t] = sr[pi[t] * st + pi[t + 1]];
    }
    inline void apply_rot_l1(Vi& pi, int i, int j, int k, const Ctx& ctx) noexcept {
        int L2 = k - j;
        apply_rot(pi, i, j, k, ctx.O_, ctx.Pi_);
        std::rotate(csr + i + 1, csr + j + 1, csr + k + 1);
        const u32* sr = ctx.SR.data();
        const int st = ctx.st;
        csr[i] = sr[pi[i] * st + pi[i + 1]];
        csr[i + L2] = sr[pi[i + L2] * st + pi[i + L2 + 1]];
        csr[k] = sr[pi[k] * st + pi[k + 1]];
    }
    inline void apply_swp_l1(Vi& pi, int a, int b, const Ctx& ctx) noexcept {
        apply_swp(pi, a, b, ctx.O_, ctx.Pi_);
        const u32* sr = ctx.SR.data();
        const int st = ctx.st;
        csr[a - 1] = sr[pi[a - 1] * st + pi[a]];
        csr[a]     = sr[pi[a] * st + pi[a + 1]];
        csr[b - 1] = sr[pi[b - 1] * st + pi[b]];
        csr[b]     = sr[pi[b] * st + pi[b + 1]];
    }
    inline void apply_eq4_l1(Vi& pi, int a, int b, int L, const Ctx& ctx) noexcept {
        for (int i = 0; i < L; ++i) std::swap(pi[a + i], pi[b + i]);
        rebuild(a, b + L - 1, pi, ctx.O_, ctx.Pi_);
        for (int i = 0; i < L - 1; ++i) std::swap(csr[a + i], csr[b + i]);
        const u32* sr = ctx.SR.data();
        const int st = ctx.st;
        csr[a - 1]     = sr[pi[a - 1] * st + pi[a]];
        csr[a + L - 1] = sr[pi[a + L - 1] * st + pi[a + L]];
        csr[b - 1]     = sr[pi[b - 1] * st + pi[b]];
        csr[b + L - 1] = sr[pi[b + L - 1] * st + pi[b + L]];
    }
    // 3-Cycle Node Swap (a < b < c, non-adjacent: a+1 < b && b+1 < c), dir=0: (a,b,c)<-(w,u,v); dir=1: (a,b,c)<-(v,w,u)
    inline void apply_cyc3_l1(Vi& pi, int a, int b, int c, int dir, const Ctx& ctx) noexcept {
        int u = pi[a], v = pi[b], w = pi[c];
        int x = (dir == 0) ? w : v;
        int y = (dir == 0) ? u : w;
        int z = (dir == 0) ? v : u;
        pi[a] = x; pi[b] = y; pi[c] = z;
        pos[x] = a; pos[y] = b; pos[z] = c;
        i64 dO1 = ctx.O_[x] - ctx.O_[u], dP1 = ctx.Pi_[x] - ctx.Pi_[u];
        for (int t = a; t < b; ++t) { pO[t] += dO1; pP[t] += dP1; }
        i64 dO2 = dO1 + (ctx.O_[y] - ctx.O_[v]), dP2 = dP1 + (ctx.Pi_[y] - ctx.Pi_[v]);
        for (int t = b; t < c; ++t) { pO[t] += dO2; pP[t] += dP2; }
        const u32* sr = ctx.SR.data();
        const int st = ctx.st;
        csr[a - 1] = sr[pi[a - 1] * st + x]; csr[a] = sr[x * st + pi[a + 1]];
        csr[b - 1] = sr[pi[b - 1] * st + y]; csr[b] = sr[y * st + pi[b + 1]];
        csr[c - 1] = sr[pi[c - 1] * st + z]; csr[c] = sr[z * st + pi[c + 1]];
    }
};

// O(1) primitives using L1 cur_sr[512]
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

static inline i64 cyc3_dC(const StateAux& aux, const Ctx& ctx, const Vi& pi, int a, int b, int c, int dir) noexcept {
    int u = pi[a], v = pi[b], w = pi[c];
    int x = (dir == 0) ? w : v, y = (dir == 0) ? u : w, z = (dir == 0) ? v : u;
    i64 O1 = aux.pO[b - 1] - aux.pO[a], P1 = aux.pP[b - 1] - aux.pP[a];
    i64 O2 = aux.pO[c - 1] - aux.pO[b], P2 = aux.pP[c - 1] - aux.pP[b];
    i64 Ou = ctx.O_[u], Ov = ctx.O_[v], Ow = ctx.O_[w];
    i64 Pu = ctx.Pi_[u], Pv = ctx.Pi_[v], Pw = ctx.Pi_[w];
    i64 Ox = ctx.O_[x], Oy = ctx.O_[y], Oz = ctx.O_[z];
    i64 Px = ctx.Pi_[x], Py = ctx.Pi_[y], Pz = ctx.Pi_[z];
    return (Ox - Ou) * P1 - O1 * (Px - Pu)
         + O2 * (Pz - Pw) - (Oz - Ow) * P2
         + (Ox * Py + Ox * Pz + Oy * Pz) - (Ou * Pv + Ou * Pw + Ov * Pw);
}

static inline bool feas_cyc3(const Ctx& ctx, const Vi& pi, int a, int b, int c, int dir) noexcept {
    int u = pi[a], v = pi[b], w = pi[c];
    int x = (dir == 0) ? w : v, y = (dir == 0) ? u : w, z = (dir == 0) ? v : u;
    // Interval check (0-shift on M1 and M2!)
    if (a < ctx.L[x] || a > ctx.Rb[x] || b < ctx.L[y] || b > ctx.Rb[y] || c < ctx.L[z] || c > ctx.Rb[z]) return false;
    if (!ctx.has_dag) return true;
    const auto &ax = ctx.anc[x], &ay = ctx.anc[y];
    const auto &dy = ctx.desc[y], &dz = ctx.desc[z];
    if (ax.test(y) || ax.test(z) || ay.test(z)) return false;
    for (int t = a + 1; t < b; ++t) { int m = pi[t]; if (ax.test(m) || dy.test(m) || dz.test(m)) return false; }
    for (int t = b + 1; t < c; ++t) { int m = pi[t]; if (ax.test(m) || ay.test(m) || dz.test(m)) return false; }
    return true;
}

struct RunStats {
    u64 its = 0;
    u64 acc4 = 0, imp4 = 0;
    u64 accC3 = 0, impC3 = 0;
    double sa_sec = 0.0;
};

// Modes:
//   0 = V06_Base (no L1, 8-op, Ts=0.42)
//   1 = L1_8op   (L1 cur_sr + FlatCand, 8-op, Ts=0.42)
//   2 = L1_9op4  (L1 + Eq4 L in {2..4}, Ts=0.42)
//   3 = L1_9op6  (L1 + Eq4 L in {2..6}, Ts=0.42)
//   4 = L1_10op  (L1 + Eq4{2..4} + 3-Cycle + Dir3Opt i=0, Ts=0.42)
//   5 = L1_8op_HM (L1 + 8-op + 2-Stage Hot-Melt 0.85->0.35 [15%] -> 0.004 [85%])
//   6 = L1_10op_HM (L1 + 10-op + 2-Stage Hot-Melt)
template <bool USE_L1>
static RunStats run_sa_engine(const Ctx& ctx, const FlatCandLists& fc, Vi& pi, EvalMetrics& cur,
                              Vi& bpi, EvalMetrics& bm, const Vi& fb_pi, const EvalMetrics& fb_m,
                              Rng& r, double end_s, int cfg_mode) {
    RunStats st_out;
    const int N = ctx.N;
    if (N <= 1 || ctx.mov.empty()) return st_out;
    double s0 = ctx.elap(), bud = end_s - s0;
    if (bud <= 0.005 || s0 >= TL) return st_out;

    const bool en_eq4 = (cfg_mode == 2 || cfg_mode == 3 || cfg_mode == 4 || cfg_mode == 6);
    const int eq4_maxL = (cfg_mode == 3) ? 6 : 4;
    const bool en_cyc3 = (cfg_mode == 4 || cfg_mode == 6);
    const bool en_i0 = (cfg_mode == 4 || cfg_mode == 6);
    const bool hot_melt = (cfg_mode == 5 || cfg_mode == 6);

    L1Aux aux; aux.init_l1(pi, ctx);
    i64 B = ctx.data.B;
    bool uo = (ctx.rho_B >= 0.65 || cur.cost > (B * 88) / 100);
    double eps0 = uo ? ((ctx.rho_B > 0.92) ? 0.040 : 0.025) : 0.0;
    i64 cap0 = uo ? (B + i64(double(B) * eps0)) : B;

    double dmed = 0.0;
    auto tp = ctx.calib_T(pi, aux, cur, cap0, r, 0.42, 0.0045, dmed);
    double qg0 = max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
    double eff_dmed = max(dmed, max(10.0 / qg0, 0.0003));
    double T0 = hot_melt ? (0.85 * eff_dmed) : tp.first;
    double Tm = 0.35 * eff_dmed;
    double T1 = hot_melt ? max(1e-8, 0.0040 * eff_dmed) : tp.second;
    double trat = T1 / T0, r1 = Tm / T0, r2 = T1 / Tm;
    double T = T0, inv_T = 1.0 / T, cut = -12.0 * T;

    double lam_B = clamp(max(2.0, 4.0 * (dmed / 0.005)), 2.0, 40.0), eps = eps0, mu_B = uo ? (0.5 * T) : 0.0;
    i64 ccap = cap0; bool tight = !uo;
    auto cpen = [&](i64 c) noexcept { return (!uo || c <= B) ? 0.0 : (lam_B * double(c - B) * ctx.inv_B + mu_B); };

    double c_pen = cpen(cur.cost), c_eff = cur.F - c_pen;
    double c_qg = max(1e-12, ctx.Q_sum + double(cur.G_int) * 1e-3), iqg = 1.0 / c_qg;
    int wpos[512], nw = 0;
    double tw = ctx.refresh_weak(pi, iqg, wpos, nw);
    int nm = int(ctx.mov.size()), max_ch = max(2, min(N / 2, N - 1));

    const int NOPS = en_cyc3 ? 10 : (en_eq4 ? 9 : 8);
    const double fl[10] = {0.03, 0.17, 0.15, 0.05, 0.04, 0.06, 0.06, 0.04, 0.02, 0.02};
    const double mx[10] = {0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12, 0.16, 0.14};
    double ow[10]       = {0.06, 0.24, 0.20, 0.09, 0.05, 0.11, 0.10, 0.06, 0.05, 0.04};
    if (NOPS == 8) { ow[0]=0.07; ow[1]=0.26; ow[2]=0.20; ow[3]=0.10; ow[4]=0.06; ow[5]=0.13; ow[6]=0.11; ow[7]=0.07; }
    else if (NOPS == 9) { ow[0]=0.06; ow[1]=0.25; ow[2]=0.20; ow[3]=0.09; ow[4]=0.06; ow[5]=0.12; ow[6]=0.10; ow[7]=0.06; ow[8]=0.06; }

    u32 cdf[10];
    auto reb_cdf = [&]() {
        double s = 0.0; for (int i = 0; i < NOPS; ++i) s += ow[i];
        u32 a = 0;
        for (int i = 0; i < NOPS - 1; ++i) { a += u32(std::llround((ow[i] / s) * 1024.0)); cdf[i] = min<u32>(1023U, a); }
        cdf[NOPS - 1] = 1024U;
    };
    reb_cdf();
    u32 otr[10] = {0}, oac[10] = {0}, oim[10] = {0};
    double ogn[10] = {0.0};
    u64 it = 0; u32 wa = 0, wf = 0;
    const u32* SR = ctx.SR.data();
    const int st = ctx.st;

    while (true) {
        if ((it & 2047ULL) == 0ULL) {
            double ns = ctx.elap();
            if (ns >= end_s || ns >= TL) break;
            double pr = min(1.0, (ns - s0) / bud);
            if (hot_melt) {
                if (pr < 0.15) T = T0 * std::pow(r1, pr / 0.15);
                else T = Tm * std::pow(r2, (pr - 0.15) / 0.85);
            } else {
                T = T0 * std::pow(trat, pr);
            }
            inv_T = 1.0 / T; cut = -12.0 * T;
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
                            if constexpr (USE_L1) aux.rebuild_csr(0, N, pi, ctx);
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
                    double rv[10], gv[10], sr = 0.0, sg = 0.0;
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
        u32 pre_x1 = 0, pre_x2 = 0, pre_x3 = 0;
        uint8_t pre_mask = 0; // bit 0: x1=(pi[i],pi[j+1]), bit 1: x2=(pi[k],pi[i+1]), bit 2: x3=(pi[j],pi[k+1])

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
            if constexpr (USE_L1) {
                u32 csz = od ? fc.out_sz[u] : fc.in_sz[u];
                if (csz > 0) {
                    FlatCand c = od ? fc.pick_out(u, r) : fc.pick_in(u, r);
                    int v = c.v, a = aux.pos[u], p = aux.pos[v]; u32 sub = r.u(100);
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
            } else {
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
            }
        } else if (oid == 2 && N >= 3) {
            if (en_i0 && r.u(16) == 0) {
                // Dir3Opt i=0 patch: move prefix [1..j] after [j+1..k]
                if constexpr (USE_L1) {
                    if (fc.in_sz[pi[1]] > 0) {
                        FlatCand c2 = fc.pick_in(pi[1], r);
                        int k = aux.pos[c2.v];
                        if (k >= 2) {
                            int j = (k < N && fc.in_sz[pi[k + 1]] > 0 && r.u(2) == 0) ? aux.pos[fc.pick_in(pi[k + 1], r).v] : r.rng(1, k - 1);
                            if (j >= 1 && j < k) { mt = 1; mi = 0; mj = j; mk = k; pre_x1 = 0; pre_x2 = c2.sr; pre_mask = 3; }
                        }
                    }
                }
            } else if (r.u(4) != 0) {
                int i = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 2);
                if (i >= 1 && i <= N - 2) {
                    if constexpr (USE_L1) {
                        if (fc.out_sz[pi[i]] > 0) {
                            FlatCand c1 = fc.pick_out(pi[i], r);
                            int j = aux.pos[c1.v] - 1;
                            if (j > i && j < N) {
                                int k = -1; u32 cs = r.u(20);
                                if (cs < 10) {
                                    if (fc.in_sz[pi[i + 1]] > 0) { FlatCand c2 = fc.pick_in(pi[i + 1], r); k = aux.pos[c2.v]; pre_x1 = c1.sr; pre_x2 = c2.sr; pre_mask = 3; }
                                } else if (cs < 19) {
                                    if (fc.out_sz[pi[j]] > 0) { FlatCand c3 = fc.pick_out(pi[j], r); k = aux.pos[c3.v] - 1; pre_x1 = c1.sr; pre_x3 = c3.sr; pre_mask = 5; }
                                } else { k = N; pre_x1 = c1.sr; pre_x3 = 0; pre_mask = 5; }
                                if (k > j && k <= N) { mt = 1; mi = i; mj = j; mk = k; }
                            }
                        }
                    } else {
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
                }
            } else {
                int j = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 1);
                if constexpr (USE_L1) {
                    if (fc.out_sz[pi[j]] > 0) {
                        FlatCand c3 = fc.pick_out(pi[j], r);
                        int k = aux.pos[c3.v] - 1;
                        if (k > j && k <= N && fc.out_sz[pi[k]] > 0) {
                            FlatCand c2 = fc.pick_out(pi[k], r);
                            int i = aux.pos[c2.v] - 1;
                            if (i >= 0 && i < j) { mt = 1; mi = i; mj = j; mk = k; pre_x2 = c2.sr; pre_x3 = c3.sr; pre_mask = 6; }
                        }
                    }
                } else {
                    const auto& co = ctx.cand_out[pi[j]];
                    if (!co.empty()) {
                        int k = aux.pos[r.pick_cand(co)] - 1;
                        if (k > j && k <= N) {
                            const auto& co2 = ctx.cand_out[pi[k]];
                            if (!co2.empty()) { int i = aux.pos[r.pick_cand(co2)] - 1; if (i >= 0 && i < j) { mt = 1; mi = i; mj = j; mk = k; } }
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
                    bool ue = (r.u(2) == 0);
                    int p = -1;
                    if constexpr (USE_L1) {
                        int key = ue ? pi[a + Lb - 1] : pi[a];
                        if ((ue ? fc.out_sz[key] : fc.in_sz[key]) > 0) p = aux.pos[(ue ? fc.pick_out(key, r) : fc.pick_in(key, r)).v];
                    } else {
                        const auto& cl = ue ? ctx.cand_out[pi[a + Lb - 1]] : ctx.cand_in[pi[a]];
                        if (!cl.empty()) p = aux.pos[r.pick_cand(cl)];
                    }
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
            // Equal-Length Candidate-Guided Directed 4-Opt: L1 = L2 in {2..eq4_maxL}
            int L = r.rng(2, min(eq4_maxL, N / 3));
            int a0 = (nw > 0 && r.u(2) == 0) ? clamp(wpos[r.u(u32(nw))] + 1, 1, N - L + 1) : r.rng(1, N - L + 1);
            int b0 = -1;
            u32 m4 = r.u(4);
            if (m4 < 2 && a0 > 1 && fc.out_sz[pi[a0 - 1]] > 0) b0 = aux.pos[fc.pick_out(pi[a0 - 1], r).v];
            else if (m4 == 2 && a0 + L <= N && fc.in_sz[pi[a0 + L]] > 0) b0 = aux.pos[fc.pick_in(pi[a0 + L], r).v] - L + 1;
            if (b0 < 1 || b0 + L - 1 > N) { int lo = max(1, a0 - 32), hi = min(N - L + 1, a0 + 32); if (lo <= hi) b0 = r.rng(lo, hi); }
            if (b0 >= 1 && b0 + L - 1 <= N) {
                int a = min(a0, b0), b = max(a0, b0);
                if (a + L < b) { mt = 3; mi = a; mj = b; mk = L; }
            }
        } else if (oid == 9 && N >= 6) {
            // Candidate-Guided 3-Cycle Node Swap (a < b < c, non-adjacent: a+1 < b && b+1 < c, 0-shift!)
            int p1 = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : aux.pos[ctx.mov[r.u(u32(nm))]];
            int p2 = -1, p3 = -1;
            if (p1 > 1 && fc.out_sz[pi[p1 - 1]] > 0) p2 = aux.pos[fc.pick_out(pi[p1 - 1], r).v];
            else if (p1 < N && fc.in_sz[pi[p1 + 1]] > 0) p2 = aux.pos[fc.pick_in(pi[p1 + 1], r).v];
            if (p2 > 1 && p2 != p1 && fc.out_sz[pi[p2 - 1]] > 0) p3 = aux.pos[fc.pick_out(pi[p2 - 1], r).v];
            else if (p2 >= 1 && p2 < N && p2 != p1 && fc.in_sz[pi[p2 + 1]] > 0) p3 = aux.pos[fc.pick_in(pi[p2 + 1], r).v];
            if (p2 < 1 || p2 == p1) p2 = clamp(p1 + r.rng(-32, 32), 1, N);
            if (p3 < 1 || p3 == p1 || p3 == p2) p3 = clamp(p2 + r.rng(-32, 32), 1, N);
            int a = p1, b = p2, c = p3;
            if (a > b) swap(a, b);
            if (b > c) swap(b, c);
            if (a > b) swap(a, b);
            if (a >= 1 && c <= N && a + 1 < b && b + 1 < c) {
                // Choose cycle direction that puts pi[p2] into p1 (or random if ambiguous)
                int dir = int(r.next_u64() & 1ULL);
                if (a == p1) dir = (c == p2) ? 0 : 1;
                else if (b == p1) dir = (a == p2) ? 0 : 1;
                else if (c == p1) dir = (b == p2) ? 0 : 1;
                int u = pi[a], v = pi[b], w = pi[c];
                int x = (dir == 0) ? w : v, y = (dir == 0) ? u : w, z = (dir == 0) ? v : u;
                if (a >= ctx.L[x] && a <= ctx.Rb[x] && b >= ctx.L[y] && b <= ctx.Rb[y] && c >= ctx.L[z] && c <= ctx.Rb[z]) {
                    mt = 4; mi = a; mj = b; mk = c; ml = dir;
                }
            }
        }

        if (mt == 0) continue;

        i64 dC = (mt == 1) ? ctx.rot_dC(aux, mi, mj, mk)
               : (mt == 2) ? ctx.swp_dC(aux, pi, mi, mj)
               : (mt == 3) ? eq4_dC(aux, mi, mj, mk)
                           : cyc3_dC(aux, ctx, pi, mi, mj, mk, ml);
        i64 nc = cur.cost + dC;
        if (nc > ccap) continue;

        i64 dG = 0, dE = 0;
        if (mt == 1) {
            if constexpr (USE_L1) {
                u32 x1 = (pre_mask & 1) ? pre_x1 : SR[pi[mi] * st + pi[mj + 1]];
                u32 x2 = (pre_mask & 2) ? pre_x2 : SR[pi[mk] * st + pi[mi + 1]];
                u32 x3 = (pre_mask & 4) ? pre_x3 : SR[pi[mj] * st + pi[mk + 1]];
                u32 y1 = aux.csr[mi], y2 = aux.csr[mj], y3 = aux.csr[mk];
                dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U));
                dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U));
            } else {
                ctx.rot_dGE(pi, mi, mj, mk, dG, dE);
            }
        } else if (mt == 2) {
            if constexpr (USE_L1) {
                int u = pi[mi], v = pi[mj];
                u32 x1 = SR[pi[mi - 1] * st + v], x2 = SR[v * st + pi[mi + 1]];
                u32 x3 = SR[pi[mj - 1] * st + u], x4 = SR[u * st + pi[mj + 1]];
                u32 y1 = aux.csr[mi - 1], y2 = aux.csr[mi], y3 = aux.csr[mj - 1], y4 = aux.csr[mj];
                dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
                dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
            } else {
                ctx.swp_dGE(pi, mi, mj, dG, dE);
            }
        } else if (mt == 3) {
            int a = mi, b = mj, L = mk;
            u32 x1 = SR[pi[a - 1] * st + pi[b]], x2 = SR[pi[b + L - 1] * st + pi[a + L]];
            u32 x3 = SR[pi[b - 1] * st + pi[a]], x4 = SR[pi[a + L - 1] * st + pi[b + L]];
            u32 y1 = aux.csr[a - 1], y2 = aux.csr[a + L - 1], y3 = aux.csr[b - 1], y4 = aux.csr[b + L - 1];
            dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
            dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
        } else {
            int a = mi, b = mj, c = mk, dir = ml;
            int u = pi[a], v = pi[b], w = pi[c];
            int x = (dir == 0) ? w : v, y = (dir == 0) ? u : w, z = (dir == 0) ? v : u;
            u32 x1 = SR[pi[a - 1] * st + x], x2 = SR[x * st + pi[a + 1]];
            u32 x3 = SR[pi[b - 1] * st + y], x4 = SR[y * st + pi[b + 1]];
            u32 x5 = SR[pi[c - 1] * st + z], x6 = SR[z * st + pi[c + 1]];
            u32 y1 = aux.csr[a - 1], y2 = aux.csr[a], y3 = aux.csr[b - 1], y4 = aux.csr[b], y5 = aux.csr[c - 1], y6 = aux.csr[c];
            dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U) + (x5 >> 10U) + (x6 >> 10U))
               - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U) + (y5 >> 10U) + (y6 >> 10U));
            dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U) + (x5 & 1023U) + (x6 & 1023U))
               - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U) + (y5 & 1023U) + (y6 & 1023U));
        }

        double dG_d = double(dG) * 1e-3, np = cpen(nc);
        if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * ctx.inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) continue;

        i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
        double nr = ctx.calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
        if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;

        bool ok = (mt == 1) ? ctx.feas_rot(pi, mi, mj, mk)
                : (mt == 2) ? ctx.feas_swp(pi, mi, mj)
                : (mt == 3) ? feas_eq4(ctx, pi, mi, mj, mk)
                            : feas_cyc3(ctx, pi, mi, mj, mk, ml);
        if (!ok) continue;

        if (mt == 1) { if constexpr (USE_L1) aux.apply_rot_l1(pi, mi, mj, mk, ctx); else aux.apply_rot(pi, mi, mj, mk, ctx.O_, ctx.Pi_); }
        else if (mt == 2) { if constexpr (USE_L1) aux.apply_swp_l1(pi, mi, mj, ctx); else aux.apply_swp(pi, mi, mj, ctx.O_, ctx.Pi_); }
        else if (mt == 3) { aux.apply_eq4_l1(pi, mi, mj, mk, ctx); ++st_out.acc4; if (dF > T) ++st_out.imp4; }
        else { aux.apply_cyc3_l1(pi, mi, mj, mk, ml, ctx); ++st_out.accC3; if (dF > T) ++st_out.impC3; }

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
    st_out.its = it;
    st_out.sa_sec = max(1e-6, ctx.elap() - s0);
    return st_out;
}

int main(int argc, char** argv) {
    if (argc < 3) return 1;
    int mode = std::atoi(argv[2]);
    u64 seed_idx = (argc >= 4) ? u64(std::atoi(argv[3])) : 0ULL;
    ProblemData data = read_instance_file(argv[1]);
    Ctx ctx(data); ctx.preprocess();
    Rng r(0x20262291CAFEBEEFULL ^ (seed_idx * 0x9E3779B97F4A7C15ULL));

    // v07 pipeline flag (argv[4] = "g70" | "g85"): no eject25, G_ap floor, g_init_ref variant for Hungarian #1
    const bool v07p = (argc >= 5);
    const bool g85 = v07p && std::string(argv[4]) == "g85";
    const double g_orig = ctx.g_init_ref;              // = max(1, 0.70 * est_S), drives Beam avg_step_S (unchanged)
    double g_h1 = g_orig;                              // G_ref actually used by Hungarian #1
    if (g85) { g_h1 = max(1.0, (0.85 / 0.70) * g_orig); ctx.rebuild_candidates(g_h1); }
    double G_ap = 0.0;
    for (int u = 1; u <= ctx.N; ++u) { int v = ctx.match_next[u]; if (v >= 1) G_ap += double(ctx.SR[u * ctx.st + v] >> 10U) * 1e-3; }

    bool has_v = false; Vi bpi; EvalMetrics bm;
    auto reg = [&](Vi c, const EvalMetrics& m) { if (!has_v || m.F > bm.F) { has_v = true; bpi = std::move(c); bm = m; } };
    for (int m = 0; m < 30; ++m) { Vi c = ctx.build_c(m, r); if (ctx.iv_viol(c) == 0) { auto em = ctx.eval_ex(c); if (em.cost <= data.B) reg(std::move(c), em); } }
    auto bo = ctx.run_global_beam();
    if (bo.has_valid) reg(std::move(bo.best_valid), bo.best_valid_m);
    if (bo.has_near && (!has_v || bo.best_near_m.F > bm.F)) { Vi wp = std::move(bo.best_near); EvalMetrics wm; if (ctx.repair_feas(wp, wm, r, 0.035)) reg(std::move(wp), wm); }
    double g_seed = double(bm.G_int) * 1e-3;
    double pts_seed = calc_points(data, bm);
    if (v07p) {
        double g_ref = max(g_seed, 0.85 * G_ap);
        if (abs(g_ref - g_h1) / max(1.0, g_h1) > 0.05) ctx.rebuild_candidates(g_ref);
    } else if (abs(g_seed - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.05) ctx.rebuild_candidates(g_seed);

    FlatCandLists fc; fc.build(ctx);

    Vi cpi = bpi; EvalMetrics cm = bm;
    RunStats rs;
    if (mode == 7) {
        // 2-Start Equal-Time Portfolio: Run 1 (to 2.15s from Beam seed) + Run 2 (2.15s..4.24s from fresh hot start of Beam seed)
        Vi seed_pi = bpi; EvalMetrics seed_m = bm;
        rs = run_sa_engine<true>(ctx, fc, cpi, cm, bpi, bm, seed_pi, seed_m, r, 2.15, 2);
        Vi cpi2 = seed_pi; EvalMetrics cm2 = seed_m;
        RunStats rs2 = run_sa_engine<true>(ctx, fc, cpi2, cm2, bpi, bm, seed_pi, seed_m, r, 4.24, 2);
        rs.its += rs2.its; rs.sa_sec += rs2.sa_sec; rs.acc4 += rs2.acc4; rs.imp4 += rs2.imp4;
    } else {
        rs = (mode == 0)
            ? run_sa_engine<false>(ctx, fc, cpi, cm, bpi, bm, bpi, bm, r, 4.24, mode)
            : run_sa_engine<true>(ctx, fc, cpi, cm, bpi, bm, bpi, bm, r, 4.24, mode);
    }

    ctx.polish(bpi, bm);
    ctx.wdp(bpi, bm, 12, 0.15);
    ctx.polish(bpi, bm);
    if (!v07p && ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);
    if (TL - ctx.elap() > 0.12) {
        Vi c2 = bpi; EvalMetrics m2 = bm;
        ctx.run_sa(c2, m2, bpi, bm, bpi, bm, r, TL - 0.06, true, 0.16, 0.003);
        ctx.polish(bpi, bm);
    }

    if (v07p) {
        std::printf("%s | %s | pts=%.6f | seed=%.6f | gH1=%.0f gSeed=%.0f Gap85=%.0f gFin=%.0f | ok=%d\n",
                    argv[1], argv[4], calc_points(data, bm), pts_seed, g_h1, g_seed, 0.85 * G_ap,
                    double(bm.G_int) * 1e-3, int(ctx.verify_valid(bpi)));
        return 0;
    }

    const char* names[8] = {"M0_V06", "M1_L1_8", "M2_Eq4_4", "M3_Eq4_6", "M4_10op", "M5_HM_8", "M6_HM_10", "M7_2x2s"};
    std::printf("%s | %-8s | pts=%.6f | its=%6.2fM (%5.2fM/s) | a4=%5llu i4=%4llu aC3=%5llu iC3=%4llu | ok=%d\n",
                argv[1], names[mode], calc_points(data, bm),
                double(rs.its) * 1e-6, double(rs.its) * 1e-6 / rs.sa_sec,
                (unsigned long long)rs.acc4, (unsigned long long)rs.imp4,
                (unsigned long long)rs.accC3, (unsigned long long)rs.impC3,
                int(ctx.verify_valid(bpi)));
    return 0;
}
