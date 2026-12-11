#pragma once

#include <algorithm>
#include <array>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <utility>
#include <vector>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#else
#include <time.h>
#endif

#include "../../src/input.hpp"

namespace solver_detail {

using i64 = int64_t;
using u32 = uint32_t;
using u64 = uint64_t;
using Vi = std::vector<int>;
using Bs = std::bitset<512>;
using std::abs;
using std::clamp;
using std::fill;
using std::max;
using std::min;
using std::sort;
using std::swap;

inline double process_cpu_sec() noexcept {
#ifdef _WIN32
    FILETIME ct, et, kt, ut;
    if (GetProcessTimes(GetCurrentProcess(), &ct, &et, &kt, &ut)) {
        u64 k = (u64(kt.dwHighDateTime) << 32U) | u64(kt.dwLowDateTime);
        u64 u = (u64(ut.dwHighDateTime) << 32U) | u64(ut.dwLowDateTime);
        return double(k + u) * 1e-7;
    }
    return -1.0;
#else
    struct timespec ts;
    if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts) == 0) {
        return double(ts.tv_sec) + double(ts.tv_nsec) * 1e-9;
    }
    return -1.0;
#endif
}

// Process-level start times initialized before main() / read_input() (C++17 inline variables)
inline const std::chrono::steady_clock::time_point PROGRAM_WALL_START = std::chrono::steady_clock::now();
inline const double PROGRAM_CPU_START = process_cpu_sec();

inline double TL = 4.65;
inline double WALL_TL = 16.00;
static constexpr int K_SD = 14;
static constexpr int K_RC = 10;
static constexpr int K_RAW = 8;

class Rng {
public:
    explicit Rng(u64 seed) noexcept {
        u64 z = seed;
        for (int i = 0; i < 4; ++i) {
            z += 0x9E3779B97F4A7C15ULL;
            u64 x = z;
            x = (x ^ (x >> 30U)) * 0xBF58476D1CE4E5B9ULL;
            x = (x ^ (x >> 27U)) * 0x94D049BB133111EBULL;
            s_[i] = x ^ (x >> 31U);
        }
    }
    inline u64 next_u64() noexcept {
        u64 res = rotl(s_[1] * 5ULL, 7) * 9ULL, t = s_[1] << 17U;
        s_[2] ^= s_[0]; s_[3] ^= s_[1]; s_[1] ^= s_[2]; s_[0] ^= s_[3];
        s_[2] ^= t; s_[3] = rotl(s_[3], 45);
        return res;
    }
    inline u32 u(u32 b) noexcept { return u32((u64(u32(next_u64())) * b) >> 32U); }
    inline int rng(int lo, int hi) noexcept { return (lo >= hi) ? lo : (lo + int(u(u32(hi - lo + 1)))); }
    inline double dbl() noexcept { return double(next_u64() >> 11U) * (1.0 / 9007199254740992.0); }
    // Sharp candidate sampling: 20% uniform + 50% x^2 + 30% x^3
    inline int pick_cand(const Vi& cl) noexcept {
        u32 sz = u32(cl.size());
        if (sz <= 2U) return cl[u(sz)];
        u32 r10 = u(10U);
        if (r10 < 2U) return cl[u(sz)];
        double x = dbl(), p = (r10 < 7U) ? (x * x) : (x * x * x);
        return cl[min<u32>(sz - 1U, u32(p * double(sz)))];
    }
private:
    u64 s_[4];
    static inline u64 rotl(u64 x, int k) noexcept { return (x << k) | (x >> (64 - k)); }
};

struct EvalMetrics { i64 cost = 0, G_int = 0, E_int = 0; double F = -1e100; };

struct StateAux {
    Vi pos;
    std::vector<i64> pO, pP;

    void init(const Vi& pi, const i64* O_, const i64* Pi_, int N) {
        pos.assign(N + 1, 0);
        pO.assign(N + 1, 0);
        pP.assign(N + 1, 0);
        rebuild(1, N, pi, O_, Pi_);
    }
    inline void rebuild(int lo, int hi, const Vi& pi, const i64* O_, const i64* Pi_) noexcept {
        for (int t = lo; t <= hi; ++t) {
            int w = pi[t];
            pos[w] = t;
            pO[t] = pO[t - 1] + O_[w];
            pP[t] = pP[t - 1] + Pi_[w];
        }
    }
    inline void apply_rot(Vi& pi, int i, int j, int k, const i64* O_, const i64* Pi_) noexcept {
        std::rotate(pi.begin() + i + 1, pi.begin() + j + 1, pi.begin() + k + 1);
        rebuild(i + 1, k, pi, O_, Pi_);
    }
    inline void apply_swp(Vi& pi, int a, int b, const i64* O_, const i64* Pi_) noexcept {
        int u = pi[a], v = pi[b];
        pi[a] = v; pi[b] = u;
        pos[v] = a; pos[u] = b;
        i64 dO = O_[v] - O_[u], dP = Pi_[v] - Pi_[u];
        for (int t = a; t < b; ++t) { pO[t] += dO; pP[t] += dP; }
    }
};

inline double safe_log(double qg) noexcept { return std::log(qg > 1e-12 ? qg : 1e-12); }

inline void sr_diff3(const u32* sr, int st,
                     int a1, int b1, int a2, int b2, int a3, int b3,
                     int c1, int d1, int c2, int d2, int c3, int d3,
                     i64& dG, i64& dE) noexcept {
    u32 x1 = sr[a1 * st + b1], x2 = sr[a2 * st + b2], x3 = sr[a3 * st + b3];
    u32 y1 = sr[c1 * st + d1], y2 = sr[c2 * st + d2], y3 = sr[c3 * st + d3];
    dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U));
    dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U));
}

struct Ctx {
    const ProblemData& data;
    const i64 *O_, *Pi_, *Po_;
    int N, st;
    bool has_dag = false, lock_struct = false;
    double Q_sum = 0.0, inv_B = 1.0, avg_w = 0.0;

    std::vector<u32> SR;
    std::vector<Vi> adj, desc_list, valid_out, cand_out, cand_in;
    Vi base_in, topo, L, Rb, mov, match_next, sidx;
    std::vector<i64> SO, SP;
    std::vector<Bs> anc, desc;
    std::vector<double> sratio, srank, sr_s, ap_alpha, ap_beta;
    double ap_opt_w = 0.0, ap_iqg = 0.0, ap_ac = 1.0, ap_bd = 0.1;
    i64 C_lb = 0;
    double rho_B = 0.0, g_init_ref = 1.0, G_ap = 0.0;

    explicit Ctx(const ProblemData& d)
        : data(d), O_(d.O.data()), Pi_(d.p_in.data()), Po_(d.p_out.data()),
          N(d.N), st(d.N + 1), has_dag(d.M > 0), SR((d.N + 1) * (d.N + 1), 0U),
          adj(d.N + 1), desc_list(d.N + 1), valid_out(d.N + 1), cand_out(d.N + 1), cand_in(d.N + 1),
          base_in(d.N + 1, 0), L(d.N + 1, 1), Rb(d.N + 1, d.N), match_next(d.N + 1, 0),
          sidx(d.N + 1, 0), SO(d.N + 1, 0), SP(d.N + 1, 0),
          anc(d.N + 1), desc(d.N + 1), sratio(d.N + 1, 0.0), srank(d.N + 1, 0.0), sr_s(d.N + 1, 0.0) {
        inv_B = 1.0 / double(d.B);
        for (int i = 1; i <= N; ++i) { Q_sum += d.Q[i]; sratio[i] = double(O_[i]) / double(Pi_[i]); }
        for (int i = 1; i <= N; ++i) {
            int row = i * st;
            for (int j = 1; j <= N; ++j)
                SR[row + j] = (u32(std::llround(d.S[row + j] * 1000.0)) << 10U) | (u32(std::llround(d.R[row + j] * 1000.0)) & 1023U);
        }
    }

    static inline double wall_elap() noexcept {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - PROGRAM_WALL_START).count();
    }
    static inline double elap() noexcept {
        double w = wall_elap();
        if (w >= WALL_TL) return 1e9;
        double c = process_cpu_sec();
        return (c >= 0.0 && PROGRAM_CPU_START >= 0.0) ? (c - PROGRAM_CPU_START) : w;
    }
    inline double calc_F(i64 c, i64 g, i64 e) const noexcept {
        return safe_log(Q_sum + double(g) * 1e-3) - double(c) * inv_B - double(e) * 2e-6;
    }
    inline double ew(int u, int v, double inv_qg) const noexcept {
        u32 pk = SR[u * st + v];
        return double(pk >> 10U) * (1e-3 * inv_qg) - double(pk & 1023U) * 2e-6;
    }
    double refresh_weak(const Vi& pi, double inv_qg, int* wpos, int& nw) const noexcept {
        nw = 0;
        if (N <= 2) return -1e100;
        double ws[512], ev[512];
        int m = N - 1;
        for (int k = 1; k < N; ++k) { double w = ew(pi[k], pi[k + 1], inv_qg); ws[k - 1] = w; ev[k] = w; }
        int q = (m * 3) / 10;
        std::nth_element(ws, ws + q, ws + m);
        double tw = ws[q];
        if (wpos) for (int k = 1; k < N; ++k) if (ev[k] <= tw) wpos[nw++] = k;
        return tw;
    }
    inline int pviol(int u, int p) const noexcept { return (p < L[u] ? L[u] - p : 0) + (p > Rb[u] ? p - Rb[u] : 0); }
    inline double alpha_cost() const noexcept { double t = clamp((rho_B - 0.50) / 0.45, 0.0, 1.0); return 1.00 + 1.00 * t * t; }
    inline double beta_disp() const noexcept { double t = clamp((rho_B - 0.65) / 0.33, 0.0, 1.0); return 0.10 + 0.18 * t * t; }

    // Exact Smith-Band Displacement Cost D_meet(u, v) in O(log N)
    inline i64 disp_meet(int u, int v) const noexcept {
        int a = sidx[u], b = sidx[v], lo = min(a, b), hi = max(a, b);
        if (hi - lo <= 1) return 0;
        double ruv = double(O_[u] + O_[v]) / double(Pi_[u] + Pi_[v]);
        int l = lo, r = hi - 1, m = lo;
        while (l <= r) {
            int mid = (l + r) >> 1;
            if (sr_s[mid] <= ruv) { m = mid; l = mid + 1; } else r = mid - 1;
        }
        int ul = (a < b) ? u : v, uh = (a < b) ? v : u;
        i64 lc = (SO[m] - SO[lo]) * Pi_[ul] - O_[ul] * (SP[m] - SP[lo]);
        i64 rc = O_[uh] * (SP[hi - 1] - SP[m]) - (SO[hi - 1] - SO[m]) * Pi_[uh];
        return max<i64>(0, lc) + max<i64>(0, rc);
    }

    inline double cand_w(int u, int v, double inv_qg, double ac, double bd) const noexcept {
        double w = ew(u, v, inv_qg);
        if ((!has_dag || !desc[u].test(v)) && Rb[u] >= L[v]) {
            i64 dc = O_[u] * Pi_[v] - O_[v] * Pi_[u];
            if (dc > 0) w -= ac * double(dc) * inv_B;
            w -= (bd * ac) * double(disp_meet(u, v)) * inv_B;
        }
        return w;
    }

    inline int dcrit(int k, const Vi& rem_R) const noexcept {
        int c = 0;
        for (int d = 1; d < k; ++d) c += rem_R[d];
        for (int d = k; d <= N; ++d) { c += rem_R[d]; if (c >= d - k + 1) return d; }
        return N;
    }

    void preprocess() {
        Vi s_ord(N);
        for (int i = 0; i < N; ++i) s_ord[i] = i + 1;
        sort(s_ord.begin(), s_ord.end(), [&](int a, int b) {
            if (sratio[a] != sratio[b]) return sratio[a] < sratio[b];
            if (Pi_[a] != Pi_[b]) return Pi_[a] > Pi_[b];
            return a < b;
        });
        double inv_nm1 = (N > 1) ? (1.0 / double(N - 1)) : 0.0;
        for (int i = 0; i < N; ++i) {
            int u = s_ord[i], k = i + 1;
            sidx[u] = k;
            srank[u] = double(i) * inv_nm1;
            sr_s[k] = sratio[u];
            SO[k] = SO[k - 1] + O_[u];
            SP[k] = SP[k - 1] + Pi_[u];
        }

        topo.reserve(N);
        if (has_dag) {
            for (const auto& e : data.edges) { adj[e.first].push_back(e.second); ++base_in[e.second]; }
            Vi id = base_in;
            for (int i = 1; i <= N; ++i) if (id[i] == 0) topo.push_back(i);
            for (std::size_t h = 0; h < topo.size(); ++h)
                for (int v : adj[topo[h]]) if (--id[v] == 0) topo.push_back(v);
            for (int u : topo) for (int v : adj[u]) { anc[v].set(u); anc[v] |= anc[u]; }
            for (int i = N - 1; i >= 0; --i) {
                int u = topo[i];
                for (int v : adj[u]) { desc[u].set(v); desc[u] |= desc[v]; }
            }
            for (int u = 1; u <= N; ++u) {
                desc_list[u].reserve(desc[u].count());
                for (int v = 1; v <= N; ++v) if (desc[u].test(v)) desc_list[u].push_back(v);
            }
        } else for (int i = 1; i <= N; ++i) topo.push_back(i);

        for (int i = 1; i <= N; ++i) {
            L[i] = max(1, data.l[i]); Rb[i] = min(N, data.r[i]);
            if (has_dag) { L[i] = max(L[i], int(anc[i].count()) + 1); Rb[i] = min(Rb[i], N - int(desc[i].count())); }
        }

        Vi cnt(N + 2, 0);
        bool ch = true;
        for (int g = 0; ch && g < N + 5; ++g) {
            ch = false;
            if (has_dag) {
                for (int u : topo) for (int v : adj[u]) if (L[u] + 1 > L[v]) { L[v] = L[u] + 1; ch = true; }
                for (int i = N - 1; i >= 0; --i) {
                    int u = topo[i], ru = Rb[u];
                    for (int v : adj[u]) ru = min(ru, Rb[v] - 1);
                    if (ru < Rb[u]) { Rb[u] = ru; ch = true; }
                }
            }
            fill(cnt.begin(), cnt.end(), 0);
            for (int i = 1; i <= N; ++i) ++cnt[clamp(Rb[i], 1, N)];
            for (int p = 1, c = 0; p < N; ++p) { c += cnt[p]; if (c == p) for (int y = 1; y <= N; ++y) if (Rb[y] > p && L[y] <= p) { L[y] = p + 1; ch = true; } }
            fill(cnt.begin(), cnt.end(), 0);
            for (int i = 1; i <= N; ++i) ++cnt[clamp(L[i], 1, N)];
            for (int p = N, c = 0; p > 1; --p) { c += cnt[p]; if (c == N - p + 1) for (int y = 1; y <= N; ++y) if (L[y] < p && Rb[y] >= p) { Rb[y] = p - 1; ch = true; } }
        }

        auto calc_aw = [&]() { double sw = 0.0; for (int i = 1; i <= N; ++i) sw += double(Rb[i] - L[i] + 1); return N > 0 ? sw / double(N) : 0.0; };
        avg_w = calc_aw();

        // Conditional Enhanced Domain Propagation (Rb[u] < L[v] feedback + Sub-interval Hall [a,b], cap 25ms)
        std::vector<Bs> pAnc = anc, pDesc = desc;
        if (N >= 4 && (has_dag || avg_w < 0.60 * double(N))) {
            double dl = min(TL - 1.0, elap() + 0.025);
            Vi ord(N), rcnt(N + 2, 0);
            for (int i = 0; i < N; ++i) ord[i] = i + 1;
            for (int it = 0; it < 6 && elap() < dl; ++it) {
                Vi bL = L, bR = Rb;
                bool any = false, addp = false;
                for (int u = 1; u <= N; ++u) {
                    int ru = Rb[u];
                    for (int v = 1; v <= N; ++v) if (u != v && ru < L[v] && !pDesc[u].test(v)) { pDesc[u].set(v); pAnc[v].set(u); addp = any = true; }
                }
                if (addp) {
                    sort(ord.begin(), ord.end(), [&](int a, int b) { return L[a] != L[b] ? L[a] < L[b] : Rb[a] < Rb[b]; });
                    for (int sw = 0; sw < 2; ++sw) {
                        for (int u : ord) for (int v = 1; v <= N; ++v) if (pDesc[u].test(v)) pAnc[v] |= pAnc[u];
                        for (int i = N - 1; i >= 0; --i) { int u = ord[i]; for (int v = 1; v <= N; ++v) if (pDesc[u].test(v)) pDesc[u] |= pDesc[v]; }
                    }
                }
                for (int i = 1; i <= N; ++i) {
                    int nl = int(pAnc[i].count()) + 1, nr = N - int(pDesc[i].count());
                    if (nl > L[i]) { L[i] = nl; any = true; }
                    if (nr < Rb[i]) { Rb[i] = nr; any = true; }
                }
                for (int u = 1; u <= N; ++u) for (int v = 1; v <= N; ++v) if (pDesc[u].test(v)) {
                    if (L[u] + 1 > L[v]) { L[v] = L[u] + 1; any = true; }
                    if (Rb[v] - 1 < Rb[u]) { Rb[u] = Rb[v] - 1; any = true; }
                }
                for (int a = 1; a <= N && elap() < dl; ++a) {
                    fill(rcnt.begin() + a, rcnt.begin() + N + 1, 0);
                    for (int i = 1; i <= N; ++i) if (L[i] >= a) ++rcnt[clamp(Rb[i], a, N)];
                    for (int b = a, c = 0; b <= N; ++b) {
                        c += rcnt[b];
                        if (c == b - a + 1 && (a > 1 || b < N)) {
                            for (int y = 1; y <= N; ++y) {
                                int ly = L[y], ry = Rb[y];
                                if (ly >= a && ry <= b) continue;
                                if (ly >= a && ly <= b && ry > b) { L[y] = b + 1; any = true; }
                                else if (ry >= a && ry <= b && ly < a) { Rb[y] = a - 1; any = true; }
                            }
                        }
                    }
                }
                bool ok = true;
                for (int i = 1; i <= N; ++i) if (L[i] > Rb[i]) { ok = false; break; }
                if (!ok) { L = std::move(bL); Rb = std::move(bR); break; }
                if (!any) break;
            }
            avg_w = calc_aw();
        }

        i64 c80 = 0;
        for (int u = 1; u <= N; ++u) {
            int row = u * st;
            for (int v = 1; v <= N; ++v) if (u != v && (SR[row + v] >> 10U) > 80000U) ++c80;
        }
        double frac_s80 = (N > 1) ? (double(c80) / double(N * (N - 1))) : 1.0;
        std::vector<i64> o_tmp(O_ + 1, O_ + N + 1), p_tmp(Pi_ + 1, Pi_ + N + 1);
        sort(o_tmp.begin(), o_tmp.end());
        sort(p_tmp.begin(), p_tmp.end());
        int i50 = (N - 1) / 2, i95 = (95 * (N - 1)) / 100;
        bool is_dense = (has_dag && avg_w < 0.25 * double(N));
        bool is_sparse = (frac_s80 < 0.025 && avg_w < 0.55 * double(N));
        bool is_ht = (N >= 2) && (o_tmp[i95] > 8 * max<i64>(1, o_tmp[i50]) || p_tmp[i95] > 8 * max<i64>(1, p_tmp[i50]));
        lock_struct = is_dense || is_sparse || is_ht;

        mov.reserve(N);
        for (int i = 1; i <= N; ++i) if (L[i] < Rb[i]) mov.push_back(i);

        i64 sp = 0, cc = 0, cv = 0;
        for (int i = 1; i <= N; ++i) { sp += Pi_[i]; cc += Po_[i] * O_[i]; }
        cc += data.L0 * sp;
        for (int i = 1; i <= N; ++i) {
            const auto &di = pDesc[i], &ai = pAnc[i];
            int li = L[i], ri = Rb[i];
            for (int j = i + 1; j <= N; ++j) {
                int lj = L[j], rj = Rb[j];
                bool ibj = di.test(j) || (ri < lj), jbi = ai.test(j) || (rj < li);
                if (ibj) cv += O_[i] * Pi_[j];
                else if (jbi) cv += O_[j] * Pi_[i];
                else cv += min(O_[i] * Pi_[j], O_[j] * Pi_[i]);
                if (!jbi && max(li + 1, lj) <= min(ri + 1, rj) && (di & pAnc[j]).none()) valid_out[i].push_back(j);
                if (!ibj && max(lj + 1, li) <= min(rj + 1, ri) && (pDesc[j] & ai).none()) valid_out[j].push_back(i);
            }
        }
        C_lb = cc + cv;
        rho_B = double(C_lb) * inv_B;

        double est_S = 0.0;
        for (int u = 1; u <= N; ++u) {
            i64 bs = 0;
            for (int v : valid_out[u]) bs = max(bs, i64(SR[u * st + v] >> 10U));
            est_S += double(bs) * 1e-3;
        }
        g_init_ref = max(1.0, 0.7 * est_S);
        rebuild_candidates(g_init_ref);
    }

    // Hungarian O(N^3) on SmithDisp + 3-Channel Round-Robin Interleaved Hybrid Candidates
    void rebuild_candidates(double G_ref) {
        double inv_qg = 1.0 / max(10.0, Q_sum + G_ref), ac = alpha_cost(), bd = beta_disp();
        int sz = N + 1;
        const double INF = std::numeric_limits<double>::infinity();
        std::vector<double> C(sz * sz, INF);
        double maw = 0.0;
        for (int u = 1; u <= N; ++u) {
            double* row = C.data() + (u - 1) * sz;
            for (int v : valid_out[u]) {
                double w = cand_w(u, v, inv_qg, ac, bd);
                row[v - 1] = -w;
                maw = max(maw, abs(w));
            }
        }
        const double BIG = max(100.0, 50.0 * maw * double(N));
        for (double& x : C) if (!std::isfinite(x)) x = BIG;

        bool as = false, ae = false;
        for (int i = 1; i <= N; ++i) {
            if (Rb[i] == N) { C[(i - 1) * sz + N] = 0.0; ae = true; }
            if (L[i] == 1) { C[N * sz + (i - 1)] = 0.0; as = true; }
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

        ap_alpha.assign(sz + 1, 0.0);
        ap_beta.assign(sz + 1, 0.0);
        ap_opt_w = 0.0;
        for (int i = 1; i <= sz; ++i) { ap_alpha[i] = -up[i]; ap_beta[i] = -vp[i]; ap_opt_w += ap_alpha[i] + ap_beta[i]; }
        ap_iqg = inv_qg; ap_ac = ac; ap_bd = bd;
        match_next.assign(N + 1, 0);
        double ap_g = 0.0;
        for (int j = 1; j <= N; ++j) {
            int r = pc[j];
            if (r >= 1 && r <= N && C[(r - 1) * sz + (j - 1)] < BIG * 0.5) {
                match_next[r] = j;
                ap_g += double(SR[r * st + j] >> 10U) * 1e-3;
            }
        }
        if (G_ap <= 0.0) G_ap = ap_g;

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
            // Round-robin interleave so quadratic biased sampling never starves RC or Pure Raw channels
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
            for (int v : valid_out[u]) {
                double cij = rp[v - 1];
                sdb.push_back({cij, v});
                rcb.push_back({cij - ui - vp[v], v});
                rawb.push_back({-ew(u, v, inv_qg), v});
                vin[v].push_back(u);
            }
            merge_3ch(sdb, rcb, rawb, cand_out[u], mk, ++ts);
        }
        for (int v = 1; v <= N; ++v) {
            double vj = vp[v]; sdb.clear(); rcb.clear(); rawb.clear();
            for (int u : vin[v]) {
                double cij = C[(u - 1) * sz + (v - 1)];
                sdb.push_back({cij, u});
                rcb.push_back({cij - up[u] - vj, u});
                rawb.push_back({-ew(u, v, inv_qg), u});
            }
            merge_3ch(sdb, rcb, rawb, cand_in[v], mk, ++ts);
        }
    }

    EvalMetrics eval_ex(const Vi& pi) const noexcept {
        EvalMetrics m; i64 t = data.L0;
        for (int k = 1; k <= N; ++k) { int a = pi[k]; m.cost += Pi_[a] * t + Po_[a] * O_[a]; t += O_[a]; }
        const u32* sr = SR.data();
        for (int k = 1; k < N; ++k) { u32 pk = sr[pi[k] * st + pi[k + 1]]; m.G_int += i64(pk >> 10U); m.E_int += i64(pk & 1023U); }
        m.F = calc_F(m.cost, m.G_int, m.E_int);
        return m;
    }

    int iv_viol(const Vi& pi) const noexcept { int v = 0; for (int k = 1; k <= N; ++k) v += pviol(pi[k], k); return v; }

    bool verify_valid(const Vi& pi) const noexcept {
        if (int(pi.size()) < N + 1) return false;
        Vi pos(N + 1, 0);
        for (int k = 1; k <= N; ++k) { int u = pi[k]; if (u < 1 || u > N || pos[u] || k < data.l[u] || k > data.r[u]) return false; pos[u] = k; }
        for (const auto& e : data.edges) if (!(pos[e.first] < pos[e.second])) return false;
        i64 t = data.L0, c = 0;
        for (int k = 1; k <= N; ++k) { int a = pi[k]; c += Pi_[a] * t + Po_[a] * O_[a]; t += O_[a]; }
        return c <= data.B;
    }

    // ==================== Phase 1: Unified 30-Seed Constructive ====================

    Vi build_c(int mode, Rng& r) const {
        Vi pi(N + 2, 0), id = base_in, av, rem(N + 2, 0);
        std::vector<uint8_t> unp;
        std::vector<i64> cO, cP;
        av.reserve(N);
        const bool is_sid = (mode <= 1);
        if (is_sid) { unp.assign(N + 1, 1); cO.assign(N + 1, 0); cP.assign(N + 1, 0); }

        for (int i = 1; i <= N; ++i) {
            if (id[i] == 0) av.push_back(i);
            ++rem[clamp(Rb[i], 1, N)];
            if (is_sid) {
                i64 so = O_[i], sp = Pi_[i];
                if (has_dag) for (int x = 1; x <= N; ++x) if (anc[i].test(x)) { so += O_[x]; sp += Pi_[x]; }
                cO[i] = so; cP[i] = sp;
            }
        }

        double w_sm = 1.0, w_g = 0.0, w_u = 0.0, nz = 0.0, hgb = 0.0, hgc = 1.0;
        if (mode == 8) { w_sm = 0.30; hgb = 1.00; hgc = 1.0; }
        else if (mode == 9) { w_sm = 0.85; hgb = 1.20; hgc = 1.0; nz = 0.03; }
        else if (mode == 10) { w_sm = 1.80; hgb = 0.60; hgc = 0.8; nz = 0.04; }
        else if (mode >= 11 && mode < 20) { w_g = 0.15 * r.dbl(); w_u = 0.15 * r.dbl(); nz = 0.02 * double(mode - 10); }
        else if (mode >= 20) { w_sm = r.dbl(); w_g = r.dbl() * 1.5; w_u = r.dbl() * 0.6; nz = 0.08 * r.dbl(); }

        double qs = 1.0 / max(100.0, Q_sum + 25.0 * double(N)), ies = 1.0 / max(1e-4, 50.0 * qs);
        double ac = alpha_cost(), bd = beta_disp();
        int prev = 0;

        for (int k = 1; k <= N; ++k) {
            int dc = dcrit(k, rem);
            bool hr = false, ha = false;
            for (int u : av) if (Rb[u] <= dc) { ha = true; if (L[u] <= k) { hr = true; break; } }

            int vs = -1;
            if (is_sid) {
                int br = N + 1; double bp = 1e300;
                for (int v = 1; v <= N; ++v) {
                    if (!unp[v] || (ha && Rb[v] > dc)) continue;
                    double rh = double(cO[v]) / double(cP[v]);
                    if (rh < bp - 1e-12 || (abs(rh - bp) <= 1e-12 && Rb[v] < br)) { bp = rh; br = Rb[v]; vs = v; }
                }
            }

            int bi = -1; double bk1 = 1e300, bk2 = 1e300;
            for (std::size_t idx = 0; idx < av.size(); ++idx) {
                int u = av[idx];
                if ((ha && Rb[u] > dc) || (hr && L[u] > k)) continue;
                double ep = (L[u] > k) ? double(L[u] - k) * 1e6 : 0.0;
                double sr = sratio[u], sk = srank[u], rb = double(Rb[u]), ev = (prev > 0) ? ew(prev, u, qs) : 0.0;
                double k1 = 0.0, k2 = 0.0;
                if (is_sid) {
                    bool inc = (vs > 0) && (u == vs || (has_dag && anc[vs].test(u)));
                    k1 = ep + (inc ? 0.0 : 1e4) + ((mode == 1) ? (sk - 0.25 * ev * ies) : sr);
                    k2 = (mode == 1) ? -ev : (rb * 1e-3 - double(Pi_[u]) * 1e-9);
                } else if (mode == 2) { k1 = ep + sr; k2 = rb * 1e-3 - double(Pi_[u]) * 1e-9; }
                else if (mode == 3) { k1 = ep + sr; k2 = -ev; }
                else if (mode == 4) { k1 = ep + rb; k2 = sr; }
                else if (mode == 5) { k1 = ep + rb; k2 = -ev * ies + sk * 0.25; }
                else if (mode == 6) { k1 = ep - ((prev > 0) ? cand_w(prev, u, qs, ac, bd) : 0.0); k2 = sr; }
                else if (mode == 7) { k1 = ep - ev; k2 = sr; }
                else if (mode >= 8 && mode <= 10) {
                    double cw = (prev > 0) ? cand_w(prev, u, qs, ac, bd) * ies : 0.0;
                    double mb = (prev > 0 && match_next[prev] == u) ? hgb : 0.0;
                    k1 = ep + w_sm * sk - hgc * cw - mb + (nz > 0.0 ? nz * r.dbl() : 0.0);
                    k2 = rb;
                } else {
                    k1 = ep + w_sm * sk - w_g * (ev * ies) - w_u / double(max(1, Rb[u] - k + 1)) + nz * r.dbl();
                    k2 = rb;
                }
                if (k1 < bk1 || (k1 == bk1 && k2 < bk2)) { bk1 = k1; bk2 = k2; bi = int(idx); }
            }

            int ch = av[bi]; av[bi] = av.back(); av.pop_back();
            pi[k] = ch; --rem[clamp(Rb[ch], 1, N)]; prev = ch;
            if (is_sid) unp[ch] = 0;
            if (has_dag) {
                if (is_sid) { i64 oc = O_[ch], pc = Pi_[ch]; for (int v : desc_list[ch]) { cO[v] -= oc; cP[v] -= pc; } }
                for (int v : adj[ch]) if (--id[v] == 0) av.push_back(v);
            }
        }
        return pi;
    }

    // ==================== Adaptive Global Beam Search (Exact O(1) Smith-Excess LB, safe_quota=0) ====================

    struct BeamOut {
        bool has_valid = false, has_near = false;
        Vi best_valid, best_near;
        EvalMetrics best_valid_m, best_near_m;
        std::vector<Vi> valid_pool;
    };

    BeamOut run_global_beam() const {
        BeamOut out;
        if (N <= 12 || mov.empty() || elap() >= TL - 1.5) return out;

        const int W = (N < 400) ? 192 : 96;
        const int br_lim = 14;
        const double cap_s = (N < 400) ? 0.180 : 0.120;
        const int nwords = (N + 64) / 64;
        const i64 B = data.B;
        const u32* sr = SR.data();
        const double t0_cpu = elap();
        const bool use_dual = (int(ap_alpha.size()) >= N + 2);
        double init_remW = 0.0;
        if (use_dual) for (int i = 1; i <= N; ++i) init_remW += ap_alpha[i] + ap_beta[i];

        struct BState {
            u64 pl[8] = {0}, rd[8] = {0};
            uint16_t idg[502] = {0}, rR[502] = {0};
            int16_t last = 0;
            i64 c_lb = 0, G = 0, E = 0;
            int iv = 0;
            u64 hv = 0;
            double remW = 0.0, curW = 0.0;
        };
        struct BCand {
            int si, u;
            i64 clb, nG, nE;
            int niv;
            double sc, nremW, ncurW;
            u64 nh;
        };

        Vi s_ord(N + 1, 0), edf_ord(N);
        for (int u = 1; u <= N; ++u) { s_ord[sidx[u]] = u; edf_ord[u - 1] = u; }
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
        std::vector<BState> cb, nb;
        cb.reserve(W); nb.reserve(W);

        BState init{};
        for (int u = 1; u <= N; ++u) {
            init.idg[u] = uint16_t(base_in[u]);
            if (init.idg[u] == 0) init.rd[u >> 6] |= (1ULL << (u & 63));
            ++init.rR[clamp(Rb[u], 1, N)];
        }
        init.c_lb = C_sm; init.remW = init_remW; init.curW = 0.0;
        cb.push_back(init);

        std::vector<BCand> cands;
        cands.reserve(std::size_t(W) * std::size_t(br_lim + 10));
        i64 remO[502], remP[502];
        int pbuf[64];
        std::array<int, 502> pmk; pmk.fill(0);
        int pts = 0;
        std::vector<u64> htk(2048, 0ULL);
        Vi htt(2048, 0);
        int hts = 0;

        bool completed = true;
        for (int k = 1; k <= N; ++k) {
            double el_s = elap() - t0_cpu;
            if (el_s >= cap_s * 1.25 || elap() >= TL - 1.5) { completed = false; break; }
            int eW = (el_s > cap_s * 0.88) ? min(W, 24) : W;
            int eB = (el_s > cap_s * 0.88) ? min(br_lim, 8) : br_lim;
            double rem_G = double(N - k) * avg_step_S;
            cands.clear();

            for (int si = 0; si < int(cb.size()); ++si) {
                const BState& stt = cb[si];
                int dc = N;
                for (int d = 1, c = 0; d <= N; ++d) { c += stt.rR[d]; if (d >= k && c >= d - k + 1) { dc = d; break; } }

                remO[0] = 0; remP[0] = 0;
                for (int s = 1; s <= N; ++s) {
                    int w = s_ord[s];
                    bool is_p = (stt.pl[w >> 6] >> (w & 63)) & 1ULL;
                    remO[s] = remO[s - 1] + (is_p ? 0 : O_[w]);
                    remP[s] = remP[s - 1] + (is_p ? 0 : Pi_[w]);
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

                for (int i = 0; i < np; ++i) {
                    int u = pbuf[i], su = sidx[u];
                    i64 nclb = stt.c_lb + (O_[u] * remP[su - 1] - Pi_[u] * remO[su - 1]);
                    i64 nG = stt.G, nE = stt.E;
                    if (stt.last > 0) { u32 pk = sr[stt.last * st + u]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                    int niv = stt.iv + pviol(u, k);
                    double bp_ = (nclb > B) ? (50.0 + 100.0 * double(nclb - B) * inv_B) : 0.0;
                    double nremW = stt.remW, ncurW = stt.curW, dual_adj = 0.0;
                    if (use_dual) {
                        nremW = stt.remW - (ap_alpha[u] + ap_beta[u]);
                        if (stt.last > 0) ncurW += cand_w(stt.last, u, ap_iqg, ap_ac, ap_bd);
                        // Exact O(1) admissible dual-potential lookahead delta (blended safely so tight cost is never double-counted)
                        double rem_ub = nremW + ap_alpha[u] + ap_beta[N + 1];
                        double eta = (rho_B > 0.90) ? 0.35 : 0.65;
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
                                  [](const BCand& a, const BCand& b) { return a.sc > b.sc; });
                cands.resize(std::size_t(keep));
            } else {
                sort(cands.begin(), cands.end(), [](const BCand& a, const BCand& b) { return a.sc > b.sc; });
            }

            nb.clear();
            std::array<uint8_t, 502> lc; lc.fill(0);
            ++hts;
            int dcap = max(3, eW / 24);
            auto push_c = [&](const BCand& c, bool div) -> bool {
                if (div && lc[c.u] >= dcap) return false;
                u64 key = (c.nh ^ (u64(c.u) * 0x9E3779B97F4A7C15ULL)) | 1ULL;
                u32 h = u32((key ^ (key >> 33U)) & 2047ULL);
                while (htt[h] == hts) { if (htk[h] == key) return false; h = (h + 1U) & 2047U; }
                htt[h] = hts; htk[h] = key; ++lc[c.u];
                int idx = int(nb.size());
                nb.push_back(cb[c.si]);
                BState& ns = nb.back();
                int u = c.u;
                ns.pl[u >> 6] |= (1ULL << (u & 63));
                ns.rd[u >> 6] &= ~(1ULL << (u & 63));
                --ns.rR[clamp(Rb[u], 1, N)];
                if (has_dag) for (int v : adj[u]) if (--ns.idg[v] == 0) ns.rd[v >> 6] |= (1ULL << (v & 63));
                ns.last = int16_t(u); ns.c_lb = c.clb; ns.G = c.nG; ns.E = c.nE; ns.iv = c.niv; ns.hv = c.nh; ns.remW = c.nremW; ns.curW = c.ncurW;
                bp[k * W + idx] = c.si; bn[k * W + idx] = int16_t(u);
                return true;
            };
            for (const auto& c : cands) { if (int(nb.size()) >= eW) break; push_c(c, true); }
            if (int(nb.size()) < eW) for (const auto& c : cands) { if (int(nb.size()) >= eW) break; push_c(c, false); }
            cb.swap(nb);
        }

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
                if (out.valid_pool.size() < 16U) out.valid_pool.push_back(pi);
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

    // ==================== Targeted Feasibility Repair ====================

    bool repair_feas(Vi& pi, EvalMetrics& m, Rng& r, double bud) const {
        int cv = iv_viol(pi);
        m = eval_ex(pi);
        if (cv == 0 && m.cost <= data.B) return true;

        double cs = max(1.0, double(data.B) * 0.002);
        auto cpen = [&](int vi, i64 c) noexcept { return 2.5 * double(vi) + (c > data.B ? (1.0 + double(c - data.B) / cs) : 0.0); };
        Vi vp; vp.reserve(N);
        auto refv = [&]() { vp.clear(); for (int k = 1; k <= N; ++k) if (pviol(pi[k], k) > 0) vp.push_back(k); };
        if (cv > 0) refv();

        double cp = cpen(cv, m.cost), T = 1.5, inv_T = 1.0 / T, t0 = elap();
        for (u64 s = 0; cv > 0 || m.cost > data.B; ++s) {
            if ((s & 1023ULL) == 0ULL) {
                double ns = elap();
                if (ns >= TL || (ns - t0) >= bud) break;
                T = 1.5 * std::pow(0.002 / 1.5, min(1.0, (ns - t0) / max(0.02, bud)));
                inv_T = 1.0 / T;
            }
            auto pa = [&]() noexcept { return (cv > 0 && !vp.empty() && r.u(100) < 70) ? vp[r.u(u32(vp.size()))] : r.rng(1, N); };
            u32 op = r.u(100);
            if (op < 35 && N >= 2) {
                int k = r.rng(1, N - 1), u = pi[k], v = pi[k + 1];
                if (has_dag && desc[u].test(v)) continue;
                int dv = (pviol(v, k) + pviol(u, k + 1)) - (pviol(u, k) + pviol(v, k + 1));
                i64 dc = O_[v] * Pi_[u] - O_[u] * Pi_[v];
                double np = cpen(cv + dv, m.cost + dc), df = cp - np;
                if (df >= 0.0 || (df > -12.0 * T && r.dbl() < std::exp(df * inv_T))) {
                    swap(pi[k], pi[k + 1]); cv += dv; m.cost += dc; cp = np;
                    if (dv && cv > 0) refv();
                }
            } else if (op < 80 && N >= 2) {
                int a = pa(), u = pi[a], b = r.rng(L[u], Rb[u]);
                if (b == a) b = r.rng(1, N);
                if (a == b) continue;
                bool ok = true; int dv = pviol(u, b) - pviol(u, a); i64 sO = 0, sP = 0;
                if (a < b) {
                    const auto& du = desc[u];
                    for (int t = a + 1; t <= b; ++t) { int w = pi[t]; if (has_dag && du.test(w)) { ok = false; break; } dv += pviol(w, t - 1) - pviol(w, t); sO += O_[w]; sP += Pi_[w]; }
                } else {
                    const auto& au = anc[u];
                    for (int t = a - 1; t >= b; --t) { int w = pi[t]; if (has_dag && au.test(w)) { ok = false; break; } dv += pviol(w, t + 1) - pviol(w, t); sO += O_[w]; sP += Pi_[w]; }
                }
                if (!ok) continue;
                i64 dc = (a < b) ? (sO * Pi_[u] - O_[u] * sP) : (O_[u] * sP - sO * Pi_[u]);
                double np = cpen(cv + dv, m.cost + dc), df = cp - np;
                if (df >= 0.0 || (df > -12.0 * T && r.dbl() < std::exp(df * inv_T))) {
                    if (a < b) for (int t = a; t < b; ++t) pi[t] = pi[t + 1];
                    else for (int t = a; t > b; --t) pi[t] = pi[t - 1];
                    pi[b] = u; cv += dv; m.cost += dc; cp = np;
                    if (dv && cv > 0) refv();
                }
            } else if (N >= 3) {
                int a = pa(), b = r.rng(1, N);
                if (a == b) continue;
                if (a > b) swap(a, b);
                int u = pi[a], v = pi[b];
                if (has_dag && desc[u].test(v)) continue;
                const auto &du = desc[u], &av = anc[v];
                bool ok = true; i64 mO = 0, mP = 0;
                for (int t = a + 1; t < b; ++t) { int w = pi[t]; if (has_dag && (du.test(w) || av.test(w))) { ok = false; break; } mO += O_[w]; mP += Pi_[w]; }
                if (!ok) continue;
                int dv = (pviol(v, a) + pviol(u, b)) - (pviol(u, a) + pviol(v, b));
                i64 dc = (O_[v] - O_[u]) * mP + mO * (Pi_[u] - Pi_[v]) + (O_[v] * Pi_[u] - O_[u] * Pi_[v]);
                double np = cpen(cv + dv, m.cost + dc), df = cp - np;
                if (df >= 0.0 || (df > -12.0 * T && r.dbl() < std::exp(df * inv_T))) {
                    swap(pi[a], pi[b]); cv += dv; m.cost += dc; cp = np;
                    if (dv && cv > 0) refv();
                }
            }
        }
        m = eval_ex(pi);
        return (iv_viol(pi) == 0 && m.cost <= data.B);
    }

    // ==================== Evaluate-First O(1) Lazy-Prefix Primitives (No MAX_CHAIN Cap) ====================

    inline i64 rot_dC(const StateAux& aux, int i, int j, int k) const noexcept {
        i64 OX = aux.pO[j] - aux.pO[i], PX = aux.pP[j] - aux.pP[i];
        i64 OY = aux.pO[k] - aux.pO[j], PY = aux.pP[k] - aux.pP[j];
        return OY * PX - OX * PY;
    }
    inline void rot_dGE(const Vi& pi, int i, int j, int k, i64& dG, i64& dE) const noexcept {
        sr_diff3(SR.data(), st, pi[i], pi[j + 1], pi[k], pi[i + 1], pi[j], pi[k + 1],
                 pi[i], pi[i + 1], pi[j], pi[j + 1], pi[k], pi[k + 1], dG, dE);
    }
    inline bool feas_rot(const Vi& pi, int i, int j, int k) const noexcept {
        int L1 = j - i, L2 = k - j;
        const int *Lp = L.data(), *Rp = Rb.data();
        for (int t = i + 1; t <= j; ++t) if (t + L2 > Rp[pi[t]]) return false;
        for (int t = j + 1; t <= k; ++t) if (t - L1 < Lp[pi[t]]) return false;
        if (has_dag) {
            if (L1 <= L2) {
                Bs DB;
                for (int t = i + 1; t <= j; ++t) DB |= desc[pi[t]];
                for (int t = j + 1; t <= k; ++t) if (DB.test(pi[t])) return false;
            } else {
                Bs AB;
                for (int t = j + 1; t <= k; ++t) AB |= anc[pi[t]];
                for (int t = i + 1; t <= j; ++t) if (AB.test(pi[t])) return false;
            }
        }
        return true;
    }

    inline i64 swp_dC(const StateAux& aux, const Vi& pi, int a, int b) const noexcept {
        int u = pi[a], v = pi[b];
        i64 mO = aux.pO[b - 1] - aux.pO[a], mP = aux.pP[b - 1] - aux.pP[a];
        return (O_[v] - O_[u]) * mP + mO * (Pi_[u] - Pi_[v]) + (O_[v] * Pi_[u] - O_[u] * Pi_[v]);
    }
    inline void swp_dGE(const Vi& pi, int a, int b, i64& dG, i64& dE) const noexcept {
        int u = pi[a], v = pi[b];
        const u32* sr = SR.data();
        u32 x1 = sr[pi[a - 1] * st + v], x2 = sr[v * st + pi[a + 1]], x3 = sr[pi[b - 1] * st + u], x4 = sr[u * st + pi[b + 1]];
        u32 y1 = sr[pi[a - 1] * st + u], y2 = sr[u * st + pi[a + 1]], y3 = sr[pi[b - 1] * st + v], y4 = sr[v * st + pi[b + 1]];
        dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
        dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
    }
    inline bool feas_swp(const Vi& pi, int a, int b) const noexcept {
        if (!has_dag) return true;
        int u = pi[a], v = pi[b];
        const auto& du = desc[u];
        if (du.test(v)) return false;
        const auto& av = anc[v];
        for (int t = a + 1; t < b; ++t) { int w = pi[t]; if (du.test(w) || av.test(w)) return false; }
        return true;
    }

    inline void find_chain(const Vi& pi, int sp, double tw, double iqg, int ml, int& oa, int& oL) const noexcept {
        int lp = sp, rp = sp;
        while (lp > 1 && (rp - lp + 1) < ml && ew(pi[lp - 1], pi[lp], iqg) > tw) --lp;
        while (rp < N && (rp - lp + 1) < ml && ew(pi[rp], pi[rp + 1], iqg) > tw) ++rp;
        oa = lp; oL = rp - lp + 1;
    }

    bool repair_cost(Vi& pi, StateAux& aux, EvalMetrics& cur, Rng& r, double ms) const {
        if (cur.cost <= data.B) return true;
        double te = min(TL, elap() + ms);
        int nm = int(mov.size());
        if (nm == 0) return false;
        for (int s = 0; s < 8192 && cur.cost > data.B; ++s) {
            if ((s & 255) == 0 && elap() >= te) break;
            int mi = -1, mj = -1, mk = -1;
            u32 op = r.u(100);
            if (op < 40) {
                int k = r.rng(1, N - 1); mi = k - 1; mj = k; mk = k + 1;
            } else if (op < 80) {
                int u = mov[r.u(u32(nm))], a = aux.pos[u];
                if (L[u] < Rb[u]) {
                    int b = r.rng(L[u], Rb[u] - 1); if (b >= a) ++b;
                    if (a < b) { mi = a - 1; mj = a; mk = b; } else { mi = b - 1; mj = a - 1; mk = a; }
                }
            } else if (N >= 4) {
                int L1 = r.rng(1, min(4, N - 2)), L2 = r.rng(1, min(4, N - L1)), a = r.rng(1, N - L1 - L2 + 1);
                mi = a - 1; mj = a + L1 - 1; mk = a + L1 + L2 - 1;
            }
            if (mi < 0) continue;
            i64 dC = rot_dC(aux, mi, mj, mk);
            if (dC < 0 && feas_rot(pi, mi, mj, mk)) {
                i64 dG = 0, dE = 0; rot_dGE(pi, mi, mj, mk, dG, dE);
                aux.apply_rot(pi, mi, mj, mk, O_, Pi_);
                cur.cost += dC; cur.G_int += dG; cur.E_int += dE;
            }
        }
        aux.rebuild(1, N, pi, O_, Pi_);
        cur = eval_ex(pi);
        return cur.cost <= data.B;
    }

    std::pair<double, double> calib_T(const Vi& pi, const StateAux& aux, const EvalMetrics& cur, i64 cap,
                                      Rng& r, double Ts, double T1_rat, double& dmed) const {
        std::vector<double> negs; negs.reserve(512);
        int nm = int(mov.size());
        for (int tr = 0; tr < 4096 && negs.size() < 512; ++tr) {
            int mt = 0, mi = 0, mj = 0, mk = 0;
            u32 op = r.u(100);
            if (op < 25) { int k = r.rng(1, N - 1); mt = 1; mi = k - 1; mj = k; mk = k + 1; }
            else if (op < 60) {
                int u = mov[r.u(u32(nm))], a = aux.pos[u], lo = max(L[u], a - 24), hi = min(Rb[u], a + 24);
                if (lo < hi) {
                    int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                    mt = 1; if (a < b) { mi = a - 1; mj = a; mk = b; } else { mi = b - 1; mj = a - 1; mk = a; }
                }
            } else if (op < 80) {
                int u = mov[r.u(u32(nm))]; const auto& cl = cand_out[u];
                if (!cl.empty()) {
                    int v = r.pick_cand(cl), a = aux.pos[u], p = aux.pos[v], b = (a < p) ? (p - 1) : p;
                    if (b != a && b >= 1 && b <= N) { mt = 1; if (a < b) { mi = a - 1; mj = a; mk = b; } else { mi = b - 1; mj = a - 1; mk = a; } }
                }
            } else if (N >= 3) {
                int u = mov[r.u(u32(nm))], a = aux.pos[u], lo = max(L[u], a - 32), hi = min(Rb[u], a + 32);
                if (lo < hi) {
                    int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                    int x = min(a, b), y = max(a, b);
                    if (y == x + 1) { mt = 1; mi = x - 1; mj = x; mk = y; }
                    else if (x >= L[pi[y]] && x <= Rb[pi[y]] && y >= L[pi[x]] && y <= Rb[pi[x]]) { mt = 2; mi = x; mj = y; }
                }
            }
            if (mt == 0) continue;
            i64 dC = (mt == 1) ? rot_dC(aux, mi, mj, mk) : swp_dC(aux, pi, mi, mj);
            if (cur.cost + dC > cap) continue;
            i64 dG = 0, dE = 0;
            if (mt == 1) rot_dGE(pi, mi, mj, mk, dG, dE);
            else swp_dGE(pi, mi, mj, dG, dE);
            double dF = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE) - cur.F;
            if (dF >= -1e-12) continue;
            bool ok = (mt == 1) ? feas_rot(pi, mi, mj, mk) : feas_swp(pi, mi, mj);
            if (ok) negs.push_back(-dF);
        }
        dmed = 0.0;
        if (!negs.empty()) { std::size_t mid = negs.size() / 2; std::nth_element(negs.begin(), negs.begin() + std::ptrdiff_t(mid), negs.end()); dmed = negs[mid]; }
        double qg = max(10.0, Q_sum + double(cur.G_int) * 1e-3);
        double eff_dmed = max(dmed, max(10.0 / qg, 0.0003));
        double T0 = Ts * eff_dmed, T1 = max(1e-8, T1_rat * eff_dmed);
        if (T1 >= T0 * 0.5) T1 = T0 * 0.05;
        return {T0, T1};
    }

    // ==================== Phase 2 SA Engine: Evaluate-First O(1) Lazy-Prefix + 8-Op Bandit (Dir3Opt NoCap) ====================

    void run_sa(Vi& pi, EvalMetrics& cur, Vi& bpi, EvalMetrics& bm, const Vi& fb_pi, const EvalMetrics& fb_m,
                Rng& r, double end_s, bool en_osc, double Ts, double T1_rat) const {
        if (N <= 1 || mov.empty()) return;
        double s0 = elap(), bud = end_s - s0;
        if (bud <= 0.005 || s0 >= TL) return;

        StateAux aux; aux.init(pi, O_, Pi_, N);
        i64 B = data.B;
        bool uo = en_osc && (rho_B >= 0.65 || cur.cost > (B * 88) / 100);
        double eps0 = uo ? ((rho_B > 0.92) ? 0.040 : 0.025) : 0.0;
        i64 cap0 = uo ? (B + i64(double(B) * eps0)) : B;

        double dmed = 0.0;
        auto tp = calib_T(pi, aux, cur, cap0, r, Ts, T1_rat, dmed);
        double T0 = tp.first, T1 = tp.second, trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;
        const bool use_c3 = (!lock_struct) && (Ts > 0.25);
        double ed = T0 / max(1e-9, Ts);
        double Tm = clamp(0.12 * ed, min(T1 * 2.0, T0 * 0.90), T0 * 0.90);
        double Tc = clamp(0.008 * ed, min(T1 * 1.1, Tm * 0.50), Tm * 0.50);
        double lam_B = clamp(max(2.0, 4.0 * (dmed / 0.005)), 2.0, 40.0), eps = eps0, mu_B = uo ? (0.5 * T) : 0.0;
        i64 ccap = cap0; bool tight = !uo;
        auto cpen = [&](i64 c) noexcept { return (!uo || c <= B) ? 0.0 : (lam_B * double(c - B) * inv_B + mu_B); };

        double c_pen = cpen(cur.cost), c_eff = cur.F - c_pen;
        double c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3), iqg = 1.0 / c_qg;
        int wpos[512], nw = 0;
        double tw = refresh_weak(pi, iqg, wpos, nw);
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
        u64 it = 0; u32 wa = 0, wf = 0;

        while (true) {
            if ((it & 2047ULL) == 0ULL) {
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
                inv_T = 1.0 / T; cut = -12.0 * T;
                if ((it & 8191ULL) == 0ULL) tw = refresh_weak(pi, iqg, wpos, nw);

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
                                tw = refresh_weak(pi, iqg, wpos, nw);
                            }
                        }
                    }
                    c_pen = cpen(cur.cost); c_eff = cur.F - c_pen;
                }

                // Gain-weighted non-inverting bandit update (guarded at low T)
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
                else if (a >= L[pi[b]] && a <= Rb[pi[b]] && b >= L[pi[a]] && b <= Rb[pi[a]]) { mt = 2; mi = a; mj = b; }
            };

            if (oid == 0) {
                int k = r.rng(1, N - 1); mt = 1; mi = k - 1; mj = k; mk = k + 1;
            } else if (oid == 1) {
                int u = (!lock_struct && nw > 0 && r.u(2) == 0) ? pi[wpos[r.u(u32(nw))] + int(r.u(2))] : r.rng(1, N);
                bool uf = (L[u] == Rb[u]), od = (r.u(2) == 0);
                const auto& cl = od ? cand_out[u] : cand_in[u];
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
                        const auto& co = cand_out[pi[i]];
                        if (!co.empty()) {
                            int j = aux.pos[r.pick_cand(co)] - 1;
                            if (j > i && j < N) {
                                int k = -1; u32 cs = r.u(20);
                                if (cs < 10) { const auto& ci = cand_in[pi[i + 1]]; if (!ci.empty()) k = aux.pos[r.pick_cand(ci)]; }
                                else if (cs < 19) { const auto& co2 = cand_out[pi[j]]; if (!co2.empty()) k = aux.pos[r.pick_cand(co2)] - 1; }
                                else k = N;
                                if (k > j && k <= N) { mt = 1; mi = i; mj = j; mk = k; }
                            }
                        }
                    }
                } else {
                    int j = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 1);
                    const auto& co = cand_out[pi[j]];
                    if (!co.empty()) {
                        int k = aux.pos[r.pick_cand(co)] - 1;
                        if (k > j && k <= N) {
                            const auto& co2 = cand_out[pi[k]];
                            if (!co2.empty()) {
                                int i = aux.pos[r.pick_cand(co2)] - 1;
                                if (i >= 0 && i < j) { mt = 1; mi = i; mj = j; mk = k; }
                            }
                        }
                    }
                }
            } else if (oid == 3) {
                int u = mov[r.u(u32(nm))], a = aux.pos[u], lo = L[u], hi = Rb[u];
                if (it & 1ULL) { lo = max(lo, a - 24); hi = min(hi, a + 24); }
                if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_ins(a, b); }
            } else if (oid == 4 && N >= 3) {
                int Lb = r.rng(2, min(5, N - 1)), a = r.rng(1, N - Lb + 1), lo = 1, hi = N - Lb + 1;
                for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = max(lo, L[w] - i); hi = min(hi, Rb[w] - i); }
                if (it & 1ULL) { lo = max(lo, a - 32); hi = min(hi, a + 32); }
                if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_or(a, Lb, b); }
            } else if (oid == 5 && N >= 4) {
                int a = 1, Lb = 1; find_chain(pi, r.rng(1, N), tw, iqg, max_ch, a, Lb);
                if (Lb >= 2 && Lb < N) {
                    int b = a;
                    if (r.u(2) == 0) {
                        bool ue = (r.u(2) == 0); const auto& cl = ue ? cand_out[pi[a + Lb - 1]] : cand_in[pi[a]];
                        if (!cl.empty()) { int p = aux.pos[r.pick_cand(cl)]; if (p < a || p > a + Lb - 1) b = ue ? ((a + Lb - 1 < p) ? (p - Lb) : p) : ((a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1)); }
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
                    while (l1 > 1 && (k - l1 + 1) < half && ew(pi[l1 - 1], pi[l1], iqg) > tw) --l1;
                    while (r2 < N && (r2 - k) < half && ew(pi[r2], pi[r2 + 1], iqg) > tw) ++r2;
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

            // Evaluate-First O(1): cost_cap -> linear log bound -> exact Metropolis -> lazy feasibility
            i64 dC = (mt == 1) ? rot_dC(aux, mi, mj, mk) : swp_dC(aux, pi, mi, mj);
            i64 nc = cur.cost + dC;
            if (nc > ccap) continue;
            i64 dG = 0, dE = 0;
            if (mt == 1) rot_dGE(pi, mi, mj, mk, dG, dE);
            else swp_dGE(pi, mi, mj, dG, dE);

            double dG_d = double(dG) * 1e-3, np = cpen(nc);
            if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) continue;

            i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
            double nr = calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
            if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;

            bool ok = (mt == 1) ? feas_rot(pi, mi, mj, mk) : feas_swp(pi, mi, mj);
            if (!ok) continue;

            if (mt == 1) aux.apply_rot(pi, mi, mj, mk, O_, Pi_);
            else aux.apply_swp(pi, mi, mj, O_, Pi_);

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
        }
    }

    // ==================== DLB + O(1) Lazy-Prefix Directed 3-Opt Polish ====================

    void polish(Vi& bpi, EvalMetrics& bm) const {
        if (N <= 1 || mov.empty() || elap() >= TL) return;
        Vi pi = bpi;
        EvalMetrics cur = eval_ex(pi);
        if (cur.cost > data.B) return;
        StateAux aux; aux.init(pi, O_, Pi_, N);

        std::array<uint8_t, 512> dlb, act;
        dlb.fill(0);
        i64 B = data.B; bool imp = true;

        auto touch = [&](int lo, int hi) noexcept {
            for (int k = max(1, lo - 1), e = min(N, hi + 1); k <= e; ++k) { int w = pi[k]; dlb[w] = 0; act[w] = 1; }
        };
        auto t_rot = [&](int i, int j, int k) noexcept -> bool {
            if (!(0 <= i && i < j && j < k && k <= N)) return false;
            i64 dC = rot_dC(aux, i, j, k);
            if (cur.cost + dC > B) return false;
            i64 dG = 0, dE = 0; rot_dGE(pi, i, j, k, dG, dE);
            double nF = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
            if (nF <= cur.F + 1e-13 || !feas_rot(pi, i, j, k)) return false;
            aux.apply_rot(pi, i, j, k, O_, Pi_);
            cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nF;
            imp = true; touch(i + 1, k);
            return true;
        };
        auto t_ins = [&](int a, int b) noexcept -> bool {
            if (a == b || b < 1 || b > N) return false;
            return (a < b) ? t_rot(a - 1, a, b) : t_rot(b - 1, a - 1, a);
        };
        auto t_or = [&](int a, int Lb, int b) noexcept -> bool {
            if (a == b || a < 1 || b < 1 || Lb < 1 || a + Lb - 1 > N || b + Lb - 1 > N) return false;
            return (a < b) ? t_rot(a - 1, a + Lb - 1, b + Lb - 1) : t_rot(b - 1, a - 1, a + Lb - 1);
        };
        auto t_swp = [&](int x, int y) noexcept -> bool {
            int a = min(x, y), b = max(x, y);
            if (a == b || a < 1 || b > N) return false;
            if (b == a + 1) return t_rot(a - 1, a, b);
            if (a < L[pi[b]] || a > Rb[pi[b]] || b < L[pi[a]] || b > Rb[pi[a]]) return false;
            i64 dC = swp_dC(aux, pi, a, b);
            if (cur.cost + dC > B) return false;
            i64 dG = 0, dE = 0; swp_dGE(pi, a, b, dG, dE);
            double nF = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
            if (nF <= cur.F + 1e-13 || !feas_swp(pi, a, b)) return false;
            aux.apply_swp(pi, a, b, O_, Pi_);
            cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nF;
            imp = true;
            if (dC < 0) touch(a, b); else { touch(a, a); touch(b, b); }
            return true;
        };

        u64 chk = 0;
        int max_ch = max(2, min(N / 2, N - 1));
        while (imp && elap() < TL) {
            imp = false;
            for (int i = 1; i <= N; ++i) act[i] = uint8_t(dlb[i] == 0);
            dlb.fill(1);

            for (int k = 1; k < N; ++k) if (act[pi[k]] || act[pi[k + 1]]) t_rot(k - 1, k, k + 1);
            if (elap() >= TL) break;

            for (int u = 1; u <= N; ++u) {
                if (!act[u]) continue;
                if ((++chk & 63ULL) == 0ULL && elap() >= TL) break;
                bool um = (L[u] < Rb[u]);
                for (int dir = 0; dir < 2; ++dir) {
                    bool od = (dir == 0);
                    for (int v : (od ? cand_out[u] : cand_in[u])) {
                        int a = aux.pos[u], p = aux.pos[v];
                        if (od ? (a == p - 1) : (a == p + 1)) continue;
                        if (um) {
                            int b = od ? ((a < p) ? (p - 1) : p) : ((a < p) ? p : (p + 1));
                            if (b >= 1 && b <= N && t_ins(a, b)) continue;
                            int tp = od ? (p - 1) : (p + 1);
                            if (tp >= 1 && tp <= N && a != tp && a != p) t_swp(a, tp);
                        } else if (L[v] < Rb[v]) {
                            int tp = od ? (a + 1) : (a - 1);
                            if (tp >= 1 && tp <= N) {
                                if (od ? (p > a) : (p < a)) { if (!t_ins(p, tp)) t_swp(p, tp); }
                                else t_swp(p, tp);
                            }
                        }
                    }
                }
            }
            if (elap() >= TL) break;

            // Fast Double-Candidate Directed 3-Opt Polish (O(1) Lazy-Prefix Screening, No Cap)
            if (N >= 3) {
                for (int i = 1; i <= N - 2; ++i) {
                    if (!act[pi[i]] && !act[pi[i + 1]]) continue;
                    if ((++chk & 63ULL) == 0ULL && elap() >= TL) break;
                    int u1 = pi[i], u2 = pi[i + 1]; bool mv = false;
                    for (int v2 : cand_out[u1]) {
                        int j = aux.pos[v2] - 1;
                        if (j <= i || j >= N) continue;
                        int v1 = pi[j];
                        for (int w1 : cand_in[u2]) { int k = aux.pos[w1]; if (k > j && t_rot(i, j, k)) { mv = true; break; } }
                        if (mv) break;
                        for (int w2 : cand_out[v1]) { int k = aux.pos[w2] - 1; if (k > j && t_rot(i, j, k)) { mv = true; break; } }
                        if (mv) break;
                        if (t_rot(i, j, N)) { mv = true; break; }
                    }
                }
                if (elap() >= TL) break;
                for (int j = 1; j < N; ++j) {
                    if (!act[pi[j]] && !act[pi[j + 1]]) continue;
                    if ((++chk & 63ULL) == 0ULL && elap() >= TL) break;
                    int v1 = pi[j]; bool mv = false;
                    for (int w2 : cand_out[v1]) {
                        int k = aux.pos[w2] - 1;
                        if (k <= j || k > N) continue;
                        int w1 = pi[k];
                        for (int u2 : cand_out[w1]) { int i = aux.pos[u2] - 1; if (i >= 0 && i < j && t_rot(i, j, k)) { mv = true; break; } }
                        if (mv) break;
                    }
                }
            }
            if (elap() >= TL) break;

            for (int Lb = 2; Lb <= min(4, N - 1) && elap() < TL; ++Lb) {
                for (int a = 1; a <= N - Lb + 1; ++a) {
                    if (!act[pi[a]] && !act[pi[a + Lb - 1]]) continue;
                    if ((++chk & 63ULL) == 0ULL && elap() >= TL) break;
                    bool dn = false;
                    for (int v : cand_out[pi[a + Lb - 1]]) { int p = aux.pos[v]; if (p >= a && p <= a + Lb - 1) continue; if (t_or(a, Lb, (a + Lb - 1 < p) ? (p - Lb) : p)) { dn = true; break; } }
                    if (dn) continue;
                    for (int v : cand_in[pi[a]]) { int p = aux.pos[v]; if (p >= a && p <= a + Lb - 1) continue; if (t_or(a, Lb, (a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1))) break; }
                }
            }
            if (elap() >= TL) break;

            if (N >= 4) {
                double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);
                int nw_d = 0; double tw = refresh_weak(pi, iqg, nullptr, nw_d);
                for (int a = 1; a <= N && elap() < TL;) {
                    int r = a;
                    while (r < N && (r - a + 1) < max_ch && ew(pi[r], pi[r + 1], iqg) > tw) ++r;
                    int Lb = r - a + 1;
                    if (Lb >= 2 && Lb < N && (act[pi[a]] || act[pi[r]])) {
                        bool sh = false;
                        for (int v : cand_out[pi[r]]) { int p = aux.pos[v]; if (p >= a && p <= r) continue; int b = (r < p) ? (p - Lb) : p; if (t_or(a, Lb, b)) { sh = true; break; } }
                        if (!sh && Lb >= 5) for (int b = max(1, a - 40); b <= min(N - Lb + 1, a + 40); ++b) if (b != a && t_or(a, Lb, b)) break;
                    }
                    a = r + 1;
                }
                for (int p = 1; p <= N - 2; ++p) {
                    if ((++chk & 63ULL) == 0ULL && elap() >= TL) break;
                    for (int L1 = 1; L1 <= 4 && p + L1 < N; ++L1) {
                        if (!act[pi[p]] && !act[pi[p + L1]]) continue;
                        for (int L2 = 1; L2 <= 4; ++L2) {
                            if (L1 + L2 >= 3 && p + L1 + L2 - 1 <= N) t_rot(p - 1, p + L1 - 1, p + L1 + L2 - 1);
                        }
                    }
                }
            }
            if (elap() >= TL) break;

            for (int a = 1; a < N; ++a) {
                if (!act[pi[a]]) continue;
                if ((++chk & 63ULL) == 0ULL && elap() >= TL) break;
                for (int b = a + 2, bmax = min({N, a + 40, Rb[pi[a]]}); b <= bmax; ++b) if (t_swp(a, b)) break;
            }
            cur = eval_ex(pi);
            if (cur.cost <= B && cur.F > bm.F) { bm = cur; bpi = pi; }
        }
    }

    // ==================== Adaptive Sliding-Window Exact DP (WDP14_adp: K <= 14, Binary-Search lam, Hard Cap) ====================

    void wdp(Vi& bpi, EvalMetrics& bm, int req_K, double max_sec) const {
        double sw_end = min(TL, elap() + max_sec);
        if (N < 2 || mov.empty() || elap() >= sw_end) return;

        int K = min(N, min(14, req_K)), step = max(1, K / 3);
        if (N <= 12) step = 1;
        else if (req_K >= 13) {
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
                        }
                    };

                    int ord[14], bord[14]; i64 nwc = 0, bnwc = 0;
                    if (solve_l(1.0, ord, nwc)) {
                        if (nwc <= mwc) cmt(ord, nwc);
                        else {
                            double lo = 1.0, hi = 2.0, bf = -1e100; bool fd = false;
                            while (hi <= 512.0 && elap() < sw_end) {
                                if (!solve_l(hi, ord, nwc)) break;
                                if (nwc <= mwc) {
                                    i64 c1 = 0, g1 = 0, e1 = 0; bf = ev_o(ord, nwc, c1, g1, e1); bnwc = nwc;
                                    for (int i = 0; i < K; ++i) bord[i] = ord[i];
                                    fd = true; break;
                                }
                                lo = hi; hi *= 4.0;
                            }
                            if (fd) {
                                for (int bi = 0; bi < 3 && elap() < sw_end; ++bi) {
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
                }
                if (p == last_p) break;
                p = min(last_p, p + step);
            }
            if (!any_imp) break;
        }
        EvalMetrics ex = eval_ex(pi);
        if (ex.cost <= data.B && ex.F > bm.F) { bm = ex; bpi = pi; }
    }

    // ==================== Selective 2-Step Neighbor Ejection Chain (<= 25 ms, Tight/Heavy-Tail Gate) ====================

    bool selective_eject25(Vi& bpi, EvalMetrics& bm) const {
        if (N <= 12 || mov.empty()) return false;
        if (rho_B < 0.88 && double(bm.cost) * inv_B < 0.96) return false;
        if (TL - elap() <= 0.05) return false;

        Vi pi = bpi;
        EvalMetrics cur = eval_ex(pi);
        const i64 B = data.B;
        if (cur.cost > B) return false;
        StateAux aux; aux.init(pi, O_, Pi_, N);

        const double dl = min(TL - 0.03, elap() + 0.025);
        auto i2r = [](int a, int b, int& i, int& j, int& k) noexcept {
            if (a < b) { i = a - 1; j = a; k = b; } else { i = b - 1; j = a - 1; k = a; }
        };

        int imps = 0;
        u64 chk = 0;
        for (int u = 1; u <= N; ++u) {
            if (elap() >= dl) break;
            if (L[u] == Rb[u]) continue;
            int a1 = aux.pos[u], b1s[16], nb = 0;
            for (int ci = 0, lim = min<int>(8, int(cand_out[u].size())); ci < lim; ++ci) {
                int p = aux.pos[cand_out[u][ci]], b = (a1 < p) ? (p - 1) : p;
                if (b != a1 && b >= L[u] && b <= Rb[u]) b1s[nb++] = b;
            }
            for (int ci = 0, lim = min<int>(8, int(cand_in[u].size())); ci < lim; ++ci) {
                int p = aux.pos[cand_in[u][ci]], b = (a1 < p) ? p : (p + 1);
                if (b != a1 && b >= L[u] && b <= Rb[u]) b1s[nb++] = b;
            }
            bool moved = false;
            for (int bi = 0; bi < nb && !moved; ++bi) {
                if ((++chk & 31ULL) == 0ULL && elap() >= dl) break;
                int b1 = b1s[bi], i1 = 0, j1 = 0, k1 = 0;
                i2r(a1, b1, i1, j1, k1);
                i64 dC1 = rot_dC(aux, i1, j1, k1);
                if (cur.cost + dC1 > B + B / 30) continue;
                i64 dG1 = 0, dE1 = 0; rot_dGE(pi, i1, j1, k1, dG1, dE1);
                double f1 = calc_F(cur.cost + dC1, cur.G_int + dG1, cur.E_int + dE1);
                if (f1 - cur.F < -0.012 || !feas_rot(pi, i1, j1, k1)) continue;

                aux.apply_rot(pi, i1, j1, k1, O_, Pi_);
                i64 c1 = cur.cost + dC1, g1 = cur.G_int + dG1, e1 = cur.E_int + dE1;
                int cand_e[5] = {b1 - 1, b1 + 1, a1 - 1, a1, a1 + 1};
                int bi2 = -1, bj2 = -1, bk2 = -1;
                double bf2 = cur.F + 1e-13;
                i64 bc2 = 0, bg2 = 0, be2 = 0;

                for (int ei = 0; ei < 5; ++ei) {
                    int a2 = cand_e[ei];
                    if (a2 < 1 || a2 > N || a2 == b1) continue;
                    int w = pi[a2];
                    if (L[w] == Rb[w]) continue;
                    for (int dir = 0; dir < 2; ++dir) {
                        const auto& cl = (dir == 0) ? cand_out[w] : cand_in[w];
                        for (int ci = 0, lim = min<int>(10, int(cl.size())); ci < lim; ++ci) {
                            int p = aux.pos[cl[ci]];
                            int b2 = (dir == 0) ? ((a2 < p) ? (p - 1) : p) : ((a2 < p) ? p : (p + 1));
                            if (b2 == a2 || b2 < L[w] || b2 > Rb[w]) continue;
                            int i2 = 0, j2 = 0, k2 = 0; i2r(a2, b2, i2, j2, k2);
                            i64 dC2 = rot_dC(aux, i2, j2, k2);
                            if (c1 + dC2 > B) continue;
                            i64 dG2 = 0, dE2 = 0; rot_dGE(pi, i2, j2, k2, dG2, dE2);
                            double f2 = calc_F(c1 + dC2, g1 + dG2, e1 + dE2);
                            if (f2 > bf2 && feas_rot(pi, i2, j2, k2)) {
                                bf2 = f2; bi2 = i2; bj2 = j2; bk2 = k2;
                                bc2 = c1 + dC2; bg2 = g1 + dG2; be2 = e1 + dE2;
                            }
                        }
                    }
                }
                if (bi2 >= 0) {
                    aux.apply_rot(pi, bi2, bj2, bk2, O_, Pi_);
                    cur.cost = bc2; cur.G_int = bg2; cur.E_int = be2; cur.F = bf2;
                    ++imps; moved = true;
                } else {
                    aux.apply_rot(pi, i1, i1 + (k1 - j1), k1, O_, Pi_);
                }
            }
        }
        if (imps > 0) {
            EvalMetrics ex = eval_ex(pi);
            if (ex.cost <= B && ex.F > bm.F && verify_valid(pi)) {
                bpi = std::move(pi); bm = ex;
                return true;
            }
        }
        return false;
    }

    // ==================== Generalized Internal IPT (O(N log N) Prefix-XOR Sort) ====================

    bool cross_ipt(const Vi& A, const Vi& B, Vi& child, EvalMetrics& cm, Rng& r) const {
        if (N < 6) return false;
        // 128-bit Zobrist hashes
        Rng zr(0xA1B2C3D4E5F60718ULL ^ u64(N));
        u64 h1[502], h2[502];
        for (int i = 1; i <= N; ++i) { h1[i] = zr.next_u64(); h2[i] = zr.next_u64(); }

        struct HK {
            u64 a, b; int k;
            bool operator<(const HK& o) const noexcept { return a != o.a ? a < o.a : (b != o.b ? b < o.b : k < o.k); }
        };
        std::vector<HK> D(N + 1);
        u64 xa = 0, xb = 0;
        D[0] = {0, 0, 0};
        for (int k = 1; k <= N; ++k) {
            xa ^= h1[A[k]] ^ h1[B[k]];
            xb ^= h2[A[k]] ^ h2[B[k]];
            D[k] = {xa, xb, k};
        }
        std::vector<HK> Ds = D;
        sort(Ds.begin(), Ds.end());

        // Collect all minimal differing windows [l..r] where D[l-1] == D[r] and exact set matches
        struct Win { int l, r; };
        std::vector<Win> wins;
        Vi cnt(N + 1, 0);
        int ts = 0;
        auto verify_set = [&](int l, int rr) -> bool {
            bool diff = false;
            for (int t = l; t <= rr; ++t) if (A[t] != B[t]) { diff = true; break; }
            if (!diff) return false;
            ++ts;
            for (int t = l; t <= rr; ++t) cnt[A[t]] = ts;
            for (int t = l; t <= rr; ++t) if (cnt[B[t]] != ts) return false;
            return true;
        };

        for (int i = 0; i <= N; ) {
            int j = i;
            while (j <= N && Ds[j].a == Ds[i].a && Ds[j].b == Ds[i].b) ++j;
            // Minimal consecutive pairs in this hash equivalence class
            for (int p = i; p + 1 < j; ++p) {
                int l = Ds[p].k + 1, rr = Ds[p + 1].k;
                if (rr - l >= 2 && !(l == 1 && rr == N) && verify_set(l, rr)) {
                    wins.push_back({l, rr});
                }
            }
            i = j;
        }
        if (wins.empty()) return false;

        // Pick non-overlapping maximal set of windows by sorting by right endpoint
        sort(wins.begin(), wins.end(), [](const Win& x, const Win& y) { return x.r != y.r ? x.r < y.r : x.l > y.l; });
        std::vector<Win> indep;
        int last_r = 0;
        for (const auto& w : wins) {
            if (w.l > last_r) { indep.push_back(w); last_r = w.r; }
        }

        EvalMetrics mA = eval_ex(A), mB = eval_ex(B);
        double target_F = max(mA.F, mB.F);
        bool found = false;
        Vi best_pi;
        EvalMetrics best_m;
        best_m.F = -1e100;

        // Build optimal combination over independent windows on base A (and also on base B)
        const u32* sr = SR.data();
        for (int dir = 0; dir < 2; ++dir) {
            const Vi& base = (dir == 0) ? A : B;
            const Vi& alt = (dir == 0) ? B : A;
            Vi cand = base;
            EvalMetrics cur_m = (dir == 0) ? mA : mB;
            double iqg = 1.0 / max(10.0, Q_sum + double(cur_m.G_int) * 1e-3);

            // Precompute prefix token T on base (invariant at boundaries of every IPT window!)
            std::vector<i64> pT(N + 2, 0);
            i64 t_acc = data.L0;
            for (int k = 1; k <= N; ++k) { pT[k] = t_acc; t_acc += O_[base[k]]; }

            // Compute exact (dG, dE, dC) of swapping each independent window from base to alt
            int nw = int(indep.size());
            std::vector<i64> w_dG(nw, 0), w_dE(nw, 0), w_dC(nw, 0);
            for (int wi = 0; wi < nw; ++wi) {
                int l = indep[wi].l, rr = indep[wi].r;
                i64 g0 = 0, e0 = 0, g1 = 0, e1 = 0, c0 = 0, c1 = 0, t0 = pT[l], t1 = pT[l];
                auto ae = [&](int u, int v, i64& g, i64& e) { u32 pk = sr[u * st + v]; g += i64(pk >> 10U); e += i64(pk & 1023U); };
                if (l > 1) { ae(base[l - 1], base[l], g0, e0); ae(base[l - 1], alt[l], g1, e1); }
                for (int k = l; k < rr; ++k) { ae(base[k], base[k + 1], g0, e0); ae(alt[k], alt[k + 1], g1, e1); }
                if (rr < N) { ae(base[rr], base[rr + 1], g0, e0); ae(alt[rr], base[rr + 1], g1, e1); }
                for (int k = l; k <= rr; ++k) {
                    c0 += Pi_[base[k]] * t0 + Po_[base[k]] * O_[base[k]]; t0 += O_[base[k]];
                    c1 += Pi_[alt[k]] * t1 + Po_[alt[k]] * O_[alt[k]]; t1 += O_[alt[k]];
                }
                w_dG[wi] = g1 - g0; w_dE[wi] = e1 - e0; w_dC[wi] = c1 - c0;
            }

            // Sweep cost-lagrange multiplier lam to pick best feasible subset of windows!
            const double lams[4] = {1.0, 1.3, 2.0, 4.0};
            for (int li = 0; li < 4; ++li) {
                double lam = lams[li];
                Vi trial = base;
                int changed = 0;
                for (int wi = 0; wi < nw; ++wi) {
                    double sc = double(w_dG[wi]) * (1e-3 * iqg) - double(w_dE[wi]) * 2e-6 - lam * double(w_dC[wi]) * inv_B;
                    if (sc > 1e-12) {
                        for (int k = indep[wi].l; k <= indep[wi].r; ++k) trial[k] = alt[k];
                        ++changed;
                    }
                }
                if (changed == 0) continue;
                EvalMetrics tm = eval_ex(trial);
                if (tm.cost > data.B && tm.cost <= data.B + data.B / 30) {
                    StateAux aux; aux.init(trial, O_, Pi_, N);
                    repair_cost(trial, aux, tm, r, 0.002);
                }
                if (tm.cost <= data.B && tm.F > best_m.F + 1e-12 && verify_valid(trial)) {
                    best_m = tm; best_pi = std::move(trial); found = true;
                }
            }
            // Also try best single-window swap on base
            for (int wi = 0; wi < nw; ++wi) {
                if (cur_m.cost + w_dC[wi] > data.B) continue;
                double nf = calc_F(cur_m.cost + w_dC[wi], cur_m.G_int + w_dG[wi], cur_m.E_int + w_dE[wi]);
                if (nf > max(best_m.F, target_F) + 1e-12) {
                    Vi trial = base;
                    for (int k = indep[wi].l; k <= indep[wi].r; ++k) trial[k] = alt[k];
                    EvalMetrics tm = eval_ex(trial);
                    if (tm.cost <= data.B && tm.F > best_m.F + 1e-12 && verify_valid(trial)) {
                        best_m = tm; best_pi = std::move(trial); found = true;
                    }
                }
            }
        }
        if (found) { child = std::move(best_pi); cm = best_m; }
        return found;
    }

    // ==================== Directed ATSP-EAX (AB-Cycle Decomposition + Valid Patching) ====================

    bool cross_eax(const Vi& A, const Vi& B, Vi& child, EvalMetrics& cm, Rng& r, int n_trials = 3) const {
        if (N < 6) return false;
        Vi nA(N + 1, 0), nB(N + 1, 0), pB(N + 1, 0);
        nA[0] = A[1]; nB[0] = B[1]; pB[B[1]] = 0;
        for (int k = 1; k < N; ++k) { nA[A[k]] = A[k + 1]; nB[B[k]] = B[k + 1]; pB[B[k + 1]] = B[k]; }
        nA[A[N]] = 0; nB[B[N]] = 0; pB[0] = B[N];

        // Decompose E(A) \triangle E(B) into unique directed AB-cycles via u -> pB[nA[u]]
        std::vector<uint8_t> vis(N + 1, 0);
        std::vector<Vi> cycles;
        for (int u = 0; u <= N; ++u) {
            if (vis[u]) continue;
            Vi cyc;
            int cur = u;
            while (!vis[cur]) {
                vis[cur] = 1;
                cyc.push_back(cur);
                cur = pB[nA[cur]];
            }
            if (cyc.size() >= 2U) cycles.push_back(std::move(cyc));
        }
        if (cycles.empty()) return false;

        EvalMetrics mA = eval_ex(A);
        double iqg = 1.0 / max(10.0, Q_sum + double(mA.G_int) * 1e-3);
        double ac = alpha_cost(), bd = beta_disp();
        auto w_patch = [&](int u, int v) -> double {
            if (u == 0 || v == 0) return 0.0;
            return cand_w(u, v, iqg, ac, bd);
        };

        bool found = false;
        Vi best_pi;
        EvalMetrics best_m;
        best_m.F = -1e100;

        for (int tr = 0; tr < n_trials; ++tr) {
            // Pick 1..min(3, n_cycles) AB-cycles (prefer shorter cycles so subtour patching is clean!)
            Vi nxt = nA;
            int nc = int(cycles.size());
            int take = (tr == 0) ? 1 : r.rng(1, min(3, nc));
            std::vector<uint8_t> picked(nc, 0);
            for (int k = 0; k < take; ++k) {
                int ci = int(r.u(u32(nc)));
                if (picked[ci]) continue;
                picked[ci] = 1;
                // Apply directed AB-cycle: for every u in cyc, replace A-edge (u -> nA[u]) with B-edge (u -> nB[u])!
                // Wait: verify! In cycle u_0, u_1, ..., u_{L-1}, u_{i+1} = pB[nA[u_i]], so nB[u_{i+1}] = nA[u_i].
                // Thus the set of targets {nA[u] : u in cyc} == {nB[u] : u in cyc}!!
                // Replacing nxt[u] = nB[u] for all u in cyc preserves EXACT bijection on {0..N}!
                for (int u : cycles[ci]) nxt[u] = nB[u];
            }

            // Merge subtour cycles into the open path starting at 0 -> nxt[0]
            int guard = 0;
            while (++guard <= N) {
                std::vector<int> comp(N + 1, -1);
                Vi path;
                path.reserve(N + 1);
                int cur = nxt[0];
                comp[0] = 0;
                while (cur >= 1 && cur <= N && comp[cur] == -1) {
                    comp[cur] = 0;
                    path.push_back(cur);
                    cur = nxt[cur];
                }
                if (int(path.size()) == N) break;

                // Find smallest subtour cycle
                Vi best_cyc;
                for (int i = 1; i <= N; ++i) {
                    if (comp[i] == -1) {
                        Vi cyc;
                        int x = i;
                        while (x >= 1 && x <= N && comp[x] == -1) { comp[x] = 1; cyc.push_back(x); x = nxt[x]; }
                        if (best_cyc.empty() || cyc.size() < best_cyc.size()) best_cyc = std::move(cyc);
                    }
                }
                if (best_cyc.empty()) break;

                // Patch best_cyc into open path minimizing loss + DAG/interval penalty
                double best_loss = 1e100;
                int btype = 0, bu = -1, bx = -1;
                int p_start = path.empty() ? 0 : path.front();
                int p_end = path.empty() ? 0 : path.back();

                // Sample path positions if path is huge so patching stays < 0.2ms
                int ps = int(path.size());
                int p_step = (ps * int(best_cyc.size()) > 6000) ? max(1, ps / 80) : 1;

                for (int x : best_cyc) {
                    int y = nxt[x];
                    double wxy = w_patch(x, y);
                    if (p_end > 0) {
                        double loss = wxy - w_patch(p_end, y);
                        if (has_dag && desc[y].test(p_end)) loss += 5.0;
                        if (loss < best_loss) { best_loss = loss; btype = 1; bx = x; }
                    }
                    if (p_start > 0) {
                        double loss = wxy - w_patch(x, p_start);
                        if (has_dag && desc[p_start].test(x)) loss += 5.0;
                        if (loss < best_loss) { best_loss = loss; btype = 2; bx = x; }
                    }
                    for (int pi_i = 0; pi_i + 1 < ps; pi_i += p_step) {
                        int u = path[pi_i], v = path[pi_i + 1];
                        double loss = (w_patch(u, v) + wxy) - (w_patch(u, y) + w_patch(x, v));
                        if (has_dag && (desc[y].test(u) || desc[v].test(x))) loss += 5.0;
                        if (loss < best_loss) { best_loss = loss; btype = 0; bu = u; bx = x; }
                    }
                }
                if (bx < 0) break;
                int y = nxt[bx];
                if (btype == 0) { int v = nxt[bu]; nxt[bu] = y; nxt[bx] = v; }
                else if (btype == 1) { nxt[p_end] = y; nxt[bx] = 0; }
                else { nxt[bx] = p_start; nxt[0] = y; }
            }

            // Extract permutation
            Vi trial(N + 2, 0), rpos(N + 1, 0);
            int cur = nxt[0], cnt_n = 0;
            while (cur >= 1 && cur <= N && cnt_n < N && rpos[cur] == 0) {
                trial[++cnt_n] = cur; rpos[cur] = cnt_n; cur = nxt[cur];
            }
            if (cnt_n != N) continue;

            // Project onto DAG if any DAG edge violated (preserving child arcs!)
            if (has_dag) {
                bool dag_bad = false;
                for (const auto& e : data.edges) if (!(rpos[e.first] < rpos[e.second])) { dag_bad = true; break; }
                if (dag_bad) {
                    Vi id = base_in, av, rem(N + 2, 0);
                    av.reserve(N);
                    for (int i = 1; i <= N; ++i) { if (id[i] == 0) av.push_back(i); ++rem[clamp(Rb[i], 1, N)]; }
                    Vi proj(N + 2, 0);
                    int prev = 0;
                    for (int k = 1; k <= N; ++k) {
                        int dc = dcrit(k, rem);
                        bool ha = false, hr = false;
                        for (int u : av) if (Rb[u] <= dc) { ha = true; if (L[u] <= k) { hr = true; break; } }
                        int bi = -1; double bk = 1e100;
                        for (int idx = 0; idx < int(av.size()); ++idx) {
                            int u = av[idx];
                            if ((ha && Rb[u] > dc) || (hr && L[u] > k)) continue;
                            double ep = (L[u] > k) ? double(L[u] - k) * 1e6 : 0.0;
                            double ab = (prev > 0 && nxt[prev] == u) ? -1e4 : 0.0;
                            double key = ep + ab + double(rpos[u]);
                            if (key < bk) { bk = key; bi = idx; }
                        }
                        if (bi < 0) bi = 0;
                        int ch = av[bi]; av[bi] = av.back(); av.pop_back();
                        proj[k] = ch; --rem[clamp(Rb[ch], 1, N)]; prev = ch;
                        for (int v : adj[ch]) if (--id[v] == 0) av.push_back(v);
                    }
                    trial = std::move(proj);
                }
            }

            EvalMetrics tm = eval_ex(trial);
            int vi = iv_viol(trial);
            if (vi > 0 || tm.cost > data.B) {
                if (vi <= max(10, N / 8) && tm.cost <= data.B + data.B / 6) {
                    if (!repair_feas(trial, tm, r, 0.015)) continue;
                } else continue;
            }
            if (verify_valid(trial) && tm.F > best_m.F + 1e-12) {
                best_m = tm; best_pi = std::move(trial); found = true;
            }
        }
        if (found) { child = std::move(best_pi); cm = best_m; }
        return found;
    }

    static int edge_dist(const Vi& A, const Vi& B, int N) {
        Vi nA(N + 1, 0);
        for (int k = 1; k < N; ++k) nA[A[k]] = A[k + 1];
        int same = 0;
        for (int k = 1; k < N; ++k) if (nA[B[k]] == B[k + 1]) ++same;
        return (N - 1) - same;
    }

    // ==================== Parallel Tempering (4 Replicas) + Metropolis Exchange + Periodic Internal IPT ====================

    void run_pt(const std::vector<Vi>& init_seeds, Vi& bpi, EvalMetrics& bm, Rng& r, double end_s) const {
        if (N <= 1 || mov.empty()) return;
        double s0 = elap(), bud = end_s - s0;
        if (bud <= 0.02 || s0 >= TL) return;

        static constexpr int NR = 4;
        static constexpr int NOPS = 8;
        const i64 B = data.B;
        const int nm = int(mov.size()), max_ch = max(2, min(N / 2, N - 1));

        // Calibrate dmed once on best seed
        StateAux aux0; aux0.init(bpi, O_, Pi_, N);
        double dmed = 0.0;
        auto tp = calib_T(bpi, aux0, bm, B, r, 0.42, 0.0045, dmed);
        double eff_dmed = tp.first / 0.42;

        // 4 temperatures spanning phase transition: [0.004, 0.015, 0.055, 0.20] * eff_dmed
        const double T_mult[NR] = {0.004, 0.015, 0.055, 0.200};
        double T_cur[NR], inv_T[NR], cut_v[NR];
        for (int ri = 0; ri < NR; ++ri) {
            T_cur[ri] = max(1e-8, T_mult[ri] * eff_dmed);
            inv_T[ri] = 1.0 / T_cur[ri];
            cut_v[ri] = -12.0 * T_cur[ri];
        }

        const bool uo = (rho_B >= 0.65 || bm.cost > (B * 88) / 100);
        const double eps0 = uo ? ((rho_B > 0.92) ? 0.040 : 0.025) : 0.0;

        struct Rep {
            Vi pi;
            StateAux aux;
            EvalMetrics cur;
            double lam_B = 4.0, eps = 0.0, mu_B = 0.0, c_pen = 0.0, c_eff = 0.0, c_qg = 1.0, iqg = 1.0, tw = 0.0;
            i64 ccap = 0;
            int wpos[512], nw = 0;
            double ow[NOPS] = {0.07, 0.26, 0.20, 0.10, 0.06, 0.13, 0.11, 0.07};
            u32 cdf[NOPS];
            u32 otr[NOPS] = {0}, oac[NOPS] = {0}, oim[NOPS] = {0}, wa = 0, wf = 0;
            double ogn[NOPS] = {0.0};
            void reb_cdf() {
                double s = 0.0; for (int i = 0; i < NOPS; ++i) s += ow[i];
                u32 a = 0;
                for (int i = 0; i < NOPS - 1; ++i) { a += u32(std::llround((ow[i] / s) * 1024.0)); cdf[i] = min<u32>(1023U, a); }
                cdf[NOPS - 1] = 1024U;
            }
        };
        const double fl[NOPS] = {0.03, 0.18, 0.15, 0.05, 0.04, 0.07, 0.07, 0.04};
        const double mx[NOPS] = {0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12};

        std::vector<Rep> reps(NR);
        for (int ri = 0; ri < NR; ++ri) {
            Rep& rp = reps[ri];
            rp.pi = (ri < int(init_seeds.size())) ? init_seeds[ri] : bpi;
            rp.cur = eval_ex(rp.pi);
            rp.aux.init(rp.pi, O_, Pi_, N);
            rp.lam_B = clamp(max(2.0, 4.0 * (dmed / 0.005)), 2.0, 40.0);
            rp.eps = (ri == 0) ? 0.0 : eps0; // Coldest replica stays strictly feasible!
            rp.ccap = B + i64(double(B) * rp.eps);
            rp.mu_B = (ri == 0 || !uo) ? 0.0 : (0.5 * T_cur[ri]);
            rp.c_pen = (rp.cur.cost <= B) ? 0.0 : (rp.lam_B * double(rp.cur.cost - B) * inv_B + rp.mu_B);
            rp.c_eff = rp.cur.F - rp.c_pen;
            rp.c_qg = max(1e-12, Q_sum + double(rp.cur.G_int) * 1e-3);
            rp.iqg = 1.0 / rp.c_qg;
            rp.tw = refresh_weak(rp.pi, rp.iqg, rp.wpos, rp.nw);
            rp.reb_cdf();
        }

        int swap_att = 0, swap_acc = 0, ipt_calls = 0, ipt_imps = 0;
        double next_ipt = s0 + 0.40;
        u64 chunk = 0;

        while (true) {
            double ns = elap();
            if (ns >= end_s || ns >= TL) break;
            double pr = clamp((ns - s0) / bud, 0.0, 1.0);
            // Gentle late-stage cooling in final 15% (scale 1.0 -> 0.45)
            double t_scale = (pr > 0.85) ? (1.0 - 0.55 * ((pr - 0.85) / 0.15)) : 1.0;
            for (int ri = 0; ri < NR; ++ri) {
                T_cur[ri] = max(1e-8, T_mult[ri] * eff_dmed * t_scale);
                inv_T[ri] = 1.0 / T_cur[ri];
                cut_v[ri] = -12.0 * T_cur[ri];
            }

            // Advance each replica by 2,048 SA iterations
            for (int ri = 0; ri < NR; ++ri) {
                Rep& rp = reps[ri];
                double T = T_cur[ri], iT = inv_T[ri], cut = cut_v[ri];
                bool use_osc = uo && (ri > 0) && (pr < 0.88);
                rp.eps = use_osc ? (eps0 * (1.0 - pr / 0.88)) : 0.0;
                rp.ccap = B + i64(double(B) * rp.eps);
                rp.mu_B = use_osc ? (0.5 * T) : 0.0;
                if (!use_osc && rp.cur.cost > B) {
                    if (!repair_cost(rp.pi, rp.aux, rp.cur, r, 0.010)) {
                        rp.pi = bpi; rp.cur = bm; rp.aux.rebuild(1, N, rp.pi, O_, Pi_);
                    }
                    rp.c_qg = max(1e-12, Q_sum + double(rp.cur.G_int) * 1e-3); rp.iqg = 1.0 / rp.c_qg;
                }
                auto cpen = [&](i64 c) noexcept { return (!use_osc || c <= B) ? 0.0 : (rp.lam_B * double(c - B) * inv_B + rp.mu_B); };
                rp.c_pen = cpen(rp.cur.cost); rp.c_eff = rp.cur.F - rp.c_pen;

                if ((chunk & 3ULL) == 0ULL) rp.tw = refresh_weak(rp.pi, rp.iqg, rp.wpos, rp.nw);

                auto set_ins = [&](int& mt, int& mi, int& mj, int& mk, int a, int b) noexcept {
                    if (a != b && b >= 1 && b <= N) { mt = 1; if (a < b) { mi = a - 1; mj = a; mk = b; } else { mi = b - 1; mj = a - 1; mk = a; } }
                };
                auto set_or = [&](int& mt, int& mi, int& mj, int& mk, int a, int Lb, int b) noexcept {
                    if (a != b && a >= 1 && b >= 1 && Lb >= 1 && a + Lb - 1 <= N && b + Lb - 1 <= N) {
                        mt = 1;
                        if (a < b) { mi = a - 1; mj = a + Lb - 1; mk = b + Lb - 1; }
                        else { mi = b - 1; mj = a - 1; mk = a + Lb - 1; }
                    }
                };
                auto set_swp = [&](int& mt, int& mi, int& mj, int& mk, int x, int y) noexcept {
                    int a = min(x, y), b = max(x, y);
                    if (a == b || a < 1 || b > N) return;
                    if (b == a + 1) { mt = 1; mi = a - 1; mj = a; mk = b; }
                    else if (a >= L[rp.pi[b]] && a <= Rb[rp.pi[b]] && b >= L[rp.pi[a]] && b <= Rb[rp.pi[a]]) { mt = 2; mi = a; mj = b; }
                };

                for (int step = 0; step < 2048; ++step) {
                    int mt = 0, mi = 0, mj = 0, mk = 0;
                    u32 rop = r.u(1024); int oid = 0;
                    while (oid < NOPS - 1 && rop >= rp.cdf[oid]) ++oid;
                    ++rp.otr[oid];

                    if (oid == 0) {
                        int k = r.rng(1, N - 1); mt = 1; mi = k - 1; mj = k; mk = k + 1;
                    } else if (oid == 1) {
                        int u = (!lock_struct && rp.nw > 0 && r.u(2) == 0) ? rp.pi[rp.wpos[r.u(u32(rp.nw))] + int(r.u(2))] : r.rng(1, N);
                        bool uf = (L[u] == Rb[u]), od = (r.u(2) == 0);
                        const auto& cl = od ? cand_out[u] : cand_in[u];
                        if (!cl.empty()) {
                            int v = r.pick_cand(cl), a = rp.aux.pos[u], p = rp.aux.pos[v]; u32 sub = r.u(100);
                            if (!uf) {
                                if (sub < 55) set_ins(mt, mi, mj, mk, a, od ? ((a < p) ? (p - 1) : p) : ((a < p) ? p : (p + 1)));
                                else if (sub < 80 && N >= 4) {
                                    int Lb = r.rng(2, min(4, N - 1)), bs = od ? (a - Lb + 1) : a, be = bs + Lb - 1;
                                    if (bs >= 1 && be <= N && (p < bs || p > be)) set_or(mt, mi, mj, mk, bs, Lb, od ? ((be < p) ? (p - Lb) : p) : ((be < p) ? (p - Lb + 1) : (p + 1)));
                                } else if (N >= 3) { int tp = od ? (p - 1) : (p + 1); if (tp >= 1 && tp <= N && a != tp && a != p) set_swp(mt, mi, mj, mk, a, tp); }
                            } else if (L[v] < Rb[v]) {
                                int tp = od ? (a + 1) : (a - 1);
                                if (tp >= 1 && tp <= N && p != tp) { if ((od ? (p > a) : (p < a)) && sub < 65) set_ins(mt, mi, mj, mk, p, tp); else if (N >= 3) set_swp(mt, mi, mj, mk, p, tp); }
                            }
                        }
                    } else if (oid == 2 && N >= 3) {
                        if (r.u(4) != 0) {
                            int i = (rp.nw > 0 && r.u(2) == 0) ? rp.wpos[r.u(u32(rp.nw))] : r.rng(1, N - 2);
                            if (i >= 1 && i <= N - 2) {
                                const auto& co = cand_out[rp.pi[i]];
                                if (!co.empty()) {
                                    int j = rp.aux.pos[r.pick_cand(co)] - 1;
                                    if (j > i && j < N) {
                                        int k = -1; u32 cs = r.u(20);
                                        if (cs < 10) { const auto& ci = cand_in[rp.pi[i + 1]]; if (!ci.empty()) k = rp.aux.pos[r.pick_cand(ci)]; }
                                        else if (cs < 19) { const auto& co2 = cand_out[rp.pi[j]]; if (!co2.empty()) k = rp.aux.pos[r.pick_cand(co2)] - 1; }
                                        else k = N;
                                        if (k > j && k <= N) { mt = 1; mi = i; mj = j; mk = k; }
                                    }
                                }
                            }
                        } else {
                            int j = (rp.nw > 0 && r.u(2) == 0) ? rp.wpos[r.u(u32(rp.nw))] : r.rng(1, N - 1);
                            const auto& co = cand_out[rp.pi[j]];
                            if (!co.empty()) {
                                int k = rp.aux.pos[r.pick_cand(co)] - 1;
                                if (k > j && k <= N) {
                                    const auto& co2 = cand_out[rp.pi[k]];
                                    if (!co2.empty()) { int i = rp.aux.pos[r.pick_cand(co2)] - 1; if (i >= 0 && i < j) { mt = 1; mi = i; mj = j; mk = k; } }
                                }
                            }
                        }
                    } else if (oid == 3) {
                        int u = mov[r.u(u32(nm))], a = rp.aux.pos[u], lo = L[u], hi = Rb[u];
                        if (step & 1) { lo = max(lo, a - 24); hi = min(hi, a + 24); }
                        if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_ins(mt, mi, mj, mk, a, b); }
                    } else if (oid == 4 && N >= 3) {
                        int Lb = r.rng(2, min(5, N - 1)), a = r.rng(1, N - Lb + 1), lo = 1, hi = N - Lb + 1;
                        for (int i = 0; i < Lb; ++i) { int w = rp.pi[a + i]; lo = max(lo, L[w] - i); hi = min(hi, Rb[w] - i); }
                        if (step & 1) { lo = max(lo, a - 32); hi = min(hi, a + 32); }
                        if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_or(mt, mi, mj, mk, a, Lb, b); }
                    } else if (oid == 5 && N >= 4) {
                        int a = 1, Lb = 1; find_chain(rp.pi, r.rng(1, N), rp.tw, rp.iqg, max_ch, a, Lb);
                        if (Lb >= 2 && Lb < N) {
                            int b = a;
                            if (r.u(2) == 0) {
                                bool ue = (r.u(2) == 0); const auto& cl = ue ? cand_out[rp.pi[a + Lb - 1]] : cand_in[rp.pi[a]];
                                if (!cl.empty()) { int p = rp.aux.pos[r.pick_cand(cl)]; if (p < a || p > a + Lb - 1) b = ue ? ((a + Lb - 1 < p) ? (p - Lb) : p) : ((a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1)); }
                            }
                            if (b == a || b < 1 || b + Lb - 1 > N) {
                                int hb = N - Lb + 1, lo, hi;
                                if (!lock_struct && r.u(2) == 0) {
                                    int rr = a + Lb - 1;
                                    double cr = double(rp.aux.pO[rr] - rp.aux.pO[a - 1]) / double(max<i64>(1, rp.aux.pP[rr] - rp.aux.pP[a - 1]));
                                    int tgt = clamp(int(std::lower_bound(sr_s.begin() + 1, sr_s.begin() + N + 1, cr) - sr_s.begin()), 1, hb);
                                    lo = max(1, tgt - 24); hi = min(hb, tgt + 24);
                                } else { lo = max(1, a - 48); hi = min(hb, a + 48); }
                                if (a >= lo && a <= hi) { if (lo < hi) { b = r.rng(lo, hi - 1); if (b >= a) ++b; } }
                                else if (lo <= hi) b = r.rng(lo, hi);
                            }
                            set_or(mt, mi, mj, mk, a, Lb, b);
                        }
                    } else if (oid == 6 && N >= 3) {
                        if (r.u(100) < 60 || N < 5) {
                            int ms = min(8, N), L1 = r.rng(1, min(4, ms - 1)), mn2 = (L1 == 1) ? 2 : 1, mx2 = min(4, ms - L1);
                            if (mn2 <= mx2) { int L2 = r.rng(mn2, mx2), a = r.rng(1, N - L1 - L2 + 1); mt = 1; mi = a - 1; mj = a + L1 - 1; mk = a + L1 + L2 - 1; }
                        } else {
                            int k = (rp.nw > 0 && r.u(2) == 0) ? rp.wpos[r.u(u32(rp.nw))] : r.rng(1, N - 1);
                            int l1 = k, r2 = k + 1, cap2 = min(max_ch, 64), half = max(2, cap2 / 2);
                            while (l1 > 1 && (k - l1 + 1) < half && ew(rp.pi[l1 - 1], rp.pi[l1], rp.iqg) > rp.tw) --l1;
                            while (r2 < N && (r2 - k) < half && ew(rp.pi[r2], rp.pi[r2 + 1], rp.iqg) > rp.tw) ++r2;
                            int L1 = k - l1 + 1, L2 = r2 - k;
                            if (L1 + L2 >= 3 && L1 + L2 <= cap2) { mt = 1; mi = l1 - 1; mj = k; mk = r2; }
                        }
                    } else if (N >= 3) {
                        int u = mov[r.u(u32(nm))], a = rp.aux.pos[u], lo = L[u], hi = Rb[u];
                        if (lo < hi) {
                            if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                            int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                            set_swp(mt, mi, mj, mk, a, b);
                        }
                    }
                    if (mt == 0) continue;

                    i64 dC = (mt == 1) ? rot_dC(rp.aux, mi, mj, mk) : swp_dC(rp.aux, rp.pi, mi, mj);
                    i64 nc = rp.cur.cost + dC;
                    if (nc > rp.ccap) continue;
                    i64 dG = 0, dE = 0;
                    if (mt == 1) rot_dGE(rp.pi, mi, mj, mk, dG, dE);
                    else swp_dGE(rp.pi, mi, mj, dG, dE);

                    double dG_d = double(dG) * 1e-3, np = cpen(nc);
                    if (rp.c_qg + dG_d > 1e-12 && (dG_d * rp.iqg - double(dC) * inv_B - double(dE) * 2e-6 - np + rp.c_pen) <= cut) continue;

                    i64 nG = rp.cur.G_int + dG, nE = rp.cur.E_int + dE;
                    double nr = calc_F(nc, nG, nE), ne = nr - np, dF = ne - rp.c_eff;
                    if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * iT)))) continue;

                    bool ok = (mt == 1) ? feas_rot(rp.pi, mi, mj, mk) : feas_swp(rp.pi, mi, mj);
                    if (!ok) continue;

                    if (mt == 1) rp.aux.apply_rot(rp.pi, mi, mj, mk, O_, Pi_);
                    else rp.aux.apply_swp(rp.pi, mi, mj, O_, Pi_);
                    rp.cur.cost = nc; rp.cur.G_int = nG; rp.cur.E_int = nE; rp.cur.F = nr;
                    rp.c_pen = np; rp.c_eff = ne; rp.c_qg = max(1e-12, Q_sum + double(nG) * 1e-3); rp.iqg = 1.0 / rp.c_qg;
                    ++rp.oac[oid];
                    if (dF > T) { ++rp.oim[oid]; rp.ogn[oid] += dF; }
                    if (use_osc) { ++rp.wa; if (nc <= B) ++rp.wf; }

                    if (nc <= B && nr > bm.F + 1e-13) {
                        EvalMetrics ex = eval_ex(rp.pi);
                        if (ex.cost <= B && ex.F > bm.F) { rp.ogn[oid] += 4.0 * (ex.F - max(bm.F, ex.F - 1.0)); bm = ex; bpi = rp.pi; rp.oim[oid] += 2U; }
                        rp.cur = ex; rp.c_pen = cpen(rp.cur.cost); rp.c_eff = rp.cur.F - rp.c_pen; rp.c_qg = max(1e-12, Q_sum + double(rp.cur.G_int) * 1e-3); rp.iqg = 1.0 / rp.c_qg;
                    }
                }

                // Update bandit & oscillation for replica
                if (use_osc && rp.wa > 0) {
                    double fr = double(rp.wf) / double(rp.wa);
                    if (fr < 0.50) rp.lam_B = min(500.0, rp.lam_B * 1.25);
                    else if (fr > 0.85 && rho_B > 0.70) rp.lam_B = max(1.0, rp.lam_B * 0.85);
                    rp.wa = rp.wf = 0;
                }
                if ((chunk & 3ULL) == 3ULL) {
                    u64 tsig = 0;
                    for (int i = 0; i < NOPS; ++i) tsig += u64(rp.oac[i]) + 5ULL * u64(rp.oim[i]);
                    if (tsig >= 8ULL) {
                        double rv[NOPS], gv[NOPS], sr = 0.0, sg = 0.0;
                        for (int i = 0; i < NOPS; ++i) { double tr = max(1.0, double(rp.otr[i])); rv[i] = double(rp.oac[i] + 5U * rp.oim[i]) / tr; gv[i] = rp.ogn[i] / tr; sr += rv[i]; sg += gv[i]; }
                        if (sr > 0.0) {
                            double sumw = 0.0;
                            for (int i = 0; i < NOPS; ++i) { double rn = rv[i] / sr, gn = (sg > 0.0) ? (gv[i] / sg) : rn; rp.ow[i] = clamp(0.80 * rp.ow[i] + 0.20 * (0.5 * rn + 0.5 * gn), fl[i], mx[i]); sumw += rp.ow[i]; }
                            if (sumw > 0.0) for (int i = 0; i < NOPS; ++i) rp.ow[i] = clamp(rp.ow[i] / sumw, fl[i], mx[i]);
                            rp.reb_cdf();
                        }
                    }
                    for (int i = 0; i < NOPS; ++i) { rp.otr[i] = rp.oac[i] = rp.oim[i] = 0; rp.ogn[i] = 0.0; }
                }
            }

            // Metropolis Replica Exchange between adjacent temperatures (even/odd parity alternation)
            int par = int(chunk & 1ULL);
            for (int ri = par; ri + 1 < NR; ri += 2) {
                if (reps[ri + 1].cur.cost > reps[ri].ccap) continue; // respect colder replica's budget cap
                ++swap_att;
                double delta = (inv_T[ri] - inv_T[ri + 1]) * (reps[ri + 1].c_eff - reps[ri].c_eff);
                if (delta >= 0.0 || (delta > -12.0 && r.dbl() < std::exp(delta))) {
                    swap(reps[ri].pi, reps[ri + 1].pi);
                    swap(reps[ri].aux, reps[ri + 1].aux);
                    swap(reps[ri].cur, reps[ri + 1].cur);
                    swap(reps[ri].c_qg, reps[ri + 1].c_qg);
                    swap(reps[ri].iqg, reps[ri + 1].iqg);
                    ++swap_acc;
                }
            }

            // Every 0.40s: run Generalized Internal IPT between 2 best distinct replicas (or rep[0] & rep[1])
            if (elap() >= next_ipt && elap() < end_s - 0.05) {
                next_ipt = elap() + 0.40;
                int a_i = 0, b_i = 1;
                if (reps[1].cur.cost > B) {
                    b_i = -1;
                    for (int ri = 1; ri < NR; ++ri) if (reps[ri].cur.cost <= B) { b_i = ri; break; }
                }
                if (b_i >= 0 && edge_dist(reps[a_i].pi, reps[b_i].pi, N) > 0) {
                    ++ipt_calls;
                    Vi ch; EvalMetrics cm;
                    if (cross_ipt(reps[a_i].pi, reps[b_i].pi, ch, cm, r)) {
                        if (cm.cost <= B && cm.F > max(reps[a_i].cur.F, reps[b_i].cur.F) + 1e-12) {
                            ++ipt_imps;
                            reps[0].pi = ch; reps[0].cur = cm; reps[0].aux.rebuild(1, N, reps[0].pi, O_, Pi_);
                            if (cm.F > bm.F + 1e-13 && verify_valid(ch)) { bm = cm; bpi = ch; }
                        }
                    }
                }
            }
            ++chunk;
        }
        std::fprintf(stderr, "[ARCH_Z_PT] TL=%.2f chunks=%llu swaps=%d/%d ipt=%d/%d\n",
                     TL, (unsigned long long)chunk, swap_acc, swap_att, ipt_imps, ipt_calls);
    }
};

inline Vi solve_impl(const ProblemData& data) {
    if (data.N <= 0) return {};
    if (data.N == 1) return {1};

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

    if (!has_v) {
        bpi = infs.empty() ? ctx.build_c(0, r) : infs.front().pi;
        bm = ctx.eval_ex(bpi);
    } else if (!ctx.mov.empty() && ctx.elap() < TL) {
        if (data.N <= 12) {
            ctx.wdp(bpi, bm, data.N, 0.15);
            ctx.polish(bpi, bm);
            if (data.N >= 3 && ctx.elap() < TL - 0.30) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, min(TL - 0.05, ctx.elap() + 0.25), true, 0.70, 0.01);
                ctx.polish(bpi, bm); ctx.wdp(bpi, bm, data.N, 0.15);
            }
        } else {
            // Conditional Hungarian #2 with 0.85*G_ap floor
            double g_seed = double(bm.G_int) * 1e-3, g_ref = max(g_seed, 0.85 * ctx.G_ap);
            if (ctx.elap() < TL - 1.0 && abs(g_ref - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.05) {
                ctx.rebuild_candidates(g_ref);
            }

            // Arch Z: Parallel Tempering (4 Replicas) + 0-ms C1_dual Beam + Periodic Internal IPT
            std::vector<Vi> pt_seeds;
            pt_seeds.push_back(bpi);
            for (int m = 0; m < 12 && pt_seeds.size() < 4U; ++m) {
                Vi c = ctx.build_c(m, r); EvalMetrics em = ctx.eval_ex(c);
                if (ctx.iv_viol(c) == 0 && em.cost <= data.B && ctx.verify_valid(c)) pt_seeds.push_back(std::move(c));
            }
            ctx.run_pt(pt_seeds, bpi, bm, r, TL - 0.35);
            ctx.polish(bpi, bm);
            double re = TL - ctx.elap();
            if (re > 0.03) { ctx.wdp(bpi, bm, 14, min(0.18, re)); ctx.polish(bpi, bm); }
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);
        }
    }

    if (!ctx.verify_valid(bpi)) {
#ifdef LOCAL
        std::fprintf(stderr, "[WARN] Final verify_valid failed; falling back to last_verified_pi.\n");
#endif
        if (!lvp.empty()) bpi = lvp;
    }

    Vi ans(data.N);
    for (int k = 1; k <= data.N; ++k) ans[k - 1] = bpi[k];
    return ans;
}

} // namespace solver_detail

inline std::vector<int> solve(const ProblemData& data) {
    return solver_detail::solve_impl(data);
}

#include <cstdlib>
#include "../../src/output.hpp"

int main(int argc, char** argv) {
    if (argc >= 2) {
        solver_detail::TL = std::atof(argv[1]);
        solver_detail::WALL_TL = std::max(16.0, solver_detail::TL * 2.5 + 4.0);
    }
    ProblemData data = read_input();
    std::vector<int> order = solve(data);
    write_output(order);
    return 0;
}
