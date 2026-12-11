// Parameterized v06-Clean Research Harness for v08 Levers 1-4 (scripts/analysis/probe_v08_harness.cpp)
// Base: exact clean v06 (experiments/archive/solver_v06.hpp) WITHOUT modifying src/ or submit/.
// Compile: g++ -O2 -std=c++17 -Isrc -Wall -Wextra scripts/analysis/probe_v08_harness.cpp -o scripts/analysis/probe_v08_harness.exe

#include <algorithm>
#include <array>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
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

#include "input.hpp"
#include "output.hpp"

namespace v08_probe {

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

struct Opts {
    double ac_floor = -1.0;    // -1 = v06 original (0.25 + 1.75*t^2); >=0 -> ac_floor + (2.0-ac_floor)*t^2
    double bd_floor = -1.0;    // -1 = v06 original (0.05 + 0.23*t^2); >=0 -> bd_floor + (0.28-bd_floor)*t^2
    int k_mode = 0;            // 0 = fixed 14/10/8; 1 = ad20/14/12; 2 = ad24/16/12 (when avg_deg>180 && rho_B<0.90)
    int sharp_pick = 0;        // 0 = v06 (50% unif + 50% x^2); 1 = sharp (20% unif + 50% x^2 + 30% x^3)
    int fast_metro = 0;        // 0 = std::log+std::exp; 1 = pre-sampled Metropolis + two-sided ln(1+y) filter
    int beam_w = 0;            // 0 = v06 (N<400?192:96); >0 = custom width
    double beam_ms = 220.0;    // cap_ms when beam_w > 0
    int r2_runs = 1;           // 1 = single Deep SA; 3 or 4 = multi-basin SA + Common-Cut DP Crossover
    int eq4 = 0;               // 0 = 8 ops (v06); 1 = 9 ops (+Eq4 len 2..4, no Cyc3)
    int eject = 0;             // 0 = no selective_eject25; 1 = v06 selective_eject25
    int gap_floor = 0;         // 0 = v06 g_seed; 1 = max(g_seed, 0.85 * G_ap)
};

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
    if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts) == 0)
        return double(ts.tv_sec) + double(ts.tv_nsec) * 1e-9;
    return -1.0;
#endif
}

inline const std::chrono::steady_clock::time_point PROGRAM_WALL_START = std::chrono::steady_clock::now();
inline const double PROGRAM_CPU_START = process_cpu_sec();

static constexpr double TL = 4.65;
static constexpr double WALL_TL = 12.50;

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
    inline int pick_cand(const Vi& cl, int sharp) noexcept {
        u32 sz = u32(cl.size());
        if (sz <= 2U) return cl[u(sz)];
        if (!sharp) {
            if (next_u64() & 1ULL) return cl[u(sz)];
            double x = dbl();
            return cl[min<u32>(sz - 1U, u32(x * x * double(sz)))];
        } else {
            u32 r10 = u(10U);
            if (r10 < 2U) return cl[u(sz)];
            double x = dbl();
            double p = (r10 < 7U) ? (x * x) : (x * x * x);
            return cl[min<u32>(sz - 1U, u32(p * double(sz)))];
        }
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
    inline void apply_eq4(Vi& pi, int a, int b, int len, const i64* O_, const i64* Pi_) noexcept {
        for (int i = 0; i < len; ++i) std::swap(pi[a + i], pi[b + i]);
        rebuild(a, b + len - 1, pi, O_, Pi_);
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

inline void sr_diff4(const u32* sr, int st,
                     int a1, int b1, int a2, int b2, int a3, int b3, int a4, int b4,
                     int c1, int d1, int c2, int d2, int c3, int d3, int c4, int d4,
                     i64& dG, i64& dE) noexcept {
    sr_diff3(sr, st, a1, b1, a2, b2, a3, b3, c1, d1, c2, d2, c3, d3, dG, dE);
    u32 x4 = sr[a4 * st + b4], y4 = sr[c4 * st + d4];
    dG += i64(x4 >> 10U) - i64(y4 >> 10U);
    dE += i64(x4 & 1023U) - i64(y4 & 1023U);
}

struct Stats {
    u64 sa_iters = 0;
    double sa_sec = 0.0;
    u64 log_calls = 0;
    u64 exp_calls = 0;
    double beam_pts = 0.0;
    double beam_ms = 0.0;
    int xover_wins = 0;
    double xover_gain = 0.0;
};

struct Ctx {
    const ProblemData& data;
    const Opts& opt;
    const i64 *O_, *Pi_, *Po_;
    int N, st;
    bool has_dag = false;
    double Q_sum = 0.0, U = 0.0, inv_B = 1.0, avg_w = 0.0, avg_valid_deg = 0.0;

    std::vector<u32> SR;
    std::vector<Vi> adj, desc_list, valid_out, cand_out, cand_in;
    Vi base_in, topo, L, Rb, mov, match_next, sidx;
    std::vector<i64> SO, SP;
    std::vector<Bs> anc, desc;
    std::vector<double> sratio, srank, sr_s;
    i64 C_lb = 0;
    double rho_B = 0.0, g_init_ref = 1.0, G_ap = 0.0;
    std::array<double, 4096> log_tbl;
    mutable Stats stats;

    Ctx(const ProblemData& d, const Opts& o)
        : data(d), opt(o), O_(d.O.data()), Pi_(d.p_in.data()), Po_(d.p_out.data()),
          N(d.N), st(d.N + 1), has_dag(d.M > 0), SR(size_t(d.N + 1) * (d.N + 1), 0U),
          adj(d.N + 1), desc_list(d.N + 1), valid_out(d.N + 1), cand_out(d.N + 1), cand_in(d.N + 1),
          base_in(d.N + 1, 0), L(d.N + 1, 1), Rb(d.N + 1, d.N), match_next(d.N + 1, 0),
          sidx(d.N + 1, 0), SO(d.N + 1, 0), SP(d.N + 1, 0),
          anc(d.N + 1), desc(d.N + 1), sratio(d.N + 1, 0.0), srank(d.N + 1, 0.0), sr_s(d.N + 1, 0.0) {
        inv_B = 1.0 / double(d.B);
        for (int i = 1; i <= N; ++i) { Q_sum += d.Q[i]; sratio[i] = double(O_[i]) / double(Pi_[i]); }
        U = Q_sum + 100.0 * double(N - 1);
        for (int i = 1; i <= N; ++i) {
            int row = i * st;
            for (int j = 1; j <= N; ++j)
                SR[row + j] = (u32(std::llround(d.S[row + j] * 1000.0)) << 10U) | (u32(std::llround(d.R[row + j] * 1000.0)) & 1023U);
        }
        for (int i = 0; i < 4096; ++i) log_tbl[i] = std::log((double(i) + 0.5) / 4096.0);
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
    inline double calc_points(const EvalMetrics& m) const noexcept {
        double qg = Q_sum + double(m.G_int) * 1e-3;
        double qual = (U > 0.0) ? (qg / U) : 1.0;
        return 100.0 * qual * std::exp(-double(m.cost) * inv_B) * std::exp(-double(m.E_int) * 2e-6);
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
    inline double alpha_cost() const noexcept {
        double t = clamp((rho_B - 0.50) / 0.45, 0.0, 1.0);
        if (opt.ac_floor < 0.0) return 0.25 + 1.75 * t * t;
        return opt.ac_floor + (2.0 - opt.ac_floor) * t * t;
    }
    inline double beta_disp() const noexcept {
        double t = clamp((rho_B - 0.65) / 0.33, 0.0, 1.0);
        if (opt.bd_floor < 0.0) return 0.05 + 0.23 * t * t;
        return opt.bd_floor + (0.28 - opt.bd_floor) * t * t;
    }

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
            sidx[u] = k; srank[u] = double(i) * inv_nm1; sr_s[k] = sratio[u];
            SO[k] = SO[k - 1] + O_[u]; SP[k] = SP[k - 1] + Pi_[u];
        }

        topo.reserve(N);
        if (has_dag) {
            for (const auto& e : data.edges) { adj[e.first].push_back(e.second); ++base_in[e.second]; }
            Vi id = base_in;
            for (int i = 1; i <= N; ++i) if (id[i] == 0) topo.push_back(i);
            for (size_t h = 0; h < topo.size(); ++h)
                for (int v : adj[topo[h]]) if (--id[v] == 0) topo.push_back(v);
            for (int u : topo) for (int v : adj[u]) { anc[v].set(u); anc[v] |= anc[u]; }
            for (int i = N - 1; i >= 0; --i) { int u = topo[i]; for (int v : adj[u]) { desc[u].set(v); desc[u] |= desc[v]; } }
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

        mov.reserve(N);
        for (int i = 1; i <= N; ++i) if (L[i] < Rb[i]) mov.push_back(i);

        i64 sp = 0, cc = 0, cv = 0, tot_deg = 0;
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
                if (!jbi && max(li + 1, lj) <= min(ri + 1, rj) && (di & pAnc[j]).none()) { valid_out[i].push_back(j); ++tot_deg; }
                if (!ibj && max(lj + 1, li) <= min(rj + 1, ri) && (pDesc[j] & ai).none()) { valid_out[j].push_back(i); ++tot_deg; }
            }
        }
        avg_valid_deg = double(tot_deg) / double(N);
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
        G_ap = 0.0;
        for (int u = 1; u <= N; ++u) {
            int v = match_next[u];
            if (v >= 1 && v <= N) G_ap += double(SR[u * st + v] >> 10U) * 1e-3;
        }
    }

    void rebuild_candidates(double G_ref) {
        double inv_qg = 1.0 / max(10.0, Q_sum + G_ref), ac = alpha_cost(), bd = beta_disp();
        int k_sd = 14, k_rc = 10, k_raw = 8;
        if (opt.k_mode == 1 && avg_valid_deg > 180.0 && rho_B < 0.90) { k_sd = 20; k_rc = 14; k_raw = 12; }
        else if (opt.k_mode == 2 && avg_valid_deg > 180.0 && rho_B < 0.90) { k_sd = 24; k_rc = 16; k_raw = 12; }

        int sz = N + 1;
        const double INF = std::numeric_limits<double>::infinity();
        std::vector<double> C(size_t(sz) * sz, INF);
        double maw = 0.0;
        for (int u = 1; u <= N; ++u) {
            double* row = C.data() + size_t(u - 1) * sz;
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
            if (Rb[i] == N) { C[size_t(i - 1) * sz + N] = 0.0; ae = true; }
            if (L[i] == 1) { C[size_t(N) * sz + (i - 1)] = 0.0; as = true; }
        }
        if (!ae) for (int i = 1; i <= N; ++i) C[size_t(i - 1) * sz + N] = 0.0;
        if (!as) for (int i = 1; i <= N; ++i) C[size_t(N) * sz + (i - 1)] = 0.0;
        C[size_t(N) * sz + N] = BIG;

        std::vector<double> up(sz + 1, 0.0), vp(sz + 1, 0.0), mv(sz + 1, 0.0);
        Vi pc(sz + 1, 0), way(sz + 1, 0);
        std::vector<uint8_t> us(sz + 1, 0);

        for (int i = 1; i <= sz; ++i) {
            pc[0] = i; int j0 = 0;
            fill(mv.begin(), mv.end(), INF); fill(us.begin(), us.end(), 0);
            do {
                us[j0] = 1;
                int i0 = pc[j0], j1 = 0;
                const double* rp = C.data() + size_t(i0 - 1) * sz;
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

        match_next.assign(N + 1, 0);
        for (int j = 1; j <= N; ++j) {
            int r = pc[j];
            if (r >= 1 && r <= N && C[size_t(r - 1) * sz + (j - 1)] < BIG * 0.5) match_next[r] = j;
        }

        using Pdi = std::pair<double, int>;
        auto merge_3ch = [&](std::vector<Pdi>& sdb, std::vector<Pdi>& rcb, std::vector<Pdi>& rawb, Vi& dst, Vi& mk, int ts) {
            auto tk = [](std::vector<Pdi>& b, int lim) {
                size_t k = min<size_t>(b.size(), size_t(lim));
                if (b.size() > k) { std::partial_sort(b.begin(), b.begin() + ptrdiff_t(k), b.end()); b.resize(k); }
                else sort(b.begin(), b.end());
            };
            tk(sdb, k_sd); tk(rcb, k_rc); tk(rawb, k_raw);
            dst.clear(); dst.reserve(sdb.size() + rcb.size() + rawb.size());
            size_t mx = max({sdb.size(), rcb.size(), rawb.size()});
            for (size_t i = 0; i < mx; ++i) {
                if (i < sdb.size() && mk[sdb[i].second] != ts) { mk[sdb[i].second] = ts; dst.push_back(sdb[i].second); }
                if (i < rcb.size() && mk[rcb[i].second] != ts) { mk[rcb[i].second] = ts; dst.push_back(rcb[i].second); }
                if (i < rawb.size() && mk[rawb[i].second] != ts) { mk[rawb[i].second] = ts; dst.push_back(rawb[i].second); }
            }
        };

        Vi mk(N + 1, 0); int ts = 0;
        std::vector<Pdi> sdb, rcb, rawb; sdb.reserve(N); rcb.reserve(N); rawb.reserve(N);
        std::vector<Vi> vin(N + 1);
        for (int u = 1; u <= N; ++u) {
            const double* rp = C.data() + size_t(u - 1) * sz;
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
                double cij = C[size_t(u - 1) * sz + (v - 1)];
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
        __int128 c = 0; i64 t = data.L0;
        for (int k = 1; k <= N; ++k) { int a = pi[k]; c += static_cast<__int128>(Pi_[a]) * t + static_cast<__int128>(Po_[a]) * O_[a]; t += O_[a]; }
        return c <= static_cast<__int128>(data.B);
    }

    // ==================== Constructive (v06 30 modes) ====================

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
            for (size_t idx = 0; idx < av.size(); ++idx) {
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

    // ==================== Adaptive / Wide Global Beam Search (Multi-Path Diverse Extraction) ====================

    struct Elite { Vi pi; EvalMetrics m; };
    struct BeamOut {
        std::vector<Elite> valids;
        bool has_near = false;
        Vi best_near;
        EvalMetrics best_near_m;
    };

    BeamOut run_global_beam() const {
        BeamOut out;
        if (N <= 12 || mov.empty() || elap() >= TL - 1.5) return out;

        const int W = (opt.beam_w > 0) ? opt.beam_w : ((N < 400) ? 192 : 96);
        const int br_lim = (opt.beam_w > 0) ? 16 : 14;
        const double cap_ms = (opt.beam_w > 0) ? opt.beam_ms : ((N < 400) ? 180.0 : 120.0);
        const int nwords = (N + 64) / 64;
        const i64 B = data.B;
        const u32* sr = SR.data();
        const auto t0 = std::chrono::steady_clock::now();

        struct BState {
            u64 pl[8] = {0}, rd[8] = {0};
            uint16_t idg[502] = {0}, rR[502] = {0};
            int16_t last = 0;
            i64 c_lb = 0, G = 0, E = 0;
            int iv = 0;
            u64 hv = 0;
        };
        struct BCand {
            int si, u;
            i64 clb, nG, nE;
            int niv;
            double sc;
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

        Vi bp(size_t(N + 1) * W, -1);
        std::vector<int16_t> bn(size_t(N + 1) * W, 0);
        std::vector<BState> cb, nb;
        cb.reserve(W); nb.reserve(W);

        BState init{};
        for (int u = 1; u <= N; ++u) {
            init.idg[u] = uint16_t(base_in[u]);
            if (init.idg[u] == 0) init.rd[u >> 6] |= (1ULL << (u & 63));
            ++init.rR[clamp(Rb[u], 1, N)];
        }
        init.c_lb = C_sm;
        cb.push_back(init);

        std::vector<BCand> cands;
        cands.reserve(size_t(W) * size_t(br_lim + 10));
        i64 remO[502], remP[502];
        int pbuf[64];
        std::array<int, 502> pmk; pmk.fill(0);
        int pts = 0;

        u32 ht_sz = 2048;
        while (ht_sz < u32(W) * 6U) ht_sz <<= 1U;
        u32 ht_mask = ht_sz - 1U;
        std::vector<u64> htk(ht_sz, 0ULL);
        Vi htt(ht_sz, 0);
        int hts = 0;

        bool completed = true;
        for (int k = 1; k <= N; ++k) {
            double el_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            if (el_ms >= cap_ms * 1.25 || elap() >= TL - 1.5) { completed = false; break; }
            int eW = (el_ms > cap_ms * 0.88) ? min(W, 32) : W;
            int eB = (el_ms > cap_ms * 0.88) ? min(br_lim, 8) : br_lim;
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
                    double sc = safe_log(Q_sum + double(nG) * 1e-3 + rem_G)
                              - cost_w * double(nclb) * inv_B - double(nE) * 2e-6 - bp_ - 5.0 * double(niv);
                    cands.push_back({si, u, nclb, nG, nE, niv, sc, stt.hv ^ zh[u]});
                }
            }
            if (cands.empty()) { completed = false; break; }

            int keep = min<int>(int(cands.size()), eW * 3);
            if (int(cands.size()) > keep) {
                std::partial_sort(cands.begin(), cands.begin() + keep, cands.end(),
                                  [](const BCand& a, const BCand& b) { return a.sc > b.sc; });
                cands.resize(size_t(keep));
            } else {
                sort(cands.begin(), cands.end(), [](const BCand& a, const BCand& b) { return a.sc > b.sc; });
            }

            nb.clear();
            std::array<uint16_t, 502> lc; lc.fill(0);
            ++hts;
            int dcap = max(3, eW / 24);
            auto push_c = [&](const BCand& c, bool div) -> bool {
                if (div && lc[c.u] >= dcap) return false;
                u64 key = (c.nh ^ (u64(c.u) * 0x9E3779B97F4A7C15ULL)) | 1ULL;
                u32 h = u32((key ^ (key >> 33U)) & ht_mask);
                while (htt[h] == hts) { if (htk[h] == key) return false; h = (h + 1U) & ht_mask; }
                htt[h] = hts; htk[h] = key; ++lc[c.u];
                int idx = int(nb.size());
                nb.push_back(cb[c.si]);
                BState& ns = nb.back();
                int u = c.u;
                ns.pl[u >> 6] |= (1ULL << (u & 63));
                ns.rd[u >> 6] &= ~(1ULL << (u & 63));
                --ns.rR[clamp(Rb[u], 1, N)];
                if (has_dag) for (int v : adj[u]) if (--ns.idg[v] == 0) ns.rd[v >> 6] |= (1ULL << (v & 63));
                ns.last = int16_t(u); ns.c_lb = c.clb; ns.G = c.nG; ns.E = c.nE; ns.iv = c.niv; ns.hv = c.nh;
                bp[size_t(k) * W + idx] = c.si; bn[size_t(k) * W + idx] = int16_t(u);
                return true;
            };
            for (const auto& c : cands) { if (int(nb.size()) >= eW) break; push_c(c, true); }
            if (int(nb.size()) < eW) for (const auto& c : cands) { if (int(nb.size()) >= eW) break; push_c(c, false); }
            cb.swap(nb);
        }

        stats.beam_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        if (!completed) return out;

        const int max_iv = max(4, N / 20);
        const i64 max_ov = B + B / 12;
        for (int bi = 0; bi < int(cb.size()); ++bi) {
            Vi pi(N + 2, 0);
            int ci = bi; bool ok = true;
            for (int k = N; k >= 1; --k) {
                if (ci < 0 || ci >= W) { ok = false; break; }
                pi[k] = bn[size_t(k) * W + ci];
                ci = bp[size_t(k) * W + ci];
            }
            if (!ok) continue;
            int vi = iv_viol(pi);
            EvalMetrics em = eval_ex(pi);
            if (vi == 0 && em.cost <= B && verify_valid(pi)) {
                out.valids.push_back({std::move(pi), em});
            } else if (vi <= max_iv && em.cost <= max_ov) {
                if (!out.has_near || em.F > out.best_near_m.F) {
                    out.has_near = true; out.best_near = std::move(pi); out.best_near_m = em;
                }
            }
        }
        sort(out.valids.begin(), out.valids.end(), [](const Elite& a, const Elite& b) { return a.m.F > b.m.F; });
        if (!out.valids.empty()) stats.beam_pts = calc_points(out.valids[0].m);
        return out;
    }

    // ==================== Feasibility Repair ====================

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

    // ==================== O(1) Lazy-Prefix Primitives ====================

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
        sr_diff4(SR.data(), st, pi[a - 1], v, v, pi[a + 1], pi[b - 1], u, u, pi[b + 1],
                 pi[a - 1], u, u, pi[a + 1], pi[b - 1], v, v, pi[b + 1], dG, dE);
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

    inline i64 eq4_dC(const StateAux& aux, int a, int b, int len) const noexcept {
        i64 OX = aux.pO[a + len - 1] - aux.pO[a - 1], PX = aux.pP[a + len - 1] - aux.pP[a - 1];
        i64 OM = aux.pO[b - 1] - aux.pO[a + len - 1], PM = aux.pP[b - 1] - aux.pP[a + len - 1];
        i64 OY = aux.pO[b + len - 1] - aux.pO[b - 1], PY = aux.pP[b + len - 1] - aux.pP[b - 1];
        return (OY - OX) * PM + OM * (PX - PY) + (OY * PX - OX * PY);
    }
    inline void eq4_dGE(const Vi& pi, int a, int b, int len, i64& dG, i64& dE) const noexcept {
        sr_diff4(SR.data(), st, pi[a - 1], pi[b], pi[b + len - 1], pi[a + len], pi[b - 1], pi[a], pi[a + len - 1], pi[b + len],
                 pi[a - 1], pi[a], pi[a + len - 1], pi[a + len], pi[b - 1], pi[b], pi[b + len - 1], pi[b + len], dG, dE);
    }
    inline bool feas_eq4(const Vi& pi, int a, int b, int len) const noexcept {
        int d = b - a;
        const int *Lp = L.data(), *Rp = Rb.data();
        for (int i = 0; i < len; ++i)
            if (a + i + d > Rp[pi[a + i]] || b + i - d < Lp[pi[b + i]]) return false;
        if (has_dag) {
            Bs DX, AY;
            for (int i = 0; i < len; ++i) { DX |= desc[pi[a + i]]; AY |= anc[pi[b + i]]; }
            for (int i = 0; i < len; ++i) if (DX.test(pi[b + i])) return false;
            for (int t = a + len; t < b; ++t) { int w = pi[t]; if (DX.test(w) || AY.test(w)) return false; }
        }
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
            if (op < 40) { int k = r.rng(1, N - 1); mi = k - 1; mj = k; mk = k + 1; }
            else if (op < 80) {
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
                    int v = r.pick_cand(cl, opt.sharp_pick), a = aux.pos[u], p = aux.pos[v], b = (a < p) ? (p - 1) : p;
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
        if (!negs.empty()) { size_t mid = negs.size() / 2; std::nth_element(negs.begin(), negs.begin() + ptrdiff_t(mid), negs.end()); dmed = negs[mid]; }
        double qg = max(10.0, Q_sum + double(cur.G_int) * 1e-3);
        double eff_dmed = max(dmed, max(10.0 / qg, 0.0003));
        double T0 = Ts * eff_dmed, T1 = max(1e-8, T1_rat * eff_dmed);
        if (T1 >= T0 * 0.5) T1 = T0 * 0.05;
        return {T0, T1};
    }

    // ==================== Phase 2 SA Engine (8-Op or 9-Op + Optional Pre-Sampled Metropolis) ====================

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
        double lam_B = clamp(max(2.0, 4.0 * (dmed / 0.005)), 2.0, 40.0), eps = eps0, mu_B = uo ? (0.5 * T) : 0.0;
        i64 ccap = cap0; bool tight = !uo;
        auto cpen = [&](i64 c) noexcept { return (!uo || c <= B) ? 0.0 : (lam_B * double(c - B) * inv_B + mu_B); };

        double c_pen = cpen(cur.cost), c_eff = cur.F - c_pen;
        double c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3), iqg = 1.0 / c_qg;
        int wpos[512], nw = 0;
        double tw = refresh_weak(pi, iqg, wpos, nw);
        int nm = int(mov.size()), max_ch = max(2, min(N / 2, N - 1));

        const int NOPS = opt.eq4 ? 9 : 8;
        const double fl[9] = {0.03, 0.18, 0.15, 0.05, 0.04, 0.06, 0.06, 0.04, 0.02};
        const double mx[9] = {0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12, 0.16};
        double ow[9] = {0.07, 0.25, 0.20, 0.09, 0.06, 0.12, 0.10, 0.06, 0.05};
        if (!opt.eq4) {
            ow[0]=0.07; ow[1]=0.26; ow[2]=0.20; ow[3]=0.10; ow[4]=0.06; ow[5]=0.13; ow[6]=0.11; ow[7]=0.07;
        }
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
        const int sharp = opt.sharp_pick;
        const int fmet = opt.fast_metro;
        const double* ltbl = log_tbl.data();
        u64 local_logs = 0, local_exps = 0;

        while (true) {
            if ((it & 2047ULL) == 0ULL) {
                double ns = elap();
                if (ns >= end_s || ns >= TL) break;
                double pr = min(1.0, (ns - s0) / bud);
                T = T0 * std::pow(trat, pr); inv_T = 1.0 / T; cut = -12.0 * T;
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
            auto po = [&](int u) noexcept { const auto& c = cand_out[u]; return c.empty() ? -1 : aux.pos[r.pick_cand(c, sharp)]; };
            auto pin = [&](int u) noexcept { const auto& c = cand_in[u]; return c.empty() ? -1 : aux.pos[r.pick_cand(c, sharp)]; };

            if (oid == 0) {
                int k = r.rng(1, N - 1); mt = 1; mi = k - 1; mj = k; mk = k + 1;
            } else if (oid == 1) {
                int u = r.rng(1, N); bool uf = (L[u] == Rb[u]), od = (r.u(2) == 0);
                const auto& cl = od ? cand_out[u] : cand_in[u];
                if (!cl.empty()) {
                    int v = r.pick_cand(cl, sharp), a = aux.pos[u], p = aux.pos[v]; u32 sub = r.u(100);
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
                if (r.u(16) == 0) {
                    int k = pin(pi[1]);
                    if (k >= 2) {
                        int jp = (k < N && r.u(2) == 0) ? pin(pi[k + 1]) : -1;
                        int j = (jp >= 1 && jp < k) ? jp : r.rng(1, k - 1);
                        if (j >= 1 && j < k) { mt = 1; mi = 0; mj = j; mk = k; }
                    }
                } else if (r.u(4) != 0) {
                    int i = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 2);
                    int j = (i >= 1 && i <= N - 2) ? (po(pi[i]) - 1) : -1;
                    if (j > i && j < N) {
                        u32 cs = r.u(20);
                        int k = (cs < 10) ? pin(pi[i + 1]) : (cs < 19) ? (po(pi[j]) - 1) : N;
                        if (k > j && k <= N) { mt = 1; mi = i; mj = j; mk = k; }
                    }
                } else {
                    int j = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 1);
                    int k = po(pi[j]) - 1;
                    if (k > j && k <= N) { int i = po(pi[k]) - 1; if (i >= 0 && i < j) { mt = 1; mi = i; mj = j; mk = k; } }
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
                        bool ue = (r.u(2) == 0); int p = ue ? po(pi[a + Lb - 1]) : pin(pi[a]);
                        if (p > 0 && (p < a || p > a + Lb - 1)) b = ue ? ((a + Lb - 1 < p) ? (p - Lb) : p) : ((a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1));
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
                    while (l1 > 1 && (k - l1 + 1) < half && ew(pi[l1 - 1], pi[l1], iqg) > tw) --l1;
                    while (r2 < N && (r2 - k) < half && ew(pi[r2], pi[r2 + 1], iqg) > tw) ++r2;
                    int L1 = k - l1 + 1, L2 = r2 - k;
                    if (L1 + L2 >= 3 && L1 + L2 <= cap2) { mt = 1; mi = l1 - 1; mj = k; mk = r2; }
                }
            } else if (oid == 7 && N >= 3) {
                int u = mov[r.u(u32(nm))], a = aux.pos[u], lo = L[u], hi = Rb[u];
                if (lo < hi) {
                    if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                    int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                    set_swp(a, b);
                }
            } else if (oid == 8 && N >= 6) {
                int len = r.rng(2, min(4, N / 3));
                int a0 = (nw > 0 && r.u(2) == 0) ? clamp(wpos[r.u(u32(nw))] + 1, 1, N - len + 1) : r.rng(1, N - len + 1);
                u32 m4 = r.u(4);
                int b0 = (m4 < 2 && a0 > 1) ? po(pi[a0 - 1]) : (m4 == 2 && a0 + len <= N) ? (pin(pi[a0 + len]) - len + 1) : -1;
                if (b0 < 1 || b0 + len - 1 > N) { int lo = max(1, a0 - 32), hi = min(N - len + 1, a0 + 32); if (lo <= hi) b0 = r.rng(lo, hi); }
                if (b0 >= 1 && b0 + len - 1 <= N) { int a = min(a0, b0), b = max(a0, b0); if (a + len < b) { mt = 3; mi = a; mj = b; mk = len; } }
            }

            if (mt == 0) continue;

            i64 dC = (mt == 1) ? rot_dC(aux, mi, mj, mk) : (mt == 2) ? swp_dC(aux, pi, mi, mj) : eq4_dC(aux, mi, mj, mk);
            i64 nc = cur.cost + dC;
            if (nc > ccap) continue;
            i64 dG = 0, dE = 0;
            if (mt == 1) rot_dGE(pi, mi, mj, mk, dG, dE);
            else if (mt == 2) swp_dGE(pi, mi, mj, dG, dE);
            else eq4_dGE(pi, mi, mj, mk, dG, dE);

            double dG_d = double(dG) * 1e-3, np = cpen(nc);
            i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
            double nr = 0.0, ne = 0.0, dF = 0.0;

            if (!fmet) {
                if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) continue;
                ++local_logs;
                nr = calc_F(nc, nG, nE); ne = nr - np; dF = ne - c_eff;
                if (dF < 0.0) {
                    if (dF <= cut) continue;
                    ++local_exps;
                    if (r.dbl() >= std::exp(dF * inv_T)) continue;
                }
            } else {
                // Pre-Sampled Exact Metropolis: zero std::exp, skips >95% of std::log via exact two-sided ln(1+y) bounds!
                double req = T * ltbl[r.u(4096U)]; // req < 0 always
                double base_d = -double(dC) * inv_B - double(dE) * 2e-6 - (np - c_pen);
                double nqg = c_qg + dG_d;
                if (nqg > 1e-12) {
                    // Exact upper bound: ln(1+y) <= y = dG_d * iqg -> reject if UB <= req
                    if (dG_d * iqg + base_d <= req) continue;
                    // Exact lower bound: ln(1+y) >= y/(1+y) = dG_d / nqg
                    if (dG_d / nqg + base_d <= req) {
                        // Razor-thin boundary band (~1e-5): evaluate exact log
                        ++local_logs;
                        nr = calc_F(nc, nG, nE); ne = nr - np; dF = ne - c_eff;
                        if (dF <= req) continue;
                    }
                } else {
                    ++local_logs;
                    nr = calc_F(nc, nG, nE); ne = nr - np; dF = ne - c_eff;
                    if (dF <= req) continue;
                }
            }

            bool ok = (mt == 1) ? feas_rot(pi, mi, mj, mk) : (mt == 2) ? feas_swp(pi, mi, mj) : feas_eq4(pi, mi, mj, mk);
            if (!ok) continue;

            if (fmet && nr == 0.0 && ne == 0.0) {
                ++local_logs;
                nr = calc_F(nc, nG, nE); ne = nr - np; dF = ne - c_eff;
            }

            if (mt == 1) aux.apply_rot(pi, mi, mj, mk, O_, Pi_);
            else if (mt == 2) aux.apply_swp(pi, mi, mj, O_, Pi_);
            else aux.apply_eq4(pi, mi, mj, mk, O_, Pi_);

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
        stats.sa_iters += it;
        stats.sa_sec += max(0.0, elap() - s0);
        stats.log_calls += local_logs;
        stats.exp_calls += local_exps;
    }

    // ==================== Exact Common-Cut Partition DP Crossover ====================

    bool common_cut_crossover(const Vi& A, const EvalMetrics& mA,
                              const Vi& B, const EvalMetrics& mB,
                              const u64* zh1, const u64* zh2,
                              Vi& out_pi, EvalMetrics& out_m) const {
        Vi cuts;
        cuts.push_back(0);
        u64 h1A = 0, h2A = 0, h1B = 0, h2B = 0;
        Vi mark(N + 1, 0);
        int ts = 0;
        for (int k = 1; k <= N; ++k) {
            int ua = A[k], ub = B[k];
            h1A ^= zh1[ua]; h2A ^= zh2[ua];
            h1B ^= zh1[ub]; h2B ^= zh2[ub];
            if (h1A == h1B && h2A == h2B) {
                ++ts;
                int prev = cuts.back();
                bool exact = true;
                for (int t = prev + 1; t <= k; ++t) mark[A[t]] = ts;
                for (int t = prev + 1; t <= k; ++t) if (mark[B[t]] != ts) { exact = false; break; }
                if (exact) cuts.push_back(k);
            }
        }
        int nseg = int(cuts.size()) - 1;
        if (nseg < 2) return false;

        std::vector<std::array<i64, 2>> segC(nseg), segG(nseg), segE(nseg);
        std::vector<std::array<int, 2>> fst(nseg), lst(nseg);
        int diff_s = 0;
        i64 Tcur = data.L0;
        const u32* sr = SR.data();
        for (int s = 0; s < nseg; ++s) {
            int lo = cuts[s] + 1, hi = cuts[s + 1];
            bool same = true;
            for (int t = lo; t <= hi; ++t) if (A[t] != B[t]) { same = false; break; }
            if (!same) ++diff_s;
            fst[s][0] = A[lo]; lst[s][0] = A[hi];
            fst[s][1] = B[lo]; lst[s][1] = B[hi];
            for (int p = 0; p < 2; ++p) {
                const Vi& P = (p == 0) ? A : B;
                i64 c = 0, g = 0, e = 0, T = Tcur;
                for (int t = lo; t <= hi; ++t) {
                    int u = P[t];
                    c += Pi_[u] * T + Po_[u] * O_[u];
                    T += O_[u];
                    if (t < hi) { u32 pk = sr[u * st + P[t + 1]]; g += i64(pk >> 10U); e += i64(pk & 1023U); }
                }
                segC[s][p] = c; segG[s][p] = g; segE[s][p] = e;
            }
            for (int t = lo; t <= hi; ++t) Tcur += O_[A[t]];
        }
        if (diff_s < 2) return false;

        double best_F = max(mA.F, mB.F);
        double iqg = 1.0 / max(10.0, Q_sum + double(max(mA.G_int, mB.G_int)) * 1e-3);
        const double lams[] = {1.0, 1.15, 1.5, 2.5, 6.0, 20.0, 100.0};

        std::vector<std::array<double, 2>> dp(nseg);
        std::vector<std::array<int, 2>> par(nseg);
        Vi choice(nseg), cand(N + 2, 0);
        bool imp = false;

        for (double lam : lams) {
            double linvB = lam * inv_B;
            for (int p = 0; p < 2; ++p) {
                dp[0][p] = double(segG[0][p]) * 1e-3 * iqg - double(segE[0][p]) * 2e-6 - double(segC[0][p]) * linvB;
                par[0][p] = -1;
            }
            for (int s = 1; s < nseg; ++s) {
                for (int p = 0; p < 2; ++p) {
                    double sw = double(segG[s][p]) * 1e-3 * iqg - double(segE[s][p]) * 2e-6 - double(segC[s][p]) * linvB;
                    double bv = -1e100; int bq = 0;
                    for (int q = 0; q < 2; ++q) {
                        double v = dp[s - 1][q] + ew(lst[s - 1][q], fst[s][p], iqg) + sw;
                        if (v > bv) { bv = v; bq = q; }
                    }
                    dp[s][p] = bv; par[s][p] = bq;
                }
            }
            int cp = (dp[nseg - 1][1] > dp[nseg - 1][0]) ? 1 : 0;
            for (int s = nseg - 1; s >= 0; --s) { choice[s] = cp; cp = par[s][cp]; }
            for (int s = 0; s < nseg; ++s) {
                const Vi& P = (choice[s] == 0) ? A : B;
                for (int t = cuts[s] + 1; t <= cuts[s + 1]; ++t) cand[t] = P[t];
            }
            EvalMetrics em = eval_ex(cand);
            if (em.cost <= data.B && em.F > best_F + 1e-12 && verify_valid(cand)) {
                best_F = em.F; out_pi = cand; out_m = em; imp = true;
            }
        }
        return imp;
    }

    // ==================== DLB Polish (v06) ====================

    void polish(Vi& bpi, EvalMetrics& bm, double max_dl = TL) const {
        double dl = min(TL, max_dl);
        if (N <= 1 || mov.empty() || elap() >= dl) return;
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
        while (imp && elap() < dl) {
            imp = false;
            for (int i = 1; i <= N; ++i) act[i] = uint8_t(dlb[i] == 0);
            dlb.fill(1);

            for (int k = 1; k < N; ++k) if (act[pi[k]] || act[pi[k + 1]]) t_rot(k - 1, k, k + 1);
            if (elap() >= dl) break;

            for (int u = 1; u <= N; ++u) {
                if (!act[u]) continue;
                if ((++chk & 63ULL) == 0ULL && elap() >= dl) break;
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
            if (elap() >= dl) break;

            if (N >= 3) {
                for (int i = 1; i <= N - 2; ++i) {
                    if (!act[pi[i]] && !act[pi[i + 1]]) continue;
                    if ((++chk & 63ULL) == 0ULL && elap() >= dl) break;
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
                if (elap() >= dl) break;
                for (int j = 1; j < N; ++j) {
                    if (!act[pi[j]] && !act[pi[j + 1]]) continue;
                    if ((++chk & 63ULL) == 0ULL && elap() >= dl) break;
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
            if (elap() >= dl) break;

            for (int Lb = 2; Lb <= min(4, N - 1) && elap() < dl; ++Lb) {
                for (int a = 1; a <= N - Lb + 1; ++a) {
                    if (!act[pi[a]] && !act[pi[a + Lb - 1]]) continue;
                    if ((++chk & 63ULL) == 0ULL && elap() >= dl) break;
                    bool dn = false;
                    for (int v : cand_out[pi[a + Lb - 1]]) { int p = aux.pos[v]; if (p >= a && p <= a + Lb - 1) continue; if (t_or(a, Lb, (a + Lb - 1 < p) ? (p - Lb) : p)) { dn = true; break; } }
                    if (dn) continue;
                    for (int v : cand_in[pi[a]]) { int p = aux.pos[v]; if (p >= a && p <= a + Lb - 1) continue; if (t_or(a, Lb, (a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1))) break; }
                }
            }
            if (elap() >= dl) break;

            if (N >= 4) {
                double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);
                int nw_d = 0; double tw = refresh_weak(pi, iqg, nullptr, nw_d);
                for (int a = 1; a <= N && elap() < dl;) {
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
                    if ((++chk & 63ULL) == 0ULL && elap() >= dl) break;
                    for (int L1 = 1; L1 <= 4 && p + L1 < N; ++L1) {
                        if (!act[pi[p]] && !act[pi[p + L1]]) continue;
                        for (int L2 = 1; L2 <= 4; ++L2) {
                            if (L1 + L2 >= 3 && p + L1 + L2 - 1 <= N) t_rot(p - 1, p + L1 - 1, p + L1 + L2 - 1);
                        }
                    }
                }
            }
            if (elap() >= dl) break;

            for (int a = 1; a < N; ++a) {
                if (!act[pi[a]]) continue;
                if ((++chk & 63ULL) == 0ULL && elap() >= dl) break;
                for (int b = a + 2, bmax = min({N, a + 40, Rb[pi[a]]}); b <= bmax; ++b) if (t_swp(a, b)) break;
            }
            cur = eval_ex(pi);
            if (cur.cost <= B && cur.F > bm.F) { bm = cur; bpi = pi; }
        }
    }

    // ==================== WDP (K <= 12, v06) ====================

    void wdp(Vi& bpi, EvalMetrics& bm, int req_K, double max_sec) const {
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

                    int ord[12], bord[12]; i64 nwc = 0, bnwc = 0;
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

    int edge_diff_count(const Vi& a, const Vi& b) const noexcept {
        Vi nxt(N + 1, 0);
        for (int k = 1; k < N; ++k) nxt[a[k]] = a[k + 1];
        int d = 0;
        for (int k = 1; k < N; ++k) if (nxt[b[k]] != b[k + 1]) ++d;
        return d;
    }

    void diversify_kick(Vi& pi, EvalMetrics& cur, Rng& r, int num_kicks) const {
        if (N < 4 || mov.empty()) return;
        StateAux aux; aux.init(pi, O_, Pi_, N);
        int nm = int(mov.size()), app = 0;
        for (int tr = 0; tr < num_kicks * 40 && app < num_kicks; ++tr) {
            int u = mov[r.u(u32(nm))], a = aux.pos[u], lo = max(L[u], a - 18), hi = min(Rb[u], a + 18);
            if (lo >= hi) continue;
            int b = r.rng(lo, hi - 1); if (b >= a) ++b;
            int mi = (a < b) ? (a - 1) : (b - 1), mj = (a < b) ? a : (a - 1), mk = (a < b) ? b : a;
            i64 dC = rot_dC(aux, mi, mj, mk);
            if (cur.cost + dC <= data.B && feas_rot(pi, mi, mj, mk)) {
                i64 dG = 0, dE = 0; rot_dGE(pi, mi, mj, mk, dG, dE);
                aux.apply_rot(pi, mi, mj, mk, O_, Pi_);
                cur.cost += dC; cur.G_int += dG; cur.E_int += dE; ++app;
            }
        }
        cur = eval_ex(pi);
    }
};

static Vi run_solver(const ProblemData& data, const Opts& opt) {
    if (data.N <= 0) return {};
    if (data.N == 1) return {1};

    Ctx ctx(data, opt);
    ctx.preprocess();
    Rng r(0x20262291CAFEBEEFULL);

    struct Seed { Vi pi; int vi = 0; EvalMetrics m; };
    std::vector<Seed> infs;
    std::vector<Ctx::Elite> pool_starts;
    bool has_v = false;
    Vi bpi, lvp;
    EvalMetrics bm;

    auto reg = [&](Vi c, const EvalMetrics& m) {
        if (m.cost <= data.B && ctx.verify_valid(c)) {
            pool_starts.push_back({c, m});
            if (!has_v || m.F > bm.F) { has_v = true; bpi = std::move(c); bm = m; lvp = bpi; }
        }
    };

    for (int m = 0; m < 30 && ctx.elap() < TL; ++m) {
        Vi c = ctx.build_c(m, r);
        int vi = ctx.iv_viol(c); EvalMetrics em = ctx.eval_ex(c);
        if (vi == 0 && em.cost <= data.B) reg(std::move(c), em);
        else infs.push_back({std::move(c), vi, em});
    }

    if (data.N > 12 && !ctx.mov.empty() && ctx.elap() < TL - 1.5) {
        auto bo = ctx.run_global_beam();
        for (size_t i = 0; i < min<size_t>(bo.valids.size(), 16); ++i) reg(bo.valids[i].pi, bo.valids[i].m);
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
            Vi wp = infs[size_t(att) % infs.size()].pi; EvalMetrics wm;
            double sl = min(0.50, TL - ctx.elap());
            if (sl <= 0.0) break;
            if (ctx.repair_feas(wp, wm, r, sl)) { reg(std::move(wp), wm); break; }
        }
    } else if (has_v && !infs.empty() && ctx.elap() < TL - 1.0) {
        int mv = max(4, data.N / 20); i64 mc = data.B + data.B / 12;
        std::vector<size_t> pr;
        for (size_t i = 0; i < infs.size(); ++i) if (infs[i].vi <= mv && infs[i].m.cost <= mc && infs[i].m.F > bm.F) pr.push_back(i);
        sort(pr.begin(), pr.end(), [&](size_t a, size_t b) { return infs[a].m.F > infs[b].m.F; });
        double dl = min(TL - 1.0, ctx.elap() + 0.15);
        for (size_t t = 0; t < min<size_t>(pr.size(), 3U); ++t) {
            double rem = dl - ctx.elap(); if (rem <= 0.01) break;
            Vi wp = infs[pr[t]].pi; EvalMetrics wm;
            if (ctx.repair_feas(wp, wm, r, min(0.05, rem))) reg(std::move(wp), wm);
        }
    }

    if (!has_v) {
        bpi = infs.empty() ? ctx.build_c(0, r) : infs.front().pi;
        bm = ctx.eval_ex(bpi);
    } else if (!ctx.mov.empty() && ctx.elap() < TL) {
        double g_seed = double(bm.G_int) * 1e-3;
        double g_ref = opt.gap_floor ? max(g_seed, 0.85 * ctx.G_ap) : g_seed;
        if (ctx.elap() < TL - 1.0 && abs(g_ref - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.05) {
            ctx.rebuild_candidates(g_ref);
        }

        if (opt.r2_runs <= 1) {
            if (ctx.elap() < 4.19) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
            }
            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 12, 0.15);
            ctx.polish(bpi, bm);
            if (TL - ctx.elap() > 0.12) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.06, true, 0.16, 0.003);
                ctx.polish(bpi, bm);
                double re = TL - ctx.elap();
                if (re > 0.03) ctx.wdp(bpi, bm, 12, min(0.10, re));
            }
        } else {
            // Regime 2: K diverse basins + Pairwise Exact Common-Cut DP Crossover + Polish + WDP(12)
            sort(pool_starts.begin(), pool_starts.end(), [](const Ctx::Elite& a, const Ctx::Elite& b) { return a.m.F > b.m.F; });
            std::vector<Ctx::Elite> chosen;
            chosen.push_back(pool_starts[0]);
            int min_diff = max(6, data.N / 20);
            for (int k = 1; k < opt.r2_runs; ++k) {
                int best_idx = -1;
                for (size_t i = 1; i < pool_starts.size(); ++i) {
                    bool is_far = true;
                    for (const auto& c : chosen) if (ctx.edge_diff_count(c.pi, pool_starts[i].pi) < min_diff) { is_far = false; break; }
                    if (is_far) { best_idx = int(i); break; }
                }
                if (best_idx >= 0) {
                    chosen.push_back(pool_starts[best_idx]);
                } else {
                    Ctx::Elite ek = chosen[0];
                    ctx.diversify_kick(ek.pi, ek.m, r, 10 + 4 * k);
                    chosen.push_back(std::move(ek));
                }
            }

            const double Ts_arr[4] = {0.42, 0.56, 0.30, 0.48};
            const double sa_end_all = 4.18;
            double rem_sa = max(0.20, sa_end_all - ctx.elap());
            double per_basin = rem_sa / double(opt.r2_runs);

            std::vector<Ctx::Elite> basin_bests;
            for (int k = 0; k < opt.r2_runs && ctx.elap() < sa_end_all; ++k) {
                double bend = min(sa_end_all, ctx.elap() + per_basin);
                Vi cpi = chosen[k].pi; EvalMetrics cm = chosen[k].m;
                Vi lbpi = cpi; EvalMetrics lbm = cm;
                ctx.run_sa(cpi, cm, lbpi, lbm, chosen[k].pi, chosen[k].m, r, bend - 0.025, true, Ts_arr[k % 4], 0.0045);
                ctx.polish(lbpi, lbm, min(sa_end_all, ctx.elap() + 0.025));
                if (lbm.cost <= data.B && ctx.verify_valid(lbpi)) {
                    basin_bests.push_back({lbpi, lbm});
                    if (lbm.F > bm.F) { bm = lbm; bpi = lbpi; lvp = lbpi; }
                }
            }

            double pre_x_pts = ctx.calc_points(bm);
            Rng zr(0x517CC1B727220A95ULL);
            std::vector<u64> zh1(data.N + 1, 0), zh2(data.N + 1, 0);
            for (int i = 1; i <= data.N; ++i) { zh1[i] = zr.next_u64(); zh2[i] = zr.next_u64(); }

            for (int rd = 0; rd < 2; ++rd) {
                std::vector<Ctx::Elite> kids;
                int P = int(basin_bests.size());
                for (int i = 0; i < P; ++i) {
                    for (int j = i + 1; j < P; ++j) {
                        Vi ch; EvalMetrics cm;
                        if (ctx.common_cut_crossover(basin_bests[i].pi, basin_bests[i].m,
                                                     basin_bests[j].pi, basin_bests[j].m,
                                                     zh1.data(), zh2.data(), ch, cm)) {
                            ++ctx.stats.xover_wins;
                            if (cm.F > bm.F) { bm = cm; bpi = ch; lvp = ch; }
                            kids.push_back({std::move(ch), cm});
                        }
                    }
                }
                if (kids.empty()) break;
                for (auto& kd : kids) basin_bests.push_back(std::move(kd));
                sort(basin_bests.begin(), basin_bests.end(), [](const Ctx::Elite& a, const Ctx::Elite& b) { return a.m.F > b.m.F; });
                if (basin_bests.size() > 8) basin_bests.resize(8);
            }
            ctx.stats.xover_gain = ctx.calc_points(bm) - pre_x_pts;

            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 12, 0.16);
            ctx.polish(bpi, bm);
            if (TL - ctx.elap() > 0.12) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.06, true, 0.16, 0.003);
                ctx.polish(bpi, bm);
                double re = TL - ctx.elap();
                if (re > 0.03) ctx.wdp(bpi, bm, 12, min(0.10, re));
            }
        }
    }

    if (!ctx.verify_valid(bpi) && !lvp.empty()) bpi = lvp;

    double mips = (ctx.stats.sa_sec > 1e-6) ? (double(ctx.stats.sa_iters) * 1e-6 / ctx.stats.sa_sec) : 0.0;
    std::fprintf(stderr,
                 "STATS iters=%llu sa_sec=%.4f mips=%.2f logs=%llu exps=%llu beam_pts=%.4f beam_ms=%.1f xwins=%d xgain=%.5f\n",
                 static_cast<unsigned long long>(ctx.stats.sa_iters), ctx.stats.sa_sec, mips,
                 static_cast<unsigned long long>(ctx.stats.log_calls), static_cast<unsigned long long>(ctx.stats.exp_calls),
                 ctx.stats.beam_pts, ctx.stats.beam_ms, ctx.stats.xover_wins, ctx.stats.xover_gain);

    Vi ans(data.N);
    for (int k = 1; k <= data.N; ++k) ans[k - 1] = bpi[k];
    return ans;
}

} // namespace v08_probe

int main(int argc, char** argv) {
    v08_probe::Opts opt;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--ac-floor" && i + 1 < argc) opt.ac_floor = std::stod(argv[++i]);
        else if (a == "--bd-floor" && i + 1 < argc) opt.bd_floor = std::stod(argv[++i]);
        else if (a == "--k-mode" && i + 1 < argc) opt.k_mode = std::stoi(argv[++i]);
        else if (a == "--sharp-pick" && i + 1 < argc) opt.sharp_pick = std::stoi(argv[++i]);
        else if (a == "--fast-metro" && i + 1 < argc) opt.fast_metro = std::stoi(argv[++i]);
        else if (a == "--beam-w" && i + 1 < argc) opt.beam_w = std::stoi(argv[++i]);
        else if (a == "--beam-ms" && i + 1 < argc) opt.beam_ms = std::stod(argv[++i]);
        else if (a == "--r2-runs" && i + 1 < argc) opt.r2_runs = std::stoi(argv[++i]);
        else if (a == "--eq4" && i + 1 < argc) opt.eq4 = std::stoi(argv[++i]);
        else if (a == "--eject" && i + 1 < argc) opt.eject = std::stoi(argv[++i]);
        else if (a == "--gap-floor" && i + 1 < argc) opt.gap_floor = std::stoi(argv[++i]);
    }
    ProblemData data = read_input();
    std::vector<int> ans = v08_probe::run_solver(data, opt);
    write_output(ans);
    return 0;
}
