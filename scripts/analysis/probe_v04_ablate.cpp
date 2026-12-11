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

#include "../../src/input.hpp"
#include <cstdlib>
static int ABL_MODE = 0;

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

// Process-level start time initialized before main() / read_input() (C++17 inline variable)
inline const std::chrono::steady_clock::time_point PROGRAM_START_TIME = std::chrono::steady_clock::now();

static constexpr double TL = 4.68;
static constexpr int MAX_CHAIN = 24;
static constexpr int K_RAW = 18;
static constexpr int K_RC = 12;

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
private:
    u64 s_[4];
    static inline u64 rotl(u64 x, int k) noexcept { return (x << k) | (x >> (64 - k)); }
};

struct EvalMetrics { i64 cost = 0, G_int = 0, E_int = 0; double F = -1e100; };
struct EliteEntry { Vi pi; EvalMetrics m; u64 hash = 0; };

inline double safe_log(double qg) noexcept { return std::log(qg > 1e-12 ? qg : 1e-12); }

inline void build_pos(const Vi& pi, Vi& pos, int N) noexcept {
    pos.assign(N + 1, 0);
    for (int k = 1; k <= N; ++k) pos[pi[k]] = k;
}
inline void ap_swp(Vi& pi, Vi& pos, int a, int b) noexcept {
    int x = pi[a], y = pi[b]; pi[a] = y; pi[b] = x; pos[y] = a; pos[x] = b;
}
inline void ap_ins(Vi& pi, Vi& pos, int a, int b) noexcept {
    int x = pi[a];
    if (a < b) { for (int t = a; t < b; ++t) { int w = pi[t + 1]; pi[t] = w; pos[w] = t; } }
    else { for (int t = a; t > b; --t) { int w = pi[t - 1]; pi[t] = w; pos[w] = t; } }
    pi[b] = x; pos[x] = b;
}
inline void ap_or(Vi& pi, Vi& pos, int a, int L, int b) noexcept {
    int blk[MAX_CHAIN + 4];
    for (int i = 0; i < L; ++i) blk[i] = pi[a + i];
    if (b > a) { for (int t = a + L; t <= b + L - 1; ++t) { int w = pi[t]; pi[t - L] = w; pos[w] = t - L; } }
    else { for (int t = a - 1; t >= b; --t) { int w = pi[t]; pi[t + L] = w; pos[w] = t + L; } }
    for (int i = 0; i < L; ++i) { pi[b + i] = blk[i]; pos[blk[i]] = b + i; }
}
inline void ap_bsw(Vi& pi, Vi& pos, int a, int L1, int L2) noexcept {
    int tmp[MAX_CHAIN + 4];
    for (int i = 0; i < L1; ++i) tmp[i] = pi[a + i];
    for (int i = 0; i < L2; ++i) { int w = pi[a + L1 + i]; pi[a + i] = w; pos[w] = a + i; }
    for (int i = 0; i < L1; ++i) { pi[a + L2 + i] = tmp[i]; pos[tmp[i]] = a + L2 + i; }
}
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
    bool has_dag = false;
    double Q_sum = 0.0, inv_B = 1.0, avg_w = 0.0;

    std::vector<u32> SR;
    std::vector<u64> zob;
    std::vector<Vi> adj, desc_list, valid_out, cand_out, cand_in;
    Vi base_in, topo, L, Rb, mov, match_next;
    std::vector<Bs> anc, desc;
    std::vector<double> sratio, srank;
    i64 C_lb = 0;
    double rho_B = 0.0;

    explicit Ctx(const ProblemData& d)
        : data(d), O_(d.O.data()), Pi_(d.p_in.data()), Po_(d.p_out.data()),
          N(d.N), st(d.N + 1), has_dag(d.M > 0),
          SR((d.N + 1) * (d.N + 1), 0U), zob((d.N + 1) * (d.N + 1), 0ULL),
          adj(d.N + 1), desc_list(d.N + 1), valid_out(d.N + 1), cand_out(d.N + 1), cand_in(d.N + 1),
          base_in(d.N + 1, 0), L(d.N + 1, 1), Rb(d.N + 1, d.N), match_next(d.N + 1, 0),
          anc(d.N + 1), desc(d.N + 1), sratio(d.N + 1, 0.0), srank(d.N + 1, 0.0) {
        inv_B = 1.0 / double(d.B);
        for (int i = 1; i <= N; ++i) { Q_sum += d.Q[i]; sratio[i] = double(O_[i]) / double(Pi_[i]); }
        Rng zrng(0x517CC1B727220A95ULL);
        for (int i = 1; i <= N; ++i) {
            int row = i * st;
            for (int j = 1; j <= N; ++j) {
                SR[row + j] = (u32(std::llround(d.S[row + j] * 1000.0)) << 10U) | (u32(std::llround(d.R[row + j] * 1000.0)) & 1023U);
                zob[row + j] = zrng.next_u64();
            }
        }
    }

    static inline double elap() noexcept {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - PROGRAM_START_TIME).count();
    }
    inline double calc_F(i64 c, i64 g, i64 e) const noexcept {
        return safe_log(Q_sum + double(g) * 1e-3) - double(c) * inv_B - double(e) * 2e-6;
    }
    inline double ew(int u, int v, double inv_qg) const noexcept {
        u32 pk = SR[u * st + v];
        return double(pk >> 10U) * (1e-3 * inv_qg) - double(pk & 1023U) * 2e-6;
    }
    double weak_tau(const Vi& pi, double inv_qg) const noexcept {
        if (N <= 2) return -1e100;
        double ws[512];
        int m = N - 1;
        for (int k = 1; k < N; ++k) ws[k - 1] = ew(pi[k], pi[k + 1], inv_qg);
        int q = (m * 3) / 10;
        std::nth_element(ws, ws + q, ws + m);
        return ws[q];
    }
    u64 hash_pi(const Vi& pi) const noexcept {
        u64 h = 0ULL;
        const u64* zb = zob.data();
        for (int k = 1; k < N; ++k) h ^= zb[pi[k] * st + pi[k + 1]];
        return h;
    }
    double edge_dist(const Vi& a, const Vi& b) const noexcept {
        if (N <= 1) return 0.0;
        int nxt[512];
        for (int i = 1; i <= N; ++i) nxt[i] = 0;
        for (int k = 1; k < N; ++k) nxt[a[k]] = a[k + 1];
        int same = 0;
        for (int k = 1; k < N; ++k) if (nxt[b[k]] == b[k + 1]) ++same;
        return 1.0 - double(same) / double(N - 1);
    }
    void push_elite(std::vector<EliteEntry>& arch, const Vi& pi, const EvalMetrics& m) const {
        if (m.cost > data.B || m.F <= -1e90) return;
        u64 h = hash_pi(pi);
        int ni = -1; double nd = 1.0;
        for (int i = 0; i < int(arch.size()); ++i) {
            if (arch[i].hash == h) { ni = i; nd = 0.0; break; }
            double d = edge_dist(pi, arch[i].pi);
            if (d < 0.15 && d < nd) { nd = d; ni = i; }
        }
        if (ni >= 0) { if (m.F > arch[ni].m.F + 1e-12) arch[ni] = {pi, m, h}; return; }
        if (arch.size() < 6U) { arch.push_back({pi, m, h}); return; }
        int wi = 0;
        for (int i = 1; i < int(arch.size()); ++i) if (arch[i].m.F < arch[wi].m.F) wi = i;
        if (m.F > arch[wi].m.F + 1e-12) arch[wi] = {pi, m, h};
    }
    inline int pviol(int u, int p) const noexcept { return (p < L[u] ? L[u] - p : 0) + (p > Rb[u] ? p - Rb[u] : 0); }
    inline double alpha_cost() const noexcept { double t = clamp((rho_B - 0.50) / 0.45, 0.0, 1.0); return 0.25 + 1.75 * t * t; }
    inline double cand_w(int u, int v, double inv_qg, double ac) const noexcept {
        double w = ew(u, v, inv_qg);
        if ((!has_dag || !desc[u].test(v)) && Rb[u] >= L[v]) {
            i64 dc = O_[u] * Pi_[v] - O_[v] * Pi_[u];
            if (dc > 0) w -= ac * double(dc) * inv_B;
            else if (dc < 0) w -= (0.35 * ac) * double(dc) * inv_B;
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
        for (int i = 0; i < N; ++i) srank[s_ord[i]] = double(i) * inv_nm1;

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
        rebuild_candidates(max(1.0, 0.7 * est_S));
    }

    // Hungarian O(N^3) with dynamic BIG -> Hybrid Candidate Lists + match_next extraction
    void rebuild_candidates(double G_ref) {
        double inv_qg = 1.0 / max(10.0, Q_sum + G_ref), ac = alpha_cost();
        int sz = N + 1;
        const double INF = std::numeric_limits<double>::infinity();
        std::vector<double> C(sz * sz, INF);
        double maw = 0.0;
        for (int u = 1; u <= N; ++u) {
            double* row = C.data() + (u - 1) * sz;
            for (int v : valid_out[u]) {
                double w = cand_w(u, v, inv_qg, ac);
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

        match_next.assign(N + 1, 0);
        for (int j = 1; j <= N; ++j) {
            int r = pc[j];
            if (r >= 1 && r <= N && C[(r - 1) * sz + (j - 1)] < BIG * 0.5) match_next[r] = j;
        }

        using Pdi = std::pair<double, int>;
        auto merge_h = [](std::vector<Pdi>& rb, std::vector<Pdi>& rcb, Vi& dst, Vi& mk, int ts) {
            auto tk = [](std::vector<Pdi>& b, int lim) {
                std::size_t k = min<std::size_t>(b.size(), std::size_t(lim));
                if (b.size() > k) { std::partial_sort(b.begin(), b.begin() + std::ptrdiff_t(k), b.end()); b.resize(k); }
                else sort(b.begin(), b.end());
            };
            tk(rb, K_RAW); tk(rcb, K_RC);
            dst.clear(); dst.reserve(rb.size() + rcb.size());
            for (const auto& x : rb) if (mk[x.second] != ts) { mk[x.second] = ts; dst.push_back(x.second); }
            for (const auto& x : rcb) if (mk[x.second] != ts) { mk[x.second] = ts; dst.push_back(x.second); }
        };

        Vi mk(N + 1, 0); int ts = 0;
        std::vector<Pdi> rb, rcb; rb.reserve(N); rcb.reserve(N);
        std::vector<Vi> vin(N + 1);
        for (int u = 1; u <= N; ++u) {
            const double* rp = C.data() + (u - 1) * sz;
            double ui = up[u]; rb.clear(); rcb.clear();
            for (int v : valid_out[u]) { double cij = rp[v - 1]; rb.push_back({cij, v}); rcb.push_back({cij - ui - vp[v], v}); vin[v].push_back(u); }
            merge_h(rb, rcb, cand_out[u], mk, ++ts);
        }
        for (int v = 1; v <= N; ++v) {
            double vj = vp[v]; rb.clear(); rcb.clear();
            for (int u : vin[v]) { double cij = C[(u - 1) * sz + (v - 1)]; rb.push_back({cij, u}); rcb.push_back({cij - up[u] - vj, u}); }
            merge_h(rb, rcb, cand_in[v], mk, ++ts);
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

        double qs = 1.0 / max(100.0, Q_sum + 25.0 * double(N)), ies = 1.0 / max(1e-4, 50.0 * qs), ac = alpha_cost();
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
                else if (mode == 6) { k1 = ep - ((prev > 0) ? cand_w(prev, u, qs, ac) : 0.0); k2 = sr; }
                else if (mode == 7) { k1 = ep - ev; k2 = sr; }
                else if (mode >= 8 && mode <= 10) {
                    double cw = (prev > 0) ? cand_w(prev, u, qs, ac) * ies : 0.0;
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

    // ==================== Exact Integer Delta Evaluators ====================

    inline bool ev_adj(const Vi& pi, int k, i64& dC, i64& dG, i64& dE) const noexcept {
        int u = pi[k], v = pi[k + 1];
        if (k < L[v] || k + 1 > Rb[u] || (has_dag && desc[u].test(v))) return false;
        dC = O_[v] * Pi_[u] - O_[u] * Pi_[v];
        sr_diff3(SR.data(), st, pi[k - 1], v, v, u, u, pi[k + 2], pi[k - 1], u, u, v, v, pi[k + 2], dG, dE);
        return true;
    }

    inline bool ev_ins(const Vi& pi, int a, int b, i64& dC, i64& dG, i64& dE) const noexcept {
        if (a == b || b < 1 || b > N) return false;
        int u = pi[a];
        if (b < L[u] || b > Rb[u]) return false;
        const int *Lp = L.data(), *Rp = Rb.data();
        i64 sO = 0, sP = 0;
        if (a < b) {
            const auto& du = desc[u];
            for (int t = a + 1; t <= b; ++t) { int w = pi[t]; if (t - 1 < Lp[w] || (has_dag && du.test(w))) return false; sO += O_[w]; sP += Pi_[w]; }
            dC = sO * Pi_[u] - O_[u] * sP;
            sr_diff3(SR.data(), st, pi[a - 1], pi[a + 1], pi[b], u, u, pi[b + 1], pi[a - 1], u, u, pi[a + 1], pi[b], pi[b + 1], dG, dE);
        } else {
            const auto& au = anc[u];
            for (int t = a - 1; t >= b; --t) { int w = pi[t]; if (t + 1 > Rp[w] || (has_dag && au.test(w))) return false; sO += O_[w]; sP += Pi_[w]; }
            dC = O_[u] * sP - sO * Pi_[u];
            sr_diff3(SR.data(), st, pi[b - 1], u, u, pi[b], pi[a - 1], pi[a + 1], pi[b - 1], pi[b], pi[a - 1], u, u, pi[a + 1], dG, dE);
        }
        return true;
    }

    inline bool ev_or(const Vi& pi, int a, int Lb, int b, i64& dC, i64& dG, i64& dE) const noexcept {
        if (a == b || a < 1 || b < 1 || Lb < 1 || Lb > MAX_CHAIN || a + Lb - 1 > N || b + Lb - 1 > N) return false;
        const int *Lp = L.data(), *Rp = Rb.data();
        i64 OB = 0, PB = 0, OM = 0, PM = 0;
        int u1 = pi[a], uL = pi[a + Lb - 1];
        if (b > a) {
            for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; if (b + i > Rp[w]) return false; OB += O_[w]; PB += Pi_[w]; }
            Bs DB; if (has_dag) for (int i = 0; i < Lb; ++i) DB |= desc[pi[a + i]];
            for (int t = a + Lb; t <= b + Lb - 1; ++t) { int w = pi[t]; if (t - Lb < Lp[w] || (has_dag && DB.test(w))) return false; OM += O_[w]; PM += Pi_[w]; }
            dC = OM * PB - OB * PM;
            sr_diff3(SR.data(), st, pi[a - 1], pi[a + Lb], pi[b + Lb - 1], u1, uL, pi[b + Lb], pi[a - 1], u1, uL, pi[a + Lb], pi[b + Lb - 1], pi[b + Lb], dG, dE);
        } else {
            for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; if (b + i < Lp[w]) return false; OB += O_[w]; PB += Pi_[w]; }
            Bs AB; if (has_dag) for (int i = 0; i < Lb; ++i) AB |= anc[pi[a + i]];
            for (int t = a - 1; t >= b; --t) { int w = pi[t]; if (t + Lb > Rp[w] || (has_dag && AB.test(w))) return false; OM += O_[w]; PM += Pi_[w]; }
            dC = OB * PM - OM * PB;
            sr_diff3(SR.data(), st, pi[b - 1], u1, uL, pi[b], pi[a - 1], pi[a + Lb], pi[b - 1], pi[b], pi[a - 1], u1, uL, pi[a + Lb], dG, dE);
        }
        return true;
    }

    inline bool ev_bsw(const Vi& pi, int a, int L1, int L2, i64& dC, i64& dG, i64& dE) const noexcept {
        if (a < 1 || L1 < 1 || L2 < 1 || L1 + L2 > MAX_CHAIN || a + L1 + L2 - 1 > N) return false;
        const int *Lp = L.data(), *Rp = Rb.data();
        i64 O1 = 0, P1 = 0, O2 = 0, P2 = 0;
        for (int i = 0; i < L1; ++i) { int w = pi[a + i]; if (a + i + L2 > Rp[w]) return false; O1 += O_[w]; P1 += Pi_[w]; }
        for (int i = 0; i < L2; ++i) { int w = pi[a + L1 + i]; if (a + i < Lp[w]) return false; O2 += O_[w]; P2 += Pi_[w]; }
        if (has_dag) { Bs DB1; for (int i = 0; i < L1; ++i) DB1 |= desc[pi[a + i]]; for (int i = 0; i < L2; ++i) if (DB1.test(pi[a + L1 + i])) return false; }
        dC = O2 * P1 - O1 * P2;
        sr_diff3(SR.data(), st, pi[a - 1], pi[a + L1], pi[a + L1 + L2 - 1], pi[a], pi[a + L1 - 1], pi[a + L1 + L2],
                 pi[a - 1], pi[a], pi[a + L1 - 1], pi[a + L1], pi[a + L1 + L2 - 1], pi[a + L1 + L2], dG, dE);
        return true;
    }

    inline bool ev_swp(const Vi& pi, int a, int b, i64& dC, i64& dG, i64& dE) const noexcept {
        if (a > b) swap(a, b);
        if (a == b || a < 1 || b > N) return false;
        if (b == a + 1) return ev_adj(pi, a, dC, dG, dE);
        int u = pi[a], v = pi[b];
        if (a < L[v] || a > Rb[v] || b < L[u] || b > Rb[u]) return false;
        const auto& du = desc[u];
        if (has_dag && du.test(v)) return false;
        const auto& av = anc[v];
        i64 mO = 0, mP = 0;
        for (int t = a + 1; t < b; ++t) { int w = pi[t]; if (has_dag && (du.test(w) || av.test(w))) return false; mO += O_[w]; mP += Pi_[w]; }
        dC = (O_[v] - O_[u]) * mP + mO * (Pi_[u] - Pi_[v]) + (O_[v] * Pi_[u] - O_[u] * Pi_[v]);
        int pa = pi[a - 1], na = pi[a + 1], pb = pi[b - 1], nb = pi[b + 1];
        const u32* sr = SR.data();
        u32 x1 = sr[pa * st + v], x2 = sr[v * st + na], x3 = sr[pb * st + u], x4 = sr[u * st + nb];
        u32 y1 = sr[pa * st + u], y2 = sr[u * st + na], y3 = sr[pb * st + v], y4 = sr[v * st + nb];
        dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
        dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
        return true;
    }

    inline void find_chain(const Vi& pi, int sp, double tw, double iqg, int ml, int& oa, int& oL) const noexcept {
        int lp = sp, rp = sp;
        while (lp > 1 && (rp - lp + 1) < ml && ew(pi[lp - 1], pi[lp], iqg) > tw) --lp;
        while (rp < N && (rp - lp + 1) < ml && ew(pi[rp], pi[rp + 1], iqg) > tw) ++rp;
        oa = lp; oL = rp - lp + 1;
    }

    bool repair_cost(Vi& pi, Vi& pos, EvalMetrics& cur, Rng& r, double ms) const {
        if (cur.cost <= data.B) return true;
        double te = min(TL, elap() + ms);
        int nm = int(mov.size());
        if (nm == 0) return false;
        for (int s = 0; s < 8192 && cur.cost > data.B; ++s) {
            if ((s & 255) == 0 && elap() >= te) break;
            i64 dC = 0, dG = 0, dE = 0; u32 op = r.u(100);
            if (op < 40) {
                int k = r.rng(1, N - 1);
                if (ev_adj(pi, k, dC, dG, dE) && dC < 0) { ap_swp(pi, pos, k, k + 1); cur.cost += dC; cur.G_int += dG; cur.E_int += dE; }
            } else if (op < 80) {
                int u = mov[r.u(u32(nm))], a = pos[u];
                if (L[u] < Rb[u]) {
                    int b = r.rng(L[u], Rb[u] - 1); if (b >= a) ++b;
                    if (ev_ins(pi, a, b, dC, dG, dE) && dC < 0) { ap_ins(pi, pos, a, b); cur.cost += dC; cur.G_int += dG; cur.E_int += dE; }
                }
            } else if (N >= 4) {
                int L1 = r.rng(1, min(4, N - 2)), L2 = r.rng(1, min(4, N - L1)), a = r.rng(1, N - L1 - L2 + 1);
                if (ev_bsw(pi, a, L1, L2, dC, dG, dE) && dC < 0) { ap_bsw(pi, pos, a, L1, L2); cur.cost += dC; cur.G_int += dG; cur.E_int += dE; }
            }
        }
        cur.F = calc_F(cur.cost, cur.G_int, cur.E_int);
        return cur.cost <= data.B;
    }

    std::pair<double, double> calib_T(const Vi& pi, const Vi& pos, const EvalMetrics& cur, i64 cap, Rng& r, double Ts, double& dmed) const {
        std::vector<double> negs; negs.reserve(512);
        int nm = int(mov.size());
        for (int tr = 0; tr < 4096 && negs.size() < 512; ++tr) {
            i64 dC = 0, dG = 0, dE = 0; bool ok = false; u32 op = r.u(100);
            if (op < 25) ok = ev_adj(pi, r.rng(1, N - 1), dC, dG, dE);
            else if (op < 60) {
                int u = mov[r.u(u32(nm))], a = pos[u], lo = max(L[u], a - 24), hi = min(Rb[u], a + 24);
                if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; ok = ev_ins(pi, a, b, dC, dG, dE); }
            } else if (op < 80) {
                int u = mov[r.u(u32(nm))]; const auto& cl = cand_out[u];
                if (!cl.empty()) { int v = cl[r.u(u32(cl.size()))], a = pos[u], p = pos[v]; ok = ev_ins(pi, a, (a < p) ? (p - 1) : p, dC, dG, dE); }
            } else if (N >= 3) {
                int u = mov[r.u(u32(nm))], a = pos[u], lo = max(L[u], a - 32), hi = min(Rb[u], a + 32);
                if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; ok = ev_swp(pi, a, b, dC, dG, dE); }
            }
            if (!ok || cur.cost + dC > cap) continue;
            double dF = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE) - cur.F;
            if (dF < -1e-12) negs.push_back(-dF);
        }
        dmed = 0.0;
        if (!negs.empty()) { std::size_t mid = negs.size() / 2; std::nth_element(negs.begin(), negs.begin() + std::ptrdiff_t(mid), negs.end()); dmed = negs[mid]; }
        double qg = max(10.0, Q_sum + double(cur.G_int) * 1e-3);
        double T0 = Ts * max(dmed, max(10.0 / qg, 0.0003)), T1 = max(1e-8, 0.02 / qg);
        if (T1 >= T0) T1 = T0 * 0.01;
        return {T0, T1};
    }

    // ==================== Phase 2 SA Engine (Bandit-Fixed + Stack tau_w + Gen2Swp 70/30) ====================

    void run_sa(Vi& pi, EvalMetrics& cur, Vi& bpi, EvalMetrics& bm, const Vi& fb_pi, const EvalMetrics& fb_m,
                Rng& r, double end_s, bool en_osc, double Ts) const {
        if (N <= 1 || mov.empty()) return;
        double s0 = elap(), bud = end_s - s0;
        if (bud <= 0.005) return;

        Vi pos; build_pos(pi, pos, N);
        i64 B = data.B;
        bool uo = en_osc && (rho_B >= 0.65 || cur.cost > (B * 88) / 100);
        double eps0 = uo ? ((rho_B > 0.92) ? 0.040 : 0.025) : 0.0;
        i64 cap0 = uo ? (B + i64(double(B) * eps0)) : B;

        double dmed = 0.0;
        auto tp = calib_T(pi, pos, cur, cap0, r, Ts, dmed);
        double T0 = tp.first, T1 = tp.second, trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;
        double lam_B = clamp(max(2.0, 4.0 * (dmed / 0.005)), 2.0, 40.0), eps = eps0, mu_B = uo ? (0.5 * T) : 0.0;
        i64 ccap = cap0; bool tight = !uo;
        auto cpen = [&](i64 c) noexcept { return (!uo || c <= B) ? 0.0 : (lam_B * double(c - B) * inv_B + mu_B); };

        double c_pen = cpen(cur.cost), c_eff = cur.F - c_pen;
        double c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3), iqg = 1.0 / c_qg;
        double tw = weak_tau(pi, iqg);
        int nm = int(mov.size());

        static constexpr int NOPS = 7;
        const double fl[NOPS] = {0.04, 0.20, 0.06, 0.04, 0.06, 0.06, 0.04};
        double ow[NOPS] = {0.11, 0.34, 0.14, 0.09, 0.14, 0.11, 0.07};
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
                T = T0 * std::pow(trat, pr); inv_T = 1.0 / T; cut = -12.0 * T;
                if ((it & 8191ULL) == 0ULL) tw = weak_tau(pi, iqg);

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
                                if (!repair_cost(pi, pos, cur, r, 0.012)) {
                                    if (bm.F > -1e90 && bm.cost <= B) { pi = bpi; cur = bm; }
                                    else { pi = fb_pi; cur = fb_m; }
                                    build_pos(pi, pos, N);
                                } else if (cur.F > bm.F + 1e-13) {
                                    EvalMetrics ex = eval_ex(pi);
                                    if (ex.cost <= B && ex.F > bm.F) { bm = ex; bpi = pi; }
                                    cur = ex;
                                }
                                c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg; tw = weak_tau(pi, iqg);
                            }
                        }
                    }
                    c_pen = cpen(cur.cost); c_eff = cur.F - c_pen;
                }

                // Gain-weighted non-inverting bandit update (guarded at low T)
                if (it > 0 && (it & 8191ULL) == 0ULL) {
                    u64 tsig = 0;
                    for (int i = 0; i < NOPS; ++i) tsig += u64(oac[i]) + 5ULL * u64(oim[i]);
                    if (ABL_MODE == 2) { double sc[NOPS], ss = 0; for (int i = 0; i < NOPS; ++i) { sc[i] = double(oac[i] + 5U * oim[i] + 1U) / double(otr[i] + 16U); ss += sc[i]; } if (ss > 0) { for (int i = 0; i < NOPS; ++i) ow[i] = max(fl[i], 0.75 * ow[i] + 0.25 * (sc[i] / ss)); reb_cdf(); } } else if (tsig >= 8ULL) {
                        double rv[NOPS], gv[NOPS], sr = 0.0, sg = 0.0;
                        for (int i = 0; i < NOPS; ++i) {
                            double tr = max(1.0, double(otr[i]));
                            rv[i] = double(oac[i] + 5U * oim[i]) / tr; gv[i] = ogn[i] / tr;
                            sr += rv[i]; sg += gv[i];
                        }
                        if (sr > 0.0) {
                            for (int i = 0; i < NOPS; ++i) {
                                double rn = rv[i] / sr, gn = (sg > 0.0) ? (gv[i] / sg) : rn;
                                ow[i] = max(fl[i], 0.80 * ow[i] + 0.20 * (0.5 * rn + 0.5 * gn));
                            }
                            reb_cdf();
                        }
                    }
                    for (int i = 0; i < NOPS; ++i) { otr[i] = oac[i] = oim[i] = 0; ogn[i] = 0.0; }
                }
            }
            ++it;

            i64 dC = 0, dG = 0, dE = 0; bool ok = false;
            int mt = 0, ma = 0, mb = 0, mL1 = 0, mL2 = 0;
            u32 rop = r.u(1024); int oid = 0;
            while (oid < NOPS - 1 && rop >= cdf[oid]) ++oid;
            ++otr[oid];

            auto set_swp = [&](int x, int y) noexcept {
                ma = min(x, y); mb = max(x, y); mt = (mb == ma + 1) ? 1 : 5;
                ok = (mt == 1) ? ev_adj(pi, ma, dC, dG, dE) : ev_swp(pi, ma, mb, dC, dG, dE);
            };

            if (oid == 0) { ma = r.rng(1, N - 1); mt = 1; ok = ev_adj(pi, ma, dC, dG, dE); }
            else if (oid == 1) {
                int u = r.rng(1, N); bool uf = (L[u] == Rb[u]), od = (r.u(2) == 0);
                const auto& cl = od ? cand_out[u] : cand_in[u];
                if (!cl.empty()) {
                    int v = cl[r.u(u32(cl.size()))], a = pos[u], p = pos[v]; u32 sub = r.u(100);
                    if (!uf) {
                        if (sub < 55) {
                            int b = od ? ((a < p) ? (p - 1) : p) : ((a < p) ? p : (p + 1));
                            if (b != a && b >= 1 && b <= N) { mt = 2; ma = a; mb = b; ok = ev_ins(pi, ma, mb, dC, dG, dE); }
                        } else if (sub < 80 && N >= 4) {
                            int Lb = r.rng(2, min(4, N - 1)), bs = od ? (a - Lb + 1) : a, be = bs + Lb - 1;
                            if (bs >= 1 && be <= N && (p < bs || p > be)) {
                                int b = od ? ((be < p) ? (p - Lb) : p) : ((be < p) ? (p - Lb + 1) : (p + 1));
                                if (b != bs && b >= 1 && b + Lb - 1 <= N) { mt = 3; ma = bs; mL1 = Lb; mb = b; ok = ev_or(pi, ma, mL1, mb, dC, dG, dE); }
                            }
                        } else if (N >= 3) {
                            int tp = od ? (p - 1) : (p + 1);
                            if (tp >= 1 && tp <= N && a != tp && a != p) set_swp(a, tp);
                        }
                    } else if (L[v] < Rb[v]) {
                        int tp = od ? (a + 1) : (a - 1);
                        if (tp >= 1 && tp <= N && p != tp) {
                            if ((od ? (p > a) : (p < a)) && sub < 65) { mt = 2; ma = p; mb = tp; ok = ev_ins(pi, ma, mb, dC, dG, dE); }
                            else if (N >= 3) set_swp(p, tp);
                        }
                    }
                }
            } else if (oid == 2) {
                int u = mov[r.u(u32(nm))], a = pos[u], lo = L[u], hi = Rb[u];
                if (it & 1ULL) { lo = max(lo, a - 24); hi = min(hi, a + 24); }
                if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; mt = 2; ma = a; mb = b; ok = ev_ins(pi, ma, mb, dC, dG, dE); }
            } else if (oid == 3 && N >= 3) {
                int Lb = r.rng(2, min(5, N - 1)), a = r.rng(1, N - Lb + 1), lo = 1, hi = N - Lb + 1;
                for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = max(lo, L[w] - i); hi = min(hi, Rb[w] - i); }
                if (it & 1ULL) { lo = max(lo, a - 32); hi = min(hi, a + 32); }
                if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; mt = 3; ma = a; mL1 = Lb; mb = b; ok = ev_or(pi, ma, mL1, mb, dC, dG, dE); }
            } else if (oid == 4 && N >= 4) {
                int a = 1, Lb = 1; find_chain(pi, r.rng(1, N), tw, iqg, min(MAX_CHAIN, N - 1), a, Lb);
                if (Lb >= 2 && Lb < N) {
                    int lo = 1, hi = N - Lb + 1;
                    for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = max(lo, L[w] - i); hi = min(hi, Rb[w] - i); }
                    if (lo < hi) {
                        int b = a;
                        if (r.u(2) == 0) {
                            bool ue = (r.u(2) == 0); const auto& cl = ue ? cand_out[pi[a + Lb - 1]] : cand_in[pi[a]];
                            if (!cl.empty()) { int p = pos[cl[r.u(u32(cl.size()))]]; if (p < a || p > a + Lb - 1) b = ue ? ((a + Lb - 1 < p) ? (p - Lb) : p) : ((a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1)); }
                        }
                        if (b == a || b < lo || b > hi) {
                            int wl = max(lo, a - 48), wh = min(hi, a + 48), rl = (wl < wh) ? wl : lo, rh = (wl < wh) ? wh : hi;
                            b = r.rng(rl, rh - 1); if (b >= a) ++b;
                        }
                        if (b != a && b >= lo && b <= hi) { mt = 3; ma = a; mL1 = Lb; mb = b; ok = ev_or(pi, ma, mL1, mb, dC, dG, dE); }
                    }
                }
            } else if (oid == 5 && N >= 3) {
                if (r.u(100) < 60 || N < 5) {
                    int ms = min(8, N), L1 = r.rng(1, min(4, ms - 1)), mn2 = (L1 == 1) ? 2 : 1, mx2 = min(4, ms - L1);
                    if (mn2 <= mx2) { int L2 = r.rng(mn2, mx2), a = r.rng(1, N - L1 - L2 + 1); mt = 4; ma = a; mL1 = L1; mL2 = L2; ok = ev_bsw(pi, ma, mL1, mL2, dC, dG, dE); }
                } else {
                    int k = r.rng(1, N - 1), l1 = k, r2 = k + 1;
                    while (l1 > 1 && (k - l1 + 1) < 12 && ew(pi[l1 - 1], pi[l1], iqg) > tw) --l1;
                    while (r2 < N && (r2 - k) < 12 && ew(pi[r2], pi[r2 + 1], iqg) > tw) ++r2;
                    int L1 = k - l1 + 1, L2 = r2 - k;
                    if (L1 + L2 >= 3 && L1 + L2 <= MAX_CHAIN) { mt = 4; ma = l1; mL1 = L1; mL2 = L2; ok = ev_bsw(pi, ma, mL1, mL2, dC, dG, dE); }
                }
            } else if (N >= 3) {
                // Optimized Gen2Swp: 70% local radius +-32, 30% full [L[u], Rb[u]]
                int u = mov[r.u(u32(nm))], a = pos[u], lo = L[u], hi = Rb[u];
                if (lo < hi) {
                    if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                    int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                    set_swp(a, b);
                }
            }

            if (!ok) continue;
            i64 nc = cur.cost + dC;
            if (nc > ccap) continue;
            double dG_d = double(dG) * 1e-3, np = cpen(nc);
            if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) continue;

            i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
            double nr = calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
            if (dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T))) {
                if (mt == 1) ap_swp(pi, pos, ma, ma + 1);
                else if (mt == 2) ap_ins(pi, pos, ma, mb);
                else if (mt == 3) ap_or(pi, pos, ma, mL1, mb);
                else if (mt == 4) ap_bsw(pi, pos, ma, mL1, mL2);
                else ap_swp(pi, pos, ma, mb);

                cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nr;
                c_pen = np; c_eff = ne; c_qg = max(1e-12, Q_sum + double(nG) * 1e-3); iqg = 1.0 / c_qg;
                ++oac[oid];
                if (dF > 1e-12) { ++oim[oid]; ogn[oid] += dF; }
                if (uo) { ++wa; if (nc <= B) ++wf; }

                if (nc <= B && nr > bm.F + 1e-13) {
                    EvalMetrics ex = eval_ex(pi);
                    if (ex.cost <= B && ex.F > bm.F) { ogn[oid] += 2.0 * (ex.F - max(bm.F, ex.F - 1.0)); bm = ex; bpi = pi; ++oim[oid]; }
                    cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
                }
            }
        }
    }

    // ==================== Don't-Look Bits Accelerated Polish Hill Climbing ====================

    void polish(Vi& bpi, EvalMetrics& bm) const {
        if (N <= 1 || mov.empty() || elap() >= TL) return;
        Vi pi = bpi, pos;
        EvalMetrics cur = eval_ex(pi);
        if (cur.cost > data.B) return;
        build_pos(pi, pos, N);

        std::array<uint8_t, 512> dlb, act;
        dlb.fill(0);
        i64 B = data.B; bool imp = true;

        auto touch = [&](int lo, int hi) noexcept {
            for (int k = max(1, lo - 1), e = min(N, hi + 1); k <= e; ++k) { int w = pi[k]; dlb[w] = 0; act[w] = 1; }
        };
        auto acc = [&](i64 dC, i64 dG, i64 dE) noexcept {
            if (cur.cost + dC > B) return false;
            double nF = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
            if (nF > cur.F + 1e-13) { cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nF; imp = true; return true; }
            return false;
        };
        auto t_ins = [&](int a, int b) noexcept { i64 c = 0, g = 0, e = 0; if (ev_ins(pi, a, b, c, g, e) && acc(c, g, e)) { ap_ins(pi, pos, a, b); touch(min(a, b), max(a, b)); return true; } return false; };
        auto t_swp = [&](int a, int b) noexcept { i64 c = 0, g = 0, e = 0; if (ev_swp(pi, a, b, c, g, e) && acc(c, g, e)) { int x = min(a, b), y = max(a, b); ap_swp(pi, pos, x, y); touch(x, x); touch(y, y); return true; } return false; };
        auto t_or = [&](int a, int Lb, int b) noexcept { i64 c = 0, g = 0, e = 0; if (ev_or(pi, a, Lb, b, c, g, e) && acc(c, g, e)) { ap_or(pi, pos, a, Lb, b); touch(min(a, b), max(a, b) + Lb - 1); return true; } return false; };

        u64 chk = 0;
        while (imp && elap() < TL) {
            imp = false;
            for (int i = 1; i <= N; ++i) act[i] = uint8_t(dlb[i] == 0);
            dlb.fill(1);

            for (int k = 1; k < N; ++k) {
                if (!act[pi[k]] && !act[pi[k + 1]]) continue;
                i64 c = 0, g = 0, e = 0;
                if (ev_adj(pi, k, c, g, e) && acc(c, g, e)) { ap_swp(pi, pos, k, k + 1); touch(k, k + 1); }
            }
            if (elap() >= TL) break;

            for (int u = 1; u <= N; ++u) {
                if (!act[u]) continue;
                if ((++chk & 63ULL) == 0ULL && elap() >= TL) break;
                bool um = (L[u] < Rb[u]);
                for (int dir = 0; dir < 2; ++dir) {
                    bool od = (dir == 0);
                    for (int v : (od ? cand_out[u] : cand_in[u])) {
                        int a = pos[u], p = pos[v];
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

            for (int Lb = 2; Lb <= min(4, N - 1) && elap() < TL; ++Lb) {
                for (int a = 1; a <= N - Lb + 1; ++a) {
                    if (!act[pi[a]] && !act[pi[a + Lb - 1]]) continue;
                    if ((++chk & 63ULL) == 0ULL && elap() >= TL) break;
                    bool dn = false;
                    for (int v : cand_out[pi[a + Lb - 1]]) { int p = pos[v]; if (p >= a && p <= a + Lb - 1) continue; if (t_or(a, Lb, (a + Lb - 1 < p) ? (p - Lb) : p)) { dn = true; break; } }
                    if (dn) continue;
                    for (int v : cand_in[pi[a]]) { int p = pos[v]; if (p >= a && p <= a + Lb - 1) continue; if (t_or(a, Lb, (a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1))) break; }
                }
            }
            if (elap() >= TL) break;

            if (N >= 4) {
                double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3), tw = weak_tau(pi, iqg);
                for (int a = 1; a <= N && elap() < TL;) {
                    int r = a;
                    while (r < N && (r - a + 1) < min(MAX_CHAIN, N - 1) && ew(pi[r], pi[r + 1], iqg) > tw) ++r;
                    int Lb = r - a + 1;
                    if (Lb >= 2 && Lb < N && (act[pi[a]] || act[pi[r]])) {
                        int lo = 1, hi = N - Lb + 1;
                        for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = max(lo, L[w] - i); hi = min(hi, Rb[w] - i); }
                        bool sh = false;
                        for (int v : cand_out[pi[r]]) { int p = pos[v]; if (p >= a && p <= r) continue; int b = (r < p) ? (p - Lb) : p; if (b >= lo && b <= hi && t_or(a, Lb, b)) { sh = true; break; } }
                        if (!sh && Lb >= 5) for (int b = max(lo, a - 40); b <= min(hi, a + 40); ++b) if (b != a && t_or(a, Lb, b)) break;
                    }
                    a = r + 1;
                }
                for (int p = 1; p <= N - 2; ++p) {
                    if ((++chk & 63ULL) == 0ULL && elap() >= TL) break;
                    for (int L1 = 1; L1 <= 4 && p + L1 < N; ++L1) {
                        if (!act[pi[p]] && !act[pi[p + L1]]) continue;
                        for (int L2 = 1; L2 <= 4; ++L2) {
                            if (L1 + L2 < 3 || p + L1 + L2 - 1 > N) continue;
                            i64 c = 0, g = 0, e = 0;
                            if (ev_bsw(pi, p, L1, L2, c, g, e) && acc(c, g, e)) { ap_bsw(pi, pos, p, L1, L2); touch(p, p + L1 + L2 - 1); }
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

    // ==================== Adaptive Sliding-Window Exact DP (K <= 12, Binary-Search lam, Hard Cap) ====================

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

    // ==================== Controlled ILS Perturbation & Common-Edge Ruin ====================

    void kicks(Vi& pi, Vi& pos, EvalMetrics& cur, Rng& r, int nk) const {
        i64 B = data.B, cap = (rho_B >= 0.65) ? (B + B / 40) : B;
        int nm = int(mov.size()), dn = 0;
        double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3), tw = weak_tau(pi, iqg);
        for (int tr = 0; tr < 256 && dn < nk; ++tr) {
            i64 c = 0, g = 0, e = 0; u32 t = r.u(100);
            if (t < 40 && N >= 5) {
                int a = 1, Lb = 1; find_chain(pi, r.rng(1, N), tw, iqg, min(16, N - 1), a, Lb);
                if (Lb >= 2 && Lb < N) {
                    int lo = 1, hi = N - Lb + 1;
                    for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = max(lo, L[w] - i); hi = min(hi, Rb[w] - i); }
                    if (lo < hi) {
                        int rl = max(lo, a - 40), rh = min(hi, a + 40), b = r.rng(rl, max(rl, rh - 1));
                        if (b >= a && b < rh) ++b;
                        if (b != a && ev_or(pi, a, Lb, b, c, g, e) && cur.cost + c <= cap) { ap_or(pi, pos, a, Lb, b); cur.cost += c; cur.G_int += g; cur.E_int += e; ++dn; }
                    }
                }
            } else if (t < 70 && N >= 4) {
                int L1 = r.rng(1, min(4, N - 2)), L2 = r.rng(1, min(4, N - L1)), a = r.rng(1, N - L1 - L2 + 1);
                if (ev_bsw(pi, a, L1, L2, c, g, e) && cur.cost + c <= cap) { ap_bsw(pi, pos, a, L1, L2); cur.cost += c; cur.G_int += g; cur.E_int += e; ++dn; }
            } else {
                int u = mov[r.u(u32(nm))], a = pos[u], lo = max(L[u], a - 28), hi = min(Rb[u], a + 28);
                if (lo < hi) {
                    int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                    int x = min(a, b), y = max(a, b);
                    if (ev_swp(pi, x, y, c, g, e) && cur.cost + c <= cap) { ap_swp(pi, pos, x, y); cur.cost += c; cur.G_int += g; cur.E_int += e; ++dn; }
                }
            }
        }
    }

    void reinsert_w(Vi& pi, Vi& pos, EvalMetrics& cur, std::vector<std::pair<double, int>>& wl, int m) const {
        i64 B = data.B, cap = (rho_B >= 0.65) ? (B + B / 40) : B;
        std::size_t km = min<std::size_t>(wl.size(), std::size_t(m));
        std::partial_sort(wl.begin(), wl.begin() + std::ptrdiff_t(km), wl.end());
        for (std::size_t i = 0; i < km; ++i) {
            int u = wl[i].second, a = pos[u], bb = -1; double bf = -1e100; i64 bc = 0, bg = 0, be = 0;
            auto tb = [&](int b) {
                if (b == a || b < L[u] || b > Rb[u]) return;
                i64 c = 0, g = 0, e = 0;
                if (ev_ins(pi, a, b, c, g, e) && cur.cost + c <= cap) {
                    double f = calc_F(cur.cost + c, cur.G_int + g, cur.E_int + e);
                    if (f > bf) { bf = f; bb = b; bc = c; bg = g; be = e; }
                }
            };
            for (int v : cand_out[u]) { int p = pos[v]; tb((a < p) ? (p - 1) : p); }
            for (int v : cand_in[u]) { int p = pos[v]; tb((a < p) ? p : (p + 1)); }
            if (bb != -1) { ap_ins(pi, pos, a, bb); cur.cost += bc; cur.G_int += bg; cur.E_int += be; }
        }
    }

    void perturb(Vi& pi, EvalMetrics& cur, Rng& r, const Vi* alt = nullptr) const {
        if (N <= 3 || mov.empty()) return;
        Vi pos; build_pos(pi, pos, N);
        int nm = int(mov.size());
        double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);

        auto col_wl = [&](const int* na) {
            std::vector<std::pair<double, int>> wl; wl.reserve(nm);
            for (int u : mov) {
                int a = pos[u];
                if (na && ((a > 1 && na[pi[a - 1]] == u) || (a < N && na[u] == pi[a + 1]))) continue;
                wl.push_back({ew(pi[a - 1], u, iqg) + ew(u, pi[a + 1], iqg) + r.dbl() * (35.0 * iqg), u});
            }
            return wl;
        };

        if (alt) {
            int na[512]; for (int i = 1; i <= N; ++i) na[i] = 0;
            for (int k = 1; k < N; ++k) na[(*alt)[k]] = (*alt)[k + 1];
            auto wl = col_wl(na);
            if (wl.size() >= 4U) {
                int hi = min(16, int(wl.size())), lo = min(6, hi);
                reinsert_w(pi, pos, cur, wl, clamp(N / 25, lo, hi));
                cur.F = calc_F(cur.cost, cur.G_int, cur.E_int);
                return;
            }
        }
        if (r.u(2) == 0) kicks(pi, pos, cur, r, r.rng(3, 6));
        else { auto wl = col_wl(nullptr); int hi = min(12, nm), lo = min(4, hi); reinsert_w(pi, pos, cur, wl, clamp(N / 30, lo, hi)); }
        cur.F = calc_F(cur.cost, cur.G_int, cur.E_int);
    }
};

inline Vi solve_impl(const ProblemData& data) {
    if (data.N <= 0) return {};
    if (data.N == 1) return {1};

    Ctx ctx(data);
    ctx.preprocess();
    Rng r(0x20262291CAFEBEEFULL);

    struct Seed { Vi pi; int vi = 0; EvalMetrics m; };
    std::vector<Seed> vpool, infs;
    std::vector<EliteEntry> arch; arch.reserve(8);
    bool has_v = false;
    Vi bpi, lvp;
    EvalMetrics bm;

    auto reg = [&](Vi c, const EvalMetrics& m) {
        if (!has_v || m.F > bm.F) { has_v = true; bpi = c; bm = m; if (ctx.verify_valid(bpi)) lvp = bpi; }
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
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, min(TL - 0.05, ctx.elap() + 0.25), true, 1.0);
                ctx.polish(bpi, bm); ctx.wdp(bpi, bm, data.N, 0.15);
            }
        } else {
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
                std::size_t bd = bf;
                for (std::size_t i = 0; i < vpool.size(); ++i) {
                    bool far = true; for (std::size_t p : tid) if (ctx.edge_dist(vpool[i].pi, vpool[p].pi) < 0.20) { far = false; break; }
                    if (far && (bd == bf || vpool[i].m.F > vpool[bd].m.F)) bd = i;
                }
                if (bd != bf) tid.push_back(bd);
            }

            // Phase 2a: Tournament (~0.88s, max 22% remaining) -> populate Elite Archive
            double rt = TL - ctx.elap();
            if (tid.size() >= 2 && rt > 1.5) {
                double slot = min(0.26, (rt * 0.22) / double(tid.size()));
                for (std::size_t id : tid) {
                    double se = min(TL - 1.2, ctx.elap() + slot);
                    if (se <= ctx.elap() + 0.01) break;
                    Vi cpi = vpool[id].pi, bp = cpi; EvalMetrics cm = vpool[id].m, em = cm;
                    ctx.run_sa(cpi, cm, bp, em, bpi, bm, r, se, true, 1.2);
                    if (em.cost <= data.B) { ctx.push_elite(arch, bp, em); if (em.F > bm.F) { bm = em; bpi = bp; } }
                }
            }
            ctx.push_elite(arch, bpi, bm);

            // Hungarian #2 + Hybrid Candidate Rebuild
            if (ctx.elap() < TL - 1.0) ctx.rebuild_candidates(double(bm.G_int) * 1e-3);

            // Conditional Dual-Basin Gate: edge_dist >= 0.15 AND F >= bm.F - 0.035
            int e2 = -1; int e2_trig = 0; double f_p1 = 0, f_p2 = 0, f_ils = 0;
            for (int i = 0; i < int(arch.size()); ++i)
                if (ctx.edge_dist(bpi, arch[i].pi) >= 0.15 && arch[i].m.F >= bm.F - 0.035)
                    if (e2 < 0 || arch[i].m.F > arch[e2].m.F) e2 = i;

            if (ABL_MODE == 1) e2 = -1;
            e2_trig = (e2 >= 0) ? 1 : 0;
            if (e2 >= 0) {
                Vi e2p = arch[e2].pi; EvalMetrics e2m = arch[e2].m;
                if (ctx.elap() < 3.00) { Vi cpi = bpi; EvalMetrics cm = bm; ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 3.05, true, 0.65); }
                ctx.polish(bpi, bm); ctx.wdp(bpi, bm, 12, 0.15); ctx.push_elite(arch, bpi, bm); f_p1 = bm.F;
                if (ctx.elap() < 3.68) {
                    Vi cpi = e2p, b2p = e2p; EvalMetrics cm = e2m, b2m = e2m;
                    ctx.run_sa(cpi, cm, b2p, b2m, bpi, bm, r, 3.72, true, 0.55);
                    if (b2m.cost <= data.B) {
                        ctx.polish(b2p, b2m); ctx.wdp(b2p, b2m, 10, 0.06); ctx.push_elite(arch, b2p, b2m);
                        if (b2m.F > bm.F) { bm = b2m; bpi = b2p; } f_p2 = bm.F;
                    }
                }
            } else {
                if (ctx.elap() < 3.68) { Vi cpi = bpi; EvalMetrics cm = bm; ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 3.72, true, 0.65); }
                ctx.polish(bpi, bm); ctx.wdp(bpi, bm, 12, 0.15); ctx.push_elite(arch, bpi, bm); f_p1 = f_p2 = bm.F;
            }

            // Phase 2c: Adaptive Memetic ILS + Common-Edge Ruin (3.72s -> 4.68s)
            const double bsl = (data.N >= 350) ? 0.30 : 0.20;
            bool ils_imp = false;
            while (ctx.elap() < TL - 0.08) {
                Vi wp = bpi; EvalMetrics wm = bm;
                const Vi* alt = nullptr;
                if (r.u(2) == 0 && arch.size() >= 2U) {
                    int cs[8], nc = 0;
                    for (int i = 0; i < int(arch.size()); ++i) if (ctx.edge_dist(bpi, arch[i].pi) >= 0.15) cs[nc++] = i;
                    if (nc > 0) alt = &arch[cs[r.u(u32(nc))]].pi;
                }
                ctx.perturb(wp, wm, r, alt);

                u64 wh = ctx.hash_pi(wp);
                for (const auto& e : arch) if (e.hash == wh) {
                    Vi pos; build_pos(wp, pos, data.N); ctx.kicks(wp, pos, wm, r, 2);
                    wm.F = ctx.calc_F(wm.cost, wm.G_int, wm.E_int); break;
                }

                Vi cbp; EvalMetrics cbm;
                if (wm.cost <= data.B) { cbp = wp; cbm = wm; }
                double rem = TL - ctx.elap(), sl = min(bsl, max(0.04, rem - 0.07)), se = min(TL - 0.05, ctx.elap() + sl);
                if (se > ctx.elap() + 0.01) ctx.run_sa(wp, wm, cbp, cbm, bpi, bm, r, se, true, 0.40);
                if (cbm.F > -1e90 && cbm.cost <= data.B) {
                    bool nb = (cbm.F > bm.F), dist = nb || (cbp != bpi);
                    if (nb) { bm = cbm; bpi = cbp; ils_imp = true; }
                    if (dist && cbm.F >= bm.F - 0.015 && ctx.elap() < TL - 0.02) {
                        ctx.polish(cbp, cbm); ctx.wdp(cbp, cbm, 10, 0.06); ctx.push_elite(arch, cbp, cbm);
                        if (cbm.cost <= data.B && cbm.F > bm.F) { bm = cbm; bpi = cbp; ils_imp = true; }
                    } else ctx.push_elite(arch, cbp, cbm);
                }
            }
            double re = TL - ctx.elap();
            if (ils_imp && re > 0.03) { ctx.polish(bpi, bm); ctx.wdp(bpi, bm, 12, min(0.15, re)); }
            f_ils = bm.F;
            std::fprintf(stderr, "mode=%d arch=%d e2=%d dP2=%+.6f dILS=%+.6f", ABL_MODE, int(arch.size()), e2_trig, f_p2 - f_p1, f_ils - max(f_p1, f_p2));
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

int main(int argc, char** argv) {
    ABL_MODE = (argc > 1) ? std::atoi(argv[1]) : 0;
    ProblemData d = read_input();
    auto ord = solve(d);
    double Q = 0; for (int i = 1; i <= d.N; ++i) Q += d.Q[i];
    double U = Q + 100.0 * (d.N - 1);
    int64_t t = d.L0, c = 0; double G = 0, E = 0;
    for (int k = 0; k < d.N; ++k) {
        int a = ord[k];
        c += d.p_in[a] * t + d.p_out[a] * d.O[a];
        t += d.O[a];
        if (k + 1 < d.N) { G += d.S[a * (d.N + 1) + ord[k + 1]]; E += d.R[a * (d.N + 1) + ord[k + 1]]; }
    }
    double pts = 100.0 * ((Q + G) / U) * std::exp(-double(c) / double(d.B) - 0.002 * E);
    std::printf("%.4f", pts);
    return 0;
}
