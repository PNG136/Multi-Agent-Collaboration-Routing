// Offline Super-Oracle (BKS Reference Engine) for CF 2291A
// Features (no 5s / 60KB / 256MB competition limits):
//   1. Full DAG TC + Enhanced Domain Propagation + Rich 3-Channel SmithDisp Candidates (K_SD=28, K_RC=18, K_RAW=14)
//   2. Wide Global Beam Search (W = 512, br_lim = 24, multi-path extraction) + 60-mode Constructive Pool
//   3. Multi-Seed Long SA (std::thread parallel across seeds, varied temp profiles, all 10 ops + Strategic Oscillation)
//   4. Per-seed DLB Polish + Window DP
//   5. Common-Cut Partition Crossover (128-bit Zobrist XOR + exact set verification + Lagrangian DP segment selection)
//   6. Large-Window Exact DP (K = 14, multi-pass to fixed point) + Full Exhaustive Polish (incl. Eq4 + Cyc3)
//   7. 100% verify_valid check before output
//
// Compile: g++ -O3 -std=c++17 -pthread -Wall -Wextra scripts/oracle/super_oracle.cpp -o scripts/oracle/super_oracle.exe

#include <algorithm>
#include <array>
#include <atomic>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <mutex>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace oracle {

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

struct ProblemData {
    int N = 0;
    i64 L0 = 0;
    i64 B = 0;
    std::vector<double> Q;
    std::vector<i64> O, p_in, p_out;
    std::vector<double> S, R;
    int M = 0;
    std::vector<std::pair<int, int>> edges;
    Vi l, r;
};

static ProblemData read_problem_file(const std::string& path) {
    std::ifstream fin(path);
    if (!fin) {
        std::cerr << "ERROR: cannot open input file " << path << "\n";
        std::exit(2);
    }
    ProblemData d;
    fin >> d.N >> d.L0 >> d.B;
    int st = d.N + 1;
    d.Q.assign(st, 0.0);
    d.O.assign(st, 0);
    d.p_in.assign(st, 0);
    d.p_out.assign(st, 0);
    d.S.assign(size_t(st) * st, 0.0);
    d.R.assign(size_t(st) * st, 0.0);
    d.l.assign(st, 0);
    d.r.assign(st, 0);
    for (int i = 1; i <= d.N; ++i) fin >> d.Q[i] >> d.O[i] >> d.p_in[i] >> d.p_out[i];
    for (int i = 1; i <= d.N; ++i)
        for (int j = 1; j <= d.N; ++j)
            fin >> d.S[size_t(i) * st + j];
    for (int i = 1; i <= d.N; ++i)
        for (int j = 1; j <= d.N; ++j)
            fin >> d.R[size_t(i) * st + j];
    fin >> d.M;
    d.edges.resize(d.M);
    for (int k = 0; k < d.M; ++k) fin >> d.edges[k].first >> d.edges[k].second;
    for (int i = 1; i <= d.N; ++i) fin >> d.l[i] >> d.r[i];
    return d;
}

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
    inline int pick_cand(const Vi& cl) noexcept {
        u32 sz = u32(cl.size());
        if (sz <= 2U || (next_u64() & 1ULL)) return cl[u(sz)];
        double x = dbl();
        u32 idx = min<u32>(sz - 1U, u32(x * x * double(sz)));
        return cl[idx];
    }
private:
    u64 s_[4];
    static inline u64 rotl(u64 x, int k) noexcept { return (x << k) | (x >> (64 - k)); }
};

struct EvalMetrics {
    i64 cost = 0, G_int = 0, E_int = 0;
    double F = -1e100;
};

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
    inline void apply_cyc3(Vi& pi, int a, int b, int c, int dir, const i64* O_, const i64* Pi_) noexcept {
        int u = pi[a], v = pi[b], w = pi[c];
        int x = dir ? v : w, y = dir ? w : u, z = dir ? u : v;
        pi[a] = x; pi[b] = y; pi[c] = z;
        pos[x] = a; pos[y] = b; pos[z] = c;
        i64 dO1 = O_[x] - O_[u], dP1 = Pi_[x] - Pi_[u];
        for (int t = a; t < b; ++t) { pO[t] += dO1; pP[t] += dP1; }
        i64 dO2 = dO1 + (O_[y] - O_[v]), dP2 = dP1 + (Pi_[y] - Pi_[v]);
        for (int t = b; t < c; ++t) { pO[t] += dO2; pP[t] += dP2; }
    }
};

inline double safe_log(double qg) noexcept { return std::log(qg > 1e-12 ? qg : 1e-12); }

inline double wall_now() noexcept {
    static const auto T0 = std::chrono::steady_clock::now();
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - T0).count();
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

inline void sr_diff4(const u32* sr, int st,
                     int a1, int b1, int a2, int b2, int a3, int b3, int a4, int b4,
                     int c1, int d1, int c2, int d2, int c3, int d3, int c4, int d4,
                     i64& dG, i64& dE) noexcept {
    sr_diff3(sr, st, a1, b1, a2, b2, a3, b3, c1, d1, c2, d2, c3, d3, dG, dE);
    u32 x4 = sr[a4 * st + b4], y4 = sr[c4 * st + d4];
    dG += i64(x4 >> 10U) - i64(y4 >> 10U);
    dE += i64(x4 & 1023U) - i64(y4 & 1023U);
}

// Richer offline candidate widths so Super-Oracle avoids Candidate Blindness
static constexpr int K_SD = 28;
static constexpr int K_RC = 18;
static constexpr int K_RAW = 14;

struct Ctx {
    const ProblemData& data;
    const i64 *O_, *Pi_, *Po_;
    int N, st;
    bool has_dag = false;
    double Q_sum = 0.0, U = 0.0, inv_B = 1.0, avg_w = 0.0;

    std::vector<u32> SR;
    std::vector<Vi> adj, desc_list, valid_out, cand_out, cand_in;
    Vi base_in, topo, L, Rb, mov, match_next, sidx;
    std::vector<i64> SO, SP;
    std::vector<Bs> anc, desc;
    std::vector<double> sratio, srank, sr_s;
    i64 C_lb = 0;
    double rho_B = 0.0, g_init_ref = 1.0, G_ap = 0.0;

    explicit Ctx(const ProblemData& d)
        : data(d), O_(d.O.data()), Pi_(d.p_in.data()), Po_(d.p_out.data()),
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
    inline double alpha_cost() const noexcept { double t = clamp((rho_B - 0.50) / 0.45, 0.0, 1.0); return 0.25 + 1.75 * t * t; }
    inline double beta_disp() const noexcept { double t = clamp((rho_B - 0.65) / 0.33, 0.0, 1.0); return 0.05 + 0.23 * t * t; }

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

        // Full Enhanced Domain Propagation (generous 250ms cap offline)
        std::vector<Bs> pAnc = anc, pDesc = desc;
        if (N >= 4 && (has_dag || avg_w < 0.70 * double(N))) {
            double dl = wall_now() + 0.25;
            Vi ord(N), rcnt(N + 2, 0);
            for (int i = 0; i < N; ++i) ord[i] = i + 1;
            for (int it = 0; it < 12 && wall_now() < dl; ++it) {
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
                for (int a = 1; a <= N && wall_now() < dl; ++a) {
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
        auto merge_3ch = [](std::vector<Pdi>& sdb, std::vector<Pdi>& rcb, std::vector<Pdi>& rawb, Vi& dst, Vi& mk, int ts) {
            auto tk = [](std::vector<Pdi>& b, int lim) {
                size_t k = min<size_t>(b.size(), size_t(lim));
                if (b.size() > k) { std::partial_sort(b.begin(), b.begin() + ptrdiff_t(k), b.end()); b.resize(k); }
                else sort(b.begin(), b.end());
            };
            tk(sdb, K_SD); tk(rcb, K_RC); tk(rawb, K_RAW);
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
        __int128 c = 0;
        i64 t = data.L0;
        for (int k = 1; k <= N; ++k) {
            int a = pi[k];
            c += static_cast<__int128>(Pi_[a]) * t + static_cast<__int128>(Po_[a]) * O_[a];
            t += O_[a];
        }
        return c <= static_cast<__int128>(data.B);
    }

    // ==================== Constructive Seeds (60 modes) ====================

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
        else if (mode >= 11 && mode < 24) { w_g = 0.25 * r.dbl(); w_u = 0.20 * r.dbl(); nz = 0.015 * double(mode - 10); }
        else if (mode >= 24 && mode < 40) { w_sm = 0.2 + 2.0 * r.dbl(); hgb = 0.4 + 1.2 * r.dbl(); hgc = 0.5 + r.dbl(); nz = 0.06 * r.dbl(); }
        else if (mode >= 40) { w_sm = r.dbl() * 1.4; w_g = r.dbl() * 2.0; w_u = r.dbl() * 0.8; nz = 0.12 * r.dbl(); }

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
                else if ((mode >= 8 && mode <= 10) || (mode >= 24 && mode < 40)) {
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

    // ==================== Wide Global Beam Search (W = 512, multi-path extraction) ====================

    struct EliteSol {
        Vi pi;
        EvalMetrics m;
        int iv = 0;
    };

    struct BeamResult {
        std::vector<EliteSol> valids;
        std::vector<EliteSol> nears;
        double elapsed_sec = 0.0;
    };

    BeamResult run_wide_beam(int W) const {
        BeamResult out;
        double t0 = wall_now();
        if (N <= 1 || mov.empty()) return out;

        const int br_lim = 24;
        const int nwords = (N + 64) / 64;
        const i64 B = data.B;
        const u32* sr = SR.data();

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
        cands.reserve(size_t(W) * size_t(br_lim + 12));
        i64 remO[502], remP[502];
        int pbuf[96];
        std::array<int, 502> pmk; pmk.fill(0);
        int pts = 0;

        // Open-addressing hash table sized >= 8*W (power of 2)
        u32 ht_sz = 4096;
        while (ht_sz < u32(W) * 8U) ht_sz <<= 1U;
        u32 ht_mask = ht_sz - 1U;
        std::vector<u64> htk(ht_sz, 0ULL);
        Vi htt(ht_sz, 0);
        int hts = 0;

        bool completed = true;
        for (int k = 1; k <= N; ++k) {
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
                if (stt.last > 0) for (int v : cand_out[stt.last]) { if (np >= br_lim) break; add_u(v); }
                for (int s = 1, a = 0; s <= N && a < 6 && np < br_lim + 8; ++s) { int p0 = np; add_u(s_ord[s]); if (np > p0) ++a; }
                for (int i = 0, a = 0; i < N && a < 4 && np < br_lim + 12; ++i) { int p0 = np; add_u(edf_ord[i]); if (np > p0) ++a; }
                if (np == 0) {
                    for (int w = 0; w < nwords && np < 24; ++w) {
                        u64 rw = stt.rd[w];
                        while (rw && np < 24) {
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

            int keep = min<int>(int(cands.size()), W * 3);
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
            int dcap = max(4, W / 24);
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
            for (const auto& c : cands) { if (int(nb.size()) >= W) break; push_c(c, true); }
            if (int(nb.size()) < W) for (const auto& c : cands) { if (int(nb.size()) >= W) break; push_c(c, false); }
            cb.swap(nb);
        }

        if (completed) {
            const int max_iv = max(6, N / 15);
            const i64 max_ov = B + B / 10;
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
                    out.valids.push_back({std::move(pi), em, 0});
                } else if (vi <= max_iv && em.cost <= max_ov) {
                    out.nears.push_back({std::move(pi), em, vi});
                }
            }
            sort(out.valids.begin(), out.valids.end(), [](const EliteSol& a, const EliteSol& b) { return a.m.F > b.m.F; });
            sort(out.nears.begin(), out.nears.end(), [](const EliteSol& a, const EliteSol& b) { return a.m.F > b.m.F; });
        }
        out.elapsed_sec = wall_now() - t0;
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

        double cp = cpen(cv, m.cost), T = 1.5, inv_T = 1.0 / T, t0 = wall_now();
        for (u64 s = 0; cv > 0 || m.cost > data.B; ++s) {
            if ((s & 1023ULL) == 0ULL) {
                double el = wall_now() - t0;
                if (el >= bud) break;
                T = 1.5 * std::pow(0.002 / 1.5, min(1.0, el / max(0.02, bud)));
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
        return (iv_viol(pi) == 0 && m.cost <= data.B && verify_valid(pi));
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

    inline i64 cyc3_dC(const StateAux& aux, const Vi& pi, int a, int b, int c, int dir) const noexcept {
        int u = pi[a], v = pi[b], w = pi[c];
        int x = dir ? v : w, y = dir ? w : u, z = dir ? u : v;
        i64 O1 = aux.pO[b - 1] - aux.pO[a], P1 = aux.pP[b - 1] - aux.pP[a];
        i64 O2 = aux.pO[c - 1] - aux.pO[b], P2 = aux.pP[c - 1] - aux.pP[b];
        return (O_[x] - O_[u]) * P1 - O1 * (Pi_[x] - Pi_[u])
             + O2 * (Pi_[z] - Pi_[w]) - (O_[z] - O_[w]) * P2
             + (O_[x] * Pi_[y] + O_[x] * Pi_[z] + O_[y] * Pi_[z])
             - (O_[u] * Pi_[v] + O_[u] * Pi_[w] + O_[v] * Pi_[w]);
    }
    inline void cyc3_dGE(const Vi& pi, int a, int b, int c, int dir, i64& dG, i64& dE) const noexcept {
        int u = pi[a], v = pi[b], w = pi[c];
        int x = dir ? v : w, y = dir ? w : u, z = dir ? u : v;
        i64 g1 = 0, e1 = 0, g2 = 0, e2 = 0;
        sr_diff3(SR.data(), st, pi[a - 1], x, x, pi[a + 1], pi[b - 1], y,
                 pi[a - 1], u, u, pi[a + 1], pi[b - 1], v, g1, e1);
        sr_diff3(SR.data(), st, y, pi[b + 1], pi[c - 1], z, z, pi[c + 1],
                 v, pi[b + 1], pi[c - 1], w, w, pi[c + 1], g2, e2);
        dG = g1 + g2; dE = e1 + e2;
    }
    inline bool feas_cyc3(const Vi& pi, int a, int b, int c, int dir) const noexcept {
        int u = pi[a], v = pi[b], w = pi[c];
        int x = dir ? v : w, y = dir ? w : u, z = dir ? u : v;
        if (a < L[x] || a > Rb[x] || b < L[y] || b > Rb[y] || c < L[z] || c > Rb[z]) return false;
        if (!has_dag) return true;
        const auto &ax = anc[x], &ay = anc[y], &dy = desc[y], &dz = desc[z];
        if (ax.test(y) || ax.test(z) || ay.test(z)) return false;
        for (int t = a + 1; t < b; ++t) { int m = pi[t]; if (ax.test(m) || dy.test(m) || dz.test(m)) return false; }
        for (int t = b + 1; t < c; ++t) { int m = pi[t]; if (ax.test(m) || ay.test(m) || dz.test(m)) return false; }
        return true;
    }

    inline void find_chain(const Vi& pi, int sp, double tw, double iqg, int ml, int& oa, int& oL) const noexcept {
        int lp = sp, rp = sp;
        while (lp > 1 && (rp - lp + 1) < ml && ew(pi[lp - 1], pi[lp], iqg) > tw) --lp;
        while (rp < N && (rp - lp + 1) < ml && ew(pi[rp], pi[rp + 1], iqg) > tw) ++rp;
        oa = lp; oL = rp - lp + 1;
    }

    bool repair_cost(Vi& pi, StateAux& aux, EvalMetrics& cur, Rng& r, double sec) const {
        if (cur.cost <= data.B) return true;
        double te = wall_now() + sec;
        int nm = int(mov.size());
        if (nm == 0) return false;
        for (int s = 0; s < 16384 && cur.cost > data.B; ++s) {
            if ((s & 255) == 0 && wall_now() >= te) break;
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
        if (!negs.empty()) { size_t mid = negs.size() / 2; std::nth_element(negs.begin(), negs.begin() + ptrdiff_t(mid), negs.end()); dmed = negs[mid]; }
        double qg = max(10.0, Q_sum + double(cur.G_int) * 1e-3);
        double eff_dmed = max(dmed, max(10.0 / qg, 0.0003));
        double T0 = Ts * eff_dmed, T1 = max(1e-8, T1_rat * eff_dmed);
        if (T1 >= T0 * 0.5) T1 = T0 * 0.05;
        return {T0, T1};
    }

    // ==================== Thread-Safe 10-Op Long SA ====================

    u64 run_sa(Vi& pi, EvalMetrics& cur, Vi& bpi, EvalMetrics& bm, const Vi& fb_pi, const EvalMetrics& fb_m,
               Rng& r, double dur_sec, bool en_osc, double Ts, double T1_rat, double osc_mult = 1.0) const {
        if (N <= 1 || mov.empty() || dur_sec <= 0.005) return 0;
        double s0 = wall_now(), end_s = s0 + dur_sec;

        StateAux aux; aux.init(pi, O_, Pi_, N);
        i64 B = data.B;
        bool uo = en_osc && (rho_B >= 0.65 || cur.cost > (B * 88) / 100);
        double eps0 = uo ? (osc_mult * ((rho_B > 0.92) ? 0.045 : 0.028)) : 0.0;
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

        static constexpr int NOPS = 10;
        const double fl[NOPS] = {0.03, 0.16, 0.15, 0.05, 0.04, 0.06, 0.06, 0.04, 0.03, 0.03};
        const double mx[NOPS] = {0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12, 0.18, 0.16};
        double ow[NOPS] = {0.06, 0.23, 0.20, 0.08, 0.05, 0.11, 0.10, 0.06, 0.06, 0.05};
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
                double ns = wall_now();
                if (ns >= end_s) break;
                double pr = min(1.0, (ns - s0) / dur_sec);
                T = T0 * std::pow(trat, pr); inv_T = 1.0 / T; cut = -12.0 * T;
                if ((it & 8191ULL) == 0ULL) tw = refresh_weak(pi, iqg, wpos, nw);

                if (uo) {
                    if (wa > 0) {
                        double fr = double(wf) / double(wa);
                        if (fr < 0.50) lam_B = min(500.0, lam_B * 1.25);
                        else if (fr > 0.85 && rho_B > 0.70 && pr < 0.90) lam_B = max(1.0, lam_B * 0.85);
                    } else if (cur.cost > B) lam_B = min(500.0, lam_B * 1.25);
                    wa = wf = 0;
                    if (pr < 0.90) { eps = eps0 * (1.0 - pr / 0.90); ccap = B + i64(double(B) * eps); mu_B = 0.5 * T; }
                    else {
                        eps = 0.0; ccap = B; mu_B = 0.0;
                        if (!tight) {
                            tight = true;
                            if (cur.cost > B) {
                                if (!repair_cost(pi, aux, cur, r, 0.03)) {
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

            int mt = 0, mi = 0, mj = 0, mk = 0, ml = 0;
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
            auto po = [&](int u) noexcept { const auto& c = cand_out[u]; return c.empty() ? -1 : aux.pos[r.pick_cand(c)]; };
            auto pin = [&](int u) noexcept { const auto& c = cand_in[u]; return c.empty() ? -1 : aux.pos[r.pick_cand(c)]; };

            if (oid == 0) {
                int k = r.rng(1, N - 1); mt = 1; mi = k - 1; mj = k; mk = k + 1;
            } else if (oid == 1) {
                int u = r.rng(1, N); bool uf = (L[u] == Rb[u]), od = (r.u(2) == 0);
                const auto& cl = od ? cand_out[u] : cand_in[u];
                if (!cl.empty()) {
                    int v = r.pick_cand(cl), a = aux.pos[u], p = aux.pos[v]; u32 sub = r.u(100);
                    if (!uf) {
                        if (sub < 55) {
                            int b = od ? ((a < p) ? (p - 1) : p) : ((a < p) ? p : (p + 1));
                            set_ins(a, b);
                        } else if (sub < 80 && N >= 4) {
                            int Lb = r.rng(2, min(5, N - 1)), bs = od ? (a - Lb + 1) : a, be = bs + Lb - 1;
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
                if (it & 1ULL) { lo = max(lo, a - 28); hi = min(hi, a + 28); }
                if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_ins(a, b); }
            } else if (oid == 4 && N >= 3) {
                int Lb = r.rng(2, min(6, N - 1)), a = r.rng(1, N - Lb + 1), lo = 1, hi = N - Lb + 1;
                for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = max(lo, L[w] - i); hi = min(hi, Rb[w] - i); }
                if (it & 1ULL) { lo = max(lo, a - 40); hi = min(hi, a + 40); }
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
                        int lo = max(1, a - 64), hi = min(N - Lb + 1, a + 64);
                        if (lo < hi) { b = r.rng(lo, hi - 1); if (b >= a) ++b; }
                    }
                    set_or(a, Lb, b);
                }
            } else if (oid == 6 && N >= 3) {
                if (r.u(100) < 60 || N < 5) {
                    int ms = min(10, N), L1 = r.rng(1, min(5, ms - 1)), mn2 = (L1 == 1) ? 2 : 1, mx2 = min(5, ms - L1);
                    if (mn2 <= mx2) { int L2 = r.rng(mn2, mx2), a = r.rng(1, N - L1 - L2 + 1); mt = 1; mi = a - 1; mj = a + L1 - 1; mk = a + L1 + L2 - 1; }
                } else {
                    int k = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 1);
                    int l1 = k, r2 = k + 1, cap2 = min(max_ch, 80), half = max(2, cap2 / 2);
                    while (l1 > 1 && (k - l1 + 1) < half && ew(pi[l1 - 1], pi[l1], iqg) > tw) --l1;
                    while (r2 < N && (r2 - k) < half && ew(pi[r2], pi[r2 + 1], iqg) > tw) ++r2;
                    int L1 = k - l1 + 1, L2 = r2 - k;
                    if (L1 + L2 >= 3 && L1 + L2 <= cap2) { mt = 1; mi = l1 - 1; mj = k; mk = r2; }
                }
            } else if (oid == 7 && N >= 3) {
                int u = mov[r.u(u32(nm))], a = aux.pos[u], lo = L[u], hi = Rb[u];
                if (lo < hi) {
                    if (r.u(100) < 65) { int wl = max(lo, a - 40), wh = min(hi, a + 40); if (wl < wh) { lo = wl; hi = wh; } }
                    int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                    set_swp(a, b);
                }
            } else if (oid == 8 && N >= 6) {
                int len = r.rng(2, min(6, N / 3));
                int a0 = (nw > 0 && r.u(2) == 0) ? clamp(wpos[r.u(u32(nw))] + 1, 1, N - len + 1) : r.rng(1, N - len + 1);
                u32 m4 = r.u(4);
                int b0 = (m4 < 2 && a0 > 1) ? po(pi[a0 - 1]) : (m4 == 2 && a0 + len <= N) ? (pin(pi[a0 + len]) - len + 1) : -1;
                if (b0 < 1 || b0 + len - 1 > N) { int lo = max(1, a0 - 48), hi = min(N - len + 1, a0 + 48); if (lo <= hi) b0 = r.rng(lo, hi); }
                if (b0 >= 1 && b0 + len - 1 <= N) { int a = min(a0, b0), b = max(a0, b0); if (a + len < b) { mt = 3; mi = a; mj = b; mk = len; } }
            } else if (oid == 9 && N >= 6) {
                int p1 = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : aux.pos[mov[r.u(u32(nm))]];
                int p2 = (p1 > 1) ? po(pi[p1 - 1]) : -1;
                if (p2 < 1 && p1 < N) p2 = pin(pi[p1 + 1]);
                int p3 = (p2 > 1 && p2 != p1) ? po(pi[p2 - 1]) : -1;
                if (p3 < 1 && p2 >= 1 && p2 < N && p2 != p1) p3 = pin(pi[p2 + 1]);
                if (p2 < 1 || p2 == p1) p2 = clamp(p1 + r.rng(-40, 40), 1, N);
                if (p3 < 1 || p3 == p1 || p3 == p2) p3 = clamp(p2 + r.rng(-40, 40), 1, N);
                int a = p1, b = p2, c = p3;
                if (a > b) swap(a, b);
                if (b > c) swap(b, c);
                if (a > b) swap(a, b);
                if (a >= 1 && c <= N && a + 1 < b && b + 1 < c) {
                    int dir = (a == p1) ? (c == p2 ? 0 : 1) : (b == p1) ? (a == p2 ? 0 : 1) : (b == p2 ? 0 : 1);
                    int u = pi[a], v = pi[b], w = pi[c], x = dir ? v : w, y = dir ? w : u, z = dir ? u : v;
                    if (a >= L[x] && a <= Rb[x] && b >= L[y] && b <= Rb[y] && c >= L[z] && c <= Rb[z]) { mt = 4; mi = a; mj = b; mk = c; ml = dir; }
                }
            }

            if (mt == 0) continue;

            i64 dC = (mt == 1) ? rot_dC(aux, mi, mj, mk)
                   : (mt == 2) ? swp_dC(aux, pi, mi, mj)
                   : (mt == 3) ? eq4_dC(aux, mi, mj, mk)
                               : cyc3_dC(aux, pi, mi, mj, mk, ml);
            i64 nc = cur.cost + dC;
            if (nc > ccap) continue;
            i64 dG = 0, dE = 0;
            if (mt == 1) rot_dGE(pi, mi, mj, mk, dG, dE);
            else if (mt == 2) swp_dGE(pi, mi, mj, dG, dE);
            else if (mt == 3) eq4_dGE(pi, mi, mj, mk, dG, dE);
            else cyc3_dGE(pi, mi, mj, mk, ml, dG, dE);

            double dG_d = double(dG) * 1e-3, np = cpen(nc);
            if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) continue;

            i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
            double nr = calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
            if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;

            bool ok = (mt == 1) ? feas_rot(pi, mi, mj, mk)
                    : (mt == 2) ? feas_swp(pi, mi, mj)
                    : (mt == 3) ? feas_eq4(pi, mi, mj, mk)
                                : feas_cyc3(pi, mi, mj, mk, ml);
            if (!ok) continue;

            if (mt == 1) aux.apply_rot(pi, mi, mj, mk, O_, Pi_);
            else if (mt == 2) aux.apply_swp(pi, mi, mj, O_, Pi_);
            else if (mt == 3) aux.apply_eq4(pi, mi, mj, mk, O_, Pi_);
            else aux.apply_cyc3(pi, mi, mj, mk, ml, O_, Pi_);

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
        return it;
    }

    // ==================== Full Exhaustive DLB Polish (all ops + Eq4) ====================

    void polish(Vi& bpi, EvalMetrics& bm, double max_sec = 4.0) const {
        if (N <= 1 || mov.empty()) return;
        double tend = wall_now() + max_sec;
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
        auto t_eq4 = [&](int a0, int b0, int len) noexcept -> bool {
            int a = min(a0, b0), b = max(a0, b0);
            if (a < 1 || b + len - 1 > N || a + len >= b) return false;
            i64 dC = eq4_dC(aux, a, b, len);
            if (cur.cost + dC > B) return false;
            i64 dG = 0, dE = 0; eq4_dGE(pi, a, b, len, dG, dE);
            double nF = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
            if (nF <= cur.F + 1e-13 || !feas_eq4(pi, a, b, len)) return false;
            aux.apply_eq4(pi, a, b, len, O_, Pi_);
            cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nF;
            imp = true; touch(a, b + len - 1);
            return true;
        };

        int max_ch = max(2, min(N / 2, N - 1));
        while (imp && wall_now() < tend) {
            imp = false;
            for (int i = 1; i <= N; ++i) act[i] = uint8_t(dlb[i] == 0);
            dlb.fill(1);

            for (int k = 1; k < N; ++k) if (act[pi[k]] || act[pi[k + 1]]) t_rot(k - 1, k, k + 1);

            for (int u = 1; u <= N && wall_now() < tend; ++u) {
                if (!act[u]) continue;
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

            if (N >= 3) {
                for (int i = 1; i <= N - 2 && wall_now() < tend; ++i) {
                    if (!act[pi[i]] && !act[pi[i + 1]]) continue;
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
                for (int j = 1; j < N && wall_now() < tend; ++j) {
                    if (!act[pi[j]] && !act[pi[j + 1]]) continue;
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

            for (int Lb = 2; Lb <= min(5, N - 1) && wall_now() < tend; ++Lb) {
                for (int a = 1; a <= N - Lb + 1; ++a) {
                    if (!act[pi[a]] && !act[pi[a + Lb - 1]]) continue;
                    bool dn = false;
                    for (int v : cand_out[pi[a + Lb - 1]]) { int p = aux.pos[v]; if (p >= a && p <= a + Lb - 1) continue; if (t_or(a, Lb, (a + Lb - 1 < p) ? (p - Lb) : p)) { dn = true; break; } }
                    if (dn) continue;
                    for (int v : cand_in[pi[a]]) { int p = aux.pos[v]; if (p >= a && p <= a + Lb - 1) continue; if (t_or(a, Lb, (a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1))) break; }
                }
            }

            if (N >= 6) {
                // Candidate-guided Eq4 polish (len = 2..4)
                for (int len = 2; len <= min(4, N / 3) && wall_now() < tend; ++len) {
                    for (int a = 2; a <= N - len; ++a) {
                        if (!act[pi[a - 1]] && !act[pi[a]]) continue;
                        bool dn = false;
                        for (int v : cand_out[pi[a - 1]]) {
                            int b = aux.pos[v];
                            if (b >= 1 && b + len - 1 <= N && (b > a + len || a > b + len)) {
                                if (t_eq4(a, b, len)) { dn = true; break; }
                            }
                        }
                        if (dn) continue;
                    }
                }
            }

            if (N >= 4) {
                double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);
                int nw_d = 0; double tw = refresh_weak(pi, iqg, nullptr, nw_d);
                for (int a = 1; a <= N && wall_now() < tend;) {
                    int r = a;
                    while (r < N && (r - a + 1) < max_ch && ew(pi[r], pi[r + 1], iqg) > tw) ++r;
                    int Lb = r - a + 1;
                    if (Lb >= 2 && Lb < N && (act[pi[a]] || act[pi[r]])) {
                        bool sh = false;
                        for (int v : cand_out[pi[r]]) { int p = aux.pos[v]; if (p >= a && p <= r) continue; int b = (r < p) ? (p - Lb) : p; if (t_or(a, Lb, b)) { sh = true; break; } }
                        if (!sh && Lb >= 4) for (int b = max(1, a - 60); b <= min(N - Lb + 1, a + 60); ++b) if (b != a && t_or(a, Lb, b)) break;
                    }
                    a = r + 1;
                }
                for (int p = 1; p <= N - 2 && wall_now() < tend; ++p) {
                    for (int L1 = 1; L1 <= 4 && p + L1 < N; ++L1) {
                        if (!act[pi[p]] && !act[pi[p + L1]]) continue;
                        for (int L2 = 1; L2 <= 4; ++L2) {
                            if (L1 + L2 >= 3 && p + L1 + L2 - 1 <= N) t_rot(p - 1, p + L1 - 1, p + L1 + L2 - 1);
                        }
                    }
                }
            }

            for (int a = 1; a < N && wall_now() < tend; ++a) {
                if (!act[pi[a]]) continue;
                for (int b = a + 2, bmax = min({N, a + 80, Rb[pi[a]]}); b <= bmax; ++b) if (t_swp(a, b)) break;
            }

            cur = eval_ex(pi);
            if (cur.cost <= B && cur.F > bm.F) { bm = cur; bpi = pi; }
        }
    }

    // ==================== Large-Window Exact DP (K <= 15, Multi-pass to convergence) ====================

    int wdp(Vi& bpi, EvalMetrics& bm, int req_K, int max_passes = 3, double max_sec = 8.0) const {
        double sw_end = wall_now() + max_sec;
        int K = min(N, min(15, req_K));
        if (K < 2 || mov.empty()) return 0;
        int step = (N <= K) ? 1 : max(2, K / 3);

        Vi pi = bpi;
        EvalMetrics cur = eval_ex(pi);
        if (cur.cost > data.B) return 0;

        std::vector<i64> pT(N + 2, 0), mT(size_t(1) << K, 0);
        auto rebT = [&]() { i64 t = data.L0; for (int k = 1; k <= N; ++k) { pT[k] = t; t += O_[pi[k]]; } };
        rebT();

        int full = (1 << K) - 1;
        std::vector<double> dp(size_t(1 << K) * K, -1e100);
        std::vector<int8_t> par(size_t(1 << K) * K, -1);
        Vi pc(1 << K, 0);
        for (int m = 1; m <= full; ++m) pc[m] = pc[m >> 1] + (m & 1);
        const u32* sr = SR.data();
        const int last_p = N - K + 1;
        int total_imps = 0;

        for (int pass = 0; pass < max_passes && wall_now() < sw_end; ++pass) {
            bool any_imp = false;
            for (int p = 1; p <= last_p; ) {
                if (wall_now() >= sw_end) break;
                int nd[16], am[16] = {0}; bool af = true;
                for (int i = 0; i < K; ++i) { nd[i] = pi[p + i]; if (L[nd[i]] < Rb[nd[i]]) af = false; }
                if (!af) {
                    if (has_dag) for (int i = 0; i < K; ++i) for (int j = 0; j < K; ++j) if (i != j && anc[nd[i]].test(nd[j])) am[i] |= (1 << j);
                    i64 Tp = pT[p], cwc = 0, tt = Tp;
                    for (int i = 0; i < K; ++i) { int u = nd[i]; cwc += Pi_[u] * tt + Po_[u] * O_[u]; tt += O_[u]; }
                    i64 mwc = cwc + (data.B - cur.cost);
                    int pnd = pi[p - 1], nnd = pi[p + K];
                    double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);
                    double we[16][16], wp[16], wn[16];
                    for (int i = 0; i < K; ++i) {
                        wp[i] = pnd ? ew(pnd, nd[i], iqg) : 0.0;
                        wn[i] = nnd ? ew(nd[i], nnd, iqg) : 0.0;
                        for (int j = 0; j < K; ++j) we[i][j] = (i == j) ? 0.0 : ew(nd[i], nd[j], iqg);
                    }
                    mT[0] = Tp;
                    for (int m = 1; m <= full; ++m) { int b = __builtin_ctz(unsigned(m)); mT[m] = mT[m ^ (1 << b)] + O_[nd[b]]; }

                    auto solve_l = [&](double mult, int ord[16], i64& nwc) -> bool {
                        if (wall_now() >= sw_end) return false;
                        double lam = mult * inv_B;
                        fill(dp.begin(), dp.end(), -1e100);
                        for (int i = 0; i < K; ++i) {
                            int u = nd[i];
                            if (am[i] == 0 && L[u] <= p && p <= Rb[u]) {
                                dp[size_t(1 << i) * K + i] = wp[i] - double(Pi_[u] * Tp + Po_[u] * O_[u]) * lam;
                                par[size_t(1 << i) * K + i] = -1;
                            }
                        }
                        for (int m = 1; m < full; ++m) {
                            size_t bm_ = size_t(m) * K;
                            bool rch = false;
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
                                if (bl >= 0) {
                                    size_t idx = size_t(m | (1 << nx)) * K + nx;
                                    if (bv > dp[idx]) { dp[idx] = bv; par[idx] = bl; }
                                }
                            }
                        }
                        double be = -1e100; int bl = -1;
                        for (int l = 0; l < K; ++l) if (dp[size_t(full) * K + l] > -1e90 && dp[size_t(full) * K + l] + wn[l] > be) { be = dp[size_t(full) * K + l] + wn[l]; bl = l; }
                        if (bl < 0) return false;
                        for (int i = K - 1, cm = full, cl = bl; i >= 0; --i) { ord[i] = nd[cl]; int pl = par[size_t(cm) * K + cl]; cm ^= (1 << cl); cl = pl; }
                        nwc = 0; i64 t2 = Tp;
                        for (int i = 0; i < K; ++i) { nwc += Pi_[ord[i]] * t2 + Po_[ord[i]] * O_[ord[i]]; t2 += O_[ord[i]]; }
                        return true;
                    };

                    auto ev_o = [&](const int ord[16], i64 nwc, i64& nc, i64& nG, i64& nE) noexcept {
                        i64 og = 0, oe = 0, ng = 0, ne = 0;
                        auto ae = [&](int u, int v, i64& g, i64& e) noexcept { u32 pk = sr[u * st + v]; g += i64(pk >> 10U); e += i64(pk & 1023U); };
                        ae(pnd, nd[0], og, oe); ae(pnd, ord[0], ng, ne);
                        for (int i = 0; i + 1 < K; ++i) { ae(nd[i], nd[i + 1], og, oe); ae(ord[i], ord[i + 1], ng, ne); }
                        ae(nd[K - 1], nnd, og, oe); ae(ord[K - 1], nnd, ng, ne);
                        nc = cur.cost + (nwc - cwc); nG = cur.G_int + (ng - og); nE = cur.E_int + (ne - oe);
                        return calc_F(nc, nG, nE);
                    };

                    auto cmt = [&](const int ord[16], i64 nwc) {
                        i64 nc = 0, nG = 0, nE = 0;
                        double nF = ev_o(ord, nwc, nc, nG, nE);
                        if (nc <= data.B && nF > cur.F + 1e-12) {
                            for (int i = 0; i < K; ++i) pi[p + i] = ord[i];
                            cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nF;
                            rebT(); any_imp = true; ++total_imps;
                        }
                    };

                    int ord[16], bord[16]; i64 nwc = 0, bnwc = 0;
                    if (solve_l(1.0, ord, nwc)) {
                        if (nwc <= mwc) cmt(ord, nwc);
                        else {
                            double lo = 1.0, hi = 2.0, bf = -1e100; bool fd = false;
                            while (hi <= 1024.0 && wall_now() < sw_end) {
                                if (!solve_l(hi, ord, nwc)) break;
                                if (nwc <= mwc) {
                                    i64 c1 = 0, g1 = 0, e1 = 0; bf = ev_o(ord, nwc, c1, g1, e1); bnwc = nwc;
                                    for (int i = 0; i < K; ++i) bord[i] = ord[i];
                                    fd = true; break;
                                }
                                lo = hi; hi *= 3.0;
                            }
                            if (fd) {
                                for (int bi = 0; bi < 5 && wall_now() < sw_end; ++bi) {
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
        if (ex.cost <= data.B && ex.F > bm.F && verify_valid(pi)) { bm = ex; bpi = pi; }
        return total_imps;
    }

    // ==================== Common-Cut Partition Crossover (128-bit Zobrist XOR + DP) ====================

    struct XoverRes {
        bool improved = false;
        int num_cuts = 0;
        int diff_segs = 0;
        Vi child;
        EvalMetrics m;
    };

    XoverRes common_cut_crossover(const Vi& A, const EvalMetrics& mA,
                                  const Vi& B, const EvalMetrics& mB,
                                  const u64* zh1, const u64* zh2) const {
        XoverRes res;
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
                // Exact prefix set verification to guarantee 0% hash-collision risk
                ++ts;
                int prev = cuts.back();
                bool exact = true;
                for (int t = prev + 1; t <= k; ++t) mark[A[t]] = ts;
                for (int t = prev + 1; t <= k; ++t) if (mark[B[t]] != ts) { exact = false; break; }
                if (exact) cuts.push_back(k);
            }
        }
        int nseg = int(cuts.size()) - 1;
        res.num_cuts = nseg - 1;
        if (nseg < 2) return res;

        // Precompute segment stats (identical incoming T at every cut!)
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
        res.diff_segs = diff_s;
        if (diff_s < 2) return res;

        double best_parent_F = max(mA.F, mB.F);
        double iqg = 1.0 / max(10.0, Q_sum + double(max(mA.G_int, mB.G_int)) * 1e-3);
        const double lams[] = {1.0, 1.05, 1.15, 1.35, 1.7, 2.3, 3.5, 6.0, 12.0, 30.0, 100.0, 400.0};

        std::vector<std::array<double, 2>> dp(nseg);
        std::vector<std::array<int, 2>> par(nseg);
        Vi choice(nseg), cand(N + 2, 0);

        for (double lam : lams) {
            double linvB = lam * inv_B;
            for (int p = 0; p < 2; ++p) {
                dp[0][p] = double(segG[0][p]) * 1e-3 * iqg - double(segE[0][p]) * 2e-6 - double(segC[0][p]) * linvB;
                par[0][p] = -1;
            }
            for (int s = 1; s < nseg; ++s) {
                for (int p = 0; p < 2; ++p) {
                    double sw = double(segG[s][p]) * 1e-3 * iqg - double(segE[s][p]) * 2e-6 - double(segC[s][p]) * linvB;
                    double best_v = -1e100; int best_q = 0;
                    for (int q = 0; q < 2; ++q) {
                        double seam = ew(lst[s - 1][q], fst[s][p], iqg);
                        double v = dp[s - 1][q] + seam + sw;
                        if (v > best_v) { best_v = v; best_q = q; }
                    }
                    dp[s][p] = best_v;
                    par[s][p] = best_q;
                }
            }
            int cur_p = (dp[nseg - 1][1] > dp[nseg - 1][0]) ? 1 : 0;
            for (int s = nseg - 1; s >= 0; --s) { choice[s] = cur_p; cur_p = par[s][cur_p]; }
            for (int s = 0; s < nseg; ++s) {
                const Vi& P = (choice[s] == 0) ? A : B;
                for (int t = cuts[s] + 1; t <= cuts[s + 1]; ++t) cand[t] = P[t];
            }
            EvalMetrics em = eval_ex(cand);
            if (em.cost <= data.B && em.F > max(best_parent_F, res.m.F) + 1e-12 && verify_valid(cand)) {
                res.improved = true;
                res.child = cand;
                res.m = em;
            }
        }
        return res;
    }

    // Mild valid kick to diversify starts when fewer distinct valid starts exist
    void diversify_kick(Vi& pi, EvalMetrics& cur, Rng& r, int num_kicks) const {
        if (N < 4 || mov.empty()) return;
        StateAux aux; aux.init(pi, O_, Pi_, N);
        int nm = int(mov.size());
        int applied = 0;
        for (int tr = 0; tr < num_kicks * 40 && applied < num_kicks; ++tr) {
            int u = mov[r.u(u32(nm))], a = aux.pos[u];
            int lo = max(L[u], a - 18), hi = min(Rb[u], a + 18);
            if (lo >= hi) continue;
            int b = r.rng(lo, hi - 1); if (b >= a) ++b;
            int mi = (a < b) ? (a - 1) : (b - 1);
            int mj = (a < b) ? a : (a - 1);
            int mk = (a < b) ? b : a;
            i64 dC = rot_dC(aux, mi, mj, mk);
            if (cur.cost + dC <= data.B && feas_rot(pi, mi, mj, mk)) {
                i64 dG = 0, dE = 0; rot_dGE(pi, mi, mj, mk, dG, dE);
                aux.apply_rot(pi, mi, mj, mk, O_, Pi_);
                cur.cost += dC; cur.G_int += dG; cur.E_int += dE;
                ++applied;
            }
        }
        cur = eval_ex(pi);
    }
};

} // namespace oracle

int main(int argc, char** argv) {
    using namespace oracle;
    std::string in_path, out_path, json_path;
    int num_seeds = 8;
    double sa_sec = 30.0;
    int num_threads = max(1, int(std::thread::hardware_concurrency()) - 1);
    int beam_W = 512;
    int wdp_K = 14;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--input" && i + 1 < argc) in_path = argv[++i];
        else if (a == "--output" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--json" && i + 1 < argc) json_path = argv[++i];
        else if (a == "--seeds" && i + 1 < argc) num_seeds = std::stoi(argv[++i]);
        else if (a == "--sec" && i + 1 < argc) sa_sec = std::stod(argv[++i]);
        else if (a == "--threads" && i + 1 < argc) num_threads = max(1, std::stoi(argv[++i]));
        else if (a == "--beam" && i + 1 < argc) beam_W = max(16, std::stoi(argv[++i]));
        else if (a == "--wdp" && i + 1 < argc) wdp_K = clamp(std::stoi(argv[++i]), 8, 15);
    }
    if (in_path.empty()) {
        std::cerr << "Usage: super_oracle --input <in> [--output <sol>] [--json <meta>] [--seeds 8] [--sec 30] [--threads T] [--beam 512] [--wdp 14]\n";
        return 2;
    }

    double t_wall_start = wall_now();
    ProblemData data = read_problem_file(in_path);
    Ctx ctx(data);
    ctx.preprocess();
    Rng master_rng(0x20262291CAFEBEEFULL);

    // ---- Phase 1: Diverse Constructive (60 modes) + Wide Beam (W = beam_W) ----
    std::vector<Ctx::EliteSol> starts;
    std::vector<Ctx::EliteSol> infs;

    auto add_valid_start = [&](Vi pi, EvalMetrics m) {
        if (m.cost <= data.B && ctx.verify_valid(pi)) {
            starts.push_back({std::move(pi), m, 0});
        }
    };

    for (int m = 0; m < 60; ++m) {
        Vi c = ctx.build_c(m, master_rng);
        int vi = ctx.iv_viol(c); EvalMetrics em = ctx.eval_ex(c);
        if (vi == 0 && em.cost <= data.B) add_valid_start(std::move(c), em);
        else infs.push_back({std::move(c), em, vi});
    }

    auto bo = ctx.run_wide_beam(beam_W);
    double beam_best_pts = 0.0;
    if (!bo.valids.empty()) {
        beam_best_pts = ctx.calc_points(bo.valids[0].m);
        for (size_t i = 0; i < min<size_t>(bo.valids.size(), 12); ++i) {
            add_valid_start(bo.valids[i].pi, bo.valids[i].m);
        }
    }
    for (size_t i = 0; i < min<size_t>(bo.nears.size(), 4); ++i) {
        Vi wp = bo.nears[i].pi; EvalMetrics wm;
        if (ctx.repair_feas(wp, wm, master_rng, 0.25)) {
            beam_best_pts = max(beam_best_pts, ctx.calc_points(wm));
            add_valid_start(std::move(wp), wm);
        }
    }

    if (starts.empty() && !infs.empty()) {
        sort(infs.begin(), infs.end(), [&](const Ctx::EliteSol& a, const Ctx::EliteSol& b) {
            double ea = (a.m.cost > data.B) ? double(a.m.cost - data.B) * ctx.inv_B : 0.0;
            double eb = (b.m.cost > data.B) ? double(b.m.cost - data.B) * ctx.inv_B : 0.0;
            return (double(a.iv) + 100.0 * ea) < (double(b.iv) + 100.0 * eb);
        });
        for (size_t i = 0; i < min<size_t>(infs.size(), 10) && starts.empty(); ++i) {
            Vi wp = infs[i].pi; EvalMetrics wm;
            if (ctx.repair_feas(wp, wm, master_rng, 1.5)) add_valid_start(std::move(wp), wm);
        }
    } else if (!infs.empty()) {
        sort(infs.begin(), infs.end(), [](const Ctx::EliteSol& a, const Ctx::EliteSol& b) { return a.m.F > b.m.F; });
        for (size_t i = 0; i < min<size_t>(infs.size(), 4); ++i) {
            Vi wp = infs[i].pi; EvalMetrics wm;
            if (ctx.repair_feas(wp, wm, master_rng, 0.20)) add_valid_start(std::move(wp), wm);
        }
    }

    if (starts.empty()) {
        std::cerr << "ERROR: could not find any feasible starting permutation!\n";
        return 3;
    }

    sort(starts.begin(), starts.end(), [](const Ctx::EliteSol& a, const Ctx::EliteSol& b) { return a.m.F > b.m.F; });

    // Rebuild candidates with actual G_seed if shifted > 3%
    double g_seed = double(starts[0].m.G_int) * 1e-3;
    double g_ref = max(g_seed, 0.85 * ctx.G_ap);
    if (abs(g_ref - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.03) {
        ctx.rebuild_candidates(g_ref);
    }

    // Select diverse starting pool of size num_seeds
    std::vector<Ctx::EliteSol> seed_starts(num_seeds);
    seed_starts[0] = starts[0];
    for (int s = 1; s < num_seeds; ++s) {
        if (s < int(starts.size())) {
            seed_starts[s] = starts[s];
        } else {
            seed_starts[s] = starts[s % int(starts.size())];
            Rng kr(0xABCDEF0123456789ULL + u64(s) * 1000003ULL);
            ctx.diversify_kick(seed_starts[s].pi, seed_starts[s].m, kr, 12 + (s % 15));
        }
    }

    // ---- Phase 2: Multi-Seed Parallel Long SA + Polish + WDP ----
    struct SeedOut {
        int id = 0;
        Vi pi;
        EvalMetrics m;
        double points = 0.0;
        double sa_points = 0.0;
        u64 sa_iters = 0;
        double Ts = 0.42;
        double T1_rat = 0.0035;
        double wall_sec = 0.0;
    };

    const double Ts_prof[8]  = {0.42, 0.62, 0.30, 0.52, 0.75, 0.36, 0.48, 0.26};
    const double T1_prof[8]  = {0.0035, 0.0040, 0.0020, 0.0025, 0.0045, 0.0015, 0.0030, 0.0020};
    const double osc_prof[8] = {1.0, 1.25, 0.85, 1.15, 1.35, 0.90, 1.10, 0.80};

    std::vector<SeedOut> seed_outs(num_seeds);
    std::atomic<int> next_seed{0};
    int workers = min(num_threads, num_seeds);

    auto worker_fn = [&]() {
        while (true) {
            int sid = next_seed.fetch_add(1);
            if (sid >= num_seeds) break;
            double st0 = wall_now();
            Rng lr(0x20262291CAFEBEEFULL ^ (u64(sid + 1) * 0x9E3779B97F4A7C15ULL));
            Vi cpi = seed_starts[sid].pi;
            EvalMetrics cm = seed_starts[sid].m;
            Vi bpi = cpi;
            EvalMetrics bm = cm;

            double Ts = Ts_prof[sid % 8];
            double T1r = T1_prof[sid % 8];
            double om = osc_prof[sid % 8];

            u64 iters = ctx.run_sa(cpi, cm, bpi, bm, seed_starts[sid].pi, seed_starts[sid].m, lr, sa_sec, true, Ts, T1r, om);
            double sa_pts = ctx.calc_points(bm);
            ctx.polish(bpi, bm, 3.0);
            ctx.wdp(bpi, bm, min(wdp_K, 13), 2, 4.0);
            ctx.polish(bpi, bm, 2.0);

            SeedOut so;
            so.id = sid;
            so.pi = std::move(bpi);
            so.m = bm;
            so.sa_points = sa_pts;
            so.points = ctx.calc_points(bm);
            so.sa_iters = iters;
            so.Ts = Ts;
            so.T1_rat = T1r;
            so.wall_sec = wall_now() - st0;
            seed_outs[sid] = std::move(so);
        }
    };

    std::vector<std::thread> ths;
    ths.reserve(workers);
    for (int w = 0; w < workers; ++w) ths.emplace_back(worker_fn);
    for (auto& th : ths) th.join();

    // Collect pool of unique valid solutions for Common-Cut Crossover
    std::vector<Ctx::EliteSol> pool;
    for (const auto& so : seed_outs) {
        if (ctx.verify_valid(so.pi)) pool.push_back({so.pi, so.m, 0});
    }
    if (ctx.verify_valid(starts[0].pi)) pool.push_back(starts[0]);
    sort(pool.begin(), pool.end(), [](const Ctx::EliteSol& a, const Ctx::EliteSol& b) { return a.m.F > b.m.F; });

    Vi best_pi = pool[0].pi;
    EvalMetrics best_m = pool[0].m;
    double pre_xover_pts = ctx.calc_points(best_m);

    // ---- Phase 3: Common-Cut Partition Crossover (Pairwise + Iterative Pool Enrichment) ----
    Rng zr(0x517CC1B727220A95ULL);
    std::vector<u64> zh1(data.N + 1, 0), zh2(data.N + 1, 0);
    for (int i = 1; i <= data.N; ++i) { zh1[i] = zr.next_u64(); zh2[i] = zr.next_u64(); }

    int xover_wins = 0;
    int xover_max_cuts = 0;
    int xover_pairs_with_cuts = 0;
    for (int round = 0; round < 3; ++round) {
        std::vector<Ctx::EliteSol> new_children;
        int P = min<int>(int(pool.size()), 12);
        for (int i = 0; i < P; ++i) {
            for (int j = i + 1; j < P; ++j) {
                auto xr = ctx.common_cut_crossover(pool[i].pi, pool[i].m, pool[j].pi, pool[j].m, zh1.data(), zh2.data());
                xover_max_cuts = max(xover_max_cuts, xr.num_cuts);
                if (xr.diff_segs >= 2) ++xover_pairs_with_cuts;
                if (xr.improved) {
                    ++xover_wins;
                    if (xr.m.F > best_m.F + 1e-12) {
                        best_pi = xr.child;
                        best_m = xr.m;
                    }
                    new_children.push_back({std::move(xr.child), xr.m, 0});
                }
            }
        }
        if (new_children.empty()) break;
        for (auto& ch : new_children) pool.push_back(std::move(ch));
        sort(pool.begin(), pool.end(), [](const Ctx::EliteSol& a, const Ctx::EliteSol& b) { return a.m.F > b.m.F; });
        if (pool.size() > 16) pool.resize(16);
    }
    double post_xover_pts = ctx.calc_points(best_m);

    // ---- Phase 4: Large-Window Exact DP (K = wdp_K) + Full Polish + Short Reheat if Xover won ----
    if (post_xover_pts > pre_xover_pts + 1e-9) {
        Vi cpi = best_pi; EvalMetrics cm = best_m;
        Rng rr(0xDEADBEEFCAFEBABEULL);
        ctx.run_sa(cpi, cm, best_pi, best_m, best_pi, best_m, rr, min(4.0, sa_sec * 0.25), true, 0.18, 0.002, 0.8);
    }
    ctx.polish(best_pi, best_m, 4.0);
    int wdp_imps = ctx.wdp(best_pi, best_m, wdp_K, 4, 15.0);
    ctx.polish(best_pi, best_m, 4.0);
    wdp_imps += ctx.wdp(best_pi, best_m, wdp_K, 2, 8.0);
    ctx.polish(best_pi, best_m, 3.0);

    if (!ctx.verify_valid(best_pi)) {
        std::cerr << "FATAL: final best_pi failed verify_valid!\n";
        return 4;
    }
    best_m = ctx.eval_ex(best_pi);
    double final_pts = ctx.calc_points(best_m);
    double total_wall = wall_now() - t_wall_start;

    if (!out_path.empty()) {
        std::ofstream fout(out_path);
        for (int k = 1; k <= data.N; ++k) {
            if (k > 1) fout << ' ';
            fout << best_pi[k];
        }
        fout << '\n';
    }

    // Build JSON summary
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(10)
        << "{\n"
        << "  \"N\": " << data.N << ",\n"
        << "  \"M\": " << data.M << ",\n"
        << "  \"points\": " << final_pts << ",\n"
        << "  \"F\": " << best_m.F << ",\n"
        << "  \"Q\": " << ctx.Q_sum << ",\n"
        << "  \"G\": " << (double(best_m.G_int) * 1e-3) << ",\n"
        << "  \"cost\": " << best_m.cost << ",\n"
        << "  \"B\": " << data.B << ",\n"
        << "  \"E\": " << (double(best_m.E_int) * 1e-3) << ",\n"
        << "  \"rho_B\": " << ctx.rho_B << ",\n"
        << "  \"beam_W\": " << beam_W << ",\n"
        << "  \"beam_best_points\": " << beam_best_pts << ",\n"
        << "  \"beam_sec\": " << std::setprecision(4) << bo.elapsed_sec << ",\n"
        << "  \"pre_xover_points\": " << std::setprecision(10) << pre_xover_pts << ",\n"
        << "  \"post_xover_points\": " << post_xover_pts << ",\n"
        << "  \"xover_wins\": " << xover_wins << ",\n"
        << "  \"xover_max_cuts\": " << xover_max_cuts << ",\n"
        << "  \"xover_pairs_with_cuts\": " << xover_pairs_with_cuts << ",\n"
        << "  \"wdp_K\": " << wdp_K << ",\n"
        << "  \"wdp_imps\": " << wdp_imps << ",\n"
        << "  \"seeds\": " << num_seeds << ",\n"
        << "  \"sa_sec_per_seed\": " << std::setprecision(3) << sa_sec << ",\n"
        << "  \"threads\": " << workers << ",\n"
        << "  \"total_wall_sec\": " << std::setprecision(4) << total_wall << ",\n"
        << "  \"seed_results\": [\n";
    for (int s = 0; s < num_seeds; ++s) {
        const auto& so = seed_outs[s];
        oss << "    {\"seed\": " << so.id
            << ", \"Ts\": " << std::setprecision(3) << so.Ts
            << ", \"T1_rat\": " << std::setprecision(4) << so.T1_rat
            << ", \"sa_points\": " << std::setprecision(10) << so.sa_points
            << ", \"points\": " << so.points
            << ", \"sa_iters\": " << so.sa_iters
            << ", \"wall_sec\": " << std::setprecision(3) << so.wall_sec << "}"
            << (s + 1 < num_seeds ? ",\n" : "\n");
    }
    oss << "  ]\n}\n";

    if (!json_path.empty()) {
        std::ofstream jf(json_path);
        jf << oss.str();
    } else {
        std::cout << oss.str();
    }
    return 0;
}
