// Standalone diagnostic probe for v04 Part 1:
// - Side effect (b): Phase timings, SA iter/s, WindowDP time & mults, ILS 0.18s slice vs longer slices
// - Side effect (c): compute_weak_edge_threshold() heap cost + 7-operator try/acc/imp/weight distribution
// - Lever 3: WindowDP K=10, 11, 12 timing & gain on N=500 + 2-opt valid reversal % & gain across 5 families
// - Lever 4: Elite Archive diversity (pairwise edge distance) + Path Relinking & Edge-Preserving Crossover probe
// Strictly read-only on src/ (includes ../../src/input.hpp only).

#include <algorithm>
#include <array>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

#include "../../src/input.hpp"

using i64 = int64_t;
using u32 = uint32_t;
using u64 = uint64_t;
using Vi = std::vector<int>;
using Bs = std::bitset<512>;

static constexpr int MAX_CHAIN = 24;
static constexpr int K_RAW = 18;
static constexpr int K_RC = 12;

static ProblemData read_file_instance(const std::string& path) {
    std::ifstream in(path);
    ProblemData d;
    in >> d.N >> d.L0 >> d.B;
    int st = d.N + 1;
    d.Q.assign(st, 0.0); d.O.assign(st, 0); d.p_in.assign(st, 0); d.p_out.assign(st, 0);
    d.S.assign(st * st, 0.0); d.R.assign(st * st, 0.0);
    d.l.assign(st, 0); d.r.assign(st, 0);
    for (int i = 1; i <= d.N; ++i) in >> d.Q[i] >> d.O[i] >> d.p_in[i] >> d.p_out[i];
    for (int i = 1; i <= d.N; ++i) for (int j = 1; j <= d.N; ++j) in >> d.S[i * st + j];
    for (int i = 1; i <= d.N; ++i) for (int j = 1; j <= d.N; ++j) in >> d.R[i * st + j];
    in >> d.M;
    d.edges.resize(d.M);
    for (int k = 0; k < d.M; ++k) in >> d.edges[k].first >> d.edges[k].second;
    for (int i = 1; i <= d.N; ++i) in >> d.l[i] >> d.r[i];
    return d;
}

class Xoshiro256SS {
public:
    explicit Xoshiro256SS(u64 seed) noexcept {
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
    inline u32 next_u32(u32 b) noexcept {
        return static_cast<u32>((static_cast<u64>(static_cast<u32>(next_u64())) * b) >> 32U);
    }
    inline int next_range(int lo, int hi) noexcept {
        return (lo >= hi) ? lo : (lo + static_cast<int>(next_u32(static_cast<u32>(hi - lo + 1))));
    }
    inline double next_double() noexcept {
        return static_cast<double>(next_u64() >> 11U) * (1.0 / 9007199254740992.0);
    }
private:
    u64 s_[4];
    static inline u64 rotl(u64 x, int k) noexcept { return (x << k) | (x >> (64 - k)); }
};

struct EvalMetrics { i64 cost = 0, G_int = 0, E_int = 0; double F = -1e100; };
inline double safe_log_qg(double qg) noexcept { return std::log(qg > 1e-12 ? qg : 1e-12); }

inline void build_pos(const Vi& pi, Vi& pos, int N) noexcept {
    pos.assign(N + 1, 0);
    for (int k = 1; k <= N; ++k) pos[pi[k]] = k;
}
inline void apply_swap(Vi& pi, Vi& pos, int a, int b) noexcept {
    int u = pi[a], v = pi[b]; pi[a] = v; pi[b] = u; pos[v] = a; pos[u] = b;
}
inline void apply_insertion(Vi& pi, Vi& pos, int a, int b) noexcept {
    int u = pi[a];
    if (a < b) { for (int t = a; t < b; ++t) { int w = pi[t + 1]; pi[t] = w; pos[w] = t; } }
    else { for (int t = a; t > b; --t) { int w = pi[t - 1]; pi[t] = w; pos[w] = t; } }
    pi[b] = u; pos[u] = b;
}
inline void apply_or_opt(Vi& pi, Vi& pos, int a, int L, int b) noexcept {
    int blk[MAX_CHAIN + 4];
    for (int i = 0; i < L; ++i) blk[i] = pi[a + i];
    if (b > a) { for (int t = a + L; t <= b + L - 1; ++t) { int w = pi[t]; pi[t - L] = w; pos[w] = t - L; } }
    else { for (int t = a - 1; t >= b; --t) { int w = pi[t]; pi[t + L] = w; pos[w] = t + L; } }
    for (int i = 0; i < L; ++i) { pi[b + i] = blk[i]; pos[blk[i]] = b + i; }
}
inline void apply_block_swap(Vi& pi, Vi& pos, int a, int L1, int L2) noexcept {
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
    dG = static_cast<i64>((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U)) -
         static_cast<i64>((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U));
    dE = static_cast<i64>((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U)) -
         static_cast<i64>((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U));
}

struct OpStats {
    u64 tot_iter = 0;
    u64 try_c[7] = {0}, acc_c[7] = {0}, imp_c[7] = {0};
    double final_w[7] = {0};
    double tau_w_ms = 0.0;
    double sa_ms = 0.0;
};

struct WdpStats {
    double ms = 0.0;
    int windows = 0;
    int dp_calls = 0;
    int imps = 0;
    double delta_pts = 0.0;
};

struct InstCtx {
    const ProblemData& data;
    int N, stride;
    bool has_dag;
    double Q_sum = 0.0, U = 0.0, inv_B = 1.0;
    std::chrono::steady_clock::time_point t_start;
    double time_limit = 4.68;

    std::vector<u32> SR;
    std::vector<Vi> adj, desc_list, valid_out, cand_out, cand_in;
    Vi base_in_deg, topo, L, Rb, movable_nodes;
    std::vector<Bs> anc, desc;
    std::vector<double> smith_ratio, smith_rank;
    i64 C_lb = 0;
    double rho_B = 0.0;

    explicit InstCtx(const ProblemData& d)
        : data(d), N(d.N), stride(d.N + 1), has_dag(d.M > 0),
          t_start(std::chrono::steady_clock::now()),
          SR((d.N + 1) * (d.N + 1), 0U),
          adj(d.N + 1), desc_list(d.N + 1), valid_out(d.N + 1), cand_out(d.N + 1), cand_in(d.N + 1),
          base_in_deg(d.N + 1, 0), L(d.N + 1, 1), Rb(d.N + 1, d.N),
          anc(d.N + 1), desc(d.N + 1), smith_ratio(d.N + 1, 0.0), smith_rank(d.N + 1, 0.0) {
        inv_B = 1.0 / static_cast<double>(data.B);
        for (int i = 1; i <= N; ++i) { Q_sum += data.Q[i]; smith_ratio[i] = static_cast<double>(data.O[i]) / data.p_in[i]; }
        U = Q_sum + 100.0 * (N - 1);
        for (int i = 1; i <= N; ++i) {
            int row = i * stride;
            for (int j = 1; j <= N; ++j) {
                u32 si = static_cast<u32>(std::llround(data.S[row + j] * 1000.0));
                u32 ri = static_cast<u32>(std::llround(data.R[row + j] * 1000.0));
                SR[row + j] = (si << 10U) | (ri & 1023U);
            }
        }
    }

    inline double elapsed_sec() const noexcept {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    }
    inline double calc_F(i64 cost, i64 g_int, i64 e_int) const noexcept {
        return safe_log_qg(Q_sum + static_cast<double>(g_int) * 1e-3) - static_cast<double>(cost) * inv_B - static_cast<double>(e_int) * 2e-6;
    }
    inline double calc_pts(const EvalMetrics& m) const noexcept {
        double qg = Q_sum + static_cast<double>(m.G_int) * 1e-3;
        return (U > 0.0) ? (100.0 * (qg / U) * std::exp(-static_cast<double>(m.cost) * inv_B - static_cast<double>(m.E_int) * 2e-6)) : 100.0;
    }
    inline double edge_weight_combined(int u, int v, double inv_qg) const noexcept {
        u32 pk = SR[u * stride + v];
        return static_cast<double>(pk >> 10U) * (1e-3 * inv_qg) - static_cast<double>(pk & 1023U) * 2e-6;
    }
    double compute_weak_edge_threshold_heap(const Vi& pi, double inv_qg) const {
        if (N <= 2) return -1e100;
        std::vector<double> ws(N - 1);
        for (int k = 1; k < N; ++k) ws[k - 1] = edge_weight_combined(pi[k], pi[k + 1], inv_qg);
        size_t q_idx = (ws.size() * 3U) / 10U;
        std::nth_element(ws.begin(), ws.begin() + static_cast<ptrdiff_t>(q_idx), ws.end());
        return ws[q_idx];
    }
    double compute_weak_edge_threshold_stack(const Vi& pi, double inv_qg) const noexcept {
        if (N <= 2) return -1e100;
        double ws[512];
        int m = N - 1;
        for (int k = 1; k < N; ++k) ws[k - 1] = edge_weight_combined(pi[k], pi[k + 1], inv_qg);
        int q_idx = (m * 3) / 10;
        std::nth_element(ws, ws + q_idx, ws + m);
        return ws[q_idx];
    }
    inline int pos_viol(int u, int p) const noexcept { return (p < L[u] ? L[u] - p : 0) + (p > Rb[u] ? p - Rb[u] : 0); }
    inline double alpha_cost_smooth() const noexcept {
        double t = std::clamp((rho_B - 0.50) / 0.45, 0.0, 1.0);
        return 0.25 + 1.75 * t * t;
    }
    inline double cand_arc_weight(int u, int v, double inv_qg, double alpha_cost) const noexcept {
        u32 pk = SR[u * stride + v];
        double w = static_cast<double>(pk >> 10U) * (1e-3 * inv_qg) - static_cast<double>(pk & 1023U) * 2e-6;
        if ((!has_dag || !desc[u].test(v)) && Rb[u] >= L[v]) {
            i64 dc = data.O[u] * data.p_in[v] - data.O[v] * data.p_in[u];
            if (dc > 0) w -= alpha_cost * static_cast<double>(dc) * inv_B;
            else if (dc < 0) w -= (0.35 * alpha_cost) * static_cast<double>(dc) * inv_B;
        }
        return w;
    }
    inline int compute_dcrit(int k, const Vi& rem_R) const noexcept {
        int cum = 0;
        for (int d = 1; d < k; ++d) cum += rem_R[d];
        for (int d = k; d <= N; ++d) { cum += rem_R[d]; if (cum >= d - k + 1) return d; }
        return N;
    }

    void preprocess(bool use_big_new = false) {
        Vi s_ord(N);
        std::iota(s_ord.begin(), s_ord.end(), 1);
        std::sort(s_ord.begin(), s_ord.end(), [&](int a, int b) {
            if (smith_ratio[a] != smith_ratio[b]) return smith_ratio[a] < smith_ratio[b];
            if (data.p_in[a] != data.p_in[b]) return data.p_in[a] > data.p_in[b];
            return a < b;
        });
        double inv_nm1 = (N > 1) ? (1.0 / (N - 1)) : 0.0;
        for (int i = 0; i < N; ++i) smith_rank[s_ord[i]] = i * inv_nm1;

        if (has_dag) {
            for (const auto& e : data.edges) { adj[e.first].push_back(e.second); ++base_in_deg[e.second]; }
            Vi in_deg = base_in_deg;
            for (int i = 1; i <= N; ++i) if (in_deg[i] == 0) topo.push_back(i);
            for (size_t h = 0; h < topo.size(); ++h)
                for (int v : adj[topo[h]]) if (--in_deg[v] == 0) topo.push_back(v);
            for (int u : topo) for (int v : adj[u]) { anc[v].set(u); anc[v] |= anc[u]; }
            for (int i = N - 1; i >= 0; --i) {
                int u = topo[i];
                for (int v : adj[u]) { desc[u].set(v); desc[u] |= desc[v]; }
            }
            for (int u = 1; u <= N; ++u)
                for (int v = 1; v <= N; ++v) if (desc[u].test(v)) desc_list[u].push_back(v);
        } else for (int i = 1; i <= N; ++i) topo.push_back(i);

        for (int i = 1; i <= N; ++i) {
            L[i] = std::max(1, data.l[i]); Rb[i] = std::min(N, data.r[i]);
            if (has_dag) { L[i] = std::max(L[i], (int)anc[i].count() + 1); Rb[i] = std::min(Rb[i], N - (int)desc[i].count()); }
        }
        Vi cnt(N + 2, 0);
        bool changed = true;
        for (int guard = 0; changed && guard < N + 5; ++guard) {
            changed = false;
            if (has_dag) {
                for (int u : topo) for (int v : adj[u]) if (L[u] + 1 > L[v]) { L[v] = L[u] + 1; changed = true; }
                for (int i = N - 1; i >= 0; --i) {
                    int u = topo[i], ru = Rb[u];
                    for (int v : adj[u]) ru = std::min(ru, Rb[v] - 1);
                    if (ru < Rb[u]) { Rb[u] = ru; changed = true; }
                }
            }
            std::fill(cnt.begin(), cnt.end(), 0);
            for (int i = 1; i <= N; ++i) ++cnt[std::clamp(Rb[i], 1, N)];
            for (int p = 1, cum = 0; p < N; ++p) {
                cum += cnt[p];
                if (cum == p) for (int y = 1; y <= N; ++y) if (Rb[y] > p && L[y] <= p) { L[y] = p + 1; changed = true; }
            }
            std::fill(cnt.begin(), cnt.end(), 0);
            for (int i = 1; i <= N; ++i) ++cnt[std::clamp(L[i], 1, N)];
            for (int p = N, cum = 0; p > 1; --p) {
                cum += cnt[p];
                if (cum == N - p + 1) for (int y = 1; y <= N; ++y) if (L[y] < p && Rb[y] >= p) { Rb[y] = p - 1; changed = true; }
            }
        }
        for (int i = 1; i <= N; ++i) if (L[i] < Rb[i]) movable_nodes.push_back(i);

        i64 sum_pin = 0, c_const = 0, c_var = 0;
        for (int i = 1; i <= N; ++i) { sum_pin += data.p_in[i]; c_const += data.p_out[i] * data.O[i]; }
        c_const += data.L0 * sum_pin;
        for (int i = 1; i <= N; ++i) {
            for (int j = i + 1; j <= N; ++j) {
                bool ibj = (has_dag && desc[i].test(j)) || (Rb[i] < L[j]);
                bool jbi = (has_dag && anc[i].test(j)) || (Rb[j] < L[i]);
                if (ibj) c_var += data.O[i] * data.p_in[j];
                else if (jbi) c_var += data.O[j] * data.p_in[i];
                else c_var += std::min(data.O[i] * data.p_in[j], data.O[j] * data.p_in[i]);
                if (!jbi && std::max(L[i] + 1, L[j]) <= std::min(Rb[i] + 1, Rb[j]) && (!has_dag || (desc[i] & anc[j]).none()))
                    valid_out[i].push_back(j);
                if (!ibj && std::max(L[j] + 1, L[i]) <= std::min(Rb[j] + 1, Rb[i]) && (!has_dag || (desc[j] & anc[i]).none()))
                    valid_out[j].push_back(i);
            }
        }
        C_lb = c_const + c_var;
        rho_B = static_cast<double>(C_lb) * inv_B;
        double est_top_S = 0.0;
        for (int u = 1; u <= N; ++u) {
            i64 bs = 0;
            for (int v : valid_out[u]) bs = std::max(bs, static_cast<i64>(SR[u * stride + v] >> 10U));
            est_top_S += bs * 1e-3;
        }
        rebuild_candidates(std::max(1.0, 0.7 * est_top_S), use_big_new);
    }

    void rebuild_candidates(double G_ref, bool use_big_new = false) {
        double inv_qg = 1.0 / std::max(10.0, Q_sum + G_ref);
        double alpha_cost = alpha_cost_smooth();
        int sz = N + 1;
        const double INF = std::numeric_limits<double>::infinity();
        std::vector<double> C(sz * sz, INF);
        double max_abs_w = 0.0;
        for (int u = 1; u <= N; ++u) {
            double* row = C.data() + (u - 1) * sz;
            for (int v : valid_out[u]) {
                double w = cand_arc_weight(u, v, inv_qg, alpha_cost);
                row[v - 1] = -w;
                max_abs_w = std::max(max_abs_w, std::abs(w));
            }
        }
        const double BIG = use_big_new ? std::max(100.0, 50.0 * max_abs_w * N) : std::max(1e9, 100.0 * max_abs_w + 1e6);
        for (double& x : C) if (!std::isfinite(x)) x = BIG;
        bool any_start = false, any_end = false;
        for (int i = 1; i <= N; ++i) {
            if (Rb[i] == N) { C[(i - 1) * sz + N] = 0.0; any_end = true; }
            if (L[i] == 1) { C[N * sz + (i - 1)] = 0.0; any_start = true; }
        }
        if (!any_end) for (int i = 1; i <= N; ++i) C[(i - 1) * sz + N] = 0.0;
        if (!any_start) for (int i = 1; i <= N; ++i) C[N * sz + (i - 1)] = 0.0;
        C[N * sz + N] = BIG;

        std::vector<double> u_pot(sz + 1, 0.0), v_pot(sz + 1, 0.0), minv(sz + 1, 0.0);
        Vi p_col(sz + 1, 0), way(sz + 1, 0);
        std::vector<uint8_t> used(sz + 1, 0);
        for (int i = 1; i <= sz; ++i) {
            p_col[0] = i; int j0 = 0;
            std::fill(minv.begin(), minv.end(), INF); std::fill(used.begin(), used.end(), 0);
            do {
                used[j0] = 1;
                int i0 = p_col[j0], j1 = 0;
                const double* rp = C.data() + (i0 - 1) * sz;
                double ui0 = u_pot[i0], delta = INF;
                for (int j = 1; j <= sz; ++j) if (!used[j]) {
                    double cv = rp[j - 1] - ui0 - v_pot[j];
                    if (cv < minv[j]) { minv[j] = cv; way[j] = j0; }
                    if (minv[j] < delta) { delta = minv[j]; j1 = j; }
                }
                if (j1 == 0) break;
                for (int j = 0; j <= sz; ++j) {
                    if (used[j]) { u_pot[p_col[j]] += delta; v_pot[j] -= delta; }
                    else minv[j] -= delta;
                }
                j0 = j1;
            } while (p_col[j0] != 0);
            while (j0 != 0) { int j1 = way[j0]; p_col[j0] = p_col[j1]; j0 = j1; }
        }

        using Pdi = std::pair<double, int>;
        auto merge_hybrid = [](std::vector<Pdi>& raw_b, std::vector<Pdi>& rc_b, Vi& dst, Vi& mark, int st) {
            auto take = [](std::vector<Pdi>& b, int lim) {
                size_t k = std::min<size_t>(b.size(), lim);
                if (b.size() > k) { std::partial_sort(b.begin(), b.begin() + (ptrdiff_t)k, b.end()); b.resize(k); }
                else std::sort(b.begin(), b.end());
            };
            take(raw_b, K_RAW); take(rc_b, K_RC);
            dst.clear();
            for (const auto& x : raw_b) if (mark[x.second] != st) { mark[x.second] = st; dst.push_back(x.second); }
            for (const auto& x : rc_b) if (mark[x.second] != st) { mark[x.second] = st; dst.push_back(x.second); }
        };
        Vi mark(N + 1, 0); int stamp = 0;
        std::vector<Pdi> raw_b, rc_b;
        std::vector<Vi> valid_in(N + 1);
        for (int u = 1; u <= N; ++u) {
            raw_b.clear(); rc_b.clear();
            for (int v : valid_out[u]) {
                double cij = C[(u - 1) * sz + (v - 1)];
                raw_b.push_back({cij, v}); rc_b.push_back({cij - u_pot[u] - v_pot[v], v});
                valid_in[v].push_back(u);
            }
            merge_hybrid(raw_b, rc_b, cand_out[u], mark, ++stamp);
        }
        for (int v = 1; v <= N; ++v) {
            raw_b.clear(); rc_b.clear();
            for (int u : valid_in[v]) {
                double cij = C[(u - 1) * sz + (v - 1)];
                raw_b.push_back({cij, u}); rc_b.push_back({cij - u_pot[u] - v_pot[v], u});
            }
            merge_hybrid(raw_b, rc_b, cand_in[v], mark, ++stamp);
        }
    }

    EvalMetrics evaluate_exact(const Vi& pi) const noexcept {
        EvalMetrics m; i64 t = data.L0;
        for (int k = 1; k <= N; ++k) { int a = pi[k]; m.cost += data.p_in[a] * t + data.p_out[a] * data.O[a]; t += data.O[a]; }
        const u32* sr = SR.data();
        for (int k = 1; k < N; ++k) { u32 pk = sr[pi[k] * stride + pi[k + 1]]; m.G_int += pk >> 10U; m.E_int += pk & 1023U; }
        m.F = calc_F(m.cost, m.G_int, m.E_int);
        return m;
    }

    int compute_interval_violation(const Vi& pi) const noexcept {
        int v = 0; for (int k = 1; k <= N; ++k) v += pos_viol(pi[k], k); return v;
    }

    Vi build_constructive(int mode, Xoshiro256SS& rng) const {
        Vi pi(N + 2, 0), in_deg = base_in_deg, avail, rem_R(N + 2, 0);
        std::vector<uint8_t> unp(N + 1, 1);
        std::vector<i64> clos_O(N + 1, 0), clos_p(N + 1, 0);
        for (int i = 1; i <= N; ++i) {
            if (in_deg[i] == 0) avail.push_back(i);
            ++rem_R[std::clamp(Rb[i], 1, N)];
            if (mode <= 1) {
                i64 so = data.O[i], sp = data.p_in[i];
                if (has_dag) for (int x = 1; x <= N; ++x) if (anc[i].test(x)) { so += data.O[x]; sp += data.p_in[x]; }
                clos_O[i] = so; clos_p[i] = sp;
            }
        }
        double q_scale = 1.0 / std::max(100.0, Q_sum + 25.0 * N);
        double inv_es = 1.0 / std::max(1e-4, 50.0 * q_scale);
        double ac = alpha_cost_smooth();
        double w_sm = 1.0, w_g = 0.0, w_u = 0.0, noise = 0.0;
        if (mode >= 8 && mode < 18) { w_g = 0.15 * rng.next_double(); w_u = 0.15 * rng.next_double(); noise = 0.02 * (mode - 7); }
        else if (mode >= 18) { w_sm = rng.next_double(); w_g = rng.next_double() * 1.5; w_u = rng.next_double() * 0.6; noise = 0.08 * rng.next_double(); }
        int prev = 0;
        for (int k = 1; k <= N; ++k) {
            int d_crit = compute_dcrit(k, rem_R);
            bool has_ready = false, has_any = false;
            for (int u : avail) if (Rb[u] <= d_crit) { has_any = true; if (L[u] <= k) { has_ready = true; break; } }
            int v_star = -1;
            if (mode <= 1) {
                int br = N + 1; double bp = 1e300;
                for (int v = 1; v <= N; ++v) {
                    if (!unp[v] || (has_any && Rb[v] > d_crit)) continue;
                    double rho = (double)clos_O[v] / clos_p[v];
                    if (rho < bp - 1e-12 || (std::abs(rho - bp) <= 1e-12 && Rb[v] < br)) { bp = rho; br = Rb[v]; v_star = v; }
                }
            }
            int bi = -1; double bk1 = 1e300, bk2 = 1e300;
            for (size_t idx = 0; idx < avail.size(); ++idx) {
                int u = avail[idx];
                if ((has_any && Rb[u] > d_crit) || (has_ready && L[u] > k)) continue;
                double ep = (L[u] > k) ? (L[u] - k) * 1e6 : 0.0;
                u32 pk = (prev > 0) ? SR[prev * stride + u] : 0U;
                double ev = (pk >> 10U) * (1e-3 * q_scale) - (pk & 1023U) * 2e-6;
                double k1 = 0, k2 = 0;
                if (mode <= 1) {
                    bool inc = (v_star > 0) && (u == v_star || (has_dag && anc[v_star].test(u)));
                    k1 = ep + (inc ? 0.0 : 1e4) + ((mode == 1) ? (smith_rank[u] - 0.25 * ev * inv_es) : smith_ratio[u]);
                    k2 = (mode == 1) ? -ev : (Rb[u] * 1e-3 - data.p_in[u] * 1e-9);
                } else if (mode == 2) { k1 = ep + smith_ratio[u]; k2 = Rb[u] * 1e-3 - data.p_in[u] * 1e-9; }
                else if (mode == 3) { k1 = ep + smith_ratio[u]; k2 = -ev; }
                else if (mode == 4) { k1 = ep + Rb[u]; k2 = smith_ratio[u]; }
                else if (mode == 5) { k1 = ep + Rb[u]; k2 = -ev * inv_es + smith_rank[u] * 0.25; }
                else if (mode == 6) { k1 = ep - ((prev > 0) ? cand_arc_weight(prev, u, q_scale, ac) : 0.0); k2 = smith_ratio[u]; }
                else if (mode == 7) { k1 = ep - ev; k2 = smith_ratio[u]; }
                else { double urg = 1.0 / std::max(1, Rb[u] - k + 1); k1 = ep + w_sm * smith_rank[u] - w_g * (ev * inv_es) - w_u * urg + noise * rng.next_double(); k2 = Rb[u]; }
                if (k1 < bk1 || (k1 == bk1 && k2 < bk2)) { bk1 = k1; bk2 = k2; bi = (int)idx; }
            }
            int ch = avail[bi]; avail[bi] = avail.back(); avail.pop_back();
            pi[k] = ch; unp[ch] = 0; --rem_R[std::clamp(Rb[ch], 1, N)]; prev = ch;
            if (has_dag) {
                if (mode <= 1) { i64 oc = data.O[ch], pc = data.p_in[ch]; for (int v : desc_list[ch]) { clos_O[v] -= oc; clos_p[v] -= pc; } }
                for (int v : adj[ch]) if (--in_deg[v] == 0) avail.push_back(v);
            }
        }
        return pi;
    }

    inline bool eval_adj_swap(const Vi& pi, int k, i64& dCost, i64& dG, i64& dE) const noexcept {
        int u = pi[k], v = pi[k + 1];
        if (k < L[v] || k + 1 > Rb[u] || (has_dag && desc[u].test(v))) return false;
        dCost = data.O[v] * data.p_in[u] - data.O[u] * data.p_in[v];
        sr_diff3(SR.data(), stride, pi[k - 1], v, v, u, u, pi[k + 2], pi[k - 1], u, u, v, v, pi[k + 2], dG, dE);
        return true;
    }
    inline bool eval_insertion(const Vi& pi, int a, int b, i64& dCost, i64& dG, i64& dE) const noexcept {
        if (a == b || b < 1 || b > N) return false;
        int u = pi[a]; if (b < L[u] || b > Rb[u]) return false;
        i64 sO = 0, sP = 0;
        if (a < b) {
            const auto& du = desc[u];
            for (int t = a + 1; t <= b; ++t) { int w = pi[t]; if (t - 1 < L[w] || (has_dag && du.test(w))) return false; sO += data.O[w]; sP += data.p_in[w]; }
            dCost = sO * data.p_in[u] - data.O[u] * sP;
            sr_diff3(SR.data(), stride, pi[a - 1], pi[a + 1], pi[b], u, u, pi[b + 1], pi[a - 1], u, u, pi[a + 1], pi[b], pi[b + 1], dG, dE);
        } else {
            const auto& au = anc[u];
            for (int t = a - 1; t >= b; --t) { int w = pi[t]; if (t + 1 > Rb[w] || (has_dag && au.test(w))) return false; sO += data.O[w]; sP += data.p_in[w]; }
            dCost = data.O[u] * sP - sO * data.p_in[u];
            sr_diff3(SR.data(), stride, pi[b - 1], u, u, pi[b], pi[a - 1], pi[a + 1], pi[b - 1], pi[b], pi[a - 1], u, u, pi[a + 1], dG, dE);
        }
        return true;
    }
    inline bool eval_or_opt(const Vi& pi, int a, int Lb, int b, i64& dCost, i64& dG, i64& dE) const noexcept {
        if (a == b || a < 1 || b < 1 || Lb < 1 || Lb > MAX_CHAIN || a + Lb - 1 > N || b + Lb - 1 > N) return false;
        i64 OB = 0, PB = 0, OM = 0, PM = 0;
        int u1 = pi[a], uL = pi[a + Lb - 1];
        if (b > a) {
            for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; if (b + i > Rb[w]) return false; OB += data.O[w]; PB += data.p_in[w]; }
            Bs DB; if (has_dag) for (int i = 0; i < Lb; ++i) DB |= desc[pi[a + i]];
            for (int t = a + Lb; t <= b + Lb - 1; ++t) { int w = pi[t]; if (t - Lb < L[w] || (has_dag && DB.test(w))) return false; OM += data.O[w]; PM += data.p_in[w]; }
            dCost = OM * PB - OB * PM;
            sr_diff3(SR.data(), stride, pi[a - 1], pi[a + Lb], pi[b + Lb - 1], u1, uL, pi[b + Lb], pi[a - 1], u1, uL, pi[a + Lb], pi[b + Lb - 1], pi[b + Lb], dG, dE);
        } else {
            for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; if (b + i < L[w]) return false; OB += data.O[w]; PB += data.p_in[w]; }
            Bs AB; if (has_dag) for (int i = 0; i < Lb; ++i) AB |= anc[pi[a + i]];
            for (int t = a - 1; t >= b; --t) { int w = pi[t]; if (t + Lb > Rb[w] || (has_dag && AB.test(w))) return false; OM += data.O[w]; PM += data.p_in[w]; }
            dCost = OB * PM - OM * PB;
            sr_diff3(SR.data(), stride, pi[b - 1], u1, uL, pi[b], pi[a - 1], pi[a + Lb], pi[b - 1], pi[b], pi[a - 1], u1, uL, pi[a + Lb], dG, dE);
        }
        return true;
    }
    inline bool eval_block_swap(const Vi& pi, int a, int L1, int L2, i64& dCost, i64& dG, i64& dE) const noexcept {
        if (a < 1 || L1 < 1 || L2 < 1 || L1 + L2 > MAX_CHAIN || a + L1 + L2 - 1 > N) return false;
        i64 O1 = 0, P1 = 0, O2 = 0, P2 = 0;
        for (int i = 0; i < L1; ++i) { int w = pi[a + i]; if (a + i + L2 > Rb[w]) return false; O1 += data.O[w]; P1 += data.p_in[w]; }
        for (int i = 0; i < L2; ++i) { int w = pi[a + L1 + i]; if (a + i < L[w]) return false; O2 += data.O[w]; P2 += data.p_in[w]; }
        if (has_dag) { Bs DB1; for (int i = 0; i < L1; ++i) DB1 |= desc[pi[a + i]]; for (int i = 0; i < L2; ++i) if (DB1.test(pi[a + L1 + i])) return false; }
        dCost = O2 * P1 - O1 * P2;
        sr_diff3(SR.data(), stride, pi[a - 1], pi[a + L1], pi[a + L1 + L2 - 1], pi[a], pi[a + L1 - 1], pi[a + L1 + L2],
                 pi[a - 1], pi[a], pi[a + L1 - 1], pi[a + L1], pi[a + L1 + L2 - 1], pi[a + L1 + L2], dG, dE);
        return true;
    }
    inline bool eval_general_swap(const Vi& pi, int a, int b, i64& dCost, i64& dG, i64& dE) const noexcept {
        if (a > b) std::swap(a, b);
        if (a == b || a < 1 || b > N) return false;
        if (b == a + 1) return eval_adj_swap(pi, a, dCost, dG, dE);
        int u = pi[a], v = pi[b];
        if (a < L[v] || a > Rb[v] || b < L[u] || b > Rb[u] || (has_dag && desc[u].test(v))) return false;
        i64 mO = 0, mP = 0;
        for (int t = a + 1; t < b; ++t) { int w = pi[t]; if (has_dag && (desc[u].test(w) || anc[v].test(w))) return false; mO += data.O[w]; mP += data.p_in[w]; }
        dCost = (data.O[v] - data.O[u]) * mP + mO * (data.p_in[u] - data.p_in[v]) + (data.O[v] * data.p_in[u] - data.O[u] * data.p_in[v]);
        const u32* sr = SR.data();
        u32 x1 = sr[pi[a - 1] * stride + v], x2 = sr[v * stride + pi[a + 1]], x3 = sr[pi[b - 1] * stride + u], x4 = sr[u * stride + pi[b + 1]];
        u32 y1 = sr[pi[a - 1] * stride + u], y2 = sr[u * stride + pi[a + 1]], y3 = sr[pi[b - 1] * stride + v], y4 = sr[v * stride + pi[b + 1]];
        dG = (i64)((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U)) - (i64)((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
        dE = (i64)((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U)) - (i64)((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
        return true;
    }

    inline void find_weak_chain(const Vi& pi, int sp, double tau_w, double inv_qg, int max_L, int& oa, int& oL) const noexcept {
        int lp = sp, rp = sp;
        while (lp > 1 && (rp - lp + 1) < max_L && edge_weight_combined(pi[lp - 1], pi[lp], inv_qg) > tau_w) --lp;
        while (rp < N && (rp - lp + 1) < max_L && edge_weight_combined(pi[rp], pi[rp + 1], inv_qg) > tau_w) ++rp;
        oa = lp; oL = rp - lp + 1;
    }

    bool repair_cost_only(Vi& pi, Vi& pos, EvalMetrics& cur, Xoshiro256SS& rng, double max_sec) const {
        if (cur.cost <= data.B) return true;
        double t_end = std::min(time_limit, elapsed_sec() + max_sec);
        int nm = (int)movable_nodes.size();
        for (int st = 0; st < 8192 && cur.cost > data.B; ++st) {
            if ((st & 255) == 0 && elapsed_sec() >= t_end) break;
            i64 dC = 0, dG = 0, dE = 0;
            u32 op = rng.next_u32(100);
            if (op < 40) {
                int k = rng.next_range(1, N - 1);
                if (eval_adj_swap(pi, k, dC, dG, dE) && dC < 0) { apply_swap(pi, pos, k, k + 1); cur.cost += dC; cur.G_int += dG; cur.E_int += dE; }
            } else if (op < 80) {
                int u = movable_nodes[rng.next_u32(nm)], a = pos[u];
                int b = rng.next_range(L[u], Rb[u] - 1); if (b >= a) ++b;
                if (eval_insertion(pi, a, b, dC, dG, dE) && dC < 0) { apply_insertion(pi, pos, a, b); cur.cost += dC; cur.G_int += dG; cur.E_int += dE; }
            } else if (N >= 4) {
                int L1 = rng.next_range(1, 4), L2 = rng.next_range(1, 4), a = rng.next_range(1, N - L1 - L2 + 1);
                if (eval_block_swap(pi, a, L1, L2, dC, dG, dE) && dC < 0) { apply_block_swap(pi, pos, a, L1, L2); cur.cost += dC; cur.G_int += dG; cur.E_int += dE; }
            }
        }
        cur.F = calc_F(cur.cost, cur.G_int, cur.E_int);
        return cur.cost <= data.B;
    }

    std::pair<double, double> calibrate_temps(const Vi& pi, const Vi& pos, const EvalMetrics& cur, i64 cap, Xoshiro256SS& rng, double T_scale, double& out_dmed) const {
        std::vector<double> negs; negs.reserve(512);
        int nm = (int)movable_nodes.size();
        for (int tr = 0; tr < 4096 && negs.size() < 512; ++tr) {
            i64 dC = 0, dG = 0, dE = 0; bool ok = false; u32 op = rng.next_u32(100);
            if (op < 25) ok = eval_adj_swap(pi, rng.next_range(1, N - 1), dC, dG, dE);
            else if (op < 60) {
                int u = movable_nodes[rng.next_u32(nm)], a = pos[u], lo = std::max(L[u], a - 24), hi = std::min(Rb[u], a + 24);
                if (lo < hi) { int b = rng.next_range(lo, hi - 1); if (b >= a) ++b; ok = eval_insertion(pi, a, b, dC, dG, dE); }
            } else if (op < 80) {
                int u = movable_nodes[rng.next_u32(nm)]; const auto& cl = cand_out[u];
                if (!cl.empty()) { int v = cl[rng.next_u32(cl.size())], a = pos[u], p = pos[v]; ok = eval_insertion(pi, a, (a < p) ? (p - 1) : p, dC, dG, dE); }
            } else {
                int u = movable_nodes[rng.next_u32(nm)], a = pos[u]; int b = rng.next_range(L[u], Rb[u] - 1); if (b >= a) ++b;
                ok = eval_general_swap(pi, a, b, dC, dG, dE);
            }
            if (!ok || cur.cost + dC > cap) continue;
            double dF = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE) - cur.F;
            if (dF < -1e-12) negs.push_back(-dF);
        }
        double dmed = 0.0;
        if (!negs.empty()) { size_t mid = negs.size() / 2; std::nth_element(negs.begin(), negs.begin() + mid, negs.end()); dmed = negs[mid]; }
        out_dmed = dmed;
        double qg = std::max(10.0, Q_sum + cur.G_int * 1e-3);
        double T0 = T_scale * std::max(dmed, std::max(10.0 / qg, 0.0003));
        double T1 = std::max(1e-8, 0.02 / qg);
        if (T1 >= T0) T1 = T0 * 0.01;
        return {T0, T1};
    }

    // Instrumented SA stage (toggle heap_tau vs stack_tau + tau_stride)
    OpStats run_sa_stage(Vi& pi, EvalMetrics& cur, Vi& best_pi, EvalMetrics& best_m,
                         const Vi& fb_pi, const EvalMetrics& fb_m,
                         Xoshiro256SS& rng, double stage_end_sec, bool enable_osc, double T_scale,
                         bool use_stack_tau = false, u64 tau_mask = 2047ULL) const {
        OpStats os;
        double sa_start = elapsed_sec(), sa_bud = stage_end_sec - sa_start;
        if (sa_bud <= 0.005) return os;
        Vi pos; build_pos(pi, pos, N);
        i64 B = data.B;
        bool use_osc = enable_osc && (rho_B >= 0.65 || cur.cost > (B * 88) / 100);
        double eps_init = use_osc ? ((rho_B > 0.92) ? 0.040 : 0.025) : 0.0;
        i64 init_cap = use_osc ? (B + (i64)((double)B * eps_init)) : B;
        double dmed = 0.0;
        auto temps = calibrate_temps(pi, pos, cur, init_cap, rng, T_scale, dmed);
        double T0 = temps.first, T1 = temps.second, tratio = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;
        double lam_B = std::clamp(std::max(2.0, 4.0 * (dmed / 0.005)), 2.0, 40.0);
        double eps = eps_init, mu_B = use_osc ? (0.5 * T) : 0.0;
        i64 cost_cap = init_cap; bool tightened = !use_osc;
        auto cost_pen = [&](i64 c) -> double { return (!use_osc || c <= B) ? 0.0 : (lam_B * (c - B) * inv_B + mu_B); };
        double cur_pen = cost_pen(cur.cost), cur_eff = cur.F - cur_pen;
        double cur_qg = std::max(1e-12, Q_sum + cur.G_int * 1e-3), inv_qg = 1.0 / cur_qg;
        double tau_w = use_stack_tau ? compute_weak_edge_threshold_stack(pi, inv_qg) : compute_weak_edge_threshold_heap(pi, inv_qg);
        int nm = (int)movable_nodes.size();

        static constexpr int NOPS = 7;
        const double floors[NOPS] = {0.04, 0.18, 0.06, 0.04, 0.05, 0.04, 0.04};
        double op_w[NOPS] = {0.12, 0.34, 0.16, 0.10, 0.12, 0.08, 0.08};
        u32 cdf[NOPS];
        auto rebuild_cdf = [&]() {
            double s = 0; for (int i = 0; i < NOPS; ++i) s += op_w[i];
            u32 acc = 0;
            for (int i = 0; i < NOPS - 1; ++i) { acc += (u32)std::llround((op_w[i] / s) * 1024.0); cdf[i] = std::min<u32>(1023U, acc); }
            cdf[NOPS - 1] = 1024U;
        };
        rebuild_cdf();
        u32 op_try[NOPS] = {0}, op_acc[NOPS] = {0}, op_imp[NOPS] = {0};
        u64 iter = 0; u32 w_acc = 0, w_feas = 0;

        while (true) {
            if ((iter & 2047ULL) == 0ULL) {
                double now_s = elapsed_sec();
                if (now_s >= stage_end_sec || now_s >= time_limit) break;
                double prog = std::min(1.0, (now_s - sa_start) / sa_bud);
                T = T0 * std::pow(tratio, prog); inv_T = 1.0 / T; cut = -12.0 * T;
                if ((iter & tau_mask) == 0ULL) {
                    auto tw0 = std::chrono::steady_clock::now();
                    tau_w = use_stack_tau ? compute_weak_edge_threshold_stack(pi, inv_qg) : compute_weak_edge_threshold_heap(pi, inv_qg);
                    os.tau_w_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tw0).count();
                }
                if (use_osc) {
                    if (w_acc > 0) {
                        double fr = (double)w_feas / w_acc;
                        if (fr < 0.50) lam_B = std::min(500.0, lam_B * 1.25);
                        else if (fr > 0.85 && rho_B > 0.70 && prog < 0.88) lam_B = std::max(1.0, lam_B * 0.85);
                    } else if (cur.cost > B) lam_B = std::min(500.0, lam_B * 1.25);
                    w_acc = 0; w_feas = 0;
                    if (prog < 0.88) { eps = eps_init * (1.0 - prog / 0.88); cost_cap = B + (i64)((double)B * eps); mu_B = 0.5 * T; }
                    else {
                        eps = 0.0; cost_cap = B; mu_B = 0.0;
                        if (!tightened) {
                            tightened = true;
                            if (cur.cost > B) {
                                if (!repair_cost_only(pi, pos, cur, rng, 0.012)) {
                                    if (best_m.F > -1e90 && best_m.cost <= B) { pi = best_pi; cur = best_m; }
                                    else { pi = fb_pi; cur = fb_m; }
                                    build_pos(pi, pos, N);
                                } else if (cur.F > best_m.F + 1e-13) {
                                    EvalMetrics ex = evaluate_exact(pi);
                                    if (ex.cost <= B && ex.F > best_m.F) { best_m = ex; best_pi = pi; }
                                    cur = ex;
                                }
                                cur_qg = std::max(1e-12, Q_sum + cur.G_int * 1e-3); inv_qg = 1.0 / cur_qg;
                            }
                        }
                    }
                    cur_pen = cost_pen(cur.cost); cur_eff = cur.F - cur_pen;
                }
                if (iter > 0 && (iter & 4095ULL) == 0ULL) {
                    double sc[NOPS], ss = 0.0;
                    for (int i = 0; i < NOPS; ++i) {
                        sc[i] = (double)(op_acc[i] + 5U * op_imp[i] + 1U) / (double)(op_try[i] + 16U);
                        ss += sc[i]; op_try[i] = op_acc[i] = op_imp[i] = 0;
                    }
                    if (ss > 0.0) { for (int i = 0; i < NOPS; ++i) op_w[i] = std::max(floors[i], 0.75 * op_w[i] + 0.25 * (sc[i] / ss)); rebuild_cdf(); }
                }
            }
            ++iter;
            i64 dC = 0, dG = 0, dE = 0; bool ok = false;
            int mtype = 0, ma = 0, mb = 0, mL1 = 0, mL2 = 0;
            u32 rop = rng.next_u32(1024); int oid = 0;
            while (oid < NOPS - 1 && rop >= cdf[oid]) ++oid;
            ++op_try[oid]; ++os.try_c[oid];

            if (oid == 0) { ma = rng.next_range(1, N - 1); mtype = 1; ok = eval_adj_swap(pi, ma, dC, dG, dE); }
            else if (oid == 1) {
                int u = rng.next_range(1, N); bool u_fix = (L[u] == Rb[u]), out_d = (rng.next_u32(2) == 0);
                const auto& cl = out_d ? cand_out[u] : cand_in[u];
                if (!cl.empty()) {
                    int v = cl[rng.next_u32(cl.size())], a = pos[u], p = pos[v]; u32 sub = rng.next_u32(100);
                    if (!u_fix) {
                        if (out_d) {
                            if (sub < 55) { int b = (a < p) ? (p - 1) : p; if (b != a) { mtype = 2; ma = a; mb = b; ok = eval_insertion(pi, ma, mb, dC, dG, dE); } }
                            else if (sub < 80) { int Lb = rng.next_range(2, 4), bs = a - Lb + 1; if (bs >= 1 && (p < bs || p > a)) { int b = (a < p) ? (p - Lb) : p; if (b != bs && b >= 1 && b + Lb - 1 <= N) { mtype = 3; ma = bs; mL1 = Lb; mb = b; ok = eval_or_opt(pi, ma, mL1, mb, dC, dG, dE); } } }
                            else if (p > 1) { int tp = p - 1; if (a != tp && a != p) { ma = std::min(a, tp); mb = std::max(a, tp); mtype = (mb == ma + 1) ? 1 : 5; ok = (mtype == 1) ? eval_adj_swap(pi, ma, dC, dG, dE) : eval_general_swap(pi, ma, mb, dC, dG, dE); } }
                        } else {
                            if (sub < 55) { int b = (a < p) ? p : (p + 1); if (b != a && b <= N) { mtype = 2; ma = a; mb = b; ok = eval_insertion(pi, ma, mb, dC, dG, dE); } }
                            else if (sub < 80) { int Lb = rng.next_range(2, 4); if (a + Lb - 1 <= N && (p < a || p > a + Lb - 1)) { int b = (a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1); if (b != a && b >= 1 && b + Lb - 1 <= N) { mtype = 3; ma = a; mL1 = Lb; mb = b; ok = eval_or_opt(pi, ma, mL1, mb, dC, dG, dE); } } }
                            else if (p < N) { int tp = p + 1; if (a != tp && a != p) { ma = std::min(a, tp); mb = std::max(a, tp); mtype = (mb == ma + 1) ? 1 : 5; ok = (mtype == 1) ? eval_adj_swap(pi, ma, dC, dG, dE) : eval_general_swap(pi, ma, mb, dC, dG, dE); } }
                        }
                    } else if (L[v] < Rb[v]) {
                        int tp = out_d ? (a + 1) : (a - 1);
                        if (tp >= 1 && tp <= N && p != tp) {
                            bool ss = out_d ? (p > a) : (p < a);
                            if (ss && sub < 65) { mtype = 2; ma = p; mb = tp; ok = eval_insertion(pi, ma, mb, dC, dG, dE); }
                            else { ma = std::min(p, tp); mb = std::max(p, tp); mtype = (mb == ma + 1) ? 1 : 5; ok = (mtype == 1) ? eval_adj_swap(pi, ma, dC, dG, dE) : eval_general_swap(pi, ma, mb, dC, dG, dE); }
                        }
                    }
                }
            } else if (oid == 2) {
                int u = movable_nodes[rng.next_u32(nm)], a = pos[u], lo = L[u], hi = Rb[u];
                if (iter & 1ULL) { lo = std::max(lo, a - 24); hi = std::min(hi, a + 24); }
                if (lo < hi) { int b = rng.next_range(lo, hi - 1); if (b >= a) ++b; mtype = 2; ma = a; mb = b; ok = eval_insertion(pi, ma, mb, dC, dG, dE); }
            } else if (oid == 3) {
                int Lb = rng.next_range(2, 5), a = rng.next_range(1, N - Lb + 1), lo = 1, hi = N - Lb + 1;
                for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = std::max(lo, L[w] - i); hi = std::min(hi, Rb[w] - i); }
                if (iter & 1ULL) { lo = std::max(lo, a - 32); hi = std::min(hi, a + 32); }
                if (lo < hi) { int b = rng.next_range(lo, hi - 1); if (b >= a) ++b; mtype = 3; ma = a; mL1 = Lb; mb = b; ok = eval_or_opt(pi, ma, mL1, mb, dC, dG, dE); }
            } else if (oid == 4) {
                int a = 1, Lb = 1; find_weak_chain(pi, rng.next_range(1, N), tau_w, inv_qg, std::min(MAX_CHAIN, N - 1), a, Lb);
                if (Lb >= 2 && Lb < N) {
                    int lo = 1, hi = N - Lb + 1;
                    for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = std::max(lo, L[w] - i); hi = std::min(hi, Rb[w] - i); }
                    if (lo < hi) {
                        int b = a;
                        if (rng.next_u32(2) == 0) {
                            bool ue = (rng.next_u32(2) == 0); const auto& cl = ue ? cand_out[pi[a + Lb - 1]] : cand_in[pi[a]];
                            if (!cl.empty()) { int p = pos[cl[rng.next_u32(cl.size())]]; if (p < a || p > a + Lb - 1) b = ue ? ((a + Lb - 1 < p) ? (p - Lb) : p) : ((a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1)); }
                        }
                        if (b == a || b < lo || b > hi) {
                            int wlo = std::max(lo, a - 48), whi = std::min(hi, a + 48);
                            int rlo = (wlo < whi) ? wlo : lo, rhi = (wlo < whi) ? whi : hi;
                            b = rng.next_range(rlo, rhi - 1); if (b >= a) ++b;
                        }
                        if (b != a && b >= lo && b <= hi) { mtype = 3; ma = a; mL1 = Lb; mb = b; ok = eval_or_opt(pi, ma, mL1, mb, dC, dG, dE); }
                    }
                }
            } else if (oid == 5) {
                if (rng.next_u32(100) < 60) {
                    int L1 = rng.next_range(1, 4), mn2 = (L1 == 1) ? 2 : 1, L2 = rng.next_range(mn2, 4);
                    int a = rng.next_range(1, N - L1 - L2 + 1);
                    mtype = 4; ma = a; mL1 = L1; mL2 = L2; ok = eval_block_swap(pi, ma, mL1, mL2, dC, dG, dE);
                } else {
                    int k = rng.next_range(1, N - 1), l1 = k, r2 = k + 1;
                    while (l1 > 1 && (k - l1 + 1) < 12 && edge_weight_combined(pi[l1 - 1], pi[l1], inv_qg) > tau_w) --l1;
                    while (r2 < N && (r2 - k) < 12 && edge_weight_combined(pi[r2], pi[r2 + 1], inv_qg) > tau_w) ++r2;
                    int L1 = k - l1 + 1, L2 = r2 - k;
                    if (L1 + L2 >= 3 && L1 + L2 <= MAX_CHAIN) { mtype = 4; ma = l1; mL1 = L1; mL2 = L2; ok = eval_block_swap(pi, ma, mL1, mL2, dC, dG, dE); }
                }
            } else {
                int u = movable_nodes[rng.next_u32(nm)], a = pos[u];
                int b = rng.next_range(L[u], Rb[u] - 1); if (b >= a) ++b;
                ma = std::min(a, b); mb = std::max(a, b); mtype = (mb == ma + 1) ? 1 : 5;
                ok = (mtype == 1) ? eval_adj_swap(pi, ma, dC, dG, dE) : eval_general_swap(pi, ma, mb, dC, dG, dE);
            }

            if (!ok) continue;
            i64 nc = cur.cost + dC;
            if (nc > cost_cap) continue;
            double dG_d = dG * 1e-3, np = cost_pen(nc);
            if (cur_qg + dG_d > 1e-12) {
                double ub = dG_d * inv_qg - dC * inv_B - dE * 2e-6 - np + cur_pen;
                if (ub <= cut) continue;
            }
            i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
            double nraw = calc_F(nc, nG, nE), neff = nraw - np, dF_eff = neff - cur_eff;
            if (dF_eff >= 0.0 || (dF_eff > cut && rng.next_double() < std::exp(dF_eff * inv_T))) {
                if (mtype == 1) apply_swap(pi, pos, ma, ma + 1);
                else if (mtype == 2) apply_insertion(pi, pos, ma, mb);
                else if (mtype == 3) apply_or_opt(pi, pos, ma, mL1, mb);
                else if (mtype == 4) apply_block_swap(pi, pos, ma, mL1, mL2);
                else apply_swap(pi, pos, ma, mb);
                cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nraw;
                cur_pen = np; cur_eff = neff;
                cur_qg = std::max(1e-12, Q_sum + nG * 1e-3); inv_qg = 1.0 / cur_qg;
                ++op_acc[oid]; ++os.acc_c[oid];
                if (dF_eff > 1e-12) { ++op_imp[oid]; ++os.imp_c[oid]; }
                if (use_osc) { ++w_acc; if (nc <= B) ++w_feas; }
                if (nc <= B && nraw > best_m.F + 1e-13) {
                    EvalMetrics ex = evaluate_exact(pi);
                    if (ex.cost <= B && ex.F > best_m.F) { best_m = ex; best_pi = pi; ++op_imp[oid]; ++os.imp_c[oid]; }
                    cur = ex; cur_pen = cost_pen(cur.cost); cur_eff = cur.F - cur_pen;
                    cur_qg = std::max(1e-12, Q_sum + cur.G_int * 1e-3); inv_qg = 1.0 / cur_qg;
                }
            }
        }
        os.tot_iter = iter;
        os.sa_ms = (elapsed_sec() - sa_start) * 1000.0;
        double sw = 0; for (int i = 0; i < NOPS; ++i) sw += op_w[i];
        for (int i = 0; i < NOPS; ++i) os.final_w[i] = op_w[i] / sw;
        return os;
    }

    double polish_hill_climb(Vi& best_pi, EvalMetrics& best_m) const {
        double t0 = elapsed_sec();
        Vi pi = best_pi, pos;
        EvalMetrics cur = evaluate_exact(pi);
        if (cur.cost > data.B) return 0.0;
        build_pos(pi, pos, N);
        i64 B = data.B; bool improved = true;
        auto accept = [&](i64 dC, i64 dG, i64 dE) -> bool {
            if (cur.cost + dC > B) return false;
            double nF = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
            if (nF > cur.F + 1e-13) { cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nF; improved = true; return true; }
            return false;
        };
        auto try_ins = [&](int a, int b) -> bool { i64 dC = 0, dG = 0, dE = 0; if (eval_insertion(pi, a, b, dC, dG, dE) && accept(dC, dG, dE)) { apply_insertion(pi, pos, a, b); return true; } return false; };
        auto try_swp = [&](int a, int b) -> bool { i64 dC = 0, dG = 0, dE = 0; if (eval_general_swap(pi, a, b, dC, dG, dE) && accept(dC, dG, dE)) { apply_swap(pi, pos, std::min(a, b), std::max(a, b)); return true; } return false; };
        auto try_or = [&](int a, int Lb, int b) -> bool { i64 dC = 0, dG = 0, dE = 0; if (eval_or_opt(pi, a, Lb, b, dC, dG, dE) && accept(dC, dG, dE)) { apply_or_opt(pi, pos, a, Lb, b); return true; } return false; };
        u64 chk = 0;
        while (improved && elapsed_sec() < time_limit) {
            improved = false;
            for (int k = 1; k < N; ++k) { i64 dC = 0, dG = 0, dE = 0; if (eval_adj_swap(pi, k, dC, dG, dE) && accept(dC, dG, dE)) apply_swap(pi, pos, k, k + 1); }
            for (int u = 1; u <= N; ++u) {
                if ((++chk & 63ULL) == 0ULL && elapsed_sec() >= time_limit) break;
                bool um = (L[u] < Rb[u]);
                for (int v : cand_out[u]) {
                    int a = pos[u], p = pos[v]; if (a == p - 1) continue;
                    if (um) { if (try_ins(a, (a < p) ? (p - 1) : p)) continue; if (p > 1 && a != p - 1 && a != p) try_swp(a, p - 1); }
                    else if (L[v] < Rb[v] && a < N) { if (p > a) { if (!try_ins(p, a + 1)) try_swp(p, a + 1); } else try_swp(p, a + 1); }
                }
                for (int v : cand_in[u]) {
                    int a = pos[u], p = pos[v]; if (a == p + 1) continue;
                    if (um) { if (try_ins(a, (a < p) ? p : (p + 1))) continue; if (p < N && a != p + 1 && a != p) try_swp(a, p + 1); }
                    else if (L[v] < Rb[v] && a > 1) { if (p < a) { if (!try_ins(p, a - 1)) try_swp(p, a - 1); } else try_swp(p, a - 1); }
                }
            }
            for (int Lb = 2; Lb <= 4 && elapsed_sec() < time_limit; ++Lb) {
                for (int a = 1; a <= N - Lb + 1; ++a) {
                    if ((++chk & 63ULL) == 0ULL && elapsed_sec() >= time_limit) break;
                    bool done = false;
                    for (int v : cand_out[pi[a + Lb - 1]]) { int p = pos[v]; if (p >= a && p <= a + Lb - 1) continue; if (try_or(a, Lb, (a + Lb - 1 < p) ? (p - Lb) : p)) { done = true; break; } }
                    if (done) continue;
                    for (int v : cand_in[pi[a]]) { int p = pos[v]; if (p >= a && p <= a + Lb - 1) continue; if (try_or(a, Lb, (a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1))) break; }
                }
            }
            double inv_qg = 1.0 / std::max(10.0, Q_sum + cur.G_int * 1e-3);
            double tau_w = compute_weak_edge_threshold_stack(pi, inv_qg);
            for (int a = 1; a <= N && elapsed_sec() < time_limit;) {
                int r = a;
                while (r < N && (r - a + 1) < std::min(MAX_CHAIN, N - 1) && edge_weight_combined(pi[r], pi[r + 1], inv_qg) > tau_w) ++r;
                int Lb = r - a + 1;
                if (Lb >= 2 && Lb < N) {
                    int lo = 1, hi = N - Lb + 1;
                    for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = std::max(lo, L[w] - i); hi = std::min(hi, Rb[w] - i); }
                    bool sh = false;
                    for (int v : cand_out[pi[r]]) { int p = pos[v]; if (p >= a && p <= r) continue; int b = (r < p) ? (p - Lb) : p; if (b >= lo && b <= hi && try_or(a, Lb, b)) { sh = true; break; } }
                    if (!sh && Lb >= 5) for (int b = std::max(lo, a - 40); b <= std::min(hi, a + 40); ++b) if (b != a && try_or(a, Lb, b)) break;
                }
                a = r + 1;
            }
            for (int p = 1; p <= N - 2; ++p) {
                if ((++chk & 63ULL) == 0ULL && elapsed_sec() >= time_limit) break;
                for (int L1 = 1; L1 <= 4; ++L1) for (int L2 = 1; L2 <= 4; ++L2) {
                    if (L1 + L2 < 3 || p + L1 + L2 - 1 > N) continue;
                    i64 dC = 0, dG = 0, dE = 0;
                    if (eval_block_swap(pi, p, L1, L2, dC, dG, dE) && accept(dC, dG, dE)) apply_block_swap(pi, pos, p, L1, L2);
                }
            }
            for (int a = 1; a < N; ++a) {
                if ((++chk & 63ULL) == 0ULL && elapsed_sec() >= time_limit) break;
                int bm = std::min({N, a + 40, Rb[pi[a]]});
                for (int b = a + 2; b <= bm; ++b) if (try_swp(a, b)) break;
            }
            cur = evaluate_exact(pi);
            if (cur.cost <= B && cur.F > best_m.F) { best_m = cur; best_pi = pi; }
        }
        return (elapsed_sec() - t0) * 1000.0;
    }

    // Parameterized Window DP up to K=12!
    WdpStats window_dp_sweep(Vi& best_pi, EvalMetrics& best_m, int K_req, int max_passes = 2, int step_div = 3, bool ignore_tl = false) const {
        WdpStats st;
        auto t0 = std::chrono::steady_clock::now();
        int K = std::min(N, std::min(12, K_req));
        Vi pi = best_pi;
        EvalMetrics cur = evaluate_exact(pi);
        double pts0 = calc_pts(cur);
        if (cur.cost > data.B) return st;

        std::vector<i64> pref_T(N + 2, 0), mask_T(1 << K, 0);
        auto rebuild_pref = [&]() { i64 t = data.L0; for (int k = 1; k <= N; ++k) { pref_T[k] = t; t += data.O[pi[k]]; } };
        rebuild_pref();
        int full = (1 << K) - 1;
        std::vector<double> dp((1 << K) * K, -1e100);
        std::vector<int8_t> par((1 << K) * K, -1);
        Vi popcnt(1 << K, 0);
        for (int m = 1; m <= full; ++m) popcnt[m] = popcnt[m >> 1] + (m & 1);
        const u32* sr = SR.data();
        int step = std::max(1, K / step_div);
        const int last_p = N - K + 1;
        const double mults[7] = {1.0, 2.0, 5.0, 12.0, 30.0, 80.0, 250.0};

        for (int pass = 0; pass < max_passes && (ignore_tl || elapsed_sec() < time_limit); ++pass) {
            bool any_imp = false;
            for (int p = 1; p <= last_p; ) {
                if (!ignore_tl && elapsed_sec() >= time_limit) break;
                int nd[12], am[12] = {0};
                bool all_fix = true;
                for (int i = 0; i < K; ++i) { nd[i] = pi[p + i]; if (L[nd[i]] < Rb[nd[i]]) all_fix = false; }
                if (!all_fix) {
                    ++st.windows;
                    if (has_dag) for (int i = 0; i < K; ++i) for (int j = 0; j < K; ++j) if (i != j && anc[nd[i]].test(nd[j])) am[i] |= (1 << j);
                    i64 Tp = pref_T[p], cur_wc = 0, tt = Tp;
                    for (int i = 0; i < K; ++i) { int u = nd[i]; cur_wc += data.p_in[u] * tt + data.p_out[u] * data.O[u]; tt += data.O[u]; }
                    i64 max_wc = cur_wc + (data.B - cur.cost);
                    int pnd = pi[p - 1], nnd = pi[p + K];
                    double inv_qg = 1.0 / std::max(10.0, Q_sum + cur.G_int * 1e-3);
                    double we[12][12], wp[12], wn[12];
                    auto ew = [&](int a, int b) -> double { u32 pk = sr[a * stride + b]; return (pk >> 10U) * (1e-3 * inv_qg) - (pk & 1023U) * 2e-6; };
                    for (int i = 0; i < K; ++i) {
                        wp[i] = (pnd > 0) ? ew(pnd, nd[i]) : 0.0;
                        wn[i] = (nnd > 0) ? ew(nd[i], nnd) : 0.0;
                        for (int j = 0; j < K; ++j) we[i][j] = (i == j) ? 0.0 : ew(nd[i], nd[j]);
                    }
                    mask_T[0] = Tp;
                    for (int m = 1; m <= full; ++m) { int b = __builtin_ctz((unsigned)m); mask_T[m] = mask_T[m ^ (1 << b)] + data.O[nd[b]]; }
                    for (int mi = 0; mi < 7; ++mi) {
                        ++st.dp_calls;
                        double lam = mults[mi] * inv_B;
                        std::fill(dp.begin(), dp.end(), -1e100);
                        for (int i = 0; i < K; ++i) {
                            int u = nd[i];
                            if (am[i] == 0 && L[u] <= p && p <= Rb[u]) {
                                dp[(1 << i) * K + i] = wp[i] - (data.p_in[u] * Tp + data.p_out[u] * data.O[u]) * lam;
                                par[(1 << i) * K + i] = -1;
                            }
                        }
                        for (int m = 1; m < full; ++m) {
                            int bm = m * K; bool reach = false;
                            for (int l = 0; l < K; ++l) if (dp[bm + l] > -1e90) { reach = true; break; }
                            if (!reach) continue;
                            int pnext = p + popcnt[m]; i64 Tnow = mask_T[m];
                            for (int rem = full ^ m; rem;) {
                                int nxt = __builtin_ctz((unsigned)rem); rem ^= (1 << nxt);
                                int u = nd[nxt];
                                if ((am[nxt] & m) != am[nxt] || pnext < L[u] || pnext > Rb[u]) continue;
                                double cv = (data.p_in[u] * Tnow + data.p_out[u] * data.O[u]) * lam;
                                double bv = -1e100; int8_t bl = -1;
                                for (int mm = m; mm;) {
                                    int last = __builtin_ctz((unsigned)mm); mm ^= (1 << last);
                                    double pv = dp[bm + last]; if (pv <= -1e90) continue;
                                    double v = pv + we[last][nxt] - cv;
                                    if (v > bv) { bv = v; bl = (int8_t)last; }
                                }
                                if (bl >= 0) { int idx = (m | (1 << nxt)) * K + nxt; if (bv > dp[idx]) { dp[idx] = bv; par[idx] = bl; } }
                            }
                        }
                        double bend = -1e100; int blast = -1;
                        for (int l = 0; l < K; ++l) if (dp[full * K + l] > -1e90) {
                            double v = dp[full * K + l] + wn[l]; if (v > bend) { bend = v; blast = l; }
                        }
                        if (blast < 0) break;
                        int ord[12];
                        for (int i = K - 1, cm = full, cl = blast; i >= 0; --i) { ord[i] = nd[cl]; int pl = par[cm * K + cl]; cm ^= (1 << cl); cl = pl; }
                        i64 nwc = 0, t2 = Tp;
                        for (int i = 0; i < K; ++i) { nwc += data.p_in[ord[i]] * t2 + data.p_out[ord[i]] * data.O[ord[i]]; t2 += data.O[ord[i]]; }
                        if (nwc <= max_wc) {
                            i64 og = 0, oe = 0, ng = 0, ne = 0;
                            auto ae = [&](int u, int v, i64& g, i64& e) { u32 pk = sr[u * stride + v]; g += pk >> 10U; e += pk & 1023U; };
                            ae(pnd, nd[0], og, oe); ae(pnd, ord[0], ng, ne);
                            for (int i = 0; i + 1 < K; ++i) { ae(nd[i], nd[i + 1], og, oe); ae(ord[i], ord[i + 1], ng, ne); }
                            ae(nd[K - 1], nnd, og, oe); ae(ord[K - 1], nnd, ng, ne);
                            i64 nc = cur.cost + (nwc - cur_wc), nG = cur.G_int + (ng - og), nE = cur.E_int + (ne - oe);
                            double nF = calc_F(nc, nG, nE);
                            if (nc <= data.B && nF > cur.F + 1e-12) {
                                for (int i = 0; i < K; ++i) pi[p + i] = ord[i];
                                cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nF;
                                rebuild_pref(); any_imp = true; ++st.imps;
                            }
                            break;
                        }
                    }
                }
                if (p == last_p) break;
                p = std::min(last_p, p + step);
            }
            if (!any_imp) break;
        }
        EvalMetrics ex = evaluate_exact(pi);
        if (ex.cost <= data.B && ex.F > best_m.F) { best_m = ex; best_pi = pi; }
        st.delta_pts = calc_pts(best_m) - pts0;
        st.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return st;
    }

    void perturb_solution(Vi& pi, EvalMetrics& cur, Xoshiro256SS& rng) const {
        Vi pos; build_pos(pi, pos, N);
        i64 B = data.B, cap = (rho_B >= 0.65) ? (B + B / 40) : B;
        int nm = (int)movable_nodes.size();
        if (rng.next_u32(2) == 0) {
            double inv_qg = 1.0 / std::max(10.0, Q_sum + cur.G_int * 1e-3);
            double tau_w = compute_weak_edge_threshold_stack(pi, inv_qg);
            int kicks = rng.next_range(3, 6), done = 0;
            for (int tr = 0; tr < 256 && done < kicks; ++tr) {
                i64 dC = 0, dG = 0, dE = 0; u32 t = rng.next_u32(100);
                if (t < 40) {
                    int a = 1, Lb = 1; find_weak_chain(pi, rng.next_range(1, N), tau_w, inv_qg, std::min(16, N - 1), a, Lb);
                    if (Lb >= 2 && Lb < N) {
                        int lo = 1, hi = N - Lb + 1;
                        for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = std::max(lo, L[w] - i); hi = std::min(hi, Rb[w] - i); }
                        if (lo < hi) {
                            int rlo = std::max(lo, a - 40), rhi = std::min(hi, a + 40);
                            int b = rng.next_range(rlo, std::max(rlo, rhi - 1)); if (b >= a && b < rhi) ++b;
                            if (b != a && eval_or_opt(pi, a, Lb, b, dC, dG, dE) && cur.cost + dC <= cap) {
                                apply_or_opt(pi, pos, a, Lb, b); cur.cost += dC; cur.G_int += dG; cur.E_int += dE; ++done;
                            }
                        }
                    }
                } else if (t < 70) {
                    int L1 = rng.next_range(1, 4), L2 = rng.next_range(1, 4), a = rng.next_range(1, N - L1 - L2 + 1);
                    if (eval_block_swap(pi, a, L1, L2, dC, dG, dE) && cur.cost + dC <= cap) {
                        apply_block_swap(pi, pos, a, L1, L2); cur.cost += dC; cur.G_int += dG; cur.E_int += dE; ++done;
                    }
                } else {
                    int u = movable_nodes[rng.next_u32(nm)], a = pos[u], lo = std::max(L[u], a - 28), hi = std::min(Rb[u], a + 28);
                    if (lo < hi) {
                        int b = rng.next_range(lo, hi - 1); if (b >= a) ++b;
                        int ma = std::min(a, b), mb = std::max(a, b);
                        if (eval_general_swap(pi, ma, mb, dC, dG, dE) && cur.cost + dC <= cap) {
                            apply_swap(pi, pos, ma, mb); cur.cost += dC; cur.G_int += dG; cur.E_int += dE; ++done;
                        }
                    }
                }
            }
        } else {
            int hi = std::min(12, nm), lo = std::min(4, hi), m = std::clamp(N / 30, lo, hi);
            std::vector<std::pair<double, int>> wl; wl.reserve(nm);
            double inv_qg = 1.0 / std::max(10.0, Q_sum + cur.G_int * 1e-3);
            for (int u : movable_nodes) {
                int a = pos[u]; u32 p1 = SR[pi[a - 1] * stride + u], p2 = SR[u * stride + pi[a + 1]];
                double wloc = ((p1 >> 10U) + (p2 >> 10U)) * (1e-3 * inv_qg) - ((p1 & 1023U) + (p2 & 1023U)) * 2e-6;
                wl.push_back({wloc + rng.next_double() * (35.0 * inv_qg), u});
            }
            size_t km = std::min<size_t>(wl.size(), m);
            std::partial_sort(wl.begin(), wl.begin() + km, wl.end());
            for (size_t i = 0; i < km; ++i) {
                int u = wl[i].second, a = pos[u], best_b = -1; double best_F = -1e100; i64 bdC = 0, bdG = 0, bdE = 0;
                auto try_b = [&](int b) {
                    if (b == a || b < L[u] || b > Rb[u]) return;
                    i64 dC = 0, dG = 0, dE = 0;
                    if (eval_insertion(pi, a, b, dC, dG, dE) && cur.cost + dC <= cap) {
                        double f = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
                        if (f > best_F) { best_F = f; best_b = b; bdC = dC; bdG = dG; bdE = dE; }
                    }
                };
                for (int v : cand_out[u]) { int p = pos[v]; try_b((a < p) ? (p - 1) : p); }
                for (int v : cand_in[u]) { int p = pos[v]; try_b((a < p) ? p : (p + 1)); }
                if (best_b != -1) { apply_insertion(pi, pos, a, best_b); cur.cost += bdC; cur.G_int += bdG; cur.E_int += bdE; }
            }
        }
        cur.F = calc_F(cur.cost, cur.G_int, cur.E_int);
    }

    // 2-opt segment reversal diagnostic on a converged solution
    struct TwoOptDiag { int total_seg = 0, valid_seg = 0, imp_seg = 0; double best_gain_pts = 0.0; };
    TwoOptDiag probe_2opt(const Vi& pi, const EvalMetrics& cur) const {
        TwoOptDiag r;
        double pts0 = calc_pts(cur);
        for (int a = 1; a <= N - 2; ++a) {
            int max_b = std::min(N, a + 20);
            for (int b = a + 2; b <= max_b; ++b) {
                ++r.total_seg;
                bool ok = true;
                for (int k = a; k <= b; ++k) {
                    int np = a + b - k, u = pi[k];
                    if (np < L[u] || np > Rb[u]) { ok = false; break; }
                }
                if (!ok) continue;
                if (has_dag) {
                    for (int i = a; i < b && ok; ++i) {
                        const auto& di = desc[pi[i]];
                        for (int j = i + 1; j <= b; ++j) if (di.test(pi[j])) { ok = false; break; }
                    }
                }
                if (!ok) continue;
                ++r.valid_seg;
                // Evaluate reversed segment
                i64 dC = 0;
                for (int i = a; i < b; ++i)
                    for (int j = i + 1; j <= b; ++j)
                        dC += data.O[pi[j]] * data.p_in[pi[i]] - data.O[pi[i]] * data.p_in[pi[j]];
                if (cur.cost + dC > data.B) continue;
                i64 og = 0, oe = 0, ng = 0, ne = 0;
                auto ae = [&](int u, int v, i64& g, i64& e) { u32 pk = SR[u * stride + v]; g += pk >> 10U; e += pk & 1023U; };
                ae(pi[a - 1], pi[a], og, oe); ae(pi[a - 1], pi[b], ng, ne);
                for (int k = a; k < b; ++k) { ae(pi[k], pi[k + 1], og, oe); ae(pi[k + 1], pi[k], ng, ne); }
                ae(pi[b], pi[b + 1], og, oe); ae(pi[a], pi[b + 1], ng, ne);
                EvalMetrics nm = {cur.cost + dC, cur.G_int + (ng - og), cur.E_int + (ne - oe), 0.0};
                nm.F = calc_F(nm.cost, nm.G_int, nm.E_int);
                if (nm.F > cur.F + 1e-12) {
                    ++r.imp_seg;
                    r.best_gain_pts = std::max(r.best_gain_pts, calc_pts(nm) - pts0);
                }
            }
        }
        return r;
    }

    // Directed edge distance: 1 - |E(a) cap E(b)| / (N-1)
    double edge_dist(const Vi& a, const Vi& b) const {
        Vi nxt_a(N + 1, 0);
        for (int k = 1; k < N; ++k) nxt_a[a[k]] = a[k + 1];
        int same = 0;
        for (int k = 1; k < N; ++k) if (nxt_a[b[k]] == b[k + 1]) ++same;
        return 1.0 - (double)same / std::max(1, N - 1);
    }

    // Prototype Path Relinking from A toward B (preserving DAG + [L, R] + budget)
    bool path_relink(const Vi& A, const Vi& B, Vi& best_out, EvalMetrics& best_m) const {
        Vi pi = A, pos, posB;
        build_pos(pi, pos, N); build_pos(B, posB, N);
        EvalMetrics cur = evaluate_exact(pi);
        double start_best = best_m.F;
        bool improved = false;
        // Up to N steps: pick element with pos[u] != posB[u] whose move toward posB[u] gives best feasible F
        for (int step = 0; step < N; ++step) {
            int best_type = 0, ba = 0, bb = 0;
            double best_F = -1e100;
            i64 bdC = 0, bdG = 0, bdE = 0;
            // Sample / check mismatched positions
            int mismatches = 0;
            for (int k = 1; k <= N; ++k) {
                int u = B[k];
                int a = pos[u];
                if (a == k) continue;
                ++mismatches;
                i64 dC = 0, dG = 0, dE = 0;
                if (eval_insertion(pi, a, k, dC, dG, dE) && cur.cost + dC <= data.B) {
                    double f = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
                    if (f > best_F) { best_F = f; best_type = 1; ba = a; bb = k; bdC = dC; bdG = dG; bdE = dE; }
                }
                if (eval_general_swap(pi, std::min(a, k), std::max(a, k), dC, dG, dE) && cur.cost + dC <= data.B) {
                    double f = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
                    if (f > best_F) { best_F = f; best_type = 2; ba = std::min(a, k); bb = std::max(a, k); bdC = dC; bdG = dG; bdE = dE; }
                }
            }
            if (mismatches <= 2 || best_type == 0) break;
            if (best_type == 1) apply_insertion(pi, pos, ba, bb);
            else apply_swap(pi, pos, ba, bb);
            cur.cost += bdC; cur.G_int += bdG; cur.E_int += bdE; cur.F = best_F;
            if (cur.cost <= data.B && cur.F > best_m.F + 1e-12 && pi != A && pi != B) {
                best_m = cur; best_out = pi; improved = true;
            }
        }
        return improved && best_m.F > start_best + 1e-12;
    }
};

int main() {
    // 10 representative tests covering all 5 families, heavy emphasis on N >= 350 and all 5 N=500 tests
    const std::vector<std::string> tests = {
        "tests/generated/test_02_gain_n295.in",
        "tests/generated/test_04_gain_n440.in",
        "tests/generated/test_05_gain_n500.in",
        "tests/generated/test_08_tight_budget_n350.in",
        "tests/generated/test_10_tight_budget_n500.in",
        "tests/generated/test_14_risk_n460.in",
        "tests/generated/test_15_risk_n500.in",
        "tests/generated/test_19_dense_dag_n430.in",
        "tests/generated/test_20_dense_dag_n500.in",
        "tests/generated/test_25_mixed_n500.in"
    };

    std::printf("=== SIDE EFFECTS (b) & (c) + LEVER 3 (WDP K=10/11/12 & 2-OPT): INSTRUMENTED v03_fix PROFILE ===\n");
    std::printf("%-28s | %3s | %5s %5s %6s %5s %5s | %6s %4s | %3s %5s %5s %5s | %7s | %6s | %5s\n",
                "Test", "N", "Pre", "Tourn", "DeepSA", "Pol0", "Wdp0", "kIt/s", "tau%", "ILS", "iSA", "iPol", "iWdp", "Pts_v3f", "2opt%", "2imp");

    u64 agg_try[7] = {0}, agg_acc[7] = {0}, agg_imp[7] = {0};
    double agg_w[7] = {0};
    int n_prof = 0;

    struct SavedSol { std::string fn; ProblemData d; Vi pi; EvalMetrics m; };
    std::vector<SavedSol> saved;

    for (const auto& path : tests) {
        std::string fn = std::filesystem::path(path).filename().string();
        ProblemData d = read_file_instance(path);
        InstCtx ctx(d);
        ctx.t_start = std::chrono::steady_clock::now();
        ctx.preprocess(false);
        double t_pre = ctx.elapsed_sec() * 1000.0;

        Xoshiro256SS rng(0x20262291CAFEBEEFULL);
        std::vector<std::pair<Vi, EvalMetrics>> pool;
        Vi best_pi; EvalMetrics best_m; bool has_v = false;
        for (int m = 0; m < 30; ++m) {
            Vi c = ctx.build_constructive(m, rng);
            int vi = ctx.compute_interval_violation(c);
            EvalMetrics em = ctx.evaluate_exact(c);
            if (vi == 0 && em.cost <= d.B) {
                if (!has_v || em.F > best_m.F) { has_v = true; best_pi = c; best_m = em; }
                pool.push_back({std::move(c), em});
            }
        }
        double t_t0 = ctx.elapsed_sec();
        // Tournament (exact v03_fix logic)
        std::vector<size_t> tidx;
        if (!pool.empty()) {
            size_t bf = 0; for (size_t i = 1; i < pool.size(); ++i) if (pool[i].second.F > pool[bf].second.F) bf = i;
            tidx.push_back(bf);
            size_t bc = bf; for (size_t i = 0; i < pool.size(); ++i) if (pool[i].first != pool[bf].first && (bc == bf || pool[i].second.cost < pool[bc].second.cost)) bc = i;
            if (bc != bf) tidx.push_back(bc);
            size_t bg = bf; for (size_t i = 0; i < pool.size(); ++i) { bool dup = false; for (size_t id : tidx) if (pool[i].first == pool[id].first) dup = true; if (!dup && (bg == bf || pool[i].second.G_int > pool[bg].second.G_int)) bg = i; }
            if (bg != bf) tidx.push_back(bg);
        }
        double rem_tot = ctx.time_limit - ctx.elapsed_sec();
        if (tidx.size() >= 2 && rem_tot > 1.5) {
            double slot = std::min(0.28, (rem_tot * 0.22) / tidx.size());
            for (size_t id : tidx) {
                double se = std::min(ctx.time_limit - 1.2, ctx.elapsed_sec() + slot);
                Vi cpi = pool[id].first; EvalMetrics cm = pool[id].second;
                ctx.run_sa_stage(cpi, cm, best_pi, best_m, best_pi, best_m, rng, se, true, 1.2, false, 2047ULL);
            }
        }
        ctx.rebuild_candidates(best_m.G_int * 1e-3, false);
        double t_tourn = (ctx.elapsed_sec() - t_t0) * 1000.0;

        // Deep SA to 3.80s
        Vi cpi = best_pi; EvalMetrics cm = best_m;
        OpStats d_os = ctx.run_sa_stage(cpi, cm, best_pi, best_m, best_pi, best_m, rng, 3.80, true, 0.65, false, 2047ULL);
        for (int i = 0; i < 7; ++i) { agg_try[i] += d_os.try_c[i]; agg_acc[i] += d_os.acc_c[i]; agg_imp[i] += d_os.imp_c[i]; agg_w[i] += d_os.final_w[i]; }
        ++n_prof;

        double t_pol0 = ctx.polish_hill_climb(best_pi, best_m);
        WdpStats w0 = ctx.window_dp_sweep(best_pi, best_m, 10, 2, 3, false);

        // ILS loop
        int ils_rounds = 0, ils_imps = 0;
        double ils_sa_ms = 0, ils_pol_ms = 0, ils_wdp_ms = 0;
        while (ctx.elapsed_sec() < ctx.time_limit - 0.04) {
            ++ils_rounds;
            Vi wpi = best_pi; EvalMetrics wm = best_m;
            ctx.perturb_solution(wpi, wm, rng);
            Vi cbp; EvalMetrics cbm;
            if (wm.cost <= d.B) { cbp = wpi; cbm = wm; }
            double rem = ctx.time_limit - ctx.elapsed_sec();
            double sl = std::min(0.18, std::max(0.03, rem - 0.05));
            double se = std::min(ctx.time_limit - 0.03, ctx.elapsed_sec() + sl);
            if (se > ctx.elapsed_sec() + 0.01) {
                OpStats ios = ctx.run_sa_stage(wpi, wm, cbp, cbm, best_pi, best_m, rng, se, true, 0.35, false, 2047ULL);
                ils_sa_ms += ios.sa_ms;
            }
            if (cbm.F > -1e90 && cbm.cost <= d.B) {
                bool is_nb = (cbm.F > best_m.F);
                bool dist = is_nb || (cbp != best_pi);
                if (is_nb) { best_m = cbm; best_pi = cbp; ++ils_imps; }
                if (dist && cbm.F >= best_m.F - 0.015 && ctx.elapsed_sec() < ctx.time_limit - 0.01) {
                    ils_pol_ms += ctx.polish_hill_climb(cbp, cbm);
                    WdpStats iw = ctx.window_dp_sweep(cbp, cbm, 10, 2, 3, false);
                    ils_wdp_ms += iw.ms;
                    if (cbm.cost <= d.B && cbm.F > best_m.F) { best_m = cbm; best_pi = cbp; ++ils_imps; }
                }
            }
        }

        auto to2 = ctx.probe_2opt(best_pi, best_m);
        double kits = d_os.sa_ms > 0 ? (double)d_os.tot_iter / d_os.sa_ms : 0.0;
        double tau_pct = d_os.sa_ms > 0 ? 100.0 * d_os.tau_w_ms / d_os.sa_ms : 0.0;
        std::printf("%-28s | %3d | %5.0f %5.0f %6.0f %5.0f %5.0f | %6.1f %3.1f%% | %2d/%1d %4.0f %4.0f %4.0f | %7.4f | %5.1f%% | %4d\n",
                    fn.c_str(), d.N, t_pre, t_tourn, d_os.sa_ms, t_pol0, w0.ms,
                    kits, tau_pct, ils_rounds, ils_imps, ils_sa_ms, ils_pol_ms, ils_wdp_ms,
                    ctx.calc_pts(best_m), 100.0 * to2.valid_seg / std::max(1, to2.total_seg), to2.imp_seg);

        saved.push_back({fn, std::move(d), std::move(best_pi), best_m});
    }

    // Operator distribution table
    const char* op_names[7] = {"0:AdjSwap", "1:CandGuid", "2:RndIns", "3:OrOpt2-5", "4:WeakChain", "5:BlkSwap", "6:Gen2Swp"};
    std::printf("\n=== SIDE EFFECT (c): 7-OPERATOR DISTRIBUTION (AGGREGATED OVER 10 LARGE TESTS) ===\n");
    std::printf("%-12s | %10s | %10s | %8s | %8s | %10s | %7s\n", "Operator", "Tries", "Accepted", "AccRate%", "Improves", "Imp/10kTry", "EndWgt%");
    for (int i = 0; i < 7; ++i) {
        double ar = 100.0 * agg_acc[i] / std::max<u64>(1, agg_try[i]);
        double ir = 10000.0 * agg_imp[i] / std::max<u64>(1, agg_try[i]);
        std::printf("%-12s | %10llu | %10llu | %7.2f%% | %8llu | %10.2f | %6.2f%%\n",
                    op_names[i], (unsigned long long)agg_try[i], (unsigned long long)agg_acc[i],
                    ar, (unsigned long long)agg_imp[i], ir, 100.0 * agg_w[i] / n_prof);
    }

    // Heap vs Stack tau_w benchmark on N=500 (test_05_gain_n500)
    {
        std::printf("\n=== SIDE EFFECT (c) PART 2: compute_weak_edge_threshold HEAP (2048) vs STACK (8192) SPEEDUP ON N=500 ===\n");
        const auto& s = saved[2]; // test_05_gain_n500
        InstCtx ctx(s.d); ctx.preprocess(true);
        for (int mode = 0; mode < 2; ++mode) {
            ctx.t_start = std::chrono::steady_clock::now(); ctx.time_limit = 1.5;
            Vi pi = s.pi, bp = s.pi; EvalMetrics cm = s.m, bm = s.m;
            Xoshiro256SS rng(12345ULL);
            OpStats os = ctx.run_sa_stage(pi, cm, bp, bm, bp, bm, rng, 1.0, true, 0.5, mode == 1, mode == 1 ? 8191ULL : 2047ULL);
            std::printf("  Mode %s: iters=%llu, kIter/s=%.2f, tau_w_time=%.2fms (%.2f%% of SA)\n",
                        mode == 0 ? "HEAP(2048) " : "STACK(8192)", (unsigned long long)os.tot_iter,
                        (double)os.tot_iter / os.sa_ms, os.tau_w_ms, 100.0 * os.tau_w_ms / os.sa_ms);
        }
    }

    // Lever 3: Window DP K=10, 11, 12 timing & gain on all 5 N=500 tests
    std::printf("\n=== LEVER 3: WINDOW DP K=10 vs K=11 vs K=12 TIMING & GAIN ON N=500 TESTS (1 PASS) ===\n");
    std::printf("%-28s | %15s | %15s | %15s | %15s\n", "Test (N=500)", "K=10 (st=3)", "K=11 (st=3)", "K=12 (st=4)", "K=12 (st=6)");
    for (const auto& s : saved) {
        if (s.d.N != 500) continue;
        InstCtx ctx(s.d); ctx.preprocess(true);
        Vi p10 = s.pi, p11 = s.pi, p12a = s.pi, p12b = s.pi;
        EvalMetrics m10 = s.m, m11 = s.m, m12a = s.m, m12b = s.m;
        WdpStats w10 = ctx.window_dp_sweep(p10, m10, 10, 1, 3, true);
        WdpStats w11 = ctx.window_dp_sweep(p11, m11, 11, 1, 3, true);
        WdpStats w12a = ctx.window_dp_sweep(p12a, m12a, 12, 1, 3, true);
        WdpStats w12b = ctx.window_dp_sweep(p12b, m12b, 12, 1, 2, true);
        std::printf("%-28s | %5.0fms %+6.4f | %5.0fms %+6.4f | %5.0fms %+6.4f | %5.0fms %+6.4f\n",
                    s.fn.c_str(), w10.ms, w10.delta_pts, w11.ms, w11.delta_pts, w12a.ms, w12a.delta_pts, w12b.ms, w12b.delta_pts);
    }

    // Side effect (b) A/B: Schedule comparison on the 5 N=500 tests (v03_fix 3.80/0.18 vs DeepSA 4.15/0.35 + BIG_new + stack tau)
    std::printf("\n=== SIDE EFFECT (b) A/B: SCHEDULE ON N=500 (3.80s+ILS 0.18s vs 4.15s+ILS 0.35s + fixes) ===\n");
    std::printf("%-28s | %8s | %8s | %8s\n", "Test (N=500)", "v03_fix", "SchedB", "Delta");
    double sumA = 0, sumB = 0;
    for (const auto& s : saved) {
        if (s.d.N != 500) continue;
        InstCtx ctx(s.d);
        ctx.t_start = std::chrono::steady_clock::now();
        ctx.preprocess(true);
        Xoshiro256SS rng(0x20262291CAFEBEEFULL);
        Vi best_pi; EvalMetrics best_m; bool has_v = false;
        std::vector<std::pair<Vi, EvalMetrics>> pool;
        for (int m = 0; m < 30; ++m) {
            Vi c = ctx.build_constructive(m, rng);
            EvalMetrics em = ctx.evaluate_exact(c);
            if (ctx.compute_interval_violation(c) == 0 && em.cost <= s.d.B) {
                if (!has_v || em.F > best_m.F) { has_v = true; best_pi = c; best_m = em; }
                pool.push_back({std::move(c), em});
            }
        }
        // Short 2-seed tournament (0.50s total), Hungarian #2, long Deep SA to 4.10s, polish, wdp(10), 1-2 longer ILS slices (0.35s)
        if (pool.size() >= 2) {
            size_t bf = 0, bc = 0;
            for (size_t i = 1; i < pool.size(); ++i) if (pool[i].second.F > pool[bf].second.F) bf = i;
            for (size_t i = 0; i < pool.size(); ++i) if (pool[i].first != pool[bf].first && (bc == bf || pool[i].second.cost < pool[bc].second.cost)) bc = i;
            for (size_t id : {bf, bc}) {
                Vi cpi = pool[id].first; EvalMetrics cm = pool[id].second;
                ctx.run_sa_stage(cpi, cm, best_pi, best_m, best_pi, best_m, rng, ctx.elapsed_sec() + 0.25, true, 1.2, true, 8191ULL);
            }
        }
        ctx.rebuild_candidates(best_m.G_int * 1e-3, true);
        Vi cpi = best_pi; EvalMetrics cm = best_m;
        ctx.run_sa_stage(cpi, cm, best_pi, best_m, best_pi, best_m, rng, 4.10, true, 0.75, true, 8191ULL);
        ctx.polish_hill_climb(best_pi, best_m);
        ctx.window_dp_sweep(best_pi, best_m, 10, 2, 3, false);
        while (ctx.elapsed_sec() < ctx.time_limit - 0.06) {
            Vi wpi = best_pi; EvalMetrics wm = best_m;
            ctx.perturb_solution(wpi, wm, rng);
            Vi cbp; EvalMetrics cbm;
            if (wm.cost <= s.d.B) { cbp = wpi; cbm = wm; }
            double se = std::min(ctx.time_limit - 0.04, ctx.elapsed_sec() + 0.35);
            if (se > ctx.elapsed_sec() + 0.02)
                ctx.run_sa_stage(wpi, wm, cbp, cbm, best_pi, best_m, rng, se, true, 0.40, true, 8191ULL);
            if (cbm.F > -1e90 && cbm.cost <= s.d.B) {
                if (cbm.F > best_m.F) { best_m = cbm; best_pi = cbp; }
                if (cbm.F >= best_m.F - 0.015 && ctx.elapsed_sec() < ctx.time_limit - 0.02) {
                    ctx.polish_hill_climb(cbp, cbm);
                    if (cbm.cost <= s.d.B && cbm.F > best_m.F) { best_m = cbm; best_pi = cbp; }
                }
            }
        }
        double pA = ctx.calc_pts(s.m), pB = ctx.calc_pts(best_m);
        sumA += pA; sumB += pB;
        std::printf("%-28s | %8.4f | %8.4f | %+8.4f\n", s.fn.c_str(), pA, pB, pB - pA);
    }
    std::printf("  N=500 Sum: v03_fix=%.4f vs SchedB=%.4f (Delta=%+.4f)\n", sumA, sumB, sumB - sumA);

    // Lever 4: Elite Archive diversity + Path Relinking across 5 representative tests (1 per family)
    std::printf("\n=== LEVER 4: ELITE ARCHIVE DIVERSITY (6 OPTIMA x 0.45s SA+POLISH) & PATH RELINKING ===\n");
    std::printf("%-28s | %7s %7s %7s | %6s %6s | %5s | %8s\n",
                "Test", "MinPts", "MeanPts", "MaxPts", "AvgDst", "MinDst", "PRwin", "PR_Gain");
    const int l4_idx[5] = {2, 4, 6, 8, 9}; // all 5 N=500 families!
    for (int idx : l4_idx) {
        const auto& s = saved[idx];
        InstCtx ctx(s.d); ctx.preprocess(true);
        std::vector<Vi> elites; std::vector<EvalMetrics> ems;
        for (int run = 0; run < 6; ++run) {
            ctx.t_start = std::chrono::steady_clock::now(); ctx.time_limit = 0.60;
            Xoshiro256SS rng(0x1000003ULL * (run + 1) + 0xBEEFULL);
            Vi c = ctx.build_constructive(run == 0 ? 0 : (run == 1 ? 1 : (8 + run * 3)), rng);
            EvalMetrics cm = ctx.evaluate_exact(c);
            if (ctx.compute_interval_violation(c) > 0 || cm.cost > s.d.B) { c = s.pi; cm = s.m; ctx.perturb_solution(c, cm, rng); }
            Vi bp = c; EvalMetrics bm = cm;
            if (bm.cost > s.d.B) { bp = s.pi; bm = s.m; }
            ctx.run_sa_stage(c, cm, bp, bm, bp, bm, rng, 0.45, true, 0.9, true, 8191ULL);
            ctx.polish_hill_climb(bp, bm);
            elites.push_back(bp); ems.push_back(bm);
        }
        double minp = 1e9, maxp = -1e9, sump = 0, sumd = 0, mind = 1.0;
        int pairs = 0;
        for (int i = 0; i < 6; ++i) {
            double p = ctx.calc_pts(ems[i]); minp = std::min(minp, p); maxp = std::max(maxp, p); sump += p;
            for (int j = i + 1; j < 6; ++j) {
                double dist = ctx.edge_dist(elites[i], elites[j]);
                sumd += dist; mind = std::min(mind, dist); ++pairs;
            }
        }
        // Try Path Relinking among top pairs
        int pr_wins = 0; double best_pr_gain = 0.0;
        double top_e_pts = maxp;
        for (int i = 0; i < 6; ++i) {
            for (int j = i + 1; j < 6; ++j) {
                Vi out_pi; EvalMetrics out_m = (ems[i].F >= ems[j].F) ? ems[i] : ems[j];
                double parent_best = ctx.calc_pts(out_m);
                if (ctx.path_relink(elites[i], elites[j], out_pi, out_m)) {
                    ctx.t_start = std::chrono::steady_clock::now(); ctx.time_limit = 0.15;
                    ctx.polish_hill_climb(out_pi, out_m);
                    double gp = ctx.calc_pts(out_m) - parent_best;
                    if (gp > 1e-6) { ++pr_wins; best_pr_gain = std::max(best_pr_gain, ctx.calc_pts(out_m) - top_e_pts); }
                }
            }
        }
        std::printf("%-28s | %7.3f %7.3f %7.3f | %5.1f%% %5.1f%% | %2d/%2d | %+8.4f\n",
                    s.fn.c_str(), minp, sump / 6.0, maxp, 100.0 * sumd / pairs, 100.0 * mind, pr_wins, pairs, best_pr_gain);
    }
    return 0;
}
