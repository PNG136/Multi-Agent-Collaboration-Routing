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

#include "input.hpp"

namespace solver_detail {

using i64 = int64_t;
using u32 = uint32_t;
using u64 = uint64_t;
using Vi = std::vector<int>;
using Bs = std::bitset<512>;

// Process-level start time initialized before main() / read_input() (C++17 inline variable)
inline const std::chrono::steady_clock::time_point PROGRAM_START_TIME = std::chrono::steady_clock::now();

static constexpr double TIME_LIMIT_SEC = 4.68;
static constexpr int MAX_CHAIN = 24;
static constexpr int K_RAW = 18;
static constexpr int K_RC = 12;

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

    // Fast Lemire multiply-shift bounded RNG (~3 cycles vs ~50 cycles for 64-bit %)
    inline u32 next_u32(u32 bound) noexcept {
        return static_cast<u32>((static_cast<u64>(static_cast<u32>(next_u64())) * bound) >> 32U);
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

struct EvalMetrics {
    i64 cost = 0;
    i64 G_int = 0;
    i64 E_int = 0;
    double F = -1e100;
};

inline double safe_log_qg(double qg) noexcept { return std::log(qg > 1e-12 ? qg : 1e-12); }

inline void build_pos(const Vi& pi, Vi& pos, int N) noexcept {
    pos.assign(N + 1, 0);
    for (int k = 1; k <= N; ++k) pos[pi[k]] = k;
}

inline void apply_swap(Vi& pi, Vi& pos, int a, int b) noexcept {
    int u = pi[a], v = pi[b];
    pi[a] = v; pi[b] = u; pos[v] = a; pos[u] = b;
}

inline void apply_insertion(Vi& pi, Vi& pos, int a, int b) noexcept {
    int u = pi[a];
    if (a < b) {
        for (int t = a; t < b; ++t) { int w = pi[t + 1]; pi[t] = w; pos[w] = t; }
    } else {
        for (int t = a; t > b; --t) { int w = pi[t - 1]; pi[t] = w; pos[w] = t; }
    }
    pi[b] = u; pos[u] = b;
}

inline void apply_or_opt(Vi& pi, Vi& pos, int a, int L, int b) noexcept {
    int blk[MAX_CHAIN + 4];
    for (int i = 0; i < L; ++i) blk[i] = pi[a + i];
    if (b > a) {
        for (int t = a + L; t <= b + L - 1; ++t) { int w = pi[t]; pi[t - L] = w; pos[w] = t - L; }
    } else {
        for (int t = a - 1; t >= b; --t) { int w = pi[t]; pi[t + L] = w; pos[w] = t + L; }
    }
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

struct SolverContext {
    const ProblemData& data;
    int N, stride;
    bool has_dag = false;
    double Q_sum = 0.0, inv_B = 1.0;

    std::vector<u32> SR; // Packed (S_int << 10) | R_int
    std::vector<Vi> adj, desc_list, valid_out, cand_out, cand_in;
    Vi base_in_deg, topo, L, Rb, movable_nodes;
    std::vector<Bs> anc, desc;
    std::vector<double> smith_ratio, smith_rank;
    i64 C_lb = 0;
    double rho_B = 0.0;

    explicit SolverContext(const ProblemData& d)
        : data(d), N(d.N), stride(d.N + 1), has_dag(d.M > 0),
          SR((d.N + 1) * (d.N + 1), 0U),
          adj(d.N + 1), desc_list(d.N + 1), valid_out(d.N + 1), cand_out(d.N + 1), cand_in(d.N + 1),
          base_in_deg(d.N + 1, 0), L(d.N + 1, 1), Rb(d.N + 1, d.N),
          anc(d.N + 1), desc(d.N + 1), smith_ratio(d.N + 1, 0.0), smith_rank(d.N + 1, 0.0) {
        inv_B = 1.0 / static_cast<double>(data.B);
        for (int i = 1; i <= N; ++i) {
            Q_sum += data.Q[i];
            smith_ratio[i] = static_cast<double>(data.O[i]) / static_cast<double>(data.p_in[i]);
        }
        for (int i = 1; i <= N; ++i) {
            int row = i * stride;
            for (int j = 1; j <= N; ++j) {
                u32 si = static_cast<u32>(std::llround(data.S[row + j] * 1000.0));
                u32 ri = static_cast<u32>(std::llround(data.R[row + j] * 1000.0));
                SR[row + j] = (si << 10U) | (ri & 1023U);
            }
        }
    }

    static inline double elapsed_sec() noexcept {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - PROGRAM_START_TIME).count();
    }

    inline double calc_F(i64 cost, i64 g_int, i64 e_int) const noexcept {
        return safe_log_qg(Q_sum + static_cast<double>(g_int) * 1e-3) -
               static_cast<double>(cost) * inv_B - static_cast<double>(e_int) * 2e-6;
    }

    inline i64 get_S_int(int u, int v) const noexcept { return static_cast<i64>(SR[u * stride + v] >> 10U); }

    inline double edge_weight_combined(int u, int v, double inv_qg) const noexcept {
        u32 pk = SR[u * stride + v];
        return static_cast<double>(pk >> 10U) * (1e-3 * inv_qg) - static_cast<double>(pk & 1023U) * 2e-6;
    }

    double compute_weak_edge_threshold(const Vi& pi, double inv_qg) const {
        if (N <= 2) return -1e100;
        std::vector<double> ws(N - 1);
        for (int k = 1; k < N; ++k) ws[k - 1] = edge_weight_combined(pi[k], pi[k + 1], inv_qg);
        std::size_t q_idx = (ws.size() * 3U) / 10U;
        std::nth_element(ws.begin(), ws.begin() + static_cast<std::ptrdiff_t>(q_idx), ws.end());
        return ws[q_idx];
    }

    inline int pos_viol(int u, int p) const noexcept {
        return (p < L[u] ? L[u] - p : 0) + (p > Rb[u] ? p - Rb[u] : 0);
    }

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
        for (int d = k; d <= N; ++d) {
            cum += rem_R[d];
            if (cum >= d - k + 1) return d;
        }
        return N;
    }

    void preprocess() {
        Vi s_ord(N);
        for (int i = 0; i < N; ++i) s_ord[i] = i + 1;
        std::sort(s_ord.begin(), s_ord.end(), [&](int a, int b) {
            if (smith_ratio[a] != smith_ratio[b]) return smith_ratio[a] < smith_ratio[b];
            if (data.p_in[a] != data.p_in[b]) return data.p_in[a] > data.p_in[b];
            return a < b;
        });
        double inv_nm1 = (N > 1) ? (1.0 / static_cast<double>(N - 1)) : 0.0;
        for (int i = 0; i < N; ++i) smith_rank[s_ord[i]] = static_cast<double>(i) * inv_nm1;

        topo.reserve(N);
        if (has_dag) {
            for (const auto& e : data.edges) { adj[e.first].push_back(e.second); ++base_in_deg[e.second]; }
            Vi in_deg = base_in_deg;
            for (int i = 1; i <= N; ++i) if (in_deg[i] == 0) topo.push_back(i);
            for (std::size_t h = 0; h < topo.size(); ++h) {
                for (int v : adj[topo[h]]) if (--in_deg[v] == 0) topo.push_back(v);
            }
            for (int u : topo) for (int v : adj[u]) { anc[v].set(u); anc[v] |= anc[u]; }
            for (int i = N - 1; i >= 0; --i) {
                int u = topo[i];
                for (int v : adj[u]) { desc[u].set(v); desc[u] |= desc[v]; }
            }
            for (int u = 1; u <= N; ++u) {
                desc_list[u].reserve(desc[u].count());
                for (int v = 1; v <= N; ++v) if (desc[u].test(v)) desc_list[u].push_back(v);
            }
        } else {
            for (int i = 1; i <= N; ++i) topo.push_back(i);
        }

        for (int i = 1; i <= N; ++i) {
            L[i] = std::max(1, data.l[i]);
            Rb[i] = std::min(N, data.r[i]);
            if (has_dag) {
                L[i] = std::max(L[i], static_cast<int>(anc[i].count()) + 1);
                Rb[i] = std::min(Rb[i], N - static_cast<int>(desc[i].count()));
            }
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

        movable_nodes.reserve(N);
        for (int i = 1; i <= N; ++i) if (L[i] < Rb[i]) movable_nodes.push_back(i);

        i64 sum_pin = 0, c_const = 0, c_var = 0;
        for (int i = 1; i <= N; ++i) { sum_pin += data.p_in[i]; c_const += data.p_out[i] * data.O[i]; }
        c_const += data.L0 * sum_pin;

        for (int i = 1; i <= N; ++i) {
            const auto& di = desc[i];
            const auto& ai = anc[i];
            int li = L[i], ri = Rb[i];
            i64 Oi = data.O[i], pini = data.p_in[i];
            for (int j = i + 1; j <= N; ++j) {
                int lj = L[j], rj = Rb[j];
                i64 Oj = data.O[j], pinj = data.p_in[j];
                bool ibj = (has_dag && di.test(j)) || (ri < lj);
                bool jbi = (has_dag && ai.test(j)) || (rj < li);
                if (ibj) c_var += Oi * pinj;
                else if (jbi) c_var += Oj * pini;
                else c_var += std::min(Oi * pinj, Oj * pini);

                if (!jbi && std::max(li + 1, lj) <= std::min(ri + 1, rj) && (!has_dag || (di & anc[j]).none()))
                    valid_out[i].push_back(j);
                if (!ibj && std::max(lj + 1, li) <= std::min(rj + 1, ri) && (!has_dag || (desc[j] & ai).none()))
                    valid_out[j].push_back(i);
            }
        }
        C_lb = c_const + c_var;
        rho_B = static_cast<double>(C_lb) * inv_B;

        double est_top_S = 0.0;
        for (int u = 1; u <= N; ++u) {
            i64 best_s = 0;
            for (int v : valid_out[u]) best_s = std::max(best_s, get_S_int(u, v));
            est_top_S += static_cast<double>(best_s) * 1e-3;
        }
        rebuild_candidates(std::max(1.0, 0.7 * est_top_S));
    }

    // Hungarian O(N^3) duals -> Hybrid Candidate Lists (Top-K_RAW Raw U Top-K_RC Reduced-Cost)
    void rebuild_candidates(double G_ref) {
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
                double aw = std::abs(w);
                if (aw > max_abs_w) max_abs_w = aw;
            }
        }
        const double BIG = std::max(1e9, 100.0 * max_abs_w + 1e6);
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
            p_col[0] = i;
            int j0 = 0;
            std::fill(minv.begin(), minv.end(), INF);
            std::fill(used.begin(), used.end(), 0);
            do {
                used[j0] = 1;
                int i0 = p_col[j0], j1 = 0;
                const double* row_ptr = C.data() + (i0 - 1) * sz;
                double ui0 = u_pot[i0], delta = INF;
                for (int j = 1; j <= sz; ++j) {
                    if (!used[j]) {
                        double cv = row_ptr[j - 1] - ui0 - v_pot[j];
                        if (cv < minv[j]) { minv[j] = cv; way[j] = j0; }
                        if (minv[j] < delta) { delta = minv[j]; j1 = j; }
                    }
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
                std::size_t k = std::min<std::size_t>(b.size(), static_cast<std::size_t>(lim));
                if (b.size() > k) { std::partial_sort(b.begin(), b.begin() + static_cast<std::ptrdiff_t>(k), b.end()); b.resize(k); }
                else std::sort(b.begin(), b.end());
            };
            take(raw_b, K_RAW);
            take(rc_b, K_RC);
            dst.clear();
            dst.reserve(raw_b.size() + rc_b.size());
            for (const auto& x : raw_b) if (mark[x.second] != st) { mark[x.second] = st; dst.push_back(x.second); }
            for (const auto& x : rc_b) if (mark[x.second] != st) { mark[x.second] = st; dst.push_back(x.second); }
        };

        Vi mark(N + 1, 0);
        int stamp = 0;
        std::vector<Pdi> raw_b, rc_b;
        raw_b.reserve(N); rc_b.reserve(N);
        std::vector<Vi> valid_in(N + 1);

        for (int u = 1; u <= N; ++u) {
            const double* row_ptr = C.data() + (u - 1) * sz;
            double ui = u_pot[u];
            raw_b.clear(); rc_b.clear();
            for (int v : valid_out[u]) {
                double cij = row_ptr[v - 1];
                raw_b.push_back({cij, v});
                rc_b.push_back({cij - ui - v_pot[v], v});
                valid_in[v].push_back(u);
            }
            merge_hybrid(raw_b, rc_b, cand_out[u], mark, ++stamp);
        }
        for (int v = 1; v <= N; ++v) {
            double vj = v_pot[v];
            raw_b.clear(); rc_b.clear();
            for (int u : valid_in[v]) {
                double cij = C[(u - 1) * sz + (v - 1)];
                raw_b.push_back({cij, u});
                rc_b.push_back({cij - u_pot[u] - vj, u});
            }
            merge_hybrid(raw_b, rc_b, cand_in[v], mark, ++stamp);
        }
    }

    EvalMetrics evaluate_exact(const Vi& pi) const noexcept {
        EvalMetrics m;
        i64 t = data.L0;
        for (int k = 1; k <= N; ++k) {
            int a = pi[k];
            m.cost += data.p_in[a] * t + data.p_out[a] * data.O[a];
            t += data.O[a];
        }
        const u32* sr = SR.data();
        for (int k = 1; k < N; ++k) {
            u32 pk = sr[pi[k] * stride + pi[k + 1]];
            m.G_int += static_cast<i64>(pk >> 10U);
            m.E_int += static_cast<i64>(pk & 1023U);
        }
        m.F = calc_F(m.cost, m.G_int, m.E_int);
        return m;
    }

    int compute_interval_violation(const Vi& pi) const noexcept {
        int viol = 0;
        for (int k = 1; k <= N; ++k) viol += pos_viol(pi[k], k);
        return viol;
    }

    bool verify_strict_valid(const Vi& pi) const noexcept {
        if (static_cast<int>(pi.size()) < N + 1) return false;
        Vi pos(N + 1, 0);
        for (int k = 1; k <= N; ++k) {
            int u = pi[k];
            if (u < 1 || u > N || pos[u] != 0 || k < data.l[u] || k > data.r[u]) return false;
            pos[u] = k;
        }
        for (const auto& e : data.edges) if (!(pos[e.first] < pos[e.second])) return false;
        i64 t = data.L0, c = 0;
        for (int k = 1; k <= N; ++k) { int a = pi[k]; c += data.p_in[a] * t + data.p_out[a] * data.O[a]; t += data.O[a]; }
        return c <= data.B;
    }

    // ==================== Phase 1: Constructive Heuristics (Outlier-Proof) ====================

    Vi build_sidney(bool use_edge_tiebreak) const {
        Vi pi(N + 2, 0), in_deg = base_in_deg, avail, rem_R(N + 2, 0);
        std::vector<uint8_t> unp(N + 1, 1);
        std::vector<i64> clos_O(N + 1, 0), clos_p(N + 1, 0);
        avail.reserve(N);

        for (int i = 1; i <= N; ++i) {
            if (in_deg[i] == 0) avail.push_back(i);
            ++rem_R[std::clamp(Rb[i], 1, N)];
            i64 so = data.O[i], sp = data.p_in[i];
            if (has_dag) for (int x = 1; x <= N; ++x) if (anc[i].test(x)) { so += data.O[x]; sp += data.p_in[x]; }
            clos_O[i] = so; clos_p[i] = sp;
        }

        double q_scale = 1.0 / std::max(100.0, Q_sum + 25.0 * static_cast<double>(N));
        double inv_es = 1.0 / std::max(1e-4, 50.0 * q_scale);
        int prev = 0;

        for (int k = 1; k <= N; ++k) {
            int d_crit = compute_dcrit(k, rem_R);
            bool has_ready = false, has_any = false;
            for (int u : avail) if (Rb[u] <= d_crit) {
                has_any = true;
                if (L[u] <= k) { has_ready = true; break; }
            }

            int v_star = -1, best_rb_s = N + 1;
            double best_rho = std::numeric_limits<double>::infinity();
            for (int v = 1; v <= N; ++v) {
                if (!unp[v] || (has_any && Rb[v] > d_crit)) continue;
                double rho = static_cast<double>(clos_O[v]) / static_cast<double>(clos_p[v]);
                if (rho < best_rho - 1e-12 || (std::abs(rho - best_rho) <= 1e-12 && Rb[v] < best_rb_s)) {
                    best_rho = rho; best_rb_s = Rb[v]; v_star = v;
                }
            }

            int best_idx = -1;
            double bk1 = std::numeric_limits<double>::infinity(), bk2 = bk1;
            for (std::size_t idx = 0; idx < avail.size(); ++idx) {
                int u = avail[idx];
                if ((has_any && Rb[u] > d_crit) || (has_ready && L[u] > k)) continue;
                double ep = (L[u] > k) ? static_cast<double>(L[u] - k) * 1e6 : 0.0;
                bool inc = (v_star > 0) && (u == v_star || (has_dag && anc[v_star].test(u)));
                u32 pk = (prev > 0) ? SR[prev * stride + u] : 0U;
                double ev = static_cast<double>(pk >> 10U) * (1e-3 * q_scale) - static_cast<double>(pk & 1023U) * 2e-6;
                double k1 = ep + (inc ? 0.0 : 1e4) + (use_edge_tiebreak ? (smith_rank[u] - 0.25 * ev * inv_es) : smith_ratio[u]);
                double k2 = use_edge_tiebreak ? -ev : (static_cast<double>(Rb[u]) * 1e-3 - static_cast<double>(data.p_in[u]) * 1e-9);
                if (k1 < bk1 || (k1 == bk1 && k2 < bk2)) { bk1 = k1; bk2 = k2; best_idx = static_cast<int>(idx); }
            }

            int ch = avail[best_idx];
            avail[best_idx] = avail.back(); avail.pop_back();
            pi[k] = ch; unp[ch] = 0; --rem_R[std::clamp(Rb[ch], 1, N)]; prev = ch;
            if (has_dag) {
                i64 oc = data.O[ch], pc = data.p_in[ch];
                for (int v : desc_list[ch]) { clos_O[v] -= oc; clos_p[v] -= pc; }
                for (int v : adj[ch]) if (--in_deg[v] == 0) avail.push_back(v);
            }
        }
        return pi;
    }

    Vi build_constructive(int mode, Xoshiro256SS& rng) const {
        if (mode == 0) return build_sidney(false);
        if (mode == 1) return build_sidney(true);

        Vi pi(N + 2, 0), in_deg = base_in_deg, avail, rem_R(N + 2, 0);
        avail.reserve(N);
        for (int i = 1; i <= N; ++i) {
            if (in_deg[i] == 0) avail.push_back(i);
            ++rem_R[std::clamp(Rb[i], 1, N)];
        }

        double w_sm = 1.0, w_g = 0.0, w_u = 0.0, noise = 0.0;
        if (mode >= 8 && mode < 18) {
            w_g = 0.15 * rng.next_double(); w_u = 0.15 * rng.next_double(); noise = 0.02 * static_cast<double>(mode - 7);
        } else if (mode >= 18) {
            w_sm = rng.next_double(); w_g = rng.next_double() * 1.5; w_u = rng.next_double() * 0.6; noise = 0.08 * rng.next_double();
        }

        double q_scale = 1.0 / std::max(100.0, Q_sum + 25.0 * static_cast<double>(N));
        double inv_es = 1.0 / std::max(1e-4, 50.0 * q_scale);
        double ac = alpha_cost_smooth();
        int prev = 0;

        for (int k = 1; k <= N; ++k) {
            int d_crit = compute_dcrit(k, rem_R);
            bool has_ready = false, has_any = false;
            for (int u : avail) if (Rb[u] <= d_crit) {
                has_any = true;
                if (L[u] <= k) { has_ready = true; break; }
            }

            int best_idx = -1;
            double bk1 = std::numeric_limits<double>::infinity(), bk2 = bk1;
            for (std::size_t idx = 0; idx < avail.size(); ++idx) {
                int u = avail[idx];
                if ((has_any && Rb[u] > d_crit) || (has_ready && L[u] > k)) continue;
                double ep = (L[u] > k) ? static_cast<double>(L[u] - k) * 1e6 : 0.0;
                double sr = smith_ratio[u], srnk = smith_rank[u], rb = static_cast<double>(Rb[u]);
                u32 pk = (prev > 0) ? SR[prev * stride + u] : 0U;
                double ev = static_cast<double>(pk >> 10U) * (1e-3 * q_scale) - static_cast<double>(pk & 1023U) * 2e-6;
                double k1 = 0.0, k2 = 0.0;
                if (mode == 2) { k1 = ep + sr; k2 = rb * 1e-3 - static_cast<double>(data.p_in[u]) * 1e-9; }
                else if (mode == 3) { k1 = ep + sr; k2 = -ev; }
                else if (mode == 4) { k1 = ep + rb; k2 = sr; }
                else if (mode == 5) { k1 = ep + rb; k2 = -ev * inv_es + srnk * 0.25; }
                else if (mode == 6) { k1 = ep - ((prev > 0) ? cand_arc_weight(prev, u, q_scale, ac) : 0.0); k2 = sr; }
                else if (mode == 7) { k1 = ep - ev; k2 = sr; }
                else {
                    double urg = 1.0 / static_cast<double>(std::max(1, Rb[u] - k + 1));
                    k1 = ep + w_sm * srnk - w_g * (ev * inv_es) - w_u * urg + noise * rng.next_double();
                    k2 = rb;
                }
                if (k1 < bk1 || (k1 == bk1 && k2 < bk2)) { bk1 = k1; bk2 = k2; best_idx = static_cast<int>(idx); }
            }

            int ch = avail[best_idx];
            avail[best_idx] = avail.back(); avail.pop_back();
            pi[k] = ch; --rem_R[std::clamp(Rb[ch], 1, N)]; prev = ch;
            if (has_dag) for (int v : adj[ch]) if (--in_deg[v] == 0) avail.push_back(v);
        }
        return pi;
    }

    // ==================== Targeted Feasibility Repair ====================

    bool repair_feasibility(Vi& pi, EvalMetrics& metrics, Xoshiro256SS& rng, double repair_budget_sec) const {
        int cur_vint = compute_interval_violation(pi);
        metrics = evaluate_exact(pi);
        if (cur_vint == 0 && metrics.cost <= data.B) return true;

        double cost_scale = std::max(1.0, static_cast<double>(data.B) * 0.002);
        auto calc_pen = [&](int vint, i64 c) noexcept -> double {
            return 2.5 * static_cast<double>(vint) + (c > data.B ? (1.0 + static_cast<double>(c - data.B) / cost_scale) : 0.0);
        };

        Vi viol_pos;
        viol_pos.reserve(N);
        auto refresh_viol = [&]() {
            viol_pos.clear();
            for (int k = 1; k <= N; ++k) if (pos_viol(pi[k], k) > 0) viol_pos.push_back(k);
        };
        if (cur_vint > 0) refresh_viol();

        double cur_pen = calc_pen(cur_vint, metrics.cost), T = 1.5, inv_T = 1.0 / T;
        double repair_start = elapsed_sec();

        for (u64 step = 0; cur_vint > 0 || metrics.cost > data.B; ++step) {
            if ((step & 1023ULL) == 0ULL) {
                double now_s = elapsed_sec();
                if (now_s >= TIME_LIMIT_SEC || (now_s - repair_start) >= repair_budget_sec) break;
                double prog = std::min(1.0, (now_s - repair_start) / std::max(0.02, repair_budget_sec));
                T = 1.5 * std::pow(0.002 / 1.5, prog);
                inv_T = 1.0 / T;
            }
            u32 op = rng.next_u32(100);
            if (op < 35 && N >= 2) {
                int k = rng.next_range(1, N - 1), u = pi[k], v = pi[k + 1];
                if (has_dag && desc[u].test(v)) continue;
                int dv = (pos_viol(v, k) + pos_viol(u, k + 1)) - (pos_viol(u, k) + pos_viol(v, k + 1));
                i64 dc = data.O[v] * data.p_in[u] - data.O[u] * data.p_in[v];
                double np = calc_pen(cur_vint + dv, metrics.cost + dc), diff = cur_pen - np;
                if (diff >= 0.0 || (diff > -12.0 * T && rng.next_double() < std::exp(diff * inv_T))) {
                    std::swap(pi[k], pi[k + 1]); cur_vint += dv; metrics.cost += dc; cur_pen = np;
                    if (dv != 0 && cur_vint > 0) refresh_viol();
                }
            } else if (op < 80 && N >= 2) {
                int a = (cur_vint > 0 && !viol_pos.empty() && rng.next_u32(100) < 70)
                            ? viol_pos[rng.next_u32(static_cast<u32>(viol_pos.size()))]
                            : rng.next_range(1, N);
                int u = pi[a], b = rng.next_range(L[u], Rb[u]);
                if (b == a) b = rng.next_range(1, N);
                if (a == b) continue;
                bool ok = true;
                int dv = pos_viol(u, b) - pos_viol(u, a);
                i64 sO = 0, sP = 0;
                if (a < b) {
                    const auto& du = desc[u];
                    for (int t = a + 1; t <= b; ++t) {
                        int w = pi[t];
                        if (has_dag && du.test(w)) { ok = false; break; }
                        dv += pos_viol(w, t - 1) - pos_viol(w, t); sO += data.O[w]; sP += data.p_in[w];
                    }
                } else {
                    const auto& au = anc[u];
                    for (int t = a - 1; t >= b; --t) {
                        int w = pi[t];
                        if (has_dag && au.test(w)) { ok = false; break; }
                        dv += pos_viol(w, t + 1) - pos_viol(w, t); sO += data.O[w]; sP += data.p_in[w];
                    }
                }
                if (!ok) continue;
                i64 dc = (a < b) ? (sO * data.p_in[u] - data.O[u] * sP) : (data.O[u] * sP - sO * data.p_in[u]);
                double np = calc_pen(cur_vint + dv, metrics.cost + dc), diff = cur_pen - np;
                if (diff >= 0.0 || (diff > -12.0 * T && rng.next_double() < std::exp(diff * inv_T))) {
                    if (a < b) for (int t = a; t < b; ++t) pi[t] = pi[t + 1];
                    else for (int t = a; t > b; --t) pi[t] = pi[t - 1];
                    pi[b] = u; cur_vint += dv; metrics.cost += dc; cur_pen = np;
                    if (dv != 0 && cur_vint > 0) refresh_viol();
                }
            } else if (N >= 3) {
                int a = (cur_vint > 0 && !viol_pos.empty() && rng.next_u32(100) < 70)
                            ? viol_pos[rng.next_u32(static_cast<u32>(viol_pos.size()))]
                            : rng.next_range(1, N);
                int b = rng.next_range(1, N);
                if (a == b) continue;
                if (a > b) std::swap(a, b);
                int u = pi[a], v = pi[b];
                if (has_dag && desc[u].test(v)) continue;
                const auto& du = desc[u];
                const auto& av = anc[v];
                bool ok = true;
                i64 mO = 0, mP = 0;
                for (int t = a + 1; t < b; ++t) {
                    int w = pi[t];
                    if (has_dag && (du.test(w) || av.test(w))) { ok = false; break; }
                    mO += data.O[w]; mP += data.p_in[w];
                }
                if (!ok) continue;
                int dv = (pos_viol(v, a) + pos_viol(u, b)) - (pos_viol(u, a) + pos_viol(v, b));
                i64 dc = (data.O[v] - data.O[u]) * mP + mO * (data.p_in[u] - data.p_in[v]) +
                         (data.O[v] * data.p_in[u] - data.O[u] * data.p_in[v]);
                double np = calc_pen(cur_vint + dv, metrics.cost + dc), diff = cur_pen - np;
                if (diff >= 0.0 || (diff > -12.0 * T && rng.next_double() < std::exp(diff * inv_T))) {
                    std::swap(pi[a], pi[b]); cur_vint += dv; metrics.cost += dc; cur_pen = np;
                    if (dv != 0 && cur_vint > 0) refresh_viol();
                }
            }
        }
        metrics = evaluate_exact(pi);
        return (compute_interval_violation(pi) == 0 && metrics.cost <= data.B);
    }

    // ==================== Exact Integer Delta Evaluators (DAG + [L, R] Preserving) ====================

    inline bool eval_adj_swap(const Vi& pi, int k, i64& dCost, i64& dG, i64& dE) const noexcept {
        int u = pi[k], v = pi[k + 1];
        if (k < L[v] || k + 1 > Rb[u] || (has_dag && desc[u].test(v))) return false;
        dCost = data.O[v] * data.p_in[u] - data.O[u] * data.p_in[v];
        int p = pi[k - 1], n = pi[k + 2];
        sr_diff3(SR.data(), stride, p, v, v, u, u, n, p, u, u, v, v, n, dG, dE);
        return true;
    }

    inline bool eval_insertion(const Vi& pi, int a, int b, i64& dCost, i64& dG, i64& dE) const noexcept {
        if (a == b || b < 1 || b > N) return false;
        int u = pi[a];
        if (b < L[u] || b > Rb[u]) return false;
        const i64* Op = data.O.data();
        const i64* Pp = data.p_in.data();
        const int* Lp = L.data();
        const int* Rp = Rb.data();
        i64 sO = 0, sP = 0;

        if (a < b) {
            const auto& du = desc[u];
            for (int t = a + 1; t <= b; ++t) {
                int w = pi[t];
                if (t - 1 < Lp[w] || (has_dag && du.test(w))) return false;
                sO += Op[w]; sP += Pp[w];
            }
            dCost = sO * Pp[u] - Op[u] * sP;
            int pa = pi[a - 1], na = pi[a + 1], xb = pi[b], nb = pi[b + 1];
            sr_diff3(SR.data(), stride, pa, na, xb, u, u, nb, pa, u, u, na, xb, nb, dG, dE);
        } else {
            const auto& au = anc[u];
            for (int t = a - 1; t >= b; --t) {
                int w = pi[t];
                if (t + 1 > Rp[w] || (has_dag && au.test(w))) return false;
                sO += Op[w]; sP += Pp[w];
            }
            dCost = Op[u] * sP - sO * Pp[u];
            int pb = pi[b - 1], xb = pi[b], pa = pi[a - 1], na = pi[a + 1];
            sr_diff3(SR.data(), stride, pb, u, u, xb, pa, na, pb, xb, pa, u, u, na, dG, dE);
        }
        return true;
    }

    inline bool eval_or_opt(const Vi& pi, int a, int Lb, int b, i64& dCost, i64& dG, i64& dE) const noexcept {
        if (a == b || a < 1 || b < 1 || Lb < 1 || Lb > MAX_CHAIN || a + Lb - 1 > N || b + Lb - 1 > N) return false;
        const i64* Op = data.O.data();
        const i64* Pp = data.p_in.data();
        const int* Lp = L.data();
        const int* Rp = Rb.data();
        i64 OB = 0, PB = 0, OM = 0, PM = 0;
        int u1 = pi[a], uL = pi[a + Lb - 1];

        if (b > a) {
            // Check interval bounds FIRST before bitset OR
            for (int i = 0; i < Lb; ++i) {
                int w = pi[a + i];
                if (b + i > Rp[w]) return false;
                OB += Op[w]; PB += Pp[w];
            }
            Bs DB;
            if (has_dag) for (int i = 0; i < Lb; ++i) DB |= desc[pi[a + i]];
            for (int t = a + Lb; t <= b + Lb - 1; ++t) {
                int w = pi[t];
                if (t - Lb < Lp[w] || (has_dag && DB.test(w))) return false;
                OM += Op[w]; PM += Pp[w];
            }
            dCost = OM * PB - OB * PM;
            int pa = pi[a - 1], na = pi[a + Lb], xb = pi[b + Lb - 1], nb = pi[b + Lb];
            sr_diff3(SR.data(), stride, pa, na, xb, u1, uL, nb, pa, u1, uL, na, xb, nb, dG, dE);
        } else {
            for (int i = 0; i < Lb; ++i) {
                int w = pi[a + i];
                if (b + i < Lp[w]) return false;
                OB += Op[w]; PB += Pp[w];
            }
            Bs AB;
            if (has_dag) for (int i = 0; i < Lb; ++i) AB |= anc[pi[a + i]];
            for (int t = a - 1; t >= b; --t) {
                int w = pi[t];
                if (t + Lb > Rp[w] || (has_dag && AB.test(w))) return false;
                OM += Op[w]; PM += Pp[w];
            }
            dCost = OB * PM - OM * PB;
            int pb = pi[b - 1], xb = pi[b], pa = pi[a - 1], na = pi[a + Lb];
            sr_diff3(SR.data(), stride, pb, u1, uL, xb, pa, na, pb, xb, pa, u1, uL, na, dG, dE);
        }
        return true;
    }

    inline bool eval_block_swap(const Vi& pi, int a, int L1, int L2, i64& dCost, i64& dG, i64& dE) const noexcept {
        if (a < 1 || L1 < 1 || L2 < 1 || L1 + L2 > MAX_CHAIN || a + L1 + L2 - 1 > N) return false;
        const i64* Op = data.O.data();
        const i64* Pp = data.p_in.data();
        const int* Lp = L.data();
        const int* Rp = Rb.data();
        i64 O1 = 0, P1 = 0, O2 = 0, P2 = 0;

        for (int i = 0; i < L1; ++i) {
            int w = pi[a + i];
            if (a + i + L2 > Rp[w]) return false;
            O1 += Op[w]; P1 += Pp[w];
        }
        for (int i = 0; i < L2; ++i) {
            int w = pi[a + L1 + i];
            if (a + i < Lp[w]) return false;
            O2 += Op[w]; P2 += Pp[w];
        }
        if (has_dag) {
            Bs DB1;
            for (int i = 0; i < L1; ++i) DB1 |= desc[pi[a + i]];
            for (int i = 0; i < L2; ++i) if (DB1.test(pi[a + L1 + i])) return false;
        }
        dCost = O2 * P1 - O1 * P2;
        int pa = pi[a - 1], u1 = pi[a], uL = pi[a + L1 - 1], v1 = pi[a + L1], vL = pi[a + L1 + L2 - 1], nb = pi[a + L1 + L2];
        sr_diff3(SR.data(), stride, pa, v1, vL, u1, uL, nb, pa, u1, uL, v1, vL, nb, dG, dE);
        return true;
    }

    inline bool eval_general_swap(const Vi& pi, int a, int b, i64& dCost, i64& dG, i64& dE) const noexcept {
        if (a > b) std::swap(a, b);
        if (a == b || a < 1 || b > N) return false;
        if (b == a + 1) return eval_adj_swap(pi, a, dCost, dG, dE);
        int u = pi[a], v = pi[b];
        if (a < L[v] || a > Rb[v] || b < L[u] || b > Rb[u]) return false;
        const auto& du = desc[u];
        if (has_dag && du.test(v)) return false;
        const auto& av = anc[v];
        const i64* Op = data.O.data();
        const i64* Pp = data.p_in.data();
        i64 mO = 0, mP = 0;
        for (int t = a + 1; t < b; ++t) {
            int w = pi[t];
            if (has_dag && (du.test(w) || av.test(w))) return false;
            mO += Op[w]; mP += Pp[w];
        }
        dCost = (Op[v] - Op[u]) * mP + mO * (Pp[u] - Pp[v]) + (Op[v] * Pp[u] - Op[u] * Pp[v]);
        int pa = pi[a - 1], na = pi[a + 1], pb = pi[b - 1], nb = pi[b + 1];
        const u32* sr = SR.data();
        u32 x1 = sr[pa * stride + v], x2 = sr[v * stride + na], x3 = sr[pb * stride + u], x4 = sr[u * stride + nb];
        u32 y1 = sr[pa * stride + u], y2 = sr[u * stride + na], y3 = sr[pb * stride + v], y4 = sr[v * stride + nb];
        dG = static_cast<i64>((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U)) -
             static_cast<i64>((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
        dE = static_cast<i64>((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U)) -
             static_cast<i64>((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
        return true;
    }

    inline void find_weak_chain(const Vi& pi, int seed_p, double tau_w, double inv_qg, int max_L, int& oa, int& oL) const noexcept {
        int lp = seed_p, rp = seed_p;
        while (lp > 1 && (rp - lp + 1) < max_L && edge_weight_combined(pi[lp - 1], pi[lp], inv_qg) > tau_w) --lp;
        while (rp < N && (rp - lp + 1) < max_L && edge_weight_combined(pi[rp], pi[rp + 1], inv_qg) > tau_w) ++rp;
        oa = lp; oL = rp - lp + 1;
    }

    // Short cost-reduction pull strictly preserving DAG + [L, R]
    bool repair_cost_only(Vi& pi, Vi& pos, EvalMetrics& cur, Xoshiro256SS& rng, double max_sec) const {
        if (cur.cost <= data.B) return true;
        double t_end = std::min(TIME_LIMIT_SEC, elapsed_sec() + max_sec);
        int nm = static_cast<int>(movable_nodes.size());
        if (nm == 0) return false;
        for (int st = 0; st < 8192 && cur.cost > data.B; ++st) {
            if ((st & 255) == 0 && elapsed_sec() >= t_end) break;
            i64 dC = 0, dG = 0, dE = 0;
            u32 op = rng.next_u32(100);
            if (op < 40) {
                int k = rng.next_range(1, N - 1);
                if (eval_adj_swap(pi, k, dC, dG, dE) && dC < 0) {
                    apply_swap(pi, pos, k, k + 1); cur.cost += dC; cur.G_int += dG; cur.E_int += dE;
                }
            } else if (op < 80) {
                int u = movable_nodes[rng.next_u32(static_cast<u32>(nm))], a = pos[u];
                if (L[u] < Rb[u]) {
                    int b = rng.next_range(L[u], Rb[u] - 1);
                    if (b >= a) ++b;
                    if (eval_insertion(pi, a, b, dC, dG, dE) && dC < 0) {
                        apply_insertion(pi, pos, a, b); cur.cost += dC; cur.G_int += dG; cur.E_int += dE;
                    }
                }
            } else if (N >= 4) {
                int L1 = rng.next_range(1, std::min(4, N - 2)), L2 = rng.next_range(1, std::min(4, N - L1));
                int a = rng.next_range(1, N - L1 - L2 + 1);
                if (eval_block_swap(pi, a, L1, L2, dC, dG, dE) && dC < 0) {
                    apply_block_swap(pi, pos, a, L1, L2); cur.cost += dC; cur.G_int += dG; cur.E_int += dE;
                }
            }
        }
        cur.F = calc_F(cur.cost, cur.G_int, cur.E_int);
        return cur.cost <= data.B;
    }

    // ==================== Auto-Calibrated Temperature Sampling ====================

    std::pair<double, double> calibrate_temperatures(
        const Vi& pi, const Vi& pos, const EvalMetrics& cur, i64 cost_cap,
        Xoshiro256SS& rng, double T_scale, double& out_dmed
    ) const {
        std::vector<double> negs;
        negs.reserve(512);
        int nm = static_cast<int>(movable_nodes.size());
        for (int tr = 0; tr < 4096 && negs.size() < 512; ++tr) {
            i64 dC = 0, dG = 0, dE = 0;
            bool ok = false;
            u32 op = rng.next_u32(100);
            if (op < 25) {
                ok = eval_adj_swap(pi, rng.next_range(1, N - 1), dC, dG, dE);
            } else if (op < 60) {
                int u = movable_nodes[rng.next_u32(static_cast<u32>(nm))], a = pos[u];
                int lo = std::max(L[u], a - 24), hi = std::min(Rb[u], a + 24);
                if (lo < hi) { int b = rng.next_range(lo, hi - 1); if (b >= a) ++b; ok = eval_insertion(pi, a, b, dC, dG, dE); }
            } else if (op < 80) {
                int u = movable_nodes[rng.next_u32(static_cast<u32>(nm))];
                const auto& cl = cand_out[u];
                if (!cl.empty()) {
                    int v = cl[rng.next_u32(static_cast<u32>(cl.size()))], a = pos[u], p = pos[v];
                    ok = eval_insertion(pi, a, (a < p) ? (p - 1) : p, dC, dG, dE);
                }
            } else if (N >= 3) {
                int u = movable_nodes[rng.next_u32(static_cast<u32>(nm))], a = pos[u];
                int b = rng.next_range(L[u], Rb[u] - 1); if (b >= a) ++b;
                ok = eval_general_swap(pi, a, b, dC, dG, dE);
            }
            if (!ok || cur.cost + dC > cost_cap) continue;
            double dF = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE) - cur.F;
            if (dF < -1e-12) negs.push_back(-dF);
        }
        double dmed = 0.0;
        if (!negs.empty()) {
            std::size_t mid = negs.size() / 2;
            std::nth_element(negs.begin(), negs.begin() + static_cast<std::ptrdiff_t>(mid), negs.end());
            dmed = negs[mid];
        }
        out_dmed = dmed;
        double qg = std::max(10.0, Q_sum + static_cast<double>(cur.G_int) * 1e-3);
        double T0 = T_scale * std::max(dmed, std::max(10.0 / qg, 0.0003));
        double T1 = std::max(1e-8, 0.02 / qg);
        if (T1 >= T0) T1 = T0 * 0.01;
        return {T0, T1};
    }

    // ==================== Phase 2 SA Engine ====================

    void run_sa_stage(
        Vi& pi, EvalMetrics& cur, Vi& best_pi, EvalMetrics& best_m,
        const Vi& fallback_pi, const EvalMetrics& fallback_m,
        Xoshiro256SS& rng, double stage_end_sec, bool enable_osc, double T_scale
    ) const {
        if (N <= 1 || movable_nodes.empty()) return;
        double sa_start = elapsed_sec(), sa_bud = stage_end_sec - sa_start;
        if (sa_bud <= 0.005) return;

        Vi pos;
        build_pos(pi, pos, N);

        i64 B = data.B;
        bool use_osc = enable_osc && (rho_B >= 0.65 || cur.cost > (B * 88) / 100);
        double eps_init = use_osc ? ((rho_B > 0.92) ? 0.040 : 0.025) : 0.0;
        i64 init_cap = use_osc ? (B + static_cast<i64>(static_cast<double>(B) * eps_init)) : B;

        double dmed = 0.0;
        auto temps = calibrate_temperatures(pi, pos, cur, init_cap, rng, T_scale, dmed);
        double T0 = temps.first, T1 = temps.second, tratio = T1 / T0;
        double T = T0, inv_T = 1.0 / T, cut = -12.0 * T;

        double lam_B = std::clamp(std::max(2.0, 4.0 * (dmed / 0.005)), 2.0, 40.0);
        double eps = eps_init, mu_B = use_osc ? (0.5 * T) : 0.0;
        i64 cost_cap = init_cap;
        bool tightened = !use_osc;

        auto cost_pen = [&](i64 c) noexcept -> double {
            return (!use_osc || c <= B) ? 0.0 : (lam_B * static_cast<double>(c - B) * inv_B + mu_B);
        };

        double cur_pen = cost_pen(cur.cost), cur_eff = cur.F - cur_pen;
        double cur_qg = std::max(1e-12, Q_sum + static_cast<double>(cur.G_int) * 1e-3), inv_qg = 1.0 / cur_qg;
        double tau_w = compute_weak_edge_threshold(pi, inv_qg);
        int nm = static_cast<int>(movable_nodes.size());

        static constexpr int NOPS = 7;
        const double floors[NOPS] = {0.04, 0.18, 0.06, 0.04, 0.05, 0.04, 0.04};
        double op_w[NOPS] = {0.12, 0.34, 0.16, 0.10, 0.12, 0.08, 0.08};
        u32 cdf[NOPS];
        auto rebuild_cdf = [&]() {
            double s = 0.0;
            for (int i = 0; i < NOPS; ++i) s += op_w[i];
            u32 acc = 0;
            for (int i = 0; i < NOPS - 1; ++i) {
                acc += static_cast<u32>(std::llround((op_w[i] / s) * 1024.0));
                cdf[i] = std::min<u32>(1023U, acc);
            }
            cdf[NOPS - 1] = 1024U;
        };
        rebuild_cdf();
        u32 op_try[NOPS] = {0}, op_acc[NOPS] = {0}, op_imp[NOPS] = {0};

        u64 iter = 0;
        u32 w_acc = 0, w_feas = 0;

        while (true) {
            if ((iter & 2047ULL) == 0ULL) {
                double now_s = elapsed_sec();
                if (now_s >= stage_end_sec || now_s >= TIME_LIMIT_SEC) break;
                double prog = std::min(1.0, (now_s - sa_start) / sa_bud);
                T = T0 * std::pow(tratio, prog);
                inv_T = 1.0 / T;
                cut = -12.0 * T;
                tau_w = compute_weak_edge_threshold(pi, inv_qg);

                if (use_osc) {
                    if (w_acc > 0) {
                        double fr = static_cast<double>(w_feas) / static_cast<double>(w_acc);
                        if (fr < 0.50) lam_B = std::min(500.0, lam_B * 1.25);
                        else if (fr > 0.85 && rho_B > 0.70 && prog < 0.88) lam_B = std::max(1.0, lam_B * 0.85);
                    } else if (cur.cost > B) {
                        lam_B = std::min(500.0, lam_B * 1.25);
                    }
                    w_acc = 0; w_feas = 0;

                    if (prog < 0.88) {
                        eps = eps_init * (1.0 - prog / 0.88);
                        cost_cap = B + static_cast<i64>(static_cast<double>(B) * eps);
                        mu_B = 0.5 * T;
                    } else {
                        eps = 0.0; cost_cap = B; mu_B = 0.0;
                        if (!tightened) {
                            tightened = true;
                            if (cur.cost > B) {
                                if (!repair_cost_only(pi, pos, cur, rng, 0.012)) {
                                    if (best_m.F > -1e90 && best_m.cost <= B) { pi = best_pi; cur = best_m; }
                                    else { pi = fallback_pi; cur = fallback_m; }
                                    build_pos(pi, pos, N);
                                } else if (cur.F > best_m.F + 1e-13) {
                                    EvalMetrics ex = evaluate_exact(pi);
                                    if (ex.cost <= B && ex.F > best_m.F) { best_m = ex; best_pi = pi; }
                                    cur = ex;
                                }
                                cur_qg = std::max(1e-12, Q_sum + static_cast<double>(cur.G_int) * 1e-3);
                                inv_qg = 1.0 / cur_qg;
                                tau_w = compute_weak_edge_threshold(pi, inv_qg);
                            }
                        }
                    }
                    cur_pen = cost_pen(cur.cost);
                    cur_eff = cur.F - cur_pen;
                }

                if (iter > 0 && (iter & 4095ULL) == 0ULL) {
                    double sc[NOPS], ss = 0.0;
                    for (int i = 0; i < NOPS; ++i) {
                        sc[i] = static_cast<double>(op_acc[i] + 5U * op_imp[i] + 1U) / static_cast<double>(op_try[i] + 16U);
                        ss += sc[i];
                        op_try[i] = op_acc[i] = op_imp[i] = 0;
                    }
                    if (ss > 0.0) {
                        for (int i = 0; i < NOPS; ++i) op_w[i] = std::max(floors[i], 0.75 * op_w[i] + 0.25 * (sc[i] / ss));
                        rebuild_cdf();
                    }
                }
            }
            ++iter;

            i64 dC = 0, dG = 0, dE = 0;
            bool ok = false;
            int mtype = 0, ma = 0, mb = 0, mL1 = 0, mL2 = 0;

            u32 rop = rng.next_u32(1024);
            int oid = 0;
            while (oid < NOPS - 1 && rop >= cdf[oid]) ++oid;
            ++op_try[oid];

            if (oid == 0) {
                ma = rng.next_range(1, N - 1); mtype = 1;
                ok = eval_adj_swap(pi, ma, dC, dG, dE);
            } else if (oid == 1) {
                int u = rng.next_range(1, N);
                bool u_fix = (L[u] == Rb[u]), out_d = (rng.next_u32(2) == 0);
                const auto& cl = out_d ? cand_out[u] : cand_in[u];
                if (!cl.empty()) {
                    int v = cl[rng.next_u32(static_cast<u32>(cl.size()))], a = pos[u], p = pos[v];
                    u32 sub = rng.next_u32(100);
                    if (!u_fix) {
                        if (out_d) {
                            if (sub < 55) {
                                int b = (a < p) ? (p - 1) : p;
                                if (b != a) { mtype = 2; ma = a; mb = b; ok = eval_insertion(pi, ma, mb, dC, dG, dE); }
                            } else if (sub < 80 && N >= 4) {
                                int Lb = rng.next_range(2, std::min(4, N - 1)), bs = a - Lb + 1;
                                if (bs >= 1 && (p < bs || p > a)) {
                                    int b = (a < p) ? (p - Lb) : p;
                                    if (b != bs && b >= 1 && b + Lb - 1 <= N) { mtype = 3; ma = bs; mL1 = Lb; mb = b; ok = eval_or_opt(pi, ma, mL1, mb, dC, dG, dE); }
                                }
                            } else if (N >= 3 && p > 1) {
                                int tp = p - 1;
                                if (a != tp && a != p) {
                                    ma = std::min(a, tp); mb = std::max(a, tp); mtype = (mb == ma + 1) ? 1 : 5;
                                    ok = (mtype == 1) ? eval_adj_swap(pi, ma, dC, dG, dE) : eval_general_swap(pi, ma, mb, dC, dG, dE);
                                }
                            }
                        } else {
                            if (sub < 55) {
                                int b = (a < p) ? p : (p + 1);
                                if (b != a && b <= N) { mtype = 2; ma = a; mb = b; ok = eval_insertion(pi, ma, mb, dC, dG, dE); }
                            } else if (sub < 80 && N >= 4) {
                                int Lb = rng.next_range(2, std::min(4, N - 1));
                                if (a + Lb - 1 <= N && (p < a || p > a + Lb - 1)) {
                                    int b = (a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1);
                                    if (b != a && b >= 1 && b + Lb - 1 <= N) { mtype = 3; ma = a; mL1 = Lb; mb = b; ok = eval_or_opt(pi, ma, mL1, mb, dC, dG, dE); }
                                }
                            } else if (N >= 3 && p < N) {
                                int tp = p + 1;
                                if (a != tp && a != p) {
                                    ma = std::min(a, tp); mb = std::max(a, tp); mtype = (mb == ma + 1) ? 1 : 5;
                                    ok = (mtype == 1) ? eval_adj_swap(pi, ma, dC, dG, dE) : eval_general_swap(pi, ma, mb, dC, dG, dE);
                                }
                            }
                        }
                    } else if (L[v] < Rb[v]) {
                        int tp = out_d ? (a + 1) : (a - 1);
                        if (tp >= 1 && tp <= N && p != tp) {
                            bool same_side = out_d ? (p > a) : (p < a);
                            if (same_side && sub < 65) {
                                mtype = 2; ma = p; mb = tp; ok = eval_insertion(pi, ma, mb, dC, dG, dE);
                            } else if (N >= 3) {
                                ma = std::min(p, tp); mb = std::max(p, tp); mtype = (mb == ma + 1) ? 1 : 5;
                                ok = (mtype == 1) ? eval_adj_swap(pi, ma, dC, dG, dE) : eval_general_swap(pi, ma, mb, dC, dG, dE);
                            }
                        }
                    }
                }
            } else if (oid == 2) {
                int u = movable_nodes[rng.next_u32(static_cast<u32>(nm))], a = pos[u];
                int lo = L[u], hi = Rb[u];
                if ((iter & 1ULL) != 0ULL) { lo = std::max(lo, a - 24); hi = std::min(hi, a + 24); }
                if (lo < hi) {
                    int b = rng.next_range(lo, hi - 1); if (b >= a) ++b;
                    mtype = 2; ma = a; mb = b; ok = eval_insertion(pi, ma, mb, dC, dG, dE);
                }
            } else if (oid == 3 && N >= 3) {
                int Lb = rng.next_range(2, std::min(5, N - 1)), a = rng.next_range(1, N - Lb + 1);
                int lo = 1, hi = N - Lb + 1;
                for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = std::max(lo, L[w] - i); hi = std::min(hi, Rb[w] - i); }
                if ((iter & 1ULL) != 0ULL) { lo = std::max(lo, a - 32); hi = std::min(hi, a + 32); }
                if (lo < hi) {
                    int b = rng.next_range(lo, hi - 1); if (b >= a) ++b;
                    mtype = 3; ma = a; mL1 = Lb; mb = b; ok = eval_or_opt(pi, ma, mL1, mb, dC, dG, dE);
                }
            } else if (oid == 4 && N >= 4) {
                int a = 1, Lb = 1;
                find_weak_chain(pi, rng.next_range(1, N), tau_w, inv_qg, std::min(MAX_CHAIN, N - 1), a, Lb);
                if (Lb >= 2 && Lb < N) {
                    int lo = 1, hi = N - Lb + 1;
                    for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = std::max(lo, L[w] - i); hi = std::min(hi, Rb[w] - i); }
                    if (lo < hi) {
                        int b = a;
                        if (rng.next_u32(2) == 0) {
                            bool ue = (rng.next_u32(2) == 0);
                            const auto& cl = ue ? cand_out[pi[a + Lb - 1]] : cand_in[pi[a]];
                            if (!cl.empty()) {
                                int p = pos[cl[rng.next_u32(static_cast<u32>(cl.size()))]];
                                if (p < a || p > a + Lb - 1) b = ue ? ((a + Lb - 1 < p) ? (p - Lb) : p) : ((a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1));
                            }
                        }
                        if (b == a || b < lo || b > hi) {
                            int wlo = std::max(lo, a - 48), whi = std::min(hi, a + 48);
                            int rlo = (wlo < whi) ? wlo : lo, rhi = (wlo < whi) ? whi : hi;
                            b = rng.next_range(rlo, rhi - 1); if (b >= a) ++b;
                        }
                        if (b != a && b >= lo && b <= hi) { mtype = 3; ma = a; mL1 = Lb; mb = b; ok = eval_or_opt(pi, ma, mL1, mb, dC, dG, dE); }
                    }
                }
            } else if (oid == 5 && N >= 3) {
                if (rng.next_u32(100) < 60 || N < 5) {
                    int ms = std::min(8, N), L1 = rng.next_range(1, std::min(4, ms - 1));
                    int mn2 = (L1 == 1) ? 2 : 1, mx2 = std::min(4, ms - L1);
                    if (mn2 <= mx2) {
                        int L2 = rng.next_range(mn2, mx2), a = rng.next_range(1, N - L1 - L2 + 1);
                        mtype = 4; ma = a; mL1 = L1; mL2 = L2; ok = eval_block_swap(pi, ma, mL1, mL2, dC, dG, dE);
                    }
                } else {
                    int k = rng.next_range(1, N - 1), l1 = k, r2 = k + 1;
                    while (l1 > 1 && (k - l1 + 1) < 12 && edge_weight_combined(pi[l1 - 1], pi[l1], inv_qg) > tau_w) --l1;
                    while (r2 < N && (r2 - k) < 12 && edge_weight_combined(pi[r2], pi[r2 + 1], inv_qg) > tau_w) ++r2;
                    int L1 = k - l1 + 1, L2 = r2 - k;
                    if (L1 + L2 >= 3 && L1 + L2 <= MAX_CHAIN) {
                        mtype = 4; ma = l1; mL1 = L1; mL2 = L2; ok = eval_block_swap(pi, ma, mL1, mL2, dC, dG, dE);
                    }
                }
            } else if (N >= 3) {
                int u = movable_nodes[rng.next_u32(static_cast<u32>(nm))], a = pos[u];
                if (L[u] < Rb[u]) {
                    int b = rng.next_range(L[u], Rb[u] - 1); if (b >= a) ++b;
                    ma = std::min(a, b); mb = std::max(a, b); mtype = (mb == ma + 1) ? 1 : 5;
                    ok = (mtype == 1) ? eval_adj_swap(pi, ma, dC, dG, dE) : eval_general_swap(pi, ma, mb, dC, dG, dE);
                }
            }

            if (!ok) continue;
            i64 nc = cur.cost + dC;
            if (nc > cost_cap) continue;

            // Exact concave upper-bound filter: ln(1 + y) <= y skips std::log/std::exp on clearly bad moves
            double dG_d = static_cast<double>(dG) * 1e-3;
            double np = cost_pen(nc);
            if (cur_qg + dG_d > 1e-12) {
                double ub = dG_d * inv_qg - static_cast<double>(dC) * inv_B - static_cast<double>(dE) * 2e-6 - np + cur_pen;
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
                cur_qg = std::max(1e-12, Q_sum + static_cast<double>(nG) * 1e-3);
                inv_qg = 1.0 / cur_qg;

                ++op_acc[oid];
                if (dF_eff > 1e-12) ++op_imp[oid];
                if (use_osc) { ++w_acc; if (nc <= B) ++w_feas; }

                if (nc <= B && nraw > best_m.F + 1e-13) {
                    EvalMetrics ex = evaluate_exact(pi);
                    if (ex.cost <= B && ex.F > best_m.F) { best_m = ex; best_pi = pi; ++op_imp[oid]; }
                    cur = ex; cur_pen = cost_pen(cur.cost); cur_eff = cur.F - cur_pen;
                    cur_qg = std::max(1e-12, Q_sum + static_cast<double>(cur.G_int) * 1e-3);
                    inv_qg = 1.0 / cur_qg;
                }
            }
        }
    }

    // ==================== Enhanced Polish Hill Climbing ====================

    void polish_hill_climb(Vi& best_pi, EvalMetrics& best_m) const {
        if (N <= 1 || movable_nodes.empty() || elapsed_sec() >= TIME_LIMIT_SEC) return;
        Vi pi = best_pi, pos;
        EvalMetrics cur = evaluate_exact(pi);
        if (cur.cost > data.B) return;
        build_pos(pi, pos, N);

        i64 B = data.B;
        bool improved = true;
        auto accept = [&](i64 dC, i64 dG, i64 dE) noexcept -> bool {
            if (cur.cost + dC > B) return false;
            double nF = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
            if (nF > cur.F + 1e-13) { cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nF; improved = true; return true; }
            return false;
        };
        auto try_ins = [&](int a, int b) noexcept -> bool {
            i64 dC = 0, dG = 0, dE = 0;
            if (eval_insertion(pi, a, b, dC, dG, dE) && accept(dC, dG, dE)) { apply_insertion(pi, pos, a, b); return true; }
            return false;
        };
        auto try_swp = [&](int a, int b) noexcept -> bool {
            i64 dC = 0, dG = 0, dE = 0;
            if (eval_general_swap(pi, a, b, dC, dG, dE) && accept(dC, dG, dE)) { apply_swap(pi, pos, std::min(a, b), std::max(a, b)); return true; }
            return false;
        };
        auto try_or = [&](int a, int Lb, int b) noexcept -> bool {
            i64 dC = 0, dG = 0, dE = 0;
            if (eval_or_opt(pi, a, Lb, b, dC, dG, dE) && accept(dC, dG, dE)) { apply_or_opt(pi, pos, a, Lb, b); return true; }
            return false;
        };

        u64 chk = 0;
        while (improved && elapsed_sec() < TIME_LIMIT_SEC) {
            improved = false;

            // 1. Adjacent Swap
            for (int k = 1; k < N; ++k) {
                i64 dC = 0, dG = 0, dE = 0;
                if (eval_adj_swap(pi, k, dC, dG, dE) && accept(dC, dG, dE)) apply_swap(pi, pos, k, k + 1);
            }
            if (elapsed_sec() >= TIME_LIMIT_SEC) break;

            // 2. Candidate Insertion & 2-Swap (both cand_out & cand_in, all u = 1..N including fixed anchors)
            for (int u = 1; u <= N; ++u) {
                if ((++chk & 63ULL) == 0ULL && elapsed_sec() >= TIME_LIMIT_SEC) break;
                bool um = (L[u] < Rb[u]);
                for (int v : cand_out[u]) {
                    int a = pos[u], p = pos[v];
                    if (a == p - 1) continue;
                    if (um) {
                        if (try_ins(a, (a < p) ? (p - 1) : p)) continue;
                        if (p > 1 && a != p - 1 && a != p) try_swp(a, p - 1);
                    } else if (L[v] < Rb[v] && a < N) {
                        if (p > a) { if (!try_ins(p, a + 1)) try_swp(p, a + 1); }
                        else try_swp(p, a + 1);
                    }
                }
                for (int v : cand_in[u]) {
                    int a = pos[u], p = pos[v];
                    if (a == p + 1) continue;
                    if (um) {
                        if (try_ins(a, (a < p) ? p : (p + 1))) continue;
                        if (p < N && a != p + 1 && a != p) try_swp(a, p + 1);
                    } else if (L[v] < Rb[v] && a > 1) {
                        if (p < a) { if (!try_ins(p, a - 1)) try_swp(p, a - 1); }
                        else try_swp(p, a - 1);
                    }
                }
            }
            if (elapsed_sec() >= TIME_LIMIT_SEC) break;

            // 3. Candidate Or-opt (L=2..4) using both cand_out[uL] and cand_in[u1]
            for (int Lb = 2; Lb <= std::min(4, N - 1); ++Lb) {
                if (elapsed_sec() >= TIME_LIMIT_SEC) break;
                for (int a = 1; a <= N - Lb + 1; ++a) {
                    if ((++chk & 63ULL) == 0ULL && elapsed_sec() >= TIME_LIMIT_SEC) break;
                    bool done = false;
                    for (int v : cand_out[pi[a + Lb - 1]]) {
                        int p = pos[v];
                        if (p >= a && p <= a + Lb - 1) continue;
                        if (try_or(a, Lb, (a + Lb - 1 < p) ? (p - Lb) : p)) { done = true; break; }
                    }
                    if (done) continue;
                    for (int v : cand_in[pi[a]]) {
                        int p = pos[v];
                        if (p >= a && p <= a + Lb - 1) continue;
                        if (try_or(a, Lb, (a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1))) break;
                    }
                }
            }
            if (elapsed_sec() >= TIME_LIMIT_SEC) break;

            // 4. Weak-Edge Chain Shift (L=2..24) + Adjacent Block Swap
            if (N >= 4) {
                double inv_qg = 1.0 / std::max(10.0, Q_sum + static_cast<double>(cur.G_int) * 1e-3);
                double tau_w = compute_weak_edge_threshold(pi, inv_qg);
                for (int a = 1; a <= N && elapsed_sec() < TIME_LIMIT_SEC;) {
                    int r = a;
                    while (r < N && (r - a + 1) < std::min(MAX_CHAIN, N - 1) &&
                           edge_weight_combined(pi[r], pi[r + 1], inv_qg) > tau_w) ++r;
                    int Lb = r - a + 1;
                    if (Lb >= 2 && Lb < N) {
                        int lo = 1, hi = N - Lb + 1;
                        for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = std::max(lo, L[w] - i); hi = std::min(hi, Rb[w] - i); }
                        bool sh = false;
                        for (int v : cand_out[pi[r]]) {
                            int p = pos[v];
                            if (p >= a && p <= r) continue;
                            int b = (r < p) ? (p - Lb) : p;
                            if (b >= lo && b <= hi && try_or(a, Lb, b)) { sh = true; break; }
                        }
                        if (!sh && Lb >= 5) {
                            for (int b = std::max(lo, a - 40); b <= std::min(hi, a + 40); ++b) {
                                if (b != a && try_or(a, Lb, b)) break;
                            }
                        }
                    }
                    a = r + 1;
                }
                for (int p = 1; p <= N - 2; ++p) {
                    if ((++chk & 63ULL) == 0ULL && elapsed_sec() >= TIME_LIMIT_SEC) break;
                    for (int L1 = 1; L1 <= 4; ++L1) {
                        for (int L2 = 1; L2 <= 4; ++L2) {
                            if (L1 + L2 < 3 || p + L1 + L2 - 1 > N) continue;
                            i64 dC = 0, dG = 0, dE = 0;
                            if (eval_block_swap(pi, p, L1, L2, dC, dG, dE) && accept(dC, dG, dE))
                                apply_block_swap(pi, pos, p, L1, L2);
                        }
                    }
                }
            }
            if (elapsed_sec() >= TIME_LIMIT_SEC) break;

            // 5. Local-window General 2-Swap (|b - a| <= 40)
            for (int a = 1; a < N; ++a) {
                if ((++chk & 63ULL) == 0ULL && elapsed_sec() >= TIME_LIMIT_SEC) break;
                int b_max = std::min({N, a + 40, Rb[pi[a]]});
                for (int b = a + 2; b <= b_max; ++b) if (try_swp(a, b)) break;
            }

            cur = evaluate_exact(pi);
            if (cur.cost <= B && cur.F > best_m.F) { best_m = cur; best_pi = pi; }
        }
    }

    // ==================== Exact Sliding-Window Bitmask DP (K <= 10) ====================

    void window_dp_sweep(Vi& best_pi, EvalMetrics& best_m, int max_K) const {
        int K = std::min(N, std::min(10, max_K));
        if (K < 2 || movable_nodes.empty() || elapsed_sec() >= TIME_LIMIT_SEC) return;

        Vi pi = best_pi;
        EvalMetrics cur = evaluate_exact(pi);
        if (cur.cost > data.B) return;

        std::vector<i64> pref_T(N + 2, 0), mask_T(1 << K, 0);
        auto rebuild_pref = [&]() {
            i64 t = data.L0;
            for (int k = 1; k <= N; ++k) { pref_T[k] = t; t += data.O[pi[k]]; }
        };
        rebuild_pref();

        int full = (1 << K) - 1;
        std::vector<double> dp((1 << K) * K, -1e100);
        std::vector<int8_t> par((1 << K) * K, -1);
        Vi popcnt(1 << K, 0);
        for (int m = 1; m <= full; ++m) popcnt[m] = popcnt[m >> 1] + (m & 1);

        const u32* sr = SR.data();
        int step = std::max(1, K / 3);
        const int last_p = N - K + 1;
        const double mults[7] = {1.0, 2.0, 5.0, 12.0, 30.0, 80.0, 250.0};

        for (int pass = 0; pass < 2 && elapsed_sec() < TIME_LIMIT_SEC; ++pass) {
            bool any_imp = false;
            for (int p = 1; p <= last_p; ) {
                if (elapsed_sec() >= TIME_LIMIT_SEC) break;
                int nd[10], am[10] = {0};
                bool all_fix = true;
                for (int i = 0; i < K; ++i) { nd[i] = pi[p + i]; if (L[nd[i]] < Rb[nd[i]]) all_fix = false; }
                if (!all_fix) {
                if (has_dag) {
                    for (int i = 0; i < K; ++i)
                        for (int j = 0; j < K; ++j)
                            if (i != j && anc[nd[i]].test(nd[j])) am[i] |= (1 << j);
                }

                i64 Tp = pref_T[p], cur_wc = 0, tt = Tp;
                for (int i = 0; i < K; ++i) { int u = nd[i]; cur_wc += data.p_in[u] * tt + data.p_out[u] * data.O[u]; tt += data.O[u]; }
                i64 max_wc = cur_wc + (data.B - cur.cost);
                int pnd = pi[p - 1], nnd = pi[p + K];
                double inv_qg = 1.0 / std::max(10.0, Q_sum + static_cast<double>(cur.G_int) * 1e-3);

                double we[10][10], wp[10], wn[10];
                auto edge_w = [&](int a, int b) noexcept -> double {
                    u32 pk = sr[a * stride + b];
                    return static_cast<double>(pk >> 10U) * (1e-3 * inv_qg) - static_cast<double>(pk & 1023U) * 2e-6;
                };
                for (int i = 0; i < K; ++i) {
                    wp[i] = (pnd > 0) ? edge_w(pnd, nd[i]) : 0.0;
                    wn[i] = (nnd > 0) ? edge_w(nd[i], nnd) : 0.0;
                    for (int j = 0; j < K; ++j) we[i][j] = (i == j) ? 0.0 : edge_w(nd[i], nd[j]);
                }

                mask_T[0] = Tp;
                for (int m = 1; m <= full; ++m) {
                    int b = __builtin_ctz(static_cast<unsigned>(m));
                    mask_T[m] = mask_T[m ^ (1 << b)] + data.O[nd[b]];
                }

                for (int mi = 0; mi < 7; ++mi) {
                    double lam = mults[mi] * inv_B;
                    std::fill(dp.begin(), dp.end(), -1e100);
                    for (int i = 0; i < K; ++i) {
                        int u = nd[i];
                        if (am[i] == 0 && L[u] <= p && p <= Rb[u]) {
                            dp[(1 << i) * K + i] = wp[i] - static_cast<double>(data.p_in[u] * Tp + data.p_out[u] * data.O[u]) * lam;
                            par[(1 << i) * K + i] = -1;
                        }
                    }
                    for (int m = 1; m < full; ++m) {
                        int bm = m * K;
                        bool reach = false;
                        for (int l = 0; l < K; ++l) if (dp[bm + l] > -1e90) { reach = true; break; }
                        if (!reach) continue;
                        int pnext = p + popcnt[m];
                        i64 Tnow = mask_T[m];
                        for (int rem = full ^ m; rem;) {
                            int nxt = __builtin_ctz(static_cast<unsigned>(rem));
                            rem ^= (1 << nxt);
                            int u = nd[nxt];
                            if ((am[nxt] & m) != am[nxt] || pnext < L[u] || pnext > Rb[u]) continue;
                            double cv = static_cast<double>(data.p_in[u] * Tnow + data.p_out[u] * data.O[u]) * lam;
                            double bv = -1e100;
                            int8_t bl = -1;
                            for (int mm = m; mm;) {
                                int last = __builtin_ctz(static_cast<unsigned>(mm));
                                mm ^= (1 << last);
                                double pv = dp[bm + last];
                                if (pv <= -1e90) continue;
                                double v = pv + we[last][nxt] - cv;
                                if (v > bv) { bv = v; bl = static_cast<int8_t>(last); }
                            }
                            if (bl >= 0) {
                                int idx = (m | (1 << nxt)) * K + nxt;
                                if (bv > dp[idx]) { dp[idx] = bv; par[idx] = bl; }
                            }
                        }
                    }

                    double bend = -1e100;
                    int blast = -1;
                    for (int l = 0; l < K; ++l) {
                        if (dp[full * K + l] <= -1e90) continue;
                        double v = dp[full * K + l] + wn[l];
                        if (v > bend) { bend = v; blast = l; }
                    }
                    if (blast < 0) break;

                    int ord[10];
                    for (int i = K - 1, cm = full, cl = blast; i >= 0; --i) {
                        ord[i] = nd[cl];
                        int pl = par[cm * K + cl];
                        cm ^= (1 << cl); cl = pl;
                    }
                    i64 nwc = 0, t2 = Tp;
                    for (int i = 0; i < K; ++i) { nwc += data.p_in[ord[i]] * t2 + data.p_out[ord[i]] * data.O[ord[i]]; t2 += data.O[ord[i]]; }
                    if (nwc <= max_wc) {
                        i64 og = 0, oe = 0, ng = 0, ne = 0;
                        auto ae = [&](int u, int v, i64& g, i64& e) noexcept { u32 pk = sr[u * stride + v]; g += static_cast<i64>(pk >> 10U); e += static_cast<i64>(pk & 1023U); };
                        ae(pnd, nd[0], og, oe); ae(pnd, ord[0], ng, ne);
                        for (int i = 0; i + 1 < K; ++i) { ae(nd[i], nd[i + 1], og, oe); ae(ord[i], ord[i + 1], ng, ne); }
                        ae(nd[K - 1], nnd, og, oe); ae(ord[K - 1], nnd, ng, ne);
                        i64 nc = cur.cost + (nwc - cur_wc), nG = cur.G_int + (ng - og), nE = cur.E_int + (ne - oe);
                        double nF = calc_F(nc, nG, nE);
                        if (nc <= data.B && nF > cur.F + 1e-12) {
                            for (int i = 0; i < K; ++i) pi[p + i] = ord[i];
                            cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nF;
                            rebuild_pref();
                            any_imp = true;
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
    }

    // ==================== Controlled ILS Perturbation ====================

    void perturb_solution(Vi& pi, EvalMetrics& cur, Xoshiro256SS& rng) const {
        if (N <= 3 || movable_nodes.empty()) return;
        Vi pos;
        build_pos(pi, pos, N);
        i64 B = data.B, cap = (rho_B >= 0.65) ? (B + B / 40) : B;
        int nm = static_cast<int>(movable_nodes.size());

        if (rng.next_u32(2) == 0) {
            double inv_qg = 1.0 / std::max(10.0, Q_sum + static_cast<double>(cur.G_int) * 1e-3);
            double tau_w = compute_weak_edge_threshold(pi, inv_qg);
            int kicks = rng.next_range(3, 6), done = 0;
            for (int tr = 0; tr < 256 && done < kicks; ++tr) {
                i64 dC = 0, dG = 0, dE = 0;
                u32 t = rng.next_u32(100);
                if (t < 40 && N >= 5) {
                    int a = 1, Lb = 1;
                    find_weak_chain(pi, rng.next_range(1, N), tau_w, inv_qg, std::min(16, N - 1), a, Lb);
                    if (Lb >= 2 && Lb < N) {
                        int lo = 1, hi = N - Lb + 1;
                        for (int i = 0; i < Lb; ++i) { int w = pi[a + i]; lo = std::max(lo, L[w] - i); hi = std::min(hi, Rb[w] - i); }
                        if (lo < hi) {
                            int rlo = std::max(lo, a - 40), rhi = std::min(hi, a + 40);
                            int b = rng.next_range(rlo, std::max(rlo, rhi - 1));
                            if (b >= a && b < rhi) ++b;
                            if (b != a && eval_or_opt(pi, a, Lb, b, dC, dG, dE) && cur.cost + dC <= cap) {
                                apply_or_opt(pi, pos, a, Lb, b); cur.cost += dC; cur.G_int += dG; cur.E_int += dE; ++done;
                            }
                        }
                    }
                } else if (t < 70 && N >= 4) {
                    int L1 = rng.next_range(1, std::min(4, N - 2)), L2 = rng.next_range(1, std::min(4, N - L1));
                    int a = rng.next_range(1, N - L1 - L2 + 1);
                    if (eval_block_swap(pi, a, L1, L2, dC, dG, dE) && cur.cost + dC <= cap) {
                        apply_block_swap(pi, pos, a, L1, L2); cur.cost += dC; cur.G_int += dG; cur.E_int += dE; ++done;
                    }
                } else {
                    int u = movable_nodes[rng.next_u32(static_cast<u32>(nm))], a = pos[u];
                    int lo = std::max(L[u], a - 28), hi = std::min(Rb[u], a + 28);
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
            int hi = std::min(12, nm);
            int lo = std::min(4, hi);
            int m = std::clamp(N / 30, lo, hi);
            std::vector<std::pair<double, int>> wl;
            wl.reserve(nm);
            double inv_qg = 1.0 / std::max(10.0, Q_sum + static_cast<double>(cur.G_int) * 1e-3);
            for (int u : movable_nodes) {
                int k = pos[u];
                u32 p1 = SR[pi[k - 1] * stride + u], p2 = SR[u * stride + pi[k + 1]];
                double wloc = static_cast<double>((p1 >> 10U) + (p2 >> 10U)) * (1e-3 * inv_qg) -
                              static_cast<double>((p1 & 1023U) + (p2 & 1023U)) * 2e-6;
                wl.push_back({wloc + rng.next_double() * (35.0 * inv_qg), u});
            }
            std::size_t km = std::min<std::size_t>(wl.size(), static_cast<std::size_t>(m));
            std::partial_sort(wl.begin(), wl.begin() + static_cast<std::ptrdiff_t>(km), wl.end());
            for (std::size_t i = 0; i < km; ++i) {
                int u = wl[i].second, a = pos[u], best_b = -1;
                double best_F = -1e100;
                i64 bdC = 0, bdG = 0, bdE = 0;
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
};

} // namespace solver_detail

inline std::vector<int> solve(const ProblemData& data) {
    if (data.N <= 0) return {};
    if (data.N == 1) return {1};

    solver_detail::SolverContext ctx(data);
    ctx.preprocess();
    solver_detail::Xoshiro256SS rng(0x20262291CAFEBEEFULL);

    struct SeedEntry { std::vector<int> pi; int vint = 0; solver_detail::EvalMetrics m; };
    std::vector<SeedEntry> valid_pool, infeasible_seeds;
    bool has_valid = false;
    std::vector<int> best_pi, last_verified_pi;
    solver_detail::EvalMetrics best_m;

    auto register_valid = [&](std::vector<int> cand, const solver_detail::EvalMetrics& m) {
        if (!has_valid || m.F > best_m.F) {
            has_valid = true; best_pi = cand; best_m = m;
            if (ctx.verify_strict_valid(best_pi)) last_verified_pi = best_pi;
        }
        valid_pool.push_back({std::move(cand), 0, m});
    };

    for (int mode = 0; mode < 30 && ctx.elapsed_sec() < solver_detail::TIME_LIMIT_SEC; ++mode) {
        std::vector<int> cand = ctx.build_constructive(mode, rng);
        int vint = ctx.compute_interval_violation(cand);
        solver_detail::EvalMetrics m = ctx.evaluate_exact(cand);
        if (vint == 0 && m.cost <= data.B) register_valid(std::move(cand), m);
        else infeasible_seeds.push_back({std::move(cand), vint, m});
    }

    if (!has_valid && !infeasible_seeds.empty()) {
        std::sort(infeasible_seeds.begin(), infeasible_seeds.end(), [&](const SeedEntry& a, const SeedEntry& b) {
            double ea = (a.m.cost > data.B) ? static_cast<double>(a.m.cost - data.B) * ctx.inv_B : 0.0;
            double eb = (b.m.cost > data.B) ? static_cast<double>(b.m.cost - data.B) * ctx.inv_B : 0.0;
            return (static_cast<double>(a.vint) + 100.0 * ea) < (static_cast<double>(b.vint) + 100.0 * eb);
        });
        for (int att = 0; !has_valid && ctx.elapsed_sec() < solver_detail::TIME_LIMIT_SEC; ++att) {
            std::vector<int> wpi = infeasible_seeds[static_cast<std::size_t>(att) % infeasible_seeds.size()].pi;
            solver_detail::EvalMetrics wm;
            double sl = std::min(0.50, solver_detail::TIME_LIMIT_SEC - ctx.elapsed_sec());
            if (sl <= 0.0) break;
            if (ctx.repair_feasibility(wpi, wm, rng, sl)) { register_valid(std::move(wpi), wm); break; }
        }
    } else if (has_valid && !infeasible_seeds.empty() && ctx.elapsed_sec() < solver_detail::TIME_LIMIT_SEC - 1.0) {
        int max_v = std::max(4, data.N / 20);
        int64_t max_c = data.B + data.B / 12;
        std::vector<std::size_t> prom;
        for (std::size_t i = 0; i < infeasible_seeds.size(); ++i) {
            const auto& s = infeasible_seeds[i];
            if (s.vint <= max_v && s.m.cost <= max_c && s.m.F > best_m.F) prom.push_back(i);
        }
        std::sort(prom.begin(), prom.end(), [&](std::size_t a, std::size_t b) { return infeasible_seeds[a].m.F > infeasible_seeds[b].m.F; });
        double dl = std::min(solver_detail::TIME_LIMIT_SEC - 1.0, ctx.elapsed_sec() + 0.15);
        for (std::size_t t = 0; t < std::min<std::size_t>(prom.size(), 3U); ++t) {
            double rem = dl - ctx.elapsed_sec();
            if (rem <= 0.01) break;
            std::vector<int> wpi = infeasible_seeds[prom[t]].pi;
            solver_detail::EvalMetrics wm;
            if (ctx.repair_feasibility(wpi, wm, rng, std::min(0.05, rem))) register_valid(std::move(wpi), wm);
        }
    }

    if (!has_valid) {
        best_pi = infeasible_seeds.empty() ? ctx.build_constructive(0, rng) : infeasible_seeds.front().pi;
        best_m = ctx.evaluate_exact(best_pi);
    } else if (!ctx.movable_nodes.empty() && ctx.elapsed_sec() < solver_detail::TIME_LIMIT_SEC) {
        if (data.N <= 10) {
            ctx.window_dp_sweep(best_pi, best_m, data.N);
            ctx.polish_hill_climb(best_pi, best_m);
            if (data.N >= 3 && ctx.elapsed_sec() < solver_detail::TIME_LIMIT_SEC - 0.30) {
                std::vector<int> cpi = best_pi;
                solver_detail::EvalMetrics cm = best_m;
                double se = std::min(solver_detail::TIME_LIMIT_SEC - 0.05, ctx.elapsed_sec() + 0.25);
                ctx.run_sa_stage(cpi, cm, best_pi, best_m, best_pi, best_m, rng, se, true, 1.0);
                ctx.polish_hill_climb(best_pi, best_m);
                ctx.window_dp_sweep(best_pi, best_m, data.N);
            }
        } else {
            std::vector<std::size_t> tour_idx;
            if (!valid_pool.empty()) {
                std::size_t bf = 0;
                for (std::size_t i = 1; i < valid_pool.size(); ++i) if (valid_pool[i].m.F > valid_pool[bf].m.F) bf = i;
                tour_idx.push_back(bf);
                std::size_t bc = bf;
                for (std::size_t i = 0; i < valid_pool.size(); ++i) {
                    if (valid_pool[i].pi != valid_pool[bf].pi && (bc == bf || valid_pool[i].m.cost < valid_pool[bc].m.cost)) bc = i;
                }
                if (bc != bf) tour_idx.push_back(bc);
                std::size_t bg = bf;
                for (std::size_t i = 0; i < valid_pool.size(); ++i) {
                    bool dup = false;
                    for (std::size_t pid : tour_idx) if (valid_pool[i].pi == valid_pool[pid].pi) { dup = true; break; }
                    if (!dup && (bg == bf || valid_pool[i].m.G_int > valid_pool[bg].m.G_int)) bg = i;
                }
                if (bg != bf) tour_idx.push_back(bg);
            }

            // Phase 2a: Multi-Start Tournament (~0.85s, max 22% remaining)
            double rem_tot = solver_detail::TIME_LIMIT_SEC - ctx.elapsed_sec();
            if (tour_idx.size() >= 2 && rem_tot > 1.5) {
                double slot_s = std::min(0.28, (rem_tot * 0.22) / static_cast<double>(tour_idx.size()));
                for (std::size_t id : tour_idx) {
                    double se = std::min(solver_detail::TIME_LIMIT_SEC - 1.2, ctx.elapsed_sec() + slot_s);
                    if (se <= ctx.elapsed_sec() + 0.01) break;
                    std::vector<int> cpi = valid_pool[id].pi;
                    solver_detail::EvalMetrics cm = valid_pool[id].m;
                    ctx.run_sa_stage(cpi, cm, best_pi, best_m, best_pi, best_m, rng, se, true, 1.2);
                }
            }

            // Hungarian #2 + Hybrid Candidate Rebuild
            if (ctx.elapsed_sec() < solver_detail::TIME_LIMIT_SEC - 1.0) {
                ctx.rebuild_candidates(static_cast<double>(best_m.G_int) * 1e-3);
            }

            // Phase 2b: Warm Deep Intensification SA up to 3.80s (T_scale = 0.65)
            if (ctx.elapsed_sec() < 3.75) {
                std::vector<int> cpi = best_pi;
                solver_detail::EvalMetrics cm = best_m;
                ctx.run_sa_stage(cpi, cm, best_pi, best_m, best_pi, best_m, rng, 3.80, true, 0.65);
            }

            // Phase 2c: Baseline Polish + Exact Sliding-Window DP (K = 10)
            ctx.polish_hill_climb(best_pi, best_m);
            ctx.window_dp_sweep(best_pi, best_m, 10);

            // Multi-Stage ILS Loop (3.80s -> 4.68s)
            while (ctx.elapsed_sec() < solver_detail::TIME_LIMIT_SEC - 0.04) {
                std::vector<int> wpi = best_pi;
                solver_detail::EvalMetrics wm = best_m;
                ctx.perturb_solution(wpi, wm, rng);

                std::vector<int> cbp;
                solver_detail::EvalMetrics cbm;
                if (wm.cost <= data.B) {
                    cbp = wpi;
                    cbm = wm;
                }

                double rem = solver_detail::TIME_LIMIT_SEC - ctx.elapsed_sec();
                double sl = std::min(0.18, std::max(0.03, rem - 0.05));
                double se = std::min(solver_detail::TIME_LIMIT_SEC - 0.03, ctx.elapsed_sec() + sl);
                if (se > ctx.elapsed_sec() + 0.01) {
                    ctx.run_sa_stage(wpi, wm, cbp, cbm, best_pi, best_m, rng, se, true, 0.35);
                }
                if (cbm.F > -1e90 && cbm.cost <= data.B) {
                    bool is_new_best = (cbm.F > best_m.F);
                    bool distinct = is_new_best || (cbp != best_pi);
                    if (is_new_best) {
                        best_m = cbm;
                        best_pi = cbp;
                    }
                    if (distinct && cbm.F >= best_m.F - 0.015 &&
                        ctx.elapsed_sec() < solver_detail::TIME_LIMIT_SEC - 0.01) {
                        ctx.polish_hill_climb(cbp, cbm);
                        ctx.window_dp_sweep(cbp, cbm, 10);
                        if (cbm.cost <= data.B && cbm.F > best_m.F) {
                            best_m = cbm;
                            best_pi = cbp;
                        }
                    }
                }
            }
        }
    }

    if (!ctx.verify_strict_valid(best_pi)) {
#ifdef LOCAL
        std::fprintf(stderr, "[WARN] Final verify_strict_valid failed; falling back to last_verified_pi.\n");
#endif
        if (!last_verified_pi.empty()) best_pi = last_verified_pi;
    }

    std::vector<int> ans(data.N);
    for (int k = 1; k <= data.N; ++k) ans[k - 1] = best_pi[k];
    return ans;
}
