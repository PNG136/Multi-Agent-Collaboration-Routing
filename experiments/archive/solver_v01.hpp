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

// Process-level start time initialized before main() / read_input() (C++17 inline variable)
inline const std::chrono::steady_clock::time_point PROGRAM_START_TIME = std::chrono::steady_clock::now();

static constexpr std::size_t MAX_BITS = 512;
static constexpr double TIME_LIMIT_SEC = 4.65;
static constexpr int K_CAND = 24;

class Xoshiro256SS {
public:
    explicit Xoshiro256SS(uint64_t seed) noexcept {
        uint64_t z = seed;
        for (int i = 0; i < 4; ++i) {
            z += 0x9E3779B97F4A7C15ULL;
            uint64_t x = z;
            x = (x ^ (x >> 30U)) * 0xBF58476D1CE4E5B9ULL;
            x = (x ^ (x >> 27U)) * 0x94D049BB133111EBULL;
            s_[i] = x ^ (x >> 31U);
        }
    }

    inline uint64_t next_u64() noexcept {
        const uint64_t result = rotl(s_[1] * 5ULL, 7) * 9ULL;
        const uint64_t t = s_[1] << 17U;
        s_[2] ^= s_[0];
        s_[3] ^= s_[1];
        s_[1] ^= s_[2];
        s_[0] ^= s_[3];
        s_[2] ^= t;
        s_[3] = rotl(s_[3], 45);
        return result;
    }

    inline uint32_t next_u32(uint32_t bound) noexcept {
        return static_cast<uint32_t>(next_u64() % static_cast<uint64_t>(bound));
    }

    inline int next_range(int lo, int hi) noexcept {
        if (lo >= hi) {
            return lo;
        }
        return lo + static_cast<int>(next_u32(static_cast<uint32_t>(hi - lo + 1)));
    }

    inline double next_double() noexcept {
        return static_cast<double>(next_u64() >> 11U) * (1.0 / 9007199254740992.0);
    }

private:
    uint64_t s_[4];

    static inline uint64_t rotl(uint64_t x, int k) noexcept {
        return (x << k) | (x >> (64 - k));
    }
};

struct EvalMetrics {
    int64_t cost = 0;
    double G = 0.0;
    double E = 0.0;
    double F = -1e100;
};

inline double safe_log_qg(double qg) noexcept {
    return std::log(qg > 1e-12 ? qg : 1e-12);
}

inline void build_pos(const std::vector<int>& pi, std::vector<int>& pos, int N) noexcept {
    pos.assign(static_cast<std::size_t>(N + 1), 0);
    for (int k = 1; k <= N; ++k) {
        pos[static_cast<std::size_t>(pi[static_cast<std::size_t>(k)])] = k;
    }
}

inline void apply_swap(std::vector<int>& pi, std::vector<int>& pos, int a, int b) noexcept {
    const int u = pi[static_cast<std::size_t>(a)];
    const int v = pi[static_cast<std::size_t>(b)];
    pi[static_cast<std::size_t>(a)] = v;
    pi[static_cast<std::size_t>(b)] = u;
    pos[static_cast<std::size_t>(v)] = a;
    pos[static_cast<std::size_t>(u)] = b;
}

inline void apply_insertion(std::vector<int>& pi, std::vector<int>& pos, int a, int b) noexcept {
    const int u = pi[static_cast<std::size_t>(a)];
    if (a < b) {
        for (int t = a; t < b; ++t) {
            const int w = pi[static_cast<std::size_t>(t + 1)];
            pi[static_cast<std::size_t>(t)] = w;
            pos[static_cast<std::size_t>(w)] = t;
        }
    } else {
        for (int t = a; t > b; --t) {
            const int w = pi[static_cast<std::size_t>(t - 1)];
            pi[static_cast<std::size_t>(t)] = w;
            pos[static_cast<std::size_t>(w)] = t;
        }
    }
    pi[static_cast<std::size_t>(b)] = u;
    pos[static_cast<std::size_t>(u)] = b;
}

inline void apply_or_opt(std::vector<int>& pi, std::vector<int>& pos, int a, int L, int b) noexcept {
    int blk[8];
    for (int i = 0; i < L; ++i) {
        blk[i] = pi[static_cast<std::size_t>(a + i)];
    }
    if (b > a) {
        for (int t = a + L; t <= b + L - 1; ++t) {
            const int w = pi[static_cast<std::size_t>(t)];
            pi[static_cast<std::size_t>(t - L)] = w;
            pos[static_cast<std::size_t>(w)] = t - L;
        }
    } else {
        for (int t = a - 1; t >= b; --t) {
            const int w = pi[static_cast<std::size_t>(t)];
            pi[static_cast<std::size_t>(t + L)] = w;
            pos[static_cast<std::size_t>(w)] = t + L;
        }
    }
    for (int i = 0; i < L; ++i) {
        pi[static_cast<std::size_t>(b + i)] = blk[i];
        pos[static_cast<std::size_t>(blk[i])] = b + i;
    }
}

inline void apply_block_swap(std::vector<int>& pi, std::vector<int>& pos, int a, int L1, int L2) noexcept {
    int tmp[8];
    for (int i = 0; i < L1; ++i) {
        tmp[i] = pi[static_cast<std::size_t>(a + i)];
    }
    for (int i = 0; i < L2; ++i) {
        const int w = pi[static_cast<std::size_t>(a + L1 + i)];
        pi[static_cast<std::size_t>(a + i)] = w;
        pos[static_cast<std::size_t>(w)] = a + i;
    }
    for (int i = 0; i < L1; ++i) {
        pi[static_cast<std::size_t>(a + L2 + i)] = tmp[i];
        pos[static_cast<std::size_t>(tmp[i])] = a + L2 + i;
    }
}

struct SolverContext {
    const ProblemData& data;
    int N;
    int stride;
    double Q_sum = 0.0;
    double inv_B = 1.0;

    std::vector<std::vector<int>> adj;
    std::vector<std::vector<int>> rev_adj;
    std::vector<int> base_in_deg;
    std::vector<int> topo;
    std::vector<std::bitset<MAX_BITS>> anc;
    std::vector<std::bitset<MAX_BITS>> desc;
    std::vector<std::vector<int>> desc_list;
    std::vector<int> L;
    std::vector<int> R_bound;
    std::vector<int> movable_nodes;
    std::vector<double> smith_ratio;
    double max_smith = 1.0;

    int64_t C_lb = 0;
    double rho_B = 0.0;

    std::vector<std::vector<int>> valid_out;
    std::vector<std::vector<int>> cand_out;
    std::vector<std::vector<int>> cand_in;

    explicit SolverContext(const ProblemData& d)
        : data(d),
          N(d.N),
          stride(d.N + 1),
          adj(static_cast<std::size_t>(d.N + 1)),
          rev_adj(static_cast<std::size_t>(d.N + 1)),
          base_in_deg(static_cast<std::size_t>(d.N + 1), 0),
          anc(static_cast<std::size_t>(d.N + 1)),
          desc(static_cast<std::size_t>(d.N + 1)),
          desc_list(static_cast<std::size_t>(d.N + 1)),
          L(static_cast<std::size_t>(d.N + 1), 1),
          R_bound(static_cast<std::size_t>(d.N + 1), d.N),
          smith_ratio(static_cast<std::size_t>(d.N + 1), 0.0),
          valid_out(static_cast<std::size_t>(d.N + 1)),
          cand_out(static_cast<std::size_t>(d.N + 1)),
          cand_in(static_cast<std::size_t>(d.N + 1)) {
        inv_B = 1.0 / static_cast<double>(data.B);
        for (int i = 1; i <= N; ++i) {
            const std::size_t idx = static_cast<std::size_t>(i);
            Q_sum += data.Q[idx];
            smith_ratio[idx] = static_cast<double>(data.O[idx]) / static_cast<double>(data.p_in[idx]);
            if (smith_ratio[idx] > max_smith) {
                max_smith = smith_ratio[idx];
            }
        }
    }

    static inline double elapsed_sec() noexcept {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - PROGRAM_START_TIME).count();
    }

    inline int pos_viol(int u, int p) const noexcept {
        const std::size_t idx = static_cast<std::size_t>(u);
        int v = 0;
        if (p < L[idx]) {
            v += L[idx] - p;
        }
        if (p > R_bound[idx]) {
            v += p - R_bound[idx];
        }
        return v;
    }

    void preprocess() {
        for (const auto& e : data.edges) {
            const int u = e.first;
            const int v = e.second;
            adj[static_cast<std::size_t>(u)].push_back(v);
            rev_adj[static_cast<std::size_t>(v)].push_back(u);
            ++base_in_deg[static_cast<std::size_t>(v)];
        }

        // Kahn's topological sort
        topo.reserve(static_cast<std::size_t>(N));
        std::vector<int> in_deg = base_in_deg;
        for (int i = 1; i <= N; ++i) {
            if (in_deg[static_cast<std::size_t>(i)] == 0) {
                topo.push_back(i);
            }
        }
        for (std::size_t head = 0; head < topo.size(); ++head) {
            const int u = topo[head];
            for (int v : adj[static_cast<std::size_t>(u)]) {
                if (--in_deg[static_cast<std::size_t>(v)] == 0) {
                    topo.push_back(v);
                }
            }
        }

        // Transitive closure via std::bitset<512>
        for (int u : topo) {
            const std::size_t su = static_cast<std::size_t>(u);
            for (int v : adj[su]) {
                const std::size_t sv = static_cast<std::size_t>(v);
                anc[sv].set(su);
                anc[sv] |= anc[su];
            }
        }
        for (int idx = static_cast<int>(topo.size()) - 1; idx >= 0; --idx) {
            const int u = topo[static_cast<std::size_t>(idx)];
            const std::size_t su = static_cast<std::size_t>(u);
            for (int v : adj[su]) {
                const std::size_t sv = static_cast<std::size_t>(v);
                desc[su].set(sv);
                desc[su] |= desc[sv];
            }
        }

        // Build descendant adjacency lists for O(N^2) Sidney closure updates
        for (int u = 1; u <= N; ++u) {
            const std::size_t su = static_cast<std::size_t>(u);
            desc_list[su].reserve(desc[su].count());
            for (int v = 1; v <= N; ++v) {
                if (desc[su].test(static_cast<std::size_t>(v))) {
                    desc_list[su].push_back(v);
                }
            }
        }

        // Initial domain bounds + ancestor/descendant cardinality tightening
        for (int i = 1; i <= N; ++i) {
            const std::size_t idx = static_cast<std::size_t>(i);
            L[idx] = std::max(1, data.l[idx]);
            R_bound[idx] = std::min(N, data.r[idx]);
            L[idx] = std::max(L[idx], static_cast<int>(anc[idx].count()) + 1);
            R_bound[idx] = std::min(R_bound[idx], N - static_cast<int>(desc[idx].count()));
        }

        // Fixed-point interval propagation (DAG + Prefix/Suffix Hall conditions)
        std::vector<int> cnt(static_cast<std::size_t>(N + 2), 0);
        bool changed = true;
        int guard = 0;
        while (changed && guard < N + 5) {
            changed = false;
            ++guard;

            for (int u : topo) {
                const int lu = L[static_cast<std::size_t>(u)];
                for (int v : adj[static_cast<std::size_t>(u)]) {
                    if (lu + 1 > L[static_cast<std::size_t>(v)]) {
                        L[static_cast<std::size_t>(v)] = lu + 1;
                        changed = true;
                    }
                }
            }

            for (int idx = static_cast<int>(topo.size()) - 1; idx >= 0; --idx) {
                const int u = topo[static_cast<std::size_t>(idx)];
                int ru = R_bound[static_cast<std::size_t>(u)];
                for (int v : adj[static_cast<std::size_t>(u)]) {
                    const int cand = R_bound[static_cast<std::size_t>(v)] - 1;
                    if (cand < ru) {
                        ru = cand;
                    }
                }
                if (ru < R_bound[static_cast<std::size_t>(u)]) {
                    R_bound[static_cast<std::size_t>(u)] = ru;
                    changed = true;
                }
            }

            // Prefix Hall
            std::fill(cnt.begin(), cnt.end(), 0);
            for (int i = 1; i <= N; ++i) {
                const int rb = std::clamp(R_bound[static_cast<std::size_t>(i)], 1, N);
                ++cnt[static_cast<std::size_t>(rb)];
            }
            int cum = 0;
            for (int p = 1; p < N; ++p) {
                cum += cnt[static_cast<std::size_t>(p)];
                if (cum == p) {
                    for (int y = 1; y <= N; ++y) {
                        const std::size_t sy = static_cast<std::size_t>(y);
                        if (R_bound[sy] > p && L[sy] <= p) {
                            L[sy] = p + 1;
                            changed = true;
                        }
                    }
                }
            }

            // Suffix Hall
            std::fill(cnt.begin(), cnt.end(), 0);
            for (int i = 1; i <= N; ++i) {
                const int lb = std::clamp(L[static_cast<std::size_t>(i)], 1, N);
                ++cnt[static_cast<std::size_t>(lb)];
            }
            cum = 0;
            for (int p = N; p > 1; --p) {
                cum += cnt[static_cast<std::size_t>(p)];
                if (cum == N - p + 1) {
                    for (int y = 1; y <= N; ++y) {
                        const std::size_t sy = static_cast<std::size_t>(y);
                        if (L[sy] < p && R_bound[sy] >= p) {
                            R_bound[sy] = p - 1;
                            changed = true;
                        }
                    }
                }
            }
        }

        // Movable nodes
        movable_nodes.reserve(static_cast<std::size_t>(N));
        for (int i = 1; i <= N; ++i) {
            if (L[static_cast<std::size_t>(i)] < R_bound[static_cast<std::size_t>(i)]) {
                movable_nodes.push_back(i);
            }
        }

        // Compute pairwise C_LB and pruned valid consecutive arcs A
        int64_t sum_pin_all = 0;
        int64_t c_const = 0;
        for (int i = 1; i <= N; ++i) {
            const std::size_t si = static_cast<std::size_t>(i);
            sum_pin_all += data.p_in[si];
            c_const += data.p_out[si] * data.O[si];
        }
        c_const += data.L0 * sum_pin_all;

        int64_t c_var_lb = 0;
        for (int i = 1; i <= N; ++i) {
            const std::size_t si = static_cast<std::size_t>(i);
            const auto& di = desc[si];
            const auto& ai = anc[si];
            const int li = L[si];
            const int ri = R_bound[si];
            const int64_t Oi = data.O[si];
            const int64_t pini = data.p_in[si];

            for (int j = i + 1; j <= N; ++j) {
                const std::size_t sj = static_cast<std::size_t>(j);
                const int lj = L[sj];
                const int rj = R_bound[sj];
                const int64_t Oj = data.O[sj];
                const int64_t pinj = data.p_in[sj];

                const bool i_before_j = di.test(sj) || (ri < lj);
                const bool j_before_i = ai.test(sj) || (rj < li);

                if (i_before_j) {
                    c_var_lb += Oi * pinj;
                } else if (j_before_i) {
                    c_var_lb += Oj * pini;
                } else {
                    c_var_lb += std::min(Oi * pinj, Oj * pini);
                }

                // Pruned direct arcs (i -> j) and (j -> i)
                if (!j_before_i && std::max(li + 1, lj) <= std::min(ri + 1, rj) && (di & anc[sj]).none()) {
                    valid_out[si].push_back(j);
                }
                if (!i_before_j && std::max(lj + 1, li) <= std::min(rj + 1, ri) && (desc[sj] & ai).none()) {
                    valid_out[sj].push_back(i);
                }
            }
        }
        C_lb = c_const + c_var_lb;
        rho_B = static_cast<double>(C_lb) * inv_B;

        // Initial candidate lists with rough G_ref estimate
        double est_top_S = 0.0;
        for (int u = 1; u <= N; ++u) {
            const std::size_t su = static_cast<std::size_t>(u);
            double best_s = 0.0;
            for (int v : valid_out[su]) {
                const double s = data.get_S(u, v);
                if (s > best_s) {
                    best_s = s;
                }
            }
            est_top_S += best_s;
        }
        const double init_G_ref = std::max(1.0, 0.7 * est_top_S);
        rebuild_candidates(init_G_ref);
    }

    inline double cand_arc_weight(int u, int v, double inv_qg, double alpha_cost) const noexcept {
        const std::size_t su = static_cast<std::size_t>(u);
        const std::size_t sv = static_cast<std::size_t>(v);
        double w = data.get_S(u, v) * inv_qg - 0.002 * data.get_R(u, v);
        if (!desc[su].test(sv) && R_bound[su] >= L[sv]) {
            const int64_t dc_pair = data.O[su] * data.p_in[sv] - data.O[sv] * data.p_in[su];
            if (dc_pair > 0) {
                w -= alpha_cost * static_cast<double>(dc_pair) * inv_B;
            }
        }
        return w;
    }

    void rebuild_candidates(double G_ref) {
        const double inv_qg = 1.0 / std::max(10.0, Q_sum + G_ref);
        const double alpha_cost = (rho_B > 0.85) ? 1.5 : ((rho_B > 0.55) ? 0.8 : 0.3);

        std::vector<std::vector<std::pair<double, int>>> in_scored(static_cast<std::size_t>(N + 1));
        std::vector<std::pair<double, int>> out_buf;
        out_buf.reserve(static_cast<std::size_t>(N));

        for (int u = 1; u <= N; ++u) {
            const std::size_t su = static_cast<std::size_t>(u);
            out_buf.clear();
            for (int v : valid_out[su]) {
                const double w = cand_arc_weight(u, v, inv_qg, alpha_cost);
                out_buf.push_back({w, v});
                in_scored[static_cast<std::size_t>(v)].push_back({w, u});
            }
            const std::size_t keep = std::min<std::size_t>(out_buf.size(), static_cast<std::size_t>(K_CAND));
            if (out_buf.size() > keep) {
                std::partial_sort(
                    out_buf.begin(),
                    out_buf.begin() + static_cast<std::ptrdiff_t>(keep),
                    out_buf.end(),
                    [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
                        return a.first > b.first;
                    }
                );
                out_buf.resize(keep);
            } else {
                std::sort(
                    out_buf.begin(),
                    out_buf.end(),
                    [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
                        return a.first > b.first;
                    }
                );
            }
            cand_out[su].clear();
            cand_out[su].reserve(out_buf.size());
            for (const auto& item : out_buf) {
                cand_out[su].push_back(item.second);
            }
        }

        for (int v = 1; v <= N; ++v) {
            const std::size_t sv = static_cast<std::size_t>(v);
            auto& buf = in_scored[sv];
            const std::size_t keep = std::min<std::size_t>(buf.size(), static_cast<std::size_t>(K_CAND));
            if (buf.size() > keep) {
                std::partial_sort(
                    buf.begin(),
                    buf.begin() + static_cast<std::ptrdiff_t>(keep),
                    buf.end(),
                    [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
                        return a.first > b.first;
                    }
                );
                buf.resize(keep);
            } else {
                std::sort(
                    buf.begin(),
                    buf.end(),
                    [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
                        return a.first > b.first;
                    }
                );
            }
            cand_in[sv].clear();
            cand_in[sv].reserve(buf.size());
            for (const auto& item : buf) {
                cand_in[sv].push_back(item.second);
            }
        }
    }

    EvalMetrics evaluate_exact(const std::vector<int>& pi) const noexcept {
        EvalMetrics m;
        int64_t t_curr = data.L0;
        for (int k = 1; k <= N; ++k) {
            const std::size_t a = static_cast<std::size_t>(pi[static_cast<std::size_t>(k)]);
            m.cost += data.p_in[a] * t_curr + data.p_out[a] * data.O[a];
            t_curr += data.O[a];
        }
        const double* S_ptr = data.S.data();
        const double* R_ptr = data.R.data();
        for (int k = 1; k < N; ++k) {
            const int u = pi[static_cast<std::size_t>(k)];
            const int v = pi[static_cast<std::size_t>(k + 1)];
            const int flat = u * stride + v;
            m.G += S_ptr[flat];
            m.E += R_ptr[flat];
        }
        m.F = safe_log_qg(Q_sum + m.G) - static_cast<double>(m.cost) * inv_B - 0.002 * m.E;
        return m;
    }

    int compute_interval_violation(const std::vector<int>& pi) const noexcept {
        int viol = 0;
        for (int k = 1; k <= N; ++k) {
            viol += pos_viol(pi[static_cast<std::size_t>(k)], k);
        }
        return viol;
    }

    bool verify_strict_valid(const std::vector<int>& pi) const noexcept {
        if (static_cast<int>(pi.size()) < N + 1) {
            return false;
        }
        std::vector<int> pos(static_cast<std::size_t>(N + 1), 0);
        for (int k = 1; k <= N; ++k) {
            const int u = pi[static_cast<std::size_t>(k)];
            if (u < 1 || u > N || pos[static_cast<std::size_t>(u)] != 0) {
                return false;
            }
            pos[static_cast<std::size_t>(u)] = k;
            if (k < data.l[static_cast<std::size_t>(u)] || k > data.r[static_cast<std::size_t>(u)]) {
                return false;
            }
        }
        for (const auto& e : data.edges) {
            if (!(pos[static_cast<std::size_t>(e.first)] < pos[static_cast<std::size_t>(e.second)])) {
                return false;
            }
        }
        int64_t t_curr = data.L0;
        int64_t total_cost = 0;
        for (int k = 1; k <= N; ++k) {
            const std::size_t a = static_cast<std::size_t>(pi[static_cast<std::size_t>(k)]);
            total_cost += data.p_in[a] * t_curr + data.p_out[a] * data.O[a];
            t_curr += data.O[a];
        }
        return total_cost <= data.B;
    }

    // ==================== Constructive Heuristics ====================

    // Sidney Ancestor-Closure Ratio constructive heuristic (O(N^2))
    std::vector<int> build_sidney(bool use_edge_tiebreak) const {
        std::vector<int> pi(static_cast<std::size_t>(N + 2), 0);
        std::vector<int> in_deg = base_in_deg;
        std::vector<uint8_t> is_unplaced(static_cast<std::size_t>(N + 1), 1);
        std::vector<int> avail;
        avail.reserve(static_cast<std::size_t>(N));

        std::vector<int> rem_R(static_cast<std::size_t>(N + 2), 0);
        std::vector<int64_t> clos_O(static_cast<std::size_t>(N + 1), 0);
        std::vector<int64_t> clos_pin(static_cast<std::size_t>(N + 1), 0);

        for (int i = 1; i <= N; ++i) {
            const std::size_t si = static_cast<std::size_t>(i);
            if (in_deg[si] == 0) {
                avail.push_back(i);
            }
            const int rb = std::clamp(R_bound[si], 1, N);
            ++rem_R[static_cast<std::size_t>(rb)];

            int64_t sum_o = data.O[si];
            int64_t sum_p = data.p_in[si];
            for (int x = 1; x <= N; ++x) {
                if (anc[si].test(static_cast<std::size_t>(x))) {
                    sum_o += data.O[static_cast<std::size_t>(x)];
                    sum_p += data.p_in[static_cast<std::size_t>(x)];
                }
            }
            clos_O[si] = sum_o;
            clos_pin[si] = sum_p;
        }

        const double q_scale = 1.0 / std::max(100.0, Q_sum + 25.0 * static_cast<double>(N));
        int prev = 0;

        for (int k = 1; k <= N; ++k) {
            // Fixed d_crit: accumulate missed deadlines d = 1..k-1 first
            int cum = 0;
            for (int d = 1; d < k; ++d) {
                cum += rem_R[static_cast<std::size_t>(d)];
            }
            int d_crit = N;
            for (int d = k; d <= N; ++d) {
                cum += rem_R[static_cast<std::size_t>(d)];
                if (cum >= d - k + 1) {
                    d_crit = d;
                    break;
                }
            }

            bool has_ready_in_crit = false;
            bool has_any_in_crit = false;
            for (int u : avail) {
                const std::size_t su = static_cast<std::size_t>(u);
                if (R_bound[su] <= d_crit) {
                    has_any_in_crit = true;
                    if (L[su] <= k) {
                        has_ready_in_crit = true;
                        break;
                    }
                }
            }

            // Pick unplaced v_star minimizing Sidney closure ratio clos_O[v] / clos_pin[v]
            int v_star = -1;
            double best_rho = std::numeric_limits<double>::infinity();
            int best_rb_star = N + 1;
            for (int v = 1; v <= N; ++v) {
                const std::size_t sv = static_cast<std::size_t>(v);
                if (!is_unplaced[sv]) {
                    continue;
                }
                if (has_any_in_crit && R_bound[sv] > d_crit) {
                    continue;
                }
                const double rho = static_cast<double>(clos_O[sv]) / static_cast<double>(clos_pin[sv]);
                if (rho < best_rho - 1e-12 || (std::abs(rho - best_rho) <= 1e-12 && R_bound[sv] < best_rb_star)) {
                    best_rho = rho;
                    best_rb_star = R_bound[sv];
                    v_star = v;
                }
            }

            int best_idx = -1;
            double best_k1 = std::numeric_limits<double>::infinity();
            double best_k2 = std::numeric_limits<double>::infinity();

            for (std::size_t idx = 0; idx < avail.size(); ++idx) {
                const int u = avail[idx];
                const std::size_t su = static_cast<std::size_t>(u);
                if (has_any_in_crit && R_bound[su] > d_crit) {
                    continue;
                }
                if (has_ready_in_crit && L[su] > k) {
                    continue;
                }

                const double early_pen = (L[su] > k) ? static_cast<double>(L[su] - k) * 1e6 : 0.0;
                const bool in_closure = (v_star > 0) && (u == v_star || anc[static_cast<std::size_t>(v_star)].test(su));
                const double sr = smith_ratio[su];
                const double edge_val =
                    (prev > 0) ? (data.get_S(prev, u) * q_scale - 0.002 * data.get_R(prev, u)) : 0.0;

                double k1 = early_pen + (in_closure ? 0.0 : 1e4) + sr;
                double k2 = static_cast<double>(R_bound[su]) * 1e-3 - static_cast<double>(data.p_in[su]) * 1e-9;
                if (use_edge_tiebreak) {
                    k1 -= 0.12 * max_smith * (edge_val * 20.0);
                    k2 = -edge_val;
                }

                if (k1 < best_k1 || (k1 == best_k1 && k2 < best_k2)) {
                    best_k1 = k1;
                    best_k2 = k2;
                    best_idx = static_cast<int>(idx);
                }
            }

            const int chosen = avail[static_cast<std::size_t>(best_idx)];
            avail[static_cast<std::size_t>(best_idx)] = avail.back();
            avail.pop_back();

            const std::size_t sc = static_cast<std::size_t>(chosen);
            pi[static_cast<std::size_t>(k)] = chosen;
            is_unplaced[sc] = 0;
            const int rb_chosen = std::clamp(R_bound[sc], 1, N);
            --rem_R[static_cast<std::size_t>(rb_chosen)];
            prev = chosen;

            // Update Sidney closures in O(|desc[chosen]|)
            const int64_t o_c = data.O[sc];
            const int64_t p_c = data.p_in[sc];
            for (int v : desc_list[sc]) {
                const std::size_t sv = static_cast<std::size_t>(v);
                clos_O[sv] -= o_c;
                clos_pin[sv] -= p_c;
            }

            for (int v : adj[sc]) {
                if (--in_deg[static_cast<std::size_t>(v)] == 0) {
                    avail.push_back(v);
                }
            }
        }
        return pi;
    }

    std::vector<int> build_constructive(int mode, Xoshiro256SS& rng) const {
        if (mode == 0) {
            return build_sidney(false);
        }
        if (mode == 1) {
            return build_sidney(true);
        }

        std::vector<int> pi(static_cast<std::size_t>(N + 2), 0);
        std::vector<int> in_deg = base_in_deg;
        std::vector<int> avail;
        avail.reserve(static_cast<std::size_t>(N));

        std::vector<int> rem_R(static_cast<std::size_t>(N + 2), 0);
        for (int i = 1; i <= N; ++i) {
            const std::size_t si = static_cast<std::size_t>(i);
            if (in_deg[si] == 0) {
                avail.push_back(i);
            }
            const int rb = std::clamp(R_bound[si], 1, N);
            ++rem_R[static_cast<std::size_t>(rb)];
        }

        double w_smith = 1.0;
        double w_gain = 0.0;
        double w_urg = 0.0;
        double noise_amp = 0.0;
        if (mode >= 8 && mode < 18) {
            w_smith = 1.0;
            w_gain = 0.04 * rng.next_double();
            w_urg = 0.06 * rng.next_double();
            noise_amp = 0.015 * static_cast<double>(mode - 7);
        } else if (mode >= 18) {
            w_smith = rng.next_double();
            w_gain = rng.next_double() * 2.0;
            w_urg = rng.next_double() * 0.8;
            noise_amp = 0.08 * rng.next_double();
        }

        const double inv_max_smith = 1.0 / std::max(1.0, max_smith);
        const double q_scale = 1.0 / std::max(100.0, Q_sum + 25.0 * static_cast<double>(N));
        const double alpha_cost = (rho_B > 0.85) ? 1.5 : ((rho_B > 0.55) ? 0.8 : 0.3);
        int prev = 0;

        for (int k = 1; k <= N; ++k) {
            // Fixed d_crit: include d = 1..k-1
            int cum = 0;
            for (int d = 1; d < k; ++d) {
                cum += rem_R[static_cast<std::size_t>(d)];
            }
            int d_crit = N;
            for (int d = k; d <= N; ++d) {
                cum += rem_R[static_cast<std::size_t>(d)];
                if (cum >= d - k + 1) {
                    d_crit = d;
                    break;
                }
            }

            bool has_ready_in_crit = false;
            bool has_any_in_crit = false;
            for (int u : avail) {
                const std::size_t su = static_cast<std::size_t>(u);
                if (R_bound[su] <= d_crit) {
                    has_any_in_crit = true;
                    if (L[su] <= k) {
                        has_ready_in_crit = true;
                        break;
                    }
                }
            }

            int best_idx = -1;
            double best_key1 = std::numeric_limits<double>::infinity();
            double best_key2 = std::numeric_limits<double>::infinity();

            for (std::size_t idx = 0; idx < avail.size(); ++idx) {
                const int u = avail[idx];
                const std::size_t su = static_cast<std::size_t>(u);
                if (has_any_in_crit && R_bound[su] > d_crit) {
                    continue;
                }
                if (has_ready_in_crit && L[su] > k) {
                    continue;
                }

                const double early_pen = (L[su] > k) ? static_cast<double>(L[su] - k) * 1e6 : 0.0;
                const double sr = smith_ratio[su];
                const double edge_val =
                    (prev > 0) ? (data.get_S(prev, u) * q_scale - 0.002 * data.get_R(prev, u)) : 0.0;
                const double rb = static_cast<double>(R_bound[su]);

                double k1 = 0.0;
                double k2 = 0.0;

                if (mode == 2) {
                    k1 = early_pen + sr;
                    k2 = rb * 1e-3 - static_cast<double>(data.p_in[su]) * 1e-9;
                } else if (mode == 3) {
                    k1 = early_pen + sr;
                    k2 = -edge_val;
                } else if (mode == 4) {
                    k1 = early_pen + rb;
                    k2 = sr;
                } else if (mode == 5) {
                    k1 = early_pen + rb;
                    k2 = -edge_val + sr * inv_max_smith * 0.1;
                } else if (mode == 6) {
                    const double cw = (prev > 0) ? cand_arc_weight(prev, u, q_scale, alpha_cost) : 0.0;
                    k1 = early_pen - cw;
                    k2 = sr;
                } else if (mode == 7) {
                    k1 = early_pen - edge_val;
                    k2 = sr;
                } else {
                    const double norm_sr = sr * inv_max_smith;
                    const double norm_urg = 1.0 / static_cast<double>(std::max(1, R_bound[su] - k + 1));
                    const double jitter = noise_amp * rng.next_double();
                    k1 = early_pen + w_smith * norm_sr - w_gain * (edge_val * 20.0) - w_urg * norm_urg + jitter;
                    k2 = rb;
                }

                if (k1 < best_key1 || (k1 == best_key1 && k2 < best_key2)) {
                    best_key1 = k1;
                    best_key2 = k2;
                    best_idx = static_cast<int>(idx);
                }
            }

            const int chosen = avail[static_cast<std::size_t>(best_idx)];
            avail[static_cast<std::size_t>(best_idx)] = avail.back();
            avail.pop_back();

            pi[static_cast<std::size_t>(k)] = chosen;
            const int rb_chosen = std::clamp(R_bound[static_cast<std::size_t>(chosen)], 1, N);
            --rem_R[static_cast<std::size_t>(rb_chosen)];
            prev = chosen;

            for (int v : adj[static_cast<std::size_t>(chosen)]) {
                if (--in_deg[static_cast<std::size_t>(v)] == 0) {
                    avail.push_back(v);
                }
            }
        }

        return pi;
    }

    // ==================== Feasibility Repair ====================

    bool repair_feasibility(std::vector<int>& pi, EvalMetrics& metrics, Xoshiro256SS& rng, double repair_budget_sec) const {
        int cur_vint = compute_interval_violation(pi);
        metrics = evaluate_exact(pi);
        if (cur_vint == 0 && metrics.cost <= data.B) {
            return true;
        }

        const double cost_scale = std::max(1.0, static_cast<double>(data.B) * 0.002);
        auto calc_pen = [&](int vint, int64_t cost) noexcept -> double {
            double p = 2.5 * static_cast<double>(vint);
            if (cost > data.B) {
                p += 1.0 + static_cast<double>(cost - data.B) / cost_scale;
            }
            return p;
        };

        double cur_pen = calc_pen(cur_vint, metrics.cost);
        double T = 1.5;
        const double repair_start = elapsed_sec();

        uint64_t step = 0;
        while (cur_vint > 0 || metrics.cost > data.B) {
            if ((step & 1023ULL) == 0ULL) {
                const double now_s = elapsed_sec();
                if (now_s >= TIME_LIMIT_SEC || (now_s - repair_start) >= repair_budget_sec) {
                    break;
                }
                const double prog = std::min(1.0, (now_s - repair_start) / std::max(0.02, repair_budget_sec));
                T = 1.5 * std::pow(0.002 / 1.5, prog);
            }
            ++step;

            const uint32_t op = rng.next_u32(100);
            if (op < 35 && N >= 2) {
                const int k = rng.next_range(1, N - 1);
                const int u = pi[static_cast<std::size_t>(k)];
                const int v = pi[static_cast<std::size_t>(k + 1)];
                if (desc[static_cast<std::size_t>(u)].test(static_cast<std::size_t>(v))) {
                    continue;
                }
                const int dv = (pos_viol(v, k) + pos_viol(u, k + 1)) - (pos_viol(u, k) + pos_viol(v, k + 1));
                const int64_t dc =
                    data.O[static_cast<std::size_t>(v)] * data.p_in[static_cast<std::size_t>(u)] -
                    data.O[static_cast<std::size_t>(u)] * data.p_in[static_cast<std::size_t>(v)];
                const double new_pen = calc_pen(cur_vint + dv, metrics.cost + dc);
                const double diff = cur_pen - new_pen;

                if (diff >= 0.0 || (diff > -12.0 * T && rng.next_double() < std::exp(diff / T))) {
                    std::swap(pi[static_cast<std::size_t>(k)], pi[static_cast<std::size_t>(k + 1)]);
                    cur_vint += dv;
                    metrics.cost += dc;
                    cur_pen = new_pen;
                }
            } else if (op < 80 && N >= 2) {
                const int a = rng.next_range(1, N);
                const int u = pi[static_cast<std::size_t>(a)];
                int b = rng.next_range(L[static_cast<std::size_t>(u)], R_bound[static_cast<std::size_t>(u)]);
                if (b == a) {
                    b = rng.next_range(1, N);
                }
                if (a == b) {
                    continue;
                }

                bool ok_dag = true;
                int dv = pos_viol(u, b) - pos_viol(u, a);
                int64_t sum_O = 0;
                int64_t sum_pin = 0;

                if (a < b) {
                    const auto& du = desc[static_cast<std::size_t>(u)];
                    for (int t = a + 1; t <= b; ++t) {
                        const int w = pi[static_cast<std::size_t>(t)];
                        if (du.test(static_cast<std::size_t>(w))) {
                            ok_dag = false;
                            break;
                        }
                        dv += pos_viol(w, t - 1) - pos_viol(w, t);
                        sum_O += data.O[static_cast<std::size_t>(w)];
                        sum_pin += data.p_in[static_cast<std::size_t>(w)];
                    }
                } else {
                    const auto& au = anc[static_cast<std::size_t>(u)];
                    // Backward scan from a-1 down to b for early ancestor break
                    for (int t = a - 1; t >= b; --t) {
                        const int w = pi[static_cast<std::size_t>(t)];
                        if (au.test(static_cast<std::size_t>(w))) {
                            ok_dag = false;
                            break;
                        }
                        dv += pos_viol(w, t + 1) - pos_viol(w, t);
                        sum_O += data.O[static_cast<std::size_t>(w)];
                        sum_pin += data.p_in[static_cast<std::size_t>(w)];
                    }
                }

                if (!ok_dag) {
                    continue;
                }

                const std::size_t su = static_cast<std::size_t>(u);
                const int64_t dc = (a < b) ? (sum_O * data.p_in[su] - data.O[su] * sum_pin)
                                           : (data.O[su] * sum_pin - sum_O * data.p_in[su]);
                const double new_pen = calc_pen(cur_vint + dv, metrics.cost + dc);
                const double diff = cur_pen - new_pen;

                if (diff >= 0.0 || (diff > -12.0 * T && rng.next_double() < std::exp(diff / T))) {
                    if (a < b) {
                        for (int t = a; t < b; ++t) {
                            pi[static_cast<std::size_t>(t)] = pi[static_cast<std::size_t>(t + 1)];
                        }
                    } else {
                        for (int t = a; t > b; --t) {
                            pi[static_cast<std::size_t>(t)] = pi[static_cast<std::size_t>(t - 1)];
                        }
                    }
                    pi[static_cast<std::size_t>(b)] = u;
                    cur_vint += dv;
                    metrics.cost += dc;
                    cur_pen = new_pen;
                }
            } else if (N >= 3) {
                int a = rng.next_range(1, N);
                int b = rng.next_range(1, N);
                if (a == b) {
                    continue;
                }
                if (a > b) {
                    std::swap(a, b);
                }
                const int u = pi[static_cast<std::size_t>(a)];
                const int v = pi[static_cast<std::size_t>(b)];
                const auto& du = desc[static_cast<std::size_t>(u)];
                const auto& av = anc[static_cast<std::size_t>(v)];
                if (du.test(static_cast<std::size_t>(v))) {
                    continue;
                }

                bool ok_dag = true;
                int64_t mid_O = 0;
                int64_t mid_pin = 0;
                for (int t = a + 1; t < b; ++t) {
                    const int w = pi[static_cast<std::size_t>(t)];
                    const std::size_t sw = static_cast<std::size_t>(w);
                    if (du.test(sw) || av.test(sw)) {
                        ok_dag = false;
                        break;
                    }
                    mid_O += data.O[sw];
                    mid_pin += data.p_in[sw];
                }
                if (!ok_dag) {
                    continue;
                }

                const int dv = (pos_viol(v, a) + pos_viol(u, b)) - (pos_viol(u, a) + pos_viol(v, b));
                const std::size_t su = static_cast<std::size_t>(u);
                const std::size_t sv = static_cast<std::size_t>(v);
                const int64_t dc = (data.O[sv] - data.O[su]) * mid_pin +
                                   mid_O * (data.p_in[su] - data.p_in[sv]) +
                                   (data.O[sv] * data.p_in[su] - data.O[su] * data.p_in[sv]);
                const double new_pen = calc_pen(cur_vint + dv, metrics.cost + dc);
                const double diff = cur_pen - new_pen;

                if (diff >= 0.0 || (diff > -12.0 * T && rng.next_double() < std::exp(diff / T))) {
                    std::swap(pi[static_cast<std::size_t>(a)], pi[static_cast<std::size_t>(b)]);
                    cur_vint += dv;
                    metrics.cost += dc;
                    cur_pen = new_pen;
                }
            }
        }

        metrics = evaluate_exact(pi);
        cur_vint = compute_interval_violation(pi);
        return (cur_vint == 0 && metrics.cost <= data.B);
    }

    // ==================== Exact Delta Evaluators (DAG + [L, R] Preserving) ====================

    inline bool eval_adj_swap(
        const std::vector<int>& pi,
        int k,
        int64_t& dCost,
        double& dG,
        double& dE
    ) const noexcept {
        const int u = pi[static_cast<std::size_t>(k)];
        const int v = pi[static_cast<std::size_t>(k + 1)];
        const std::size_t su = static_cast<std::size_t>(u);
        const std::size_t sv = static_cast<std::size_t>(v);

        if (k < L[sv] || k + 1 > R_bound[su] || desc[su].test(sv)) {
            return false;
        }

        dCost = data.O[sv] * data.p_in[su] - data.O[su] * data.p_in[sv];

        const int p = pi[static_cast<std::size_t>(k - 1)];
        const int n = pi[static_cast<std::size_t>(k + 2)];
        const double* S_ptr = data.S.data();
        const double* R_ptr = data.R.data();

        const int p_u = p * stride + u;
        const int p_v = p * stride + v;
        const int u_v = u * stride + v;
        const int v_u = v * stride + u;
        const int u_n = u * stride + n;
        const int v_n = v * stride + n;

        dG = (S_ptr[p_v] + S_ptr[v_u] + S_ptr[u_n]) - (S_ptr[p_u] + S_ptr[u_v] + S_ptr[v_n]);
        dE = (R_ptr[p_v] + R_ptr[v_u] + R_ptr[u_n]) - (R_ptr[p_u] + R_ptr[u_v] + R_ptr[v_n]);
        return true;
    }

    inline bool eval_insertion(
        const std::vector<int>& pi,
        int a,
        int b,
        int64_t& dCost,
        double& dG,
        double& dE
    ) const noexcept {
        if (a == b || b < 1 || b > N) {
            return false;
        }
        const int u = pi[static_cast<std::size_t>(a)];
        const std::size_t su = static_cast<std::size_t>(u);
        if (b < L[su] || b > R_bound[su]) {
            return false;
        }

        const int64_t* O_ptr = data.O.data();
        const int64_t* pin_ptr = data.p_in.data();
        const int* L_ptr = L.data();
        const int* Rb_ptr = R_bound.data();
        const double* S_ptr = data.S.data();
        const double* R_ptr = data.R.data();

        int64_t sum_O = 0;
        int64_t sum_pin = 0;

        if (a < b) {
            const auto& du = desc[su];
            for (int t = a + 1; t <= b; ++t) {
                const int w = pi[static_cast<std::size_t>(t)];
                if (t - 1 < L_ptr[w] || du.test(static_cast<std::size_t>(w))) {
                    return false;
                }
                sum_O += O_ptr[w];
                sum_pin += pin_ptr[w];
            }
            dCost = sum_O * pin_ptr[u] - O_ptr[u] * sum_pin;

            const int pa = pi[static_cast<std::size_t>(a - 1)];
            const int na = pi[static_cast<std::size_t>(a + 1)];
            const int xb = pi[static_cast<std::size_t>(b)];
            const int nb = pi[static_cast<std::size_t>(b + 1)];

            dG = (S_ptr[pa * stride + na] + S_ptr[xb * stride + u] + S_ptr[u * stride + nb]) -
                 (S_ptr[pa * stride + u] + S_ptr[u * stride + na] + S_ptr[xb * stride + nb]);
            dE = (R_ptr[pa * stride + na] + R_ptr[xb * stride + u] + R_ptr[u * stride + nb]) -
                 (R_ptr[pa * stride + u] + R_ptr[u * stride + na] + R_ptr[xb * stride + nb]);
        } else {
            const auto& au = anc[su];
            // Backward scan from a-1 down to b for early ancestor break
            for (int t = a - 1; t >= b; --t) {
                const int w = pi[static_cast<std::size_t>(t)];
                if (t + 1 > Rb_ptr[w] || au.test(static_cast<std::size_t>(w))) {
                    return false;
                }
                sum_O += O_ptr[w];
                sum_pin += pin_ptr[w];
            }
            dCost = O_ptr[u] * sum_pin - sum_O * pin_ptr[u];

            const int pb = pi[static_cast<std::size_t>(b - 1)];
            const int xb = pi[static_cast<std::size_t>(b)];
            const int pa = pi[static_cast<std::size_t>(a - 1)];
            const int na = pi[static_cast<std::size_t>(a + 1)];

            dG = (S_ptr[pb * stride + u] + S_ptr[u * stride + xb] + S_ptr[pa * stride + na]) -
                 (S_ptr[pb * stride + xb] + S_ptr[pa * stride + u] + S_ptr[u * stride + na]);
            dE = (R_ptr[pb * stride + u] + R_ptr[u * stride + xb] + R_ptr[pa * stride + na]) -
                 (R_ptr[pb * stride + xb] + R_ptr[pa * stride + u] + R_ptr[u * stride + na]);
        }
        return true;
    }

    inline bool eval_or_opt(
        const std::vector<int>& pi,
        int a,
        int L_blk,
        int b,
        int64_t& dCost,
        double& dG,
        double& dE
    ) const noexcept {
        if (a == b || a < 1 || b < 1 || a + L_blk - 1 > N || b + L_blk - 1 > N) {
            return false;
        }

        const int64_t* O_ptr = data.O.data();
        const int64_t* pin_ptr = data.p_in.data();
        const int* L_ptr = L.data();
        const int* Rb_ptr = R_bound.data();
        const double* S_ptr = data.S.data();
        const double* R_ptr = data.R.data();

        int64_t O_B = 0;
        int64_t P_B = 0;
        int64_t O_M = 0;
        int64_t P_M = 0;

        const int u1 = pi[static_cast<std::size_t>(a)];
        const int uL = pi[static_cast<std::size_t>(a + L_blk - 1)];

        if (b > a) {
            std::bitset<MAX_BITS> D_B;
            for (int i = 0; i < L_blk; ++i) {
                const int w = pi[static_cast<std::size_t>(a + i)];
                if (b + i > Rb_ptr[w]) {
                    return false;
                }
                D_B |= desc[static_cast<std::size_t>(w)];
                O_B += O_ptr[w];
                P_B += pin_ptr[w];
            }
            for (int t = a + L_blk; t <= b + L_blk - 1; ++t) {
                const int w = pi[static_cast<std::size_t>(t)];
                if (t - L_blk < L_ptr[w] || D_B.test(static_cast<std::size_t>(w))) {
                    return false;
                }
                O_M += O_ptr[w];
                P_M += pin_ptr[w];
            }
            dCost = O_M * P_B - O_B * P_M;

            const int pa = pi[static_cast<std::size_t>(a - 1)];
            const int na = pi[static_cast<std::size_t>(a + L_blk)];
            const int xb = pi[static_cast<std::size_t>(b + L_blk - 1)];
            const int nb = pi[static_cast<std::size_t>(b + L_blk)];

            dG = (S_ptr[pa * stride + na] + S_ptr[xb * stride + u1] + S_ptr[uL * stride + nb]) -
                 (S_ptr[pa * stride + u1] + S_ptr[uL * stride + na] + S_ptr[xb * stride + nb]);
            dE = (R_ptr[pa * stride + na] + R_ptr[xb * stride + u1] + R_ptr[uL * stride + nb]) -
                 (R_ptr[pa * stride + u1] + R_ptr[uL * stride + na] + R_ptr[xb * stride + nb]);
        } else {
            std::bitset<MAX_BITS> A_B;
            for (int i = 0; i < L_blk; ++i) {
                const int w = pi[static_cast<std::size_t>(a + i)];
                if (b + i < L_ptr[w]) {
                    return false;
                }
                A_B |= anc[static_cast<std::size_t>(w)];
                O_B += O_ptr[w];
                P_B += pin_ptr[w];
            }
            // Backward scan from a-1 down to b for early ancestor break
            for (int t = a - 1; t >= b; --t) {
                const int w = pi[static_cast<std::size_t>(t)];
                if (t + L_blk > Rb_ptr[w] || A_B.test(static_cast<std::size_t>(w))) {
                    return false;
                }
                O_M += O_ptr[w];
                P_M += pin_ptr[w];
            }
            dCost = O_B * P_M - O_M * P_B;

            const int pb = pi[static_cast<std::size_t>(b - 1)];
            const int xb = pi[static_cast<std::size_t>(b)];
            const int pa = pi[static_cast<std::size_t>(a - 1)];
            const int na = pi[static_cast<std::size_t>(a + L_blk)];

            dG = (S_ptr[pb * stride + u1] + S_ptr[uL * stride + xb] + S_ptr[pa * stride + na]) -
                 (S_ptr[pb * stride + xb] + S_ptr[pa * stride + u1] + S_ptr[uL * stride + na]);
            dE = (R_ptr[pb * stride + u1] + R_ptr[uL * stride + xb] + R_ptr[pa * stride + na]) -
                 (R_ptr[pb * stride + xb] + R_ptr[pa * stride + u1] + R_ptr[uL * stride + na]);
        }
        return true;
    }

    inline bool eval_block_swap(
        const std::vector<int>& pi,
        int a,
        int L1,
        int L2,
        int64_t& dCost,
        double& dG,
        double& dE
    ) const noexcept {
        if (a < 1 || a + L1 + L2 - 1 > N) {
            return false;
        }
        const int64_t* O_ptr = data.O.data();
        const int64_t* pin_ptr = data.p_in.data();
        const int* L_ptr = L.data();
        const int* Rb_ptr = R_bound.data();

        std::bitset<MAX_BITS> D_B1;
        int64_t O1 = 0;
        int64_t P1 = 0;
        for (int i = 0; i < L1; ++i) {
            const int w = pi[static_cast<std::size_t>(a + i)];
            if (a + i + L2 > Rb_ptr[w]) {
                return false;
            }
            D_B1 |= desc[static_cast<std::size_t>(w)];
            O1 += O_ptr[w];
            P1 += pin_ptr[w];
        }

        int64_t O2 = 0;
        int64_t P2 = 0;
        for (int i = 0; i < L2; ++i) {
            const int w = pi[static_cast<std::size_t>(a + L1 + i)];
            if (a + i < L_ptr[w] || D_B1.test(static_cast<std::size_t>(w))) {
                return false;
            }
            O2 += O_ptr[w];
            P2 += pin_ptr[w];
        }

        dCost = O2 * P1 - O1 * P2;

        const int pa = pi[static_cast<std::size_t>(a - 1)];
        const int u1 = pi[static_cast<std::size_t>(a)];
        const int uL = pi[static_cast<std::size_t>(a + L1 - 1)];
        const int v1 = pi[static_cast<std::size_t>(a + L1)];
        const int vL = pi[static_cast<std::size_t>(a + L1 + L2 - 1)];
        const int nb = pi[static_cast<std::size_t>(a + L1 + L2)];

        const double* S_ptr = data.S.data();
        const double* R_ptr = data.R.data();

        dG = (S_ptr[pa * stride + v1] + S_ptr[vL * stride + u1] + S_ptr[uL * stride + nb]) -
             (S_ptr[pa * stride + u1] + S_ptr[uL * stride + v1] + S_ptr[vL * stride + nb]);
        dE = (R_ptr[pa * stride + v1] + R_ptr[vL * stride + u1] + R_ptr[uL * stride + nb]) -
             (R_ptr[pa * stride + u1] + R_ptr[uL * stride + v1] + R_ptr[vL * stride + nb]);
        return true;
    }

    inline bool eval_general_swap(
        const std::vector<int>& pi,
        int a,
        int b,
        int64_t& dCost,
        double& dG,
        double& dE
    ) const noexcept {
        if (a > b) {
            std::swap(a, b);
        }
        if (a == b || a < 1 || b > N) {
            return false;
        }
        if (b == a + 1) {
            return eval_adj_swap(pi, a, dCost, dG, dE);
        }

        const int u = pi[static_cast<std::size_t>(a)];
        const int v = pi[static_cast<std::size_t>(b)];
        const std::size_t su = static_cast<std::size_t>(u);
        const std::size_t sv = static_cast<std::size_t>(v);

        if (a < L[sv] || a > R_bound[sv] || b < L[su] || b > R_bound[su]) {
            return false;
        }
        const auto& du = desc[su];
        if (du.test(sv)) {
            return false;
        }
        const auto& av = anc[sv];

        const int64_t* O_ptr = data.O.data();
        const int64_t* pin_ptr = data.p_in.data();

        int64_t mid_O = 0;
        int64_t mid_pin = 0;
        for (int t = a + 1; t < b; ++t) {
            const int w = pi[static_cast<std::size_t>(t)];
            const std::size_t sw = static_cast<std::size_t>(w);
            if (du.test(sw) || av.test(sw)) {
                return false;
            }
            mid_O += O_ptr[w];
            mid_pin += pin_ptr[w];
        }

        dCost = (O_ptr[v] - O_ptr[u]) * mid_pin +
                mid_O * (pin_ptr[u] - pin_ptr[v]) +
                (O_ptr[v] * pin_ptr[u] - O_ptr[u] * pin_ptr[v]);

        const int pa = pi[static_cast<std::size_t>(a - 1)];
        const int na = pi[static_cast<std::size_t>(a + 1)];
        const int pb = pi[static_cast<std::size_t>(b - 1)];
        const int nb = pi[static_cast<std::size_t>(b + 1)];

        const double* S_ptr = data.S.data();
        const double* R_ptr = data.R.data();

        dG = (S_ptr[pa * stride + v] + S_ptr[v * stride + na] + S_ptr[pb * stride + u] + S_ptr[u * stride + nb]) -
             (S_ptr[pa * stride + u] + S_ptr[u * stride + na] + S_ptr[pb * stride + v] + S_ptr[v * stride + nb]);
        dE = (R_ptr[pa * stride + v] + R_ptr[v * stride + na] + R_ptr[pb * stride + u] + R_ptr[u * stride + nb]) -
             (R_ptr[pa * stride + u] + R_ptr[u * stride + na] + R_ptr[pb * stride + v] + R_ptr[v * stride + nb]);
        return true;
    }

    // ==================== Auto-Calibrated Temperature Sampling ====================

    std::pair<double, double> calibrate_temperatures(
        const std::vector<int>& pi,
        const std::vector<int>& pos,
        const EvalMetrics& cur,
        int64_t cost_cap,
        Xoshiro256SS& rng,
        double& out_delta_med
    ) const {
        std::vector<double> neg_deltas;
        neg_deltas.reserve(512);

        const int num_mov = static_cast<int>(movable_nodes.size());
        for (int tries = 0; tries < 4096 && neg_deltas.size() < 512; ++tries) {
            int64_t dCost = 0;
            double dG = 0.0;
            double dE = 0.0;
            bool ok = false;

            const uint32_t op = rng.next_u32(100);
            if (op < 25) {
                const int k = rng.next_range(1, N - 1);
                ok = eval_adj_swap(pi, k, dCost, dG, dE);
            } else if (op < 60) {
                const int u = movable_nodes[static_cast<std::size_t>(rng.next_u32(static_cast<uint32_t>(num_mov)))];
                const int a = pos[static_cast<std::size_t>(u)];
                const int lo = std::max(L[static_cast<std::size_t>(u)], a - 24);
                const int hi = std::min(R_bound[static_cast<std::size_t>(u)], a + 24);
                if (lo < hi) {
                    int b = rng.next_range(lo, hi - 1);
                    if (b >= a) {
                        ++b;
                    }
                    ok = eval_insertion(pi, a, b, dCost, dG, dE);
                }
            } else if (op < 80) {
                const int u = movable_nodes[static_cast<std::size_t>(rng.next_u32(static_cast<uint32_t>(num_mov)))];
                const auto& clist = cand_out[static_cast<std::size_t>(u)];
                if (!clist.empty()) {
                    const int v = clist[static_cast<std::size_t>(rng.next_u32(static_cast<uint32_t>(clist.size())))];
                    const int a = pos[static_cast<std::size_t>(u)];
                    const int p = pos[static_cast<std::size_t>(v)];
                    const int b = (a < p) ? (p - 1) : p;
                    ok = eval_insertion(pi, a, b, dCost, dG, dE);
                }
            } else if (N >= 3) {
                const int u = movable_nodes[static_cast<std::size_t>(rng.next_u32(static_cast<uint32_t>(num_mov)))];
                const int a = pos[static_cast<std::size_t>(u)];
                const int lu = L[static_cast<std::size_t>(u)];
                const int ru = R_bound[static_cast<std::size_t>(u)];
                int b = rng.next_range(lu, ru - 1);
                if (b >= a) {
                    ++b;
                }
                ok = eval_general_swap(pi, a, b, dCost, dG, dE);
            }

            if (!ok || cur.cost + dCost > cost_cap) {
                continue;
            }
            const double new_F =
                safe_log_qg(Q_sum + cur.G + dG) - static_cast<double>(cur.cost + dCost) * inv_B - 0.002 * (cur.E + dE);
            const double dF = new_F - cur.F;
            if (dF < -1e-12) {
                neg_deltas.push_back(-dF);
            }
        }

        double delta_med = 0.0;
        if (!neg_deltas.empty()) {
            const std::size_t mid = neg_deltas.size() / 2;
            std::nth_element(neg_deltas.begin(), neg_deltas.begin() + static_cast<std::ptrdiff_t>(mid), neg_deltas.end());
            delta_med = neg_deltas[mid];
        }
        out_delta_med = delta_med;

        const double qg_now = std::max(10.0, Q_sum + cur.G);
        const double delta_floor = std::max(10.0 / qg_now, 0.0003);
        const double T_start = 1.5 * std::max(delta_med, delta_floor);
        double T_end = std::max(1e-8, 0.02 / qg_now);
        if (T_end >= T_start) {
            T_end = T_start * 0.01;
        }
        return {T_start, T_end};
    }

    // ==================== Phase 2 SA Engine (Multi-Operator + Candidate Lists + Strategic Oscillation) ====================

    void run_sa_stage(
        std::vector<int>& pi,
        EvalMetrics& cur,
        std::vector<int>& best_pi,
        EvalMetrics& best_m,
        Xoshiro256SS& rng,
        double stage_end_sec,
        bool enable_oscillation
    ) const {
        if (N <= 1 || movable_nodes.empty()) {
            return;
        }
        const double sa_start_sec = elapsed_sec();
        const double sa_budget_sec = stage_end_sec - sa_start_sec;
        if (sa_budget_sec <= 0.005) {
            return;
        }

        std::vector<int> pos;
        build_pos(pi, pos, N);

        const int64_t B = data.B;
        const int64_t init_cap = enable_oscillation ? (B + static_cast<int64_t>(static_cast<double>(B) * 0.025)) : B;
        double delta_med = 0.0;
        const auto temps = calibrate_temperatures(pi, pos, cur, init_cap, rng, delta_med);
        const double T_start = temps.first;
        const double T_end = temps.second;
        const double temp_ratio = T_end / T_start;
        double T = T_start;

        double lambda_B = std::clamp(std::max(2.0, 4.0 * (delta_med / 0.005)), 2.0, 40.0);
        double eps = enable_oscillation ? 0.025 : 0.0;
        int64_t cost_cap = enable_oscillation ? (B + static_cast<int64_t>(static_cast<double>(B) * eps)) : B;
        double mu_B = enable_oscillation ? (0.5 * T) : 0.0;
        bool tightened_phase = !enable_oscillation;

        auto calc_eff_F = [&](double raw_F, int64_t c) noexcept -> double {
            if (!enable_oscillation || c <= B) {
                return raw_F;
            }
            return raw_F - lambda_B * static_cast<double>(c - B) * inv_B - mu_B;
        };

        double cur_eff_F = calc_eff_F(cur.F, cur.cost);
        const int num_mov = static_cast<int>(movable_nodes.size());

        uint64_t iter = 0;
        uint64_t accepted = 0;
        uint32_t win_steps = 0;
        uint32_t win_feas = 0;

        while (true) {
            if ((iter & 2047ULL) == 0ULL) {
                const double now_s = elapsed_sec();
                if (now_s >= stage_end_sec || now_s >= TIME_LIMIT_SEC) {
                    break;
                }
                const double prog = std::min(1.0, (now_s - sa_start_sec) / sa_budget_sec);
                T = T_start * std::pow(temp_ratio, prog);

                if (enable_oscillation) {
                    if (win_steps > 0) {
                        const double feas_rate = static_cast<double>(win_feas) / static_cast<double>(win_steps);
                        if (feas_rate < 0.50) {
                            lambda_B = std::min(500.0, lambda_B * 1.25);
                        } else if (feas_rate > 0.85 && rho_B > 0.70 && prog < 0.85) {
                            lambda_B = std::max(1.0, lambda_B * 0.85);
                        }
                        win_steps = 0;
                        win_feas = 0;
                    }
                    if (prog < 0.85) {
                        eps = 0.025 * (1.0 - prog / 0.85);
                        cost_cap = B + static_cast<int64_t>(static_cast<double>(B) * eps);
                        mu_B = 0.5 * T;
                    } else {
                        eps = 0.0;
                        cost_cap = B;
                        mu_B = 0.0;
                        if (!tightened_phase) {
                            tightened_phase = true;
                            if (cur.cost > B) {
                                pi = best_pi;
                                cur = best_m;
                                build_pos(pi, pos, N);
                            }
                        }
                    }
                    cur_eff_F = calc_eff_F(cur.F, cur.cost);
                }
            }
            ++iter;
            if (enable_oscillation) {
                ++win_steps;
                if (cur.cost <= B) {
                    ++win_feas;
                }
            }

            int64_t dCost = 0;
            double dG = 0.0;
            double dE = 0.0;
            bool ok = false;

            // Move type encoding: 1=adj_swap, 2=insertion, 3=or_opt, 4=block_swap, 5=general_swap
            int mtype = 0;
            int ma = 0;
            int mb = 0;
            int mL1 = 0;
            int mL2 = 0;

            const uint32_t op = rng.next_u32(100);

            if (op < 15) {
                // 15%: Adjacent Swap
                ma = rng.next_range(1, N - 1);
                mtype = 1;
                ok = eval_adj_swap(pi, ma, dCost, dG, dE);
            } else if (op < 50) {
                // 35%: Candidate-Guided Moves
                const int u = movable_nodes[static_cast<std::size_t>(rng.next_u32(static_cast<uint32_t>(num_mov)))];
                const bool out_dir = (rng.next_u32(2) == 0);
                const auto& clist = out_dir ? cand_out[static_cast<std::size_t>(u)] : cand_in[static_cast<std::size_t>(u)];
                if (!clist.empty()) {
                    const int v = clist[static_cast<std::size_t>(rng.next_u32(static_cast<uint32_t>(clist.size())))];
                    const int a = pos[static_cast<std::size_t>(u)];
                    const int p = pos[static_cast<std::size_t>(v)];
                    const uint32_t sub = rng.next_u32(100);

                    if (out_dir) {
                        // Target edge (u -> v)
                        if (sub < 55) {
                            // Single-node insertion: put u right before v
                            const int b = (a < p) ? (p - 1) : p;
                            if (b != a) {
                                mtype = 2;
                                ma = a;
                                mb = b;
                                ok = eval_insertion(pi, ma, mb, dCost, dG, dE);
                            }
                        } else if (sub < 80 && N >= 4) {
                            // Or-opt: move block ending at u right before v
                            const int L_blk = rng.next_range(2, std::min(4, N - 1));
                            const int blk_start = a - L_blk + 1;
                            if (blk_start >= 1 && (p < blk_start || p > a)) {
                                const int b = (a < p) ? (p - L_blk) : p;
                                if (b != blk_start && b >= 1 && b + L_blk - 1 <= N) {
                                    mtype = 3;
                                    ma = blk_start;
                                    mL1 = L_blk;
                                    mb = b;
                                    ok = eval_or_opt(pi, ma, mL1, mb, dCost, dG, dE);
                                }
                            }
                        } else if (N >= 3 && p > 1) {
                            // General 2-Swap: swap u with pi[p - 1]
                            const int target_pos = p - 1;
                            if (a != target_pos && a != p) {
                                mtype = (std::abs(a - target_pos) == 1) ? 1 : 5;
                                ma = std::min(a, target_pos);
                                mb = std::max(a, target_pos);
                                ok = (mtype == 1) ? eval_adj_swap(pi, ma, dCost, dG, dE)
                                                  : eval_general_swap(pi, ma, mb, dCost, dG, dE);
                            }
                        }
                    } else {
                        // Target edge (v -> u)
                        if (sub < 55) {
                            // Single-node insertion: put u right after v
                            const int b = (a < p) ? p : (p + 1);
                            if (b != a && b <= N) {
                                mtype = 2;
                                ma = a;
                                mb = b;
                                ok = eval_insertion(pi, ma, mb, dCost, dG, dE);
                            }
                        } else if (sub < 80 && N >= 4) {
                            // Or-opt: move block starting at u right after v
                            const int L_blk = rng.next_range(2, std::min(4, N - 1));
                            if (a + L_blk - 1 <= N && (p < a || p > a + L_blk - 1)) {
                                const int b = (a + L_blk - 1 < p) ? (p - L_blk + 1) : (p + 1);
                                if (b != a && b >= 1 && b + L_blk - 1 <= N) {
                                    mtype = 3;
                                    ma = a;
                                    mL1 = L_blk;
                                    mb = b;
                                    ok = eval_or_opt(pi, ma, mL1, mb, dCost, dG, dE);
                                }
                            }
                        } else if (N >= 3 && p < N) {
                            // General 2-Swap: swap u with pi[p + 1]
                            const int target_pos = p + 1;
                            if (a != target_pos && a != p) {
                                mtype = (std::abs(a - target_pos) == 1) ? 1 : 5;
                                ma = std::min(a, target_pos);
                                mb = std::max(a, target_pos);
                                ok = (mtype == 1) ? eval_adj_swap(pi, ma, dCost, dG, dE)
                                                  : eval_general_swap(pi, ma, mb, dCost, dG, dE);
                            }
                        }
                    }
                }
            } else if (op < 70) {
                // 20%: Random / Local-Window Single-Node Insertion
                const int u = movable_nodes[static_cast<std::size_t>(rng.next_u32(static_cast<uint32_t>(num_mov)))];
                const int a = pos[static_cast<std::size_t>(u)];
                const int lu = L[static_cast<std::size_t>(u)];
                const int ru = R_bound[static_cast<std::size_t>(u)];
                int lo = lu;
                int hi = ru;
                if ((iter & 1ULL) != 0ULL) {
                    lo = std::max(lu, a - 24);
                    hi = std::min(ru, a + 24);
                }
                if (lo < hi) {
                    int b = rng.next_range(lo, hi - 1);
                    if (b >= a) {
                        ++b;
                    }
                    mtype = 2;
                    ma = a;
                    mb = b;
                    ok = eval_insertion(pi, ma, mb, dCost, dG, dE);
                }
            } else if (op < 82 && N >= 3) {
                // 12%: Or-opt (Block Relocate L=2..5)
                const int max_L = std::min(5, N - 1);
                const int L_blk = rng.next_range(2, max_L);
                const int a = rng.next_range(1, N - L_blk + 1);
                // Compute feasible b range from block endpoints
                int lo = 1;
                int hi = N - L_blk + 1;
                for (int i = 0; i < L_blk; ++i) {
                    const int w = pi[static_cast<std::size_t>(a + i)];
                    lo = std::max(lo, L[static_cast<std::size_t>(w)] - i);
                    hi = std::min(hi, R_bound[static_cast<std::size_t>(w)] - i);
                }
                if ((iter & 1ULL) != 0ULL) {
                    lo = std::max(lo, a - 32);
                    hi = std::min(hi, a + 32);
                }
                if (lo < hi) {
                    int b = rng.next_range(lo, hi - 1);
                    if (b >= a) {
                        ++b;
                    }
                    mtype = 3;
                    ma = a;
                    mL1 = L_blk;
                    mb = b;
                    ok = eval_or_opt(pi, ma, mL1, mb, dCost, dG, dE);
                }
            } else if (op < 90 && N >= 3) {
                // 8%: Adjacent Block Swap (L1, L2 in [1, 4], L1 + L2 >= 3)
                const int max_sum = std::min(8, N);
                const int L1 = rng.next_range(1, std::min(4, max_sum - 1));
                const int min_L2 = (L1 == 1) ? 2 : 1;
                const int max_L2 = std::min(4, max_sum - L1);
                if (min_L2 <= max_L2) {
                    const int L2 = rng.next_range(min_L2, max_L2);
                    const int a = rng.next_range(1, N - L1 - L2 + 1);
                    mtype = 4;
                    ma = a;
                    mL1 = L1;
                    mL2 = L2;
                    ok = eval_block_swap(pi, ma, mL1, mL2, dCost, dG, dE);
                }
            } else if (N >= 3) {
                // 10%: General 2-Swap (pick b inside [L[u], R[u]] directly)
                const int u = movable_nodes[static_cast<std::size_t>(rng.next_u32(static_cast<uint32_t>(num_mov)))];
                const int a = pos[static_cast<std::size_t>(u)];
                const int lu = L[static_cast<std::size_t>(u)];
                const int ru = R_bound[static_cast<std::size_t>(u)];
                if (lu < ru) {
                    int b = rng.next_range(lu, ru - 1);
                    if (b >= a) {
                        ++b;
                    }
                    ma = std::min(a, b);
                    mb = std::max(a, b);
                    mtype = (mb == ma + 1) ? 1 : 5;
                    ok = (mtype == 1) ? eval_adj_swap(pi, ma, dCost, dG, dE)
                                      : eval_general_swap(pi, ma, mb, dCost, dG, dE);
                }
            }

            if (!ok) {
                continue;
            }
            const int64_t new_cost = cur.cost + dCost;
            if (new_cost > cost_cap) {
                continue;
            }

            const double new_raw_F =
                safe_log_qg(Q_sum + cur.G + dG) - static_cast<double>(new_cost) * inv_B - 0.002 * (cur.E + dE);
            const double new_eff_F = calc_eff_F(new_raw_F, new_cost);
            const double dF_eff = new_eff_F - cur_eff_F;

            if (dF_eff >= 0.0 || (dF_eff > -12.0 * T && rng.next_double() < std::exp(dF_eff / T))) {
                if (mtype == 1) {
                    apply_swap(pi, pos, ma, ma + 1);
                } else if (mtype == 2) {
                    apply_insertion(pi, pos, ma, mb);
                } else if (mtype == 3) {
                    apply_or_opt(pi, pos, ma, mL1, mb);
                } else if (mtype == 4) {
                    apply_block_swap(pi, pos, ma, mL1, mL2);
                } else {
                    apply_swap(pi, pos, ma, mb);
                }

                cur.cost = new_cost;
                cur.G += dG;
                cur.E += dE;
                cur.F = new_raw_F;
                cur_eff_F = new_eff_F;
                ++accepted;

                if ((accepted & 65535ULL) == 0ULL) {
                    cur = evaluate_exact(pi);
                    cur_eff_F = calc_eff_F(cur.F, cur.cost);
                }
                if (cur.cost <= B && cur.F > best_m.F + 1e-13) {
                    const EvalMetrics exact = evaluate_exact(pi);
                    if (exact.cost <= B && exact.F > best_m.F) {
                        best_m = exact;
                        best_pi = pi;
                    }
                    cur = exact;
                    cur_eff_F = calc_eff_F(cur.F, cur.cost);
                }
            }
        }
    }

    // ==================== Phase 2c: Deterministic / Greedy Hill Climbing Polish ====================

    void polish_hill_climb(std::vector<int>& best_pi, EvalMetrics& best_m) const {
        if (N <= 1 || movable_nodes.empty() || elapsed_sec() >= TIME_LIMIT_SEC) {
            return;
        }

        std::vector<int> pi = best_pi;
        EvalMetrics cur = evaluate_exact(pi);
        if (cur.cost > data.B) {
            return;
        }
        std::vector<int> pos;
        build_pos(pi, pos, N);

        const int64_t B = data.B;
        auto try_accept = [&](int64_t dCost, double dG, double dE, double& out_new_F) noexcept -> bool {
            if (cur.cost + dCost > B) {
                return false;
            }
            const double new_F =
                safe_log_qg(Q_sum + cur.G + dG) - static_cast<double>(cur.cost + dCost) * inv_B - 0.002 * (cur.E + dE);
            if (new_F > cur.F + 1e-13) {
                out_new_F = new_F;
                return true;
            }
            return false;
        };

        uint64_t check_cnt = 0;
        bool improved = true;

        while (improved && elapsed_sec() < TIME_LIMIT_SEC) {
            improved = false;

            // 1. Full Adjacent Swap sweep
            for (int k = 1; k < N; ++k) {
                int64_t dCost = 0;
                double dG = 0.0;
                double dE = 0.0;
                double new_F = 0.0;
                if (eval_adj_swap(pi, k, dCost, dG, dE) && try_accept(dCost, dG, dE, new_F)) {
                    apply_swap(pi, pos, k, k + 1);
                    cur.cost += dCost;
                    cur.G += dG;
                    cur.E += dE;
                    cur.F = new_F;
                    improved = true;
                }
            }

            if (elapsed_sec() >= TIME_LIMIT_SEC) {
                break;
            }

            // 2. Full Candidate-Guided Insertion & Candidate 2-Swap sweep
            for (int u : movable_nodes) {
                if ((++check_cnt & 63ULL) == 0ULL && elapsed_sec() >= TIME_LIMIT_SEC) {
                    break;
                }
                const auto& clist = cand_out[static_cast<std::size_t>(u)];
                for (int v : clist) {
                    const int a = pos[static_cast<std::size_t>(u)];
                    const int p = pos[static_cast<std::size_t>(v)];
                    if (a == p - 1) {
                        continue;
                    }
                    int64_t dCost = 0;
                    double dG = 0.0;
                    double dE = 0.0;
                    double new_F = 0.0;

                    // Try inserting u right before v
                    const int b = (a < p) ? (p - 1) : p;
                    if (eval_insertion(pi, a, b, dCost, dG, dE) && try_accept(dCost, dG, dE, new_F)) {
                        apply_insertion(pi, pos, a, b);
                        cur.cost += dCost;
                        cur.G += dG;
                        cur.E += dE;
                        cur.F = new_F;
                        improved = true;
                        continue;
                    }

                    // Try 2-Swap u with pi[p - 1]
                    if (p > 1 && a != p - 1 && a != p) {
                        const int lo = std::min(a, p - 1);
                        const int hi = std::max(a, p - 1);
                        if (eval_general_swap(pi, lo, hi, dCost, dG, dE) && try_accept(dCost, dG, dE, new_F)) {
                            apply_swap(pi, pos, lo, hi);
                            cur.cost += dCost;
                            cur.G += dG;
                            cur.E += dE;
                            cur.F = new_F;
                            improved = true;
                        }
                    }
                }
            }

            if (elapsed_sec() >= TIME_LIMIT_SEC) {
                break;
            }

            // 3. Candidate-Guided Or-opt (L = 2..4) sweep
            for (int L_blk = 2; L_blk <= std::min(4, N - 1); ++L_blk) {
                if (elapsed_sec() >= TIME_LIMIT_SEC) {
                    break;
                }
                for (int a = 1; a <= N - L_blk + 1; ++a) {
                    if ((++check_cnt & 63ULL) == 0ULL && elapsed_sec() >= TIME_LIMIT_SEC) {
                        break;
                    }
                    const int uL = pi[static_cast<std::size_t>(a + L_blk - 1)];
                    const auto& clist = cand_out[static_cast<std::size_t>(uL)];
                    for (int v : clist) {
                        const int p = pos[static_cast<std::size_t>(v)];
                        if (p >= a && p <= a + L_blk - 1) {
                            continue;
                        }
                        const int b = (a + L_blk - 1 < p) ? (p - L_blk) : p;
                        if (b == a || b < 1 || b + L_blk - 1 > N) {
                            continue;
                        }
                        int64_t dCost = 0;
                        double dG = 0.0;
                        double dE = 0.0;
                        double new_F = 0.0;
                        if (eval_or_opt(pi, a, L_blk, b, dCost, dG, dE) && try_accept(dCost, dG, dE, new_F)) {
                            apply_or_opt(pi, pos, a, L_blk, b);
                            cur.cost += dCost;
                            cur.G += dG;
                            cur.E += dE;
                            cur.F = new_F;
                            improved = true;
                            break;
                        }
                    }
                }
            }

            if (elapsed_sec() >= TIME_LIMIT_SEC) {
                break;
            }

            // 4. Local-window General 2-Swap sweep (|b - a| <= 40)
            for (int a = 1; a < N; ++a) {
                if ((++check_cnt & 63ULL) == 0ULL && elapsed_sec() >= TIME_LIMIT_SEC) {
                    break;
                }
                const int u = pi[static_cast<std::size_t>(a)];
                const int b_max = std::min({N, a + 40, R_bound[static_cast<std::size_t>(u)]});
                for (int b = a + 2; b <= b_max; ++b) {
                    int64_t dCost = 0;
                    double dG = 0.0;
                    double dE = 0.0;
                    double new_F = 0.0;
                    if (eval_general_swap(pi, a, b, dCost, dG, dE) && try_accept(dCost, dG, dE, new_F)) {
                        apply_swap(pi, pos, a, b);
                        cur.cost += dCost;
                        cur.G += dG;
                        cur.E += dE;
                        cur.F = new_F;
                        improved = true;
                        break;
                    }
                }
            }

            // Exact sync after each polish pass
            cur = evaluate_exact(pi);
            if (cur.cost <= B && cur.F > best_m.F) {
                best_m = cur;
                best_pi = pi;
            }
        }
    }
};

} // namespace solver_detail

inline std::vector<int> solve(const ProblemData& data) {
    if (data.N <= 0) {
        return {};
    }
    if (data.N == 1) {
        return {1};
    }

    solver_detail::SolverContext ctx(data);
    ctx.preprocess();

    solver_detail::Xoshiro256SS rng(0x20262291CAFEBEEFULL);

    struct SeedEntry {
        std::vector<int> pi;
        int vint = 0;
        solver_detail::EvalMetrics m;
    };

    std::vector<SeedEntry> valid_pool;
    std::vector<SeedEntry> infeasible_seeds;

    bool has_valid = false;
    std::vector<int> best_pi;
    std::vector<int> last_verified_pi;
    solver_detail::EvalMetrics best_m;

    auto register_valid = [&](std::vector<int> cand, const solver_detail::EvalMetrics& m) {
        if (!has_valid || m.F > best_m.F) {
            has_valid = true;
            best_pi = cand;
            best_m = m;
            if (ctx.verify_strict_valid(best_pi)) {
                last_verified_pi = best_pi;
            }
        }
        valid_pool.push_back({std::move(cand), 0, m});
    };

    constexpr int NUM_CONSTRUCTIVE = 30;
    for (int mode = 0; mode < NUM_CONSTRUCTIVE; ++mode) {
        if (ctx.elapsed_sec() >= solver_detail::TIME_LIMIT_SEC) {
            break;
        }
        std::vector<int> cand = ctx.build_constructive(mode, rng);
        const int vint = ctx.compute_interval_violation(cand);
        const solver_detail::EvalMetrics m = ctx.evaluate_exact(cand);

        if (vint == 0 && m.cost <= data.B) {
            register_valid(std::move(cand), m);
        } else {
            infeasible_seeds.push_back({std::move(cand), vint, m});
        }
    }

    // If no valid solution yet: cycle repair until first valid solution found
    if (!has_valid && !infeasible_seeds.empty()) {
        std::sort(
            infeasible_seeds.begin(),
            infeasible_seeds.end(),
            [&](const SeedEntry& a, const SeedEntry& b) {
                const double ex_a = (a.m.cost > data.B)
                                        ? static_cast<double>(a.m.cost - data.B) / static_cast<double>(data.B)
                                        : 0.0;
                const double ex_b = (b.m.cost > data.B)
                                        ? static_cast<double>(b.m.cost - data.B) / static_cast<double>(data.B)
                                        : 0.0;
                return (static_cast<double>(a.vint) + 100.0 * ex_a) < (static_cast<double>(b.vint) + 100.0 * ex_b);
            }
        );

        int attempt = 0;
        while (!has_valid && ctx.elapsed_sec() < solver_detail::TIME_LIMIT_SEC) {
            std::vector<int> work_pi =
                infeasible_seeds[static_cast<std::size_t>(attempt) % infeasible_seeds.size()].pi;
            solver_detail::EvalMetrics work_m;
            const double slice_sec = std::min(0.50, solver_detail::TIME_LIMIT_SEC - ctx.elapsed_sec());
            if (slice_sec <= 0.0) {
                break;
            }
            if (ctx.repair_feasibility(work_pi, work_m, rng, slice_sec)) {
                register_valid(std::move(work_pi), work_m);
                break;
            }
            ++attempt;
        }
    } else if (has_valid && !infeasible_seeds.empty() && ctx.elapsed_sec() < solver_detail::TIME_LIMIT_SEC - 1.0) {
        // Also briefly repair up to 3 promising mildly-infeasible seeds with higher potential F
        const int max_vint = std::max(4, data.N / 20);
        const int64_t max_cost = data.B + data.B / 12;
        std::vector<std::size_t> promising;
        for (std::size_t i = 0; i < infeasible_seeds.size(); ++i) {
            const auto& s = infeasible_seeds[i];
            if (s.vint <= max_vint && s.m.cost <= max_cost && s.m.F > best_m.F) {
                promising.push_back(i);
            }
        }
        std::sort(promising.begin(), promising.end(), [&](std::size_t a, std::size_t b) {
            return infeasible_seeds[a].m.F > infeasible_seeds[b].m.F;
        });

        const std::size_t to_try = std::min<std::size_t>(promising.size(), 3U);
        const double repair_deadline = std::min(solver_detail::TIME_LIMIT_SEC - 1.0, ctx.elapsed_sec() + 0.18);
        for (std::size_t t = 0; t < to_try; ++t) {
            const double rem = repair_deadline - ctx.elapsed_sec();
            if (rem <= 0.01) {
                break;
            }
            std::vector<int> work_pi = infeasible_seeds[promising[t]].pi;
            solver_detail::EvalMetrics work_m;
            if (ctx.repair_feasibility(work_pi, work_m, rng, std::min(0.055, rem))) {
                register_valid(std::move(work_pi), work_m);
            }
        }
    }

    if (!has_valid) {
        best_pi = infeasible_seeds.empty() ? ctx.build_constructive(0, rng) : infeasible_seeds.front().pi;
        best_m = ctx.evaluate_exact(best_pi);
    } else if (!ctx.movable_nodes.empty() && ctx.elapsed_sec() < solver_detail::TIME_LIMIT_SEC) {
        // Select up to 3 diverse valid seeds for Multi-Start Tournament
        std::vector<std::size_t> tour_idx;
        if (!valid_pool.empty()) {
            // 1. Best F
            std::size_t best_f_idx = 0;
            for (std::size_t i = 1; i < valid_pool.size(); ++i) {
                if (valid_pool[i].m.F > valid_pool[best_f_idx].m.F) {
                    best_f_idx = i;
                }
            }
            tour_idx.push_back(best_f_idx);

            // 2. Lowest Cost (distinct permutation)
            std::size_t best_c_idx = best_f_idx;
            for (std::size_t i = 0; i < valid_pool.size(); ++i) {
                if (valid_pool[i].pi != valid_pool[best_f_idx].pi) {
                    if (best_c_idx == best_f_idx || valid_pool[i].m.cost < valid_pool[best_c_idx].m.cost) {
                        best_c_idx = i;
                    }
                }
            }
            if (best_c_idx != best_f_idx) {
                tour_idx.push_back(best_c_idx);
            }

            // 3. Highest G (or most distinct from selected)
            std::size_t best_g_idx = best_f_idx;
            for (std::size_t i = 0; i < valid_pool.size(); ++i) {
                bool dup = false;
                for (std::size_t prev_id : tour_idx) {
                    if (valid_pool[i].pi == valid_pool[prev_id].pi) {
                        dup = true;
                        break;
                    }
                }
                if (!dup) {
                    if (best_g_idx == best_f_idx || valid_pool[i].m.G > valid_pool[best_g_idx].m.G) {
                        best_g_idx = i;
                    }
                }
            }
            if (best_g_idx != best_f_idx) {
                tour_idx.push_back(best_g_idx);
            }
        }

        // Phase 2a: Multi-Start Tournament (only if >= 2 distinct seeds & ample time)
        const double rem_total = solver_detail::TIME_LIMIT_SEC - ctx.elapsed_sec();
        if (tour_idx.size() >= 2 && rem_total > 1.5) {
            const double slot_sec = std::min(0.35, (rem_total * 0.25) / static_cast<double>(tour_idx.size()));
            for (std::size_t id : tour_idx) {
                const double slot_end = std::min(solver_detail::TIME_LIMIT_SEC - 0.5, ctx.elapsed_sec() + slot_sec);
                if (slot_end <= ctx.elapsed_sec() + 0.01) {
                    break;
                }
                std::vector<int> cur_pi = valid_pool[id].pi;
                solver_detail::EvalMetrics cur_m = valid_pool[id].m;
                ctx.run_sa_stage(cur_pi, cur_m, best_pi, best_m, rng, slot_end, true);
            }
        }

        // Rebuild candidate lists once using refined G_ref
        ctx.rebuild_candidates(best_m.G);

        // Phase 2b: Deep Intensification SA with Strategic Oscillation up to (TIME_LIMIT_SEC - 0.35s)
        const double polish_reserve = (data.N <= 10) ? 0.05 : 0.35;
        const double deep_end = solver_detail::TIME_LIMIT_SEC - polish_reserve;
        if (ctx.elapsed_sec() < deep_end - 0.02) {
            std::vector<int> cur_pi = best_pi;
            solver_detail::EvalMetrics cur_m = best_m;
            ctx.run_sa_stage(cur_pi, cur_m, best_pi, best_m, rng, deep_end, true);
        }

        // Phase 2c: Deterministic / Greedy Hill Climbing Polish (strictly Cost <= B)
        ctx.polish_hill_climb(best_pi, best_m);
    }

    // Final strict verification fallback guard
    if (!ctx.verify_strict_valid(best_pi)) {
#ifdef LOCAL
        std::fprintf(stderr, "[WARN] Final verify_strict_valid failed; falling back to last_verified_pi.\n");
#endif
        if (!last_verified_pi.empty()) {
            best_pi = last_verified_pi;
        }
    }

    std::vector<int> ans(static_cast<std::size_t>(data.N));
    for (int k = 1; k <= data.N; ++k) {
        ans[static_cast<std::size_t>(k - 1)] = best_pi[static_cast<std::size_t>(k)];
    }
    return ans;
}
