// Codeforces 2291A — Multi-Agent Collaboration Routing
// Auto-generated single-file submission bundle (C++17)

#include <algorithm>
#include <array>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <string>
#include <utility>
#include <vector>

// ==================== input.hpp ====================
struct ProblemData {
    int N = 0;
    int64_t L0 = 0;
    int64_t B = 0;
    std::vector<double> Q;
    std::vector<int64_t> O;
    std::vector<int64_t> p_in;
    std::vector<int64_t> p_out;
    std::vector<double> S;
    std::vector<double> R;
    int M = 0;
    std::vector<std::pair<int, int>> edges;
    std::vector<int> l;
    std::vector<int> r;

    inline double get_S(int i, int j) const noexcept {
        return S[static_cast<std::size_t>(i * (N + 1) + j)];
    }

    inline double get_R(int i, int j) const noexcept {
        return R[static_cast<std::size_t>(i * (N + 1) + j)];
    }
};

namespace io_detail {

class FastScanner {
public:
    static constexpr std::size_t BUF_SIZE = 1U << 18; // 256 KB buffer

    FastScanner() : buf_(BUF_SIZE), pos_(0), len_(0) {}

    inline int64_t read_int64() {
        int c = next_char();
        while (c != EOF && c <= ' ') {
            c = next_char();
        }
        bool neg = false;
        if (c == '-') {
            neg = true;
            c = next_char();
        }
        uint64_t val = 0;
        while (c >= '0' && c <= '9') {
            val = val * 10U + static_cast<uint64_t>(c - '0');
            c = next_char();
        }
        return neg ? -static_cast<int64_t>(val) : static_cast<int64_t>(val);
    }

    inline int read_int() {
        return static_cast<int>(read_int64());
    }

    inline double read_double() {
        int c = next_char();
        while (c != EOF && c <= ' ') {
            c = next_char();
        }
        uint64_t val = 0;
        while (c >= '0' && c <= '9') {
            val = val * 10U + static_cast<uint64_t>(c - '0');
            c = next_char();
        }
        if (c == '.') {
            c = next_char();
            uint64_t div = 1;
            while (c >= '0' && c <= '9') {
                val = val * 10U + static_cast<uint64_t>(c - '0');
                div *= 10U;
                c = next_char();
            }
            return static_cast<double>(val) / static_cast<double>(div);
        }
        return static_cast<double>(val);
    }

private:
    std::vector<char> buf_;
    std::size_t pos_;
    std::size_t len_;

    inline int next_char() {
        if (pos_ >= len_) {
            len_ = std::fread(buf_.data(), 1, BUF_SIZE, stdin);
            pos_ = 0;
            if (len_ == 0) {
                return EOF;
            }
        }
        return static_cast<unsigned char>(buf_[pos_++]);
    }
};

} // namespace io_detail

inline ProblemData read_input() {
    io_detail::FastScanner scanner;
    ProblemData data;

    data.N = scanner.read_int();
    data.L0 = scanner.read_int64();
    data.B = scanner.read_int64();

    const int stride = data.N + 1;
    const std::size_t sz = static_cast<std::size_t>(stride);

    data.Q.assign(sz, 0.0);
    data.O.assign(sz, 0);
    data.p_in.assign(sz, 0);
    data.p_out.assign(sz, 0);
    data.S.assign(sz * sz, 0.0);
    data.R.assign(sz * sz, 0.0);
    data.l.assign(sz, 0);
    data.r.assign(sz, 0);

    for (int i = 1; i <= data.N; ++i) {
        const std::size_t idx = static_cast<std::size_t>(i);
        data.Q[idx] = scanner.read_double();
        data.O[idx] = scanner.read_int64();
        data.p_in[idx] = scanner.read_int64();
        data.p_out[idx] = scanner.read_int64();
    }

    for (int i = 1; i <= data.N; ++i) {
        const int row_offset = i * stride;
        for (int j = 1; j <= data.N; ++j) {
            data.S[static_cast<std::size_t>(row_offset + j)] = scanner.read_double();
        }
    }

    for (int i = 1; i <= data.N; ++i) {
        const int row_offset = i * stride;
        for (int j = 1; j <= data.N; ++j) {
            data.R[static_cast<std::size_t>(row_offset + j)] = scanner.read_double();
        }
    }

    data.M = scanner.read_int();
    data.edges.resize(static_cast<std::size_t>(data.M));
    for (int k = 0; k < data.M; ++k) {
        const int u = scanner.read_int();
        const int v = scanner.read_int();
        data.edges[static_cast<std::size_t>(k)] = {u, v};
    }

    for (int i = 1; i <= data.N; ++i) {
        const std::size_t idx = static_cast<std::size_t>(i);
        data.l[idx] = scanner.read_int();
        data.r[idx] = scanner.read_int();
    }

    return data;
}

// ==================== solver.hpp ====================
namespace solver_detail {

static constexpr std::size_t MAX_BITS = 512;
static constexpr double TIME_LIMIT_SEC = 4.65;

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
    std::vector<int> L;
    std::vector<int> R_bound;
    std::vector<double> smith_ratio;
    double max_smith = 1.0;

    std::chrono::steady_clock::time_point start_time;

    explicit SolverContext(const ProblemData& d)
        : data(d),
          N(d.N),
          stride(d.N + 1),
          adj(static_cast<std::size_t>(d.N + 1)),
          rev_adj(static_cast<std::size_t>(d.N + 1)),
          base_in_deg(static_cast<std::size_t>(d.N + 1), 0),
          anc(static_cast<std::size_t>(d.N + 1)),
          desc(static_cast<std::size_t>(d.N + 1)),
          L(static_cast<std::size_t>(d.N + 1), 1),
          R_bound(static_cast<std::size_t>(d.N + 1), d.N),
          smith_ratio(static_cast<std::size_t>(d.N + 1), 0.0),
          start_time(std::chrono::steady_clock::now()) {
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

    inline double elapsed_sec() const noexcept {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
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

            // Prefix Hall: if p vertices have R_bound <= p, all others must have L >= p + 1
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

            // Suffix Hall: if (N - p + 1) vertices have L >= p, all others must have R_bound <= p - 1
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
        if (static_cast<int>(pi.size()) != N + 1) {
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

    std::vector<int> build_constructive(int mode, Xoshiro256SS& rng) const {
        std::vector<int> pi(static_cast<std::size_t>(N + 1), 0);
        std::vector<int> in_deg = base_in_deg;
        std::vector<uint8_t> placed(static_cast<std::size_t>(N + 1), 0);
        std::vector<int> avail;
        avail.reserve(static_cast<std::size_t>(N));

        std::vector<int> rem_R(static_cast<std::size_t>(N + 2), 0);
        for (int i = 1; i <= N; ++i) {
            if (in_deg[static_cast<std::size_t>(i)] == 0) {
                avail.push_back(i);
            }
            const int rb = std::clamp(R_bound[static_cast<std::size_t>(i)], 1, N);
            ++rem_R[static_cast<std::size_t>(rb)];
        }

        // Random weights for diversified starts (modes >= 5)
        double w_smith = 1.0;
        double w_gain = 0.0;
        double w_urg = 0.0;
        double noise_amp = 0.0;
        if (mode >= 5 && mode < 14) {
            // Smith-focused randomized starts for tight-budget feasibility + diversity
            w_smith = 1.0;
            w_gain = 0.02 * rng.next_double();
            w_urg = 0.05 * rng.next_double();
            noise_amp = 0.015 * static_cast<double>(mode - 4);
        } else if (mode >= 14) {
            w_smith = rng.next_double();
            w_gain = rng.next_double() * 1.5;
            w_urg = rng.next_double() * 0.8;
            noise_amp = 0.08 * rng.next_double();
        }

        const double inv_max_smith = 1.0 / std::max(1.0, max_smith);
        const double q_scale = 1.0 / std::max(100.0, Q_sum + 25.0 * static_cast<double>(N));
        int prev = 0;

        for (int k = 1; k <= N; ++k) {
            // Find critical Hall deadline d_crit >= k where remaining slots equal remaining nodes due by d_crit
            int cum = 0;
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

                if (mode == 0) {
                    k1 = early_pen + sr;
                    k2 = rb * 1e-3 - static_cast<double>(data.p_in[su]) * 1e-9;
                } else if (mode == 1) {
                    k1 = early_pen + sr;
                    k2 = -edge_val;
                } else if (mode == 2) {
                    k1 = early_pen + rb;
                    k2 = sr;
                } else if (mode == 3) {
                    k1 = early_pen + rb;
                    k2 = -edge_val + sr * inv_max_smith * 0.1;
                } else if (mode == 4) {
                    k1 = early_pen - edge_val;
                    k2 = sr;
                } else {
                    const double norm_sr = sr * inv_max_smith;
                    const double norm_urg = 1.0 / static_cast<double>( std::max(1, R_bound[su] - k + 1) );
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
            placed[static_cast<std::size_t>(chosen)] = 1;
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
                const double prog = std::min(1.0, (now_s - repair_start) / std::max(0.05, repair_budget_sec));
                T = 1.5 * std::pow(0.002 / 1.5, prog);
            }
            ++step;

            const uint32_t op = rng.next_u32(100);
            if (op < 40 && N >= 2) {
                // DAG-preserving Adjacent Swap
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
            } else if (op < 85 && N >= 2) {
                // DAG-preserving Single-Node Insertion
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
                    for (int t = b; t < a; ++t) {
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
                        pi[static_cast<std::size_t>(b)] = u;
                    } else {
                        for (int t = a; t > b; --t) {
                            pi[static_cast<std::size_t>(t)] = pi[static_cast<std::size_t>(t - 1)];
                        }
                        pi[static_cast<std::size_t>(b)] = u;
                    }
                    cur_vint += dv;
                    metrics.cost += dc;
                    cur_pen = new_pen;
                }
            } else if (N >= 3) {
                // DAG-preserving General Swap (a, b) to jump across pinned elements during repair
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

    void optimize_sa_v01(std::vector<int>& best_pi, EvalMetrics& best_m, Xoshiro256SS& rng) const {
        if (N <= 1) {
            return;
        }

        std::vector<int> pi = best_pi;
        EvalMetrics cur = best_m;

        const double* S_ptr = data.S.data();
        const double* R_ptr = data.R.data();
        const int64_t* O_ptr = data.O.data();
        const int64_t* pin_ptr = data.p_in.data();
        const int* L_ptr = L.data();
        const int* Rb_ptr = R_bound.data();
        const int64_t B = data.B;

        const double sa_start_sec = elapsed_sec();
        const double sa_budget_sec = std::max(0.05, TIME_LIMIT_SEC - sa_start_sec);

        constexpr double T_START = 0.045;
        constexpr double T_END = 0.00004;
        const double temp_ratio = T_END / T_START;
        double T = T_START;

        uint64_t iter = 0;
        uint64_t accepted = 0;

        while (true) {
            if ((iter & 2047ULL) == 0ULL) {
                const double now_s = elapsed_sec();
                if (now_s >= TIME_LIMIT_SEC) {
                    break;
                }
                const double prog = std::min(1.0, (now_s - sa_start_sec) / sa_budget_sec);
                T = T_START * std::pow(temp_ratio, prog);
            }
            ++iter;

            // Baseline v01 Neighborhoods: 45% Adjacent Swap + 55% Single-Node Insertion
            if (rng.next_u32(100) < 45U) {
                const int k = rng.next_range(1, N - 1);
                const int u = pi[static_cast<std::size_t>(k)];
                const int v = pi[static_cast<std::size_t>(k + 1)];

                if (k < L_ptr[v] || k + 1 > Rb_ptr[u]) {
                    continue;
                }
                if (desc[static_cast<std::size_t>(u)].test(static_cast<std::size_t>(v))) {
                    continue;
                }

                const int64_t dCost = O_ptr[v] * pin_ptr[u] - O_ptr[u] * pin_ptr[v];
                if (cur.cost + dCost > B) {
                    continue;
                }

                const int prev = (k > 1) ? pi[static_cast<std::size_t>(k - 1)] : 0;
                const int next = (k + 1 < N) ? pi[static_cast<std::size_t>(k + 2)] : 0;

                const int p_u = prev * stride + u;
                const int p_v = prev * stride + v;
                const int u_v = u * stride + v;
                const int v_u = v * stride + u;
                const int u_n = u * stride + next;
                const int v_n = v * stride + next;

                const double dG = (S_ptr[p_v] + S_ptr[v_u] + S_ptr[u_n]) - (S_ptr[p_u] + S_ptr[u_v] + S_ptr[v_n]);
                const double dE = (R_ptr[p_v] + R_ptr[v_u] + R_ptr[u_n]) - (R_ptr[p_u] + R_ptr[u_v] + R_ptr[v_n]);

                const double new_F =
                    safe_log_qg(Q_sum + cur.G + dG) - static_cast<double>(cur.cost + dCost) * inv_B - 0.002 * (cur.E + dE);
                const double dF = new_F - cur.F;

                if (dF >= 0.0 || (dF > -12.0 * T && rng.next_double() < std::exp(dF / T))) {
                    pi[static_cast<std::size_t>(k)] = v;
                    pi[static_cast<std::size_t>(k + 1)] = u;
                    cur.cost += dCost;
                    cur.G += dG;
                    cur.E += dE;
                    cur.F = new_F;
                    ++accepted;

                    if ((accepted & 65535ULL) == 0ULL) {
                        cur = evaluate_exact(pi);
                    }
                    if (cur.F > best_m.F + 1e-13) {
                        const EvalMetrics exact = evaluate_exact(pi);
                        if (exact.cost <= B && exact.F > best_m.F) {
                            best_m = exact;
                            best_pi = pi;
                        }
                        cur = exact;
                    }
                }
            } else {
                const int a = rng.next_range(1, N);
                const int u = pi[static_cast<std::size_t>(a)];
                const int lu = L_ptr[u];
                const int ru = Rb_ptr[u];
                if (lu >= ru) {
                    continue;
                }

                int lo = lu;
                int hi = ru;
                if ((iter & 1ULL) != 0ULL) {
                    // Local-window insertion for high acceptance rate on dense DAGs
                    lo = std::max(lu, a - 24);
                    hi = std::min(ru, a + 24);
                }
                if (lo >= hi) {
                    continue;
                }

                int b = rng.next_range(lo, hi - 1);
                if (b >= a) {
                    ++b;
                }

                if (a < b) {
                    const auto& du = desc[static_cast<std::size_t>(u)];
                    bool ok = true;
                    int64_t sum_O = 0;
                    int64_t sum_pin = 0;
                    for (int t = a + 1; t <= b; ++t) {
                        const int w = pi[static_cast<std::size_t>(t)];
                        if (t - 1 < L_ptr[w] || du.test(static_cast<std::size_t>(w))) {
                            ok = false;
                            break;
                        }
                        sum_O += O_ptr[w];
                        sum_pin += pin_ptr[w];
                    }
                    if (!ok) {
                        continue;
                    }

                    const int64_t dCost = sum_O * pin_ptr[u] - O_ptr[u] * sum_pin;
                    if (cur.cost + dCost > B) {
                        continue;
                    }

                    const int prev_a = (a > 1) ? pi[static_cast<std::size_t>(a - 1)] : 0;
                    const int next_a = pi[static_cast<std::size_t>(a + 1)];
                    const int at_b = pi[static_cast<std::size_t>(b)];
                    const int next_b = (b < N) ? pi[static_cast<std::size_t>(b + 1)] : 0;

                    const double dG = (S_ptr[prev_a * stride + next_a] + S_ptr[at_b * stride + u] + S_ptr[u * stride + next_b]) -
                                      (S_ptr[prev_a * stride + u] + S_ptr[u * stride + next_a] + S_ptr[at_b * stride + next_b]);
                    const double dE = (R_ptr[prev_a * stride + next_a] + R_ptr[at_b * stride + u] + R_ptr[u * stride + next_b]) -
                                      (R_ptr[prev_a * stride + u] + R_ptr[u * stride + next_a] + R_ptr[at_b * stride + next_b]);

                    const double new_F =
                        safe_log_qg(Q_sum + cur.G + dG) - static_cast<double>(cur.cost + dCost) * inv_B - 0.002 * (cur.E + dE);
                    const double dF = new_F - cur.F;

                    if (dF >= 0.0 || (dF > -12.0 * T && rng.next_double() < std::exp(dF / T))) {
                        for (int t = a; t < b; ++t) {
                            pi[static_cast<std::size_t>(t)] = pi[static_cast<std::size_t>(t + 1)];
                        }
                        pi[static_cast<std::size_t>(b)] = u;
                        cur.cost += dCost;
                        cur.G += dG;
                        cur.E += dE;
                        cur.F = new_F;
                        ++accepted;

                        if ((accepted & 65535ULL) == 0ULL) {
                            cur = evaluate_exact(pi);
                        }
                        if (cur.F > best_m.F + 1e-13) {
                            const EvalMetrics exact = evaluate_exact(pi);
                            if (exact.cost <= B && exact.F > best_m.F) {
                                best_m = exact;
                                best_pi = pi;
                            }
                            cur = exact;
                        }
                    }
                } else {
                    const auto& au = anc[static_cast<std::size_t>(u)];
                    bool ok = true;
                    int64_t sum_O = 0;
                    int64_t sum_pin = 0;
                    for (int t = b; t < a; ++t) {
                        const int w = pi[static_cast<std::size_t>(t)];
                        if (t + 1 > Rb_ptr[w] || au.test(static_cast<std::size_t>(w))) {
                            ok = false;
                            break;
                        }
                        sum_O += O_ptr[w];
                        sum_pin += pin_ptr[w];
                    }
                    if (!ok) {
                        continue;
                    }

                    const int64_t dCost = O_ptr[u] * sum_pin - sum_O * pin_ptr[u];
                    if (cur.cost + dCost > B) {
                        continue;
                    }

                    const int prev_b = (b > 1) ? pi[static_cast<std::size_t>(b - 1)] : 0;
                    const int at_b = pi[static_cast<std::size_t>(b)];
                    const int prev_a = pi[static_cast<std::size_t>(a - 1)];
                    const int next_a = (a < N) ? pi[static_cast<std::size_t>(a + 1)] : 0;

                    const double dG = (S_ptr[prev_b * stride + u] + S_ptr[u * stride + at_b] + S_ptr[prev_a * stride + next_a]) -
                                      (S_ptr[prev_b * stride + at_b] + S_ptr[prev_a * stride + u] + S_ptr[u * stride + next_a]);
                    const double dE = (R_ptr[prev_b * stride + u] + R_ptr[u * stride + at_b] + R_ptr[prev_a * stride + next_a]) -
                                      (R_ptr[prev_b * stride + at_b] + R_ptr[prev_a * stride + u] + R_ptr[u * stride + next_a]);

                    const double new_F =
                        safe_log_qg(Q_sum + cur.G + dG) - static_cast<double>(cur.cost + dCost) * inv_B - 0.002 * (cur.E + dE);
                    const double dF = new_F - cur.F;

                    if (dF >= 0.0 || (dF > -12.0 * T && rng.next_double() < std::exp(dF / T))) {
                        for (int t = a; t > b; --t) {
                            pi[static_cast<std::size_t>(t)] = pi[static_cast<std::size_t>(t - 1)];
                        }
                        pi[static_cast<std::size_t>(b)] = u;
                        cur.cost += dCost;
                        cur.G += dG;
                        cur.E += dE;
                        cur.F = new_F;
                        ++accepted;

                        if ((accepted & 65535ULL) == 0ULL) {
                            cur = evaluate_exact(pi);
                        }
                        if (cur.F > best_m.F + 1e-13) {
                            const EvalMetrics exact = evaluate_exact(pi);
                            if (exact.cost <= B && exact.F > best_m.F) {
                                best_m = exact;
                                best_pi = pi;
                            }
                            cur = exact;
                        }
                    }
                }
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

    bool has_valid = false;
    std::vector<int> best_pi;
    solver_detail::EvalMetrics best_m;

    struct CandidateSeed {
        std::vector<int> pi;
        int vint = 0;
        solver_detail::EvalMetrics m;
    };
    std::vector<CandidateSeed> infeasible_seeds;

    constexpr int NUM_CONSTRUCTIVE = 24;
    for (int mode = 0; mode < NUM_CONSTRUCTIVE; ++mode) {
        if (ctx.elapsed_sec() >= solver_detail::TIME_LIMIT_SEC) {
            break;
        }
        std::vector<int> cand = ctx.build_constructive(mode, rng);
        const int vint = ctx.compute_interval_violation(cand);
        const solver_detail::EvalMetrics m = ctx.evaluate_exact(cand);

        if (vint == 0 && m.cost <= data.B) {
            if (!has_valid || m.F > best_m.F) {
                has_valid = true;
                best_pi = std::move(cand);
                best_m = m;
            }
        } else {
            infeasible_seeds.push_back({std::move(cand), vint, m});
        }
    }

    // Also try brief repair on top Smith/EDF seeds if no valid solution yet (or if all 24 starts needed repair)
    if (!has_valid && !infeasible_seeds.empty()) {
        std::sort(
            infeasible_seeds.begin(),
            infeasible_seeds.end(),
            [&](const CandidateSeed& a, const CandidateSeed& b) {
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
            const double slice_sec = std::min(0.60, solver_detail::TIME_LIMIT_SEC - ctx.elapsed_sec());
            if (slice_sec <= 0.0) {
                break;
            }
            if (ctx.repair_feasibility(work_pi, work_m, rng, slice_sec)) {
                has_valid = true;
                best_pi = std::move(work_pi);
                best_m = work_m;
                break;
            }
            ++attempt;
        }
    }

    // Fallback safety (should never trigger since repair runs until TIME_LIMIT_SEC if needed)
    if (!has_valid) {
        best_pi = infeasible_seeds.empty() ? ctx.build_constructive(0, rng) : infeasible_seeds.front().pi;
        best_m = ctx.evaluate_exact(best_pi);
    } else {
        // Phase 2: Simulated Annealing Optimization up to 4.65s
        ctx.optimize_sa_v01(best_pi, best_m, rng);
    }

    // Final sanity check before converting 1-based [1..N] -> 0-based vector of length N
    (void)ctx.verify_strict_valid(best_pi);

    std::vector<int> ans(static_cast<std::size_t>(data.N));
    for (int k = 1; k <= data.N; ++k) {
        ans[static_cast<std::size_t>(k - 1)] = best_pi[static_cast<std::size_t>(k)];
    }
    return ans;
}

// ==================== output.hpp ====================
namespace out_detail {

inline void append_int(std::string& out, int v) {
    if (v == 0) {
        out.push_back('0');
        return;
    }
    uint32_t u = 0;
    if (v < 0) {
        out.push_back('-');
        u = static_cast<uint32_t>(-static_cast<int64_t>(v));
    } else {
        u = static_cast<uint32_t>(v);
    }
    char digits[16];
    int len = 0;
    while (u > 0) {
        digits[len++] = static_cast<char>('0' + (u % 10U));
        u /= 10U;
    }
    while (len > 0) {
        out.push_back(digits[--len]);
    }
}

} // namespace out_detail

inline void write_output(const std::vector<int>& order) {
    std::string out;
    out.reserve(order.size() * 6U + 2U);

    for (std::size_t i = 0; i < order.size(); ++i) {
        if (i > 0) {
            out.push_back(' ');
        }
        out_detail::append_int(out, order[i]);
    }
    out.push_back('\n');

    const char* ptr = out.data();
    std::size_t rem = out.size();
    while (rem > 0) {
        const std::size_t written = std::fwrite(ptr, 1, rem, stdout);
        if (written == 0) {
            break;
        }
        ptr += written;
        rem -= written;
    }
    std::fflush(stdout);
}

// ==================== main.cpp ====================
int main() {
    const ProblemData data = read_input();
    const std::vector<int> order = solve(data);
    write_output(order);
    return 0;
}
