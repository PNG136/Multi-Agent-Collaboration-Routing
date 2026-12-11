// Standalone diagnostic probe for v04 Part 1:
// - Side effect (a): Hungarian BIG_old (1e9) vs BIG_new (max(100, 50*max_abs_w*N)) vs long double ref
// - Lever 1: Hungarian Cycle Patching vs 30 constructive seeds
// - Lever 2: Enhanced Domain Propagation (Rb[u] < L[v] feedback + Sub-interval Hall [a, b])
// Strictly read-only on src/ (includes ../../src/input.hpp only).

#include <algorithm>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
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

static ProblemData read_file_instance(const std::string& path) {
    std::ifstream in(path);
    ProblemData d;
    in >> d.N >> d.L0 >> d.B;
    int st = d.N + 1;
    d.Q.assign(st, 0.0);
    d.O.assign(st, 0);
    d.p_in.assign(st, 0);
    d.p_out.assign(st, 0);
    d.S.assign(st * st, 0.0);
    d.R.assign(st * st, 0.0);
    d.l.assign(st, 0);
    d.r.assign(st, 0);
    for (int i = 1; i <= d.N; ++i) in >> d.Q[i] >> d.O[i] >> d.p_in[i] >> d.p_out[i];
    for (int i = 1; i <= d.N; ++i)
        for (int j = 1; j <= d.N; ++j) in >> d.S[i * st + j];
    for (int i = 1; i <= d.N; ++i)
        for (int j = 1; j <= d.N; ++j) in >> d.R[i * st + j];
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

struct EvalRes {
    i64 cost = 0, G_int = 0, E_int = 0;
    double F = -1e100, pts = 0.0;
    int vint = 0, vdag = 0;
    bool feasible = false;
};

struct DiagCtx {
    const ProblemData& data;
    int N, stride;
    bool has_dag;
    double Q_sum = 0.0, U = 0.0, inv_B = 1.0;
    std::vector<u32> SR;
    std::vector<Vi> adj, desc_list, valid_out;
    Vi base_in_deg, topo, L, Rb;
    std::vector<Bs> anc, desc;
    std::vector<double> smith_ratio, smith_rank;
    i64 C_lb = 0;
    double rho_B = 0.0;

    explicit DiagCtx(const ProblemData& d)
        : data(d), N(d.N), stride(d.N + 1), has_dag(d.M > 0),
          SR((d.N + 1) * (d.N + 1), 0U),
          adj(d.N + 1), desc_list(d.N + 1), valid_out(d.N + 1),
          base_in_deg(d.N + 1, 0), L(d.N + 1, 1), Rb(d.N + 1, d.N),
          anc(d.N + 1), desc(d.N + 1), smith_ratio(d.N + 1, 0.0), smith_rank(d.N + 1, 0.0) {
        inv_B = 1.0 / static_cast<double>(data.B);
        for (int i = 1; i <= N; ++i) {
            Q_sum += data.Q[i];
            smith_ratio[i] = static_cast<double>(data.O[i]) / static_cast<double>(data.p_in[i]);
        }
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

    inline i64 get_S_int(int u, int v) const noexcept { return static_cast<i64>(SR[u * stride + v] >> 10U); }

    inline int pos_viol(int u, int p) const noexcept {
        return (p < L[u] ? L[u] - p : 0) + (p > Rb[u] ? p - Rb[u] : 0);
    }

    EvalRes eval_full(const Vi& pi) const {
        EvalRes r;
        Vi pos(N + 1, 0);
        i64 t = data.L0;
        for (int k = 1; k <= N; ++k) {
            int a = pi[k];
            pos[a] = k;
            r.vint += (k < data.l[a] ? data.l[a] - k : 0) + (k > data.r[a] ? k - data.r[a] : 0);
            r.cost += data.p_in[a] * t + data.p_out[a] * data.O[a];
            t += data.O[a];
        }
        for (const auto& e : data.edges) if (!(pos[e.first] < pos[e.second])) ++r.vdag;
        for (int k = 1; k < N; ++k) {
            u32 pk = SR[pi[k] * stride + pi[k + 1]];
            r.G_int += static_cast<i64>(pk >> 10U);
            r.E_int += static_cast<i64>(pk & 1023U);
        }
        double qg = Q_sum + static_cast<double>(r.G_int) * 1e-3;
        r.F = std::log(std::max(1e-12, qg)) - static_cast<double>(r.cost) * inv_B - static_cast<double>(r.E_int) * 2e-6;
        r.pts = (U > 0.0) ? (100.0 * (qg / U) * std::exp(-static_cast<double>(r.cost) * inv_B - static_cast<double>(r.E_int) * 2e-6)) : 100.0;
        r.feasible = (r.vint == 0 && r.vdag == 0 && r.cost <= data.B);
        return r;
    }

    // Standard v03_fix preprocessing
    void preprocess_v03() {
        Vi s_ord(N);
        std::iota(s_ord.begin(), s_ord.end(), 1);
        std::sort(s_ord.begin(), s_ord.end(), [&](int a, int b) {
            if (smith_ratio[a] != smith_ratio[b]) return smith_ratio[a] < smith_ratio[b];
            if (data.p_in[a] != data.p_in[b]) return data.p_in[a] > data.p_in[b];
            return a < b;
        });
        double inv_nm1 = (N > 1) ? (1.0 / (N - 1)) : 0.0;
        for (int i = 0; i < N; ++i) smith_rank[s_ord[i]] = i * inv_nm1;

        topo.clear();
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
        recompute_clb_and_valid();
    }

    void recompute_clb_and_valid() {
        for (int i = 1; i <= N; ++i) valid_out[i].clear();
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
                bool ibj = di.test(j) || (ri < lj);
                bool jbi = ai.test(j) || (rj < li);
                if (ibj) c_var += Oi * pinj;
                else if (jbi) c_var += Oj * pini;
                else c_var += std::min(Oi * pinj, Oj * pini);
                if (!jbi && std::max(li + 1, lj) <= std::min(ri + 1, rj) && (di & anc[j]).none())
                    valid_out[i].push_back(j);
                if (!ibj && std::max(lj + 1, li) <= std::min(rj + 1, ri) && (desc[j] & ai).none())
                    valid_out[j].push_back(i);
            }
        }
        C_lb = c_const + c_var;
        rho_B = static_cast<double>(C_lb) * inv_B;
    }

    // Enhanced Domain Propagation: feedback Rb[u] < L[v] into anc/desc + sub-interval Hall [a,b]
    struct PropStats {
        int sum_w_v03 = 0, sum_w_fb = 0, sum_w_all = 0;
        int pin_v03 = 0, pin_fb = 0, pin_all = 0;
        i64 clb_v03 = 0, clb_fb = 0, clb_all = 0;
        int arcs_v03 = 0, arcs_fb = 0, arcs_all = 0;
        int new_prec_pairs = 0, hall_sub_hits = 0, hall_holes = 0;
        double ms = 0.0;
    };

    PropStats test_enhanced_propagation() const {
        PropStats ps;
        auto t0 = std::chrono::steady_clock::now();
        for (int i = 1; i <= N; ++i) {
            ps.sum_w_v03 += (Rb[i] - L[i]);
            if (L[i] == Rb[i]) ++ps.pin_v03;
            ps.arcs_v03 += static_cast<int>(valid_out[i].size());
        }
        ps.clb_v03 = C_lb;

        auto run_enhanced = [&](bool use_sub_hall, int& out_sum_w, int& out_pin, i64& out_clb, int& out_arcs, int& new_prec, int& sh_hits, int& holes) {
            Vi cL = L, cR = Rb;
            std::vector<Bs> cAnc = anc, cDesc = desc;
            int base_prec = 0;
            for (int i = 1; i <= N; ++i) base_prec += static_cast<int>(cDesc[i].count());

            auto tighten_core = [&]() -> bool {
                bool any = false;
                // 1. Feed Rb[u] < L[v] into cAnc / cDesc
                for (int u = 1; u <= N; ++u) {
                    int ru = cR[u];
                    for (int v = 1; v <= N; ++v) {
                        if (u != v && ru < cL[v] && !cDesc[u].test(v)) {
                            cDesc[u].set(v);
                            cAnc[v].set(u);
                            any = true;
                        }
                    }
                }
                // 2. Transitive closure (fast bitset pass on topo-like order by L)
                if (any) {
                    Vi ord(N);
                    std::iota(ord.begin(), ord.end(), 1);
                    std::sort(ord.begin(), ord.end(), [&](int a, int b) {
                        if (cL[a] != cL[b]) return cL[a] < cL[b];
                        return cR[a] < cR[b];
                    });
                    // Do 2 sweeps to guarantee full closure even if L order has ties
                    for (int sw = 0; sw < 2; ++sw) {
                        for (int u : ord) {
                            for (int v = 1; v <= N; ++v) {
                                if (cDesc[u].test(v)) {
                                    Bs before = cAnc[v];
                                    cAnc[v] |= cAnc[u];
                                    if (cAnc[v] != before) any = true;
                                }
                            }
                        }
                        for (int idx = N - 1; idx >= 0; --idx) {
                            int u = ord[idx];
                            for (int v = 1; v <= N; ++v) {
                                if (cDesc[u].test(v)) {
                                    Bs before = cDesc[u];
                                    cDesc[u] |= cDesc[v];
                                    if (cDesc[u] != before) any = true;
                                }
                            }
                        }
                    }
                }
                // 3. Cardinality + longest path bounds from full cAnc / cDesc
                for (int i = 1; i <= N; ++i) {
                    int nl = static_cast<int>(cAnc[i].count()) + 1;
                    int nr = N - static_cast<int>(cDesc[i].count());
                    if (nl > cL[i]) { cL[i] = nl; any = true; }
                    if (nr < cR[i]) { cR[i] = nr; any = true; }
                }
                for (int u = 1; u <= N; ++u) {
                    for (int v = 1; v <= N; ++v) {
                        if (cDesc[u].test(v)) {
                            if (cL[u] + 1 > cL[v]) { cL[v] = cL[u] + 1; any = true; }
                            if (cR[v] - 1 < cR[u]) { cR[u] = cR[v] - 1; any = true; }
                        }
                    }
                }
                // 4. Prefix/Suffix Hall + optional Sub-interval Hall [a, b]
                if (!use_sub_hall) {
                    Vi cnt(N + 2, 0);
                    for (int i = 1; i <= N; ++i) ++cnt[std::clamp(cR[i], 1, N)];
                    for (int p = 1, cum = 0; p < N; ++p) {
                        cum += cnt[p];
                        if (cum == p) for (int y = 1; y <= N; ++y) if (cR[y] > p && cL[y] <= p) { cL[y] = p + 1; any = true; }
                    }
                    std::fill(cnt.begin(), cnt.end(), 0);
                    for (int i = 1; i <= N; ++i) ++cnt[std::clamp(cL[i], 1, N)];
                    for (int p = N, cum = 0; p > 1; --p) {
                        cum += cnt[p];
                        if (cum == N - p + 1) for (int y = 1; y <= N; ++y) if (cL[y] < p && cR[y] >= p) { cR[y] = p - 1; any = true; }
                    }
                } else {
                    // Sub-interval Hall: O(N^2) using 2D counting of intervals [L[i], R[i]]
                    // For each a = 1..N, count intervals with L[i] >= a, bucketed by R[i]
                    Vi rcnt(N + 2, 0);
                    for (int a = 1; a <= N; ++a) {
                        std::fill(rcnt.begin() + a, rcnt.begin() + N + 1, 0);
                        for (int i = 1; i <= N; ++i) if (cL[i] >= a) ++rcnt[cR[i]];
                        int cum = 0;
                        for (int b = a; b <= N; ++b) {
                            cum += rcnt[b];
                            if (cum == b - a + 1 && (a > 1 || b < N)) {
                                // Saturated interval [a, b]!
                                for (int y = 1; y <= N; ++y) {
                                    if (cL[y] >= a && cR[y] <= b) continue; // inside [a,b]
                                    if (cL[y] >= a && cL[y] <= b && cR[y] > b) {
                                        cL[y] = b + 1; any = true; ++sh_hits;
                                    } else if (cR[y] >= a && cR[y] <= b && cL[y] < a) {
                                        cR[y] = a - 1; any = true; ++sh_hits;
                                    } else if (cL[y] < a && cR[y] > b) {
                                        ++holes;
                                    }
                                }
                            }
                        }
                    }
                }
                return any;
            };

            for (int it = 0; it < 30; ++it) {
                if (!tighten_core()) break;
            }

            int final_prec = 0;
            out_sum_w = 0; out_pin = 0;
            for (int i = 1; i <= N; ++i) {
                out_sum_w += (cR[i] - cL[i]);
                if (cL[i] == cR[i]) ++out_pin;
                final_prec += static_cast<int>(cDesc[i].count());
            }
            new_prec = final_prec - base_prec;

            i64 sum_pin = 0, c_const = 0, c_var = 0;
            for (int i = 1; i <= N; ++i) { sum_pin += data.p_in[i]; c_const += data.p_out[i] * data.O[i]; }
            c_const += data.L0 * sum_pin;
            out_arcs = 0;
            for (int i = 1; i <= N; ++i) {
                int li = cL[i], ri = cR[i];
                i64 Oi = data.O[i], pini = data.p_in[i];
                for (int j = i + 1; j <= N; ++j) {
                    int lj = cL[j], rj = cR[j];
                    i64 Oj = data.O[j], pinj = data.p_in[j];
                    bool ibj = cDesc[i].test(j) || (ri < lj);
                    bool jbi = cAnc[i].test(j) || (rj < li);
                    if (ibj) c_var += Oi * pinj;
                    else if (jbi) c_var += Oj * pini;
                    else c_var += std::min(Oi * pinj, Oj * pini);
                    if (!jbi && std::max(li + 1, lj) <= std::min(ri + 1, rj) && (cDesc[i] & cAnc[j]).none()) ++out_arcs;
                    if (!ibj && std::max(lj + 1, li) <= std::min(rj + 1, ri) && (cDesc[j] & cAnc[i]).none()) ++out_arcs;
                }
            }
            out_clb = c_const + c_var;
        };

        int dummy_h = 0, dummy_holes = 0;
        run_enhanced(false, ps.sum_w_fb, ps.pin_fb, ps.clb_fb, ps.arcs_fb, ps.new_prec_pairs, dummy_h, dummy_holes);
        auto t1 = std::chrono::steady_clock::now();
        int np2 = 0;
        run_enhanced(true, ps.sum_w_all, ps.pin_all, ps.clb_all, ps.arcs_all, np2, ps.hall_sub_hits, ps.hall_holes);
        auto t2 = std::chrono::steady_clock::now();
        ps.new_prec_pairs = np2;
        ps.ms = std::chrono::duration<double, std::milli>(t2 - t1).count();
        (void)t0;
        return ps;
    }

    // Hungarian solver parameterized by BIG_mode: 0=old(1e9), 1=new(max(100, 50*max_abs_w*N))
    struct HungOut {
        std::vector<double> u_pot, v_pot;
        Vi row_to_col; // 0..N -> 0..N
        double max_abs_w = 0.0, big_used = 0.0;
        int forbidden_used = 0;
        double max_match_rc_err = 0.0;
        double max_pot = 0.0;
        std::vector<Vi> top12_rc_out, top12_rc_in;
        std::vector<Vi> top3_rc_out;
        std::vector<double> rc_mat; // N x N for valid arcs
        int subtours = 0;
        double ms = 0.0;
    };

    HungOut run_hungarian(double G_ref, int big_mode) const {
        auto t0 = std::chrono::steady_clock::now();
        HungOut out;
        double inv_qg = 1.0 / std::max(10.0, Q_sum + G_ref);
        double alpha_cost = alpha_cost_smooth();
        int sz = N + 1;
        const double INF = std::numeric_limits<double>::infinity();
        std::vector<double> C(sz * sz, INF);
        std::vector<uint8_t> valid_m(sz * sz, 0);
        double max_abs_w = 0.0;
        for (int u = 1; u <= N; ++u) {
            double* row = C.data() + (u - 1) * sz;
            for (int v : valid_out[u]) {
                double w = cand_arc_weight(u, v, inv_qg, alpha_cost);
                row[v - 1] = -w;
                valid_m[(u - 1) * sz + (v - 1)] = 1;
                double aw = std::abs(w);
                if (aw > max_abs_w) max_abs_w = aw;
            }
        }
        double BIG = (big_mode == 0)
            ? std::max(1e9, 100.0 * max_abs_w + 1e6)
            : std::max(100.0, 50.0 * max_abs_w * static_cast<double>(N));
        out.max_abs_w = max_abs_w;
        out.big_used = BIG;

        for (double& x : C) if (!std::isfinite(x)) x = BIG;
        bool any_start = false, any_end = false;
        for (int i = 1; i <= N; ++i) {
            if (Rb[i] == N) { C[(i - 1) * sz + N] = 0.0; valid_m[(i - 1) * sz + N] = 1; any_end = true; }
            if (L[i] == 1) { C[N * sz + (i - 1)] = 0.0; valid_m[N * sz + (i - 1)] = 1; any_start = true; }
        }
        if (!any_end) for (int i = 1; i <= N; ++i) { C[(i - 1) * sz + N] = 0.0; valid_m[(i - 1) * sz + N] = 1; }
        if (!any_start) for (int i = 1; i <= N; ++i) { C[N * sz + (i - 1)] = 0.0; valid_m[N * sz + (i - 1)] = 1; }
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

        out.row_to_col.assign(sz, -1);
        for (int j = 1; j <= sz; ++j) {
            int r = p_col[j] - 1, c = j - 1;
            if (r >= 0 && r < sz) {
                out.row_to_col[r] = c;
                if (!valid_m[r * sz + c]) ++out.forbidden_used;
                double rc = C[r * sz + c] - u_pot[r + 1] - v_pot[j];
                out.max_match_rc_err = std::max(out.max_match_rc_err, std::abs(rc));
            }
        }
        for (int i = 1; i <= sz; ++i) out.max_pot = std::max(out.max_pot, std::max(std::abs(u_pot[i]), std::abs(v_pot[i])));

        // Count subtours
        std::vector<uint8_t> vis(sz, 0);
        int cyc = 0;
        for (int i = 0; i < sz; ++i) {
            if (!vis[i]) {
                ++cyc;
                int cur = i;
                while (cur >= 0 && cur < sz && !vis[cur]) { vis[cur] = 1; cur = out.row_to_col[cur]; }
            }
        }
        out.subtours = std::max(0, cyc - 1);

        // Extract top-12 RC out/in
        out.top12_rc_out.assign(N + 1, {});
        out.top12_rc_in.assign(N + 1, {});
        out.top3_rc_out.assign(N + 1, {});
        out.rc_mat.assign((N + 1) * (N + 1), 0.0);
        std::vector<Vi> valid_in(N + 1);
        using Pdi = std::pair<double, int>;
        std::vector<Pdi> buf;
        for (int u = 1; u <= N; ++u) {
            buf.clear();
            for (int v : valid_out[u]) {
                double rc = C[(u - 1) * sz + (v - 1)] - u_pot[u] - v_pot[v];
                out.rc_mat[u * stride + v] = rc;
                buf.push_back({rc, v});
                valid_in[v].push_back(u);
            }
            std::sort(buf.begin(), buf.end());
            for (size_t k = 0; k < std::min<size_t>(12, buf.size()); ++k) out.top12_rc_out[u].push_back(buf[k].second);
            for (size_t k = 0; k < std::min<size_t>(3, buf.size()); ++k) out.top3_rc_out[u].push_back(buf[k].second);
        }
        for (int v = 1; v <= N; ++v) {
            buf.clear();
            for (int u : valid_in[v]) {
                double rc = C[(u - 1) * sz + (v - 1)] - u_pot[u] - v_pot[v];
                buf.push_back({rc, u});
            }
            std::sort(buf.begin(), buf.end());
            for (size_t k = 0; k < std::min<size_t>(12, buf.size()); ++k) out.top12_rc_in[v].push_back(buf[k].second);
        }
        out.u_pot = std::move(u_pot);
        out.v_pot = std::move(v_pot);
        out.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return out;
    }

    // Cycle Patching from Hungarian row_to_col (0..N, where N is dummy)
    // Variant A: Karp-Steele / minimum-loss patching into 1 path, then DAG-topo-order repair (if needed) + short interval/cost repair
    Vi build_cycle_patched_seed(const Vi& r2c, double G_ref, Xoshiro256SS& rng, int& out_subtours, int& out_dag_viols_raw, int& out_int_viols_raw) const {
        double inv_qg = 1.0 / std::max(10.0, Q_sum + G_ref);
        double ac = alpha_cost_smooth();
        int sz = N + 1; // dummy = N
        Vi nxt = r2c;

        // Decompose into cycles
        auto get_cycles = [&]() {
            std::vector<Vi> cycs;
            std::vector<uint8_t> vis(sz, 0);
            for (int i = 0; i < sz; ++i) {
                if (!vis[i]) {
                    Vi c;
                    int cur = i;
                    while (!vis[cur]) { vis[cur] = 1; c.push_back(cur); cur = nxt[cur]; }
                    cycs.push_back(std::move(c));
                }
            }
            return cycs;
        };

        auto cycs = get_cycles();
        out_subtours = static_cast<int>(cycs.size()) - 1;

        auto arc_w = [&](int u, int v) -> double {
            if (u == N) return (L[v + 1] == 1) ? 0.0 : -1e3;
            if (v == N) return (Rb[u + 1] == N) ? 0.0 : -1e3;
            int uu = u + 1, vv = v + 1;
            if (has_dag && anc[uu].test(vv)) return -1e6;
            return cand_arc_weight(uu, vv, inv_qg, ac);
        };

        // Patch iteratively: merge smallest subtour into main cycle (the one containing dummy N)
        while (cycs.size() > 1) {
            int main_idx = 0;
            for (int i = 0; i < (int)cycs.size(); ++i)
                for (int x : cycs[i]) if (x == N) main_idx = i;
            // Pick smallest non-main cycle
            int sub_idx = -1;
            for (int i = 0; i < (int)cycs.size(); ++i) {
                if (i == main_idx) continue;
                if (sub_idx == -1 || cycs[i].size() < cycs[sub_idx].size()) sub_idx = i;
            }
            double best_gain = -1e100;
            int best_u = cycs[main_idx][0], best_x = cycs[sub_idx][0];
            for (int u : cycs[main_idx]) {
                int v = nxt[u];
                double old_uv = arc_w(u, v);
                for (int x : cycs[sub_idx]) {
                    int y = nxt[x];
                    double g = arc_w(u, y) + arc_w(x, v) - old_uv - arc_w(x, y);
                    if (g > best_gain) { best_gain = g; best_u = u; best_x = x; }
                }
            }
            int bv = nxt[best_u], by = nxt[best_x];
            nxt[best_u] = by;
            nxt[best_x] = bv;
            cycs = get_cycles();
        }

        // Extract linear order starting from nxt[N]
        Vi raw_pi(N + 2, 0);
        int cur = nxt[N];
        for (int k = 1; k <= N; ++k) {
            raw_pi[k] = cur + 1;
            cur = nxt[cur];
        }

        // Measure raw violations
        EvalRes er = eval_full(raw_pi);
        out_dag_viols_raw = er.vdag;
        out_int_viols_raw = er.vint;

        // Step 2: DAG-legalization preserving patched order as much as possible (priority queue by raw_pos)
        Vi pi(N + 2, 0);
        if (er.vdag > 0) {
            Vi raw_pos(N + 1, 0);
            for (int k = 1; k <= N; ++k) raw_pos[raw_pi[k]] = k;
            Vi in_deg = base_in_deg, avail;
            for (int i = 1; i <= N; ++i) if (in_deg[i] == 0) avail.push_back(i);
            for (int k = 1; k <= N; ++k) {
                int best_idx = 0;
                for (int i = 1; i < (int)avail.size(); ++i) {
                    if (raw_pos[avail[i]] < raw_pos[avail[best_idx]]) best_idx = i;
                }
                int ch = avail[best_idx];
                avail[best_idx] = avail.back(); avail.pop_back();
                pi[k] = ch;
                for (int v : adj[ch]) if (--in_deg[v] == 0) avail.push_back(v);
            }
        } else {
            pi = raw_pi;
        }
        (void)rng;
        return pi;
    }

    // Exact copy of v03_fix repair_feasibility for fair comparison
    bool repair_feasibility(Vi& pi, Xoshiro256SS& rng, double max_sec) const {
        EvalRes m = eval_full(pi);
        int cur_vint = 0;
        for (int k = 1; k <= N; ++k) cur_vint += pos_viol(pi[k], k);
        if (cur_vint == 0 && m.cost <= data.B) return true;

        double cost_scale = std::max(1.0, static_cast<double>(data.B) * 0.002);
        auto calc_pen = [&](int vint, i64 c) -> double {
            return 2.5 * vint + (c > data.B ? (1.0 + static_cast<double>(c - data.B) / cost_scale) : 0.0);
        };
        Vi viol_pos;
        auto refresh_viol = [&]() {
            viol_pos.clear();
            for (int k = 1; k <= N; ++k) if (pos_viol(pi[k], k) > 0) viol_pos.push_back(k);
        };
        if (cur_vint > 0) refresh_viol();

        double cur_pen = calc_pen(cur_vint, m.cost), T = 1.5, inv_T = 1.0 / T;
        auto t0 = std::chrono::steady_clock::now();
        for (u64 step = 0; cur_vint > 0 || m.cost > data.B; ++step) {
            if ((step & 1023ULL) == 0ULL) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el >= max_sec) break;
                double prog = std::min(1.0, el / std::max(0.02, max_sec));
                T = 1.5 * std::pow(0.002 / 1.5, prog);
                inv_T = 1.0 / T;
            }
            u32 op = rng.next_u32(100);
            if (op < 35) {
                int k = rng.next_range(1, N - 1), u = pi[k], v = pi[k + 1];
                if (has_dag && desc[u].test(v)) continue;
                int dv = (pos_viol(v, k) + pos_viol(u, k + 1)) - (pos_viol(u, k) + pos_viol(v, k + 1));
                i64 dc = data.O[v] * data.p_in[u] - data.O[u] * data.p_in[v];
                double np = calc_pen(cur_vint + dv, m.cost + dc), diff = cur_pen - np;
                if (diff >= 0.0 || (diff > -12.0 * T && rng.next_double() < std::exp(diff * inv_T))) {
                    std::swap(pi[k], pi[k + 1]); cur_vint += dv; m.cost += dc; cur_pen = np;
                    if (dv != 0 && cur_vint > 0) refresh_viol();
                }
            } else if (op < 80) {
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
                    for (int t = a + 1; t <= b; ++t) {
                        int w = pi[t];
                        if (has_dag && desc[u].test(w)) { ok = false; break; }
                        dv += pos_viol(w, t - 1) - pos_viol(w, t); sO += data.O[w]; sP += data.p_in[w];
                    }
                } else {
                    for (int t = a - 1; t >= b; --t) {
                        int w = pi[t];
                        if (has_dag && anc[u].test(w)) { ok = false; break; }
                        dv += pos_viol(w, t + 1) - pos_viol(w, t); sO += data.O[w]; sP += data.p_in[w];
                    }
                }
                if (!ok) continue;
                i64 dc = (a < b) ? (sO * data.p_in[u] - data.O[u] * sP) : (data.O[u] * sP - sO * data.p_in[u]);
                double np = calc_pen(cur_vint + dv, m.cost + dc), diff = cur_pen - np;
                if (diff >= 0.0 || (diff > -12.0 * T && rng.next_double() < std::exp(diff * inv_T))) {
                    if (a < b) for (int t = a; t < b; ++t) pi[t] = pi[t + 1];
                    else for (int t = a; t > b; --t) pi[t] = pi[t - 1];
                    pi[b] = u; cur_vint += dv; m.cost += dc; cur_pen = np;
                    if (dv != 0 && cur_vint > 0) refresh_viol();
                }
            } else {
                int a = (cur_vint > 0 && !viol_pos.empty() && rng.next_u32(100) < 70)
                            ? viol_pos[rng.next_u32(static_cast<u32>(viol_pos.size()))]
                            : rng.next_range(1, N);
                int b = rng.next_range(1, N);
                if (a == b) continue;
                if (a > b) std::swap(a, b);
                int u = pi[a], v = pi[b];
                if (has_dag && desc[u].test(v)) continue;
                bool ok = true;
                i64 mO = 0, mP = 0;
                for (int t = a + 1; t < b; ++t) {
                    int w = pi[t];
                    if (has_dag && (desc[u].test(w) || anc[v].test(w))) { ok = false; break; }
                    mO += data.O[w]; mP += data.p_in[w];
                }
                if (!ok) continue;
                int dv = (pos_viol(v, a) + pos_viol(u, b)) - (pos_viol(u, a) + pos_viol(v, b));
                i64 dc = (data.O[v] - data.O[u]) * mP + mO * (data.p_in[u] - data.p_in[v]) +
                         (data.O[v] * data.p_in[u] - data.O[u] * data.p_in[v]);
                double np = calc_pen(cur_vint + dv, m.cost + dc), diff = cur_pen - np;
                if (diff >= 0.0 || (diff > -12.0 * T && rng.next_double() < std::exp(diff * inv_T))) {
                    std::swap(pi[a], pi[b]); cur_vint += dv; m.cost += dc; cur_pen = np;
                    if (dv != 0 && cur_vint > 0) refresh_viol();
                }
            }
        }
        return eval_full(pi).feasible;
    }

    // Exact copy of v03_fix 30 constructive seeds
    inline int compute_dcrit(int k, const Vi& rem_R) const noexcept {
        int cum = 0;
        for (int d = 1; d < k; ++d) cum += rem_R[d];
        for (int d = k; d <= N; ++d) {
            cum += rem_R[d];
            if (cum >= d - k + 1) return d;
        }
        return N;
    }

    Vi build_constructive_v03(int mode, Xoshiro256SS& rng) const {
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
                int best_rb_s = N + 1;
                double best_rho = 1e300;
                for (int v = 1; v <= N; ++v) {
                    if (!unp[v] || (has_any && Rb[v] > d_crit)) continue;
                    double rho = static_cast<double>(clos_O[v]) / static_cast<double>(clos_p[v]);
                    if (rho < best_rho - 1e-12 || (std::abs(rho - best_rho) <= 1e-12 && Rb[v] < best_rb_s)) {
                        best_rho = rho; best_rb_s = Rb[v]; v_star = v;
                    }
                }
            }
            int best_idx = -1;
            double bk1 = 1e300, bk2 = 1e300;
            for (size_t idx = 0; idx < avail.size(); ++idx) {
                int u = avail[idx];
                if ((has_any && Rb[u] > d_crit) || (has_ready && L[u] > k)) continue;
                double ep = (L[u] > k) ? (L[u] - k) * 1e6 : 0.0;
                u32 pk = (prev > 0) ? SR[prev * stride + u] : 0U;
                double ev = static_cast<double>(pk >> 10U) * (1e-3 * q_scale) - static_cast<double>(pk & 1023U) * 2e-6;
                double k1 = 0.0, k2 = 0.0;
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
                else {
                    double urg = 1.0 / std::max(1, Rb[u] - k + 1);
                    k1 = ep + w_sm * smith_rank[u] - w_g * (ev * inv_es) - w_u * urg + noise * rng.next_double();
                    k2 = Rb[u];
                }
                if (k1 < bk1 || (k1 == bk1 && k2 < bk2)) { bk1 = k1; bk2 = k2; best_idx = (int)idx; }
            }
            int ch = avail[best_idx];
            avail[best_idx] = avail.back(); avail.pop_back();
            pi[k] = ch; unp[ch] = 0; --rem_R[std::clamp(Rb[ch], 1, N)]; prev = ch;
            if (has_dag) {
                if (mode <= 1) {
                    i64 oc = data.O[ch], pc = data.p_in[ch];
                    for (int v : desc_list[ch]) { clos_O[v] -= oc; clos_p[v] -= pc; }
                }
                for (int v : adj[ch]) if (--in_deg[v] == 0) avail.push_back(v);
            }
        }
        return pi;
    }
};

int main(int argc, char** argv) {
    std::string test_dir = (argc > 1) ? argv[1] : "tests/generated";
    std::vector<std::string> files;
    for (const auto& entry : std::filesystem::directory_iterator(test_dir)) {
        if (entry.path().extension() == ".in") files.push_back(entry.path().string());
    }
    std::sort(files.begin(), files.end());

    std::printf("=== SIDE EFFECT (a): HUNGARIAN BIG_old (1e9) vs BIG_new (max(100, 50*max_w*N)) ===\n");
    std::printf("%-28s | %3s | %8s %8s | %9s %9s | %9s | %7s %7s | %5s %5s\n",
                "Test", "N", "BIG_old", "BIG_new", "errRC_old", "errRC_new", "max|dRC|", "drop12%", "drop3%", "forbN", "ms");
    double sum_drop12_all = 0, sum_drop12_400 = 0, sum_drop3_400 = 0;
    int cnt_all = 0, cnt_400 = 0, tot_forb_new = 0;
    double max_drc_400 = 0, max_err_old_400 = 0, max_err_new_400 = 0;

    // Store per-test data for Lever 1 and Lever 2 tables
    struct L1Row { std::string fn; int N; int subt; int raw_vdag; int raw_vint; bool cp_feas; double cp_pts; double best30_pts; int valid30; double best30_F; double cp_F; };
    struct L2Row { std::string fn; int N; int M; DiagCtx::PropStats ps; double B; };
    std::vector<L1Row> l1_rows;
    std::vector<L2Row> l2_rows;

    for (const auto& path : files) {
        std::string fn = std::filesystem::path(path).filename().string();
        ProblemData d = read_file_instance(path);
        DiagCtx ctx(d);
        ctx.preprocess_v03();

        double est_top_S = 0.0;
        for (int u = 1; u <= d.N; ++u) {
            i64 bs = 0;
            for (int v : ctx.valid_out[u]) bs = std::max(bs, ctx.get_S_int(u, v));
            est_top_S += bs * 1e-3;
        }
        double G_ref = std::max(1.0, 0.7 * est_top_S);

        auto h_old = ctx.run_hungarian(G_ref, 0);
        auto h_new = ctx.run_hungarian(G_ref, 1);
        tot_forb_new += h_new.forbidden_used;

        // Compare RC values and Top-12 / Top-3 RC sets
        double max_drc = 0.0;
        int tot12 = 0, drop12 = 0, tot3 = 0, drop3 = 0;
        for (int u = 1; u <= d.N; ++u) {
            for (int v : ctx.valid_out[u]) {
                double diff = std::abs(h_old.rc_mat[u * ctx.stride + v] - h_new.rc_mat[u * ctx.stride + v]);
                if (diff > max_drc) max_drc = diff;
            }
            tot12 += (int)h_new.top12_rc_out[u].size();
            for (int v : h_new.top12_rc_out[u]) {
                if (std::find(h_old.top12_rc_out[u].begin(), h_old.top12_rc_out[u].end(), v) == h_old.top12_rc_out[u].end())
                    ++drop12;
            }
            tot3 += (int)h_new.top3_rc_out[u].size();
            for (int v : h_new.top3_rc_out[u]) {
                if (std::find(h_old.top3_rc_out[u].begin(), h_old.top3_rc_out[u].end(), v) == h_old.top3_rc_out[u].end())
                    ++drop3;
            }
        }
        double d12_pct = tot12 > 0 ? 100.0 * drop12 / tot12 : 0.0;
        double d3_pct = tot3 > 0 ? 100.0 * drop3 / tot3 : 0.0;
        sum_drop12_all += d12_pct; ++cnt_all;
        if (d.N >= 400) {
            sum_drop12_400 += d12_pct; sum_drop3_400 += d3_pct; ++cnt_400;
            max_drc_400 = std::max(max_drc_400, max_drc);
            max_err_old_400 = std::max(max_err_old_400, h_old.max_match_rc_err);
            max_err_new_400 = std::max(max_err_new_400, h_new.max_match_rc_err);
        }

        std::printf("%-28s | %3d | %8.1e %8.1e | %9.2e %9.2e | %9.2e | %6.2f%% %6.2f%% | %5d %5.1f\n",
                    fn.c_str(), d.N, h_old.big_used, h_new.big_used,
                    h_old.max_match_rc_err, h_new.max_match_rc_err, max_drc,
                    d12_pct, d3_pct, h_new.forbidden_used, h_new.ms);

        // Lever 1: Cycle Patching vs 30 constructive seeds
        Xoshiro256SS rng(0x20262291CAFEBEEFULL);
        double best30_pts = 0.0, best30_F = -1e100;
        int valid30 = 0;
        for (int m = 0; m < 30; ++m) {
            Vi cand = ctx.build_constructive_v03(m, rng);
            EvalRes er = ctx.eval_full(cand);
            if (er.feasible) {
                ++valid30;
                if (er.F > best30_F) { best30_F = er.F; best30_pts = er.pts; }
            }
        }
        int subt = 0, r_vdag = 0, r_vint = 0;
        Vi cp = ctx.build_cycle_patched_seed(h_new.row_to_col, G_ref, rng, subt, r_vdag, r_vint);
        bool cp_ok = ctx.eval_full(cp).feasible;
        if (!cp_ok) cp_ok = ctx.repair_feasibility(cp, rng, 0.15);
        EvalRes cp_er = ctx.eval_full(cp);
        l1_rows.push_back({fn, d.N, subt, r_vdag, r_vint, cp_ok, cp_ok ? cp_er.pts : 0.0, best30_pts, valid30, best30_F, cp_ok ? cp_er.F : -1e100});

        // Lever 2: Enhanced Domain Propagation
        l2_rows.push_back({fn, d.N, d.M, ctx.test_enhanced_propagation(), static_cast<double>(d.B)});
    }

    std::printf("Summary (a): Avg drop12_all=%.2f%% | N>=400 (%d tests): Avg drop12=%.2f%%, Avg drop3=%.2f%%, max_errRC_old=%.2e, max_errRC_new=%.2e, max|dRC|=%.2e, forb_new=%d\n\n",
                sum_drop12_all / cnt_all, cnt_400, sum_drop12_400 / cnt_400, sum_drop3_400 / cnt_400,
                max_err_old_400, max_err_new_400, max_drc_400, tot_forb_new);

    std::printf("=== LEVER 1: HUNGARIAN CYCLE PATCHING vs BEST OF 30 CONSTRUCTIVE SEEDS ===\n");
    std::printf("%-28s | %3s | %4s | %4s %5s | %4s | %7s | %7s | %8s | %3s\n",
                "Test", "N", "Subt", "rDAG", "rInt", "CPok", "CP_Pts", "B30_Pts", "DeltaPts", "V30");
    double sum_cp = 0, sum_b30 = 0;
    int cp_feas_cnt = 0, cp_win_cnt = 0, sum_subt = 0;
    for (const auto& r : l1_rows) {
        sum_subt += r.subt;
        if (r.cp_feas) { ++cp_feas_cnt; sum_cp += r.cp_pts; sum_b30 += r.best30_pts; if (r.cp_pts > r.best30_pts) ++cp_win_cnt; }
        std::printf("%-28s | %3d | %4d | %4d %5d | %4s | %7.3f | %7.3f | %+8.3f | %3d\n",
                    r.fn.c_str(), r.N, r.subt, r.raw_vdag, r.raw_vint, r.cp_feas ? "YES" : "NO",
                    r.cp_pts, r.best30_pts, r.cp_feas ? (r.cp_pts - r.best30_pts) : -99.9, r.valid30);
    }
    std::printf("Summary L1: Avg subtours=%.2f | CP feasible=%d/25 | CP beats Best30=%d/%d | Avg delta (on feasible)=%+.3f pts\n\n",
                (double)sum_subt / 25.0, cp_feas_cnt, cp_win_cnt, cp_feas_cnt,
                cp_feas_cnt > 0 ? (sum_cp - sum_b30) / cp_feas_cnt : 0.0);

    std::printf("=== LEVER 2: ENHANCED DOMAIN PROPAGATION (Rb<L feedback + Sub-interval Hall [a,b]) ===\n");
    std::printf("%-28s | %3s %4s | %7s %7s | %5s %5s | %9s | %7s %7s | %6s | %5s\n",
                "Test", "N", "M", "W_cutFB", "W_cutAl", "Pin0", "PinA", "dCLB/B%", "ArcCutF", "ArcCutA", "SH_hit", "ms");
    double tot_w0 = 0, tot_wf = 0, tot_wa = 0, tot_a0 = 0, tot_af = 0, tot_aa = 0;
    int tot_p0 = 0, tot_pa = 0, cnt_clb_imp = 0;
    double sum_dclb_pct = 0;
    for (const auto& r : l2_rows) {
        const auto& p = r.ps;
        double wcf = p.sum_w_v03 > 0 ? 100.0 * (p.sum_w_v03 - p.sum_w_fb) / p.sum_w_v03 : 0.0;
        double wca = p.sum_w_v03 > 0 ? 100.0 * (p.sum_w_v03 - p.sum_w_all) / p.sum_w_v03 : 0.0;
        double acf = p.arcs_v03 > 0 ? 100.0 * (p.arcs_v03 - p.arcs_fb) / p.arcs_v03 : 0.0;
        double aca = p.arcs_v03 > 0 ? 100.0 * (p.arcs_v03 - p.arcs_all) / p.arcs_v03 : 0.0;
        double dclb = 100.0 * static_cast<double>(p.clb_all - p.clb_v03) / r.B;
        if (p.clb_all > p.clb_v03) ++cnt_clb_imp;
        sum_dclb_pct += dclb;
        tot_w0 += p.sum_w_v03; tot_wf += p.sum_w_fb; tot_wa += p.sum_w_all;
        tot_a0 += p.arcs_v03; tot_af += p.arcs_fb; tot_aa += p.arcs_all;
        tot_p0 += p.pin_v03; tot_pa += p.pin_all;
        std::printf("%-28s | %3d %4d | %6.2f%% %6.2f%% | %5d %5d | %+8.4f%% | %6.2f%% %6.2f%% | %6d | %5.1f\n",
                    r.fn.c_str(), r.N, r.M, wcf, wca, p.pin_v03, p.pin_all, dclb, acf, aca, p.hall_sub_hits, p.ms);
    }
    std::printf("Summary L2: Total W_cut(FB)=%.2f%%, W_cut(FB+SH)=%.2f%% | Pinned: %d -> %d | C_lb improved on %d/25 (avg %+.4f%% of B) | Arcs_cut(FB)=%.2f%%, Arcs_cut(FB+SH)=%.2f%%\n",
                100.0 * (tot_w0 - tot_wf) / tot_w0, 100.0 * (tot_w0 - tot_wa) / tot_w0,
                tot_p0, tot_pa, cnt_clb_imp, sum_dclb_pct / 25.0,
                100.0 * (tot_a0 - tot_af) / tot_a0, 100.0 * (tot_a0 - tot_aa) / tot_a0);
    return 0;
}
