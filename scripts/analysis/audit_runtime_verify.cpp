// Standalone read-only empirical verifier for v03 audit claims ([1.1], [1.2], [1.3], [2.6], [3.1]-[3.4]).
// Reads an instance file + v02 output permutation and measures actual gains & CPU microbenchmarks.
// Strictly read-only with respect to src/ and tests/.

#include <algorithm>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

static constexpr std::size_t MAX_BITS = 512;

struct Inst {
    int N = 0, M = 0;
    int64_t L0 = 0, B = 0;
    std::vector<double> Q;
    std::vector<int64_t> O, p_in, p_out;
    std::vector<double> S, R;
    std::vector<uint32_t> SR; // (S_int << 10) | R_int
    std::vector<std::pair<int, int>> edges;
    std::vector<int> l, r;
    int stride = 0;
    double Q_sum = 0.0, inv_B = 1.0;

    std::vector<std::vector<int>> adj;
    std::vector<int> topo;
    std::vector<std::bitset<MAX_BITS>> anc, desc;
    std::vector<int> L, Rb;
    std::vector<std::vector<int>> valid_out;
    double rho_B = 0.0;

    double get_S(int i, int j) const { return S[i * stride + j]; }
    double get_R(int i, int j) const { return R[i * stride + j]; }
};

bool load_inst(const std::string& path, Inst& d) {
    std::ifstream fin(path);
    if (!fin) return false;
    fin >> d.N >> d.L0 >> d.B;
    d.stride = d.N + 1;
    d.inv_B = 1.0 / static_cast<double>(d.B);
    d.Q.assign(d.stride, 0.0);
    d.O.assign(d.stride, 0);
    d.p_in.assign(d.stride, 0);
    d.p_out.assign(d.stride, 0);
    for (int i = 1; i <= d.N; ++i) {
        fin >> d.Q[i] >> d.O[i] >> d.p_in[i] >> d.p_out[i];
        d.Q_sum += d.Q[i];
    }
    d.S.assign(d.stride * d.stride, 0.0);
    d.R.assign(d.stride * d.stride, 0.0);
    d.SR.assign(d.stride * d.stride, 0U);
    for (int i = 1; i <= d.N; ++i)
        for (int j = 1; j <= d.N; ++j)
            fin >> d.S[i * d.stride + j];
    for (int i = 1; i <= d.N; ++i)
        for (int j = 1; j <= d.N; ++j)
            fin >> d.R[i * d.stride + j];
    for (int i = 1; i <= d.N; ++i)
        for (int j = 1; j <= d.N; ++j) {
            uint32_t si = static_cast<uint32_t>(std::llround(d.S[i * d.stride + j] * 1000.0));
            uint32_t ri = static_cast<uint32_t>(std::llround(d.R[i * d.stride + j] * 1000.0));
            d.SR[i * d.stride + j] = (si << 10U) | ri;
        }
    fin >> d.M;
    d.edges.resize(d.M);
    for (int k = 0; k < d.M; ++k) fin >> d.edges[k].first >> d.edges[k].second;
    d.l.assign(d.stride, 1);
    d.r.assign(d.stride, d.N);
    for (int i = 1; i <= d.N; ++i) fin >> d.l[i] >> d.r[i];

    // Preprocess identical to v02
    d.adj.assign(d.stride, {});
    std::vector<int> in_deg(d.stride, 0);
    for (auto& e : d.edges) {
        d.adj[e.first].push_back(e.second);
        in_deg[e.second]++;
    }
    for (int i = 1; i <= d.N; ++i) if (in_deg[i] == 0) d.topo.push_back(i);
    for (std::size_t h = 0; h < d.topo.size(); ++h) {
        int u = d.topo[h];
        for (int v : d.adj[u]) if (--in_deg[v] == 0) d.topo.push_back(v);
    }
    d.anc.assign(d.stride, {});
    d.desc.assign(d.stride, {});
    for (int u : d.topo)
        for (int v : d.adj[u]) { d.anc[v].set(u); d.anc[v] |= d.anc[u]; }
    for (int i = d.N - 1; i >= 0; --i) {
        int u = d.topo[i];
        for (int v : d.adj[u]) { d.desc[u].set(v); d.desc[u] |= d.desc[v]; }
    }
    d.L = d.l;
    d.Rb = d.r;
    for (int i = 1; i <= d.N; ++i) {
        d.L[i] = std::max(d.L[i], static_cast<int>(d.anc[i].count()) + 1);
        d.Rb[i] = std::min(d.Rb[i], d.N - static_cast<int>(d.desc[i].count()));
    }
    std::vector<int> cnt(d.N + 2, 0);
    bool changed = true;
    while (changed) {
        changed = false;
        for (int u : d.topo)
            for (int v : d.adj[u])
                if (d.L[u] + 1 > d.L[v]) { d.L[v] = d.L[u] + 1; changed = true; }
        for (int i = d.N - 1; i >= 0; --i) {
            int u = d.topo[i], ru = d.Rb[u];
            for (int v : d.adj[u]) ru = std::min(ru, d.Rb[v] - 1);
            if (ru < d.Rb[u]) { d.Rb[u] = ru; changed = true; }
        }
        std::fill(cnt.begin(), cnt.end(), 0);
        for (int i = 1; i <= d.N; ++i) cnt[std::clamp(d.Rb[i], 1, d.N)]++;
        int cum = 0;
        for (int p = 1; p < d.N; ++p) {
            cum += cnt[p];
            if (cum == p)
                for (int y = 1; y <= d.N; ++y)
                    if (d.Rb[y] > p && d.L[y] <= p) { d.L[y] = p + 1; changed = true; }
        }
        std::fill(cnt.begin(), cnt.end(), 0);
        for (int i = 1; i <= d.N; ++i) cnt[std::clamp(d.L[i], 1, d.N)]++;
        cum = 0;
        for (int p = d.N; p > 1; --p) {
            cum += cnt[p];
            if (cum == d.N - p + 1)
                for (int y = 1; y <= d.N; ++y)
                    if (d.L[y] < p && d.Rb[y] >= p) { d.Rb[y] = p - 1; changed = true; }
        }
    }
    int64_t sum_pin = 0, c_const = 0, c_var = 0;
    for (int i = 1; i <= d.N; ++i) { sum_pin += d.p_in[i]; c_const += d.p_out[i] * d.O[i]; }
    c_const += d.L0 * sum_pin;
    d.valid_out.assign(d.stride, {});
    for (int i = 1; i <= d.N; ++i) {
        for (int j = i + 1; j <= d.N; ++j) {
            bool ibj = d.desc[i].test(j) || d.Rb[i] < d.L[j];
            bool jbi = d.anc[i].test(j) || d.Rb[j] < d.L[i];
            if (ibj) c_var += d.O[i] * d.p_in[j];
            else if (jbi) c_var += d.O[j] * d.p_in[i];
            else c_var += std::min(d.O[i] * d.p_in[j], d.O[j] * d.p_in[i]);
            if (!jbi && std::max(d.L[i] + 1, d.L[j]) <= std::min(d.Rb[i] + 1, d.Rb[j]) && (d.desc[i] & d.anc[j]).none())
                d.valid_out[i].push_back(j);
            if (!ibj && std::max(d.L[j] + 1, d.L[i]) <= std::min(d.Rb[j] + 1, d.Rb[i]) && (d.desc[j] & d.anc[i]).none())
                d.valid_out[j].push_back(i);
        }
    }
    d.rho_B = static_cast<double>(c_const + c_var) * d.inv_B;
    return true;
}

struct Metrics { int64_t cost = 0; double G = 0, E = 0, F = 0, pts = 0; };

Metrics eval_pi(const Inst& d, const std::vector<int>& pi) {
    Metrics m;
    int64_t t = d.L0;
    for (int k = 1; k <= d.N; ++k) {
        int a = pi[k];
        m.cost += d.p_in[a] * t + d.p_out[a] * d.O[a];
        t += d.O[a];
    }
    for (int k = 1; k < d.N; ++k) {
        m.G += d.get_S(pi[k], pi[k + 1]);
        m.E += d.get_R(pi[k], pi[k + 1]);
    }
    double U = d.Q_sum + 100.0 * (d.N - 1);
    double qual = (U > 0.0) ? ((d.Q_sum + m.G) / U) : 1.0;
    m.F = std::log(std::max(1e-12, d.Q_sum + m.G)) - static_cast<double>(m.cost) * d.inv_B - 0.002 * m.E;
    m.pts = 100.0 * qual * std::exp(-static_cast<double>(m.cost) * d.inv_B) * std::exp(-0.002 * m.E);
    return m;
}

bool check_valid(const Inst& d, const std::vector<int>& pi) {
    std::vector<int> pos(d.N + 1, 0);
    for (int k = 1; k <= d.N; ++k) {
        int u = pi[k];
        if (u < 1 || u > d.N || pos[u] || k < d.l[u] || k > d.r[u]) return false;
        pos[u] = k;
    }
    for (auto& e : d.edges) if (!(pos[e.first] < pos[e.second])) return false;
    return eval_pi(d, pi).cost <= d.B;
}

// ==================== [1.1] Sliding-Window Exact Bitmask DP ====================
void test_window_dp(const Inst& d, std::vector<int> pi, int K) {
    auto t0 = std::chrono::steady_clock::now();
    Metrics base = eval_pi(d, pi);
    Metrics cur = base;
    int improved_windows = 0;
    int total_windows = 0;

    std::vector<int64_t> pref_T(d.N + 2, 0);
    auto rebuild_pref = [&]() {
        int64_t t = d.L0;
        for (int k = 1; k <= d.N; ++k) { pref_T[k] = t; t += d.O[pi[k]]; }
    };
    rebuild_pref();

    const int full_mask = (1 << K) - 1;
    std::vector<double> dp((1 << K) * K, -1e100);
    std::vector<int8_t> par((1 << K) * K, -1);
    std::vector<int64_t> mask_O(1 << K, 0);
    std::vector<int> popcnt(1 << K, 0);
    for (int m = 1; m <= full_mask; ++m) popcnt[m] = popcnt[m >> 1] + (m & 1);

    int step = std::max(1, K / 3);
    for (int pass = 0; pass < 2; ++pass) {
        bool any_pass = false;
        for (int p = 1; p + K - 1 <= d.N; p += step) {
            ++total_windows;
            int nodes[12];
            int anc_mask[12] = {0};
            for (int i = 0; i < K; ++i) nodes[i] = pi[p + i];
            for (int i = 0; i < K; ++i)
                for (int j = 0; j < K; ++j)
                    if (i != j && d.anc[nodes[i]].test(nodes[j])) anc_mask[i] |= (1 << j);

            int64_t Tp = pref_T[p];
            int prev_nd = pi[p - 1];
            int next_nd = pi[p + K];
            double inv_qg = 1.0 / std::max(10.0, d.Q_sum + cur.G);

            // Compute current window cost
            int64_t cur_win_cost = 0, tt = Tp;
            for (int i = 0; i < K; ++i) {
                int u = nodes[i];
                cur_win_cost += d.p_in[u] * tt + d.p_out[u] * d.O[u];
                tt += d.O[u];
            }
            int64_t max_win_cost = cur_win_cost + (d.B - cur.cost);

            mask_O[0] = Tp;
            for (int m = 1; m <= full_mask; ++m) {
                int b = __builtin_ctz(m);
                mask_O[m] = mask_O[m ^ (1 << b)] + d.O[nodes[b]];
            }

            // Try up to 3 Lagrangian multipliers if over budget
            double mults[3] = {1.0, 4.0, 25.0};
            for (int mi = 0; mi < 3; ++mi) {
                double lam = mults[mi] * d.inv_B;
                std::fill(dp.begin(), dp.end(), -1e100);
                // Init position p (popcnt == 0)
                for (int i = 0; i < K; ++i) {
                    if (anc_mask[i] == 0 && d.L[nodes[i]] <= p && p <= d.Rb[nodes[i]]) {
                        int u = nodes[i];
                        double e_val = (prev_nd > 0) ? (d.get_S(prev_nd, u) * inv_qg - 0.002 * d.get_R(prev_nd, u)) : 0.0;
                        double c_val = static_cast<double>(d.p_in[u] * Tp + d.p_out[u] * d.O[u]) * lam;
                        dp[(1 << i) * K + i] = e_val - c_val;
                        par[(1 << i) * K + i] = -1;
                    }
                }
                for (int m = 1; m < full_mask; ++m) {
                    int pos_next = p + popcnt[m];
                    int64_t T_now = mask_O[m];
                    // Check if any state in m is reachable
                    bool has_any = false;
                    int base_m = m * K;
                    for (int last = 0; last < K; ++last) {
                        if (dp[base_m + last] > -1e90) { has_any = true; break; }
                    }
                    if (!has_any) continue;
                    int rem = full_mask ^ m;
                    while (rem) {
                        int nxt = __builtin_ctz(rem);
                        rem ^= (1 << nxt);
                        if ((anc_mask[nxt] & m) != anc_mask[nxt]) continue;
                        int u = nodes[nxt];
                        if (pos_next < d.L[u] || pos_next > d.Rb[u]) continue;
                        int nm = m | (1 << nxt);
                        double c_val = static_cast<double>(d.p_in[u] * T_now + d.p_out[u] * d.O[u]) * lam;
                        double best_v = -1e100;
                        int8_t best_last = -1;
                        int mm = m;
                        while (mm) {
                            int last = __builtin_ctz(mm);
                            mm ^= (1 << last);
                            double prev_v = dp[base_m + last];
                            if (prev_v <= -1e90) continue;
                            int lu = nodes[last];
                            double v = prev_v + d.get_S(lu, u) * inv_qg - 0.002 * d.get_R(lu, u) - c_val;
                            if (v > best_v) { best_v = v; best_last = static_cast<int8_t>(last); }
                        }
                        if (best_last >= 0 && best_v > dp[nm * K + nxt]) {
                            dp[nm * K + nxt] = best_v;
                            par[nm * K + nxt] = best_last;
                        }
                    }
                }
                // Pick best end
                double best_end = -1e100;
                int best_last = -1;
                for (int last = 0; last < K; ++last) {
                    double v = dp[full_mask * K + last];
                    if (v <= -1e90) continue;
                    if (next_nd > 0) v += d.get_S(nodes[last], next_nd) * inv_qg - 0.002 * d.get_R(nodes[last], next_nd);
                    if (v > best_end) { best_end = v; best_last = last; }
                }
                if (best_last < 0) break;
                int ord[12];
                int cm = full_mask, cl = best_last;
                for (int i = K - 1; i >= 0; --i) {
                    ord[i] = nodes[cl];
                    int pl = par[cm * K + cl];
                    cm ^= (1 << cl);
                    cl = pl;
                }
                // Evaluate exact new cost & exact F
                int64_t new_win_cost = 0, t2 = Tp;
                for (int i = 0; i < K; ++i) {
                    new_win_cost += d.p_in[ord[i]] * t2 + d.p_out[ord[i]] * d.O[ord[i]];
                    t2 += d.O[ord[i]];
                }
                if (new_win_cost <= max_win_cost) {
                    std::vector<int> cand_pi = pi;
                    for (int i = 0; i < K; ++i) cand_pi[p + i] = ord[i];
                    Metrics nm = eval_pi(d, cand_pi);
                    if (nm.cost <= d.B && nm.F > cur.F + 1e-12) {
                        pi = std::move(cand_pi);
                        cur = nm;
                        rebuild_pref();
                        ++improved_windows;
                        any_pass = true;
                    }
                    break;
                }
            }
        }
        if (!any_pass) break;
    }
    double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    bool ok = check_valid(d, pi);
    std::printf("  [1.1] WindowDP K=%2d: dPts=%+.5f (%.4f->%.4f) | imp=%d/%d wins | time=%.1fms | valid=%d\n",
                K, cur.pts - base.pts, base.pts, cur.pts, improved_windows, total_windows, ms, ok ? 1 : 0);
}

// ==================== [1.2] Hungarian O(N^3) + Reduced-Cost Candidate Recall ====================
void test_hungarian(const Inst& d, const std::vector<int>& pi) {
    auto t0 = std::chrono::steady_clock::now();
    int N = d.N;
    Metrics m = eval_pi(d, pi);
    double inv_qg = 1.0 / std::max(10.0, d.Q_sum + m.G);
    double alpha_cost = (d.rho_B > 0.85) ? 1.5 : ((d.rho_B > 0.55) ? 0.8 : 0.3);

    // Build cost matrix C(i, j) to MINIMIZE = -w(i, j); invalid arcs get BIG penalty
    const double BIG = 1e6;
    std::vector<double> C((N + 1) * (N + 1), BIG);
    std::vector<uint8_t> is_val((N + 1) * (N + 1), 0);
    for (int u = 1; u <= N; ++u) {
        for (int v : d.valid_out[u]) {
            double w = d.get_S(u, v) * inv_qg - 0.002 * d.get_R(u, v);
            if (!d.desc[u].test(v) && d.Rb[u] >= d.L[v]) {
                int64_t dc = d.O[u] * d.p_in[v] - d.O[v] * d.p_in[u];
                if (dc > 0) w -= alpha_cost * static_cast<double>(dc) * d.inv_B;
            }
            C[u * (N + 1) + v] = -w;
            is_val[u * (N + 1) + v] = 1;
        }
    }
    // Add dummy zero-cost wrap-around for last->first (or allow 1 dummy slack row/col)
    // Standard Jonker-Volgenant / Hungarian on (N+1)x(N+1) with sentinel node 0 (cost 0 to/from all)
    int sz = N + 1; // 1-indexed 1..N+1 where N+1 is dummy start/end
    std::vector<double> u_pot(sz + 1, 0.0), v_pot(sz + 1, 0.0);
    std::vector<int> p_col(sz + 1, 0), way(sz + 1, 0);
    for (int i = 1; i <= sz; ++i) {
        p_col[0] = i;
        int j0 = 0;
        std::vector<double> minv(sz + 1, 1e100);
        std::vector<uint8_t> used(sz + 1, 0);
        do {
            used[j0] = 1;
            int i0 = p_col[j0], j1 = 0;
            double delta = 1e100;
            for (int j = 1; j <= sz; ++j) {
                if (used[j]) continue;
                double cij = (i0 == sz || j == sz) ? ((i0 == j) ? BIG : 0.0) : C[i0 * (N + 1) + j];
                double cur = cij - u_pot[i0] - v_pot[j];
                if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
                if (minv[j] < delta) { delta = minv[j]; j1 = j; }
            }
            for (int j = 0; j <= sz; ++j) {
                if (used[j]) { u_pot[p_col[j]] += delta; v_pot[j] -= delta; }
                else minv[j] -= delta;
            }
            j0 = j1;
        } while (p_col[j0] != 0);
        do {
            int j1 = way[j0];
            p_col[j0] = p_col[j1];
            j0 = j1;
        } while (j0 != 0);
    }
    double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

    // Count cycles & invalid arcs in Hungarian matching
    std::vector<int> nxt(sz + 1, 0);
    for (int j = 1; j <= sz; ++j) nxt[p_col[j]] = j;
    std::vector<uint8_t> vis(sz + 1, 0);
    int cycles = 0, big_arcs = 0;
    for (int i = 1; i <= sz; ++i) {
        if (i != sz && nxt[i] != sz && !is_val[i * (N + 1) + nxt[i]]) ++big_arcs;
        if (!vis[i]) {
            ++cycles;
            int x = i;
            while (!vis[x]) { vis[x] = 1; x = nxt[x]; }
        }
    }

    // Compare Top-24 recall on v02's actual converged edges: Raw weight vs Reduced Cost
    int hit_raw = 0, hit_rc = 0, hit_union = 0;
    for (int k = 1; k < N; ++k) {
        int a = pi[k], b = pi[k + 1];
        std::vector<std::pair<double, int>> raw_v, rc_v;
        for (int v : d.valid_out[a]) {
            double cij = C[a * (N + 1) + v];
            raw_v.push_back({cij, v});
            rc_v.push_back({cij - u_pot[a] - v_pot[v], v});
        }
        std::sort(raw_v.begin(), raw_v.end());
        std::sort(rc_v.begin(), rc_v.end());
        bool in_raw = false, in_rc = false;
        for (int i = 0; i < std::min<int>(24, raw_v.size()); ++i) if (raw_v[i].second == b) in_raw = true;
        for (int i = 0; i < std::min<int>(24, rc_v.size()); ++i) if (rc_v[i].second == b) in_rc = true;
        if (in_raw) ++hit_raw;
        if (in_rc) ++hit_rc;
        if (in_raw || in_rc) ++hit_union;
    }
    std::printf("  [1.2] Hungarian O(N^3): time=%.1fms | cycles=%d (big=%d) | Top24 recall on v02 tour: raw=%.1f%%, rc=%.1f%%, union=%.1f%%\n",
                ms, cycles, big_arcs,
                100.0 * hit_raw / (N - 1), 100.0 * hit_rc / (N - 1), 100.0 * hit_union / (N - 1));
}

// ==================== [1.3] Weak-Edge Chain Shift & 2-Opt + [2.6] cand_in Polish ====================
void test_chain_2opt_candin(const Inst& d, const std::vector<int>& pi_orig) {
    int N = d.N;
    Metrics base = eval_pi(d, pi_orig);

    // Measure chain lengths (S >= 60) in v02 output
    int cur_run = 1, max_run = 1, runs_ge5 = 0, runs_ge10 = 0;
    double sum_len_ge5 = 0;
    for (int k = 1; k < N; ++k) {
        if (d.get_S(pi_orig[k], pi_orig[k + 1]) >= 60.0) {
            ++cur_run;
        } else {
            if (cur_run > max_run) max_run = cur_run;
            if (cur_run >= 5) { ++runs_ge5; sum_len_ge5 += cur_run; }
            if (cur_run >= 10) ++runs_ge10;
            cur_run = 1;
        }
    }
    if (cur_run > max_run) max_run = cur_run;
    if (cur_run >= 5) { ++runs_ge5; sum_len_ge5 += cur_run; }
    if (cur_run >= 10) ++runs_ge10;

    // Test Weak-Edge Chain Shift (cut at edges with S < 50, shift blocks L=6..25)
    std::vector<int> pi = pi_orig;
    Metrics cur = base;
    int chain_imp = 0;
    // Identify weak edge positions
    std::vector<int> cuts;
    cuts.push_back(1);
    for (int k = 1; k < N; ++k) if (d.get_S(pi[k], pi[k + 1]) < 50.0) cuts.push_back(k + 1);
    cuts.push_back(N + 1);

    for (std::size_t ci = 0; ci + 1 < cuts.size(); ++ci) {
        int a = cuts[ci];
        int L_blk = cuts[ci + 1] - a;
        if (L_blk < 6 || L_blk > 25) continue;
        // Try shifting block [a, a+L_blk-1] to any valid position b
        int lo = 1, hi = N - L_blk + 1;
        std::bitset<MAX_BITS> D_B, A_B;
        int64_t O_B = 0, P_B = 0;
        for (int i = 0; i < L_blk; ++i) {
            int w = pi[a + i];
            lo = std::max(lo, d.L[w] - i);
            hi = std::min(hi, d.Rb[w] - i);
            D_B |= d.desc[w];
            A_B |= d.anc[w];
            O_B += d.O[w];
            P_B += d.p_in[w];
        }
        int best_b = -1;
        double best_F = cur.F + 1e-12;
        // Scan right
        int64_t O_M = 0, P_M = 0;
        for (int b = a + 1; b <= hi; ++b) {
            int w = pi[b + L_blk - 1];
            if (b - 1 < d.L[w] || D_B.test(w)) break;
            O_M += d.O[w]; P_M += d.p_in[w];
            int64_t dc = O_M * P_B - O_B * P_M;
            if (cur.cost + dc > d.B) continue;
            int pa = pi[a - 1], na = pi[a + L_blk], u1 = pi[a], uL = pi[a + L_blk - 1];
            int xb = pi[b + L_blk - 1], nb = pi[b + L_blk];
            double dG = (d.get_S(pa, na) + d.get_S(xb, u1) + d.get_S(uL, nb)) -
                        (d.get_S(pa, u1) + d.get_S(uL, na) + d.get_S(xb, nb));
            double dE = (d.get_R(pa, na) + d.get_R(xb, u1) + d.get_R(uL, nb)) -
                        (d.get_R(pa, u1) + d.get_R(uL, na) + d.get_R(xb, nb));
            double nF = std::log(std::max(1e-12, d.Q_sum + cur.G + dG)) - static_cast<double>(cur.cost + dc) * d.inv_B - 0.002 * (cur.E + dE);
            if (nF > best_F) { best_F = nF; best_b = b; }
        }
        // Scan left
        O_M = 0; P_M = 0;
        for (int b = a - 1; b >= lo; --b) {
            int w = pi[b];
            if (b + L_blk > d.Rb[w] || A_B.test(w)) break;
            O_M += d.O[w]; P_M += d.p_in[w];
            int64_t dc = O_B * P_M - O_M * P_B;
            if (cur.cost + dc > d.B) continue;
            int pb = pi[b - 1], xb = pi[b], pa = pi[a - 1], na = pi[a + L_blk], u1 = pi[a], uL = pi[a + L_blk - 1];
            double dG = (d.get_S(pb, u1) + d.get_S(uL, xb) + d.get_S(pa, na)) -
                        (d.get_S(pb, xb) + d.get_S(pa, u1) + d.get_S(uL, na));
            double dE = (d.get_R(pb, u1) + d.get_R(uL, xb) + d.get_R(pa, na)) -
                        (d.get_R(pb, xb) + d.get_R(pa, u1) + d.get_R(uL, na));
            double nF = std::log(std::max(1e-12, d.Q_sum + cur.G + dG)) - static_cast<double>(cur.cost + dc) * d.inv_B - 0.002 * (cur.E + dE);
            if (nF > best_F) { best_F = nF; best_b = b; }
        }
        if (best_b != -1) {
            std::vector<int> blk(pi.begin() + a, pi.begin() + a + L_blk);
            if (best_b > a) {
                for (int t = a + L_blk; t <= best_b + L_blk - 1; ++t) pi[t - L_blk] = pi[t];
            } else {
                for (int t = a - 1; t >= best_b; --t) pi[t + L_blk] = pi[t];
            }
            for (int i = 0; i < L_blk; ++i) pi[best_b + i] = blk[i];
            cur = eval_pi(d, pi);
            ++chain_imp;
            break; // Single-pass conservative check after structure change
        }
    }

    // Test 2-Opt Segment Reversal (L = 3..12) on pi_orig
    std::vector<int> pi2 = pi_orig;
    Metrics cur2 = base;
    int twoopt_imp = 0;
    for (int a = 1; a <= N - 2; ++a) {
        int max_b = std::min(N, a + 11);
        for (int b = a + 2; b <= max_b; ++b) {
            bool ok = true;
            for (int i = a; i <= b && ok; ++i) {
                int np = a + b - i;
                int u = pi2[i];
                if (np < d.L[u] || np > d.Rb[u]) ok = false;
                for (int j = i + 1; j <= b && ok; ++j)
                    if (d.desc[u].test(pi2[j])) ok = false;
            }
            if (!ok) continue;
            std::reverse(pi2.begin() + a, pi2.begin() + b + 1);
            Metrics nm = eval_pi(d, pi2);
            if (nm.cost <= d.B && nm.F > cur2.F + 1e-12) {
                cur2 = nm;
                ++twoopt_imp;
            } else {
                std::reverse(pi2.begin() + a, pi2.begin() + b + 1);
            }
        }
    }

    std::printf("  [1.3] Chains(S>=60): max_len=%d, cnt(>=5)=%d, cnt(>=10)=%d | ChainShift_imp=%d (dPts=%+.5f) | 2-Opt(L=3..12)_imp=%d (dPts=%+.5f)\n",
                max_run, runs_ge5, runs_ge10, chain_imp, cur.pts - base.pts, twoopt_imp, cur2.pts - base.pts);
}

// ==================== [3.1]-[3.4] CPU Microbenchmarks ====================
void run_microbench(const Inst& d) {
    struct Rng {
        uint64_t s[4] = {1, 2, 3, 4};
        static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
        inline uint64_t next64() {
            uint64_t res = rotl(s[1] * 5ULL, 7) * 9ULL;
            uint64_t t = s[1] << 17U;
            s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
            return res;
        }
        inline uint32_t mod_u32(uint32_t b) { return static_cast<uint32_t>(next64() % static_cast<uint64_t>(b)); }
        inline uint32_t lemire_u32(uint32_t b) { return static_cast<uint32_t>((static_cast<uint64_t>(static_cast<uint32_t>(next64())) * b) >> 32U); }
    } rng;

    constexpr int ITERS = 20000000;
    volatile uint64_t sink = 0;

    // [3.1] RNG mod vs Lemire
    auto t0 = std::chrono::steady_clock::now();
    uint64_t acc = 0;
    for (int i = 0; i < ITERS; ++i) acc += rng.mod_u32(static_cast<uint32_t>(d.N));
    double t_mod = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    sink ^= acc;

    t0 = std::chrono::steady_clock::now();
    acc = 0;
    for (int i = 0; i < ITERS; ++i) acc += rng.lemire_u32(static_cast<uint32_t>(d.N));
    double t_lem = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    sink ^= acc;

    // [3.2] 2x double S,R (4MB) vs 1x uint32_t SR_packed (1MB) — 6 lookups per iter
    const double* Sp = d.S.data();
    const double* Rp = d.R.data();
    const uint32_t* SRp = d.SR.data();
    int N = d.N, st = d.stride;
    t0 = std::chrono::steady_clock::now();
    double dacc = 0.0;
    for (int i = 0; i < ITERS / 2; ++i) {
        int a = static_cast<int>(rng.lemire_u32(N)) + 1;
        int b = static_cast<int>(rng.lemire_u32(N)) + 1;
        int c = static_cast<int>(rng.lemire_u32(N)) + 1;
        int i1 = a * st + b, i2 = b * st + c, i3 = c * st + a;
        dacc += (Sp[i1] + Sp[i2] - Sp[i3]) + (Rp[i1] + Rp[i2] - Rp[i3]);
    }
    double t_dbl_sr = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    sink ^= static_cast<uint64_t>(dacc);

    t0 = std::chrono::steady_clock::now();
    int64_t iacc = 0;
    for (int i = 0; i < ITERS / 2; ++i) {
        int a = static_cast<int>(rng.lemire_u32(N)) + 1;
        int b = static_cast<int>(rng.lemire_u32(N)) + 1;
        int c = static_cast<int>(rng.lemire_u32(N)) + 1;
        uint32_t v1 = SRp[a * st + b], v2 = SRp[b * st + c], v3 = SRp[c * st + a];
        int32_t dS = static_cast<int32_t>(v1 >> 10) + static_cast<int32_t>(v2 >> 10) - static_cast<int32_t>(v3 >> 10);
        int32_t dR = static_cast<int32_t>(v1 & 1023U) + static_cast<int32_t>(v2 & 1023U) - static_cast<int32_t>(v3 & 1023U);
        iacc += dS + dR;
    }
    double t_u32_sr = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    sink ^= static_cast<uint64_t>(iacc);

    // [3.3] Always std::log + /T vs early upper-bound filter ln(1+y)<=y + inv_T (90% reject rate at mid/low T)
    double cur_qg = 35000.0, inv_qg = 1.0 / cur_qg, cur_log = std::log(cur_qg);
    double T = 0.0005, inv_T = 1.0 / T, cut = -12.0 * T;
    t0 = std::chrono::steady_clock::now();
    int hits1 = 0;
    for (int i = 0; i < ITERS / 2; ++i) {
        double dG = -200.0 + static_cast<double>(i & 255); // mostly negative
        double dCost_term = -0.001;
        double dF = (std::log(cur_qg + dG) - cur_log) + dCost_term;
        if (dF >= 0.0 || (dF > cut && (dF / T) > -0.5)) ++hits1;
    }
    double t_log_always = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    sink ^= static_cast<uint64_t>(hits1);

    t0 = std::chrono::steady_clock::now();
    int hits2 = 0;
    for (int i = 0; i < ITERS / 2; ++i) {
        double dG = -200.0 + static_cast<double>(i & 255);
        double dCost_term = -0.001;
        // Exact upper bound: ln(1 + y) <= y
        double ub_dF = dG * inv_qg + dCost_term;
        if (ub_dF <= cut) continue;
        double dF = (std::log(cur_qg + dG) - cur_log) + dCost_term;
        if (dF >= 0.0 || (dF > cut && (dF * inv_T) > -0.5)) ++hits2;
    }
    double t_log_filt = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    sink ^= static_cast<uint64_t>(hits2);

    std::printf("  [3.1] RNG (20M calls)    : mod64=%.1fms vs lemire=%.1fms (%.2fx faster)\n", t_mod, t_lem, t_mod / t_lem);
    std::printf("  [3.2] S/R Lookup (10M x3): double(4MB)=%.1fms vs uint32_t(1MB)=%.1fms (%.2fx faster)\n", t_dbl_sr, t_u32_sr, t_dbl_sr / t_u32_sr);
    std::printf("  [3.3] Log+Accept (10M)   : always_log=%.1fms vs ub_filter+invT=%.1fms (%.2fx faster, hits %d==%d)\n",
                t_log_always, t_log_filt, t_log_always / t_log_filt, hits1, hits2);
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: audit_runtime_verify <inst.in> <v02.out> [--bench]\n";
        return 1;
    }
    Inst d;
    if (!load_inst(argv[1], d)) { std::cerr << "Failed loading inst\n"; return 1; }
    std::vector<int> pi(d.N + 2, 0);
    std::ifstream fout(argv[2]);
    for (int k = 1; k <= d.N; ++k) fout >> pi[k];

    Metrics m = eval_pi(d, pi);
    std::printf("=== %s (N=%d, M=%d, rho_B=%.3f) | v02: Pts=%.4f (G/N=%.1f, C/B=%.3f, E=%.1f) ===\n",
                argv[1], d.N, d.M, d.rho_B, m.pts, m.G / (d.N - 1), static_cast<double>(m.cost) * d.inv_B, m.E);

    test_window_dp(d, pi, 9);
    test_window_dp(d, pi, 10);
    test_hungarian(d, pi);
    test_chain_2opt_candin(d, pi);
    if (argc >= 4 && std::string(argv[3]) == "--bench") {
        run_microbench(d);
    }
    return 0;
}
