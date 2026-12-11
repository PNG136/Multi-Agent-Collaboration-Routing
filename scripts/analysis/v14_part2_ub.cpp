#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <limits>
#include <numeric>
#include <vector>

#include "../../src/input.hpp"
#include "../../src/solver.hpp"

using namespace solver_detail;

// Clean recursive Chu-Liu that returns EXACT chosen original edge indices!
struct RecEdge { int u, v; double w; int id; };

static double chu_liu_exact(int n, int root, const std::vector<RecEdge>& edges, std::vector<int>& out_ids) {
    std::vector<double> best_w(n, -1e100);
    std::vector<int> in_e(n, -1);
    for (int i = 0; i < int(edges.size()); ++i) {
        const auto& e = edges[i];
        if (e.u != e.v && e.v != root && e.w > best_w[e.v]) {
            best_w[e.v] = e.w;
            in_e[e.v] = i;
        }
    }
    double sum_w = 0.0;
    for (int v = 0; v < n; ++v) {
        if (v == root) continue;
        if (in_e[v] < 0) return -1e100;
        sum_w += best_w[v];
    }

    std::vector<int> vis(n, -1), comp(n, -1);
    int n_cyc = 0;
    for (int v = 0; v < n; ++v) {
        int x = v;
        while (vis[x] != v && comp[x] == -1 && x != root) {
            vis[x] = v;
            x = edges[in_e[x]].u;
        }
        if (x != root && comp[x] == -1) {
            int y = x;
            do {
                comp[y] = n_cyc;
                y = edges[in_e[y]].u;
            } while (y != x);
            ++n_cyc;
        }
    }

    if (n_cyc == 0) {
        out_ids.clear();
        for (int v = 0; v < n; ++v) if (v != root) out_ids.push_back(edges[in_e[v]].id);
        return sum_w;
    }

    int new_n = n_cyc;
    for (int v = 0; v < n; ++v) if (comp[v] == -1) comp[v] = new_n++;

    std::vector<RecEdge> next_edges;
    next_edges.reserve(edges.size());
    for (int i = 0; i < int(edges.size()); ++i) {
        const auto& e = edges[i];
        int cu = comp[e.u], cv = comp[e.v];
        if (cu != cv) {
            next_edges.push_back({cu, cv, e.w - (e.v != root ? best_w[e.v] : 0.0), i});
        }
    }

    std::vector<int> sub_ids;
    double sub_w = chu_liu_exact(new_n, comp[root], next_edges, sub_ids);
    if (sub_w <= -1e90) return -1e100;

    // Kick out the cycle edge at the vertex entered by sub_ids
    std::vector<int> chosen_in = in_e;
    for (int edge_idx : sub_ids) {
        int v = edges[edge_idx].v;
        chosen_in[v] = edge_idx;
    }
    out_ids.clear();
    for (int v = 0; v < n; ++v) if (v != root) out_ids.push_back(edges[chosen_in[v]].id);
    return sum_w + sub_w;
}

int main(int argc, char** argv) {
    if (argc < 2) { std::cerr << "Usage: v14_part2_ub <instance.in>\n"; return 1; }
    if (!std::freopen(argv[1], "rb", stdin)) { std::cerr << "Cannot open\n"; return 2; }
    ProblemData data = read_input();
    Ctx ctx(data);
    ctx.preprocess();
    const int N = data.N;
    const double U = ctx.Q_sum + 100.0 * double(N - 1);

    // 1. Recompute exact UB3 (AP with direct dc(i,j)) and inspect subtours
    auto eval_ap_ub3 = [&](double x0, int& n_sub, double& ap_w) -> double {
        int sz = N + 1;
        const double INF = 1e100;
        std::vector<double> C(sz * sz, INF);
        double maw = 1.0;
        for (int u = 1; u <= N; ++u) {
            for (int v : ctx.valid_out[u]) {
                bool forced = (ctx.has_dag && ctx.desc[u].test(v)) || (ctx.Rb[u] < ctx.L[v]);
                i64 dc = forced ? 0 : std::max<i64>(0, ctx.O_[u] * ctx.Pi_[v] - ctx.O_[v] * ctx.Pi_[u]);
                u32 pk = ctx.SR[u * ctx.st + v];
                double w = double(pk >> 10U) * 1e-3 / x0 - double(pk & 1023U) * 2e-6 - double(dc) * ctx.inv_B;
                C[(u - 1) * sz + (v - 1)] = -w;
                maw = std::max(maw, std::abs(w));
            }
        }
        const double BIG = std::max(100.0, 50.0 * maw * double(N));
        for (double& x : C) if (x >= INF * 0.5) x = BIG;
        for (int i = 1; i <= N; ++i) {
            if (ctx.Rb[i] == N) C[(i - 1) * sz + N] = 0.0;
            if (ctx.L[i] == 1) C[N * sz + (i - 1)] = 0.0;
        }
        C[N * sz + N] = BIG;

        std::vector<double> up(sz + 1, 0.0), vp(sz + 1, 0.0), mv(sz + 1, 0.0);
        Vi pc(sz + 1, 0), way(sz + 1, 0);
        std::vector<uint8_t> us(sz + 1, 0);
        for (int i = 1; i <= sz; ++i) {
            pc[0] = i; int j0 = 0;
            std::fill(mv.begin(), mv.end(), INF); std::fill(us.begin(), us.end(), 0);
            do {
                us[j0] = 1; int i0 = pc[j0], j1 = 0;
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
        ap_w = 0.0;
        Vi nxt(N + 1, 0);
        int st_nd = 0;
        for (int j = 1; j <= sz; ++j) {
            int r = pc[j];
            if (r >= 1 && r <= N && j <= N) { nxt[r] = j; ap_w -= C[(r - 1) * sz + (j - 1)]; }
            else if (r == sz && j <= N) st_nd = j;
        }
        std::vector<uint8_t> vis(N + 1, 0);
        int x = st_nd;
        while (x >= 1 && x <= N && !vis[x]) { vis[x] = 1; x = nxt[x]; }
        n_sub = 0;
        for (int i = 1; i <= N; ++i) if (!vis[i]) {
            ++n_sub;
            int y = i; while (y >= 1 && y <= N && !vis[y]) { vis[y] = 1; y = nxt[y]; }
        }
        double log_ub = std::log(x0) - 1.0 + ctx.Q_sum / x0 - double(ctx.C_lb) * ctx.inv_B + ap_w;
        return (100.0 / U) * std::exp(log_ub);
    };

    // Golden section on x0 in [Q_sum + 100, Q_sum + 100*(N-1)]
    double lo = ctx.Q_sum + 100.0, hi = ctx.Q_sum + 100.0 * double(N - 1);
    int n_sub_best = 0;
    double best_ub3 = 1e100, best_x0 = lo, best_apw = 0.0;
    for (int it = 0; it < 18; ++it) {
        double m1 = lo + (hi - lo) * 0.382, m2 = lo + (hi - lo) * 0.618;
        int s1 = 0, s2 = 0; double w1 = 0, w2 = 0;
        double u1 = eval_ap_ub3(m1, s1, w1), u2 = eval_ap_ub3(m2, s2, w2);
        if (u1 < best_ub3) { best_ub3 = u1; best_x0 = m1; n_sub_best = s1; best_apw = w1; }
        if (u2 < best_ub3) { best_ub3 = u2; best_x0 = m2; n_sub_best = s2; best_apw = w2; }
        if (u1 < u2) hi = m2; else lo = m1;
    }

    // 2. Held-Karp Subtour-Eliminated LP Bound via Chu-Liu Out-Arborescence + Subgradient on out-degree=1!
    // Nodes: 0 = dummy root, 1..N = agents.
    // Valid edges: (0 -> v) for L[v]==1 (weight 0), (u -> v) for v in valid_out[u] (weight W(u,v) at best_x0).
    // For any Ham path ending at t (Rb[t]==N):
    //   sum_{(u,v) in P} W(u,v) = sum_{(u,v) in P} (W(u,v) + mu[u]) - sum_{u=0..N} mu[u] + mu[t]
    //   <= max_arb(W + mu) - sum_{u=0..N} mu[u] + max_{t: Rb[t]==N} mu[t]
    // NOTE: This is a 100% RIGOROUS mathematical upper bound for ANY vector mu!
    struct BaseE { int u, v; double w; };
    std::vector<BaseE> base_edges;
    for (int v = 1; v <= N; ++v) if (ctx.L[v] == 1) base_edges.push_back({0, v, 0.0});
    for (int u = 1; u <= N; ++u) {
        for (int v : ctx.valid_out[u]) {
            bool forced = (ctx.has_dag && ctx.desc[u].test(v)) || (ctx.Rb[u] < ctx.L[v]);
            i64 dc = forced ? 0 : std::max<i64>(0, ctx.O_[u] * ctx.Pi_[v] - ctx.O_[v] * ctx.Pi_[u]);
            u32 pk = ctx.SR[u * ctx.st + v];
            double w = double(pk >> 10U) * 1e-3 / best_x0 - double(pk & 1023U) * 2e-6 - double(dc) * ctx.inv_B;
            base_edges.push_back({u, v, w});
        }
    }
    Vi valid_ends;
    for (int i = 1; i <= N; ++i) if (ctx.Rb[i] == N) valid_ends.push_back(i);
    if (valid_ends.empty()) for (int i = 1; i <= N; ++i) valid_ends.push_back(i);

    std::vector<double> mu(N + 1, 0.0);
    double best_hk_w = 1e100;
    double step = 0.02;
    std::vector<RecEdge> redges(base_edges.size());
    std::vector<int> chosen_ids;

    for (int it = 0; it < 400; ++it) {
        for (int i = 0; i < int(base_edges.size()); ++i) {
            redges[i] = {base_edges[i].u, base_edges[i].v, base_edges[i].w + mu[base_edges[i].u], i};
        }
        double arb_w = chu_liu_exact(N + 1, 0, redges, chosen_ids);
        double sum_mu = 0.0;
        for (int i = 0; i <= N; ++i) sum_mu += mu[i];
        int best_t = valid_ends[0];
        double max_mut = mu[best_t];
        for (int t : valid_ends) if (mu[t] > max_mut) { max_mut = mu[t]; best_t = t; }

        double ub_w = arb_w - sum_mu + max_mut;
        if (ub_w < best_hk_w) best_hk_w = ub_w;

        // Subgradient g[u] = out_deg(u) - target_deg(u), where target_deg(best_t) = 0, others = 1
        std::vector<int> odeg(N + 1, 0);
        for (int idx : chosen_ids) ++odeg[base_edges[idx].u];
        int norm2 = 0;
        for (int u = 0; u <= N; ++u) {
            int g = odeg[u] - ((u == best_t) ? 0 : 1);
            norm2 += g * g;
        }
        if (norm2 == 0) break; // Exact Hamiltonian path optimality!
        double alpha = step / std::sqrt(double(norm2));
        for (int u = 0; u <= N; ++u) {
            int g = odeg[u] - ((u == best_t) ? 0 : 1);
            mu[u] -= alpha * double(g);
        }
        if (it % 40 == 39) step *= 0.72;
    }

    double hk_log_ub = std::log(best_x0) - 1.0 + ctx.Q_sum / best_x0 - double(ctx.C_lb) * ctx.inv_B + best_hk_w;
    double ub_hk = (100.0 / U) * std::exp(hk_log_ub);

    // 3. Also test tightening UB3 by adding a fraction of valid non-overlapping 2nd-order Cost?
    // Wait: let's check how much of the remaining gap is purely from Cost vs G/E!
    // Compute pure max-G Held-Karp (subtour-free) and pure min-E Held-Karp (subtour-free) too!
    std::printf(
        "UB_AUDIT N=%d M=%d rho_B=%.4f | UB3_AP=%.4f (x0=%.1f subtours=%d ap_w=%.5f) | "
        "UB_HK_subtourfree=%.4f (hk_w=%.5f, delta_HK=%.4f)\n",
        N, data.M, ctx.rho_B, best_ub3, best_x0, n_sub_best, best_apw,
        ub_hk, best_hk_w, ub_hk - best_ub3
    );
    return 0;
}
