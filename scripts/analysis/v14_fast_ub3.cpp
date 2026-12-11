#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <limits>
#include <vector>

#include "../../src/input.hpp"
#include "../../src/solver.hpp"

using namespace solver_detail;

static double solve_ap_max_val(int N, const std::vector<double>& C, double BIG, int& n_sub) {
    int sz = N + 1;
    const double INF = 1e100;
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
    double ap_w = 0.0;
    Vi nxt(N + 1, 0);
    int st_nd = 0;
    for (int j = 1; j <= sz; ++j) {
        int r = pc[j];
        if (r >= 1 && r <= N && j <= N) {
            double v = C[(r - 1) * sz + (j - 1)];
            if (v < BIG * 0.5) { nxt[r] = j; ap_w -= v; }
        } else if (r == sz && j <= N) st_nd = j;
    }
    std::vector<uint8_t> vis(N + 1, 0);
    int x = st_nd;
    while (x >= 1 && x <= N && !vis[x]) { vis[x] = 1; x = nxt[x]; }
    n_sub = 0;
    for (int i = 1; i <= N; ++i) if (!vis[i]) {
        ++n_sub;
        int y = i; while (y >= 1 && y <= N && !vis[y]) { vis[y] = 1; y = nxt[y]; }
    }
    return ap_w;
}

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    if (!std::freopen(argv[1], "rb", stdin)) return 2;
    ProblemData data = read_input();
    Ctx ctx(data);
    ctx.preprocess();
    const int N = data.N, sz = N + 1;
    const double U = ctx.Q_sum + 100.0 * double(N - 1);

    auto eval_ub3 = [&](double x0, int& n_sub) -> double {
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
        bool as = false, ae = false;
        for (int i = 1; i <= N; ++i) {
            if (ctx.Rb[i] == N) { C[(i - 1) * sz + N] = 0.0; ae = true; }
            if (ctx.L[i] == 1) { C[N * sz + (i - 1)] = 0.0; as = true; }
        }
        if (!ae) for (int i = 1; i <= N; ++i) C[(i - 1) * sz + N] = 0.0;
        if (!as) for (int i = 1; i <= N; ++i) C[N * sz + (i - 1)] = 0.0;
        C[N * sz + N] = BIG;
        double ap_w = solve_ap_max_val(N, C, BIG, n_sub);
        double log_ub = std::log(x0) - 1.0 + ctx.Q_sum / x0 - double(ctx.C_lb) * ctx.inv_B + ap_w;
        return (100.0 / U) * std::exp(log_ub);
    };

    double lo = ctx.Q_sum + 100.0, hi = ctx.Q_sum + 100.0 * double(N - 1);
    double best_ub3 = 1e100;
    int best_sub = 0;
    for (int it = 0; it < 15; ++it) {
        double m1 = lo + (hi - lo) * 0.382, m2 = lo + (hi - lo) * 0.618;
        int s1 = 0, s2 = 0;
        double u1 = eval_ub3(m1, s1), u2 = eval_ub3(m2, s2);
        if (u1 < best_ub3) { best_ub3 = u1; best_sub = s1; }
        if (u2 < best_ub3) { best_ub3 = u2; best_sub = s2; }
        if (u1 < u2) hi = m2; else lo = m1;
    }
    std::printf("N=%d M=%d rho_B=%.4f lock=%d UB3=%.6f subt=%d\n",
                N, data.M, ctx.rho_B, int(ctx.lock_struct), best_ub3, best_sub);
    return 0;
}
