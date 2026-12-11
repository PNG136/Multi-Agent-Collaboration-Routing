// Karp-Steele AP Cycle-Patching + Polish diagnostic (Check 1b)
// Usage: v14_ks_ap.exe <input_file> <mode>
//   mode = "pure"   : Hungarian on pure ew(u, v) (no cost term)
//   mode = "<float>": Hungarian on cand_w(u, v, inv_qg, ac, beta_disp) with given alpha_cost
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string>
#include <vector>

#include "../../src/input.hpp"
#include "../../src/solver.hpp"

using namespace solver_detail;

static double score_points(const ProblemData& data, const EvalMetrics& em, double Q_sum) {
    double U = Q_sum + 100.0 * double(data.N - 1);
    return (100.0 / U) * std::exp(em.F);
}

static Vi run_ks_ap(const Ctx& ctx, bool use_pure, double ac_override, int& out_subtours, double& out_ap_ms) {
    const int N = ctx.N, sz = N + 1;
    const double INF = std::numeric_limits<double>::infinity();
    const double t0 = ctx.elap();

    double g_ref = ctx.Q_sum + 100.0 * double(N - 1) * 0.95;
    Vi nxt(N + 1, 0);
    int st_nd = 0;

    auto edge_w = [&](int u, int v, double inv_qg) -> double {
        if (u == 0 || v == 0) return 0.0;
        if (use_pure) return ctx.ew(u, v, inv_qg);
        return ctx.cand_w(u, v, inv_qg, ac_override, ctx.beta_disp());
    };

    // 2 iterations of Hungarian so inv_qg converges to actual AP G
    double inv_qg = 1.0 / std::max(10.0, g_ref);
    for (int iter = 0; iter < 2; ++iter) {
        std::vector<double> C(sz * sz, INF);
        double maw = 1.0;
        for (int u = 1; u <= N; ++u) {
            for (int v : ctx.valid_out[u]) {
                double w = edge_w(u, v, inv_qg);
                C[(u - 1) * sz + (v - 1)] = -w;
                maw = std::max(maw, std::abs(w));
            }
        }
        const double BIG = std::max(100.0, 50.0 * maw * double(N));
        for (double& x : C) if (!std::isfinite(x)) x = BIG;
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
        nxt.assign(N + 1, 0);
        st_nd = 0;
        double ap_g = 0.0;
        for (int j = 1; j <= sz; ++j) {
            int r = pc[j];
            if (r >= 1 && r <= N && j <= N) {
                nxt[r] = j;
                ap_g += double(ctx.SR[r * ctx.st + j] >> 10U) * 1e-3;
            } else if (r == sz && j <= N) {
                st_nd = j;
            }
        }
        inv_qg = 1.0 / std::max(10.0, ctx.Q_sum + ap_g);
    }

    // Extract open path (0 -> st_nd -> ... -> 0) and all subtour cycles
    nxt[0] = st_nd;
    std::vector<uint8_t> vis(N + 1, 0);
    std::vector<Vi> comps;
    {
        Vi path; path.push_back(0); vis[0] = 1;
        int cur = nxt[0];
        while (cur >= 1 && cur <= N && !vis[cur]) { vis[cur] = 1; path.push_back(cur); cur = nxt[cur]; }
        comps.push_back(std::move(path));
    }
    for (int i = 1; i <= N; ++i) if (!vis[i]) {
        Vi cyc; int cur = i;
        while (cur >= 1 && cur <= N && !vis[cur]) { vis[cur] = 1; cyc.push_back(cur); cur = nxt[cur]; }
        comps.push_back(std::move(cyc));
    }
    out_subtours = int(comps.size()) - 1;

    // Karp-Steele Cycle-Patching: always merge largest remaining subtour into the largest component
    // (keeping node 0 as the open-path boundary).
    while (comps.size() > 1U) {
        // Sort by descending size so we patch two largest components (classic Karp-Steele)
        std::sort(comps.begin(), comps.end(), [](const Vi& a, const Vi& b) { return a.size() > b.size(); });
        const Vi& A = comps[0];
        const Vi& B = comps[1];
        double best_loss = 1e100;
        int bu = -1, bx = -1;
        for (int u : A) {
            int v = nxt[u];
            double wuv = edge_w(u, v, inv_qg);
            for (int x : B) {
                int y = nxt[x];
                double loss = (wuv + edge_w(x, y, inv_qg)) - (edge_w(u, y, inv_qg) + edge_w(x, v, inv_qg));
                if (loss < best_loss) { best_loss = loss; bu = u; bx = x; }
            }
        }
        int v = nxt[bu], y = nxt[bx];
        nxt[bu] = y;
        nxt[bx] = v;
        // Rebuild merged component from A[0]
        Vi merged;
        merged.reserve(A.size() + B.size());
        int cur = A[0];
        for (std::size_t t = 0; t < A.size() + B.size(); ++t) {
            merged.push_back(cur);
            cur = nxt[cur];
        }
        comps[0] = std::move(merged);
        comps.erase(comps.begin() + 1);
    }

    Vi pi(N + 2, 0);
    int cur = nxt[0];
    for (int k = 1; k <= N; ++k) { pi[k] = cur; cur = nxt[cur]; }
    out_ap_ms = (ctx.elap() - t0) * 1000.0;
    return pi;
}

int main(int argc, char** argv) {
    if (argc < 3) return 1;
    if (!std::freopen(argv[1], "rb", stdin)) return 2;
    std::string mode = argv[2];
    bool use_pure = (mode == "pure");
    double ac_val = use_pure ? 0.0 : std::atof(mode.c_str());

    ProblemData data = read_input();
    Ctx ctx(data);
    ctx.preprocess();

    int n_sub = 0;
    double ap_ms = 0.0;
    Vi pi = run_ks_ap(ctx, use_pure, ac_val, n_sub, ap_ms);
    EvalMetrics raw_m = ctx.eval_ex(pi);
    bool raw_valid = ctx.verify_valid(pi);
    double raw_pts = raw_valid ? score_points(data, raw_m, ctx.Q_sum) : -1.0;

    if (!raw_valid) {
        StateAux aux; aux.init(pi, ctx.O_, ctx.Pi_, ctx.N);
        Rng r(0x12345678ULL);
        ctx.repair_cost(pi, aux, raw_m, r, 0.20);
        raw_valid = ctx.verify_valid(pi);
        raw_pts = raw_valid ? score_points(data, raw_m, ctx.Q_sum) : -1.0;
    }

    double t_pol = ctx.elap();
    EvalMetrics pol_m = raw_m;
    if (raw_valid) {
        ctx.polish(pi, pol_m);
        ctx.wdp(pi, pol_m, 12, 0.15);
        ctx.polish(pi, pol_m);
    }
    double pol_ms = (ctx.elap() - t_pol) * 1000.0;
    bool pol_valid = ctx.verify_valid(pi);
    double pol_pts = pol_valid ? score_points(data, pol_m, ctx.Q_sum) : -1.0;

    std::printf("mode=%s subt=%d ap_ms=%.1f raw_valid=%d raw_pts=%.6f pol_ms=%.1f pol_valid=%d pol_pts=%.6f cost_pct=%.2f G=%.2f\n",
                mode.c_str(), n_sub, ap_ms, int(raw_valid), raw_pts, pol_ms, int(pol_valid), pol_pts,
                100.0 * double(pol_m.cost) * ctx.inv_B, double(pol_m.G_int) * 1e-3);
    return 0;
}
