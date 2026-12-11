#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "../../src/input.hpp"
#include "../../src/solver.hpp"

using namespace solver_detail;

// Compute exact UB3 AP solution and decompose ln(UB3 / BKS) into exact G, Cost, E terms
static void audit_ub3_decomp(const ProblemData& data, const Ctx& ctx, const Vi& bks_pi) {
    const int N = data.N, sz = N + 1;
    const double U = ctx.Q_sum + 100.0 * double(N - 1);
    const u32* sr = ctx.SR.data();
    const int st = ctx.st;

    struct ApRes { double ub3 = 1e100, x0 = 0, G = 0, E = 0, c_dc = 0; int subt = 0; };
    auto solve_x0 = [&](double x0) -> ApRes {
        const double INF = 1e100;
        std::vector<double> C(sz * sz, INF);
        double maw = 1.0;
        for (int u = 1; u <= N; ++u) {
            for (int v : ctx.valid_out[u]) {
                bool forced = (ctx.has_dag && ctx.desc[u].test(v)) || (ctx.Rb[u] < ctx.L[v]);
                i64 dc = forced ? 0 : std::max<i64>(0, ctx.O_[u] * ctx.Pi_[v] - ctx.O_[v] * ctx.Pi_[u]);
                u32 pk = sr[u * st + v];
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

        ApRes r;
        r.x0 = x0;
        double ap_w = 0.0;
        Vi nxt(N + 1, 0); int st_nd = 0;
        for (int j = 1; j <= sz; ++j) {
            int row = pc[j];
            if (row >= 1 && row <= N && j <= N) {
                double cv = C[(row - 1) * sz + (j - 1)];
                if (cv < BIG * 0.5) {
                    nxt[row] = j;
                    ap_w -= cv;
                    u32 pk = sr[row * st + j];
                    r.G += double(pk >> 10U) * 1e-3;
                    r.E += double(pk & 1023U) * 1e-3;
                    bool forced = (ctx.has_dag && ctx.desc[row].test(j)) || (ctx.Rb[row] < ctx.L[j]);
                    i64 dc = forced ? 0 : std::max<i64>(0, ctx.O_[row] * ctx.Pi_[j] - ctx.O_[j] * ctx.Pi_[row]);
                    r.c_dc += double(dc);
                }
            } else if (row == sz && j <= N) st_nd = j;
        }
        std::vector<uint8_t> vis(N + 1, 0);
        int x = st_nd;
        while (x >= 1 && x <= N && !vis[x]) { vis[x] = 1; x = nxt[x]; }
        for (int i = 1; i <= N; ++i) if (!vis[i]) {
            ++r.subt;
            int y = i; while (y >= 1 && y <= N && !vis[y]) { vis[y] = 1; y = nxt[y]; }
        }
        double log_ub = std::log(x0) - 1.0 + ctx.Q_sum / x0 - double(ctx.C_lb) * ctx.inv_B + ap_w;
        r.ub3 = (100.0 / U) * std::exp(log_ub);
        return r;
    };

    double lo = ctx.Q_sum + 100.0, hi = ctx.Q_sum + 100.0 * double(N - 1);
    ApRes best;
    for (int it = 0; it < 16; ++it) {
        double m1 = lo + (hi - lo) * 0.382, m2 = lo + (hi - lo) * 0.618;
        ApRes r1 = solve_x0(m1), r2 = solve_x0(m2);
        if (r1.ub3 < best.ub3) best = r1;
        if (r2.ub3 < best.ub3) best = r2;
        if (r1.ub3 < r2.ub3) hi = m2; else lo = m1;
    }

    EvalMetrics bm = ctx.eval_ex(bks_pi);
    double bks_G = double(bm.G_int) * 1e-3;
    double bks_E = double(bm.E_int) * 1e-3;
    double bks_pts = (100.0 / U) * (ctx.Q_sum + bks_G) * std::exp(-double(bm.cost) * ctx.inv_B - 0.002 * bks_E);

    // Exact identity:
    // ln(UB3) = ln(100/U) + [ln(x0) - 1 + (Q + G_ap)/x0] - (C_lb + c_dc)/B - 0.002 * E_ap
    // ln(BKS) = ln(100/U) + ln(Q + G_bks)                - cost_bks/B      - 0.002 * E_bks
    // Note: ln(x0) - 1 + (Q + G_ap)/x0 = ln(Q + G_ap) + tangent_slack (tiny, ~0 at optimal x0!)
    double d_lnQG = (std::log(best.x0) - 1.0 + (ctx.Q_sum + best.G) / best.x0) - std::log(ctx.Q_sum + bks_G);
    double d_cost = (double(bm.cost) - (double(ctx.C_lb) + best.c_dc)) * ctx.inv_B;
    double d_risk = 0.002 * (bks_E - best.E);
    double tot = std::log(best.ub3 / bks_pts);

    std::printf(
        "UB3_DECOMP UB3=%.4f BKS=%.4f subt=%d | tot_ln=%.5f (chk=%.5f) | d_lnQG=%+.5f d_CostB=%+.5f d_RiskE=%+.5f | "
        "G_ap=%.1f G_bks=%.1f | C_ap=%.4f C_bks=%.4f | E_ap=%.2f E_bks=%.2f\n",
        best.ub3, bks_pts, best.subt, tot, d_lnQG + d_cost + d_risk,
        d_lnQG, d_cost, d_risk,
        best.G, bks_G, (double(ctx.C_lb) + best.c_dc) * ctx.inv_B, double(bm.cost) * ctx.inv_B, best.E, bks_E
    );
}

// Count Prefix Common-Cuts, Internal IPT windows (r - l >= 3, diff interior), and Directed AB-cycles
static void audit_pair(const ProblemData& data, const Vi& A, const Vi& B) {
    const int N = data.N;
    Rng zr(0xDEADBEEF202614ULL);
    std::vector<u64> h1(N + 1), h2(N + 1);
    for (int i = 1; i <= N; ++i) { h1[i] = zr.next_u64(); h2[i] = zr.next_u64(); }

    struct HKey {
        u64 a, b; int k;
        bool operator<(const HKey& o) const { return a != o.a ? a < o.a : (b != o.b ? b < o.b : k < o.k); }
    };
    std::vector<HKey> D(N + 1);
    u64 xa = 0, xb = 0;
    D[0] = {0, 0, 0};
    int prefix_cuts = 0;
    for (int k = 1; k <= N; ++k) {
        xa ^= h1[A[k]] ^ h1[B[k]];
        xb ^= h2[A[k]] ^ h2[B[k]];
        D[k] = {xa, xb, k};
        if (k < N && xa == 0 && xb == 0) ++prefix_cuts;
    }

    // Sort D by (a, b, k) to find ALL internal IPT intervals [l..r] where D[l-1] == D[r] and r - l >= 3
    std::vector<HKey> Ds = D;
    std::sort(Ds.begin(), Ds.end());
    int ipt_pairs_all = 0, ipt_pairs_diff = 0, ipt_minimal_diff = 0;
    for (int i = 0; i <= N; ) {
        int j = i;
        while (j <= N && Ds[j].a == Ds[i].a && Ds[j].b == Ds[i].b) ++j;
        // All indices Ds[i..j-1].k have identical D[k]
        for (int p = i; p < j; ++p) {
            for (int q = p + 1; q < j; ++q) {
                int l = Ds[p].k + 1, r = Ds[q].k;
                if (r - l >= 3 && !(l == 1 && r == N)) {
                    ++ipt_pairs_all;
                    bool diff = false;
                    for (int t = l; t <= r; ++t) if (A[t] != B[t]) { diff = true; break; }
                    if (diff) {
                        ++ipt_pairs_diff;
                        if (q == p + 1) ++ipt_minimal_diff;
                    }
                }
            }
        }
        i = j;
    }

    // Count shared edges and non-trivial directed AB-cycles in E(A) \triangle E(B)
    // Add dummy 0: A_next[0]=A[1], A_next[A[N]]=0; B_next[0]=B[1], B_next[B[N]]=0
    Vi nA(N + 1, 0), pA(N + 1, 0), nB(N + 1, 0), pB(N + 1, 0);
    nA[0] = A[1]; pA[A[1]] = 0;
    nB[0] = B[1]; pB[B[1]] = 0;
    for (int k = 1; k < N; ++k) { nA[A[k]] = A[k + 1]; pA[A[k + 1]] = A[k]; }
    for (int k = 1; k < N; ++k) { nB[B[k]] = B[k + 1]; pB[B[k + 1]] = B[k]; }
    nA[A[N]] = 0; pA[0] = A[N];
    nB[B[N]] = 0; pB[0] = B[N];

    int shared_edges = 0;
    for (int u = 1; u <= N; ++u) if (nA[u] != 0 && nA[u] == nB[u]) ++shared_edges;

    // Directed ATSP AB-cycle decomposition:
    // Each node u with nA[u] != nB[u] has out-A edge (u -> nA[u]) and in-B edge (pB[v] <- v):
    // Standard directed alternating walk: from u, follow A forward (u -> v = nA[u]), then follow B BACKWARD (v -> pB[v])!
    // Every vertex has out-degree 1 in A and in-degree 1 in B, so the map u -> pB[nA[u]] is a BIJECTION on {0..N}!
    // Its non-fixed cycles are EXACTLY the unique directed ATSP AB-cycles!
    std::vector<uint8_t> vis(N + 1, 0);
    int n_ab_cycles = 0, max_ab_len = 0, sum_ab_len = 0;
    for (int u = 0; u <= N; ++u) {
        if (vis[u]) continue;
        int cur = u, len = 0;
        while (!vis[cur]) {
            vis[cur] = 1;
            int v = nA[cur];     // A-edge: cur -> v
            cur = pB[v];         // B-edge reversed: v <- cur_next (so B has cur_next -> v)
            ++len;
        }
        if (len >= 2) {
            ++n_ab_cycles;
            max_ab_len = std::max(max_ab_len, len);
            sum_ab_len += len;
        }
    }

    std::printf(
        "PAIR_AUDIT shared=%d/%d (%.1f%%) | prefix_cuts=%d | IPT_pairs_diff=%d (minimal=%d, all=%d) | "
        "AB_cycles=%d (sum_len=%d, max_len=%d)\n",
        shared_edges, N - 1, 100.0 * shared_edges / (N - 1),
        prefix_cuts, ipt_pairs_diff, ipt_minimal_diff, ipt_pairs_all,
        n_ab_cycles, sum_ab_len, max_ab_len
    );
}

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "Usage: v14_step0_diag <inst.in> <tourA.out> <tourB.out> <bks.out>\n";
        return 1;
    }
    if (!std::freopen(argv[1], "rb", stdin)) return 2;
    ProblemData data = read_input();
    Ctx ctx(data);
    ctx.preprocess();

    auto read_t = [&](const char* p) {
        Vi pi(data.N + 2, 0);
        std::ifstream f(p);
        for (int k = 1; k <= data.N; ++k) f >> pi[k];
        return pi;
    };
    Vi A = read_t(argv[2]), B = read_t(argv[3]), BKS = read_t(argv[4]);
    audit_pair(data, A, B);
    audit_ub3_decomp(data, ctx, BKS);
    return 0;
}
