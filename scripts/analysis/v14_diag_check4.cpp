// Diagnostic Check 4: Audit disp_meet(u, v) Feasibility Error & Candidate Blindness
// Compares Hungarian #2 candidates under 3 orderings for disp_meet:
//   (0) sidx   : unconstrained Smith order (current v12)
//   (1) Sidney : build_c(0) DAG+interval-feasible order
//   (2) Beam   : best feasible seed after build_c(30) + run_global_beam()
// Usage: v14_diag_check4.exe <inst_file> [bks_tour_file]
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <limits>
#include <vector>

#include "../../src/input.hpp"
#include "../../src/solver.hpp"

using namespace solver_detail;

struct CandSet {
    std::vector<std::vector<uint8_t>> out_m, in_m;
};

static CandSet build_cands_with_order(const Ctx& ctx, double G_ref, const Vi* custom_ord) {
    const int N = ctx.N, sz = N + 1;
    double inv_qg = 1.0 / std::max(10.0, ctx.Q_sum + G_ref);
    double ac = ctx.alpha_cost(), bd = ctx.beta_disp();

    Vi pos_o(N + 1, 0);
    std::vector<i64> SO_o(N + 1, 0), SP_o(N + 1, 0);
    if (custom_ord) {
        for (int k = 1; k <= N; ++k) {
            int u = (*custom_ord)[k];
            pos_o[u] = k;
            SO_o[k] = SO_o[k - 1] + ctx.O_[u];
            SP_o[k] = SP_o[k - 1] + ctx.Pi_[u];
        }
    }

    auto disp_custom = [&](int u, int v) -> i64 {
        int a = pos_o[u], b = pos_o[v], lo = std::min(a, b), hi = std::max(a, b);
        if (hi - lo <= 1) return 0;
        int ul = (a < b) ? u : v, uh = (a < b) ? v : u;
        i64 O_ul = ctx.O_[ul], P_ul = ctx.Pi_[ul], O_uh = ctx.O_[uh], P_uh = ctx.Pi_[uh];
        i64 so_lo = SO_o[lo], sp_lo = SP_o[lo], so_hi = SO_o[hi - 1], sp_hi = SP_o[hi - 1];
        i64 best = std::numeric_limits<i64>::max();
        for (int m = lo; m <= hi - 1; ++m) {
            i64 lc = (SO_o[m] - so_lo) * P_ul - O_ul * (SP_o[m] - sp_lo);
            i64 rc = O_uh * (sp_hi - SP_o[m]) - (so_hi - SO_o[m]) * P_uh;
            i64 d = lc + rc;
            if (d < best) best = d;
        }
        return std::max<i64>(0, best);
    };

    auto cw_ord = [&](int u, int v) -> double {
        double w = ctx.ew(u, v, inv_qg);
        if ((!ctx.has_dag || !ctx.desc[u].test(v)) && ctx.Rb[u] >= ctx.L[v]) {
            i64 dc = ctx.O_[u] * ctx.Pi_[v] - ctx.O_[v] * ctx.Pi_[u];
            if (dc > 0) w -= ac * double(dc) * ctx.inv_B;
            i64 dm = custom_ord ? disp_custom(u, v) : ctx.disp_meet(u, v);
            w -= (bd * ac) * double(dm) * ctx.inv_B;
        }
        return w;
    };

    const double INF = std::numeric_limits<double>::infinity();
    std::vector<double> C(sz * sz, INF);
    double maw = 0.0;
    for (int u = 1; u <= N; ++u) {
        double* row = C.data() + (u - 1) * sz;
        for (int v : ctx.valid_out[u]) {
            double w = cw_ord(u, v);
            row[v - 1] = -w;
            maw = std::max(maw, std::abs(w));
        }
    }
    const double BIG = std::max(100.0, 50.0 * maw * double(N));
    for (double& x : C) if (!std::isfinite(x)) x = BIG;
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

    using Pdi = std::pair<double, int>;
    auto merge_3ch = [](std::vector<Pdi>& sdb, std::vector<Pdi>& rcb, std::vector<Pdi>& rawb, Vi& dst, Vi& mk, int ts) {
        auto tk = [](std::vector<Pdi>& b, int lim) {
            std::size_t k = std::min<std::size_t>(b.size(), std::size_t(lim));
            if (b.size() > k) { std::partial_sort(b.begin(), b.begin() + std::ptrdiff_t(k), b.end()); b.resize(k); }
            else std::sort(b.begin(), b.end());
        };
        tk(sdb, K_SD); tk(rcb, K_RC); tk(rawb, K_RAW);
        dst.clear();
        std::size_t mx = std::max({sdb.size(), rcb.size(), rawb.size()});
        for (std::size_t i = 0; i < mx; ++i) {
            if (i < sdb.size() && mk[sdb[i].second] != ts) { mk[sdb[i].second] = ts; dst.push_back(sdb[i].second); }
            if (i < rcb.size() && mk[rcb[i].second] != ts) { mk[rcb[i].second] = ts; dst.push_back(rcb[i].second); }
            if (i < rawb.size() && mk[rawb[i].second] != ts) { mk[rawb[i].second] = ts; dst.push_back(rawb[i].second); }
        }
    };

    CandSet cs;
    cs.out_m.assign(N + 1, std::vector<uint8_t>(N + 1, 0));
    cs.in_m.assign(N + 1, std::vector<uint8_t>(N + 1, 0));
    Vi mk(N + 1, 0), dst; int ts = 0;
    std::vector<Pdi> sdb, rcb, rawb;
    std::vector<Vi> vin(N + 1);
    for (int u = 1; u <= N; ++u) {
        const double* rp = C.data() + (u - 1) * sz;
        double ui = up[u]; sdb.clear(); rcb.clear(); rawb.clear();
        for (int v : ctx.valid_out[u]) {
            double cij = rp[v - 1];
            sdb.push_back({cij, v}); rcb.push_back({cij - ui - vp[v], v}); rawb.push_back({-ctx.ew(u, v, inv_qg), v});
            vin[v].push_back(u);
        }
        merge_3ch(sdb, rcb, rawb, dst, mk, ++ts);
        for (int v : dst) cs.out_m[u][v] = 1;
    }
    for (int v = 1; v <= N; ++v) {
        double vj = vp[v]; sdb.clear(); rcb.clear(); rawb.clear();
        for (int u : vin[v]) {
            double cij = C[(u - 1) * sz + (v - 1)];
            sdb.push_back({cij, u}); rcb.push_back({cij - up[u] - vj, u}); rawb.push_back({-ctx.ew(u, v, inv_qg), u});
        }
        merge_3ch(sdb, rcb, rawb, dst, mk, ++ts);
        for (int u : dst) cs.in_m[v][u] = 1;
    }
    return cs;
}

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    if (!std::freopen(argv[1], "rb", stdin)) return 2;
    ProblemData data = read_input();
    Ctx ctx(data);
    ctx.preprocess();
    const int N = ctx.N;

    // 1. Fraction of vertices forced outside unconstrained Smith sidx[u]
    int forced_cnt = 0;
    for (int u = 1; u <= N; ++u) if (ctx.sidx[u] < ctx.L[u] || ctx.sidx[u] > ctx.Rb[u]) ++forced_cnt;
    double forced_pct = 100.0 * double(forced_cnt) / double(N);

    // 2. Build Sidney build_c(0) order and Beam best seed order
    Rng r(0x20262291CAFEBEEFULL);
    Vi sid_pi = ctx.build_c(0, r);
    Vi best_seed = sid_pi;
    EvalMetrics best_m = ctx.eval_ex(sid_pi);
    bool has_v = (ctx.iv_viol(sid_pi) == 0 && best_m.cost <= data.B);
    for (int m = 1; m < 30; ++m) {
        Vi c = ctx.build_c(m, r);
        EvalMetrics em = ctx.eval_ex(c);
        if (ctx.iv_viol(c) == 0 && em.cost <= data.B && (!has_v || em.F > best_m.F)) {
            has_v = true; best_seed = std::move(c); best_m = em;
        }
    }
    auto bo = ctx.run_global_beam();
    if (bo.has_valid && (!has_v || bo.best_valid_m.F > best_m.F)) {
        has_v = true; best_seed = std::move(bo.best_valid); best_m = bo.best_valid_m;
    }

    if (argc < 3) {
        std::printf("N=%d M=%d rho=%.3f lock=%d forced_pct=%.2f has_bks=0\n",
                    N, data.M, ctx.rho_B, int(ctx.lock_struct), forced_pct);
        return 0;
    }

    Vi bks_pi(N + 2, 0), pos_bks(N + 1, 0), pos_sid(N + 1, 0), pos_beam(N + 1, 0);
    {
        std::ifstream fin(argv[2]);
        for (int k = 1; k <= N; ++k) { fin >> bks_pi[k]; pos_bks[bks_pi[k]] = k; }
    }
    for (int k = 1; k <= N; ++k) { pos_sid[sid_pi[k]] = k; pos_beam[best_seed[k]] = k; }

    double disp_sidx = 0.0, disp_sid = 0.0, disp_beam = 0.0;
    for (int u = 1; u <= N; ++u) {
        disp_sidx += std::abs(pos_bks[u] - ctx.sidx[u]);
        disp_sid += std::abs(pos_bks[u] - pos_sid[u]);
        disp_beam += std::abs(pos_bks[u] - pos_beam[u]);
    }
    disp_sidx /= N; disp_sid /= N; disp_beam /= N;

    double g_ref = std::max(double(best_m.G_int) * 1e-3, 0.85 * ctx.G_ap);
    CandSet cs_sidx = build_cands_with_order(ctx, g_ref, nullptr);
    CandSet cs_sid = build_cands_with_order(ctx, g_ref, &sid_pi);
    CandSet cs_beam = build_cands_with_order(ctx, g_ref, &best_seed);

    auto blind_both = [&](const CandSet& cs) -> double {
        int miss = 0;
        for (int k = 1; k < N; ++k) {
            int u = bks_pi[k], v = bks_pi[k + 1];
            if (!cs.out_m[u][v] && !cs.in_m[v][u]) ++miss;
        }
        return 100.0 * double(miss) / double(N - 1);
    };
    auto blind_out = [&](const CandSet& cs) -> double {
        int miss = 0;
        for (int k = 1; k < N; ++k) {
            int u = bks_pi[k], v = bks_pi[k + 1];
            if (!cs.out_m[u][v]) ++miss;
        }
        return 100.0 * double(miss) / double(N - 1);
    };

    std::printf("N=%d M=%d rho=%.3f lock=%d forced_pct=%.2f has_bks=1 "
                "disp_sidx=%.2f disp_sid=%.2f disp_beam=%.2f "
                "bb_sidx=%.2f bb_sid=%.2f bb_beam=%.2f "
                "bo_sidx=%.2f bo_sid=%.2f bo_beam=%.2f\n",
                N, data.M, ctx.rho_B, int(ctx.lock_struct), forced_pct,
                disp_sidx, disp_sid, disp_beam,
                blind_both(cs_sidx), blind_both(cs_sid), blind_both(cs_beam),
                blind_out(cs_sidx), blind_out(cs_sid), blind_out(cs_beam));
    return 0;
}
