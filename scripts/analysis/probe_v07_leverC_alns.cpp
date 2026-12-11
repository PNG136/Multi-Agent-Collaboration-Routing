// v07 Phase A — Lever C: ALNS (Destroy K = 15..30 + Exact-Scan Regret-2 Insertion + Quick Polish)
// Evaluated directly on converged v06 (4.65s) local optima across 6 representative N=500 tests.
// Tests 3 Destroy operators: Worst-Edge Removal, Smith-Band Related Removal, and Multi-Cluster Weak Removal.
// Strictly READ-ONLY on src/.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#include "../../src/input.hpp"
#include "../../src/solver.hpp"

using namespace solver_detail;

static double calc_points(const ProblemData& data, const EvalMetrics& m) {
    double Q = 0.0;
    for (int i = 1; i <= data.N; ++i) Q += data.Q[i];
    double U = Q + 100.0 * double(data.N - 1);
    double qf = (U > 0.0) ? ((Q + double(m.G_int) * 1e-3) / U) : 1.0;
    return 100.0 * qf * std::exp(-double(m.cost) / double(data.B)) * std::exp(-0.002 * double(m.E_int) * 1e-3);
}

static ProblemData read_instance_file(const std::string& path) {
    std::FILE* fp = std::freopen(path.c_str(), "rb", stdin);
    if (!fp) std::exit(1);
    return read_input();
}

static Vi read_tour_file(const std::string& path, int N) {
    std::ifstream ifs(path);
    Vi pi(N + 2, 0);
    for (int k = 1; k <= N; ++k) ifs >> pi[k];
    return pi;
}

// Fast exact-scan Regret-2 insertion of `rem` (K nodes) into partial tour `cur_pi` (length m = N - K)
// Maintains exact DAG order at every step; penalizes interval & budget violation smoothly, then verifies/repairs.
static bool regret2_recreate(const Ctx& ctx, const Vi& base_pi, const std::vector<int>& removed,
                             Vi& out_pi, EvalMetrics& out_m, Rng& r, double noise_amp, double bud_mult) {
    const int N = ctx.N;
    const i64 B = ctx.data.B;
    const u32* sr = ctx.SR.data();
    const int st = ctx.st;

    std::array<uint8_t, 512> is_rem; is_rem.fill(0);
    for (int u : removed) is_rem[u] = 1;

    // Build initial partial tour cur[1..m] (0-padded at 0 and m+1)
    Vi cur; cur.reserve(N + 2);
    cur.push_back(0);
    for (int k = 1; k <= N; ++k) if (!is_rem[base_pi[k]]) cur.push_back(base_pi[k]);
    cur.push_back(0);

    // Remaining nodes to insert
    Vi unp = removed;
    int m = int(cur.size()) - 2; // current placed count

    // Current partial cost, G, E
    auto calc_partial = [&](const Vi& c, int len, i64& cost, i64& G, i64& E, std::vector<i64>& pO, std::vector<i64>& pP) {
        pO[0] = 0; pP[0] = 0;
        cost = 0; G = 0; E = 0;
        i64 t = ctx.data.L0;
        for (int k = 1; k <= len; ++k) {
            int u = c[k];
            cost += ctx.Pi_[u] * t + ctx.Po_[u] * ctx.O_[u];
            t += ctx.O_[u];
            pO[k] = pO[k - 1] + ctx.O_[u];
            pP[k] = pP[k - 1] + ctx.Pi_[u];
            if (k > 1) { u32 pk = sr[c[k - 1] * st + u]; G += i64(pk >> 10U); E += i64(pk & 1023U); }
        }
    };

    std::vector<i64> pO(N + 2, 0), pP(N + 2, 0);
    i64 curC = 0, curG = 0, curE = 0;
    calc_partial(cur, m, curC, curG, curE, pO, pP);

    double iqg = 1.0 / max(10.0, ctx.Q_sum + double(curG) * 1e-3 + 60.0 * double(N - m));

    while (!unp.empty()) {
        // Compute ready subset among unp? No: we can insert ANY unp node u as long as we place it AFTER all placed anc[u] and BEFORE all placed desc[u]!
        //Wait: what if u has an unplaced ancestor a AND an unplaced descendant d? Inserting u before a is still valid because later a can be placed BEFORE u!
        // Only constraint: lo_u = max{k : cur[k] in anc[u]} + 1, hi_u = min{k : cur[k] in desc[u]}! (If lo_u > hi_u, cannot happen since cur is a valid partial topo order!)
        double best_regret = -1e100;
        int best_ui = -1, best_pos = -1;
        double best_u_f1 = -1e100;

        int rem_left = int(unp.size());
        i64 totP = pP[m];

        for (int ui = 0; ui < rem_left; ++ui) {
            int u = unp[ui];
            int lo = 1, hi = m + 1;
            if (ctx.has_dag) {
                const auto &au = ctx.anc[u], &du = ctx.desc[u];
                for (int k = 1; k <= m; ++k) {
                    int w = cur[k];
                    if (au.test(w)) lo = max(lo, k + 1);
                    if (du.test(w)) { hi = min(hi, k); break; } // first descendant gives tightest hi!
                }
            }
            if (lo > hi) return false;

            // Tighten search range around scaled [L[u], Rb[u]] if wide, keeping DAG feasibility
            int min_p = max(lo, ctx.L[u] - rem_left);
            int max_p = min(hi, ctx.Rb[u] + 1);
            if (min_p > max_p) { min_p = lo; max_p = hi; }

            double f1 = -1e100, f2 = -1e100;
            int p1 = min_p;

            i64 Ou = ctx.O_[u], Piu = ctx.Pi_[u], fix_out = ctx.Po_[u] * Ou;
            for (int p = min_p; p <= max_p; ++p) {
                int lv = cur[p - 1], rv = cur[p];
                i64 dC = (ctx.data.L0 + pO[p - 1]) * Piu + fix_out + Ou * (totP - pP[p - 1]);
                i64 dG = 0, dE = 0;
                if (lv > 0) { u32 pk = sr[lv * st + u]; dG += i64(pk >> 10U); dE += i64(pk & 1023U); }
                if (rv > 0) { u32 pk = sr[u * st + rv]; dG += i64(pk >> 10U); dE += i64(pk & 1023U); }
                if (lv > 0 && rv > 0) { u32 pk = sr[lv * st + rv]; dG -= i64(pk >> 10U); dE -= i64(pk & 1023U); }

                // Soft interval alignment penalty (scaled to final position)
                double est_pos = double(p) * (double(N) / double(m + 1));
                double ivp = 0.0;
                if (est_pos < double(ctx.L[u])) ivp = (double(ctx.L[u]) - est_pos) * 0.015;
                else if (est_pos > double(ctx.Rb[u])) ivp = (est_pos - double(ctx.Rb[u])) * 0.015;

                double sc = double(dG) * (1e-3 * iqg) - bud_mult * double(dC) * ctx.inv_B - double(dE) * 2e-6 - ivp;
                if (noise_amp > 0.0) sc += noise_amp * (r.dbl() - 0.5);

                if (sc > f1) { f2 = f1; f1 = sc; p1 = p; }
                else if (sc > f2) { f2 = sc; }
            }
            double reg = (f2 > -1e90) ? (f1 - f2) : (10.0 + f1);
            if (reg > best_regret || (reg == best_regret && f1 > best_u_f1)) {
                best_regret = reg; best_ui = ui; best_pos = p1; best_u_f1 = f1;
            }
        }

        if (best_ui < 0) return false;
        int u = unp[best_ui];
        unp[best_ui] = unp.back();
        unp.pop_back();

        cur.insert(cur.begin() + best_pos, u);
        ++m;
        // Incremental update of pO, pP from best_pos..m
        for (int k = best_pos; k <= m; ++k) {
            pO[k] = pO[k - 1] + ctx.O_[cur[k]];
            pP[k] = pP[k - 1] + ctx.Pi_[cur[k]];
        }
    }

    out_pi = std::move(cur);
    int vi = ctx.iv_viol(out_pi);
    out_m = ctx.eval_ex(out_pi);
    if (vi == 0 && out_m.cost <= B) return true;
    // Fast <= 6ms repair if slightly infeasible in interval or budget
    if (vi <= max(6, N / 15) && out_m.cost <= B + B / 20) {
        return ctx.repair_feas(out_pi, out_m, r, 0.006);
    }
    return false;
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::fprintf(stderr, "Usage: %s <instance.in> <v06_tour.sol>\n", argv[0]);
        return 1;
    }
    ProblemData data = read_instance_file(argv[1]);
    Vi pi0 = read_tour_file(argv[2], data.N);
    Ctx ctx(data); ctx.preprocess();
    EvalMetrics m0 = ctx.eval_ex(pi0);
    ctx.rebuild_candidates(double(m0.G_int) * 1e-3);
    double base_pts = calc_points(data, m0);

    Rng r(0x20262291CAFEBEEFULL);
    const int N = data.N;
    Vi bpi = pi0;
    EvalMetrics bm = m0;

    auto t0 = std::chrono::steady_clock::now();
    const double cap_ms = 300.0; // 300ms ALNS budget on top of converged v06 tour
    int iters = 0, valid_cnt = 0, imp_raw = 0, imp_pol = 0, basin_jumps = 0;

    // Precompute weak edges helper
    auto pick_destroy = [&](const Vi& pi, int dtype, int K) -> std::vector<int> {
        std::vector<int> rem; rem.reserve(K);
        std::array<uint8_t, 512> mk; mk.fill(0);
        double iqg = 1.0 / max(10.0, ctx.Q_sum + double(bm.G_int) * 1e-3);
        if (dtype == 0) {
            // Worst-Edge Removal: pick weakest edges with randomized noise
            std::vector<std::pair<double, int>> we; we.reserve(N);
            for (int k = 1; k < N; ++k) we.push_back({ctx.ew(pi[k], pi[k + 1], iqg) + 0.0005 * r.dbl(), k});
            std::sort(we.begin(), we.end());
            for (auto& kv : we) {
                if (int(rem.size()) >= K) break;
                int u = pi[kv.second], v = pi[kv.second + 1];
                if (ctx.L[u] < ctx.Rb[u] && !mk[u]) { mk[u] = 1; rem.push_back(u); }
                if (int(rem.size()) < K && ctx.L[v] < ctx.Rb[v] && !mk[v]) { mk[v] = 1; rem.push_back(v); }
            }
        } else if (dtype == 1) {
            // Smith-Band Related Removal: pick a seed position, remove K nodes within +/-40 window
            int c = r.rng(1, N);
            int lo = max(1, c - 35), hi = min(N, c + 35);
            std::vector<std::pair<double, int>> cand;
            for (int p = lo; p <= hi; ++p) {
                int u = pi[p];
                if (ctx.L[u] == ctx.Rb[u]) continue;
                double w = (p > 1 ? ctx.ew(pi[p - 1], u, iqg) : 0.0) + (p < N ? ctx.ew(u, pi[p + 1], iqg) : 0.0);
                cand.push_back({w + 0.001 * r.dbl(), u});
            }
            std::sort(cand.begin(), cand.end());
            for (int i = 0; i < min<int>(K, int(cand.size())); ++i) rem.push_back(cand[i].second);
        } else {
            // Multi-Cluster Weak Removal: 2-3 small weak clusters of size 6-10
            std::vector<std::pair<double, int>> we; we.reserve(N);
            for (int k = 1; k < N; ++k) we.push_back({ctx.ew(pi[k], pi[k + 1], iqg) + 0.0008 * r.dbl(), k});
            std::sort(we.begin(), we.end());
            int ncl = 3, per = max(4, K / ncl);
            for (auto& kv : we) {
                if (int(rem.size()) >= K) break;
                int p0 = clamp(kv.second - per / 2, 1, N - per + 1);
                if (mk[pi[kv.second]]) continue;
                for (int d = 0; d < per && int(rem.size()) < K; ++d) {
                    int u = pi[p0 + d];
                    if (ctx.L[u] < ctx.Rb[u] && !mk[u]) { mk[u] = 1; rem.push_back(u); }
                }
            }
        }
        return rem;
    };

    double bud_m = (ctx.rho_B >= 0.90) ? 1.5 : 1.05;
    while (std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() < cap_ms) {
        int dtype = iters % 3;
        int K = r.rng(15, 30);
        auto rem = pick_destroy(bpi, dtype, K);
        if (int(rem.size()) < 6) { ++iters; continue; }

        Vi cpi; EvalMetrics cm;
        ++iters;
        double noise = (iters % 4 == 0) ? 0.0 : 0.0004;
        if (regret2_recreate(ctx, bpi, rem, cpi, cm, r, noise, bud_m)) {
            ++valid_cnt;
            if (cm.F > bm.F + 1e-12 && ctx.verify_valid(cpi)) {
                ++imp_raw; bm = cm; bpi = cpi;
            }
            // Polish any near-competitive recreated tour (within 0.015 of bm.F) to test basin jump!
            if (cm.F > bm.F - 0.015) {
                ++basin_jumps;
                EvalMetrics pm = cm;
                ctx.polish(cpi, pm);
                if (pm.cost <= data.B && pm.F > bm.F + 1e-12 && ctx.verify_valid(cpi)) {
                    ++imp_pol; bm = pm; bpi = std::move(cpi);
                }
            }
        }
    }

    double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    double fin_pts = calc_points(data, bm);
    std::printf("%s | v06=%.5f -> ALNS=%.5f (dPts=%+8.5f) | it=%3d (%.2fms/it) | valid=%3d near=%3d impRaw=%2d impPol=%2d | ok=%d\n",
                argv[1], base_pts, fin_pts, fin_pts - base_pts,
                iters, ms / max(1, iters), valid_cnt, basin_jumps, imp_raw, imp_pol, int(ctx.verify_valid(bpi)));
    return 0;
}
