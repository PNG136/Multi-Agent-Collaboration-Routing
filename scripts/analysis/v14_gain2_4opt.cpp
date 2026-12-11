// Diagnostic Check 2: Exact O(N^2) Full-Matrix Interleaving 2-Exchange 4-Opt (Gain2-4Opt)
// Modes: (2a) Pure Improving (Gain2-4Opt + polish to convergence)
//        (2b) Iterated Gain2-4Opt Kick + Fast Polish (2.0s)
// Usage: v14_gain2_4opt.exe <inst_file> <tour_file> [kick_sec=2.0]
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <vector>

#include "../../src/input.hpp"
#include "../../src/solver.hpp"

using namespace solver_detail;

static double score_points(const ProblemData& data, const EvalMetrics& em, double Q_sum) {
    double U = Q_sum + 100.0 * double(data.N - 1);
    return (100.0 / U) * std::exp(em.F);
}

// Directed 4-Opt: A B C D E -> A D C B E, cut indices 0 <= i < j < k < l <= N
// B = [i+1..j], C = [j+1..k], D = [k+1..l]
static inline i64 adcb_dC(const StateAux& aux, int i, int j, int k, int l) noexcept {
    i64 OB = aux.pO[j] - aux.pO[i], PB = aux.pP[j] - aux.pP[i];
    i64 OC = aux.pO[k] - aux.pO[j], PC = aux.pP[k] - aux.pP[j];
    i64 OD = aux.pO[l] - aux.pO[k], PD = aux.pP[l] - aux.pP[k];
    return (OD - OB) * PC + OC * (PB - PD) + (OD * PB - OB * PD);
}

static inline void adcb_dGE(const Ctx& ctx, const Vi& pi, int i, int j, int k, int l, i64& dG, i64& dE) noexcept {
    const u32* sr = ctx.SR.data();
    const int st = ctx.st;
    u32 x1 = sr[pi[i] * st + pi[k + 1]], x2 = sr[pi[l] * st + pi[j + 1]];
    u32 x3 = sr[pi[k] * st + pi[i + 1]], x4 = sr[pi[j] * st + pi[l + 1]];
    u32 y1 = sr[pi[i] * st + pi[i + 1]], y2 = sr[pi[j] * st + pi[j + 1]];
    u32 y3 = sr[pi[k] * st + pi[k + 1]], y4 = sr[pi[l] * st + pi[l + 1]];
    dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U))
       - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
    dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U))
       - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
}

static inline bool feas_adcb(const Ctx& ctx, const Vi& pi, int i, int j, int k, int l) noexcept {
    const int LB = j - i, LD = l - k;
    const int dD = i - k;       // D moves left by (k - i)
    const int dB = l - j;       // B moves right by (l - j)
    const int dC_p = LD - LB;   // C shifts by (LD - LB)
    const int *Lp = ctx.L.data(), *Rp = ctx.Rb.data();
    for (int t = k + 1; t <= l; ++t) if (t + dD < Lp[pi[t]]) return false;
    for (int t = i + 1; t <= j; ++t) if (t + dB > Rp[pi[t]]) return false;
    if (dC_p > 0) { for (int t = j + 1; t <= k; ++t) if (t + dC_p > Rp[pi[t]]) return false; }
    else if (dC_p < 0) { for (int t = j + 1; t <= k; ++t) if (t + dC_p < Lp[pi[t]]) return false; }
    if (ctx.has_dag) {
        Bs dB_bs;
        for (int t = i + 1; t <= j; ++t) dB_bs |= ctx.desc[pi[t]];
        for (int t = j + 1; t <= l; ++t) if (dB_bs.test(pi[t])) return false;
        Bs dC_bs;
        for (int t = j + 1; t <= k; ++t) dC_bs |= ctx.desc[pi[t]];
        for (int t = k + 1; t <= l; ++t) if (dC_bs.test(pi[t])) return false;
    }
    return true;
}

static inline void apply_adcb(const Ctx& ctx, StateAux& aux, Vi& pi, int i, int j, int k, int l) noexcept {
    int buf[512];
    int p = 0;
    for (int t = k + 1; t <= l; ++t) buf[p++] = pi[t];
    for (int t = j + 1; t <= k; ++t) buf[p++] = pi[t];
    for (int t = i + 1; t <= j; ++t) buf[p++] = pi[t];
    for (int t = 0; t < p; ++t) pi[i + 1 + t] = buf[t];
    aux.rebuild(i + 1, l, pi, ctx.O_, ctx.Pi_);
}

struct Pair2 {
    double g;
    int16_t p, q;
};

struct Move4 {
    double dF;
    int16_t i, j, k, l;
};

static std::vector<Move4> find_top_gain2_4opt(
    const Ctx& ctx, const Vi& pi, const StateAux& aux, const EvalMetrics& cur,
    int M_top, int keep_moves, bool only_improving, double& scan_ms
) {
    const double t0 = ctx.elap();
    const int N = ctx.N, st = ctx.st;
    const i64 B = ctx.data.B;
    const u32* sr = ctx.SR.data();
    const double iqg = 1.0 / std::max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
    const double ks = 1e-3 * iqg, kr = 2e-6;

    // Precompute ew_mat[u * st + v] once per scan (fast linear pass, 0.2ms) or compute inline
    double cur_e[512];
    cur_e[0] = 0.0; cur_e[N] = 0.0;
    for (int p = 1; p < N; ++p) {
        u32 pk = sr[pi[p] * st + pi[p + 1]];
        cur_e[p] = double(pk >> 10U) * ks - double(pk & 1023U) * kr;
    }

    static std::vector<Pair2> pairs;
    pairs.clear();
    pairs.reserve(std::size_t(N) * std::size_t(N) / 2);

    for (int p = 0; p <= N - 2; ++p) {
        int up = pi[p], vp = pi[p + 1];
        const u32* row_up = sr + up * st;
        double cep = cur_e[p];
        for (int q = p + 2; q <= N; ++q) {
            int uq = pi[q], vq = pi[q + 1];
            double w1 = 0.0, w2 = 0.0;
            if (up && vq) { u32 pk = row_up[vq]; w1 = double(pk >> 10U) * ks - double(pk & 1023U) * kr; }
            if (uq && vp) { u32 pk = sr[uq * st + vp]; w2 = double(pk >> 10U) * ks - double(pk & 1023U) * kr; }
            double g2 = (w1 + w2) - cep - cur_e[q];
            pairs.push_back({g2, int16_t(p), int16_t(q)});
        }
    }

    int M = std::min<int>(M_top, int(pairs.size()));
    std::nth_element(pairs.begin(), pairs.begin() + M, pairs.end(),
                     [](const Pair2& a, const Pair2& b) { return a.g > b.g; });
    pairs.resize(std::size_t(M));
    std::sort(pairs.begin(), pairs.end(), [](const Pair2& a, const Pair2& b) { return a.g > b.g; });

    std::vector<Move4> best;
    best.reserve(std::size_t(keep_moves) + 4);
    double floor_dF = only_improving ? 1e-12 : -1e100;

    for (int a = 0; a < M; ++a) {
        int p1 = pairs[a].p, q1 = pairs[a].q;
        for (int b = a + 1; b < M; ++b) {
            int p2 = pairs[b].p, q2 = pairs[b].q;
            int i, j, k, l;
            if (p1 < p2 && p2 < q1 && q1 < q2) { i = p1; j = p2; k = q1; l = q2; }
            else if (p2 < p1 && p1 < q2 && q2 < q1) { i = p2; j = p1; k = q2; l = q1; }
            else continue;

            i64 dC = adcb_dC(aux, i, j, k, l);
            if (cur.cost + dC > B) continue;
            i64 dG = 0, dE = 0;
            adcb_dGE(ctx, pi, i, j, k, l, dG, dE);
            double nF = ctx.calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
            double dF = nF - cur.F;
            if (dF <= floor_dF) continue;
            if (!feas_adcb(ctx, pi, i, j, k, l)) continue;

            best.push_back({dF, int16_t(i), int16_t(j), int16_t(k), int16_t(l)});
            if (int(best.size()) > keep_moves * 2) {
                std::sort(best.begin(), best.end(), [](const Move4& x, const Move4& y) { return x.dF > y.dF; });
                best.resize(std::size_t(keep_moves));
                if (!only_improving) floor_dF = best.back().dF;
                else floor_dF = std::max(1e-12, best.back().dF);
            }
        }
    }
    std::sort(best.begin(), best.end(), [](const Move4& x, const Move4& y) { return x.dF > y.dF; });
    if (int(best.size()) > keep_moves) best.resize(std::size_t(keep_moves));
    scan_ms = (ctx.elap() - t0) * 1000.0;
    return best;
}

int main(int argc, char** argv) {
    if (argc < 3) return 1;
    if (!std::freopen(argv[1], "rb", stdin)) return 2;
    double kick_sec = (argc >= 4) ? std::atof(argv[3]) : 2.0;

    ProblemData data = read_input();
    Ctx ctx(data);
    ctx.preprocess();

    Vi pi(data.N + 2, 0);
    {
        std::ifstream fin(argv[2]);
        for (int k = 1; k <= data.N; ++k) fin >> pi[k];
    }
    if (!ctx.verify_valid(pi)) {
        std::fprintf(stderr, "Initial tour INVALID!\n");
        return 3;
    }

    EvalMetrics m0 = ctx.eval_ex(pi);
    double pts0 = score_points(data, m0, ctx.Q_sum);

    // (2a) Pure Improving: Gain2-4Opt + polish to convergence
    EvalMetrics cur = m0;
    StateAux aux; aux.init(pi, ctx.O_, ctx.Pi_, ctx.N);
    int moves_2a = 0, scans = 0;
    double sum_scan_ms = 0.0;
    while (ctx.elap() < TL - 2.3) {
        double sms = 0.0;
        auto mvs = find_top_gain2_4opt(ctx, pi, aux, cur, 600, 1, true, sms);
        ++scans; sum_scan_ms += sms;
        if (mvs.empty()) break;
        const auto& mv = mvs[0];
        apply_adcb(ctx, aux, pi, mv.i, mv.j, mv.k, mv.l);
        assert(ctx.verify_valid(pi));
        cur = ctx.eval_ex(pi);
        ++moves_2a;
        ctx.polish(pi, cur);
        aux.rebuild(1, ctx.N, pi, ctx.O_, ctx.Pi_);
    }
    assert(ctx.verify_valid(pi));
    EvalMetrics m2a = ctx.eval_ex(pi);
    double pts2a = score_points(data, m2a, ctx.Q_sum);

    // (2b) Iterated Gain2-4Opt Kick + Fast Polish (kick_sec = 2.0s)
    Vi bpi = pi;
    EvalMetrics bm = m2a;
    double t_2b_end = std::min(TL - 0.15, ctx.elap() + kick_sec);
    Rng r(0x20264097BEEFULL);
    int kicks_2b = 0, imps_2b = 0, stagn = 0;
    while (ctx.elap() < t_2b_end) {
        double sms = 0.0;
        auto mvs = find_top_gain2_4opt(ctx, pi, aux, cur, 600, 12, false, sms);
        ++scans; sum_scan_ms += sms;
        if (mvs.empty()) break;
        int pick = (mvs[0].dF > 1e-12) ? 0 : int(r.u(u32(std::min<int>(8, int(mvs.size())))));
        const auto& mv = mvs[pick];
        apply_adcb(ctx, aux, pi, mv.i, mv.j, mv.k, mv.l);
        assert(ctx.verify_valid(pi));
        cur = ctx.eval_ex(pi);
        ++kicks_2b;
        ctx.polish(pi, cur);
        aux.rebuild(1, ctx.N, pi, ctx.O_, ctx.Pi_);
        if (cur.F > bm.F + 1e-12 && cur.cost <= data.B && ctx.verify_valid(pi)) {
            bm = cur; bpi = pi; ++imps_2b; stagn = 0;
        } else {
            ++stagn;
            if (stagn >= 3 || cur.F < bm.F - 0.012) {
                pi = bpi; cur = bm; aux.rebuild(1, ctx.N, pi, ctx.O_, ctx.Pi_); stagn = 0;
            }
        }
    }
    assert(ctx.verify_valid(bpi));
    EvalMetrics m2b = ctx.eval_ex(bpi);
    double pts2b = score_points(data, m2b, ctx.Q_sum);

    std::printf("pts0=%.6f ms_scan=%.2f m2a=%d pts2a=%.6f d2a=%+.6f kicks=%d imps2b=%d pts2b=%.6f d2b=%+.6f valid=1\n",
                pts0, (scans > 0 ? sum_scan_ms / scans : 0.0),
                moves_2a, pts2a, pts2a - pts0,
                kicks_2b, imps_2b, pts2b, pts2b - pts0);
    return 0;
}
