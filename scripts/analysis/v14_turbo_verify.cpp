#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

#include "../../src/input.hpp"
#include "../../src/solver.hpp"

using namespace solver_detail;

int main() {
    // 1. Verify clzll Fast Metropolis distribution (10M samples)
    {
        double log_f[256];
        for (int i = 0; i < 256; ++i)
            log_f[i] = std::log(1.0 + (double(i) + 0.5) / 256.0) - 0.6931471805599453;

        Rng r(0x123456789ABCDEF0ULL);
        const int NS = 10000000;
        double sum = 0.0, sum2 = 0.0;
        int tail_cnt[5] = {0};
        const double thr[5] = {-1.0, -3.0, -6.0, -9.0, -11.5};
        for (int s = 0; s < NS; ++s) {
            u64 z = r.next_u64() | 1ULL;
            int lz = __builtin_clzll(z);
            int idx = (lz < 63) ? int((z << (lz + 1)) >> 56) : 0;
            double v = double(lz) * (-0.6931471805599453) + log_f[idx];
            sum += v;
            sum2 += v * v;
            for (int t = 0; t < 5; ++t) if (v < thr[t]) ++tail_cnt[t];
        }
        double mean = sum / NS;
        double var = sum2 / NS - mean * mean;
        std::printf("[VERIFY clzll] mean=%.6f (exp -1.0) var=%.6f (exp 1.0)\n", mean, var);
        assert(std::abs(mean + 1.0) < 0.002);
        assert(std::abs(var - 1.0) < 0.005);
        for (int t = 0; t < 5; ++t) {
            double emp = double(tail_cnt[t]) / NS;
            double ex = std::exp(thr[t]);
            double se = std::sqrt(ex * (1.0 - ex) / double(NS));
            double zscore = std::abs(emp - ex) / se;
            std::printf("  tail(x=%.1f): cnt=%d emp=%.6e exact=%.6e z=%.2f\n", thr[t], tail_cnt[t], emp, ex, zscore);
            std::fflush(stdout);
            assert(zscore < 4.5);
        }
    }

    // 2. Verify is_str incremental maintenance for rot, swp, 4opt AND fopt_dC/dGE/feas_4opt on real input
    ProblemData data = read_input();
    Ctx ctx(data);
    ctx.preprocess();
    Rng r(0xDEADBEEF1234ULL);
    Vi pi = ctx.build_c(0, r);
    int N = ctx.N;
    int st = ctx.st;
    const u32* sr = ctx.SR.data();
    const i64* O_p = ctx.O_;
    const i64* Pi_p = ctx.Pi_;

    int pi_a[512] = {0}, pos_a[512] = {0};
    i64 pO_a[512] = {0}, pP_a[512] = {0};
    uint8_t is_str[512] = {0};
    for (int t = 1; t <= N; ++t) pi_a[t] = pi[t];
    auto reb = [&](int lo, int hi) {
        for (int t = lo; t <= hi; ++t) {
            int w = pi_a[t];
            pos_a[w] = t;
            pO_a[t] = pO_a[t - 1] + O_p[w];
            pP_a[t] = pP_a[t - 1] + Pi_p[w];
        }
    };
    reb(1, N);

    EvalMetrics cur = ctx.eval_ex(pi);
    double iqg = 1.0 / std::max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
    double tw = 0.0;
    {
        double ws[512], ev[512];
        int m = N - 1;
        for (int k = 1; k < N; ++k) { ws[k - 1] = ev[k] = ctx.ew(pi_a[k], pi_a[k + 1], iqg); }
        int q = (m * 3) / 10;
        std::nth_element(ws, ws + q, ws + m);
        tw = ws[q];
        for (int k = 1; k < N; ++k) is_str[k] = uint8_t(ev[k] > tw);
    }
    auto upd_str = [&](int k) {
        if (k >= 1 && k < N) is_str[k] = uint8_t(ctx.ew(pi_a[k], pi_a[k + 1], iqg) > tw);
    };

    auto check_all = [&]() {
        for (int t = 1; t <= N; ++t) pi[t] = pi_a[t];
        EvalMetrics ex = ctx.eval_ex(pi);
        assert(ex.cost == cur.cost);
        assert(ex.G_int == cur.G_int);
        assert(ex.E_int == cur.E_int);
        i64 so = 0, sp = 0;
        for (int t = 1; t <= N; ++t) {
            assert(pos_a[pi_a[t]] == t);
            so += O_p[pi_a[t]]; sp += Pi_p[pi_a[t]];
            assert(pO_a[t] == so && pP_a[t] == sp);
        }
        for (int k = 1; k < N; ++k) {
            uint8_t exp_s = uint8_t(ctx.ew(pi_a[k], pi_a[k + 1], iqg) > tw);
            if (is_str[k] != exp_s) {
                std::fprintf(stderr, "is_str mismatch at k=%d: got=%d exp=%d\n", k, is_str[k], exp_s);
                std::abort();
            }
        }
    };

    int n_rot = 0, n_swp = 0, n_4opt = 0;
    for (int step = 0; step < 3000; ++step) {
        int ty = int(r.u(3));
        if (ty == 0) {
            int i = r.rng(0, N - 2), j = r.rng(i + 1, N - 1), k = r.rng(j + 1, N);
            i64 OX = pO_a[j] - pO_a[i], PX = pP_a[j] - pP_a[i];
            i64 OY = pO_a[k] - pO_a[j], PY = pP_a[k] - pP_a[j];
            i64 dC = OY * PX - OX * PY;
            i64 dG = 0, dE = 0;
            sr_diff3(sr, st, pi_a[i], pi_a[j + 1], pi_a[k], pi_a[i + 1], pi_a[j], pi_a[k + 1],
                     pi_a[i], pi_a[i + 1], pi_a[j], pi_a[j + 1], pi_a[k], pi_a[k + 1], dG, dE);
            std::rotate(pi_a + i + 1, pi_a + j + 1, pi_a + k + 1);
            reb(i + 1, k);
            std::rotate(is_str + i + 1, is_str + j + 1, is_str + k + 1);
            upd_str(i); upd_str(i + (k - j)); upd_str(k);
            cur.cost += dC; cur.G_int += dG; cur.E_int += dE;
            ++n_rot;
        } else if (ty == 1) {
            int a = r.rng(1, N - 2), b = r.rng(a + 2, N);
            int u = pi_a[a], v = pi_a[b];
            i64 mO = pO_a[b - 1] - pO_a[a], mP = pP_a[b - 1] - pP_a[a];
            i64 dC = (O_p[v] - O_p[u]) * mP + mO * (Pi_p[u] - Pi_p[v]) + (O_p[v] * Pi_p[u] - O_p[u] * Pi_p[v]);
            u32 x1 = sr[pi_a[a - 1] * st + v], x2 = sr[v * st + pi_a[a + 1]], x3 = sr[pi_a[b - 1] * st + u], x4 = sr[u * st + pi_a[b + 1]];
            u32 y1 = sr[pi_a[a - 1] * st + u], y2 = sr[u * st + pi_a[a + 1]], y3 = sr[pi_a[b - 1] * st + v], y4 = sr[v * st + pi_a[b + 1]];
            i64 dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
            i64 dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
            pi_a[a] = v; pi_a[b] = u; pos_a[v] = a; pos_a[u] = b;
            i64 dO = O_p[v] - O_p[u], dP = Pi_p[v] - Pi_p[u];
            for (int t = a; t < b; ++t) { pO_a[t] += dO; pP_a[t] += dP; }
            upd_str(a - 1); upd_str(a); upd_str(b - 1); upd_str(b);
            cur.cost += dC; cur.G_int += dG; cur.E_int += dE;
            ++n_swp;
        } else {
            int L1 = r.rng(2, 12), L2 = r.rng(2, 12);
            int a1 = r.rng(1, N - L1 - L2 - 1), b1 = a1 + L1 - 1;
            int a2 = r.rng(b1 + 2, N - L2 + 1), b2 = a2 + L2 - 1;
            i64 OX = pO_a[b1] - pO_a[a1 - 1], PX = pP_a[b1] - pP_a[a1 - 1];
            i64 OM = pO_a[a2 - 1] - pO_a[b1], PM = pP_a[a2 - 1] - pP_a[b1];
            i64 OY = pO_a[b2] - pO_a[a2 - 1], PY = pP_a[b2] - pP_a[a2 - 1];
            i64 dC = (OY - OX) * PM + OM * (PX - PY) + (OY * PX - OX * PY);
            u32 x1 = sr[pi_a[a1 - 1] * st + pi_a[a2]], x2 = sr[pi_a[b2] * st + pi_a[b1 + 1]];
            u32 x3 = sr[pi_a[a2 - 1] * st + pi_a[a1]], x4 = sr[pi_a[b1] * st + pi_a[b2 + 1]];
            u32 y1 = sr[pi_a[a1 - 1] * st + pi_a[a1]], y2 = sr[pi_a[b1] * st + pi_a[b1 + 1]];
            u32 y3 = sr[pi_a[a2 - 1] * st + pi_a[a2]], y4 = sr[pi_a[b2] * st + pi_a[b2 + 1]];
            i64 dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
            i64 dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
            int pbuf[512]; uint8_t sbuf[512]; int p = 0;
            for (int t = a2; t <= b2; ++t) { pbuf[p] = pi_a[t]; sbuf[p] = is_str[t]; ++p; }
            for (int t = b1 + 1; t < a2; ++t) { pbuf[p] = pi_a[t]; sbuf[p] = is_str[t]; ++p; }
            for (int t = a1; t <= b1; ++t) { pbuf[p] = pi_a[t]; sbuf[p] = is_str[t]; ++p; }
            for (int i = 0; i < p; ++i) { pi_a[a1 + i] = pbuf[i]; is_str[a1 + i] = sbuf[i]; }
            reb(a1, b2);
            upd_str(a1 - 1); upd_str(a1 + L2 - 1); upd_str(b2 - L1); upd_str(b2);
            cur.cost += dC; cur.G_int += dG; cur.E_int += dE;
            ++n_4opt;
        }
        check_all();
    }
    std::printf("[VERIFY invariants] 100%% PASS over %d rot + %d swp + %d 4opt moves (N=%d)\n", n_rot, n_swp, n_4opt, N);
    return 0;
}
