#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "../../src/input.hpp"
#include "../../src/solver.hpp"

using namespace solver_detail;

static double exact_points(const ProblemData& data, const Vi& pi) {
    const int N = data.N, st = N + 1;
    __int128 cost = 0;
    i64 T = data.L0;
    for (int k = 1; k <= N; ++k) {
        int a = pi[k];
        cost += __int128(data.p_in[a]) * __int128(T) + __int128(data.p_out[a]) * __int128(data.O[a]);
        T += data.O[a];
    }
    if (cost > __int128(data.B)) return 0.0;
    double Q_sum = 0.0;
    for (int i = 1; i <= N; ++i) Q_sum += data.Q[i];
    double G = 0.0, E = 0.0;
    for (int k = 1; k < N; ++k) {
        int flat = pi[k] * st + pi[k + 1];
        G += data.S[flat];
        E += data.R[flat];
    }
    double U = Q_sum + 100.0 * double(N - 1);
    double qual = (U > 0.0) ? ((Q_sum + G) / U) : 1.0;
    return 100.0 * qual * std::exp(-double(cost) / double(data.B)) * std::exp(-0.002 * E);
}

static Vi read_tour(const std::string& path, int N) {
    std::ifstream fin(path);
    if (!fin) {
        std::cerr << "ERROR: cannot open tour file " << path << "\n";
        std::exit(2);
    }
    Vi pi(N + 2, 0);
    for (int k = 1; k <= N; ++k) {
        if (!(fin >> pi[k])) {
            std::cerr << "ERROR: short tour file " << path << " at " << k << "\n";
            std::exit(2);
        }
    }
    return pi;
}

struct CorridorRes {
    Vi pi;
    EvalMetrics em;
    double ms = 0.0;
    bool improved = false;
};

static CorridorRes run_corridor_pass(const ProblemData& data, const Ctx& ctx, const Vi& pi_star, int R_cor, int W) {
    auto t0 = std::chrono::steady_clock::now();
    const int N = data.N;
    const int R = std::min(R_cor, std::min(28, std::max(1, N - 1)));
    const int win_len = 2 * R + 1;
    const int st = ctx.st;
    const u32* sr = ctx.SR.data();
    const i64 B = data.B;

    CorridorRes res;
    res.pi = pi_star;
    res.em = ctx.eval_ex(pi_star);

    // Precompute suffix exact (C, G, E) of pi_star
    std::vector<i64> pref_T_star(N + 2, 0);
    pref_T_star[0] = data.L0;
    for (int p = 1; p <= N; ++p) pref_T_star[p] = pref_T_star[p - 1] + ctx.O_[pi_star[p]];

    std::vector<i64> tail_C(N + 3, 0), tail_G(N + 3, 0), tail_E(N + 3, 0);
    for (int p = N; p >= 1; --p) {
        int u = pi_star[p];
        tail_C[p] = ctx.Pi_[u] * pref_T_star[p - 1] + ctx.Po_[u] * ctx.O_[u] + tail_C[p + 1];
        if (p < N) {
            u32 pk = sr[u * st + pi_star[p + 1]];
            tail_G[p] = i64(pk >> 10U) + tail_G[p + 1];
            tail_E[p] = i64(pk & 1023U) + tail_E[p + 1];
        }
    }

    // Precompute valid_win_mask[k] and DAG req_mask[k][j]
    std::vector<u64> valid_win_mask(N + 1, 0ULL);
    std::vector<std::array<u64, 64>> req_mask(N + 1);
    for (int k = 1; k <= N; ++k) {
        req_mask[k].fill(0ULL);
        int base = k - R;
        u64 vm = 0ULL;
        for (int j = 0; j < win_len; ++j) {
            int p = base + j;
            if (p >= 1 && p <= N) {
                vm |= (1ULL << j);
                if (ctx.has_dag) {
                    int u = pi_star[p];
                    u64 rm = 0ULL;
                    for (int j2 = 0; j2 < j; ++j2) {
                        int p2 = base + j2;
                        if (p2 >= 1 && ctx.anc[u].test(pi_star[p2])) rm |= (1ULL << j2);
                    }
                    req_mask[k][j] = rm;
                }
            }
        }
        valid_win_mask[k] = vm;
    }

    struct CState {
        u64 mask;
        i64 pref_C, pref_T, pref_G, pref_E;
        int16_t last;
        uint8_t is_star;
    };
    struct CCand {
        int si;
        int16_t u;
        uint8_t j;
        uint8_t is_star;
        u64 next_mask;
        i64 nC, nT, nG, nE;
        double sc;
    };

    // Initial mask at k=1: positions p <= 0 (j = 0..R-1) are already placed
    u64 init_mask = 0ULL;
    for (int j = 0; j < R; ++j) init_mask |= (1ULL << j);

    std::vector<CState> cb, nb;
    cb.reserve(W);
    nb.reserve(W);
    cb.push_back({init_mask, 0, data.L0, 0, 0, 0, 1});

    Vi bp((N + 1) * W, -1);
    std::vector<int16_t> bn((N + 1) * W, 0);

    std::vector<CCand> cands;
    cands.reserve(std::size_t(W) * std::size_t(R + 4));

    int ht_sz = 1;
    while (ht_sz < W * 4) ht_sz <<= 1;
    const u32 ht_mask = u32(ht_sz - 1);
    std::vector<u64> htk(ht_sz, 0ULL);
    std::vector<int> htt(ht_sz, 0);
    std::vector<uint8_t> htcnt(ht_sz, 0);
    std::vector<i64> htminC(ht_sz, 0);
    int hts = 0;

    for (int k = 1; k <= N; ++k) {
        const int base = k - R;
        const u64 vm = valid_win_mask[k];
        const int tail_start = k + R + 1;
        const int tail_u = (tail_start <= N) ? pi_star[tail_start] : 0;
        const i64 tC = (tail_start <= N) ? tail_C[tail_start] : 0;
        const i64 tG = (tail_start <= N) ? tail_G[tail_start] : 0;
        const i64 tE = (tail_start <= N) ? tail_E[tail_start] : 0;
        const int lim_d = std::min(N, k + R - 1);
        const int span = lim_d - k;

        cands.clear();
        for (int si = 0; si < int(cb.size()); ++si) {
            const CState& stt = cb[si];
            const u64 um0 = vm & (~stt.mask);
            if (um0 == 0ULL) continue;

            // Exact Hall check on [k, min(N, k+R-1)]
            int rcnt[32] = {0};
            bool dead = false;
            u64 um_scan = um0;
            while (um_scan) {
                int b = __builtin_ctzll(um_scan);
                um_scan &= um_scan - 1ULL;
                int v = pi_star[base + b];
                int rv = ctx.Rb[v];
                if (rv < k) { dead = true; break; }
                if (rv <= lim_d) ++rcnt[rv - k];
            }
            if (dead) continue;
            int dc = N;
            for (int off = 0, c = 0; off <= span; ++off) {
                c += rcnt[off];
                if (c > off + 1) { dead = true; break; }
                if (c == off + 1) { dc = k + off; break; }
            }
            if (dead) continue;

            // Left corridor boundary forced check: bit 0 is p = k - R
            u64 cand_bits = (um0 & 1ULL) ? 1ULL : um0;
            while (cand_bits) {
                int j = __builtin_ctzll(cand_bits);
                cand_bits &= cand_bits - 1ULL;
                int u = pi_star[base + j];
                if (ctx.L[u] > k || ctx.Rb[u] < k || ctx.Rb[u] > dc) continue;
                if (ctx.has_dag && ((stt.mask & req_mask[k][j]) != req_mask[k][j])) continue;

                i64 nC = stt.pref_C + ctx.Pi_[u] * stt.pref_T + ctx.Po_[u] * ctx.O_[u];
                i64 nT = stt.pref_T + ctx.O_[u];
                i64 nG = stt.pref_G, nE = stt.pref_E;
                if (stt.last > 0) {
                    u32 pk = sr[stt.last * st + u];
                    nG += i64(pk >> 10U);
                    nE += i64(pk & 1023U);
                }

                // Exact suffix completion in pi_star order (<= R remaining bits in window + O(1) fixed tail)
                i64 cC = nC, cT = nT, cG = nG, cE = nE;
                int prev = u;
                u64 rem_win = um0 ^ (1ULL << j);
                int pos_c = k;
                bool comp_iv_ok = true;
                while (rem_win) {
                    int b = __builtin_ctzll(rem_win);
                    rem_win &= rem_win - 1ULL;
                    int v = pi_star[base + b];
                    ++pos_c;
                    if (pos_c < ctx.L[v] || pos_c > ctx.Rb[v]) comp_iv_ok = false;
                    cC += ctx.Pi_[v] * cT + ctx.Po_[v] * ctx.O_[v];
                    cT += ctx.O_[v];
                    u32 pk = sr[prev * st + v];
                    cG += i64(pk >> 10U);
                    cE += i64(pk & 1023U);
                    prev = v;
                }
                if (tail_u > 0) {
                    u32 pk = sr[prev * st + tail_u];
                    cG += i64(pk >> 10U) + tG;
                    cE += i64(pk & 1023U) + tE;
                    cC += tC;
                }

                double comp_F = ctx.calc_F(cC, cG, cE);
                double bp_pen = (cC > B) ? (15.0 * double(cC - B) * ctx.inv_B + 0.002) : 0.0;
                double sc = comp_F - bp_pen;

                // Early harvest if exact completion is strictly valid & improves incumbent
                if (comp_iv_ok && cC <= B && comp_F > res.em.F + 1e-12) {
                    Vi cand_pi(N + 2, 0);
                    cand_pi[k] = u;
                    int ci = si;
                    bool ok = true;
                    for (int p2 = k - 1; p2 >= 1; --p2) {
                        if (ci < 0 || ci >= W) { ok = false; break; }
                        cand_pi[p2] = bn[p2 * W + ci];
                        ci = bp[p2 * W + ci];
                    }
                    if (ok) {
                        int pc = k;
                        u64 rw2 = um0 ^ (1ULL << j);
                        while (rw2) {
                            int b = __builtin_ctzll(rw2);
                            rw2 &= rw2 - 1ULL;
                            cand_pi[++pc] = pi_star[base + b];
                        }
                        for (int p2 = tail_start; p2 <= N; ++p2) cand_pi[++pc] = pi_star[p2];
                        if (pc == N && ctx.verify_valid(cand_pi)) {
                            EvalMetrics em2 = ctx.eval_ex(cand_pi);
                            if (em2.cost <= B && em2.F > res.em.F + 1e-12) {
                                res.pi = std::move(cand_pi);
                                res.em = em2;
                                res.improved = true;
                            }
                        }
                    }
                }

                u64 next_mask = (stt.mask | (1ULL << j)) >> 1;
                uint8_t child_star = (stt.is_star && (j == R)) ? 1 : 0;
                cands.push_back({si, int16_t(u), uint8_t(j), child_star, next_mask, nC, nT, nG, nE, sc});
            }
        }

        if (cands.empty()) break;

        int keep = std::min<int>(int(cands.size()), W * 4);
        if (int(cands.size()) > keep) {
            std::partial_sort(cands.begin(), cands.begin() + keep, cands.end(),
                              [](const CCand& a, const CCand& b) { return a.sc > b.sc; });
            cands.resize(std::size_t(keep));
        } else {
            std::sort(cands.begin(), cands.end(),
                      [](const CCand& a, const CCand& b) { return a.sc > b.sc; });
        }

        nb.clear();
        ++hts;
        bool star_kept = false;
        auto try_add = [&](const CCand& c) -> bool {
            // Hash exact (next_mask, u)
            u64 key = (c.next_mask * 0x9E3779B97F4A7C15ULL) ^ (u64(u32(c.u)) * 0xBF58476D1CE4E5B9ULL);
            key ^= (key >> 33U);
            key |= 1ULL;
            u32 h = u32(key) & ht_mask;
            while (htt[h] == hts) {
                if (htk[h] == key) {
                    // Allow at most 1 extra Pareto-lower-cost copy for the exact same (mask, last)
                    if (htcnt[h] >= 2 || c.nC >= htminC[h]) return false;
                    htminC[h] = c.nC;
                    ++htcnt[h];
                    goto do_push;
                }
                h = (h + 1U) & ht_mask;
            }
            htt[h] = hts;
            htk[h] = key;
            htcnt[h] = 1;
            htminC[h] = c.nC;
        do_push:
            int idx = int(nb.size());
            nb.push_back({c.next_mask, c.nC, c.nT, c.nG, c.nE, c.u, c.is_star});
            bp[k * W + idx] = c.si;
            bn[k * W + idx] = c.u;
            if (c.is_star) star_kept = true;
            return true;
        };

        for (const auto& c : cands) {
            if (int(nb.size()) >= W - 1) break;
            try_add(c);
        }
        if (!star_kept) {
            for (const auto& c : cands) {
                if (c.is_star) { try_add(c); break; }
            }
        }
        if (int(nb.size()) < W) {
            for (const auto& c : cands) {
                if (int(nb.size()) >= W) break;
                try_add(c);
            }
        }
        cb.swap(nb);
    }

    // Extract best valid full tour from final beam
    for (int bi = 0; bi < int(cb.size()); ++bi) {
        if (cb[bi].pref_C > B) continue;
        Vi pi(N + 2, 0);
        int ci = bi;
        bool ok = true;
        for (int k = N; k >= 1; --k) {
            if (ci < 0 || ci >= W) { ok = false; break; }
            pi[k] = bn[k * W + ci];
            ci = bp[k * W + ci];
        }
        if (!ok) continue;
        if (ctx.verify_valid(pi)) {
            EvalMetrics em = ctx.eval_ex(pi);
            if (em.cost <= B && em.F > res.em.F + 1e-12) {
                res.pi = std::move(pi);
                res.em = em;
                res.improved = true;
            }
        }
    }

    res.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return res;
}

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "Usage: v14_corridor_beam <instance.in> <warm_tour.out> <R_cor> <W> [max_passes=2] [save_out]\n";
        return 1;
    }
    const std::string inst_path = argv[1];
    const std::string tour_path = argv[2];
    const int R_cor = std::atoi(argv[3]);
    const int W = std::atoi(argv[4]);
    const int max_passes = (argc >= 6) ? std::atoi(argv[5]) : 2;
    const std::string save_out = (argc >= 7) ? argv[6] : "";

    if (!std::freopen(inst_path.c_str(), "rb", stdin)) {
        std::cerr << "ERROR: cannot open " << inst_path << "\n";
        return 2;
    }
    ProblemData data = read_input();
    Ctx ctx(data);
    ctx.preprocess();

    Vi pi = read_tour(tour_path, data.N);
    if (!ctx.verify_valid(pi)) {
        std::cerr << "ERROR: warm tour invalid!\n";
        return 3;
    }
    EvalMetrics em0 = ctx.eval_ex(pi);
    double pts0 = exact_points(data, pi);

    // Rebuild candidates around tour's G so polish uses optimal candidate list
    double g_ref = std::max(double(em0.G_int) * 1e-3, 0.85 * ctx.G_ap);
    ctx.rebuild_candidates(g_ref);

    double total_beam_ms = 0.0;
    int passes_run = 0;
    EvalMetrics cur_em = em0;
    for (int pass = 1; pass <= max_passes; ++pass) {
        auto r = run_corridor_pass(data, ctx, pi, R_cor, W);
        total_beam_ms += r.ms;
        passes_run = pass;
        if (r.improved && r.em.F > cur_em.F + 1e-12) {
            pi = std::move(r.pi);
            cur_em = r.em;
        } else {
            break;
        }
    }
    double pts_beam = exact_points(data, pi);

    auto tp0 = std::chrono::steady_clock::now();
    ctx.polish(pi, cur_em);
    double pol_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tp0).count();

    bool valid = ctx.verify_valid(pi);
    double pts_final = valid ? exact_points(data, pi) : 0.0;

    if (!save_out.empty() && valid) {
        std::ofstream fout(save_out);
        for (int k = 1; k <= data.N; ++k) {
            if (k > 1) fout << ' ';
            fout << pi[k];
        }
        fout << '\n';
    }

    std::printf("CORRIDOR R=%d W=%d passes=%d valid=%d init_pts=%.6f beam_pts=%.6f final_pts=%.6f d_pts=%+.6f beam_ms=%.1f pol_ms=%.1f tot_ms=%.1f cost_pct=%.3f G=%.3f E=%.3f\n",
                R_cor, W, passes_run, int(valid), pts0, pts_beam, pts_final, pts_final - pts0,
                total_beam_ms, pol_ms, total_beam_ms + pol_ms,
                100.0 * double(cur_em.cost) / double(data.B), double(cur_em.G_int) * 1e-3, double(cur_em.E_int) * 1e-3);
    return 0;
}
