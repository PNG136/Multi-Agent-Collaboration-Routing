// Standalone Prototype Probe for v06 Lever 4: Width-64 / Width-96 Global Beam Search
// Uses exact O(1) Smith-Excess Admissible Cost Lower Bound + DAG/Interval Lookahead (d_crit).
// Compares against v05's 30-seed build_c on all 25 generated + 8 stress tests. Strictly READ-ONLY on src/.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "../../src/input.hpp"
#include "../../src/solver.hpp"

#ifdef _WIN32
#include <psapi.h>
#endif

using namespace solver_detail;

static double calc_points(const ProblemData& data, const EvalMetrics& m) {
    double Q = 0.0;
    for (int i = 1; i <= data.N; ++i) Q += data.Q[i];
    double U = Q + 100.0 * double(data.N - 1);
    double qf = (U > 0.0) ? ((Q + double(m.G_int) * 1e-3) / U) : 1.0;
    return 100.0 * qf * std::exp(-double(m.cost) / double(data.B)) * std::exp(-0.002 * double(m.E_int) * 1e-3);
}

static double peak_mem_mb() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS pmc;
    if (GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof(pmc))) {
        return double(pmc.PeakWorkingSetSize) / (1024.0 * 1024.0);
    }
#endif
    return 0.0;
}

static ProblemData read_instance_file(const std::string& path) {
    std::FILE* fp = std::freopen(path.c_str(), "rb", stdin);
    if (!fp) {
        std::fprintf(stderr, "Cannot open instance %s\n", path.c_str());
        std::exit(1);
    }
    return read_input();
}

struct BeamState {
    u64 placed[8];      // 512-bit placed mask (bit u = 1 iff u placed)
    u64 ready[8];       // 512-bit DAG-ready unplaced mask (indeg == 0 and !placed)
    uint16_t indeg[502]; // remaining in-degree (only used when has_dag)
    uint16_t remR[502]; // count of unplaced nodes with Rb[u] == d
    int16_t last = 0;
    int parent_idx = -1;
    i64 c_lb = 0;       // Exact Smith lower bound + accumulated exact Smith inversions!
    i64 G_int = 0;
    i64 E_int = 0;
    int iv_viol = 0;
    double score = -1e100;
    u64 hash_val = 0;
};

struct BeamCand {
    int src_idx;
    int u;
    i64 nc_lb;
    i64 nG;
    i64 nE;
    int nviol;
    double score;
    u64 nhash;
};

struct BeamResult {
    Vi best_pi;
    EvalMetrics best_m;
    bool valid = false;
    double pts = 0.0;
    double elapsed_ms = 0.0;
    double ram_mb = 0.0;
    int valid_in_beam = 0;
};

static BeamResult run_beam_search(const Ctx& ctx, int W, int branch_lim, double time_cap_ms) {
    BeamResult res;
    auto t0 = std::chrono::steady_clock::now();

    const int N = ctx.N;
    const int nwords = (N + 64) / 64;
    const i64 B = ctx.data.B;
    const u32* sr = ctx.SR.data();
    const int st = ctx.st;

    // Precompute Smith order s_ord[1..N], EDF order edf_ord[0..N-1], and exact C_smith (unconstrained Smith cost)
    Vi s_ord(N + 1, 0), edf_ord(N);
    for (int u = 1; u <= N; ++u) {
        s_ord[ctx.sidx[u]] = u;
        edf_ord[u - 1] = u;
    }
    std::sort(edf_ord.begin(), edf_ord.end(), [&](int a, int b) {
        if (ctx.Rb[a] != ctx.Rb[b]) return ctx.Rb[a] < ctx.Rb[b];
        if (ctx.sratio[a] != ctx.sratio[b]) return ctx.sratio[a] < ctx.sratio[b];
        return a < b;
    });

    // Exact unconstrained Smith tour cost (exact lower bound base for Smith-excess accumulation!)
    i64 C_smith = 0, t_sm = ctx.data.L0;
    for (int s = 1; s <= N; ++s) {
        int u = s_ord[s];
        C_smith += ctx.Pi_[u] * t_sm + ctx.Po_[u] * ctx.O_[u];
        t_sm += ctx.O_[u];
    }

    // Random Zobrist hashes for diversity deduplication
    Rng zr(0x9E3779B97F4A7C15ULL);
    u64 zhash[502];
    for (int i = 0; i <= N; ++i) zhash[i] = zr.next_u64();

    // Estimate average good S per remaining step for smooth log(Q + G_est) scaling
    double est_S_sum = 0.0;
    for (int u = 1; u <= N; ++u) {
        i64 bs = 0;
        for (int v : ctx.valid_out[u]) bs = max(bs, i64(sr[u * st + v] >> 10U));
        est_S_sum += double(bs) * 1e-3;
    }
    double avg_step_S = (N > 1) ? (0.75 * est_S_sum / double(N - 1)) : 0.0;

    // Parent backpointer table: (N+1) x W
    std::vector<int> back_parent((N + 1) * W, -1);
    std::vector<int16_t> back_node((N + 1) * W, 0);

    std::vector<BeamState> cur_beam, next_beam;
    cur_beam.reserve(W);
    next_beam.reserve(W);

    // Initial empty state (depth 0)
    BeamState init;
    std::memset(init.placed, 0, sizeof(init.placed));
    std::memset(init.ready, 0, sizeof(init.ready));
    std::memset(init.indeg, 0, sizeof(init.indeg));
    std::memset(init.remR, 0, sizeof(init.remR));
    for (int u = 1; u <= N; ++u) {
        init.indeg[u] = uint16_t(ctx.base_in[u]);
        if (init.indeg[u] == 0) init.ready[u >> 6] |= (1ULL << (u & 63));
        ++init.remR[clamp(ctx.Rb[u], 1, N)];
    }
    init.last = 0;
    init.parent_idx = -1;
    init.c_lb = C_smith;
    init.G_int = 0;
    init.E_int = 0;
    init.iv_viol = 0;
    init.score = 0.0;
    init.hash_val = 0;
    cur_beam.push_back(init);

    std::vector<BeamCand> cands;
    cands.reserve(W * (branch_lim + 8));

    // Scratch arrays for O(1) Smith-excess per state
    i64 rem_sO[502], rem_sP[502];
    int pick_buf[64];
    std::array<int, 502> mark_pick;
    mark_pick.fill(0);
    int pick_ts = 0;

    // Cost pressure weight inside beam heuristic: slightly > 1.0 when budget is tight
    double cost_w = 1.0 + 0.6 * clamp((ctx.rho_B - 0.85) / 0.14, 0.0, 1.0);

    res.ram_mb = double(
        back_parent.capacity() * sizeof(int) +
        back_node.capacity() * sizeof(int16_t) +
        (2 * W) * sizeof(BeamState) +
        cands.capacity() * sizeof(BeamCand)
    ) / (1024.0 * 1024.0);

    for (int k = 1; k <= N; ++k) {
        cands.clear();
        double rem_G_est = double(N - k) * avg_step_S;
        double el_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        int eff_W = (el_ms > time_cap_ms * 0.85) ? min(W, 16) : W;
        int eff_br = (el_ms > time_cap_ms * 0.85) ? min(branch_lim, 8) : branch_lim;

        for (int si = 0; si < int(cur_beam.size()); ++si) {
            const BeamState& stt = cur_beam[si];

            // 1. Compute dcrit(k) for this state in O(N - k)
            int dc = N;
            {
                int c = 0;
                for (int d = 1; d < k; ++d) c += stt.remR[d];
                for (int d = k; d <= N; ++d) {
                    c += stt.remR[d];
                    if (c >= d - k + 1) { dc = d; break; }
                }
            }

            // 2. Build rem_sO / rem_sP in O(N) for exact O(1) Smith-excess cost lower bound!
            rem_sO[0] = 0;
            rem_sP[0] = 0;
            for (int s = 1; s <= N; ++s) {
                int w = s_ord[s];
                bool is_pl = (stt.placed[w >> 6] >> (w & 63)) & 1ULL;
                rem_sO[s] = rem_sO[s - 1] + (is_pl ? 0 : ctx.O_[w]);
                rem_sP[s] = rem_sP[s - 1] + (is_pl ? 0 : ctx.Pi_[w]);
            }

            // 3. Check if any ready node has Rb <= dc (ha) and also L <= k (hr)
            bool ha = false, hr = false;
            for (int w = 0; w < nwords; ++w) {
                u64 rw = stt.ready[w];
                while (rw) {
                    int b = __builtin_ctzll(rw);
                    rw ^= (1ULL << b);
                    int u = (w << 6) | b;
                    if (ctx.Rb[u] <= dc) {
                        ha = true;
                        if (ctx.L[u] <= k) { hr = true; break; }
                    }
                }
                if (hr) break;
            }

            // 4. Gather top promising ready transitions (pruned branching set)
            int np = 0;
            ++pick_ts;
            auto try_add = [&](int u) {
                if (u < 1 || u > N || mark_pick[u] == pick_ts) return;
                if (!((stt.ready[u >> 6] >> (u & 63)) & 1ULL)) return;
                if ((ha && ctx.Rb[u] > dc) || (hr && ctx.L[u] > k)) return;
                mark_pick[u] = pick_ts;
                pick_buf[np++] = u;
            };

            // (a) Candidate-out neighbors of last node (best S/R/SmithDisp edges!)
            if (stt.last > 0) {
                for (int v : ctx.cand_out[stt.last]) {
                    if (np >= eff_br) break;
                    try_add(v);
                }
            }
            // (b) Earliest-deadline / Smith-optimal ready nodes (guarantees feasibility & low cost!)
            int added_sm = 0;
            for (int s = 1; s <= N && added_sm < 4 && np < eff_br + 6; ++s) {
                int u = s_ord[s];
                int prev_np = np;
                try_add(u);
                if (np > prev_np) ++added_sm;
            }
            int added_edf = 0;
            for (int i = 0; i < N && added_edf < 3 && np < eff_br + 9; ++i) {
                int u = edf_ord[i];
                int prev_np = np;
                try_add(u);
                if (np > prev_np) ++added_edf;
            }
            // Fallback: if still empty (e.g. tight constraints), scan all ready bits
            if (np == 0) {
                for (int w = 0; w < nwords && np < 16; ++w) {
                    u64 rw = stt.ready[w];
                    while (rw && np < 16) {
                        int b = __builtin_ctzll(rw);
                        rw ^= (1ULL << b);
                        int u = (w << 6) | b;
                        if ((ha && ctx.Rb[u] > dc) || (hr && ctx.L[u] > k)) continue;
                        mark_pick[u] = pick_ts;
                        pick_buf[np++] = u;
                    }
                }
            }

            // 5. Evaluate each candidate transition in O(1)
            for (int pi_i = 0; pi_i < np; ++pi_i) {
                int u = pick_buf[pi_i];
                int su = ctx.sidx[u];
                // Exact Smith inversion excess incurred by placing u before all unplaced w with sidx[w] < sidx[u]!
                i64 dC_inv = ctx.O_[u] * rem_sP[su - 1] - ctx.Pi_[u] * rem_sO[su - 1];
                i64 nc_lb = stt.c_lb + dC_inv;

                i64 nG = stt.G_int, nE = stt.E_int;
                if (stt.last > 0) {
                    u32 pk = sr[stt.last * st + u];
                    nG += i64(pk >> 10U);
                    nE += i64(pk & 1023U);
                }
                int nviol = stt.iv_viol + ctx.pviol(u, k);

                double bud_pen = (nc_lb > B) ? (50.0 + 100.0 * double(nc_lb - B) * ctx.inv_B) : 0.0;
                double iv_pen = 5.0 * double(nviol);
                double f_est = safe_log(ctx.Q_sum + double(nG) * 1e-3 + rem_G_est)
                             - cost_w * double(nc_lb) * ctx.inv_B
                             - double(nE) * 2e-6
                             - bud_pen - iv_pen;
                cands.push_back({si, u, nc_lb, nG, nE, nviol, f_est, stt.hash_val ^ zhash[u]});
            }
        }

        if (cands.empty()) break;

        // Sort candidates descending by score
        if (int(cands.size()) > eff_W * 3) {
            std::partial_sort(cands.begin(), cands.begin() + eff_W * 3, cands.end(),
                              [](const BeamCand& a, const BeamCand& b) { return a.score > b.score; });
            cands.resize(eff_W * 3);
        } else {
            std::sort(cands.begin(), cands.end(),
                      [](const BeamCand& a, const BeamCand& b) { return a.score > b.score; });
        }

        // Materialize top eff_W diverse states (dedup identical (hash, last), cap <= 3 per same last node)
        next_beam.clear();
        std::array<uint8_t, 502> last_cnt;
        last_cnt.fill(0);
        std::vector<u64> seen_h;
        seen_h.reserve(eff_W);

        auto push_cand = [&](const BeamCand& c, bool enforce_div) -> bool {
            if (enforce_div && last_cnt[c.u] >= 3) return false;
            u64 key = c.nhash ^ (u64(c.u) * 0x9E3779B97F4A7C15ULL);
            for (u64 kh : seen_h) if (kh == key) return false;
            seen_h.push_back(key);
            ++last_cnt[c.u];

            int idx = int(next_beam.size());
            next_beam.push_back(cur_beam[c.src_idx]);
            BeamState& ns = next_beam.back();
            int u = c.u;
            ns.placed[u >> 6] |= (1ULL << (u & 63));
            ns.ready[u >> 6] &= ~(1ULL << (u & 63));
            --ns.remR[clamp(ctx.Rb[u], 1, N)];
            if (ctx.has_dag) {
                for (int v : ctx.adj[u]) {
                    if (--ns.indeg[v] == 0) ns.ready[v >> 6] |= (1ULL << (v & 63));
                }
            }
            ns.last = int16_t(u);
            ns.parent_idx = c.src_idx;
            ns.c_lb = c.nc_lb;
            ns.G_int = c.nG;
            ns.E_int = c.nE;
            ns.iv_viol = c.nviol;
            ns.score = c.score;
            ns.hash_val = c.nhash;

            back_parent[k * W + idx] = c.src_idx;
            back_node[k * W + idx] = int16_t(u);
            return true;
        };

        for (const auto& c : cands) {
            if (int(next_beam.size()) >= eff_W) break;
            push_cand(c, true);
        }
        // Fill remaining beam slots if diversity cap left empty slots
        if (int(next_beam.size()) < eff_W) {
            for (const auto& c : cands) {
                if (int(next_beam.size()) >= eff_W) break;
                push_cand(c, false);
            }
        }
        cur_beam.swap(next_beam);
    }

    // Reconstruct all final states and pick best valid permutation
    bool has_v = false;
    for (int bi = 0; bi < int(cur_beam.size()); ++bi) {
        Vi pi(N + 2, 0);
        int ci = bi;
        bool ok_rec = true;
        for (int k = N; k >= 1; --k) {
            if (ci < 0 || ci >= W) { ok_rec = false; break; }
            pi[k] = back_node[k * W + ci];
            ci = back_parent[k * W + ci];
        }
        if (!ok_rec) continue;
        if (ctx.verify_valid(pi)) {
            ++res.valid_in_beam;
            EvalMetrics em = ctx.eval_ex(pi);
            if (!has_v || em.F > res.best_m.F) {
                has_v = true;
                res.valid = true;
                res.best_pi = std::move(pi);
                res.best_m = em;
                res.pts = calc_points(ctx.data, em);
            }
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    res.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return res;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "Usage: %s <instance.in>\n", argv[0]);
        return 1;
    }
    ProblemData data = read_instance_file(argv[1]);
    Ctx ctx(data);
    ctx.preprocess();

    // Baseline: v05's 30-seed build_c
    auto t0 = std::chrono::steady_clock::now();
    Rng r(0x20262291CAFEBEEFULL);
    bool bc_v = false;
    EvalMetrics bc_m;
    int bc_vcnt = 0;
    for (int m = 0; m < 30; ++m) {
        Vi c = ctx.build_c(m, r);
        int vi = ctx.iv_viol(c);
        EvalMetrics em = ctx.eval_ex(c);
        if (vi == 0 && em.cost <= data.B) {
            ++bc_vcnt;
            if (!bc_v || em.F > bc_m.F) { bc_v = true; bc_m = em; }
        }
    }
    double bc_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    double bc_pts = bc_v ? calc_points(data, bc_m) : 0.0;

    // Beam-64 (branch=14) and Beam-96 (branch=14)
    auto b64 = run_beam_search(ctx, 64, 14, 75.0);
    auto b96 = run_beam_search(ctx, 96, 14, 80.0);

    std::printf("%s | N=%3d rho=%.3f | build_c(30): v=%2d pts=%7.4f (%5.1fms) | Beam64: v=%2d pts=%7.4f d=%+7.4f (%5.1fms, %.2fMB) | Beam96: v=%2d pts=%7.4f d=%+7.4f (%5.1fms, %.2fMB) | PeakWS=%.1fMB\n",
                argv[1], data.N, ctx.rho_B,
                bc_vcnt, bc_pts, bc_ms,
                b64.valid_in_beam, b64.pts, b64.pts - bc_pts, b64.elapsed_ms, b64.ram_mb,
                b96.valid_in_beam, b96.pts, b96.pts - bc_pts, b96.elapsed_ms, b96.ram_mb,
                peak_mem_mb());
    return 0;
}
