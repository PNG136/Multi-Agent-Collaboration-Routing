// Probe 2 (v06 Co-Design): Equal-Time A/B on 6 Representative N=500 Tests
// Compares within EXACT same 4.65s CPU budget (all starting from same Global Beam W + build_c(30) + <=35ms repair):
//   mode 0 (Base):   Beam(W) + Pure Deep SA (-> 4.25s) + Polish + WDP12 + Polish + Tail (-> 4.65s)
//   mode 1 (C1):     Beam(W) + Deep SA (-> 3.75s) + Post-SA Ruin(K=32..56)+Beam-Recreate (0.50s) + Polish + WDP12 + Tail
//   mode 2 (C2_imp): Beam(W) + Deep SA (-> 4.25s) with 3 Mid-SA Ruin(K=32..52)+Beam-Recreate bursts (40%,60%,75%, strictly improving) + Polish + WDP12 + Tail
//   mode 3 (C2_kck): Beam(W) + Deep SA (-> 4.25s) with 3 Mid-SA Ruin(K=32..52)+Beam-Recreate bursts (40%,60%,75%, improving OR structured basin kick!) + Polish + WDP12 + Tail
//   mode 4 (Eject):  Beam(W) + Pure Deep SA (-> 4.22s) + Polish + Selective Light 2-Step Ejection (<=25ms) + WDP12 + Polish + Tail
// Strictly READ-ONLY on src/.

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

static constexpr double P_TL = 4.65;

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
    if (!fp) std::exit(1);
    return read_input();
}

// ---------- Global Beam Search (same exact O(1) Smith-Excess engine, safe_quota=0) ----------
struct GBeamState {
    u64 placed[8] = {0}, ready[8] = {0};
    uint16_t indeg[502] = {0}, remR[502] = {0};
    int16_t last = 0;
    i64 c_lb = 0, G_int = 0, E_int = 0;
    int iv_viol = 0;
    u64 hash_val = 0;
};
struct GBeamCand {
    int src_idx, u;
    i64 nc_lb, nG, nE;
    int nviol;
    double score;
    u64 nhash;
};
struct GBeamOut {
    bool has_valid = false, has_near = false;
    Vi best_valid, best_near;
    EvalMetrics best_valid_m, best_near_m;
    double ms = 0.0;
};

static GBeamOut run_global_beam(const Ctx& ctx, int W, int branch_lim, double cap_ms) {
    GBeamOut out;
    auto t0 = std::chrono::steady_clock::now();
    const int N = ctx.N, nwords = (N + 64) / 64, st = ctx.st;
    const i64 B = ctx.data.B;
    const u32* sr = ctx.SR.data();

    Vi s_ord(N + 1, 0), edf_ord(N);
    for (int u = 1; u <= N; ++u) { s_ord[ctx.sidx[u]] = u; edf_ord[u - 1] = u; }
    std::sort(edf_ord.begin(), edf_ord.end(), [&](int a, int b) {
        if (ctx.Rb[a] != ctx.Rb[b]) return ctx.Rb[a] < ctx.Rb[b];
        if (ctx.sratio[a] != ctx.sratio[b]) return ctx.sratio[a] < ctx.sratio[b];
        return a < b;
    });
    i64 C_smith = 0, t_sm = ctx.data.L0;
    for (int s = 1; s <= N; ++s) { int u = s_ord[s]; C_smith += ctx.Pi_[u] * t_sm + ctx.Po_[u] * ctx.O_[u]; t_sm += ctx.O_[u]; }

    Rng zr(0x9E3779B97F4A7C15ULL);
    u64 zhash[502];
    for (int i = 0; i <= N; ++i) zhash[i] = zr.next_u64();

    double est_S_sum = 0.0;
    for (int u = 1; u <= N; ++u) {
        i64 bs = 0; for (int v : ctx.valid_out[u]) bs = max(bs, i64(sr[u * st + v] >> 10U));
        est_S_sum += double(bs) * 1e-3;
    }
    double avg_step_S = (N > 1) ? (0.75 * est_S_sum / double(N - 1)) : 0.0;

    std::vector<int> back_parent((N + 1) * W, -1);
    std::vector<int16_t> back_node((N + 1) * W, 0);
    std::vector<GBeamState> cur_beam, next_beam;
    cur_beam.reserve(W); next_beam.reserve(W);

    GBeamState init{};
    for (int u = 1; u <= N; ++u) {
        init.indeg[u] = uint16_t(ctx.base_in[u]);
        if (init.indeg[u] == 0) init.ready[u >> 6] |= (1ULL << (u & 63));
        ++init.remR[clamp(ctx.Rb[u], 1, N)];
    }
    init.c_lb = C_smith;
    cur_beam.push_back(init);

    std::vector<GBeamCand> cands; cands.reserve(W * (branch_lim + 10));
    i64 rem_sO[502], rem_sP[502];
    int pick_buf[64];
    std::array<int, 502> mark_pick; mark_pick.fill(0); int pick_ts = 0;
    double cost_w = 1.0 + 0.6 * clamp((ctx.rho_B - 0.85) / 0.14, 0.0, 1.0);
    u64 ht_key[2048]; int ht_ts[2048] = {0}, cur_ht_ts = 0;

    for (int k = 1; k <= N; ++k) {
        cands.clear();
        double rem_G_est = double(N - k) * avg_step_S;
        double el_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        int eff_W = (el_ms > cap_ms * 0.88) ? min(W, 24) : W;
        int eff_br = (el_ms > cap_ms * 0.88) ? min(branch_lim, 8) : branch_lim;

        for (int si = 0; si < int(cur_beam.size()); ++si) {
            const GBeamState& stt = cur_beam[si];
            int dc = N;
            { int c = 0; for (int d = 1; d < k; ++d) c += stt.remR[d]; for (int d = k; d <= N; ++d) { c += stt.remR[d]; if (c >= d - k + 1) { dc = d; break; } } }
            rem_sO[0] = 0; rem_sP[0] = 0;
            for (int s = 1; s <= N; ++s) {
                int w = s_ord[s];
                bool is_pl = (stt.placed[w >> 6] >> (w & 63)) & 1ULL;
                rem_sO[s] = rem_sO[s - 1] + (is_pl ? 0 : ctx.O_[w]);
                rem_sP[s] = rem_sP[s - 1] + (is_pl ? 0 : ctx.Pi_[w]);
            }
            bool ha = false, hr = false;
            for (int w = 0; w < nwords; ++w) {
                u64 rw = stt.ready[w];
                while (rw) {
                    int b = __builtin_ctzll(rw); rw ^= (1ULL << b);
                    int u = (w << 6) | b;
                    if (ctx.Rb[u] <= dc) { ha = true; if (ctx.L[u] <= k) { hr = true; break; } }
                }
                if (hr) break;
            }
            int np = 0; ++pick_ts;
            auto try_add = [&](int u) {
                if (u < 1 || u > N || mark_pick[u] == pick_ts) return;
                if (!((stt.ready[u >> 6] >> (u & 63)) & 1ULL)) return;
                if ((ha && ctx.Rb[u] > dc) || (hr && ctx.L[u] > k)) return;
                mark_pick[u] = pick_ts; pick_buf[np++] = u;
            };
            if (stt.last > 0) for (int v : ctx.cand_out[stt.last]) { if (np >= eff_br) break; try_add(v); }
            for (int s = 1, a = 0; s <= N && a < 4 && np < eff_br + 6; ++s) { int p0 = np; try_add(s_ord[s]); if (np > p0) ++a; }
            for (int i = 0, a = 0; i < N && a < 3 && np < eff_br + 9; ++i) { int p0 = np; try_add(edf_ord[i]); if (np > p0) ++a; }
            if (np == 0) {
                for (int w = 0; w < nwords && np < 16; ++w) {
                    u64 rw = stt.ready[w];
                    while (rw && np < 16) {
                        int b = __builtin_ctzll(rw); rw ^= (1ULL << b);
                        int u = (w << 6) | b;
                        if ((ha && ctx.Rb[u] > dc) || (hr && ctx.L[u] > k)) continue;
                        mark_pick[u] = pick_ts; pick_buf[np++] = u;
                    }
                }
            }
            for (int i = 0; i < np; ++i) {
                int u = pick_buf[i], su = ctx.sidx[u];
                i64 dC_inv = ctx.O_[u] * rem_sP[su - 1] - ctx.Pi_[u] * rem_sO[su - 1];
                i64 nc_lb = stt.c_lb + dC_inv;
                i64 nG = stt.G_int, nE = stt.E_int;
                if (stt.last > 0) { u32 pk = sr[stt.last * st + u]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                int nviol = stt.iv_viol + ctx.pviol(u, k);
                double bud_pen = (nc_lb > B) ? (50.0 + 100.0 * double(nc_lb - B) * ctx.inv_B) : 0.0;
                double f_est = safe_log(ctx.Q_sum + double(nG) * 1e-3 + rem_G_est)
                             - cost_w * double(nc_lb) * ctx.inv_B - double(nE) * 2e-6 - bud_pen - 5.0 * double(nviol);
                cands.push_back({si, u, nc_lb, nG, nE, nviol, f_est, stt.hash_val ^ zhash[u]});
            }
        }
        if (cands.empty()) break;
        int keep = min<int>(int(cands.size()), eff_W * 3);
        if (int(cands.size()) > keep) {
            std::partial_sort(cands.begin(), cands.begin() + keep, cands.end(),
                              [](const GBeamCand& a, const GBeamCand& b) { return a.score > b.score; });
            cands.resize(keep);
        } else std::sort(cands.begin(), cands.end(), [](const GBeamCand& a, const GBeamCand& b) { return a.score > b.score; });

        next_beam.clear();
        std::array<uint8_t, 502> last_cnt; last_cnt.fill(0);
        ++cur_ht_ts;
        int div_cap = max(3, eff_W / 24);
        auto push_c = [&](const GBeamCand& c, bool div) -> bool {
            if (div && last_cnt[c.u] >= div_cap) return false;
            u64 key = (c.nhash ^ (u64(c.u) * 0x9E3779B97F4A7C15ULL)) | 1ULL;
            u32 h = u32((key ^ (key >> 33)) & 2047ULL);
            while (ht_ts[h] == cur_ht_ts) { if (ht_key[h] == key) return false; h = (h + 1U) & 2047U; }
            ht_ts[h] = cur_ht_ts; ht_key[h] = key; ++last_cnt[c.u];
            int idx = int(next_beam.size());
            next_beam.push_back(cur_beam[c.src_idx]);
            GBeamState& ns = next_beam.back();
            int u = c.u;
            ns.placed[u >> 6] |= (1ULL << (u & 63));
            ns.ready[u >> 6] &= ~(1ULL << (u & 63));
            --ns.remR[clamp(ctx.Rb[u], 1, N)];
            if (ctx.has_dag) for (int v : ctx.adj[u]) if (--ns.indeg[v] == 0) ns.ready[v >> 6] |= (1ULL << (v & 63));
            ns.last = int16_t(u); ns.c_lb = c.nc_lb; ns.G_int = c.nG; ns.E_int = c.nE; ns.iv_viol = c.nviol; ns.hash_val = c.nhash;
            back_parent[k * W + idx] = c.src_idx; back_node[k * W + idx] = int16_t(u);
            return true;
        };
        for (const auto& c : cands) { if (int(next_beam.size()) >= eff_W) break; push_c(c, true); }
        if (int(next_beam.size()) < eff_W) for (const auto& c : cands) { if (int(next_beam.size()) >= eff_W) break; push_c(c, false); }
        cur_beam.swap(next_beam);
    }

    int max_iv = max(4, N / 20);
    i64 max_ov_B = B + B / 12;
    for (int bi = 0; bi < int(cur_beam.size()); ++bi) {
        Vi pi(N + 2, 0); int ci = bi; bool ok = true;
        for (int k = N; k >= 1; --k) { if (ci < 0 || ci >= W) { ok = false; break; } pi[k] = back_node[k * W + ci]; ci = back_parent[k * W + ci]; }
        if (!ok) continue;
        int vi = ctx.iv_viol(pi);
        EvalMetrics em = ctx.eval_ex(pi);
        if (vi == 0 && em.cost <= B) {
            if (!out.has_valid || em.F > out.best_valid_m.F) { out.has_valid = true; out.best_valid = std::move(pi); out.best_valid_m = em; }
        } else if (vi <= max_iv && em.cost <= max_ov_B) {
            if (!out.has_near || em.F > out.best_near_m.F) { out.has_near = true; out.best_near = std::move(pi); out.best_near_m = em; }
        }
    }
    out.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return out;
}

// ============================================================================
// SUBSEQUENCE RUIN (K = 30..60) + L1-CACHE BEAM-RECREATE (Exact 64-bit Mask!)
// Supports BOTH contiguous window [p..p+K-1] AND non-contiguous 2-spot ruin!
// ============================================================================
struct SubState {
    u64 placed = 0;
    int8_t last = -1;
    i64 c_lb = 0;   // Exact lower bound on total tour cost (exact on contiguous, exact accumulated on multi-spot)
    i64 G_int = 0;
    i64 E_int = 0;
    double score = -1e100;
    u64 h = 0;
};
struct SubCand {
    int src;
    int8_t x;
    i64 nc_lb, nG, nE;
    double score;
    u64 nh;
};

struct RuinBeamResult {
    bool improved = false;
    bool found_kick = false;
    Vi kick_pi;
    EvalMetrics kick_m;
};

// Solve a ruined subset of K <= 60 sorted positions `slots` using width `W_r` Beam Search!
static RuinBeamResult solve_ruin_beam(
    const Ctx& ctx, Vi& pi, EvalMetrics& cur,
    const std::vector<int>& slots, int W_r, double lam_mult, bool want_kick
) {
    RuinBeamResult res;
    const int N = ctx.N;
    const int K = int(slots.size());
    if (K < 6 || K > 60) return res;
    const i64 B = ctx.data.B;
    const u32* sr = ctx.SR.data();
    const int st = ctx.st;

    int pos_s[62], nd[62];
    std::array<uint8_t, 512> is_slot;
    is_slot.fill(0);
    bool is_contig = true;
    for (int s = 0; s < K; ++s) {
        pos_s[s] = slots[s];
        nd[s] = pi[pos_s[s]];
        is_slot[pos_s[s]] = 1;
        if (s > 0 && pos_s[s] != pos_s[s - 1] + 1) is_contig = false;
    }

    // Internal DAG bitmask am[x] & external DAG/interval allow_slot[x] (64-bit!)
    u64 am[62] = {0}, allow_slot[62] = {0};
    int max_slot[62];
    for (int x = 0; x < K; ++x) {
        int u = nd[x], lo = ctx.L[u], hi = ctx.Rb[u];
        if (ctx.has_dag) {
            for (int y = 0; y < K; ++y) if (x != y && ctx.anc[u].test(nd[y])) am[x] |= (1ULL << y);
            if (!is_contig) {
                const auto &au = ctx.anc[u], &du = ctx.desc[u];
                for (int t = pos_s[0]; t <= pos_s[K - 1]; ++t) {
                    if (is_slot[t]) continue;
                    int w = pi[t];
                    if (au.test(w) && t + 1 > lo) lo = t + 1;
                    if (du.test(w) && t - 1 < hi) hi = t - 1;
                }
            }
        }
        u64 ms = 0; int mx = -1;
        for (int s = 0; s < K; ++s) {
            if (pos_s[s] >= lo && pos_s[s] <= hi) { ms |= (1ULL << s); mx = s; }
        }
        if (ms == 0) return res;
        allow_slot[x] = ms;
        max_slot[x] = mx;
    }

    // Exact fixed prefix O / suffix P
    i64 FO[62] = {0}, FP[62] = {0};
    {
        i64 rO = 0; int si = 0;
        for (int t = 1; t <= N; ++t) { if (si < K && t == pos_s[si]) FO[si++] = rO; else rO += ctx.O_[pi[t]]; }
        i64 rP = 0; si = K - 1;
        for (int t = N; t >= 1; --t) { if (si >= 0 && t == pos_s[si]) FP[si--] = rP; else rP += ctx.Pi_[pi[t]]; }
    }

    // Local Smith ordering of the K ruined nodes for O(1) exact moved-moved Smith-excess!
    int ls_ord[62], lrank[62];
    for (int x = 0; x < K; ++x) ls_ord[x] = x;
    std::sort(ls_ord, ls_ord + K, [&](int a, int b) {
        if (ctx.sidx[nd[a]] != ctx.sidx[nd[b]]) return ctx.sidx[nd[a]] < ctx.sidx[nd[b]];
        return a < b;
    });
    for (int r = 0; r < K; ++r) lrank[ls_ord[r]] = r;

    // Current moved-moved + moved-fixed cost & local Smith base
    i64 cur_mm = 0, cur_mf = 0, sm_mm = 0;
    {
        i64 preO = 0;
        for (int s = 0; s < K; ++s) {
            int u = nd[s];
            cur_mm += preO * ctx.Pi_[u];
            cur_mf += FO[s] * ctx.Pi_[u] + ctx.O_[u] * FP[s];
            preO += ctx.O_[u];
        }
        preO = 0;
        for (int r = 0; r < K; ++r) { int u = nd[ls_ord[r]]; sm_mm += preO * ctx.Pi_[u]; preO += ctx.O_[u]; }
    }
    // Base cost without moved-moved (and without moved-fixed if non-contiguous)
    const i64 base_cost_contig = cur.cost - cur_mm + sm_mm; // exact admissible LB base for contiguous!
    const i64 base_cost_fixed = cur.cost - cur_mm - cur_mf;

    // Spot boundary topology
    bool sp_start[62], sp_end[62];
    int lfix[62], rfix[62];
    for (int s = 0; s < K; ++s) {
        sp_start[s] = (s == 0 || pos_s[s] > pos_s[s - 1] + 1);
        sp_end[s] = (s == K - 1 || pos_s[s + 1] > pos_s[s] + 1);
        lfix[s] = sp_start[s] ? pi[pos_s[s] - 1] : 0;
        rfix[s] = sp_end[s] ? pi[pos_s[s] + 1] : 0;
    }

    // Subtract current edges touching ruined slots from (cur.G_int, cur.E_int)
    i64 base_G = cur.G_int, base_E = cur.E_int;
    auto sub_e = [&](int u, int v) {
        if (u <= 0 || v <= 0) return;
        u32 pk = sr[u * st + v]; base_G -= i64(pk >> 10U); base_E -= i64(pk & 1023U);
    };
    for (int s = 0; s < K; ++s) {
        if (sp_start[s]) sub_e(lfix[s], nd[s]);
        else sub_e(nd[s - 1], nd[s]);
        if (sp_end[s]) sub_e(nd[s], rfix[s]);
    }

    // Precompute local edge gain/risk matrix & per-node top local neighbors
    double iqg = 1.0 / max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
    int top_nb[62][16], n_nb[62];
    double avg_S = 0.0;
    for (int x = 0; x < K; ++x) {
        std::pair<double, int> tmp[62];
        int cnt = 0;
        for (int y = 0; y < K; ++y) {
            if (x == y || (am[x] & (1ULL << y))) continue; // if y is ancestor of x, x cannot precede y
            tmp[cnt++] = {-ctx.ew(nd[x], nd[y], iqg), y};
        }
        int keep = min(cnt, 14);
        if (cnt > keep) std::partial_sort(tmp, tmp + keep, tmp + cnt);
        else std::sort(tmp, tmp + cnt);
        n_nb[x] = keep;
        for (int i = 0; i < keep; ++i) top_nb[x][i] = tmp[i].second;
        if (keep > 0) avg_S += double(sr[nd[x] * st + nd[top_nb[x][0]]] >> 10U) * 1e-3;
    }
    double avg_step_S = 0.75 * avg_S / double(K);

    // Precompute EDF order inside K
    int edf_k[62];
    for (int x = 0; x < K; ++x) edf_k[x] = x;
    std::sort(edf_k, edf_k + K, [&](int a, int b) {
        if (max_slot[a] != max_slot[b]) return max_slot[a] < max_slot[b];
        return lrank[a] < lrank[b];
    });

    // Zobrist hashes for K nodes
    Rng zr(0xD1B54A32D192ED03ULL ^ u64(pos_s[0]));
    u64 zh[62];
    for (int x = 0; x < K; ++x) zh[x] = zr.next_u64();

    // Non-contiguous min remaining moved-fixed per node (for smooth heuristic)
    i64 min_mf[62] = {0};
    if (!is_contig) {
        for (int x = 0; x < K; ++x) {
            i64 best = std::numeric_limits<i64>::max();
            for (int s = 0; s < K; ++s) if ((allow_slot[x] >> s) & 1ULL) best = min(best, FO[s] * ctx.Pi_[nd[x]] + ctx.O_[nd[x]] * FP[s]);
            min_mf[x] = (best < std::numeric_limits<i64>::max()) ? best : 0;
        }
    }
    i64 sum_min_mf = 0;
    for (int x = 0; x < K; ++x) sum_min_mf += min_mf[x];

    std::vector<int> bp((K + 1) * W_r, -1);
    std::vector<int8_t> bn((K + 1) * W_r, -1);
    std::vector<SubState> cur_b, nxt_b;
    cur_b.reserve(W_r); nxt_b.reserve(W_r);

    SubState s0{};
    s0.placed = 0; s0.last = -1;
    s0.c_lb = is_contig ? base_cost_contig : (base_cost_fixed + sm_mm + sum_min_mf);
    s0.G_int = base_G; s0.E_int = base_E; s0.score = 0.0; s0.h = 0;
    cur_b.push_back(s0);

    std::vector<SubCand> cands; cands.reserve(W_r * 24);
    i64 remO[64], remP[64];
    int pick[64];
    u64 ht_k[512]; int ht_t[512] = {0}, hts = 0;
    const u64 full_K = (K == 64) ? ~0ULL : ((1ULL << K) - 1ULL);

    for (int s = 0; s < K; ++s) {
        cands.clear();
        double rem_G = double(K - 1 - s) * avg_step_S;
        const bool is_st = sp_start[s], is_en = sp_end[s];

        for (int si = 0; si < int(cur_b.size()); ++si) {
            const SubState& stt = cur_b[si];
            u64 unp = full_K ^ stt.placed;

            // 1. Exact d_crit(s) in <= 60 ops
            uint8_t cntR[62] = {0};
            for (u64 mm = unp; mm;) { int x = __builtin_ctzll(mm); mm ^= (1ULL << x); ++cntR[max_slot[x]]; }
            int dc = K - 1;
            for (int d = s, acc = 0; d < K; ++d) { acc += cntR[d]; if (acc >= d - s + 1) { dc = d; break; } }

            // 2. O(K) remO/remP in local Smith order
            remO[0] = 0; remP[0] = 0;
            for (int r = 0; r < K; ++r) {
                int x = ls_ord[r];
                bool is_u = (unp >> x) & 1ULL;
                remO[r + 1] = remO[r] + (is_u ? ctx.O_[nd[x]] : 0);
                remP[r + 1] = remP[r] + (is_u ? ctx.Pi_[nd[x]] : 0);
            }

            // 3. Gather feasible ready candidates (<= 20)
            u64 picked_m = 0;
            int np = 0;
            auto try_x = [&](int x) {
                if ((picked_m >> x) & 1ULL) return;
                if (!((unp >> x) & 1ULL)) return;
                if ((am[x] & stt.placed) != am[x]) return;
                if (!((allow_slot[x] >> s) & 1ULL)) return;
                if (max_slot[x] > dc) return;
                picked_m |= (1ULL << x);
                pick[np++] = x;
            };

            if (!is_st && stt.last >= 0) {
                for (int i = 0; i < n_nb[stt.last] && np < 14; ++i) try_x(top_nb[stt.last][i]);
            } else {
                // Start of spot: try top-14 by fixed left edge ew(lfix[s], nd[x]) or Smith order
                for (int r = 0; r < K && np < 14; ++r) try_x(ls_ord[r]);
            }
            for (int r = 0, a = 0; r < K && a < 4 && np < 18; ++r) { int p0 = np; try_x(ls_ord[r]); if (np > p0) ++a; }
            for (int i = 0, a = 0; i < K && a < 3 && np < 21; ++i) { int p0 = np; try_x(edf_k[i]); if (np > p0) ++a; }
            if (np == 0) {
                for (u64 mm = unp; mm && np < 24;) { int x = __builtin_ctzll(mm); mm ^= (1ULL << x); try_x(x); }
            }

            // 4. Score each transition in O(1)
            for (int i = 0; i < np; ++i) {
                int x = pick[i], u = nd[x], r = lrank[x];
                i64 dC_inv = ctx.O_[u] * remP[r] - ctx.Pi_[u] * remO[r];
                i64 dC_mf = is_contig ? 0 : ((FO[s] * ctx.Pi_[u] + ctx.O_[u] * FP[s]) - min_mf[x]);
                i64 nc_lb = stt.c_lb + dC_inv + dC_mf;
                // Exact admissible pruning on contiguous window when strictly exceeding B!
                if (is_contig && nc_lb > B) continue;

                i64 nG = stt.G_int, nE = stt.E_int;
                if (is_st) {
                    if (lfix[s] > 0) { u32 pk = sr[lfix[s] * st + u]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                } else {
                    u32 pk = sr[nd[stt.last] * st + u]; nG += i64(pk >> 10U); nE += i64(pk & 1023U);
                }
                if (is_en && rfix[s] > 0) {
                    u32 pk = sr[u * st + rfix[s]]; nG += i64(pk >> 10U); nE += i64(pk & 1023U);
                }

                double bud_pen = (nc_lb > B) ? (50.0 + 100.0 * double(nc_lb - B) * ctx.inv_B) : 0.0;
                double f_est = safe_log(ctx.Q_sum + double(nG) * 1e-3 + rem_G)
                             - lam_mult * double(nc_lb) * ctx.inv_B - double(nE) * 2e-6 - bud_pen;
                cands.push_back({si, int8_t(x), nc_lb, nG, nE, f_est, stt.h ^ zh[x]});
            }
        }
        if (cands.empty()) return res;

        int keep = min<int>(int(cands.size()), W_r * 3);
        if (int(cands.size()) > keep) {
            std::partial_sort(cands.begin(), cands.begin() + keep, cands.end(),
                              [](const SubCand& a, const SubCand& b) { return a.score > b.score; });
            cands.resize(keep);
        } else std::sort(cands.begin(), cands.end(), [](const SubCand& a, const SubCand& b) { return a.score > b.score; });

        nxt_b.clear();
        uint8_t lcnt[62] = {0};
        ++hts;
        int dcap = max(2, W_r / 16);
        auto push_s = [&](const SubCand& c, bool div) {
            if (div && lcnt[c.x] >= dcap) return;
            u64 key = (c.nh ^ (u64(c.x + 1) * 0x9E3779B97F4A7C15ULL)) | 1ULL;
            u32 hi = u32((key ^ (key >> 33)) & 511ULL);
            while (ht_t[hi] == hts) { if (ht_k[hi] == key) return; hi = (hi + 1U) & 511U; }
            ht_t[hi] = hts; ht_k[hi] = key; ++lcnt[c.x];
            int idx = int(nxt_b.size());
            SubState ns;
            ns.placed = cur_b[c.src].placed | (1ULL << c.x);
            ns.last = c.x; ns.c_lb = c.nc_lb; ns.G_int = c.nG; ns.E_int = c.nE; ns.score = c.score; ns.h = c.nh;
            nxt_b.push_back(ns);
            bp[s * W_r + idx] = c.src;
            bn[s * W_r + idx] = c.x;
        };
        for (const auto& c : cands) { if (int(nxt_b.size()) >= W_r) break; push_s(c, true); }
        if (int(nxt_b.size()) < W_r) for (const auto& c : cands) { if (int(nxt_b.size()) >= W_r) break; push_s(c, false); }
        cur_b.swap(nxt_b);
    }

    // Reconstruct best strictly improving valid tour (and optional distinct structured kick!)
    double best_imp_F = cur.F + 1e-12;
    Vi best_imp_pi;
    EvalMetrics best_imp_m;

    double best_kick_F = cur.F - 0.008;
    for (int bi = 0; bi < int(cur_b.size()); ++bi) {
        if (cur_b[bi].c_lb > B) continue;
        Vi cand_pi = pi;
        int ci = bi;
        int diff = 0;
        for (int s = K - 1; s >= 0; --s) {
            int x = bn[s * W_r + ci];
            cand_pi[pos_s[s]] = nd[x];
            if (nd[x] != pi[pos_s[s]]) ++diff;
            ci = bp[s * W_r + ci];
        }
        if (diff == 0) continue;
        EvalMetrics em = ctx.eval_ex(cand_pi);
        if (em.cost <= B) {
            if (em.F > best_imp_F && ctx.verify_valid(cand_pi)) {
                best_imp_F = em.F;
                best_imp_pi = std::move(cand_pi);
                best_imp_m = em;
            } else if (want_kick && diff >= 8 && em.F > best_kick_F && ctx.verify_valid(cand_pi)) {
                best_kick_F = em.F;
                res.found_kick = true;
                res.kick_pi = std::move(cand_pi);
                res.kick_m = em;
            }
        }
    }
    if (!best_imp_pi.empty()) {
        pi = std::move(best_imp_pi);
        cur = best_imp_m;
        res.improved = true;
    }
    return res;
}

// Run a sweep of Ruin(K=32..56) + Beam-Recreate around weakest edges within `bud_s` seconds
static int run_ruin_beam_sweep(const Ctx& ctx, Vi& bpi, EvalMetrics& bm, double bud_s, int W_r,
                               bool want_kick, Vi& kick_out, EvalMetrics& kick_m, int& calls_out) {
    double dl = min(P_TL - 0.05, ctx.elap() + bud_s);
    const int N = ctx.N;
    int imp_cnt = 0;
    bool got_kick = false;
    double best_kick_F = -1e100;

    auto get_weak = [&]() {
        double iqg = 1.0 / max(10.0, ctx.Q_sum + double(bm.G_int) * 1e-3);
        std::vector<std::pair<double, int>> we;
        for (int k = 1; k < N; ++k) we.push_back({ctx.ew(bpi[k], bpi[k + 1], iqg), k});
        std::sort(we.begin(), we.end());
        return we;
    };

    const int Ks[3] = {36, 48, 56};
    for (int round = 0; round < 3 && ctx.elap() < dl; ++round) {
        int K = min(N, Ks[round]);
        auto we = get_weak();
        std::array<uint8_t, 512> covered; covered.fill(0);

        // 1) Contiguous weak-edge centered windows of size K
        for (size_t i = 0; i < we.size() && ctx.elap() < dl; ++i) {
            int center = we[i].second;
            if (covered[center]) continue;
            int stp = clamp(center - K / 2, 1, N - K + 1);
            for (int t = stp + K / 4; t <= min(N, stp + (3 * K) / 4); ++t) covered[t] = 1;
            std::vector<int> slots(K);
            for (int s = 0; s < K; ++s) slots[s] = stp + s;
            ++calls_out;
            auto r = solve_ruin_beam(ctx, bpi, bm, slots, W_r, 1.0, want_kick);
            if (r.improved) ++imp_cnt;
            if (r.found_kick && r.kick_m.F > best_kick_F) {
                best_kick_F = r.kick_m.F; kick_out = std::move(r.kick_pi); kick_m = r.kick_m; got_kick = true;
            }
        }
        // 2) 2-Spot weak pairs (2 x 20 = 40) separated by 18..55 positions
        if (round == 0 && ctx.elap() < dl) {
            int s1 = 20, s2 = 20;
            int topW = min<int>(int(we.size()), 40);
            int pairs = 0;
            for (int a = 0; a < topW && pairs < 12 && ctx.elap() < dl; ++a) {
                for (int b = a + 1; b < topW && pairs < 12 && ctx.elap() < dl; ++b) {
                    int dist = std::abs(we[b].second - we[a].second);
                    if (dist < 24 || dist > 60) continue;
                    int q1 = min(we[a].second, we[b].second), q2 = max(we[a].second, we[b].second);
                    int p1 = clamp(q1 - s1 / 2, 1, N - s1 + 1);
                    int p2 = clamp(q2 - s2 / 2, p1 + s1 + 2, N - s2 + 1);
                    if (p2 + s2 - 1 > N) continue;
                    ++pairs; ++calls_out;
                    std::vector<int> slots;
                    for (int i = 0; i < s1; ++i) slots.push_back(p1 + i);
                    for (int i = 0; i < s2; ++i) slots.push_back(p2 + i);
                    auto r = solve_ruin_beam(ctx, bpi, bm, slots, W_r, 1.0, want_kick);
                    if (r.improved) ++imp_cnt;
                    if (r.found_kick && r.kick_m.F > best_kick_F) {
                        best_kick_F = r.kick_m.F; kick_out = std::move(r.kick_pi); kick_m = r.kick_m; got_kick = true;
                    }
                    break;
                }
            }
        }
    }
    if (!got_kick) kick_out.clear();
    return imp_cnt;
}

// Selective light 2-Step Neighbor Ejection Chain (<= 25ms) for Mode 4 confirmation
static int run_light_eject(const Ctx& ctx, Vi& bpi, EvalMetrics& bm, double cap_s) {
    const int N = ctx.N;
    const i64 B = ctx.data.B;
    double dl = min(P_TL - 0.02, ctx.elap() + cap_s);
    StateAux aux; aux.init(bpi, ctx.O_, ctx.Pi_, N);
    auto ins_to_rot = [](int a, int b, int& i, int& j, int& k) {
        if (a < b) { i = a - 1; j = a; k = b; } else { i = b - 1; j = a - 1; k = a; }
    };
    int imps = 0;
    for (int u = 1; u <= N && ctx.elap() < dl; ++u) {
        if (ctx.L[u] == ctx.Rb[u]) continue;
        int a1 = aux.pos[u], b1s[16], nb = 0;
        for (int ci = 0; ci < min<int>(8, int(ctx.cand_out[u].size())); ++ci) {
            int p = aux.pos[ctx.cand_out[u][ci]], b = (a1 < p) ? (p - 1) : p;
            if (b != a1 && b >= ctx.L[u] && b <= ctx.Rb[u]) b1s[nb++] = b;
        }
        for (int ci = 0; ci < min<int>(8, int(ctx.cand_in[u].size())); ++ci) {
            int p = aux.pos[ctx.cand_in[u][ci]], b = (a1 < p) ? p : (p + 1);
            if (b != a1 && b >= ctx.L[u] && b <= ctx.Rb[u]) b1s[nb++] = b;
        }
        bool moved = false;
        for (int bi = 0; bi < nb && !moved && ctx.elap() < dl; ++bi) {
            int b1 = b1s[bi], i1, j1, k1;
            ins_to_rot(a1, b1, i1, j1, k1);
            i64 dC1 = ctx.rot_dC(aux, i1, j1, k1);
            if (bm.cost + dC1 > B + B / 30) continue;
            i64 dG1 = 0, dE1 = 0; ctx.rot_dGE(bpi, i1, j1, k1, dG1, dE1);
            double f1 = ctx.calc_F(bm.cost + dC1, bm.G_int + dG1, bm.E_int + dE1);
            if (f1 - bm.F < -0.012 || !ctx.feas_rot(bpi, i1, j1, k1)) continue;
            aux.apply_rot(bpi, i1, j1, k1, ctx.O_, ctx.Pi_);
            i64 c1 = bm.cost + dC1, g1 = bm.G_int + dG1, e1 = bm.E_int + dE1;
            int cand_e[5] = {b1 - 1, b1 + 1, a1 - 1, a1, a1 + 1};
            int bi2 = -1, bj2 = -1, bk2 = -1; double bf2 = bm.F + 1e-12;
            i64 bc2 = 0, bg2 = 0, be2 = 0;
            for (int ei = 0; ei < 5; ++ei) {
                int a2 = cand_e[ei]; if (a2 < 1 || a2 > N || a2 == b1) continue;
                int w = bpi[a2]; if (ctx.L[w] == ctx.Rb[w]) continue;
                for (int dir = 0; dir < 2; ++dir) {
                    const auto& cl = (dir == 0) ? ctx.cand_out[w] : ctx.cand_in[w];
                    for (int ci = 0; ci < min<int>(10, int(cl.size())); ++ci) {
                        int p = aux.pos[cl[ci]];
                        int b2 = (dir == 0) ? ((a2 < p) ? (p - 1) : p) : ((a2 < p) ? p : (p + 1));
                        if (b2 == a2 || b2 < ctx.L[w] || b2 > ctx.Rb[w]) continue;
                        int i2, j2, k2; ins_to_rot(a2, b2, i2, j2, k2);
                        i64 dC2 = ctx.rot_dC(aux, i2, j2, k2); if (c1 + dC2 > B) continue;
                        i64 dG2 = 0, dE2 = 0; ctx.rot_dGE(bpi, i2, j2, k2, dG2, dE2);
                        double f2 = ctx.calc_F(c1 + dC2, g1 + dG2, e1 + dE2);
                        if (f2 > bf2 && ctx.feas_rot(bpi, i2, j2, k2)) {
                            bf2 = f2; bi2 = i2; bj2 = j2; bk2 = k2; bc2 = c1 + dC2; bg2 = g1 + dG2; be2 = e1 + dE2;
                        }
                    }
                }
            }
            if (bi2 >= 0) {
                aux.apply_rot(bpi, bi2, bj2, bk2, ctx.O_, ctx.Pi_);
                bm.cost = bc2; bm.G_int = bg2; bm.E_int = be2; bm.F = bf2;
                ++imps; moved = true;
            } else {
                aux.apply_rot(bpi, i1, i1 + (k1 - j1), k1, ctx.O_, ctx.Pi_);
            }
        }
    }
    if (imps > 0) bm = ctx.eval_ex(bpi);
    return imps;
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::fprintf(stderr, "Usage: %s <instance.in> <beamW> <mode: 0=Base,1=C1,2=C2_imp,3=C2_kck,4=Eject>\n", argv[0]);
        return 1;
    }
    int beamW = std::atoi(argv[2]);
    int mode = std::atoi(argv[3]);

    ProblemData data = read_instance_file(argv[1]);
    Ctx ctx(data); ctx.preprocess();
    Rng r(0x20262291CAFEBEEFULL);

    struct Seed { Vi pi; int vi = 0; EvalMetrics m; };
    std::vector<Seed> infs;
    bool has_v = false; Vi bpi; EvalMetrics bm;
    auto reg = [&](Vi c, const EvalMetrics& m) {
        if (!has_v || m.F > bm.F) { has_v = true; bpi = std::move(c); bm = m; }
    };

    for (int m = 0; m < 30 && ctx.elap() < P_TL; ++m) {
        Vi c = ctx.build_c(m, r);
        int vi = ctx.iv_viol(c); EvalMetrics em = ctx.eval_ex(c);
        if (vi == 0 && em.cost <= data.B) reg(std::move(c), em);
        else infs.push_back({std::move(c), vi, em});
    }
    double cap_bm = (beamW <= 96) ? 120.0 : (beamW <= 192 ? 220.0 : 300.0);
    auto bo = run_global_beam(ctx, beamW, 14, cap_bm);
    if (bo.has_valid) reg(bo.best_valid, bo.best_valid_m);
    if (bo.has_near && (!has_v || bo.best_near_m.F > bm.F)) {
        Vi wp = bo.best_near; EvalMetrics wm;
        if (ctx.repair_feas(wp, wm, r, 0.035)) reg(std::move(wp), wm);
    }
    if (!has_v && !infs.empty()) {
        for (int att = 0; !has_v && ctx.elap() < P_TL; ++att) {
            Vi wp = infs[std::size_t(att) % infs.size()].pi; EvalMetrics wm;
            if (ctx.repair_feas(wp, wm, r, min(0.50, P_TL - ctx.elap()))) { reg(std::move(wp), wm); break; }
        }
    }

    // Hungarian #2 using accurate Beam/best G_ref
    if (ctx.elap() < P_TL - 1.0) ctx.rebuild_candidates(double(bm.G_int) * 1e-3);

    int rb_calls = 0, rb_imps = 0, rb_kicks = 0, ej_imps = 0;
    double rb_time_ms = 0.0;

    if (mode == 0) {
        // Base: Pure Deep SA -> 4.25s + polish + wdp12 + polish + tail
        Vi cpi = bpi; EvalMetrics cm = bm;
        ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.25, true, 0.42, 0.0045);
        ctx.polish(bpi, bm);
        ctx.wdp(bpi, bm, 12, 0.15);
        ctx.polish(bpi, bm);
        if (P_TL - ctx.elap() > 0.18) {
            Vi c2 = bpi; EvalMetrics m2 = bm;
            ctx.run_sa(c2, m2, bpi, bm, bpi, bm, r, P_TL - 0.08, true, 0.16, 0.003);
            ctx.polish(bpi, bm);
            double re = P_TL - ctx.elap();
            if (re > 0.03) ctx.wdp(bpi, bm, 12, min(0.10, re));
        }
    } else if (mode == 1) {
        // C1: Cut 0.50s from Deep SA (-> 3.75s), run Post-SA Ruin(K=36..56)+Beam(W=48) for 0.50s + Polish + WDP12 + Tail
        Vi cpi = bpi; EvalMetrics cm = bm;
        ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 3.75, true, 0.42, 0.0045);
        ctx.polish(bpi, bm);
        auto rt0 = std::chrono::steady_clock::now();
        Vi kd; EvalMetrics km;
        rb_imps += run_ruin_beam_sweep(ctx, bpi, bm, 0.50, 48, false, kd, km, rb_calls);
        rb_time_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - rt0).count();
        ctx.polish(bpi, bm);
        ctx.wdp(bpi, bm, 12, 0.15);
        ctx.polish(bpi, bm);
        if (P_TL - ctx.elap() > 0.18) {
            Vi c2 = bpi; EvalMetrics m2 = bm;
            ctx.run_sa(c2, m2, bpi, bm, bpi, bm, r, P_TL - 0.08, true, 0.16, 0.003);
            ctx.polish(bpi, bm);
            double re = P_TL - ctx.elap();
            if (re > 0.03) ctx.wdp(bpi, bm, 12, min(0.10, re));
        }
    } else if (mode == 2 || mode == 3) {
        // C2: 3 Mid-SA Ruin+Beam bursts at ~40% (1.75s), ~60% (2.60s), ~75% (3.25s) within Deep SA -> 4.25s
        // Continuous cooling temperatures across the 4 segments: 0.42->0.10, 0.10->0.035, 0.035->0.012, 0.012->0.0045
        const double stops[4] = {1.75, 2.60, 3.25, 4.25};
        const double ts_a[4]  = {0.42, 0.10, 0.035, 0.012};
        const double ts_b[4]  = {0.10, 0.035, 0.012, 0.0045};
        Vi cpi = bpi; EvalMetrics cm = bm;
        for (int seg = 0; seg < 4; ++seg) {
            ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, stops[seg], true, ts_a[seg], ts_b[seg]);
            if (seg < 3 && ctx.elap() < stops[seg] + 0.15) {
                auto rt0 = std::chrono::steady_clock::now();
                Vi kd; EvalMetrics km;
                int im = run_ruin_beam_sweep(ctx, bpi, bm, 0.08, 48, mode == 3, kd, km, rb_calls);
                rb_time_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - rt0).count();
                rb_imps += im;
                if (im > 0) { cpi = bpi; cm = bm; }
                else if (mode == 3 && !kd.empty()) { cpi = std::move(kd); cm = km; ++rb_kicks; }
            }
        }
        ctx.polish(bpi, bm);
        ctx.wdp(bpi, bm, 12, 0.15);
        ctx.polish(bpi, bm);
        if (P_TL - ctx.elap() > 0.18) {
            Vi c2 = bpi; EvalMetrics m2 = bm;
            ctx.run_sa(c2, m2, bpi, bm, bpi, bm, r, P_TL - 0.08, true, 0.16, 0.003);
            ctx.polish(bpi, bm);
            double re = P_TL - ctx.elap();
            if (re > 0.03) ctx.wdp(bpi, bm, 12, min(0.10, re));
        }
    } else if (mode == 4) {
        // Equal-Time confirmation of Lever 3 (Selective 2-Step Ejection <=25ms inside 4.65s)
        Vi cpi = bpi; EvalMetrics cm = bm;
        ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.22, true, 0.42, 0.0045);
        ctx.polish(bpi, bm);
        ej_imps = run_light_eject(ctx, bpi, bm, 0.025);
        ctx.wdp(bpi, bm, 12, 0.15);
        ctx.polish(bpi, bm);
        if (P_TL - ctx.elap() > 0.18) {
            Vi c2 = bpi; EvalMetrics m2 = bm;
            ctx.run_sa(c2, m2, bpi, bm, bpi, bm, r, P_TL - 0.08, true, 0.16, 0.003);
            ctx.polish(bpi, bm);
            double re = P_TL - ctx.elap();
            if (re > 0.03) ctx.wdp(bpi, bm, 12, min(0.10, re));
        }
    }

    const char* mnames[5] = {"Base", "C1_Post", "C2_Imp", "C2_Kick", "Eject25"};
    std::printf("%s | %-7s | final=%.6f | rbCalls=%3d rbImp=%2d kck=%d rbMs=%5.1f | ejImp=%d | WS=%.1fMB | ok=%d\n",
                argv[1], mnames[mode], calc_points(data, bm),
                rb_calls, rb_imps, rb_kicks, rb_time_ms, ej_imps, peak_mem_mb(), int(ctx.verify_valid(bpi)));
    return 0;
}
