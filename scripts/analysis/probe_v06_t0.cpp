// Probe 1 (v06 Co-Design): Global Beam Width Scaling (W = 96 vs 192 vs 256)
// Pure safe_quota = 0 + build_c(30) fallback + fast <=35ms repair for Top-1 near-feasible Beam
// + Skip Short Tournament 0.36s -> Single uninterrupted Deep SA to 4.25s + Polish(touch(a,b)) + WDP12 + Tail to 4.65s.
// Equal-Time A/B vs v05 baseline (exact same 4.65s CPU budget). Strictly READ-ONLY on src/.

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

// Polish with touch(a, b) fix on t_swp
static void polish_fixed(const Ctx& ctx, Vi& bpi, EvalMetrics& bm) {
    const int N = ctx.N;
    if (N <= 1 || ctx.mov.empty() || ctx.elap() >= P_TL) return;
    Vi pi = bpi;
    EvalMetrics cur = ctx.eval_ex(pi);
    if (cur.cost > ctx.data.B) return;
    StateAux aux; aux.init(pi, ctx.O_, ctx.Pi_, N);

    std::array<uint8_t, 512> dlb, act;
    dlb.fill(0);
    i64 B = ctx.data.B; bool imp = true;

    auto touch = [&](int lo, int hi) noexcept {
        for (int k = max(1, lo - 1), e = min(N, hi + 1); k <= e; ++k) { int w = pi[k]; dlb[w] = 0; act[w] = 1; }
    };
    auto t_rot = [&](int i, int j, int k) noexcept -> bool {
        if (!(0 <= i && i < j && j < k && k <= N)) return false;
        i64 dC = ctx.rot_dC(aux, i, j, k);
        if (cur.cost + dC > B) return false;
        i64 dG = 0, dE = 0; ctx.rot_dGE(pi, i, j, k, dG, dE);
        double nF = ctx.calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
        if (nF <= cur.F + 1e-13 || !ctx.feas_rot(pi, i, j, k)) return false;
        aux.apply_rot(pi, i, j, k, ctx.O_, ctx.Pi_);
        cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nF;
        imp = true; touch(i + 1, k);
        return true;
    };
    auto t_ins = [&](int a, int b) noexcept -> bool {
        if (a == b || b < 1 || b > N) return false;
        return (a < b) ? t_rot(a - 1, a, b) : t_rot(b - 1, a - 1, a);
    };
    auto t_or = [&](int a, int Lb, int b) noexcept -> bool {
        if (a == b || a < 1 || b < 1 || Lb < 1 || a + Lb - 1 > N || b + Lb - 1 > N) return false;
        return (a < b) ? t_rot(a - 1, a + Lb - 1, b + Lb - 1) : t_rot(b - 1, a - 1, a + Lb - 1);
    };
    auto t_swp = [&](int x, int y) noexcept -> bool {
        int a = min(x, y), b = max(x, y);
        if (a == b || a < 1 || b > N) return false;
        if (b == a + 1) return t_rot(a - 1, a, b);
        if (a < ctx.L[pi[b]] || a > ctx.Rb[pi[b]] || b < ctx.L[pi[a]] || b > ctx.Rb[pi[a]]) return false;
        i64 dC = ctx.swp_dC(aux, pi, a, b);
        if (cur.cost + dC > B) return false;
        i64 dG = 0, dE = 0; ctx.swp_dGE(pi, a, b, dG, dE);
        double nF = ctx.calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
        if (nF <= cur.F + 1e-13 || !ctx.feas_swp(pi, a, b)) return false;
        aux.apply_swp(pi, a, b, ctx.O_, ctx.Pi_);
        cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nF;
        imp = true; touch(a, b); // FIXED: touch full [a, b]
        return true;
    };

    u64 chk = 0;
    int max_ch = max(2, min(N / 2, N - 1));
    while (imp && ctx.elap() < P_TL) {
        imp = false;
        for (int i = 1; i <= N; ++i) act[i] = uint8_t(dlb[i] == 0);
        dlb.fill(1);
        for (int k = 1; k < N; ++k) if (act[pi[k]] || act[pi[k + 1]]) t_rot(k - 1, k, k + 1);
        if (ctx.elap() >= P_TL) break;
        for (int u = 1; u <= N; ++u) {
            if (!act[u]) continue;
            if ((++chk & 63ULL) == 0ULL && ctx.elap() >= P_TL) break;
            bool um = (ctx.L[u] < ctx.Rb[u]);
            for (int dir = 0; dir < 2; ++dir) {
                bool od = (dir == 0);
                for (int v : (od ? ctx.cand_out[u] : ctx.cand_in[u])) {
                    int a = aux.pos[u], p = aux.pos[v];
                    if (od ? (a == p - 1) : (a == p + 1)) continue;
                    if (um) {
                        int b = od ? ((a < p) ? (p - 1) : p) : ((a < p) ? p : (p + 1));
                        if (b >= 1 && b <= N && t_ins(a, b)) continue;
                        int tp = od ? (p - 1) : (p + 1);
                        if (tp >= 1 && tp <= N && a != tp && a != p) t_swp(a, tp);
                    } else if (ctx.L[v] < ctx.Rb[v]) {
                        int tp = od ? (a + 1) : (a - 1);
                        if (tp >= 1 && tp <= N) {
                            if (od ? (p > a) : (p < a)) { if (!t_ins(p, tp)) t_swp(p, tp); }
                            else t_swp(p, tp);
                        }
                    }
                }
            }
        }
        if (ctx.elap() >= P_TL) break;
        if (N >= 3) {
            for (int i = 1; i <= N - 2; ++i) {
                if (!act[pi[i]] && !act[pi[i + 1]]) continue;
                if ((++chk & 63ULL) == 0ULL && ctx.elap() >= P_TL) break;
                int u1 = pi[i], u2 = pi[i + 1]; bool mv = false;
                for (int v2 : ctx.cand_out[u1]) {
                    int j = aux.pos[v2] - 1; if (j <= i || j >= N) continue;
                    int v1 = pi[j];
                    for (int w1 : ctx.cand_in[u2]) { int k = aux.pos[w1]; if (k > j && t_rot(i, j, k)) { mv = true; break; } }
                    if (mv) break;
                    for (int w2 : ctx.cand_out[v1]) { int k = aux.pos[w2] - 1; if (k > j && t_rot(i, j, k)) { mv = true; break; } }
                    if (mv) break;
                    if (t_rot(i, j, N)) { mv = true; break; }
                }
            }
            if (ctx.elap() >= P_TL) break;
            for (int j = 1; j < N; ++j) {
                if (!act[pi[j]] && !act[pi[j + 1]]) continue;
                if ((++chk & 63ULL) == 0ULL && ctx.elap() >= P_TL) break;
                int v1 = pi[j]; bool mv = false;
                for (int w2 : ctx.cand_out[v1]) {
                    int k = aux.pos[w2] - 1; if (k <= j || k > N) continue;
                    int w1 = pi[k];
                    for (int u2 : ctx.cand_out[w1]) { int i = aux.pos[u2] - 1; if (i >= 0 && i < j && t_rot(i, j, k)) { mv = true; break; } }
                    if (mv) break;
                }
            }
        }
        if (ctx.elap() >= P_TL) break;
        for (int Lb = 2; Lb <= min(4, N - 1) && ctx.elap() < P_TL; ++Lb) {
            for (int a = 1; a <= N - Lb + 1; ++a) {
                if (!act[pi[a]] && !act[pi[a + Lb - 1]]) continue;
                if ((++chk & 63ULL) == 0ULL && ctx.elap() >= P_TL) break;
                bool dn = false;
                for (int v : ctx.cand_out[pi[a + Lb - 1]]) { int p = aux.pos[v]; if (p >= a && p <= a + Lb - 1) continue; if (t_or(a, Lb, (a + Lb - 1 < p) ? (p - Lb) : p)) { dn = true; break; } }
                if (dn) continue;
                for (int v : ctx.cand_in[pi[a]]) { int p = aux.pos[v]; if (p >= a && p <= a + Lb - 1) continue; if (t_or(a, Lb, (a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1))) break; }
            }
        }
        if (ctx.elap() >= P_TL) break;
        if (N >= 4) {
            double iqg = 1.0 / max(10.0, ctx.Q_sum + double(cur.G_int) * 1e-3);
            int nw_d = 0; double tw = ctx.refresh_weak(pi, iqg, nullptr, nw_d);
            for (int a = 1; a <= N && ctx.elap() < P_TL;) {
                int r = a;
                while (r < N && (r - a + 1) < max_ch && ctx.ew(pi[r], pi[r + 1], iqg) > tw) ++r;
                int Lb = r - a + 1;
                if (Lb >= 2 && Lb < N && (act[pi[a]] || act[pi[r]])) {
                    bool sh = false;
                    for (int v : ctx.cand_out[pi[r]]) { int p = aux.pos[v]; if (p >= a && p <= r) continue; int b = (r < p) ? (p - Lb) : p; if (t_or(a, Lb, b)) { sh = true; break; } }
                    if (!sh && Lb >= 5) for (int b = max(1, a - 40); b <= min(N - Lb + 1, a + 40); ++b) if (b != a && t_or(a, Lb, b)) break;
                }
                a = r + 1;
            }
            for (int p = 1; p <= N - 2; ++p) {
                if ((++chk & 63ULL) == 0ULL && ctx.elap() >= P_TL) break;
                for (int L1 = 1; L1 <= 4 && p + L1 < N; ++L1) {
                    if (!act[pi[p]] && !act[pi[p + L1]]) continue;
                    for (int L2 = 1; L2 <= 4; ++L2) if (L1 + L2 >= 3 && p + L1 + L2 - 1 <= N) t_rot(p - 1, p + L1 - 1, p + L1 + L2 - 1);
                }
            }
        }
        if (ctx.elap() >= P_TL) break;
        for (int a = 1; a < N; ++a) {
            if (!act[pi[a]]) continue;
            if ((++chk & 63ULL) == 0ULL && ctx.elap() >= P_TL) break;
            for (int b = a + 2, bmax = min({N, a + 40, ctx.Rb[pi[a]]}); b <= bmax; ++b) if (t_swp(a, b)) break;
        }
        cur = ctx.eval_ex(pi);
        if (cur.cost <= B && cur.F > bm.F) { bm = cur; bpi = pi; }
    }
}

struct BeamState {
    u64 placed[8] = {0};
    u64 ready[8] = {0};
    uint16_t indeg[502] = {0};
    uint16_t remR[502] = {0};
    int16_t last = 0;
    i64 c_lb = 0, G_int = 0, E_int = 0;
    int iv_viol = 0;
    u64 hash_val = 0;
};

struct BeamCand {
    int src_idx;
    int u;
    i64 nc_lb, nG, nE;
    int nviol;
    double score;
    u64 nhash;
};

struct BeamOut {
    bool has_valid = false;
    Vi best_valid;
    EvalMetrics best_valid_m;
    bool has_near = false;
    Vi best_near;
    EvalMetrics best_near_m;
    int valid_cnt = 0;
    double ms = 0.0;
    double ram_mb = 0.0;
};

static BeamOut run_global_beam(const Ctx& ctx, int W, int branch_lim, double cap_ms) {
    BeamOut out;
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
    std::vector<BeamState> cur_beam, next_beam;
    cur_beam.reserve(W); next_beam.reserve(W);

    BeamState init{};
    for (int u = 1; u <= N; ++u) {
        init.indeg[u] = uint16_t(ctx.base_in[u]);
        if (init.indeg[u] == 0) init.ready[u >> 6] |= (1ULL << (u & 63));
        ++init.remR[clamp(ctx.Rb[u], 1, N)];
    }
    init.c_lb = C_smith;
    cur_beam.push_back(init);

    std::vector<BeamCand> cands; cands.reserve(W * (branch_lim + 10));
    i64 rem_sO[502], rem_sP[502];
    int pick_buf[64];
    std::array<int, 502> mark_pick; mark_pick.fill(0); int pick_ts = 0;
    double cost_w = 1.0 + 0.6 * clamp((ctx.rho_B - 0.85) / 0.14, 0.0, 1.0);

    // O(1) open-addressing hash table for dedup (size 2048 -> handles W <= 512 cleanly)
    u64 ht_key[2048];
    int ht_ts[2048] = {0};
    int cur_ht_ts = 0;

    out.ram_mb = double(
        back_parent.capacity() * sizeof(int) +
        back_node.capacity() * sizeof(int16_t) +
        (2 * W) * sizeof(BeamState) +
        cands.capacity() * sizeof(BeamCand)
    ) / (1024.0 * 1024.0);

    for (int k = 1; k <= N; ++k) {
        cands.clear();
        double rem_G_est = double(N - k) * avg_step_S;
        double el_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        int eff_W = (el_ms > cap_ms * 0.88) ? min(W, 24) : W;
        int eff_br = (el_ms > cap_ms * 0.88) ? min(branch_lim, 8) : branch_lim;

        for (int si = 0; si < int(cur_beam.size()); ++si) {
            const BeamState& stt = cur_beam[si];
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
                              [](const BeamCand& a, const BeamCand& b) { return a.score > b.score; });
            cands.resize(keep);
        } else {
            std::sort(cands.begin(), cands.end(),
                      [](const BeamCand& a, const BeamCand& b) { return a.score > b.score; });
        }

        next_beam.clear();
        std::array<uint8_t, 502> last_cnt; last_cnt.fill(0);
        ++cur_ht_ts;
        int div_cap = max(3, eff_W / 24);

        auto push_c = [&](const BeamCand& c, bool div) -> bool {
            if (div && last_cnt[c.u] >= div_cap) return false;
            u64 key = (c.nhash ^ (u64(c.u) * 0x9E3779B97F4A7C15ULL)) | 1ULL;
            u32 h = u32((key ^ (key >> 33)) & 2047ULL);
            while (ht_ts[h] == cur_ht_ts) {
                if (ht_key[h] == key) return false;
                h = (h + 1U) & 2047U;
            }
            ht_ts[h] = cur_ht_ts;
            ht_key[h] = key;
            ++last_cnt[c.u];

            int idx = int(next_beam.size());
            next_beam.push_back(cur_beam[c.src_idx]);
            BeamState& ns = next_beam.back();
            int u = c.u;
            ns.placed[u >> 6] |= (1ULL << (u & 63));
            ns.ready[u >> 6] &= ~(1ULL << (u & 63));
            --ns.remR[clamp(ctx.Rb[u], 1, N)];
            if (ctx.has_dag) for (int v : ctx.adj[u]) if (--ns.indeg[v] == 0) ns.ready[v >> 6] |= (1ULL << (v & 63));
            ns.last = int16_t(u);
            ns.c_lb = c.nc_lb; ns.G_int = c.nG; ns.E_int = c.nE; ns.iv_viol = c.nviol;
            ns.hash_val = c.nhash;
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
            ++out.valid_cnt;
            if (!out.has_valid || em.F > out.best_valid_m.F) {
                out.has_valid = true; out.best_valid = std::move(pi); out.best_valid_m = em;
            }
        } else if (vi <= max_iv && em.cost <= max_ov_B) {
            if (!out.has_near || em.F > out.best_near_m.F) {
                out.has_near = true; out.best_near = std::move(pi); out.best_near_m = em;
            }
        }
    }
    out.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return out;
}

int main(int argc, char** argv) {
    if (argc < 4) return 1;
    int W = std::atoi(argv[2]);
    double Ts_arg = std::atof(argv[3]); // 0=v05_base, 96, 192, 256, or negative (-96) for seed-only check
    bool seed_only = (W < 0);
    if (seed_only) W = -W;

    ProblemData data = read_instance_file(argv[1]);
    Ctx ctx(data); ctx.preprocess();
    Rng r(0x20262291CAFEBEEFULL);

    struct Seed { Vi pi; int vi = 0; EvalMetrics m; };
    std::vector<Seed> vpool, infs;
    bool has_v = false; Vi bpi; EvalMetrics bm;
    auto reg = [&](Vi c, const EvalMetrics& m) {
        if (!has_v || m.F > bm.F) { has_v = true; bpi = c; bm = m; }
        vpool.push_back({std::move(c), 0, m});
    };

    for (int m = 0; m < 30 && ctx.elap() < P_TL; ++m) {
        Vi c = ctx.build_c(m, r);
        int vi = ctx.iv_viol(c); EvalMetrics em = ctx.eval_ex(c);
        if (vi == 0 && em.cost <= data.B) reg(std::move(c), em);
        else infs.push_back({std::move(c), vi, em});
    }
    double bc_pts = has_v ? calc_points(data, bm) : 0.0;

    BeamOut bo;
    bool repaired_beam = false;
    double rep_ms = 0.0;
    if (W > 0) {
        double cap = (W <= 96) ? 120.0 : (W <= 192 ? 220.0 : 300.0);
        bo = run_global_beam(ctx, W, 14, cap);
        if (bo.has_valid) reg(bo.best_valid, bo.best_valid_m);
        // Fast <= 35ms repair for Top-1 near-feasible Beam if its F > current best valid!
        if (bo.has_near && (!has_v || bo.best_near_m.F > bm.F)) {
            auto rt0 = std::chrono::steady_clock::now();
            Vi wp = bo.best_near; EvalMetrics wm;
            if (ctx.repair_feas(wp, wm, r, 0.035)) {
                repaired_beam = true;
                reg(std::move(wp), wm);
            }
            rep_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - rt0).count();
        }
    }

    if (!has_v && !infs.empty()) {
        sort(infs.begin(), infs.end(), [&](const Seed& a, const Seed& b) {
            double ea = (a.m.cost > data.B) ? double(a.m.cost - data.B) * ctx.inv_B : 0.0;
            double eb = (b.m.cost > data.B) ? double(b.m.cost - data.B) * ctx.inv_B : 0.0;
            return (double(a.vi) + 100.0 * ea) < (double(b.vi) + 100.0 * eb);
        });
        for (int att = 0; !has_v && ctx.elap() < P_TL; ++att) {
            Vi wp = infs[std::size_t(att) % infs.size()].pi; EvalMetrics wm;
            if (ctx.repair_feas(wp, wm, r, min(0.50, P_TL - ctx.elap()))) { reg(std::move(wp), wm); break; }
        }
    }

    double init_pts = calc_points(data, bm);
    if (seed_only) {
        std::printf("%s | W=%3d Ts=%.2f | bc=%.4f -> init=%.4f (d=%+.4f) | bv=%2d rep=%d(%.1fms) | bm=%.1fms ram=%.2fMB WS=%.1fMB\n",
                    argv[1], W, Ts_arg, bc_pts, init_pts, init_pts - bc_pts, bo.valid_cnt, int(repaired_beam), rep_ms, bo.ms, bo.ram_mb, peak_mem_mb());
        return 0;
    }

    if (W == 0) {
        // Exact v05 baseline: Short Tournament 0.36s -> Hungarian #2 -> Deep SA to 4.20s -> polish + wdp12 + tail
        std::vector<std::size_t> tid;
        if (!vpool.empty()) {
            std::size_t bf = 0;
            for (std::size_t i = 1; i < vpool.size(); ++i) if (vpool[i].m.F > vpool[bf].m.F) bf = i;
            tid.push_back(bf);
            auto pd = [&](auto bt) {
                std::size_t bi = bf;
                for (std::size_t i = 0; i < vpool.size(); ++i) {
                    bool dp = false; for (std::size_t p : tid) if (vpool[i].pi == vpool[p].pi) { dp = true; break; }
                    if (!dp && (bi == bf || bt(vpool[i], vpool[bi]))) bi = i;
                }
                if (bi != bf) tid.push_back(bi);
            };
            pd([](const Seed& a, const Seed& b) { return a.m.cost < b.m.cost; });
            pd([](const Seed& a, const Seed& b) { return a.m.G_int > b.m.G_int; });
        }
        if (tid.size() >= 2 && P_TL - ctx.elap() > 1.5) {
            double slot = min(0.13, 0.36 / double(tid.size()));
            for (std::size_t id : tid) {
                double se = min(P_TL - 1.5, ctx.elap() + slot);
                if (se <= ctx.elap() + 0.01) break;
                Vi cpi = vpool[id].pi, bp = cpi; EvalMetrics cm = vpool[id].m, em = cm;
                ctx.run_sa(cpi, cm, bp, em, bpi, bm, r, se, true, 0.90, 0.015);
                if (em.cost <= data.B && em.F > bm.F) { bm = em; bpi = bp; }
            }
        }
    }

    // Hungarian #2 using best_G
    if (ctx.elap() < P_TL - 1.0) ctx.rebuild_candidates(double(bm.G_int) * 1e-3);
    double sa_start = ctx.elap();

    // Single uninterrupted Deep SA -> 4.25s (4.20s for v05 baseline, wait: equal-time! Let's both go to 4.22s!)
    double sa_end = (W == 0) ? 4.20 : 4.25;
    if (ctx.elap() < sa_end - 0.05) {
        Vi cpi = bpi; EvalMetrics cm = bm;
        ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, Ts_arg, 0.0045);
    }
    polish_fixed(ctx, bpi, bm);
    ctx.wdp(bpi, bm, 12, 0.15);
    polish_fixed(ctx, bpi, bm);
    if (P_TL - ctx.elap() > 0.18) {
        Vi cpi = bpi; EvalMetrics cm = bm;
        ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, P_TL - 0.08, true, 0.16, 0.003);
        polish_fixed(ctx, bpi, bm);
        double re = P_TL - ctx.elap();
        if (re > 0.03) ctx.wdp(bpi, bm, 12, min(0.10, re));
    }

    std::printf("%s | W=%3d Ts=%.2f | bc=%.4f init=%.4f | final=%.6f | bm=%5.1fms rep=%d saDur=%.2fs | ram=%.2fMB WS=%.1fMB | ok=%d\n",
                argv[1], W, Ts_arg, bc_pts, init_pts, calc_points(data, bm),
                bo.ms, int(repaired_beam), max(0.0, sa_end - sa_start),
                bo.ram_mb, peak_mem_mb(), int(ctx.verify_valid(bpi)));
    return 0;
}
