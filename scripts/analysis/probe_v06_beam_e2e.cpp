// End-to-End 4.65s Probe for Lever 4 (Beam-64/96 + Feasibility-Protected Beam Slots)
// Compares:
//   mode 0: v05 baseline (30 build_c + 0.36s Tournament + Hungarian #2 + Deep SA -> 4.20s)
//   mode 1: Beam-64 (70ms, 15% cost-safe slots) + build_c(30) + Skip Tournament (starts Deep SA at ~0.13s -> 4.20s!)
//   mode 2: Beam-64 (70ms, 15% cost-safe slots) + build_c(30) + Short 2-seed Tournament (0.24s) + Deep SA -> 4.20s
// Also tests 33/33 feasibility of the cost-safe Beam-64 when run with mode=99 (beam-only check).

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

static ProblemData read_instance_file(const std::string& path) {
    std::FILE* fp = std::freopen(path.c_str(), "rb", stdin);
    if (!fp) std::exit(1);
    return read_input();
}

struct BeamState {
    u64 placed[8];
    u64 ready[8];
    uint16_t indeg[502];
    uint16_t remR[502];
    int16_t last = 0;
    int parent_idx = -1;
    i64 c_lb = 0;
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

static std::vector<std::pair<Vi, EvalMetrics>> run_beam_safe(const Ctx& ctx, int W, int branch_lim, double cap_ms, double& out_ms) {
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

    BeamState init;
    std::memset(&init, 0, sizeof(init));
    for (int u = 1; u <= N; ++u) {
        init.indeg[u] = uint16_t(ctx.base_in[u]);
        if (init.indeg[u] == 0) init.ready[u >> 6] |= (1ULL << (u & 63));
        ++init.remR[clamp(ctx.Rb[u], 1, N)];
    }
    init.parent_idx = -1; init.c_lb = C_smith; init.score = 0.0;
    cur_beam.push_back(init);

    std::vector<BeamCand> cands; cands.reserve(W * (branch_lim + 10));
    i64 rem_sO[502], rem_sP[502];
    int pick_buf[64];
    std::array<int, 502> mark_pick; mark_pick.fill(0); int pick_ts = 0;
    double cost_w = 1.0 + 0.6 * clamp((ctx.rho_B - 0.85) / 0.14, 0.0, 1.0);
    int safe_quota = (ctx.rho_B >= 0.90) ? max(4, W / 5) : 0;

    for (int k = 1; k <= N; ++k) {
        cands.clear();
        double rem_G_est = double(N - k) * avg_step_S;
        double el_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        int eff_W = (el_ms > cap_ms * 0.85) ? min(W, 16) : W;
        int eff_br = (el_ms > cap_ms * 0.85) ? min(branch_lim, 8) : branch_lim;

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

        next_beam.clear();
        std::array<uint8_t, 502> last_cnt; last_cnt.fill(0);
        std::vector<u64> seen_h; seen_h.reserve(eff_W);

        auto push_c = [&](const BeamCand& c, bool div) -> bool {
            if (div && last_cnt[c.u] >= 3) return false;
            u64 key = c.nhash ^ (u64(c.u) * 0x9E3779B97F4A7C15ULL);
            for (u64 kh : seen_h) if (kh == key) return false;
            seen_h.push_back(key); ++last_cnt[c.u];
            int idx = int(next_beam.size());
            next_beam.push_back(cur_beam[c.src_idx]);
            BeamState& ns = next_beam.back();
            int u = c.u;
            ns.placed[u >> 6] |= (1ULL << (u & 63));
            ns.ready[u >> 6] &= ~(1ULL << (u & 63));
            --ns.remR[clamp(ctx.Rb[u], 1, N)];
            if (ctx.has_dag) for (int v : ctx.adj[u]) if (--ns.indeg[v] == 0) ns.ready[v >> 6] |= (1ULL << (v & 63));
            ns.last = int16_t(u); ns.parent_idx = c.src_idx;
            ns.c_lb = c.nc_lb; ns.G_int = c.nG; ns.E_int = c.nE; ns.iv_viol = c.nviol;
            ns.score = c.score; ns.hash_val = c.nhash;
            back_parent[k * W + idx] = c.src_idx; back_node[k * W + idx] = int16_t(u);
            return true;
        };

        // Reserve safe_quota slots for lowest-c_lb & iv_viol==0 states on tight budget!
        if (safe_quota > 0) {
            std::vector<int> ord_c(cands.size());
            for (size_t i = 0; i < cands.size(); ++i) ord_c[i] = int(i);
            int lim = min<int>(int(ord_c.size()), safe_quota * 4);
            std::partial_sort(ord_c.begin(), ord_c.begin() + lim, ord_c.end(), [&](int a, int b) {
                if (cands[a].nviol != cands[b].nviol) return cands[a].nviol < cands[b].nviol;
                if (cands[a].nc_lb != cands[b].nc_lb) return cands[a].nc_lb < cands[b].nc_lb;
                return cands[a].score > cands[b].score;
            });
            for (int i = 0; i < lim && int(next_beam.size()) < min(safe_quota, eff_W); ++i) push_c(cands[ord_c[i]], true);
        }

        int keep = min<int>(int(cands.size()), eff_W * 3);
        std::partial_sort(cands.begin(), cands.begin() + keep, cands.end(),
                          [](const BeamCand& a, const BeamCand& b) { return a.score > b.score; });
        for (int i = 0; i < keep && int(next_beam.size()) < eff_W; ++i) push_c(cands[i], true);
        if (int(next_beam.size()) < eff_W) for (int i = 0; i < keep && int(next_beam.size()) < eff_W; ++i) push_c(cands[i], false);
        cur_beam.swap(next_beam);
    }

    std::vector<std::pair<Vi, EvalMetrics>> out;
    for (int bi = 0; bi < int(cur_beam.size()); ++bi) {
        Vi pi(N + 2, 0); int ci = bi; bool ok = true;
        for (int k = N; k >= 1; --k) { if (ci < 0 || ci >= W) { ok = false; break; } pi[k] = back_node[k * W + ci]; ci = back_parent[k * W + ci]; }
        if (ok && ctx.verify_valid(pi)) out.push_back({std::move(pi), ctx.eval_ex(pi)});
    }
    std::sort(out.begin(), out.end(), [](const auto& a, const auto& b) { return a.second.F > b.second.F; });
    out_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return out;
}

int main(int argc, char** argv) {
    if (argc < 3) return 1;
    int mode = std::atoi(argv[2]);
    ProblemData data = read_instance_file(argv[1]);
    Ctx ctx(data); ctx.preprocess();
    Rng r(0x20262291CAFEBEEFULL);

    if (mode == 99) {
        double bms = 0.0;
        auto bs = run_beam_safe(ctx, 64, 14, 75.0, bms);
        double pts = bs.empty() ? 0.0 : calc_points(data, bs[0].second);
        std::printf("%s | SafeBeam64: valid=%2d pts=%.4f (%.1fms)\n", argv[1], int(bs.size()), pts, bms);
        return 0;
    }

    struct Seed { Vi pi; int vi = 0; EvalMetrics m; };
    std::vector<Seed> vpool, infs;
    bool has_v = false; Vi bpi; EvalMetrics bm;
    auto reg = [&](Vi c, const EvalMetrics& m) {
        if (!has_v || m.F > bm.F) { has_v = true; bpi = c; bm = m; }
        vpool.push_back({std::move(c), 0, m});
    };

    double beam_ms = 0.0;
    if (mode == 1 || mode == 2) {
        auto bres = run_beam_safe(ctx, 64, 14, 75.0, beam_ms);
        for (size_t i = 0; i < min<size_t>(bres.size(), 3U); ++i) reg(std::move(bres[i].first), bres[i].second);
    }

    for (int m = 0; m < 30 && ctx.elap() < TL; ++m) {
        Vi c = ctx.build_c(m, r);
        int vi = ctx.iv_viol(c); EvalMetrics em = ctx.eval_ex(c);
        if (vi == 0 && em.cost <= data.B) reg(std::move(c), em);
        else infs.push_back({std::move(c), vi, em});
    }
    if (!has_v && !infs.empty()) {
        for (int att = 0; !has_v && ctx.elap() < TL; ++att) {
            Vi wp = infs[std::size_t(att) % infs.size()].pi; EvalMetrics wm;
            if (ctx.repair_feas(wp, wm, r, min(0.50, TL - ctx.elap()))) { reg(std::move(wp), wm); break; }
        }
    }
    double init_pts = calc_points(data, bm);

    // Tournament (mode 0 = v05 0.36s, mode 1 = skip tournament!, mode 2 = short 0.24s)
    if (mode == 0 || mode == 2) {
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
            if (mode == 0) pd([](const Seed& a, const Seed& b) { return a.m.G_int > b.m.G_int; });
        }
        double tot_t = (mode == 0) ? 0.36 : 0.24;
        if (tid.size() >= 2 && TL - ctx.elap() > 1.5) {
            double slot = min(0.13, tot_t / double(tid.size()));
            for (std::size_t id : tid) {
                double se = min(TL - 1.5, ctx.elap() + slot);
                if (se <= ctx.elap() + 0.01) break;
                Vi cpi = vpool[id].pi, bp = cpi; EvalMetrics cm = vpool[id].m, em = cm;
                ctx.run_sa(cpi, cm, bp, em, bpi, bm, r, se, true, 0.90, 0.015);
                if (em.cost <= data.B && em.F > bm.F) { bm = em; bpi = bp; }
            }
        }
    }

    if (ctx.elap() < TL - 1.0) ctx.rebuild_candidates(double(bm.G_int) * 1e-3);
    if (ctx.elap() < 4.15) {
        Vi cpi = bpi; EvalMetrics cm = bm;
        ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.20, true, 0.42, 0.0045);
    }
    ctx.polish(bpi, bm);
    ctx.wdp(bpi, bm, 12, 0.15);
    ctx.polish(bpi, bm);
    if (TL - ctx.elap() > 0.18) {
        Vi cpi = bpi; EvalMetrics cm = bm;
        ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.08, true, 0.16, 0.003);
        ctx.polish(bpi, bm);
        double re = TL - ctx.elap();
        if (re > 0.03) ctx.wdp(bpi, bm, 12, min(0.10, re));
    }

    const char* mname = (mode == 0) ? "M0_v05" : (mode == 1 ? "M1_BmNoT" : "M2_BmShT");
    std::printf("%s | %-8s | init=%.4f | final=%.6f | bm=%.1fms | ok=%d\n",
                argv[1], mname, init_pts, calc_points(data, bm), beam_ms, int(ctx.verify_valid(bpi)));
    return 0;
}
