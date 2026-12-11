#!/usr/bin/env python3
"""
Generate 4 standalone C++17 breakthrough architecture binaries in scripts/analysis/:
  - v14_arch_x.cpp  : Memetic ATSP-EAX + Generalized Internal IPT + 0-ms C1_dual Beam
  - v14_arch_y.cpp  : Guided Local Search (GLS) + Non-Adjacent Directed 4-Opt + 0-ms C1_dual Beam
  - v14_arch_y2.cpp : v12 SA + Non-Adjacent Directed 4-Opt (isolates 4-Opt topology contribution)
  - v14_arch_z.cpp  : Parallel Tempering (4 Replicas) + 0-ms C1_dual Beam (CPU-clock) + Internal IPT
All accept optional argv[1] = CPU time limit in seconds (default 4.65).
NEVER modifies src/ or submit/.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
SRC_SOLVER = (ROOT / "src" / "solver.hpp").read_text(encoding="utf-8")
OUT_DIR = ROOT / "scripts" / "analysis"


def must_replace(s: str, old: str, new: str, tag: str) -> str:
    if old not in s:
        raise RuntimeError(f"Anchor not found for {tag}:\n{old[:200]}")
    if s.count(old) != 1:
        raise RuntimeError(f"Anchor not unique ({s.count(old)}) for {tag}")
    return s.replace(old, new, 1)


def make_dynamic_tl_base(s: str) -> str:
    """Replace static constexpr TL/WALL_TL with runtime globals so argv[1] sets 4.65 or 15.0 cleanly."""
    s = must_replace(s, '#include "input.hpp"', '#include "../../src/input.hpp"', "inc_input")
    s = must_replace(
        s,
        "static constexpr double TL = 4.65;\nstatic constexpr double WALL_TL = 16.00;",
        "inline double TL = 4.65;\ninline double WALL_TL = 16.00;",
        "dyn_tl",
    )
    return s


MAIN_FOOTER = """
#include <cstdlib>
#include "../../src/output.hpp"

int main(int argc, char** argv) {
    if (argc >= 2) {
        solver_detail::TL = std::atof(argv[1]);
        solver_detail::WALL_TL = std::max(16.0, solver_detail::TL * 2.5 + 4.0);
    }
    ProblemData data = read_input();
    std::vector<int> order = solve(data);
    write_output(order);
    return 0;
}
"""


# ---------------------------------------------------------------------------
# Common Upgrade 1: 0-ms C1_dual Beam (reusing up/vp from rebuild_candidates + CPU-clock elap())
# ---------------------------------------------------------------------------
def add_c1_0ms_beam(s: str) -> str:
    # Add ap_alpha, ap_beta, ap_opt_w, beam_pool to Ctx
    s = must_replace(
        s,
        "    std::vector<double> sratio, srank, sr_s;",
        "    std::vector<double> sratio, srank, sr_s, ap_alpha, ap_beta;\n    double ap_opt_w = 0.0, ap_iqg = 0.0, ap_ac = 1.0, ap_bd = 0.1;",
        "c1_fields",
    )
    # Save up/vp inside rebuild_candidates (0 extra AP, 0 extra ms!)
    old_ap_save = """        match_next.assign(N + 1, 0);
        double ap_g = 0.0;"""
    new_ap_save = """        ap_alpha.assign(sz + 1, 0.0);
        ap_beta.assign(sz + 1, 0.0);
        ap_opt_w = 0.0;
        for (int i = 1; i <= sz; ++i) { ap_alpha[i] = -up[i]; ap_beta[i] = -vp[i]; ap_opt_w += ap_alpha[i] + ap_beta[i]; }
        ap_iqg = inv_qg; ap_ac = ac; ap_bd = bd;
        match_next.assign(N + 1, 0);
        double ap_g = 0.0;"""
    s = must_replace(s, old_ap_save, new_ap_save, "c1_save_duals")

    # Upgrade run_global_beam to use CPU-clock elap() + 0-ms dual potential lookahead + also return diverse valid pool
    old_beam_hdr = """    struct BeamOut {
        bool has_valid = false, has_near = false;
        Vi best_valid, best_near;
        EvalMetrics best_valid_m, best_near_m;
    };

    BeamOut run_global_beam() const {
        BeamOut out;
        if (N <= 12 || mov.empty() || elap() >= TL - 1.5) return out;

        const int W = (N < 400) ? 192 : 96;
        const int br_lim = 14;
        const double cap_ms = (N < 400) ? 180.0 : 120.0;
        const int nwords = (N + 64) / 64;
        const i64 B = data.B;
        const u32* sr = SR.data();
        const auto t0 = std::chrono::steady_clock::now();

        struct BState {
            u64 pl[8] = {0}, rd[8] = {0};
            uint16_t idg[502] = {0}, rR[502] = {0};
            int16_t last = 0;
            i64 c_lb = 0, G = 0, E = 0;
            int iv = 0;
            u64 hv = 0;
        };
        struct BCand {
            int si, u;
            i64 clb, nG, nE;
            int niv;
            double sc;
            u64 nh;
        };"""

    new_beam_hdr = """    struct BeamOut {
        bool has_valid = false, has_near = false;
        Vi best_valid, best_near;
        EvalMetrics best_valid_m, best_near_m;
        std::vector<Vi> valid_pool;
    };

    BeamOut run_global_beam() const {
        BeamOut out;
        if (N <= 12 || mov.empty() || elap() >= TL - 1.5) return out;

        const int W = (N < 400) ? 192 : 96;
        const int br_lim = 14;
        const double cap_s = (N < 400) ? 0.180 : 0.120;
        const int nwords = (N + 64) / 64;
        const i64 B = data.B;
        const u32* sr = SR.data();
        const double t0_cpu = elap();
        const bool use_dual = (int(ap_alpha.size()) >= N + 2);
        double init_remW = 0.0;
        if (use_dual) for (int i = 1; i <= N; ++i) init_remW += ap_alpha[i] + ap_beta[i];

        struct BState {
            u64 pl[8] = {0}, rd[8] = {0};
            uint16_t idg[502] = {0}, rR[502] = {0};
            int16_t last = 0;
            i64 c_lb = 0, G = 0, E = 0;
            int iv = 0;
            u64 hv = 0;
            double remW = 0.0, curW = 0.0;
        };
        struct BCand {
            int si, u;
            i64 clb, nG, nE;
            int niv;
            double sc, nremW, ncurW;
            u64 nh;
        };"""
    s = must_replace(s, old_beam_hdr, new_beam_hdr, "c1_beam_hdr")

    s = must_replace(
        s,
        "        init.c_lb = C_sm;\n        cb.push_back(init);",
        "        init.c_lb = C_sm; init.remW = init_remW; init.curW = 0.0;\n        cb.push_back(init);",
        "c1_beam_init",
    )

    old_beam_clk = """        for (int k = 1; k <= N; ++k) {
            double el_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            if (el_ms >= cap_ms * 1.25 || elap() >= TL - 1.5) { completed = false; break; }
            int eW = (el_ms > cap_ms * 0.88) ? min(W, 24) : W;
            int eB = (el_ms > cap_ms * 0.88) ? min(br_lim, 8) : br_lim;"""
    new_beam_clk = """        for (int k = 1; k <= N; ++k) {
            double el_s = elap() - t0_cpu;
            if (el_s >= cap_s * 1.25 || elap() >= TL - 1.5) { completed = false; break; }
            int eW = (el_s > cap_s * 0.88) ? min(W, 24) : W;
            int eB = (el_s > cap_s * 0.88) ? min(br_lim, 8) : br_lim;"""
    s = must_replace(s, old_beam_clk, new_beam_clk, "c1_beam_clk")

    old_beam_sc = """                    double sc = safe_log(Q_sum + double(nG) * 1e-3 + rem_G)
                              - cost_w * double(nclb) * inv_B - double(nE) * 2e-6 - bp_ - 5.0 * double(niv);
                    cands.push_back({si, u, nclb, nG, nE, niv, sc, stt.hv ^ zh[u]});"""
    new_beam_sc = """                    double nremW = stt.remW, ncurW = stt.curW, dual_adj = 0.0;
                    if (use_dual) {
                        nremW = stt.remW - (ap_alpha[u] + ap_beta[u]);
                        if (stt.last > 0) ncurW += cand_w(stt.last, u, ap_iqg, ap_ac, ap_bd);
                        // Exact O(1) admissible dual-potential lookahead delta (blended safely so tight cost is never double-counted)
                        double rem_ub = nremW + ap_alpha[u] + ap_beta[N + 1];
                        double eta = (rho_B > 0.90) ? 0.35 : 0.65;
                        dual_adj = eta * ((ncurW + rem_ub) - ap_opt_w);
                    }
                    double sc = safe_log(Q_sum + double(nG) * 1e-3 + rem_G)
                              - cost_w * double(nclb) * inv_B - double(nE) * 2e-6 + dual_adj - bp_ - 5.0 * double(niv);
                    cands.push_back({si, u, nclb, nG, nE, niv, sc, nremW, ncurW, stt.hv ^ zh[u]});"""
    s = must_replace(s, old_beam_sc, new_beam_sc, "c1_beam_sc")

    s = must_replace(
        s,
        "                ns.last = int16_t(u); ns.c_lb = c.clb; ns.G = c.nG; ns.E = c.nE; ns.iv = c.niv; ns.hv = c.nh;",
        "                ns.last = int16_t(u); ns.c_lb = c.clb; ns.G = c.nG; ns.E = c.nE; ns.iv = c.niv; ns.hv = c.nh; ns.remW = c.nremW; ns.curW = c.ncurW;",
        "c1_beam_push",
    )

    old_beam_ext = """            if (vi == 0 && em.cost <= B && verify_valid(pi)) {
                if (!out.has_valid || em.F > out.best_valid_m.F) {
                    out.has_valid = true; out.best_valid = std::move(pi); out.best_valid_m = em;
                }
            }"""
    new_beam_ext = """            if (vi == 0 && em.cost <= B && verify_valid(pi)) {
                if (out.valid_pool.size() < 16U) out.valid_pool.push_back(pi);
                if (!out.has_valid || em.F > out.best_valid_m.F) {
                    out.has_valid = true; out.best_valid = std::move(pi); out.best_valid_m = em;
                }
            }"""
    s = must_replace(s, old_beam_ext, new_beam_ext, "c1_beam_ext")
    return s


# ---------------------------------------------------------------------------
# Common Upgrade 2: Generalized Internal IPT + Directed ATSP-EAX methods on Ctx
# ---------------------------------------------------------------------------
IPT_EAX_METHODS = """
    // ==================== Generalized Internal IPT (O(N log N) Prefix-XOR Sort) ====================

    bool cross_ipt(const Vi& A, const Vi& B, Vi& child, EvalMetrics& cm, Rng& r) const {
        if (N < 6) return false;
        // 128-bit Zobrist hashes
        Rng zr(0xA1B2C3D4E5F60718ULL ^ u64(N));
        u64 h1[502], h2[502];
        for (int i = 1; i <= N; ++i) { h1[i] = zr.next_u64(); h2[i] = zr.next_u64(); }

        struct HK {
            u64 a, b; int k;
            bool operator<(const HK& o) const noexcept { return a != o.a ? a < o.a : (b != o.b ? b < o.b : k < o.k); }
        };
        std::vector<HK> D(N + 1);
        u64 xa = 0, xb = 0;
        D[0] = {0, 0, 0};
        for (int k = 1; k <= N; ++k) {
            xa ^= h1[A[k]] ^ h1[B[k]];
            xb ^= h2[A[k]] ^ h2[B[k]];
            D[k] = {xa, xb, k};
        }
        std::vector<HK> Ds = D;
        sort(Ds.begin(), Ds.end());

        // Collect all minimal differing windows [l..r] where D[l-1] == D[r] and exact set matches
        struct Win { int l, r; };
        std::vector<Win> wins;
        Vi cnt(N + 1, 0);
        int ts = 0;
        auto verify_set = [&](int l, int rr) -> bool {
            bool diff = false;
            for (int t = l; t <= rr; ++t) if (A[t] != B[t]) { diff = true; break; }
            if (!diff) return false;
            ++ts;
            for (int t = l; t <= rr; ++t) cnt[A[t]] = ts;
            for (int t = l; t <= rr; ++t) if (cnt[B[t]] != ts) return false;
            return true;
        };

        for (int i = 0; i <= N; ) {
            int j = i;
            while (j <= N && Ds[j].a == Ds[i].a && Ds[j].b == Ds[i].b) ++j;
            // Minimal consecutive pairs in this hash equivalence class
            for (int p = i; p + 1 < j; ++p) {
                int l = Ds[p].k + 1, rr = Ds[p + 1].k;
                if (rr - l >= 2 && !(l == 1 && rr == N) && verify_set(l, rr)) {
                    wins.push_back({l, rr});
                }
            }
            i = j;
        }
        if (wins.empty()) return false;

        // Pick non-overlapping maximal set of windows by sorting by right endpoint
        sort(wins.begin(), wins.end(), [](const Win& x, const Win& y) { return x.r != y.r ? x.r < y.r : x.l > y.l; });
        std::vector<Win> indep;
        int last_r = 0;
        for (const auto& w : wins) {
            if (w.l > last_r) { indep.push_back(w); last_r = w.r; }
        }

        EvalMetrics mA = eval_ex(A), mB = eval_ex(B);
        double target_F = max(mA.F, mB.F);
        bool found = false;
        Vi best_pi;
        EvalMetrics best_m;
        best_m.F = -1e100;

        // Build optimal combination over independent windows on base A (and also on base B)
        const u32* sr = SR.data();
        for (int dir = 0; dir < 2; ++dir) {
            const Vi& base = (dir == 0) ? A : B;
            const Vi& alt = (dir == 0) ? B : A;
            Vi cand = base;
            EvalMetrics cur_m = (dir == 0) ? mA : mB;
            double iqg = 1.0 / max(10.0, Q_sum + double(cur_m.G_int) * 1e-3);

            // Precompute prefix token T on base (invariant at boundaries of every IPT window!)
            std::vector<i64> pT(N + 2, 0);
            i64 t_acc = data.L0;
            for (int k = 1; k <= N; ++k) { pT[k] = t_acc; t_acc += O_[base[k]]; }

            // Compute exact (dG, dE, dC) of swapping each independent window from base to alt
            int nw = int(indep.size());
            std::vector<i64> w_dG(nw, 0), w_dE(nw, 0), w_dC(nw, 0);
            for (int wi = 0; wi < nw; ++wi) {
                int l = indep[wi].l, rr = indep[wi].r;
                i64 g0 = 0, e0 = 0, g1 = 0, e1 = 0, c0 = 0, c1 = 0, t0 = pT[l], t1 = pT[l];
                auto ae = [&](int u, int v, i64& g, i64& e) { u32 pk = sr[u * st + v]; g += i64(pk >> 10U); e += i64(pk & 1023U); };
                if (l > 1) { ae(base[l - 1], base[l], g0, e0); ae(base[l - 1], alt[l], g1, e1); }
                for (int k = l; k < rr; ++k) { ae(base[k], base[k + 1], g0, e0); ae(alt[k], alt[k + 1], g1, e1); }
                if (rr < N) { ae(base[rr], base[rr + 1], g0, e0); ae(alt[rr], base[rr + 1], g1, e1); }
                for (int k = l; k <= rr; ++k) {
                    c0 += Pi_[base[k]] * t0 + Po_[base[k]] * O_[base[k]]; t0 += O_[base[k]];
                    c1 += Pi_[alt[k]] * t1 + Po_[alt[k]] * O_[alt[k]]; t1 += O_[alt[k]];
                }
                w_dG[wi] = g1 - g0; w_dE[wi] = e1 - e0; w_dC[wi] = c1 - c0;
            }

            // Sweep cost-lagrange multiplier lam to pick best feasible subset of windows!
            const double lams[4] = {1.0, 1.3, 2.0, 4.0};
            for (int li = 0; li < 4; ++li) {
                double lam = lams[li];
                Vi trial = base;
                int changed = 0;
                for (int wi = 0; wi < nw; ++wi) {
                    double sc = double(w_dG[wi]) * (1e-3 * iqg) - double(w_dE[wi]) * 2e-6 - lam * double(w_dC[wi]) * inv_B;
                    if (sc > 1e-12) {
                        for (int k = indep[wi].l; k <= indep[wi].r; ++k) trial[k] = alt[k];
                        ++changed;
                    }
                }
                if (changed == 0) continue;
                EvalMetrics tm = eval_ex(trial);
                if (tm.cost > data.B && tm.cost <= data.B + data.B / 30) {
                    StateAux aux; aux.init(trial, O_, Pi_, N);
                    repair_cost(trial, aux, tm, r, 0.002);
                }
                if (tm.cost <= data.B && tm.F > best_m.F + 1e-12 && verify_valid(trial)) {
                    best_m = tm; best_pi = std::move(trial); found = true;
                }
            }
            // Also try best single-window swap on base
            for (int wi = 0; wi < nw; ++wi) {
                if (cur_m.cost + w_dC[wi] > data.B) continue;
                double nf = calc_F(cur_m.cost + w_dC[wi], cur_m.G_int + w_dG[wi], cur_m.E_int + w_dE[wi]);
                if (nf > max(best_m.F, target_F) + 1e-12) {
                    Vi trial = base;
                    for (int k = indep[wi].l; k <= indep[wi].r; ++k) trial[k] = alt[k];
                    EvalMetrics tm = eval_ex(trial);
                    if (tm.cost <= data.B && tm.F > best_m.F + 1e-12 && verify_valid(trial)) {
                        best_m = tm; best_pi = std::move(trial); found = true;
                    }
                }
            }
        }
        if (found) { child = std::move(best_pi); cm = best_m; }
        return found;
    }

    // ==================== Directed ATSP-EAX (AB-Cycle Decomposition + Valid Patching) ====================

    bool cross_eax(const Vi& A, const Vi& B, Vi& child, EvalMetrics& cm, Rng& r, int n_trials = 3) const {
        if (N < 6) return false;
        Vi nA(N + 1, 0), nB(N + 1, 0), pB(N + 1, 0);
        nA[0] = A[1]; nB[0] = B[1]; pB[B[1]] = 0;
        for (int k = 1; k < N; ++k) { nA[A[k]] = A[k + 1]; nB[B[k]] = B[k + 1]; pB[B[k + 1]] = B[k]; }
        nA[A[N]] = 0; nB[B[N]] = 0; pB[0] = B[N];

        // Decompose E(A) \\triangle E(B) into unique directed AB-cycles via u -> pB[nA[u]]
        std::vector<uint8_t> vis(N + 1, 0);
        std::vector<Vi> cycles;
        for (int u = 0; u <= N; ++u) {
            if (vis[u]) continue;
            Vi cyc;
            int cur = u;
            while (!vis[cur]) {
                vis[cur] = 1;
                cyc.push_back(cur);
                cur = pB[nA[cur]];
            }
            if (cyc.size() >= 2U) cycles.push_back(std::move(cyc));
        }
        if (cycles.empty()) return false;

        EvalMetrics mA = eval_ex(A);
        double iqg = 1.0 / max(10.0, Q_sum + double(mA.G_int) * 1e-3);
        double ac = alpha_cost(), bd = beta_disp();
        auto w_patch = [&](int u, int v) -> double {
            if (u == 0 || v == 0) return 0.0;
            return cand_w(u, v, iqg, ac, bd);
        };

        bool found = false;
        Vi best_pi;
        EvalMetrics best_m;
        best_m.F = -1e100;

        for (int tr = 0; tr < n_trials; ++tr) {
            // Pick 1..min(3, n_cycles) AB-cycles (prefer shorter cycles so subtour patching is clean!)
            Vi nxt = nA;
            int nc = int(cycles.size());
            int take = (tr == 0) ? 1 : r.rng(1, min(3, nc));
            std::vector<uint8_t> picked(nc, 0);
            for (int k = 0; k < take; ++k) {
                int ci = int(r.u(u32(nc)));
                if (picked[ci]) continue;
                picked[ci] = 1;
                // Apply directed AB-cycle: for every u in cyc, replace A-edge (u -> nA[u]) with B-edge (u -> nB[u])!
                // Wait: verify! In cycle u_0, u_1, ..., u_{L-1}, u_{i+1} = pB[nA[u_i]], so nB[u_{i+1}] = nA[u_i].
                // Thus the set of targets {nA[u] : u in cyc} == {nB[u] : u in cyc}!!
                // Replacing nxt[u] = nB[u] for all u in cyc preserves EXACT bijection on {0..N}!
                for (int u : cycles[ci]) nxt[u] = nB[u];
            }

            // Merge subtour cycles into the open path starting at 0 -> nxt[0]
            int guard = 0;
            while (++guard <= N) {
                std::vector<int> comp(N + 1, -1);
                Vi path;
                path.reserve(N + 1);
                int cur = nxt[0];
                comp[0] = 0;
                while (cur >= 1 && cur <= N && comp[cur] == -1) {
                    comp[cur] = 0;
                    path.push_back(cur);
                    cur = nxt[cur];
                }
                if (int(path.size()) == N) break;

                // Find smallest subtour cycle
                Vi best_cyc;
                for (int i = 1; i <= N; ++i) {
                    if (comp[i] == -1) {
                        Vi cyc;
                        int x = i;
                        while (x >= 1 && x <= N && comp[x] == -1) { comp[x] = 1; cyc.push_back(x); x = nxt[x]; }
                        if (best_cyc.empty() || cyc.size() < best_cyc.size()) best_cyc = std::move(cyc);
                    }
                }
                if (best_cyc.empty()) break;

                // Patch best_cyc into open path minimizing loss + DAG/interval penalty
                double best_loss = 1e100;
                int btype = 0, bu = -1, bx = -1;
                int p_start = path.empty() ? 0 : path.front();
                int p_end = path.empty() ? 0 : path.back();

                // Sample path positions if path is huge so patching stays < 0.2ms
                int ps = int(path.size());
                int p_step = (ps * int(best_cyc.size()) > 6000) ? max(1, ps / 80) : 1;

                for (int x : best_cyc) {
                    int y = nxt[x];
                    double wxy = w_patch(x, y);
                    if (p_end > 0) {
                        double loss = wxy - w_patch(p_end, y);
                        if (has_dag && desc[y].test(p_end)) loss += 5.0;
                        if (loss < best_loss) { best_loss = loss; btype = 1; bx = x; }
                    }
                    if (p_start > 0) {
                        double loss = wxy - w_patch(x, p_start);
                        if (has_dag && desc[p_start].test(x)) loss += 5.0;
                        if (loss < best_loss) { best_loss = loss; btype = 2; bx = x; }
                    }
                    for (int pi_i = 0; pi_i + 1 < ps; pi_i += p_step) {
                        int u = path[pi_i], v = path[pi_i + 1];
                        double loss = (w_patch(u, v) + wxy) - (w_patch(u, y) + w_patch(x, v));
                        if (has_dag && (desc[y].test(u) || desc[v].test(x))) loss += 5.0;
                        if (loss < best_loss) { best_loss = loss; btype = 0; bu = u; bx = x; }
                    }
                }
                if (bx < 0) break;
                int y = nxt[bx];
                if (btype == 0) { int v = nxt[bu]; nxt[bu] = y; nxt[bx] = v; }
                else if (btype == 1) { nxt[p_end] = y; nxt[bx] = 0; }
                else { nxt[bx] = p_start; nxt[0] = y; }
            }

            // Extract permutation
            Vi trial(N + 2, 0), rpos(N + 1, 0);
            int cur = nxt[0], cnt_n = 0;
            while (cur >= 1 && cur <= N && cnt_n < N && rpos[cur] == 0) {
                trial[++cnt_n] = cur; rpos[cur] = cnt_n; cur = nxt[cur];
            }
            if (cnt_n != N) continue;

            // Project onto DAG if any DAG edge violated (preserving child arcs!)
            if (has_dag) {
                bool dag_bad = false;
                for (const auto& e : data.edges) if (!(rpos[e.first] < rpos[e.second])) { dag_bad = true; break; }
                if (dag_bad) {
                    Vi id = base_in, av, rem(N + 2, 0);
                    av.reserve(N);
                    for (int i = 1; i <= N; ++i) { if (id[i] == 0) av.push_back(i); ++rem[clamp(Rb[i], 1, N)]; }
                    Vi proj(N + 2, 0);
                    int prev = 0;
                    for (int k = 1; k <= N; ++k) {
                        int dc = dcrit(k, rem);
                        bool ha = false, hr = false;
                        for (int u : av) if (Rb[u] <= dc) { ha = true; if (L[u] <= k) { hr = true; break; } }
                        int bi = -1; double bk = 1e100;
                        for (int idx = 0; idx < int(av.size()); ++idx) {
                            int u = av[idx];
                            if ((ha && Rb[u] > dc) || (hr && L[u] > k)) continue;
                            double ep = (L[u] > k) ? double(L[u] - k) * 1e6 : 0.0;
                            double ab = (prev > 0 && nxt[prev] == u) ? -1e4 : 0.0;
                            double key = ep + ab + double(rpos[u]);
                            if (key < bk) { bk = key; bi = idx; }
                        }
                        if (bi < 0) bi = 0;
                        int ch = av[bi]; av[bi] = av.back(); av.pop_back();
                        proj[k] = ch; --rem[clamp(Rb[ch], 1, N)]; prev = ch;
                        for (int v : adj[ch]) if (--id[v] == 0) av.push_back(v);
                    }
                    trial = std::move(proj);
                }
            }

            EvalMetrics tm = eval_ex(trial);
            int vi = iv_viol(trial);
            if (vi > 0 || tm.cost > data.B) {
                if (vi <= max(10, N / 8) && tm.cost <= data.B + data.B / 6) {
                    if (!repair_feas(trial, tm, r, 0.015)) continue;
                } else continue;
            }
            if (verify_valid(trial) && tm.F > best_m.F + 1e-12) {
                best_m = tm; best_pi = std::move(trial); found = true;
            }
        }
        if (found) { child = std::move(best_pi); cm = best_m; }
        return found;
    }

    static int edge_dist(const Vi& A, const Vi& B, int N) {
        Vi nA(N + 1, 0);
        for (int k = 1; k < N; ++k) nA[A[k]] = A[k + 1];
        int same = 0;
        for (int k = 1; k < N; ++k) if (nA[B[k]] == B[k + 1]) ++same;
        return (N - 1) - same;
    }
"""


# ---------------------------------------------------------------------------
# Common Upgrade 3: Non-Adjacent Directed 4-Opt (A, X, M, Y, B -> A, Y, M, X, B)
# ---------------------------------------------------------------------------
FOUR_OPT_METHODS = """
    // ==================== Exact O(1) Non-Adjacent Directed 4-Opt (A,X,M,Y,B -> A,Y,M,X,B) ====================

    inline i64 fopt_dC(const StateAux& aux, int a1, int b1, int a2, int b2) const noexcept {
        i64 OX = aux.pO[b1] - aux.pO[a1 - 1], PX = aux.pP[b1] - aux.pP[a1 - 1];
        i64 OM = aux.pO[a2 - 1] - aux.pO[b1], PM = aux.pP[a2 - 1] - aux.pP[b1];
        i64 OY = aux.pO[b2] - aux.pO[a2 - 1], PY = aux.pP[b2] - aux.pP[a2 - 1];
        return (OY - OX) * PM + OM * (PX - PY) + (OY * PX - OX * PY);
    }
    inline void fopt_dGE(const Vi& pi, int a1, int b1, int a2, int b2, i64& dG, i64& dE) const noexcept {
        const u32* sr = SR.data();
        u32 x1 = sr[pi[a1 - 1] * st + pi[a2]], x2 = sr[pi[b2] * st + pi[b1 + 1]];
        u32 x3 = sr[pi[a2 - 1] * st + pi[a1]], x4 = sr[pi[b1] * st + pi[b2 + 1]];
        u32 y1 = sr[pi[a1 - 1] * st + pi[a1]], y2 = sr[pi[b1] * st + pi[b1 + 1]];
        u32 y3 = sr[pi[a2 - 1] * st + pi[a2]], y4 = sr[pi[b2] * st + pi[b2 + 1]];
        dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U))
           - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
        dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U))
           - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
    }
    inline bool feas_4opt(const Vi& pi, int a1, int b1, int a2, int b2) const noexcept {
        const int L1 = b1 - a1 + 1, L2 = b2 - a2 + 1;
        const int dY = a1 - a2, dM = L2 - L1, dX = b2 - b1;
        const int *Lp = L.data(), *Rp = Rb.data();
        for (int t = a2; t <= b2; ++t) if (t + dY < Lp[pi[t]]) return false;
        for (int t = a1; t <= b1; ++t) if (t + dX > Rp[pi[t]]) return false;
        if (dM > 0) { for (int t = b1 + 1; t < a2; ++t) if (t + dM > Rp[pi[t]]) return false; }
        else if (dM < 0) { for (int t = b1 + 1; t < a2; ++t) if (t + dM < Lp[pi[t]]) return false; }
        if (has_dag) {
            Bs dbX;
            for (int t = a1; t <= b1; ++t) dbX |= desc[pi[t]];
            for (int t = b1 + 1; t <= b2; ++t) if (dbX.test(pi[t])) return false;
            Bs abY;
            for (int t = a2; t <= b2; ++t) abY |= anc[pi[t]];
            for (int t = b1 + 1; t < a2; ++t) if (abY.test(pi[t])) return false;
        }
        return true;
    }
    inline void apply_4opt(StateAux& aux, Vi& pi, int a1, int b1, int a2, int b2) const noexcept {
        int buf[512];
        int p = 0;
        for (int t = a2; t <= b2; ++t) buf[p++] = pi[t];
        for (int t = b1 + 1; t < a2; ++t) buf[p++] = pi[t];
        for (int t = a1; t <= b1; ++t) buf[p++] = pi[t];
        for (int i = 0; i < p; ++i) pi[a1 + i] = buf[i];
        aux.rebuild(a1, b2, pi, O_, Pi_);
    }
"""


# =========================================================================
# Build Architecture X — Memetic ATSP-EAX + Generalized Internal IPT
# =========================================================================
def build_arch_x():
    s = make_dynamic_tl_base(SRC_SOLVER)
    s = add_c1_0ms_beam(s)
    # Add capped-time polish_cap + IPT + EAX to Ctx
    s = must_replace(
        s,
        "    void polish(Vi& bpi, EvalMetrics& bm) const {",
        "    void polish(Vi& bpi, EvalMetrics& bm, double max_sec = 1e9) const {\n        const double p_dl = min(TL, elap() + max_sec);",
        "x_pol_cap",
    )
    # Use p_dl inside polish
    pol_idx = s.index("void polish(Vi& bpi, EvalMetrics& bm, double max_sec = 1e9)")
    wdp_idx = s.index("void wdp(Vi& bpi, EvalMetrics& bm, int req_K, double max_sec)")
    pol_body = s[pol_idx:wdp_idx].replace("elap() >= TL", "elap() >= p_dl").replace("elap() < TL", "elap() < p_dl")
    s = s[:pol_idx] + pol_body + s[wdp_idx:]

    s = must_replace(
        s,
        "        return false;\n    }\n};",
        "        return false;\n    }\n" + IPT_EAX_METHODS + "};",
        "x_add_ipt_eax",
    )

    # Replace Phase 2 in solve_impl with Memetic Population (P=8 @ 4.65s, P=12 @ 15s) + EAX + IPT!
    old_p2 = """            // Phase 2: Direct Single Uninterrupted Deep SA to 4.24s (No Short Tournament)
            if (ctx.elap() < 4.19) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
            }
            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 14, 0.15);
            ctx.polish(bpi, bm);
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);

            // Natural-Remainder Tail Reheat (only if > 0.12s CPU remains)
            if (TL - ctx.elap() > 0.12) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.06, true, 0.16, 0.003);
                ctx.polish(bpi, bm);
                double re = TL - ctx.elap();
                if (re > 0.03) ctx.wdp(bpi, bm, 14, min(0.10, re));
            }"""

    new_p2 = """            // Arch X: Memetic Population (P=8 @ 4.65s, P=12 @ 15s) + Generalized Internal IPT + ATSP-EAX
            const int P_SZ = (TL > 8.0) ? 12 : 8;
            const double init_sa_each = (TL > 8.0) ? 0.65 : 0.30;
            const double end_evol = TL - ((TL > 8.0) ? 0.55 : 0.35);

            struct Ind { Vi pi; EvalMetrics m; };
            std::vector<Ind> pop;
            pop.reserve(P_SZ);

            // Collect diverse initial seeds from beam_pool + build_c
            std::vector<Vi> seeds;
            seeds.push_back(bpi);
            for (int m = 0; m < 24 && int(seeds.size()) < P_SZ * 2; ++m) {
                Vi c = ctx.build_c(m, r);
                EvalMetrics em = ctx.eval_ex(c);
                if (ctx.iv_viol(c) == 0 && em.cost <= data.B && ctx.verify_valid(c)) seeds.push_back(std::move(c));
                else if (ctx.repair_feas(c, em, r, 0.015) && ctx.verify_valid(c)) seeds.push_back(std::move(c));
            }

            const double ts_grid[12] = {0.26, 0.42, 0.34, 0.48, 0.30, 0.45, 0.38, 0.50, 0.28, 0.40, 0.36, 0.46};
            for (int pi_i = 0; pi_i < P_SZ && ctx.elap() < end_evol - 0.30; ++pi_i) {
                Vi cpi = seeds[std::size_t(pi_i) % seeds.size()];
                EvalMetrics cm = ctx.eval_ex(cpi), lbm = cm;
                Vi lbpi = cpi;
                Rng ri(0x202614AA0000ULL + u64(pi_i) * 999983ULL);
                double seg_end = min(end_evol - 0.20, ctx.elap() + init_sa_each);
                ctx.run_sa(cpi, cm, lbpi, lbm, lbpi, lbm, ri, seg_end, true, ts_grid[pi_i % 12], 0.005);
                ctx.polish(lbpi, lbm, 0.025);
                if (lbm.cost <= data.B && ctx.verify_valid(lbpi)) {
                    pop.push_back({lbpi, lbm});
                    if (lbm.F > bm.F) { bm = lbm; bpi = lbpi; lvp = bpi; }
                }
            }

            int ipt_wins = 0, eax_wins = 0, gen = 0;
            auto insert_pop = [&](Vi&& ch, EvalMetrics chm) {
                if (chm.cost > data.B || !ctx.verify_valid(ch)) return;
                if (chm.F > bm.F + 1e-13) { bm = chm; bpi = ch; lvp = bpi; }
                if (int(pop.size()) < P_SZ) { pop.push_back({std::move(ch), chm}); return; }
                // Avoid exact duplicates; replace closest worse member for edge-diversity, else worst
                int best_idx = 0;
                for (int i = 1; i < int(pop.size()); ++i) if (pop[i].m.F > pop[best_idx].m.F) best_idx = i;
                int rep = -1, min_d = 1e9, worst_i = -1;
                double worst_F = 1e100;
                for (int i = 0; i < int(pop.size()); ++i) {
                    int d = Ctx::edge_dist(pop[i].pi, ch, data.N);
                    if (d == 0) return; // duplicate
                    if (i != best_idx && pop[i].m.F < chm.F && d < min_d) { min_d = d; rep = i; }
                    if (i != best_idx && pop[i].m.F < worst_F) { worst_F = pop[i].m.F; worst_i = i; }
                }
                if (rep < 0 && worst_i >= 0 && chm.F > worst_F) rep = worst_i;
                if (rep >= 0) pop[rep] = {std::move(ch), chm};
            };

            while (pop.size() >= 2U && ctx.elap() < end_evol) {
                ++gen;
                // Pick parents: one strong (top half), one random distinct
                int np = int(pop.size());
                int pa = int(r.u(u32(np))), pb = int(r.u(u32(np - 1)));
                if (pb >= pa) ++pb;
                if (gen % 2 == 0) {
                    // Tournament bias for pa
                    int c2 = int(r.u(u32(np)));
                    if (pop[c2].m.F > pop[pa].m.F && c2 != pb) pa = c2;
                }
                double parent_max = max(pop[pa].m.F, pop[pb].m.F);

                // (a) Generalized Internal IPT
                Vi ch_ipt; EvalMetrics cm_ipt;
                if (ctx.cross_ipt(pop[pa].pi, pop[pb].pi, ch_ipt, cm_ipt, r)) {
                    ctx.polish(ch_ipt, cm_ipt, 0.012);
                    if (cm_ipt.F > parent_max + 1e-12) ++ipt_wins;
                    insert_pop(std::move(ch_ipt), cm_ipt);
                }
                if (ctx.elap() >= end_evol) break;

                // (b) Directed ATSP-EAX
                Vi ch_eax; EvalMetrics cm_eax;
                if (ctx.cross_eax(pop[pa].pi, pop[pb].pi, ch_eax, cm_eax, r, 3)) {
                    ctx.polish(ch_eax, cm_eax, 0.015);
                    if (cm_eax.F > parent_max + 1e-12) ++eax_wins;
                    insert_pop(std::move(ch_eax), cm_eax);
                }

                // Every 12 generations: brief 40ms SA re-intensification on a random member to inject fresh edges
                if (gen % 12 == 0 && ctx.elap() < end_evol - 0.08) {
                    int idx = int(r.u(u32(pop.size())));
                    Vi cpi = pop[idx].pi; EvalMetrics cm = pop[idx].m, lbm = cm; Vi lbpi = cpi;
                    ctx.run_sa(cpi, cm, lbpi, lbm, lbpi, lbm, r, min(end_evol, ctx.elap() + 0.045), true, 0.14, 0.004);
                    ctx.polish(lbpi, lbm, 0.010);
                    insert_pop(std::move(lbpi), lbm);
                }
            }
            std::fprintf(stderr, "[ARCH_X] TL=%.2f P=%d gen=%d ipt_wins=%d eax_wins=%d\\n", TL, int(pop.size()), gen, ipt_wins, eax_wins);

            ctx.polish(bpi, bm, 0.12);
            ctx.wdp(bpi, bm, 14, min(0.18, max(0.02, TL - ctx.elap() - 0.08)));
            ctx.polish(bpi, bm, 0.08);
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm, 0.04);"""

    s = must_replace(s, old_p2, new_p2, "x_phase2")
    (OUT_DIR / "v14_arch_x.cpp").write_text(s + MAIN_FOOTER, encoding="utf-8")
    print("Wrote v14_arch_x.cpp")


# =========================================================================
# Build Architecture Y (GLS + Non-Adj 4-Opt) and Y2 (v12 SA + Non-Adj 4-Opt)
# =========================================================================
def add_4opt_to_ctx_and_polish(s: str) -> str:
    # Add 4-opt primitives right after feas_swp
    old_fswp = """    inline bool feas_swp(const Vi& pi, int a, int b) const noexcept {
        if (!has_dag) return true;
        int u = pi[a], v = pi[b];
        const auto& du = desc[u];
        if (du.test(v)) return false;
        const auto& av = anc[v];
        for (int t = a + 1; t < b; ++t) { int w = pi[t]; if (du.test(w) || av.test(w)) return false; }
        return true;
    }"""
    s = must_replace(s, old_fswp, old_fswp + "\n" + FOUR_OPT_METHODS, "y_4opt_prims")

    # Add t_4opt to polish()
    old_pol_swp = """            if (dC < 0) touch(a, b); else { touch(a, a); touch(b, b); }
            return true;
        };"""
    new_pol_swp = old_pol_swp + """
        auto t_4opt = [&](int a1, int b1, int a2, int b2) noexcept -> bool {
            if (!(1 <= a1 && a1 < b1 && b1 + 1 < a2 && a2 < b2 && b2 <= N)) return false;
            i64 dC = fopt_dC(aux, a1, b1, a2, b2);
            if (cur.cost + dC > B) return false;
            i64 dG = 0, dE = 0; fopt_dGE(pi, a1, b1, a2, b2, dG, dE);
            double nF = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
            if (nF <= cur.F + 1e-13 || !feas_4opt(pi, a1, b1, a2, b2)) return false;
            apply_4opt(aux, pi, a1, b1, a2, b2);
            cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nF;
            imp = true; touch(a1, b2);
            return true;
        };"""
    s = must_replace(s, old_pol_swp, new_pol_swp, "y_pol_t4opt")

    # Add Non-Adj Directed 4-Opt pass inside polish loop (Smith-matched + candidate-guided chains L1,L2 in [2..16])
    old_pol_end = """            for (int a = 1; a < N; ++a) {
                if (!act[pi[a]]) continue;
                if ((++chk & 63ULL) == 0ULL && elap() >= TL) break;
                for (int b = a + 2, bmax = min({N, a + 40, Rb[pi[a]]}); b <= bmax; ++b) if (t_swp(a, b)) break;
            }"""
    new_pol_end = old_pol_end + """
            if (N >= 6 && elap() < TL) {
                // Non-Adjacent Directed 4-Opt Polish: extract chains separated by weak edges, try Smith-matched & cand-guided swaps
                double iqg4 = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);
                int nw4 = 0; double tw4 = refresh_weak(pi, iqg4, nullptr, nw4);
                struct Ch4 { int a, b; double rat; };
                Ch4 chs[256]; int nch = 0;
                for (int p = 1; p <= N && nch < 256; ) {
                    int r_ = p;
                    while (r_ < N && (r_ - p + 1) < 16 && ew(pi[r_], pi[r_ + 1], iqg4) > tw4) ++r_;
                    if (r_ - p + 1 >= 2) {
                        i64 oc = aux.pO[r_] - aux.pO[p - 1], pc_ = max<i64>(1, aux.pP[r_] - aux.pP[p - 1]);
                        chs[nch++] = {p, r_, double(oc) / double(pc_)};
                    }
                    p = r_ + 1;
                }
                for (int i = 0; i < nch && elap() < TL; ++i) {
                    int a1 = chs[i].a, b1 = chs[i].b;
                    if (!act[pi[a1]] && !act[pi[b1]]) continue;
                    if ((++chk & 31ULL) == 0ULL && elap() >= TL) break;
                    bool mv = false;
                    // Candidate-guided 4-opt: a2 = pos[v] for v in cand_out[pi[a1-1]]
                    if (a1 > 1) {
                        for (int v : cand_out[pi[a1 - 1]]) {
                            int a2 = aux.pos[v];
                            if (a2 <= b1 + 1 || a2 >= N) continue;
                            for (int L2 : {2, 3, 4, 6}) {
                                int b2 = a2 + L2 - 1;
                                if (b2 <= N && t_4opt(a1, b1, a2, b2)) { mv = true; break; }
                            }
                            if (mv) break;
                        }
                    }
                    if (mv) continue;
                    // Smith-matched non-adjacent chain swap
                    for (int j = i + 1; j < nch; ++j) {
                        int a2 = chs[j].a, b2 = chs[j].b;
                        if (a2 <= b1 + 1) continue;
                        double r1 = chs[i].rat, r2 = chs[j].rat;
                        if (r1 <= r2 * 2.2 && r2 <= r1 * 2.2) {
                            if (t_4opt(a1, b1, a2, b2)) break;
                        }
                    }
                }
            }"""
    s = must_replace(s, old_pol_end, new_pol_end, "y_pol_4opt_loop")
    return s


def build_arch_y_and_y2():
    # --- Y2: v12 SA + Non-Adjacent Directed 4-Opt ---
    s2 = make_dynamic_tl_base(SRC_SOLVER)
    s2 = add_4opt_to_ctx_and_polish(s2)

    # Add oid == 8 (Non-Adj 4-Opt) into run_sa
    old_bandit = """        static constexpr int NOPS = 8;
        const double fl[NOPS] = {0.03, 0.18, 0.15, 0.05, 0.04, 0.07, 0.07, 0.04};
        const double mx[NOPS] = {0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12};
        double ow[NOPS] = {0.07, 0.26, 0.20, 0.10, 0.06, 0.13, 0.11, 0.07};"""
    new_bandit = """        static constexpr int NOPS = 9;
        const double fl[NOPS] = {0.03, 0.17, 0.14, 0.05, 0.04, 0.06, 0.06, 0.04, 0.03};
        const double mx[NOPS] = {0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12, 0.20};
        double ow[NOPS] = {0.06, 0.24, 0.18, 0.09, 0.06, 0.11, 0.10, 0.06, 0.10};"""
    s2 = must_replace(s2, old_bandit, new_bandit, "y2_bandit")

    s2 = must_replace(
        s2,
        "            int mt = 0, mi = 0, mj = 0, mk = 0;\n            u32 rop = r.u(1024); int oid = 0;",
        "            int mt = 0, mi = 0, mj = 0, mk = 0, ml = 0;\n            u32 rop = r.u(1024); int oid = 0;",
        "y2_ml_var",
    )

    old_swp_eval = """            } else if (N >= 3) {
                int u = mov[r.u(u32(nm))], a = aux.pos[u], lo = L[u], hi = Rb[u];
                if (lo < hi) {
                    if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                    int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                    set_swp(a, b);
                }
            }

            if (mt == 0) continue;

            // Evaluate-First O(1): cost_cap -> linear log bound -> exact Metropolis -> lazy feasibility
            i64 dC = (mt == 1) ? rot_dC(aux, mi, mj, mk) : swp_dC(aux, pi, mi, mj);
            i64 nc = cur.cost + dC;
            if (nc > ccap) continue;
            i64 dG = 0, dE = 0;
            if (mt == 1) rot_dGE(pi, mi, mj, mk, dG, dE);
            else swp_dGE(pi, mi, mj, dG, dE);

            double dG_d = double(dG) * 1e-3, np = cpen(nc);
            if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) continue;

            i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
            double nr = calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
            if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;

            bool ok = (mt == 1) ? feas_rot(pi, mi, mj, mk) : feas_swp(pi, mi, mj);
            if (!ok) continue;

            if (mt == 1) aux.apply_rot(pi, mi, mj, mk, O_, Pi_);
            else aux.apply_swp(pi, mi, mj, O_, Pi_);"""

    new_swp_eval = """            } else if (oid == 7 && N >= 3) {
                int u = mov[r.u(u32(nm))], a = aux.pos[u], lo = L[u], hi = Rb[u];
                if (lo < hi) {
                    if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                    int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                    set_swp(a, b);
                }
            } else if (oid == 8 && N >= 6) {
                // Non-Adjacent Directed 4-Opt: Smith-Matched Double-Bridge + Candidate-Guided
                int a1 = 1, L1 = 2;
                if (r.u(2) == 0) {
                    find_chain(pi, r.rng(1, N), tw, iqg, min(16, N / 3), a1, L1);
                    if (L1 < 2) L1 = r.rng(2, min(8, N / 3));
                } else {
                    L1 = r.rng(2, min(16, N / 3));
                    a1 = r.rng(1, max(1, N - L1 - 2));
                }
                int b1 = min(N - 3, a1 + L1 - 1);
                if (b1 > a1 && b1 + 2 < N) {
                    int a2 = -1, b2 = -1;
                    if (r.u(2) == 0 && a1 > 1 && !cand_out[pi[a1 - 1]].empty()) {
                        int v = r.pick_cand(cand_out[pi[a1 - 1]]);
                        int pa = aux.pos[v];
                        if (pa > b1 + 1 && pa < N) {
                            a2 = pa;
                            int L2 = r.rng(2, min(16, N - a2 + 1));
                            b2 = a2 + L2 - 1;
                        }
                    }
                    if (a2 < 0) {
                        // Smith-matched target window around X's composite Smith ratio
                        i64 ox = aux.pO[b1] - aux.pO[a1 - 1], px = max<i64>(1, aux.pP[b1] - aux.pP[a1 - 1]);
                        double cr = double(ox) / double(px);
                        int tgt = clamp(int(std::lower_bound(sr_s.begin() + 1, sr_s.begin() + N + 1, cr) - sr_s.begin()), 1, N);
                        int sp = clamp(tgt + r.rng(-48, 48), 1, N);
                        int c2 = 1, L2 = 2;
                        find_chain(pi, sp, tw, iqg, min(16, N / 3), c2, L2);
                        if (L2 < 2) L2 = r.rng(2, min(10, N / 3));
                        int d2 = min(N, c2 + L2 - 1);
                        if (d2 > c2) {
                            if (c2 > b1 + 1) { a2 = c2; b2 = d2; }
                            else if (a1 > d2 + 1) { a2 = a1; b2 = b1; a1 = c2; b1 = d2; }
                        }
                    }
                    if (a1 >= 1 && a1 < b1 && b1 + 1 < a2 && a2 < b2 && b2 <= N) {
                        mt = 4; mi = a1; mj = b1; mk = a2; ml = b2;
                    }
                }
            }

            if (mt == 0) continue;

            // Evaluate-First O(1): cost_cap -> linear log bound -> exact Metropolis -> lazy feasibility
            i64 dC = (mt == 1) ? rot_dC(aux, mi, mj, mk) : ((mt == 2) ? swp_dC(aux, pi, mi, mj) : fopt_dC(aux, mi, mj, mk, ml));
            i64 nc = cur.cost + dC;
            if (nc > ccap) continue;
            i64 dG = 0, dE = 0;
            if (mt == 1) rot_dGE(pi, mi, mj, mk, dG, dE);
            else if (mt == 2) swp_dGE(pi, mi, mj, dG, dE);
            else fopt_dGE(pi, mi, mj, mk, ml, dG, dE);

            double dG_d = double(dG) * 1e-3, np = cpen(nc);
            if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) continue;

            i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
            double nr = calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
            if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;

            bool ok = (mt == 1) ? feas_rot(pi, mi, mj, mk) : ((mt == 2) ? feas_swp(pi, mi, mj) : feas_4opt(pi, mi, mj, mk, ml));
            if (!ok) continue;

            if (mt == 1) aux.apply_rot(pi, mi, mj, mk, O_, Pi_);
            else if (mt == 2) aux.apply_swp(pi, mi, mj, O_, Pi_);
            else apply_4opt(aux, pi, mi, mj, mk, ml);"""
    s2 = must_replace(s2, old_swp_eval, new_swp_eval, "y2_sa_4opt")

    # Adjust SA end time in solve_impl to scale with TL (TL - 0.41)
    s2 = must_replace(
        s2,
        "if (ctx.elap() < 4.19) {\n                Vi cpi = bpi; EvalMetrics cm = bm;\n                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);",
        "if (ctx.elap() < TL - 0.46) {\n                Vi cpi = bpi; EvalMetrics cm = bm;\n                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.41, true, 0.42, 0.0045);",
        "y2_tl_scale",
    )
    (OUT_DIR / "v14_arch_y2.cpp").write_text(s2 + MAIN_FOOTER, encoding="utf-8")
    print("Wrote v14_arch_y2.cpp")

    # --- Y: Guided Local Search (GLS) + Non-Adjacent Directed 4-Opt + 0-ms C1_dual Beam ---
    sy = make_dynamic_tl_base(SRC_SOLVER)
    sy = add_c1_0ms_beam(sy)
    sy = add_4opt_to_ctx_and_polish(sy)

    GLS_METHOD = """
    // ==================== Guided Local Search (GLS) + Non-Adj Directed 4-Opt ====================

    void run_gls(Vi& bpi, EvalMetrics& bm, Rng& r, double end_s) const {
        if (N <= 2 || mov.empty() || elap() >= end_s) return;
        polish(bpi, bm);
        Vi pi = bpi;
        EvalMetrics cur = eval_ex(pi);
        if (cur.cost > data.B) return;
        StateAux aux; aux.init(pi, O_, Pi_, N);

        double dmed = 0.0;
        calib_T(pi, aux, cur, data.B, r, 0.42, 0.0045, dmed);
        const double alpha_gls = max(1e-5, 0.18 * dmed);
        const i64 B = data.B;

        std::vector<uint16_t> pen(std::size_t(st) * std::size_t(st), 0);
        i64 pen_sum = 0;
        auto calc_aug = [&](i64 c, i64 g, i64 e, i64 ps) noexcept {
            return calc_F(c, g, e) - alpha_gls * double(ps);
        };

        auto rot_dPen = [&](int i, int j, int k) noexcept -> i64 {
            return i64(pen[pi[i] * st + pi[j + 1]]) + i64(pen[pi[k] * st + pi[i + 1]]) + i64(pen[pi[j] * st + pi[k + 1]])
                 - i64(pen[pi[i] * st + pi[i + 1]]) - i64(pen[pi[j] * st + pi[j + 1]]) - i64(pen[pi[k] * st + pi[k + 1]]);
        };
        auto swp_dPen = [&](int a, int b) noexcept -> i64 {
            int u = pi[a], v = pi[b];
            return i64(pen[pi[a - 1] * st + v]) + i64(pen[v * st + pi[a + 1]]) + i64(pen[pi[b - 1] * st + u]) + i64(pen[u * st + pi[b + 1]])
                 - i64(pen[pi[a - 1] * st + u]) - i64(pen[u * st + pi[a + 1]]) - i64(pen[pi[b - 1] * st + v]) - i64(pen[v * st + pi[b + 1]]);
        };
        auto fopt_dPen = [&](int a1, int b1, int a2, int b2) noexcept -> i64 {
            return i64(pen[pi[a1 - 1] * st + pi[a2]]) + i64(pen[pi[b2] * st + pi[b1 + 1]])
                 + i64(pen[pi[a2 - 1] * st + pi[a1]]) + i64(pen[pi[b1] * st + pi[b2 + 1]])
                 - i64(pen[pi[a1 - 1] * st + pi[a1]]) - i64(pen[pi[b1] * st + pi[b1 + 1]])
                 - i64(pen[pi[a2 - 1] * st + pi[a2]]) - i64(pen[pi[b2] * st + pi[b2 + 1]]);
        };

        std::array<uint8_t, 512> dlb, act;
        dlb.fill(1);
        auto touch_all = [&](int lo, int hi) noexcept {
            for (int k = max(1, lo - 1), e = min(N, hi + 1); k <= e; ++k) { int w = pi[k]; dlb[w] = 0; act[w] = 1; }
        };

        int gls_it = 0, b_imps = 0, moves_aug = 0;
        double cur_aug = calc_aug(cur.cost, cur.G_int, cur.E_int, pen_sum);

        auto try_rot_a = [&](int i, int j, int k) noexcept -> bool {
            if (!(0 <= i && i < j && j < k && k <= N)) return false;
            i64 dC = rot_dC(aux, i, j, k);
            if (cur.cost + dC > B) return false;
            i64 dG = 0, dE = 0; rot_dGE(pi, i, j, k, dG, dE);
            i64 dP = rot_dPen(i, j, k);
            double nA = calc_aug(cur.cost + dC, cur.G_int + dG, cur.E_int + dE, pen_sum + dP);
            if (nA <= cur_aug + 1e-13 || !feas_rot(pi, i, j, k)) return false;
            aux.apply_rot(pi, i, j, k, O_, Pi_);
            cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = calc_F(cur.cost, cur.G_int, cur.E_int);
            pen_sum += dP; cur_aug = nA; ++moves_aug;
            touch_all(i + 1, k);
            if (cur.F > bm.F + 1e-13) {
                EvalMetrics ex = eval_ex(pi);
                if (ex.cost <= B && ex.F > bm.F && verify_valid(pi)) { bm = ex; bpi = pi; ++b_imps; }
            }
            return true;
        };
        auto try_ins_a = [&](int a, int b) noexcept -> bool {
            if (a == b || b < 1 || b > N) return false;
            return (a < b) ? try_rot_a(a - 1, a, b) : try_rot_a(b - 1, a - 1, a);
        };
        auto try_swp_a = [&](int x, int y) noexcept -> bool {
            int a = min(x, y), b = max(x, y);
            if (a == b || a < 1 || b > N) return false;
            if (b == a + 1) return try_rot_a(a - 1, a, b);
            if (a < L[pi[b]] || a > Rb[pi[b]] || b < L[pi[a]] || b > Rb[pi[a]]) return false;
            i64 dC = swp_dC(aux, pi, a, b);
            if (cur.cost + dC > B) return false;
            i64 dG = 0, dE = 0; swp_dGE(pi, a, b, dG, dE);
            i64 dP = swp_dPen(a, b);
            double nA = calc_aug(cur.cost + dC, cur.G_int + dG, cur.E_int + dE, pen_sum + dP);
            if (nA <= cur_aug + 1e-13 || !feas_swp(pi, a, b)) return false;
            aux.apply_swp(pi, a, b, O_, Pi_);
            cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = calc_F(cur.cost, cur.G_int, cur.E_int);
            pen_sum += dP; cur_aug = nA; ++moves_aug;
            touch_all(a, b);
            if (cur.F > bm.F + 1e-13) {
                EvalMetrics ex = eval_ex(pi);
                if (ex.cost <= B && ex.F > bm.F && verify_valid(pi)) { bm = ex; bpi = pi; ++b_imps; }
            }
            return true;
        };
        auto try_4opt_a = [&](int a1, int b1, int a2, int b2) noexcept -> bool {
            if (!(1 <= a1 && a1 < b1 && b1 + 1 < a2 && a2 < b2 && b2 <= N)) return false;
            i64 dC = fopt_dC(aux, a1, b1, a2, b2);
            if (cur.cost + dC > B) return false;
            i64 dG = 0, dE = 0; fopt_dGE(pi, a1, b1, a2, b2, dG, dE);
            i64 dP = fopt_dPen(a1, b1, a2, b2);
            double nA = calc_aug(cur.cost + dC, cur.G_int + dG, cur.E_int + dE, pen_sum + dP);
            if (nA <= cur_aug + 1e-13 || !feas_4opt(pi, a1, b1, a2, b2)) return false;
            apply_4opt(aux, pi, a1, b1, a2, b2);
            cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = calc_F(cur.cost, cur.G_int, cur.E_int);
            pen_sum += dP; cur_aug = nA; ++moves_aug;
            touch_all(a1, b2);
            if (cur.F > bm.F + 1e-13) {
                EvalMetrics ex = eval_ex(pi);
                if (ex.cost <= B && ex.F > bm.F && verify_valid(pi)) { bm = ex; bpi = pi; ++b_imps; }
            }
            return true;
        };

        while (elap() < end_s) {
            ++gls_it;
            // 1. Penalize top-4 highest-utility edges in current tour: u(e) = (smith_inv(e) - ew(e)) / (1 + pen[e])
            double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);
            std::vector<std::pair<double, int>> util;
            util.reserve(N - 1);
            for (int k = 1; k < N; ++k) {
                int u = pi[k], v = pi[k + 1];
                double sinv = double(max<i64>(0, O_[u] * Pi_[v] - O_[v] * Pi_[u])) * inv_B;
                double bad = sinv - ew(u, v, iqg) + 0.004; // shift positive so bad edges always > 0
                double ut = bad / double(1 + pen[u * st + v]);
                util.push_back({ut, k});
            }
            int kpen = min(4, int(util.size()));
            std::partial_sort(util.begin(), util.begin() + kpen, util.end(),
                              [](const auto& a, const auto& b) { return a.first > b.first; });
            for (int i = 0; i < kpen; ++i) {
                int k = util[i].second, u = pi[k], v = pi[k + 1];
                if (pen[u * st + v] < 60000) { ++pen[u * st + v]; ++pen_sum; }
                dlb[u] = 0; dlb[v] = 0;
            }
            cur_aug = calc_aug(cur.cost, cur.G_int, cur.E_int, pen_sum);

            // 2. Fast DLB local search on F_aug around penalized edges (Adj + Ins + Dir3Opt + Swap + Non-Adj 4-Opt)
            int ls_pass = 0;
            bool any_m = true;
            while (any_m && ls_pass < 4 && elap() < end_s) {
                any_m = false; ++ls_pass;
                for (int i = 1; i <= N; ++i) act[i] = uint8_t(dlb[i] == 0);
                dlb.fill(1);
                for (int k = 1; k < N; ++k) if ((act[pi[k]] || act[pi[k + 1]]) && try_rot_a(k - 1, k, k + 1)) any_m = true;
                for (int u = 1; u <= N && elap() < end_s; ++u) {
                    if (!act[u] || L[u] == Rb[u]) continue;
                    int a = aux.pos[u];
                    for (int v : cand_out[u]) {
                        int p = aux.pos[v];
                        if (a == p - 1) continue;
                        int b = (a < p) ? (p - 1) : p;
                        if (try_ins_a(a, b)) { any_m = true; break; }
                        int tp = p - 1;
                        if (tp >= 1 && a != tp && a != p && try_swp_a(a, tp)) { any_m = true; break; }
                    }
                    a = aux.pos[u];
                    for (int v : cand_in[u]) {
                        int p = aux.pos[v];
                        if (a == p + 1) continue;
                        int b = (a < p) ? p : (p + 1);
                        if (try_ins_a(a, b)) { any_m = true; break; }
                    }
                }
                // Directed 3-Opt on active nodes
                for (int i = 1; i <= N - 2 && elap() < end_s; ++i) {
                    if (!act[pi[i]] && !act[pi[i + 1]]) continue;
                    int u1 = pi[i], u2 = pi[i + 1]; bool mv = false;
                    for (int v2 : cand_out[u1]) {
                        int j = aux.pos[v2] - 1;
                        if (j <= i || j >= N) continue;
                        for (int w1 : cand_in[u2]) { int k = aux.pos[w1]; if (k > j && try_rot_a(i, j, k)) { any_m = mv = true; break; } }
                        if (mv) break;
                        for (int w2 : cand_out[pi[j]]) { int k = aux.pos[w2] - 1; if (k > j && try_rot_a(i, j, k)) { any_m = mv = true; break; } }
                        if (mv) break;
                    }
                }
                // Non-Adj 4-Opt on active penalized zones
                for (int i = 0; i < kpen && elap() < end_s; ++i) {
                    int a1 = max(2, util[i].second), L1 = r.rng(2, min(10, N / 4));
                    int b1 = min(N - 3, a1 + L1 - 1);
                    if (b1 <= a1) continue;
                    for (int v : cand_out[pi[a1 - 1]]) {
                        int a2 = aux.pos[v];
                        if (a2 <= b1 + 1 || a2 >= N) continue;
                        for (int L2 : {2, 3, 5, 8}) {
                            int b2 = a2 + L2 - 1;
                            if (b2 <= N && try_4opt_a(a1, b1, a2, b2)) { any_m = true; break; }
                        }
                        if (any_m) break;
                    }
                }
            }

            // 3. Periodically polish current escaped tour on TRUE F to harvest new basins
            if (gls_it % 5 == 0 && elap() < end_s - 0.03) {
                Vi tpi = pi; EvalMetrics tm = eval_ex(tpi);
                polish(tpi, tm);
                if (tm.cost <= B && tm.F > bm.F + 1e-13 && verify_valid(tpi)) {
                    bm = tm; bpi = tpi; ++b_imps;
                }
            }
            // Periodic gentle penalty decay + return to best if drifted too far
            if (gls_it % 80 == 0) {
                for (auto& p : pen) p >>= 1;
                pen_sum = 0;
                for (int k = 1; k < N; ++k) pen_sum += pen[pi[k] * st + pi[k + 1]];
                if (cur.F < bm.F - 0.015) {
                    pi = bpi; cur = bm; aux.rebuild(1, N, pi, O_, Pi_);
                    pen_sum = 0;
                    for (int k = 1; k < N; ++k) pen_sum += pen[pi[k] * st + pi[k + 1]];
                }
                cur_aug = calc_aug(cur.cost, cur.G_int, cur.E_int, pen_sum);
            }
        }
        std::fprintf(stderr, "[ARCH_Y_GLS] TL=%.2f it=%d moves_aug=%d best_imps=%d\\n", TL, gls_it, moves_aug, b_imps);
    }
"""
    sy = must_replace(sy, "        return false;\n    }\n};", "        return false;\n    }\n" + GLS_METHOD + "};", "y_add_gls")
    old_p2_y = """            // Phase 2: Direct Single Uninterrupted Deep SA to 4.24s (No Short Tournament)
            if (ctx.elap() < 4.19) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
            }
            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 14, 0.15);
            ctx.polish(bpi, bm);
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);

            // Natural-Remainder Tail Reheat (only if > 0.12s CPU remains)
            if (TL - ctx.elap() > 0.12) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.06, true, 0.16, 0.003);
                ctx.polish(bpi, bm);
                double re = TL - ctx.elap();
                if (re > 0.03) ctx.wdp(bpi, bm, 14, min(0.10, re));
            }"""
    new_p2_y = """            // Arch Y: Non-Freezing GLS + Non-Adjacent Directed 4-Opt (from 0-ms C1_dual Beam)
            ctx.run_gls(bpi, bm, r, TL - 0.25);
            ctx.polish(bpi, bm);
            double re = TL - ctx.elap();
            if (re > 0.03) { ctx.wdp(bpi, bm, 14, min(0.15, re)); ctx.polish(bpi, bm); }"""
    sy = must_replace(sy, old_p2_y, new_p2_y, "y_phase2")
    (OUT_DIR / "v14_arch_y.cpp").write_text(sy + MAIN_FOOTER, encoding="utf-8")
    print("Wrote v14_arch_y.cpp")


# =========================================================================
# Build Architecture Z — Parallel Tempering (4 Replicas) + C1_dual 0-ms + Internal IPT
# =========================================================================
def build_arch_z():
    sz = make_dynamic_tl_base(SRC_SOLVER)
    sz = add_c1_0ms_beam(sz)
    # Wait until PT_METHOD is defined below before inserting IPT_EAX_METHODS + PT_METHOD

    PT_METHOD = """
    // ==================== Parallel Tempering (4 Replicas) + Metropolis Exchange + Periodic Internal IPT ====================

    void run_pt(const std::vector<Vi>& init_seeds, Vi& bpi, EvalMetrics& bm, Rng& r, double end_s) const {
        if (N <= 1 || mov.empty()) return;
        double s0 = elap(), bud = end_s - s0;
        if (bud <= 0.02 || s0 >= TL) return;

        static constexpr int NR = 4;
        static constexpr int NOPS = 8;
        const i64 B = data.B;
        const int nm = int(mov.size()), max_ch = max(2, min(N / 2, N - 1));

        // Calibrate dmed once on best seed
        StateAux aux0; aux0.init(bpi, O_, Pi_, N);
        double dmed = 0.0;
        auto tp = calib_T(bpi, aux0, bm, B, r, 0.42, 0.0045, dmed);
        double eff_dmed = tp.first / 0.42;

        // 4 temperatures spanning phase transition: [0.004, 0.015, 0.055, 0.20] * eff_dmed
        const double T_mult[NR] = {0.004, 0.015, 0.055, 0.200};
        double T_cur[NR], inv_T[NR], cut_v[NR];
        for (int ri = 0; ri < NR; ++ri) {
            T_cur[ri] = max(1e-8, T_mult[ri] * eff_dmed);
            inv_T[ri] = 1.0 / T_cur[ri];
            cut_v[ri] = -12.0 * T_cur[ri];
        }

        const bool uo = (rho_B >= 0.65 || bm.cost > (B * 88) / 100);
        const double eps0 = uo ? ((rho_B > 0.92) ? 0.040 : 0.025) : 0.0;

        struct Rep {
            Vi pi;
            StateAux aux;
            EvalMetrics cur;
            double lam_B = 4.0, eps = 0.0, mu_B = 0.0, c_pen = 0.0, c_eff = 0.0, c_qg = 1.0, iqg = 1.0, tw = 0.0;
            i64 ccap = 0;
            int wpos[512], nw = 0;
            double ow[NOPS] = {0.07, 0.26, 0.20, 0.10, 0.06, 0.13, 0.11, 0.07};
            u32 cdf[NOPS];
            u32 otr[NOPS] = {0}, oac[NOPS] = {0}, oim[NOPS] = {0}, wa = 0, wf = 0;
            double ogn[NOPS] = {0.0};
            void reb_cdf() {
                double s = 0.0; for (int i = 0; i < NOPS; ++i) s += ow[i];
                u32 a = 0;
                for (int i = 0; i < NOPS - 1; ++i) { a += u32(std::llround((ow[i] / s) * 1024.0)); cdf[i] = min<u32>(1023U, a); }
                cdf[NOPS - 1] = 1024U;
            }
        };
        const double fl[NOPS] = {0.03, 0.18, 0.15, 0.05, 0.04, 0.07, 0.07, 0.04};
        const double mx[NOPS] = {0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12};

        std::vector<Rep> reps(NR);
        for (int ri = 0; ri < NR; ++ri) {
            Rep& rp = reps[ri];
            rp.pi = (ri < int(init_seeds.size())) ? init_seeds[ri] : bpi;
            rp.cur = eval_ex(rp.pi);
            rp.aux.init(rp.pi, O_, Pi_, N);
            rp.lam_B = clamp(max(2.0, 4.0 * (dmed / 0.005)), 2.0, 40.0);
            rp.eps = (ri == 0) ? 0.0 : eps0; // Coldest replica stays strictly feasible!
            rp.ccap = B + i64(double(B) * rp.eps);
            rp.mu_B = (ri == 0 || !uo) ? 0.0 : (0.5 * T_cur[ri]);
            rp.c_pen = (rp.cur.cost <= B) ? 0.0 : (rp.lam_B * double(rp.cur.cost - B) * inv_B + rp.mu_B);
            rp.c_eff = rp.cur.F - rp.c_pen;
            rp.c_qg = max(1e-12, Q_sum + double(rp.cur.G_int) * 1e-3);
            rp.iqg = 1.0 / rp.c_qg;
            rp.tw = refresh_weak(rp.pi, rp.iqg, rp.wpos, rp.nw);
            rp.reb_cdf();
        }

        int swap_att = 0, swap_acc = 0, ipt_calls = 0, ipt_imps = 0;
        double next_ipt = s0 + 0.40;
        u64 chunk = 0;

        while (true) {
            double ns = elap();
            if (ns >= end_s || ns >= TL) break;
            double pr = clamp((ns - s0) / bud, 0.0, 1.0);
            // Gentle late-stage cooling in final 15% (scale 1.0 -> 0.45)
            double t_scale = (pr > 0.85) ? (1.0 - 0.55 * ((pr - 0.85) / 0.15)) : 1.0;
            for (int ri = 0; ri < NR; ++ri) {
                T_cur[ri] = max(1e-8, T_mult[ri] * eff_dmed * t_scale);
                inv_T[ri] = 1.0 / T_cur[ri];
                cut_v[ri] = -12.0 * T_cur[ri];
            }

            // Advance each replica by 2,048 SA iterations
            for (int ri = 0; ri < NR; ++ri) {
                Rep& rp = reps[ri];
                double T = T_cur[ri], iT = inv_T[ri], cut = cut_v[ri];
                bool use_osc = uo && (ri > 0) && (pr < 0.88);
                rp.eps = use_osc ? (eps0 * (1.0 - pr / 0.88)) : 0.0;
                rp.ccap = B + i64(double(B) * rp.eps);
                rp.mu_B = use_osc ? (0.5 * T) : 0.0;
                if (!use_osc && rp.cur.cost > B) {
                    if (!repair_cost(rp.pi, rp.aux, rp.cur, r, 0.010)) {
                        rp.pi = bpi; rp.cur = bm; rp.aux.rebuild(1, N, rp.pi, O_, Pi_);
                    }
                    rp.c_qg = max(1e-12, Q_sum + double(rp.cur.G_int) * 1e-3); rp.iqg = 1.0 / rp.c_qg;
                }
                auto cpen = [&](i64 c) noexcept { return (!use_osc || c <= B) ? 0.0 : (rp.lam_B * double(c - B) * inv_B + rp.mu_B); };
                rp.c_pen = cpen(rp.cur.cost); rp.c_eff = rp.cur.F - rp.c_pen;

                if ((chunk & 3ULL) == 0ULL) rp.tw = refresh_weak(rp.pi, rp.iqg, rp.wpos, rp.nw);

                auto set_ins = [&](int& mt, int& mi, int& mj, int& mk, int a, int b) noexcept {
                    if (a != b && b >= 1 && b <= N) { mt = 1; if (a < b) { mi = a - 1; mj = a; mk = b; } else { mi = b - 1; mj = a - 1; mk = a; } }
                };
                auto set_or = [&](int& mt, int& mi, int& mj, int& mk, int a, int Lb, int b) noexcept {
                    if (a != b && a >= 1 && b >= 1 && Lb >= 1 && a + Lb - 1 <= N && b + Lb - 1 <= N) {
                        mt = 1;
                        if (a < b) { mi = a - 1; mj = a + Lb - 1; mk = b + Lb - 1; }
                        else { mi = b - 1; mj = a - 1; mk = a + Lb - 1; }
                    }
                };
                auto set_swp = [&](int& mt, int& mi, int& mj, int& mk, int x, int y) noexcept {
                    int a = min(x, y), b = max(x, y);
                    if (a == b || a < 1 || b > N) return;
                    if (b == a + 1) { mt = 1; mi = a - 1; mj = a; mk = b; }
                    else if (a >= L[rp.pi[b]] && a <= Rb[rp.pi[b]] && b >= L[rp.pi[a]] && b <= Rb[rp.pi[a]]) { mt = 2; mi = a; mj = b; }
                };

                for (int step = 0; step < 2048; ++step) {
                    int mt = 0, mi = 0, mj = 0, mk = 0;
                    u32 rop = r.u(1024); int oid = 0;
                    while (oid < NOPS - 1 && rop >= rp.cdf[oid]) ++oid;
                    ++rp.otr[oid];

                    if (oid == 0) {
                        int k = r.rng(1, N - 1); mt = 1; mi = k - 1; mj = k; mk = k + 1;
                    } else if (oid == 1) {
                        int u = (!lock_struct && rp.nw > 0 && r.u(2) == 0) ? rp.pi[rp.wpos[r.u(u32(rp.nw))] + int(r.u(2))] : r.rng(1, N);
                        bool uf = (L[u] == Rb[u]), od = (r.u(2) == 0);
                        const auto& cl = od ? cand_out[u] : cand_in[u];
                        if (!cl.empty()) {
                            int v = r.pick_cand(cl), a = rp.aux.pos[u], p = rp.aux.pos[v]; u32 sub = r.u(100);
                            if (!uf) {
                                if (sub < 55) set_ins(mt, mi, mj, mk, a, od ? ((a < p) ? (p - 1) : p) : ((a < p) ? p : (p + 1)));
                                else if (sub < 80 && N >= 4) {
                                    int Lb = r.rng(2, min(4, N - 1)), bs = od ? (a - Lb + 1) : a, be = bs + Lb - 1;
                                    if (bs >= 1 && be <= N && (p < bs || p > be)) set_or(mt, mi, mj, mk, bs, Lb, od ? ((be < p) ? (p - Lb) : p) : ((be < p) ? (p - Lb + 1) : (p + 1)));
                                } else if (N >= 3) { int tp = od ? (p - 1) : (p + 1); if (tp >= 1 && tp <= N && a != tp && a != p) set_swp(mt, mi, mj, mk, a, tp); }
                            } else if (L[v] < Rb[v]) {
                                int tp = od ? (a + 1) : (a - 1);
                                if (tp >= 1 && tp <= N && p != tp) { if ((od ? (p > a) : (p < a)) && sub < 65) set_ins(mt, mi, mj, mk, p, tp); else if (N >= 3) set_swp(mt, mi, mj, mk, p, tp); }
                            }
                        }
                    } else if (oid == 2 && N >= 3) {
                        if (r.u(4) != 0) {
                            int i = (rp.nw > 0 && r.u(2) == 0) ? rp.wpos[r.u(u32(rp.nw))] : r.rng(1, N - 2);
                            if (i >= 1 && i <= N - 2) {
                                const auto& co = cand_out[rp.pi[i]];
                                if (!co.empty()) {
                                    int j = rp.aux.pos[r.pick_cand(co)] - 1;
                                    if (j > i && j < N) {
                                        int k = -1; u32 cs = r.u(20);
                                        if (cs < 10) { const auto& ci = cand_in[rp.pi[i + 1]]; if (!ci.empty()) k = rp.aux.pos[r.pick_cand(ci)]; }
                                        else if (cs < 19) { const auto& co2 = cand_out[rp.pi[j]]; if (!co2.empty()) k = rp.aux.pos[r.pick_cand(co2)] - 1; }
                                        else k = N;
                                        if (k > j && k <= N) { mt = 1; mi = i; mj = j; mk = k; }
                                    }
                                }
                            }
                        } else {
                            int j = (rp.nw > 0 && r.u(2) == 0) ? rp.wpos[r.u(u32(rp.nw))] : r.rng(1, N - 1);
                            const auto& co = cand_out[rp.pi[j]];
                            if (!co.empty()) {
                                int k = rp.aux.pos[r.pick_cand(co)] - 1;
                                if (k > j && k <= N) {
                                    const auto& co2 = cand_out[rp.pi[k]];
                                    if (!co2.empty()) { int i = rp.aux.pos[r.pick_cand(co2)] - 1; if (i >= 0 && i < j) { mt = 1; mi = i; mj = j; mk = k; } }
                                }
                            }
                        }
                    } else if (oid == 3) {
                        int u = mov[r.u(u32(nm))], a = rp.aux.pos[u], lo = L[u], hi = Rb[u];
                        if (step & 1) { lo = max(lo, a - 24); hi = min(hi, a + 24); }
                        if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_ins(mt, mi, mj, mk, a, b); }
                    } else if (oid == 4 && N >= 3) {
                        int Lb = r.rng(2, min(5, N - 1)), a = r.rng(1, N - Lb + 1), lo = 1, hi = N - Lb + 1;
                        for (int i = 0; i < Lb; ++i) { int w = rp.pi[a + i]; lo = max(lo, L[w] - i); hi = min(hi, Rb[w] - i); }
                        if (step & 1) { lo = max(lo, a - 32); hi = min(hi, a + 32); }
                        if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_or(mt, mi, mj, mk, a, Lb, b); }
                    } else if (oid == 5 && N >= 4) {
                        int a = 1, Lb = 1; find_chain(rp.pi, r.rng(1, N), rp.tw, rp.iqg, max_ch, a, Lb);
                        if (Lb >= 2 && Lb < N) {
                            int b = a;
                            if (r.u(2) == 0) {
                                bool ue = (r.u(2) == 0); const auto& cl = ue ? cand_out[rp.pi[a + Lb - 1]] : cand_in[rp.pi[a]];
                                if (!cl.empty()) { int p = rp.aux.pos[r.pick_cand(cl)]; if (p < a || p > a + Lb - 1) b = ue ? ((a + Lb - 1 < p) ? (p - Lb) : p) : ((a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1)); }
                            }
                            if (b == a || b < 1 || b + Lb - 1 > N) {
                                int hb = N - Lb + 1, lo, hi;
                                if (!lock_struct && r.u(2) == 0) {
                                    int rr = a + Lb - 1;
                                    double cr = double(rp.aux.pO[rr] - rp.aux.pO[a - 1]) / double(max<i64>(1, rp.aux.pP[rr] - rp.aux.pP[a - 1]));
                                    int tgt = clamp(int(std::lower_bound(sr_s.begin() + 1, sr_s.begin() + N + 1, cr) - sr_s.begin()), 1, hb);
                                    lo = max(1, tgt - 24); hi = min(hb, tgt + 24);
                                } else { lo = max(1, a - 48); hi = min(hb, a + 48); }
                                if (a >= lo && a <= hi) { if (lo < hi) { b = r.rng(lo, hi - 1); if (b >= a) ++b; } }
                                else if (lo <= hi) b = r.rng(lo, hi);
                            }
                            set_or(mt, mi, mj, mk, a, Lb, b);
                        }
                    } else if (oid == 6 && N >= 3) {
                        if (r.u(100) < 60 || N < 5) {
                            int ms = min(8, N), L1 = r.rng(1, min(4, ms - 1)), mn2 = (L1 == 1) ? 2 : 1, mx2 = min(4, ms - L1);
                            if (mn2 <= mx2) { int L2 = r.rng(mn2, mx2), a = r.rng(1, N - L1 - L2 + 1); mt = 1; mi = a - 1; mj = a + L1 - 1; mk = a + L1 + L2 - 1; }
                        } else {
                            int k = (rp.nw > 0 && r.u(2) == 0) ? rp.wpos[r.u(u32(rp.nw))] : r.rng(1, N - 1);
                            int l1 = k, r2 = k + 1, cap2 = min(max_ch, 64), half = max(2, cap2 / 2);
                            while (l1 > 1 && (k - l1 + 1) < half && ew(rp.pi[l1 - 1], rp.pi[l1], rp.iqg) > rp.tw) --l1;
                            while (r2 < N && (r2 - k) < half && ew(rp.pi[r2], rp.pi[r2 + 1], rp.iqg) > rp.tw) ++r2;
                            int L1 = k - l1 + 1, L2 = r2 - k;
                            if (L1 + L2 >= 3 && L1 + L2 <= cap2) { mt = 1; mi = l1 - 1; mj = k; mk = r2; }
                        }
                    } else if (N >= 3) {
                        int u = mov[r.u(u32(nm))], a = rp.aux.pos[u], lo = L[u], hi = Rb[u];
                        if (lo < hi) {
                            if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                            int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                            set_swp(mt, mi, mj, mk, a, b);
                        }
                    }
                    if (mt == 0) continue;

                    i64 dC = (mt == 1) ? rot_dC(rp.aux, mi, mj, mk) : swp_dC(rp.aux, rp.pi, mi, mj);
                    i64 nc = rp.cur.cost + dC;
                    if (nc > rp.ccap) continue;
                    i64 dG = 0, dE = 0;
                    if (mt == 1) rot_dGE(rp.pi, mi, mj, mk, dG, dE);
                    else swp_dGE(rp.pi, mi, mj, dG, dE);

                    double dG_d = double(dG) * 1e-3, np = cpen(nc);
                    if (rp.c_qg + dG_d > 1e-12 && (dG_d * rp.iqg - double(dC) * inv_B - double(dE) * 2e-6 - np + rp.c_pen) <= cut) continue;

                    i64 nG = rp.cur.G_int + dG, nE = rp.cur.E_int + dE;
                    double nr = calc_F(nc, nG, nE), ne = nr - np, dF = ne - rp.c_eff;
                    if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * iT)))) continue;

                    bool ok = (mt == 1) ? feas_rot(rp.pi, mi, mj, mk) : feas_swp(rp.pi, mi, mj);
                    if (!ok) continue;

                    if (mt == 1) rp.aux.apply_rot(rp.pi, mi, mj, mk, O_, Pi_);
                    else rp.aux.apply_swp(rp.pi, mi, mj, O_, Pi_);
                    rp.cur.cost = nc; rp.cur.G_int = nG; rp.cur.E_int = nE; rp.cur.F = nr;
                    rp.c_pen = np; rp.c_eff = ne; rp.c_qg = max(1e-12, Q_sum + double(nG) * 1e-3); rp.iqg = 1.0 / rp.c_qg;
                    ++rp.oac[oid];
                    if (dF > T) { ++rp.oim[oid]; rp.ogn[oid] += dF; }
                    if (use_osc) { ++rp.wa; if (nc <= B) ++rp.wf; }

                    if (nc <= B && nr > bm.F + 1e-13) {
                        EvalMetrics ex = eval_ex(rp.pi);
                        if (ex.cost <= B && ex.F > bm.F) { rp.ogn[oid] += 4.0 * (ex.F - max(bm.F, ex.F - 1.0)); bm = ex; bpi = rp.pi; rp.oim[oid] += 2U; }
                        rp.cur = ex; rp.c_pen = cpen(rp.cur.cost); rp.c_eff = rp.cur.F - rp.c_pen; rp.c_qg = max(1e-12, Q_sum + double(rp.cur.G_int) * 1e-3); rp.iqg = 1.0 / rp.c_qg;
                    }
                }

                // Update bandit & oscillation for replica
                if (use_osc && rp.wa > 0) {
                    double fr = double(rp.wf) / double(rp.wa);
                    if (fr < 0.50) rp.lam_B = min(500.0, rp.lam_B * 1.25);
                    else if (fr > 0.85 && rho_B > 0.70) rp.lam_B = max(1.0, rp.lam_B * 0.85);
                    rp.wa = rp.wf = 0;
                }
                if ((chunk & 3ULL) == 3ULL) {
                    u64 tsig = 0;
                    for (int i = 0; i < NOPS; ++i) tsig += u64(rp.oac[i]) + 5ULL * u64(rp.oim[i]);
                    if (tsig >= 8ULL) {
                        double rv[NOPS], gv[NOPS], sr = 0.0, sg = 0.0;
                        for (int i = 0; i < NOPS; ++i) { double tr = max(1.0, double(rp.otr[i])); rv[i] = double(rp.oac[i] + 5U * rp.oim[i]) / tr; gv[i] = rp.ogn[i] / tr; sr += rv[i]; sg += gv[i]; }
                        if (sr > 0.0) {
                            double sumw = 0.0;
                            for (int i = 0; i < NOPS; ++i) { double rn = rv[i] / sr, gn = (sg > 0.0) ? (gv[i] / sg) : rn; rp.ow[i] = clamp(0.80 * rp.ow[i] + 0.20 * (0.5 * rn + 0.5 * gn), fl[i], mx[i]); sumw += rp.ow[i]; }
                            if (sumw > 0.0) for (int i = 0; i < NOPS; ++i) rp.ow[i] = clamp(rp.ow[i] / sumw, fl[i], mx[i]);
                            rp.reb_cdf();
                        }
                    }
                    for (int i = 0; i < NOPS; ++i) { rp.otr[i] = rp.oac[i] = rp.oim[i] = 0; rp.ogn[i] = 0.0; }
                }
            }

            // Metropolis Replica Exchange between adjacent temperatures (even/odd parity alternation)
            int par = int(chunk & 1ULL);
            for (int ri = par; ri + 1 < NR; ri += 2) {
                if (reps[ri + 1].cur.cost > reps[ri].ccap) continue; // respect colder replica's budget cap
                ++swap_att;
                double delta = (inv_T[ri] - inv_T[ri + 1]) * (reps[ri + 1].c_eff - reps[ri].c_eff);
                if (delta >= 0.0 || (delta > -12.0 && r.dbl() < std::exp(delta))) {
                    swap(reps[ri].pi, reps[ri + 1].pi);
                    swap(reps[ri].aux, reps[ri + 1].aux);
                    swap(reps[ri].cur, reps[ri + 1].cur);
                    swap(reps[ri].c_qg, reps[ri + 1].c_qg);
                    swap(reps[ri].iqg, reps[ri + 1].iqg);
                    ++swap_acc;
                }
            }

            // Every 0.40s: run Generalized Internal IPT between 2 best distinct replicas (or rep[0] & rep[1])
            if (elap() >= next_ipt && elap() < end_s - 0.05) {
                next_ipt = elap() + 0.40;
                int a_i = 0, b_i = 1;
                if (reps[1].cur.cost > B) {
                    b_i = -1;
                    for (int ri = 1; ri < NR; ++ri) if (reps[ri].cur.cost <= B) { b_i = ri; break; }
                }
                if (b_i >= 0 && edge_dist(reps[a_i].pi, reps[b_i].pi, N) > 0) {
                    ++ipt_calls;
                    Vi ch; EvalMetrics cm;
                    if (cross_ipt(reps[a_i].pi, reps[b_i].pi, ch, cm, r)) {
                        if (cm.cost <= B && cm.F > max(reps[a_i].cur.F, reps[b_i].cur.F) + 1e-12) {
                            ++ipt_imps;
                            reps[0].pi = ch; reps[0].cur = cm; reps[0].aux.rebuild(1, N, reps[0].pi, O_, Pi_);
                            if (cm.F > bm.F + 1e-13 && verify_valid(ch)) { bm = cm; bpi = ch; }
                        }
                    }
                }
            }
            ++chunk;
        }
        std::fprintf(stderr, "[ARCH_Z_PT] TL=%.2f chunks=%llu swaps=%d/%d ipt=%d/%d\\n",
                     TL, (unsigned long long)chunk, swap_acc, swap_att, ipt_imps, ipt_calls);
    }
"""
    sz = must_replace(sz, "        return false;\n    }\n};", "        return false;\n    }\n" + IPT_EAX_METHODS + PT_METHOD + "};", "z_add_ipt_pt")

    old_p2_z = """            // Phase 2: Direct Single Uninterrupted Deep SA to 4.24s (No Short Tournament)
            if (ctx.elap() < 4.19) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
            }
            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 14, 0.15);
            ctx.polish(bpi, bm);
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);

            // Natural-Remainder Tail Reheat (only if > 0.12s CPU remains)
            if (TL - ctx.elap() > 0.12) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.06, true, 0.16, 0.003);
                ctx.polish(bpi, bm);
                double re = TL - ctx.elap();
                if (re > 0.03) ctx.wdp(bpi, bm, 14, min(0.10, re));
            }"""

    new_p2_z = """            // Arch Z: Parallel Tempering (4 Replicas) + 0-ms C1_dual Beam + Periodic Internal IPT
            std::vector<Vi> pt_seeds;
            pt_seeds.push_back(bpi);
            for (int m = 0; m < 12 && pt_seeds.size() < 4U; ++m) {
                Vi c = ctx.build_c(m, r); EvalMetrics em = ctx.eval_ex(c);
                if (ctx.iv_viol(c) == 0 && em.cost <= data.B && ctx.verify_valid(c)) pt_seeds.push_back(std::move(c));
            }
            ctx.run_pt(pt_seeds, bpi, bm, r, TL - 0.35);
            ctx.polish(bpi, bm);
            double re = TL - ctx.elap();
            if (re > 0.03) { ctx.wdp(bpi, bm, 14, min(0.18, re)); ctx.polish(bpi, bm); }
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);"""

    sz = must_replace(sz, old_p2_z, new_p2_z, "z_phase2")
    (OUT_DIR / "v14_arch_z.cpp").write_text(sz + MAIN_FOOTER, encoding="utf-8")
    print("Wrote v14_arch_z.cpp")


if __name__ == "__main__":
    build_arch_x()
    build_arch_y_and_y2()
    build_arch_z()
    print("All 4 X/Y/Y2/Z sources generated cleanly!")
