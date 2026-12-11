#!/usr/bin/env python3
"""
Generate 4 clean standalone C++17 solver variants in scripts/analysis/ from read-only src/solver.hpp:
  1. v14_sol_arch1.cpp  : Exact O(1) Rev2Opt (pOP, pW, pGf, pGr, pEf, pEr) in SA + Polish
  2. v14_sol_arch2a.cpp : Post-SA 1.0s Iterated R&R (Exact O(1) Regret-2 Insertion)
  3. v14_sol_arch2b.cpp : Pure 4.5s ILS/R&R from Beam (no SA)
  4. v14_sol_arch3.cpp  : C1_dual_SR Lookahead Beam (CPU-clock elap()) + SA v12
NEVER touches src/ or submit/.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
SRC_SOLVER = (ROOT / "src" / "solver.hpp").read_text(encoding="utf-8")
OUT_DIR = ROOT / "scripts" / "analysis"

MAIN_FOOTER = """
#include "../../src/output.hpp"

int main() {
    ProblemData data = read_input();
    std::vector<int> order = solve(data);
    write_output(order);
    return 0;
}
"""


def must_replace(s: str, old: str, new: str, tag: str) -> str:
    if old not in s:
        raise RuntimeError(f"Anchor not found for {tag}:\n{old[:200]}")
    if s.count(old) != 1:
        raise RuntimeError(f"Anchor not unique ({s.count(old)}) for {tag}")
    return s.replace(old, new, 1)


def wrap_standalone(solver_code: str) -> str:
    # Replace local #include "input.hpp" with relative path from scripts/analysis/
    code = must_replace(solver_code, '#include "input.hpp"', '#include "../../src/input.hpp"', "include_input")
    return code + "\n" + MAIN_FOOTER


# =========================================================================
# 1. Architecture 1: Exact O(1) 2-Opt Segment Reversal (Rev2Opt)
# =========================================================================
def build_arch1():
    s = SRC_SOLVER

    # 1a. Upgrade StateAux with pOP, pW, pGf, pGr, pEf, pEr and O(1) apply_rev
    old_aux = """struct StateAux {
    Vi pos;
    std::vector<i64> pO, pP;

    void init(const Vi& pi, const i64* O_, const i64* Pi_, int N) {
        pos.assign(N + 1, 0);
        pO.assign(N + 1, 0);
        pP.assign(N + 1, 0);
        rebuild(1, N, pi, O_, Pi_);
    }
    inline void rebuild(int lo, int hi, const Vi& pi, const i64* O_, const i64* Pi_) noexcept {
        for (int t = lo; t <= hi; ++t) {
            int w = pi[t];
            pos[w] = t;
            pO[t] = pO[t - 1] + O_[w];
            pP[t] = pP[t - 1] + Pi_[w];
        }
    }
    inline void apply_rot(Vi& pi, int i, int j, int k, const i64* O_, const i64* Pi_) noexcept {
        std::rotate(pi.begin() + i + 1, pi.begin() + j + 1, pi.begin() + k + 1);
        rebuild(i + 1, k, pi, O_, Pi_);
    }
    inline void apply_swp(Vi& pi, int a, int b, const i64* O_, const i64* Pi_) noexcept {
        int u = pi[a], v = pi[b];
        pi[a] = v; pi[b] = u;
        pos[v] = a; pos[u] = b;
        i64 dO = O_[v] - O_[u], dP = Pi_[v] - Pi_[u];
        for (int t = a; t < b; ++t) { pO[t] += dO; pP[t] += dP; }
    }
};"""

    new_aux = """struct StateAux {
    int N_ = 0, st_ = 0;
    const u32* sr_ = nullptr;
    Vi pos;
    std::vector<i64> pO, pP, pOP, pW, pGf, pGr, pEf, pEr;

    void init(const Vi& pi, const i64* O_, const i64* Pi_, int N, const u32* sr = nullptr, int st = 0) {
        N_ = N; sr_ = sr; st_ = st;
        pos.assign(N + 1, 0);
        pO.assign(N + 2, 0);
        pP.assign(N + 2, 0);
        pOP.assign(N + 2, 0);
        pW.assign(N + 2, 0);
        pGf.assign(N + 2, 0);
        pGr.assign(N + 2, 0);
        pEf.assign(N + 2, 0);
        pEr.assign(N + 2, 0);
        rebuild(1, N, pi, O_, Pi_);
    }
    inline void rebuild(int lo, int hi, const Vi& pi, const i64* O_, const i64* Pi_) noexcept {
        const i64 oldW = pW[hi], oldGf = pGf[hi], oldGr = pGr[hi], oldEf = pEf[hi], oldEr = pEr[hi];
        for (int t = lo; t <= hi; ++t) {
            int w = pi[t];
            pos[w] = t;
            pO[t] = pO[t - 1] + O_[w];
            pP[t] = pP[t - 1] + Pi_[w];
            pOP[t] = pOP[t - 1] + O_[w] * Pi_[w];
            pW[t] = pW[t - 1] + pO[t - 1] * Pi_[w];
        }
        if (sr_) {
            int es = max(1, lo - 1);
            for (int t = es; t <= hi; ++t) {
                int u = pi[t], v = pi[t + 1];
                u32 pf = sr_[u * st_ + v], pr = sr_[v * st_ + u];
                pGf[t] = pGf[t - 1] + i64(pf >> 10U);
                pGr[t] = pGr[t - 1] + i64(pr >> 10U);
                pEf[t] = pEf[t - 1] + i64(pf & 1023U);
                pEr[t] = pEr[t - 1] + i64(pr & 1023U);
            }
        }
        if (hi < N_) {
            i64 dW = pW[hi] - oldW;
            i64 dGf = pGf[hi] - oldGf, dGr = pGr[hi] - oldGr;
            i64 dEf = pEf[hi] - oldEf, dEr = pEr[hi] - oldEr;
            if (dW) for (int t = hi + 1; t <= N_; ++t) pW[t] += dW;
            if (sr_ && (dGf | dGr | dEf | dEr)) {
                for (int t = hi + 1; t <= N_; ++t) {
                    pGf[t] += dGf; pGr[t] += dGr; pEf[t] += dEf; pEr[t] += dEr;
                }
            }
        }
    }
    inline void apply_rot(Vi& pi, int i, int j, int k, const i64* O_, const i64* Pi_) noexcept {
        std::rotate(pi.begin() + i + 1, pi.begin() + j + 1, pi.begin() + k + 1);
        rebuild(i + 1, k, pi, O_, Pi_);
    }
    inline void apply_swp(Vi& pi, int a, int b, const i64* O_, const i64* Pi_) noexcept {
        swap(pi[a], pi[b]);
        rebuild(a, b, pi, O_, Pi_);
    }
    inline void apply_rev(Vi& pi, int a, int b, const i64* O_, const i64* Pi_) noexcept {
        std::reverse(pi.begin() + a, pi.begin() + b + 1);
        rebuild(a, b, pi, O_, Pi_);
    }
};"""
    s = must_replace(s, old_aux, new_aux, "arch1_aux")

    # 1b. Save is_dense_f flag on Ctx
    s = must_replace(
        s,
        "    bool has_dag = false, lock_struct = false;",
        "    bool has_dag = false, lock_struct = false, is_dense_f = false;",
        "arch1_dense_field",
    )
    s = must_replace(
        s,
        "        bool is_dense = (has_dag && avg_w < 0.25 * double(N));",
        "        bool is_dense = (has_dag && avg_w < 0.25 * double(N));\n        is_dense_f = is_dense;",
        "arch1_dense_set",
    )

    # 1c. Add rev_dC, rev_dGE, feas_rev right after feas_swp
    old_fswp = """    inline bool feas_swp(const Vi& pi, int a, int b) const noexcept {
        if (!has_dag) return true;
        int u = pi[a], v = pi[b];
        const auto& du = desc[u];
        if (du.test(v)) return false;
        const auto& av = anc[v];
        for (int t = a + 1; t < b; ++t) { int w = pi[t]; if (du.test(w) || av.test(w)) return false; }
        return true;
    }"""

    new_fswp = old_fswp + """

    inline i64 rev_dC(const StateAux& aux, int a, int b) const noexcept {
        i64 SO = aux.pO[b] - aux.pO[a - 1];
        i64 SP = aux.pP[b] - aux.pP[a - 1];
        i64 SOP = aux.pOP[b] - aux.pOP[a - 1];
        i64 Cint = (aux.pW[b] - aux.pW[a - 1]) - aux.pO[a - 1] * SP;
        return (SO * SP - SOP) - 2 * Cint;
    }
    inline void rev_dGE(const StateAux& aux, const Vi& pi, int a, int b, i64& dG, i64& dE) const noexcept {
        const u32* sr = SR.data();
        u32 a1 = sr[pi[a - 1] * st + pi[b]], a2 = sr[pi[a] * st + pi[b + 1]];
        u32 r1 = sr[pi[a - 1] * st + pi[a]], r2 = sr[pi[b] * st + pi[b + 1]];
        dG = i64((a1 >> 10U) + (a2 >> 10U)) - i64((r1 >> 10U) + (r2 >> 10U))
           + (aux.pGr[b - 1] - aux.pGr[a - 1]) - (aux.pGf[b - 1] - aux.pGf[a - 1]);
        dE = i64((a1 & 1023U) + (a2 & 1023U)) - i64((r1 & 1023U) + (r2 & 1023U))
           + (aux.pEr[b - 1] - aux.pEr[a - 1]) - (aux.pEf[b - 1] - aux.pEf[a - 1]);
    }
    inline bool feas_rev(const Vi& pi, int a, int b) const noexcept {
        const int *Lp = L.data(), *Rp = Rb.data();
        int sum_ab = a + b;
        for (int t = a; t <= b; ++t) {
            int w = pi[t], np = sum_ab - t;
            if (np < Lp[w] || np > Rp[w]) return false;
        }
        if (has_dag) {
            Bs seen;
            for (int t = a; t <= b; ++t) {
                int w = pi[t];
                if ((anc[w] & seen).any()) return false;
                seen.set(w);
            }
        }
        return true;
    }"""
    s = must_replace(s, old_fswp, new_fswp, "arch1_rev_prims")

    # 1d. Pass SR.data(), st into StateAux::init in run_sa and polish
    s = s.replace("aux.init(pi, O_, Pi_, N);", "aux.init(pi, O_, Pi_, N, SR.data(), st);")

    # 1e. Add oid == 8 (Rev2Opt) to SA bandit & move dispatch & evaluation
    old_bandit = """        static constexpr int NOPS = 8;
        const double fl[NOPS] = {0.03, 0.18, 0.15, 0.05, 0.04, 0.07, 0.07, 0.04};
        const double mx[NOPS] = {0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12};
        double ow[NOPS] = {0.07, 0.26, 0.20, 0.10, 0.06, 0.13, 0.11, 0.07};"""
    new_bandit = """        static constexpr int NOPS = 9;
        const double rfl = is_dense_f ? 0.0 : 0.03;
        const double rmx = is_dense_f ? 0.0 : 0.28;
        const double row = is_dense_f ? 0.0 : 0.10;
        const double fl[NOPS] = {0.03, 0.17, 0.14, 0.05, 0.04, 0.06, 0.06, 0.04, rfl};
        const double mx[NOPS] = {0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12, rmx};
        double ow[NOPS] = {0.06, 0.24, 0.18, 0.09, 0.06, 0.11, 0.10, 0.06, row};"""
    s = must_replace(s, old_bandit, new_bandit, "arch1_bandit")

    old_swp_op = """            } else if (N >= 3) {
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

    new_swp_op = """            } else if (oid == 7 && N >= 3) {
                int u = mov[r.u(u32(nm))], a = aux.pos[u], lo = L[u], hi = Rb[u];
                if (lo < hi) {
                    if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                    int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                    set_swp(a, b);
                }
            } else if (oid == 8 && !is_dense_f && N >= 3) {
                // Candidate-Guided + Random 2-Opt Segment Reversal
                u32 rm = r.u(10);
                if (rm < 4) {
                    int i = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 2);
                    const auto& co = cand_out[pi[i]];
                    if (!co.empty()) {
                        int b = aux.pos[r.pick_cand(co)];
                        if (b > i + 1) { mt = 3; mi = i + 1; mj = b; }
                    }
                } else if (rm < 8) {
                    int j = (nw > 0 && r.u(2) == 0) ? (wpos[r.u(u32(nw))] + 1) : r.rng(3, N);
                    const auto& ci = cand_in[pi[j]];
                    if (!ci.empty()) {
                        int a = aux.pos[r.pick_cand(ci)];
                        if (a < j - 1) { mt = 3; mi = a; mj = j - 1; }
                    }
                } else {
                    int len = r.rng(2, min(40, N - 1));
                    int a = r.rng(1, N - len + 1);
                    mt = 3; mi = a; mj = a + len - 1;
                }
            }

            if (mt == 0) continue;

            // Evaluate-First O(1): cost_cap -> linear log bound -> exact Metropolis -> lazy feasibility
            i64 dC = (mt == 1) ? rot_dC(aux, mi, mj, mk) : ((mt == 2) ? swp_dC(aux, pi, mi, mj) : rev_dC(aux, mi, mj));
            i64 nc = cur.cost + dC;
            if (nc > ccap) continue;
            i64 dG = 0, dE = 0;
            if (mt == 1) rot_dGE(pi, mi, mj, mk, dG, dE);
            else if (mt == 2) swp_dGE(pi, mi, mj, dG, dE);
            else rev_dGE(aux, pi, mi, mj, dG, dE);

            double dG_d = double(dG) * 1e-3, np = cpen(nc);
            if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) continue;

            i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
            double nr = calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
            if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;

            bool ok = (mt == 1) ? feas_rot(pi, mi, mj, mk) : ((mt == 2) ? feas_swp(pi, mi, mj) : feas_rev(pi, mi, mj));
            if (!ok) continue;

            if (mt == 1) aux.apply_rot(pi, mi, mj, mk, O_, Pi_);
            else if (mt == 2) aux.apply_swp(pi, mi, mj, O_, Pi_);
            else aux.apply_rev(pi, mi, mj, O_, Pi_);"""
    s = must_replace(s, old_swp_op, new_swp_op, "arch1_sa_rev")

    # 1f. Add t_rev into polish()
    old_pol_swp = """            if (dC < 0) touch(a, b); else { touch(a, a); touch(b, b); }
            return true;
        };"""
    new_pol_swp = old_pol_swp + """
        auto t_rev = [&](int a, int b) noexcept -> bool {
            if (a >= b || a < 1 || b > N) return false;
            if (b == a + 1) return t_rot(a - 1, a, b);
            i64 dC = rev_dC(aux, a, b);
            if (cur.cost + dC > B) return false;
            i64 dG = 0, dE = 0; rev_dGE(aux, pi, a, b, dG, dE);
            double nF = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
            if (nF <= cur.F + 1e-13 || !feas_rev(pi, a, b)) return false;
            aux.apply_rev(pi, a, b, O_, Pi_);
            cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nF;
            imp = true; touch(a, b);
            return true;
        };"""
    s = must_replace(s, old_pol_swp, new_pol_swp, "arch1_pol_trev")

    old_pol_end = """            for (int a = 1; a < N; ++a) {
                if (!act[pi[a]]) continue;
                if ((++chk & 63ULL) == 0ULL && elap() >= TL) break;
                for (int b = a + 2, bmax = min({N, a + 40, Rb[pi[a]]}); b <= bmax; ++b) if (t_swp(a, b)) break;
            }"""
    new_pol_end = old_pol_end + """
            if (!is_dense_f && N >= 3 && elap() < TL) {
                for (int i = 1; i <= N - 2; ++i) {
                    if (!act[pi[i]] && !act[pi[i + 1]]) continue;
                    if ((++chk & 63ULL) == 0ULL && elap() >= TL) break;
                    bool mv = false;
                    for (int v : cand_out[pi[i]]) {
                        int b = aux.pos[v];
                        if (b > i + 1 && t_rev(i + 1, b)) { mv = true; break; }
                    }
                    if (!mv) {
                        for (int b = i + 2, bm = min(N, i + 20); b <= bm; ++b) if (t_rev(i + 1, b)) break;
                    }
                }
                for (int j = 3; j <= N && elap() < TL; ++j) {
                    if (!act[pi[j]] && !act[pi[j - 1]]) continue;
                    if ((++chk & 63ULL) == 0ULL && elap() >= TL) break;
                    for (int w : cand_in[pi[j]]) {
                        int a = aux.pos[w];
                        if (a < j - 1 && t_rev(a, j - 1)) break;
                    }
                }
            }"""
    s = must_replace(s, old_pol_end, new_pol_end, "arch1_pol_loop")

    (OUT_DIR / "v14_sol_arch1.cpp").write_text(wrap_standalone(s), encoding="utf-8")
    print("Wrote v14_sol_arch1.cpp")


# =========================================================================
# 2. Architecture 2a & 2b: Iterated R&R with Exact O(1) Regret-2 Insertion
# =========================================================================
RR_METHOD = """
    // ==================== Iterated Ruin & Recreate (Exact O(1) Regret-2 Insertion) ====================

    void run_rr(Vi& bpi, EvalMetrics& bm, Rng& r, double end_s) const {
        if (N <= 12 || mov.empty() || elap() >= end_s) return;
        Vi cur_pi = bpi;
        EvalMetrics cur = eval_ex(cur_pi);
        if (cur.cost > data.B) return;

        const i64 B = data.B;
        const u32* sr = SR.data();
        const double t0 = elap(), bud = max(0.01, end_s - t0);

        Vi P(N + 2, 0), U;
        U.reserve(40);
        std::vector<i64> pO(N + 2, 0), pP(N + 2, 0);
        std::vector<uint8_t> rem_mk(N + 1, 0);
        Vi lo_dag(40, 0), hi_dag(40, 0);

        int stag = 0;
        for (int it = 0; elap() < end_s; ++it) {
            double pr = clamp((elap() - t0) / bud, 0.0, 1.0);
            double T_ils = 0.0025 * std::pow(0.00008 / 0.0025, pr);

            int Kmax = min<int>(36, max<int>(12, int(mov.size()) / 3));
            int K = r.rng(min(12, Kmax), Kmax);
            int dmode = it % 3;

            // --- Destroy ---
            fill(rem_mk.begin(), rem_mk.end(), 0);
            U.clear();
            double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);

            if (dmode == 0) {
                // Worst-Edge Destroy
                std::vector<std::pair<double, int>> sc;
                sc.reserve(N);
                for (int k = 1; k <= N; ++k) {
                    int u = cur_pi[k];
                    if (L[u] == Rb[u]) continue;
                    double w = (k > 1 ? ew(cur_pi[k - 1], u, iqg) : 0.0)
                             + (k < N ? ew(u, cur_pi[k + 1], iqg) : 0.0);
                    sc.push_back({w + 0.0015 * r.dbl(), u});
                }
                int take = min<int>(K, int(sc.size()));
                std::partial_sort(sc.begin(), sc.begin() + take, sc.end());
                for (int i = 0; i < take; ++i) { U.push_back(sc[i].second); rem_mk[sc[i].second] = 1; }
            } else if (dmode == 1) {
                // Contiguous String Destroy
                int sp = r.rng(1, N);
                if (r.u(2) == 0) {
                    // Anchor near a weak edge
                    int wpos[512], nw = 0;
                    refresh_weak(cur_pi, iqg, wpos, nw);
                    if (nw > 0) sp = wpos[r.u(u32(nw))];
                }
                int lo = max(1, sp - K / 2), hi = min(N, lo + K - 1);
                lo = max(1, hi - K + 1);
                for (int k = lo; k <= hi; ++k) {
                    int u = cur_pi[k];
                    if (L[u] < Rb[u]) { U.push_back(u); rem_mk[u] = 1; }
                }
            } else {
                // Smith-Band Related Destroy
                int piv = mov[r.u(u32(mov.size()))];
                int ppos = 1;
                for (int k = 1; k <= N; ++k) if (cur_pi[k] == piv) { ppos = k; break; }
                std::vector<std::pair<double, int>> sc;
                sc.reserve(N);
                for (int k = 1; k <= N; ++k) {
                    int u = cur_pi[k];
                    if (L[u] == Rb[u]) continue;
                    double rel = abs(srank[u] - srank[piv]) + 0.15 * abs(double(k - ppos)) / double(N) + 0.06 * r.dbl();
                    sc.push_back({rel, u});
                }
                int take = min<int>(K, int(sc.size()));
                std::partial_sort(sc.begin(), sc.begin() + take, sc.end());
                for (int i = 0; i < take; ++i) { U.push_back(sc[i].second); rem_mk[sc[i].second] = 1; }
            }

            if (U.empty()) continue;

            // Build remaining sequence P[1..m]
            int m = 0;
            P[0] = 0;
            for (int k = 1; k <= N; ++k) if (!rem_mk[cur_pi[k]]) P[++m] = cur_pi[k];
            P[m + 1] = 0;

            // Precompute initial lo_dag / hi_dag for each u in U
            int nu = int(U.size());
            std::vector<uint8_t> placed_u(nu, 0);
            for (int ui = 0; ui < nu; ++ui) {
                int u = U[ui];
                int lo = 0, hi = m + 1;
                if (has_dag) {
                    const auto &au = anc[u], &du = desc[u];
                    for (int t = 1; t <= m; ++t) {
                        if (au.test(P[t])) lo = t;
                        if (hi == m + 1 && du.test(P[t])) hi = t;
                    }
                }
                lo_dag[ui] = lo;
                hi_dag[ui] = hi;
            }

            // --- Recreate: Exact O(1) Regret-2 Insertion across all m+1 slots ---
            double lam = (rho_B > 0.88 || cur.cost > (B * 96) / 100) ? (1.0 + 0.6 * r.dbl()) : (0.95 + 0.15 * r.dbl());
            bool failed = false;
            int rem = nu;

            while (rem > 0) {
                // Rebuild pO, pP and exact O(1) interval slack bounds on P[1..m]
                pO[0] = 0; pP[0] = 0;
                int q_lo_sl = 0, q_hi_sl = m + 1;
                for (int t = 1; t <= m; ++t) {
                    int w = P[t];
                    pO[t] = pO[t - 1] + O_[w];
                    pP[t] = pP[t - 1] + Pi_[w];
                    if (Rb[w] <= t) q_lo_sl = t;
                    if (q_hi_sl == m + 1 && t + rem - 1 < L[w]) q_hi_sl = t;
                }
                const i64 totP = pP[m];

                int best_ui = -1, best_q = -1;
                double best_reg = -1e100, best_s1 = -1e100;

                for (int ui = 0; ui < nu; ++ui) {
                    if (placed_u[ui]) continue;
                    int u = U[ui];
                    // If DAG exists, count remaining unplaced ancestors/descendants in U to avoid deadlocks
                    int ra = 0, rd = 0;
                    if (has_dag) {
                        const auto &au = anc[u], &du = desc[u];
                        for (int uj = 0; uj < nu; ++uj) if (!placed_u[uj] && uj != ui) {
                            if (au.test(U[uj])) ++ra;
                            if (du.test(U[uj])) ++rd;
                        }
                    }
                    int lo_q = max({lo_dag[ui], q_lo_sl, L[u] - rem});
                    int hi_q = min({hi_dag[ui] - 1, q_hi_sl - 1, Rb[u] - 1});
                    // Reserve slots for unplaced ancestors before u and unplaced descendants after u
                    lo_q = max(lo_q, 0);
                    hi_q = min(hi_q, m);
                    if (lo_q > hi_q) {
                        // Relax slack slightly if DAG + interval interacted tightly; repair_feas will clean if needed
                        lo_q = max(lo_dag[ui], 0);
                        hi_q = min(hi_dag[ui] - 1, m);
                        if (lo_q > hi_q) { failed = true; break; }
                    }

                    double s1 = -1e100, s2 = -1e100;
                    int q1 = lo_q;
                    const i64 Ou = O_[u], Pu = Pi_[u], co_out = Po_[u] * Ou;
                    for (int q = lo_q; q <= hi_q; ++q) {
                        int ln = P[q], rn = P[q + 1];
                        u32 a1 = (q > 0) ? sr[ln * st + u] : 0U;
                        u32 a2 = (q < m) ? sr[u * st + rn] : 0U;
                        u32 rm_e = (q > 0 && q < m) ? sr[ln * st + rn] : 0U;
                        i64 dG = i64((a1 >> 10U) + (a2 >> 10U)) - i64(rm_e >> 10U);
                        i64 dE = i64((a1 & 1023U) + (a2 & 1023U)) - i64(rm_e & 1023U);
                        i64 dC = Pu * (data.L0 + pO[q]) + Ou * (totP - pP[q]) + co_out;
                        double sc = double(dG) * (1e-3 * iqg) - double(dE) * 2e-6 - lam * double(dC) * inv_B;
                        if (sc > s1) { s2 = s1; s1 = sc; q1 = q; }
                        else if (sc > s2) { s2 = sc; }
                    }
                    double reg = (lo_q == hi_q) ? 1e9 : ((s1 - s2) + 0.0002 * r.dbl());
                    // Strongly prioritize nodes with tight feasibility window or no unplaced ancestors/descendants clash
                    if (ra > 0 && rd > 0) reg -= 0.001;
                    if (reg > best_reg || (reg == best_reg && s1 > best_s1)) {
                        best_reg = reg; best_s1 = s1; best_ui = ui; best_q = q1;
                    }
                }
                if (failed || best_ui < 0) { failed = true; break; }

                int u_ins = U[best_ui];
                placed_u[best_ui] = 1;
                // Insert u_ins into P at index best_q + 1
                for (int t = m; t >= best_q + 1; --t) P[t + 1] = P[t];
                P[best_q + 1] = u_ins;
                ++m; P[m + 1] = 0; --rem;

                // Update lo_dag / hi_dag for remaining unplaced nodes in O(|U|)
                if (has_dag) {
                    int ins_pos = best_q + 1;
                    for (int ui = 0; ui < nu; ++ui) {
                        if (placed_u[ui]) continue;
                        if (lo_dag[ui] >= ins_pos) ++lo_dag[ui];
                        if (hi_dag[ui] >= ins_pos) ++hi_dag[ui];
                        int w = U[ui];
                        if (anc[w].test(u_ins)) lo_dag[ui] = max(lo_dag[ui], ins_pos);
                        if (desc[w].test(u_ins)) hi_dag[ui] = min(hi_dag[ui], ins_pos);
                    }
                }
            }

            if (failed || m != N) continue;

            // Check validity & repair mild violations if needed
            EvalMetrics em = eval_ex(P);
            int vi = iv_viol(P);
            if (vi > 0 || em.cost > B) {
                if (vi <= max(4, N / 25) && em.cost <= B + B / 25) {
                    if (!repair_feas(P, em, r, 0.003)) continue;
                } else continue;
            }
            if (!verify_valid(P)) continue;

            // Quick polish if promising (close to cur or beats best)
            if (em.F > cur.F - 0.0025 && elap() < end_s - 0.02) {
                polish(P, em);
            }

            double dF = em.F - cur.F;
            if (dF >= 0.0 || (dF > -10.0 * T_ils && r.dbl() < std::exp(dF / T_ils))) {
                cur_pi = P;
                cur = em;
                if (em.cost <= B && em.F > bm.F + 1e-13 && verify_valid(cur_pi)) {
                    bm = em;
                    bpi = cur_pi;
                    stag = 0;
                } else ++stag;
            } else ++stag;

            if (stag >= 40) {
                cur_pi = bpi;
                cur = bm;
                stag = 0;
            }
        }
    }
"""


def build_arch2():
    # Insert run_rr right before closing `};` of struct Ctx
    anchor_ctx_end = """        return false;
    }
};"""
    base = must_replace(SRC_SOLVER, anchor_ctx_end, "        return false;\n    }\n" + RR_METHOD + "};", "arch2_rr_method")

    # 2a: Post-SA 1.0s R&R replacing last 1.0s of SA (SA to 3.24s, polish, R&R to 4.24s, polish, wdp, polish, eject, tail)
    old_phase2 = """            // Phase 2: Direct Single Uninterrupted Deep SA to 4.24s (No Short Tournament)
            if (ctx.elap() < 4.19) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
            }
            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 14, 0.15);
            ctx.polish(bpi, bm);
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);"""

    new_phase2a = """            // Arch 2a: SA to 3.24s -> polish -> 1.0s Iterated R&R to 4.24s
            if (ctx.elap() < 3.19) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 3.24, true, 0.42, 0.0045);
            }
            ctx.polish(bpi, bm);
            if (ctx.elap() < 4.22) {
                ctx.run_rr(bpi, bm, r, 4.24);
            }
            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 14, 0.15);
            ctx.polish(bpi, bm);
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);"""

    s2a = must_replace(base, old_phase2, new_phase2a, "arch2a_phase2")
    (OUT_DIR / "v14_sol_arch2a.cpp").write_text(wrap_standalone(s2a), encoding="utf-8")
    print("Wrote v14_sol_arch2a.cpp")

    # 2b: Pure ILS/R&R 4.5s from Beam (no SA!)
    old_phase2_full = """            // Phase 2: Direct Single Uninterrupted Deep SA to 4.24s (No Short Tournament)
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

    new_phase2b = """            // Arch 2b: Pure ILS/R&R to 4.45s (from Beam, NO SA)
            ctx.polish(bpi, bm);
            ctx.run_rr(bpi, bm, r, 4.45);
            ctx.polish(bpi, bm);
            double re = TL - ctx.elap();
            if (re > 0.03) {
                ctx.wdp(bpi, bm, 14, min(0.12, re));
                ctx.polish(bpi, bm);
            }"""

    s2b = must_replace(base, old_phase2_full, new_phase2b, "arch2b_phase2")
    (OUT_DIR / "v14_sol_arch2b.cpp").write_text(wrap_standalone(s2b), encoding="utf-8")
    print("Wrote v14_sol_arch2b.cpp")


# =========================================================================
# 3. Architecture 3: C1_dual_SR Lookahead Beam (CPU-clock elap()) + SA v12
# =========================================================================
def build_arch3():
    s = SRC_SOLVER
    old_beam = """    BeamOut run_global_beam() const {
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
        };

        Vi s_ord(N + 1, 0), edf_ord(N);
        for (int u = 1; u <= N; ++u) { s_ord[sidx[u]] = u; edf_ord[u - 1] = u; }
        sort(edf_ord.begin(), edf_ord.end(), [&](int a, int b) {
            if (Rb[a] != Rb[b]) return Rb[a] < Rb[b];
            if (sratio[a] != sratio[b]) return sratio[a] < sratio[b];
            return a < b;
        });

        i64 C_sm = 0, t_sm = data.L0;
        for (int s = 1; s <= N; ++s) { int u = s_ord[s]; C_sm += Pi_[u] * t_sm + Po_[u] * O_[u]; t_sm += O_[u]; }

        Rng zr(0x9E3779B97F4A7C15ULL);
        u64 zh[502];
        for (int i = 0; i <= N; ++i) zh[i] = zr.next_u64();

        const double avg_step_S = (N > 1) ? ((0.75 / 0.70) * g_init_ref / double(N - 1)) : 0.0;
        const double cost_w = 1.0 + 0.6 * clamp((rho_B - 0.85) / 0.14, 0.0, 1.0);

        Vi bp((N + 1) * W, -1);
        std::vector<int16_t> bn((N + 1) * W, 0);
        std::vector<BState> cb, nb;
        cb.reserve(W); nb.reserve(W);

        BState init{};
        for (int u = 1; u <= N; ++u) {
            init.idg[u] = uint16_t(base_in[u]);
            if (init.idg[u] == 0) init.rd[u >> 6] |= (1ULL << (u & 63));
            ++init.rR[clamp(Rb[u], 1, N)];
        }
        init.c_lb = C_sm;
        cb.push_back(init);

        std::vector<BCand> cands;
        cands.reserve(std::size_t(W) * std::size_t(br_lim + 10));
        i64 remO[502], remP[502];
        int pbuf[64];
        std::array<int, 502> pmk; pmk.fill(0);
        int pts = 0;
        std::vector<u64> htk(2048, 0ULL);
        Vi htt(2048, 0);
        int hts = 0;

        bool completed = true;
        for (int k = 1; k <= N; ++k) {
            double el_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            if (el_ms >= cap_ms * 1.25 || elap() >= TL - 1.5) { completed = false; break; }
            int eW = (el_ms > cap_ms * 0.88) ? min(W, 24) : W;
            int eB = (el_ms > cap_ms * 0.88) ? min(br_lim, 8) : br_lim;
            double rem_G = double(N - k) * avg_step_S;
            cands.clear();

            for (int si = 0; si < int(cb.size()); ++si) {
                const BState& stt = cb[si];
                int dc = N;
                for (int d = 1, c = 0; d <= N; ++d) { c += stt.rR[d]; if (d >= k && c >= d - k + 1) { dc = d; break; } }

                remO[0] = 0; remP[0] = 0;
                for (int s = 1; s <= N; ++s) {
                    int w = s_ord[s];
                    bool is_p = (stt.pl[w >> 6] >> (w & 63)) & 1ULL;
                    remO[s] = remO[s - 1] + (is_p ? 0 : O_[w]);
                    remP[s] = remP[s - 1] + (is_p ? 0 : Pi_[w]);
                }

                bool ha = false, hr = false;
                for (int w = 0; w < nwords; ++w) {
                    u64 rw = stt.rd[w];
                    while (rw) {
                        int b = __builtin_ctzll(rw); rw ^= (1ULL << b);
                        int u = (w << 6) | b;
                        if (Rb[u] <= dc) { ha = true; if (L[u] <= k) { hr = true; break; } }
                    }
                    if (hr) break;
                }

                int np = 0; ++pts;
                auto add_u = [&](int u) noexcept {
                    if (u < 1 || u > N || pmk[u] == pts) return;
                    if (!((stt.rd[u >> 6] >> (u & 63)) & 1ULL)) return;
                    if ((ha && Rb[u] > dc) || (hr && L[u] > k)) return;
                    pmk[u] = pts; pbuf[np++] = u;
                };
                if (stt.last > 0) for (int v : cand_out[stt.last]) { if (np >= eB) break; add_u(v); }
                for (int s = 1, a = 0; s <= N && a < 4 && np < eB + 6; ++s) { int p0 = np; add_u(s_ord[s]); if (np > p0) ++a; }
                for (int i = 0, a = 0; i < N && a < 3 && np < eB + 9; ++i) { int p0 = np; add_u(edf_ord[i]); if (np > p0) ++a; }
                if (np == 0) {
                    for (int w = 0; w < nwords && np < 16; ++w) {
                        u64 rw = stt.rd[w];
                        while (rw && np < 16) {
                            int b = __builtin_ctzll(rw); rw ^= (1ULL << b);
                            int u = (w << 6) | b;
                            if ((ha && Rb[u] > dc) || (hr && L[u] > k)) continue;
                            pmk[u] = pts; pbuf[np++] = u;
                        }
                    }
                }

                for (int i = 0; i < np; ++i) {
                    int u = pbuf[i], su = sidx[u];
                    i64 nclb = stt.c_lb + (O_[u] * remP[su - 1] - Pi_[u] * remO[su - 1]);
                    i64 nG = stt.G, nE = stt.E;
                    if (stt.last > 0) { u32 pk = sr[stt.last * st + u]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                    int niv = stt.iv + pviol(u, k);
                    double bp_ = (nclb > B) ? (50.0 + 100.0 * double(nclb - B) * inv_B) : 0.0;
                    double sc = safe_log(Q_sum + double(nG) * 1e-3 + rem_G)
                              - cost_w * double(nclb) * inv_B - double(nE) * 2e-6 - bp_ - 5.0 * double(niv);
                    cands.push_back({si, u, nclb, nG, nE, niv, sc, stt.hv ^ zh[u]});
                }
            }
            if (cands.empty()) { completed = false; break; }

            int keep = min<int>(int(cands.size()), eW * 3);
            if (int(cands.size()) > keep) {
                std::partial_sort(cands.begin(), cands.begin() + keep, cands.end(),
                                  [](const BCand& a, const BCand& b) { return a.sc > b.sc; });
                cands.resize(std::size_t(keep));
            } else {
                sort(cands.begin(), cands.end(), [](const BCand& a, const BCand& b) { return a.sc > b.sc; });
            }

            nb.clear();
            std::array<uint8_t, 502> lc; lc.fill(0);
            ++hts;
            int dcap = max(3, eW / 24);
            auto push_c = [&](const BCand& c, bool div) -> bool {
                if (div && lc[c.u] >= dcap) return false;
                u64 key = (c.nh ^ (u64(c.u) * 0x9E3779B97F4A7C15ULL)) | 1ULL;
                u32 h = u32((key ^ (key >> 33U)) & 2047ULL);
                while (htt[h] == hts) { if (htk[h] == key) return false; h = (h + 1U) & 2047U; }
                htt[h] = hts; htk[h] = key; ++lc[c.u];
                int idx = int(nb.size());
                nb.push_back(cb[c.si]);
                BState& ns = nb.back();
                int u = c.u;
                ns.pl[u >> 6] |= (1ULL << (u & 63));
                ns.rd[u >> 6] &= ~(1ULL << (u & 63));
                --ns.rR[clamp(Rb[u], 1, N)];
                if (has_dag) for (int v : adj[u]) if (--ns.idg[v] == 0) ns.rd[v >> 6] |= (1ULL << (v & 63));
                ns.last = int16_t(u); ns.c_lb = c.clb; ns.G = c.nG; ns.E = c.nE; ns.iv = c.niv; ns.hv = c.nh;
                bp[k * W + idx] = c.si; bn[k * W + idx] = int16_t(u);
                return true;
            };
            for (const auto& c : cands) { if (int(nb.size()) >= eW) break; push_c(c, true); }
            if (int(nb.size()) < eW) for (const auto& c : cands) { if (int(nb.size()) >= eW) break; push_c(c, false); }
            cb.swap(nb);
        }"""

    new_beam = """    template <typename WFn>
    void solve_dual_ap(WFn wf, std::vector<double>& alpha, std::vector<double>& beta) const {
        const int sz = N + 1;
        const double INF = 1e100;
        std::vector<double> C(sz * sz, INF);
        double maw = 1.0;
        for (int u = 1; u <= N; ++u) {
            double* row = C.data() + (u - 1) * sz;
            for (int v : valid_out[u]) {
                double w = wf(u, v);
                row[v - 1] = -w;
                maw = max(maw, abs(w));
            }
        }
        const double BIG = max(100.0, 50.0 * maw * double(N));
        for (double& x : C) if (x >= INF * 0.5) x = BIG;
        bool as = false, ae = false;
        for (int i = 1; i <= N; ++i) {
            if (Rb[i] == N) { C[(i - 1) * sz + N] = 0.0; ae = true; }
            if (L[i] == 1) { C[N * sz + (i - 1)] = 0.0; as = true; }
        }
        if (!ae) for (int i = 1; i <= N; ++i) C[(i - 1) * sz + N] = 0.0;
        if (!as) for (int i = 1; i <= N; ++i) C[N * sz + (i - 1)] = 0.0;
        C[N * sz + N] = BIG;

        std::vector<double> up(sz + 1, 0.0), vp(sz + 1, 0.0), mv(sz + 1, 0.0);
        Vi pc(sz + 1, 0), way(sz + 1, 0);
        std::vector<uint8_t> us(sz + 1, 0);
        for (int i = 1; i <= sz; ++i) {
            pc[0] = i; int j0 = 0;
            fill(mv.begin(), mv.end(), INF); fill(us.begin(), us.end(), 0);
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
        alpha.assign(sz + 1, 0.0);
        beta.assign(sz + 1, 0.0);
        for (int i = 1; i <= sz; ++i) { alpha[i] = -up[i]; beta[i] = -vp[i]; }
    }

    BeamOut run_global_beam() const {
        BeamOut out;
        if (N <= 12 || mov.empty() || elap() >= TL - 1.5) return out;

        const double t0_cpu = elap();
        const int W = (N < 400) ? 192 : 96;
        const int br_lim = 14;
        const double cap_s = (N < 400) ? 0.25 : 0.22; // CPU-clock cap (excluding AP pre-solve!)
        const int nwords = (N + 64) / 64;
        const i64 B = data.B;
        const u32* sr = SR.data();

        // Compute exact Hungarian dual potentials for S (max) and -R (min R)
        std::vector<double> aS, bS, aR, bR;
        solve_dual_ap([&](int u, int v) { return double(sr[u * st + v] >> 10U) * 1e-3; }, aS, bS);
        solve_dual_ap([&](int u, int v) { return -double(sr[u * st + v] & 1023U) * 1e-3; }, aR, bR);
        double init_remS = 0.0, init_remR = 0.0;
        for (int i = 1; i <= N; ++i) { init_remS += aS[i] + bS[i]; init_remR += aR[i] + bR[i]; }
        const double t_beam0 = elap();

        struct BState {
            u64 pl[8] = {0}, rd[8] = {0};
            uint16_t idg[502] = {0}, rR[502] = {0};
            int16_t last = 0;
            i64 c_lb = 0, G = 0, E = 0;
            int iv = 0;
            u64 hv = 0;
            double remS = 0.0, remR = 0.0;
        };
        struct BCand {
            int si, u;
            i64 clb, nG, nE;
            int niv;
            double sc, nremS, nremR;
            u64 nh;
        };

        Vi s_ord(N + 1, 0), edf_ord(N);
        for (int u = 1; u <= N; ++u) { s_ord[sidx[u]] = u; edf_ord[u - 1] = u; }
        sort(edf_ord.begin(), edf_ord.end(), [&](int a, int b) {
            if (Rb[a] != Rb[b]) return Rb[a] < Rb[b];
            if (sratio[a] != sratio[b]) return sratio[a] < sratio[b];
            return a < b;
        });

        i64 C_sm = 0, t_sm = data.L0;
        for (int s = 1; s <= N; ++s) { int u = s_ord[s]; C_sm += Pi_[u] * t_sm + Po_[u] * O_[u]; t_sm += O_[u]; }

        Rng zr(0x9E3779B97F4A7C15ULL);
        u64 zh[502];
        for (int i = 0; i <= N; ++i) zh[i] = zr.next_u64();

        const double cost_w = 1.0 + 0.6 * clamp((rho_B - 0.85) / 0.14, 0.0, 1.0);

        Vi bp((N + 1) * W, -1);
        std::vector<int16_t> bn((N + 1) * W, 0);
        std::vector<BState> cb, nb;
        cb.reserve(W); nb.reserve(W);

        BState init{};
        for (int u = 1; u <= N; ++u) {
            init.idg[u] = uint16_t(base_in[u]);
            if (init.idg[u] == 0) init.rd[u >> 6] |= (1ULL << (u & 63));
            ++init.rR[clamp(Rb[u], 1, N)];
        }
        init.c_lb = C_sm;
        init.remS = init_remS;
        init.remR = init_remR;
        cb.push_back(init);

        std::vector<BCand> cands;
        cands.reserve(std::size_t(W) * std::size_t(br_lim + 10));
        i64 remO[502], remP[502];
        int pbuf[64];
        std::array<int, 502> pmk; pmk.fill(0);
        int pts = 0;
        std::vector<u64> htk(2048, 0ULL);
        Vi htt(2048, 0);
        int hts = 0;

        bool completed = true;
        for (int k = 1; k <= N; ++k) {
            double el_s = elap() - t_beam0;
            if (el_s >= cap_s * 1.25 || elap() >= TL - 1.5) { completed = false; break; }
            int eW = (el_s > cap_s * 0.88) ? min(W, 24) : W;
            int eB = (el_s > cap_s * 0.88) ? min(br_lim, 8) : br_lim;
            cands.clear();

            for (int si = 0; si < int(cb.size()); ++si) {
                const BState& stt = cb[si];
                int dc = N;
                for (int d = 1, c = 0; d <= N; ++d) { c += stt.rR[d]; if (d >= k && c >= d - k + 1) { dc = d; break; } }

                remO[0] = 0; remP[0] = 0;
                for (int s = 1; s <= N; ++s) {
                    int w = s_ord[s];
                    bool is_p = (stt.pl[w >> 6] >> (w & 63)) & 1ULL;
                    remO[s] = remO[s - 1] + (is_p ? 0 : O_[w]);
                    remP[s] = remP[s - 1] + (is_p ? 0 : Pi_[w]);
                }

                bool ha = false, hr = false;
                for (int w = 0; w < nwords; ++w) {
                    u64 rw = stt.rd[w];
                    while (rw) {
                        int b = __builtin_ctzll(rw); rw ^= (1ULL << b);
                        int u = (w << 6) | b;
                        if (Rb[u] <= dc) { ha = true; if (L[u] <= k) { hr = true; break; } }
                    }
                    if (hr) break;
                }

                int np = 0; ++pts;
                auto add_u = [&](int u) noexcept {
                    if (u < 1 || u > N || pmk[u] == pts) return;
                    if (!((stt.rd[u >> 6] >> (u & 63)) & 1ULL)) return;
                    if ((ha && Rb[u] > dc) || (hr && L[u] > k)) return;
                    pmk[u] = pts; pbuf[np++] = u;
                };
                if (stt.last > 0) for (int v : cand_out[stt.last]) { if (np >= eB) break; add_u(v); }
                for (int s = 1, a = 0; s <= N && a < 4 && np < eB + 6; ++s) { int p0 = np; add_u(s_ord[s]); if (np > p0) ++a; }
                for (int i = 0, a = 0; i < N && a < 3 && np < eB + 9; ++i) { int p0 = np; add_u(edf_ord[i]); if (np > p0) ++a; }
                if (np == 0) {
                    for (int w = 0; w < nwords && np < 16; ++w) {
                        u64 rw = stt.rd[w];
                        while (rw && np < 16) {
                            int b = __builtin_ctzll(rw); rw ^= (1ULL << b);
                            int u = (w << 6) | b;
                            if ((ha && Rb[u] > dc) || (hr && L[u] > k)) continue;
                            pmk[u] = pts; pbuf[np++] = u;
                        }
                    }
                }

                for (int i = 0; i < np; ++i) {
                    int u = pbuf[i], su = sidx[u];
                    i64 nclb = stt.c_lb + (O_[u] * remP[su - 1] - Pi_[u] * remO[su - 1]);
                    i64 nG = stt.G, nE = stt.E;
                    if (stt.last > 0) { u32 pk = sr[stt.last * st + u]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                    int niv = stt.iv + pviol(u, k);
                    double bp_ = (nclb > B) ? (50.0 + 100.0 * double(nclb - B) * inv_B) : 0.0;
                    double nremS = stt.remS - (aS[u] + bS[u]);
                    double nremR = stt.remR - (aR[u] + bR[u]);
                    double rem_G_ub = max(0.0, nremS + aS[u] + bS[N + 1]);
                    double rem_E_lb = max(0.0, -(nremR + aR[u] + bR[N + 1]));
                    double sc = safe_log(Q_sum + double(nG) * 1e-3 + rem_G_ub)
                              - cost_w * double(nclb) * inv_B - 0.002 * (double(nE) * 1e-3 + rem_E_lb)
                              - bp_ - 5.0 * double(niv);
                    cands.push_back({si, u, nclb, nG, nE, niv, sc, nremS, nremR, stt.hv ^ zh[u]});
                }
            }
            if (cands.empty()) { completed = false; break; }

            int keep = min<int>(int(cands.size()), eW * 3);
            if (int(cands.size()) > keep) {
                std::partial_sort(cands.begin(), cands.begin() + keep, cands.end(),
                                  [](const BCand& a, const BCand& b) { return a.sc > b.sc; });
                cands.resize(std::size_t(keep));
            } else {
                sort(cands.begin(), cands.end(), [](const BCand& a, const BCand& b) { return a.sc > b.sc; });
            }

            nb.clear();
            std::array<uint8_t, 502> lc; lc.fill(0);
            ++hts;
            int dcap = max(3, eW / 24);
            auto push_c = [&](const BCand& c, bool div) -> bool {
                if (div && lc[c.u] >= dcap) return false;
                u64 key = (c.nh ^ (u64(c.u) * 0x9E3779B97F4A7C15ULL)) | 1ULL;
                u32 h = u32((key ^ (key >> 33U)) & 2047ULL);
                while (htt[h] == hts) { if (htk[h] == key) return false; h = (h + 1U) & 2047U; }
                htt[h] = hts; htk[h] = key; ++lc[c.u];
                int idx = int(nb.size());
                nb.push_back(cb[c.si]);
                BState& ns = nb.back();
                int u = c.u;
                ns.pl[u >> 6] |= (1ULL << (u & 63));
                ns.rd[u >> 6] &= ~(1ULL << (u & 63));
                --ns.rR[clamp(Rb[u], 1, N)];
                if (has_dag) for (int v : adj[u]) if (--ns.idg[v] == 0) ns.rd[v >> 6] |= (1ULL << (v & 63));
                ns.last = int16_t(u); ns.c_lb = c.clb; ns.G = c.nG; ns.E = c.nE; ns.iv = c.niv; ns.hv = c.nh;
                ns.remS = c.nremS; ns.remR = c.nremR;
                bp[k * W + idx] = c.si; bn[k * W + idx] = int16_t(u);
                return true;
            };
            for (const auto& c : cands) { if (int(nb.size()) >= eW) break; push_c(c, true); }
            if (int(nb.size()) < eW) for (const auto& c : cands) { if (int(nb.size()) >= eW) break; push_c(c, false); }
            cb.swap(nb);
        }
        (void)t0_cpu;"""

    s = must_replace(s, old_beam, new_beam, "arch3_beam")
    (OUT_DIR / "v14_sol_arch3.cpp").write_text(wrap_standalone(s), encoding="utf-8")
    print("Wrote v14_sol_arch3.cpp")


if __name__ == "__main__":
    build_arch1()
    build_arch2()
    build_arch3()
    print("All 4 variant sources generated cleanly!")
