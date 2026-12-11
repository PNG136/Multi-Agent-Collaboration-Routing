#!/usr/bin/env python3
"""
V10 Arm 2a-Deep Controlled Measurement (Strictly 1-worker, ~55s):
Test finer chain contraction (q in {0.45, 0.55, 0.65}, L in {3, 4}), slack-preserving gluing,
cost-aware edge score (ew - Smith inversion), and 2-stage multi-scale CWDP cascade
on the EXACT SAME final v09 tour.
"""

import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"

TESTS_8 = [
    ("test_03_gain_n360.in", "gain", ROOT / "tests/generated/test_03_gain_n360.in"),
    ("test_05_gain_n500.in", "gain", ROOT / "tests/generated/test_05_gain_n500.in"),
    ("test_15_risk_n500.in", "risk", ROOT / "tests/generated/test_15_risk_n500.in"),
    ("test_22_mixed_n340.in", "mixed", ROOT / "tests/generated/test_22_mixed_n340.in"),
    ("test_08_tight_budget_n350.in", "tight_budget", ROOT / "tests/generated/test_08_tight_budget_n350.in"),
    ("test_19_dense_dag_n430.in", "dense_dag", ROOT / "tests/generated/test_19_dense_dag_n430.in"),
    ("stress_02_sparse_n350.in", "sparse_path", ROOT / "scripts/analysis/stress_tests/stress_02_sparse_n350.in"),
    ("stress_08_heavytail_n500.in", "heavy_tail", ROOT / "scripts/analysis/stress_tests/stress_08_heavytail_n500.in"),
]

EXTRA_METHODS = r"""
    double calc_pts(const EvalMetrics& m) const noexcept {
        double U = Q_sum + 100.0 * double(N - 1);
        double q = (U > 0.0) ? ((Q_sum + double(m.G_int) * 1e-3) / U) : 1.0;
        return 100.0 * q * std::exp(-double(m.cost) * inv_B) * std::exp(-double(m.E_int) * 2e-6);
    }

    struct ChainGraph {
        int M = 0;
        std::vector<Vi> nodes;
        Vi head, tail, len, cL, cR;
        std::vector<i64> cO, cP;
        std::vector<Bs> raw_anc, raw_set, c_anc;
    };

    inline double edge_glue_score(int u, int v, double iqg, bool cost_aware) const noexcept {
        double w = ew(u, v, iqg);
        if (cost_aware) {
            i64 dc = O_[u] * Pi_[v] - O_[v] * Pi_[u];
            if (dc > 0) w -= double(dc) * inv_B;
        }
        return w;
    }

    ChainGraph build_chains_v2(const Vi& pi, const EvalMetrics& cur, double tau_q, int max_clen, int min_slack, bool cost_aware) const {
        ChainGraph cg;
        double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);
        int m = N - 1;
        double tau = -1e100;
        if (m > 0) {
            std::vector<double> ws(m);
            for (int k = 1; k < N; ++k) ws[k - 1] = edge_glue_score(pi[k], pi[k + 1], iqg, cost_aware);
            int qi = clamp(int(std::floor(tau_q * double(m))), 0, m - 1);
            std::nth_element(ws.begin(), ws.begin() + qi, ws.end());
            tau = ws[qi];
        }
        int pos = 1;
        while (pos <= N) {
            int r = pos;
            int cl = L[pi[pos]], cr = Rb[pi[pos]];
            while (r < N && (r - pos + 1) < max_clen && edge_glue_score(pi[r], pi[r + 1], iqg, cost_aware) > tau) {
                int nx = pi[r + 1], off = (r + 1) - pos;
                int ncl = max(cl, L[nx] - off), ncr = min(cr, Rb[nx] - off);
                if (min_slack > 0 && (ncr - ncl) < min_slack && (cr - cl) >= min_slack) break;
                cl = ncl; cr = ncr;
                ++r;
            }
            Vi nd;
            nd.reserve(r - pos + 1);
            i64 so = 0, sp = 0;
            Bs ra, rs;
            for (int t = pos; t <= r; ++t) {
                int u = pi[t];
                nd.push_back(u);
                so += O_[u];
                sp += Pi_[u];
                if (has_dag) { ra |= anc[u]; rs.set(u); }
            }
            cg.head.push_back(nd.front());
            cg.tail.push_back(nd.back());
            cg.len.push_back(int(nd.size()));
            cg.cL.push_back(cl);
            cg.cR.push_back(cr);
            cg.cO.push_back(so);
            cg.cP.push_back(sp);
            cg.raw_anc.push_back(ra);
            cg.raw_set.push_back(rs);
            cg.nodes.push_back(std::move(nd));
            pos = r + 1;
        }
        cg.M = int(cg.nodes.size());
        cg.c_anc.assign(cg.M, Bs());
        if (has_dag) {
            for (int i = 0; i < cg.M; ++i) {
                for (int j = 0; j < i; ++j) {
                    if ((cg.raw_anc[i] & cg.raw_set[j]).any()) {
                        cg.c_anc[i].set(j);
                        cg.c_anc[i] |= cg.c_anc[j];
                    }
                }
            }
        }
        return cg;
    }

    int run_cwdp_stage(Vi& pi, EvalMetrics& cur, double tau_q, int max_clen, int req_K, int min_slack, bool cost_aware, double max_sec, int& out_M) const {
        const auto t0 = std::chrono::steady_clock::now();
        auto loc_elap = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
        ChainGraph cg = build_chains_v2(pi, cur, tau_q, max_clen, min_slack, cost_aware);
        int M = cg.M; out_M = M;
        if (M < 2) return 0;
        int K = min(M, min(14, req_K));
        int step = max(1, (K >= 14) ? 5 : 4);
        Vi c_ord(M); for (int i = 0; i < M; ++i) c_ord[i] = i;

        std::vector<i64> pT(N + 2, 0), mT(1 << K, 0);
        Vi mLen(1 << K, 0);
        { i64 t = data.L0; for (int k = 1; k <= N; ++k) { pT[k] = t; t += O_[pi[k]]; } }

        int full = (1 << K) - 1;
        std::vector<double> dp((1 << K) * K, -1e100);
        std::vector<int8_t> par((1 << K) * K, -1);
        const u32* sr = SR.data();
        const int last_w = M - K;
        int imps = 0;

        for (int pass = 0; pass < 2 && loc_elap() < max_sec; ++pass) {
            bool any_imp = false;
            Vi c_start(M + 1, 1);
            for (int i = 0; i < M; ++i) c_start[i + 1] = c_start[i] + cg.len[c_ord[i]];

            for (int w = 0; w <= last_w; ) {
                if (loc_elap() >= max_sec) break;
                int cid[14], am[14] = {0};
                int real_p0 = c_start[w];
                int real_len = c_start[w + K] - real_p0;
                for (int i = 0; i < K; ++i) cid[i] = c_ord[w + i];
                if (has_dag) {
                    for (int i = 0; i < K; ++i)
                        for (int j = 0; j < K; ++j)
                            if (i != j && cg.c_anc[cid[i]].test(cid[j])) am[i] |= (1 << j);
                }

                i64 Tp = pT[real_p0], cwc = 0, tt = Tp;
                for (int i = 0; i < K; ++i) { cwc += cg.cP[cid[i]] * tt; tt += cg.cO[cid[i]]; }
                i64 mwc = cwc + (data.B - cur.cost);
                int pnd = pi[real_p0 - 1], nnd = (real_p0 + real_len <= N) ? pi[real_p0 + real_len] : 0;
                double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);

                double we[14][14], wp[14], wn[14];
                for (int i = 0; i < K; ++i) {
                    wp[i] = pnd ? ew(pnd, cg.head[cid[i]], iqg) : 0.0;
                    wn[i] = nnd ? ew(cg.tail[cid[i]], nnd, iqg) : 0.0;
                    for (int j = 0; j < K; ++j) we[i][j] = (i == j) ? 0.0 : ew(cg.tail[cid[i]], cg.head[cid[j]], iqg);
                }
                mT[0] = Tp; mLen[0] = 0;
                for (int m = 1; m <= full; ++m) {
                    int b = __builtin_ctz(unsigned(m)), pm = m ^ (1 << b);
                    mT[m] = mT[pm] + cg.cO[cid[b]];
                    mLen[m] = mLen[pm] + cg.len[cid[b]];
                }

                auto solve_l = [&](double mult, int ord[14], i64& nwc) -> bool {
                    if (loc_elap() >= max_sec) return false;
                    double lam = mult * inv_B;
                    fill(dp.begin(), dp.end(), -1e100);
                    for (int i = 0; i < K; ++i) {
                        int c = cid[i];
                        if (am[i] == 0 && cg.cL[c] <= real_p0 && real_p0 <= cg.cR[c]) {
                            dp[(1 << i) * K + i] = wp[i] - double(cg.cP[c] * Tp) * lam;
                            par[(1 << i) * K + i] = -1;
                        }
                    }
                    for (int m = 1; m < full; ++m) {
                        if ((m & 1023) == 0 && loc_elap() >= max_sec) return false;
                        int bm_ = m * K; bool rch = false;
                        for (int l = 0; l < K; ++l) if (dp[bm_ + l] > -1e90) { rch = true; break; }
                        if (!rch) continue;
                        int pn = real_p0 + mLen[m]; i64 Tn = mT[m];
                        for (int rem = full ^ m; rem; ) {
                            int nx = __builtin_ctz(unsigned(rem)); rem ^= (1 << nx);
                            int c = cid[nx];
                            if ((am[nx] & m) != am[nx] || pn < cg.cL[c] || pn > cg.cR[c]) continue;
                            double cv = double(cg.cP[c] * Tn) * lam, bv = -1e100;
                            int8_t bl = -1;
                            for (int mm = m; mm; ) {
                                int ls = __builtin_ctz(unsigned(mm)); mm ^= (1 << ls);
                                double pv = dp[bm_ + ls]; if (pv <= -1e90) continue;
                                double v = pv + we[ls][nx] - cv; if (v > bv) { bv = v; bl = int8_t(ls); }
                            }
                            if (bl >= 0) { int idx = (m | (1 << nx)) * K + nx; if (bv > dp[idx]) { dp[idx] = bv; par[idx] = bl; } }
                        }
                    }
                    double be = -1e100; int bl = -1;
                    for (int l = 0; l < K; ++l) if (dp[full * K + l] > -1e90 && dp[full * K + l] + wn[l] > be) { be = dp[full * K + l] + wn[l]; bl = l; }
                    if (bl < 0) return false;
                    int cm = full, cl = bl;
                    for (int i = K - 1; i >= 0; --i) { ord[i] = cl; int8_t pv = par[cm * K + cl]; cm ^= (1 << cl); cl = int(pv); }
                    nwc = 0; i64 t = Tp;
                    for (int i = 0; i < K; ++i) { int c = cid[ord[i]]; nwc += cg.cP[c] * t; t += cg.cO[c]; }
                    return true;
                };

                i64 oG = 0, oE = 0;
                if (pnd) { u32 pk = sr[pnd * st + cg.head[cid[0]]]; oG += i64(pk >> 10U); oE += i64(pk & 1023U); }
                for (int i = 0; i + 1 < K; ++i) { u32 pk = sr[cg.tail[cid[i]] * st + cg.head[cid[i + 1]]]; oG += i64(pk >> 10U); oE += i64(pk & 1023U); }
                if (nnd) { u32 pk = sr[cg.tail[cid[K - 1]] * st + nnd]; oG += i64(pk >> 10U); oE += i64(pk & 1023U); }

                auto ev_o = [&](const int ord[14], i64 nwc, i64& tc, i64& tg, i64& te) {
                    i64 nG = 0, nE = 0;
                    if (pnd) { u32 pk = sr[pnd * st + cg.head[cid[ord[0]]]]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                    for (int i = 0; i + 1 < K; ++i) { u32 pk = sr[cg.tail[cid[ord[i]]] * st + cg.head[cid[ord[i + 1]]]]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                    if (nnd) { u32 pk = sr[cg.tail[cid[ord[K - 1]]] * st + nnd]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                    tc = cur.cost + (nwc - cwc); tg = cur.G_int + (nG - oG); te = cur.E_int + (nE - oE);
                    return calc_F(tc, tg, te);
                };

                auto cmt = [&](const int ord[14], i64 nwc) {
                    i64 tc = 0, tg = 0, te = 0; double nF = ev_o(ord, nwc, tc, tg, te);
                    if (tc <= data.B && nF > cur.F + 1e-13) {
                        int ncid[14]; for (int i = 0; i < K; ++i) ncid[i] = cid[ord[i]];
                        for (int i = 0; i < K; ++i) c_ord[w + i] = ncid[i];
                        int pp = real_p0;
                        for (int i = 0; i < K; ++i) { c_start[w + i] = pp; for (int u : cg.nodes[ncid[i]]) pi[pp++] = u; }
                        c_start[w + K] = pp;
                        i64 t = Tp; for (int k = real_p0; k < real_p0 + real_len; ++k) { pT[k] = t; t += O_[pi[k]]; }
                        cur.cost = tc; cur.G_int = tg; cur.E_int = te; cur.F = nF;
                        any_imp = true; ++imps;
                    }
                };

                int ord[14], bord[14]; i64 nwc = 0, bnwc = 0;
                if (solve_l(1.0, ord, nwc)) {
                    if (nwc <= mwc) cmt(ord, nwc);
                    else {
                        double lo = 1.0, hi = 2.0, bf = -1e100; bool fd = false;
                        while (hi <= 512.0 && loc_elap() < max_sec) {
                            if (!solve_l(hi, ord, nwc)) break;
                            if (nwc <= mwc) {
                                i64 c1 = 0, g1 = 0, e1 = 0; bf = ev_o(ord, nwc, c1, g1, e1); bnwc = nwc;
                                for (int i = 0; i < K; ++i) bord[i] = ord[i];
                                fd = true; break;
                            }
                            lo = hi; hi *= 4.0;
                        }
                        if (fd) {
                            for (int bi = 0; bi < 3 && loc_elap() < max_sec; ++bi) {
                                double mid = std::sqrt(lo * hi);
                                if (!solve_l(mid, ord, nwc)) break;
                                if (nwc <= mwc) {
                                    hi = mid; i64 c1 = 0, g1 = 0, e1 = 0; double f = ev_o(ord, nwc, c1, g1, e1);
                                    if (f > bf) { bf = f; bnwc = nwc; for (int i = 0; i < K; ++i) bord[i] = ord[i]; }
                                } else lo = mid;
                            }
                            cmt(bord, bnwc);
                        }
                    }
                }
                if (w == last_w) break;
                w = min(last_w, w + step);
            }
            if (!any_imp) break;
        }
        return imps;
    }

    void quick_polish_ctrl(Vi& pi, EvalMetrics& cur) const {
        StateAux aux; aux.init(pi, O_, Pi_, N);
        i64 B = data.B; bool imp = true;
        auto t_rot = [&](int i, int j, int k) noexcept -> bool {
            if (!(0 <= i && i < j && j < k && k <= N)) return false;
            i64 dC = rot_dC(aux, i, j, k);
            if (cur.cost + dC > B) return false;
            i64 dG = 0, dE = 0; rot_dGE(pi, i, j, k, dG, dE);
            double nF = calc_F(cur.cost + dC, cur.G_int + dG, cur.E_int + dE);
            if (nF <= cur.F + 1e-13 || !feas_rot(pi, i, j, k)) return false;
            aux.apply_rot(pi, i, j, k, O_, Pi_);
            cur.cost += dC; cur.G_int += dG; cur.E_int += dE; cur.F = nF;
            imp = true; return true;
        };
        auto t_ins = [&](int a, int b) noexcept -> bool {
            if (a == b || b < 1 || b > N) return false;
            return (a < b) ? t_rot(a - 1, a, b) : t_rot(b - 1, a - 1, a);
        };
        for (int sw = 0; imp && sw < 3; ++sw) {
            imp = false;
            for (int k = 1; k < N; ++k) t_rot(k - 1, k, k + 1);
            for (int u = 1; u <= N; ++u) if (L[u] < Rb[u]) {
                for (int v : cand_out[u]) { int a = aux.pos[u], p = aux.pos[v]; if (a != p - 1) { int b = (a < p) ? (p - 1) : p; if (t_ins(a, b)) break; } }
                for (int v : cand_in[u]) { int a = aux.pos[u], p = aux.pos[v]; if (a != p + 1) { int b = (a < p) ? p : (p + 1); if (t_ins(a, b)) break; } }
            }
            for (int i = 1; i <= N - 2; ++i) {
                int u1 = pi[i], u2 = pi[i + 1]; bool mv = false;
                for (int v2 : cand_out[u1]) {
                    int j = aux.pos[v2] - 1; if (j <= i || j >= N) continue;
                    int v1 = pi[j];
                    for (int w1 : cand_in[u2]) { int k = aux.pos[w1]; if (k > j && t_rot(i, j, k)) { mv = true; break; } }
                    if (mv) break;
                    for (int w2 : cand_out[v1]) { int k = aux.pos[w2] - 1; if (k > j && t_rot(i, j, k)) { mv = true; break; } }
                    if (mv) break;
                }
            }
        }
        cur = eval_ex(pi);
    }
"""


def build():
    hpp = ANALYSIS / "v10_arm2a_deep_solver.hpp"
    drv = ANALYSIS / "v10_arm2a_deep_driver.cpp"
    exe = ANALYSIS / "v10_arm2a_deep.exe"

    code = (ROOT / "src" / "solver.hpp").read_text(encoding="utf-8")
    anchor = "        return false;\n    }\n};"
    assert anchor in code
    code = code.replace(anchor, "        return false;\n    }\n" + EXTRA_METHODS + "};", 1)

    hook_anchor = "    Vi ans(data.N);\n    for (int k = 1; k <= data.N; ++k) ans[k - 1] = bpi[k];\n    return ans;"
    assert hook_anchor in code
    hook_code = r"""
    double v09_pts = ctx.calc_pts(bm);
    std::fprintf(stderr, "V09_BASE pts=%.6f\n", v09_pts);
    struct Cfg { const char* name; double tq; int ml; int K; int msl; bool ca; bool casc; };
    Cfg cfgs[] = {
        {"Q45_L4_K13",       0.45, 4, 13, 0, false, false},
        {"Q55_L4_K13",       0.55, 4, 13, 0, false, false},
        {"Q65_L3_K13",       0.65, 3, 13, 0, false, false},
        {"Q45_L4_K13_SL4",   0.45, 4, 13, 4, false, false},
        {"Q45_L4_K13_CA",    0.45, 4, 13, 0, true,  false},
        {"Q35_L6_K13_CA",    0.35, 6, 13, 0, true,  false},
        {"CASC_35_55_K13",   0.35, 6, 13, 0, false, true},
        {"CASC_35_55_CA",    0.35, 6, 13, 0, true,  true},
    };
    for (const auto& c : cfgs) {
        Vi pi = bpi; EvalMetrics cur = ctx.eval_ex(pi);
        const auto t0 = std::chrono::steady_clock::now();
        int M = 0, imps = 0;
        if (!c.casc) {
            imps = ctx.run_cwdp_stage(pi, cur, c.tq, c.ml, c.K, c.msl, c.ca, 0.30, M);
        } else {
            int M1 = 0, M2 = 0;
            imps += ctx.run_cwdp_stage(pi, cur, 0.25, 6, 13, 0, c.ca, 0.12, M1);
            imps += ctx.run_cwdp_stage(pi, cur, 0.45, 4, 13, 0, c.ca, 0.15, M2);
            imps += ctx.run_cwdp_stage(pi, cur, 0.60, 3, 13, 0, c.ca, 0.15, M);
        }
        double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        EvalMetrics ex = ctx.eval_ex(pi);
        bool ok = ctx.verify_valid(pi) && ex.cost <= data.B;
        double dpts = ok ? (ctx.calc_pts(ex) - v09_pts) : -999.0;
        double dpts_pol = dpts;
        if (ok && imps > 0) {
            ctx.quick_polish_ctrl(pi, ex);
            if (ctx.verify_valid(pi) && ex.cost <= data.B) dpts_pol = max(dpts, ctx.calc_pts(ex) - v09_pts);
        }
        std::fprintf(stderr, "CFG %s M=%d imps=%d dpts=%+.6f dpts_pol=%+.6f ms=%.1f valid=%d\n",
                     c.name, M, imps, dpts, dpts_pol, ms, int(ok));
    }
    Vi ans(data.N);
    for (int k = 1; k <= data.N; ++k) ans[k - 1] = bpi[k];
    return ans;
"""
    code = code.replace(hook_anchor, hook_code, 1)
    hpp.write_text(code, encoding="utf-8")
    drv.write_text(
        '#include <vector>\n#include "input.hpp"\n#include "output.hpp"\n#include "v10_arm2a_deep_solver.hpp"\n'
        'int main() {\n    const ProblemData data = read_input();\n'
        '    const std::vector<int> order = solve(data);\n    write_output(order);\n    return 0;\n}\n',
        encoding="utf-8",
    )
    r = subprocess.run(
        ["g++", "-O2", "-std=c++17", "-I", str(ROOT / "src"), "-I", str(ANALYSIS), str(drv), "-o", str(exe)],
        capture_output=True, text=True,
    )
    if r.returncode != 0:
        raise RuntimeError(f"Compile failed:\n{r.stderr}")
    return exe


def main():
    exe = build()
    agg = {}
    rows = []
    print(f"Running Arm 2a-Deep on {len(TESTS_8)} tests (1-worker)", flush=True)
    for tname, fam, tpath in TESTS_8:
        print(f"\n--- {tname} ({fam}) ---", flush=True)
        with open(tpath, "rb") as fin:
            proc = subprocess.Popen([str(exe)], stdin=fin, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            _, err_b = proc.communicate(timeout=40.0)
        if proc.returncode != 0:
            raise RuntimeError(f"Failed on {tname}")
        row = {"file": tname, "family": fam, "cfgs": {}}
        for ln in err_b.decode("utf-8", errors="replace").splitlines():
            print("  " + ln, flush=True)
            if ln.startswith("CFG "):
                toks = ln.split()
                cname = toks[1]
                kv = dict(p.split("=") for p in toks[2:])
                rec = {
                    "M": int(kv["M"]), "imps": int(kv["imps"]),
                    "dpts": float(kv["dpts"]), "dpts_pol": float(kv["dpts_pol"]),
                    "ms": float(kv["ms"]), "valid": bool(int(kv["valid"])),
                }
                row["cfgs"][cname] = rec
                a = agg.setdefault(cname, {"dpts": 0.0, "dpts_pol": 0.0, "imps": 0, "wins": 0, "ms": 0.0, "M": 0, "all_valid": True})
                a["dpts"] += rec["dpts"]; a["dpts_pol"] += rec["dpts_pol"]
                a["imps"] += rec["imps"]; a["wins"] += 1 if rec["dpts"] > 1e-9 else 0
                a["ms"] += rec["ms"]; a["M"] += rec["M"]; a["all_valid"] = a["all_valid"] and rec["valid"]
        rows.append(row)

    print("\n=== ARM 2a-DEEP CONTROLLED SUMMARY (8 tests) ===")
    n = len(TESTS_8)
    for cname, a in agg.items():
        print(
            f"{cname:16s}: sum_dpts={a['dpts']:+.6f}  sum_dpts+pol={a['dpts_pol']:+.6f}  "
            f"wins={a['wins']}/{n}  tot_imps={a['imps']:3d}  avg_M={a['M']/n:5.1f}  "
            f"avg_ms={a['ms']/n:5.1f}  valid={a['all_valid']}"
        )
    (ANALYSIS / "v10_probe_arm2a_deep.json").write_text(json.dumps({"rows": rows, "summary": agg}, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
