#!/usr/bin/env python3
"""
V10 Arm 2b Equal-Time (4.65s) Measurement (Strictly 1-worker interleaved vs v09_base):
Compare v09_base vs two equal-time integrations of Multi-Scale Chain-Contracted WDP (CASC_CWDP):
  1. cwdp_tail: SA->4.24s (unchanged), polish + wdp(14,0.12s) + polish + CASC_CWDP(0.11s) + polish + eject25 + TailReheat
  2. cwdp_416 : SA->4.16s, polish + wdp(14,0.12s) + polish + CASC_CWDP(0.12s) + polish + eject25 + TailReheat + final cwdp
Does NOT touch src/ or submit/.
"""

import json
import os
import subprocess
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")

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

CWDP_METHOD = r"""
    bool cwdp_stage(Vi& bpi, EvalMetrics& bm, double tau_q, int max_clen, int req_K, double max_sec) const {
        double sw_end = min(TL, elap() + max_sec);
        if (N < 4 || mov.empty() || elap() >= sw_end) return false;
        Vi pi = bpi;
        EvalMetrics cur = eval_ex(pi);
        if (cur.cost > data.B) return false;

        double iqg = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);
        int m_e = N - 1;
        std::vector<double> ws(m_e);
        for (int k = 1; k < N; ++k) ws[k - 1] = ew(pi[k], pi[k + 1], iqg);
        int qi = clamp(int(std::floor(tau_q * double(m_e))), 0, m_e - 1);
        std::nth_element(ws.begin(), ws.begin() + qi, ws.end());
        double tau = ws[qi];

        std::vector<Vi> cnodes;
        Vi chead, ctail, clen, cL, cR;
        std::vector<i64> cO, cP;
        std::vector<Bs> raw_anc, raw_set;
        for (int pos = 1; pos <= N; ) {
            int r = pos;
            while (r < N && (r - pos + 1) < max_clen && ew(pi[r], pi[r + 1], iqg) > tau) ++r;
            Vi nd; nd.reserve(r - pos + 1);
            i64 so = 0, sp = 0; int cl = 1, cr = N; Bs ra, rs;
            for (int t = pos; t <= r; ++t) {
                int u = pi[t], off = t - pos;
                nd.push_back(u); so += O_[u]; sp += Pi_[u];
                cl = max(cl, L[u] - off); cr = min(cr, Rb[u] - off);
                if (has_dag) { ra |= anc[u]; rs.set(u); }
            }
            chead.push_back(nd.front()); ctail.push_back(nd.back()); clen.push_back(int(nd.size()));
            cL.push_back(cl); cR.push_back(cr); cO.push_back(so); cP.push_back(sp);
            raw_anc.push_back(ra); raw_set.push_back(rs); cnodes.push_back(std::move(nd));
            pos = r + 1;
        }
        int M = int(cnodes.size());
        if (M < 2 || elap() >= sw_end) return false;

        std::vector<Bs> c_anc(M);
        if (has_dag) {
            for (int i = 0; i < M; ++i)
                for (int j = 0; j < i; ++j)
                    if ((raw_anc[i] & raw_set[j]).any()) { c_anc[i].set(j); c_anc[i] |= c_anc[j]; }
        }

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
        bool improved = false;

        for (int pass = 0; pass < 2 && elap() < sw_end; ++pass) {
            bool any_imp = false;
            Vi c_start(M + 1, 1);
            for (int i = 0; i < M; ++i) c_start[i + 1] = c_start[i] + clen[c_ord[i]];

            for (int w = 0; w <= last_w; ) {
                if (elap() >= sw_end) break;
                int cid[14], am[14] = {0};
                int real_p0 = c_start[w], real_len = c_start[w + K] - real_p0;
                for (int i = 0; i < K; ++i) cid[i] = c_ord[w + i];
                if (has_dag) {
                    for (int i = 0; i < K; ++i)
                        for (int j = 0; j < K; ++j)
                            if (i != j && c_anc[cid[i]].test(cid[j])) am[i] |= (1 << j);
                }

                i64 Tp = pT[real_p0], cwc = 0, tt = Tp;
                for (int i = 0; i < K; ++i) { cwc += cP[cid[i]] * tt; tt += cO[cid[i]]; }
                i64 mwc = cwc + (data.B - cur.cost);
                int pnd = pi[real_p0 - 1], nnd = (real_p0 + real_len <= N) ? pi[real_p0 + real_len] : 0;
                double iqg2 = 1.0 / max(10.0, Q_sum + double(cur.G_int) * 1e-3);

                double we[14][14], wp[14], wn[14];
                for (int i = 0; i < K; ++i) {
                    wp[i] = pnd ? ew(pnd, chead[cid[i]], iqg2) : 0.0;
                    wn[i] = nnd ? ew(ctail[cid[i]], nnd, iqg2) : 0.0;
                    for (int j = 0; j < K; ++j) we[i][j] = (i == j) ? 0.0 : ew(ctail[cid[i]], chead[cid[j]], iqg2);
                }
                mT[0] = Tp; mLen[0] = 0;
                for (int m = 1; m <= full; ++m) {
                    int b = __builtin_ctz(unsigned(m)), pm = m ^ (1 << b);
                    mT[m] = mT[pm] + cO[cid[b]];
                    mLen[m] = mLen[pm] + clen[cid[b]];
                }

                auto solve_l = [&](double mult, int ord[14], i64& nwc) -> bool {
                    if (elap() >= sw_end) return false;
                    double lam = mult * inv_B;
                    fill(dp.begin(), dp.end(), -1e100);
                    for (int i = 0; i < K; ++i) {
                        int c = cid[i];
                        if (am[i] == 0 && cL[c] <= real_p0 && real_p0 <= cR[c]) {
                            dp[(1 << i) * K + i] = wp[i] - double(cP[c] * Tp) * lam;
                            par[(1 << i) * K + i] = -1;
                        }
                    }
                    for (int m = 1; m < full; ++m) {
                        if ((m & 1023) == 0 && elap() >= sw_end) return false;
                        int bm_ = m * K; bool rch = false;
                        for (int l = 0; l < K; ++l) if (dp[bm_ + l] > -1e90) { rch = true; break; }
                        if (!rch) continue;
                        int pn = real_p0 + mLen[m]; i64 Tn = mT[m];
                        for (int rem = full ^ m; rem; ) {
                            int nx = __builtin_ctz(unsigned(rem)); rem ^= (1 << nx);
                            int c = cid[nx];
                            if ((am[nx] & m) != am[nx] || pn < cL[c] || pn > cR[c]) continue;
                            double cv = double(cP[c] * Tn) * lam, bv = -1e100;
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
                    for (int i = 0; i < K; ++i) { int c = cid[ord[i]]; nwc += cP[c] * t; t += cO[c]; }
                    return true;
                };

                i64 oG = 0, oE = 0;
                if (pnd) { u32 pk = sr[pnd * st + chead[cid[0]]]; oG += i64(pk >> 10U); oE += i64(pk & 1023U); }
                for (int i = 0; i + 1 < K; ++i) { u32 pk = sr[ctail[cid[i]] * st + chead[cid[i + 1]]]; oG += i64(pk >> 10U); oE += i64(pk & 1023U); }
                if (nnd) { u32 pk = sr[ctail[cid[K - 1]] * st + nnd]; oG += i64(pk >> 10U); oE += i64(pk & 1023U); }

                auto ev_o = [&](const int ord[14], i64 nwc, i64& tc, i64& tg, i64& te) {
                    i64 nG = 0, nE = 0;
                    if (pnd) { u32 pk = sr[pnd * st + chead[cid[ord[0]]]]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                    for (int i = 0; i + 1 < K; ++i) { u32 pk = sr[ctail[cid[ord[i]]] * st + chead[cid[ord[i + 1]]]]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                    if (nnd) { u32 pk = sr[ctail[cid[ord[K - 1]]] * st + nnd]; nG += i64(pk >> 10U); nE += i64(pk & 1023U); }
                    tc = cur.cost + (nwc - cwc); tg = cur.G_int + (nG - oG); te = cur.E_int + (nE - oE);
                    return calc_F(tc, tg, te);
                };

                auto cmt = [&](const int ord[14], i64 nwc) {
                    i64 tc = 0, tg = 0, te = 0; double nF = ev_o(ord, nwc, tc, tg, te);
                    if (tc <= data.B && nF > cur.F + 1e-13) {
                        int ncid[14]; for (int i = 0; i < K; ++i) ncid[i] = cid[ord[i]];
                        for (int i = 0; i < K; ++i) c_ord[w + i] = ncid[i];
                        int pp = real_p0;
                        for (int i = 0; i < K; ++i) { c_start[w + i] = pp; for (int u : cnodes[ncid[i]]) pi[pp++] = u; }
                        c_start[w + K] = pp;
                        i64 t = Tp; for (int k = real_p0; k < real_p0 + real_len; ++k) { pT[k] = t; t += O_[pi[k]]; }
                        cur.cost = tc; cur.G_int = tg; cur.E_int = te; cur.F = nF;
                        any_imp = true; improved = true;
                    }
                };

                int ord[14], bord[14]; i64 nwc = 0, bnwc = 0;
                if (solve_l(1.0, ord, nwc)) {
                    if (nwc <= mwc) cmt(ord, nwc);
                    else {
                        double lo = 1.0, hi = 2.0, bf = -1e100; bool fd = false;
                        while (hi <= 512.0 && elap() < sw_end) {
                            if (!solve_l(hi, ord, nwc)) break;
                            if (nwc <= mwc) {
                                i64 c1 = 0, g1 = 0, e1 = 0; bf = ev_o(ord, nwc, c1, g1, e1); bnwc = nwc;
                                for (int i = 0; i < K; ++i) bord[i] = ord[i];
                                fd = true; break;
                            }
                            lo = hi; hi *= 4.0;
                        }
                        if (fd) {
                            for (int bi = 0; bi < 3 && elap() < sw_end; ++bi) {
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
        if (improved) {
            EvalMetrics ex = eval_ex(pi);
            if (ex.cost <= data.B && ex.F > bm.F && verify_valid(pi)) { bm = ex; bpi = std::move(pi); return true; }
        }
        return false;
    }

    bool cwdp_cascade(Vi& bpi, EvalMetrics& bm, double max_sec) const {
        double dl = min(TL, elap() + max_sec);
        bool any = false;
        const double qs[3] = {0.25, 0.45, 0.60};
        const int ls[3] = {6, 4, 3};
        for (int s = 0; s < 3; ++s) {
            double rem = dl - elap();
            if (rem <= 0.01) break;
            if (cwdp_stage(bpi, bm, qs[s], ls[s], 13, min(rem, max_sec * 0.45))) any = true;
        }
        return any;
    }
"""


def build_arm2b():
    base_exe = ANALYSIS / "v10_base_v09.exe"
    hpp = ANALYSIS / "v10_arm2b_solver.hpp"
    drv = ANALYSIS / "v10_arm2b_driver.cpp"
    exe = ANALYSIS / "v10_arm2b.exe"

    code = (ROOT / "src" / "solver.hpp").read_text(encoding="utf-8")
    code = code.replace("#include <cstdio>", "#include <cstdio>\n#include <cstdlib>", 1)
    anchor = "        return false;\n    }\n};"
    assert anchor in code
    code = code.replace(anchor, "        return false;\n    }\n" + CWDP_METHOD + "};", 1)

    old_tail = """            // Phase 2: Direct Single Uninterrupted Deep SA to 4.24s (No Short Tournament)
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
    assert old_tail in code

    new_tail = """            const char* ms = std::getenv("V10_ARM2B");
            int mode = (ms && *ms) ? std::atoi(ms) : 1;
            double sa_end = (mode == 2) ? 4.16 : 4.24;
            if (ctx.elap() < sa_end - 0.05) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, sa_end, true, 0.42, 0.0045);
            }
            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 14, 0.12);
            ctx.polish(bpi, bm);
            if (ctx.cwdp_cascade(bpi, bm, (mode == 2) ? 0.12 : 0.10)) ctx.polish(bpi, bm);
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);

            if (TL - ctx.elap() > 0.12) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.08, true, 0.16, 0.003);
                ctx.polish(bpi, bm);
                double re = TL - ctx.elap();
                if (re > 0.03) {
                    if (ctx.cwdp_stage(bpi, bm, 0.45, 4, 13, min(0.05, re * 0.6))) ctx.polish(bpi, bm);
                    double re2 = TL - ctx.elap();
                    if (re2 > 0.02) ctx.wdp(bpi, bm, 14, min(0.06, re2));
                }
            }"""
    code = code.replace(old_tail, new_tail, 1)
    hpp.write_text(code, encoding="utf-8")
    drv.write_text(
        '#include <vector>\n#include "input.hpp"\n#include "output.hpp"\n#include "v10_arm2b_solver.hpp"\n'
        'int main() {\n    const ProblemData data = read_input();\n'
        '    const std::vector<int> order = solve(data);\n    write_output(order);\n    return 0;\n}\n',
        encoding="utf-8",
    )
    r = subprocess.run(
        ["g++", "-O2", "-std=c++17", "-I", str(ROOT / "src"), "-I", str(ANALYSIS), str(drv), "-o", str(exe)],
        capture_output=True, text=True,
    )
    if r.returncode != 0:
        raise RuntimeError(f"Arm2b compile failed:\n{r.stderr}")
    return base_exe, exe


def run_one(exe: Path, test_path: Path, env_extra=None):
    env = os.environ.copy()
    if env_extra:
        env.update(env_extra)
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        out_path = Path(tf.name)
    try:
        t0 = time.perf_counter()
        with open(test_path, "rb") as fin:
            proc = subprocess.Popen([str(exe)], stdin=fin, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
            out_b, _ = proc.communicate(timeout=25.0)
        wt = time.perf_counter() - t0
        if proc.returncode != 0:
            return {"ok": False, "pts": 0.0, "wt": wt}
        out_path.write_bytes(out_b)
        sc = subprocess.run([str(SCORER), str(test_path), str(out_path)], capture_output=True, text=True)
        if sc.returncode != 0 or not sc.stderr.strip().startswith("VALID"):
            return {"ok": False, "pts": 0.0, "wt": wt}
        return {"ok": True, "pts": float(sc.stdout.strip()), "wt": round(wt, 3)}
    finally:
        out_path.unlink(missing_ok=True)


def main():
    base_exe, exe = build_arm2b()
    configs = [
        ("v09_base", base_exe, None),
        ("cwdp_tail_424", exe, {"V10_ARM2B": "1"}),
        ("cwdp_head_416", exe, {"V10_ARM2B": "2"}),
    ]
    results = {c[0]: [] for c in configs}
    print("Running Arm 2b Equal-Time (4.65s, 8 tests x 3 configs, 1-worker interleaved)", flush=True)
    for tname, fam, tpath in TESTS_8:
        print(f"\n--- {tname} ({fam}) ---", flush=True)
        base_pts = None
        for cname, use_exe, env_extra in configs:
            res = run_one(use_exe, tpath, env_extra)
            if cname == "v09_base":
                base_pts = res["pts"]
            diff = res["pts"] - base_pts
            results[cname].append({"file": tname, "family": fam, "pts": res["pts"], "diff": diff, "ok": res["ok"], "wt": res["wt"]})
            print(f"  {cname:16s}: {res['pts']:.6f} ({diff:+.6f}) [{res['wt']:.2f}s] {'OK' if res['ok'] else 'FAIL'}", flush=True)

    print("\n=== ARM 2b EQUAL-TIME SUMMARY (8 tests, 1-worker interleaved) ===")
    summary = {}
    for cname, _, _ in configs:
        rows = results[cname]
        tot = sum(r["pts"] for r in rows)
        dtot = sum(r["diff"] for r in rows)
        wins = sum(1 for r in rows if r["diff"] > 1e-9)
        losses = sum(1 for r in rows if r["diff"] < -1e-9)
        ties = len(rows) - wins - losses
        ok_all = all(r["ok"] for r in rows)
        summary[cname] = {"sum": tot, "diff_sum": dtot, "W": wins, "T": ties, "L": losses, "all_ok": ok_all}
        print(f"{cname:16s}: sum={tot:.6f}  dSum={dtot:+.6f}  W/T/L={wins}/{ties}/{losses}  all_ok={ok_all}")

    (ANALYSIS / "v10_probe_arm2b.json").write_text(json.dumps({"results": results, "summary": summary}, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
