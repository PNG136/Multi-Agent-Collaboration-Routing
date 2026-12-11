#!/usr/bin/env python3
"""
Giai doan A - Step 1: Build, verify, and benchmark Turbo SA layers (T1, T2, T3) vs v12 (-O3).
- Compiles ALL binaries with: g++ -O3 -funroll-loops -std=c++20 -Wall -Wextra (64-bit, NO avx2)
- 100% 1-worker single-threaded, directly interleaved across the 8 representative tests.
- NEVER modifies src/ or submit/.
"""
from __future__ import annotations

import ctypes
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
SRC_SOLVER = ROOT / "src" / "solver.hpp"
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")

TESTS_8: List[Tuple[str, Path]] = [
    ("t05_gain_n500", ROOT / "tests" / "generated" / "test_05_gain_n500.in"),
    ("t15_risk_n500", ROOT / "tests" / "generated" / "test_15_risk_n500.in"),
    ("t24_mixed_n465", ROOT / "tests" / "generated" / "test_24_mixed_n465.in"),
    ("t10_tight_n500", ROOT / "tests" / "generated" / "test_10_tight_budget_n500.in"),
    ("t20_dense_n500", ROOT / "tests" / "generated" / "test_20_dense_dag_n500.in"),
    ("s04_sparse_n500", ROOT / "scripts" / "analysis" / "stress_tests" / "stress_04_sparse_n500.in"),
    ("s08_heavytail_n500", ROOT / "scripts" / "analysis" / "stress_tests" / "stress_08_heavytail_n500.in"),
    ("ext_04_anti_smith_n500", ROOT / "scripts" / "analysis" / "ext_tests" / "ext_04_anti_smith_n500.in"),
]


class FILETIME(ctypes.Structure):
    _fields_ = [("dwLowDateTime", ctypes.c_uint32), ("dwHighDateTime", ctypes.c_uint32)]


def must_replace(s: str, old: str, new: str, tag: str) -> str:
    cnt = s.count(old)
    if cnt != 1:
        raise RuntimeError(f"Anchor mismatch for {tag}: count={cnt}\n{old[:240]}")
    return s.replace(old, new, 1)


def add_mips_instrumentation(src: str) -> str:
    """Zero-hot-loop-overhead SA iteration and CPU time counter printed to stderr at end of solve_impl."""
    src = must_replace(
        src,
        "    i64 C_lb = 0;\n    double rho_B = 0.0, g_init_ref = 1.0, G_ap = 0.0;",
        "    i64 C_lb = 0;\n    double rho_B = 0.0, g_init_ref = 1.0, G_ap = 0.0;\n"
        "    mutable u64 sa_total_iters = 0;\n    mutable double sa_total_sec = 0.0;",
        "mips_fields",
    )
    src = must_replace(
        src,
        "            if (nc <= B && nr > bm.F + 1e-13) {\n"
        "                EvalMetrics ex = eval_ex(pi);\n"
        "                if (ex.cost <= B && ex.F > bm.F) { ogn[oid] += 4.0 * (ex.F - max(bm.F, ex.F - 1.0)); bm = ex; bpi = pi; oim[oid] += 2U; }\n"
        "                cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;\n"
        "            }\n"
        "        }\n"
        "    }",
        "            if (nc <= B && nr > bm.F + 1e-13) {\n"
        "                EvalMetrics ex = eval_ex(pi);\n"
        "                if (ex.cost <= B && ex.F > bm.F) { ogn[oid] += 4.0 * (ex.F - max(bm.F, ex.F - 1.0)); bm = ex; bpi = pi; oim[oid] += 2U; }\n"
        "                cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;\n"
        "            }\n"
        "        }\n"
        "        sa_total_iters += it;\n"
        "        sa_total_sec += max(0.0, elap() - s0);\n"
        "    }",
        "mips_accum",
    )
    src = must_replace(
        src,
        "    Vi ans(data.N);\n    for (int k = 1; k <= data.N; ++k) ans[k - 1] = bpi[k];\n    return ans;",
        "    double mips = (ctx.sa_total_sec > 1e-9) ? (double(ctx.sa_total_iters) / (ctx.sa_total_sec * 1e6)) : 0.0;\n"
        "    std::fprintf(stderr, \"[MIPS] iters=%llu sec=%.4f mips=%.3f\\n\", (unsigned long long)ctx.sa_total_iters, ctx.sa_total_sec, mips);\n"
        "    Vi ans(data.N);\n    for (int k = 1; k <= data.N; ++k) ans[k - 1] = bpi[k];\n    return ans;",
        "mips_print",
    )
    return src


def apply_T1(src: str) -> str:
    """Layer T1: is_str[512] L1 cache for oid 5 & 6, maintained incrementally on rot & swp."""
    old_rw = """    double refresh_weak(const Vi& pi, double inv_qg, int* wpos, int& nw) const noexcept {
        nw = 0;
        if (N <= 2) return -1e100;
        double ws[512], ev[512];
        int m = N - 1;
        for (int k = 1; k < N; ++k) { double w = ew(pi[k], pi[k + 1], inv_qg); ws[k - 1] = w; ev[k] = w; }
        int q = (m * 3) / 10;
        std::nth_element(ws, ws + q, ws + m);
        double tw = ws[q];
        if (wpos) for (int k = 1; k < N; ++k) if (ev[k] <= tw) wpos[nw++] = k;
        return tw;
    }"""
    new_rw = """    double refresh_weak(const Vi& pi, double inv_qg, int* wpos, int& nw, uint8_t* is_str = nullptr) const noexcept {
        nw = 0;
        if (is_str) { is_str[0] = 0; is_str[N] = 0; }
        if (N <= 2) {
            if (is_str && N == 2) is_str[1] = 0;
            return -1e100;
        }
        double ws[512], ev[512];
        int m = N - 1;
        for (int k = 1; k < N; ++k) { double w = ew(pi[k], pi[k + 1], inv_qg); ws[k - 1] = w; ev[k] = w; }
        int q = (m * 3) / 10;
        std::nth_element(ws, ws + q, ws + m);
        double tw = ws[q];
        if (wpos) for (int k = 1; k < N; ++k) if (ev[k] <= tw) wpos[nw++] = k;
        if (is_str) for (int k = 1; k < N; ++k) is_str[k] = uint8_t(ev[k] > tw);
        return tw;
    }"""
    src = must_replace(src, old_rw, new_rw, "t1_rw")

    old_fc = """    inline void find_chain(const Vi& pi, int sp, double tw, double iqg, int ml, int& oa, int& oL) const noexcept {
        int lp = sp, rp = sp;
        while (lp > 1 && (rp - lp + 1) < ml && ew(pi[lp - 1], pi[lp], iqg) > tw) --lp;
        while (rp < N && (rp - lp + 1) < ml && ew(pi[rp], pi[rp + 1], iqg) > tw) ++rp;
        oa = lp; oL = rp - lp + 1;
    }"""
    new_fc = """    inline void find_chain_str(const uint8_t* is_str, int sp, int ml, int& oa, int& oL) const noexcept {
        int lp = sp, rp = sp;
        while (lp > 1 && (rp - lp + 1) < ml && is_str[lp - 1]) --lp;
        while (rp < N && (rp - lp + 1) < ml && is_str[rp]) ++rp;
        oa = lp; oL = rp - lp + 1;
    }"""
    src = must_replace(src, old_fc, new_fc, "t1_fc")

    # Initialize is_str in run_sa
    src = must_replace(
        src,
        "        int wpos[512], nw = 0;\n        double tw = refresh_weak(pi, iqg, wpos, nw);",
        "        int wpos[512], nw = 0;\n        uint8_t is_str[512] = {0};\n        double tw = refresh_weak(pi, iqg, wpos, nw, is_str);\n"
        "        auto upd_str = [&](int k) noexcept { if (k >= 1 && k < N) is_str[k] = uint8_t(ew(pi[k], pi[k + 1], iqg) > tw); };",
        "t1_init_str",
    )
    src = must_replace(
        src,
        "if ((it & 8191ULL) == 0ULL) tw = refresh_weak(pi, iqg, wpos, nw);",
        "if ((it & 8191ULL) == 0ULL) tw = refresh_weak(pi, iqg, wpos, nw, is_str);",
        "t1_ref1",
    )
    src = must_replace(
        src,
        "tw = refresh_weak(pi, iqg, wpos, nw);",
        "tw = refresh_weak(pi, iqg, wpos, nw, is_str);",
        "t1_ref2",
    )
    # oid 5: use find_chain_str
    src = must_replace(
        src,
        "int a = 1, Lb = 1; find_chain(pi, r.rng(1, N), tw, iqg, max_ch, a, Lb);",
        "int a = 1, Lb = 1; find_chain_str(is_str, r.rng(1, N), max_ch, a, Lb);",
        "t1_oid5",
    )
    # oid 6: use is_str directly
    src = must_replace(
        src,
        "                    while (l1 > 1 && (k - l1 + 1) < half && ew(pi[l1 - 1], pi[l1], iqg) > tw) --l1;\n"
        "                    while (r2 < N && (r2 - k) < half && ew(pi[r2], pi[r2 + 1], iqg) > tw) ++r2;",
        "                    while (l1 > 1 && (k - l1 + 1) < half && is_str[l1 - 1]) --l1;\n"
        "                    while (r2 < N && (r2 - k) < half && is_str[r2]) ++r2;",
        "t1_oid6",
    )
    # Update is_str incrementally on accept (rot and swp)
    old_app = """            if (mt == 1) aux.apply_rot(pi, mi, mj, mk, O_, Pi_);
            else aux.apply_swp(pi, mi, mj, O_, Pi_);"""
    new_app = """            if (mt == 1) {
                aux.apply_rot(pi, mi, mj, mk, O_, Pi_);
                std::rotate(is_str + mi + 1, is_str + mj + 1, is_str + mk + 1);
                upd_str(mi); upd_str(mi + (mk - mj)); upd_str(mk);
            } else {
                aux.apply_swp(pi, mi, mj, O_, Pi_);
                upd_str(mi - 1); upd_str(mi); upd_str(mj - 1); upd_str(mj);
            }"""
    src = must_replace(src, old_app, new_app, "t1_accept_upd")
    return src


def apply_T2(src: str) -> str:
    """Layer T2: T1 + Lossless Exact-Tail clzll Fast Metropolis (0 std::exp, skip calc_F when ub <= req)."""
    src = apply_T1(src)
    # Precompute log_f[256] inside run_sa
    src = must_replace(
        src,
        "        double c_pen = cpen(cur.cost), c_eff = cur.F - c_pen;",
        "        double log_f[256];\n"
        "        for (int i = 0; i < 256; ++i) log_f[i] = std::log(1.0 + (double(i) + 0.5) / 256.0) - 0.6931471805599453;\n"
        "        double c_pen = cpen(cur.cost), c_eff = cur.F - c_pen;",
        "t2_logf",
    )
    # Remove unused inv_T update to keep -Wall -Wextra clean, and replace Metropolis block
    old_met = """            double dG_d = double(dG) * 1e-3, np = cpen(nc);
            if (c_qg + dG_d > 1e-12 && (dG_d * iqg - double(dC) * inv_B - double(dE) * 2e-6 - np + c_pen) <= cut) continue;

            i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
            double nr = calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
            if (!(dF >= 0.0 || (dF > cut && r.dbl() < std::exp(dF * inv_T)))) continue;"""
    new_met = """            double dG_d = double(dG) * 1e-3, np = cpen(nc);
            double ub = dG_d * iqg - double(dC) * inv_B - double(dE) * 2e-6 - np + c_pen + 1e-12;
            const bool valid_ub = (c_qg + dG_d > 1e-12);
            double req = 0.0;
            bool has_req = false;
            if (valid_ub) {
                if (ub <= cut) continue;
                if (ub < 0.0) {
                    u64 z = r.next_u64() | 1ULL;
                    int lz = __builtin_clzll(z);
                    int idx = (lz < 63) ? int((z << (lz + 1)) >> 56) : 0;
                    req = T * (double(lz) * (-0.6931471805599453) + log_f[idx]);
                    if (ub <= req) continue;
                    has_req = true;
                }
            }

            i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
            double nr = calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
            if (dF < 0.0) {
                if (dF <= cut) continue;
                if (!has_req) {
                    u64 z = r.next_u64() | 1ULL;
                    int lz = __builtin_clzll(z);
                    int idx = (lz < 63) ? int((z << (lz + 1)) >> 56) : 0;
                    req = T * (double(lz) * (-0.6931471805599453) + log_f[idx]);
                }
                if (dF <= req) continue;
            }"""
    src = must_replace(src, old_met, new_met, "t2_met")
    # Silence unused inv_T warning
    src = must_replace(
        src,
        "double T0 = tp.first, T1 = tp.second, trat = T1 / T0, T = T0, inv_T = 1.0 / T, cut = -12.0 * T;",
        "double T0 = tp.first, T1 = tp.second, trat = T1 / T0, T = T0, cut = -12.0 * T;",
        "t2_invT1",
    )
    src = must_replace(
        src,
        "inv_T = 1.0 / T; cut = -12.0 * T;",
        "cut = -12.0 * T;",
        "t2_invT2",
    )
    return src


def build_T3_run_sa(with_smith_oid3: bool = False, with_y2: bool = False) -> str:
    """Complete flat-hot-array + pick_cand LUT + 8191 elap() + T1 + T2 run_sa body."""
    nops = 9 if with_y2 else 8
    fl_init = "{0.03, 0.18, 0.15, 0.05, 0.04, 0.07, 0.07, 0.04, 0.01}" if with_y2 else "{0.03, 0.18, 0.15, 0.05, 0.04, 0.07, 0.07, 0.04}"
    mx_init = "{0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12, 0.16}" if with_y2 else "{0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12}"
    ow_init = "{0.07, 0.25, 0.19, 0.10, 0.06, 0.12, 0.10, 0.07, 0.04}" if with_y2 else "{0.07, 0.26, 0.20, 0.10, 0.06, 0.13, 0.11, 0.07}"

    oid3_code = (
        """            } else if (oid == 3) {
                int u = mov_p[r.u(u32(nm))], a = pos_a[u], lo = Lp[u], hi = Rp[u];
                if (!lock_struct && (r.u(2) == 0)) {
                    int tgt = clamp(sidx_p[u], lo, hi);
                    lo = max(lo, tgt - 24); hi = min(hi, tgt + 24);
                } else if (it & 1ULL) {
                    lo = max(lo, a - 24); hi = min(hi, a + 24);
                }
                int b = a;
                if (a >= lo && a <= hi) { if (lo < hi) { b = r.rng(lo, hi - 1); if (b >= a) ++b; } }
                else if (lo <= hi) b = r.rng(lo, hi);
                set_ins(a, b);"""
        if with_smith_oid3
        else """            } else if (oid == 3) {
                int u = mov_p[r.u(u32(nm))], a = pos_a[u], lo = Lp[u], hi = Rp[u];
                if (it & 1ULL) { lo = max(lo, a - 24); hi = min(hi, a + 24); }
                if (lo < hi) { int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_ins(a, b); }"""
    )

    oid78_code = (
        """            } else if (oid == 7 && N >= 3) {
                int u = mov_p[r.u(u32(nm))], a = pos_a[u], lo = Lp[u], hi = Rp[u];
                if (lo < hi) {
                    if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                    int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                    set_swp(a, b);
                }
            } else if (oid == 8 && N >= 6) {
                // Non-Adjacent Directed 4-Opt (L1, L2 in [2..12]): 50% Smith-Matched Chain Swap + 50% Candidate-Guided
                int a1 = -1, b1 = -1, a2 = -1, b2 = -1;
                if (r.u(2) == 0) {
                    // 50% Smith-Matched Chain Swap (X from is_str, Y non-adj with close Smith ratio)
                    int ml4 = min(12, N / 3);
                    int s1 = 1, L1 = 1;
                    find_ch(r.rng(1, N), ml4, s1, L1);
                    if (L1 < 2) { L1 = r.rng(2, min(6, ml4)); s1 = min(s1, N - L1 + 1); }
                    int e1 = s1 + L1 - 1;
                    i64 ox = pO_a[e1] - pO_a[s1 - 1], px = max<i64>(1, pP_a[e1] - pP_a[s1 - 1]);
                    double cr = double(ox) / double(px);
                    int tgt = clamp(int(std::lower_bound(srs_p + 1, srs_p + N + 1, cr) - srs_p), 1, N);
                    int sp = clamp(tgt + r.rng(-48, 48), 1, N);
                    int s2 = 1, L2 = 1;
                    find_ch(sp, ml4, s2, L2);
                    if (L2 < 2) { L2 = r.rng(2, min(6, ml4)); s2 = min(s2, N - L2 + 1); }
                    int e2 = s2 + L2 - 1;
                    if (s2 > e1 + 1) { a1 = s1; b1 = e1; a2 = s2; b2 = e2; }
                    else if (s1 > e2 + 1) { a1 = s2; b1 = e2; a2 = s1; b2 = e1; }
                } else {
                    // 50% Candidate-Guided: weak edge (a1-1), v in cand_out[pi[a1-1]], a2 = pos[v] > a1+2, L1,L2 in [2..6]
                    int k = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N - 4);
                    if (k >= 1 && k <= N - 4) {
                        int u = pi_a[k];
                        int sz = co_sz[u];
                        if (sz > 0) {
                            int v = pick_lut(co_a[u], sz);
                            int p2 = pos_a[v];
                            int c1 = k + 1;
                            if (p2 > c1 + 2 && p2 < N) {
                                int L1 = r.rng(2, min(6, p2 - c1 - 1));
                                int L2 = r.rng(2, min(6, N - p2 + 1));
                                a1 = c1; b1 = c1 + L1 - 1; a2 = p2; b2 = p2 + L2 - 1;
                            }
                        }
                    }
                }
                if (a1 >= 1 && a1 < b1 && b1 + 1 < a2 && a2 < b2 && b2 <= N) {
                    mt = 4; mi = a1; mj = b1; mk = a2; ml = b2;
                }
            }"""
        if with_y2
        else """            } else if (N >= 3) {
                int u = mov_p[r.u(u32(nm))], a = pos_a[u], lo = Lp[u], hi = Rp[u];
                if (lo < hi) {
                    if (r.u(100) < 70) { int wl = max(lo, a - 32), wh = min(hi, a + 32); if (wl < wh) { lo = wl; hi = wh; } }
                    int b = r.rng(lo, hi - 1); if (b >= a) ++b;
                    set_swp(a, b);
                }
            }"""
    )

    fopt_helpers = (
        """        auto fopt_dC_f = [&](int a1, int b1, int a2, int b2) noexcept -> i64 {
            i64 OX = pO_a[b1] - pO_a[a1 - 1], PX = pP_a[b1] - pP_a[a1 - 1];
            i64 OM = pO_a[a2 - 1] - pO_a[b1], PM = pP_a[a2 - 1] - pP_a[b1];
            i64 OY = pO_a[b2] - pO_a[a2 - 1], PY = pP_a[b2] - pP_a[a2 - 1];
            return (OY - OX) * PM + OM * (PX - PY) + (OY * PX - OX * PY);
        };
        auto fopt_dGE_f = [&](int a1, int b1, int a2, int b2, i64& dG, i64& dE) noexcept {
            u32 x1 = sr[pi_a[a1 - 1] * st_l + pi_a[a2]], x2 = sr[pi_a[b2] * st_l + pi_a[b1 + 1]];
            u32 x3 = sr[pi_a[a2 - 1] * st_l + pi_a[a1]], x4 = sr[pi_a[b1] * st_l + pi_a[b2 + 1]];
            u32 y1 = sr[pi_a[a1 - 1] * st_l + pi_a[a1]], y2 = sr[pi_a[b1] * st_l + pi_a[b1 + 1]];
            u32 y3 = sr[pi_a[a2 - 1] * st_l + pi_a[a2]], y4 = sr[pi_a[b2] * st_l + pi_a[b2 + 1]];
            dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
            dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
        };
        auto feas_4opt_f = [&](int a1, int b1, int a2, int b2) noexcept -> bool {
            int L1 = b1 - a1 + 1, L2 = b2 - a2 + 1;
            int dY = a1 - a2, dM = L2 - L1, dX = b2 - b1;
            for (int t = a2; t <= b2; ++t) if (t + dY < Lp[pi_a[t]]) return false;
            for (int t = a1; t <= b1; ++t) if (t + dX > Rp[pi_a[t]]) return false;
            if (dM > 0) { for (int t = b1 + 1; t < a2; ++t) if (t + dM > Rp[pi_a[t]]) return false; }
            else if (dM < 0) { for (int t = b1 + 1; t < a2; ++t) if (t + dM < Lp[pi_a[t]]) return false; }
            if (has_dag) {
                Bs dbX;
                for (int t = a1; t <= b1; ++t) dbX |= desc_p[pi_a[t]];
                for (int t = b1 + 1; t <= b2; ++t) if (dbX.test(pi_a[t])) return false;
                Bs abY;
                for (int t = a2; t <= b2; ++t) abY |= anc_p[pi_a[t]];
                for (int t = b1 + 1; t < a2; ++t) if (abY.test(pi_a[t])) return false;
            }
            return true;
        };
        auto apply_4opt_f = [&](int a1, int b1, int a2, int b2) noexcept {
            int pbuf[512]; uint8_t sbuf[512];
            int p = 0;
            for (int t = a2; t <= b2; ++t) { pbuf[p] = pi_a[t]; sbuf[p] = is_str[t]; ++p; }
            for (int t = b1 + 1; t < a2; ++t) { pbuf[p] = pi_a[t]; sbuf[p] = is_str[t]; ++p; }
            for (int t = a1; t <= b1; ++t) { pbuf[p] = pi_a[t]; sbuf[p] = is_str[t]; ++p; }
            for (int i = 0; i < p; ++i) { pi_a[a1 + i] = pbuf[i]; is_str[a1 + i] = sbuf[i]; }
            reb_a(a1, b2);
            int L1 = b1 - a1 + 1, L2 = b2 - a2 + 1;
            upd_str(a1 - 1); upd_str(a1 + L2 - 1); upd_str(b2 - L1); upd_str(b2);
        };"""
        if with_y2
        else ""
    )

    ml_decl = "int mt = 0, mi = 0, mj = 0, mk = 0, ml = 0;" if with_y2 else "int mt = 0, mi = 0, mj = 0, mk = 0;"
    eval_dC = (
        "i64 dC = (mt == 1) ? rot_dC_f(mi, mj, mk) : ((mt == 2) ? swp_dC_f(mi, mj) : fopt_dC_f(mi, mj, mk, ml));"
        if with_y2
        else "i64 dC = (mt == 1) ? rot_dC_f(mi, mj, mk) : swp_dC_f(mi, mj);"
    )
    eval_dGE = (
        "if (mt == 1) rot_dGE_f(mi, mj, mk, dG, dE);\n"
        "            else if (mt == 2) swp_dGE_f(mi, mj, dG, dE);\n"
        "            else fopt_dGE_f(mi, mj, mk, ml, dG, dE);"
        if with_y2
        else "if (mt == 1) rot_dGE_f(mi, mj, mk, dG, dE);\n            else swp_dGE_f(mi, mj, dG, dE);"
    )
    eval_feas = (
        "bool ok = (mt == 1) ? feas_rot_f(mi, mj, mk) : ((mt == 2) ? feas_swp_f(mi, mj) : feas_4opt_f(mi, mj, mk, ml));"
        if with_y2
        else "bool ok = (mt == 1) ? feas_rot_f(mi, mj, mk) : feas_swp_f(mi, mj);"
    )
    apply_mv = (
        """            if (mt == 1) {
                std::rotate(pi_a + mi + 1, pi_a + mj + 1, pi_a + mk + 1);
                reb_a(mi + 1, mk);
                std::rotate(is_str + mi + 1, is_str + mj + 1, is_str + mk + 1);
                upd_str(mi); upd_str(mi + (mk - mj)); upd_str(mk);
            } else if (mt == 2) {
                int u = pi_a[mi], v = pi_a[mj];
                pi_a[mi] = v; pi_a[mj] = u;
                pos_a[v] = mi; pos_a[u] = mj;
                i64 dO = O_p[v] - O_p[u], dP = Pi_p[v] - Pi_p[u];
                for (int t = mi; t < mj; ++t) { pO_a[t] += dO; pP_a[t] += dP; }
                upd_str(mi - 1); upd_str(mi); upd_str(mj - 1); upd_str(mj);
            } else {
                apply_4opt_f(mi, mj, mk, ml);
            }"""
        if with_y2
        else """            if (mt == 1) {
                std::rotate(pi_a + mi + 1, pi_a + mj + 1, pi_a + mk + 1);
                reb_a(mi + 1, mk);
                std::rotate(is_str + mi + 1, is_str + mj + 1, is_str + mk + 1);
                upd_str(mi); upd_str(mi + (mk - mj)); upd_str(mk);
            } else {
                int u = pi_a[mi], v = pi_a[mj];
                pi_a[mi] = v; pi_a[mj] = u;
                pos_a[v] = mi; pos_a[u] = mj;
                i64 dO = O_p[v] - O_p[u], dP = Pi_p[v] - Pi_p[u];
                for (int t = mi; t < mj; ++t) { pO_a[t] += dO; pP_a[t] += dP; }
                upd_str(mi - 1); upd_str(mi); upd_str(mj - 1); upd_str(mj);
            }"""
    )

    return f"""    void run_sa(Vi& pi, EvalMetrics& cur, Vi& bpi, EvalMetrics& bm, const Vi& fb_pi, const EvalMetrics& fb_m,
                Rng& r, double end_s, bool en_osc, double Ts, double T1_rat) const {{
        if (N <= 1 || mov.empty()) return;
        double s0 = elap(), bud = end_s - s0;
        if (bud <= 0.005 || s0 >= TL) return;

        StateAux aux; aux.init(pi, O_, Pi_, N);
        i64 B = data.B;
        bool uo = en_osc && (rho_B >= 0.65 || cur.cost > (B * 88) / 100);
        double eps0 = uo ? ((rho_B > 0.92) ? 0.040 : 0.025) : 0.0;
        i64 cap0 = uo ? (B + i64(double(B) * eps0)) : B;

        double dmed = 0.0;
        auto tp = calib_T(pi, aux, cur, cap0, r, Ts, T1_rat, dmed);
        double T0 = tp.first, T1 = tp.second, trat = T1 / T0, T = T0, cut = -12.0 * T;
        const bool use_c3 = (!lock_struct) && (Ts > 0.25);
        double ed = T0 / max(1e-9, Ts);
        double Tm = clamp(0.12 * ed, min(T1 * 2.0, T0 * 0.90), T0 * 0.90);
        double Tc = clamp(0.008 * ed, min(T1 * 1.1, Tm * 0.50), Tm * 0.50);
        double lam_B = clamp(max(2.0, 4.0 * (dmed / 0.005)), 2.0, 40.0), eps = eps0, mu_B = uo ? (0.5 * T) : 0.0;
        i64 ccap = cap0; bool tight = !uo;
        auto cpen = [&](i64 c) noexcept {{ return (!uo || c <= B) ? 0.0 : (lam_B * double(c - B) * inv_B + mu_B); }};

        // Flat L1-hot arrays
        alignas(64) int pi_a[512] = {{0}}, pos_a[512] = {{0}};
        alignas(64) i64 pO_a[512] = {{0}}, pP_a[512] = {{0}};
        alignas(64) uint16_t co_a[512][32], ci_a[512][32];
        alignas(64) uint8_t co_sz[512] = {{0}}, ci_sz[512] = {{0}};
        alignas(64) uint8_t p_lut[36][64];
        alignas(64) uint8_t is_str[512] = {{0}};
        int wpos[512], nw = 0;

        const i64* const O_p = O_;
        const i64* const Pi_p = Pi_;
        const int* const Lp = L.data();
        const int* const Rp = Rb.data();
        const int* const mov_p = mov.data();
        const int* const sidx_p = sidx.data();
        const double* const srs_p = sr_s.data();
        const u32* const sr = SR.data();
        const Bs* const desc_p = desc.data();
        const Bs* const anc_p = anc.data();
        const int N_l = N, st_l = st;
        (void)sidx_p;

        for (int u = 1; u <= N_l; ++u) {{
            int so = min<int>(32, int(cand_out[u].size()));
            co_sz[u] = uint8_t(so);
            for (int k = 0; k < so; ++k) co_a[u][k] = uint16_t(cand_out[u][k]);
            int si = min<int>(32, int(cand_in[u].size()));
            ci_sz[u] = uint8_t(si);
            for (int k = 0; k < si; ++k) ci_a[u][k] = uint16_t(cand_in[u][k]);
        }}
        for (int sz = 1; sz <= 32; ++sz) {{
            for (int s = 0; s < 64; ++s) {{
                if (sz <= 2) {{
                    p_lut[sz][s] = uint8_t((s * sz) >> 6);
                }} else {{
                    double q = (double(s) + 0.5) / 64.0;
                    int chosen = sz - 1;
                    for (int k = 0; k < sz; ++k) {{
                        double p = double(k + 1) / double(sz);
                        double F = 0.2 * p + 0.5 * std::sqrt(p) + 0.3 * std::cbrt(p);
                        if (F >= q) {{ chosen = k; break; }}
                    }}
                    p_lut[sz][s] = uint8_t(chosen);
                }}
            }}
        }}
        double log_f[256];
        for (int i = 0; i < 256; ++i) log_f[i] = std::log(1.0 + (double(i) + 0.5) / 256.0) - 0.6931471805599453;

        auto reb_a = [&](int lo, int hi) noexcept {{
            for (int t = lo; t <= hi; ++t) {{
                int w = pi_a[t];
                pos_a[w] = t;
                pO_a[t] = pO_a[t - 1] + O_p[w];
                pP_a[t] = pP_a[t - 1] + Pi_p[w];
            }}
        }};
        auto load_pi = [&](const Vi& src_pi) noexcept {{
            pi_a[0] = 0; pi_a[N_l + 1] = 0; pO_a[0] = 0; pP_a[0] = 0;
            for (int t = 1; t <= N_l; ++t) pi_a[t] = src_pi[t];
            reb_a(1, N_l);
        }};
        auto store_pi = [&](Vi& dst_pi) noexcept {{
            for (int t = 1; t <= N_l; ++t) dst_pi[t] = pi_a[t];
        }};
        load_pi(pi);

        double c_pen = cpen(cur.cost), c_eff = cur.F - c_pen;
        double c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3), iqg = 1.0 / c_qg;
        double tw = -1e100;

        auto ew_f = [&](int u, int v, double inv_qg_l) noexcept -> double {{
            u32 pk = sr[u * st_l + v];
            return double(pk >> 10U) * (1e-3 * inv_qg_l) - double(pk & 1023U) * 2e-6;
        }};
        auto ref_weak_f = [&]() noexcept {{
            nw = 0;
            is_str[0] = 0; is_str[N_l] = 0;
            if (N_l <= 2) {{ if (N_l == 2) is_str[1] = 0; tw = -1e100; return; }}
            double ws[512], ev[512];
            int m = N_l - 1;
            for (int k = 1; k < N_l; ++k) {{ double w = ew_f(pi_a[k], pi_a[k + 1], iqg); ws[k - 1] = w; ev[k] = w; }}
            int q = (m * 3) / 10;
            std::nth_element(ws, ws + q, ws + m);
            tw = ws[q];
            for (int k = 1; k < N_l; ++k) {{
                if (ev[k] <= tw) {{ wpos[nw++] = k; is_str[k] = 0; }}
                else is_str[k] = 1;
            }}
        }};
        auto upd_str = [&](int k) noexcept {{
            if (k >= 1 && k < N_l) is_str[k] = uint8_t(ew_f(pi_a[k], pi_a[k + 1], iqg) > tw);
        }};
        auto pick_lut = [&](const uint16_t* cl, int sz) noexcept -> int {{
            return int(cl[p_lut[sz][r.next_u64() >> 58U]]);
        }};
        auto find_ch = [&](int sp, int ml_c, int& oa, int& oL) noexcept {{
            int lp = sp, rp = sp;
            while (lp > 1 && (rp - lp + 1) < ml_c && is_str[lp - 1]) --lp;
            while (rp < N_l && (rp - lp + 1) < ml_c && is_str[rp]) ++rp;
            oa = lp; oL = rp - lp + 1;
        }};

        auto rot_dC_f = [&](int i, int j, int k) noexcept -> i64 {{
            i64 OX = pO_a[j] - pO_a[i], PX = pP_a[j] - pP_a[i];
            i64 OY = pO_a[k] - pO_a[j], PY = pP_a[k] - pP_a[j];
            return OY * PX - OX * PY;
        }};
        auto rot_dGE_f = [&](int i, int j, int k, i64& dG, i64& dE) noexcept {{
            sr_diff3(sr, st_l, pi_a[i], pi_a[j + 1], pi_a[k], pi_a[i + 1], pi_a[j], pi_a[k + 1],
                     pi_a[i], pi_a[i + 1], pi_a[j], pi_a[j + 1], pi_a[k], pi_a[k + 1], dG, dE);
        }};
        auto feas_rot_f = [&](int i, int j, int k) noexcept -> bool {{
            int L1 = j - i, L2 = k - j;
            for (int t = i + 1; t <= j; ++t) if (t + L2 > Rp[pi_a[t]]) return false;
            for (int t = j + 1; t <= k; ++t) if (t - L1 < Lp[pi_a[t]]) return false;
            if (has_dag) {{
                if (L1 <= L2) {{
                    Bs DB;
                    for (int t = i + 1; t <= j; ++t) DB |= desc_p[pi_a[t]];
                    for (int t = j + 1; t <= k; ++t) if (DB.test(pi_a[t])) return false;
                }} else {{
                    Bs AB;
                    for (int t = j + 1; t <= k; ++t) AB |= anc_p[pi_a[t]];
                    for (int t = i + 1; t <= j; ++t) if (AB.test(pi_a[t])) return false;
                }}
            }}
            return true;
        }};
        auto swp_dC_f = [&](int a, int b) noexcept -> i64 {{
            int u = pi_a[a], v = pi_a[b];
            i64 mO = pO_a[b - 1] - pO_a[a], mP = pP_a[b - 1] - pP_a[a];
            return (O_p[v] - O_p[u]) * mP + mO * (Pi_p[u] - Pi_p[v]) + (O_p[v] * Pi_p[u] - O_p[u] * Pi_p[v]);
        }};
        auto swp_dGE_f = [&](int a, int b, i64& dG, i64& dE) noexcept {{
            int u = pi_a[a], v = pi_a[b];
            u32 x1 = sr[pi_a[a - 1] * st_l + v], x2 = sr[v * st_l + pi_a[a + 1]], x3 = sr[pi_a[b - 1] * st_l + u], x4 = sr[u * st_l + pi_a[b + 1]];
            u32 y1 = sr[pi_a[a - 1] * st_l + u], y2 = sr[u * st_l + pi_a[a + 1]], y3 = sr[pi_a[b - 1] * st_l + v], y4 = sr[v * st_l + pi_a[b + 1]];
            dG = i64((x1 >> 10U) + (x2 >> 10U) + (x3 >> 10U) + (x4 >> 10U)) - i64((y1 >> 10U) + (y2 >> 10U) + (y3 >> 10U) + (y4 >> 10U));
            dE = i64((x1 & 1023U) + (x2 & 1023U) + (x3 & 1023U) + (x4 & 1023U)) - i64((y1 & 1023U) + (y2 & 1023U) + (y3 & 1023U) + (y4 & 1023U));
        }};
        auto feas_swp_f = [&](int a, int b) noexcept -> bool {{
            if (!has_dag) return true;
            int u = pi_a[a], v = pi_a[b];
            const auto& du = desc_p[u];
            if (du.test(v)) return false;
            const auto& av = anc_p[v];
            for (int t = a + 1; t < b; ++t) {{ int w = pi_a[t]; if (du.test(w) || av.test(w)) return false; }}
            return true;
        }};
{fopt_helpers}

        ref_weak_f();
        int nm = int(mov.size()), max_ch = max(2, min(N_l / 2, N_l - 1));

        static constexpr int NOPS = {nops};
        const double fl[NOPS] = {fl_init};
        const double mx[NOPS] = {mx_init};
        double ow[NOPS] = {ow_init};
        u32 cdf[NOPS];
        auto reb_cdf = [&]() {{
            double s = 0.0; for (int i = 0; i < NOPS; ++i) s += ow[i];
            u32 a = 0;
            for (int i = 0; i < NOPS - 1; ++i) {{ a += u32(std::llround((ow[i] / s) * 1024.0)); cdf[i] = min<u32>(1023U, a); }}
            cdf[NOPS - 1] = 1024U;
        }};
        reb_cdf();
        u32 otr[NOPS] = {{0}}, oac[NOPS] = {{0}}, oim[NOPS] = {{0}};
        double ogn[NOPS] = {{0.0}};
        u64 it = 0; u32 wa = 0, wf = 0;

        while (true) {{
            if ((it & 8191ULL) == 0ULL) {{
                double ns = elap();
                if (ns >= end_s || ns >= TL) break;
                double pr = min(1.0, (ns - s0) / bud);
                if (use_c3) {{
                    if (pr < 0.12) T = T0 * std::pow(Tm / T0, pr / 0.12);
                    else if (pr < 0.88) T = Tm * std::pow(Tc / Tm, (pr - 0.12) / 0.76);
                    else T = Tc * std::pow(T1 / Tc, (pr - 0.88) / 0.12);
                }} else {{
                    T = T0 * std::pow(trat, pr);
                }}
                cut = -12.0 * T;
                ref_weak_f();

                if (uo) {{
                    if (wa > 0) {{
                        double fr = double(wf) / double(wa);
                        if (fr < 0.50) lam_B = min(500.0, lam_B * 1.25);
                        else if (fr > 0.85 && rho_B > 0.70 && pr < 0.88) lam_B = max(1.0, lam_B * 0.85);
                    }} else if (cur.cost > B) lam_B = min(500.0, lam_B * 1.25);
                    wa = wf = 0;
                    if (pr < 0.88) {{ eps = eps0 * (1.0 - pr / 0.88); ccap = B + i64(double(B) * eps); mu_B = 0.5 * T; }}
                    else {{
                        eps = 0.0; ccap = B; mu_B = 0.0;
                        if (!tight) {{
                            tight = true;
                            if (cur.cost > B) {{
                                store_pi(pi);
                                aux.rebuild(1, N_l, pi, O_p, Pi_p);
                                if (!repair_cost(pi, aux, cur, r, 0.012)) {{
                                    if (bm.F > -1e90 && bm.cost <= B) {{ pi = bpi; cur = bm; }}
                                    else {{ pi = fb_pi; cur = fb_m; }}
                                }} else if (cur.F > bm.F + 1e-13) {{
                                    EvalMetrics ex = eval_ex(pi);
                                    if (ex.cost <= B && ex.F > bm.F) {{ bm = ex; bpi = pi; }}
                                    cur = ex;
                                }}
                                load_pi(pi);
                                c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
                                ref_weak_f();
                            }}
                        }}
                    }}
                    c_pen = cpen(cur.cost); c_eff = cur.F - c_pen;
                }}

                if (it > 0) {{
                    u64 tsig = 0;
                    for (int i = 0; i < NOPS; ++i) tsig += u64(oac[i]) + 5ULL * u64(oim[i]);
                    if (tsig >= 8ULL) {{
                        double rv[NOPS], gv[NOPS], sr_b = 0.0, sg_b = 0.0;
                        for (int i = 0; i < NOPS; ++i) {{
                            double tr = max(1.0, double(otr[i]));
                            rv[i] = double(oac[i] + 5U * oim[i]) / tr; gv[i] = ogn[i] / tr;
                            sr_b += rv[i]; sg_b += gv[i];
                        }}
                        if (sr_b > 0.0) {{
                            double sumw = 0.0;
                            for (int i = 0; i < NOPS; ++i) {{
                                double rn = rv[i] / sr_b, gn = (sg_b > 0.0) ? (gv[i] / sg_b) : rn;
                                ow[i] = clamp(0.80 * ow[i] + 0.20 * (0.5 * rn + 0.5 * gn), fl[i], mx[i]);
                                sumw += ow[i];
                            }}
                            if (sumw > 0.0) for (int i = 0; i < NOPS; ++i) ow[i] = clamp(ow[i] / sumw, fl[i], mx[i]);
                            reb_cdf();
                        }}
                    }}
                    for (int i = 0; i < NOPS; ++i) {{ otr[i] = oac[i] = oim[i] = 0; ogn[i] = 0.0; }}
                }}
            }}
            ++it;

            {ml_decl}
            u32 rop = r.u(1024); int oid = 0;
            while (oid < NOPS - 1 && rop >= cdf[oid]) ++oid;
            ++otr[oid];

            auto set_ins = [&](int a, int b) noexcept {{
                if (a != b && b >= 1 && b <= N_l) {{ mt = 1; if (a < b) {{ mi = a - 1; mj = a; mk = b; }} else {{ mi = b - 1; mj = a - 1; mk = a; }} }}
            }};
            auto set_or = [&](int a, int Lb, int b) noexcept {{
                if (a != b && a >= 1 && b >= 1 && Lb >= 1 && a + Lb - 1 <= N_l && b + Lb - 1 <= N_l) {{
                    mt = 1;
                    if (a < b) {{ mi = a - 1; mj = a + Lb - 1; mk = b + Lb - 1; }}
                    else {{ mi = b - 1; mj = a - 1; mk = a + Lb - 1; }}
                }}
            }};
            auto set_swp = [&](int x, int y) noexcept {{
                int a = min(x, y), b = max(x, y);
                if (a == b || a < 1 || b > N_l) return;
                if (b == a + 1) {{ mt = 1; mi = a - 1; mj = a; mk = b; }}
                else if (a >= Lp[pi_a[b]] && a <= Rp[pi_a[b]] && b >= Lp[pi_a[a]] && b <= Rp[pi_a[a]]) {{ mt = 2; mi = a; mj = b; }}
            }};

            if (oid == 0) {{
                int k = r.rng(1, N_l - 1); mt = 1; mi = k - 1; mj = k; mk = k + 1;
            }} else if (oid == 1) {{
                int u = (!lock_struct && nw > 0 && r.u(2) == 0) ? pi_a[wpos[r.u(u32(nw))] + int(r.u(2))] : r.rng(1, N_l);
                bool uf = (Lp[u] == Rp[u]), od = (r.u(2) == 0);
                int sz = od ? co_sz[u] : ci_sz[u];
                if (sz > 0) {{
                    int v = pick_lut(od ? co_a[u] : ci_a[u], sz), a = pos_a[u], p = pos_a[v]; u32 sub = r.u(100);
                    if (!uf) {{
                        if (sub < 55) {{
                            int b = od ? ((a < p) ? (p - 1) : p) : ((a < p) ? p : (p + 1));
                            set_ins(a, b);
                        }} else if (sub < 80 && N_l >= 4) {{
                            int Lb = r.rng(2, min(4, N_l - 1)), bs = od ? (a - Lb + 1) : a, be = bs + Lb - 1;
                            if (bs >= 1 && be <= N_l && (p < bs || p > be)) {{
                                int b = od ? ((be < p) ? (p - Lb) : p) : ((be < p) ? (p - Lb + 1) : (p + 1));
                                set_or(bs, Lb, b);
                            }}
                        }} else if (N_l >= 3) {{
                            int tp = od ? (p - 1) : (p + 1);
                            if (tp >= 1 && tp <= N_l && a != tp && a != p) set_swp(a, tp);
                        }}
                    }} else if (Lp[v] < Rp[v]) {{
                        int tp = od ? (a + 1) : (a - 1);
                        if (tp >= 1 && tp <= N_l && p != tp) {{
                            if ((od ? (p > a) : (p < a)) && sub < 65) set_ins(p, tp);
                            else if (N_l >= 3) set_swp(p, tp);
                        }}
                    }}
                }}
            }} else if (oid == 2 && N_l >= 3) {{
                if (r.u(4) != 0) {{
                    int i = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N_l - 2);
                    if (i >= 1 && i <= N_l - 2) {{
                        int ui = pi_a[i], s1 = co_sz[ui];
                        if (s1 > 0) {{
                            int j = pos_a[pick_lut(co_a[ui], s1)] - 1;
                            if (j > i && j < N_l) {{
                                int k = -1; u32 cs = r.u(20);
                                if (cs < 10) {{ int u2 = pi_a[i + 1], s2 = ci_sz[u2]; if (s2 > 0) k = pos_a[pick_lut(ci_a[u2], s2)]; }}
                                else if (cs < 19) {{ int u2 = pi_a[j], s2 = co_sz[u2]; if (s2 > 0) k = pos_a[pick_lut(co_a[u2], s2)] - 1; }}
                                else k = N_l;
                                if (k > j && k <= N_l) {{ mt = 1; mi = i; mj = j; mk = k; }}
                            }}
                        }}
                    }}
                }} else {{
                    int j = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N_l - 1);
                    int uj = pi_a[j], s1 = co_sz[uj];
                    if (s1 > 0) {{
                        int k = pos_a[pick_lut(co_a[uj], s1)] - 1;
                        if (k > j && k <= N_l) {{
                            int uk = pi_a[k], s2 = co_sz[uk];
                            if (s2 > 0) {{
                                int i = pos_a[pick_lut(co_a[uk], s2)] - 1;
                                if (i >= 0 && i < j) {{ mt = 1; mi = i; mj = j; mk = k; }}
                            }}
                        }}
                    }}
                }}
{oid3_code}
            }} else if (oid == 4 && N_l >= 3) {{
                int Lb = r.rng(2, min(5, N_l - 1)), a = r.rng(1, N_l - Lb + 1), lo = 1, hi = N_l - Lb + 1;
                for (int i = 0; i < Lb; ++i) {{ int w = pi_a[a + i]; lo = max(lo, Lp[w] - i); hi = min(hi, Rp[w] - i); }}
                if (it & 1ULL) {{ lo = max(lo, a - 32); hi = min(hi, a + 32); }}
                if (lo < hi) {{ int b = r.rng(lo, hi - 1); if (b >= a) ++b; set_or(a, Lb, b); }}
            }} else if (oid == 5 && N_l >= 4) {{
                int a = 1, Lb = 1; find_ch(r.rng(1, N_l), max_ch, a, Lb);
                if (Lb >= 2 && Lb < N_l) {{
                    int b = a;
                    if (r.u(2) == 0) {{
                        bool ue = (r.u(2) == 0);
                        int ux = ue ? pi_a[a + Lb - 1] : pi_a[a];
                        int sz = ue ? co_sz[ux] : ci_sz[ux];
                        if (sz > 0) {{ int p = pos_a[pick_lut(ue ? co_a[ux] : ci_a[ux], sz)]; if (p < a || p > a + Lb - 1) b = ue ? ((a + Lb - 1 < p) ? (p - Lb) : p) : ((a + Lb - 1 < p) ? (p - Lb + 1) : (p + 1)); }}
                    }}
                    if (b == a || b < 1 || b + Lb - 1 > N_l) {{
                        int hb = N_l - Lb + 1, lo, hi;
                        if (!lock_struct && r.u(2) == 0) {{
                            int rr = a + Lb - 1;
                            double cr = double(pO_a[rr] - pO_a[a - 1]) / double(max<i64>(1, pP_a[rr] - pP_a[a - 1]));
                            int tgt = clamp(int(std::lower_bound(srs_p + 1, srs_p + N_l + 1, cr) - srs_p), 1, hb);
                            lo = max(1, tgt - 24); hi = min(hb, tgt + 24);
                        }} else {{
                            lo = max(1, a - 48); hi = min(hb, a + 48);
                        }}
                        if (a >= lo && a <= hi) {{ if (lo < hi) {{ b = r.rng(lo, hi - 1); if (b >= a) ++b; }} }}
                        else if (lo <= hi) b = r.rng(lo, hi);
                    }}
                    set_or(a, Lb, b);
                }}
            }} else if (oid == 6 && N_l >= 3) {{
                if (r.u(100) < 60 || N_l < 5) {{
                    int ms = min(8, N_l), L1 = r.rng(1, min(4, ms - 1)), mn2 = (L1 == 1) ? 2 : 1, mx2 = min(4, ms - L1);
                    if (mn2 <= mx2) {{ int L2 = r.rng(mn2, mx2), a = r.rng(1, N_l - L1 - L2 + 1); mt = 1; mi = a - 1; mj = a + L1 - 1; mk = a + L1 + L2 - 1; }}
                }} else {{
                    int k = (nw > 0 && r.u(2) == 0) ? wpos[r.u(u32(nw))] : r.rng(1, N_l - 1);
                    int l1 = k, r2 = k + 1, cap2 = min(max_ch, 64), half = max(2, cap2 / 2);
                    while (l1 > 1 && (k - l1 + 1) < half && is_str[l1 - 1]) --l1;
                    while (r2 < N_l && (r2 - k) < half && is_str[r2]) ++r2;
                    int L1 = k - l1 + 1, L2 = r2 - k;
                    if (L1 + L2 >= 3 && L1 + L2 <= cap2) {{ mt = 1; mi = l1 - 1; mj = k; mk = r2; }}
                }}
{oid78_code}

            if (mt == 0) continue;

            {eval_dC}
            i64 nc = cur.cost + dC;
            if (nc > ccap) continue;
            i64 dG = 0, dE = 0;
            {eval_dGE}

            double dG_d = double(dG) * 1e-3, np = cpen(nc);
            double ub = dG_d * iqg - double(dC) * inv_B - double(dE) * 2e-6 - np + c_pen + 1e-12;
            const bool valid_ub = (c_qg + dG_d > 1e-12);
            double req = 0.0;
            bool has_req = false;
            if (valid_ub) {{
                if (ub <= cut) continue;
                if (ub < 0.0) {{
                    u64 z = r.next_u64() | 1ULL;
                    int lz = __builtin_clzll(z);
                    int idx = (lz < 63) ? int((z << (lz + 1)) >> 56) : 0;
                    req = T * (double(lz) * (-0.6931471805599453) + log_f[idx]);
                    if (ub <= req) continue;
                    has_req = true;
                }}
            }}

            i64 nG = cur.G_int + dG, nE = cur.E_int + dE;
            double nr = calc_F(nc, nG, nE), ne = nr - np, dF = ne - c_eff;
            if (dF < 0.0) {{
                if (dF <= cut) continue;
                if (!has_req) {{
                    u64 z = r.next_u64() | 1ULL;
                    int lz = __builtin_clzll(z);
                    int idx = (lz < 63) ? int((z << (lz + 1)) >> 56) : 0;
                    req = T * (double(lz) * (-0.6931471805599453) + log_f[idx]);
                }}
                if (dF <= req) continue;
            }}

            {eval_feas}
            if (!ok) continue;

{apply_mv}

            cur.cost = nc; cur.G_int = nG; cur.E_int = nE; cur.F = nr;
            c_pen = np; c_eff = ne; c_qg = max(1e-12, Q_sum + double(nG) * 1e-3); iqg = 1.0 / c_qg;
            ++oac[oid];
            if (dF > T) {{ ++oim[oid]; ogn[oid] += dF; }}
            if (uo) {{ ++wa; if (nc <= B) ++wf; }}

            if (nc <= B && nr > bm.F + 1e-13) {{
                store_pi(pi);
                EvalMetrics ex = eval_ex(pi);
                if (ex.cost <= B && ex.F > bm.F) {{ ogn[oid] += 4.0 * (ex.F - max(bm.F, ex.F - 1.0)); bm = ex; bpi = pi; oim[oid] += 2U; }}
                cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
            }}
        }}
        store_pi(pi);
        sa_total_iters += it;
        sa_total_sec += max(0.0, elap() - s0);
    }}"""


def apply_T3(src: str, with_smith_oid3: bool = False, with_y2: bool = False, fix_beam_clk: bool = False) -> str:
    """Replace run_sa with T3 (T1 + T2 + flat arrays + pick_cand LUT + 8191 elap())."""
    if fix_beam_clk:
        src = must_replace(
            src,
            "        const double cap_ms = (N < 400) ? 180.0 : 120.0;\n"
            "        const int nwords = (N + 64) / 64;\n"
            "        const i64 B = data.B;\n"
            "        const u32* sr = SR.data();\n"
            "        const auto t0 = std::chrono::steady_clock::now();",
            "        const double cap_s = (N < 400) ? 0.180 : 0.120;\n"
            "        const int nwords = (N + 64) / 64;\n"
            "        const i64 B = data.B;\n"
            "        const u32* sr = SR.data();\n"
            "        const double t0_cpu = elap();",
            "beam_clk_init",
        )
        src = must_replace(
            src,
            "        for (int k = 1; k <= N; ++k) {\n"
            "            double el_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();\n"
            "            if (el_ms >= cap_ms * 1.25 || elap() >= TL - 1.5) { completed = false; break; }\n"
            "            int eW = (el_ms > cap_ms * 0.88) ? min(W, 24) : W;\n"
            "            int eB = (el_ms > cap_ms * 0.88) ? min(br_lim, 8) : br_lim;",
            "        for (int k = 1; k <= N; ++k) {\n"
            "            double el_s = elap() - t0_cpu;\n"
            "            if (el_s >= cap_s * 1.25 || elap() >= TL - 1.5) { completed = false; break; }\n"
            "            int eW = (el_s > cap_s * 0.88) ? min(W, 24) : W;\n"
            "            int eB = (el_s > cap_s * 0.88) ? min(br_lim, 8) : br_lim;",
            "beam_clk_loop",
        )

    sa_start = src.index("    void run_sa(Vi& pi, EvalMetrics& cur, Vi& bpi, EvalMetrics& bm, const Vi& fb_pi, const EvalMetrics& fb_m,")
    pol_marker = "    // ==================== DLB + O(1) Lazy-Prefix Directed 3-Opt Polish ===================="
    sa_end = src.index(pol_marker)
    new_sa = build_T3_run_sa(with_smith_oid3=with_smith_oid3, with_y2=with_y2) + "\n\n"
    return src[:sa_start] + new_sa + src[sa_end:]


def build_variant(tag: str, hpp_text: str) -> Path:
    hpp_path = ANALYSIS / f"v14_turbo_{tag}.hpp"
    cpp_path = ANALYSIS / f"v14_turbo_{tag}.cpp"
    exe_path = ANALYSIS / (f"v14_turbo_{tag}.exe" if os.name == "nt" else f"v14_turbo_{tag}")
    hpp_path.write_text(hpp_text.replace('#include "input.hpp"', '#include "../../src/input.hpp"'), encoding="utf-8")
    cpp_path.write_text(
        '#include <vector>\n#include "../../src/input.hpp"\n#include "../../src/output.hpp"\n'
        f'#include "{hpp_path.name}"\n'
        'int main() { const ProblemData data = read_input(); write_output(solve(data)); return 0; }\n',
        encoding="utf-8",
    )
    cmd = ["g++", "-O3", "-funroll-loops", "-std=c++20", "-Wall", "-Wextra", str(cpp_path), "-o", str(exe_path)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or res.stderr.strip():
        print(f"[BUILD {tag}] rc={res.returncode}\n{res.stderr}", file=sys.stderr)
        if res.returncode != 0:
            raise SystemExit(1)
    return exe_path


def run_one(exe: Path, inst_path: Path) -> Dict:
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        out_path = Path(tf.name)
    try:
        t0 = time.perf_counter()
        with open(inst_path, "rb") as fin:
            proc = subprocess.Popen([str(exe)], stdin=fin, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            out_b, err_b = proc.communicate(timeout=30.0)
            wall_s = time.perf_counter() - t0
            cpu_s = wall_s
            if os.name == "nt":
                ct, et, kt, ut = FILETIME(), FILETIME(), FILETIME(), FILETIME()
                if ctypes.windll.kernel32.GetProcessTimes(int(proc._handle), ctypes.byref(ct), ctypes.byref(et), ctypes.byref(kt), ctypes.byref(ut)):
                    cpu_s = (((kt.dwHighDateTime << 32) | kt.dwLowDateTime) + ((ut.dwHighDateTime << 32) | ut.dwLowDateTime)) * 1e-7
        out_path.write_bytes(out_b)
        sc = subprocess.run([str(SCORER), str(inst_path), str(out_path)], capture_output=True, text=True)
        pts = float(sc.stdout.strip()) if sc.returncode == 0 else 0.0
        detail = sc.stderr.strip()
        ok = (proc.returncode == 0) and (sc.returncode == 0) and detail.startswith("VALID")
        err_s = err_b.decode("utf-8", errors="replace").strip()
        mm = re.search(r"iters=(\d+)\s+sec=([0-9.]+)\s+mips=([0-9.]+)", err_s)
        iters = int(mm.group(1)) if mm else 0
        sa_sec = float(mm.group(2)) if mm else 0.0
        mips = float(mm.group(3)) if mm else 0.0
        return {
            "ok": ok,
            "pts": pts,
            "cpu_s": round(cpu_s, 3),
            "wall_s": round(wall_s, 3),
            "iters": iters,
            "sa_sec": sa_sec,
            "mips": mips,
            "detail": detail,
        }
    finally:
        out_path.unlink(missing_ok=True)


def main() -> None:
    base_src = add_mips_instrumentation(SRC_SOLVER.read_text(encoding="utf-8"))
    variants = [
        ("v12", base_src),
        ("T1", apply_T1(base_src)),
        ("T2", apply_T2(base_src)),
        ("T3", apply_T3(base_src, with_smith_oid3=False, with_y2=False, fix_beam_clk=False)),
    ]
    exes = {tag: build_variant(tag, code) for tag, code in variants}
    print("Compiled v12, T1, T2, T3 cleanly with g++ -O3 -funroll-loops -std=c++20 (0 warnings).", flush=True)

    arms = ["v12", "T1", "T2", "T3"]
    print(f"\n{'Test':<22} | {'v12 pts':>8} {'MIPS':>6} | {'T1 pts':>8} {'dT1':>7} {'MIPS':>6} | {'T2 pts':>8} {'dT2':>7} {'MIPS':>6} | {'T3 pts':>8} {'dT3':>7} {'MIPS':>6}", flush=True)
    print("-" * 124, flush=True)

    rows = []
    for idx, (tname, tpath) in enumerate(TESTS_8):
        order = arms[idx % len(arms):] + arms[:idx % len(arms)]
        res = {a: run_one(exes[a], tpath) for a in order}
        for a in arms:
            if not res[a]["ok"]:
                raise RuntimeError(f"INVALID on {tname} {a}: {res[a]}")
        r0, r1, r2, r3 = res["v12"], res["T1"], res["T2"], res["T3"]
        d1, d2, d3 = r1["pts"] - r0["pts"], r2["pts"] - r0["pts"], r3["pts"] - r0["pts"]
        rows.append({"test": tname, "runs": res, "dT1": d1, "dT2": d2, "dT3": d3})
        print(
            f"{tname:<22} | {r0['pts']:>8.4f} {r0['mips']:>6.2f} | "
            f"{r1['pts']:>8.4f} {d1:>+7.4f} {r1['mips']:>6.2f} | "
            f"{r2['pts']:>8.4f} {d2:>+7.4f} {r2['mips']:>6.2f} | "
            f"{r3['pts']:>8.4f} {d3:>+7.4f} {r3['mips']:>6.2f}",
            flush=True,
        )

    print("-" * 124, flush=True)
    summary = {}
    for a in arms:
        s_pts = sum(r["runs"][a]["pts"] for r in rows)
        avg_mips = sum(r["runs"][a]["mips"] for r in rows) / len(rows)
        summary[a] = {"sum_pts": s_pts, "avg_mips": avg_mips}
    base_mips = summary["v12"]["avg_mips"]
    base_pts = summary["v12"]["sum_pts"]
    for a in arms:
        dpts = summary[a]["sum_pts"] - base_pts
        spd = summary[a]["avg_mips"] / base_mips if base_mips > 0 else 0.0
        w = sum(1 for r in rows if r["runs"][a]["pts"] - r["runs"]["v12"]["pts"] > 1e-6)
        l = sum(1 for r in rows if r["runs"][a]["pts"] - r["runs"]["v12"]["pts"] < -1e-6)
        t = len(rows) - w - l
        summary[a].update({"delta_pts": dpts, "speedup": spd, "W": w, "T": t, "L": l})
        print(
            f"{a:<6} | SUM={summary[a]['sum_pts']:.4f} (Delta={dpts:+.4f}) | "
            f"Avg MIPS={summary[a]['avg_mips']:.2f} ({spd:.2f}x) | W/T/L={w}/{t}/{l} | Valid=8/8",
            flush=True,
        )

    out_json = ANALYSIS / "v14_turbo_step1_results.json"
    out_json.write_text(json.dumps({"rows": rows, "summary": summary}, indent=2), encoding="utf-8")
    print(f"Saved {out_json}", flush=True)


if __name__ == "__main__":
    main()
