#!/usr/bin/env python3
"""
Quantitative survey of all instances in tests/samples/ and tests/generated/.
Strictly read-only with respect to src/ and tests/.
"""

import glob
import json
import math
import os
import sys
from collections import deque
from typing import Dict, List, Tuple

import numpy as np


def parse_instance(path: str) -> dict:
    with open(path, "r", encoding="utf-8") as f:
        tokens = f.read().split()
    it = iter(tokens)
    N = int(next(it))
    L0 = int(next(it))
    B = int(next(it))

    Q = np.zeros(N, dtype=np.float64)
    O = np.zeros(N, dtype=np.int64)
    p_in = np.zeros(N, dtype=np.int64)
    p_out = np.zeros(N, dtype=np.int64)
    for i in range(N):
        Q[i] = float(next(it))
        O[i] = int(next(it))
        p_in[i] = int(next(it))
        p_out[i] = int(next(it))

    S = np.zeros((N, N), dtype=np.float64)
    for i in range(N):
        for j in range(N):
            S[i, j] = float(next(it))

    R = np.zeros((N, N), dtype=np.float64)
    for i in range(N):
        for j in range(N):
            R[i, j] = float(next(it))

    M = int(next(it))
    edges: List[Tuple[int, int]] = []
    for _ in range(M):
        u = int(next(it)) - 1
        v = int(next(it)) - 1
        edges.append((u, v))

    l_raw = np.zeros(N, dtype=np.int64)
    r_raw = np.zeros(N, dtype=np.int64)
    for i in range(N):
        l_raw[i] = int(next(it))
        r_raw[i] = int(next(it))

    return {
        "N": N,
        "L0": L0,
        "B": B,
        "Q": Q,
        "O": O,
        "p_in": p_in,
        "p_out": p_out,
        "S": S,
        "R": R,
        "M": M,
        "edges": edges,
        "l_raw": l_raw,
        "r_raw": r_raw,
    }


def analyze_instance(path: str, group: str) -> dict:
    d = parse_instance(path)
    N = d["N"]
    M = d["M"]
    L0 = d["L0"]
    B = d["B"]
    Q = d["Q"]
    O = d["O"]
    p_in = d["p_in"]
    p_out = d["p_out"]
    S = d["S"]
    R = d["R"]
    edges = d["edges"]
    l_raw = d["l_raw"].copy()
    r_raw = d["r_raw"].copy()

    adj = [[] for _ in range(N)]
    in_deg = [0] * N
    for u, v in edges:
        adj[u].append(v)
        in_deg[v] += 1

    # Topological order & longest path (critical chain depth)
    q = deque([i for i in range(N) if in_deg[i] == 0])
    topo = []
    depth = [1] * N
    while q:
        u = q.popleft()
        topo.append(u)
        for v in adj[u]:
            if depth[u] + 1 > depth[v]:
                depth[v] = depth[u] + 1
            in_deg[v] -= 1
            if in_deg[v] == 0:
                q.append(v)
    max_chain = max(depth) if N > 0 else 0

    # Transitive closure using Python big-int bitmasks
    anc = [0] * N
    desc = [0] * N
    for u in topo:
        bit_u = 1 << u
        au = anc[u] | bit_u
        for v in adj[u]:
            anc[v] |= au
    for u in reversed(topo):
        bit_u = 1 << u
        for v in adj[u]:
            desc[u] |= (1 << v) | desc[v]

    tc_edges = sum(a.bit_count() for a in anc)
    total_pairs = N * (N - 1) // 2
    dag_density = (M / total_pairs) if total_pairs > 0 else 0.0
    tc_density = (tc_edges / total_pairs) if total_pairs > 0 else 0.0

    # Domain propagation (Stage 1: DAG + anc/desc cardinality only)
    L1 = l_raw.copy()
    R1 = r_raw.copy()
    for i in range(N):
        L1[i] = max(L1[i], anc[i].bit_count() + 1)
        R1[i] = min(R1[i], N - desc[i].bit_count())
    changed = True
    while changed:
        changed = False
        for u in topo:
            lu1 = L1[u] + 1
            for v in adj[u]:
                if lu1 > L1[v]:
                    L1[v] = lu1
                    changed = True
        for u in reversed(topo):
            ru = R1[u]
            for v in adj[u]:
                if R1[v] - 1 < ru:
                    ru = R1[v] - 1
            if ru < R1[u]:
                R1[u] = ru
                changed = True

    # Domain propagation (Stage 2: + Prefix/Suffix Hall)
    L2 = L1.copy()
    R2 = R1.copy()
    changed = True
    while changed:
        changed = False
        for u in topo:
            lu1 = L2[u] + 1
            for v in adj[u]:
                if lu1 > L2[v]:
                    L2[v] = lu1
                    changed = True
        for u in reversed(topo):
            ru = R2[u]
            for v in adj[u]:
                if R2[v] - 1 < ru:
                    ru = R2[v] - 1
            if ru < R2[u]:
                R2[u] = ru
                changed = True

        # Prefix Hall
        cnt = np.bincount(np.clip(R2, 1, N), minlength=N + 1)
        cum = 0
        for p in range(1, N):
            cum += int(cnt[p])
            if cum == p:
                mask = (R2 > p) & (L2 <= p)
                if np.any(mask):
                    L2[mask] = p + 1
                    changed = True
        # Suffix Hall
        cnt = np.bincount(np.clip(L2, 1, N), minlength=N + 1)
        cum = 0
        for p in range(N, 1, -1):
            cum += int(cnt[p])
            if cum == N - p + 1:
                mask = (L2 < p) & (R2 >= p)
                if np.any(mask):
                    R2[mask] = p - 1
                    changed = True

    raw_w = float(np.mean(r_raw - l_raw + 1))
    prop1_w = float(np.mean(R1 - L1 + 1))
    prop2_w = float(np.mean(R2 - L2 + 1))
    shrink_pct = 100.0 * (1.0 - prop2_w / raw_w) if raw_w > 0 else 0.0
    hall_extra_shrink_pct = 100.0 * (prop1_w - prop2_w) / raw_w if raw_w > 0 else 0.0
    pinned_raw = int(np.sum(l_raw == r_raw))
    pinned_prop = int(np.sum(L2 == R2))

    # Pairwise forced ordering & C_LB vs C_Smith vs C_antiSmith
    C_const = int(L0 * int(np.sum(p_in)) + int(np.sum(p_out * O)))

    # Unconstrained Smith order (ascending O_i / p_in_i)
    ratios = O.astype(np.float64) / p_in.astype(np.float64)
    smith_ord = np.argsort(ratios, kind="mergesort")
    anti_ord = smith_ord[::-1]

    def calc_cost(order: np.ndarray) -> int:
        t = L0
        c = 0
        for idx in order:
            c += int(p_in[idx]) * t + int(p_out[idx]) * int(O[idx])
            t += int(O[idx])
        return c

    C_smith = calc_cost(smith_ord)
    C_anti = calc_cost(anti_ord)

    # Check if unconstrained Smith violates DAG or intervals
    pos_smith = np.empty(N, dtype=np.int64)
    for k, idx in enumerate(smith_ord):
        pos_smith[idx] = k + 1
    smith_dag_viol = sum(1 for u, v in edges if pos_smith[u] >= pos_smith[v])
    smith_int_viol = int(np.sum(np.maximum(0, L2 - pos_smith) + np.maximum(0, pos_smith - R2)))

    # Pairwise C_LB and valid consecutive arcs A
    forced_pairs = 0
    C_var_lb = 0
    valid_arcs = np.zeros((N, N), dtype=bool)
    for i in range(N):
        di = desc[i]
        ai = anc[i]
        li = int(L2[i])
        ri = int(R2[i])
        Oi = int(O[i])
        pi_i = int(p_in[i])
        for j in range(i + 1, N):
            bit_j = 1 << j
            lj = int(L2[j])
            rj = int(R2[j])
            Oj = int(O[j])
            pi_j = int(p_in[j])
            i_before_j = bool((di & bit_j) or (ri < lj))
            j_before_i = bool((ai & bit_j) or (rj < li))
            if i_before_j:
                forced_pairs += 1
                C_var_lb += Oi * pi_j
            elif j_before_i:
                forced_pairs += 1
                C_var_lb += Oj * pi_i
            else:
                C_var_lb += min(Oi * pi_j, Oj * pi_i)

            # Consecutive arc checks: (i->j) and (j->i)
            if not j_before_i:
                if (di & anc[j]) == 0 and max(li + 1, lj) <= min(ri + 1, rj):
                    valid_arcs[i, j] = True
            if not i_before_j:
                if (desc[j] & ai) == 0 and max(lj + 1, li) <= min(rj + 1, ri):
                    valid_arcs[j, i] = True

    C_lb = C_const + C_var_lb
    forced_pair_pct = 100.0 * forced_pairs / total_pairs if total_pairs > 0 else 0.0
    total_dir_arcs = N * (N - 1)
    valid_arc_cnt = int(np.sum(valid_arcs))
    pruned_arc_pct = 100.0 * (1.0 - valid_arc_cnt / total_dir_arcs) if total_dir_arcs > 0 else 0.0

    # S and R statistics (off-diagonal and valid arcs)
    off_mask = ~np.eye(N, dtype=bool)
    S_off = S[off_mask]
    R_off = R[off_mask]
    S_val = S[valid_arcs] if valid_arc_cnt > 0 else S_off
    R_val = R[valid_arcs] if valid_arc_cnt > 0 else R_off

    # Top-1 valid out-edge S and Min-1 valid out-edge R
    top1_S_list = []
    min1_R_list = []
    for i in range(N):
        row_mask = valid_arcs[i]
        if np.any(row_mask):
            top1_S_list.append(float(np.max(S[i, row_mask])))
            min1_R_list.append(float(np.min(R[i, row_mask])))
    top1_S_mean = float(np.mean(top1_S_list)) if top1_S_list else 0.0
    min1_R_mean = float(np.mean(min1_R_list)) if min1_R_list else 0.0

    corr_SR = 0.0
    if len(S_val) > 2 and np.std(S_val) > 1e-12 and np.std(R_val) > 1e-12:
        corr_SR = float(np.corrcoef(S_val, R_val)[0, 1])

    # Marginal sensitivity scale for F(pi)
    Q_sum = float(np.sum(Q))
    G_typical = max(1.0, (N - 1) * float(np.mean(S_val)))
    # Gain from replacing an average edge with a p95 edge
    dF_S_edge = (float(np.percentile(S_val, 95)) - float(np.mean(S_val))) / (Q_sum + G_typical)
    # Risk reduction from replacing an average edge with a p05 edge
    dF_R_edge = 0.002 * (float(np.mean(R_val)) - float(np.percentile(R_val, 5)))
    # Total span of each term across the whole permutation:
    # S span: ln((Q + (N-1)*top1_S)/(Q + (N-1)*mean_S))
    span_G = math.log((Q_sum + (N - 1) * max(top1_S_mean, float(np.mean(S_val)))) / max(1e-9, Q_sum + (N - 1) * float(np.mean(S_val))))
    # Cost span: (C_anti - C_smith) / B
    span_Cost_full = (C_anti - C_smith) / float(B)
    # Risk span: 0.002 * (N-1) * (mean_R - min1_R)
    span_E = 0.002 * (N - 1) * max(0.0, float(np.mean(R_val)) - min1_R_mean)

    return {
        "file": os.path.basename(path),
        "group": group,
        "N": N,
        "M": M,
        "deg_avg": M / N if N > 0 else 0.0,
        "dag_density": dag_density,
        "tc_density": tc_density,
        "max_chain": max_chain,
        "max_chain_pct": 100.0 * max_chain / N if N > 0 else 0.0,
        "forced_pair_pct": forced_pair_pct,
        "pruned_arc_pct": pruned_arc_pct,
        "raw_w": raw_w,
        "raw_w_pct": 100.0 * raw_w / N if N > 0 else 0.0,
        "prop1_w": prop1_w,
        "prop2_w": prop2_w,
        "prop2_w_pct": 100.0 * prop2_w / N if N > 0 else 0.0,
        "shrink_pct": shrink_pct,
        "hall_extra_pct": hall_extra_shrink_pct,
        "pinned_raw": pinned_raw,
        "pinned_prop": pinned_prop,
        "C_const_over_B": C_const / float(B),
        "C_smith_over_B": C_smith / float(B),
        "C_lb_over_B": C_lb / float(B),
        "slack_smith_pct": 100.0 * (B - C_smith) / float(B),
        "slack_lb_pct": 100.0 * (B - C_lb) / float(B),
        "smith_dag_viol": smith_dag_viol,
        "smith_int_viol": smith_int_viol,
        "cost_var_span_B": span_Cost_full,
        "S_mean": float(np.mean(S_off)),
        "S_std": float(np.std(S_off)),
        "S_p95": float(np.percentile(S_off, 95)),
        "S_p99": float(np.percentile(S_off, 99)),
        "S_max": float(np.max(S_off)),
        "S_gt50_pct": 100.0 * float(np.mean(S_off > 50.0)),
        "S_top1_val_mean": top1_S_mean,
        "R_mean": float(np.mean(R_off)),
        "R_std": float(np.std(R_off)),
        "R_p05": float(np.percentile(R_off, 5)),
        "R_p95": float(np.percentile(R_off, 95)),
        "R_min1_val_mean": min1_R_mean,
        "corr_SR": corr_SR,
        "span_G": span_G,
        "span_Cost_full": span_Cost_full,
        "span_E": span_E,
        "dF_S_edge": dF_S_edge,
        "dF_R_edge": dF_R_edge,
        "O_zero_cnt": int(np.sum(O == 0)),
        "smith_cv": float(np.std(ratios) / max(1e-9, np.mean(ratios))),
    }


def main():
    root = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    manifest_path = os.path.join(root, "tests", "generated", "manifest.json")
    manifest = {}
    if os.path.exists(manifest_path):
        with open(manifest_path, "r", encoding="utf-8") as f:
            for item in json.load(f):
                manifest[item["file"]] = item

    records = []
    for p in sorted(glob.glob(os.path.join(root, "tests", "samples", "*.in"))):
        records.append(analyze_instance(p, "samples"))
    for p in sorted(glob.glob(os.path.join(root, "tests", "generated", "*.in"))):
        fn = os.path.basename(p)
        grp = manifest.get(fn, {}).get("family", "generated")
        records.append(analyze_instance(p, grp))

    # Print per-test table
    print("=== PER-TEST STRUCTURAL SURVEY (27 TESTS) ===")
    hdr = (
        f"{'File':<28} {'Grp':<12} {'N':>4} {'M':>5} {'TC%':>5} {'Chn%':>5} "
        f"{'RawW':>6} {'PrpW':>6} {'Shrk%':>5} {'Pin':>4} {'PrnA%':>5} "
        f"{'CSm/B':>6} {'CLB/B':>6} {'SmSlk%':>6} {'SmV':>5} "
        f"{'S_mn':>5} {'S_sd':>5} {'S_t1':>5} {'R_mn':>5} {'R_sd':>5} {'R_m1':>5}"
    )
    print(hdr)
    print("-" * len(hdr))
    for r in records:
        sm_v = r["smith_dag_viol"] + r["smith_int_viol"]
        print(
            f"{r['file']:<28} {r['group']:<12} {r['N']:>4} {r['M']:>5} "
            f"{r['tc_density']*100:>5.1f} {r['max_chain_pct']:>5.1f} "
            f"{r['raw_w']:>6.1f} {r['prop2_w']:>6.1f} {r['shrink_pct']:>5.1f} {r['pinned_prop']:>4} {r['pruned_arc_pct']:>5.1f} "
            f"{r['C_smith_over_B']:>6.3f} {r['C_lb_over_B']:>6.3f} {r['slack_smith_pct']:>6.1f} {sm_v:>5} "
            f"{r['S_mean']:>5.1f} {r['S_std']:>5.1f} {r['S_top1_val_mean']:>5.1f} "
            f"{r['R_mean']:>5.2f} {r['R_std']:>5.2f} {r['R_min1_val_mean']:>5.2f}"
        )

    # Print group summary
    print("\n=== GROUP SUMMARY ===")
    groups = ["samples", "gain", "tight_budget", "risk", "dense_dag", "mixed"]
    ghdr = (
        f"{'Group':<13} {'Cnt':>3} {'AvgM/N':>6} {'TC%':>6} {'Forced%':>7} {'PrpW%':>6} {'Shrk%':>6} {'Hall+%':>6} {'PrnA%':>6} "
        f"{'CSm/B':>6} {'CLB/B':>6} {'C_Span':>6} {'SpanG':>6} {'SpanE':>6} {'S_p95':>6} {'S>50%':>6} {'R_sd':>5} {'CorrSR':>7}"
    )
    print(ghdr)
    print("-" * len(ghdr))
    for g in groups:
        sub = [r for r in records if r["group"] == g]
        if not sub:
            continue
        avg = lambda k: sum(x[k] for x in sub) / len(sub)
        print(
            f"{g:<13} {len(sub):>3} {avg('deg_avg'):>6.2f} {avg('tc_density')*100:>6.1f} {avg('forced_pair_pct'):>7.1f} "
            f"{avg('prop2_w_pct'):>6.1f} {avg('shrink_pct'):>6.1f} {avg('hall_extra_pct'):>6.2f} {avg('pruned_arc_pct'):>6.1f} "
            f"{avg('C_smith_over_B'):>6.3f} {avg('C_lb_over_B'):>6.3f} {avg('cost_var_span_B'):>6.2f} "
            f"{avg('span_G'):>6.3f} {avg('span_E'):>6.3f} {avg('S_p95'):>6.1f} {avg('S_gt50_pct'):>6.1f} "
            f"{avg('R_std'):>5.3f} {avg('corr_SR'):>7.3f}"
        )

    # Print additional edge-level & N=500 details
    print("\n=== N=500 & EXTREME CASE SNAPSHOT ===")
    for r in records:
        if r["N"] >= 350 or r["group"] == "samples":
            print(
                f"{r['file']:<28} N={r['N']:>3} C_const/B={r['C_const_over_B']:.3f} "
                f"C_sm/B={r['C_smith_over_B']:.3f} C_lb/B={r['C_lb_over_B']:.3f} "
                f"dF_S={r['dF_S_edge']:.5f} dF_R={r['dF_R_edge']:.5f} "
                f"SpanG={r['span_G']:.3f} SpanE={r['span_E']:.3f} C_Span={r['cost_var_span_B']:.2f} "
                f"Pin={r['pinned_raw']}->{r['pinned_prop']} O=0:{r['O_zero_cnt']}"
            )

    out_json = os.path.join(os.path.dirname(__file__), "survey_results.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(records, f, indent=2)
    print(f"\nSaved detailed JSON to {out_json}")


if __name__ == "__main__":
    main()
