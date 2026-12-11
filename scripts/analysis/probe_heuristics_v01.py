#!/usr/bin/env python3
"""
Supplemental diagnostic probe for v01 research (Stage A):
1. Tests basic topological constructive heuristics (EDF, Smith-Topo, Greedy-W) on all 27 tests
   to observe exact feasibility bottlenecks (interval vs budget violations).
2. Measures top-k sparse structure of S and R on valid consecutive arcs.
3. Measures Cost sensitivity of adjacent swaps / relocates in tight_budget vs other families.
"""

import glob
import heapq
import json
import math
import os
from collections import deque
import numpy as np

from survey_tests import parse_instance


def propagate(N, edges, l_raw, r_raw):
    adj = [[] for _ in range(N)]
    in_deg = [0] * N
    for u, v in edges:
        adj[u].append(v)
        in_deg[v] += 1
    q = deque([i for i in range(N) if in_deg[i] == 0])
    topo = []
    ind = in_deg[:]
    while q:
        u = q.popleft()
        topo.append(u)
        for v in adj[u]:
            ind[v] -= 1
            if ind[v] == 0:
                q.append(v)
    anc = [0] * N
    desc = [0] * N
    for u in topo:
        au = anc[u] | (1 << u)
        for v in adj[u]:
            anc[v] |= au
    for u in reversed(topo):
        for v in adj[u]:
            desc[u] |= (1 << v) | desc[v]

    L = l_raw.copy()
    R = r_raw.copy()
    for i in range(N):
        L[i] = max(L[i], anc[i].bit_count() + 1)
        R[i] = min(R[i], N - desc[i].bit_count())
    changed = True
    while changed:
        changed = False
        for u in topo:
            lu1 = L[u] + 1
            for v in adj[u]:
                if lu1 > L[v]:
                    L[v] = lu1
                    changed = True
        for u in reversed(topo):
            ru = R[u]
            for v in adj[u]:
                if R[v] - 1 < ru:
                    ru = R[v] - 1
            if ru < R[u]:
                R[u] = ru
                changed = True
    return adj, in_deg, anc, desc, L, R


def eval_order(d, order):
    N = d["N"]
    L0 = d["L0"]
    B = d["B"]
    Q = d["Q"]
    O = d["O"]
    p_in = d["p_in"]
    p_out = d["p_out"]
    S = d["S"]
    R = d["R"]
    l_raw = d["l_raw"]
    r_raw = d["r_raw"]

    pos = [0] * N
    for idx, u in enumerate(order):
        pos[u] = idx + 1
    int_viol = sum(max(0, int(l_raw[i]) - pos[i]) + max(0, pos[i] - int(r_raw[i])) for i in range(N))
    dag_viol = sum(1 for u, v in d["edges"] if pos[u] >= pos[v])

    t = L0
    cost = 0
    for u in order:
        cost += int(p_in[u]) * t + int(p_out[u]) * int(O[u])
        t += int(O[u])
    bud_excess = max(0.0, (cost - B) / float(B))

    G = sum(float(S[order[k], order[k + 1]]) for k in range(N - 1))
    E = sum(float(R[order[k], order[k + 1]]) for k in range(N - 1))
    Q_sum = float(np.sum(Q))
    U = Q_sum + 100.0 * (N - 1)
    qual = (Q_sum + G) / U if U > 0 else 1.0
    pts = 100.0 * qual * math.exp(-cost / float(B)) * math.exp(-0.002 * E) if (int_viol == 0 and dag_viol == 0 and cost <= B) else 0.0
    return {
        "valid": (int_viol == 0 and dag_viol == 0 and cost <= B),
        "int_viol": int_viol,
        "dag_viol": dag_viol,
        "cost_over_B": cost / float(B),
        "bud_excess": bud_excess,
        "points": pts,
        "G_avg": G / max(1, N - 1),
        "E_avg": E / max(1, N - 1),
    }


def construct_topo(d, adj, in_deg_orig, L, R, mode):
    N = d["N"]
    O = d["O"]
    p_in = d["p_in"]
    S = d["S"]
    Rm = d["R"]
    ratios = [float(O[i]) / float(p_in[i]) for i in range(N)]
    in_deg = in_deg_orig[:]
    avail = [i for i in range(N) if in_deg[i] == 0]
    order = []
    prev = -1
    Q_sum = float(np.sum(d["Q"]))
    denom = Q_sum + 30.0 * max(1, N - 1)

    for pos in range(1, N + 1):
        # Filter ready by L[u] <= pos if any exist
        ready = [u for u in avail if L[u] <= pos]
        cands = ready if ready else avail

        # Must pick any node with R[u] <= pos immediately if available
        urgent = [u for u in cands if R[u] <= pos]
        pool = urgent if urgent else cands

        if mode == "edf_smith":
            best = min(pool, key=lambda u: (int(R[u]), ratios[u], int(L[u])))
        elif mode == "smith_edf":
            best = min(pool, key=lambda u: (ratios[u], int(R[u])))
        elif mode == "greedy_edge_edf":
            if prev == -1:
                best = min(pool, key=lambda u: (int(R[u]), ratios[u]))
            else:
                # Balance urgency (slack = R[u]-pos), edge quality, and smith
                def key_fn(u):
                    slack = int(R[u]) - pos
                    if slack <= 1:
                        return (-1e9 + slack, ratios[u])
                    w = S[prev, u] / denom - 0.002 * Rm[prev, u]
                    return (-w, ratios[u])
                best = min(pool, key=key_fn)
        else:
            raise ValueError(mode)

        order.append(best)
        avail.remove(best)
        for v in adj[best]:
            in_deg[v] -= 1
            if in_deg[v] == 0:
                avail.append(v)
        prev = best
    return order


def main():
    root = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    manifest_path = os.path.join(root, "tests", "generated", "manifest.json")
    manifest = {}
    if os.path.exists(manifest_path):
        with open(manifest_path, "r", encoding="utf-8") as f:
            for item in json.load(f):
                manifest[item["file"]] = item

    paths = sorted(glob.glob(os.path.join(root, "tests", "samples", "*.in"))) + \
            sorted(glob.glob(os.path.join(root, "tests", "generated", "*.in")))

    modes = ["edf_smith", "smith_edf", "greedy_edge_edf"]
    print(f"{'File':<28} {'Grp':<12} | {'EDF+Sm (V/IV/C/Pts)':<24} | {'Sm+EDF (V/IV/C/Pts)':<24} | {'GrdW (V/IV/C/Pts)':<24} | {'S>80/node':>9} {'R<.05/nd':>8}")
    print("-" * 138)

    stats = {m: {"valid": 0, "int_fail": 0, "bud_fail": 0, "pts": []} for m in modes}

    for p in paths:
        fn = os.path.basename(p)
        grp = "samples" if "samples" in p else manifest.get(fn, {}).get("family", "generated")
        d = parse_instance(p)
        adj, in_deg, anc, desc, L, R = propagate(d["N"], d["edges"], d["l_raw"], d["r_raw"])
        N = d["N"]

        # Count high-S and low-R valid outgoing arcs per node
        s80_cnts = []
        r05_cnts = []
        for i in range(N):
            di = desc[i]
            ai = anc[i]
            li, ri = int(L[i]), int(R[i])
            c_s = 0
            c_r = 0
            for j in range(N):
                if i == j:
                    continue
                if ((ai >> j) & 1) or (int(R[j]) < li):
                    continue
                if (di & anc[j]) == 0 and max(li + 1, int(L[j])) <= min(ri + 1, int(R[j])):
                    if d["S"][i, j] >= 80.0:
                        c_s += 1
                    if d["R"][i, j] <= 0.05:
                        c_r += 1
            s80_cnts.append(c_s)
            r05_cnts.append(c_r)

        cells = []
        for m in modes:
            ord_m = construct_topo(d, adj, in_deg, L, R, m)
            res = eval_order(d, ord_m)
            if res["valid"]:
                stats[m]["valid"] += 1
                stats[m]["pts"].append(res["points"])
            else:
                if res["int_viol"] > 0:
                    stats[m]["int_fail"] += 1
                if res["bud_excess"] > 0:
                    stats[m]["bud_fail"] += 1
            tag = "OK" if res["valid"] else "NO"
            cells.append(f"{tag:2} i={res['int_viol']:<4} c={res['cost_over_B']:.3f} p={res['points']:>4.1f}")

        print(f"{fn:<28} {grp:<12} | {cells[0]:<24} | {cells[1]:<24} | {cells[2]:<24} | {np.mean(s80_cnts):>9.2f} {np.mean(r05_cnts):>8.2f}")

    print("\n=== CONSTRUCTIVE HEURISTIC SUMMARY (27 TESTS) ===")
    for m in modes:
        s = stats[m]
        avg_p = sum(s["pts"]) / len(s["pts"]) if s["pts"] else 0.0
        print(f"{m:<18}: valid={s['valid']:>2}/27 | int_fail={s['int_fail']:>2} | bud_fail={s['bud_fail']:>2} | avg_pts_valid={avg_p:.2f}")


if __name__ == "__main__":
    main()
