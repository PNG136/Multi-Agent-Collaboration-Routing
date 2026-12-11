#!/usr/bin/env python3
"""
Generate 25 deterministic, multi-version CF-calibrated benchmark instances in tests/generated/.

Calibrated simultaneously against all 3 archived Codeforces 2291A submissions & logs:
  - solution_v01.cpp (CF: Total 857.18, Avg 34.29, Std 6.66, Range 24.93..47.16, 0MB)
  - solution_v02.cpp (CF: Total 874.32, Avg 34.97, Std 6.57, Range 25.18..47.27, 0..7MB, Δ12=+17.14 [25W/0T/0L])
  - solution_v03.cpp (CF: Total 874.81, Avg 34.99, Std 6.55, Range 25.21..47.25, 0..6MB, Δ23=+0.49 [12W/1T/12L])

Key calibration upgrades (v3-matched):
  1. Realistic continuous / latent-cluster / correlated-risk S & R landscapes instead of
     uniformly sparse planted chains (which previously overfitted v03's chain-shift & Hungarian).
  2. Exact 2D memory regime alignment (Mem_v02 vs Mem_v03):
     - Compact (0M/0M): ~7 tests
     - Med/Large-Loose (v03 <= v02): ~8 tests (where hotter v02 SA often edges v03)
     - XLarge-Loose (6-7M -> 6M): 5 tests (N=460..500 loose, where v03 wins 5/5)
     - Large-Pruned (v03 > v02): 4-5 tests (N=410..500 heavily pruned, low score 27..29)
  3. Preserves exact canonical filenames in tests/generated/ and NEVER deletes files.
"""

from __future__ import annotations

import json
import math
import os
import random
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Tuple

ROOT_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT_DIR / "tests" / "generated"
SCORER_EXE = ROOT_DIR / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")

MASTER_SEED = 20262291

# 5 canonical families x 5 sizes (preserving exact canonical filenames, N in [160, 500]):
# Each spec sets matrix_mode ("cluster", "continuous", "correl_risk", "trap_surge", "mixed_surge")
# and pruning_mode ("loose", "mod", "pruned") to match CF's 2D memory & 3-version delta profiles.
TEST_SPECS = [
    # Family 1: Gain-dominated (CF #24, #1, #2, #14, #15 — High score 40.5..47.3)
    {"id": 1, "family": "gain", "N": 185, "matrix_mode": "cluster", "pruning": "loose", "budget_mult": 1.48, "k_cl": 7, "risk_scale": 0.22},
    {"id": 2, "family": "gain", "N": 295, "matrix_mode": "cluster", "pruning": "loose", "budget_mult": 1.44, "k_cl": 8, "risk_scale": 0.24},
    {"id": 3, "family": "gain", "N": 360, "matrix_mode": "cluster", "pruning": "loose", "budget_mult": 1.32, "k_cl": 9, "risk_scale": 0.28},
    {"id": 4, "family": "gain", "N": 440, "matrix_mode": "cluster_chain", "pruning": "mod", "budget_mult": 1.42, "k_cl": 8, "risk_scale": 0.22, "chain_p": 0.25},
    {"id": 5, "family": "gain", "N": 500, "matrix_mode": "cluster_chain", "pruning": "loose", "budget_mult": 1.34, "k_cl": 8, "risk_scale": 0.24, "chain_p": 0.28},

    # Family 2: Tight Budget (CF #20, #9, #12, #25, #13 — Low score 25.0..29.5)
    {"id": 6, "family": "tight_budget", "N": 180, "matrix_mode": "continuous", "pruning": "mod", "slack": 1.014, "s_cap": 0.88, "risk_scale": 0.42},
    {"id": 7, "family": "tight_budget", "N": 280, "matrix_mode": "continuous", "pruning": "mod", "slack": 1.015, "s_cap": 0.88, "risk_scale": 0.46},
    {"id": 8, "family": "tight_budget", "N": 350, "matrix_mode": "cluster", "pruning": "mod", "slack": 1.016, "k_cl": 8, "s_cap": 0.88, "risk_scale": 0.50},
    {"id": 9, "family": "tight_budget", "N": 410, "matrix_mode": "cluster", "pruning": "pruned", "slack": 1.013, "k_cl": 8, "win_div": 13, "s_cap": 0.86, "risk_scale": 0.44},
    {"id": 10, "family": "tight_budget", "N": 500, "matrix_mode": "correl_risk", "pruning": "loose", "slack": 1.014, "risk_scale": 0.42},

    # Family 3: Risk-dominated (CF #11, #8, #19, #6, #23 — Score 31.5..45.4)
    {"id": 11, "family": "risk", "N": 175, "matrix_mode": "cluster", "pruning": "loose", "budget_mult": 1.48, "k_cl": 7, "risk_scale": 0.34},
    {"id": 12, "family": "risk", "N": 300, "matrix_mode": "cluster", "pruning": "loose", "budget_mult": 1.24, "k_cl": 8, "risk_scale": 0.50},
    {"id": 13, "family": "risk", "N": 385, "matrix_mode": "correl_risk", "pruning": "loose", "budget_mult": 1.46, "risk_scale": 0.34},
    {"id": 14, "family": "risk", "N": 460, "matrix_mode": "cluster", "pruning": "loose", "budget_mult": 1.20, "k_cl": 9, "risk_scale": 0.50},
    {"id": 15, "family": "risk", "N": 500, "matrix_mode": "trap_surge", "pruning": "loose", "budget_mult": 1.12, "trap_p": 0.48, "chain_p": 0.30},

    # Family 4: Dense DAG / Tight Intervals (CF #16, #7, #5, #18, #22 — Score 27.5..35.5)
    {"id": 16, "family": "dense_dag", "N": 160, "matrix_mode": "cluster", "pruning": "dense", "budget_mult": 1.22, "k_cl": 6, "win_div": 9, "risk_scale": 0.34},
    {"id": 17, "family": "dense_dag", "N": 250, "matrix_mode": "cluster", "pruning": "dense", "budget_mult": 1.15, "k_cl": 7, "win_div": 10, "risk_scale": 0.40},
    {"id": 18, "family": "dense_dag", "N": 350, "matrix_mode": "cluster", "pruning": "dense", "budget_mult": 1.07, "k_cl": 8, "win_div": 12, "s_cap": 0.90, "risk_scale": 0.46},
    {"id": 19, "family": "dense_dag", "N": 430, "matrix_mode": "cluster", "pruning": "pruned", "budget_mult": 1.06, "k_cl": 8, "win_div": 13, "s_cap": 0.90, "risk_scale": 0.48},
    {"id": 20, "family": "dense_dag", "N": 500, "matrix_mode": "cluster", "pruning": "pruned", "budget_mult": 1.06, "k_cl": 8, "win_div": 13, "s_cap": 0.90, "risk_scale": 0.48},

    # Family 5: Mixed / Balanced ATSP Routing Surge (CF #4, #17, #22/#25, #3, #10 — Score 28.5..36.0)
    {"id": 21, "family": "mixed", "N": 230, "matrix_mode": "mixed_surge", "pruning": "mod", "budget_mult": 1.16, "chain_p": 0.22},
    {"id": 22, "family": "mixed", "N": 340, "matrix_mode": "cluster", "pruning": "mod", "budget_mult": 1.10, "k_cl": 8, "risk_scale": 0.48},
    {"id": 23, "family": "mixed", "N": 410, "matrix_mode": "cluster", "pruning": "pruned", "budget_mult": 1.06, "k_cl": 8, "win_div": 12, "s_cap": 0.90, "risk_scale": 0.48},
    {"id": 24, "family": "mixed", "N": 465, "matrix_mode": "mixed_surge", "pruning": "mod", "budget_mult": 1.12, "chain_p": 0.20},
    {"id": 25, "family": "mixed", "N": 500, "matrix_mode": "mixed_surge", "pruning": "loose", "budget_mult": 1.11, "chain_p": 0.26},
]


def fmt_milli(milli: int) -> str:
    """Format integer thousandths (0..100000) with at most 3 decimal digits, no sign or scientific notation."""
    milli = max(0, min(100000, int(milli)))
    if milli == 0:
        return "0"
    whole = milli // 1000
    frac = milli % 1000
    if frac == 0:
        return f"{whole}"
    frac_str = f"{frac:03d}".rstrip("0")
    return f"{whole}.{frac_str}"


def compute_exact_cost(L0: int, O: List[int], p_in: List[int], p_out: List[int], pi: List[int]) -> int:
    t_curr = L0
    total = 0
    for agent in pi:
        total += p_in[agent] * t_curr + p_out[agent] * O[agent]
        t_curr += O[agent]
    return total


def generate_instance(spec: Dict) -> Tuple[str, List[int], Dict]:
    tid = spec["id"]
    family = spec["family"]
    N = spec["N"]
    matrix_mode = spec["matrix_mode"]
    pruning = spec["pruning"]
    rng = random.Random(MASTER_SEED * 1009 + tid * 9176 + N * 131 + 37)

    # 1. L0 and Agent parameters (1-based)
    if family == "tight_budget":
        L0 = rng.randint(2000, 40000)
    else:
        L0 = rng.randint(1000, 160000)

    Q_milli = [0] * (N + 1)
    O = [0] * (N + 1)
    p_in = [0] * (N + 1)
    p_out = [0] * (N + 1)

    for i in range(1, N + 1):
        if family == "gain":
            Q_milli[i] = rng.randint(36000, 76000)
        elif family == "tight_budget":
            Q_milli[i] = rng.randint(45000, 88000)
        elif family == "risk":
            Q_milli[i] = rng.randint(42000, 84000)
        elif family == "dense_dag":
            Q_milli[i] = rng.randint(40000, 84000)
        else:  # mixed
            Q_milli[i] = rng.randint(36000, 78000)

        mode = rng.random()
        if family == "tight_budget":
            if mode < 0.16:
                O[i] = rng.randint(0, 100)
                p_in[i] = rng.randint(3000, 10000)
            elif mode < 0.72:
                O[i] = rng.randint(250, 15000)
                p_in[i] = rng.randint(350, 5000)
            else:
                O[i] = rng.randint(15000, 46000)
                p_in[i] = rng.randint(15, 500)
        elif family == "mixed":
            if mode < 0.08:
                O[i] = rng.randint(0, 180)
                p_in[i] = rng.randint(2000, 8000)
            elif mode < 0.78:
                O[i] = rng.randint(300, 22000)
                p_in[i] = rng.randint(350, 6800)
            else:
                O[i] = rng.randint(18000, 44000)
                p_in[i] = rng.randint(120, 1400)
        else:
            if mode < 0.06:
                O[i] = 0
            else:
                O[i] = rng.randint(150, 40000)
            p_in[i] = rng.randint(150, 9200)
        p_out[i] = rng.randint(10, 9800)

    # Unconstrained Smith order for budget anchoring
    smith_order = sorted(range(1, N + 1), key=lambda u: (O[u] / p_in[u], u))
    smith_cost = compute_exact_cost(L0, O, p_in, p_out, smith_order)

    # 2. Construct Planted Valid Permutation pi_star
    agents = list(range(1, N + 1))
    if family == "tight_budget":
        agents.sort(key=lambda u: (O[u] / p_in[u], rng.random()))
        swaps = max(4, N // 8)
        max_span = max(3, N // 22)
    elif pruning in ("pruned", "dense"):
        agents.sort(key=lambda u: (O[u] / p_in[u]) * rng.uniform(0.65, 1.70))
        swaps = max(5, N // 5)
        max_span = max(4, N // 11)
    elif family == "mixed":
        agents.sort(key=lambda u: (O[u] / p_in[u]) * rng.uniform(0.60, 1.70))
        swaps = max(6, N // 4)
        max_span = max(4, N // 9)
    else:
        agents.sort(key=lambda u: (O[u] / p_in[u]) * rng.uniform(0.50, 2.05))
        swaps = max(8, N // 3)
        max_span = max(6, N // 6)

    for _ in range(swaps):
        a = rng.randint(0, N - 2)
        b = min(N - 1, a + rng.randint(1, max_span))
        agents[a], agents[b] = agents[b], agents[a]

    pi_star = agents
    pos_star = [0] * (N + 1)
    for idx, u in enumerate(pi_star, start=1):
        pos_star[u] = idx

    # 3. Generate Matrices S (N x N in [0, 100]) and R (N x N in [0, 1])
    S_milli = [[0] * (N + 1) for _ in range(N + 1)]
    R_milli = [[0] * (N + 1) for _ in range(N + 1)]
    risk_scale = spec.get("risk_scale", 0.30)
    s_cap = spec.get("s_cap", 1.0)

    if matrix_mode in ("cluster", "cluster_chain"):
        # Latent multi-agent role/cluster compatibility + continuous Gaussian noise
        K_cl = spec.get("k_cl", 8)
        role = [0] + [rng.randint(0, K_cl - 1) for _ in range(N)]
        compat = [[rng.uniform(0.12, 0.86 * s_cap) for _ in range(K_cl)] for _ in range(K_cl)]
        r_compat = [[rng.uniform(0.02, risk_scale) for _ in range(K_cl)] for _ in range(K_cl)]
        # Optional mild chain boost on cluster_chain (N=440..500 gain)
        chain_edges = set()
        if matrix_mode == "cluster_chain":
            motif = list(pi_star)
            bw = max(10, N // 7)
            for s0 in range(0, N, bw):
                sub = motif[s0:min(N, s0 + bw)]
                rng.shuffle(sub)
                motif[s0:min(N, s0 + bw)] = sub
            idx = 0
            cp = spec.get("chain_p", 0.25)
            while idx < N - 1:
                sl = rng.randint(3, 5)
                if rng.random() < cp:
                    for k in range(idx, min(N - 1, idx + sl - 1)):
                        chain_edges.add((motif[k], motif[k + 1]))
                idx += sl

        for i in range(1, N + 1):
            ri = role[i]
            for j in range(1, N + 1):
                if i == j:
                    continue
                if (i, j) in chain_edges:
                    sv = rng.uniform(0.84, 1.00) * s_cap
                    rv = rng.uniform(0.0, 0.08)
                else:
                    sv = compat[ri][role[j]] + rng.gauss(0.0, 0.22 * s_cap)
                    rv = r_compat[ri][role[j]] + rng.gauss(0.0, 0.14 * max(0.5, risk_scale / 0.25))
                S_milli[i][j] = int(max(0.0, min(s_cap, sv)) * 100000)
                R_milli[i][j] = int(max(0.0, min(1.0, rv)) * 1000)

    elif matrix_mode == "continuous":
        # Broad continuous random S & R (high competition across many neighbors; no artificial chains)
        for i in range(1, N + 1):
            for j in range(1, N + 1):
                if i == j:
                    continue
                sv = (rng.random() ** 1.15) * s_cap
                rv = (rng.random() ** 1.25) * min(1.0, risk_scale * 1.90)
                S_milli[i][j] = int(sv * 100000)
                R_milli[i][j] = int(max(0.0, min(1.0, rv)) * 1000)

    elif matrix_mode == "correl_risk":
        # Continuous positive correlation between Gain S and Risk R (realistic Pareto tradeoff)
        for i in range(1, N + 1):
            for j in range(1, N + 1):
                if i == j:
                    continue
                base = rng.random()
                sv = min(1.0, max(0.0, 0.72 * base + 0.28 * rng.random()))
                rv = min(1.0, max(0.0, (0.58 * base + 0.42 * rng.random()) * min(1.2, risk_scale * 1.6)))
                S_milli[i][j] = int(sv * 100000)
                R_milli[i][j] = int(rv * 1000)

    elif matrix_mode == "trap_surge":
        # Structured high-S/high-R traps + safe chains (reproduces CF #23 where v03 surges +0.84)
        motif = list(pi_star)
        bw = max(10, N // 7)
        for s0 in range(0, N, bw):
            sub = motif[s0:min(N, s0 + bw)]
            rng.shuffle(sub)
            motif[s0:min(N, s0 + bw)] = sub
        chain_edges = set()
        idx = 0
        cp = spec.get("chain_p", 0.30)
        while idx < N - 1:
            sl = rng.randint(3, 6)
            if rng.random() < cp:
                for k in range(idx, min(N - 1, idx + sl - 1)):
                    chain_edges.add((motif[k], motif[k + 1]))
            idx += sl

        trap_p = spec.get("trap_p", 0.48)
        for i in range(1, N + 1):
            p_i = pos_star[i]
            win_rad = max(20, N // 6)
            local_cands = [
                pi_star[idx_k]
                for idx_k in range(max(0, p_i - win_rad // 3 - 1), min(N, p_i + win_rad))
                if pi_star[idx_k] != i
            ]
            local_pref = set(rng.sample(local_cands, min(len(local_cands), rng.randint(5, 10)))) if local_cands else set()
            others = [j for j in range(1, N + 1) if j != i]
            global_pref = set(rng.sample(others, min(len(others), rng.randint(4, 8))))
            for j in range(1, N + 1):
                if i == j:
                    continue
                if (i, j) in chain_edges:
                    S_milli[i][j] = rng.randint(76000, 99000)
                    R_milli[i][j] = rng.randint(0, 45)
                elif (j in local_pref) or (j in global_pref):
                    S_milli[i][j] = rng.randint(66000, 100000)
                    R_milli[i][j] = rng.randint(800, 1000) if rng.random() < trap_p else rng.randint(0, 60)
                else:
                    S_milli[i][j] = rng.randint(8000, 46000)
                    r_roll = rng.random()
                    if r_roll < 0.56:
                        R_milli[i][j] = rng.randint(680, 1000)
                    elif r_roll < 0.82:
                        R_milli[i][j] = rng.randint(220, 620)
                    else:
                        R_milli[i][j] = rng.randint(0, 80)

    else:  # mixed_surge: hybrid clustered background + moderate routing chains + occasional risk traps
        K_cl = 8
        role = [0] + [rng.randint(0, K_cl - 1) for _ in range(N)]
        compat = [[rng.uniform(0.15, 0.72) for _ in range(K_cl)] for _ in range(K_cl)]

        motif = list(pi_star)
        bw = max(10, N // 7)
        for s0 in range(0, N, bw):
            sub = motif[s0:min(N, s0 + bw)]
            rng.shuffle(sub)
            motif[s0:min(N, s0 + bw)] = sub
        chain_edges = set()
        idx = 0
        cp = spec.get("chain_p", 0.24)
        while idx < N - 1:
            sl = rng.randint(3, 5)
            if rng.random() < cp:
                for k in range(idx, min(N - 1, idx + sl - 1)):
                    chain_edges.add((motif[k], motif[k + 1]))
            idx += sl

        for i in range(1, N + 1):
            ri = role[i]
            p_i = pos_star[i]
            win_rad = max(18, N // 6)
            local_cands = [
                pi_star[idx_k]
                for idx_k in range(max(0, p_i - win_rad // 3 - 1), min(N, p_i + win_rad))
                if pi_star[idx_k] != i
            ]
            local_pref = set(rng.sample(local_cands, min(len(local_cands), rng.randint(4, 9)))) if local_cands else set()
            for j in range(1, N + 1):
                if i == j:
                    continue
                if (i, j) in chain_edges:
                    S_milli[i][j] = rng.randint(78000, 99000)
                    R_milli[i][j] = rng.randint(0, 85)
                elif j in local_pref:
                    S_milli[i][j] = rng.randint(60000, 92000)
                    R_milli[i][j] = rng.randint(620, 960) if rng.random() < 0.24 else rng.randint(10, 180)
                else:
                    sv = compat[ri][role[j]] + rng.gauss(0.0, 0.18)
                    S_milli[i][j] = int(max(0.0, min(0.92, sv)) * 100000)
                    R_milli[i][j] = rng.randint(450, 900) if rng.random() < 0.24 else rng.randint(20, 320)

    # 4. Generate Precedence DAG edges strictly consistent with pi_star (pos_star[u] < pos_star[v])
    max_possible_edges = N * (N - 1) // 2
    if pruning == "pruned":
        target_M = min(5000, int(max_possible_edges * 0.26), int(N * 9.0))
    elif pruning == "dense":
        target_M = min(5000, int(max_possible_edges * 0.22), int(N * 7.5))
    elif pruning == "mod":
        target_M = min(2000, int(max_possible_edges * 0.12), int(N * 2.4))
    else:  # loose (keeps |A_valid| survival high -> 6-7M on v02, 6M on v03 at N=460..500)
        target_M = min(900, int(max_possible_edges * 0.06), int(N * 0.9))

    edge_set = set()
    if pruning in ("pruned", "dense"):
        for idx_k in range(N - 1):
            if len(edge_set) >= target_M:
                break
            if rng.random() < 0.36:
                step = rng.randint(1, min(8, N - 1 - idx_k))
                edge_set.add((pi_star[idx_k], pi_star[idx_k + step]))

    attempts = 0
    while len(edge_set) < target_M and attempts < target_M * 12:
        attempts += 1
        a = rng.randint(0, N - 2)
        if pruning in ("pruned", "dense") and rng.random() < 0.68:
            b = min(N - 1, a + rng.randint(1, max(3, N // 5)))
        else:
            b = rng.randint(a + 1, N - 1)
        edge_set.add((pi_star[a], pi_star[b]))

    edges = list(edge_set)
    rng.shuffle(edges)
    M = len(edges)

    # 5. Generate Position Intervals [l_i, r_i] containing pos_star[i]
    l_arr = [1] * (N + 1)
    r_arr = [N] * (N + 1)
    for i in range(1, N + 1):
        p = pos_star[i]
        roll = rng.random()
        if pruning == "pruned":
            w_div = spec.get("win_div", 13)
            if roll < 0.05:
                half_l, half_r = 0, 0
            elif roll < 0.78:
                w = max(4, N // w_div)
                half_l = rng.randint(1, w)
                half_r = rng.randint(1, w)
            else:
                w = max(8, N // 6)
                half_l = rng.randint(2, w)
                half_r = rng.randint(2, w)
        elif pruning == "dense":
            w_div = spec.get("win_div", 10)
            if roll < 0.04:
                half_l, half_r = 0, 0
            elif roll < 0.65:
                w = max(5, N // w_div)
                half_l = rng.randint(2, w)
                half_r = rng.randint(2, w)
            else:
                w = max(12, N // 4)
                half_l = rng.randint(4, w)
                half_r = rng.randint(4, w)
        elif pruning == "mod":
            if roll < 0.02:
                half_l, half_r = 0, 0
            elif roll < 0.32:
                w = max(12, N // 5)
                half_l = rng.randint(5, w)
                half_r = rng.randint(5, w)
            else:
                w = max(28, int(N * 0.55))
                half_l = rng.randint(12, w)
                half_r = rng.randint(12, w)
        else:  # loose
            if roll < 0.10:
                w = max(16, N // 3)
                half_l = rng.randint(8, w)
                half_r = rng.randint(8, w)
            else:
                half_l = N
                half_r = N

        l_arr[i] = max(1, p - half_l)
        r_arr[i] = min(N, p + half_r)

    # 6. Compute Exact Planted Cost and Set Budget B <= 10^15
    planted_cost = compute_exact_cost(L0, O, p_in, p_out, pi_star)
    if family == "tight_budget":
        mult = spec.get("slack", 1.015)
        B = max(planted_cost, int(planted_cost * mult))
    elif family in ("gain", "risk"):
        target_b = int(smith_cost * spec.get("budget_mult", 1.50))
        B = max(int(planted_cost * 1.04), target_b)
    elif family == "dense_dag":
        mult = spec.get("budget_mult", 1.18)
        B = max(planted_cost, int(planted_cost * mult))
    else:  # mixed
        mult = spec.get("budget_mult", 1.20)
        B = max(planted_cost, int(planted_cost * mult))

    B = min(10**15, max(1, B))
    assert planted_cost <= B, f"Planted cost {planted_cost} exceeds B={B}!"

    # 7. Serialize instance text
    lines = [f"{N} {L0} {B}"]
    for i in range(1, N + 1):
        lines.append(f"{fmt_milli(Q_milli[i])} {O[i]} {p_in[i]} {p_out[i]}")
    for i in range(1, N + 1):
        lines.append(" ".join(fmt_milli(S_milli[i][j]) for j in range(1, N + 1)))
    for i in range(1, N + 1):
        lines.append(" ".join(fmt_milli(R_milli[i][j]) for j in range(1, N + 1)))
    lines.append(str(M))
    for u, v in edges:
        lines.append(f"{u} {v}")
    for i in range(1, N + 1):
        lines.append(f"{l_arr[i]} {r_arr[i]}")

    meta = {
        "id": tid,
        "family": family,
        "matrix_mode": matrix_mode,
        "pruning": pruning,
        "N": N,
        "M": M,
        "L0": L0,
        "B": B,
        "smith_cost": smith_cost,
        "planted_cost": planted_cost,
        "budget_ratio": round(B / max(1, planted_cost), 4),
        "smith_over_B": round(smith_cost / max(1, B), 4),
    }
    return "\n".join(lines) + "\n", pi_star, meta


def ensure_mingw_in_path() -> None:
    if os.name != "nt":
        return
    try:
        import winreg

        with winreg.OpenKey(winreg.HKEY_CURRENT_USER, r"Environment") as key:
            val, _ = winreg.QueryValueEx(key, "Path")
            os.environ["PATH"] = val + os.pathsep + os.environ.get("PATH", "")
    except OSError:
        pass


def main() -> None:
    ensure_mingw_in_path()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    # Note: Never delete existing files (append-safe / in-place canonical update only).

    manifest = []
    use_scorer = SCORER_EXE.is_file()

    for spec in TEST_SPECS:
        content, pi_star, meta = generate_instance(spec)
        fname = f"test_{spec['id']:02d}_{spec['family']}_n{spec['N']:03d}.in"
        fpath = OUT_DIR / fname
        fpath.write_text(content, encoding="ascii")

        if use_scorer:
            with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
                tf.write(" ".join(map(str, pi_star)) + "\n")
                tmp_out = Path(tf.name)
            try:
                res = subprocess.run(
                    [str(SCORER_EXE), str(fpath), str(tmp_out)],
                    capture_output=True,
                    text=True,
                    check=True,
                )
                if not res.stderr.startswith("VALID"):
                    raise RuntimeError(f"Planted permutation failed scorer on {fname}: {res.stderr}")
                planted_score = float(res.stdout.strip())
                meta["planted_score"] = round(planted_score, 4)
            finally:
                tmp_out.unlink(missing_ok=True)

        meta["file"] = fname
        manifest.append(meta)
        print(
            f"[GEN] {fname:<34} | {meta['matrix_mode']:<13} | {meta['pruning']:<6} | "
            f"N={meta['N']:>3}, M={meta['M']:>4}, CSm/B={meta['smith_over_B']:.3f}, "
            f"PlantedScore={meta.get('planted_score', -1):.2f}"
        )

    (OUT_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"\n[OK] Generated and verified {len(manifest)} tests in {OUT_DIR}")


if __name__ == "__main__":
    main()
