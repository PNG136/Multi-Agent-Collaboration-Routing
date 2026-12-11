#!/usr/bin/env python3
"""
Generate 14 deterministic Mini-Suite instances (N in [14, 16], 2 per family across all 7 families)
in scripts/oracle/mini_tests/ for 100% Exact Oracle verification.

Families (2 tests each = 14 tests):
  1. gain         (N=14, 16)
  2. tight_budget (N=14, 16)
  3. risk         (N=14, 16)
  4. dense_dag    (N=15, 16)
  5. mixed        (N=14, 16)
  6. sparse_path  (N=14, 16)
  7. heavy_tail   (N=14, 16)

Every instance is generated with a planted valid permutation pi* and verified via tools/local_scorer.exe.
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

ROOT = Path(__file__).resolve().parent.parent.parent
OUT_DIR = ROOT / "scripts" / "oracle" / "mini_tests"
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")

MASTER_SEED = 20260814


def fmt_milli(milli: int) -> str:
    milli = max(0, min(100000, int(milli)))
    if milli == 0:
        return "0"
    whole = milli // 1000
    frac = milli % 1000
    if frac == 0:
        return f"{whole}"
    return f"{whole}.{frac:03d}".rstrip("0")


def eval_cost(L0: int, O: List[int], p_in: List[int], p_out: List[int], pi: List[int]) -> int:
    t = L0
    c = 0
    for u in pi:
        c += p_in[u] * t + p_out[u] * O[u]
        t += O[u]
    return c


MINI_SPECS = [
    # 1. gain
    {"id": 1, "family": "gain", "N": 14, "matrix_mode": "cluster", "pruning": "loose", "budget_mult": 1.45, "k_cl": 4, "risk_scale": 0.24},
    {"id": 2, "family": "gain", "N": 16, "matrix_mode": "cluster_chain", "pruning": "loose", "budget_mult": 1.35, "k_cl": 4, "risk_scale": 0.24, "chain_p": 0.35},
    # 2. tight_budget
    {"id": 3, "family": "tight_budget", "N": 14, "matrix_mode": "continuous", "pruning": "mod", "slack": 1.015, "s_cap": 0.90, "risk_scale": 0.42},
    {"id": 4, "family": "tight_budget", "N": 16, "matrix_mode": "correl_risk", "pruning": "loose", "slack": 1.014, "s_cap": 1.00, "risk_scale": 0.45},
    # 3. risk
    {"id": 5, "family": "risk", "N": 14, "matrix_mode": "correl_risk", "pruning": "loose", "budget_mult": 1.38, "risk_scale": 0.48},
    {"id": 6, "family": "risk", "N": 16, "matrix_mode": "trap_surge", "pruning": "loose", "budget_mult": 1.18, "trap_p": 0.50, "chain_p": 0.35},
    # 4. dense_dag
    {"id": 7, "family": "dense_dag", "N": 15, "matrix_mode": "cluster", "pruning": "dense", "budget_mult": 1.14, "k_cl": 4, "risk_scale": 0.40},
    {"id": 8, "family": "dense_dag", "N": 16, "matrix_mode": "cluster", "pruning": "pruned", "budget_mult": 1.08, "k_cl": 4, "risk_scale": 0.46},
    # 5. mixed
    {"id": 9, "family": "mixed", "N": 14, "matrix_mode": "mixed_surge", "pruning": "mod", "budget_mult": 1.14, "chain_p": 0.30},
    {"id": 10, "family": "mixed", "N": 16, "matrix_mode": "mixed_surge", "pruning": "loose", "budget_mult": 1.10, "chain_p": 0.30},
    # 6. sparse_path
    {"id": 11, "family": "sparse_path", "N": 14, "pruning": "mod", "target_rho": 0.84, "min_margin": 1.06, "pi_jitter": 4, "p_hi": 0.35, "trap_prob": 0.35},
    {"id": 12, "family": "sparse_path", "N": 16, "pruning": "loose", "target_rho": 0.86, "min_margin": 1.05, "pi_jitter": 5, "p_hi": 0.30, "trap_prob": 0.40},
    # 7. heavy_tail
    {"id": 13, "family": "heavy_tail", "N": 14, "pruning": "mod", "target_rho": 0.92, "min_margin": 1.02, "pi_jitter": 3},
    {"id": 14, "family": "heavy_tail", "N": 16, "pruning": "loose", "target_rho": 0.96, "min_margin": 1.015, "pi_jitter": 3},
]


def generate_mini(spec: Dict) -> Tuple[str, List[int], Dict]:
    tid = spec["id"]
    fam = spec["family"]
    N = spec["N"]
    pruning = spec["pruning"]
    rng = random.Random(MASTER_SEED * 1009 + tid * 9176 + N * 131 + 17)

    L0 = rng.randint(2000, 40000) if fam in ("tight_budget", "heavy_tail") else rng.randint(1000, 120000)

    Q_milli = [0] * (N + 1)
    O = [0] * (N + 1)
    p_in = [0] * (N + 1)
    p_out = [0] * (N + 1)

    for i in range(1, N + 1):
        if fam == "heavy_tail":
            Q_milli[i] = rng.randint(20000, 95000)
            if i <= max(2, N // 6):
                O[i] = rng.randint(34000, 50000)
            else:
                O[i] = max(0, min(50000, int(math.exp(rng.gauss(7.5, 1.1)))))
            if i > N - max(2, N // 6):
                p_in[i] = rng.randint(6800, 10000)
            else:
                p_in[i] = max(1, min(10000, int(math.exp(rng.gauss(6.0, 1.0)))))
            p_out[i] = max(1, min(10000, int(math.exp(rng.gauss(6.8, 0.9)))))
        elif fam == "tight_budget":
            Q_milli[i] = rng.randint(45000, 88000)
            mode = rng.random()
            if mode < 0.20:
                O[i] = rng.randint(0, 120)
                p_in[i] = rng.randint(3000, 10000)
            elif mode < 0.72:
                O[i] = rng.randint(250, 15000)
                p_in[i] = rng.randint(350, 5000)
            else:
                O[i] = rng.randint(15000, 46000)
                p_in[i] = rng.randint(20, 500)
            p_out[i] = rng.randint(10, 9800)
        elif fam == "sparse_path":
            Q_milli[i] = rng.randint(15000, 95000)
            O[i] = rng.randint(200, 42000)
            p_in[i] = rng.randint(150, 9500)
            p_out[i] = rng.randint(150, 9500)
        else:
            Q_milli[i] = rng.randint(36000, 84000)
            O[i] = 0 if rng.random() < 0.08 else rng.randint(150, 40000)
            p_in[i] = rng.randint(150, 9200)
            p_out[i] = rng.randint(10, 9800)

    # Shuffle agent indices so heavy-tail hubs aren't trivially indexed
    if fam == "heavy_tail":
        perm_idx = list(range(1, N + 1))
        rng.shuffle(perm_idx)
        Q_milli = [0] + [Q_milli[x] for x in perm_idx]
        O = [0] + [O[x] for x in perm_idx]
        p_in = [0] + [p_in[x] for x in perm_idx]
        p_out = [0] + [p_out[x] for x in perm_idx]

    smith_order = sorted(range(1, N + 1), key=lambda u: (O[u] / p_in[u], -p_in[u], u))
    smith_cost = eval_cost(L0, O, p_in, p_out, smith_order)

    # Planted valid permutation pi_star
    agents = list(smith_order)
    if fam in ("tight_budget", "heavy_tail"):
        swaps = max(2, N // 5)
        max_span = max(2, spec.get("pi_jitter", 3))
    elif fam == "sparse_path":
        swaps = N
        max_span = spec.get("pi_jitter", 4)
    elif pruning in ("pruned", "dense"):
        agents.sort(key=lambda u: (O[u] / p_in[u]) * rng.uniform(0.65, 1.65))
        swaps = max(3, N // 3)
        max_span = 3
    else:
        agents.sort(key=lambda u: (O[u] / p_in[u]) * rng.uniform(0.50, 2.00))
        swaps = max(4, N // 2)
        max_span = max(3, N // 3)

    for _ in range(swaps):
        a = rng.randint(0, N - 2)
        b = min(N - 1, a + rng.randint(1, max_span))
        agents[a], agents[b] = agents[b], agents[a]

    pi_star = agents
    pos_star = [0] * (N + 1)
    for idx, u in enumerate(pi_star, start=1):
        pos_star[u] = idx

    # Build S and R matrices
    S_milli = [[0] * (N + 1) for _ in range(N + 1)]
    R_milli = [[0] * (N + 1) for _ in range(N + 1)]
    risk_scale = spec.get("risk_scale", 0.32)
    s_cap = spec.get("s_cap", 1.0)
    matrix_mode = spec.get("matrix_mode", fam)

    if fam == "sparse_path":
        num_cl = 3
        cluster_of = [0] * (N + 1)
        for idx, u in enumerate(pi_star):
            bc = (idx * num_cl) // N
            if rng.random() < 0.25:
                bc = max(0, min(num_cl - 1, bc + rng.choice([-1, 1])))
            cluster_of[u] = bc
        p_hi = spec["p_hi"]
        for i in range(1, N + 1):
            for j in range(1, N + 1):
                if i == j:
                    continue
                if cluster_of[j] == cluster_of[i] and rng.random() < p_hi:
                    S_milli[i][j] = rng.randint(76000, 99500)
                    R_milli[i][j] = rng.randint(450, 950) if rng.random() < spec["trap_prob"] else rng.randint(10, 140)
                elif rng.random() < 0.06:
                    S_milli[i][j] = rng.randint(82000, 100000)
                    R_milli[i][j] = rng.randint(20, 300)
                else:
                    S_milli[i][j] = rng.randint(2000, 38000)
                    R_milli[i][j] = rng.randint(80, 550)
        # Hidden high-value chains with subtle Smith inversions
        k = 0
        while k < N - 1:
            clen = rng.randint(4, 6)
            end = min(N - 1, k + clen - 1)
            ch = pi_star[k : end + 1]
            if len(ch) >= 4:
                a = rng.randint(0, len(ch) - 2)
                ch[a], ch[a + 1] = ch[a + 1], ch[a]
            for t in range(len(ch) - 1):
                S_milli[ch[t]][ch[t + 1]] = rng.randint(88000, 100000)
                R_milli[ch[t]][ch[t + 1]] = rng.randint(5, 60)
            k = end + 1

    elif fam == "heavy_tail":
        num_cl = 3
        cl = [rng.randint(0, num_cl - 1) for _ in range(N + 1)]
        for i in range(1, N + 1):
            for j in range(1, N + 1):
                if i == j:
                    continue
                if cl[i] == cl[j]:
                    S_milli[i][j] = rng.randint(62000, 98000)
                    R_milli[i][j] = rng.randint(20, 350)
                else:
                    S_milli[i][j] = rng.randint(10000, 62000)
                    R_milli[i][j] = rng.randint(50, 650)
        for _ in range(N * 2):
            u, v = rng.randint(1, N), rng.randint(1, N)
            if u != v:
                S_milli[u][v] = rng.randint(86000, 100000)
                R_milli[u][v] = rng.randint(10, 120)

    elif matrix_mode in ("cluster", "cluster_chain"):
        K_cl = spec.get("k_cl", 4)
        role = [0] + [rng.randint(0, K_cl - 1) for _ in range(N)]
        compat = [[rng.uniform(0.12, 0.86 * s_cap) for _ in range(K_cl)] for _ in range(K_cl)]
        r_compat = [[rng.uniform(0.02, risk_scale) for _ in range(K_cl)] for _ in range(K_cl)]
        chain_edges = set()
        if matrix_mode == "cluster_chain":
            motif = list(pi_star)
            for s0 in range(0, N, 5):
                sub = motif[s0 : min(N, s0 + 5)]
                rng.shuffle(sub)
                motif[s0 : min(N, s0 + 5)] = sub
            idx = 0
            while idx < N - 1:
                sl = rng.randint(3, 5)
                if rng.random() < spec.get("chain_p", 0.35):
                    for t in range(idx, min(N - 1, idx + sl - 1)):
                        chain_edges.add((motif[t], motif[t + 1]))
                idx += sl
        for i in range(1, N + 1):
            for j in range(1, N + 1):
                if i == j:
                    continue
                if (i, j) in chain_edges:
                    sv = rng.uniform(0.84, 1.00) * s_cap
                    rv = rng.uniform(0.0, 0.08)
                else:
                    sv = compat[role[i]][role[j]] + rng.gauss(0.0, 0.22 * s_cap)
                    rv = r_compat[role[i]][role[j]] + rng.gauss(0.0, 0.14 * max(0.5, risk_scale / 0.25))
                S_milli[i][j] = int(max(0.0, min(s_cap, sv)) * 100000)
                R_milli[i][j] = int(max(0.0, min(1.0, rv)) * 1000)

    elif matrix_mode == "continuous":
        for i in range(1, N + 1):
            for j in range(1, N + 1):
                if i == j:
                    continue
                sv = (rng.random() ** 1.15) * s_cap
                rv = (rng.random() ** 1.25) * min(1.0, risk_scale * 1.90)
                S_milli[i][j] = int(sv * 100000)
                R_milli[i][j] = int(max(0.0, min(1.0, rv)) * 1000)

    elif matrix_mode == "correl_risk":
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
        motif = list(pi_star)
        rng.shuffle(motif)
        chain_edges = set()
        for k in range(0, N - 1, 4):
            if rng.random() < spec.get("chain_p", 0.35):
                for t in range(k, min(N - 1, k + 3)):
                    chain_edges.add((motif[t], motif[t + 1]))
        trap_p = spec.get("trap_p", 0.50)
        for i in range(1, N + 1):
            others = [j for j in range(1, N + 1) if j != i]
            pref = set(rng.sample(others, min(len(others), rng.randint(3, 5))))
            for j in range(1, N + 1):
                if i == j:
                    continue
                if (i, j) in chain_edges:
                    S_milli[i][j] = rng.randint(76000, 99000)
                    R_milli[i][j] = rng.randint(0, 45)
                elif j in pref:
                    S_milli[i][j] = rng.randint(68000, 100000)
                    R_milli[i][j] = rng.randint(800, 1000) if rng.random() < trap_p else rng.randint(0, 60)
                else:
                    S_milli[i][j] = rng.randint(8000, 46000)
                    R_milli[i][j] = rng.randint(550, 1000) if rng.random() < 0.6 else rng.randint(10, 350)

    else:  # mixed_surge
        K_cl = 4
        role = [0] + [rng.randint(0, K_cl - 1) for _ in range(N)]
        compat = [[rng.uniform(0.15, 0.72) for _ in range(K_cl)] for _ in range(K_cl)]
        motif = list(pi_star)
        for s0 in range(0, N, 5):
            sub = motif[s0 : min(N, s0 + 5)]
            rng.shuffle(sub)
            motif[s0 : min(N, s0 + 5)] = sub
        chain_edges = set()
        for k in range(0, N - 1, 4):
            if rng.random() < spec.get("chain_p", 0.30):
                for t in range(k, min(N - 1, k + 3)):
                    chain_edges.add((motif[t], motif[t + 1]))
        for i in range(1, N + 1):
            others = [j for j in range(1, N + 1) if j != i]
            pref = set(rng.sample(others, min(len(others), rng.randint(2, 4))))
            for j in range(1, N + 1):
                if i == j:
                    continue
                if (i, j) in chain_edges:
                    S_milli[i][j] = rng.randint(78000, 99000)
                    R_milli[i][j] = rng.randint(0, 85)
                elif j in pref:
                    S_milli[i][j] = rng.randint(60000, 92000)
                    R_milli[i][j] = rng.randint(620, 960) if rng.random() < 0.25 else rng.randint(10, 180)
                else:
                    sv = compat[role[i]][role[j]] + rng.gauss(0.0, 0.18)
                    S_milli[i][j] = int(max(0.0, min(0.92, sv)) * 100000)
                    R_milli[i][j] = rng.randint(450, 900) if rng.random() < 0.25 else rng.randint(20, 320)

    # DAG edges consistent with pi_star
    max_e = N * (N - 1) // 2
    if pruning == "pruned":
        target_M = int(max_e * 0.26)
    elif pruning == "dense":
        target_M = int(max_e * 0.20)
    elif pruning == "mod":
        target_M = int(max_e * 0.10)
    else:
        target_M = max(4, int(max_e * 0.06))

    edge_set = set()
    attempts = 0
    while len(edge_set) < target_M and attempts < target_M * 30:
        attempts += 1
        a = rng.randint(0, N - 2)
        if pruning in ("pruned", "dense") and rng.random() < 0.65:
            b = min(N - 1, a + rng.randint(1, 4))
        else:
            b = rng.randint(a + 1, N - 1)
        edge_set.add((pi_star[a], pi_star[b]))
    edges = list(edge_set)
    rng.shuffle(edges)

    # Position intervals consistent with pi_star
    l_arr = [1] * (N + 1)
    r_arr = [N] * (N + 1)
    for i in range(1, N + 1):
        p = pos_star[i]
        roll = rng.random()
        if pruning == "pruned":
            if roll < 0.10:
                hl, hr = 0, 0
            elif roll < 0.78:
                hl, hr = rng.randint(1, 3), rng.randint(1, 3)
            else:
                hl, hr = rng.randint(2, 5), rng.randint(2, 5)
        elif pruning == "dense":
            if roll < 0.08:
                hl, hr = 0, 0
            elif roll < 0.70:
                hl, hr = rng.randint(2, 4), rng.randint(2, 4)
            else:
                hl, hr = rng.randint(3, 6), rng.randint(3, 6)
        elif pruning == "mod":
            if roll < 0.06:
                hl, hr = 0, 0
            elif roll < 0.45:
                hl, hr = rng.randint(2, 5), rng.randint(2, 5)
            else:
                hl, hr = rng.randint(4, N), rng.randint(4, N)
        else:
            if roll < 0.20:
                hl, hr = rng.randint(3, 6), rng.randint(3, 6)
            else:
                hl, hr = N, N
        l_arr[i] = max(1, p - hl)
        r_arr[i] = min(N, p + hr)

    planted_cost = eval_cost(L0, O, p_in, p_out, pi_star)
    if fam == "tight_budget":
        B = max(planted_cost, int(planted_cost * spec.get("slack", 1.015)))
    elif fam in ("sparse_path", "heavy_tail"):
        B_rho = int(smith_cost / spec["target_rho"])
        B = max(B_rho, int(planted_cost * spec["min_margin"]) + 100)
    elif fam in ("gain", "risk"):
        B = max(int(planted_cost * 1.04), int(smith_cost * spec.get("budget_mult", 1.40)))
    else:
        B = max(planted_cost, int(planted_cost * spec.get("budget_mult", 1.14)))
    B = min(10**15, max(1, B))
    assert planted_cost <= B

    lines = [f"{N} {L0} {B}"]
    for i in range(1, N + 1):
        lines.append(f"{fmt_milli(Q_milli[i])} {O[i]} {p_in[i]} {p_out[i]}")
    for i in range(1, N + 1):
        lines.append(" ".join(fmt_milli(S_milli[i][j]) for j in range(1, N + 1)))
    for i in range(1, N + 1):
        lines.append(" ".join(fmt_milli(R_milli[i][j]) for j in range(1, N + 1)))
    lines.append(str(len(edges)))
    for u, v in edges:
        lines.append(f"{u} {v}")
    for i in range(1, N + 1):
        lines.append(f"{l_arr[i]} {r_arr[i]}")

    fname = f"mini_{tid:02d}_{fam}_n{N:02d}.in"
    meta = {
        "id": tid,
        "file": fname,
        "family": fam,
        "N": N,
        "M": len(edges),
        "L0": L0,
        "B": B,
        "smith_cost": smith_cost,
        "planted_cost": planted_cost,
        "smith_over_B": round(smith_cost / max(1, B), 4),
        "pruning": pruning,
    }
    return "\n".join(lines) + "\n", pi_star, meta


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    manifest = []
    for spec in MINI_SPECS:
        content, pi_star, meta = generate_mini(spec)
        fpath = OUT_DIR / meta["file"]
        fpath.write_text(content, encoding="ascii")

        with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
            tf.write(" ".join(map(str, pi_star)) + "\n")
            tmp_out = Path(tf.name)
        try:
            res = subprocess.run([str(SCORER), str(fpath), str(tmp_out)], capture_output=True, text=True, check=True)
            if not res.stderr.startswith("VALID"):
                raise RuntimeError(f"Planted pi* INVALID on {meta['file']}: {res.stderr}")
            meta["planted_score"] = round(float(res.stdout.strip()), 6)
        finally:
            tmp_out.unlink(missing_ok=True)

        manifest.append(meta)
        print(
            f"[OK] {meta['file']:<28} fam={meta['family']:<12} N={meta['N']:2d} M={meta['M']:2d} "
            f"CSm/B={meta['smith_over_B']:.4f} Planted={meta['planted_score']:.4f}"
        )

    (OUT_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"\nGenerated and verified {len(manifest)} mini-suite tests in {OUT_DIR}")


if __name__ == "__main__":
    main()
