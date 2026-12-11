#!/usr/bin/env python3
"""
Generate EXT_8 extended stress tests covering 4 blind-spot regimes omitted by STD_25:
  ext_01_atsp_loose_n500    : M=0, B~3.0*C_LB (rho~0.33), S~U[0,100], R~U[0,1]
  ext_02_sym_metric_n500    : M=0, B~1.8*C_LB, symmetric 2D clustered/metric S + tiny noise
  ext_03_sym_dag_n450       : M~200 sparse DAG, near-symmetric clustered S + correlated R
  ext_04_anti_smith_n500    : M=0, B~1.25*C_LB, S strongly anti-correlated with Smith order
  ext_05_sparse_loose_n500  : M=0, l=1,r=N, sparse S with hidden 95-100 chains on 0-20 bg, rho~0.70
  ext_06_zero_O_n500        : 40% O_i=0, 60% heavy-tail O_i, M~300, rho~0.85
  ext_07_bottleneck_dag_n500: layered bottleneck DAG, rho~0.90
  ext_08_cliff_risk_n500    : cliff R (80% in [0.8,1.0], 20% in [0,0.05]), rho~0.65
Every instance has a planted valid permutation and is verified with tools/local_scorer.exe.
"""
import json
import math
import os
import random
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
OUT_DIR = ROOT / "scripts" / "analysis" / "ext_tests"
OUT_DIR.mkdir(parents=True, exist_ok=True)
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")

SEED_BASE = 20261400


def fmt_milli(milli: int, max_milli: int = 100000) -> str:
    milli = max(0, min(max_milli, int(milli)))
    if milli == 0:
        return "0"
    w, f = divmod(milli, 1000)
    if f == 0:
        return str(w)
    return f"{w}.{f:03d}".rstrip("0")


def exact_cost(L0, O, pin, pout, pi):
    t = L0
    tot = 0
    for u in pi:
        tot += pin[u] * t + pout[u] * O[u]
        t += O[u]
    return tot


def compute_clb_free(L0, O, pin, pout, N, edges, l, r):
    # Exact C_lb (with transitive closure of edges and l/r)
    anc = [0] * (N + 1)
    desc = [0] * (N + 1)
    adj = [[] for _ in range(N + 1)]
    indeg = [0] * (N + 1)
    for u, v in edges:
        adj[u].append(v)
        indeg[v] += 1
    q = [i for i in range(1, N + 1) if indeg[i] == 0]
    for u in q:
        for v in adj[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v)
    for u in q:
        for v in adj[u]:
            anc[v] |= (1 << u) | anc[u]
    for u in reversed(q):
        for v in adj[u]:
            desc[u] |= (1 << v) | desc[v]
    cc = L0 * sum(pin[1:]) + sum(pout[i] * O[i] for i in range(1, N + 1))
    cv = 0
    for i in range(1, N + 1):
        di, ai = desc[i], anc[i]
        li, ri = l[i], r[i]
        for j in range(i + 1, N + 1):
            ibj = bool((di >> j) & 1) or (ri < l[j])
            jbi = bool((ai >> j) & 1) or (r[j] < li)
            if ibj:
                cv += O[i] * pin[j]
            elif jbi:
                cv += O[j] * pin[i]
            else:
                cv += min(O[i] * pin[j], O[j] * pin[i])
    return cc + cv


def gen_ext(idx: int):
    rng = random.Random(SEED_BASE + idx * 10007)
    names = {
        1: ("ext_01_atsp_loose_n500", 500),
        2: ("ext_02_sym_metric_n500", 500),
        3: ("ext_03_sym_dag_n450", 450),
        4: ("ext_04_anti_smith_n500", 500),
        5: ("ext_05_sparse_loose_n500", 500),
        6: ("ext_06_zero_O_n500", 500),
        7: ("ext_07_bottleneck_dag_n500", 500),
        8: ("ext_08_cliff_risk_n500", 500),
    }
    name, N = names[idx]

    L0 = rng.randint(5000, 120000)
    Q_m = [0] + [rng.randint(35000, 75000) for _ in range(N)]
    O = [0] * (N + 1)
    pin = [0] * (N + 1)
    pout = [0] * (N + 1)

    for i in range(1, N + 1):
        if idx == 6:
            # 40% O_i = 0, 60% heavy-tail O_i
            if rng.random() < 0.40:
                O[i] = 0
                pin[i] = rng.randint(500, 9500)
            else:
                # Heavy-tail Pareto-like in [100, 50000]
                u = rng.random()
                O[i] = int(min(50000, max(100, 200 * ((1.0 - u + 1e-4) ** -1.15))))
                pin[i] = int(min(10000, max(10, 80 * ((1.0 - rng.random() + 1e-4) ** -0.95))))
        else:
            O[i] = rng.randint(100, 40000)
            pin[i] = rng.randint(100, 9500)
        pout[i] = rng.randint(50, 9500)

    smith_ord = sorted(range(1, N + 1), key=lambda u: (O[u] / pin[u], -pin[u], u))
    srank = [0] * (N + 1)
    for k, u in enumerate(smith_ord):
        srank[u] = k  # 0..N-1

    edges = []
    l = [1] * (N + 1)
    r = [N] * (N + 1)
    S_m = [[0] * (N + 1) for _ in range(N + 1)]
    R_m = [[0] * (N + 1) for _ in range(N + 1)]

    # Build planted valid permutation pi_star first
    if idx in (1, 2, 4, 5, 8):
        pi_star = list(smith_ord)
        if idx in (1, 2, 5, 8):
            # Mild random perturbation around Smith
            for _ in range(N // 2):
                a = rng.randint(0, N - 2)
                b = min(N - 1, a + rng.randint(1, N // 8))
                pi_star[a], pi_star[b] = pi_star[b], pi_star[a]
    elif idx == 3:
        # Sparse DAG M ~ 200
        pi_star = sorted(range(1, N + 1), key=lambda u: (O[u] / pin[u]) * rng.uniform(0.65, 1.55))
        pos = {u: k + 1 for k, u in enumerate(pi_star)}
        eset = set()
        while len(eset) < 200:
            a = rng.randint(0, N - 2)
            b = min(N - 1, a + rng.randint(1, max(3, N // 6)))
            if a < b:
                eset.add((pi_star[a], pi_star[b]))
        edges = sorted(eset)
        for u in range(1, N + 1):
            p = pos[u]
            w = rng.randint(N // 4, N // 2)
            l[u] = max(1, p - w)
            r[u] = min(N, p + w)
    elif idx == 6:
        # Zero-O + heavy-tail, M ~ 300
        pi_star = sorted(range(1, N + 1), key=lambda u: (O[u] / pin[u]) * rng.uniform(0.70, 1.45))
        pos = {u: k + 1 for k, u in enumerate(pi_star)}
        eset = set()
        while len(eset) < 300:
            a = rng.randint(0, N - 2)
            b = min(N - 1, a + rng.randint(1, max(3, N // 7)))
            if a < b:
                eset.add((pi_star[a], pi_star[b]))
        edges = sorted(eset)
        for u in range(1, N + 1):
            p = pos[u]
            w = rng.randint(N // 5, N // 3)
            l[u] = max(1, p - w)
            r[u] = min(N, p + w)
    elif idx == 7:
        # Layered bottleneck DAG: 10 layers of ~49 nodes separated by 9 bottleneck hub nodes!
        pi_star = sorted(range(1, N + 1), key=lambda u: (O[u] / pin[u]) * rng.uniform(0.75, 1.35))
        pos = {u: k + 1 for k, u in enumerate(pi_star)}
        eset = set()
        n_layers = 10
        layer_sz = N // n_layers
        # Bottleneck node at end of each layer k=0..8 connects from ~25 prev-layer nodes and to ~25 next-layer nodes
        for k in range(n_layers - 1):
            bn_idx = (k + 1) * layer_sz - 1
            bn = pi_star[bn_idx]
            prev_s = k * layer_sz
            next_e = min(N, (k + 2) * layer_sz - 1)
            prev_pool = list(range(prev_s, bn_idx))
            next_pool = list(range(bn_idx + 1, next_e))
            for a in rng.sample(prev_pool, min(len(prev_pool), 35)):
                eset.add((pi_star[a], bn))
            for b in rng.sample(next_pool, min(len(next_pool), 35)):
                eset.add((bn, pi_star[b]))
        # Plus sparse intra-layer edges
        while len(eset) < 1200:
            k = rng.randint(0, n_layers - 1)
            s = k * layer_sz
            e = min(N - 1, (k + 1) * layer_sz - 2)
            if e > s:
                a = rng.randint(s, e - 1)
                b = rng.randint(a + 1, e)
                eset.add((pi_star[a], pi_star[b]))
        edges = sorted(eset)
        for u in range(1, N + 1):
            p = pos[u]
            w = rng.randint(N // 6, N // 3)
            l[u] = max(1, p - w)
            r[u] = min(N, p + w)

    # Generate S and R matrices
    if idx == 1:
        # Pure uniform ATSP loose
        for i in range(1, N + 1):
            for j in range(1, N + 1):
                if i != j:
                    S_m[i][j] = rng.randint(0, 100000)
                    R_m[i][j] = rng.randint(0, 1000)
    elif idx == 2:
        # Symmetric 2D clustered/metric S + tiny noise (classic TSP geometry where 2-opt reversal shines!)
        K_cl = 12
        centers = [(rng.uniform(0, 100), rng.uniform(0, 100)) for _ in range(K_cl)]
        coords = [(0.0, 0.0)] * (N + 1)
        for i in range(1, N + 1):
            cx, cy = centers[rng.randint(0, K_cl - 1)]
            coords[i] = (cx + rng.gauss(0, 7.0), cy + rng.gauss(0, 7.0))
        max_d = 145.0
        for i in range(1, N + 1):
            xi, yi = coords[i]
            for j in range(i + 1, N + 1):
                xj, yj = coords[j]
                d = math.hypot(xi - xj, yi - yj)
                base_s = max(0.0, min(100.0, 100.0 * math.exp(-d / 28.0)))
                base_r = max(0.0, min(1.0, 0.05 + 0.55 * min(1.0, d / max_d)))
                # Symmetric with tiny +-0.5 asymmetry noise
                s_ij = max(0.0, min(100.0, base_s + rng.gauss(0, 0.4)))
                s_ji = max(0.0, min(100.0, base_s + rng.gauss(0, 0.4)))
                r_ij = max(0.0, min(1.0, base_r + rng.gauss(0, 0.02)))
                r_ji = max(0.0, min(1.0, base_r + rng.gauss(0, 0.02)))
                S_m[i][j] = int(s_ij * 1000)
                S_m[j][i] = int(s_ji * 1000)
                R_m[i][j] = int(r_ij * 1000)
                R_m[j][i] = int(r_ji * 1000)
    elif idx == 3:
        # Near-symmetric clustered S + correlated R + sparse DAG
        K_cl = 10
        centers = [(rng.uniform(0, 100), rng.uniform(0, 100)) for _ in range(K_cl)]
        coords = [(0.0, 0.0)] * (N + 1)
        for i in range(1, N + 1):
            # Cluster mildly correlated with position so DAG and metric don't totally destroy each other
            c_idx = min(K_cl - 1, int((srank[i] / N) * K_cl + rng.gauss(0, 1.5)) % K_cl)
            cx, cy = centers[c_idx]
            coords[i] = (cx + rng.gauss(0, 9.0), cy + rng.gauss(0, 9.0))
        for i in range(1, N + 1):
            xi, yi = coords[i]
            for j in range(i + 1, N + 1):
                xj, yj = coords[j]
                d = math.hypot(xi - xj, yi - yj)
                base_s = max(0.0, min(100.0, 100.0 * math.exp(-d / 32.0)))
                # Positively correlated risk (high-S edges carry some risk tradeoff)
                base_r = max(0.0, min(1.0, 0.04 + 0.45 * (1.0 - math.exp(-d / 55.0))))
                S_m[i][j] = int(max(0.0, min(100.0, base_s + rng.gauss(0, 2.5))) * 1000)
                S_m[j][i] = int(max(0.0, min(100.0, base_s + rng.gauss(0, 2.5))) * 1000)
                R_m[i][j] = int(max(0.0, min(1.0, base_r + rng.gauss(0, 0.05))) * 1000)
                R_m[j][i] = int(max(0.0, min(1.0, base_r + rng.gauss(0, 0.05))) * 1000)
    elif idx == 4:
        # Anti-Smith: high S_ij when srank[i] > srank[j] (reversing Smith order!)
        for i in range(1, N + 1):
            ri = srank[i] / (N - 1)
            for j in range(1, N + 1):
                if i == j:
                    continue
                rj = srank[j] / (N - 1)
                # Backward Smith jump (ri > rj) gets strong gain bonus!
                diff = ri - rj  # > 0 means anti-Smith inversion
                if diff > 0:
                    sv = 50.0 + 48.0 * (diff ** 0.5) + rng.gauss(0, 10.0)
                else:
                    sv = 15.0 + 25.0 * rng.random()
                S_m[i][j] = int(max(0.0, min(100.0, sv)) * 1000)
                R_m[i][j] = int(max(0.0, min(1.0, 0.05 + 0.35 * rng.random())) * 1000)
    elif idx == 5:
        # Sparse loose: M=0, l=1, r=N, hidden high-gain chains (95-100) on low background (0-20)
        # Shuffle nodes into 30 hidden chains of length 10..20 (uncorrelated with Smith!)
        perm_c = list(range(1, N + 1))
        rng.shuffle(perm_c)
        chain_edges = set()
        k = 0
        while k < N - 1:
            cl = rng.randint(8, 18)
            for t in range(k, min(N - 1, k + cl - 1)):
                chain_edges.add((perm_c[t], perm_c[t + 1]))
            k += cl
        # Also add ~3 random decoy edges per node with S in [60, 85]
        decoy = set()
        for i in range(1, N + 1):
            for _ in range(3):
                j = rng.randint(1, N)
                if j != i:
                    decoy.add((i, j))
        for i in range(1, N + 1):
            for j in range(1, N + 1):
                if i == j:
                    continue
                if (i, j) in chain_edges:
                    S_m[i][j] = rng.randint(95000, 100000)
                    R_m[i][j] = rng.randint(0, 40)
                elif (i, j) in decoy:
                    S_m[i][j] = rng.randint(60000, 85000)
                    R_m[i][j] = rng.randint(50, 250)
                else:
                    S_m[i][j] = rng.randint(0, 20000)
                    R_m[i][j] = rng.randint(100, 450)
    elif idx == 6:
        # Zero-O + heavy-tail: clustered S + moderate R
        K_cl = 8
        role = [0] + [rng.randint(0, K_cl - 1) for _ in range(N)]
        compat = [[rng.uniform(10, 88) for _ in range(K_cl)] for _ in range(K_cl)]
        for i in range(1, N + 1):
            for j in range(1, N + 1):
                if i == j:
                    continue
                sv = compat[role[i]][role[j]] + rng.gauss(0, 18.0)
                S_m[i][j] = int(max(0.0, min(100.0, sv)) * 1000)
                R_m[i][j] = int(max(0.0, min(1.0, 0.05 + 0.35 * rng.random())) * 1000)
    elif idx == 7:
        # Bottleneck DAG: cluster S + moderate R
        K_cl = 8
        role = [0] + [rng.randint(0, K_cl - 1) for _ in range(N)]
        compat = [[rng.uniform(15, 86) for _ in range(K_cl)] for _ in range(K_cl)]
        for i in range(1, N + 1):
            for j in range(1, N + 1):
                if i == j:
                    continue
                sv = compat[role[i]][role[j]] + rng.gauss(0, 18.0)
                S_m[i][j] = int(max(0.0, min(100.0, sv)) * 1000)
                R_m[i][j] = int(max(0.0, min(1.0, 0.05 + 0.40 * rng.random())) * 1000)
    elif idx == 8:
        # Cliff risk: 80% edges R in [0.8, 1.0], 20% edges R in [0, 0.05]; high S often sits on cliff!
        for i in range(1, N + 1):
            for j in range(1, N + 1):
                if i == j:
                    continue
                if rng.random() < 0.20:
                    R_m[i][j] = rng.randint(0, 50)
                    S_m[i][j] = rng.randint(15000, 92000)
                else:
                    R_m[i][j] = rng.randint(800, 1000)
                    S_m[i][j] = rng.randint(30000, 100000)

    c_lb = compute_clb_free(L0, O, pin, pout, N, edges, l, r)
    c_star = exact_cost(L0, O, pin, pout, pi_star)

    target_rho = {
        1: 0.333,  # B ~ 3.0 * C_LB
        2: 0.556,  # B ~ 1.8 * C_LB
        3: 0.720,
        4: 0.800,  # B ~ 1.25 * C_LB
        5: 0.700,
        6: 0.850,
        7: 0.900,
        8: 0.650,
    }[idx]
    B = max(c_star + 1000, int(round(c_lb / target_rho)))
    B = min(B, 10**15)
    actual_rho = c_lb / B

    # Write instance file
    out_path = OUT_DIR / f"{name}.in"
    lines = [f"{N} {L0} {B}"]
    for i in range(1, N + 1):
        lines.append(f"{fmt_milli(Q_m[i])} {O[i]} {pin[i]} {pout[i]}")
    for i in range(1, N + 1):
        lines.append(" ".join(fmt_milli(S_m[i][j]) for j in range(1, N + 1)))
    for i in range(1, N + 1):
        lines.append(" ".join(fmt_milli(R_m[i][j], 1000) for j in range(1, N + 1)))
    lines.append(str(len(edges)))
    for u, v in edges:
        lines.append(f"{u} {v}")
    for i in range(1, N + 1):
        lines.append(f"{l[i]} {r[i]}")
    out_path.write_text("\n".join(lines) + "\n")

    # Verify planted permutation via official local_scorer
    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".out") as tf:
        tf.write(" ".join(map(str, pi_star)) + "\n")
        tpath = tf.name
    res = subprocess.run([str(SCORER), str(out_path), tpath], capture_output=True, text=True)
    os.unlink(tpath)
    pts_star = float(res.stdout.strip())
    assert pts_star > 0.0 and "VALID" in res.stderr, f"INVALID planted for {name}: {res.stderr}"
    print(f"{name:28s} | N={N} M={len(edges):4d} rho_B={actual_rho:.3f} B={B:14d} | planted={pts_star:6.3f} OK")
    return {"name": name, "file": f"{name}.in", "path": str(out_path.relative_to(ROOT)).replace("\\", "/"), "N": N, "M": len(edges), "rho_B": actual_rho, "B": B, "planted_pts": pts_star}


if __name__ == "__main__":
    manifest = [gen_ext(i) for i in range(1, 9)]
    (OUT_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2))
    print("Generated and verified all 8 EXT_8 tests!")
