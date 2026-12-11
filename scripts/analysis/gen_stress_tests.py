#!/usr/bin/env python3
"""Generate 8 hard stress tests in scripts/analysis/stress_tests/ (fixed seed, planted valid pi*).
Does NOT touch tests/generated/.

Family S1 (4 tests): Sparse / Clustered Hidden-Path S (frac(S > 80) ~ 1% - 3%, N in [250, 500])
Family S2 (4 tests): Heavy-Tail O and p_in (Pareto / Log-normal hubs dominating Cost, rho_B in [0.85, 0.98], mixed DAG/Interval)
"""

from __future__ import annotations

import json
import math
import random
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
OUT_DIR = ROOT / "scripts" / "analysis" / "stress_tests"
SCORER = ROOT / "tools" / "local_scorer.exe"

MASTER_SEED = 20260505


def eval_cost(pi: list[int], L0: int, O: list[int], p_in: list[int], p_out: list[int]) -> int:
    t = L0
    c = 0
    for u in pi:
        c += p_in[u] * t + p_out[u] * O[u]
        t += O[u]
    return c


def smith_order(N: int, O: list[int], p_in: list[int]) -> list[int]:
    return sorted(range(1, N + 1), key=lambda i: (O[i] / p_in[i], -p_in[i], i))


def generate_instance(spec: dict, rng: random.Random) -> tuple[str, list[int], dict]:
    N = spec["N"]
    fam = spec["family"]
    L0 = rng.randint(5000, 140000)

    Q = [0.0] * (N + 1)
    O = [0] * (N + 1)
    p_in = [0] * (N + 1)
    p_out = [0] * (N + 1)

    if fam == "sparse_path":
        for i in range(1, N + 1):
            Q[i] = round(rng.uniform(15.0, 95.0), 3)
            O[i] = rng.randint(200, 42000)
            p_in[i] = rng.randint(150, 9500)
            p_out[i] = rng.randint(150, 9500)
    else:
        # Heavy-tail Pareto / Log-normal for O and p_in with hub agents dominating Cost
        for i in range(1, N + 1):
            Q[i] = round(rng.uniform(20.0, 95.0), 3)
            # Log-normal / Pareto mix
            if rng.random() < 0.10:
                # Heavy-output hub
                O[i] = min(50000, int(rng.uniform(32000, 50000)))
            else:
                v = int(math.exp(rng.gauss(7.6, 1.15)))
                O[i] = max(0, min(50000, v))

            if rng.random() < 0.10:
                # High input-price hub
                p_in[i] = min(10000, int(rng.uniform(6500, 10000)))
            else:
                v = int(math.exp(rng.gauss(6.0, 1.05)))
                p_in[i] = max(1, min(10000, v))

            p_out[i] = max(1, min(10000, int(math.exp(rng.gauss(6.8, 0.9)))))

    # Start from Smith order and apply controlled local/medium perturbations to build planted valid pi*
    s_ord = smith_order(N, O, p_in)
    c_smith = eval_cost(s_ord, L0, O, p_in, p_out)

    pi_star = list(s_ord)
    pos_jitter = spec["pi_jitter"]
    for _ in range(N * 2):
        a = rng.randint(0, N - 1)
        b = max(0, min(N - 1, a + rng.randint(-pos_jitter, pos_jitter)))
        pi_star[a], pi_star[b] = pi_star[b], pi_star[a]

    c_planted = eval_cost(pi_star, L0, O, p_in, p_out)
    target_rho = spec["target_rho"]
    # Ensure B >= c_planted and c_smith / B ~ target_rho
    B_from_rho = int(c_smith / target_rho)
    B = max(B_from_rho, int(c_planted * spec["min_margin"]) + 1000)
    actual_rho = c_smith / B

    # Build S and R matrices
    S = [[0.0] * (N + 1) for _ in range(N + 1)]
    R = [[0.0] * (N + 1) for _ in range(N + 1)]

    if fam == "sparse_path":
        # Low noisy background S in [0, 38], sparse clusters / hidden high-S chains (frac > 80 ~ 1.2% - 2.6%)
        num_clusters = max(8, N // 18)
        cluster_of = [0] * (N + 1)
        # Assign clusters along pi_star with some cross-band mixing so Smith order doesn't trivially solve it
        for idx, u in enumerate(pi_star):
            base_c = (idx * num_clusters) // N
            if rng.random() < 0.25:
                base_c = max(0, min(num_clusters - 1, base_c + rng.choice([-2, -1, 1, 2])))
            cluster_of[u] = base_c

        p_hi = spec["p_hi"]
        for i in range(1, N + 1):
            ci = cluster_of[i]
            for j in range(1, N + 1):
                if i == j:
                    continue
                if cluster_of[j] == ci and rng.random() < p_hi:
                    # Intra-cluster high synergy (sparse!)
                    S[i][j] = round(rng.uniform(76.0, 99.5), 2)
                    # Some trap edges with high S AND high R
                    R[i][j] = round(rng.uniform(0.45, 0.95) if rng.random() < spec["trap_prob"] else rng.uniform(0.01, 0.14), 3)
                elif rng.random() < 0.004:
                    # Rare cross-cluster jump
                    S[i][j] = round(rng.uniform(82.0, 100.0), 2)
                    R[i][j] = round(rng.uniform(0.02, 0.30), 3)
                else:
                    S[i][j] = round(rng.uniform(2.0, 38.0), 2)
                    R[i][j] = round(rng.uniform(0.08, 0.55), 3)

        # Plant multiple hidden high-value chains of length 6..18 near pi_star (with subtle Smith inversions!)
        pos_in_star = {u: idx for idx, u in enumerate(pi_star)}
        k = 0
        while k < N - 1:
            clen = rng.randint(6, 18)
            end = min(N - 1, k + clen - 1)
            chain = pi_star[k : end + 1]
            # Shuffle slightly within chain to create non-trivial Smith/S tradeoffs
            if len(chain) >= 4:
                for _ in range(len(chain) // 3):
                    a = rng.randint(0, len(chain) - 2)
                    chain[a], chain[a + 1] = chain[a + 1], chain[a]
            for t in range(len(chain) - 1):
                u, v = chain[t], chain[t + 1]
                S[u][v] = round(rng.uniform(88.0, 100.0), 2)
                R[u][v] = round(rng.uniform(0.005, 0.06), 3)
            k = end + 1
    else:
        # Heavy-tail Cost family: mixed continuous + clustered S with risk correlation
        num_clusters = max(6, N // 25)
        cluster_of = [rng.randint(0, num_clusters - 1) for _ in range(N + 1)]
        for i in range(1, N + 1):
            ci = cluster_of[i]
            for j in range(1, N + 1):
                if i == j:
                    continue
                if cluster_of[j] == ci:
                    S[i][j] = round(rng.uniform(62.0, 98.0), 2)
                    R[i][j] = round(rng.uniform(0.02, 0.35), 3)
                else:
                    S[i][j] = round(rng.uniform(10.0, 62.0), 2)
                    R[i][j] = round(rng.uniform(0.05, 0.65), 3)
        # Add sparse super-edges (some conflicting with heavy-tail Smith order!)
        for _ in range(int(N * 2.5)):
            u = rng.randint(1, N)
            v = rng.randint(1, N)
            if u != v:
                S[u][v] = round(rng.uniform(86.0, 100.0), 2)
                R[u][v] = round(rng.uniform(0.01, 0.12), 3)

    # DAG edges consistent with pi_star (so pi_star is guaranteed 100% DAG-feasible)
    M_target = spec["M"]
    edges = []
    seen = set()
    span_max = spec["dag_span"]
    attempts = 0
    while len(edges) < M_target and attempts < M_target * 20:
        attempts += 1
        a = rng.randint(0, N - 2)
        b = rng.randint(a + 1, min(N - 1, a + span_max))
        u, v = pi_star[a], pi_star[b]
        if (u, v) not in seen:
            seen.add((u, v))
            edges.append((u, v))

    # Position intervals consistent with pi_star
    l_arr = [1] * (N + 1)
    r_arr = [N] * (N + 1)
    w_lo, w_hi = spec["win_range"]
    for idx, u in enumerate(pi_star):
        p = idx + 1
        dl = rng.randint(w_lo, w_hi)
        dr = rng.randint(w_lo, w_hi)
        l_arr[u] = max(1, p - dl)
        r_arr[u] = min(N, p + dr)

    # Compute matrix stats
    off_S = [S[i][j] for i in range(1, N + 1) for j in range(1, N + 1) if i != j]
    frac_gt80 = sum(1 for x in off_S if x > 80.0) / len(off_S)
    O_vals = sorted(O[1:])
    P_vals = sorted(p_in[1:])

    lines = [f"{N} {L0} {B}"]
    for i in range(1, N + 1):
        lines.append(f"{Q[i]:.3f} {O[i]} {p_in[i]} {p_out[i]}")
    for i in range(1, N + 1):
        lines.append(" ".join(f"{S[i][j]:.2f}" if i != j else "0" for j in range(1, N + 1)))
    for i in range(1, N + 1):
        lines.append(" ".join(f"{R[i][j]:.3f}" if i != j else "0" for j in range(1, N + 1)))
    lines.append(str(len(edges)))
    for u, v in edges:
        lines.append(f"{u} {v}")
    for i in range(1, N + 1):
        lines.append(f"{l_arr[i]} {r_arr[i]}")

    meta = {
        "file": spec["file"],
        "family": fam,
        "N": N,
        "M": len(edges),
        "L0": L0,
        "B": B,
        "smith_cost": c_smith,
        "planted_cost": c_planted,
        "smith_over_B": round(actual_rho, 4),
        "frac_S_gt80_pct": round(frac_gt80 * 100.0, 2),
        "O_med": O_vals[N // 2],
        "O_p95": O_vals[int(N * 0.95)],
        "O_max": O_vals[-1],
        "Pin_med": P_vals[N // 2],
        "Pin_p95": P_vals[int(N * 0.95)],
        "Pin_max": P_vals[-1],
    }
    return "\n".join(lines) + "\n", pi_star, meta


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rng = random.Random(MASTER_SEED)

    specs = [
        # 4 Sparse / Clustered Hidden-Path S tests (frac(S>80) ~ 1% - 3%, N in [250, 500])
        {"file": "stress_01_sparse_n260.in", "family": "sparse_path", "N": 260, "M": 260,  "target_rho": 0.78, "min_margin": 1.08, "pi_jitter": 28, "p_hi": 0.22, "trap_prob": 0.30, "dag_span": 60, "win_range": (45, 110)},
        {"file": "stress_02_sparse_n350.in", "family": "sparse_path", "N": 350, "M": 525,  "target_rho": 0.84, "min_margin": 1.06, "pi_jitter": 32, "p_hi": 0.25, "trap_prob": 0.35, "dag_span": 75, "win_range": (55, 130)},
        {"file": "stress_03_sparse_n440.in", "family": "sparse_path", "N": 440, "M": 1320, "target_rho": 0.88, "min_margin": 1.05, "pi_jitter": 25, "p_hi": 0.28, "trap_prob": 0.40, "dag_span": 65, "win_range": (40, 100)},
        {"file": "stress_04_sparse_n500.in", "family": "sparse_path", "N": 500, "M": 500,  "target_rho": 0.82, "min_margin": 1.06, "pi_jitter": 40, "p_hi": 0.24, "trap_prob": 0.40, "dag_span": 90, "win_range": (70, 160)},
        # 4 Heavy-Tail O/p_in tests (Pareto/Log-normal hubs, tight rho_B in [0.85, 0.98], mixed DAG/Interval)
        {"file": "stress_05_heavytail_n280.in", "family": "heavy_tail", "N": 280, "M": 420,  "target_rho": 0.88, "min_margin": 1.03, "pi_jitter": 14, "dag_span": 55, "win_range": (35, 90)},
        {"file": "stress_06_heavytail_n380.in", "family": "heavy_tail", "N": 380, "M": 1520, "target_rho": 0.93, "min_margin": 1.02, "pi_jitter": 10, "dag_span": 45, "win_range": (25, 70)},
        {"file": "stress_07_heavytail_n450.in", "family": "heavy_tail", "N": 450, "M": 2700, "target_rho": 0.96, "min_margin": 1.015,"pi_jitter": 8,  "dag_span": 40, "win_range": (20, 55)},
        {"file": "stress_08_heavytail_n500.in", "family": "heavy_tail", "N": 500, "M": 600,  "target_rho": 0.975,"min_margin": 1.012,"pi_jitter": 7,  "dag_span": 60, "win_range": (35, 95)},
    ]

    manifest = []
    for sp in specs:
        text, pi_star, meta = generate_instance(sp, rng)
        in_path = OUT_DIR / sp["file"]
        in_path.write_text(text, encoding="utf-8")

        # Verify planted permutation with tools/local_scorer.exe
        with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="utf-8") as tf:
            tf.write(" ".join(map(str, pi_star)) + "\n")
            tmp_out = Path(tf.name)
        try:
            res = subprocess.run([str(SCORER), str(in_path), str(tmp_out)], capture_output=True, text=True, check=True)
            out_score = float(res.stdout.strip())
            err_line = res.stderr.strip()
            assert "VALID" in err_line and out_score > 0.0, f"Planted pi* INVALID on {sp['file']}: {res.stdout} | {res.stderr}"
            meta["planted_score"] = round(out_score, 6)
            meta["planted_detail"] = err_line
        finally:
            tmp_out.unlink(missing_ok=True)

        manifest.append(meta)
        print(
            f"[OK] {meta['file']:<26} fam={meta['family']:<11} N={meta['N']:3d} M={meta['M']:4d} "
            f"rho_B={meta['smith_over_B']:.4f} S>80={meta['frac_S_gt80_pct']:4.2f}% "
            f"O[med/p95]={meta['O_med']}/{meta['O_p95']} Pin[med/p95]={meta['Pin_med']}/{meta['Pin_p95']}"
        )

    (OUT_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"\nSaved 8 stress tests + manifest to {OUT_DIR}")


if __name__ == "__main__":
    main()
