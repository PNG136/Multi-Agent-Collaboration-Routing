#!/usr/bin/env python3
r"""
Diff Audit Diagnostic Engine (scripts/oracle/diff_audit.py):
Compares Current Solver (v07 from src/main.cpp & v06 from submit/solution.cpp) against
Reference Oracle solutions (Exact mini-suite + BKS DB) on 4 core diagnostic metrics:

  1. Real Score Gap (BKS - Current) & Inter-Seed Dispersion (min/mean/std/max across seeds)
  2. Candidate Blindness: % of edges in (BKS \ Current) outside v07's cand_out / (cand_out U cand_in)
  3. Component Trade-off: Delta G, Delta (Cost/B), Delta E + exact Log-Objective Attribution
  4. Edge Overlap & Alternating Cycle Sizes (symmetric difference cycle decomposition -> exact k-opt order)
     + Common-Cut Segment & Position Displacement stats
"""

from __future__ import annotations

import argparse
import json
import math
import os
import statistics
import subprocess
import tempfile
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Set, Tuple

ROOT = Path(__file__).resolve().parent.parent.parent
ORACLE_DIR = ROOT / "scripts" / "oracle"
BIN_DIR = ORACLE_DIR / "bin"
REPORTS_DIR = ROOT / "reports" / "oracle"
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")
CAND_EXE = ORACLE_DIR / ("cand_dump.exe" if os.name == "nt" else "cand_dump")
BKS_DB_PATH = REPORTS_DIR / "bks_db.json"
CURRENT_CACHE_PATH = REPORTS_DIR / "current_tours_cache.json"
AUDIT_OUT_PATH = REPORTS_DIR / "diff_audit_report.json"


def verify_and_parse(inst_path: Path, pi: List[int]) -> Dict:
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        tf.write(" ".join(map(str, pi)) + "\n")
        tmp = Path(tf.name)
    try:
        res = subprocess.run([str(SCORER), str(inst_path), str(tmp)], capture_output=True, text=True, check=True)
        pts = float(res.stdout.strip())
        err = res.stderr.strip()
        assert err.startswith("VALID"), f"INVALID on {inst_path.name}: {err}"
        # Parse VALID | Points=... | Q=... | G=... | Cost=c/B (...%) | E=...
        parts = [p.strip() for p in err.split("|")]
        out = {"points": pts, "detail": err}
        for p in parts:
            if p.startswith("Q="):
                out["Q"] = float(p[2:])
            elif p.startswith("G="):
                out["G"] = float(p[2:])
            elif p.startswith("Cost="):
                cb = p[5:].split()[0]
                c_str, b_str = cb.split("/")
                out["cost"] = int(c_str)
                out["B"] = int(b_str)
            elif p.startswith("E="):
                out["E"] = float(p[2:])
        return out
    finally:
        tmp.unlink(missing_ok=True)


def run_solver(exe: Path, inst_path: Path) -> Tuple[List[int], float]:
    t0 = time.perf_counter()
    with open(inst_path, "rb") as fin:
        res = subprocess.run([str(exe)], stdin=fin, capture_output=True, timeout=20.0)
    dt = time.perf_counter() - t0
    if res.returncode != 0:
        raise RuntimeError(f"{exe.name} failed on {inst_path.name}: rc={res.returncode}")
    return [int(x) for x in res.stdout.decode("ascii").strip().split()], dt


def dump_v07_candidates(inst_path: Path, g_ref: float) -> Tuple[List[Set[int]], List[Set[int]]]:
    with open(inst_path, "rb") as fin:
        res = subprocess.run([str(CAND_EXE), "--gref", f"{g_ref:.3f}"], stdin=fin, capture_output=True, text=True, check=True)
    js = json.loads(res.stdout.strip())
    cand_out = [set()] + [set(lst) for lst in js["cand_out"]]
    cand_in = [set()] + [set(lst) for lst in js["cand_in"]]
    return cand_out, cand_in


def alternating_cycle_sizes(pi_bks: List[int], pi_cur: List[int]) -> List[int]:
    """
    Exact alternating cycle decomposition of symmetric difference between two Hamiltonian paths
    (closed with dummy node 0: 0 -> pi[0] -> ... -> pi[N-1] -> 0).
    In the closed cycle representation, every node has out-degree 1 in E_bks and in-degree 1 in E_cur.
    Removing common directed edges leaves a balanced alternating graph where following:
      u --(bks edge)--> v --(reverse cur edge)--> w ...
    decomposes into disjoint alternating cycles of half-length k (k edges removed from cur, k added from bks).
    k=2 corresponds to 2-opt/swap, k=3 to 3-opt/insertion/Or-opt, k=4 to 4-opt/Eq4/Double-Bridge, k>=5 to higher-order k-opt.
    """
    n = len(pi_bks)
    bks_next = {0: pi_bks[0], pi_bks[-1]: 0}
    cur_next = {0: pi_cur[0], pi_cur[-1]: 0}
    for i in range(n - 1):
        bks_next[pi_bks[i]] = pi_bks[i + 1]
        cur_next[pi_cur[i]] = pi_cur[i + 1]

    cur_prev = {v: u for u, v in cur_next.items()}

    # Build alternating transition: u -> cur_prev[bks_next[u]] for nodes where bks_next[u] != cur_next[u]
    diff_nodes = [u for u in range(n + 1) if bks_next[u] != cur_next[u]]
    visited = set()
    cycle_ks: List[int] = []

    for start in diff_nodes:
        if start in visited:
            continue
        cur = start
        k = 0
        while cur not in visited:
            visited.add(cur)
            nxt_b = bks_next[cur]
            cur = cur_prev[nxt_b]
            k += 1
        cycle_ks.append(k)

    cycle_ks.sort()
    return cycle_ks


def common_cut_stats(pi_a: List[int], pi_b: List[int]) -> Dict:
    n = len(pi_a)
    cuts = [0]
    seen_a = set()
    seen_b = set()
    diff = set()
    for idx in range(n):
        ua, ub = pi_a[idx], pi_b[idx]
        if ua in seen_b:
            diff.discard(ua)
        else:
            seen_a.add(ua)
            diff.add(ua)
        if ub in seen_a:
            diff.discard(ub)
        else:
            seen_b.add(ub)
            diff.add(ub)
        if not diff:
            cuts.append(idx + 1)
    seg_lens = [cuts[i + 1] - cuts[i] for i in range(len(cuts) - 1)]
    diff_seg_lens = [
        cuts[i + 1] - cuts[i]
        for i in range(len(cuts) - 1)
        if pi_a[cuts[i] : cuts[i + 1]] != pi_b[cuts[i] : cuts[i + 1]]
    ]
    pos_a = {u: i for i, u in enumerate(pi_a)}
    pos_b = {u: i for i, u in enumerate(pi_b)}
    disps = [abs(pos_a[u] - pos_b[u]) for u in range(1, n + 1)]
    return {
        "num_common_cuts": max(0, len(cuts) - 2),
        "num_diff_segs": len(diff_seg_lens),
        "max_diff_seg_len": max(diff_seg_lens) if diff_seg_lens else 0,
        "mean_disp": round(sum(disps) / n, 2),
        "max_disp": max(disps),
    }


def analyze_pair(
    inst_path: Path,
    bks_rec: Dict,
    cur_pi: List[int],
    cur_eval: Dict,
    cand_out: List[Set[int]],
    cand_in: List[Set[int]],
) -> Dict:
    pi_bks = bks_rec["pi"]
    N = len(pi_bks)
    edges_bks = {(pi_bks[i], pi_bks[i + 1]) for i in range(N - 1)}
    edges_cur = {(cur_pi[i], cur_pi[i + 1]) for i in range(N - 1)}

    shared = edges_bks & edges_cur
    bks_only = edges_bks - edges_cur

    miss_out = sum(1 for u, v in bks_only if v not in cand_out[u])
    miss_both = sum(1 for u, v in bks_only if (v not in cand_out[u]) and (u not in cand_in[v]))
    all_bks_miss_out = sum(1 for u, v in edges_bks if v not in cand_out[u])
    all_bks_miss_both = sum(1 for u, v in edges_bks if (v not in cand_out[u]) and (u not in cand_in[v]))

    n_diff = len(bks_only)
    blind_out_pct = (100.0 * miss_out / n_diff) if n_diff > 0 else 0.0
    blind_both_pct = (100.0 * miss_both / n_diff) if n_diff > 0 else 0.0
    all_blind_both_pct = 100.0 * all_bks_miss_both / max(1, N - 1)

    # Component trade-off & exact log-objective attribution
    Q = cur_eval["Q"]
    B = float(cur_eval["B"])
    dG = bks_rec["G"] - cur_eval["G"]
    dCost_pct = 100.0 * (bks_rec["cost"] - cur_eval["cost"]) / B
    dE = bks_rec["E"] - cur_eval["E"]

    dlog_G = math.log((Q + bks_rec["G"]) / max(1e-12, Q + cur_eval["G"]))
    dlog_Cost = -(bks_rec["cost"] - cur_eval["cost"]) / B
    dlog_E = -0.002 * dE
    dlog_tot = dlog_G + dlog_Cost + dlog_E

    # Alternating cycle decomposition
    cyc_ks = alternating_cycle_sizes(pi_bks, cur_pi)
    c_k2 = sum(1 for k in cyc_ks if k == 2)
    c_k3 = sum(1 for k in cyc_ks if k == 3)
    c_k4 = sum(1 for k in cyc_ks if k == 4)
    c_k5_8 = sum(1 for k in cyc_ks if 5 <= k <= 8)
    c_k9p = sum(1 for k in cyc_ks if k >= 9)
    # Also count edges inside each k-bucket
    e_k2 = sum(k for k in cyc_ks if k == 2)
    e_k3 = sum(k for k in cyc_ks if k == 3)
    e_k4 = sum(k for k in cyc_ks if k == 4)
    e_k5_8 = sum(k for k in cyc_ks if 5 <= k <= 8)
    e_k9p = sum(k for k in cyc_ks if k >= 9)

    cc = common_cut_stats(pi_bks, cur_pi)

    # Seed dispersion from best_run
    best_run = bks_rec.get("best_run", {})
    s_pts = [s["points"] for s in best_run.get("seed_results", [])]
    if s_pts:
        seed_disp = {
            "min": min(s_pts),
            "mean": statistics.mean(s_pts),
            "std": statistics.pstdev(s_pts) if len(s_pts) > 1 else 0.0,
            "max": max(s_pts),
            "range": max(s_pts) - min(s_pts),
        }
    else:
        seed_disp = {"min": bks_rec["points"], "mean": bks_rec["points"], "std": 0.0, "max": bks_rec["points"], "range": 0.0}

    return {
        "file": bks_rec["file"],
        "family": bks_rec["family"],
        "N": N,
        "bks_points": bks_rec["points"],
        "cur_points": cur_eval["points"],
        "gap_points": bks_rec["points"] - cur_eval["points"],
        "pct_of_bks": 100.0 * cur_eval["points"] / bks_rec["points"] if bks_rec["points"] > 0 else 100.0,
        "seed_disp": seed_disp,
        "beam_best_points": best_run.get("beam_best_points", 0.0),
        "xover_gain": best_run.get("post_xover_points", 0.0) - best_run.get("pre_xover_points", 0.0),
        "xover_wins": best_run.get("xover_wins", 0),
        "wdp_imps": best_run.get("wdp_imps", 0),
        "blindness": {
            "diff_edges": n_diff,
            "miss_cand_out": miss_out,
            "miss_cand_both": miss_both,
            "blind_out_pct": round(blind_out_pct, 2),
            "blind_both_pct": round(blind_both_pct, 2),
            "all_bks_miss_out": all_bks_miss_out,
            "all_bks_miss_both": all_bks_miss_both,
            "all_bks_blind_both_pct": round(all_blind_both_pct, 2),
        },
        "tradeoff": {
            "dG": round(dG, 3),
            "dCost_pct_B": round(dCost_pct, 4),
            "dE": round(dE, 3),
            "dlog_G": round(dlog_G, 6),
            "dlog_Cost": round(dlog_Cost, 6),
            "dlog_E": round(dlog_E, 6),
            "dlog_total": round(dlog_tot, 6),
        },
        "structure": {
            "shared_edges": len(shared),
            "shared_pct": round(100.0 * len(shared) / max(1, N - 1), 2),
            "diff_pct": round(100.0 * n_diff / max(1, N - 1), 2),
            "num_cycles": len(cyc_ks),
            "cycle_ks": cyc_ks,
            "max_k": max(cyc_ks) if cyc_ks else 0,
            "median_k": statistics.median(cyc_ks) if cyc_ks else 0,
            "cycles_by_k": {"k2": c_k2, "k3": c_k3, "k4": c_k4, "k5_8": c_k5_8, "k9p": c_k9p},
            "edges_by_k": {"k2": e_k2, "k3": e_k3, "k4": e_k4, "k5_8": e_k5_8, "k9p": e_k9p},
            "common_cuts": cc,
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Diff Audit: Current (v07/v06) vs BKS DB")
    parser.add_argument("--current", choices=["v07", "v06"], default="v07")
    parser.add_argument("--refresh-current", action="store_true", help="Re-run current solver instead of using cache")
    args = parser.parse_args()

    if not BKS_DB_PATH.is_file():
        print(f"ERROR: {BKS_DB_PATH} not found. Run scripts/oracle/run_oracle.py first.")
        raise SystemExit(2)

    BIN_DIR.mkdir(parents=True, exist_ok=True)
    exe = BIN_DIR / (f"solver_{args.current}.exe" if os.name == "nt" else f"solver_{args.current}")
    if not exe.is_file():
        src = (ROOT / "src" / "main.cpp") if args.current == "v07" else (ROOT / "submit" / "solution.cpp")
        subprocess.run(["g++", "-O2", "-std=c++17", str(src), "-o", str(exe)], check=True)

    bks_db = json.loads(BKS_DB_PATH.read_text(encoding="utf-8"))
    bks_tests: Dict[str, Dict] = bks_db.get("tests", {})
    cache = json.loads(CURRENT_CACHE_PATH.read_text(encoding="utf-8")) if CURRENT_CACHE_PATH.is_file() else {}
    ver_cache: Dict[str, Dict] = cache.setdefault(args.current, {})

    sorted_items = sorted(bks_tests.items())
    to_run = [
        (name, ROOT / bks_rec["path"])
        for name, bks_rec in sorted_items
        if args.refresh_current or (name not in ver_cache)
    ]
    if to_run:
        print(f"[EVAL] Running {args.current} on {len(to_run)} uncached test(s) (4 parallel workers)...", flush=True)

        def _eval_worker(item: Tuple[str, Path]) -> Tuple[str, List[int], Dict]:
            nm, ip = item
            pi, dt = run_solver(exe, ip)
            ev = verify_and_parse(ip, pi)
            ev["time_sec"] = round(dt, 4)
            return nm, pi, ev

        with ThreadPoolExecutor(max_workers=4) as pool:
            for nm, pi, ev in pool.map(_eval_worker, to_run):
                ver_cache[nm] = {"pi": pi, "eval": ev}
        CURRENT_CACHE_PATH.write_text(json.dumps(cache, indent=2), encoding="utf-8")

    rows = []
    for name, bks_rec in sorted_items:
        inst_path = ROOT / bks_rec["path"]
        cur_pi = ver_cache[name]["pi"]
        cur_eval = ver_cache[name]["eval"]
        cand_out, cand_in = dump_v07_candidates(inst_path, cur_eval["G"])
        row = analyze_pair(inst_path, bks_rec, cur_pi, cur_eval, cand_out, cand_in)
        rows.append(row)

    print(f"\n==================== DIFF AUDIT: {args.current.upper()} vs SUPER-ORACLE BKS ({len(rows)} tests) ====================")
    print("\n[1] SCORE GAP & SEED DISPERSION")
    print(f"{'Test':<30} {'Fam':<12} {args.current:>9} {'BKS':>9} {'Gap':>8} {'%BKS':>7} {'SeedStd':>8} {'SeedRng':>8} {'Xover':>8}")
    print("-" * 108)
    for r in rows:
        sd = r["seed_disp"]
        print(
            f"{r['file']:<30} {r['family']:<12} {r['cur_points']:>9.4f} {r['bks_points']:>9.4f} "
            f"{r['gap_points']:>+8.4f} {r['pct_of_bks']:>6.2f}% {sd['std']:>8.4f} {sd['range']:>8.4f} {r['xover_gain']:>+8.4f}"
        )

    print("\n[2] CANDIDATE BLINDNESS (v07 cand_out/cand_in: K_SD=14, K_RC=10, K_RAW=8)")
    print(f"{'Test':<30} {'Fam':<12} {'DiffE':>6} {'!Out':>6} {'!Out%':>7} {'!Both':>6} {'!Both%':>7} {'AllBKS!Both%':>13}")
    print("-" * 96)
    for r in rows:
        bl = r["blindness"]
        print(
            f"{r['file']:<30} {r['family']:<12} {bl['diff_edges']:>6d} {bl['miss_cand_out']:>6d} "
            f"{bl['blind_out_pct']:>6.2f}% {bl['miss_cand_both']:>6d} {bl['blind_both_pct']:>6.2f}% {bl['all_bks_blind_both_pct']:>12.2f}%"
        )

    print("\n[3] COMPONENT TRADE-OFF (BKS - Current) & EXACT LOG-GAP ATTRIBUTION")
    print(f"{'Test':<30} {'Fam':<12} {'dG':>9} {'d(C/B)%':>9} {'dE':>8} | {'dLogG':>9} {'dLogC':>9} {'dLogE':>9} {'dLogTot':>9}")
    print("-" * 112)
    for r in rows:
        tr = r["tradeoff"]
        print(
            f"{r['file']:<30} {r['family']:<12} {tr['dG']:>+9.2f} {tr['dCost_pct_B']:>+8.4f}% {tr['dE']:>+8.3f} | "
            f"{tr['dlog_G']:>+9.5f} {tr['dlog_Cost']:>+9.5f} {tr['dlog_E']:>+9.5f} {tr['dlog_total']:>+9.5f}"
        )

    print("\n[4] EDGE OVERLAP & ALTERNATING CYCLE SIZES (Exact k-opt Decomposition)")
    print(f"{'Test':<30} {'Fam':<12} {'Shared%':>8} {'Cyc#':>5} {'MaxK':>5} {'k=2':>5} {'k=3':>5} {'k=4':>5} {'5..8':>5} {'k>=9':>5} | {'Cuts':>5} {'MeanDisp':>8}")
    print("-" * 114)
    for r in rows:
        st = r["structure"]
        ck = st["cycles_by_k"]
        cc = st["common_cuts"]
        print(
            f"{r['file']:<30} {r['family']:<12} {st['shared_pct']:>7.2f}% {st['num_cycles']:>5d} {st['max_k']:>5d} "
            f"{ck['k2']:>5d} {ck['k3']:>5d} {ck['k4']:>5d} {ck['k5_8']:>5d} {ck['k9p']:>5d} | "
            f"{cc['num_common_cuts']:>5d} {cc['mean_disp']:>8.2f}"
        )

    # Per-family aggregated summary across all 4 core metrics
    fam_order = ["gain", "tight_budget", "risk", "dense_dag", "mixed", "sparse_path", "heavy_tail"]
    by_fam: Dict[str, List[Dict]] = defaultdict(list)
    for r in rows:
        by_fam[r["family"]].append(r)

    def summarize_group(grp: List[Dict]) -> Dict:
        k = len(grp)
        cur_sum = sum(r["cur_points"] for r in grp)
        bks_sum = sum(r["bks_points"] for r in grp)
        gap_sum = bks_sum - cur_sum
        return {
            "count": k,
            "cur_sum": round(cur_sum, 4),
            "bks_sum": round(bks_sum, 4),
            "gap_sum": round(gap_sum, 4),
            "cur_avg": round(cur_sum / k, 4),
            "bks_avg": round(bks_sum / k, 4),
            "gap_avg": round(gap_sum / k, 4),
            "pct_bks": round(100.0 * cur_sum / bks_sum, 3) if bks_sum > 0 else 100.0,
            "avg_seed_std": round(sum(r["seed_disp"]["std"] for r in grp) / k, 4),
            "avg_seed_rng": round(sum(r["seed_disp"]["range"] for r in grp) / k, 4),
            "sum_xover_gain": round(sum(r["xover_gain"] for r in grp), 4),
            "avg_blind_out_pct": round(sum(r["blindness"]["blind_out_pct"] for r in grp) / k, 2),
            "avg_blind_both_pct": round(sum(r["blindness"]["blind_both_pct"] for r in grp) / k, 2),
            "avg_dG": round(sum(r["tradeoff"]["dG"] for r in grp) / k, 2),
            "avg_dCost_pct_B": round(sum(r["tradeoff"]["dCost_pct_B"] for r in grp) / k, 4),
            "avg_dE": round(sum(r["tradeoff"]["dE"] for r in grp) / k, 3),
            "avg_dlog_G": round(sum(r["tradeoff"]["dlog_G"] for r in grp) / k, 5),
            "avg_dlog_Cost": round(sum(r["tradeoff"]["dlog_Cost"] for r in grp) / k, 5),
            "avg_dlog_E": round(sum(r["tradeoff"]["dlog_E"] for r in grp) / k, 5),
            "avg_shared_pct": round(sum(r["structure"]["shared_pct"] for r in grp) / k, 2),
            "avg_max_k": round(sum(r["structure"]["max_k"] for r in grp) / k, 1),
            "avg_cuts": round(sum(r["structure"]["common_cuts"]["num_common_cuts"] for r in grp) / k, 1),
            "avg_mean_disp": round(sum(r["structure"]["common_cuts"]["mean_disp"] for r in grp) / k, 2),
        }

    fam_summaries = {}
    print(f"\n[5] PER-FAMILY SUMMARY ({args.current.upper()} vs BKS)")
    print(
        f"{'Family':<14} {'N#':>3} {'CurAvg':>8} {'BKSAvg':>8} {'GapSum':>8} {'%BKS':>7} {'SdRng':>7} {'Xover':>7} | "
        f"{'!Out%':>6} {'!Bth%':>6} | {'dLogG':>8} {'dLogC':>8} {'dLogE':>8} | {'Shr%':>6} {'MxK':>5} {'Cuts':>5}"
    )
    print("-" * 134)
    for fam in fam_order:
        if fam not in by_fam:
            continue
        s = summarize_group(by_fam[fam])
        fam_summaries[fam] = s
        print(
            f"{fam:<14} {s['count']:>3d} {s['cur_avg']:>8.4f} {s['bks_avg']:>8.4f} {s['gap_sum']:>+8.4f} {s['pct_bks']:>6.2f}% "
            f"{s['avg_seed_rng']:>7.4f} {s['sum_xover_gain']:>+7.4f} | {s['avg_blind_out_pct']:>5.1f}% {s['avg_blind_both_pct']:>5.1f}% | "
            f"{s['avg_dlog_G']:>+8.5f} {s['avg_dlog_Cost']:>+8.5f} {s['avg_dlog_E']:>+8.5f} | "
            f"{s['avg_shared_pct']:>5.1f}% {s['avg_max_k']:>5.1f} {s['avg_cuts']:>5.1f}"
        )

    std_rows = [r for r in rows if r["family"] in ("gain", "tight_budget", "risk", "dense_dag", "mixed")]
    str_rows = [r for r in rows if r["family"] in ("sparse_path", "heavy_tail")]
    suite_summaries = {}
    print("-" * 134)
    for label, grp in [("STD_25", std_rows), ("STRESS_8", str_rows), ("ALL_33", rows)]:
        if not grp:
            continue
        s = summarize_group(grp)
        suite_summaries[label] = s
        print(
            f"{label:<14} {s['count']:>3d} {s['cur_avg']:>8.4f} {s['bks_avg']:>8.4f} {s['gap_sum']:>+8.4f} {s['pct_bks']:>6.2f}% "
            f"{s['avg_seed_rng']:>7.4f} {s['sum_xover_gain']:>+7.4f} | {s['avg_blind_out_pct']:>5.1f}% {s['avg_blind_both_pct']:>5.1f}% | "
            f"{s['avg_dlog_G']:>+8.5f} {s['avg_dlog_Cost']:>+8.5f} {s['avg_dlog_E']:>+8.5f} | "
            f"{s['avg_shared_pct']:>5.1f}% {s['avg_max_k']:>5.1f} {s['avg_cuts']:>5.1f}"
        )

    out_path = REPORTS_DIR / f"diff_audit_{args.current}.json"
    out_payload = {
        "current_version": args.current,
        "suite_summaries": suite_summaries,
        "family_summaries": fam_summaries,
        "rows": rows,
    }
    out_path.write_text(json.dumps(out_payload, indent=2), encoding="utf-8")
    AUDIT_OUT_PATH.write_text(json.dumps(out_payload, indent=2), encoding="utf-8")
    print(f"\n[SAVED] {out_path}")


if __name__ == "__main__":
    main()
