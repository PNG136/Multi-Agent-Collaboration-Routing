#!/usr/bin/env python3
"""
Empirical verification of static/structural audit items ([2.1], [2.4], [2.5], [2.6], [3.2], [4.2])
across all 27 test instances (tests/samples + tests/generated) and CF/local benchmark logs.
Strictly read-only with respect to src/ and tests/.
"""

import glob
import json
import os
import statistics
from collections import deque
from pathlib import Path
import numpy as np

from survey_tests import parse_instance


def verify_domain_prop_v2_vs_v3(d):
    """Compare v02 propagation (DAG + Prefix/Suffix Hall) vs enhanced (+ Sub-interval Hall + R<L -> anc/desc)."""
    N = d["N"]
    edges = d["edges"]
    l_raw = d["l_raw"].copy()
    r_raw = d["r_raw"].copy()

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

    anc0 = [0] * N
    desc0 = [0] * N
    for u in topo:
        au = anc0[u] | (1 << u)
        for v in adj[u]:
            anc0[v] |= au
    for u in reversed(topo):
        for v in adj[u]:
            desc0[u] |= (1 << v) | desc0[v]

    # --- v02 baseline propagation ---
    L2 = np.maximum(1, l_raw).copy()
    R2 = np.minimum(N, r_raw).copy()
    for i in range(N):
        L2[i] = max(L2[i], anc0[i].bit_count() + 1)
        R2[i] = min(R2[i], N - desc0[i].bit_count())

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
        cnt = np.bincount(np.clip(R2, 1, N), minlength=N + 1)
        cum = 0
        for p in range(1, N):
            cum += int(cnt[p])
            if cum == p:
                mask = (R2 > p) & (L2 <= p)
                if np.any(mask):
                    L2[mask] = p + 1
                    changed = True
        cnt = np.bincount(np.clip(L2, 1, N), minlength=N + 1)
        cum = 0
        for p in range(N, 1, -1):
            cum += int(cnt[p])
            if cum == N - p + 1:
                mask = (L2 < p) & (R2 >= p)
                if np.any(mask):
                    R2[mask] = p - 1
                    changed = True

    def count_valid_arcs_and_clb(L, R, anc, desc):
        O = d["O"]
        pin = d["p_in"]
        pout = d["p_out"]
        c_const = int(d["L0"]) * int(np.sum(pin)) + int(np.sum(pout * O))
        c_var = 0
        arcs = 0
        forced = 0
        for i in range(N):
            di, ai = desc[i], anc[i]
            li, ri = int(L[i]), int(R[i])
            Oi, pi = int(O[i]), int(pin[i])
            for j in range(i + 1, N):
                lj, rj = int(L[j]), int(R[j])
                Oj, pj = int(O[j]), int(pin[j])
                ibj = bool(((di >> j) & 1) or (ri < lj))
                jbi = bool(((ai >> j) & 1) or (rj < li))
                if ibj:
                    forced += 1
                    c_var += Oi * pj
                elif jbi:
                    forced += 1
                    c_var += Oj * pi
                else:
                    c_var += min(Oi * pj, Oj * pi)
                if not jbi and max(li + 1, lj) <= min(ri + 1, rj) and (di & anc[j]) == 0:
                    arcs += 1
                if not ibj and max(lj + 1, li) <= min(rj + 1, ri) and (desc[j] & ai) == 0:
                    arcs += 1
        return c_const + c_var, arcs, forced

    clb2, arcs2, forced2 = count_valid_arcs_and_clb(L2, R2, anc0, desc0)

    # --- v03 enhanced propagation: + Sub-interval Hall [a,b] + feedback R[u] < L[v] into anc/desc ---
    L3 = L2.copy()
    R3 = R2.copy()
    anc3 = anc0[:]
    desc3 = desc0[:]
    subhall_hits = 0
    rl_feedback_edges = 0

    changed = True
    iters = 0
    while changed and iters < 20:
        changed = False
        iters += 1

        # 1. Feed R[u] < L[v] back into anc3/desc3 and re-close
        new_rel = False
        for u in range(N):
            ru = int(R3[u])
            du = desc3[u]
            for v in range(N):
                if u != v and ru < int(L3[v]) and not ((du >> v) & 1):
                    du |= (1 << v) | desc3[v]
                    anc3[v] |= (1 << u) | anc3[u]
                    rl_feedback_edges += 1
                    new_rel = True
            desc3[u] = du
        if new_rel:
            # Close transitive relations
            # Since partial order is acyclic, propagate via existing bitmasks
            for u in range(N):
                # For every ancestor a of u, a must also have desc3[u]
                pass
            # Simple fixpoint on bitsets
            c2 = True
            while c2:
                c2 = False
                for u in range(N):
                    m = desc3[u]
                    # Check any v in desc3[u]
                    # Fast: if L3[u] < anc3[u].bit_count() + 1 -> tighten
                    nl = anc3[u].bit_count() + 1
                    nr = N - desc3[u].bit_count()
                    if nl > L3[u]:
                        L3[u] = nl
                        changed = True
                    if nr < R3[u]:
                        R3[u] = nr
                        changed = True
            # Propagate L/R along all anc/desc (not just original adj!)
            for u in range(N):
                lu1 = int(L3[u]) + 1
                ru = int(R3[u])
                m = desc3[u]
                while m:
                    lsb = m & -m
                    v = lsb.bit_length() - 1
                    m ^= lsb
                    if lu1 > L3[v]:
                        L3[v] = lu1
                        changed = True
                    if R3[v] - 1 < ru:
                        ru = int(R3[v]) - 1
                if ru < R3[u]:
                    R3[u] = ru
                    changed = True

        # 2. Sub-interval Hall [a, b]: count nodes with a <= L[i] and R[i] <= b
        # For each a = 1..N, bucket by R[i] for nodes with L[i] >= a
        for a in range(1, N + 1):
            # Nodes with L3 >= a
            cnt_r = [0] * (N + 2)
            for i in range(N):
                if L3[i] >= a:
                    cnt_r[int(R3[i])] += 1
            cum = 0
            for b in range(a, N + 1):
                cum += cnt_r[b]
                if cum == b - a + 1 and (a > 1 or b < N):
                    # Saturated interval [a, b]!
                    # Any node NOT contained in [a, b] cannot take positions in [a, b]:
                    # - If L[y] < a and R[y] in [a, b] -> R[y] = a - 1
                    # - If R[y] > b and L[y] in [a, b] -> L[y] = b + 1
                    for y in range(N):
                        ly, ry = int(L3[y]), int(R3[y])
                        if ly < a and a <= ry <= b:
                            R3[y] = a - 1
                            subhall_hits += 1
                            changed = True
                        elif ry > b and a <= ly <= b:
                            L3[y] = b + 1
                            subhall_hits += 1
                            changed = True

    clb3, arcs3, forced3 = count_valid_arcs_and_clb(L3, R3, anc3, desc3)
    w2 = float(np.mean(R2 - L2 + 1))
    w3 = float(np.mean(R3 - L3 + 1))
    return {
        "w2": w2,
        "w3": w3,
        "dw": w2 - w3,
        "pinned2": int(np.sum(L2 == R2)),
        "pinned3": int(np.sum(L3 == R3)),
        "clb_delta_pct": 100.0 * (clb3 - clb2) / float(d["B"]),
        "arcs2": arcs2,
        "arcs3": arcs3,
        "arcs_pruned_extra": arcs2 - arcs3,
        "forced_extra": forced3 - forced2,
        "subhall_hits": subhall_hits,
        "rl_fb": rl_feedback_edges,
    }


def main():
    root = Path(__file__).resolve().parent.parent.parent
    manifest = {m["file"]: m for m in json.loads((root / "tests" / "generated" / "manifest.json").read_text())}
    paths = sorted(glob.glob(str(root / "tests" / "samples" / "*.in"))) + \
            sorted(glob.glob(str(root / "tests" / "generated" / "*.in")))

    print("=== [2.1] SMITH RATIO OUTLIER AUDIT & [3.2] S/R PACKED EXACTNESS CHECK ===")
    print(f"{'File':<28} {'Grp':<12} {'N':>3} | {'sr_med':>7} {'sr_p95':>7} {'sr_max':>8} {'max/med':>8} {'<0.05mx%':>8} | {'SR_exact':>8} {'Pin':>3}")
    print("-" * 112)

    sr_ratios_max_med = []
    sr_compressed_pcts = []
    all_sr_exact = True
    prop_rows = []

    for p in paths:
        fn = os.path.basename(p)
        grp = "samples" if "samples" in p else manifest[fn]["family"]
        d = parse_instance(p)
        sr = d["O"].astype(np.float64) / d["p_in"].astype(np.float64)
        med = float(np.median(sr))
        p95 = float(np.percentile(sr, 95))
        mx = float(np.max(sr))
        ratio_mm = mx / max(1e-9, med)
        comp_pct = 100.0 * float(np.mean(sr / max(1.0, mx) < 0.05))
        sr_ratios_max_med.append(ratio_mm)
        sr_compressed_pcts.append(comp_pct)

        # Check [3.2]: Are S*1000 and R*1000 exact integers within 17-bit / 10-bit?
        s_err = float(np.max(np.abs(d["S"] * 1000.0 - np.round(d["S"] * 1000.0))))
        r_err = float(np.max(np.abs(d["R"] * 1000.0 - np.round(d["R"] * 1000.0))))
        s_max_int = int(np.max(np.round(d["S"] * 1000.0)))
        r_max_int = int(np.max(np.round(d["R"] * 1000.0)))
        exact_ok = (s_err < 1e-6 and r_err < 1e-6 and s_max_int < (1 << 17) and r_max_int < (1 << 10))
        all_sr_exact = all_sr_exact and exact_ok

        # Check [2.4] Domain Propagation
        pr = verify_domain_prop_v2_vs_v3(d)
        prop_rows.append((fn, grp, d["N"], pr))

        print(f"{fn:<28} {grp:<12} {d['N']:>3} | {med:>7.2f} {p95:>7.2f} {mx:>8.1f} {ratio_mm:>8.1f} {comp_pct:>7.1f}% | {'YES' if exact_ok else 'NO':>8} {pr['pinned2']:>3}")

    print(f"\n[2.1 Summary] Median(max/med)={statistics.median(sr_ratios_max_med):.1f}x, Max(max/med)={max(sr_ratios_max_med):.1f}x, "
          f"Avg % agents compressed into [0, 0.05*max_smith] = {statistics.mean(sr_compressed_pcts):.1f}%")
    print(f"[3.2 Summary] All 27 tests exact uint32_t (17b S + 10b R) = {all_sr_exact}")

    print("\n=== [2.4] ENHANCED DOMAIN PROPAGATION (Sub-interval Hall + R<L -> anc/desc) ===")
    print(f"{'File':<28} {'Grp':<12} | {'W_v2':>6} {'W_v3':>6} {'dW':>6} | {'Pin2->3':>7} | {'dCLB%':>7} | {'Arcs2':>7} {'ExtraPrn':>8} | {'SubHall':>7} {'RL_fb':>6}")
    print("-" * 116)
    tot_dw = 0.0
    tot_arc_prn = 0
    tot_subhall = 0
    for fn, grp, N, pr in prop_rows:
        tot_dw += pr["dw"]
        tot_arc_prn += pr["arcs_pruned_extra"]
        tot_subhall += pr["subhall_hits"]
        if pr["dw"] > 1e-6 or pr["arcs_pruned_extra"] > 0 or pr["subhall_hits"] > 0 or pr["clb_delta_pct"] > 1e-6 or grp in ("dense_dag", "mixed"):
            print(f"{fn:<28} {grp:<12} | {pr['w2']:>6.2f} {pr['w3']:>6.2f} {pr['dw']:>6.2f} | "
                  f"{pr['pinned2']:>3}->{pr['pinned3']:<3} | {pr['clb_delta_pct']:>+6.3f}% | "
                  f"{pr['arcs2']:>7} {pr['arcs_pruned_extra']:>8} | {pr['subhall_hits']:>7} {pr['rl_fb']:>6}")
    print(f"[2.4 Summary] Total dW across 27 tests = {tot_dw:.3f}, Total extra arcs pruned = {tot_arc_prn}, Total sub-interval Hall hits = {tot_subhall}")

    # Summary of gen_vs_cf_validation.json
    val_path = root / "scripts" / "analysis" / "gen_vs_cf_validation.json"
    if val_path.exists():
        recs = json.loads(val_path.read_text())
        print("\n=== LOCAL v01 vs v02 SUMMARY (25 CALIBRATED GENERATED TESTS) ===")
        for fam in ["gain", "tight_budget", "risk", "dense_dag", "mixed"]:
            sub = [r for r in recs if r["family"] == fam]
            v1a = statistics.mean(r["v01_score"] for r in sub)
            v2a = statistics.mean(r["v02_score"] for r in sub)
            da = statistics.mean(r["delta"] for r in sub)
            t2a = statistics.mean(r["v02_time_s"] for r in sub)
            print(f"  {fam:<13}: v01={v1a:.3f} -> v02={v2a:.3f} (avg d={da:+.3f}, sum d={sum(r['delta'] for r in sub):+.2f}) | avg v02_time={t2a:.3f}s")
        print(f"  TOTAL (25)   : v01={sum(r['v01_score'] for r in recs):.2f} -> v02={sum(r['v02_score'] for r in recs):.2f} (net d={sum(r['delta'] for r in recs):+.2f})")


if __name__ == "__main__":
    main()
