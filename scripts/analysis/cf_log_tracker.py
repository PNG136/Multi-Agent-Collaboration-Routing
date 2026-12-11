#!/usr/bin/env python3
"""
Codeforces Submission Log Tracker & Diagnostic Analyzer (CF 2291A).

Strictly read-only with respect to src/ and tests/.
Reads verbatim Codeforces test logs from reports/cf_logs/ (format:
`#id: OK [time_ms, mem_mb]: points X score Y`), extracts structured metrics,
clusters the 25 tests by memory usage (quadratic N estimate), flags abnormal
early-stopping tests and computes unused time headroom vs 4650ms, and when
>= 2 submissions exist, computes pairwise deltas, top-5 gains/regressions,
and groups tests sharing similar variation trends.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import statistics
import sys
from dataclasses import asdict, dataclass
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple


# Ensure UTF-8 output works cleanly on Windows PowerShell / terminals.
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
if hasattr(sys.stderr, "reconfigure"):
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")


LINE_RE = re.compile(
    r"^\s*#(?P<test_id>\d+)\s*:\s*"
    r"(?P<status>[A-Z0-9_]+)\s*"
    r"\[\s*(?P<time>\d+)\s*ms\s*,\s*(?P<mem>\d+(?:\.\d+)?)\s*(?P<mem_unit>KB|MB|GB)\s*\]"
    r"(?:\s*:\s*(?P<rest>.*))?$",
    re.IGNORECASE,
)
POINTS_RE = re.compile(r"\bpoints\s+(-?\d+(?:\.\d+)?)\b", re.IGNORECASE)
SCORE_RE = re.compile(r"\bscore\s+(-?\d+(?:\.\d+)?)\b", re.IGNORECASE)
VERSION_RE = re.compile(r"(?:^|[_\-\s])v(\d+(?:\.\d+)?)", re.IGNORECASE)
FILENAME_SCORE_RE = re.compile(r"_(\d+\.\d+)(?:\.[^.]+)?$")


@dataclass
class TestRecord:
    test_id: int
    status: str
    time_ms: int
    mem_mb: float
    points: float
    score: float


@dataclass
class SubmissionLog:
    filename: str
    filepath: str
    label: str
    sort_key: Tuple[int, float, str]
    tests: Dict[int, TestRecord]
    total_score: float
    avg_score: float
    min_score: float
    max_score: float
    ok_count: int
    test_count: int
    filename_hint_score: Optional[float]


def _natural_sort_key(filename: str) -> Tuple[int, float, str]:
    m = VERSION_RE.search(filename)
    if m:
        return (0, float(m.group(1)), filename.lower())
    nums = re.findall(r"\d+", filename)
    first_num = float(nums[0]) if nums else 0.0
    return (1, first_num, filename.lower())


def _extract_label(filename: str) -> str:
    stem = Path(filename).stem
    m = VERSION_RE.search(stem)
    if m:
        ver_raw = m.group(1)
        if "." not in ver_raw:
            return f"v{int(ver_raw):02d}"
        return f"v{ver_raw}"
    return stem


def parse_cf_log(path: Path) -> Optional[SubmissionLog]:
    tests: Dict[int, TestRecord] = {}
    with path.open("r", encoding="utf-8-sig", errors="replace") as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line:
                continue
            m = LINE_RE.match(line)
            if not m:
                continue
            tid = int(m.group("test_id"))
            status = m.group("status").upper()
            time_ms = int(m.group("time"))
            mem_val = float(m.group("mem"))
            unit = m.group("mem_unit").upper()
            if unit == "KB":
                mem_mb = mem_val / 1024.0
            elif unit == "GB":
                mem_mb = mem_val * 1024.0
            else:
                mem_mb = mem_val

            rest = m.group("rest") or ""
            pm = POINTS_RE.search(rest)
            sm = SCORE_RE.search(rest)
            points = float(pm.group(1)) if pm else 0.0
            if sm:
                score = float(sm.group(1))
            elif pm:
                score = points
            else:
                score = 0.0

            tests[tid] = TestRecord(
                test_id=tid,
                status=status,
                time_ms=time_ms,
                mem_mb=mem_mb,
                points=points,
                score=score,
            )

    if not tests:
        return None

    scores = [tests[k].score for k in sorted(tests)]
    total_score = sum(scores)
    ok_count = sum(1 for t in tests.values() if t.status == "OK")
    hint_m = FILENAME_SCORE_RE.search(path.name)
    hint_score = float(hint_m.group(1)) if hint_m else None

    return SubmissionLog(
        filename=path.name,
        filepath=str(path),
        label=_extract_label(path.name),
        sort_key=_natural_sort_key(path.name),
        tests=tests,
        total_score=total_score,
        avg_score=total_score / len(scores),
        min_score=min(scores),
        max_score=max(scores),
        ok_count=ok_count,
        test_count=len(scores),
        filename_hint_score=hint_score,
    )


def load_all_logs(logs_dir: Path) -> List[SubmissionLog]:
    if not logs_dir.exists():
        return []
    candidates = sorted(
        [p for p in logs_dir.iterdir() if p.is_file() and p.suffix.lower() in {".txt", ".log"}],
        key=lambda p: _natural_sort_key(p.name),
    )
    subs: List[SubmissionLog] = []
    label_counts: Dict[str, int] = {}
    for p in candidates:
        parsed = parse_cf_log(p)
        if parsed is None:
            continue
        base_label = parsed.label
        label_counts[base_label] = label_counts.get(base_label, 0) + 1
        if label_counts[base_label] > 1:
            parsed.label = f"{base_label}#{label_counts[base_label]}"
        subs.append(parsed)
    subs.sort(key=lambda s: s.sort_key)
    return subs


def optimal_1d_kmeans(values_with_weights: Sequence[Tuple[float, int]], k: int) -> List[Tuple[int, int]]:
    """
    Exact 1D weighted k-means (Fisher-Jenks DP) over sorted distinct values.
    Guarantees identical values remain in the same cluster and minimizes exact SSE.
    Returns list of inclusive index ranges [(start, end), ...].
    """
    n = len(values_with_weights)
    if n == 0:
        return []
    k = max(1, min(k, n))
    if k == 1:
        return [(0, n - 1)]
    if k == n:
        return [(i, i) for i in range(n)]

    # Prefix sums for O(1) interval SSE computation.
    pw = [0.0] * (n + 1)
    px = [0.0] * (n + 1)
    px2 = [0.0] * (n + 1)
    for i, (val, w) in enumerate(values_with_weights):
        pw[i + 1] = pw[i] + w
        px[i + 1] = px[i] + w * val
        px2[i + 1] = px2[i] + w * val * val

    def interval_cost(l: int, r: int) -> float:
        w_sum = pw[r + 1] - pw[l]
        if w_sum <= 0:
            return 0.0
        s1 = px[r + 1] - px[l]
        s2 = px2[r + 1] - px2[l]
        return max(0.0, s2 - (s1 * s1) / w_sum)

    inf = float("inf")
    dp = [[inf] * n for _ in range(k)]
    parent = [[-1] * n for _ in range(k)]

    for j in range(n):
        dp[0][j] = interval_cost(0, j)

    for c in range(1, k):
        for j in range(c, n):
            best_val = inf
            best_p = -1
            for p in range(c - 1, j):
                cand = dp[c - 1][p] + interval_cost(p + 1, j)
                if cand < best_val:
                    best_val = cand
                    best_p = p
            dp[c][j] = best_val
            parent[c][j] = best_p

    ranges: List[Tuple[int, int]] = []
    cur = n - 1
    for c in range(k - 1, 0, -1):
        p = parent[c][cur]
        ranges.append((p + 1, cur))
        cur = p
    ranges.append((0, cur))
    ranges.reverse()
    return ranges


def estimate_n_from_mem(mem_mb: float, max_mem_mb: float, max_n: int) -> Tuple[int, str]:
    """
    Quadratic memory scaling heuristic: mem ~ c * N^2 (N x N matrices S, R, aux).
    CF reports integer MB (typically floor/rounded), so 0MB indicates < 1MB.
    """
    if max_mem_mb <= 0:
        return (0, "unknown")
    if mem_mb <= 0:
        upper = int(round(max_n * math.sqrt(min(1.0, 1.0 / max_mem_mb))))
        return (upper // 2, f"<={upper}")
    est = int(round(max_n * math.sqrt(min(1.0, mem_mb / max_mem_mb))))
    return (est, f"~{est}")


def cluster_tests_by_memory(
    subs: Sequence[SubmissionLog],
    target_sub: SubmissionLog,
    requested_k: int = 4,
    max_n: int = 500,
) -> dict:
    """
    Clusters tests by memory usage to estimate N tiers.
    Uses target_sub if it has memory variance; otherwise falls back to the latest
    submission with non-zero memory spread.
    """
    ref_sub = target_sub
    mems = [t.mem_mb for t in ref_sub.tests.values()]
    fallback_note = ""

    if len(set(mems)) <= 1:
        orig_mem = mems[0] if mems else 0.0
        # Look for the latest submission that actually separates tests by memory.
        for cand in reversed(subs):
            cmems = [t.mem_mb for t in cand.tests.values()]
            if len(set(cmems)) > 1:
                ref_sub = cand
                mems = cmems
                fallback_note = (
                    f"{target_sub.label} reported constant memory ({orig_mem:g}MB); "
                    f"using {ref_sub.label} as reference for N-size clustering."
                )
                break

    distinct_vals = sorted(set(t.mem_mb for t in ref_sub.tests.values()))
    max_mem = max(distinct_vals) if distinct_vals else 0.0

    if len(distinct_vals) <= 1:
        tids = sorted(ref_sub.tests.keys())
        return {
            "reference_submission": ref_sub.label,
            "reference_file": ref_sub.filename,
            "note": (
                f"All tests reported identical memory ({max_mem:g}MB); "
                "cannot separate N from memory in available logs."
            ),
            "max_mem_mb": max_mem,
            "max_n_assumed": max_n,
            "clusters": [
                {
                    "cluster_id": 1,
                    "tier_name": "All (Uniform Mem)",
                    "mem_min_mb": max_mem,
                    "mem_max_mb": max_mem,
                    "est_n_range": "unknown",
                    "test_ids": tids,
                    "count": len(tids),
                }
            ],
            "test_to_cluster": {tid: 1 for tid in tids},
            "test_est_n": {tid: "unknown" for tid in tids},
        }

    counts_by_val = {
        v: sum(1 for t in ref_sub.tests.values() if t.mem_mb == v) for v in distinct_vals
    }
    weighted = [(v, counts_by_val[v]) for v in distinct_vals]
    k = max(1, min(requested_k, len(distinct_vals)))
    ranges = optimal_1d_kmeans(weighted, k)

    tier_names_map = {
        1: ["All"],
        2: ["Small", "Large"],
        3: ["Small", "Medium", "Large"],
        4: ["Small", "Medium", "Large", "XLarge"],
        5: ["Tiny", "Small", "Medium", "Large", "XLarge"],
    }
    tier_names = tier_names_map.get(k, [f"Tier {i + 1}" for i in range(k)])

    clusters = []
    test_to_cluster: Dict[int, int] = {}
    test_est_n: Dict[int, str] = {}

    for idx, (lo_i, hi_i) in enumerate(ranges, start=1):
        mem_lo = distinct_vals[lo_i]
        mem_hi = distinct_vals[hi_i]
        tids = sorted(
            tid for tid, rec in ref_sub.tests.items() if mem_lo <= rec.mem_mb <= mem_hi
        )
        for tid in tids:
            test_to_cluster[tid] = idx
            _, n_str = estimate_n_from_mem(ref_sub.tests[tid].mem_mb, max_mem, max_n)
            test_est_n[tid] = n_str

        if mem_lo == 0 and mem_hi == 0:
            _, est_range = estimate_n_from_mem(0.0, max_mem, max_n)
        else:
            lo_val = int(round(max_n * math.sqrt(mem_lo / max_mem))) if mem_lo > 0 else 0
            hi_val = int(round(max_n * math.sqrt(mem_hi / max_mem)))
            if mem_lo == 0:
                est_range = f"<= {hi_val}"
            elif lo_val == hi_val:
                est_range = f"~{hi_val}"
            else:
                est_range = f"~{lo_val}-{hi_val}"

        clusters.append(
            {
                "cluster_id": idx,
                "tier_name": tier_names[idx - 1],
                "mem_min_mb": mem_lo,
                "mem_max_mb": mem_hi,
                "est_n_range": est_range,
                "test_ids": tids,
                "count": len(tids),
            }
        )

    return {
        "reference_submission": ref_sub.label,
        "reference_file": ref_sub.filename,
        "note": fallback_note,
        "max_mem_mb": max_mem,
        "max_n_assumed": max_n,
        "clusters": clusters,
        "test_to_cluster": test_to_cluster,
        "test_est_n": test_est_n,
    }


def analyze_timing(sub: SubmissionLog, time_budget_ms: int, early_threshold_ms: int) -> dict:
    tids = sorted(sub.tests.keys())
    times = [sub.tests[tid].time_ms for tid in tids]
    headrooms = [time_budget_ms - t for t in times]

    med_time = statistics.median(times)
    mean_time = statistics.mean(times)
    abs_devs = [abs(t - med_time) for t in times]
    mad = statistics.median(abs_devs)
    robust_sigma = 1.4826 * mad

    # Fallback spread using IQR if MAD == 0
    sorted_t = sorted(times)
    q1 = sorted_t[len(sorted_t) // 4]
    q3 = sorted_t[(3 * len(sorted_t)) // 4]
    iqr = q3 - q1
    stat_cutoff = (
        med_time - 2.5 * robust_sigma
        if robust_sigma > 1e-9
        else q1 - 1.5 * iqr
    )

    early_hard = []
    early_stat = []
    over_budget = []
    per_test = {}

    for tid in tids:
        rec = sub.tests[tid]
        hr = time_budget_ms - rec.time_ms
        util_pct = (rec.time_ms / time_budget_ms * 100.0) if time_budget_ms > 0 else 0.0
        is_hard_early = rec.time_ms < early_threshold_ms
        is_stat_early = (not is_hard_early) and (rec.time_ms < stat_cutoff) and (hr >= 600)
        is_over = rec.time_ms > time_budget_ms

        flags = []
        if is_hard_early:
            flags.append(f"EARLY_STOP(<{early_threshold_ms}ms)")
            early_hard.append(
                {
                    "test_id": tid,
                    "time_ms": rec.time_ms,
                    "headroom_ms": hr,
                    "mem_mb": rec.mem_mb,
                    "score": rec.score,
                }
            )
        elif is_stat_early:
            flags.append("LOW_TIME_OUTLIER")
            early_stat.append(
                {
                    "test_id": tid,
                    "time_ms": rec.time_ms,
                    "headroom_ms": hr,
                    "mem_mb": rec.mem_mb,
                    "score": rec.score,
                }
            )
        if is_over:
            flags.append(f"OVER_BUDGET(>{time_budget_ms}ms)")
            over_budget.append(
                {
                    "test_id": tid,
                    "time_ms": rec.time_ms,
                    "headroom_ms": hr,
                    "mem_mb": rec.mem_mb,
                    "score": rec.score,
                }
            )

        per_test[tid] = {
            "time_ms": rec.time_ms,
            "headroom_ms": hr,
            "utilization_pct": round(util_pct, 2),
            "flags": flags,
        }

    total_unused_ms = sum(max(0, h) for h in headrooms)
    return {
        "submission": sub.label,
        "time_budget_ms": time_budget_ms,
        "early_threshold_ms": early_threshold_ms,
        "min_time_ms": min(times),
        "median_time_ms": med_time,
        "mean_time_ms": mean_time,
        "max_time_ms": max(times),
        "min_headroom_ms": min(headrooms),
        "median_headroom_ms": statistics.median(headrooms),
        "mean_headroom_ms": statistics.mean(headrooms),
        "max_headroom_ms": max(headrooms),
        "mean_utilization_pct": (mean_time / time_budget_ms * 100.0) if time_budget_ms > 0 else 0.0,
        "total_unused_budget_s": total_unused_ms / 1000.0,
        "stat_low_cutoff_ms": round(stat_cutoff, 1),
        "early_stop_hard": early_hard,
        "early_stop_stat_outliers": early_stat,
        "over_budget_tests": over_budget,
        "per_test": per_test,
    }


def compare_pair(
    old_sub: SubmissionLog,
    new_sub: SubmissionLog,
    mem_info: dict,
    time_budget_ms: int,
    top_k: int = 5,
) -> dict:
    common_ids = sorted(set(old_sub.tests.keys()) & set(new_sub.tests.keys()))
    rows = []
    for tid in common_ids:
        o = old_sub.tests[tid]
        n = new_sub.tests[tid]
        d_score = n.score - o.score
        d_pct = (d_score / o.score * 100.0) if abs(o.score) > 1e-12 else 0.0
        d_time = n.time_ms - o.time_ms
        d_mem = n.mem_mb - o.mem_mb
        headroom = time_budget_ms - n.time_ms
        cid = mem_info["test_to_cluster"].get(tid, 0)
        est_n = mem_info["test_est_n"].get(tid, "?")
        rows.append(
            {
                "test_id": tid,
                "old_status": o.status,
                "new_status": n.status,
                "old_score": o.score,
                "new_score": n.score,
                "delta_score": d_score,
                "delta_pct": d_pct,
                "old_time_ms": o.time_ms,
                "new_time_ms": n.time_ms,
                "delta_time_ms": d_time,
                "headroom_ms": headroom,
                "old_mem_mb": o.mem_mb,
                "new_mem_mb": n.mem_mb,
                "delta_mem_mb": d_mem,
                "mem_cluster_id": cid,
                "est_n": est_n,
            }
        )

    eps = 1e-9
    gains = [r for r in rows if r["delta_score"] > eps]
    regressions = [r for r in rows if r["delta_score"] < -eps]
    unchanged = [r for r in rows if abs(r["delta_score"]) <= eps]

    top_gains = sorted(gains, key=lambda r: r["delta_score"], reverse=True)[:top_k]
    top_regressions = sorted(regressions, key=lambda r: r["delta_score"])[:top_k]
    bottom_overall = sorted(rows, key=lambda r: r["delta_score"])[:top_k]

    # Group tests by delta_score variation regime (separating regressions, flat, gains)
    delta_groups = _cluster_delta_regimes(rows)

    # Cross-tabulate delta by memory / N-size cluster
    cluster_lookup = {c["cluster_id"]: c for c in mem_info["clusters"]}
    net_delta = sum(r["delta_score"] for r in rows)
    by_mem_cluster = []
    for cid in sorted(cluster_lookup.keys()):
        c_meta = cluster_lookup[cid]
        c_rows = [r for r in rows if r["mem_cluster_id"] == cid]
        if not c_rows:
            continue
        c_delta_sum = sum(r["delta_score"] for r in c_rows)
        share_pct = (c_delta_sum / net_delta * 100.0) if abs(net_delta) > 1e-12 else 0.0
        by_mem_cluster.append(
            {
                "cluster_id": cid,
                "tier_name": c_meta["tier_name"],
                "mem_range_mb": f"{c_meta['mem_min_mb']:g}-{c_meta['mem_max_mb']:g}MB"
                if c_meta["mem_min_mb"] != c_meta["mem_max_mb"]
                else f"{c_meta['mem_min_mb']:g}MB",
                "est_n_range": c_meta["est_n_range"],
                "count": len(c_rows),
                "old_mean_score": statistics.mean(r["old_score"] for r in c_rows),
                "new_mean_score": statistics.mean(r["new_score"] for r in c_rows),
                "mean_delta_score": statistics.mean(r["delta_score"] for r in c_rows),
                "sum_delta_score": c_delta_sum,
                "share_of_net_delta_pct": share_pct,
                "mean_new_time_ms": statistics.mean(r["new_time_ms"] for r in c_rows),
                "mean_headroom_ms": statistics.mean(r["headroom_ms"] for r in c_rows),
                "test_ids": [r["test_id"] for r in c_rows],
            }
        )

    return {
        "old_label": old_sub.label,
        "old_file": old_sub.filename,
        "new_label": new_sub.label,
        "new_file": new_sub.filename,
        "common_tests": len(common_ids),
        "old_total": sum(r["old_score"] for r in rows),
        "new_total": sum(r["new_score"] for r in rows),
        "net_delta": net_delta,
        "mean_delta": statistics.mean(r["delta_score"] for r in rows) if rows else 0.0,
        "median_delta": statistics.median(r["delta_score"] for r in rows) if rows else 0.0,
        "improved_count": len(gains),
        "regressed_count": len(regressions),
        "unchanged_count": len(unchanged),
        "per_test": rows,
        "top_gains": top_gains,
        "top_regressions": top_regressions,
        "bottom_overall": bottom_overall,
        "delta_regime_groups": delta_groups,
        "by_mem_cluster": by_mem_cluster,
    }


def _cluster_delta_regimes(rows: Sequence[dict]) -> List[dict]:
    """
    Groups tests with similar delta_score magnitudes using exact 1D k-means,
    strictly keeping regressions (<0), flat (~0), and positive gains (>0) separate.
    """
    eps = 1e-6
    net_delta = sum(r["delta_score"] for r in rows)
    reg_rows = sorted([r for r in rows if r["delta_score"] < -eps], key=lambda r: r["delta_score"])
    flat_rows = sorted([r for r in rows if abs(r["delta_score"]) <= eps], key=lambda r: r["test_id"])
    gain_rows = sorted([r for r in rows if r["delta_score"] > eps], key=lambda r: r["delta_score"])

    groups: List[dict] = []

    def add_partitioned(subset: List[dict], kind: str, target_k: int, labels_by_k: Dict[int, List[str]]) -> None:
        if not subset:
            return
        # Round slightly only for distinctness check? No, keep exact floats sorted.
        distinct_vals = sorted(set(r["delta_score"] for r in subset))
        k = min(target_k, len(distinct_vals))
        if len(subset) < 4 and k > 1:
            k = 1
        weighted = [
            (v, sum(1 for r in subset if r["delta_score"] == v)) for v in distinct_vals
        ]
        ranges = optimal_1d_kmeans(weighted, k)
        names = labels_by_k.get(k, [f"{kind} {i + 1}" for i in range(k)])
        for idx, (lo_i, hi_i) in enumerate(ranges):
            v_lo = distinct_vals[lo_i]
            v_hi = distinct_vals[hi_i]
            members = sorted(
                [r for r in subset if v_lo <= r["delta_score"] <= v_hi],
                key=lambda r: r["delta_score"],
                reverse=(kind == "Gain"),
            )
            deltas = [r["delta_score"] for r in members]
            d_sum = sum(deltas)
            share = (d_sum / net_delta * 100.0) if abs(net_delta) > 1e-12 else 0.0
            groups.append(
                {
                    "group_name": names[idx],
                    "direction": kind,
                    "count": len(members),
                    "delta_min": min(deltas),
                    "delta_max": max(deltas),
                    "delta_mean": statistics.mean(deltas),
                    "delta_sum": d_sum,
                    "share_of_net_delta_pct": share,
                    "mean_new_mem_mb": statistics.mean(r["new_mem_mb"] for r in members),
                    "mean_delta_time_ms": statistics.mean(r["delta_time_ms"] for r in members),
                    "test_ids": [r["test_id"] for r in members],
                }
            )

    # Order output from strongest gain -> weakest gain -> flat -> regression
    gain_groups_tmp: List[dict] = []
    if gain_rows:
        prev_len = len(groups)
        add_partitioned(
            gain_rows,
            "Gain",
            target_k=3,
            labels_by_k={
                1: ["Positive Gain"],
                2: ["Mild Gain", "Strong Gain"],
                3: ["Marginal / Stagnant Gain", "Moderate Gain", "Breakout / Surge Gain"],
            },
        )
        gain_groups_tmp = list(reversed(groups[prev_len:]))
        groups = groups[:prev_len] + gain_groups_tmp

    if flat_rows:
        groups.append(
            {
                "group_name": "Flat / Unchanged",
                "direction": "Flat",
                "count": len(flat_rows),
                "delta_min": min(r["delta_score"] for r in flat_rows),
                "delta_max": max(r["delta_score"] for r in flat_rows),
                "delta_mean": 0.0,
                "delta_sum": 0.0,
                "share_of_net_delta_pct": 0.0,
                "mean_new_mem_mb": statistics.mean(r["new_mem_mb"] for r in flat_rows),
                "mean_delta_time_ms": statistics.mean(r["delta_time_ms"] for r in flat_rows),
                "test_ids": [r["test_id"] for r in flat_rows],
            }
        )

    if reg_rows:
        add_partitioned(
            reg_rows,
            "Regression",
            target_k=2,
            labels_by_k={
                1: ["Regression"],
                2: ["Severe Regression", "Mild Regression"],
            },
        )

    return groups


def cluster_multi_version_trajectories(subs: Sequence[SubmissionLog]) -> Optional[dict]:
    """
    When >= 3 submissions exist, groups tests by their multi-step score delta
    trajectory across consecutive submissions (sign pattern + cosine similarity).
    """
    if len(subs) < 3:
        return None

    common_ids = sorted(set.intersection(*(set(s.tests.keys()) for s in subs)))
    if not common_ids:
        return None

    steps = [(subs[i].label, subs[i + 1].label) for i in range(len(subs) - 1)]
    eps = 0.05  # ignore tiny noise <= 0.05 pts for sign classification

    sign_buckets: Dict[str, List[int]] = {}
    vectors: Dict[int, List[float]] = {}

    for tid in common_ids:
        vec = [subs[i + 1].tests[tid].score - subs[i].tests[tid].score for i in range(len(subs) - 1)]
        vectors[tid] = vec
        sig_chars = []
        for d in vec:
            if d > eps:
                sig_chars.append("+")
            elif d < -eps:
                sig_chars.append("-")
            else:
                sig_chars.append("=")
        sig = "".join(sig_chars)
        sign_buckets.setdefault(sig, []).append(tid)

    # Sort sign groups by cumulative total delta descending
    sign_groups = []
    for sig, tids in sign_buckets.items():
        avg_vec = [
            statistics.mean(vectors[tid][k] for tid in tids) for k in range(len(steps))
        ]
        cum_mean = sum(avg_vec)
        sign_groups.append(
            {
                "pattern": sig,
                "count": len(tids),
                "test_ids": sorted(tids),
                "mean_step_deltas": [round(x, 4) for x in avg_vec],
                "mean_cumulative_delta": round(cum_mean, 4),
            }
        )
    sign_groups.sort(key=lambda g: g["mean_cumulative_delta"], reverse=True)

    return {
        "steps": [f"{a}->{b}" for a, b in steps],
        "noise_threshold": eps,
        "sign_pattern_groups": sign_groups,
    }


def _select_submission(subs: Sequence[SubmissionLog], query: str) -> SubmissionLog:
    q = query.strip().lower()
    exact = [s for s in subs if s.label.lower() == q or s.filename.lower() == q]
    if exact:
        return exact[-1]
    partial = [s for s in subs if q in s.label.lower() or q in s.filename.lower()]
    if partial:
        return partial[-1]
    available = ", ".join(f"{s.label} ({s.filename})" for s in subs)
    raise ValueError(f"Submission matching '{query}' not found. Available: {available}")


def _fmt_test_list(tids: Sequence[int]) -> str:
    return ", ".join(f"#{tid}" for tid in tids)


def _fmt_mem(mem_mb: float) -> str:
    if abs(mem_mb - round(mem_mb)) < 1e-6:
        return f"{int(round(mem_mb))}MB"
    return f"{mem_mb:.1f}MB"


def print_report(
    subs: Sequence[SubmissionLog],
    target_sub: SubmissionLog,
    mem_info: dict,
    timings: Dict[str, dict],
    pair_cmp: Optional[dict],
    traj_info: Optional[dict],
    out_json_path: Optional[Path],
) -> None:
    sep = "=" * 96
    subsep = "-" * 96

    print(sep)
    print("CODEFORCES LOG TRACKER & DIAGNOSTIC REPORT (CF 2291A)")
    print(f"Loaded {len(subs)} submission(s) | Focus: {target_sub.label} ({target_sub.filename})")
    print(sep)

    # 1. Submission Overview Table
    print("\n[1] SUBMISSION OVERVIEW")
    print(
        f"{'Ver':<8} {'Log File':<28} {'Tests':>6} {'Total Score':>12} {'Δ Prev':>10} "
        f"{'Avg/Test':>9} {'Avg ms':>8} {'Headroom':>9} {'Early':>6}"
    )
    print(subsep)
    prev_total: Optional[float] = None
    for s in subs:
        tinfo = timings[s.label]
        d_str = "—" if prev_total is None else f"{s.total_score - prev_total:+10.4f}"
        early_cnt = len(tinfo["early_stop_hard"])
        ok_str = f"{s.ok_count}/{s.test_count}"
        print(
            f"{s.label:<8} {s.filename:<28} {ok_str:>6} {s.total_score:12.4f} {d_str:>10} "
            f"{s.avg_score:9.4f} {tinfo['mean_time_ms']:8.1f} {tinfo['mean_headroom_ms']:+8.1f}ms {early_cnt:>5}"
        )
        prev_total = s.total_score

    # 2. Memory Clustering (Estimated N Tiers)
    print(f"\n[2] MEMORY CLUSTERING & ESTIMATED N TIERS (ref: {mem_info['reference_submission']}, N_max={mem_info['max_n_assumed']})")
    if mem_info.get("note"):
        print(f"  Note: {mem_info['note']}")
    print(
        f"{'Tier':<16} {'Mem Range':>10} {'Est. N':>11} {'Cnt':>4} "
        f"{'Mean Score':>11} {'Mean ms':>9} {'Tests'}"
    )
    print(subsep)
    for c in mem_info["clusters"]:
        tids = c["test_ids"]
        m_range = (
            f"{_fmt_mem(c['mem_min_mb'])}-{_fmt_mem(c['mem_max_mb'])}"
            if c["mem_min_mb"] != c["mem_max_mb"]
            else _fmt_mem(c["mem_min_mb"])
        )
        mean_sc = statistics.mean(target_sub.tests[t].score for t in tids)
        mean_tm = statistics.mean(target_sub.tests[t].time_ms for t in tids)
        tier_lbl = f"T{c['cluster_id']}: {c['tier_name']}"
        print(
            f"{tier_lbl:<16} {m_range:>10} {c['est_n_range']:>11} {c['count']:>4} "
            f"{mean_sc:11.4f} {mean_tm:8.1f}ms {_fmt_test_list(tids)}"
        )

    # 3. Timing & Headroom Diagnostics (for target_sub, and brief summary for all)
    tinfo = timings[target_sub.label]
    budget = tinfo["time_budget_ms"]
    eth = tinfo["early_threshold_ms"]
    print(f"\n[3] TIMING ANOMALIES & HEADROOM vs {budget}ms ({target_sub.label})")
    print(
        f"  Time (ms)    : min={tinfo['min_time_ms']}, median={tinfo['median_time_ms']:.1f}, "
        f"mean={tinfo['mean_time_ms']:.1f}, max={tinfo['max_time_ms']}"
    )
    print(
        f"  Headroom (ms): min={tinfo['min_headroom_ms']:+}, median={tinfo['median_headroom_ms']:+.1f}, "
        f"mean={tinfo['mean_headroom_ms']:+.1f}, max={tinfo['max_headroom_ms']:+} "
        f"(utilization={tinfo['mean_utilization_pct']:.1f}%, total unused={tinfo['total_unused_budget_s']:.2f}s / {target_sub.test_count} tests)"
    )

    if tinfo["early_stop_hard"]:
        print(f"  [!] HARD EARLY-STOP (< {eth}ms): {len(tinfo['early_stop_hard'])} test(s)")
        for item in tinfo["early_stop_hard"]:
            est_n = mem_info["test_est_n"].get(item["test_id"], "?")
            print(
                f"      - #{item['test_id']:<2d}: {item['time_ms']}ms "
                f"(unused {item['headroom_ms']:+}ms) | {_fmt_mem(item['mem_mb'])} (N {est_n}) | score={item['score']:.4f}"
            )
    else:
        print(f"  [OK] No hard early-stop tests (< {eth}ms).")

    if tinfo["early_stop_stat_outliers"]:
        print(
            f"  [!] LOW-TIME OUTLIERS (< {tinfo['stat_low_cutoff_ms']}ms & headroom >= 600ms): "
            f"{len(tinfo['early_stop_stat_outliers'])} test(s)"
        )
        for item in tinfo["early_stop_stat_outliers"]:
            est_n = mem_info["test_est_n"].get(item["test_id"], "?")
            print(
                f"      - #{item['test_id']:<2d}: {item['time_ms']}ms "
                f"(unused {item['headroom_ms']:+}ms) | {_fmt_mem(item['mem_mb'])} (N {est_n}) | score={item['score']:.4f}"
            )

    if tinfo["over_budget_tests"]:
        print(f"  [!] OVER {budget}ms CUTOFF: {len(tinfo['over_budget_tests'])} test(s)")
        for item in tinfo["over_budget_tests"]:
            print(
                f"      - #{item['test_id']:<2d}: {item['time_ms']}ms "
                f"(over by {-item['headroom_ms']}ms) | score={item['score']:.4f}"
            )

    # Single-submission per-test table if only 1 log exists
    if pair_cmp is None:
        print(f"\n[4] PER-TEST DETAILS ({target_sub.label})")
        print(
            f"{'Test':>4} {'Stat':<4} {'Mem':>5} {'Est N':>7} {'Score':>11} "
            f"{'Time':>7} {'Headroom':>9} {'Flags'}"
        )
        print(subsep)
        for tid in sorted(target_sub.tests.keys()):
            rec = target_sub.tests[tid]
            pt = tinfo["per_test"][tid]
            est_n = mem_info["test_est_n"].get(tid, "?")
            flags = ", ".join(pt["flags"])
            print(
                f"#{tid:<3d} {rec.status:<4} {_fmt_mem(rec.mem_mb):>5} {est_n:>7} "
                f"{rec.score:11.4f} {rec.time_ms:5d}ms {pt['headroom_ms']:+7d}ms {flags}"
            )
        if out_json_path:
            print(f"\nSaved structured analysis to: {out_json_path}")
        return

    # 4. Pairwise Delta Table (v_new - v_old)
    old_lbl = pair_cmp["old_label"]
    new_lbl = pair_cmp["new_label"]
    print(f"\n[4] PER-TEST DELTA TABLE ({new_lbl} - {old_lbl})")
    print(
        f"  Net Δ = {pair_cmp['net_delta']:+.4f} ({pair_cmp['old_total']:.4f} -> {pair_cmp['new_total']:.4f}) | "
        f"Mean Δ = {pair_cmp['mean_delta']:+.4f} | Median Δ = {pair_cmp['median_delta']:+.4f} | "
        f"Win/Loss/Tie = {pair_cmp['improved_count']}/{pair_cmp['regressed_count']}/{pair_cmp['unchanged_count']}"
    )
    print(
        f"{'Test':>4} {'Tier':<8} {'Mem':>4} {'EstN':>6} "
        f"{old_lbl:>9} {new_lbl:>9} {'Δ Score':>9} {'Δ%':>7} "
        f"{'Old ms':>8} {'New ms':>8} {'Δ ms':>8} {'Headroom':>9} {'Flag'}"
    )
    print(subsep)
    cluster_names = {c["cluster_id"]: c["tier_name"] for c in mem_info["clusters"]}
    for r in pair_cmp["per_test"]:
        tid = r["test_id"]
        pt = timings[new_lbl]["per_test"][tid]
        flags_short = []
        if r["new_status"] != "OK":
            flags_short.append(r["new_status"])
        if any("EARLY_STOP" in f for f in pt["flags"]):
            flags_short.append("EARLY")
        elif any("LOW_TIME" in f for f in pt["flags"]):
            flags_short.append("LOW_T")
        if any("OVER_BUDGET" in f for f in pt["flags"]):
            flags_short.append("OVER")
        flag = ",".join(flags_short)
        t_lbl = f"T{r['mem_cluster_id']}:{cluster_names.get(r['mem_cluster_id'], '?')[:4]}"
        print(
            f"#{tid:<3d} {t_lbl:<8} {_fmt_mem(r['new_mem_mb']):>4} {r['est_n']:>6} "
            f"{r['old_score']:9.4f} {r['new_score']:9.4f} {r['delta_score']:+9.4f} {r['delta_pct']:+6.2f}% "
            f"{r['old_time_ms']:6d}ms {r['new_time_ms']:6d}ms {r['delta_time_ms']:+6d}ms {r['headroom_ms']:+7d}ms {flag}"
        )

    # 5. Top 5 Strongest Gains & Top 5 Regressions
    print(f"\n[5] TOP GAINS & REGRESSIONS ({new_lbl} - {old_lbl})")
    print("  >>> Top 5 Strongest Gains:")
    if pair_cmp["top_gains"]:
        for idx, r in enumerate(pair_cmp["top_gains"], start=1):
            print(
                f"      {idx}. #{r['test_id']:<2d}: {r['delta_score']:+.4f} ({r['delta_pct']:+.2f}%) | "
                f"{r['old_score']:.4f} -> {r['new_score']:.4f} | "
                f"{_fmt_mem(r['new_mem_mb'])} (N {r['est_n']}) | time {r['old_time_ms']}->{r['new_time_ms']}ms"
            )
    else:
        print("      (No tests improved.)")

    print("  >>> Top 5 Regressions (Δ < 0):")
    if pair_cmp["top_regressions"]:
        for idx, r in enumerate(pair_cmp["top_regressions"], start=1):
            print(
                f"      {idx}. #{r['test_id']:<2d}: {r['delta_score']:+.4f} ({r['delta_pct']:+.2f}%) | "
                f"{r['old_score']:.4f} -> {r['new_score']:.4f} | "
                f"{_fmt_mem(r['new_mem_mb'])} (N {r['est_n']}) | time {r['old_time_ms']}->{r['new_time_ms']}ms"
            )
    else:
        print("      [OK] 0 regressions (no test decreased in score!).")
        print("      Bottom 5 (smallest gains / stagnant tests):")
        for idx, r in enumerate(pair_cmp["bottom_overall"], start=1):
            print(
                f"      {idx}. #{r['test_id']:<2d}: {r['delta_score']:+.4f} ({r['delta_pct']:+.2f}%) | "
                f"{r['old_score']:.4f} -> {r['new_score']:.4f} | "
                f"{_fmt_mem(r['new_mem_mb'])} (N {r['est_n']}) | time {r['old_time_ms']}->{r['new_time_ms']}ms"
            )

    # 6. Grouping Tests with Similar Variation Trends
    print(f"\n[6] TREND GROUPING — TESTS WITH SIMILAR VARIATION ({new_lbl} - {old_lbl})")
    print("  A) By Δ-Score Variation Regime (1D optimal clustering):")
    print(
        f"  {'Regime Group':<26} {'Cnt':>3} {'Δ Range':>18} {'Mean Δ':>9} "
        f"{'Sum Δ':>9} {'Share':>7} {'AvgMem':>7} {'Tests'}"
    )
    print("  " + "-" * 94)
    for g in pair_cmp["delta_regime_groups"]:
        rng = f"[{g['delta_min']:+.3f}, {g['delta_max']:+.3f}]"
        print(
            f"  {g['group_name']:<26} {g['count']:>3} {rng:>18} {g['delta_mean']:+9.4f} "
            f"{g['delta_sum']:+9.4f} {g['share_of_net_delta_pct']:6.1f}% {g['mean_new_mem_mb']:5.1f}MB "
            f"{_fmt_test_list(g['test_ids'])}"
        )

    print("\n  B) By Memory / Estimated-N Tier (scaling behavior):")
    print(
        f"  {'N-Tier':<16} {'Mem':>7} {'Est N':>9} {'Cnt':>3} "
        f"{'Mean Δ':>9} {'Sum Δ':>9} {'Share':>7} {'Avg ms':>8} {'Headroom':>9}"
    )
    print("  " + "-" * 94)
    for row in pair_cmp["by_mem_cluster"]:
        tlbl = f"T{row['cluster_id']}: {row['tier_name']}"
        print(
            f"  {tlbl:<16} {row['mem_range_mb']:>7} {row['est_n_range']:>9} {row['count']:>3} "
            f"{row['mean_delta_score']:+9.4f} {row['sum_delta_score']:+9.4f} "
            f"{row['share_of_net_delta_pct']:6.1f}% {row['mean_new_time_ms']:7.1f}ms {row['mean_headroom_ms']:+8.1f}ms"
        )

    if traj_info is not None:
        print(f"\n  C) Multi-Version Co-Movement Trajectory ({' | '.join(traj_info['steps'])}):")
        print(f"     (Sign threshold: |Δ| > {traj_info['noise_threshold']} pts -> '+' gain, '-' loss, '=' flat)")
        for sg in traj_info["sign_pattern_groups"]:
            vec_str = ", ".join(f"{x:+.3f}" for x in sg["mean_step_deltas"])
            print(
                f"     Pattern [{sg['pattern']}] ({sg['count']:>2d} tests, cum mean {sg['mean_cumulative_delta']:+.3f}, "
                f"steps [{vec_str}]): {_fmt_test_list(sg['test_ids'])}"
            )
    else:
        print("\n  C) Multi-Version Trajectory Clustering: activates automatically when >= 3 submissions are logged.")

    if out_json_path:
        print(f"\nSaved structured analysis to: {out_json_path}")
    print(sep)


def main() -> int:
    repo_root = Path(__file__).resolve().parents[2]
    default_logs_dir = repo_root / "reports" / "cf_logs"

    parser = argparse.ArgumentParser(
        description="Analyze Codeforces submission logs in reports/cf_logs/."
    )
    parser.add_argument(
        "--logs-dir",
        type=Path,
        default=default_logs_dir,
        help="Directory containing Codeforces log .txt files (default: reports/cf_logs).",
    )
    parser.add_argument(
        "--out-json",
        type=Path,
        default=None,
        help="Path to write JSON summary (default: <logs-dir>/cf_analysis.json).",
    )
    parser.add_argument(
        "--no-json",
        action="store_true",
        help="Do not write cf_analysis.json.",
    )
    parser.add_argument(
        "--time-budget",
        type=int,
        default=4650,
        help="Internal solver time budget cutoff in ms (default: 4650).",
    )
    parser.add_argument(
        "--early-threshold",
        type=int,
        default=3000,
        help="Hard threshold (ms) below which a test is flagged as early-stop (default: 3000).",
    )
    parser.add_argument(
        "--max-n",
        type=int,
        default=500,
        help="Maximum problem N used for quadratic memory-to-N estimation (default: 500).",
    )
    parser.add_argument(
        "--mem-clusters",
        type=int,
        default=4,
        help="Target number of memory/N clusters (default: 4).",
    )
    parser.add_argument(
        "--old",
        type=str,
        default=None,
        help="Base submission label or filename substring for delta comparison (default: second-latest).",
    )
    parser.add_argument(
        "--new",
        type=str,
        default=None,
        help="Target submission label or filename substring for delta comparison (default: latest).",
    )
    parser.add_argument(
        "--top-k",
        type=int,
        default=5,
        help="Number of top gains and regressions to display (default: 5).",
    )
    args = parser.parse_args()

    subs = load_all_logs(args.logs_dir)
    if not subs:
        print(f"No valid Codeforces log files found in: {args.logs_dir}", file=sys.stderr)
        return 1

    try:
        target_sub = _select_submission(subs, args.new) if args.new else subs[-1]
        old_sub: Optional[SubmissionLog] = None
        if len(subs) >= 2:
            if args.old:
                old_sub = _select_submission(subs, args.old)
            else:
                # Pick the submission right before target_sub (or subs[-2] if target is first)
                idx = subs.index(target_sub)
                old_sub = subs[idx - 1] if idx > 0 else subs[0]
                if old_sub is target_sub and len(subs) >= 2:
                    old_sub = subs[-2]
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    mem_info = cluster_tests_by_memory(
        subs=subs,
        target_sub=target_sub,
        requested_k=args.mem_clusters,
        max_n=args.max_n,
    )

    timings = {
        s.label: analyze_timing(
            s,
            time_budget_ms=args.time_budget,
            early_threshold_ms=args.early_threshold,
        )
        for s in subs
    }

    pair_cmp: Optional[dict] = None
    if old_sub is not None and old_sub is not target_sub:
        pair_cmp = compare_pair(
            old_sub=old_sub,
            new_sub=target_sub,
            mem_info=mem_info,
            time_budget_ms=args.time_budget,
            top_k=args.top_k,
        )

    traj_info = cluster_multi_version_trajectories(subs)

    out_json_path: Optional[Path] = None
    if not args.no_json:
        out_json_path = args.out_json if args.out_json else (args.logs_dir / "cf_analysis.json")
        payload = {
            "generated_at": datetime.now().isoformat(timespec="seconds"),
            "logs_dir": str(args.logs_dir),
            "config": {
                "time_budget_ms": args.time_budget,
                "early_threshold_ms": args.early_threshold,
                "max_n": args.max_n,
                "mem_clusters": args.mem_clusters,
                "top_k": args.top_k,
            },
            "submissions": [
                {
                    "label": s.label,
                    "filename": s.filename,
                    "test_count": s.test_count,
                    "ok_count": s.ok_count,
                    "total_score": round(s.total_score, 6),
                    "avg_score": round(s.avg_score, 6),
                    "min_score": round(s.min_score, 6),
                    "max_score": round(s.max_score, 6),
                    "filename_hint_score": s.filename_hint_score,
                    "tests": {
                        str(tid): asdict(rec) for tid, rec in sorted(s.tests.items())
                    },
                }
                for s in subs
            ],
            "memory_clustering": mem_info,
            "timing_analysis": timings,
            "pairwise_comparison": pair_cmp,
            "multi_version_trajectories": traj_info,
        }
        out_json_path.parent.mkdir(parents=True, exist_ok=True)
        with out_json_path.open("w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, ensure_ascii=False)

    print_report(
        subs=subs,
        target_sub=target_sub,
        mem_info=mem_info,
        timings=timings,
        pair_cmp=pair_cmp,
        traj_info=traj_info,
        out_json_path=out_json_path,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
