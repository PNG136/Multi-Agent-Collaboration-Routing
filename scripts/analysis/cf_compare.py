#!/usr/bin/env python3
"""
Codeforces Submission Delta Matrix & Hidden Test Family Clustering (CF 2291A).

Strictly read-only with respect to src/, tests/, and historical log files.
Reads all CF submission logs in reports/cf_logs/ (supports `vXX_cf.txt`,
`sub_vXX_*.txt`, `.log`, and misnamed log files such as `sub_v03_*.cpp` whose
content matches CF test lines) and generates `reports/cf_logs/delta_matrix.md`:
  1. Per-test Score, Time (ms), Memory (MB) across all submissions (25 tests).
  2. Consecutive deltas (v_{k-1} -> v_k), cumulative delta, and gap vs Best-of-All (VBS).
  3. 2D memory triangulation (Mem_v02 vs Mem_v03) separating N from |A_valid| pruning.
  4. Joint clustering by score-delta trajectory, score level, and 2D memory regime to
     infer hidden test generator families.
"""

from __future__ import annotations

import argparse
import datetime
import math
import re
import statistics
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
if hasattr(sys.stderr, "reconfigure"):
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")

ROOT_DIR = Path(__file__).resolve().parent.parent.parent
DEFAULT_LOGS_DIR = ROOT_DIR / "reports" / "cf_logs"
DEFAULT_OUT_MD = DEFAULT_LOGS_DIR / "delta_matrix.md"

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
    label: str
    filename: str
    filepath: Path
    sort_key: Tuple[int, float, str]
    tests: Dict[int, TestRecord]

    @property
    def total_score(self) -> float:
        return sum(t.score for t in self.tests.values())

    @property
    def avg_score(self) -> float:
        return self.total_score / len(self.tests) if self.tests else 0.0

    @property
    def min_score(self) -> float:
        return min(t.score for t in self.tests.values()) if self.tests else 0.0

    @property
    def max_score(self) -> float:
        return max(t.score for t in self.tests.values()) if self.tests else 0.0

    @property
    def ok_count(self) -> int:
        return sum(1 for t in self.tests.values() if t.status == "OK")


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

    return SubmissionLog(
        label=_extract_label(path.name),
        filename=path.name,
        filepath=path,
        sort_key=_natural_sort_key(path.name),
        tests=tests,
    )


SKIP_SUFFIXES = {".md", ".json", ".pdf", ".png", ".svg", ".csv", ".py", ".pyc", ".exe"}


def load_all_logs(logs_dir: Path) -> List[SubmissionLog]:
    if not logs_dir.is_dir():
        return []
    candidates = sorted(
        [
            p
            for p in logs_dir.iterdir()
            if p.is_file() and p.suffix.lower() not in SKIP_SUFFIXES and not p.name.startswith(".")
        ],
        key=lambda p: _natural_sort_key(p.name),
    )
    subs: List[SubmissionLog] = []
    label_counts: Dict[str, int] = {}
    for p in candidates:
        parsed = parse_cf_log(p)
        if parsed is None:
            continue
        base = parsed.label
        label_counts[base] = label_counts.get(base, 0) + 1
        if label_counts[base] > 1:
            parsed.label = f"{base}#{label_counts[base]}"
        subs.append(parsed)
    subs.sort(key=lambda s: s.sort_key)
    return subs


def optimal_1d_kmeans(values_with_weights: Sequence[Tuple[float, int]], k: int) -> List[Tuple[int, int]]:
    """Exact 1D Fisher-Jenks DP minimizing within-cluster SSE over sorted distinct values."""
    n = len(values_with_weights)
    if n == 0:
        return []
    k = max(1, min(k, n))
    if k == 1:
        return [(0, n - 1)]
    if k == n:
        return [(i, i) for i in range(n)]

    pw = [0.0] * (n + 1)
    px = [0.0] * (n + 1)
    px2 = [0.0] * (n + 1)
    for i, (val, w) in enumerate(values_with_weights):
        pw[i + 1] = pw[i] + w
        px[i + 1] = px[i] + w * val
        px2[i + 1] = px2[i] + w * val * val

    def cost(l: int, r: int) -> float:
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
        dp[0][j] = cost(0, j)

    for c in range(1, k):
        for j in range(c, n):
            best_v = inf
            best_p = -1
            for p in range(c - 1, j):
                cand = dp[c - 1][p] + cost(p + 1, j)
                if cand < best_v:
                    best_v = cand
                    best_p = p
            dp[c][j] = best_v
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


def fmt_mem(mb: float) -> str:
    if abs(mb - round(mb)) < 1e-6:
        return f"{int(round(mb))}MB"
    return f"{mb:.1f}MB"


def fmt_tids(tids: Sequence[int]) -> str:
    return ", ".join(f"#{t}" for t in sorted(tids))


def select_memory_reference(subs: Sequence[SubmissionLog]) -> Optional[SubmissionLog]:
    """Pick the latest submission whose reported memory actually separates tests."""
    for sub in reversed(subs):
        distinct = set(t.mem_mb for t in sub.tests.values())
        if len(distinct) > 1:
            return sub
    return subs[-1] if subs else None


def build_memory_tiers(ref_sub: SubmissionLog, max_n: int = 500, target_k: int = 4) -> dict:
    distinct = sorted(set(t.mem_mb for t in ref_sub.tests.values()))
    max_mem = max(distinct) if distinct else 0.0
    if len(distinct) <= 1:
        tids = sorted(ref_sub.tests.keys())
        return {
            "ref_label": ref_sub.label,
            "max_mem": max_mem,
            "tiers": [
                {
                    "id": 1,
                    "name": "Uniform",
                    "mem_min": max_mem,
                    "mem_max": max_mem,
                    "mem_str": fmt_mem(max_mem),
                    "est_n": "unknown",
                    "tids": tids,
                }
            ],
            "tid_to_tier": {t: "Uniform" for t in tids},
            "tid_to_est_n": {t: "unknown" for t in tids},
        }

    counts = {v: sum(1 for t in ref_sub.tests.values() if t.mem_mb == v) for v in distinct}
    weighted = [(v, counts[v]) for v in distinct]
    k = max(1, min(target_k, len(distinct)))
    ranges = optimal_1d_kmeans(weighted, k)

    names_map = {
        1: ["All"],
        2: ["Low-Mem", "High-Mem"],
        3: ["Low-Mem", "Mid-Mem", "High-Mem"],
        4: ["M1 (0-1MB)", "M2 (2-3MB)", "M3 (4-5MB)", "M4 (6-7MB)"],
    }

    tiers = []
    tid_to_tier: Dict[int, str] = {}
    tid_to_est_n: Dict[int, str] = {}

    for idx, (lo_i, hi_i) in enumerate(ranges, start=1):
        lo_m = distinct[lo_i]
        hi_m = distinct[hi_i]
        tids = sorted(tid for tid, rec in ref_sub.tests.items() if lo_m <= rec.mem_mb <= hi_m)
        mem_str = fmt_mem(lo_m) if lo_m == hi_m else f"{fmt_mem(lo_m)}-{fmt_mem(hi_m)}"
        if k == 4 and max_mem <= 8.0:
            tier_name = f"M{idx} ({mem_str})"
        else:
            base_names = names_map.get(k, [f"M{i}" for i in range(1, k + 1)])
            tier_name = f"M{idx} ({mem_str})" if k != 1 else base_names[0]

        # Note: in v02, peak extra memory scales with |A_valid| (compatible arcs) + N^2 matrices,
        # so mem_mb reflects both N and DAG/interval pruning tightness.
        lo_n = int(round(max_n * math.sqrt(lo_m / max_mem))) if lo_m > 0 else 0
        hi_n = int(round(max_n * math.sqrt(hi_m / max_mem))) if hi_m > 0 else int(
            round(max_n * math.sqrt(min(1.0, 1.0 / max_mem)))
        )
        if lo_m == 0:
            est_n_range = f"<= {hi_n} (or pruned)"
        elif lo_n == hi_n:
            est_n_range = f"~{hi_n}"
        else:
            est_n_range = f"~{lo_n}-{hi_n}"

        for tid in tids:
            tid_to_tier[tid] = tier_name
            m_val = ref_sub.tests[tid].mem_mb
            if m_val <= 0:
                ub = int(round(max_n * math.sqrt(min(1.0, 1.0 / max_mem))))
                tid_to_est_n[tid] = f"<={ub}"
            else:
                tid_to_est_n[tid] = f"~{int(round(max_n * math.sqrt(min(1.0, m_val / max_mem))))}"

        tiers.append(
            {
                "id": idx,
                "name": tier_name,
                "mem_min": lo_m,
                "mem_max": hi_m,
                "mem_str": mem_str,
                "est_n": est_n_range,
                "tids": tids,
            }
        )

    return {
        "ref_label": ref_sub.label,
        "max_mem": max_mem,
        "tiers": tiers,
        "tid_to_tier": tid_to_tier,
        "tid_to_est_n": tid_to_est_n,
    }


def classify_delta_tiers(deltas: Dict[int, float]) -> Tuple[List[dict], Dict[int, str]]:
    """Partition per-test deltas into Regression / Flat / Mild / Moderate / Surge Gain."""
    eps = 1e-6
    tids_all = sorted(deltas.keys())
    reg = [t for t in tids_all if deltas[t] < -eps]
    flat = [t for t in tids_all if abs(deltas[t]) <= eps]
    pos = [t for t in tids_all if deltas[t] > eps]

    groups: List[dict] = []
    tid_to_group: Dict[int, str] = {}

    if pos:
        distinct = sorted(set(deltas[t] for t in pos))
        k = min(3, len(distinct))
        if len(pos) < 4:
            k = 1
        weighted = [(v, sum(1 for t in pos if deltas[t] == v)) for v in distinct]
        ranges = optimal_1d_kmeans(weighted, k)
        labels_by_k = {
            1: ["Positive Gain"],
            2: ["Mild Gain", "Strong Gain"],
            3: ["Low / Saturated Gain", "Moderate Gain", "Breakout / Surge Gain"],
        }
        names = labels_by_k[k]
        pos_groups = []
        for idx, (lo_i, hi_i) in enumerate(ranges):
            v_lo, v_hi = distinct[lo_i], distinct[hi_i]
            members = sorted([t for t in pos if v_lo <= deltas[t] <= v_hi], key=lambda t: deltas[t], reverse=True)
            pos_groups.append(
                {
                    "name": names[idx],
                    "direction": "Gain",
                    "tids": members,
                    "d_min": min(deltas[t] for t in members),
                    "d_max": max(deltas[t] for t in members),
                    "d_mean": statistics.mean(deltas[t] for t in members),
                    "d_sum": sum(deltas[t] for t in members),
                }
            )
            for t in members:
                tid_to_group[t] = names[idx]
        pos_groups.reverse()
        groups.extend(pos_groups)

    if flat:
        groups.append(
            {
                "name": "Flat / Unchanged",
                "direction": "Flat",
                "tids": flat,
                "d_min": 0.0,
                "d_max": 0.0,
                "d_mean": 0.0,
                "d_sum": 0.0,
            }
        )
        for t in flat:
            tid_to_group[t] = "Flat / Unchanged"

    if reg:
        distinct = sorted(set(deltas[t] for t in reg))
        k = min(2, len(distinct)) if len(reg) >= 4 else 1
        weighted = [(v, sum(1 for t in reg if deltas[t] == v)) for v in distinct]
        ranges = optimal_1d_kmeans(weighted, k)
        names = {1: ["Regression"], 2: ["Severe Regression", "Mild Regression"]}[k]
        for idx, (lo_i, hi_i) in enumerate(ranges):
            v_lo, v_hi = distinct[lo_i], distinct[hi_i]
            members = sorted([t for t in reg if v_lo <= deltas[t] <= v_hi], key=lambda t: deltas[t])
            groups.append(
                {
                    "name": names[idx],
                    "direction": "Regression",
                    "tids": members,
                    "d_min": min(deltas[t] for t in members),
                    "d_max": max(deltas[t] for t in members),
                    "d_mean": statistics.mean(deltas[t] for t in members),
                    "d_sum": sum(deltas[t] for t in members),
                }
            )
            for t in members:
                tid_to_group[t] = names[idx]

    return groups, tid_to_group


def triangulate_memory_2d(
    subs: Sequence[SubmissionLog], all_tids: Sequence[int], max_n: int = 500
) -> Optional[dict]:
    """
    2D memory triangulation using v02 (O(|A_valid|)-heavy) vs v03+ (O(N^2)+O(|A_valid|)).
    Empirical calibration on Windows PeakPagefile (CF baseline offset ~4.8MB):
      PF_v02(N, p) ≈ 0.8 + 4.0*X + 6.8*Y   -> CF_v02 ≈ max(0, 4.0*X + 6.8*Y - 4.0)
      PF_v03(N, p) ≈ 0.8 + 7.2*X + 2.6*Y   -> CF_v03 ≈ max(0, 7.2*X + 2.6*Y - 4.0)
    where X = (N/500)^2 and Y = p * X with p = |A_valid| / (N*(N-1)).
    """
    by_label = {s.label: s for s in subs}
    s2 = by_label.get("v02")
    s3 = by_label.get("v03")
    if s2 is None or s3 is None:
        # Fallback: look for the first two submissions that both have non-zero memory and differ
        nz = [s for s in subs if len({t.mem_mb for t in s.tests.values()}) > 1]
        if len(nz) >= 2:
            s2, s3 = nz[0], nz[-1]
        else:
            return None

    regime_order = [
        "Compact (0M/0M)",
        "Med/Large-Loose (v03<=v02)",
        "XLarge-Loose (6-7M)",
        "Large-Pruned (v03>v02)",
    ]
    buckets: Dict[str, List[int]] = {r: [] for r in regime_order}
    tid_regime: Dict[int, str] = {}
    tid_est_n: Dict[int, str] = {}
    tid_est_p: Dict[int, str] = {}
    tid_num_n: Dict[int, int] = {}
    tid_num_p: Dict[int, float] = {}

    for tid in all_tids:
        m2 = s2.tests[tid].mem_mb if tid in s2.tests else 0.0
        m3 = s3.tests[tid].mem_mb if tid in s3.tests else 0.0
        if m2 <= 0.0 and m3 <= 0.0:
            reg = "Compact (0M/0M)"
            est_n = "<=310 (or <=360 pr.)"
            est_p = "—"
            num_n = 240
            num_p = 0.65
        else:
            # Solve 4.0*X + 6.8*Y = m2 + 4.0 ; 7.2*X + 2.6*Y = m3 + 4.0
            det = 7.2 * 6.8 - 4.0 * 2.6  # 38.56
            x_raw = (6.8 * (m3 + 4.0) - 2.6 * (m2 + 4.0)) / det
            y_raw = (7.2 * (m2 + 4.0) - 4.0 * (m3 + 4.0)) / det
            x = max(0.08, min(1.0, x_raw))
            p = max(0.08, min(1.0, y_raw / max(x, 1e-6)))
            num_n = int(round(max_n * math.sqrt(x)))
            num_p = p
            est_n = f"~{num_n}"
            est_p = f"~{int(round(p * 100))}%"
            if m3 > m2 + 1e-6:
                reg = "Large-Pruned (v03>v02)"
            elif m2 >= 6.0:
                reg = "XLarge-Loose (6-7M)"
            else:
                reg = "Med/Large-Loose (v03<=v02)"
        buckets[reg].append(tid)
        tid_regime[tid] = reg
        tid_est_n[tid] = est_n
        tid_est_p[tid] = est_p
        tid_num_n[tid] = num_n
        tid_num_p[tid] = num_p

    regimes = []
    for reg in regime_order:
        if buckets[reg]:
            regimes.append({"name": reg, "tids": sorted(buckets[reg])})

    return {
        "ref_a": s2.label,
        "ref_b": s3.label,
        "regimes": regimes,
        "tid_regime": tid_regime,
        "tid_est_n": tid_est_n,
        "tid_est_p": tid_est_p,
        "tid_num_n": tid_num_n,
        "tid_num_p": tid_num_p,
    }


def classify_hidden_families(
    tids: Sequence[int],
    latest: SubmissionLog,
    ref_mem_sub: SubmissionLog,
    last_deltas: Optional[Dict[int, float]],
    all_step_deltas: List[Tuple[str, Dict[int, float]]],
    mem_2d: Optional[dict] = None,
) -> List[dict]:
    """
    Cluster tests jointly by (Score Regime, 2D Memory Signature, Multi-Step Trajectory)
    to infer coherent hidden generator families.
    """
    scores = {t: latest.tests[t].score for t in tids}
    mems = {t: ref_mem_sub.tests[t].mem_mb for t in tids}
    deltas = last_deltas if last_deltas is not None else {t: 0.0 for t in tids}
    cum_deltas = {
        t: sum(dmap.get(t, 0.0) for _, dmap in all_step_deltas) for t in tids
    }

    # Find 2 largest natural gaps in sorted scores
    sorted_tids = sorted(tids, key=lambda t: scores[t])
    n = len(sorted_tids)
    s_band_of: Dict[int, str] = {}
    if n >= 9:
        min_seg = max(6, n // 4) if n >= 18 else max(3, n // 4)
        best_cuts = None
        best_gap_sum = -1.0
        for c1 in range(min_seg, n - 2 * min_seg + 1):
            g1 = scores[sorted_tids[c1]] - scores[sorted_tids[c1 - 1]]
            for c2 in range(c1 + min_seg, n - min_seg + 1):
                g2 = scores[sorted_tids[c2]] - scores[sorted_tids[c2 - 1]]
                if g1 + g2 > best_gap_sum:
                    best_gap_sum = g1 + g2
                    best_cuts = (c1, c2)
        c1, c2 = best_cuts
        for idx, t in enumerate(sorted_tids):
            if idx < c1:
                s_band_of[t] = "Low-Score"
            elif idx < c2:
                s_band_of[t] = "Mid-Score"
            else:
                s_band_of[t] = "High-Score"
    else:
        for t in sorted_tids:
            s_band_of[t] = "Mid-Score"

    buckets: Dict[str, List[int]] = {}
    meta_desc: Dict[str, Tuple[str, str]] = {
        "F1_HighScore_Compact": (
            "Family A — Gain-Dominated Compact (High Score, 0M/0M)",
            "Điểm rất cao (~39–47), bộ nhớ 0M/0M (N <= 310), ngân sách B rộng nên cả v01/v02/v03 đều gần trần; v03 nhích nhẹ hoặc thua nhẹ (-0.06..+0.10) do Deep SA nguội hơn (T_scale=0.65) và rút ngắn thời gian Deep SA xuống 3.80s.",
        ),
        "F2_HighScore_Large": (
            "Family B — Gain-Dominated Med/Large Loose (High Score, 2–6M)",
            "Điểm cao (~39–46), bộ nhớ v02 2–6M & v03 <= v02 (N ~ 345–500, ít tỉa): trên cỡ vừa (#1, #2, #19) v03 thua nhẹ (-0.12..-0.35) do T_scale=0.65 ít thăm dò toàn cục hơn v02, trong khi ở N rất lớn (#14, #15) v03 lại thắng (+0.18..+0.25) nhờ thông lượng SR_packed + Hungarian.",
        ),
        "F3_MidScore_Surge": (
            "Family C — Balanced / Mixed Routing Surge (Mid Score, Mixed Mem)",
            "Điểm trung bình (~31–36.4), bộ nhớ trải rộng 0–7M: bứt phá mạnh ở v01→v02 (+0.75..+1.99). Khi lên v03, tách đôi rõ rệt: thắng lớn ở XLarge-Loose N~500 (#6, #10, #23 với #23 +0.84!), còn ở Compact/Med-Loose (#3, #16, #17) bị hụt nhẹ (-0.07..-0.14).",
        ),
        "F4_LowScore_Pruned": (
            "Family D — Large-N Heavily-Pruned DAG / Tight-Interval (Low Score, v03 > v02)",
            "Điểm thấp (~26.9–29.3). Tam giác hóa bộ nhớ 2D (v02=1–2M nhưng v03 nhảy vọt lên 2–4M!) chứng minh nhóm này có N ~ 425–500 với |A_valid| bị tỉa tới 55–80% bởi DAG dày / khoảng [l, r] chặt (nhóm #5, #12, #18, #22, #25) cộng thêm các bản cỡ nhỏ hơn (#9, #20). Trên nhánh này v03 bị chia rẽ (-0.15..+0.10).",
        ),
        "F5_LowScore_LargeRisk": (
            "Family E — Large-N High-Risk / Tight-Cost Monster (Low Score, 7M→6M)",
            "Điểm thấp nhất (~25.2), bộ nhớ đỉnh 7M→6M (N ~ 500, tỉa nhẹ, |A_valid| ~ 100%): không bị khóa cung bởi DAG nhưng Risk E nặng và/hoặc ngân sách rất chặt kéo điểm nền xuống sâu; v03 thắng nhẹ v02 (+0.035).",
        ),
    }

    for t in tids:
        sb = s_band_of[t]
        reg = mem_2d["tid_regime"][t] if mem_2d else None
        m = mems[t]
        if sb == "High-Score":
            if reg is not None:
                key = "F1_HighScore_Compact" if reg == "Compact (0M/0M)" else "F2_HighScore_Large"
            else:
                key = "F2_HighScore_Large" if m >= 2.0 else "F1_HighScore_Compact"
        elif sb == "Mid-Score":
            key = "F3_MidScore_Surge"
        else:  # Low-Score
            if reg is not None:
                key = "F5_LowScore_LargeRisk" if reg == "XLarge-Loose (6-7M)" else "F4_LowScore_Pruned"
            else:
                key = "F5_LowScore_LargeRisk" if m >= 5.0 else "F4_LowScore_Pruned"
        buckets.setdefault(key, []).append(t)

    def traj_sig(tid: int) -> str:
        if not all_step_deltas:
            return "—"
        chars = []
        for _, dmap in all_step_deltas:
            dv = dmap.get(tid, 0.0)
            if dv > 0.05:
                chars.append("+")
            elif dv < -0.05:
                chars.append("-")
            else:
                chars.append("=")
        return "".join(chars)

    clusters = []
    for key in [
        "F1_HighScore_Compact",
        "F2_HighScore_Large",
        "F3_MidScore_Surge",
        "F4_LowScore_Pruned",
        "F5_LowScore_LargeRisk",
    ]:
        members = sorted(buckets.get(key, []))
        if not members:
            continue
        title, interp = meta_desc[key]
        m_scores = [scores[t] for t in members]
        m_mems = [mems[t] for t in members]
        m_deltas = [deltas[t] for t in members]
        m_cum = [cum_deltas[t] for t in members]
        sigs = sorted(set(traj_sig(t) for t in members))
        clusters.append(
            {
                "key": key,
                "title": title,
                "interpretation": interp,
                "count": len(members),
                "tids": members,
                "score_min": min(m_scores),
                "score_max": max(m_scores),
                "score_mean": statistics.mean(m_scores),
                "mem_min": min(m_mems),
                "mem_max": max(m_mems),
                "delta_min": min(m_deltas),
                "delta_max": max(m_deltas),
                "delta_mean": statistics.mean(m_deltas),
                "delta_sum": sum(m_deltas),
                "cum_mean": statistics.mean(m_cum),
                "traj_sigs": sigs,
            }
        )
    return clusters


def generate_markdown(
    subs: Sequence[SubmissionLog],
    time_budget_ms: int = 4650,
    early_threshold_ms: int = 3000,
    max_n: int = 500,
) -> str:
    all_tids = sorted(set().union(*(s.tests.keys() for s in subs)))
    latest = subs[-1]
    ref_mem_sub = select_memory_reference(subs)
    assert ref_mem_sub is not None
    mem_tiers = build_memory_tiers(ref_mem_sub, max_n=max_n, target_k=4)
    mem_2d = triangulate_memory_2d(subs, all_tids, max_n=max_n)

    # Best-of-All / Virtual Best Score per test
    vbs_score: Dict[int, float] = {}
    vbs_winners: Dict[int, List[str]] = {}
    win_counts: Dict[str, int] = {s.label: 0 for s in subs}
    for tid in all_tids:
        best_val = max(s.tests[tid].score for s in subs if tid in s.tests)
        vbs_score[tid] = best_val
        winners = [s.label for s in subs if tid in s.tests and abs(s.tests[tid].score - best_val) <= 1e-9]
        vbs_winners[tid] = winners
        for w in winners:
            win_counts[w] += 1
    vbs_total = sum(vbs_score.values())

    # Consecutive steps
    step_deltas: List[Tuple[str, Dict[int, float]]] = []
    for i in range(1, len(subs)):
        prev_s, cur_s = subs[i - 1], subs[i]
        step_name = f"{prev_s.label}→{cur_s.label}"
        dmap: Dict[int, float] = {}
        for tid in all_tids:
            if tid in prev_s.tests and tid in cur_s.tests:
                dmap[tid] = cur_s.tests[tid].score - prev_s.tests[tid].score
        step_deltas.append((step_name, dmap))

    latest_step_name = step_deltas[-1][0] if step_deltas else None
    latest_deltas = step_deltas[-1][1] if step_deltas else None

    lines: List[str] = []
    now_str = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    lines.append("# Codeforces Submission Delta Matrix & Hidden Test Family Analysis (CF 2291A)")
    lines.append("")
    lines.append(
        f"> Auto-generated by `scripts/analysis/cf_compare.py` at `{now_str}`  \n"
        f"> Submissions analyzed: **{len(subs)}** ({', '.join(f'`{s.label}`' for s in subs)}) | "
        f"Tests: **{len(all_tids)}** | Virtual Best Score (Best-of-All): **{vbs_total:.4f}**"
    )
    lines.append("")

    # 1. Version Overview
    lines.append("## 1. Version Summary & Virtual Best Score (VBS)")
    lines.append("")
    lines.append(
        "| Version | Log File | OK | Total Score | Δ vs Prev | Gap to VBS | VBS Wins | Avg Score | Min | Max | Avg Time | Max Time | Mem Range |"
    )
    lines.append(
        "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |"
    )
    prev_tot: Optional[float] = None
    for s in subs:
        tot = s.total_score
        d_prev = "—" if prev_tot is None else f"{tot - prev_tot:+.4f}"
        gap_vbs = tot - vbs_total
        times = [t.time_ms for t in s.tests.values()]
        mems = [t.mem_mb for t in s.tests.values()]
        mem_rng = fmt_mem(min(mems)) if min(mems) == max(mems) else f"{fmt_mem(min(mems))}–{fmt_mem(max(mems))}"
        lines.append(
            f"| **{s.label}** | `{s.filename}` | {s.ok_count}/{len(s.tests)} | **{tot:.4f}** | {d_prev} | "
            f"{gap_vbs:+.4f} | {win_counts[s.label]}/{len(all_tids)} | {s.avg_score:.4f} | "
            f"{s.min_score:.4f} | {s.max_score:.4f} | {statistics.mean(times):.0f}ms | {max(times)}ms | {mem_rng} |"
        )
        prev_tot = tot
    lines.append(
        f"| **VBS (Best-of-All)** | *Oracle over {len(subs)} versions* | {len(all_tids)}/{len(all_tids)} | "
        f"**{vbs_total:.4f}** | — | 0.0000 | {len(all_tids)}/{len(all_tids)} | "
        f"{vbs_total / len(all_tids):.4f} | {min(vbs_score.values()):.4f} | {max(vbs_score.values()):.4f} | — | — | — |"
    )
    lines.append("")

    # 2. Per-Test Score & Delta Matrix
    lines.append("## 2. Per-Test Score Matrix, Consecutive Deltas & Gap vs VBS (25 Tests)")
    lines.append("")
    score_hdr = ["Test"]
    score_align = ["---:"]
    for s in subs:
        score_hdr.append(f"{s.label} Score")
        score_align.append("---:")
    for step_name, _ in step_deltas:
        score_hdr.append(f"Δ({step_name})")
        score_align.append("---:")
    if len(subs) >= 3:
        score_hdr.append(f"Δ({subs[0].label}→{latest.label})")
        score_align.append("---:")
    score_hdr.extend(["Best (VBS)", "Best Ver", f"{latest.label} − VBS"])
    score_align.extend(["---:", ":---:", "---:"])

    lines.append("| " + " | ".join(score_hdr) + " |")
    lines.append("| " + " | ".join(score_align) + " |")

    for tid in all_tids:
        row = [f"#{tid}"]
        for s in subs:
            if tid in s.tests:
                row.append(f"{s.tests[tid].score:.4f}")
            else:
                row.append("—")
        for _, dmap in step_deltas:
            if tid in dmap:
                dv = dmap[tid]
                row.append(f"{dv:+.4f}")
            else:
                row.append("—")
        if len(subs) >= 3:
            if tid in subs[0].tests and tid in latest.tests:
                row.append(f"{latest.tests[tid].score - subs[0].tests[tid].score:+.4f}")
            else:
                row.append("—")
        best_v = vbs_score[tid]
        win_str = "/".join(vbs_winners[tid])
        gap_lat = (latest.tests[tid].score - best_v) if tid in latest.tests else 0.0
        row.extend([f"**{best_v:.4f}**", win_str, f"{gap_lat:+.4f}"])
        lines.append("| " + " | ".join(row) + " |")

    # Summary rows
    tot_row = ["**TOTAL**"]
    avg_row = ["**MEAN**"]
    for s in subs:
        tot_row.append(f"**{s.total_score:.4f}**")
        avg_row.append(f"{s.avg_score:.4f}")
    for _, dmap in step_deltas:
        dsum = sum(dmap.values())
        davg = statistics.mean(dmap.values()) if dmap else 0.0
        tot_row.append(f"**{dsum:+.4f}**")
        avg_row.append(f"{davg:+.4f}")
    if len(subs) >= 3:
        cum_tot = latest.total_score - subs[0].total_score
        tot_row.append(f"**{cum_tot:+.4f}**")
        avg_row.append(f"{cum_tot / len(all_tids):+.4f}")
    tot_gap = latest.total_score - vbs_total
    tot_row.extend([f"**{vbs_total:.4f}**", "—", f"**{tot_gap:+.4f}**"])
    avg_row.extend([f"{vbs_total / len(all_tids):.4f}", "—", f"{tot_gap / len(all_tids):+.4f}"])
    lines.append("| " + " | ".join(tot_row) + " |")
    lines.append("| " + " | ".join(avg_row) + " |")
    lines.append("")

    # 3. Per-Test Time & Memory Matrix
    lines.append("## 3. Per-Test Execution Time (ms) & Memory (MB) Matrix")
    lines.append("")
    res_hdr = ["Test"]
    res_align = ["---:"]
    for s in subs:
        res_hdr.extend([f"{s.label} Time", f"{s.label} Mem"])
        res_align.extend(["---:", "---:"])
    if len(subs) >= 2:
        res_hdr.append(f"ΔTime ({subs[-2].label}→{latest.label})")
        res_align.append("---:")
    if mem_2d is not None:
        res_hdr.extend(["2D Mem Regime", "Est. N (2D)", "Est. |A_valid|%", "Timing Flags"])
        res_align.extend([":---", "---:", "---:", ":---"])
    else:
        res_hdr.extend(["Mem Tier", "Est. N (Mem)", "Timing Flags"])
        res_align.extend([":---", "---:", ":---"])
    lines.append("| " + " | ".join(res_hdr) + " |")
    lines.append("| " + " | ".join(res_align) + " |")

    # Robust timing stats for latest submission
    lat_times = [latest.tests[t].time_ms for t in all_tids if t in latest.tests]
    med_t = statistics.median(lat_times)
    mad_t = statistics.median([abs(x - med_t) for x in lat_times])
    sigma_t = 1.4826 * mad_t
    low_cut = med_t - 2.5 * sigma_t if sigma_t > 1e-9 else med_t - 600

    early_list = []
    for tid in all_tids:
        row = [f"#{tid}"]
        for s in subs:
            if tid in s.tests:
                rec = s.tests[tid]
                row.extend([f"{rec.time_ms}ms", fmt_mem(rec.mem_mb)])
            else:
                row.extend(["—", "—"])
        if len(subs) >= 2:
            if tid in subs[-2].tests and tid in latest.tests:
                dt = latest.tests[tid].time_ms - subs[-2].tests[tid].time_ms
                row.append(f"{dt:+d}ms")
            else:
                row.append("—")
        flags = []
        if tid in latest.tests:
            lt = latest.tests[tid].time_ms
            if lt < early_threshold_ms:
                flags.append(f"EARLY_STOP(<{early_threshold_ms}ms)")
                early_list.append((tid, lt, latest.tests[tid].mem_mb, latest.tests[tid].score))
            elif lt < low_cut and (time_budget_ms - lt) >= 600:
                flags.append("LOW_TIME_OUTLIER")
            if lt > time_budget_ms:
                flags.append(f"OVER_BUDGET(>{time_budget_ms}ms)")
        if mem_2d is not None:
            row.extend(
                [
                    mem_2d["tid_regime"].get(tid, "—"),
                    mem_2d["tid_est_n"].get(tid, "—"),
                    mem_2d["tid_est_p"].get(tid, "—"),
                    ", ".join(flags) if flags else "OK",
                ]
            )
        else:
            row.extend(
                [
                    mem_tiers["tid_to_tier"].get(tid, "—"),
                    mem_tiers["tid_to_est_n"].get(tid, "—"),
                    ", ".join(flags) if flags else "OK",
                ]
            )
        lines.append("| " + " | ".join(row) + " |")

    # Resource summary row
    rmean = ["**MEAN**"]
    rmax = ["**MAX**"]
    for s in subs:
        ts = [t.time_ms for t in s.tests.values()]
        ms = [t.mem_mb for t in s.tests.values()]
        rmean.extend([f"{statistics.mean(ts):.0f}ms", f"{statistics.mean(ms):.2f}MB"])
        rmax.extend([f"{max(ts)}ms", fmt_mem(max(ms))])
    if len(subs) >= 2:
        dts = [
            latest.tests[t].time_ms - subs[-2].tests[t].time_ms
            for t in all_tids
            if t in subs[-2].tests and t in latest.tests
        ]
        rmean.append(f"{statistics.mean(dts):+.0f}ms")
        rmax.append(f"{max(dts):+d}ms")
    if mem_2d is not None:
        rmean.extend(["—", "—", "—", f"Budget ref: {time_budget_ms}ms"])
        rmax.extend(["—", "—", "—", f"Early(<{early_threshold_ms}ms): {len(early_list)}"])
    else:
        rmean.extend(["—", "—", f"Budget ref: {time_budget_ms}ms"])
        rmax.extend(["—", "—", f"Early(<{early_threshold_ms}ms): {len(early_list)}"])
    lines.append("| " + " | ".join(rmean) + " |")
    lines.append("| " + " | ".join(rmax) + " |")
    lines.append("")

    # 4. Pairwise Transition Diagnostics (all consecutive transitions)
    if step_deltas:
        lines.append("## 4. Consecutive Transition Highlights")
        lines.append("")
        for s_idx, (step_name, dmap) in enumerate(step_deltas):
            prev_s, cur_s = subs[s_idx], subs[s_idx + 1]
            eps = 1e-9
            n_imp = sum(1 for v in dmap.values() if v > eps)
            n_reg = sum(1 for v in dmap.values() if v < -eps)
            n_tie = len(dmap) - n_imp - n_reg
            net_d = sum(dmap.values())

            lines.append(f"### 4.{s_idx + 1}. Transition `{step_name}`")
            lines.append("")
            lines.append(
                f"- **Net Δ:** `{net_d:+.4f}` pts (`{net_d / len(dmap):+.4f}`/test) | "
                f"**Improved:** `{n_imp}` | **Regressed:** `{n_reg}` | **Tied:** `{n_tie}`"
            )
            if s_idx == len(step_deltas) - 1 and early_list:
                e_desc = ", ".join(f"#{tid} ({t}ms, {fmt_mem(m)})" for tid, t, m, _ in early_list)
                lines.append(f"- **Timing anomaly (`<{early_threshold_ms}ms`):** {e_desc}.")
            lines.append("")

            sorted_desc = sorted(dmap.items(), key=lambda kv: kv[1], reverse=True)
            top5 = sorted_desc[:5]
            bot5 = list(reversed(sorted_desc[-5:]))

            lines.append(
                "| Rank | Top Gain Test | Prev → New | Δ Score | Mem (v2/v3) | | Bottom / Regression | Prev → New | Δ Score | Mem (v2/v3) |"
            )
            lines.append("| ---: | :---: | :---: | ---: | :---: | :---: | :---: | :---: | ---: | :---: |")
            for idx in range(min(5, len(top5))):
                gt, gd = top5[idx]
                bt, bd = bot5[idx]
                g_mem = (
                    f"{fmt_mem(subs[1].tests[gt].mem_mb)}/{fmt_mem(latest.tests[gt].mem_mb)}"
                    if len(subs) >= 3
                    else fmt_mem(ref_mem_sub.tests[gt].mem_mb)
                )
                b_mem = (
                    f"{fmt_mem(subs[1].tests[bt].mem_mb)}/{fmt_mem(latest.tests[bt].mem_mb)}"
                    if len(subs) >= 3
                    else fmt_mem(ref_mem_sub.tests[bt].mem_mb)
                )
                lines.append(
                    f"| {idx + 1} | **#{gt}** | {prev_s.tests[gt].score:.4f} → {cur_s.tests[gt].score:.4f} | "
                    f"**{gd:+.4f}** | {g_mem} | | "
                    f"**#{bt}** | {prev_s.tests[bt].score:.4f} → {cur_s.tests[bt].score:.4f} | "
                    f"{bd:+.4f} | {b_mem} |"
                )
            lines.append("")

    # 5. Clustering: Memory Bands, Delta Trends & Suggested Hidden Generator Families
    lines.append("## 5. Test Clustering & Hidden Generator Family Hypotheses")
    lines.append("")

    # 5.1 By 2D Memory Triangulation (if available) or 1D Memory Band
    if mem_2d is not None:
        lines.append(
            f"### 5.1 2D Memory Triangulation (`{mem_2d['ref_a']}` vs `{mem_2d['ref_b']}` — Decoupling $N$ from $|\\mathcal{{A}}_{{\\text{{valid}}}}|$)"
        )
        lines.append("")
        lines.append(
            "> **Empirical 2D memory model (measured Windows PeakPagefile, CF offset $\\approx 4.8\\text{MB}$):**  \n"
            "> - `v01`: $\\text{PF} \\approx 0.8 + 4.0 X$ (peaks at `4.78MB` $\\Rightarrow$ CF `0MB`).  \n"
            "> - `v02`: $\\text{PF} \\approx 0.8 + 4.0 X + 6.8 Y$ (`valid_out` + `in_scored` `16B/arc` $\\Rightarrow$ pure $|\\mathcal{A}_{\\text{valid}}|$ sensor).  \n"
            "> - `v03`: $\\text{PF} \\approx 0.8 + 7.2 X + 2.6 Y$ (fixed `SR_packed` `1MB` + Hungarian `C` `2MB` = `+3.2MB·X` independent of pruning, minus smaller `valid_in` `4B/arc`).  \n"
            "> - **Key diagnostic:** Whenever **`Mem(v03) > Mem(v02)`** (tests `#5, #12, #18, #22, #25`: `1→3M`, `1→2M`, `2→4M`, `2→3M`, `1→3M`), the instance MUST have **large $N \\approx 425\\text{–}500$ with heavy DAG/interval pruning** ($|\\mathcal{A}_{\\text{valid}}|$ cut by `55–80%`). Conversely, **`Mem(v02) = 6–7M, Mem(v03) = 6M`** (`#6, #10, #13, #15, #23`) uniquely proves **$N \\approx 480\\text{–}500$ loose** ($|\\mathcal{A}_{\\text{valid}}| \\approx 85\\text{–}100\\%$), where `v03` beat `v02` **5/5 (`+1.35` pts)**."
        )
        lines.append("")
        hdr_2d = ["2D Memory Regime", "Count", "Avg Latest Score"]
        aln_2d = [":---", "---:", "---:"]
        for sname, _ in step_deltas:
            hdr_2d.extend([f"Avg Δ({sname})", f"Sum Δ({sname})"])
            aln_2d.extend(["---:", "---:"])
        hdr_2d.append("Test IDs")
        aln_2d.append(":---")
        lines.append("| " + " | ".join(hdr_2d) + " |")
        lines.append("| " + " | ".join(aln_2d) + " |")
        for reg in mem_2d["regimes"]:
            tids = reg["tids"]
            row = [f"**{reg['name']}**", str(len(tids)), f"{statistics.mean(latest.tests[t].score for t in tids):.4f}"]
            for _, dmap in step_deltas:
                ds = [dmap[t] for t in tids if t in dmap]
                row.extend([f"{statistics.mean(ds):+.4f}", f"{sum(ds):+.4f}"])
            row.append(fmt_tids(tids))
            lines.append("| " + " | ".join(row) + " |")
        lines.append("")
    else:
        lines.append(f"### 5.1 Clustering by Memory Band (Reference: `{mem_tiers['ref_label']}`)")
        lines.append("")
        if latest_deltas is not None:
            net_d = sum(latest_deltas.values())
            lines.append(
                "| Memory Tier | Count | Est. N | Avg Latest Score | Avg Δ | Sum Δ | Share of Net Δ | Avg Latest Time | Test IDs |"
            )
            lines.append("| :--- | ---: | :--- | ---: | ---: | ---: | ---: | ---: | :--- |")
            for tier in mem_tiers["tiers"]:
                tids = tier["tids"]
                avg_sc = statistics.mean(latest.tests[t].score for t in tids)
                ds = [latest_deltas[t] for t in tids if t in latest_deltas]
                avg_d = statistics.mean(ds) if ds else 0.0
                sum_d = sum(ds)
                share = (sum_d / net_d * 100.0) if abs(net_d) > 1e-12 else 0.0
                avg_tm = statistics.mean(latest.tests[t].time_ms for t in tids)
                lines.append(
                    f"| **{tier['name']}** | {len(tids)} | {tier['est_n']} | {avg_sc:.4f} | "
                    f"{avg_d:+.4f} | {sum_d:+.4f} | {share:5.1f}% | {avg_tm:.0f}ms | {fmt_tids(tids)} |"
                )
        else:
            lines.append("| Memory Tier | Count | Est. N | Avg Score | Avg Time | Test IDs |")
            lines.append("| :--- | ---: | :--- | ---: | ---: | :--- |")
            for tier in mem_tiers["tiers"]:
                tids = tier["tids"]
                avg_sc = statistics.mean(latest.tests[t].score for t in tids)
                avg_tm = statistics.mean(latest.tests[t].time_ms for t in tids)
                lines.append(
                    f"| **{tier['name']}** | {len(tids)} | {tier['est_n']} | {avg_sc:.4f} | {avg_tm:.0f}ms | {fmt_tids(tids)} |"
                )
        lines.append("")

    # 5.2 By Delta Trend Regime
    if latest_deltas is not None and latest_step_name is not None:
        d_groups, _ = classify_delta_tiers(latest_deltas)
        net_d = sum(latest_deltas.values())
        lines.append(f"### 5.2 Clustering by Score Delta Trend ({latest_step_name})")
        lines.append("")
        lines.append(
            "| Delta Regime | Count | Δ Range | Mean Δ | Sum Δ | Share of Net Δ | Mean Mem | Test IDs |"
        )
        lines.append("| :--- | ---: | :---: | ---: | ---: | ---: | ---: | :--- |")
        for g in d_groups:
            share = (g["d_sum"] / net_d * 100.0) if abs(net_d) > 1e-12 else 0.0
            mean_m = statistics.mean(ref_mem_sub.tests[t].mem_mb for t in g["tids"])
            lines.append(
                f"| **{g['name']}** | {len(g['tids'])} | {g['d_min']:+.4f} .. {g['d_max']:+.4f} | "
                f"{g['d_mean']:+.4f} | {g['d_sum']:+.4f} | {share:5.1f}% | {mean_m:.2f}MB | {fmt_tids(g['tids'])} |"
            )
        lines.append("")

    # Multi-version trajectory grouping if >= 3 versions
    if len(step_deltas) >= 2:
        lines.append("### 5.2b Multi-Step Trajectory Sign Patterns (≥ 3 Versions)")
        lines.append("")
        buckets: Dict[str, List[int]] = {}
        for tid in all_tids:
            chars = []
            for _, dmap in step_deltas:
                dv = dmap.get(tid, 0.0)
                chars.append("+" if dv > 0.05 else ("-" if dv < -0.05 else "="))
            buckets.setdefault("".join(chars), []).append(tid)
        step_hdr = " / ".join(name for name, _ in step_deltas)
        lines.append(f"Steps: `{step_hdr}` (noise threshold ±0.05 pts)")
        lines.append("")
        lines.append("| Pattern | Count | Mean Cumulative Δ | Test IDs |")
        lines.append("| :---: | ---: | ---: | :--- |")
        for pat, tids_p in sorted(buckets.items(), key=lambda kv: len(kv[1]), reverse=True):
            cum = statistics.mean(
                sum(dmap.get(t, 0.0) for _, dmap in step_deltas) for t in tids_p
            )
            lines.append(f"| `{pat}` | {len(tids_p)} | {cum:+.4f} | {fmt_tids(tids_p)} |")
        lines.append("")

    # 5.3 Joint Hidden Family Classification
    fam_clusters = classify_hidden_families(all_tids, latest, ref_mem_sub, latest_deltas, step_deltas, mem_2d=mem_2d)
    lines.append("### 5.3 Joint Clustering (Score Band × 2D Memory Signature × Trajectory) — Suggested Hidden Generator Families")
    lines.append("")
    lines.append(
        "| Suggested Hidden Family | Count | Score Range | Mean Score | Mem Range | Latest Δ Range | Mean Latest Δ | Traj Patterns | Test IDs |"
    )
    lines.append("| :--- | ---: | :---: | ---: | :---: | :---: | ---: | :---: | :--- |")
    for fc in fam_clusters:
        m_rng = (
            fmt_mem(fc["mem_min"])
            if fc["mem_min"] == fc["mem_max"]
            else f"{fmt_mem(fc['mem_min'])}–{fmt_mem(fc['mem_max'])}"
        )
        traj_s = ", ".join(f"`{s}`" for s in fc["traj_sigs"])
        lines.append(
            f"| **{fc['title']}** | {fc['count']} | {fc['score_min']:.2f}–{fc['score_max']:.2f} | "
            f"{fc['score_mean']:.2f} | {m_rng} | {fc['delta_min']:+.3f}..{fc['delta_max']:+.3f} | "
            f"{fc['delta_mean']:+.3f} | {traj_s} | {fmt_tids(fc['tids'])} |"
        )
    lines.append("")
    lines.append("#### Interpretation of Suggested Hidden Families")
    lines.append("")
    for fc in fam_clusters:
        lines.append(f"- **{fc['title']}** ({fmt_tids(fc['tids'])}): {fc['interpretation']}")
    lines.append("")

    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compare all CF submission logs in reports/cf_logs/ and generate reports/cf_logs/delta_matrix.md."
    )
    parser.add_argument("--logs-dir", type=Path, default=DEFAULT_LOGS_DIR, help="Directory with CF logs")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT_MD, help="Output Markdown path")
    parser.add_argument("--time-budget-ms", type=int, default=4650, help="Internal solver time budget (ms)")
    parser.add_argument("--early-threshold-ms", type=int, default=3000, help="Early-stop warning threshold (ms)")
    parser.add_argument("--max-n", type=int, default=500, help="Maximum N for quadratic memory scaling")
    args = parser.parse_args()

    subs = load_all_logs(args.logs_dir)
    if not subs:
        sys.stderr.write(f"[ERROR] No valid CF log files found in {args.logs_dir}\n")
        sys.exit(1)

    md = generate_markdown(
        subs=subs,
        time_budget_ms=args.time_budget_ms,
        early_threshold_ms=args.early_threshold_ms,
        max_n=args.max_n,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(md, encoding="utf-8", newline="\n")
    print(f"[OK] Loaded {len(subs)} submission(s): {', '.join(f'{s.label} ({s.filename})' for s in subs)}")
    print(f"[OK] Generated delta matrix -> {args.out}")


if __name__ == "__main__":
    main()
