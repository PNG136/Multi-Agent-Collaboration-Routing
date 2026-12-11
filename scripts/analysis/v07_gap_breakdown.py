#!/usr/bin/env python3
"""Exact v06 log-gap decomposition (Gap_G, Gap_Cost, Gap_E) on 8 stress tests (incl heavy_tail)
plus v06 bounds report summary from reports/bounds/20261209_2326_v06_bounds.json."""

import json
import re
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "scripts" / "bounds"))
import math_bounds as mb  # noqa: E402

RE_DETAIL = re.compile(
    r"Points=([0-9.]+)\s*\|\s*Q=([0-9.]+)\s*\|\s*G=([0-9.]+)\s*\|\s*Cost=(\d+)/(\d+).*?\|\s*E=([0-9.]+)"
)

b6 = json.loads((ROOT / "reports/bounds/20261209_2326_v06_bounds.json").read_text(encoding="utf-8"))
print("=== 1. v06 OFFICIAL BOUNDS REPORT SUMMARY (25 GENERATED, MODULAR) ===")
ov = b6["overall_generated"]
print(f"  Sum={ov['sum_score']:.4f} / UB_tight={ov['sum_UB_tight']:.4f} ({ov['avg_ratio_pct']:.2f}% avg) | Gap_G={ov['avg_gap_G']:.4f} | Gap_Cost={ov['avg_gap_Cost']:.4f} | Gap_E={ov['avg_gap_E']:.4f}")
for g in b6["group_summary"]:
    if g["group"] == "samples":
        continue
    tg = g["avg_gap_G"] + g["avg_gap_Cost"] + g["avg_gap_E"]
    print(f"  {g['group']:<13}: Avg={g['avg_score']:6.3f} / {g['avg_UB_tight']:6.3f} ({g['avg_ratio_pct']:5.2f}%) | G={g['avg_gap_G']:.4f} ({100*g['avg_gap_G']/tg:4.1f}%) | C={g['avg_gap_Cost']:.4f} ({100*g['avg_gap_Cost']/tg:4.1f}%) | E={g['avg_gap_E']:.4f} ({100*g['avg_gap_E']/tg:4.1f}%)")

print("\n=== 2. v06 STRESS TESTS (heavy_tail & sparse_path) EXACT LOG-GAP DECOMPOSITION ===")
s6 = json.loads((ROOT / "scripts/analysis/stress_v06_bun.json").read_text(encoding="utf-8"))["records"]
by_fam = {"sparse_path": [], "heavy_tail": []}
for rec in s6:
    inst = mb.parse_instance(ROOT / "scripts/analysis/stress_tests" / rec["file"])
    ub = mb.compute_problem_bounds(inst)
    m = RE_DETAIL.search(rec["v06_detail"])
    sol = {
        "points": rec["v06_score"],
        "Q": float(m.group(2)),
        "G": float(m.group(3)),
        "cost": int(m.group(4)),
        "E": float(m.group(6)),
        "U": inst.U,
    }
    gap = mb.compute_log_gap_decomposition(ub, sol)
    tg = gap["total_log_gap"]
    row = {**gap, "file": rec["file"], "score": rec["v06_score"], "ub": ub["UB_tight"], "abs_gap": ub["UB_tight"] - rec["v06_score"]}
    by_fam[rec["family"]].append(row)
    print(
        f"  {rec['file']:<28} | v06={rec['v06_score']:6.3f}/{ub['UB_tight']:6.3f} ({gap['ratio_pct']:5.2f}%) | AbsGap={row['abs_gap']:5.3f} | "
        f"Gap_G={gap['gap_G']:.4f}({100*gap['gap_G']/tg:4.1f}%) | Gap_C={gap['gap_Cost']:.4f}({100*gap['gap_Cost']/tg:4.1f}%) | Gap_E={gap['gap_E']:.4f}({100*gap['gap_E']/tg:4.1f}%)"
    )

for fam in ("sparse_path", "heavy_tail"):
    arr = by_fam[fam]
    gg = statistics.mean(x["gap_G"] for x in arr)
    gc = statistics.mean(x["gap_Cost"] for x in arr)
    ge = statistics.mean(x["gap_E"] for x in arr)
    gt = gg + gc + ge
    print(f"  >> {fam:<12} AVG: Ratio={statistics.mean(x['ratio_pct'] for x in arr):5.2f}% | SumGap={sum(x['abs_gap'] for x in arr):6.3f} | Gap_G={gg:.4f}({100*gg/gt:4.1f}%) | Gap_C={gc:.4f}({100*gc/gt:4.1f}%) | Gap_E={ge:.4f}({100*ge/gt:4.1f}%)")
