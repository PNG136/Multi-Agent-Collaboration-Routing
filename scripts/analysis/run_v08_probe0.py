#!/usr/bin/env python3
"""Run Probe 0 across all 33 tests: preprocess features + Candidate Blindness grid vs BKS DB."""

from __future__ import annotations

import json
import os
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
EXE = ROOT / "scripts" / "analysis" / ("probe_v08_features.exe" if os.name == "nt" else "probe_v08_features")
BKS = json.loads((ROOT / "reports" / "oracle" / "bks_db.json").read_text(encoding="utf-8"))["tests"]
AUD6 = json.loads((ROOT / "reports" / "oracle" / "diff_audit_v06.json").read_text(encoding="utf-8"))
CUR_CACHE = json.loads((ROOT / "reports" / "oracle" / "current_tours_cache.json").read_text(encoding="utf-8"))["v06"]
AUD_BY_FILE = {r["file"]: r for r in AUD6["rows"]}


def main() -> None:
    rows = []
    for name, rec in sorted(BKS.items()):
        inst = ROOT / rec["path"]
        cur = CUR_CACHE[name]
        with tempfile.NamedTemporaryFile("w", suffix=".pi", delete=False) as f1, \
             tempfile.NamedTemporaryFile("w", suffix=".pi", delete=False) as f2:
            f1.write(" ".join(map(str, rec["pi"])) + "\n")
            f2.write(" ".join(map(str, cur["pi"])) + "\n")
            p1, p2 = Path(f1.name), Path(f2.name)
        try:
            with open(inst, "rb") as fin:
                res = subprocess.run(
                    [str(EXE), "--bks-pi", str(p1), "--cur-pi", str(p2), "--gref", f"{cur['eval']['G']:.3f}"],
                    stdin=fin, capture_output=True, text=True, check=True,
                )
            d = json.loads(res.stdout.strip())
            d["file"] = name
            d["family"] = rec["family"]
            a = AUD_BY_FILE[name]
            d["cuts"] = a["structure"]["common_cuts"]["num_common_cuts"]
            d["xover"] = a["xover_gain"]
            d["gap_v06"] = a["gap_points"]
            rows.append(d)
        finally:
            p1.unlink(missing_ok=True)
            p2.unlink(missing_ok=True)

    # 1. Print Preprocess Features vs Cuts/Xover for Regime 1 vs Regime 2 design
    print("=== PREPROCESS FEATURES (33 TESTS) FOR REGIME 1 vs REGIME 2 CLASSIFIER ===")
    print(f"{'Test':<28} {'Fam':<12} {'N':>3} {'avgW/N':>6} {'vDeg':>6} {'rhoB':>6} {'S>80':>6} {'Otail':>6} {'Ptail':>6} {'Cuts':>4} {'Xov':>7}")
    print("-" * 102)
    for r in rows:
        print(
            f"{r['file']:<28} {r['family']:<12} {r['N']:>3d} {r['avg_w_frac']:>6.3f} {r['avg_valid_deg']:>6.1f} "
            f"{r['rho_B']:>6.3f} {r['frac_S_gt80']:>6.3f} {r['o_tail']:>6.1f} {r['p_tail']:>6.1f} "
            f"{r['cuts']:>4d} {r['xover']:>+7.4f}"
        )

    # 2. Print Candidate Blindness (!Out% / !Both%) across configs by family
    cfg_names = list(rows[0]["cfgs"].keys())
    fam_order = ["gain", "risk", "mixed", "tight_budget", "dense_dag", "sparse_path", "heavy_tail"]
    by_fam = defaultdict(list)
    for r in rows:
        by_fam[r["family"]].append(r)

    print("\n=== CANDIDATE BLINDNESS (!Both% on BKS\\v06) BY CONFIG & FAMILY ===")
    hdr = f"{'Config':<20}" + "".join(f"{f[:9]:>10}" for f in fam_order) + f"{'G+R+M':>10}{'ALL33':>10}"
    print(hdr)
    print("-" * len(hdr))
    for cn in cfg_names:
        vals = []
        for f in fam_order:
            g = by_fam[f]
            vals.append(sum(r["cfgs"][cn]["both"] for r in g) / len(g))
        grm = [r for r in rows if r["family"] in ("gain", "risk", "mixed")]
        grm_v = sum(r["cfgs"][cn]["both"] for r in grm) / len(grm)
        all_v = sum(r["cfgs"][cn]["both"] for r in rows) / len(rows)
        print(f"{cn:<20}" + "".join(f"{v:>9.2f}%" for v in vals) + f"{grm_v:>9.2f}%{all_v:>9.2f}%")

    print("\n=== CANDIDATE BLINDNESS (!Out% on BKS\\v06) BY CONFIG & FAMILY ===")
    print(hdr)
    print("-" * len(hdr))
    for cn in cfg_names:
        vals = []
        for f in fam_order:
            g = by_fam[f]
            vals.append(sum(r["cfgs"][cn]["out"] for r in g) / len(g))
        grm = [r for r in rows if r["family"] in ("gain", "risk", "mixed")]
        grm_v = sum(r["cfgs"][cn]["out"] for r in grm) / len(grm)
        all_v = sum(r["cfgs"][cn]["out"] for r in rows) / len(rows)
        print(f"{cn:<20}" + "".join(f"{v:>9.2f}%" for v in vals) + f"{grm_v:>9.2f}%{all_v:>9.2f}%")

    out_path = ROOT / "scripts" / "analysis" / "v08_probe0_features.json"
    out_path.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    print(f"\n[SAVED] {out_path}")


if __name__ == "__main__":
    main()
