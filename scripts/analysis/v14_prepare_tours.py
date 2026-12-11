import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
TOUR_DIR = ROOT / "scripts" / "analysis" / "v14_tours"
TOUR_DIR.mkdir(parents=True, exist_ok=True)
V12_EXE = ROOT / "scripts" / "analysis" / "v12_ref.exe"
SCORER = ROOT / "tools" / "local_scorer.exe"

TARGETS = [
    ("t05_gain_n500", "tests/generated/test_05_gain_n500.in", "test_05_gain_n500.in"),
    ("t15_risk_n500", "tests/generated/test_15_risk_n500.in", "test_15_risk_n500.in"),
    ("t24_mixed_n465", "tests/generated/test_24_mixed_n465.in", "test_24_mixed_n465.in"),
    ("t10_tight_n500", "tests/generated/test_10_tight_budget_n500.in", "test_10_tight_budget_n500.in"),
    ("t20_dense_n500", "tests/generated/test_20_dense_dag_n500.in", "test_20_dense_dag_n500.in"),
    ("s08_heavytail_n500", "scripts/analysis/stress_tests/stress_08_heavytail_n500.in", "stress_08_heavytail_n500.in"),
]

bks_db = json.load(open(ROOT / "reports" / "oracle" / "bks_db.json"))["tests"]
summary = {}

for tag, rel_in, bks_key in TARGETS:
    in_path = ROOT / rel_in
    # 1. Export BKS tour
    bks_pi = bks_db[bks_key]["pi"]
    bks_out = TOUR_DIR / f"{tag}_bks.out"
    bks_out.write_text(" ".join(map(str, bks_pi)) + "\n")
    sc_bks = subprocess.run([str(SCORER), str(in_path), str(bks_out)], capture_output=True, text=True)
    bks_pts = float(sc_bks.stdout.strip())

    # 2. Run v12_ref.exe (1-worker sequential)
    v12_out = TOUR_DIR / f"{tag}_v12.out"
    if not v12_out.exists():
        with open(in_path, "rb") as fin, open(v12_out, "wb") as fout:
            subprocess.run([str(V12_EXE)], stdin=fin, stdout=fout, check=True)
    sc_v12 = subprocess.run([str(SCORER), str(in_path), str(v12_out)], capture_output=True, text=True)
    v12_pts = float(sc_v12.stdout.strip())

    summary[tag] = {
        "input": rel_in,
        "bks_key": bks_key,
        "v12_pts": v12_pts,
        "bks_pts": bks_pts,
        "v12_detail": sc_v12.stderr.strip(),
        "bks_detail": sc_bks.stderr.strip(),
    }
    print(f"{tag:20s} | v12={v12_pts:.6f} | BKS={bks_pts:.6f} | v12-BKS={v12_pts - bks_pts:+.6f}")

(TOUR_DIR / "meta.json").write_text(json.dumps(summary, indent=2))
print("Saved tours and meta.json to", TOUR_DIR)
