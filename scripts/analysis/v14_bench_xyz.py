#!/usr/bin/env python3
"""
Step 1: 1-worker single-threaded benchmark of Arch X (EAX+IPT), Arch Y (GLS+4Opt),
Arch Y2 (SA+4Opt), Arch Z (Parallel Tempering + C1 0ms + IPT) vs v12 and BKS (240s).
Supports mode "4.65" (5 main + t01_n185) and "15.0" (5 main).
"""
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")
BKS_DB = json.load(open(ROOT / "reports" / "oracle" / "bks_db.json"))["tests"]

TESTS_MAIN = [
    ("t05_gain_n500", "tests/generated/test_05_gain_n500.in", "test_05_gain_n500.in"),
    ("t15_risk_n500", "tests/generated/test_15_risk_n500.in", "test_15_risk_n500.in"),
    ("t24_mixed_n465", "tests/generated/test_24_mixed_n465.in", "test_24_mixed_n465.in"),
    ("t20_dense_n500", "tests/generated/test_20_dense_dag_n500.in", "test_20_dense_dag_n500.in"),
    ("ext_04_anti_smith_n500", "scripts/analysis/ext_tests/ext_04_anti_smith_n500.in", None),
]
TEST_QUICK = ("t01_gain_n185", "tests/generated/test_01_gain_n185.in", "test_01_gain_n185.in")

SOLVERS_465 = [
    ("v12", ROOT / "scripts" / "analysis" / "v12_ref.exe", False),
    ("X_EAX_IPT", ROOT / "scripts" / "analysis" / "v14_arch_x.exe", True),
    ("Y_GLS_4Opt", ROOT / "scripts" / "analysis" / "v14_arch_y.exe", True),
    ("Y2_SA_4Opt", ROOT / "scripts" / "analysis" / "v14_arch_y2.exe", True),
    ("Z_PT_C1", ROOT / "scripts" / "analysis" / "v14_arch_z.exe", True),
]

SOLVERS_15 = [
    ("X_EAX_IPT", ROOT / "scripts" / "analysis" / "v14_arch_x.exe", True),
    ("Y_GLS_4Opt", ROOT / "scripts" / "analysis" / "v14_arch_y.exe", True),
    ("Y2_SA_4Opt", ROOT / "scripts" / "analysis" / "v14_arch_y2.exe", True),
    ("Z_PT_C1", ROOT / "scripts" / "analysis" / "v14_arch_z.exe", True),
]


def run_one(exe: Path, in_path: Path, tl_arg: str | None):
    with tempfile.NamedTemporaryFile("wb", delete=False, suffix=".out") as tf:
        out_path = Path(tf.name)
    cmd = [str(exe)] + ([tl_arg] if tl_arg else [])
    t0 = time.perf_counter()
    with open(in_path, "rb") as fin, open(out_path, "wb") as fout:
        p = subprocess.run(cmd, stdin=fin, stdout=fout, stderr=subprocess.PIPE)
    wall = time.perf_counter() - t0
    sc = subprocess.run([str(SCORER), str(in_path), str(out_path)], capture_output=True, text=True)
    os.unlink(out_path)
    pts = float(sc.stdout.strip()) if sc.stdout.strip() else 0.0
    valid = ("VALID" in sc.stderr) and (p.returncode == 0)
    err_log = p.stderr.decode("utf-8", errors="replace").strip()
    return {"pts": pts, "wall": round(wall, 2), "valid": valid, "log": err_log, "detail": sc.stderr.strip()}


def run_mode(mode: str):
    out_path = ROOT / "scripts" / "analysis" / f"v14_xyz_{mode}.json"
    if mode == "4.65":
        tests = TESTS_MAIN + [TEST_QUICK]
        solvers = SOLVERS_465
        tl_str = "4.65"
    else:
        tests = TESTS_MAIN
        solvers = SOLVERS_15
        tl_str = "15.0"

    print(f"\n==================== BENCHMARK TL = {tl_str}s (1-Worker) ====================", flush=True)
    res = []
    for tag, rel_in, bks_k in tests:
        in_path = ROOT / rel_in
        bks = BKS_DB[bks_k]["points"] if bks_k else None
        row = {"name": tag, "bks": bks, "tl": tl_str, "runs": {}}
        for sname, exe, pass_tl in solvers:
            r = run_one(exe, in_path, tl_str if pass_tl else None)
            row["runs"][sname] = r
            if not r["valid"]:
                print(f"  [INVALID!] {tag} {sname}: {r['detail']}", flush=True)
        bks_s = f"{bks:.4f}" if bks else "   ---"
        parts = []
        for sname, _, _ in solvers:
            p = row["runs"][sname]["pts"]
            mark = "!!" if (bks and p > bks + 1e-6) else "  "
            parts.append(f"{sname}={p:7.4f}{mark}")
        print(f"  {tag:24s} | BKS={bks_s} | " + " | ".join(parts), flush=True)
        for sname, _, _ in solvers:
            if row["runs"][sname]["log"]:
                print(f"     {sname}: {row['runs'][sname]['log']}", flush=True)
        res.append(row)
        out_path.write_text(json.dumps(res, indent=2))
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    run_mode(sys.argv[1])
