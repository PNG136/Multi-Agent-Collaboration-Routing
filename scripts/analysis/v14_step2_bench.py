#!/usr/bin/env python3
"""
Step 2: 1-worker interleaved Equal-Time (4.65s) benchmark on 12 tests:
  EXT_8 (8 extended stress tests) + 4 hard STD_N500 (t05, t15, t24, t20)
Solvers: v12 (ref), Arch1 (Rev2Opt), Arch2a (Post-SA 1.0s R&R), Arch2b (Pure 4.5s R&R), Arch3 (C1_dual_SR Beam + SA)
Every output verified with tools/local_scorer.exe.
"""
import json
import os
import subprocess
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")

SOLVERS = [
    ("v12", ROOT / "scripts" / "analysis" / "v12_ref.exe"),
    ("A1_Rev2Opt", ROOT / "scripts" / "analysis" / "v14_sol_arch1.exe"),
    ("A2a_PostRR", ROOT / "scripts" / "analysis" / "v14_sol_arch2a.exe"),
    ("A2b_PureRR", ROOT / "scripts" / "analysis" / "v14_sol_arch2b.exe"),
    ("A3_C1Beam", ROOT / "scripts" / "analysis" / "v14_sol_arch3.exe"),
]

EXT_META = json.load(open(ROOT / "scripts" / "analysis" / "ext_tests" / "manifest.json"))
STD_META = json.load(open(ROOT / "scripts" / "analysis" / "v14_tours" / "meta.json"))
UB3_DATA = {r["name"]: r for r in json.load(open(ROOT / "scripts" / "analysis" / "v14_step1_ub3.json"))}

TESTS = []
for m in EXT_META:
    TESTS.append(("EXT", m["name"], m["path"], None))
for tag in ["t05_gain_n500", "t15_risk_n500", "t24_mixed_n465", "t20_dense_n500"]:
    TESTS.append(("STD", tag, STD_META[tag]["input"], STD_META[tag]["bks_pts"]))


def run_one(exe: Path, in_path: Path):
    with tempfile.NamedTemporaryFile("wb", delete=False, suffix=".out") as tf:
        out_path = Path(tf.name)
    t0 = time.perf_counter()
    with open(in_path, "rb") as fin, open(out_path, "wb") as fout:
        p = subprocess.run([str(exe)], stdin=fin, stdout=fout, stderr=subprocess.PIPE)
    wall = time.perf_counter() - t0
    sc = subprocess.run([str(SCORER), str(in_path), str(out_path)], capture_output=True, text=True)
    os.unlink(out_path)
    pts = float(sc.stdout.strip()) if sc.stdout.strip() else 0.0
    valid = ("VALID" in sc.stderr) and (p.returncode == 0)
    return {"pts": pts, "wall": wall, "valid": valid, "detail": sc.stderr.strip()}


def main():
    out_json = ROOT / "scripts" / "analysis" / "v14_step2_results.json"
    all_res = []
    hdr = f"{'Test':26s} | {'v12':>7s} | {'A1_Rev':>14s} | {'A2a_RR':>14s} | {'A2b_Pure':>14s} | {'A3_C1B':>14s} | {'BKS':>7s}"
    print(hdr, flush=True)
    print("-" * len(hdr), flush=True)

    for grp, name, rel_path, bks in TESTS:
        in_path = ROOT / rel_path
        row = {"group": grp, "name": name, "bks": bks, "ub3": UB3_DATA[name]["ub3"], "runs": {}}
        for sname, exe in SOLVERS:
            r = run_one(exe, in_path)
            row["runs"][sname] = r
            if not r["valid"]:
                print(f"  [INVALID!] {name} {sname}: {r['detail']}", flush=True)
        v12_p = row["runs"]["v12"]["pts"]
        cols = []
        for sname in ["A1_Rev2Opt", "A2a_PostRR", "A2b_PureRR", "A3_C1Beam"]:
            p = row["runs"][sname]["pts"]
            d = p - v12_p
            mark = "*" if (bks is not None and p > bks + 1e-6) else " "
            cols.append(f"{p:6.2f}({d:+6.2f}){mark}")
        bks_s = f"{bks:7.3f}" if bks is not None else "    ---"
        print(f"{name:26s} | {v12_p:7.3f} | " + " | ".join(cols) + f" | {bks_s}", flush=True)
        all_res.append(row)
        out_json.write_text(json.dumps(all_res, indent=2))

    # Print group summaries
    for g_label, pred in [("EXT_8", lambda r: r["group"] == "EXT"), ("STD_4", lambda r: r["group"] == "STD"), ("ALL_12", lambda r: True)]:
        sub = [r for r in all_res if pred(r)]
        v12_sum = sum(r["runs"]["v12"]["pts"] for r in sub)
        parts = []
        for sname in ["A1_Rev2Opt", "A2a_PostRR", "A2b_PureRR", "A3_C1Beam"]:
            s_sum = sum(r["runs"][sname]["pts"] for r in sub)
            wins = sum(1 for r in sub if r["runs"][sname]["pts"] > r["runs"]["v12"]["pts"] + 1e-6)
            parts.append(f"{sname}={s_sum:.2f} ({s_sum - v12_sum:+.2f}, {wins}/{len(sub)}W)")
        print(f"\nSUMMARY {g_label:6s} | v12={v12_sum:.2f} | " + " | ".join(parts), flush=True)


if __name__ == "__main__":
    main()
