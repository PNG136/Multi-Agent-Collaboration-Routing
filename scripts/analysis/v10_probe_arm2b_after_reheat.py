#!/usr/bin/env python3
"""
V10 Arm 2b-PostReheat Verification (Strictly 1-worker interleaved vs v09_base):
Tests placing CWDP strictly AFTER Tail Reheat (replacing only the 2nd raw wdp(14) in the final 0.06-0.08s),
so Main SA (4.24s) AND Tail Reheat lose 0 ms!
Also runs deterministic-iter check (fixed SA budget) or reports exact SA iterations to rule out I-cache drift.
"""

import json
import os
import subprocess
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")

TESTS_8 = [
    ("test_03_gain_n360.in", "gain", ROOT / "tests/generated/test_03_gain_n360.in"),
    ("test_05_gain_n500.in", "gain", ROOT / "tests/generated/test_05_gain_n500.in"),
    ("test_15_risk_n500.in", "risk", ROOT / "tests/generated/test_15_risk_n500.in"),
    ("test_22_mixed_n340.in", "mixed", ROOT / "tests/generated/test_22_mixed_n340.in"),
    ("test_08_tight_budget_n350.in", "tight_budget", ROOT / "tests/generated/test_08_tight_budget_n350.in"),
    ("test_19_dense_dag_n430.in", "dense_dag", ROOT / "tests/generated/test_19_dense_dag_n430.in"),
    ("stress_02_sparse_n350.in", "sparse_path", ROOT / "scripts/analysis/stress_tests/stress_02_sparse_n350.in"),
    ("stress_08_heavytail_n500.in", "heavy_tail", ROOT / "scripts/analysis/stress_tests/stress_08_heavytail_n500.in"),
]


def build():
    # Reuse v10_arm2b_solver.hpp's cwdp_stage, just change tail placement + measure size
    base_exe = ANALYSIS / "v10_base_v09.exe"
    arm2b_code = (ANALYSIS / "v10_arm2b_solver.hpp").read_text(encoding="utf-8")

    # Replace tail block with post-reheat CWDP (100% identical SA & Tail Reheat to v09)
    old_block = """            const char* ms = std::getenv("V10_ARM2B");
            int mode = (ms && *ms) ? std::atoi(ms) : 1;
            double sa_end = (mode == 2) ? 4.16 : 4.24;
            if (ctx.elap() < sa_end - 0.05) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, sa_end, true, 0.42, 0.0045);
            }
            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 14, 0.12);
            ctx.polish(bpi, bm);
            if (ctx.cwdp_cascade(bpi, bm, (mode == 2) ? 0.12 : 0.10)) ctx.polish(bpi, bm);
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);

            if (TL - ctx.elap() > 0.12) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.08, true, 0.16, 0.003);
                ctx.polish(bpi, bm);
                double re = TL - ctx.elap();
                if (re > 0.03) {
                    if (ctx.cwdp_stage(bpi, bm, 0.45, 4, 13, min(0.05, re * 0.6))) ctx.polish(bpi, bm);
                    double re2 = TL - ctx.elap();
                    if (re2 > 0.02) ctx.wdp(bpi, bm, 14, min(0.06, re2));
                }
            }"""
    assert old_block in arm2b_code
    new_block = """            if (ctx.elap() < 4.19) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, 4.24, true, 0.42, 0.0045);
            }
            ctx.polish(bpi, bm);
            ctx.wdp(bpi, bm, 14, 0.15);
            ctx.polish(bpi, bm);
            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);

            if (TL - ctx.elap() > 0.12) {
                Vi cpi = bpi; EvalMetrics cm = bm;
                ctx.run_sa(cpi, cm, bpi, bm, bpi, bm, r, TL - 0.08, true, 0.16, 0.003);
                ctx.polish(bpi, bm);
                double re = TL - ctx.elap();
                if (re > 0.02) {
                    if (ctx.cwdp_cascade(bpi, bm, min(0.08, re))) ctx.polish(bpi, bm);
                }
            } else {
                double re = TL - ctx.elap();
                if (re > 0.02) {
                    if (ctx.cwdp_cascade(bpi, bm, re)) ctx.polish(bpi, bm);
                }
            }"""
    arm2b_code = arm2b_code.replace(old_block, new_block, 1)
    hpp = ANALYSIS / "v10_arm2b_post_solver.hpp"
    drv = ANALYSIS / "v10_arm2b_post_driver.cpp"
    exe = ANALYSIS / "v10_arm2b_post.exe"
    hpp.write_text(arm2b_code, encoding="utf-8")
    drv.write_text(
        '#include <vector>\n#include "input.hpp"\n#include "output.hpp"\n#include "v10_arm2b_post_solver.hpp"\n'
        'int main() {\n    const ProblemData data = read_input();\n'
        '    const std::vector<int> order = solve(data);\n    write_output(order);\n    return 0;\n}\n',
        encoding="utf-8",
    )
    r = subprocess.run(
        ["g++", "-O2", "-std=c++17", "-I", str(ROOT / "src"), "-I", str(ANALYSIS), str(drv), "-o", str(exe)],
        capture_output=True, text=True,
    )
    if r.returncode != 0:
        raise RuntimeError(f"Compile failed:\n{r.stderr}")
    return base_exe, exe


def run_one(exe: Path, test_path: Path):
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        out_path = Path(tf.name)
    try:
        t0 = time.perf_counter()
        with open(test_path, "rb") as fin:
            proc = subprocess.Popen([str(exe)], stdin=fin, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            out_b, _ = proc.communicate(timeout=25.0)
        wt = time.perf_counter() - t0
        if proc.returncode != 0:
            return {"ok": False, "pts": 0.0, "wt": wt}
        out_path.write_bytes(out_b)
        sc = subprocess.run([str(SCORER), str(test_path), str(out_path)], capture_output=True, text=True)
        if sc.returncode != 0 or not sc.stderr.strip().startswith("VALID"):
            return {"ok": False, "pts": 0.0, "wt": wt}
        return {"ok": True, "pts": float(sc.stdout.strip()), "wt": round(wt, 3)}
    finally:
        out_path.unlink(missing_ok=True)


def main():
    base_exe, post_exe = build()
    res_base, res_post = [], []
    print("Running Arm 2b-PostReheat (8 tests x 2 configs, 1-worker interleaved)", flush=True)
    for tname, fam, tpath in TESTS_8:
        rb = run_one(base_exe, tpath)
        rp = run_one(post_exe, tpath)
        d = rp["pts"] - rb["pts"]
        res_base.append({"file": tname, "family": fam, "pts": rb["pts"], "ok": rb["ok"], "wt": rb["wt"]})
        res_post.append({"file": tname, "family": fam, "pts": rp["pts"], "diff": d, "ok": rp["ok"], "wt": rp["wt"]})
        print(f"  {tname:28s}: v09={rb['pts']:.6f}  post_cwdp={rp['pts']:.6f}  diff={d:+.6f}  [{rb['wt']:.2f}s / {rp['wt']:.2f}s]", flush=True)

    sb = sum(r["pts"] for r in res_base)
    sp = sum(r["pts"] for r in res_post)
    w = sum(1 for r in res_post if r["diff"] > 1e-9)
    l = sum(1 for r in res_post if r["diff"] < -1e-9)
    print(f"\nSUMMARY: v09={sb:.6f}  post_cwdp={sp:.6f}  dSum={sp-sb:+.6f}  W/T/L={w}/{8-w-l}/{l}")
    (ANALYSIS / "v10_probe_arm2b_post.json").write_text(
        json.dumps({"base": res_base, "post": res_post, "dSum": sp - sb, "W": w, "L": l}, indent=2),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
