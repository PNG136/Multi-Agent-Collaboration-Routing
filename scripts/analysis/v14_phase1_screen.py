#!/usr/bin/env python3
"""
v14 Execution Package — Phase 1 Screening (8 representative tests, 1-worker single-threaded interleaved).
Compares: v12 (-O3), V14_A, T4, T4_c1, T4_re (and T4_c1_re if both T4_c1 and T4_re beat T4 by >= +0.10 pts).
Compiles ALL binaries with: g++ -O3 -funroll-loops -std=c++20 -Wall -Wextra (64-bit, NO avx2).
NEVER modifies src/ or submit/.
"""
from __future__ import annotations

import ctypes
import json
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
SCORER = ROOT / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")
sys.path.insert(0, str(ANALYSIS))

import v14_exec_build as eb
from v14_turbo_step1 import TESTS_8, add_mips_instrumentation, apply_T3
from v14_turbo_step2 import strip_selective_eject25


class FILETIME(ctypes.Structure):
    _fields_ = [("dwLowDateTime", ctypes.c_uint32), ("dwHighDateTime", ctypes.c_uint32)]


def run_one(exe: Path, inst_path: Path) -> Dict:
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        out_path = Path(tf.name)
    try:
        t0 = time.perf_counter()
        with open(inst_path, "rb") as fin:
            proc = subprocess.Popen([str(exe)], stdin=fin, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            out_b, err_b = proc.communicate(timeout=30.0)
            wall_s = time.perf_counter() - t0
            cpu_s = wall_s
            if os.name == "nt":
                ct, et, kt, ut = FILETIME(), FILETIME(), FILETIME(), FILETIME()
                if ctypes.windll.kernel32.GetProcessTimes(int(proc._handle), ctypes.byref(ct), ctypes.byref(et), ctypes.byref(kt), ctypes.byref(ut)):
                    cpu_s = (((kt.dwHighDateTime << 32) | kt.dwLowDateTime) + ((ut.dwHighDateTime << 32) | ut.dwLowDateTime)) * 1e-7
        out_path.write_bytes(out_b)
        sc = subprocess.run([str(SCORER), str(inst_path), str(out_path)], capture_output=True, text=True)
        pts = float(sc.stdout.strip()) if sc.returncode == 0 else 0.0
        detail = sc.stderr.strip()
        ok = (proc.returncode == 0) and (sc.returncode == 0) and detail.startswith("VALID")
        err_s = err_b.decode("utf-8", errors="replace").strip()
        mm = re.search(r"iters=(\d+)\s+sec=([0-9.]+)\s+mips=([0-9.]+)", err_s)
        iters = int(mm.group(1)) if mm else 0
        sa_sec = float(mm.group(2)) if mm else 0.0
        mips = float(mm.group(3)) if mm else 0.0
        return {
            "ok": ok,
            "pts": pts,
            "cpu_s": round(cpu_s, 3),
            "wall_s": round(wall_s, 3),
            "iters": iters,
            "sa_sec": sa_sec,
            "mips": mips,
            "detail": detail,
        }
    finally:
        out_path.unlink(missing_ok=True)


def main() -> None:
    v12_raw = eb.V12_HPP.read_text(encoding="utf-8")
    v12_inst = add_mips_instrumentation(v12_raw)
    v14a_inst = strip_selective_eject25(apply_T3(v12_inst, with_smith_oid3=True, with_y2=False, fix_beam_clk=True))

    arms = ["v12", "V14_A", "T4", "T4_c1", "T4_re"]
    exes = {
        "v12": eb.build_exe("p1_v12", v12_inst),
        "V14_A": eb.build_exe("p1_V14_A", v14a_inst),
        "T4": eb.build_exe("p1_T4", eb.make_v14(inst=True)),
        "T4_c1": eb.build_exe("p1_T4_c1", eb.make_v14(c1=True, inst=True)),
        "T4_re": eb.build_exe("p1_T4_re", eb.make_v14(re=True, inst=True)),
    }
    print("Compiled all 5 Phase-1 arms cleanly with g++ -O3 -funroll-loops -std=c++20 -Wall -Wextra (0 warnings).", flush=True)

    sizes = {
        "T4": eb.minified_size(eb.make_v14()),
        "T4_c1": eb.minified_size(eb.make_v14(c1=True)),
        "T4_re": eb.minified_size(eb.make_v14(re=True)),
        "T4_c1_re": eb.minified_size(eb.make_v14(c1=True, re=True)),
    }
    print("Minified+pragma sizes:", sizes, flush=True)

    hdr = f"{'Test':<22} | {'v12 -O3':>8} {'M':>5} | {'V14_A':>8} {'M':>5} | {'T4':>8} {'M':>5} | {'T4_c1':>8} {'M':>5} | {'T4_re':>8} {'M':>5}"
    print("\n" + hdr, flush=True)
    print("-" * len(hdr), flush=True)

    rows = []
    for idx, (tname, tpath) in enumerate(TESTS_8):
        order = arms[idx % len(arms):] + arms[:idx % len(arms)]
        res = {a: run_one(exes[a], tpath) for a in order}
        for a in arms:
            if not res[a]["ok"]:
                raise RuntimeError(f"INVALID on {tname} {a}: {res[a]}")
        rows.append({"test": tname, "runs": res})
        parts = [f"{res[a]['pts']:>8.4f} {res[a]['mips']:>5.2f}" for a in arms]
        print(f"{tname:<22} | " + " | ".join(parts), flush=True)

    print("-" * len(hdr), flush=True)
    summary = {}
    base_pts = sum(r["runs"]["v12"]["pts"] for r in rows)
    base_mips = sum(r["runs"]["v12"]["mips"] for r in rows) / len(rows)
    for a in arms:
        s_pts = sum(r["runs"][a]["pts"] for r in rows)
        avg_m = sum(r["runs"][a]["mips"] for r in rows) / len(rows)
        w = sum(1 for r in rows if r["runs"][a]["pts"] - r["runs"]["v12"]["pts"] > 1e-6)
        l = sum(1 for r in rows if r["runs"][a]["pts"] - r["runs"]["v12"]["pts"] < -1e-6)
        t = len(rows) - w - l
        summary[a] = {
            "sum_pts": round(s_pts, 4),
            "delta_v12": round(s_pts - base_pts, 4),
            "avg_mips": round(avg_m, 2),
            "speedup": round(avg_m / base_mips, 2) if base_mips > 0 else 0.0,
            "W": w,
            "T": t,
            "L": l,
        }
        print(
            f"{a:<8} | SUM={s_pts:.4f} (Delta={s_pts - base_pts:+.4f}) | "
            f"MIPS={avg_m:.2f} ({avg_m / base_mips:.2f}x) | W/T/L={w}/{t}/{l} | Valid=8/8",
            flush=True,
        )

    # Check combo condition: if BOTH T4_c1 and T4_re beat T4 by >= +0.10 pts
    c1_gain = summary["T4_c1"]["sum_pts"] - summary["T4"]["sum_pts"]
    re_gain = summary["T4_re"]["sum_pts"] - summary["T4"]["sum_pts"]
    combo_rows = None
    if c1_gain >= 0.10 and re_gain >= 0.10:
        print(f"\n[COMBO TRIGGERED] T4_c1 (+{c1_gain:.4f}) & T4_re (+{re_gain:.4f}) both beat T4 >= +0.10 -> testing T4_c1_re vs v12!", flush=True)
        exe_c1re = eb.build_exe("p1_T4_c1_re", eb.make_v14(c1=True, re=True, inst=True))
        combo_rows = []
        for idx, (tname, tpath) in enumerate(TESTS_8):
            if idx % 2 == 0:
                r0 = run_one(exes["v12"], tpath)
                rc = run_one(exe_c1re, tpath)
            else:
                rc = run_one(exe_c1re, tpath)
                r0 = run_one(exes["v12"], tpath)
            if not (r0["ok"] and rc["ok"]):
                raise RuntimeError(f"INVALID in combo on {tname}")
            combo_rows.append({"test": tname, "v12": r0, "T4_c1_re": rc})
            print(f"  {tname:<22} | v12={r0['pts']:.4f} | T4_c1_re={rc['pts']:.4f} ({rc['pts']-r0['pts']:+.4f}) M={rc['mips']:.2f}", flush=True)
        s0 = sum(x["v12"]["pts"] for x in combo_rows)
        sc = sum(x["T4_c1_re"]["pts"] for x in combo_rows)
        mc = sum(x["T4_c1_re"]["mips"] for x in combo_rows) / len(combo_rows)
        m0 = sum(x["v12"]["mips"] for x in combo_rows) / len(combo_rows)
        wc = sum(1 for x in combo_rows if x["T4_c1_re"]["pts"] - x["v12"]["pts"] > 1e-6)
        lc = sum(1 for x in combo_rows if x["T4_c1_re"]["pts"] - x["v12"]["pts"] < -1e-6)
        summary["T4_c1_re"] = {
            "sum_pts": round(sc, 4),
            "delta_v12": round(sc - s0, 4),
            "avg_mips": round(mc, 2),
            "speedup": round(mc / m0, 2) if m0 > 0 else 0.0,
            "W": wc,
            "T": len(combo_rows) - wc - lc,
            "L": lc,
            "v12_ref_sum": round(s0, 4),
        }
        print(f"T4_c1_re | SUM={sc:.4f} (Delta={sc - s0:+.4f} vs paired v12={s0:.4f}) | MIPS={mc:.2f} ({mc/m0:.2f}x) | W/L={wc}/{lc}", flush=True)

    cands = ["V14_A", "T4", "T4_c1", "T4_re"] + (["T4_c1_re"] if "T4_c1_re" in summary else [])
    best_name = max(cands, key=lambda k: summary[k]["delta_v12"])
    best = summary[best_name]
    gate_pass = (best["delta_v12"] >= 0.20) and (best["W"] >= 5)
    print(f"\nBEST_V14 = {best_name} | Delta={best['delta_v12']:+.4f} | W={best['W']}/8 | Early-Stop Gate (>=+0.20 & >=5W): {'PASS -> PROCEED TO PHASE 2' if gate_pass else 'FAIL -> STOP'}", flush=True)

    out_path = ANALYSIS / "v14_phase1_results.json"
    out_path.write_text(
        json.dumps({"rows": rows, "combo_rows": combo_rows, "summary": summary, "sizes": sizes, "best": best_name, "gate_pass": gate_pass}, indent=2),
        encoding="utf-8",
    )
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
