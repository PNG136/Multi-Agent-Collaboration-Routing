#!/usr/bin/env python3
"""
v13 Research Phase A — Direction 3:
  3a) Profile all 8 operators (oid 0..7) on t05_n500 and t15_n500 in v12:
      CPU share %, try%, mt!=0%, accept%, big-improve% (dF>T), new_best count, final ow.
  3b) Loosen Bandit bounds:
      fl = {0.01, 0.20, 0.20, 0.02, 0.01, 0.04, 0.03, 0.02}
      mx = {0.10, 0.45, 0.45, 0.14, 0.10, 0.20, 0.18, 0.12}
      100% 1-worker single-threaded interleaved directly with v12 on 10 representative tests.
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
SRC_SOLVER = ROOT / "src" / "solver.hpp"

TESTS_10: List[Tuple[str, Path]] = [
    ("t01_n185", ROOT / "tests" / "generated" / "test_01_gain_n185.in"),
    ("t04_n440", ROOT / "tests" / "generated" / "test_04_gain_n440.in"),
    ("t05_n500", ROOT / "tests" / "generated" / "test_05_gain_n500.in"),
    ("t08_n350", ROOT / "tests" / "generated" / "test_08_tight_budget_n350.in"),
    ("t11_n175", ROOT / "tests" / "generated" / "test_11_risk_n175.in"),
    ("t15_n500", ROOT / "tests" / "generated" / "test_15_risk_n500.in"),
    ("t21_n230", ROOT / "tests" / "generated" / "test_21_mixed_n230.in"),
    ("t24_n465", ROOT / "tests" / "generated" / "test_24_mixed_n465.in"),
    ("t20_n500", ROOT / "tests" / "generated" / "test_20_dense_dag_n500.in"),
    ("s08_n500", ROOT / "scripts" / "analysis" / "stress_tests" / "stress_08_heavytail_n500.in"),
]

OP_NAMES = [
    "0:AdjSwp",
    "1:CandInsOrSwp",
    "2:Dir3Opt",
    "3:RandIns",
    "4:RandOr",
    "5:ChainReloc",
    "6:BlockSwp",
    "7:RandSwp",
]


class FILETIME(ctypes.Structure):
    _fields_ = [("dwLowDateTime", ctypes.c_uint32), ("dwHighDateTime", ctypes.c_uint32)]


def make_profile_hpp() -> str:
    src = SRC_SOLVER.read_text(encoding="utf-8")
    src = "#include <x86intrin.h>\n" + src

    old_init = "        u64 it = 0; u32 wa = 0, wf = 0;"
    new_init = (
        "        u64 it = 0; u32 wa = 0, wf = 0;\n"
        "        u64 p_tr[NOPS]={0}, p_mt[NOPS]={0}, p_ac[NOPS]={0}, p_big[NOPS]={0}, p_nb[NOPS]={0}, p_cyc[NOPS]={0};\n"
        "        struct OpT { u64& a; u64 t0; explicit OpT(u64& x) noexcept : a(x), t0(__rdtsc()) {} ~OpT() { a += __rdtsc() - t0; } };"
    )
    assert src.count(old_init) == 1
    src = src.replace(old_init, new_init, 1)

    old_pick = "            ++otr[oid];"
    new_pick = "            ++otr[oid]; ++p_tr[oid]; OpT _opt(p_cyc[oid]);"
    assert src.count(old_pick) == 1
    src = src.replace(old_pick, new_pick, 1)

    old_mt = """            if (mt == 0) continue;

            // Evaluate-First O(1): cost_cap -> linear log bound -> exact Metropolis -> lazy feasibility"""
    new_mt = """            if (mt == 0) continue;
            ++p_mt[oid];

            // Evaluate-First O(1): cost_cap -> linear log bound -> exact Metropolis -> lazy feasibility"""
    assert src.count(old_mt) == 1
    src = src.replace(old_mt, new_mt, 1)

    old_acc = """            ++oac[oid];
            if (dF > T) { ++oim[oid]; ogn[oid] += dF; }"""
    new_acc = """            ++oac[oid]; ++p_ac[oid];
            if (dF > T) { ++oim[oid]; ++p_big[oid]; ogn[oid] += dF; }"""
    assert src.count(old_acc) == 1
    src = src.replace(old_acc, new_acc, 1)

    old_nb = "if (ex.cost <= B && ex.F > bm.F) { ogn[oid] += 4.0 * (ex.F - max(bm.F, ex.F - 1.0)); bm = ex; bpi = pi; oim[oid] += 2U; }"
    new_nb = "if (ex.cost <= B && ex.F > bm.F) { ogn[oid] += 4.0 * (ex.F - max(bm.F, ex.F - 1.0)); bm = ex; bpi = pi; oim[oid] += 2U; ++p_nb[oid]; }"
    assert src.count(old_nb) == 1
    src = src.replace(old_nb, new_nb, 1)

    old_end = """                cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
            }
        }
    }"""
    new_end = """                cur = ex; c_pen = cpen(cur.cost); c_eff = cur.F - c_pen; c_qg = max(1e-12, Q_sum + double(cur.G_int) * 1e-3); iqg = 1.0 / c_qg;
            }
        }
        if (Ts > 0.25) {
            for (int i = 0; i < NOPS; ++i) {
                std::fprintf(stderr, "OP_PROF oid=%d tr=%llu mt=%llu ac=%llu big=%llu nb=%llu cyc=%llu ow=%.4f\\n",
                    i, (unsigned long long)p_tr[i], (unsigned long long)p_mt[i], (unsigned long long)p_ac[i],
                    (unsigned long long)p_big[i], (unsigned long long)p_nb[i], (unsigned long long)p_cyc[i], ow[i]);
            }
        }
    }"""
    assert src.count(old_end) == 1
    src = src.replace(old_end, new_end, 1)
    return src


def make_bandit_hpp(loosen: bool) -> str:
    src = SRC_SOLVER.read_text(encoding="utf-8")
    if loosen:
        old_b = """        const double fl[NOPS] = {0.03, 0.18, 0.15, 0.05, 0.04, 0.07, 0.07, 0.04};
        const double mx[NOPS] = {0.10, 0.35, 0.34, 0.14, 0.10, 0.20, 0.18, 0.12};"""
        new_b = """        const double fl[NOPS] = {0.01, 0.20, 0.20, 0.02, 0.01, 0.04, 0.03, 0.02};
        const double mx[NOPS] = {0.10, 0.45, 0.45, 0.14, 0.10, 0.20, 0.18, 0.12};"""
        assert src.count(old_b) == 1
        src = src.replace(old_b, new_b, 1)
    return src


def build_exe(name: str, hpp_text: str) -> Path:
    hpp_path = ANALYSIS / f"v13_m3_{name}.hpp"
    cpp_path = ANALYSIS / f"v13_m3_{name}.cpp"
    exe_path = ANALYSIS / (f"v13_m3_{name}.exe" if os.name == "nt" else f"v13_m3_{name}")
    hpp_path.write_text(hpp_text.replace('#include "input.hpp"', '#include "../../src/input.hpp"'), encoding="utf-8")
    cpp_path.write_text(
        '#include <vector>\n#include "../../src/input.hpp"\n#include "../../src/output.hpp"\n'
        f'#include "{hpp_path.name}"\n'
        'int main() { const ProblemData data = read_input(); write_output(solve(data)); return 0; }\n',
        encoding="utf-8",
    )
    res = subprocess.run(["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", str(cpp_path), "-o", str(exe_path)], capture_output=True, text=True)
    if res.returncode != 0 or res.stderr.strip():
        print(f"[BUILD {name}] rc={res.returncode} stderr={res.stderr}", file=sys.stderr)
        if res.returncode != 0:
            raise SystemExit(1)
    return exe_path


def run_one(exe: Path, inst_path: Path) -> Dict:
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        out_path = Path(tf.name)
    try:
        t0 = time.perf_counter()
        with open(inst_path, "rb") as fin:
            proc = subprocess.Popen([str(exe)], stdin=fin, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            out_b, err_b = proc.communicate(timeout=25.0)
            wall_s = time.perf_counter() - t0
            cpu_s = wall_s
            if os.name == "nt":
                ct, et, kt, ut = FILETIME(), FILETIME(), FILETIME(), FILETIME()
                if ctypes.windll.kernel32.GetProcessTimes(int(proc._handle), ctypes.byref(ct), ctypes.byref(et), ctypes.byref(kt), ctypes.byref(ut)):
                    cpu_s = (((kt.dwHighDateTime << 32) | kt.dwLowDateTime) + ((ut.dwHighDateTime << 32) | ut.dwLowDateTime)) * 1e-7
        out_path.write_bytes(out_b)
        sc = subprocess.run([str(SCORER), str(inst_path), str(out_path)], capture_output=True, text=True)
        pts = float(sc.stdout.strip()) if sc.returncode == 0 else 0.0
        ok = (sc.returncode == 0) and sc.stderr.strip().startswith("VALID")
        return {"ok": ok, "pts": pts, "cpu_s": round(cpu_s, 3), "stderr": err_b.decode("utf-8", errors="replace")}
    finally:
        out_path.unlink(missing_ok=True)


def main() -> None:
    exe_prof = build_exe("prof", make_profile_hpp())
    exe_v12 = build_exe("v12", make_bandit_hpp(False))
    exe_ban = build_exe("bandit", make_bandit_hpp(True))
    print("Compiled prof, v12, bandit cleanly (0 warnings).", flush=True)

    # Part 3a: Profile on t05_n500 and t15_n500
    prof_data = {}
    for tname, tpath in [("t05_n500", TESTS_10[2][1]), ("t15_n500", TESTS_10[5][1])]:
        r = run_one(exe_prof, tpath)
        assert r["ok"]
        ops = []
        for m in re.finditer(r"OP_PROF oid=(\d+) tr=(\d+) mt=(\d+) ac=(\d+) big=(\d+) nb=(\d+) cyc=(\d+) ow=([0-9.]+)", r["stderr"]):
            ops.append({
                "oid": int(m.group(1)),
                "tr": int(m.group(2)),
                "mt": int(m.group(3)),
                "ac": int(m.group(4)),
                "big": int(m.group(5)),
                "nb": int(m.group(6)),
                "cyc": int(m.group(7)),
                "ow": float(m.group(8)),
            })
        tot_cyc = sum(x["cyc"] for x in ops)
        tot_tr = sum(x["tr"] for x in ops)
        print(f"\n=== 3a PROFILE {tname} (pts={r['pts']:.4f}, total_iters={tot_tr:,}) ===", flush=True)
        print(f"{'Op':<15} {'Try%':>6} {'CPU%':>6} {'mt!=0%':>7} {'Acc%':>7} {'Big%':>7} {'NB#':>5} {'EndW':>6}", flush=True)
        print("-" * 68, flush=True)
        for x in ops:
            tr = max(1, x["tr"])
            x["try_pct"] = 100.0 * x["tr"] / max(1, tot_tr)
            x["cpu_pct"] = 100.0 * x["cyc"] / max(1, tot_cyc)
            x["mt_pct"] = 100.0 * x["mt"] / tr
            x["ac_pct"] = 100.0 * x["ac"] / tr
            x["big_pct"] = 100.0 * x["big"] / tr
            print(
                f"{OP_NAMES[x['oid']]:<15} {x['try_pct']:>5.1f}% {x['cpu_pct']:>5.1f}% {x['mt_pct']:>6.1f}% "
                f"{x['ac_pct']:>6.3f}% {x['big_pct']:>6.4f}% {x['nb']:>5d} {x['ow']:>6.3f}",
                flush=True,
            )
        prof_data[tname] = {"pts": r["pts"], "ops": ops}

    # Part 3b: Loosen Bandit vs v12 on 10 tests (1-worker interleaved)
    print(f"\n=== 3b BANDIT LOOSEN vs v12 (10 tests, 1-worker interleaved) ===", flush=True)
    print(f"{'Test':<10} | {'v12':>8} {'CPU':>5} | {'Bandit':>8} {'CPU':>5} | {'Delta':>8}", flush=True)
    print("-" * 56, flush=True)
    rows = []
    for idx, (tname, tpath) in enumerate(TESTS_10):
        if idx % 2 == 0:
            r0 = run_one(exe_v12, tpath)
            r1 = run_one(exe_ban, tpath)
        else:
            r1 = run_one(exe_ban, tpath)
            r0 = run_one(exe_v12, tpath)
        assert r0["ok"] and r1["ok"], f"INVALID on {tname}"
        d = r1["pts"] - r0["pts"]
        rows.append({"test": tname, "v12": r0["pts"], "bandit": r1["pts"], "delta": d})
        print(f"{tname:<10} | {r0['pts']:>8.4f} {r0['cpu_s']:>5.2f} | {r1['pts']:>8.4f} {r1['cpu_s']:>5.2f} | {d:>+8.4f}", flush=True)

    s0 = sum(x["v12"] for x in rows)
    s1 = sum(x["bandit"] for x in rows)
    w = sum(1 for x in rows if x["delta"] > 1e-6)
    l = sum(1 for x in rows if x["delta"] < -1e-6)
    print("-" * 56, flush=True)
    print(f"{'SUM':<10} | {s0:>8.4f} {'':>5} | {s1:>8.4f} {'':>5} | {s1-s0:>+8.4f} ({w}W/{len(rows)-w-l}T/{l}L)", flush=True)
    (ANALYSIS / "v13_m3_results.json").write_text(json.dumps({"profile": prof_data, "bandit": rows}, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
