#!/usr/bin/env python3
"""
Validate calibrated tests/generated/ against actual Codeforces logs for ALL
archived submissions in submit/history/ (solution_v01.cpp, solution_v02.cpp,
solution_v03.cpp, ...).

Runs all matched archived submissions sequentially (zero CPU contention) on all
25 generated tests, scores via tools/local_scorer, tracks Windows PeakPagefile
(and CF-equiv MB), and prints a comprehensive side-by-side comparison against
reports/cf_logs/ across all versions, consecutive deltas, and 2D memory regimes.
"""

from __future__ import annotations

import ctypes
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from ctypes import wintypes
from pathlib import Path
from typing import Dict, List, Tuple

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

ROOT_DIR = Path(__file__).resolve().parent.parent.parent
GEN_DIR = ROOT_DIR / "tests" / "generated"
HISTORY_DIR = ROOT_DIR / "submit" / "history"
SCORER_EXE = ROOT_DIR / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")
CF_LOGS_DIR = ROOT_DIR / "reports" / "cf_logs"

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cf_compare import load_all_logs  # noqa: E402


def find_gpp() -> str:
    found = shutil.which("g++")
    if found:
        return found
    if os.name == "nt":
        import winreg

        for root, subkey in [
            (winreg.HKEY_CURRENT_USER, r"Environment"),
            (winreg.HKEY_LOCAL_MACHINE, r"SYSTEM\CurrentControlSet\Control\Session Manager\Environment"),
        ]:
            try:
                with winreg.OpenKey(root, subkey) as key:
                    val, _ = winreg.QueryValueEx(key, "Path")
                    for entry in val.split(";"):
                        cand = Path(entry.strip()) / "g++.exe"
                        if cand.is_file():
                            os.environ["PATH"] = entry.strip() + os.pathsep + os.environ.get("PATH", "")
                            return str(cand)
            except OSError:
                pass
    raise RuntimeError("g++ not found")


class PROCESS_MEMORY_COUNTERS(ctypes.Structure):
    _fields_ = [
        ("cb", wintypes.DWORD),
        ("PageFaultCount", wintypes.DWORD),
        ("PeakWorkingSetSize", ctypes.c_size_t),
        ("WorkingSetSize", ctypes.c_size_t),
        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
        ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
        ("PagefileUsage", ctypes.c_size_t),
        ("PeakPagefileUsage", ctypes.c_size_t),
    ]


def discover_solutions() -> List[Tuple[str, Path]]:
    found: List[Tuple[int, str, Path]] = []
    for p in sorted(HISTORY_DIR.glob("solution_v*.cpp")):
        m = re.search(r"solution_v(\d+)\.cpp$", p.name, re.IGNORECASE)
        if m:
            num = int(m.group(1))
            found.append((num, f"v{num:02d}", p))
    found.sort(key=lambda x: x[0])
    return [(lbl, p) for _, lbl, p in found]


def run_one(exe: Path, in_path: Path, out_path: Path, timeout_s: float = 6.0) -> Dict:
    t0 = time.perf_counter()
    with in_path.open("rb") as fin, out_path.open("wb") as fout:
        proc = subprocess.Popen([str(exe)], stdin=fin, stdout=fout, stderr=subprocess.PIPE)
        peak_pf = 0
        if os.name == "nt":
            psapi = ctypes.WinDLL("Psapi.dll")
            pmc = PROCESS_MEMORY_COUNTERS()
            pmc.cb = ctypes.sizeof(pmc)
            handle = int(proc._handle)
            while proc.poll() is None:
                if psapi.GetProcessMemoryInfo(handle, ctypes.byref(pmc), pmc.cb):
                    peak_pf = max(peak_pf, pmc.PeakPagefileUsage)
                if time.perf_counter() - t0 > timeout_s:
                    proc.kill()
                    return {"status": "TLE", "score": 0.0, "time_s": time.perf_counter() - t0, "pf_mb": 0.0}
                time.sleep(0.01)
            if psapi.GetProcessMemoryInfo(handle, ctypes.byref(pmc), pmc.cb):
                peak_pf = max(peak_pf, pmc.PeakPagefileUsage)
        else:
            proc.wait(timeout=timeout_s)
    elapsed = time.perf_counter() - t0
    sc = subprocess.run([str(SCORER_EXE), str(in_path), str(out_path)], capture_output=True, text=True)
    ok = sc.returncode == 0 and sc.stderr.strip().startswith("VALID")
    score = float(sc.stdout.strip()) if ok else 0.0
    return {
        "status": "OK" if ok else "INVALID",
        "score": score,
        "time_s": elapsed,
        "pf_mb": peak_pf / (1024 * 1024),
        "detail": sc.stderr.strip(),
    }


def classify_2d_regime(m2: int, m3: int) -> str:
    if m2 <= 0 and m3 <= 0:
        return "Compact (0M/0M)"
    if m3 > m2:
        return "Large-Pruned (v03>v02)"
    if m2 >= 6:
        return "XLarge-Loose (6-7M)"
    return "Med/Large-Loose (v03<=v02)"


def main() -> None:
    gpp = find_gpp()
    manifest = json.loads((GEN_DIR / "manifest.json").read_text(encoding="utf-8"))
    sols = discover_solutions()
    cf_logs = {s.label: s for s in load_all_logs(CF_LOGS_DIR)}
    versions = [lbl for lbl, _ in sols if lbl in cf_logs]
    if not versions:
        raise RuntimeError("No matching solution_vXX.cpp and CF logs found.")

    print(f"[INFO] Validating {len(versions)} archived submission(s) against CF logs: {', '.join(versions)}")

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        exes: Dict[str, Path] = {}
        for lbl, src in sols:
            if lbl not in versions:
                continue
            exe = tmp_dir / f"sol_{lbl}.exe"
            cmd = [gpp, "-O2", "-std=c++17", "-static", str(src), "-o", str(exe)]
            subprocess.run(cmd, check=True)
            exes[lbl] = exe

        # Warm-up executables on smallest test
        first_in = GEN_DIR / manifest[0]["file"]
        for lbl in versions:
            run_one(exes[lbl], first_in, tmp_dir / f"w_{lbl}.out")

        hdr = f"{'#':>2} | {'File':<28} | {'Mode':<13} | {'N':>3} |"
        for lbl in versions:
            hdr += f" {lbl+' Sc':>8} |"
        for i in range(1, len(versions)):
            hdr += f" {'d'+versions[i-1][1:]+versions[i][1:]:>7} |"
        if "v02" in versions and "v03" in versions:
            hdr += "  M2  M3 | 2D Regime"
        print(hdr)
        print("-" * len(hdr))

        records = []
        for meta in manifest:
            in_path = GEN_DIR / meta["file"]
            rec = dict(meta)
            for lbl in versions:
                r = run_one(exes[lbl], in_path, tmp_dir / f"o_{lbl}.out")
                cf_mem_est = max(0, int(round(r["pf_mb"] - 4.8)))
                rec[f"{lbl}_status"] = r["status"]
                rec[f"{lbl}_score"] = r["score"]
                rec[f"{lbl}_time_s"] = round(r["time_s"], 3)
                rec[f"{lbl}_pf_mb"] = round(r["pf_mb"], 2)
                rec[f"{lbl}_cf_mem_est"] = cf_mem_est
                if r["status"] != "OK":
                    print(f"   [WARN] {lbl} {meta['file']}: {r['status']} ({r.get('detail','')})")

            for i in range(1, len(versions)):
                p_lbl, c_lbl = versions[i - 1], versions[i]
                rec[f"delta_{p_lbl}_{c_lbl}"] = rec[f"{c_lbl}_score"] - rec[f"{p_lbl}_score"]

            if "v02" in versions and "v03" in versions:
                rec["mem_2d_regime"] = classify_2d_regime(rec["v02_cf_mem_est"], rec["v03_cf_mem_est"])
                rec["delta"] = rec["delta_v01_v02"] if "v01" in versions else 0.0

            records.append(rec)

            line = f"{meta['id']:>2} | {meta['file']:<28} | {meta.get('matrix_mode','-'):<13} | {meta['N']:>3} |"
            for lbl in versions:
                line += f" {rec[f'{lbl}_score']:>8.4f} |"
            for i in range(1, len(versions)):
                p_lbl, c_lbl = versions[i - 1], versions[i]
                line += f" {rec[f'delta_{p_lbl}_{c_lbl}']:>+7.3f} |"
            if "v02" in versions and "v03" in versions:
                line += f" {rec['v02_cf_mem_est']:>2}M {rec['v03_cf_mem_est']:>2}M | {rec['mem_2d_regime']}"
            print(line)

    # Family summary
    print("\n=== LOCAL GENERATED GROUP SUMMARY ===")
    by_fam: Dict[str, List[Dict]] = defaultdict(list)
    for r in records:
        by_fam[r["family"]].append(r)
    for fam in ["gain", "tight_budget", "risk", "dense_dag", "mixed"]:
        items = by_fam[fam]
        parts = [f"{fam:<13}"]
        for lbl in versions:
            sc = [x[f"{lbl}_score"] for x in items]
            parts.append(f"{lbl}={statistics.mean(sc):6.2f}")
        for i in range(1, len(versions)):
            p_lbl, c_lbl = versions[i - 1], versions[i]
            ds = [x[f"delta_{p_lbl}_{c_lbl}"] for x in items]
            parts.append(f"d({p_lbl}→{c_lbl})={sum(ds):+6.2f}")
        if "v02" in versions and "v03" in versions:
            m_pairs = [f"{x['v02_cf_mem_est']}/{x['v03_cf_mem_est']}" for x in items]
            parts.append(f"M2/M3={m_pairs}")
        print(" | ".join(parts))

    # Side-by-side calibration check across ALL versions
    print("\n=== SIDE-BY-SIDE CALIBRATION CHECK: LOCAL (25 GEN) vs CF (25 PRELIM) ===")
    rows: List[Tuple[str, str, str]] = []
    for lbl in versions:
        loc_sc = [r[f"{lbl}_score"] for r in records]
        cf_sub = cf_logs[lbl]
        cf_sc = [cf_sub.tests[t].score for t in sorted(cf_sub.tests)]
        rows.append((f"{lbl} Total Score", f"{sum(loc_sc):.2f}", f"{sum(cf_sc):.2f}"))
        rows.append(
            (
                f"{lbl} Mean / Std",
                f"{statistics.mean(loc_sc):.2f} / {statistics.stdev(loc_sc):.2f}",
                f"{statistics.mean(cf_sc):.2f} / {statistics.stdev(cf_sc):.2f}",
            )
        )
        rows.append(
            (
                f"{lbl} Min .. Max",
                f"{min(loc_sc):.2f} .. {max(loc_sc):.2f}",
                f"{min(cf_sc):.2f} .. {max(cf_sc):.2f}",
            )
        )

    for i in range(1, len(versions)):
        p_lbl, c_lbl = versions[i - 1], versions[i]
        loc_d = [r[f"delta_{p_lbl}_{c_lbl}"] for r in records]
        cf_p, cf_c = cf_logs[p_lbl], cf_logs[c_lbl]
        cf_d = [cf_c.tests[t].score - cf_p.tests[t].score for t in sorted(cf_p.tests)]
        rows.append((f"Net Δ({p_lbl}→{c_lbl})", f"{sum(loc_d):+.2f}", f"{sum(cf_d):+.2f}"))
        rows.append(
            (
                f"Avg / Med Δ({p_lbl}→{c_lbl})",
                f"{statistics.mean(loc_d):+.3f} / {statistics.median(loc_d):+.3f}",
                f"{statistics.mean(cf_d):+.3f} / {statistics.median(cf_d):+.3f}",
            )
        )
        rows.append(
            (
                f"Min .. Max Δ({p_lbl}→{c_lbl})",
                f"{min(loc_d):+.3f} .. {max(loc_d):+.3f}",
                f"{min(cf_d):+.3f} .. {max(cf_d):+.3f}",
            )
        )
        rows.append(
            (
                f"W / T / L ({p_lbl}→{c_lbl})",
                f"{sum(d > 1e-6 for d in loc_d)} / {sum(abs(d) <= 1e-6 for d in loc_d)} / {sum(d < -1e-6 for d in loc_d)}",
                f"{sum(d > 1e-6 for d in cf_d)} / {sum(abs(d) <= 1e-6 for d in cf_d)} / {sum(d < -1e-6 for d in cf_d)}",
            )
        )

    if "v02" in versions and "v03" in versions:
        reg_order = [
            "Compact (0M/0M)",
            "Med/Large-Loose (v03<=v02)",
            "XLarge-Loose (6-7M)",
            "Large-Pruned (v03>v02)",
        ]
        cf_v2, cf_v3 = cf_logs["v02"], cf_logs["v03"]
        cf_reg_tids: Dict[str, List[int]] = defaultdict(list)
        for t in sorted(cf_v2.tests):
            reg = classify_2d_regime(int(round(cf_v2.tests[t].mem_mb)), int(round(cf_v3.tests[t].mem_mb)))
            cf_reg_tids[reg].append(t)
        loc_reg_recs: Dict[str, List[Dict]] = defaultdict(list)
        for r in records:
            loc_reg_recs[r["mem_2d_regime"]].append(r)

        for reg in reg_order:
            l_items = loc_reg_recs[reg]
            c_tids = cf_reg_tids[reg]
            l_d23 = sum(x["delta_v02_v03"] for x in l_items) if l_items else 0.0
            c_d23 = sum(cf_v3.tests[t].score - cf_v2.tests[t].score for t in c_tids) if c_tids else 0.0
            rows.append(
                (
                    f"2D {reg} (cnt / Σd23)",
                    f"{len(l_items):>2} / {l_d23:+.2f}",
                    f"{len(c_tids):>2} / {c_d23:+.2f}",
                )
            )

    inv_str = ", ".join(str(sum(r[f"{lbl}_status"] != "OK" for r in records)) for lbl in versions)
    rows.append((f"Invalid / TLE ({','.join(versions)})", inv_str, ", ".join("0" for _ in versions)))

    print(f"{'Metric':<42} | {'Local 25 Gen':>22} | {'CF 25 Prelim':>22}")
    print("-" * 92)
    for k, loc_s, cf_s in rows:
        print(f"{k:<42} | {loc_s:>22} | {cf_s:>22}")

    out_json = Path(__file__).resolve().parent / "gen_vs_cf_validation.json"
    out_json.write_text(json.dumps(records, indent=2), encoding="utf-8")
    print(f"\n[OK] Saved full validation JSON -> {out_json}")


if __name__ == "__main__":
    main()
