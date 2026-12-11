#!/usr/bin/env python3
"""Compile solver (src/main.cpp or --bundled submit/solution.cpp) and benchmark all tests."""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

ROOT_DIR = Path(__file__).resolve().parent.parent
SAMPLES_DIR = ROOT_DIR / "tests" / "samples"
GENERATED_DIR = ROOT_DIR / "tests" / "generated"
MAIN_CPP = ROOT_DIR / "src" / "main.cpp"
BUNDLED_CPP = ROOT_DIR / "submit" / "solution.cpp"
SCORER_CPP = ROOT_DIR / "tools" / "local_scorer.cpp"
SCORER_EXE = ROOT_DIR / "tools" / ("local_scorer.exe" if os.name == "nt" else "local_scorer")

HARD_TIME_LIMIT_SEC = 5.0


def find_gpp() -> str:
    found = shutil.which("g++")
    if found:
        return found

    if os.name == "nt":
        try:
            import winreg

            for root, subkey in [
                (winreg.HKEY_CURRENT_USER, r"Environment"),
                (
                    winreg.HKEY_LOCAL_MACHINE,
                    r"SYSTEM\CurrentControlSet\Control\Session Manager\Environment",
                ),
            ]:
                try:
                    with winreg.OpenKey(root, subkey) as key:
                        val, _ = winreg.QueryValueEx(key, "Path")
                        for entry in val.split(";"):
                            entry = entry.strip()
                            if not entry:
                                continue
                            candidate = Path(entry) / "g++.exe"
                            if candidate.is_file():
                                os.environ["PATH"] = entry + os.pathsep + os.environ.get("PATH", "")
                                return str(candidate)
                except OSError:
                    pass
        except ImportError:
            pass

    raise RuntimeError("Could not locate 'g++' compiler in PATH or Windows Registry.")


def ensure_scorer_compiled(gpp: str) -> None:
    if SCORER_EXE.is_file() and SCORER_EXE.stat().st_mtime >= SCORER_CPP.stat().st_mtime:
        return
    cmd = [gpp, "-O2", "-std=c++17", "-Wall", "-Wextra", str(SCORER_CPP), "-o", str(SCORER_EXE)]
    if os.name == "nt":
        cmd.insert(3, "-static")
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        sys.stderr.write(f"[ERROR] Failed compiling {SCORER_CPP}:\n{res.stderr}\n")
        sys.exit(1)


def compile_solver(gpp: str, src_path: Path, exe_path: Path) -> None:
    if not src_path.is_file():
        sys.stderr.write(f"[ERROR] Solver source not found: {src_path}\n")
        sys.exit(1)
    cmd = [gpp, "-O2", "-std=c++17", "-Wall", "-Wextra", str(src_path), "-o", str(exe_path)]
    if os.name == "nt":
        cmd.insert(3, "-static")
    print(f"[BUILD] {' '.join(cmd)}")
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        sys.stderr.write(f"[ERROR] Solver compilation failed:\n{res.stderr}\n")
        sys.exit(1)
    if res.stderr.strip():
        sys.stderr.write(f"[WARN] Compiler diagnostics:\n{res.stderr}\n")


def fast_read_nm(in_path: Path) -> Tuple[int, int]:
    """Quickly parse N (first token) without loading full matrix into Python objects if manifest exists."""
    text = in_path.read_text(encoding="ascii")
    tokens = text.split()
    N = int(tokens[0])
    # Header (3) + N*4 + N*N + N*N = 3 + 4N + 2N^2 -> index of M
    m_idx = 3 + 4 * N + 2 * N * N
    M = int(tokens[m_idx]) if m_idx < len(tokens) else 0
    return N, M


def detect_group(in_path: Path, manifest_map: Dict[str, Dict]) -> str:
    if in_path.parent.resolve() == SAMPLES_DIR.resolve():
        return "samples"
    if in_path.name in manifest_map:
        return manifest_map[in_path.name]["family"]
    m = re.match(r"test_\d+_([a-z_]+)_n\d+\.in", in_path.name)
    return m.group(1) if m else "generated"


def collect_tests(filter_sub: Optional[str]) -> Tuple[List[Path], Dict[str, Dict]]:
    manifest_map: Dict[str, Dict] = {}
    manifest_file = GENERATED_DIR / "manifest.json"
    if manifest_file.is_file():
        for entry in json.loads(manifest_file.read_text(encoding="utf-8")):
            manifest_map[entry["file"]] = entry

    tests: List[Path] = []
    if SAMPLES_DIR.is_dir():
        tests.extend(sorted(SAMPLES_DIR.glob("*.in")))
    if GENERATED_DIR.is_dir():
        tests.extend(sorted(GENERATED_DIR.glob("*.in")))

    if filter_sub:
        tests = [p for p in tests if filter_sub.lower() in p.name.lower()]

    return tests, manifest_map


def run_single_test(solver_exe: Path, in_path: Path, tmp_dir: Path, time_limit: float) -> Dict:
    out_path = tmp_dir / f"{in_path.stem}.out"
    t0 = time.perf_counter()
    try:
        with in_path.open("rb") as fin, out_path.open("wb") as fout:
            proc = subprocess.run(
                [str(solver_exe)],
                stdin=fin,
                stdout=fout,
                stderr=subprocess.PIPE,
                timeout=time_limit,
            )
        elapsed = time.perf_counter() - t0
    except subprocess.TimeoutExpired:
        elapsed = time.perf_counter() - t0
        return {
            "status": "TLE",
            "score": 0.0,
            "time_sec": elapsed,
            "detail": f"Exceeded {time_limit:.2f}s limit",
        }

    if proc.returncode != 0:
        err_msg = proc.stderr.decode("utf-8", errors="replace").strip().splitlines()
        short_err = err_msg[0] if err_msg else f"Exit code {proc.returncode}"
        return {
            "status": "RTE",
            "score": 0.0,
            "time_sec": elapsed,
            "detail": short_err,
        }

    if elapsed > time_limit:
        return {
            "status": "TLE",
            "score": 0.0,
            "time_sec": elapsed,
            "detail": f"Elapsed {elapsed:.3f}s > {time_limit:.2f}s",
        }

    sc_res = subprocess.run(
        [str(SCORER_EXE), str(in_path), str(out_path)],
        capture_output=True,
        text=True,
    )
    if sc_res.returncode != 0:
        return {
            "status": "ERR",
            "score": 0.0,
            "time_sec": elapsed,
            "detail": sc_res.stderr.strip(),
        }

    stderr_line = sc_res.stderr.strip()
    if stderr_line.startswith("INVALID"):
        return {
            "status": "INVALID",
            "score": 0.0,
            "time_sec": elapsed,
            "detail": stderr_line,
        }

    score = float(sc_res.stdout.strip())
    # Extract concise diagnostic (Cost % and G, E)
    detail = stderr_line.replace("VALID | ", "")
    return {
        "status": "OK",
        "score": score,
        "time_sec": elapsed,
        "detail": detail,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Benchmark CF 2291A solver on samples and generated suite")
    parser.add_argument("--bundled", action="store_true", help="Compile and test submit/solution.cpp")
    parser.add_argument("--time-limit", type=float, default=HARD_TIME_LIMIT_SEC, help="Hard time limit (s)")
    parser.add_argument("--filter", type=str, default=None, help="Substring filter on test filenames")
    parser.add_argument("--json-out", type=Path, default=None, help="Optional JSON report output path")
    args = parser.parse_args()

    gpp = find_gpp()
    ensure_scorer_compiled(gpp)

    target_src = BUNDLED_CPP if args.bundled else MAIN_CPP
    mode_label = "BUNDLED (submit/solution.cpp)" if args.bundled else "MODULAR (src/main.cpp)"
    tests, manifest_map = collect_tests(args.filter)
    if not tests:
        sys.stderr.write("[ERROR] No test files found in tests/samples/ or tests/generated/.\n")
        sys.exit(1)

    suffix = ".exe" if os.name == "nt" else ""
    with tempfile.TemporaryDirectory() as tmpdir_str:
        tmp_dir = Path(tmpdir_str)
        solver_exe = tmp_dir / f"solver_bench{suffix}"
        compile_solver(gpp, target_src, solver_exe)

        # Warm-up binary load once on smallest test so Windows Defender first-exec latency doesn't distort Test 1
        try:
            with tests[0].open("rb") as fin, (tmp_dir / "warmup.out").open("wb") as fout:
                subprocess.run([str(solver_exe)], stdin=fin, stdout=fout, stderr=subprocess.DEVNULL, timeout=args.time_limit)
        except subprocess.TimeoutExpired:
            pass

        print(f"\n=== BENCHMARKING {mode_label} ({len(tests)} tests, Hard Limit = {args.time_limit:.2f}s) ===")
        header = f"{'#':>2} | {'Test Name':<34} | {'Group':<12} | {'N':>3} | {'M':>4} | {'Status':<7} | {'Score':>10} | {'Time(s)':>7}"
        print("-" * len(header))
        print(header)
        print("-" * len(header))

        records = []
        for idx, in_path in enumerate(tests, start=1):
            group = detect_group(in_path, manifest_map)
            if in_path.name in manifest_map:
                N = manifest_map[in_path.name]["N"]
                M = manifest_map[in_path.name]["M"]
            else:
                N, M = fast_read_nm(in_path)

            res = run_single_test(solver_exe, in_path, tmp_dir, args.time_limit)
            rec = {
                "index": idx,
                "file": in_path.name,
                "group": group,
                "N": N,
                "M": M,
                **res,
            }
            records.append(rec)
            print(
                f"{idx:>2} | {in_path.name:<34} | {group:<12} | {N:>3} | {M:>4} | "
                f"{rec['status']:<7} | {rec['score']:>10.4f} | {rec['time_sec']:>7.3f}"
            )
            if rec["status"] != "OK":
                print(f"     -> {rec['detail']}")

        print("-" * len(header))

    # Group statistics
    group_order = ["samples", "gain", "tight_budget", "risk", "dense_dag", "mixed"]
    grouped: Dict[str, List[Dict]] = defaultdict(list)
    for r in records:
        grouped[r["group"]].append(r)
    for g in grouped:
        if g not in group_order:
            group_order.append(g)

    print("\n=== GROUP SUMMARY ===")
    g_hdr = f"{'Group':<14} | {'Tests':>5} | {'OK':>3} | {'Inv/TLE':>7} | {'Avg Score':>10} | {'Min Score':>10} | {'Total Score':>12} | {'Max Time(s)':>11}"
    print("-" * len(g_hdr))
    print(g_hdr)
    print("-" * len(g_hdr))

    for g in group_order:
        items = grouped.get(g, [])
        if not items:
            continue
        cnt = len(items)
        ok_cnt = sum(1 for x in items if x["status"] == "OK")
        bad_cnt = cnt - ok_cnt
        scores = [x["score"] for x in items]
        times = [x["time_sec"] for x in items]
        print(
            f"{g:<14} | {cnt:>5} | {ok_cnt:>3} | {bad_cnt:>7} | "
            f"{sum(scores)/cnt:>10.4f} | {min(scores):>10.4f} | {sum(scores):>12.4f} | {max(times):>11.3f}"
        )
    print("-" * len(g_hdr))

    gen_records = [r for r in records if r["group"] != "samples"]
    total_bad = sum(1 for r in records if r["status"] != "OK")
    gen_bad = sum(1 for r in gen_records if r["status"] != "OK")

    print("\n=== OVERALL SUMMARY ===")
    if gen_records:
        gen_scores = [r["score"] for r in gen_records]
        gen_times = [r["time_sec"] for r in gen_records]
        print(
            f"Generated Suite ({len(gen_records)} tests): "
            f"Total = {sum(gen_scores):.4f} / {100*len(gen_records):.0f} | "
            f"Avg = {sum(gen_scores)/len(gen_records):.4f} | "
            f"Min = {min(gen_scores):.4f} | "
            f"Max Time = {max(gen_times):.3f}s | "
            f"Invalid/TLE = {gen_bad}"
        )
    all_scores = [r["score"] for r in records]
    all_times = [r["time_sec"] for r in records]
    print(
        f"All Tests       ({len(records)} tests): "
        f"Total = {sum(all_scores):.4f} / {100*len(records):.0f} | "
        f"Avg = {sum(all_scores)/len(records):.4f} | "
        f"Min = {min(all_scores):.4f} | "
        f"Max Time = {max(all_times):.3f}s | "
        f"Invalid/TLE = {total_bad}"
    )

    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(
            json.dumps(
                {
                    "mode": mode_label,
                    "records": records,
                    "total_invalid_tle": total_bad,
                    "generated_invalid_tle": gen_bad,
                },
                indent=2,
            ),
            encoding="utf-8",
        )

    if total_bad > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
