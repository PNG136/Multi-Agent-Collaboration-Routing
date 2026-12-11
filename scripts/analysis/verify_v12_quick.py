#!/usr/bin/env python3
"""Quick final check on submit/solution.cpp (v12): static + compile + 18 short tests + test_05_gain_n500."""
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "scripts" / "analysis"))
import verify_v12_full as vf  # type: ignore

SOL_CPP = ROOT / "submit" / "solution.cpp"
SOL_EXE = ROOT / "scripts" / "analysis" / ("v12_final_quick.exe" if os.name == "nt" else "v12_final_quick")


def main() -> None:
    raw = SOL_CPP.read_bytes()
    text = raw.decode("utf-8")
    sz = len(raw)
    pct = 100.0 * sz / 65535.0
    int128_hits = text.count("__int128")
    iw = text.find("#ifdef _WIN32")
    inm = text.find("#define NOMINMAX")
    iwh = text.find("#include <windows.h>")
    win_ok = 0 <= iw < inm < iwh

    res = subprocess.run(
        ["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", str(SOL_CPP), "-o", str(SOL_EXE)],
        capture_output=True,
        text=True,
    )
    warns = res.stderr.strip()
    print(f"Size={sz}/65535 ({pct:.2f}%) | __int128={int128_hits} | WinOrder={win_ok} | rc={res.returncode} | warns={'NONE' if not warns else warns}", flush=True)
    if res.returncode != 0 or warns or sz > 59000 or int128_hits != 0 or not win_ok:
        raise SystemExit(1)

    mini_tasks = [
        (ROOT / "tests" / "samples" / "sample1.in", "sample1.in", "samples"),
        (ROOT / "tests" / "samples" / "sample2.in", "sample2.in", "samples"),
    ]
    mini_manifest = json.loads((ROOT / "scripts" / "oracle" / "mini_tests" / "manifest.json").read_text(encoding="utf-8"))
    for m in mini_manifest:
        mini_tasks.append((ROOT / "scripts" / "oracle" / "mini_tests" / m["file"], m["file"], m["family"]))

    exact_hits = 0
    ok18 = 0
    for p, nm, fam in mini_tasks:
        r = vf.run_one_file(SOL_EXE, p, nm, fam)
        ex_pts = vf.EXACT_MINI[nm]["points"]
        if r["status"] == "OK":
            ok18 += 1
        if r["status"] == "OK" and abs(ex_pts - r["points"]) <= 1e-6:
            exact_hits += 1

    edge1_txt = "1 100 100000\n0 10 5 5\n0\n0\n0\n1 1\n"
    edge2_txt = (
        "5 100 1000000\n"
        "10 50 10 5\n20 100 20 5\n30 20 50 5\n40 10 100 5\n50 0 10 5\n"
        "0 50 10 10 10\n10 0 60 10 10\n10 10 0 70 10\n10 10 10 0 80\n90 10 10 10 0\n"
        "0 0.1 0.2 0.2 0.2\n0.2 0 0.1 0.2 0.2\n0.2 0.2 0 0.1 0.2\n0.2 0.2 0.2 0 0.1\n0.05 0.2 0.2 0.2 0\n"
        "0\n1 5\n1 5\n1 5\n1 5\n1 5\n"
    )
    for ename, etxt in [("edge_n1_q0_m0.in", edge1_txt), ("edge_n5_m0.in", edge2_txt)]:
        with tempfile.NamedTemporaryFile("w", suffix=".in", delete=False, encoding="ascii") as tf:
            tf.write(etxt)
            ep = Path(tf.name)
        try:
            r = vf.run_one_file(SOL_EXE, ep, ename, "edge")
            if r["status"] == "OK":
                ok18 += 1
            print(f"Edge {ename}: {r['status']} pts={r['points']:.4f} cpu={r['cpu_s']}s mb={r['peak_mb']}", flush=True)
        finally:
            ep.unlink(missing_ok=True)

    t05_path = ROOT / "tests" / "generated" / "test_05_gain_n500.in"
    r05 = vf.run_one_file(SOL_EXE, t05_path, "test_05_gain_n500.in", "gain")
    print(f"Short18: {ok18}/18 OK | ExactMini: {exact_hits}/16 | test_05_gain_n500: {r05['status']} pts={r05['points']:.4f} cpu={r05['cpu_s']}s mb={r05['peak_mb']}", flush=True)
    if ok18 != 18 or exact_hits != 16 or r05["status"] != "OK":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
