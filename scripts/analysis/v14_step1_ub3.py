import json
import subprocess
import tempfile
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
V12 = ROOT / "scripts" / "analysis" / "v12_ref.exe"
UB3 = ROOT / "scripts" / "analysis" / "v14_fast_ub3.exe"
SCORER = ROOT / "tools" / "local_scorer.exe"

EXT_META = json.load(open(ROOT / "scripts" / "analysis" / "ext_tests" / "manifest.json"))
STD_META = json.load(open(ROOT / "scripts" / "analysis" / "v14_tours" / "meta.json"))

TESTS = []
for m in EXT_META:
    TESTS.append(("EXT", m["name"], m["path"], None))
for tag, m in STD_META.items():
    TESTS.append(("STD", tag, m["input"], m["bks_pts"]))

results = []
print(f"{'Group':5s} {'Test':28s} | {'N':>3s} {'M':>4s} {'rhoB':>5s} | {'v12':>7s} {'BKS':>7s} {'UB3':>7s} | {'v12/UB3':>7s} {'subt':>4s} {'lock':>4s}")
print("-" * 100)

for grp, name, rel_path, bks_pts in TESTS:
    in_path = ROOT / rel_path
    # 1. UB3
    ub_line = subprocess.run([str(UB3), str(in_path)], capture_output=True, text=True, check=True).stdout.strip()
    kv = dict(t.split("=", 1) for t in ub_line.split() if "=" in t)
    ub3_val = float(kv["UB3"])
    subt = int(kv["subt"])
    rho_b = float(kv["rho_B"])
    N = int(kv["N"])
    M = int(kv["M"])
    lock = int(kv["lock"])

    # 2. v12 (use cached 1-worker score for STD or run fresh for EXT)
    if grp == "STD":
        v12_pts = STD_META[name]["v12_pts"]
        detail = STD_META[name]["v12_detail"]
    else:
        tour_out = ROOT / "scripts" / "analysis" / "v14_tours" / f"{name}_v12.out"
        with open(in_path, "rb") as fin, open(tour_out, "wb") as fout:
            subprocess.run([str(V12)], stdin=fin, stdout=fout, check=True)
        sc = subprocess.run([str(SCORER), str(in_path), str(tour_out)], capture_output=True, text=True)
        v12_pts = float(sc.stdout.strip())
        detail = sc.stderr.strip()

    ratio = 100.0 * v12_pts / ub3_val
    bks_s = f"{bks_pts:7.3f}" if bks_pts is not None else "    ---"
    print(f"{grp:5s} {name:28s} | {N:3d} {M:4d} {rho_b:5.3f} | {v12_pts:7.3f} {bks_s} {ub3_val:7.3f} | {ratio:6.2f}% {subt:4d} {lock:4d}")
    results.append({
        "group": grp, "name": name, "path": rel_path, "N": N, "M": M, "rho_B": rho_b,
        "v12": v12_pts, "bks": bks_pts, "ub3": ub3_val, "ratio_pct": ratio,
        "subt": subt, "lock": lock, "detail": detail,
    })

out_p = ROOT / "scripts" / "analysis" / "v14_step1_ub3.json"
out_p.write_text(json.dumps(results, indent=2))
print("Saved", out_p)
