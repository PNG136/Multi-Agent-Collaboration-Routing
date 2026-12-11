import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
TOUR_DIR = ROOT / "scripts" / "analysis" / "v14_tours"
META = json.load(open(TOUR_DIR / "meta.json"))

# Generate v12_seed2.cpp
s = (ROOT / "src" / "solver.hpp").read_text(encoding="utf-8")
s = s.replace('#include "input.hpp"', '#include "../../src/input.hpp"')
s = s.replace("0x20262291CAFEBEEFULL", "0x9988776655443322ULL")
s += '\n#include "../../src/output.hpp"\nint main(){ auto d=read_input(); write_output(solve(d)); return 0; }\n'
seed2_cpp = ROOT / "scripts" / "analysis" / "v12_seed2.cpp"
seed2_exe = ROOT / "scripts" / "analysis" / "v12_seed2.exe"
seed2_cpp.write_text(s, encoding="utf-8")
subprocess.run(["g++", "-O3", "-std=c++17", str(seed2_cpp), "-o", str(seed2_exe)], check=True)

diag_exe = ROOT / "scripts" / "analysis" / "v14_step0_diag.exe"
scorer = ROOT / "tools" / "local_scorer.exe"

for tag in ["t05_gain_n500", "t15_risk_n500", "t24_mixed_n465", "t20_dense_n500"]:
    in_path = ROOT / META[tag]["input"]
    tA = TOUR_DIR / f"{tag}_v12.out"
    tB = TOUR_DIR / f"{tag}_v12_s2.out"
    tBKS = TOUR_DIR / f"{tag}_bks.out"
    with open(in_path, "rb") as fin, open(tB, "wb") as fout:
        subprocess.run([str(seed2_exe)], stdin=fin, stdout=fout, check=True)
    scB = subprocess.run([str(scorer), str(in_path), str(tB)], capture_output=True, text=True)
    ptsB = float(scB.stdout.strip())
    ptsA = META[tag]["v12_pts"]
    res = subprocess.run([str(diag_exe), str(in_path), str(tA), str(tB), str(tBKS)], capture_output=True, text=True, check=True)
    print(f"\n=== {tag} | v12_s1={ptsA:.4f} | v12_s2={ptsB:.4f} | BKS={META[tag]['bks_pts']:.4f} ===")
    print(res.stdout.strip())
