import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
TOUR_DIR = ROOT / "scripts" / "analysis" / "v14_tours"
META = json.load(open(TOUR_DIR / "meta.json"))

EXE_A = ROOT / "scripts" / "analysis" / "v14_arch_a.exe"
EXE_B = ROOT / "scripts" / "analysis" / "v14_arch_b.exe"
EXE_C = ROOT / "scripts" / "analysis" / "v14_arch_c.exe"

TARGETS = [
    "t05_gain_n500",
    "t15_risk_n500",
    "t24_mixed_n465",
    "t10_tight_n500",
    "t20_dense_n500",
    "s08_heavytail_n500",
]

def run_cmd(args):
    p = subprocess.run([str(a) for a in args], capture_output=True, text=True)
    if p.returncode != 0:
        print("ERROR:", args, p.stderr, file=sys.stderr)
    return p.stdout.strip()

def run_arch_a():
    print("\n" + "=" * 90)
    print("ARCHITECTURE A — Exact Independent-Slot & Pair-Slot Hungarian-LNS (2.0s)")
    print("=" * 90)
    out = {}
    for start in ["v12", "bks"]:
        for mode in ["single", "pair", "both"]:
            print(f"\n--- Arch A | start={start} | mode={mode} ---")
            key = f"{start}_{mode}"
            out[key] = {}
            sum_d05 = 0.0
            sum_d20 = 0.0
            sum_vs_bks = 0.0
            for tag in TARGETS:
                in_path = ROOT / META[tag]["input"]
                tour_path = TOUR_DIR / f"{tag}_{start}.out"
                line = run_cmd([EXE_A, in_path, tour_path, mode, "2.0"])
                bks_pts = META[tag]["bks_pts"]
                v12_pts = META[tag]["v12_pts"]
                # parse p05, p20
                kv = dict(tok.split("=", 1) for tok in line.split() if "=" in tok)
                p05 = float(kv["p05"])
                p20 = float(kv["p20"])
                d05 = p05 - (v12_pts if start == "v12" else bks_pts)
                d20 = p20 - (v12_pts if start == "v12" else bks_pts)
                d_bks = p20 - bks_pts
                sum_d05 += d05
                sum_d20 += d20
                sum_vs_bks += d_bks
                out[key][tag] = {
                    "raw": line, "p05": p05, "p20": p20,
                    "d_v12": p20 - v12_pts, "d_bks": d_bks, "kv": kv,
                }
                print(
                    f"  {tag:18s} | d05={d05:+.5f} d20={d20:+.5f} vsBKS={d_bks:+.5f} | "
                    f"jumps={kv['jumps']} iters={kv['iters']} avg_cyc={kv['avg_cyc']} max_cyc={kv['max_cyc']} ms/it={kv['avg_ms']}"
                )
            print(f"  TOTAL (6 tests)    | d05={sum_d05:+.5f} d20={sum_d20:+.5f} vsBKS={sum_vs_bks:+.5f}")
    return out

def run_arch_b():
    print("\n" + "=" * 90)
    print("ARCHITECTURE B — B1 Ejection Chain (1.0s, d<=14) & B2 Segment-Cut 10-Opt DP (0.5s, 100 cuts)")
    print("=" * 90)
    out = {}
    for mode, args_extra in [("B1", ["1.0"]), ("B2", ["0.5", "100"])]:
        for start in ["v12", "bks"]:
            print(f"\n--- Arch B | mode={mode} | start={start} ---")
            key = f"{mode}_{start}"
            out[key] = {}
            sum_d = 0.0
            sum_bks = 0.0
            for tag in TARGETS:
                in_path = ROOT / META[tag]["input"]
                tour_path = TOUR_DIR / f"{tag}_{start}.out"
                line = run_cmd([EXE_B, in_path, tour_path, mode] + args_extra)
                bks_pts = META[tag]["bks_pts"]
                v12_pts = META[tag]["v12_pts"]
                kv = dict(tok.split("=", 1) for tok in line.split() if "=" in tok)
                end_p = float(kv["end"])
                d_init = float(kv["delta"])
                d_bks = end_p - bks_pts
                sum_d += d_init
                sum_bks += d_bks
                out[key][tag] = {
                    "raw": line, "end": end_p, "d_init": d_init,
                    "d_v12": end_p - v12_pts, "d_bks": d_bks, "kv": kv,
                }
                if mode == "B1":
                    print(
                        f"  {tag:18s} | d_init={d_init:+.5f} vsBKS={d_bks:+.5f} | "
                        f"jumps={kv['jumps']} avg_d={kv['avg_d']} max_d={kv['max_d']} trees={kv['trees']} ms={kv['time_ms']}"
                    )
                else:
                    print(
                        f"  {tag:18s} | d_init={d_init:+.5f} vsBKS={d_bks:+.5f} | "
                        f"jumps={kv['jumps']} cuts={kv['cuts']} avg_K={kv['avg_K']} ms/cut={kv['avg_ms_per_cut']} ms={kv['time_ms']}"
                    )
            print(f"  TOTAL (6 tests)    | d_init={sum_d:+.5f} vsBKS={sum_bks:+.5f}")
    return out

def run_arch_c():
    print("\n" + "=" * 90)
    print("ARCHITECTURE C — C1 Dual-Potential Lookahead Beam & C2 Global AP Cycle-Patching")
    print("=" * 90)
    out = {}
    for tag in TARGETS:
        in_path = ROOT / META[tag]["input"]
        txt = run_cmd([EXE_C, in_path])
        print(f"\n--- {tag} (v12={META[tag]['v12_pts']:.4f}, BKS={META[tag]['bks_pts']:.4f}) ---")
        out[tag] = []
        for line in txt.splitlines():
            print("  " + line)
            kv = dict(tok.split("=", 1) for tok in line.split() if "=" in tok)
            out[tag].append(kv)
    return out

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    res_path = ROOT / "scripts" / "analysis" / "v14_arch_results.json"
    res = json.load(open(res_path)) if res_path.exists() else {}
    if which in ("all", "A"):
        res["A"] = run_arch_a()
    if which in ("all", "B"):
        res["B"] = run_arch_b()
    if which in ("all", "C"):
        res["C"] = run_arch_c()
    res_path.write_text(json.dumps(res, indent=2))
    print("\nSaved results to", res_path)
