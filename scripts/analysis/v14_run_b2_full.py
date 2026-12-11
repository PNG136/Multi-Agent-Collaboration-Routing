import json
import subprocess

meta = json.load(open("scripts/analysis/v14_tours/meta.json"))
for start in ["v12", "bks"]:
    print(f"=== B2 full 0.5s (20000 cuts) | start={start} ===")
    tot = 0.0
    tot_bks = 0.0
    for tag, m in meta.items():
        p = subprocess.run(
            ["scripts/analysis/v14_arch_b.exe", m["input"], f"scripts/analysis/v14_tours/{tag}_{start}.out", "B2", "0.5", "20000"],
            capture_output=True, text=True,
        ).stdout.strip()
        kv = dict(t.split("=", 1) for t in p.split() if "=" in t)
        d = float(kv["delta"])
        dbks = float(kv["end"]) - m["bks_pts"]
        tot += d
        tot_bks += dbks
        print(f"  {tag:18s} | d={d:+.6f} vsBKS={dbks:+.6f} | jumps={kv['jumps']} cuts={kv['cuts']} ms/cut={kv['avg_ms_per_cut']} time={kv['time_ms']}ms")
    print(f"  TOTAL (6 tests)    | d={tot:+.6f} vsBKS={tot_bks:+.6f}")
