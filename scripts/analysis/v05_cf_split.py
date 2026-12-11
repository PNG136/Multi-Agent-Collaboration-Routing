import json, re, pathlib

b3 = json.loads(pathlib.Path("scripts/analysis/bench_v03_fix_bun.json").read_text())["records"]
b4 = json.loads(pathlib.Path("scripts/analysis/bench_v04_clean_bun.json").read_text())["records"]
print("=== LOCAL v04_clean vs v03_fix by N ===")
s_lt, s_ge = 0.0, 0.0
for r3, r4 in zip(b3, b4):
    if r4["group"] == "samples":
        continue
    d = r4["score"] - r3["score"]
    if r4["N"] < 250:
        s_lt += d
    else:
        s_ge += d
    print(f"{r4['file']:<28} N={r4['N']:3d} v03_fix={r3['score']:7.4f} v04_clean={r4['score']:7.4f} d={d:+7.4f}")
print(f"Sum delta N<250 (5 tests): {s_lt:+.4f} | Sum delta N>=250 (20 tests): {s_ge:+.4f}")

def parse_cf(p):
    out = {}
    for l in pathlib.Path(p).read_text().splitlines():
        m = re.match(r"^#(\d+):\s+\S+\s+\[(\d+)ms,\s+(\d+)MB\]:\s+points\s+\S+\s+score\s+([0-9.]+)", l.strip())
        if m:
            out[int(m.group(1))] = (int(m.group(2)), int(m.group(3)), float(m.group(4)))
    return out

c3 = parse_cf("reports/cf_logs/sub_v03_fix_878.222.txt")
c4 = parse_cf("reports/cf_logs/sub_v04_clean_878.91.txt")
print("\n=== CF v04_clean vs v03_fix (Compact 0MB vs Larger) ===")
s0, s1 = 0.0, 0.0
for t in range(1, 26):
    t3, m3, sc3 = c3[t]
    t4, m4, sc4 = c4[t]
    d = sc4 - sc3
    if m4 == 0:
        s0 += d
    else:
        s1 += d
    print(f"#{t:2d}: mem={m4}MB t3={t3:4d}ms t4={t4:4d}ms | v03_fix={sc3:7.4f} v04={sc4:7.4f} d={d:+7.4f}")
print(f"Sum delta 0MB (7 tests): {s0:+.4f} | Sum delta >0MB (18 tests): {s1:+.4f}")
