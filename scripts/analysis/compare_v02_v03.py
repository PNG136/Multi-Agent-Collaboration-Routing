import json, statistics

v2 = {r["file"]: r for r in json.load(open("scripts/analysis/gen_vs_cf_validation.json"))}
v3m = {r["file"]: r for r in json.load(open("scripts/analysis/bench_v03_mod.json"))["records"]}
v3b = {r["file"]: r for r in json.load(open("scripts/analysis/bench_v03_bun.json"))["records"]}

print(f"{'File':<28} {'Grp':<12} | {'v02':>8} {'v03Mod':>8} {'v03Bun':>8} | {'dMod':>7} {'dBun':>7} | {'tBun':>5}")
print("-" * 98)
by_g = {}
t2 = tm = tb = 0.0
wb = lb = tb_ties = 0
for fn in sorted(v2.keys()):
    g = v2[fn]["family"]
    s2 = v2[fn]["v02_score"]
    sm = v3m[fn]["score"]
    sb = v3b[fn]["score"]
    dm = sm - s2
    db = sb - s2
    t2 += s2; tm += sm; tb += sb
    if db > 1e-6: wb += 1
    elif db < -1e-6: lb += 1
    else: tb_ties += 1
    by_g.setdefault(g, []).append((s2, sm, sb, dm, db))
    print(f"{fn:<28} {g:<12} | {s2:>8.4f} {sm:>8.4f} {sb:>8.4f} | {dm:>+7.4f} {db:>+7.4f} | {v3b[fn]['time_sec']:>5.3f}")

print("-" * 98)
for g in ["gain", "tight_budget", "risk", "dense_dag", "mixed"]:
    items = by_g[g]
    a2 = statistics.mean(x[0] for x in items)
    am = statistics.mean(x[1] for x in items)
    ab = statistics.mean(x[2] for x in items)
    print(f"{g:<14}: v02={a2:.4f} | mod={am:.4f} (d={am-a2:+.4f}, sum={sum(x[3] for x in items):+.4f}) | bun={ab:.4f} (d={ab-a2:+.4f}, sum={sum(x[4] for x in items):+.4f})")
print(f"TOTAL (25)    : v02={t2:.4f} | mod={tm:.4f} ({tm-t2:+.4f}) | bun={tb:.4f} ({tb-t2:+.4f}) | Bun wins={wb}, losses={lb}, ties={tb_ties}")
