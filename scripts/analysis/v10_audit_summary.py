import json
from pathlib import Path

root = Path(__file__).resolve().parent.parent.parent
v06 = json.loads((root / "reports/oracle/diff_audit_v06.json").read_text(encoding="utf-8"))
v07 = json.loads((root / "reports/oracle/diff_audit_v07.json").read_text(encoding="utf-8"))
v09 = json.loads((root / "reports/oracle/diff_audit_v09.json").read_text(encoding="utf-8"))

print("=== SUITE SUMMARIES (v06 -> v07 -> v09) ===")
for s in ["STD_25", "STRESS_8", "ALL_33"]:
    a, b, c = v06["suite_summaries"][s], v07["suite_summaries"][s], v09["suite_summaries"][s]
    print(
        f"{s:8s}: cur={a['cur_sum']:.4f}->{b['cur_sum']:.4f}->{c['cur_sum']:.4f} "
        f"(dv06={c['cur_sum']-a['cur_sum']:+.4f}) | gap={a['gap_sum']:.4f}->{c['gap_sum']:.4f} "
        f"({c['pct_bks']:.3f}% BKS) | !Out={a['avg_blind_out_pct']:.2f}%->{c['avg_blind_out_pct']:.2f}% "
        f"| !Both={a['avg_blind_both_pct']:.2f}%->{c['avg_blind_both_pct']:.2f}% "
        f"| dlogG={a['avg_dlog_G']:+.5f}->{c['avg_dlog_G']:+.5f} "
        f"| dlogC={a['avg_dlog_Cost']:+.5f}->{c['avg_dlog_Cost']:+.5f} "
        f"| dlogE={a['avg_dlog_E']:+.5f}->{c['avg_dlog_E']:+.5f}"
    )

print("\n=== FAMILY SUMMARIES (v06 -> v09) ===")
for f in ["gain", "tight_budget", "risk", "dense_dag", "mixed", "sparse_path", "heavy_tail"]:
    a, c = v06["family_summaries"][f], v09["family_summaries"][f]
    print(
        f"{f:13s}: cur={a['cur_sum']:.4f}->{c['cur_sum']:.4f} (d={c['cur_sum']-a['cur_sum']:+.4f}) "
        f"| gap={a['gap_sum']:.4f}->{c['gap_sum']:.4f} ({c['pct_bks']:.3f}%) "
        f"| !Out={a['avg_blind_out_pct']:.2f}%->{c['avg_blind_out_pct']:.2f}% "
        f"| !Both={a['avg_blind_both_pct']:.2f}%->{c['avg_blind_both_pct']:.2f}% "
        f"| dlogG={a['avg_dlog_G']:+.5f}->{c['avg_dlog_G']:+.5f} "
        f"| dlogC={a['avg_dlog_Cost']:+.5f}->{c['avg_dlog_Cost']:+.5f} "
        f"| dlogE={a['avg_dlog_E']:+.5f}->{c['avg_dlog_E']:+.5f} "
        f"| sh={c['avg_shared_pct']:.1f}% maxK={c['avg_max_k']:.1f} disp={c['avg_mean_disp']:.2f} "
        f"| seedStd={c['avg_seed_std']:.4f} xover={c['sum_xover_gain']:.4f}"
    )

print("\n=== ALL 33 TESTS IN v09 (sorted by family, N) ===")
v06_map = {r["file"]: r for r in v06["rows"]}
for r in v09["rows"]:
    tr, bl, st = r["tradeoff"], r["blindness"], r["structure"]
    r6 = v06_map[r["file"]]
    d06 = r["cur_points"] - r6["cur_points"]
    print(
        f"{r['file']:28s} {r['family']:12s} N={r['N']:3d} cur={r['cur_points']:7.4f} "
        f"(dv06={d06:+.4f}) gap={r['gap_points']:.4f} !Out={bl['blind_out_pct']:5.2f}% "
        f"!Both={bl['blind_both_pct']:5.2f}% dG={tr['dlog_G']:+.5f} dC={tr['dlog_Cost']:+.5f} "
        f"dE={tr['dlog_E']:+.5f} sh={st['shared_pct']:5.1f}% maxK={st['max_k']:3d} "
        f"cuts={st['common_cuts']['num_common_cuts']:3d} disp={st['common_cuts']['mean_disp']:5.2f}"
    )
