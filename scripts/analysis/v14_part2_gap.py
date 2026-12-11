import json
import math

bd = json.load(open("reports/bounds/20261210_2217_v09_bounds.json"))
bks = json.load(open("reports/oracle/bks_db.json"))["tests"]

print("=== Log-Gap Decomposition (BKS vs UB2 & UB3) ===")
items = bd.get("tests", bd.get("results", []))
for item in items:
    fn = item.get("file", item.get("name", ""))
    if fn in [
        "test_01_gain_n185.in", "test_11_risk_n175.in",
        "test_05_gain_n500.in", "test_15_risk_n500.in",
        "test_24_mixed_n465.in", "test_10_tight_budget_n500.in",
        "test_20_dense_dag_n500.in",
    ]:
        bk = bks[fn]
        Q = bk["Q"]
        G_ap = item["G_UB_AP"]
        E_ap = item["E_LB_AP"]
        C_lb = item["C_LB"]
        B = bk["B"]
        gap_G = math.log((Q + G_ap) / (Q + bk["G"]))
        gap_C = (bk["cost"] - C_lb) / B
        gap_E = 0.002 * (bk["E"] - E_ap)
        ub2 = item["UB2"]
        ub3 = item["UB3"]
        print(
            f"{fn:28s} | BKS={bk['points']:6.3f} UB3={ub3:6.3f} (BKS/UB3={100*bk['points']/ub3:5.2f}% subt={item['subtours_UB3']}) "
            f"| tot_gap_UB2={gap_G+gap_C+gap_E:.4f} [G={gap_G:.4f} C={gap_C:.4f} E={gap_E:.4f}] "
            f"| UB2->UB3={math.log(ub2/ub3):.4f}"
        )

print("\n=== Exact Mini (N=14..16) OPT vs UB3 ===")
em = json.load(open("reports/oracle/exact_mini.json"))
print("exact_mini keys:", list(em.keys())[:10])
rows = em.get("tests", em.get("results", []))
if isinstance(rows, dict):
    for k, v in list(rows.items())[:14]:
        print(" ", k, {kk: vv for kk, vv in v.items() if kk in ("N", "family", "opt_points", "points", "ub3", "ub_tight", "rho_B", "cost_ratio")})
elif isinstance(rows, list):
    for v in rows[:14]:
        print(" ", {kk: vv for kk, vv in v.items() if kk in ("file", "N", "family", "opt_points", "points", "ub3", "ub_tight", "rho_B")})
