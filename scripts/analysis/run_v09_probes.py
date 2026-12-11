#!/usr/bin/env python3
"""Strict 1-worker sequential interleaved benchmarking for v09 Phase A/B probes."""
import argparse
import json
import subprocess
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
SCORER = ROOT / "tools" / "local_scorer.exe"
V06_EXE = ANALYSIS / "v09_ref_v06.exe"


def load_paths():
    bks = json.loads((ROOT / "reports" / "oracle" / "bks_db.json").read_text(encoding="utf-8"))["tests"]
    feats = {x["file"]: x for x in json.loads((ANALYSIS / "v08_probe0_features.json").read_text(encoding="utf-8"))}
    return bks, feats


def run_one(exe: Path, inp: Path):
    t0 = time.perf_counter()
    with open(inp, "rb") as f:
        res = subprocess.run([str(exe)], stdin=f, capture_output=True, timeout=25.0)
    wt = time.perf_counter() - t0
    if res.returncode != 0:
        raise RuntimeError(f"{exe.name} crashed on {inp.name} (rc={res.returncode}): {res.stderr.decode('utf-8', 'replace')}")
    stderr_txt = res.stderr.decode("utf-8", "replace")
    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False, encoding="ascii") as tf:
        tf.write(res.stdout.decode("ascii"))
        tmp = Path(tf.name)
    try:
        sc = subprocess.run([str(SCORER), str(inp), str(tmp)], capture_output=True, text=True)
        if sc.returncode != 0:
            raise RuntimeError(f"Scorer INVALID for {exe.name} on {inp.name}: {sc.stderr.strip()}")
        pts = float(sc.stdout.strip())
        detail = sc.stderr.strip()
    finally:
        tmp.unlink(missing_ok=True)
    return pts, wt, detail, stderr_txt


def run_interleaved(label: str, cand_exe: Path, test_list, bks, feats, out_json: Path, extra_subgroups=None):
    print(f"\n================ {label} (1-worker sequential interleaved) ================", flush=True)
    print(f"{'Test':<30} {'Fam':<12} {'N':>3} {'v06':>9} {'cand':>9} {'diff':>9} {'wt06':>5} {'wtC':>5} {'note'}", flush=True)
    rows = []
    for idx, nm in enumerate(test_list):
        ip = ROOT / bks[nm]["path"]
        fam = feats[nm]["family"]
        N = feats[nm]["N"]
        # Alternate run order on odd/even indices to eliminate any tiny thermal drift bias
        if idx % 2 == 0:
            p06, w06, d06, _ = run_one(V06_EXE, ip)
            pc, wc, dc, errc = run_one(cand_exe, ip)
        else:
            pc, wc, dc, errc = run_one(cand_exe, ip)
            p06, w06, d06, _ = run_one(V06_EXE, ip)
        diff = pc - p06
        note = " | ".join(ln.strip() for ln in errc.splitlines() if ln.strip())
        print(f"{nm:<30} {fam:<12} {N:>3} {p06:>9.4f} {pc:>9.4f} {diff:>+9.4f} {w06:>5.2f} {wc:>5.2f} {note}", flush=True)
        rows.append({
            "file": nm,
            "family": fam,
            "N": N,
            "awf": feats[nm]["avg_w_frac"],
            "rho_B": feats[nm]["rho_B"],
            "v06": p06,
            "cand": pc,
            "diff": diff,
            "bks": bks[nm]["points"],
            "wt06": round(w06, 3),
            "wt_cand": round(wc, 3),
            "note": note,
        })

    def summarize(title, sub):
        s06 = sum(r["v06"] for r in sub)
        sc = sum(r["cand"] for r in sub)
        w = sum(1 for r in sub if r["diff"] > 1e-9)
        l = sum(1 for r in sub if r["diff"] < -1e-9)
        t = len(sub) - w - l
        print(f"  {title:<28}: n={len(sub):2d}  v06={s06:9.4f}  cand={sc:9.4f}  diff={sc-s06:+8.4f}  ({w}W/{t}T/{l}L)", flush=True)
        return {"n": len(sub), "v06": s06, "cand": sc, "diff": sc - s06, "W": w, "T": t, "L": l}

    print("--- Summary ---", flush=True)
    summary = {"ALL": summarize("ALL", rows)}
    fams = []
    for r in rows:
        if r["family"] not in fams:
            fams.append(r["family"])
    for f in fams:
        summary[f"fam:{f}"] = summarize(f"family={f}", [r for r in rows if r["family"] == f])
    if extra_subgroups:
        for sg_name, pred in extra_subgroups:
            sub = [r for r in rows if pred(r)]
            if sub:
                summary[sg_name] = summarize(sg_name, sub)

    out_json.write_text(json.dumps({"label": label, "rows": rows, "summary": summary}, indent=2), encoding="utf-8")
    print(f"[Saved] {out_json}", flush=True)


def run_probe3(bks, feats):
    tests = [
        "test_18_dense_dag_n350.in",
        "test_20_dense_dag_n500.in",
        "test_08_tight_budget_n350.in",
        "test_09_tight_budget_n410.in",
        "stress_02_sparse_n350.in",
        "stress_03_sparse_n440.in",
        "stress_06_heavytail_n380.in",
        "test_03_gain_n360.in",
    ]
    ctrl_exe = ANALYSIS / "v09_m3_ctrl.exe"
    e2e_exe = ANALYSIS / "v09_m3_e2e.exe"

    print("\n================ PROBE 3A: CONTROLLED SAME-TOUR WDP (150ms cap, ZERO SA NOISE) ================", flush=True)
    ctrl_data = []
    for nm in tests:
        ip = ROOT / bks[nm]["path"]
        _, wt, _, err = run_one(ctrl_exe, ip)
        rec = {"file": nm, "family": feats[nm]["family"], "N": feats[nm]["N"], "awf": feats[nm]["avg_w_frac"], "cfgs": {}}
        print(f"\n[{nm}] fam={feats[nm]['family']} N={feats[nm]['N']} awf={feats[nm]['avg_w_frac']:.3f}", flush=True)
        for ln in err.splitlines():
            ln = ln.strip()
            if ln.startswith("WDP_BASE"):
                print(f"  {ln}", flush=True)
                rec["base"] = ln
            elif ln.startswith("WDP_CTRL"):
                print(f"  {ln}", flush=True)
                parts = ln.split()
                tag = parts[1]
                kv = {}
                for p in parts[2:]:
                    k, v = p.split("=")
                    kv[k] = float(v) if k in ("dpts", "ms") else int(v)
                rec["cfgs"][tag] = kv
        ctrl_data.append(rec)

    print("\n--- Controlled WDP Summary (8 tests, exact same starting tour per test) ---", flush=True)
    tags = ["WDP12_v06", "WDP13_s5", "WDP13_s6", "WDP14_s5", "WDP14_s6", "WDP14_adp"]
    ctrl_sum = {}
    for tg in tags:
        sd = sum(r["cfgs"][tg]["dpts"] for r in ctrl_data)
        si = sum(r["cfgs"][tg]["imps"] for r in ctrl_data)
        mm = max(r["cfgs"][tg]["ms"] for r in ctrl_data)
        am = sum(r["cfgs"][tg]["ms"] for r in ctrl_data) / len(ctrl_data)
        aw = sum(r["cfgs"][tg]["wins"] for r in ctrl_data) / len(ctrl_data)
        print(f"  {tg:<12}: sum_dpts={sd:+.6f}  total_imps={si:3d}  avg_ms={am:5.1f}  max_ms={mm:5.1f}  avg_wins={aw:5.1f}", flush=True)
        ctrl_sum[tg] = {"sum_dpts": sd, "total_imps": si, "avg_ms": am, "max_ms": mm, "avg_wins": aw}

    # Also run E2E interleaved
    e2e_json = ANALYSIS / "v09_probe3_e2e.json"
    run_interleaved(
        "PROBE 3B: E2E WDP14_adp vs v06 (WDP12)",
        e2e_exe,
        tests,
        bks,
        feats,
        e2e_json,
        extra_subgroups=[
            ("awf<0.25 (K=14)", lambda r: r["awf"] < 0.25),
            ("awf>=0.25 (K=13)", lambda r: r["awf"] >= 0.25),
        ],
    )
    out_ctrl = ANALYSIS / "v09_probe3_ctrl.json"
    out_ctrl.write_text(json.dumps({"rows": ctrl_data, "summary": ctrl_sum}, indent=2), encoding="utf-8")
    print(f"[Saved] {out_ctrl}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--probe", required=True, choices=["1", "2a", "2b", "3"])
    args = ap.parse_args()
    bks, feats = load_paths()

    if args.probe == "1":
        tests = [
            "test_01_gain_n185.in", "test_02_gain_n295.in", "test_03_gain_n360.in", "test_04_gain_n440.in", "test_05_gain_n500.in",
            "test_11_risk_n175.in", "test_12_risk_n300.in", "test_13_risk_n385.in", "test_14_risk_n460.in", "test_15_risk_n500.in",
            "test_21_mixed_n230.in", "test_22_mixed_n340.in", "test_23_mixed_n410.in", "test_24_mixed_n465.in", "test_25_mixed_n500.in",
        ]
        run_interleaved("PROBE 1: M1 (cand_w fix, K=14/10/8) vs v06", ANALYSIS / "v09_m1.exe", tests, bks, feats, ANALYSIS / "v09_probe1.json")

    elif args.probe == "2a":
        core11 = [
            "test_18_dense_dag_n350.in",
            "test_09_tight_budget_n410.in",
            "test_23_mixed_n410.in",
            "stress_06_heavytail_n380.in",
            "stress_01_sparse_n260.in",
            "stress_02_sparse_n350.in",
            "test_19_dense_dag_n430.in",
            "test_20_dense_dag_n500.in",
            "stress_07_heavytail_n450.in",
            "stress_03_sparse_n440.in",
            "stress_04_sparse_n500.in",
        ]
        bonus2 = ["test_16_dense_dag_n160.in", "test_17_dense_dag_n250.in"]
        core11_set = set(core11)
        run_interleaved(
            "PROBE 2A: Normalized Regime-2 vs v06",
            ANALYSIS / "v09_m2a.exe",
            core11 + bonus2,
            bks,
            feats,
            ANALYSIS / "v09_probe2a.json",
            extra_subgroups=[
                ("CORE_11 (N>=260)", lambda r: r["file"] in core11_set),
                ("N<=410 (MultiBasin+Xover)", lambda r: r["N"] <= 410 and r["file"] in core11_set),
                ("N>=420 (WideBeam+1xSA)", lambda r: r["N"] >= 420 and r["file"] in core11_set),
                ("ALL_N<=410 (incl 160,250)", lambda r: r["N"] <= 410),
            ],
        )

    elif args.probe == "2b":
        core10 = [
            "test_01_gain_n185.in", "test_02_gain_n295.in", "test_03_gain_n360.in", "test_04_gain_n440.in", "test_05_gain_n500.in",
            "test_21_mixed_n230.in", "test_22_mixed_n340.in", "test_23_mixed_n410.in", "test_24_mixed_n465.in", "test_25_mixed_n500.in",
        ]
        extra4 = [
            "test_06_tight_budget_n180.in",
            "test_08_tight_budget_n350.in",
            "test_14_risk_n460.in",
            "test_15_risk_n500.in",
        ]
        core10_set = set(core10)
        run_interleaved(
            "PROBE 2B: 3-Seed Sprint (3x80ms) vs v06",
            ANALYSIS / "v09_m2b.exe",
            core10 + extra4,
            bks,
            feats,
            ANALYSIS / "v09_probe2b.json",
            extra_subgroups=[
                ("CORE_10 (5 gain + 5 mixed)", lambda r: r["file"] in core10_set),
                ("LOOSE_9 (5 gain + 4 loose mix)", lambda r: r["file"] in core10_set and r["file"] != "test_23_mixed_n410.in"),
                ("EXTRA_4 (t06,t08,t14,t15)", lambda r: r["file"] not in core10_set),
            ],
        )

    elif args.probe == "3":
        run_probe3(bks, feats)


if __name__ == "__main__":
    main()
