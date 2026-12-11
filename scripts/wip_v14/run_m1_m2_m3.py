#!/usr/bin/env python3
"""1-worker sequential benchmark runner for v14 Global Architectures (M1, M2, M3)."""
import json, re, subprocess, sys, tempfile, time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
WIP = ROOT / "scripts" / "wip_v14"
TOURS = WIP / "v14_tours"
SCORER = ROOT / "tools" / "cf_local_scorer.exe"
OUT_JSON = ROOT / "reports" / "benchmarks" / "v14_m1_m2_m3_results.json"

M1_EXE = WIP / "m1_corridor.exe"
M2_EXE = WIP / "m2_beam.exe"
M3_EXE = WIP / "m3_reheat.exe"
V12_EXE = WIP / "v12_o3.exe"

TESTS = [
    ("probe_n64", ROOT / "tests" / "probes" / "scale_n64_rho75.in",
     TOURS / "probe_n64_v12.out", None, None),
    ("t05_gain_n500", ROOT / "tests" / "generated" / "test_05_gain_n500.in",
     TOURS / "t05_gain_n500_v12.out", TOURS / "t05_gain_n500_bks.out", 43.1087),
    ("t15_risk_n500", ROOT / "tests" / "generated" / "test_15_risk_n500.in",
     TOURS / "t15_risk_n500_v12.out", TOURS / "t15_risk_n500_bks.out", 34.3886),
    ("t24_mixed_n465", ROOT / "tests" / "generated" / "test_24_mixed_n465.in",
     TOURS / "t24_mixed_n465_v12.out", TOURS / "t24_mixed_n465_bks.out", 34.1809),
    ("t20_dense_n500", ROOT / "tests" / "generated" / "test_20_dense_dag_n500.in",
     TOURS / "t20_dense_n500_v12.out", TOURS / "t20_dense_n500_bks.out", 29.8655),
]

def score_tour(inst: Path, tour: Path):
    p = subprocess.run([str(SCORER), str(inst), str(tour)], capture_output=True, text=True)
    ok = (p.returncode == 0 and "valid: yes" in p.stdout)
    m = re.search(r"points:\s*([0-9.eE+-]+)", p.stdout)
    return ok, (float(m.group(1)) if (ok and m) else 0.0)

def run_v12(inst: Path, tmp_out: Path):
    t0 = time.perf_counter()
    with inst.open("rb") as fin, tmp_out.open("wb") as fout:
        p = subprocess.run([str(V12_EXE)], stdin=fin, stdout=fout, stderr=subprocess.DEVNULL, timeout=20.0)
    sec = time.perf_counter() - t0
    if p.returncode != 0:
        return {"ok": False, "pts": 0.0, "sec": sec}
    ok, pts = score_tour(inst, tmp_out)
    return {"ok": ok, "pts": pts, "sec": sec}

def parse_kv_or_json(txt: str):
    s = txt.strip()
    if not s:
        return {}
    for line in reversed(s.splitlines()):
        ls = line.strip()
        if ls.startswith("{") and ls.endswith("}"):
            try:
                return json.loads(ls)
            except Exception:
                pass
    d = {}
    for k, v in re.findall(r"([A-Za-z0-9_]+)\s*[:=]\s*([-+]?[0-9]+(?:\.[0-9]+)?(?:[eE][-+]?[0-9]+)?|true|false|yes|no)", s):
        vl = v.lower()
        if vl in ("true", "yes"):
            d[k] = True
        elif vl in ("false", "no"):
            d[k] = False
        else:
            try:
                d[k] = float(v)
            except Exception:
                d[k] = v
    return d

def pick_num(d: dict, keys, default=None):
    for k in keys:
        if k in d and isinstance(d[k], (int, float)):
            return float(d[k])
    return default

def run_cmd(cmd, timeout=180.0):
    t0 = time.perf_counter()
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    sec = time.perf_counter() - t0
    raw = (p.stdout or "").strip()
    err = (p.stderr or "").strip()
    parsed = parse_kv_or_json(raw + ("\n" + err if not raw else ""))
    return {"rc": p.returncode, "sec": sec, "raw": raw, "err": err, "parsed": parsed}

def main():
    for exe in (M1_EXE, M2_EXE, M3_EXE, V12_EXE, SCORER):
        if not exe.exists():
            print(f"[ERROR] Missing {exe}", file=sys.stderr)
            sys.exit(1)

    res = {"m1": [], "m2a": [], "m2b": [], "m3a": {}, "m3b": []}
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)

        # ---------------- M1: Warm-Start Corridor Beam ----------------
        print(">>> [1/3] Running M1 (Warm-Start Corridor Beam)...", file=sys.stderr, flush=True)
        for name, inst, t_v12, t_bks, bks_ref in TESTS:
            for src_tag, t_path in [("v12", t_v12), ("BKS", t_bks)]:
                if t_path is None or not t_path.exists():
                    continue
                ok0, pts0 = score_tour(inst, t_path)
                row = {"test": name, "src": src_tag, "pts0": pts0, "bks_ref": bks_ref}
                for cfg, r_cor, w in [("R12_W512", 12, 512), ("R18_W1024", 18, 1024)]:
                    sout = td / f"m1_{name}_{src_tag}_{cfg}.out"
                    r = run_cmd([str(M1_EXE), str(inst), str(t_path), str(r_cor), str(w), "2", str(sout)], timeout=120.0)
                    pts_sc = None
                    ok_sc = None
                    if sout.exists() and sout.stat().st_size > 0:
                        ok_sc, pts_sc = score_tour(inst, sout)
                    pts_p = pick_num(r["parsed"], ["final_pts", "pts_pol", "pol_pts", "pts1", "pts_after", "pts", "points", "score"])
                    pts_f = pts_sc if ok_sc else (pts_p if pts_p is not None else pts0)
                    ms = pick_num(r["parsed"], ["beam_ms", "total_beam_ms", "ms"], r["sec"] * 1000.0)
                    row[cfg] = {"pts": pts_f, "delta": pts_f - pts0, "ms": ms, "valid": ok_sc, "raw": r["raw"]}
                    print(f"  M1 {name} [{src_tag}] {cfg}: {pts0:.4f} -> {pts_f:.4f} ({pts_f-pts0:+.4f}, {ms:.0f}ms)", file=sys.stderr, flush=True)
                res["m1"].append(row)

        # ---------------- M2: Massive Fast C1 Beam ----------------
        print(">>> [2/3] Running M2a (Pure Beam) & M2b (Equal-Time 4.65s vs v12)...", file=sys.stderr, flush=True)
        for idx, (name, inst, _, _, bks_ref) in enumerate(TESTS):
            # M2a: W=512 and W=2048
            row_a = {"test": name, "bks_ref": bks_ref}
            for w in (512, 2048):
                r = run_cmd([str(M2_EXE), str(inst), "m2a", str(w)], timeout=120.0)
                pts = pick_num(r["parsed"], ["final_pts", "pts_wdp", "pol_pts", "pts", "points", "score"])
                ms = pick_num(r["parsed"], ["beam_ms", "total_ms", "ms"], r["sec"] * 1000.0)
                row_a[f"W{w}"] = {"pts": pts, "ms": ms, "sec": r["sec"], "raw": r["raw"]}
                print(f"  M2a {name} W={w}: {r['raw']}", file=sys.stderr, flush=True)
            res["m2a"].append(row_a)

            # M2b: Equal-Time 4.65s interleaved with v12_o3
            tmp_v12 = td / f"v12_m2_{name}.out"
            m2b_cmd = [str(M2_EXE), str(inst), "m2b", "1024", "1.20", "0.20"]
            if idx % 2 == 0:
                rv = run_v12(inst, tmp_v12)
                rm = run_cmd(m2b_cmd, timeout=30.0)
            else:
                rm = run_cmd(m2b_cmd, timeout=30.0)
                rv = run_v12(inst, tmp_v12)
            m_pts = pick_num(rm["parsed"], ["final_pts", "pts", "points", "score"])
            res["m2b"].append({
                "test": name, "bks_ref": bks_ref,
                "v12_pts": rv["pts"], "m2b_pts": m_pts,
                "delta": (m_pts - rv["pts"]) if m_pts is not None else None,
                "raw": rm["raw"]
            })
            print(f"  M2b {name}: v12={rv['pts']:.4f} | m2b={rm['raw']}", file=sys.stderr, flush=True)

        # ---------------- M3: probe_n64 Audit & Reheat SA ----------------
        print(">>> [3/3] Running M3a (probe_n64 20-start + Corridor W=2048) & M3b (4 N=500 tests)...", file=sys.stderr, flush=True)
        p64_inst = TESTS[0][1]
        ok64, pts64_v12 = score_tour(p64_inst, TESTS[0][2])
        p64_best = td / "p64_m3a_best.out"
        r3a = run_cmd([str(M3_EXE), str(p64_inst), "m3a", str(p64_best)], timeout=180.0)
        ok_m3a, pts_m3a = (score_tour(p64_inst, p64_best) if p64_best.exists() else (False, None))
        pts_m3a_cor = None
        raw_cor = ""
        if ok_m3a:
            p64_cor = td / "p64_m3a_cor.out"
            rcor = run_cmd([str(M1_EXE), str(p64_inst), str(p64_best), "18", "2048", "2", str(p64_cor)], timeout=120.0)
            raw_cor = rcor["raw"]
            if p64_cor.exists():
                ok_c, pts_c = score_tour(p64_inst, p64_cor)
                if ok_c:
                    pts_m3a_cor = pts_c
        res["m3a"] = {
            "v12_pts": pts64_v12, "m3a_pts": pts_m3a, "m3a_cor_pts": pts_m3a_cor,
            "raw_m3a": r3a["raw"], "raw_cor": raw_cor
        }
        print(f"  M3a probe_n64: v12={pts64_v12:.4f} | m3a={pts_m3a} | +cor2048={pts_m3a_cor} | raw={r3a['raw']}", file=sys.stderr, flush=True)

        for idx, (name, inst, _, _, bks_ref) in enumerate(TESTS[1:]):
            tmp_v12 = td / f"v12_m3_{name}.out"
            if idx % 2 == 0:
                rv = run_v12(inst, tmp_v12)
                rs = run_cmd([str(M3_EXE), str(inst), "m3_smooth"], timeout=30.0)
                rc = run_cmd([str(M3_EXE), str(inst), "m3_cyclic"], timeout=30.0)
            else:
                rc = run_cmd([str(M3_EXE), str(inst), "m3_cyclic"], timeout=30.0)
                rs = run_cmd([str(M3_EXE), str(inst), "m3_smooth"], timeout=30.0)
                rv = run_v12(inst, tmp_v12)
            ps = pick_num(rs["parsed"], ["final_pts", "pts", "points", "score"])
            pc = pick_num(rc["parsed"], ["final_pts", "pts", "points", "score"])
            res["m3b"].append({
                "test": name, "bks_ref": bks_ref, "v12_pts": rv["pts"],
                "smooth_pts": ps, "cyclic_pts": pc,
                "raw_smooth": rs["raw"], "raw_cyclic": rc["raw"]
            })
            print(f"  M3b {name}: v12={rv['pts']:.4f} | smooth={rs['raw']} | cyclic={rc['raw']}", file=sys.stderr, flush=True)

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(res, indent=2), encoding="utf-8")

    # ---------------- Print 3 Clean Markdown Tables ----------------
    def fmt(x): return f"{x:.4f}" if isinstance(x, (int, float)) else "N/A"
    def fmd(x): return f"{x:+.4f}" if isinstance(x, (int, float)) else "N/A"

    print("\n### Bảng 1 — M1: Warm-Start Corridor Beam (2 passes + polish)")
    print("| Test | Nền | Gốc | R12_W512 (Δ / ms) | R18_W1024 (Δ / ms) | Phá BKS? |")
    print("|---|---|---:|---|---|---|")
    for r in res["m1"]:
        c1, c2 = r["R12_W512"], r["R18_W1024"]
        best = max(c1["pts"], c2["pts"])
        bks_flag = "★BKS" if (r["bks_ref"] and best > r["bks_ref"] + 1e-6) else "—"
        print(f"| {r['test']} | {r['src']} | {fmt(r['pts0'])} | "
              f"{fmt(c1['pts'])} ({fmd(c1['delta'])} / {c1['ms']:.0f}ms) | "
              f"{fmt(c2['pts'])} ({fmd(c2['delta'])} / {c2['ms']:.0f}ms) | {bks_flag} |")

    print("\n### Bảng 2 — M2: Massive Fast C1 Beam (M2a Pure vs M2b Hybrid 4.65s)")
    print("| Test | BKS | v12 (-O3) | M2a W=512 (s) | M2a W=2048 (s) | M2b Hybrid 4.65s (Δ vs v12) |")
    print("|---|---:|---:|---|---|---|")
    for ra, rb in zip(res["m2a"], res["m2b"]):
        w5, w2 = ra["W512"], ra["W2048"]
        print(f"| {ra['test']} | {fmt(ra['bks_ref'])} | {fmt(rb['v12_pts'])} | "
              f"{fmt(w5['pts'])} ({w5['sec']:.2f}s) | {fmt(w2['pts'])} ({w2['sec']:.2f}s) | "
              f"{fmt(rb['m2b_pts'])} ({fmd(rb['delta'])}) |")

    print("\n### Bảng 3 — M3: Audit probe_n64 (M3a) & Reheat/Smooth SA 4.65s (M3b)")
    m3a = res["m3a"]
    print(f"- **M3a `probe_n64`:** `v12={fmt(m3a['v12_pts'])}` | `20-start High-T={fmt(m3a['m3a_pts'])}` | `+Corridor W2048={fmt(m3a['m3a_cor_pts'])}` (UB3=43.9591)\n")
    print("| Test | BKS | v12 (-O3) | M3_smooth (Δ) | M3_cyclic (Δ) |")
    print("|---|---:|---:|---|---|")
    for r in res["m3b"]:
        ds = (r["smooth_pts"] - r["v12_pts"]) if r["smooth_pts"] is not None else None
        dc = (r["cyclic_pts"] - r["v12_pts"]) if r["cyclic_pts"] is not None else None
        print(f"| {r['test']} | {fmt(r['bks_ref'])} | {fmt(r['v12_pts'])} | "
              f"{fmt(r['smooth_pts'])} ({fmd(ds)}) | {fmt(r['cyclic_pts'])} ({fmd(dc)}) |")

    print(f"\n[Saved full JSON + raw stdout to {OUT_JSON}]")

if __name__ == "__main__":
    main()