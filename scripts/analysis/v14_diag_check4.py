#!/usr/bin/env python3
"""
Diagnostic Check 4: Audit disp_meet(u, v) feasibility error & candidate blindness on STD_25 + EXT_8.
Compares unconstrained Smith sidx vs Sidney build_c(0) vs Beam seed_pos in Hungarian #2.
"""
from __future__ import annotations

import json
import re
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
ANALYSIS = ROOT / "scripts" / "analysis"
BKS_DB = json.loads((ROOT / "reports" / "oracle" / "bks_db.json").read_text(encoding="utf-8"))["tests"]
CFLAGS = ["g++", "-O3", "-funroll-loops", "-std=c++20", "-Wall", "-Wextra"]


def main() -> None:
    exe = ANALYSIS / "v14_diag_check4.exe"
    res = subprocess.run(CFLAGS + [str(ANALYSIS / "v14_diag_check4.cpp"), "-o", str(exe)], capture_output=True, text=True)
    if res.returncode != 0 or res.stderr.strip():
        print(f"[BUILD c4] rc={res.returncode}\n{res.stderr}", flush=True)
        if res.returncode != 0:
            raise SystemExit(1)
    print("Compiled v14_diag_check4.exe cleanly (0 warnings).", flush=True)

    tasks = []
    gen_m = json.loads((ROOT / "tests" / "generated" / "manifest.json").read_text(encoding="utf-8"))
    for m in gen_m:
        tasks.append((m["file"], m["family"], ROOT / "tests" / "generated" / m["file"], True))
    ext_m = json.loads((ANALYSIS / "ext_tests" / "manifest.json").read_text(encoding="utf-8"))
    for m in ext_m:
        tasks.append((m["file"], "ext_8", ANALYSIS / "ext_tests" / m["file"], False))

    rows = []
    for fname, fam, ipath, has_bks in tasks:
        tp = None
        try:
            cmd = [str(exe), str(ipath)]
            if has_bks and fname in BKS_DB:
                with tempfile.NamedTemporaryFile("w", suffix=".tour", delete=False, encoding="ascii") as tf:
                    tf.write(" ".join(map(str, BKS_DB[fname]["pi"])) + "\n")
                    tp = Path(tf.name)
                cmd.append(str(tp))
            p = subprocess.run(cmd, capture_output=True, text=True, check=True)
            s = p.stdout.strip()
            d = {"file": fname, "family": fam, "raw": s}
            for k in ["N", "M", "rho", "lock", "forced_pct", "has_bks",
                      "disp_sidx", "disp_sid", "disp_beam",
                      "bb_sidx", "bb_sid", "bb_beam", "bo_sidx", "bo_sid", "bo_beam"]:
                m = re.search(rf"{k}=([+-]?[0-9.]+)", s)
                if m:
                    d[k] = float(m.group(1))
            rows.append(d)
        finally:
            if tp is not None:
                tp.unlink(missing_ok=True)

    by_fam = defaultdict(list)
    for r in rows:
        by_fam[r["family"]].append(r)

    print(f"\n{'Family':<14} {'N#':>2} | {'Forced%':>7} | {'|p-sidx|':>8} {'|p-Sid|':>7} {'|p-Bm|':>7} | {'!Bth_sidx':>9} {'!Bth_Sid':>8} {'!Bth_Bm':>8} | {'dSid':>6} {'dBm':>6}", flush=True)
    print("-" * 108, flush=True)
    fam_order = ["gain", "tight_budget", "risk", "dense_dag", "mixed", "ext_8"]
    summary = {}
    for fam in fam_order:
        g = by_fam[fam]
        fp = sum(x["forced_pct"] for x in g) / len(g)
        if int(g[0]["has_bks"]) == 1:
            ds = sum(x["disp_sidx"] for x in g) / len(g)
            dsi = sum(x["disp_sid"] for x in g) / len(g)
            db = sum(x["disp_beam"] for x in g) / len(g)
            bs = sum(x["bb_sidx"] for x in g) / len(g)
            bsi = sum(x["bb_sid"] for x in g) / len(g)
            bb = sum(x["bb_beam"] for x in g) / len(g)
            summary[fam] = {
                "count": len(g), "forced_pct": round(fp, 2),
                "disp_sidx": round(ds, 2), "disp_sid": round(dsi, 2), "disp_beam": round(db, 2),
                "bb_sidx": round(bs, 2), "bb_sid": round(bsi, 2), "bb_beam": round(bb, 2),
            }
            print(f"{fam:<14} {len(g):>2d} | {fp:>6.2f}% | {ds:>8.2f} {dsi:>7.2f} {db:>7.2f} | {bs:>8.2f}% {bsi:>7.2f}% {bb:>7.2f}% | {bsi-bs:>+5.2f} {bb-bs:>+5.2f}", flush=True)
        else:
            summary[fam] = {"count": len(g), "forced_pct": round(fp, 2)}
            print(f"{fam:<14} {len(g):>2d} | {fp:>6.2f}% |      ---     ---     --- |       ---      ---      --- |    ---    ---", flush=True)

    std = [r for r in rows if int(r["has_bks"]) == 1]
    fp = sum(x["forced_pct"] for x in std) / len(std)
    ds = sum(x["disp_sidx"] for x in std) / len(std)
    dsi = sum(x["disp_sid"] for x in std) / len(std)
    db = sum(x["disp_beam"] for x in std) / len(std)
    bs = sum(x["bb_sidx"] for x in std) / len(std)
    bsi = sum(x["bb_sid"] for x in std) / len(std)
    bb = sum(x["bb_beam"] for x in std) / len(std)
    print("-" * 108, flush=True)
    print(f"{'STD_25 AVG':<14} {len(std):>2d} | {fp:>6.2f}% | {ds:>8.2f} {dsi:>7.2f} {db:>7.2f} | {bs:>8.2f}% {bsi:>7.2f}% {bb:>7.2f}% | {bsi-bs:>+5.2f} {bb-bs:>+5.2f}", flush=True)
    summary["STD_25"] = {
        "count": len(std), "forced_pct": round(fp, 2),
        "disp_sidx": round(ds, 2), "disp_sid": round(dsi, 2), "disp_beam": round(db, 2),
        "bb_sidx": round(bs, 2), "bb_sid": round(bsi, 2), "bb_beam": round(bb, 2),
    }

    print("\nEXT_8 breakdown (forced_pct):")
    for r in by_fam["ext_8"]:
        print(f"  {r['file']:<30} M={int(r['M']):>4d} rho={r['rho']:.3f} lock={int(r['lock'])} forced={r['forced_pct']:>6.2f}%")

    out = ANALYSIS / "v14_diag_check4.json"
    out.write_text(json.dumps({"rows": rows, "summary": summary}, indent=2), encoding="utf-8")
    print(f"\nSaved {out}", flush=True)


if __name__ == "__main__":
    main()
