#!/usr/bin/env python3
"""
Giai doan A - Step 2: Benchmark v12 (-O3) vs V14_A (T3 + beam CPU-clock + Smith oid=3) vs V14_B (V14_A + refined Y2 in SA only).
- Compiles ALL binaries with: g++ -O3 -funroll-loops -std=c++20 -Wall -Wextra (64-bit, NO avx2)
- 100% 1-worker single-threaded interleaved on the 8 representative tests at Equal-Time 4.65s.
- Estimates exact minified bundle size (using scripts/bundle.py minifier in-memory) with & without selective_eject25.
- NEVER modifies src/ or submit/.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "analysis"))

import bundle as bundler
from v14_turbo_step1 import (
    ANALYSIS,
    SRC_SOLVER,
    TESTS_8,
    add_mips_instrumentation,
    apply_T3,
    build_variant,
    run_one,
)

BKS_DB = json.load(open(ROOT / "reports" / "oracle" / "bks_db.json"))["tests"]
BKS_KEY = {
    "t05_gain_n500": "test_05_gain_n500.in",
    "t15_risk_n500": "test_15_risk_n500.in",
    "t24_mixed_n465": "test_24_mixed_n465.in",
    "t10_tight_n500": "test_10_tight_budget_n500.in",
    "t20_dense_n500": "test_20_dense_dag_n500.in",
    "s04_sparse_n500": "stress_04_sparse_n500.in",
    "s08_heavytail_n500": "stress_08_heavytail_n500.in",
    "ext_04_anti_smith_n500": None,
}


def strip_selective_eject25(hpp_text: str) -> str:
    start_m = "    // ==================== Selective 2-Step Neighbor Ejection Chain (<= 25 ms, Tight/Heavy-Tail Gate) ===================="
    end_m = "        return false;\n    }\n};"
    i0 = hpp_text.index(start_m)
    i1 = hpp_text.index(end_m, i0) + len("        return false;\n    }\n")
    out = hpp_text[:i0] + hpp_text[i1:]
    call_line = "            if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);\n"
    assert call_line in out
    out = out.replace(call_line, "", 1)
    return out


def estimate_minified_bundle_bytes(solver_hpp_text: str) -> int:
    """Replicate scripts/bundle.py --minify in-memory without writing to src/ or submit/."""
    # Add #pragma GCC optimize("O3,unroll-loops") line (40 bytes) to reflect CF submission?
    # Report exact bundle.py --minify size first, and also note +pragma bytes.
    std_headers = set()
    sections = []
    for p in bundler.SRC_FILES:
        if p.name == "solver.hpp":
            # Write to temp string via same process_source_file logic
            import tempfile
            with tempfile.NamedTemporaryFile("w", suffix=".hpp", delete=False, encoding="utf-8") as tf:
                tf.write(solver_hpp_text)
                tmp_p = Path(tf.name)
            try:
                body = bundler.process_source_file(tmp_p, std_headers)
            finally:
                tmp_p.unlink(missing_ok=True)
        else:
            body = bundler.process_source_file(p, std_headers)
        sections.append((p.name, body))

    out_lines = [f"#include <{h}>" for h in sorted(std_headers)]
    for _, body in sections:
        out_lines.append(body)
    bundled_text = "\n".join(out_lines)
    bundled_text = bundler.strip_cpp_comments(bundled_text)
    minified_lines = [bundler.compact_code_line(ln) for ln in bundled_text.splitlines()]
    minified_lines = bundler.collapse_blank_lines(minified_lines, drop_all_blanks=True)
    bundled_text = "\n".join(minified_lines) + "\n"
    return len(bundled_text.replace("\r\n", "\n").encode("utf-8"))


def main() -> None:
    raw_v12 = SRC_SOLVER.read_text(encoding="utf-8")
    clean_v14a = apply_T3(raw_v12, with_smith_oid3=True, with_y2=False, fix_beam_clk=True)
    clean_v14b = apply_T3(raw_v12, with_smith_oid3=True, with_y2=True, fix_beam_clk=True)

    # Size estimates (clean code WITHOUT benchmark MIPS fprintf!)
    sz_v12 = estimate_minified_bundle_bytes(raw_v12)
    sz_v14a = estimate_minified_bundle_bytes(clean_v14a)
    sz_v14b = estimate_minified_bundle_bytes(clean_v14b)
    sz_v14b_noej = estimate_minified_bundle_bytes(strip_selective_eject25(clean_v14b))
    print(
        f"[SIZE --minify] v12={sz_v12} B | V14_A={sz_v14a} B (+{sz_v14a - sz_v12}) | "
        f"V14_B={sz_v14b} B (+{sz_v14b - sz_v12}) | V14_B_no_eject25={sz_v14b_noej} B ({sz_v14b_noej - sz_v14b:+d})",
        flush=True,
    )

    # Build instrumented binaries for MIPS + score measurement
    base_inst = add_mips_instrumentation(raw_v12)
    v14a_inst = apply_T3(base_inst, with_smith_oid3=True, with_y2=False, fix_beam_clk=True)
    v14b_inst = apply_T3(base_inst, with_smith_oid3=True, with_y2=True, fix_beam_clk=True)

    arms = ["v12", "V14_A", "V14_B"]
    exes = {
        "v12": build_variant("s2_v12", base_inst),
        "V14_A": build_variant("s2_V14_A", v14a_inst),
        "V14_B": build_variant("s2_V14_B", v14b_inst),
    }
    print("Compiled v12, V14_A, V14_B cleanly with g++ -O3 -funroll-loops -std=c++20 (0 warnings).", flush=True)

    print(
        f"\n{'Test':<22} | {'BKS 240s':>8} | {'v12 -O3':>8} {'MIPS':>6} | "
        f"{'V14_A':>8} {'dA':>7} {'MIPS':>6} | {'V14_B':>8} {'dB':>7} {'MIPS':>6}",
        flush=True,
    )
    print("-" * 116, flush=True)

    rows = []
    for idx, (tname, tpath) in enumerate(TESTS_8):
        order = arms[idx % len(arms):] + arms[:idx % len(arms)]
        res = {a: run_one(exes[a], tpath) for a in order}
        for a in arms:
            if not res[a]["ok"]:
                raise RuntimeError(f"INVALID on {tname} {a}: {res[a]}")
        bk_key = BKS_KEY[tname]
        bks = BKS_DB[bk_key]["points"] if bk_key else None
        r0, rA, rB = res["v12"], res["V14_A"], res["V14_B"]
        dA, dB = rA["pts"] - r0["pts"], rB["pts"] - r0["pts"]
        rows.append({"test": tname, "bks": bks, "runs": res, "dA": dA, "dB": dB})
        bks_s = f"{bks:8.4f}" if bks is not None else "     ---"
        m0 = "!" if (bks and r0["pts"] > bks + 1e-6) else " "
        mA = "!" if (bks and rA["pts"] > bks + 1e-6) else " "
        mB = "!" if (bks and rB["pts"] > bks + 1e-6) else " "
        print(
            f"{tname:<22} | {bks_s} | {r0['pts']:>8.4f}{m0}{r0['mips']:>5.2f} | "
            f"{rA['pts']:>8.4f}{mA}{dA:>+7.4f} {rA['mips']:>5.2f} | "
            f"{rB['pts']:>8.4f}{mB}{dB:>+7.4f} {rB['mips']:>5.2f}",
            flush=True,
        )

    print("-" * 116, flush=True)
    summary = {}
    base_pts = sum(r["runs"]["v12"]["pts"] for r in rows)
    base_mips = sum(r["runs"]["v12"]["mips"] for r in rows) / len(rows)
    for a in arms:
        s_pts = sum(r["runs"][a]["pts"] for r in rows)
        avg_mips = sum(r["runs"][a]["mips"] for r in rows) / len(rows)
        w = sum(1 for r in rows if r["runs"][a]["pts"] - r["runs"]["v12"]["pts"] > 1e-6)
        l = sum(1 for r in rows if r["runs"][a]["pts"] - r["runs"]["v12"]["pts"] < -1e-6)
        bks_breaks = [r["test"] for r in rows if r["bks"] is not None and r["runs"][a]["pts"] > r["bks"] + 1e-6]
        summary[a] = {
            "sum_pts": s_pts,
            "delta_pts": s_pts - base_pts,
            "avg_mips": avg_mips,
            "speedup": avg_mips / base_mips if base_mips > 0 else 0.0,
            "W": w,
            "L": l,
            "bks_breaks": bks_breaks,
        }
        print(
            f"{a:<6} | SUM={s_pts:.4f} (Delta={s_pts - base_pts:+.4f}) | "
            f"Avg MIPS={avg_mips:.2f} ({avg_mips / base_mips:.2f}x) | "
            f"W/L={w}/{l} | BKS breaks ({len(bks_breaks)}/7): {bks_breaks}",
            flush=True,
        )

    sizes = {
        "v12_min": sz_v12,
        "V14_A_min": sz_v14a,
        "V14_B_min": sz_v14b,
        "V14_B_no_eject25_min": sz_v14b_noej,
        "pragma_extra_bytes": len('#pragma GCC optimize("O3,unroll-loops")\n'),
    }
    out_json = ANALYSIS / "v14_turbo_step2_results.json"
    out_json.write_text(json.dumps({"rows": rows, "summary": summary, "sizes": sizes}, indent=2), encoding="utf-8")
    print(f"Saved {out_json}", flush=True)


if __name__ == "__main__":
    main()
