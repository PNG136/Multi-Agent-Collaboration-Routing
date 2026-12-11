#!/usr/bin/env python3
"""Theoretical Upper-Bound & Log-Gap Mathematical Engine for CF 2291A (BOUNDS_SPEC.md)."""

from __future__ import annotations

import ctypes
import math
import os
import shutil
import subprocess
import time
from collections import deque
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

BOUNDS_DIR = Path(__file__).resolve().parent
LAP_CPP = BOUNDS_DIR / "lap_engine.cpp"
LAP_LIB = BOUNDS_DIR / ("lap_engine.dll" if os.name == "nt" else "liblap_engine.so")

_CACHED_LAP_LIB: Optional[ctypes.CDLL] = None
_USE_SCIPY: Optional[bool] = None


def find_gpp() -> str:
    found = shutil.which("g++")
    if found:
        return found
    if os.name == "nt":
        try:
            import winreg

            for root, subkey in [
                (winreg.HKEY_CURRENT_USER, r"Environment"),
                (
                    winreg.HKEY_LOCAL_MACHINE,
                    r"SYSTEM\CurrentControlSet\Control\Session Manager\Environment",
                ),
            ]:
                try:
                    with winreg.OpenKey(root, subkey) as key:
                        val, _ = winreg.QueryValueEx(key, "Path")
                        for entry in val.split(";"):
                            entry = entry.strip()
                            if not entry:
                                continue
                            cand = Path(entry) / "g++.exe"
                            if cand.is_file():
                                os.environ["PATH"] = entry + os.pathsep + os.environ.get("PATH", "")
                                return str(cand)
                except OSError:
                    pass
        except ImportError:
            pass
    raise RuntimeError("Could not locate g++ compiler to build lap_engine.")


def _get_lap_backend():
    """Return ('scipy', func) or ('cpp', ctypes_dll)."""
    global _CACHED_LAP_LIB, _USE_SCIPY
    if _USE_SCIPY is None:
        try:
            from scipy.optimize import linear_sum_assignment  # type: ignore

            _USE_SCIPY = True
            return ("scipy", linear_sum_assignment)
        except ImportError:
            _USE_SCIPY = False

    if _USE_SCIPY:
        from scipy.optimize import linear_sum_assignment  # type: ignore

        return ("scipy", linear_sum_assignment)

    if _CACHED_LAP_LIB is None:
        need_build = (not LAP_LIB.is_file()) or (LAP_LIB.stat().st_mtime < LAP_CPP.stat().st_mtime)
        if need_build:
            gpp = find_gpp()
            cmd = [gpp, "-O2", "-std=c++17", "-shared", "-Wall", "-Wextra", str(LAP_CPP), "-o", str(LAP_LIB)]
            if os.name == "nt":
                cmd.insert(4, "-static")
            else:
                cmd.insert(4, "-fPIC")
            res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode != 0:
                raise RuntimeError(f"Failed compiling {LAP_CPP}:\n{res.stderr}")

        lib = ctypes.CDLL(str(LAP_LIB))
        lib.solve_lap_min.argtypes = [
            ctypes.c_int,
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_int),
            ctypes.POINTER(ctypes.c_double),
        ]
        lib.solve_lap_min.restype = ctypes.c_int
        _CACHED_LAP_LIB = lib

    return ("cpp", _CACHED_LAP_LIB)


def solve_lap_min(cost_mat: np.ndarray, valid_mask: np.ndarray) -> Tuple[np.ndarray, float]:
    """Solve exact minimum-cost Linear Sum Assignment on an n x n matrix with forbidden-arc mask."""
    n = cost_mat.shape[0]
    valid_vals = cost_mat[valid_mask]
    max_abs = float(np.max(np.abs(valid_vals))) if valid_vals.size > 0 else 1.0
    big_m = (n + 2) * max(1.0, max_abs) * 10.0 + 1e4

    work = np.where(valid_mask, cost_mat, big_m).astype(np.float64, copy=True)
    work = np.ascontiguousarray(work, dtype=np.float64)

    backend, fn = _get_lap_backend()
    if backend == "scipy":
        row_ind, col_ind = fn(work)
        row_to_col = np.empty(n, dtype=np.int32)
        row_to_col[row_ind] = col_ind
    else:
        row_to_col = np.empty(n, dtype=np.int32)
        obj_c = ctypes.c_double(0.0)
        rc = fn.solve_lap_min(
            n,
            work.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            row_to_col.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            ctypes.byref(obj_c),
        )
        if rc != 0:
            raise RuntimeError(f"C++ lap_engine returned error code {rc}")

    # Verify zero forbidden arcs used
    rows = np.arange(n, dtype=np.int32)
    if not bool(np.all(valid_mask[rows, row_to_col])):
        bad = int(np.sum(~valid_mask[rows, row_to_col]))
        raise RuntimeError(f"LAP selected {bad} forbidden arc(s) — instance may have no feasible cycle cover.")

    exact_obj = float(np.sum(cost_mat[rows, row_to_col]))
    return row_to_col, exact_obj


def solve_lap_max(weight_mat: np.ndarray, valid_mask: np.ndarray) -> Tuple[np.ndarray, float]:
    """Solve exact maximum-weight Linear Sum Assignment on valid arcs."""
    row_to_col, min_obj = solve_lap_min(-weight_mat, valid_mask)
    return row_to_col, -min_obj


def count_subtours(row_to_col: np.ndarray) -> int:
    """Count cycles not containing dummy vertex 0 in a permutation of 0..N."""
    n = len(row_to_col)
    visited = [False] * n
    cycles = 0
    for start in range(n):
        if not visited[start]:
            cycles += 1
            cur = start
            while not visited[cur]:
                visited[cur] = True
                cur = int(row_to_col[cur])
    return max(0, cycles - 1)


@dataclass
class ProblemInstance:
    path: Path
    N: int
    L0: int
    B: int
    Q: np.ndarray          # shape (N+1,), float64, 1-based
    O: np.ndarray          # shape (N+1,), int64, 1-based
    p_in: np.ndarray       # shape (N+1,), int64, 1-based
    p_out: np.ndarray      # shape (N+1,), int64, 1-based
    S: np.ndarray          # shape (N+1, N+1), float64, 1-based (row/col 0 = 0)
    R: np.ndarray          # shape (N+1, N+1), float64, 1-based (row/col 0 = 0)
    M: int
    edges: List[Tuple[int, int]]
    l_orig: np.ndarray     # shape (N+1,), int32, 1-based
    r_orig: np.ndarray     # shape (N+1,), int32, 1-based

    @property
    def Q_sum(self) -> float:
        return float(np.sum(self.Q[1:]))

    @property
    def U(self) -> float:
        return self.Q_sum + 100.0 * (self.N - 1)


def parse_instance(path: Path) -> ProblemInstance:
    tokens = path.read_text(encoding="ascii").split()
    it = iter(tokens)
    N = int(next(it))
    L0 = int(next(it))
    B = int(next(it))

    Q = np.zeros(N + 1, dtype=np.float64)
    O = np.zeros(N + 1, dtype=np.int64)
    p_in = np.zeros(N + 1, dtype=np.int64)
    p_out = np.zeros(N + 1, dtype=np.int64)
    for i in range(1, N + 1):
        Q[i] = float(next(it))
        O[i] = int(next(it))
        p_in[i] = int(next(it))
        p_out[i] = int(next(it))

    S = np.zeros((N + 1, N + 1), dtype=np.float64)
    s_vals = np.fromiter((float(next(it)) for _ in range(N * N)), dtype=np.float64, count=N * N)
    S[1:, 1:] = s_vals.reshape((N, N))

    R = np.zeros((N + 1, N + 1), dtype=np.float64)
    r_vals = np.fromiter((float(next(it)) for _ in range(N * N)), dtype=np.float64, count=N * N)
    R[1:, 1:] = r_vals.reshape((N, N))

    M = int(next(it))
    edges: List[Tuple[int, int]] = []
    for _ in range(M):
        u = int(next(it))
        v = int(next(it))
        edges.append((u, v))

    l_orig = np.zeros(N + 1, dtype=np.int32)
    r_orig = np.zeros(N + 1, dtype=np.int32)
    for i in range(1, N + 1):
        l_orig[i] = int(next(it))
        r_orig[i] = int(next(it))

    return ProblemInstance(
        path=path,
        N=N,
        L0=L0,
        B=B,
        Q=Q,
        O=O,
        p_in=p_in,
        p_out=p_out,
        S=S,
        R=R,
        M=M,
        edges=edges,
        l_orig=l_orig,
        r_orig=r_orig,
    )


def evaluate_permutation_exact(inst: ProblemInstance, pi_1based: List[int]) -> Dict:
    """Exact verification & scoring of a permutation (list of length N with agents 1..N)."""
    N = inst.N
    assert len(pi_1based) == N, f"Expected length {N}, got {len(pi_1based)}"
    pos = [0] * (N + 1)
    for k, a in enumerate(pi_1based, start=1):
        assert 1 <= a <= N and pos[a] == 0, f"Invalid permutation entry {a}"
        pos[a] = k
        assert inst.l_orig[a] <= k <= inst.r_orig[a], f"Interval violated for agent {a}"
    for u, v in inst.edges:
        assert pos[u] < pos[v], f"DAG edge {u}->{v} violated"

    t_curr = int(inst.L0)
    total_cost = 0
    for a in pi_1based:
        total_cost += int(inst.p_in[a]) * t_curr + int(inst.p_out[a]) * int(inst.O[a])
        t_curr += int(inst.O[a])
    assert total_cost <= inst.B, f"Budget violated: Cost={total_cost} > B={inst.B}"

    G = 0.0
    E = 0.0
    for k in range(N - 1):
        u = pi_1based[k]
        v = pi_1based[k + 1]
        G += float(inst.S[u, v])
        E += float(inst.R[u, v])

    Q_sum = inst.Q_sum
    U = inst.U
    qual = ((Q_sum + G) / U) if U > 0.0 else 1.0
    points = 100.0 * qual * math.exp(-total_cost / float(inst.B)) * math.exp(-0.002 * E)
    return {
        "points": points,
        "G": G,
        "E": E,
        "cost": total_cost,
        "Q": Q_sum,
        "U": U,
    }


def compute_problem_bounds(inst: ProblemInstance) -> Dict:
    """Compute Preprocessing, Theorem 1 (C_LB), Theorem 2 (UB1, UB2), Theorem 3 (UB3, UB_tight)."""
    t0 = time.perf_counter()
    N = inst.N
    Q_sum = inst.Q_sum
    U = inst.U

    # 1. Build DAG & Topological Sort
    adj: List[List[int]] = [[] for _ in range(N + 1)]
    in_deg = [0] * (N + 1)
    for u, v in inst.edges:
        adj[u].append(v)
        in_deg[v] += 1

    dq = deque(i for i in range(1, N + 1) if in_deg[i] == 0)
    topo: List[int] = []
    while dq:
        u = dq.popleft()
        topo.append(u)
        for v in adj[u]:
            in_deg[v] -= 1
            if in_deg[v] == 0:
                dq.append(v)
    if len(topo) != N:
        raise RuntimeError(f"Precedence graph in {inst.path.name} is not a DAG!")

    # Transitive closure using Python arbitrary-precision bitmasks (instant for N <= 500)
    anc_mask = [0] * (N + 1)
    desc_mask = [0] * (N + 1)
    for u in topo:
        bit_u = 1 << u
        au = anc_mask[u]
        for v in adj[u]:
            anc_mask[v] |= bit_u | au
    for u in reversed(topo):
        bit_u = 1 << u
        du = desc_mask[u]
        for v in adj[u]:
            desc_mask[u] |= (1 << v) | desc_mask[v]

    # 2. Domain Propagation to fixed point (DAG + Cardinality + Prefix/Suffix Hall)
    l_arr = inst.l_orig.copy()
    r_arr = inst.r_orig.copy()
    for i in range(1, N + 1):
        l_arr[i] = max(1, int(l_arr[i]), anc_mask[i].bit_count() + 1)
        r_arr[i] = min(N, int(r_arr[i]), N - desc_mask[i].bit_count())

    changed = True
    iters = 0
    while changed and iters < N + 5:
        changed = False
        iters += 1
        for u in topo:
            lu = int(l_arr[u])
            for v in adj[u]:
                if lu + 1 > l_arr[v]:
                    l_arr[v] = lu + 1
                    changed = True
        for u in reversed(topo):
            ru = int(r_arr[u])
            for v in adj[u]:
                cand = int(r_arr[v]) - 1
                if cand < ru:
                    ru = cand
            if ru < r_arr[u]:
                r_arr[u] = ru
                changed = True

        # Prefix Hall
        cnt_r = np.bincount(r_arr[1:], minlength=N + 1)
        cum = 0
        for p in range(1, N):
            cum += int(cnt_r[p])
            if cum == p:
                mask = (r_arr[1:] > p) & (l_arr[1:] <= p)
                if np.any(mask):
                    l_arr[1:][mask] = p + 1
                    changed = True

        # Suffix Hall
        cnt_l = np.bincount(l_arr[1:], minlength=N + 1)
        cum = 0
        for p in range(N, 1, -1):
            cum += int(cnt_l[p])
            if cum == N - p + 1:
                mask = (l_arr[1:] < p) & (r_arr[1:] >= p)
                if np.any(mask):
                    r_arr[1:][mask] = p - 1
                    changed = True

    if bool(np.any(l_arr[1:] > r_arr[1:])):
        raise RuntimeError(f"Empty domain after propagation on {inst.path.name}")

    avg_w_before = float(np.mean(inst.r_orig[1:] - inst.l_orig[1:] + 1))
    avg_w_after = float(np.mean(r_arr[1:] - l_arr[1:] + 1))
    pinned_nodes = int(np.sum(l_arr[1:] == r_arr[1:]))
    tighten_pct = 100.0 * (1.0 - avg_w_after / avg_w_before) if avg_w_before > 0 else 0.0

    # 3. Forced Precedence Matrix (N+1 x N+1) & Valid Direct Transition Set A (with dummy 0)
    # forced[i, j] == True iff i MUST precede j (i in anc[j] OR r[i] < l[j])
    desc_bool = np.zeros((N + 1, N + 1), dtype=bool)
    for i in range(1, N + 1):
        dm = desc_mask[i]
        while dm:
            lsb = dm & -dm
            j = lsb.bit_length() - 1
            desc_bool[i, j] = True
            dm ^= lsb
    anc_bool = desc_bool.T

    # Interval forced order: r[i] < l[j]
    r_col = r_arr[:, None]
    l_row = l_arr[None, :]
    forced = desc_bool | (r_col < l_row)
    forced[0, :] = False
    forced[:, 0] = False
    np.fill_diagonal(forced, False)

    # Valid transition mask A_0 of shape (N+1, N+1)
    # Conditions on 1..N x 1..N:
    #   (1) i != j
    #   (2) j not in anc[i]  (i.e. not desc_bool[j, i], and in fact not forced[j, i])
    #   (3) desc[i] & anc[j] == empty
    #   (4) max(l[i] + 1, l[j]) <= min(r[i] + 1, r[j])
    valid_real = np.zeros((N + 1, N + 1), dtype=bool)
    if N >= 2:
        # Vectorized condition (1), (2), (4)
        l_i1 = l_arr[1:, None] + 1
        r_i1 = r_arr[1:, None] + 1
        l_j = l_arr[None, 1:]
        r_j = r_arr[None, 1:]
        cond4 = np.maximum(l_i1, l_j) <= np.minimum(r_i1, r_j)
        cond2 = ~anc_bool[1:, 1:]  # j not in anc[i] (since anc_bool[i, j] = desc_bool[j, i])
        # Wait: anc_bool = desc_bool.T -> anc_bool[i, j] = desc_bool[j, i] = (j in anc[i])!
        sub_valid = cond4 & cond2
        np.fill_diagonal(sub_valid, False)

        # Condition (3): (desc_mask[i] & anc_mask[j]) == 0
        # Only check pairs still True in sub_valid for speed
        ii, jj = np.nonzero(sub_valid)
        for idx_k in range(len(ii)):
            i = int(ii[idx_k]) + 1
            j = int(jj[idx_k]) + 1
            if (desc_mask[i] & anc_mask[j]) != 0:
                sub_valid[i - 1, j - 1] = False

        valid_real[1:, 1:] = sub_valid

    valid_mask = valid_real.copy()
    valid_mask[0, 1:] = (l_arr[1:] == 1)
    valid_mask[1:, 0] = (r_arr[1:] == N)
    valid_mask[0, 0] = False

    total_possible_arcs = N * (N - 1)
    valid_arc_count = int(np.sum(valid_real))
    pruned_arc_pct = (
        100.0 * (1.0 - valid_arc_count / total_possible_arcs) if total_possible_arcs > 0 else 0.0
    )

    # 4. Theorem 1: Tight Cost Lower Bound C_LB (exact arbitrary-precision Python int)
    c_const = int(inst.L0) * int(np.sum(inst.p_in[1:])) + int(np.sum(inst.p_out[1:] * inst.O[1:]))
    O_mat = inst.O[1:, None]       # shape (N, 1)
    pin_mat = inst.p_in[None, 1:]  # shape (1, N)
    pair_cost_uv = O_mat * pin_mat  # pair_cost_uv[u-1, v-1] = O[u] * p_in[v]
    pair_cost_vu = pair_cost_uv.T

    # Upper triangle (1 <= u < v <= N)
    iu, iv = np.triu_indices(N, k=1)
    f_uv = forced[1:, 1:][iu, iv]
    f_vu = forced[1:, 1:][iv, iu]
    c_uv = pair_cost_uv[iu, iv]
    c_vu = pair_cost_vu[iu, iv]
    contrib = np.where(f_uv, c_uv, np.where(f_vu, c_vu, np.minimum(c_uv, c_vu)))
    c_lb = c_const + int(np.sum(contrib, dtype=np.int64))
    c_lb_ratio = float(c_lb) / float(inst.B)

    # Trivial special case N == 1
    if N == 1:
        qual = 1.0 if U == 0.0 else (Q_sum / U)
        ub_val = 100.0 * qual * math.exp(-c_lb / float(inst.B))
        elapsed = time.perf_counter() - t0
        return {
            "N": N,
            "M": inst.M,
            "Q_sum": Q_sum,
            "U": U,
            "B": int(inst.B),
            "C_LB": c_lb,
            "C_LB_over_B": c_lb_ratio,
            "avg_width_before": avg_w_before,
            "avg_width_after": avg_w_after,
            "tightening_pct": tighten_pct,
            "pinned_nodes": pinned_nodes,
            "valid_arcs": valid_arc_count,
            "pruned_arcs_pct": pruned_arc_pct,
            "G_UB1": 0.0,
            "E_LB1": 0.0,
            "UB1": ub_val,
            "G_UB_AP": 0.0,
            "E_LB_AP": 0.0,
            "UB2": ub_val,
            "x0_opt": max(Q_sum, 1e-6),
            "UB3": ub_val,
            "UB_tight": ub_val,
            "subtours_UB3": 0,
            "subtours_G_AP": 0,
            "subtours_E_AP": 0,
            "compute_time_sec": elapsed,
        }

    # 5. Theorem 2A: Fast O(N^2) Bound UB1
    S_valid = np.where(valid_mask, inst.S, -1.0)
    max_out_S = np.max(S_valid[1:, :], axis=1)  # shape (N,), >= 0 since feasible
    max_in_S = np.max(S_valid[:, 1:], axis=0)   # shape (N,), >= 0 since feasible
    end_nodes = r_arr[1:] == N
    start_nodes = l_arr[1:] == 1
    g_ub1_out = float(np.sum(max_out_S) - np.min(max_out_S[end_nodes]))
    g_ub1_in = float(np.sum(max_in_S) - np.min(max_in_S[start_nodes]))
    g_ub1 = min(100.0 * (N - 1), g_ub1_out, g_ub1_in)

    # Risk lower bound E_LB1 on real arcs A (excluding dummy 0)
    R_real_valid = np.where(valid_real[1:, 1:], inst.R[1:, 1:], np.inf)
    has_out_real = np.any(valid_real[1:, 1:], axis=1)
    has_in_real = np.any(valid_real[1:, 1:], axis=0)
    min_out_R = np.where(has_out_real, np.min(R_real_valid, axis=1), 0.0)
    min_in_R = np.where(has_in_real, np.min(R_real_valid, axis=0), 0.0)
    e_lb1_out = float(np.sum(min_out_R) - np.max(min_out_R[end_nodes]))
    e_lb1_in = float(np.sum(min_in_R) - np.max(min_in_R[start_nodes]))
    e_lb1 = max(0.0, e_lb1_out, e_lb1_in)

    qual1 = ((Q_sum + g_ub1) / U) if U > 0.0 else 1.0
    ub1 = 100.0 * qual1 * math.exp(-c_lb_ratio) * math.exp(-0.002 * e_lb1)

    # 6. Theorem 2B: Decoupled Assignment Bound UB2 (O(N^3))
    assign_G, g_ub_ap = solve_lap_max(inst.S, valid_mask)
    assign_E, e_lb_ap = solve_lap_min(inst.R, valid_mask)
    g_ub_ap = min(g_ub_ap, 100.0 * (N - 1))
    e_lb_ap = max(0.0, e_lb_ap)
    subtours_G = count_subtours(assign_G)
    subtours_E = count_subtours(assign_E)

    qual2 = ((Q_sum + g_ub_ap) / U) if U > 0.0 else 1.0
    ub2 = 100.0 * qual2 * math.exp(-c_lb_ratio) * math.exp(-0.002 * e_lb_ap)

    # 7. Theorem 3: Joint 3-Objective Upper Bound UB3 via Golden-Section Search in t = 1 / x0
    # Delta_c(i, j) = 0 if forced[i, j], else max(0, O[i]*p_in[j] - O[j]*p_in[i])
    delta_c = np.zeros((N + 1, N + 1), dtype=np.float64)
    raw_dc = np.maximum(0, pair_cost_uv - pair_cost_vu).astype(np.float64)
    # Zero out forced edges
    raw_dc[forced[1:, 1:]] = 0.0
    # Cap normalized delta_c/B at 50.0 to preserve IEEE-754 precision (still a valid lower bound on Delta_c/B!)
    dc_over_B = np.minimum(raw_dc / float(inst.B), 50.0)
    delta_c[1:, 1:] = dc_over_B

    base_const_mat = -0.002 * inst.R - delta_c  # independent of t = 1/x0!
    base_const_mat[0, :] = 0.0
    base_const_mat[:, 0] = 0.0

    def eval_ub3_at_t(t_val: float) -> Tuple[float, np.ndarray]:
        x0 = 1.0 / t_val
        w_mat = t_val * inst.S + base_const_mat
        assign, m_val = solve_lap_max(w_mat, valid_mask)
        log_val = math.log(x0) - 1.0 + Q_sum * t_val - c_lb_ratio + m_val
        ub3_val = (100.0 / U) * math.exp(log_val)
        return ub3_val, assign

    if U <= 0.0 or (Q_sum + g_ub_ap) <= 1e-12:
        ub3 = ub2
        x0_opt = max(Q_sum, 1e-6)
        subtours_ub3 = subtours_G
    else:
        # Strict convexity in t = 1/x0 on [t_lo, t_hi]
        x_hi = Q_sum + g_ub_ap
        x_lo = max(Q_sum, 1e-3, 1e-3 * x_hi)
        t_lo = 1.0 / x_hi
        t_hi = 1.0 / x_lo

        best_ub3 = float("inf")
        best_t = t_lo
        best_assign = assign_G

        # Evaluate endpoints & golden-section interior (15 total LAP calls)
        ub_lo, as_lo = eval_ub3_at_t(t_lo)
        best_ub3, best_t, best_assign = ub_lo, t_lo, as_lo

        if t_hi > t_lo * (1.0 + 1e-9):
            phi = (math.sqrt(5.0) - 1.0) / 2.0  # 0.6180339887...
            a, b = t_lo, t_hi
            c = b - phi * (b - a)
            d = a + phi * (b - a)
            fc, asc = eval_ub3_at_t(c)
            fd, asd = eval_ub3_at_t(d)

            if fc < best_ub3:
                best_ub3, best_t, best_assign = fc, c, asc
            if fd < best_ub3:
                best_ub3, best_t, best_assign = fd, d, asd

            for _ in range(12):
                if fc <= fd:
                    b = d
                    d, fd, asd = c, fc, asc
                    c = b - phi * (b - a)
                    fc, asc = eval_ub3_at_t(c)
                    if fc < best_ub3:
                        best_ub3, best_t, best_assign = fc, c, asc
                else:
                    a = c
                    c, fc, asc = d, fd, asd
                    d = a + phi * (b - a)
                    fd, asd = eval_ub3_at_t(d)
                    if fd < best_ub3:
                        best_ub3, best_t, best_assign = fd, d, asd

        ub3 = best_ub3
        x0_opt = 1.0 / best_t
        subtours_ub3 = count_subtours(best_assign)

    ub_tight = min(ub2, ub3)

    # Self-check core monotonic inequalities (BOUNDS_SPEC.md Section 4)
    eps = 1e-7
    assert ub_tight <= ub2 + eps, f"Violation UB_tight ({ub_tight}) > UB2 ({ub2})"
    assert ub2 <= ub1 + eps, f"Violation UB2 ({ub2}) > UB1 ({ub1})"
    assert ub1 <= 100.0 + eps, f"Violation UB1 ({ub1}) > 100"

    elapsed = time.perf_counter() - t0
    return {
        "N": N,
        "M": inst.M,
        "Q_sum": Q_sum,
        "U": U,
        "B": int(inst.B),
        "C_LB": c_lb,
        "C_LB_over_B": c_lb_ratio,
        "avg_width_before": avg_w_before,
        "avg_width_after": avg_w_after,
        "tightening_pct": tighten_pct,
        "pinned_nodes": pinned_nodes,
        "valid_arcs": valid_arc_count,
        "pruned_arcs_pct": pruned_arc_pct,
        "G_UB1": g_ub1,
        "E_LB1": e_lb1,
        "UB1": ub1,
        "G_UB_AP": g_ub_ap,
        "E_LB_AP": e_lb_ap,
        "UB2": ub2,
        "x0_opt": x0_opt,
        "UB3": ub3,
        "UB_tight": ub_tight,
        "subtours_UB3": subtours_ub3,
        "subtours_G_AP": subtours_G,
        "subtours_E_AP": subtours_E,
        "compute_time_sec": elapsed,
    }


def compute_log_gap_decomposition(bounds: Dict, sol_eval: Dict) -> Dict:
    """Theorem 4: Exact Log-Gap Decomposition against UB2 and Ratio against UB_tight."""
    pts = sol_eval["points"]
    cost = sol_eval["cost"]
    G = sol_eval["G"]
    E = sol_eval["E"]

    # Check Section 4 mathematical invariants against the known valid solution
    eps = 1e-7
    assert bounds["C_LB"] <= cost <= bounds["B"], (
        f"Invariant violated: C_LB={bounds['C_LB']} <= Cost={cost} <= B={bounds['B']}"
    )
    assert pts <= bounds["UB_tight"] + eps, (
        f"Invariant violated: Points={pts} <= UB_tight={bounds['UB_tight']}"
    )
    assert bounds["UB_tight"] <= bounds["UB2"] + eps <= bounds["UB1"] + 2 * eps <= 100.0 + 3 * eps

    Q_sum = bounds["Q_sum"]
    U = bounds["U"]
    B = float(bounds["B"])

    if U > 0.0 and (Q_sum + G) > 0.0:
        gap_G = math.log((Q_sum + bounds["G_UB_AP"]) / (Q_sum + G))
    else:
        gap_G = 0.0

    gap_cost = float(cost - bounds["C_LB"]) / B
    gap_E = 0.002 * (E - bounds["E_LB_AP"])
    total_log_gap = gap_G + gap_cost + gap_E

    if pts > 0.0 and bounds["UB2"] > 0.0:
        direct_log_gap = math.log(bounds["UB2"] / pts)
        assert abs(total_log_gap - direct_log_gap) < 1e-6, (
            f"Log-gap identity mismatch: {total_log_gap} vs {direct_log_gap}"
        )

    ratio_pct = 100.0 * pts / bounds["UB_tight"] if bounds["UB_tight"] > 0.0 else 100.0
    return {
        "score": pts,
        "cost": cost,
        "G": G,
        "E": E,
        "ratio_pct": ratio_pct,
        "gap_G": max(0.0, gap_G),
        "gap_Cost": max(0.0, gap_cost),
        "gap_E": max(0.0, gap_E),
        "total_log_gap": max(0.0, total_log_gap),
    }
