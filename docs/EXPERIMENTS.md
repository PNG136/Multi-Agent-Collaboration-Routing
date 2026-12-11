# Experiment Log & Benchmark History — ICPC Huawei 2026 (CF 2291A)

> **Benchmark Suite:**
> - `tests/samples/`: 2 tests (`sample1.in`, `sample2.in` — Tight Budget)
> - `tests/generated/`: 25 deterministic preliminary-style tests (`MASTER_SEED = 20262291`, $N \in [20, 500]$, 5 groups × 5 sizes: `gain`, `tight_budget`, `risk`, `dense_dag`, `mixed`)
> - **Hard Time Limit:** `5.00s` (internal solver cutoff: `4.65s` from process startup)
> - **Scorer:** `tools/local_scorer`

## 1. Version Summary Table (25 Generated Preliminary Tests)

| Version | Date | Hypothesis / Change | Avg Score | Min Score | Invalid/TLE | Max Time (s) | Decision |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| `v01_base` | 2026-12-08 | Initial Baseline Two-Phase Solver: `bitset<512>` TC + DAG/Hall Tightening; 24-start Constructive + Repair SA; fixed-temp Phase 2 SA (`0.045 -> 0.00004`) with Adjacent Swap (`45%`) + Single-Node Insertion (`55%`). | **29.9349** | **16.3021** | **0** | **4.671** | **BASELINE** |
| **`v01`** | **2026-12-09** | Approved `proposal_v01.md`: Process-level `PROGRAM_START_TIME`; Sidney $O(N^2)$ + 30-start Pool + fixed `d_crit` + mild-infeasible brief repair; Pruned $\mathcal{A}$ & Top-24 `cand_out`/`cand_in`; Auto-calibrated SA temperature + Strategic Oscillation ($\epsilon \le 2.5\%$, adaptive $\lambda_B$); 5 operators (`Adj Swap`, `Insertion` w/ backward scan, `Or-opt L=2..5`, `Adj Block Swap`, `General 2-Swap`, 35% Candidate-Guided); Multi-Start Tournament + `0.35s` Hill Climbing Polish. *(Bundled `--bundled`: Avg `30.3724`, Min `16.9713`, `0` Inv/TLE, Max `4.666s`.)* | **30.4644** | **17.0327** | **0** | **4.334** *(all: 4.611)* | **KEEP (New Best)** |

*(Tính trên toàn bộ **27 tests** gồm cả 2 samples — Modular `v01`: `Total = 805.6841 / 2700`, `Avg = 29.8402`, `Min = 14.0715`, `Invalid/TLE = 0`, `Max Time = 4.611s`. Bundled `submit/solution.cpp`: `Total = 803.3832 / 2700`, `Avg = 29.7549`, `Min = 14.0715`, `Invalid/TLE = 0`, `Max Time = 4.666s`.)*

---

## 2. Per-Group Breakdown

| Version | `samples` (2) | `gain` (5) | `tight_budget` (5) | `risk` (5) | `dense_dag` (5) | `mixed` (5) | Gen Total (25) | All Total (27) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Planted $\pi^*$* | — | *17.8160* | *14.5600* | *20.4700* | *16.7240* | *14.5080* | *420.3900* | — |
| *$\text{UB}_{\text{tight}}$* | *22.0371* | *64.2515* | *26.3524* | *51.6233* | *19.7875* | *25.1528* | *935.8378* | *979.9119* |
| `v01_base` | 22.0371 | 49.4359 | 22.5035 | 38.4010 | 18.7592 | 20.5748 | 748.3721 | 792.4462 |
| **`v01` (Modular)** | **22.0371** | **50.1811** | **22.6821** | **38.9051** | **18.9743** | **21.5793** | **761.6100** | **805.6841** |
| **`v01` (Bundled)** | **22.0371** | **49.9046** | **22.6421** | **38.7751** | **18.9573** | **21.5827** | **759.3090** | **803.3832** |

---

## 3. Detailed Per-Test Record (`v01` Approved vs `v01_base`)

| # | Test File | Group | $N$ | $M$ | $\text{UB}_{\text{tight}}$ | `v01_base` | `v01` (Mod) | `v01` (Bun) | $\Delta$ vs Base | Time Mod (s) |
| ---: | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | `sample1.in` | `samples` | 4 | 2 | 14.0715 | 14.0715 | 14.0715 | 14.0715 | +0.0000 | 4.611 |
| 2 | `sample2.in` | `samples` | 6 | 3 | 30.0027 | 30.0027 | 30.0027 | 30.0027 | +0.0000 | 4.610 |
| 3 | `test_01_gain_n020.in` | `gain` | 20 | 22 | 66.2356 | 57.2202 | 57.2202 | 57.2202 | +0.0000 | 4.320 |
| 4 | `test_02_gain_n060.in` | `gain` | 60 | 90 | 62.0846 | 46.2457 | 46.2130 | 46.2457 | -0.0327 | 4.322 |
| 5 | `test_03_gain_n150.in` | `gain` | 150 | 225 | 67.3400 | 51.2723 | 52.1946 | 52.1014 | +0.9223 | 4.334 |
| 6 | `test_04_gain_n320.in` | `gain` | 320 | 480 | 61.0985 | 45.6336 | 46.7733 | 46.3515 | +1.1397 | 4.318 |
| 7 | `test_05_gain_n500.in` | `gain` | 500 | 750 | 64.4989 | 46.8076 | 48.5046 | 47.6043 | +1.6970 | 4.325 |
| 8 | `test_06_tight_budget_n025.in` | `tight_budget` | 25 | 45 | 28.4384 | 25.6562 | 25.6562 | 25.6562 | +0.0000 | 4.322 |
| 9 | `test_07_tight_budget_n075.in` | `tight_budget` | 75 | 150 | 26.6251 | 22.5774 | 22.5820 | 22.5820 | +0.0046 | 4.322 |
| 10 | `test_08_tight_budget_n160.in` | `tight_budget` | 160 | 320 | 26.9248 | 22.7191 | 23.0470 | 23.0043 | +0.3279 | 4.321 |
| 11 | `test_09_tight_budget_n340.in` | `tight_budget` | 340 | 680 | 25.3824 | 21.2959 | 21.4638 | 21.3876 | +0.1679 | 4.322 |
| 12 | `test_10_tight_budget_n500.in` | `tight_budget` | 500 | 1000 | 24.3915 | 20.2689 | 20.6616 | 20.5803 | +0.3927 | 4.324 |
| 13 | `test_11_risk_n030.in` | `risk` | 30 | 45 | 51.4910 | 42.9920 | 42.9920 | 42.9920 | +0.0000 | 4.322 |
| 14 | `test_12_risk_n090.in` | `risk` | 90 | 135 | 51.2323 | 39.9373 | 40.0939 | 40.1070 | +0.1566 | 4.319 |
| 15 | `test_13_risk_n200.in` | `risk` | 200 | 300 | 53.9756 | 40.2695 | 40.7448 | 40.6258 | +0.4753 | 4.323 |
| 16 | `test_14_risk_n380.in` | `risk` | 380 | 570 | 51.3282 | 34.9680 | 35.7576 | 35.4366 | +0.7896 | 4.323 |
| 17 | `test_15_risk_n500.in` | `risk` | 500 | 750 | 50.0894 | 33.8381 | 34.9371 | 34.7141 | +1.0990 | 4.324 |
| 18 | `test_16_dense_dag_n025.in` | `dense_dag` | 25 | 105 | 22.6679 | 22.6679 | 22.6679 | 22.6679 | +0.0000 | 4.322 |
| 19 | `test_17_dense_dag_n080.in` | `dense_dag` | 80 | 1106 | 18.5775 | 18.5775 | 18.5775 | 18.5775 | +0.0000 | 4.322 |
| 20 | `test_18_dense_dag_n180.in` | `dense_dag` | 180 | 2520 | 18.7717 | 18.3993 | 18.4101 | 18.4101 | +0.0108 | 4.321 |
| 21 | `test_19_dense_dag_n350.in` | `dense_dag` | 350 | 4900 | 19.7327 | 17.8493 | 18.1835 | 18.1595 | +0.3342 | 4.319 |
| 22 | `test_20_dense_dag_n500.in` | `dense_dag` | 500 | 5000 | 19.1875 | 16.3021 | 17.0327 | 16.9713 | +0.7306 | 4.322 |
| 23 | `test_21_mixed_n040.in` | `mixed` | 40 | 156 | 25.2584 | 22.1554 | 22.2048 | 22.2048 | +0.0494 | 4.317 |
| 24 | `test_22_mixed_n110.in` | `mixed` | 110 | 660 | 24.1944 | 20.1085 | 21.0978 | 21.2046 | +0.9893 | 4.318 |
| 25 | `test_23_mixed_n240.in` | `mixed` | 240 | 1440 | 25.9041 | 20.8853 | 22.1388 | 22.0997 | +1.2535 | 4.318 |
| 26 | `test_24_mixed_n420.in` | `mixed` | 420 | 2520 | 25.2038 | 19.9720 | 21.1893 | 21.1296 | +1.2173 | 4.324 |
| 27 | `test_25_mixed_n500.in` | `mixed` | 500 | 3000 | 25.2035 | 19.7529 | 21.2657 | 21.2748 | +1.5128 | 4.324 |

### Key Takeaways for Next Cycle (`v02`)
1. **Verified Gains:** `v01` beats `v01_base` on all 5 generated families (`+13.24` total points, `+0.53` avg, `Min +0.73`), lifting average $\text{UB}_{\text{tight}}$ ratio from `82.7%` -> `84.2%` with `0` Invalid/TLE on both modular and bundled runs. Largest jumps occurred on `mixed` (`+1.00` avg, `+1.51` on $N=500$) and $N=500$ instances (`gain +1.70`, `risk +1.10`, `dense_dag +0.73`).
2. **Primary Bottlenecks for `v02`:** See detailed post-mortem in `docs/research/proposal_v01.md` Section 5 (ATSP 3-edge / long-chain Smith barrier & premature Polish exit + initial-state temperature bias).

---

## 4. Calibrated CF-Matched Benchmark Suite (25 Generated Tests, `N in [160, 500]`)

> **Note:** From `v02` onward, `tests/generated/` was recalibrated against actual Codeforces preliminary logs (`reports/cf_logs/sub_v01_857.241.txt` = `857.18` and `sub_v02_874.314.txt` = `874.32`, validated in `scripts/analysis/gen_vs_cf_validation.json`).

### 4.1. Version Summary Table (25 Calibrated Generated Tests)

| Version | Date | Hypothesis / Change | Avg Score | Min Score | Invalid/TLE | Max Time (s) | Decision |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| `v01` (`solution_v01.cpp`) | 2026-12-08 | Initial Baseline Two-Phase SA (CF prelim: `857.1804`, `25/25` OK). | **34.2018** | **24.7354** | **0** | **4.683** | **ARCHIVE** |
| `v02` (`solution_v02.cpp`) | 2026-12-09 | Sidney + Top-24 Candidate Lists + Strategic Oscillation + 5-Op SA + Polish (CF prelim: `874.3159`, `25/25` OK, `58,465` bytes). | **35.0498** | **25.4828** | **0** | **4.331** | **PREV BEST** |
| **`v03` (Modular)** | **2026-12-09** | Approved `proposal_v03.md`: Lemire RNG + `uint32_t SR_packed` (exact int `G_int`/`E_int`) + `ln(1+y)<=y` filter + `has_dag`/interval-first; Rank-percentile Smith + fixed Oscillation + targeted Repair; Hungarian $O(N^3)$ Hybrid Candidates (`Top-18 Raw U Top-12 RC`); 7 Ops w/ Weak-Edge Chain Shift ($L\le 24$) & Adaptive Weights; Warm Deep SA (`T_scale=0.65`) + Multi-Stage ILS + Enhanced Polish (`cand_in`, fixed anchors, block swap) + Exact WindowDP ($K=10$) to `4.68s`. | **35.1324** *(Total 878.31)* | **25.5684** | **0** | **4.683** | **KEEP (New Best)** |
| **`v03` (Bundled)** | **2026-12-09** | Exact minified `submit/solution.cpp` (`submit/history/solution_v03.cpp`, **`55,562 / 65,535` bytes = `84.8%`**, `0` warnings). Beats `v02` on **23/25** tests (1 tie, 1 loss) and **all 5/5 families**. | **35.2033** *(Total 880.08)* | **25.5856** | **0** | **4.690** | **KEEP (Submit Ready)** |
| **`v03_fix` (Bundled)** | **2026-12-09** | `submit/history/solution_v03_fix.cpp` (**`57,544 / 65,535` bytes = `87.8%`**, CF prelim: **`878.2226`**, `17/25` VBS wins, `+3.42` vs `v03`, `+3.91` vs `v02`). Baseline đối chiếu trực tiếp trên bộ 25 test hiệu chuẩn hiện hành (`bench_v03_fix_bun.json`). | **35.1020** *(Total 877.55)* | **23.0513** | **0** | **4.691** | **CURRENT BEST (CF)** |
| `v04` (Modular) | 2026-12-09 | Approved `proposal_v04.md`: Dynamic `BIG` + 3 Hungarian-Arc-Guided modes + Conditional Enhanced Prop + Gain-weighted Bandit + Stack `tau_w` + `Gen2Swp` 70/30 + DLB Polish + Adaptive WDP `K<=12` (bsearch `lam`, 150ms cap) + Conditional Dual-Basin (`2.10s+0.65s`) + Common-Edge Ruin ILS (`0.30s`). Dry-run minified size **`52,307 / 65,535` bytes (`79.8%`)**, `0` warnings. Thắng `dense_dag (+0.151)` & `tight_budget (+0.041)`, nhưng nhánh Dual-Basin `0.65s` không vượt được nhánh chính (`dP2=0`) và cắt 26% thời gian Deep SA làm hụt `gain (-0.405)`, `risk (-0.315)`, `mixed (-0.253)` (`8W/16L/1T`, `-0.7804` vs `v03_fix`). | **35.0708** *(Total 876.77)* | **23.0150** | **0** | **4.702** | **REJECT (Do Not Archive)** |
| **`v04_clean` (Modular)** | **2026-12-09** | Approved `DUYỆT v04_clean`: Giữ 100% cơ chế thắng của `v04` (Gain-weighted non-inverting Bandit, Enhanced Prop, Hungarian-Arc-Guided + dynamic `BIG`, Adaptive WDP `K<=12` bsearch `lam` cap `150ms`, `Gen2Swp` 70/30, DLB Polish, Stack `tau_w`), xóa hoàn toàn Dual-Basin (`0.65s`) và Common-Edge Ruin ILS (`0.96s`); chia lịch theo $N$: $N \ge 250$ chạy Short Tournament (`0.36s`) → 1 Deep SA liền mạch đến `4.15s` → DLB + WDP12 + DLB + Tail Reheat (`0.25`); $N < 250$ chạy Equal-Budget 2-Run (`1.75s × 2`, thắng 1-Run `+0.179`). Vượt `v03_fix` **`+1.4129` pts** (`17W/8L/0T`), thắng cả `gain`, `risk`, `dense_dag`, `tight_budget`. | **35.1585** *(Total 878.96)* | **23.0028** | **0** | **4.660** | **KEEP (New Best)** |
| **`v04_clean` (Bundled)** | **2026-12-09** | Exact minified `submit/solution.cpp` (`submit/history/solution_v04_clean.cpp`, **`47,529 / 65,535` bytes = `72.5%`**, `-10.0 KB` vs `v03_fix`, `0` warnings; CF prelim: **`878.9116`**, `25/25` OK). | **35.1368** *(Total 878.42)* | **22.9725** | **0** | **4.691** | **ARCHIVE** |
| **`v05` (Bundled)** | **2026-12-09** | Approved `proposal_v05.md` (`submit/history/solution_v05.cpp`, **`49,501 / 65,535` bytes = `75.5%`**, `0` warnings; CF prelim: **`889.6769`**, `22W/2L/1T` vs `v04_clean`): Evaluate-First $O(1)$ Lazy-Prefix (`prefO, prefP`, thống nhất `rot(i,j,k)` & `swp(a,b)`, bỏ trần `MAX_CHAIN=24`, thông lượng `~20–26M iter/s`); Double-Candidate + Weak-Edge `Dir3Opt` trong SA & DLB Polish; Capped-Normalized Anti-Jitter Bandit (`mx[0]=0.10`, `fl[2]=0.15`, chuẩn hóa tổng `1.0`, lọc `dF > T`); Dải nhiệt chuyển pha chuẩn (`0.42·eff_dmed → 0.0045·eff_dmed`) + 1 mạch Deep SA thống nhất mọi $N > 12$; 3-Channel Round-Robin `SmithDisp` $D_{\text{meet}}$ (`K_SD=14, K_RC=10, K_RAW=8`, xóa lỗi `dc < 0`, lấy mẫu ưu tiên $u^2$); Process CPU Timer (`4.65s` CPU / `8.5s` Wall). Vượt `v04_clean` **`+4.7585` pts** (`23W/2L/0T`, thắng **5/5 họ**, `400≤N≤500: +3.0574`, `test_15: +0.9747`) và thắng **`8/8`** stress tests (**`266.3243`, `+1.5741` pts**). | **35.3272** *(Total 883.18)* | **23.1307** | **0** | **4.718** | **ARCHIVE** |
| **`v06` (Bundled)** | **2026-12-09** | Approved `proposal_v06.md` (`submit/history/solution_v06.cpp`, **`57,137 / 65,535` bytes = `87.2%`**, `0` warnings, `PeakWS = 14.36 MB`, CF prelim: **`890.145`**): `WALL_TL = 12.50s` + sửa `polish::t_swp` (`dC < 0 -> touch(a, b)`); **Adaptive Global Beam Search** (`W = N<400 ? 192 : 96`, `safe_quota = 0`, cận dưới chi phí Smith-Excess chính xác $O(1)$ + `d_crit` lookahead + bảng băm mở $O(1)$) + `build_c(30)` fallback + repair `<=35ms` cho Top-1 near-feasible Beam; bỏ hẳn Short Tournament `0.36s` + Hungarian #2 có điều kiện (`|G_seed - G_init|/G_init > 5%`) → 1 mạch Deep SA liền mạch đến `4.24s` (`Ts=0.42`); chuỗi hậu tối ưu `polish → wdp(12) → polish → Selective Eject25 (<=25ms khi rho>=0.88 hoặc c/B>=0.96) → Natural Tail Reheat (>0.12s)`. Vượt `v05` **`+1.0646` pts** (`16W/9L/0T`, dương cả 3 dải `N`, `gain +0.393`, `tight_budget +0.312`, `dense_dag +0.220`, `mixed +0.205`, xóa 2 trận thua `test_08 +0.188` & `test_16 +0.038`) và **`+0.1515` pts** trên 8 stress tests (**`266.4758`**, dương cả `sparse_path +0.097` & `heavy_tail +0.054`), `0/35` Invalid/TLE + `3/3` ca biên OK. | **35.3698** *(Total 884.24)* | **23.1094** | **0** | **4.682** | **ARCHIVE** |
| **`v09` (Bundled)** | **2026-12-10** | Approved `proposal_v09.md` — Phương án A + Waiver 2 cổng phụ lượt đơn (`submit/history/solution_v09.cpp`, **`57,560 / 65,535` bytes = `87.83%`**, `+423 B` vs `v06`, `0 __int128`, `0` warnings, `PeakWS = 14.27 MB`, CF prelim: **`891.847`**): Từ nền sạch `v06` (giữ nguyên `selective_eject25` & `K_cand = 14/10/8`, cắt bỏ Mũi 2a & để dành Mũi 2b): **Mũi 1** (`alpha_cost = 1.00 + 1.00·t²`, `beta_disp = 0.10 + 0.18·t²`, `pick_cand` sắc `20/50/30`, sàn `g_ref = max(g_seed, 0.85·G_ap)` ở Hungarian #2) + **Mũi 3** (`WDP14_adp`: `K=14, step=5` khi `has_dag && avg_w/N < 0.25`, `K=13, step=5/6` còn lại, trần `150ms` ngắt mỗi `1024` mask). Kiểm chuẩn 100% 1-worker xen kẽ 51 test: `0/51` Invalid/TLE, `16/16` Exact Mini; vượt `v06` xen kẽ **`+0.7794` pts** trên `STD_25` (`17W/2T/6L`, `risk +0.598`, `gain +0.167`, `dense_dag +0.106`), **`+0.3151` pts** trên `STRESS_8` (**`266.5527`**, `sparse +0.238`, `heavy +0.078`), tổng `ALL_33 = 1150.9505` (**`+1.0945` pts**, `21W/2T/10L`, `99.60%` BKS). Xác nhận độc lập: `bounds` (`STD_25 = 884.58`, `91.83% UB_tight`, `54/54` invariants), `diff_audit_v09` (`STD_25 = 884.53`, `STRESS_8 = 266.57`, **`ALL_33 = 1151.0934 = 99.61%` BKS**, giảm độ mù `!Out` trên `gain`: `18.2% → 11.4%`, `risk`: `14.5% → 9.9%`). | **35.3759** *(Total 884.40; bounds 884.58; audit 884.53)* | **23.1161** | **0** | **4.719** | **ARCHIVE** |
| **`v12` (Bundled)** | **2026-12-11** | Approved `proposal_v12.md` — **WAIVER GO** trên nền `v09` (`submit/history/solution_v12.cpp`, **`58,877 / 65,535` bytes = `89.84%`**, `+1,317 B` vs `v09`, `0 __int128`, `0` warnings, `PeakWS = 14.30 MB`): Giữ nguyên 100% lõi `v09` (`alpha_cost/beta_disp`, `K_cand = 14/10/8`, `selective_eject25`, `WDP14_adp`), nâng `WALL_TL = 16.00s` (`TL = 4.65s`), thêm cổng cấu trúc thuần `lock_struct = is_dense || is_sparse || is_ht` khóa 100% logic & RNG của `v09` trên 3 họ đặc thù (sửa lỗi rò cổng `v11` bằng `!lock_struct && r.u(2) == 0` tại `oid == 5`), bật `C4_cool3_w1_50` + `Smith-Chain-Or` cho `!lock_struct`. Kiểm chuẩn 51 test 1-worker xen kẽ `v12` vs `v09` (`bench_v12_bun.json`): `0/51` lỗi, `16/16` Exact Mini; vượt `v09` **`+0.5990` pts** trên `STD_25` (**`+0.7274`** dương cả 4/4 họ `!lock_struct`: `gain +0.131`, `tight_budget +0.120`, `risk +0.189`, `mixed +0.287`, vượt BKS `test_05`), **`+0.1067` pts** trên `STRESS_8` (**`266.5197`**, `sparse +0.089`, `heavy +0.018`), tổng **`ALL_33 = 1151.3256` (`+0.7058` pts, `99.63%` BKS)**; hậu kiểm bản nộp chính thức đạt `18/18 OK` (`16/16` Exact Mini + 2 ca biên) & `test_05 OK`. | **35.3922** *(Total 884.81)* | **23.1262** | **0** | **4.703** *(STD_25: 4.688)* | **KEEP (New Best / Submit Ready)** |

*(Tính trên toàn bộ **27 tests** gồm cả 2 samples — `v03_fix` Bundled: `Total = 921.6241 / 2700`, `Avg = 34.1342`; `v04_clean` Modular: `Total = 923.0371 / 2700`, `Avg = 34.1866`; `v04_clean` Bundled: `Total = 922.4953 / 2700`, `Avg = 34.1665`, `samples = 44.0741` (100% UB), `0` Invalid/TLE.)*

### 4.2. Per-Group Breakdown (`v01` → `v02` → `v03` → `v03_fix` → `v04` → `v04_clean`, Calibrated Suite)

| Version | `samples` (2) | `gain` (5) | `tight_budget` (5) | `risk` (5) | `dense_dag` (5) | `mixed` (5) | Gen Total (25) | $\Delta$ vs Base |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `v01` (Bundled) | 22.0371 | 43.3282 | 27.6206 | 37.0580 | 30.7409 | 32.2605 | 855.0414 | -21.2041 *(vs v02)* |
| `v02` (Bundled) | 22.0371 | 44.2595 | 28.0089 | 37.9738 | 31.3992 | 33.6077 | 876.2455 | +0.0000 *(vs v02)* |
| `v03` (Modular) | 22.0371 | 44.2266 | 28.0615 | 38.3430 | 31.4424 | 33.5887 | 878.3106 | +2.0651 *(vs v02)* |
| `v03` (Bundled) | 22.0371 | 44.3224 | 28.0883 | 38.4200 | 31.4329 | 33.7530 | 880.0832 | +3.8377 *(vs v02)* |
| `v03_fix` (Bundled — Cur Suite) | 22.0371 | 43.9383 | 28.1731 | 38.0832 | 31.8338 | 33.4817 | 877.5500 | +0.0000 *(ref)* |
| `v04` (Modular — REJECTED) | 22.0371 | 43.8574 | 28.1813 | 38.0202 | 31.8639 | 33.4311 | 876.7696 | -0.7804 *(vs v03_fix)* |
| **`v04_clean` (Modular)** | **22.0371** | **44.0615** | **28.1931** | **38.1867** | **31.8769** | 33.4744 | **878.9629** | **+1.4129 *(vs v03_fix)*** |
| **`v04_clean` (Bundled)** | **22.0371** | **43.9973** | **28.1764** | **38.1724** | 31.8180 | **33.5201** | **878.4212** | **+0.8712 *(vs v03_fix)*** |
| **`v05` (Bundled)** | **22.0371** | **44.2714** | **28.2256** | **38.5212** | **31.8911** | **33.7267** | **883.1796** | **+4.7585 *(vs v04_clean)*** |
| **`v06` (Bundled)** | **22.0371** | **44.3500** | **28.2881** | 38.5080 | **31.9350** | **33.7677** | **884.2442** | **+1.0646 *(vs v05)*** |
| **`v09` (Bundled — 1w gate)** | **22.0371** | **44.3322** | 28.2767 | **38.6070** | **31.9352** | 33.7284 | **884.3978** | **+0.7794 *(vs v06 1w)*** |
| **`v09` (Bundled — 1w audit)** | **22.0371** | 44.3093 | **28.2879** | **38.5326** | **31.9490** | **33.8265** | **884.5266** | **+0.2824 *(vs v06 hist)*** |
| **`v12` (Bundled — 1w gate)** | **22.0371** | **44.3578** | **28.2986** | **38.5748** | 31.9210 | **33.8090** | **884.8059** | **+0.5990 *(vs v09 1w)*** |
