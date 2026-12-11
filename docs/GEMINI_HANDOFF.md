# HANDOFF — Huawei Codecraft Solver (C++20)

## 1. Mục tiêu & Hiện trạng
- **Bài toán:** Tối đa hóa $F = \ln(Q + G) - \text{Cost}/B - 0.002 E$, với $\text{Points} = 100 \cdot \frac{Q+G}{U} \cdot e^{-\text{Cost}/B} \cdot e^{-0.002E}$ (đã xác nhận khớp 100% công thức và ràng buộc với `tools/cf_local_scorer.cpp` chính thức của Codeforces). Ràng buộc: $N \le 500$, DAG $M \le 5000$, vị trí $k \in [l_i, r_i]$, $\text{Cost} \le B$.
- **Kỷ lục hiện tại (`v12`, tag `baseline-v12`):**
  - **Codeforces (`CF_25`):** **896.377** trên **GNU G++20 (64-bit, winlibs)** kèm `#pragma GCC optimize("O3,unroll-loops")` (`TL = 4.65s`, `WALL_TL = 16.0s`). Các mốc trước đó: G++17 32-bit `-O2` = `892.487`; G++20 64-bit `-O2` = `895.994`; đổi `TL = 4.80s` tụt về `894.261`.
  - **Top-1 CF:** ~**914.291** (lịch sử nộp cho thấy nhảy thẳng `895.071 → 904.003` (+8.93 pts) trong 2 lượt thuần thuật toán, rồi lên `911.5 → 914.3`).
  - **Local chuẩn (1-worker):** `STD_25 ≈ 885.0` vs `BKS 240s = 888.43` (`99.6%+ BKS`); `STRESS_8 ≈ 266.5` vs `BKS = 267.14`.
- **Kiến trúc lõi `v12` (`58,877 B` minify; `58,917 B` kèm pragma `-O3`):**
  - Hungarian 2-pha (`K_cand = 14/10/8`, `alpha_cost >= 1.00`, `beta_disp >= 0.10`, `pick_cand` mũ $x^2/x^3$).
  - Global Beam (`W = 192/96`, hiện vẫn cắt giờ bằng `steady_clock` — cần chuyển sang `elap()` CPU-clock).
  - Evaluate-First SA (8 toán tử Bandit, `C4_cool3_w1_50` + `Smith-Chain-Or` ở `oid = 5` khóa cổng `!lock_struct`).
  - Hậu kỳ: `polish()` + `WDP14_adp` + `selective_eject25` (`~2.47 KB`, có thể gỡ để lấy dung lượng) + Tail Reheat.

## 2. Khóa cứng Kỹ thuật, Đường dẫn & Quy trình
- **Trình biên dịch chuẩn:** `g++ -O3 -funroll-loops -std=c++20 -Wall -Wextra` (64-bit, khớp máy chấm CF).
- **Cấm tuyệt đối:**
  - KHÔNG dùng `__int128`.
  - KHÔNG dùng `#pragma GCC target(...)` toàn cục (lỗi biên dịch GCC 13.2.0 `always_inline ~allocator target specific option mismatch`).
  - KHÔNG dùng `-ffast-math` (làm hỏng `INF` / `std::isfinite` trong Hungarian).
  - Giữ đúng thứ tự `#ifdef _WIN32` < `NOMINMAX` < `<windows.h>`.
  - KHÔNG sửa `src/input.hpp`, `src/output.hpp`, `src/main.cpp`.
  - Bản `--minify` bắt buộc `<= 59,500 B` (trần CF `65,535 B`), `0 warning`, `Peak WS <= 18 MB`, `Max CPU <= 4.73s`.
- **Đường dẫn repo chuẩn:**
  - Bộ test: `tests/generated/` (`STD_25`), `tests/stress/` (`STRESS_8`), `tests/ext/` (`EXT_8`), `tests/probes/`.
  - Công cụ: `tools/cf_local_scorer.cpp`, `scripts/run_round.py`, `scripts/bundle.py`, `scripts/wip_v14/` (`v14_corridor_beam.cpp`, `v14_massive_beam.cpp`, `v14_reheat_audit.cpp`).
- **Kỷ luật đo kiểm & Cổng GO:**
  - 100% đo **1-worker đơn luồng xen kẽ chẵn/lẻ** trực tiếp với `v12 (-O3)` qua `scripts/run_round.py`, kiểm tra hợp lệ bằng `tools/cf_local_scorer.exe`.
  - Sàng lọc nhanh (`--suite quick`, 8 test): `0/8` lỗi, `Δ >= +0.20 pts` và `>= 5/8 W` (hoặc phá `BKS >= +0.05` trên >= 1 test).
  - Kiểm chuẩn đầy đủ (`--suite full`, 51 test): `0/51` lỗi, `16/16` Exact Mini, `STD_25 >= +0.40` (`>= 15W`) hoặc `>= +0.75` (`>= 13W`), không họ `!lock_struct` nào `< -0.10`, `STRESS_8 >= -0.08`, `ALL_33 >= +0.45` (`>= 19W`).
- **Giao thức phản hồi Gemini Web:** KHÔNG viết lại toàn bộ `src/solver.hpp`. Chỉ xuất file probe độc lập hoặc Unified Diff (`diff -u`) / đúng khối hàm thay đổi kèm vị trí chèn.

## 3. Nghĩa địa các hướng ĐÃ CHỨNG MINH TRƯỢT (KHÔNG gợi ý lại)
- **Tham số & Ứng viên:** `K_cand` rộng (`24/16/12`); đổi `(ac_base, bd_base)` khỏi `(1.00, 0.10)`; `rho_eff` thô; thay `sidx` trong `disp_meet` bằng Sidney/Beam (tăng độ mù `!Both%` từ `2.77%` lên `2.86%`/`3.17%`); `Cost-Aware wpos`; `Bandit_profile` (hạ sàn/nới trần); nâng `TL` lên `4.80s` (lệch pha tụt `-2.12 pts` trên CF); Mid-Run Candidate Refresh `T4_re` (`-0.014`).
- **Toán tử cục bộ & Tối ưu tốc độ vi mô:** `Eq4`, `3-Cycle`, `Multi-Spot DP`, `Backward 3-Opt` trong SA; `Rev2Opt` đảo đoạn (`-0.72 pts`); `Macro-SA`; `Unified CWDP`; `Y2 Non-Adj 4-Opt` thô ở 4.65s (`+0.05` trên 8 test vì ăn ngân sách `oid 1,5,6`; chỉ phá BKS ở `15s` trên `t15_risk: 34.503`); `T1/T2/T3/T4_c1` tăng tốc SA `1.39×` (`18.71 MIPS`, `58,623 B`, nhưng chỉ `+0.0629` trên 8 test < nhiễu đơn seed).
- **Kiến trúc phi-SA & Lịch nhiệt đã loại:**
  - `Exact Independent-Slot / Pair-Slot Hungarian-LNS` (0 jumps trên `v12`); `Node-Ejection Chain` 0-shift $d \le 14$ (0 jumps).
  - `Exact O(N^2) Gain2-4Opt` toàn ma trận (`<= +0.0064` pure, `<= +0.0230` sau 2s kick; `<= +0.0012` trên BKS).
  - `Segment-Cut 10-Opt DP` (`+0.017` trên `t05`); `Regret-2 Ruin & Recreate` (`-0.38 / -3.16`); `2-Run Equal-Budget` cho $N \le 260$ (`0W/2T/5L`).
  - `Memetic EAX + Internal IPT` (kể cả trên 4 cha mẹ `4.65s`: `0/0` wins trên gain/risk/mixed, `+0.0455` trên dense, 0/4 phá BKS).
  - `GLS` (chậm 10,000×); `Parallel Tempering 4-replica` (tỷ lệ swap `0.05%–0.18%`); `M3_cyclic` 3-cycle sawtooth reheat (`-0.3438`, 1W/3L).
  - `KS-AP Cycle-Patching` raw (chỉ thắng `+0.2318` đạt `99.98% UB3` trên ATSP thuần $\rho_B = 0$, sập `-2.40` khi $\rho_B = 0.333$).

## 4. Kết quả vừa xác nhận (Vòng M1–M3) & Điểm mở Kế tiếp
- **Chứng minh Thế giới 1 trên `STD_25`:** `M3a probe_n64` (`UB3 = 43.9591`) khóa cứng tại **`42.0975`** qua 20× High-T (`30s`, max `42.0840`, `0/20 >= 42.10`), `Corridor W=2048` (`42.0975`) và `M2b` (`42.0975`) $\implies$ `BKS 240s` thực sự sát cực trị toàn cục trên `STD_25`. (`M3_smooth`: `+0.1231`, 2W/2L, tín hiệu nhẹ.)
- **Đột phá đã xác nhận — `M2` (Fast Block-Sum `C1_dual` Beam) & `M1` (Warm-Start Corridor Beam):**
  - `M2a W=2048` (0 SA, `1.91s`, tái dùng `up/vp` 0 extra AP, CPU-clock) đạt **`29.8756`** trên `t20_dense_dag_n500` (`+0.2305` vs `v12`, **phá `BKS 240s = 29.8655`**); trên `t24_mixed`, thuần `M2a W=2048` (`1.61s`) đạt `34.0183` (> `v12` 4.65s).
  - `M2b` Hybrid (`4.65s`) thắng `v12` **4/5 test (`+0.2876`)** (`probe_n64 +0.027`, `t15 +0.126`, `t24 +0.097`, `t20 +0.177`), chỉ thua `t05_gain (-0.139)` do cố định `W = 1024, Ts = 0.20` trên đồ thị quá lỏng.
  - `M1` (`R18_W1024`) **phá `BKS 240s` trên 3/4 test `STD_N500`** (`t15 +0.0173`, `t24 +0.0101`, `t20 +0.0108`) và cộng `+0.1990` trên `v12` (riêng `t20_dense +0.0980`).
- **Ưu tiên #1 (`v14`):** Tích hợp **Adaptive Fast Block-Sum `C1_dual` Beam (`M2`) + Warm-Start Corridor Beam (`M1`)** vào `src/solver.hpp` (gỡ `selective_eject25` `-2.47 KB` để giữ `<= 59.5 KB`, dùng CPU-clock `elap()`, chia 3 chế độ `W / cap / Ts` theo `is_dense`, `avg_w`, `rho_B` để ăn trọn `dense / mixed / risk` mà không hụt `gain`), kiểm chuẩn 51 test rồi nộp CF.
- **Ưu tiên #2 (`v15`):** Nếu `v14` vẫn còn khoảng cách lớn tới `914`, thử **Infeasible SA phạt mềm `DAG + [L, R] + Cost`** (giả thuyết cho cú nhảy `+8.93 pts` của Top-1) và kiểm tra các chế độ biên của `CF_25` (như tự kích hoạt `KS-AP` khi $\rho_B \to 0$).