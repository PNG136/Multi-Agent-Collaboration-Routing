# Research Proposal v13 — Structure-Gated `Smith-Guided oid == 3` & `Backward Directed 3-Opt Polish` (`G1`)

- **Status:** `REJECTED` *(NO-GO tự động trên cổng 51 test `bench_v13_bun.json`: đạt 8/8 cổng kỹ thuật, `51/51 OK`, `16/16 Exact Mini`, `STRESS_8 +0.0414`, `ALL_33 +0.4510 (18W/2T/13L, 99.67% BKS)`, mọi họ đạt ngưỡng biên, nhưng `STD_25 = +0.4096` chỉ đạt `13W/2T/10L` — thiếu `2W` so với ngưỡng `>= 15W` của nhánh `>= +0.40`. Đã khôi phục `src/solver.hpp` khớp SHA-256 với `solver_v12.hpp`, giữ nguyên `submit/solution.cpp` ở `v12`.)*
- **Base version:** **`v12`** ([solver_v12.hpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/experiments/archive/solver_v12.hpp) / [solution_v12.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/submit/history/solution_v12.cpp) — **`58,877 / 65,535` bytes = `89.84%`**; Codeforces 25 test sơ loại: **`892.487`**; Local `STD_25`: `884.8059`, `STRESS_8`: `266.5197`, `ALL_33`: `1151.3256`, `exact_mini`: `16/16`).
- **Target file:** `src/solver.hpp` (tuyệt đối KHÔNG sửa `src/input.hpp`, `src/output.hpp`, `src/main.cpp`; KHÔNG xóa/ghi đè file lịch sử trong `experiments/archive/`, `submit/history/`, `reports/`).

---

## 1. Chẩn đoán vấn đề & Kết quả Giai đoạn A + Bước 1

### 1.1. Tóm tắt 4 mũi khảo sát Giai đoạn A (1-worker xen kẽ trực tiếp với `v12`)
1. **Mũi 1 (Directed 3-Opt):** `M1_SA` (thêm nhánh ngược + Retry-k vào SA `oid == 2`) tăng `mt != 0` từ `15.0% -> 47.0%` nhưng làm tụt `9.4%` MIPS chung (`12.62 -> 11.44` MIPS) và giảm `-0.3561 pts` (`4W/6L`) trên 10 test; ngược lại thêm nhánh ngược vào `polish()` (`M1_SAPol`) kéo bật `+0.5221 pts` so với `M1_SA` thành `+0.1660 pts` (`5W/5L`) -> chốt **chỉ đưa nhánh ngược vào `polish()` (`M1_PolOnly`)**, giữ nguyên `oid == 2` trong SA để không mất MIPS.
2. **Mũi 2 (`ΔlogC` trên 8 test `!lock_struct`):** **`(2a)` Smith-Guided `oid == 3`** đạt **`+0.6224 pts` (`6W/0T/2L`)** với chi phí MIPS = `0` và dung lượng rất nhỏ (`+161 B`); `(2b)` Cost-Aware `wpos` chỉ `+0.2867` (`4W/4L`) và yếu nhẹ ở `risk/tight` -> chốt giữ `(2a)`, loại `(2b)`.
3. **Mũi 3 (Profile 8 toán tử & Bandit):** Profile trên `t05/t15` cho thấy `oid 1, 5, 6` gánh phần lớn điểm/kỷ lục mới còn `oid 2` chỉ đạt `0.05–0.09% Acc`.
4. **Mũi 4 (`2-Run 2 × 2.05s` cho `N ≤ 260`):** Thua toàn diện `-0.4613 pts` (`0W/2T/5L` trên 7 test `N ≤ 260`) -> loại dứt khoát.

### 1.2. Bước 1 — Chọn cấu hình Bandit (`G1` vs `G2`, 10 test 1-worker xen kẽ)
Nguồn: [v13_step1_bandit.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v13_step1_bandit.json)
- `G1` (`v13` lõi + giữ nguyên `fl/mx` của `v12`): **`373.1542`**
- `G2` (`v13` lõi + `Bandit_profile`): **`372.8266`** (`Δ = -0.3276`, `4W/0T/6L`, `t20+s08 = +0.1108`)
- **Kết luận tự chọn:** Chọn **`G1`** (giữ nguyên hoàn toàn mảng `fl/mx` của `v12`).

---

## 2. Thiết kế thuật toán chi tiết (`v13` = `G1`)

Xuất phát nguyên trạng từ `v12` ([solver_v12.hpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/experiments/archive/solver_v12.hpp)), giữ nguyên 100% `preprocess()`, `lock_struct`, `rebuild_candidates()`, `build_c(30)`, `run_global_beam()`, `repair_feas()`, `fl/mx`, `oid == 2` trong `run_sa()`, `wdp(14)`, `selective_eject25()`, tail reheat, và bổ sung đúng **2 cải tiến sạch**:

1. **Structure-Gated `Smith-Guided oid == 3` trong `run_sa()`:**
   - Đặt điều kiện `!lock_struct` **TRƯỚC** `r.u(2)` để bảo toàn 100% luồng RNG khi `lock_struct == true`:
     - Khi `!lock_struct && r.u(2) == 0`: tính `[slo, shi] = [max(L[u], sidx[u] - 24), min(Rb[u], sidx[u] + 24)]`.
     - Nếu `a ∈ [slo, shi]` và `slo < shi`: lấy đều `b ∈ [slo, shi] \ {a}` -> `set_ins(a, b)`.
     - Nếu `a ∉ [slo, shi]` và `slo <= shi`: lấy đều `b ∈ [slo, shi]` -> `set_ins(a, b)`.
     - Nếu không có vị trí hợp lệ khác `a` (hoặc nhánh `else` / `lock_struct == true`): rơi nguyên vẹn về khoảng gốc của `v12` (`if (it & 1ULL)` thu về `a ± 24`, lấy đều `b != a` trong `[lo, hi]`).
2. **`Backward Directed 3-Opt` trong `polish()` (`M1_PolOnly`):**
   - Trong vòng quét Directed 3-Opt của `polish()` (duyệt `i = 1..N-1` khi `act[pi[i]] || act[pi[i + 1]]`), với mỗi `v2 ∈ cand_out[pi[i]]` và `p = aux.pos[v2]`:
     - Nhánh thuận (`p > i + 1`): giữ nguyên `v12` (`j = p - 1`, thử `t_rot(i, j, k)` với `k > j` từ `cand_in[u2]`, `cand_out[pi[j]]` và `k = N`).
     - Nhánh ngược (`p < i`): thử `t_rot(p - 1, q, i)` (tạo chính xác cạnh `pi[i] -> v2`) với `q ∈ [p, i - 1]` từ `cand_in[u2]` (`q = aux.pos[w1]`) và nếu `p > 1` từ `cand_out[pi[p - 1]]` (`q = aux.pos[w2] - 1`).

---

## 3. Phân tích rủi ro & Trường hợp biên

1. **Rủi ro biên chỉ số trong `Smith-Guided oid == 3` (`slo > shi` hoặc `slo == shi == a`):**
   - *Phòng vệ:* Chỉ chấp nhận khi có vị trí hợp lệ khác `a` (`done = true`), ngược lại rơi an toàn về khoảng gốc `[L[u], Rb[u]]` (có kiểm tra `lo < hi`).
2. **Rủi ro lệch RNG trên test `lock_struct == true`:**
   - *Phòng vệ:* Đặt `!lock_struct` ở vế trái nhất của `&&` (`!lock_struct && r.u(2) == 0`) nên khi `lock_struct == true` không tiêu thụ RNG và chạy y nguyên `v12` trong SA.
3. **Rủi ro biên chỉ số `p == 1` hoặc `i == N - 1` trong Backward 3-Opt `polish()`:**
   - *Phòng vệ:* Với `i ≤ N - 1`, `pi[i + 1]` luôn thuộc `1..N`; với `p == 1`, `p - 1 = 0` hợp lệ cho `t_rot(0, q, i)` (`0 <= 0 < q < i <= N`, `SR[0*st+x] = 0`, `pO[0] = pP[0] = 0`), và bọc `if (p > 1)` trước khi đọc `cand_out[pi[p - 1]]`; mọi phép xoay qua `t_rot` kiểm tra `rot_dC`, `feas_rot`, `elap() < TL`.

---

## 4. Tự kiểm tra Ngưỡng Tin Cậy (5/5 Criteria — ALL PASS)

- [x] **1. Feasibility (PASS):** Mọi nước đi qua `set_ins` / `t_rot`, kiểm tra `rot_dC`, `feas_rot`, `eval_ex`, chốt cuối `verify_valid` / `lvp`; bảo toàn 100% ca biên (`N = 1`, `Q_1 = 0`, `M = 0`, `mov.empty()`).
- [x] **2. Complexity & Time Budget (PASS):** `oid == 3` thêm $O(1)$ không giảm MIPS; nhánh ngược trong `polish()` sàng $O(1)$ qua `rot_dC`/`rot_dGE` trước khi kiểm tra `feas_rot` và luôn bị chặn cứng bởi `elap() < TL` (`4.65s`).
- [x] **3. Numerical, C++17 & Source Size Safety (PASS):** `int64_t`, `0 __int128`, `0 warning` (`g++ -O2 -std=c++17 -Wall -Wextra`), đúng thứ tự `#ifdef _WIN32 < NOMINMAX < <windows.h>`, dung lượng minify dự kiến `~59,280 B <= 59,600 B < 65,535 B`.
- [x] **4. Multi-Family Balance (PASS):** Giữ nguyên SA & RNG cho toàn bộ test `lock_struct == true` (`dense_dag`, `sparse_path`, `heavy_tail`), tăng cường kéo đỉnh về band Smith trên `!lock_struct` (`gain`, `tight_budget`, `risk`, `mixed`) và hoàn thiện đối xứng 3-Opt trong `polish()`.
- [x] **5. Quantitative Acceptance Criteria (PASS — 51 test 1-worker xen kẽ `v13` vs `v12`):**
  - **Cổng kỹ thuật:** `0/51` lỗi, `16/16` Exact Mini, `Max CPU <= 4.73s`, `Peak WS <= 16.0 MB`, `Size <= 59,600 B`, `0 __int128`, `0 warning`.
  - **Cổng điểm GO:**
    - `STD_25 >= +0.40 pts` (`>= 15/25 W`, hoặc `>= +0.70 pts & >= 13/25 W`), mọi họ `!lock_struct` (`gain, tight_budget, risk, mixed`) `>= -0.10 pts`, `dense_dag >= -0.15 pts`.
    - `STRESS_8 >= -0.08 pts`.
    - `ALL_33 >= +0.45 pts` (`>= 18/33 W`).

---

## 5. Kết quả thực nghiệm & Quyết định `REJECTED (NO-GO)` (51 test 1-worker xen kẽ `v13` vs `v12`)

Nguồn dữ liệu đầy đủ: [bench_v13_bun.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/bench_v13_bun.json), [v13_bundled_check.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v13_bundled_check.cpp).

### 5.1. Cổng kỹ thuật (8/8 PASS)
- **Dung lượng minify:** `59,379 / 65,535 B` (`90.61% <= 59,600 B`) — **PASS**
- **`__int128`:** `0` — **PASS**; thứ tự Win32 (`#ifdef _WIN32@3242 < NOMINMAX@3273 < windows.h@3360`) — **PASS**; `0 error / 0 warning` — **PASS**
- **Hợp lệ & Biên (`51 / 51`):** `0` Invalid/TLE/RTE/MLE — **PASS**; **Exact Mini:** `16 / 16` Global Optimum — **PASS**
- **Max CPU:** `4.7188s <= 4.73s` — **PASS**; **Peak WS:** `14.32 MB <= 16.0 MB` — **PASS**

### 5.2. So sánh 7 họ `v13` vs `v12` vs `BKS` (1-worker xen kẽ)

| Họ / Suite | N# | `v12_Sum` | `v13_Sum` | `Δ (v13 - v12)` | `BKS_Sum` | `%BKS` | `W/T/L` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `gain` | 5 | `221.8119` | `221.9987` | **`+0.1869`** | `222.6838` | `99.69%` | `3W/0T/2L` |
| `tight_budget` | 5 | `141.4894` | `141.5818` | **`+0.0925`** | `141.9104` | `99.77%` | `4W/0T/1L` |
| `risk` | 5 | `192.8139` | `193.0432` | **`+0.2293`** | `193.6574` | `99.68%` | `3W/0T/2L` |
| `dense_dag` | 5 | `159.6376` | `159.5702` | `-0.0675` | `160.1783` | `99.62%` | `1W/2T/2L` |
| `mixed` | 5 | `169.2671` | `169.2355` | `-0.0316` | `170.0026` | `99.55%` | `2W/0T/3L` |
| `sparse_path` | 4 | `150.5017` | `150.4084` | `-0.0933` | `150.9144` | `99.66%` | `2W/0T/2L` |
| `heavy_tail` | 4 | `115.8025` | `115.9372` | **`+0.1347`** | `116.2271` | `99.75%` | `3W/0T/1L` |
| **`STD_25`** | **25** | `885.0199` | `885.4295` | **`+0.4096`** | `888.4324` | `99.66%` | **`13W/2T/10L`** |
| **`STRESS_8`** | **8** | `266.3042` | `266.3456` | **`+0.0414`** | `267.1414` | `99.70%` | `5W/0T/3L` |
| **`ALL_33`** | **33** | `1151.3241` | `1151.7751` | **`+0.4510`** | `1155.5739` | `99.67%` | `18W/2T/13L` |

### 5.3. Đối chiếu cổng & Hậu kiểm khôi phục (NO-GO)
- **ĐẠT:** 8/8 cổng kỹ thuật, `minOpenFam = -0.0316 >= -0.10`, `dense_dag = -0.0675 >= -0.15`, `STRESS_8 = +0.0414 >= -0.08`, `ALL_33 = +0.4510 >= +0.45 & 18W >= 18W`.
- **KHÔNG ĐẠT (`std25_gate: FAIL`):** `STD_25 = +0.4096` đạt mốc điểm (`>= +0.40`) nhưng chỉ đạt **`13W/2T/10L`** (cần `>= 15W` cho nhánh `>= +0.40`, hoặc `>= +0.70` cho nhánh `>= 13W`); 2 ca giảm sâu bất thường là `test_14_risk_n460.in (-0.2385)` và `test_22_mixed_n340.in (-0.2235)`.
- **Khôi phục sạch:** `src/solver.hpp` đã khôi phục khớp 100% SHA-256 `BFB2E70803A23622800EB34819941BD09D6A16EDD7E355FD068F9AB219C0D94A` với `experiments/archive/solver_v12.hpp`; giữ nguyên `submit/solution.cpp` ở `v12` (`58,877 B`); không ghi `experiments/archive/solver_v13.hpp` hay `submit/history/solution_v13.cpp`.
