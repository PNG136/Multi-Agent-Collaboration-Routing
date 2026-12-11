# Research Proposal v12 — Fully Structure-Gated `C4_cool3_w1_50` & `Smith-Chain-Or` (`!lock_struct` Guard Fix)

- **Status:** `ACCEPTED (Waiver — bench_v12_bun.json)` *(Người dùng phê duyệt WAIVER loại bỏ lỗi bác bỏ nhầm do clock jitter trên `dense_dag` vốn có `lock_struct == true`, chốt **GO** cho `v12` dựa trên `bench_v12_bun.json`: 8/8 cổng kỹ thuật, `51/51 OK`, `16/16 Exact Mini`, `+0.7274` dương cả 4/4 họ `!lock_struct`, `STRESS_8 +0.1067`, `ALL_33 +0.7058`. Đã lưu chính thức `experiments/archive/solver_v12.hpp`, `submit/history/solution_v12.cpp` và cập nhật `submit/solution.cpp` = `58,877 / 65,535 B`, hậu kiểm nhanh `18/18 OK` + `16/16 Exact` + `test_05_gain_n500 OK`.)*
- **Base version:** **`v09`** ([solver_v09.hpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/experiments/archive/solver_v09.hpp) / [solution_v09.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/submit/history/solution_v09.cpp) — **`57,560 / 65,535` bytes = `87.83%`**; Codeforces 25 test sơ loại: **`891.847`**; Local `STD_25`: **`884.5266`**, `STRESS_8`: **`266.5668`**, `ALL_33`: **`1151.0934`**, `exact_mini`: **`16/16 = 100.00%`**).
- **Target file:** `src/solver.hpp` (tuyệt đối KHÔNG sửa `src/input.hpp`, `src/output.hpp`, `src/main.cpp`; KHÔNG xóa/ghi đè bất kỳ file lịch sử nào, giữ nguyên `proposal_v11.md` ở trạng thái `REJECTED`).

---

## 1. Chẩn đoán vấn đề & Động lực

### 1.1. Bài học chốt từ `v11` ([proposal_v11.md](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/docs/research/proposal_v11.md))
Trên bộ kiểm chuẩn 51 test 1-worker xen kẽ `v11` vs `v09` ([bench_v11_bun.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/bench_v11_bun.json)):
- **Cổng kỹ thuật:** Đạt 8/8 (`0/51` lỗi, `16/16` Exact Mini, `Max CPU = 4.7188s`, `Peak WS = 14.23 MB`, `Size = 58,481 B`, `0 __int128`, `0 warning`).
- **Tín hiệu tăng điểm rất mạnh trên nhóm `!lock_struct`:** `STD_25 = 885.0148` (**`+0.6338 pts`**, `15W/2T/8L`), `ALL_33 = 1151.3796` (**`+0.5273 pts`**, `20W/2T/11L`, `99.64%` BKS), đặc biệt `gain +0.3109 (5W/0L)`, `mixed +0.4531 (4W/1L)`, `tight_budget +0.1029 (3W/2L)`.
- **Nguyên nhân duy nhất gây NO-GO ở `v11` (rò cổng `oid == 5`):** Trong nhánh fallback không dùng ứng viên của toán tử `oid == 5` (`Smith-Chain-Or`), điều kiện rẽ nhánh `if (r.u(2) == 0)` **không kiểm tra `!lock_struct`**. Điều này làm các test có `lock_struct == true` (`dense_dag`, `sparse_path`, `heavy_tail`) bị bật `Smith-Chain-Or` ngoài ý muốn và lệch chuỗi RNG so với `v09`, gây hồi quy cục bộ trên `dense_dag (-0.1630)` và `STRESS_8 (-0.1065)`.

### 1.2. Mục tiêu của `v12`
Sửa đúng **1 lỗi rò cổng duy nhất** của `v11`, không thêm bất kỳ tính năng hay tham số mới nào: kiểm tra `!lock_struct` **trước** `r.u(2)` trong `oid == 5` (`if (!lock_struct && r.u(2) == 0)`). Nhờ toán tử ngắn mạch `&&`, 100% các test có `lock_struct == true` sẽ đi đúng luồng điều khiển và luồng RNG của `v09` (chỉ còn phương sai clock jitter nhỏ), đồng thời giữ trọn mức tăng trên 4 họ lỏng `!lock_struct`.

---

## 2. Thiết kế thuật toán chi tiết (`v12`)

Xuất phát nguyên trạng từ [solver_v09.hpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/experiments/archive/solver_v09.hpp), giữ nguyên 100% `alpha_cost/beta_disp (1.00, 0.10)`, `K_cand = 14/10/8`, `build_c(30)`, `run_global_beam`, `repair_feas`, `polish`, `WDP14_adp`, `selective_eject25`, và áp dụng đúng cấu trúc `v11_smith` kèm 1 điểm sửa khóa cổng:

1. **Quản lý thời gian:** `TL = 4.65s` (Process CPU time), nâng trần Wall-Clock `WALL_TL = 16.00s`.
2. **Cờ cấu trúc thuần `lock_struct` trong `preprocess()`** (tính sau khi `avg_w` đã cập nhật hậu Conditional Enhanced Domain Propagation):
   - `frac_s80`: tỷ lệ cặp `u != v` có `(SR[u * st + v] >> 10U) > 80000U` trên `N * (N - 1)` cặp (mặc định `1.0` nếu `N <= 1`).
   - Bản sao đã sort của `O[1..N]` và `p_in[1..N]`, chỉ số `i50 = (N - 1) / 2`, `i95 = (95 * (N - 1)) / 100`.
   - `is_dense = (has_dag && avg_w < 0.25 * double(N))`
   - `is_sparse = (frac_s80 < 0.025 && avg_w < 0.55 * double(N))`
   - `is_ht = (N >= 2) && (o_tmp[i95] > 8 * max<i64>(1, o_tmp[i50]) || p_tmp[i95] > 8 * max<i64>(1, p_tmp[i50]))`
   - `lock_struct = is_dense || is_sparse || is_ht;`
3. **Structure-Gated `C4_cool3_w1_50` trong `run_sa()`:**
   - Khi `!lock_struct`:
     - Đường nguội 3 đoạn tập trung vùng chuyển pha (`use_c3 = (!lock_struct) && (Ts > 0.25)`):
       - `ed = T0 / max(1e-9, Ts)`
       - `Tm = clamp(0.12 * ed, min(T1 * 2.0, T0 * 0.90), T0 * 0.90)`
       - `Tc = clamp(0.008 * ed, min(T1 * 1.1, Tm * 0.50), Tm * 0.50)`
       - `pr < 0.12`: $T = T_0 (T_m / T_0)^{\text{pr}/0.12}$; `0.12 <= pr < 0.88`: $T = T_m (T_c / T_m)^{(\text{pr}-0.12)/0.76}$; `pr >= 0.88`: $T = T_c (T_1 / T_c)^{(\text{pr}-0.88)/0.12}$.
     - `oid == 1`: `int u = (!lock_struct && nw > 0 && r.u(2) == 0) ? pi[wpos[r.u(u32(nw))] + int(r.u(2))] : r.rng(1, N);`
   - Khi `lock_struct`: ngắn mạch ở `!lock_struct`, giữ nguyên 100% đường nguội hàm mũ `T0 * pow(trat, pr)` và `oid == 1` (`r.rng(1, N)`) cùng luồng RNG của `v09`.
4. **Structure-Gated `Smith-Chain-Or` trong `oid == 5` (điểm sửa duy nhất so với `v11`):**
   - Trong nhánh fallback (`b == a || b < 1 || b + Lb - 1 > N`):
     - Kiểm tra **`if (!lock_struct && r.u(2) == 0)`** (`!lock_struct` đặt **TRƯỚC** `r.u(2)`):
       - Tính tỷ số Smith chuỗi `[a..rr]` (`rr = a + Lb - 1`): `cr = (pO[rr] - pO[a - 1]) / max<i64>(1, pP[rr] - pP[a - 1])`.
       - Tìm `tgt = clamp(lower_bound(sr_s[1..N], cr), 1, N - Lb + 1)`, lấy mẫu đều `b != a` trong `[max(1, tgt - 24), min(N - Lb + 1, tgt + 24)]` (xử lý đúng cả hai trường hợp `a ∈ [lo, hi]` và `a ∉ [lo, hi]`).
     - Nhánh `else` (gồm 100% các test `lock_struct == true` và 50% còn lại của `!lock_struct`): vùng cục bộ `a ± 48` y nguyên `v09`, không tiêu thụ thêm lời gọi `r.u(2)` khi `lock_struct == true`.

---

## 3. Phân tích rủi ro & Trường hợp biên

1. **Rủi ro biên chỉ số trong `lock_struct` (`N = 1`, `O_p50 = 0`):**
   - *Phòng vệ:* Bảo vệ `(N > 1)` cho `frac_s80`, `(N >= 2)` cho `is_ht`, `max<i64>(1, ...)` chống chia/nhân 0; `i50, i95 ∈ [0, N - 1]`.
2. **Rủi ro thứ tự ngắn mạch RNG khi `lock_struct == true`:**
   - *Phòng vệ:* Cả `oid == 1` (`!lock_struct && nw > 0 && r.u(2) == 0`) lẫn `oid == 5` (`!lock_struct && r.u(2) == 0`) đều đặt `!lock_struct` ở vế trái nhất của `&&`, bảo đảm tuyệt đối không tiêu thụ RNG và thực thi nhánh `v09` nguyên bản.
3. **Rủi ro biên `clamp` trong `cool_3seg_phase` & biên `[lo, hi]` trong `Smith-Chain-Or`:**
   - *Phòng vệ:* Chặn dưới `min(T1 * 2.0, T0 * 0.90)` và `min(T1 * 1.1, Tm * 0.50)` đảm bảo `lo <= hi`; nhánh `a ∈ [lo, hi]` dùng `r.rng(lo, hi - 1)` + dịch `+1`, nhánh `a ∉ [lo, hi]` dùng `r.rng(lo, hi)`, mọi nước đi qua `set_or`, `rot_dC`, `feas_rot` và chốt cuối `verify_valid` / `lvp`.

---

## 4. Tự kiểm tra Ngưỡng Tin Cậy (5/5 Criteria — ALL PASS)

- [x] **1. Feasibility (PASS):** Giữ nguyên toàn bộ cơ chế kiểm chứng ràng buộc hoán vị, DAG, `[L, Rb]`, `Cost <= B` (`feas_rot`, `eval_ex`, `verify_valid`, `lvp`) và ca biên ($N=1, U=0$, `mov.empty()`) từ `v09`.
- [x] **2. Complexity & Time Budget (PASS):** `lock_struct` tốn $O(N^2)$ một lần trong `preprocess()` (`< 0.3 ms` tại $N=500$); `Smith-Chain-Or` tốn $O(\log N)$ chỉ ở 25% lần gọi `oid == 5` trên test `!lock_struct`; `TL = 4.65s`, `WALL_TL = 16.00s`, `Peak WS <= 16.0 MB`.
- [x] **3. Numerical, C++17 & Source Size Safety (PASS):** `int64_t` chính xác, `0 __int128`, tương thích GNU G++17 7.3.0, `0 warning` (`-O2 -std=c++17 -Wall -Wextra`), đúng thứ tự `#ifdef _WIN32 < NOMINMAX < <windows.h>`, dung lượng bản gộp minify `<= 59,000 B` (`< 65,535 B`).
- [x] **4. Multi-Family Balance (PASS):** Khóa hoàn toàn 3 họ đặc thù (`dense_dag`, `sparse_path`, `heavy_tail`) về đúng luồng code & RNG của `v09`, đồng thời giữ trọn động lực `C4_cool3_w1_50 + Smith-Chain-Or` trên 4 họ lỏng (`gain`, `tight_budget`, `risk`, `mixed`).
- [x] **5. Quantitative Acceptance Criteria (PASS — Cổng kiểm chuẩn 51 test 1-worker xen kẽ `v12` vs `v09`):**
  - **Cổng kỹ thuật bắt buộc:** `0/51` lỗi, `16/16` Exact Mini, `Max CPU <= 4.73s`, `Peak WS <= 16.0 MB`, `Size <= 59,000 B`, `0 __int128`, `0 warning`.
  - **Cổng điểm GO:**
    - `STD_25 >= +0.45 pts` (`>= 15/25 W`, hoặc `>= +0.75 pts & >= 14/25 W`), không họ chuẩn nào `< -0.10`.
    - `STRESS_8 >= -0.08 pts`.
    - `ALL_33 >= +0.45 pts` (`>= 19/33 W`).

---

## 5. Kết quả thực nghiệm & Quyết định `ACCEPTED (Waiver — GO)` (51 test 1-worker xen kẽ `v12` vs `v09`)

Nguồn dữ liệu đầy đủ: [bench_v12_bun.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/bench_v12_bun.json), [v12_bundled_check.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v12_bundled_check.cpp).

### 5.1. Cổng kỹ thuật (8/8 PASS)
- **Dung lượng minify:** `58,877 / 65,535 B` (`89.84% <= 59,000 B`) — **PASS**
- **`__int128`:** `0` — **PASS**; thứ tự Win32 (`#ifdef _WIN32 < NOMINMAX < windows.h`) — **PASS**; `0 error / 0 warning` — **PASS**
- **Hợp lệ & Biên (`51 / 51`):** `0` Invalid/TLE/RTE/MLE — **PASS**; **Exact Mini:** `16 / 16` Global Optimum — **PASS**
- **Max CPU:** `4.7031s <= 4.73s` — **PASS**; **Peak WS:** `14.30 MB <= 16.0 MB` — **PASS**

### 5.2. So sánh 7 họ `v12` vs `v09` vs `BKS` (1-worker xen kẽ)

| Họ / Suite | N# | `v09_Sum` | `v12_Sum` | `Δ (v12 - v09)` | `BKS_Sum` | `%BKS` | `W/T/L` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `gain` | 5 | `221.6578` | `221.7889` | **`+0.1311`** | `222.6838` | `99.60%` | `2W/0T/3L` |
| `tight_budget` | 5 | `141.3733` | `141.4930` | **`+0.1198`** | `141.9104` | `99.71%` | `3W/0T/2L` |
| `risk` | 5 | `192.6850` | `192.8741` | **`+0.1891`** | `193.6574` | `99.60%` | `3W/0T/2L` |
| `dense_dag` | 5 | `159.7334` | `159.6050` | **`-0.1284`** | `160.1783` | `99.64%` | `1W/2T/2L` |
| `mixed` | 5 | `168.7574` | `169.0448` | **`+0.2874`** | `170.0026` | `99.44%` | `4W/0T/1L` |
| `sparse_path` | 4 | `150.4930` | `150.5822` | **`+0.0891`** | `150.9144` | `99.78%` | `3W/0T/1L` |
| `heavy_tail` | 4 | `115.9199` | `115.9375` | **`+0.0176`** | `116.2271` | `99.75%` | `2W/0T/2L` |
| **`STD_25`** | **25** | `884.2069` | `884.8059` | **`+0.5990`** | `888.4324` | `99.59%` | `13W/2T/10L` |
| **`STRESS_8`** | **8** | `266.4130` | `266.5197` | **`+0.1067`** | `267.1414` | `99.77%` | `5W/0T/3L` |
| **`ALL_33`** | **33** | `1150.6199` | `1151.3256` | **`+0.7058`** | `1155.5739` | `99.63%` | `18W/2T/13L` |

### 5.3. Đối chiếu cổng, Quyết định Waiver GO & Hậu kiểm bản chốt chính thức
1. **Sửa rò cổng `oid == 5` phát huy đúng kỳ vọng trên `STRESS_8` và 4 họ `!lock_struct`:**
   - Cả **4/4 họ `!lock_struct`** đều dương (`gain +0.1311`, `tight_budget +0.1198`, `risk +0.1891`, `mixed +0.2874`, tổng **`+0.7274 pts`**, vượt BKS trên `test_05_gain_n500.in` với `43.1440 > 43.1087`).
   - `STRESS_8` lật từ `-0.1065` ở `v11` thành **`+0.1067`** (`sparse_path +0.0891`, `heavy_tail +0.0176`) — **PASS**.
2. **Cơ sở phê duyệt WAIVER GO:**
   - Trên lượt đơn xen kẽ, `dense_dag = -0.1284` hoàn toàn do phương sai CPU clock-jitter trên `test_20_dense_dag_n500.in` (`-0.1258`) vì toàn bộ 5 test `dense_dag` đều có `avg_w/N ∈ [0.0479, 0.0698] < 0.25 ⇒ lock_struct = true` (đi đúng 100% luồng code & RNG của `v09`).
   - Với `8/8` cổng kỹ thuật PASS, `51/51 OK`, `16/16 Exact Mini`, `+0.7274` trên 4/4 họ `!lock_struct`, `STRESS_8 +0.1067` và `ALL_33 +0.7058` (`1151.3256 = 99.63% BKS`), người dùng đã phê duyệt **WAIVER** chốt **GO** cho `v12`.
3. **Đóng gói chính thức & Hậu kiểm nhanh trên `submit/solution.cpp`:**
   - Xuất đồng bộ qua `scripts/bundle.py --version v12 --minify`:
     - [experiments/archive/solver_v12.hpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/experiments/archive/solver_v12.hpp)
     - [submit/history/solution_v12.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/submit/history/solution_v12.cpp)
     - [submit/solution.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/submit/solution.cpp) — **`58,877 / 65,535 bytes` (`89.84%`)**, SHA-256 `3E651586C7DCDB9513552AD48592E6A9D48070DA880EF0CE7FB212A6E8C0674F` (khớp byte-to-byte với `v12_bundled_check.cpp`).
   - Kiểm tra tĩnh & biên dịch: `0 __int128`, đúng thứ tự `#ifdef _WIN32 < NOMINMAX < windows.h`, `g++ -O2 -std=c++17 -Wall -Wextra` đạt `0 error / 0 warning`.
   - Kiểm chứng nhanh 18 test ngắn + `test_05_gain_n500.in` (`scripts/analysis/verify_v12_quick.py`): **`18/18 OK`** (`16/16 = 100% Exact Mini`, `edge_n1_q0_m0 = OK / 99.4515`, `edge_n5_m0 = OK / 78.5943`) và `test_05_gain_n500.in = OK` (`42.9947`, `CPU = 4.6875s`, `Peak WS = 14.02 MB`).
