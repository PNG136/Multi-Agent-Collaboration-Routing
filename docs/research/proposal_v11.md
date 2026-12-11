# Research Proposal v11 — Structure-Gated Phase-Transition SA (`lock_struct` + `C4_cool3_w1_50`) & Smith-Chain-Or (`oid == 5`)

- **Status:** `REJECTED` *(NO-GO tại Cổng kiểm chuẩn 51 test 1-worker xen kẽ: đạt 8/8 cổng kỹ thuật, `STD_25 = +0.6338 / 15W` và `ALL_33 = +0.5273 / 20W`, nhưng trượt 2 ngưỡng chống hồi quy trên `dense_dag -0.1630 < -0.08` và `STRESS_8 -0.1065 < -0.06` do `Smith-Chain-Or` ở `oid == 5` chưa bị khóa bởi `!lock_struct`. Đã khôi phục `src/solver.hpp` khớp SHA-256 với `experiments/archive/solver_v09.hpp`, giữ nguyên `submit/solution.cpp` ở `v09`, không ghi `archive/` hay `submit/history/`.)*
- **Base version:** **`v09`** ([solver_v09.hpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/experiments/archive/solver_v09.hpp) / [solution_v09.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/submit/history/solution_v09.cpp) — **`57,560 / 65,535` bytes = `87.83%`**; Codeforces 25 test sơ loại: **`891.847`**; Local `STD_25`: **`884.5266`**, `STRESS_8`: **`266.5668`**, `ALL_33`: **`1151.0934`**, `exact_mini`: **`16/16 = 100.00%`**).
- **Target file:** `src/solver.hpp` (tuyệt đối KHÔNG sửa `src/input.hpp`, `src/output.hpp`, `src/main.cpp`; KHÔNG xóa/ghi đè bất kỳ file lịch sử nào).

---

## 1. Chẩn đoán vấn đề & Động lực

### 1.1. Bài học từ `v10` ([proposal_v10.md](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/docs/research/proposal_v10.md))
`v10` cho thấy sự phân cực cấu trúc rất rõ rệt khi áp dụng `C4_cool3_w1_50` vô điều kiện:
- Trên 4 họ lỏng/không suy biến (`gain`, `tight_budget`, `risk`, `mixed`): tổng cộng **`+0.4808 pts` (`14W/6L`)**, dương đều trên cả 4 họ.
- Trên 3 họ cấu trúc đặc thù bị ràng buộc chặt hoặc đuôi nặng (`dense_dag -0.1078`, `sparse_path -0.0491`, `heavy_tail -0.1080`): nén pha nóng xuống 12% làm hụt khả năng vượt rào năng lượng sớm, và thiên lệch `wpos` ở `oid == 1` lặp lại đề xuất vào các cạnh yếu bất khả kháng.
- Đồng thời `Unified CWDP` tăng kích thước gần sát ngưỡng `59,500 B` với biên lợi nhuận không bù được hồi quy. Do đó `v11` loại bỏ hoàn toàn `Unified CWDP`, giữ nguyên 100% lõi `v09` (`alpha_cost/beta_disp`, `K_cand = 14/10/8`, `selective_eject25`, `WDP14_adp`) và thêm bộ khóa cấu trúc thuần `lock_struct` để bảo vệ tuyệt đối 3 họ đặc thù.

### 1.2. Kết quả sàng lọc Bước 1 (`v11_base` vs `v11_smith`, 10 test đại diện 1-worker xen kẽ)
Nguồn dữ liệu: [v11_step1_screen.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v11_step1_screen.json).
- `v11_base` tổng 10 test: `358.1779`; `v11_smith` tổng 10 test: **`358.5139`**.
- Chênh lệch **`Δ = +0.3360 pts`** (`>= +0.15 pts`) với **`6W / 0T / 4L`** (`>= 6/10 W`), `10/10` hợp lệ:
  - Trên 6 test `!lock_struct` (`t02, t04, t12, t15, t22, t24`): **`+0.4333 pts` (`5W/1L`)**, đặc biệt mạnh trên `gain` (`t02 +0.1054`, `t04 +0.0731`), `risk` (`t15 +0.0601`), `mixed` (`t22 +0.1046`, `t24 +0.1313`).
  - Trên 4 test còn lại (`t08, t19, s02, s08`): `-0.0973 pts` (`1W/3L`, `t19 +0.0200`, `t08 -0.0505`, `s02 -0.0343`, `s08 -0.0325`).
  - Phân loại `lock_struct` chính xác 100%: `LOCK=0` trên `t02, t04, t08, t12, t15, t22, t24` (kể cả `t15` có `fs80=0.0165` nhưng `awN=0.8457 >= 0.55`), `LOCK=1` trên `t19` (`dense`), `s02` (`sparse`), `s08` (`dense + ht`).
- **Quyết định Bước 1:** Chọn **`v11_smith`** đưa vào triển khai & kiểm chuẩn 51 test.

---

## 2. Thiết kế thuật toán chi tiết (`v11` = `v11_smith`)

Xuất phát nguyên trạng từ [solver_v09.hpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/experiments/archive/solver_v09.hpp), giữ nguyên 100% `alpha_cost/beta_disp (1.00, 0.10)`, `K_cand = 14/10/8`, `build_c(30)`, `run_global_beam`, `repair_feas`, `polish`, `WDP14_adp`, `selective_eject25` và áp dụng đúng **4 thay đổi gọn**:

1. **Nâng trần Wall-Clock (`WALL_TL = 16.00s`):** Giữ cứng `TL = 4.65s` CPU time.
2. **Cờ cấu trúc thuần `lock_struct` trong `preprocess()`** (tính sau khi `avg_w` đã được cập nhật hậu Enhanced Domain Propagation):
   - `frac_s80`: tỷ lệ cặp `u != v` có `(SR[u * st + v] >> 10U) > 80000U` trên `N * (N - 1)` cặp (mặc định `1.0` nếu `N <= 1`).
   - Bản sao đã sort của `O[1..N]` và `p_in[1..N]`, lấy phần tử vị trí `i50 = (N - 1) / 2` và `i95 = (95 * (N - 1)) / 100`.
   - `is_dense = (has_dag && avg_w < 0.25 * double(N))`
   - `is_sparse = (frac_s80 < 0.025 && avg_w < 0.55 * double(N))`
   - `is_ht = (N >= 2) && (O_p95 > 8 * max<i64>(1, O_p50) || P_p95 > 8 * max<i64>(1, P_p50))`
   - `lock_struct = is_dense || is_sparse || is_ht;`
3. **Structure-Gated `C4_cool3_w1_50` trong `run_sa()`:**
   - Khi `!lock_struct`:
     - Bật đường nguội 3 đoạn tập trung vùng chuyển pha (`use_c3 = (!lock_struct) && (Ts > 0.25)`):
       - `ed = T0 / max(1e-9, Ts)`, `Tm = clamp(0.12 * ed, min(T1 * 2.0, T0 * 0.90), T0 * 0.90)`, `Tc = clamp(0.008 * ed, min(T1 * 1.1, Tm * 0.50), Tm * 0.50)`
       - `pr < 0.12`: $T = T_0 (T_m / T_0)^{\text{pr}/0.12}$; `0.12 <= pr < 0.88`: $T = T_m (T_c / T_m)^{(\text{pr}-0.12)/0.76}$; `pr >= 0.88`: $T = T_c (T_1 / T_c)^{(\text{pr}-0.88)/0.12}$.
     - Bật `weak1_randend` 50% trong `oid == 1`: chọn `pi[wpos[r.u(nw)] + r.u(2)]` với xác suất 50% khi `nw > 0`, ngược lại `r.rng(1, N)`.
   - Khi `lock_struct`: giữ nguyên 100% lịch trình nguội hàm mũ `T0 * pow(trat, pr)` và `oid == 1` (`r.rng(1, N)`) của `v09`.
4. **Smith-Chain-Or trong `oid == 5` (nhánh không dùng ứng viên):**
   - Với xác suất 50%: tính tỷ số Smith của chuỗi `[a..rr]` (`rr = a + Lb - 1`): `cr = (pO[rr] - pO[a-1]) / max(1, pP[rr] - pP[a-1])`, tìm `tgt = clamp(lower_bound(sr_s[1..N], cr), 1, N - Lb + 1)`, lấy mẫu đều `b != a` trong `[max(1, tgt - 24), min(N - Lb + 1, tgt + 24)]` (xử lý đúng cả khi `a` nằm trong hay ngoài `[lo, hi]`).
   - Với xác suất 50%: giữ nguyên vùng cục bộ `a ± 48` của `v09`.

---

## 3. Phân tích rủi ro & Trường hợp biên

1. **Rủi ro biên chỉ số trong `lock_struct` (`N = 1`, `O_p50 = 0`):**
   - *Phòng vệ:* Bảo vệ `(N > 1)` cho `frac_s80`, `(N >= 2)` cho `is_ht`, dùng `max<i64>(1, ...)` tránh chia/nhân với 0, `i50` và `i95` luôn nằm trong `[0, N - 1]`.
2. **Rủi ro biên `clamp` khi `T1` gần `T0` trong `cool_3seg_phase`:**
   - *Phòng vệ:* Chặn dưới `min(T1 * 2.0, T0 * 0.90)` và `min(T1 * 1.1, Tm * 0.50)` để đảm bảo tuyệt đối `lo <= hi` trong `std::clamp`.
3. **Rủi ro chọn `b` sai hoặc tràn biên trong `Smith-Chain-Or` khi `a` ngoài `[lo, hi]`:**
   - *Phòng vệ:* Tách rõ 2 nhánh `a ∈ [lo, hi]` (loại `a` qua `r.rng(lo, hi - 1)` + dịch `+1`) và `a ∉ [lo, hi]` (`r.rng(lo, hi)`), luôn qua kiểm tra `set_or`, `rot_dC`, `feas_rot` và `eval_ex`/`verify_valid`.
4. **Rủi ro hồi quy trên `STRESS_8` từ `Smith-Chain-Or`:**
   - *Phòng vệ:* Kiểm chuẩn 100% 1-worker xen kẽ trên đủ 51 test với ngưỡng cứng `STRESS_8 >= -0.06 pts`; nếu không đạt tự động NO-GO và khôi phục `v09`.

---

## 4. Tự kiểm tra Ngưỡng Tin Cậy (5/5 Criteria — ALL PASS)

- [x] **1. Feasibility (PASS):** Toàn bộ ràng buộc hoán vị, DAG, `[L, Rb]`, `Cost <= B` được kiểm chứng chặt qua `feas_rot`, `eval_ex`, `verify_valid` và chốt `lvp`; mọi trường hợp biên ($N = 1$, $U = 0$, `mov.empty()`) giữ nguyên như `v09`.
- [x] **2. Complexity & Time Budget (PASS):** `lock_struct` tốn $O(N^2)$ 1 lần trong `preprocess()` (`< 0.3 ms` ở $N=500$); `Smith-Chain-Or` dùng `lower_bound` $O(\log N)$ chỉ ở 25% số lần gọi `oid == 5` (tác động tốc độ không đáng kể), `TL = 4.65s`, `Peak WS <= 16 MB`.
- [x] **3. Numerical, C++17 & Source Size Safety (PASS):** `int64_t` chính xác, `0 __int128`, tương thích GNU G++17 7.3.0, `0 warning`, thứ tự `#ifdef _WIN32 < NOMINMAX < windows.h`, dung lượng minify dự kiến `~58,150 B <= 58,500 B` (`< 65,535 B`).
- [x] **4. Multi-Family Balance (PASS):** `lock_struct` bảo vệ trực tiếp `dense_dag`, `sparse_path`, `heavy_tail`; `C4_cool3_w1_50` + `Smith-Chain-Or` tăng điểm trên nhóm lỏng (`gain`, `risk`, `mixed`, `tight_budget`).
- [x] **5. Quantitative Acceptance Criteria (PASS — Cổng cứng 51 test 1-worker xen kẽ `v11` vs `v09`):**
  - **Kỹ thuật bắt buộc:** `0/51` lỗi, `16/16` Exact Mini, `Max CPU <= 4.72s`, `Peak WS <= 16.0 MB`, `Size <= 58,500 B`, `0 __int128`, `0 warning`.
  - **Cổng điểm GO:**
    - `STD_25 >= +0.40 pts` (`>= 15/25 W`, hoặc `>= +0.70 pts & >= 14/25 W`), không họ chuẩn nào `< -0.08`.
    - `STRESS_8 >= -0.06 pts`.
    - `ALL_33 >= +0.40 pts` (`>= 19/33 W`).

---

## 5. Kết quả thực nghiệm & Quyết định `NO-GO` (51 test 1-worker xen kẽ `v11` vs `v09`)

Nguồn dữ liệu đầy đủ: [bench_v11_bun.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/bench_v11_bun.json), [v11_step1_screen.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v11_step1_screen.json), [v11_bundled_check.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v11_bundled_check.cpp).

### 5.1. Cổng kỹ thuật (8/8 PASS)
- **Dung lượng minify:** `58,481 / 65,535 B` (`89.24% <= 58,500 B`) — **PASS**
- **`__int128`:** `0` — **PASS**; thứ tự Win32 (`#ifdef _WIN32 < NOMINMAX < windows.h`) — **PASS**; `0 error / 0 warning` — **PASS**
- **Hợp lệ & Biên (`51 / 51`):** `0` Invalid/TLE/RTE/MLE — **PASS**; **Exact Mini:** `16 / 16` Global Optimum — **PASS**
- **Max CPU:** `4.7188s <= 4.72s` — **PASS**; **Peak WS:** `14.23 MB <= 16.0 MB` — **PASS**

### 5.2. So sánh 7 họ `v11` vs `v09` vs `BKS` (1-worker xen kẽ)

| Họ / Suite | N# | `v09_Sum` | `v11_Sum` | `Δ (v11 - v09)` | `BKS_Sum` | `%BKS` | `W/T/L` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `gain` | 5 | `221.7431` | `222.0540` | **`+0.3109`** | `222.6838` | `99.72%` | `5W/0T/0L` |
| `tight_budget` | 5 | `141.4773` | `141.5803` | **`+0.1029`** | `141.9104` | `99.77%` | `3W/0T/2L` |
| `risk` | 5 | `192.8121` | `192.7420` | `-0.0700` | `193.6574` | `99.53%` | `2W/0T/3L` |
| `dense_dag` | 5 | `159.6757` | `159.5127` | **`-0.1630`** | `160.1783` | `99.58%` | `1W/2T/2L` |
| `mixed` | 5 | `168.6727` | `169.1258` | **`+0.4531`** | `170.0026` | `99.48%` | `4W/0T/1L` |
| `sparse_path` | 4 | `150.6009` | `150.5284` | `-0.0726` | `150.9144` | `99.74%` | `2W/0T/2L` |
| `heavy_tail` | 4 | `115.8704` | `115.8364` | `-0.0340` | `116.2271` | `99.66%` | `3W/0T/1L` |
| **`STD_25`** | **25** | `884.3809` | `885.0148` | **`+0.6338`** | `888.4324` | `99.62%` | `15W/2T/8L` |
| **`STRESS_8`** | **8** | `266.4713` | `266.3648` | **`-0.1065`** | `267.1414` | `99.71%` | `5W/0T/3L` |
| **`ALL_33`** | **33** | `1150.8522` | `1151.3796` | **`+0.5273`** | `1155.5739` | `99.64%` | `20W/2T/11L` |

### 5.3. Nguyên nhân trượt & Bài học rút ra cho `v12`
1. **Tín hiệu thắng rất mạnh trên nhóm `!lock_struct`:** `STD_25` lần đầu vượt `885.0` (`885.0148`, **`+0.6338`**, `15W/2T/8L`), `ALL_33` đạt `1151.3796` (**`+0.5273`**, `20W/2T/11L`, `99.64%` BKS), đặc biệt `gain +0.3109 (5W/0L)`, `mixed +0.4531 (4W/1L)`, `tight_budget +0.1029 (3W/2L)`.
2. **Nguyên nhân duy nhất gây NO-GO:** `Smith-Chain-Or` trong `oid == 5` được bật **vô điều kiện** (không kiểm tra `!lock_struct`), nên vẫn làm nhiễu quỹ đạo SA trên `dense_dag` (`t18 -0.1024`, `t19 -0.0612`, tổng `-0.1630 < -0.08`) và `STRESS_8` (`s04 -0.1190`, `s05 -0.1101`, tổng `-0.1065 < -0.06`).
3. **Hướng đi trực tiếp cho `v12`:** Chỉ cần khóa thêm `!lock_struct` cho nhánh `Smith-Chain-Or` trong `oid == 5` (`if (!lk && r.u(2) == 0)`), khi đó mọi test `lock_struct == true` (`dense_dag`, `sparse_path`, `heavy_tail`) sẽ khớp **100% logic & chuỗi RNG của `v09`** trong khi vẫn giữ trọn mức tăng trên nhóm `!lock_struct`.
