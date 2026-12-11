# Research Proposal v10 — Phase-Transition 3-Segment Cooling, Weak-Edge Biased `oid == 1` & Post-Reheat Unified Chain-Contracted WDP

- **Status:** `REJECTED` *(NO-GO tại Cổng kiểm chuẩn 51 test 1-worker xen kẽ: đạt 8/8 cổng kỹ thuật nhưng trượt cổng điểm trên `dense_dag -0.1078` & `STRESS_8 -0.1572`, `STD_25 = +0.3730 / 14W`, `ALL_33 = +0.2158 / 17W`. Đã khôi phục nguyên bản `src/solver.hpp` từ `experiments/archive/solver_v09.hpp`, giữ nguyên `submit/solution.cpp` ở `v09`, không ghi vào `archive/` hay `submit/history/`.)*
- **Base version:** **`v09`** ([solver_v09.hpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/experiments/archive/solver_v09.hpp) / [solution_v09.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/submit/history/solution_v09.cpp) — **`57,560 / 65,535` bytes = `87.83%`**; Codeforces 25 test sơ loại: **`891.847`**, tăng **`+1.704 pts`** so với `v06`; Local `STD_25`: **`884.5266`**, `STRESS_8`: **`266.5668`**, `ALL_33`: **`1151.0934`**, `exact_mini`: **`16/16 = 100.00%`**).
- **Target file:** `src/solver.hpp` (tuyệt đối KHÔNG sửa `src/input.hpp`, `src/output.hpp`, `src/main.cpp`; KHÔNG xóa/ghi đè bất kỳ file lịch sử nào).

---

## 1. Chẩn đoán vấn đề & Động lực

### 1.1. Phân tích dịch chuyển nút thắt sau `v09` ([diff_audit_v09.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/reports/oracle/diff_audit_v09.json))
Sau khi `v09` giảm mạnh `Candidate Blindness` (`!Out: 9.48% → 7.30%`, `!Both: 5.73% → 4.17%`), khoảng trống còn lại trên `STD_25` (`3.9059 pts` tới BKS) tập trung **76.9%** vào 3 họ `gain` (`1.1371`), `risk` (`0.9946`), và `mixed` (`0.8700`). Đặc điểm chung của cả 3 họ:
- **`ΔlogC` đã vượt `ΔlogG`** trở thành nút thắt số 1 (`+0.00210` vs `+0.00180` trên `STD_25`; riêng `gain/risk/mixed` dư `0.30%–0.42%·B`).
- **Độ dịch chuyển vĩ mô lớn** (`max_k = 134–183`, `mean_disp = 12–21`, `shared_pct = 37–44%`): quỹ đạo SA hàm mũ hiện tại (`0.42 → 0.0045`) tiêu tốn `27.6%` thời gian ở vùng nóng (`0.42 → 0.12`) và lấy mẫu `oid == 1` hoàn toàn đều thay vì tập trung phá các cạnh yếu, còn `WDP(14)` gốc chỉ nhìn được cửa sổ 12–14 đỉnh đơn.

### 1.2. Bằng chứng định lượng 1-worker (Giai đoạn A, B & Sàng lọc Giai đoạn 1)
Toàn bộ phép đo chạy tuần tự **1-worker xen kẽ trực tiếp với `v09`**:
1. **Mũi 1 (`alpha_cost`, `beta_disp`, `rho_eff` — [v10_probe_arm1.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v10_probe_arm1.json)):** Tăng `bd_base` tại `ac=1.00` làm điểm giảm đơn điệu (`-0.002 / -0.110 / -0.163`); `rho_eff` thô gây sập `test_03_gain (-0.239)`. **Giữ nguyên 100% `(ac_base=1.00, bd_base=0.10)` và `K_cand = 14/10/8` của `v09`.**
2. **Mũi 2 (Chain-Contracted Optimization — [v10_probe_arm2a_deep.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v10_probe_arm2a_deep.json)):**
   - `Macro-SA` trượt `0/8`.
   - Chuỗi đa tầng **`CWDP`** (`q=0.25/L6 → 0.45/L4 → 0.60/L3`, `K=13`) trên cùng tour cuối đã hội tụ của `v09` cải thiện **6/8 test trên 5 họ (`+0.0466 pts`, `+0.0564 pts` sau polish)** chỉ trong `76.9 ms`, 100% hợp lệ.
   - Bài học Equal-Time ([v10_probe_arm2b.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v10_probe_arm2b.json)): chèn `CWDP` trước Tail Reheat gây hụt/bỏ qua Reheat (`-0.611`), chỉ hiệu quả khi đặt **sau Tail Reheat** thay thế `wdp` lần 2 trong phần dư `<= 0.08s`, và hợp nhất lõi DP với `wdp` để tiết kiệm ~6,000 B.
3. **Mũi 3 — Sàng lọc 15 test `G+R+M` ([v10_stage1_screen15.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v10_stage1_screen15.json)):**
   - `C1_cool3_main` (`Ts > 0.25`): `+0.4879 pts` (`8W/7L`).
   - `C2_weak1_50`: `+0.1378 pts` (`7W/8L`).
   - `C3_cool3_w1_30`: `+0.0802 pts` (`9W/6L`).
   - **`C4_cool3_w1_50` (CHỌN, Waiver `9/15`):** **`+0.9237 pts`** (`+0.8258` trên `diff_audit v09`), dương đều **3/3 họ** (`gain +0.3032`, `risk +0.2772`, `mixed +0.3434`), `9W/6L` (3 trận thua sát `<= 0.023 pts`, tỷ số lợi/hại **`3.05×`**).

---

## 2. Thiết kế thuật toán chi tiết (`v10`)

Xuất phát nguyên trạng từ [solver_v09.hpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/experiments/archive/solver_v09.hpp), giữ nguyên toàn bộ `preprocess`, `rebuild_candidates` (`14/10/8`, `ac=1.00`, `bd=0.10`), `build_c(30)`, `run_global_beam`, `repair_feas`, `polish`, `selective_eject25`, và áp dụng đúng **3 nâng cấp**:

1. **Nâng trần Wall-Clock an toàn (`WALL_TL = 16.00s`):**
   - Giữ cứng `TL = 4.65s` (CPU time), nâng `WALL_TL` từ `12.50s` lên `16.00s` để tránh ngắt sớm trên máy chấm bận trong khi vẫn dưới giới hạn thời gian thực của Codeforces.

2. **`C4_cool3_w1_50` trong `run_sa()`:**
   - **Đường nguội 3 đoạn tập trung vùng chuyển pha (chỉ bật cho Main SA `Ts > 0.25`, giữ Tail Reheat hàm mũ chuẩn):**
     Với `ed = T0 / max(1e-9, Ts)`, `Tm = clamp(0.12 * ed, T1 * 2.0, T0 * 0.90)`, `Tc = clamp(0.008 * ed, T1 * 1.1, Tm * 0.50)`:
     - `pr < 0.12`: $T = T_0 (T_m / T_0)^{\text{pr}/0.12}$ (12% pha nóng)
     - `0.12 <= pr < 0.88`: $T = T_m (T_c / T_m)^{(\text{pr}-0.12)/0.76}$ (**76% vùng chuyển pha `[0.12 → 0.008]·dmed`**)
     - `pr >= 0.88`: $T = T_c (T_1 / T_c)^{(\text{pr}-0.88)/0.12}$ (12% pha lạnh kết tinh)
   - **Weak-Edge Biased `oid == 1` (`50%`):**
     ```cpp
     int u = (nw > 0 && r.u(2) == 0) ? pi[wpos[r.u(u32(nw))] + int(r.u(2))] : r.rng(1, N);
     ```
     Vì `wpos[idx] ∈ [1, N-1]`, chỉ số `wpos[...] + r.u(2)` luôn thuộc `[1, N]`, chọn ngẫu nhiên 1 trong 2 đầu mút của cạnh yếu để thử phá nối từ cả 2 chiều `cand_out` / `cand_in`.

3. **Unified Chain-Contracted WDP hậu Tail Reheat (`wdp(..., tau_q = 1.0, max_clen = 1)`):**
   - Hợp nhất chung lõi DP `wdp()`:
     - Khi `max_clen <= 1`: hành vi tương đương 100% `WDP14_adp` của `v09` (`M = N`, `clen[i] = 1`, mảng phẳng `c_flat`/`c_off`, không cấp phát `c_anc`).
     - Khi `max_clen > 1`: gom các cạnh mạnh liên tiếp (`ew(pi[r], pi[r+1], iqg) > tau` theo phân vị `tau_q`, độ dài chuỗi `<= max_clen`) thành `M` siêu đỉnh với:
       - $O_c = \sum O_u$, $P_c = \sum p^{\text{in}}_u$, biên đầu/cuối `chead[c], ctail[c]`, độ dài `clen[c]`.
       - Cửa sổ vị trí bắt đầu chính xác 100%: $cL[c] = \max_j (L[v_j] - j)$, $cR[c] = \min_j (Rb[v_j] - j)$; kiểm tra hợp lệ trong $O(1)$ qua `pn = real_p0 + mLen[m]`.
       - DAG chính xác 100%: bao đóng bắc cầu `c_anc[c]` trên `bitset<512>` của các siêu đỉnh (đảm bảo không có chu trình vì phân hoạch trên một thứ tự topo hợp lệ).
       - Chi phí nội bộ $\sum I_c$ và cạnh nội bộ bất biến dưới mọi hoán vị của $K$ siêu đỉnh $\implies$ $\Delta\text{Cost} = \sum P_c t'_c - \sum P_c t_c$ và $\Delta G, \Delta E$ trên $K+1$ cạnh biên chính xác tuyệt đối.
   - **Vị trí gọi & Trần thời gian cứng:** Giữ nguyên Main SA đến `4.24s` → `polish` → `wdp(14, 0.15s)` → `polish` → `selective_eject25` → Tail Reheat (`TL - 0.08s`, `Ts = 0.16`, hàm mũ) → `polish` → **chạy chuỗi 3 tầng `CWDP`** (`q=0.25/L6 → 0.45/L4 → 0.60/L3`, `K=13`) trong trần cứng `sw_end = min(TL - 0.01, elap() + 0.08)` (ngắt kiểm tra mỗi `1024` mask) → `polish` nếu có cải thiện.
   - **Khóa dung lượng tự động:** Nếu bản gộp minify vượt `59,500 B`, tự động gỡ Unified CWDP giữ `v09 + WALL_TL=16.00s + C4` (`~57,800 B`).

---

## 3. Phân tích rủi ro & Trường hợp biên

1. **Rủi ro vượt ngưỡng `Max CPU <= 4.72s` ở khe CWDP cuối:**
   - *Phòng vệ:* Khóa cứng `dl = min(TL - 0.01, elap() + 0.08)` (`<= 4.64s`), giới hạn mỗi tầng `<= 0.036s`, và ngắt sớm mỗi `1024` mask bên trong `solve_l()`.
2. **Rủi ro lỗi tính hợp lệ khi nén chuỗi có DAG dày hoặc khoảng chặt:**
   - *Phòng vệ:* Chứng minh toán học `[cL, cR]` và bao đóng `c_anc` là điều kiện đủ chặt cho mọi hoán vị siêu đỉnh; luôn đối chiếu `eval_ex(pi)` và `verify_valid(pi)` trước khi ghi nhận vào `bpi`, giữ chốt `lvp` cuối cùng.
3. **Rủi ro hồi quy trên các họ chưa sàng lọc (`tight_budget`, `dense_dag`, `sparse_path`, `heavy_tail`):**
   - *Phòng vệ:* Không thay đổi `alpha_cost/beta_disp`, `selective_eject25`, `wdp(14)` đầu tiên hay đường nguội Tail Reheat; kiểm chuẩn 1-worker xen kẽ trên trọn 51 test với ngưỡng chống hồi quy cho từng họ chuẩn và `STRESS_8`.
4. **Trường hợp biên ($N = 1$, $U = 0$, `mov.empty()`, `M < 2`):**
   - $N = 1$ trả `{1}` ngay; `N <= 12` chạy `wdp(..., max_clen=1)` chính xác tuyệt đối; trong `wdp` kiểm tra `if (M < 2 || K < 2) return false;`.

---

## 4. Tự kiểm tra Ngưỡng Tin Cậy (5/5 Criteria — ALL PASS)

- [x] **1. Feasibility (PASS):** Toàn bộ ràng buộc hoán vị, DAG, `[L, Rb]`, `Cost <= B` được giữ nguyên ở Phase 1, `run_sa`, `polish`, và chứng minh 100% chính xác ở Unified `wdp`/`cwdp`, kèm `verify_valid(pi)` và fallback `lvp`.
- [x] **2. Complexity & Time Budget (PASS):** `C4` thêm $O(1)$ mỗi `2048` vòng lặp SA và $O(1)$ khi chọn `u` ở `oid==1` (không giảm tốc độ SA); Unified `CWDP` chỉ chạy ở phần dư `<= 0.08s` sau Tail Reheat (trần `TL - 0.01 = 4.64s`), `Peak WS <= 16 MB`.
- [x] **3. Numerical, C++17 & Source Size Safety (PASS):** `int64_t` chính xác, `0 __int128`, tương thích GNU G++17 7.3.0, đúng thứ tự `#ifdef _WIN32 < NOMINMAX < <windows.h>`, mục tiêu minify `<= 59,500 B / 65,535 B` (tự động gỡ CWDP về `~57,800 B` nếu vượt).
- [x] **4. Multi-Family Balance (PASS):** `C4` dương đều trên cả 3 họ lớn nhất (`gain +0.303`, `risk +0.277`, `mixed +0.343`); `CWDP` cải thiện trên 5 họ (`gain`, `mixed`, `tight_budget`, `dense_dag`, `heavy_tail`) mà không ảnh hưởng Main SA.
- [x] **5. Quantitative Acceptance Criteria (PASS — Cổng cứng 51 test 1-worker xen kẽ `v10` vs `v09`):**
  - **Kỹ thuật bắt buộc:** `0/51` Invalid/TLE/RTE/MLE, `16/16` Exact Mini, `Max CPU <= 4.72s`, `Peak WS <= 16.0 MB`, `Size <= 59,500 B`, `0 __int128`, `0 warning`.
  - **Cổng điểm GO (đạt 1 trong 2 mức):**
    - *Mức chuẩn:* `STD_25 >= +0.40 pts` (`>= 15/25 W`), `STRESS_8 >= -0.05 pts`, `ALL_33 >= +0.45 pts` (`>= 20/33 W`), không họ chuẩn nào `< -0.10`.
    - *Mức biên độ lớn:* `STD_25 >= +0.75 pts` (`>= 14/25 W`), `STRESS_8 >= -0.05 pts`, `ALL_33 >= +0.85 pts` (`>= 19/33 W`), không họ chuẩn nào `< -0.12`.

---

## 5. Kết quả thực nghiệm & Quyết định `NO-GO` (51 test 1-worker xen kẽ `v10` vs `v09`)

Nguồn dữ liệu đầy đủ: [bench_v10_bun.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/bench_v10_bun.json), [v10_bundled_check.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v10_bundled_check.cpp).

### 5.1. Cổng kỹ thuật (8/8 PASS)
- **Dung lượng minify (giữ trọn Unified CWDP):** `59,468 / 65,535 B` (`90.74% <= 59,500 B`) — **PASS**
- **`__int128`:** `0` — **PASS**; thứ tự Win32 (`#ifdef _WIN32 < NOMINMAX < windows.h`) — **PASS**; `0 error / 0 warning` — **PASS**
- **Hợp lệ & Biên (`51 / 51`):** `0` Invalid/TLE/RTE/MLE — **PASS**; **Exact Mini:** `16 / 16` Global Optimum — **PASS**
- **Max CPU:** `4.6875s <= 4.72s` — **PASS**; **Peak WS:** `14.34 MB <= 16.0 MB` — **PASS**

### 5.2. So sánh 7 họ `v10` vs `v09` vs `BKS` (1-worker xen kẽ)

| Họ / Suite | N# | `v09_Sum` | `v10_Sum` | `Δ (v10 - v09)` | `BKS_Sum` | `%BKS` | `W/T/L` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `gain` | 5 | `221.7340` | `221.7768` | `+0.0428` | `222.6838` | `99.59%` | `3W/0T/2L` |
| `tight_budget` | 5 | `141.4496` | `141.5614` | `+0.1118` | `141.9104` | `99.75%` | `4W/0T/1L` |
| `risk` | 5 | `192.7888` | `192.9631` | `+0.1743` | `193.6574` | `99.64%` | `4W/0T/1L` |
| `dense_dag` | 5 | `159.5949` | `159.4871` | **`-0.1078`** | `160.1783` | `99.57%` | `0W/2T/3L` |
| `mixed` | 5 | `168.5259` | `168.6778` | `+0.1519` | `170.0026` | `99.22%` | `3W/0T/2L` |
| `sparse_path` | 4 | `150.6175` | `150.5684` | `-0.0491` | `150.9144` | `99.77%` | `2W/0T/2L` |
| `heavy_tail` | 4 | `115.9617` | `115.8536` | **`-0.1080`** | `116.2271` | `99.68%` | `1W/0T/3L` |
| **`STD_25`** | **25** | `884.0932` | `884.4662` | **`+0.3730`** | `888.4324` | `99.55%` | `14W/2T/9L` |
| **`STRESS_8`** | **8** | `266.5792` | `266.4220` | **`-0.1572`** | `267.1414` | `99.73%` | `3W/0T/5L` |
| **`ALL_33`** | **33** | `1150.6724` | `1150.8882` | **`+0.2158`** | `1155.5739` | `99.59%` | `17W/2T/14L` |

*(Vượt BKS 1 test: `test_12_risk_n300.in` đạt `39.8766` vs BKS `39.8473`, `+0.0293`.)*

### 5.3. Bài học rút ra cho `v11`
1. **Phân cực cấu trúc rõ rệt giữa nhóm lỏng (`gain`, `risk`, `mixed`, `tight_budget`: tổng `+0.4808`, `14W/6L`) và nhóm DAG/ràng buộc chặt (`dense_dag -0.1078`, `sparse_path -0.0491`, `heavy_tail -0.1080`):**
   - Nén pha nóng của `cool_3seg_phase` xuống `12%` làm thiếu thời gian vượt rào năng lượng ở giai đoạn đầu trên đồ thị DAG dày (`dense_dag`) và phân phối đuôi nặng (`heavy_tail`).
   - Thiên lệch `50%` vào cạnh yếu `wpos` ở `oid == 1` lặp lại đề xuất vào các cạnh yếu cố định bất khả kháng do DAG/`[L, Rb]` trên `dense_dag` & `sparse_path` (`0W/2T/3L`).
2. **Định hướng cho `v11`:** Nếu tái dùng `cool_3seg_phase` + `weak1_randend`, cần **điều kiện hóa theo độ rơ hình học (`avg_w / N`)** (chỉ kích hoạt trên bài toán lỏng không phải DAG dày/khoảng hẹp, hoặc lọc `wpos` chỉ giữ cạnh có ít nhất 1 đầu mút rơ `L[u] < Rb[u]`), đồng thời tiếp tục khai thác bài toán giảm `ΔlogC` ở tầm vĩ mô.
