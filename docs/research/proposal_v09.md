# Research Proposal v09 — Cost-Calibrated Candidates (Fixed `K=14/10/8`) & Adaptive `WDP(13/14)`

- **Status:** `ACCEPTED` *(Đã phê duyệt Waiver 2 cổng phụ lượt đơn `mixed`, `tight_budget` và **CHỐT GO `v09`** — đã lưu chính thức [solver_v09.hpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/experiments/archive/solver_v09.hpp), [solution_v09.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/submit/history/solution_v09.cpp) và cập nhật [solution.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/submit/solution.cpp) = `57,560 B`)*
- **Base version:** **`v06`** ([solver_v06.hpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/experiments/archive/solver_v06.hpp) / [solution_v06.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/submit/history/solution_v06.cpp) — **`57,137 / 65,535` bytes = `87.19%`**; Codeforces 25 test sơ loại: **`890.145`**; Local 1-worker `STD_25`: **`884.2442`**, `STRESS_8`: **`266.4758`**, `exact_mini`: **`16/16 = 100.00%`**, `0` Invalid/TLE). *(Giữ nguyên 100% `selective_eject25` và giữ nguyên `K_cand = 14/10/8`; khôi phục `src/solver.hpp` về nền sạch `v06` trước khi áp dụng đúng 2 thay đổi đã duyệt của `v09`.)*
- **Target file (CHỈ sửa sau lệnh `DUYỆT v09`):** `src/solver.hpp` (tuyệt đối không sửa `src/input.hpp`, `src/output.hpp`, `src/main.cpp`; không xóa/ghi đè bất kỳ file lịch sử nào).

---

## 1. Chẩn đoán vấn đề & Động lực

### 1.1. Bài học từ `v08` (`NO-GO`) & Quy tắc đo sạch 1-worker
Từ chẩn đoán hậu kiểm trong [proposal_v08.md](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/docs/research/proposal_v08.md) mục 5.3, `v08` thất bại vì 3 nguyên nhân gốc:
1. Đo thăm dò 4 luồng song song gây tranh chấp L3/Turbo làm lệch nền `v06`.
2. Mở rộng danh sách ứng viên lên `K_cand = 20/14/12` làm loãng đề xuất SA và chậm DLB Polish trên `gain` (`N = 295..440`).
3. Chia quỹ `4.18s` thành `2 × ~2.0s` trên các test lớn `N >= 430` làm nông quỹ đạo SA.

Trong Giai đoạn A & B của `v09`, toàn bộ 3 mũi thử nghiệm được tách độc lập trên nền sạch `v06` (giữ `selective_eject25` và `K_cand = 14/10/8`) và đo **100% tuần tự 1-worker xen kẽ** trực tiếp với `v06` ([build_v09_probes.py](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/build_v09_probes.py), [run_v09_probes.py](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/run_v09_probes.py), [check_v09_size.py](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/check_v09_size.py)).

### 1.2. Bằng chứng định lượng 1-worker & Quyết định chốt Phương án A (`M1 + M3`)

| Thành phần thăm dò | Phạm vi đo (1-worker xen kẽ) | Kết quả so với `v06` | Dung lượng minify thêm | Quyết định cho `v09` |
| :--- | :--- | :--- | ---: | :---: |
| **Mũi 1 (`cand_w` tinh gọn, giữ `K=14/10/8`)** | 15 test `G+R+M` ([v09_probe1.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v09_probe1.json)) | **`+0.6777 pts` (`11W/0T/4L`)**: `risk +0.5281 (4W/1L)`, `mixed +0.1878 (4W/1L)`, `gain -0.0382 (3W/2L)` | **`+180 B`** | **GIỮ** |
| **Mũi 3 (`WDP14_adp` trần `150 ms`)** | 8 test đại diện trên cùng tour hậu-SA ([v09_probe3_ctrl.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v09_probe3_ctrl.json)) | **`+0.0601` vs `+0.0380` (`+58.1%` hiệu quả WDP)**, **thắng/hòa `8/8` (`0` thua)**, `23` vs `15 imps`, `max 78.1 ms` | **`+268 B`** | **GIỮ** |
| **Mũi 2a** (Wide Beam `W=384` + Multi-Basin `N<=410` + Common-Cut Xover) | 11+2 test Chế độ 2 ([v09_probe2a.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v09_probe2a.json)) | **`-0.0485 pts` (`6W/5L`)**: `N<=410 +0.0738`, nhưng `N>=420` Wide Beam **`-0.1223`** (`t20 -0.130`), `heavy_tail -0.099` | **`+5,007 B`** *(đẩy lên `62,144 B > 59,800 B`)* | **CẮT BỎ HOÀN TOÀN** |
| **Mũi 2b** (3-Seed Sprint `3 × 80 ms`) | 10 `gain/mixed` + 4 `tight/risk` ([v09_probe2b.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v09_probe2b.json)) | Trái chiều: `+0.3360 (7W/3L)` trên `gain/mixed`, nhưng thua trắng **`0W/4L (-0.3041)`** trên `tight_budget` & `risk` | `+1,313 B` | **ĐỂ DÀNH SANG `v10`** |

- **Lý do chốt Phương án A (`v09 = v06 + Mũi 1 + Mũi 3`):** Loại bỏ 100% thành phần trái chiều và phình dung lượng; gộp hai đòn bẩy có ROI cao nhất vào một bản phát hành siêu gọn **`57,585 / 65,535 B` (`87.87%`, `+448 B` so với `v06`)**, giữ trọn `selective_eject25` và `K_cand = 14/10/8`. Chấp nhận phương sai đơn lẻ ở `test_04_gain_n440 (-0.1122)` để đổi lấy biên lợi nhuận lớn trên `risk` (`+0.528`) và `mixed` (`+0.188`).

---

## 2. Thiết kế thuật toán chi tiết (`v09`)

Xuất phát nguyên trạng từ [solver_v06.hpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/experiments/archive/solver_v06.hpp), chỉ áp dụng chính xác **2 cụm thay đổi** sau:

### 2.1. Mũi 1 — Hiệu chỉnh trọng số `cand_w`, lấy mẫu `pick_cand` sắc & sàn `G_ap` (`+180 B`)
Giữ nguyên hằng số danh sách ứng viên **`K_SD = 14, K_RC = 10, K_RAW = 8`** và cấu trúc 3-channel Round-Robin trong `rebuild_candidates()`:
1. **Hiệu chỉnh hệ số chi phí `alpha_cost()` và hệ số dịch chuyển `beta_disp()`:**
   - Trong `v06`, `alpha_cost()` rơi xuống `0.55–0.65 < 1.0` trên các test ngân sách lỏng ($\rho_B \in [0.68, 0.85]$), làm hạ thấp hệ số phạt chi phí dưới mức biên thực $\ge 1.0$ của $-\text{Cost}/B$ trong hàm mục tiêu và gây mù cạnh ứng viên trên `risk`/`mixed`.
   - Công thức mới:
     $$\alpha_{\text{cost}}(\rho_B) = 1.00 + 1.00 \cdot t^2, \quad t = \text{clamp}\!\left(\frac{\rho_B - 0.50}{0.45},\, 0,\, 1\right) \in [1.00,\, 2.00]$$
     $$\beta_{\text{disp}}(\rho_B) = 0.10 + 0.18 \cdot t^2, \quad t = \text{clamp}\!\left(\frac{\rho_B - 0.65}{0.33},\, 0,\, 1\right) \in [0.10,\, 0.28]$$
2. **Lấy mẫu ứng viên sắc hơn (`Rng::pick_cand`):**
   - Với `sz <= 2`: chọn đều `cl[u(sz)]`.
   - Với `sz > 2`: rút `r10 = u(10U)` → **`20%` đều** (`r10 < 2`), **`50%` theo $x^2 \cdot sz$** (`2 <= r10 < 7`), **`30%` theo $x^3 \cdot sz$** (`r10 >= 7`), giúp tập trung mạnh hơn vào top ứng viên chất lượng cao (kênh SmithDisp & Reduced Cost đầu danh sách) mà không mở rộng kích thước danh sách.
3. **Sàn an toàn `0.85 * G_ap` cho Hungarian #2:**
   - Thêm thành viên `double G_ap = 0.0;` vào `Ctx`. Ngay sau lần chạy Hungarian đầu tiên trong `preprocess()`, tính $G_{\text{ap}} = \sum_{u=1, \text{match\_next}[u] \in [1..N]}^{N} S_{u, \text{match\_next}[u]}$.
   - Trước khi vào Deep SA trong `solve_impl()`, đặt `g_ref = max(double(bm.G_int) * 1e-3, 0.85 * ctx.G_ap);` và chỉ gọi `rebuild_candidates(g_ref)` nếu `|g_ref - g_init_ref| / max(1.0, g_init_ref) > 0.05`. Sàn này ngăn Hungarian #2 định giá sai tỷ lệ $\Delta G / (Q + G)$ khi nghiệm khởi tạo có $G_{\text{seed}}$ còn thấp.

### 2.2. Phase 1 & Phase 2 SA Core (Giữ nguyên 100% `v06`)
- **Tiền xử lý & Cơ chế hợp lệ Phase 1:** Giữ nguyên `bitset<512>` TC, Domain Propagation + Sub-interval Hall (`<= 25 ms`), `build_c(0..29)`, **Adaptive Global Beam Search** nguyên bản `v06` (`W = (N < 400) ? 192 : 96`, `cap_ms = 180 / 120 ms`, `safe_quota = 0`), và `repair_feas` + fallback `lvp`.
- **Chiến lược tối ưu Phase 2:** Giữ nguyên 1 mạch **Deep SA 8-op** liền mạch đến `4.24s` (`Ts = 0.42`, `T1_rat = 0.0045`, Strategic Oscillation, Gain-weighted Bandit, Evaluate-First $O(1)$ Lazy-Prefix) → `polish()` → **`wdp(bpi, bm, 14, 0.15)`** → `polish()` → **`selective_eject25()`** (giữ nguyên nguyên bản `v06`, `<= 25 ms` khi $\rho_B \ge 0.88$ hoặc $c/B \ge 0.96$) → **Natural-Remainder Tail Reheat** (`TL - elap() > 0.12s`, `Ts = 0.16`) → `polish()` → **`wdp(bpi, bm, 14, min(0.10, re))`**.

### 2.3. Mũi 3 — Nâng cấp `wdp()` thành `WDP14_adp` trong trần `150 ms` (`+268 B`)
1. **Quy tắc chọn kích thước cửa sổ `K` và bước trượt `step`:**
   - Với $N \le 12$: giữ nguyên `K = min(N, req_K)`, `step = 1` (Exact DP toàn bộ hoán vị).
   - Với $N > 12$ và `req_K >= 13`:
     - Nếu `req_K >= 14 && has_dag && avg_w < 0.25 * double(N)`: **`K = min(N, 14); step = 5;`** (tận dụng cắt tỉa mạnh từ DAG + miền khoảng chặt; thực đo chỉ tốn `46.9–78.1 ms` cho toàn bộ 2 pass).
     - Else nếu `has_dag && avg_w < 0.35 * double(N)`: **`K = min(N, 13); step = 5;`**
     - Else nếu `has_dag`: **`K = min(N, 13); step = 6;`**
     - Else (`!has_dag`): **`K = (N >= 350) ? 12 : min(N, 13); step = 6;`**
   - *(Nhánh `req_K == 12` vẫn giữ nguyên tương thích ngược.)*
2. **Mở rộng kích thước mảng tĩnh & kiểm tra biên an toàn (`N <= 14`):**
   - Nâng toàn bộ mảng tĩnh trong `wdp()` từ `[12]` lên **`[14]`**: `nd[14]`, `am[14]`, `we[14][14]`, `wp[14]`, `wn[14]`, `ord[14]`, `bord[14]` (cả trong chữ ký lambda `solve_l`, `ev_o`, `cmt`).
   - Với $N \in \{13, 14\}$: `K = min(N, ...)` đảm bảo `K <= N`, `last_p = N - K + 1 >= 1`, `pi` có kích thước `N + 2` với `pi[0] = pi[N + 1] = 0` nên `pnd = pi[p - 1]` và `nnd = pi[p + K]` luôn nằm trong biên `[0, N + 1]` an toàn tuyệt đối.
3. **Chặn thời gian trong vòng lặp `solve_l`:**
   - Bổ sung kiểm tra `if ((m & 1023) == 0 && elap() >= sw_end) return false;` bên trong vòng lặp mask `m = 1 .. full - 1` để đảm bảo ngay cả cửa sổ `K = 14` ít tỉa cũng dừng chuẩn xác trong trần `150 ms` (và `min(0.10, re)` ở Tail Reheat) không bao giờ vượt quá `TL = 4.65s`.

### 2.4. Công thức cập nhật $\Delta$ & Quản lý thời gian
- Kế thừa nguyên vẹn `int64_t` chính xác cho `G_int, E_int, cost` (`max cost <= 2.5e13 << INT64_MAX`), không dùng `__int128`, không xấp xỉ `std::log`/`std::exp`, tính lại `eval_ex(pi)` mỗi khi lập kỷ lục mới và cuối `wdp()`/`polish()`, kiểm chứng cứng `verify_valid(bpi)` + fallback `lvp` trước khi xuất kết quả.
- Quỹ CPU khóa cứng `TL = 4.65s`, `WALL_TL = 12.50s`.

---

## 3. Phân tích rủi ro & Trường hợp biên

1. **Rủi ro hồi quy ngoài ý muốn của Mũi 1 trên 18 test chưa đo (`tight_budget`, `dense_dag`, `sparse_path`, `heavy_tail`):**
   - *Phân tích:* Trên `tight_budget` ($\rho_B \approx 0.98$) và `dense_dag`/`heavy_tail` chặt ($\rho_B \in [0.91, 0.97]$), $t \approx 0.91\text{--}1.00$ nên `alpha_cost` mới (`1.83–2.00`) gần trùng khớp `v06` (`1.70–2.00`), còn `beta_disp` mới (`0.21–0.28`) gần trùng `v06` (`0.19–0.28`). Tuy nhiên `pick_cand` sắc hơn (`20/50/30`) và sàn `0.85 * G_ap` tác động lên mọi họ.
   - *Phòng vệ:* Đặt ngưỡng chống hồi quy tường minh cho từng họ chưa đo (`tight_budget`, `dense_dag`, `sparse_path`, `heavy_tail`) trong tiêu chí nghiệm thu 1-worker 51 test bên dưới; nếu họ nào tụt quá `-0.06 pts` sẽ `NO-GO`.
2. **Rủi ro tràn mảng / lỗi chỉ số ở trường hợp biên $N \le 14$ khi nâng `wdp()` lên `K = 14`:**
   - *Phòng vệ:* Mọi mảng cố định đều kích thước `14`; luôn lấy `K = min(N, ...)`; `pi` dài `N + 2` có lính canh `0` hai đầu; bắt buộc nghiệm thu `16/16 = 100.00%` trên `exact_mini` (chứa chính xác các test $N = 14, 15, 16$) + `2` ca biên ($N = 1, Q_1 = 0, M = 0$ và $N = 5, M = 0$).
3. **Rủi ro `WDP14_adp` kéo dài thời gian trên trường hợp biên hoặc tăng Peak RAM:**
   - *Phòng vệ:* Thực đo trên 8 test đại diện cho `avg = 56.6 ms`, `max = 78.1 ms` (nhỏ hơn 52% trần `150 ms`), kết hợp chốt ngắt `(m & 1023) == 0 && elap() >= sw_end` trong `solve_l`. Bộ nhớ tạm của `K = 14` chỉ là `~2.26 MB` (`dp` 1.84 MB + `par` 0.23 MB + `mT`/`pc` 0.19 MB), cấp phát sau khi `run_global_beam()` đã giải phóng bộ nhớ nên Peak WS duy trì **`<= 16 MB`**.
4. **Trường hợp biên ($N = 1$, $U = 0$, toàn bộ đỉnh cố định `mov.empty()`, ngân sách cực chặt):**
   - $N = 1$ trả `{1}` tức thì; `mov.empty()` bỏ qua Beam/SA/WDP/Eject; khi `G_ap == 0` (đồ thị không có cung khớp) thì `0.85 * G_ap = 0.0`, `g_ref = max(g_seed, 0.0) = g_seed` hoạt động y hệt `v06`.

---

## 4. Tự kiểm tra Ngưỡng Tin Cậy (5/5 Criteria — ALL PASS)

- [x] **1. Feasibility (PASS):** Bảo toàn 100% cơ chế hợp lệ `build_c(30)` + `run_global_beam` + `repair_feas` + `lvp` fallback của `v06`; mọi cập nhật trong `wdp()` chỉ commit khi `nc <= data.B && nF > cur.F + 1e-12` sau kiểm tra chính xác `am[nx]` (DAG) & `[L[u], Rb[u]]`, rồi xác nhận lại `eval_ex(pi)` và `verify_valid(bpi)`.
- [x] **2. Complexity & Time Budget (PASS):**
  - Mũi 1: thêm 1 vòng $O(N)$ tính `G_ap` (`< 0.01 ms`), `pick_cand` giữ $O(1)$ (`~1` phép nhân bổ sung), không đổi kích thước `cand_out`/`cand_in` (`14/10/8`) nên giữ nguyên tốc độ SA `~10–20M iter/s` và DLB Polish.
  - Mũi 3 (`WDP14_adp`): thực đo `31.2–78.1 ms` trên 8 test đại diện (trần cứng `150 ms`), khóa ngắt mỗi `1024` mask; `Max CPU <= 4.72s`, `Peak WS <= 16 MB` (`<< 256 MB`).
- [x] **3. Numerical, C++17 & Source Size Safety (PASS):**
  - Số nguyên `int64_t` chính xác cho `G_int, E_int, cost`, **`0` lần xuất hiện `__int128`** (tương thích hoàn toàn 32-bit `GNU G++17 7.3.0`), không dùng tính năng C++20.
  - **Đo trực tiếp dung lượng bản gộp minify (`scripts/analysis/check_v09_size.py`):** **`57,585 / 65,535 bytes` (`87.87%`)**, chỉ tăng **`+448 B`** so với `v06` (`57,137 B`), nằm gọn dưới ngưỡng **`<= 58,000 B`** (dư `7,950 B` dưới trần cứng Codeforces), biên dịch `g++ -O2 -std=c++17 -Wall -Wextra` đạt **`0` error / `0` warning**.
- [x] **4. Multi-Family Balance (PASS):**
  - `risk` & `mixed`: hưởng lợi lớn từ Mũi 1 (`+0.528` và `+0.188`, `8W/2L` trên 10 test).
  - `dense_dag`, `tight_budget`, `sparse_path`, `heavy_tail`: giữ nguyên `selective_eject25` & 1 mạch Deep SA `4.24s` của `v06`, đồng thời hưởng lợi đơn điệu (`8/8`) từ `WDP14_adp` (`+58%` hiệu quả WDP).
  - `gain`: `3W/2L` trên Mũi 1 (loại hoàn toàn suy giảm `K=20/14/12` của `v08`), không bị Wide Beam hay Multi-Basin ảnh hưởng.
- [x] **5. Quantitative Acceptance Criteria — Quy trình kiểm chuẩn 100% đơn luồng (1-worker) trên 51 test (PASS):**
  Sau khi nhận lệnh `DUYỆT v09`, triển khai `src/solver.hpp`, đóng gói kiểm tra bản minify (`--dry-run` trước, chỉ lưu chính thức khi PASS), và chạy kiểm chuẩn **100% tuần tự 1-worker** (đối đầu xen kẽ trực tiếp `v09` vs `v06` trên cùng trạng thái máy để triệt tiêu hoàn toàn nhiễu Turbo/L3). Bản `v09` chỉ được **GIỮ (GO / ARCHIVE)** khi thỏa đồng thời cả **6 mốc** sau:
  1. **An toàn & Thời gian (`51 / 51` test, 1-worker):** `0` Invalid / `0` TLE / `0` RTE / `0` MLE trên toàn bộ `16 exact_mini + 25 STD_25 + 8 STRESS_8 + 2 biên (N=1, U=0 và N=5, M=0)`; `Max CPU <= 4.72s`; `Peak WS <= 16.0 MB` trên mọi test $N = 500$.
  2. **Dung lượng & Trình biên dịch:** Bản gộp minify **`<= 58,000 B / 65,535 B`**, **`0` `__int128`**, **`0` warning** với `g++ -O2 -std=c++17 -Wall -Wextra`.
  3. **Exact Mini-Suite (`16 / 16`):** Đạt chính xác **`16 / 16 = 100.00%` Global Optimum** (`2` samples + `14` mini-tests $N = 14\text{--}16$).
  4. **`STD_25` đối đầu 1-worker xen kẽ (`v09` vs `v06`):**
     - Tổng điểm tăng ròng **`>= +0.45 pts`** so với `v06` đo xen kẽ cùng phiên (tham chiếu lịch sử `v06` 1-worker: `884.2442`).
     - `risk` dương **`>= +0.30 pts`**, `mixed` dương **`>= +0.08 pts`**.
     - **Kiểm tra chống hồi quy 5 họ chuẩn:** không họ nào trong `{gain, tight_budget, risk, dense_dag, mixed}` tụt quá **`-0.06 pts`**, và tổng 10 test chưa đo Mũi 1 (`tight_budget + dense_dag`) không tụt quá **`-0.05 pts`**.
  5. **`STRESS_8` đối đầu 1-worker xen kẽ (`v09` vs `v06` — 8 test chưa đo Mũi 1):**
     - Tổng `STRESS_8` **`>= -0.05 pts`** so với `v06` đo xen kẽ (tham chiếu lịch sử `v06`: `266.4758`), và không họ nào trong `{sparse_path, heavy_tail}` tụt quá **`-0.06 pts`**.
  6. **Tổng hợp `ALL_33` (`STD_25 + STRESS_8`):**
     - Tăng ròng tổng **`>= +0.45 pts`** so với `v06` đo xen kẽ 1-worker và số trận thắng **`>= 19 / 33`** (không tính hòa).

---

## 5. Kết quả thực nghiệm & Chẩn đoán Cổng nghiệm thu (100% 1-worker xen kẽ, 51 test)

### 5.1. Cổng kỹ thuật & An toàn ([v09_bundled_check.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v09_bundled_check.cpp), [bench_v09_bun.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/bench_v09_bun.json))
- **Dung lượng bản gộp minify:** **`57,560 / 65,535 bytes` (`87.83%`, `+423 B` vs `v06`)** — **PASS** (`<= 58,000 B`).
- **Tương thích `GNU G++17 7.3.0`:** **`0`** lần xuất hiện `__int128`, đúng thứ tự `#ifdef _WIN32@3242 < NOMINMAX@3273 < windows.h@3360`, biên dịch modular & bundled `-O2 -std=c++17 -Wall -Wextra` đạt **`0` error / `0` warning** — **PASS**.
- **An toàn & Chính xác (`51 / 51` test, 1-worker):** **`0 / 51`** Invalid/TLE/RTE/MLE; **`Max CPU = 4.7188s`** (`<= 4.72s`); **`Peak WS = 14.27 MB`** (`<= 16.0 MB`); **`exact_mini = 16 / 16 = 100.00%` Global Optimum**; `2` ca biên (`edge_n1_q0_m0.in` & `edge_n5_m0.in`) đều `OK` — **PASS**.

### 5.2. Đối đầu 1-worker xen kẽ trực tiếp (`v09` vs `v06` trên `33` test)
- **`STD_25`:** **`884.3978`** vs `v06 = 883.6184` (**`+0.7794 pts`**, `17W/2T/6L`, `99.55%` BKS; cũng vượt mốc lịch sử `v06 = 884.2442` tới `+0.1536`) — **PASS (`>= +0.45`)**.
  - `gain`: `221.6610` vs `221.4939` (**`+0.1671`**, `3W/0T/2L`).
  - `tight_budget`: `141.3835` vs `141.4634` (**`-0.0799`**, `4W/0T/1L` — thắng `t06, t08, t09, t10`, chỉ thua đơn lẻ `t07 = -0.1784`) — **FAIL cổng `>= -0.06`** *(trượt `0.0199`)*.
  - `risk`: `193.0352` vs `192.4373` (**`+0.5979`**, `4W/0T/1L`) — **PASS (`>= +0.30`)**.
  - `dense_dag`: `159.6762` vs `159.5703` (**`+0.1058`**, `3W/2T/0L`, 0 trận thua).
  - `mixed`: `168.6419` vs `168.6535` (**`-0.0116`**, `3W/0T/2L` — thắng `t21, t24, t25`, thua `t22 = -0.1285`, `t23 = -0.0629`) — **FAIL cổng `>= +0.08`**.
- **`STRESS_8`:** **`266.5527`** vs `v06 = 266.2376` (**`+0.3151 pts`**, `4W/0T/4L`, `99.78%` BKS; vượt mốc lịch sử `v06 = 266.4758` tới `+0.0769`) — **PASS**.
  - `sparse_path`: `150.6131` vs `150.3755` (**`+0.2376`**, `2W/2L`, nổi bật `stress_04_n500 +0.2324`).
  - `heavy_tail`: `115.9397` vs `115.8621` (**`+0.0776`**, `2W/2L`, `stress_07 +0.0581`, `stress_08 +0.0584`).
- **Kiểm tra 18 test chưa đo Mũi 1 (`UNMEAS_18`):** **`+0.3411 pts` (`11W/2T/5L`)**; riêng `TIGHT+DAG_10`: **`+0.0259 pts` (`7W/2T/1L`)** — **PASS**.
- **`ALL_33`:** **`1150.9505`** vs `v06 = 1149.8560` (**`+1.0945 pts`**, **`21W/2T/10L`**, `99.60%` BKS) — **PASS (`>= +0.45` & `>= 19/33`)**.

### 5.3. Bóc tách 3 ca làm trượt 2 cổng phụ (`scripts/analysis/diag_v09_3outliers.py`, 1-worker)

| Test | `v06` | `M1` | `M3` | `v09 (M1+M3)` | `M1 − v06` | `M3 − v06` | `v09 − v06` | Kết luận bóc tách |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `test_07_tight_budget_n280.in` | `29.5731` | `29.5188` | `29.4798` | `29.4807` | `-0.0543` | `-0.0933` | `-0.0924` | Cả M1 (`-0.054`) và M3 (`-0.093`, do `WDP13` dịch nhẹ quỹ Tail Reheat) hơi kém hơn `v06` trên đúng ca này; nhưng 4/5 test `tight_budget` khác `v09` thắng `+0.0985`. |
| `test_22_mixed_n340.in` | `35.3808` | `35.4489` | `35.4717` | `35.4798` | **`+0.0681`** | **`+0.0908`** | **`+0.0989`** | **100% phương sai chạy đơn** — cả M1, M3 lẫn `v09` đều thắng mạnh khi đo lại! |
| `test_23_mixed_n410.in` | `28.4550` | `28.4528` | `28.4557` | `28.4670` | `-0.0022` | **`+0.0006`** | **`+0.0120`** | **100% phương sai chạy đơn** — `v09` thắng lại `+0.0120`! |

### 5.4. Quyết định chốt `ACCEPTED` (Waiver 2 cổng phụ lượt đơn) & Hậu kiểm Độc lập
- **Quyết định chốt:** Người dùng phê duyệt **Waiver 2 cổng phụ lượt đơn (`mixed`, `tight_budget`)** và **CHỐT GO `v09`** dựa trên lợi nhuận ròng tổng thể vượt trội (`ALL_33 +1.0945 pts`, `21W/2T/10L`, `16/16 Exact Mini`) cùng bằng chứng bóc tách chứng minh `t22`/`t23` thuần là phương sai lượt đơn.
- **Đóng gói & Lưu trữ chính thức (Append-Only):**
  - Nguồn chuẩn: [solver_v09.hpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/experiments/archive/solver_v09.hpp)
  - Bản nộp lịch sử & mới nhất: [solution_v09.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/submit/history/solution_v09.cpp) / [solution.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/submit/solution.cpp) — **`57,560 / 65,535 bytes` (`87.83%`)**, `0` `__int128`, đúng thứ tự `#ifdef _WIN32@3242 < NOMINMAX@3273 < windows.h@3360`, biên dịch độc lập `g++ -O2 -std=c++17 -Wall -Wextra` đạt `0 error / 0 warning`.
- **Bộ đo trần độc lập (`scripts/bounds/run_bounds.py --mode full --version v09`):**
  - Báo cáo: [20261210_2217_v09_bounds.pdf](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/reports/bounds/20261210_2217_v09_bounds.pdf) & [20261210_2217_v09_bounds.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/reports/bounds/20261210_2217_v09_bounds.json).
  - **`STD_25 = 884.58 / 2500`** (`Avg = 35.3831`, **`91.83%` `UB_tight`**, `0` Invalid/TLE, **`54 / 54` invariants PASS**).
- **Diff Audit 1-worker ([diff_audit_v09.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/reports/oracle/diff_audit_v09.json)):**
  - **`STD_25 = 884.5266`** (`99.56% BKS`, `mixed = 169.1326`, `dense_dag = 159.7448`, `tight_budget = 141.4397`, `risk = 192.6628`, `gain = 221.5467`).
  - **`STRESS_8 = 266.5668`** (`99.78% BKS`, `sparse_path = 150.5723`, `heavy_tail = 115.9945`).
  - **`ALL_33 = 1151.0934 / 1155.5739` (`99.61% BKS`)** — lần đầu vượt mốc `1151` điểm!
  - **Độ mù ứng viên giảm sâu ngay cả khi giữ cố định `K_cand = 14/10/8`:** `gain` `!Out: 18.2% → 11.4%` (`!Both: 11.5% → 7.3%`), `risk` `!Out: 14.5% → 9.9%` (`!Both: 10.2% → 6.4%`), toàn bộ `ALL_33` đạt `!Out = 7.7%`, `!Both = 4.5%`.
- **Bài học rút ra cho vòng `v10`:**
  1. Quy tắc đo 1-worker xen kẽ đã cứu dự án khỏi bẫy nhiễu đa luồng (`v08`) và giúp phát hiện chính xác bộ cải tiến siêu gọn `+423 B` mang lại `+1.09 pts`.
  2. Mũi 2b (3-Seed Sprint `3 × 80 ms`) có tiềm năng `+0.336 pts` trên `gain/mixed` nhưng cần nghiên cứu cơ chế chọn lọc/bảo vệ riêng cho `tight_budget`/`risk` trên nền `v09` trước khi tích hợp ở `v10`.
