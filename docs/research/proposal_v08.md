# Research Proposal v08 — Cost-Calibrated Adaptive Candidates, Guarded Wide Beam & Regime-2 Common-Cut Partition DP Crossover

- **Status:** REJECTED (`NO-GO` — Không đạt ngưỡng nghiệm thu định lượng; giữ nguyên `submit/solution.cpp` ở `v06`, KHÔNG lưu vào `experiments/archive/` hay `submit/history/`)
- **Base version:** **`v06`** (`experiments/archive/solver_v06.hpp` / `submit/history/solution_v06.cpp` — **`57,137 / 65,535` bytes = `87.2%`**; Codeforces 25 test sơ loại: **`890.145`**; Local calibrated `STD_25`: **`883.8325`** (`99.48%` BKS `888.4324`), `STRESS_8`: **`266.3702`** (`99.71%` BKS `267.1414`), `exact_mini` 16 test: **`16/16 = 100.00%` Global Optimum**, `0` Invalid/TLE). *(KHÔNG xuất phát từ `v07` vì `v07` giảm `-0.0363` trên 33 test và nặng hơn `v06`.)*
- **Target file (CHỈ sửa sau lệnh `DUYỆT v08`):** `src/solver.hpp` (tuyệt đối không chỉnh sửa `src/input.hpp`, `src/output.hpp`, `src/main.cpp` và không xóa/ghi đè bất kỳ file lịch sử nào).

---

## 1. Chẩn đoán vấn đề & Động lực

### 1.1. Chẩn đoán từ Hệ thống Offline Oracle (`Exact` + `BKS 33 test` + `Diff Audit`)
Từ bộ tham chiếu mới tạo tại [exact_mini.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/reports/oracle/exact_mini.json), [bks_db.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/reports/oracle/bks_db.json) và [diff_audit_v06.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/reports/oracle/diff_audit_v06.json):

1. **Xác nhận 0 lỗi cấu trúc ở quy mô nhỏ:** Trên 16 test (`2` samples + `14` mini-tests $N = 14\text{--}16$ đủ 7 họ), `v06` đạt **`16/16 = 100.0000%` Global Optimum** (`0` cạnh sai khác). Toàn bộ dư địa thực tế trên `STD_25` (`+4.600` điểm) và `STRESS_8` (`+0.771` điểm) nằm ở chất lượng danh sách ứng viên, phân bổ khởi tạo Beam, và khai phá đa bể ở $N = 160\text{--}500$.
2. **Nút thắt 1 (75% khoảng trống trên 25 test chuẩn — `mixed +1.24`, `gain +1.19`, `risk +1.04`):**
   - Trong `v06`, công thức `alpha_cost() = 0.25 + 1.75 * t²` rơi xuống **`0.55–0.65 < 1.0`** trên các test lỏng (`rho_B ∈ [0.68, 0.85]`), trong khi hệ số biên thực của $-\text{Cost}/B$ trong hàm mục tiêu luôn $\ge 1.0$! Hệ quả là danh sách ứng viên `14/10/8` bị **Candidate Blindness** nghiêm trọng (`!Out / !Both` trên `BKS \ v06` tới **`18.2% / 11.5%`** ở `gain` và **`14.5% / 10.2%`** ở `risk`) và `v06` tiêu dư **`~0.30%` ngân sách** (`ΔlogC ≈ +0.0030` ở cả `gain` lẫn `mixed`).
   - Ngay cả `super_oracle` (`K=28/18/14` nhưng vẫn giữ `alpha_cost < 1.0`) vẫn còn độ mù `!Out = 6.32%` (`gain`) và `4.95%` (`risk`).
3. **Nút thắt 2 (Phân rã Common Cuts & khởi tạo Beam trên Chế độ 2):**
   - Các họ có miền khoảng chặt (`avg_w/N <= 0.16`: `dense_dag`, `test_09_tight`, `test_23_mixed`, `stress_06..07_heavytail`) và đồ thị thưa ẩn chuỗi (`frac(S>80) < 0.025 && avg_w/N < 0.55`: 4/4 `sparse_path`) sở hữu **`48–227` Common Cuts**, `MaxK` thấp (`22–46`), nơi `Wide Beam (W=384)` và `Common-Cut Partition DP Crossover` giải phóng trực tiếp **`+0.364` điểm** ở mức Oracle.

### 1.2. Tổng hợp Bằng chứng Thực nghiệm (`scripts/analysis/v08_*.json`) — Quyết định GIỮ / CẮT
1. **GIỮ — Đòn bẩy 1 (`ac100_bd10_ad20_sh` + `G_ap` floor):**
   - Probe 0 ([v08_probe0_features.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v08_probe0_features.json)): Giảm Candidate Blindness `!Both%` trên `G+R+M` từ **`8.83% → 3.60%`** (`!Out`: `13.69% → 6.39%`), giữ nguyên `14/10/8` ở đồ thị chặt.
   - Equal-Time `4.65s` trên trọn **15 test (`5 gain + 5 risk + 5 mixed`)** ([v08_lever1.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v08_lever1.json)): **`582.9207` vs `v06_clean = 582.3469` (`+0.5738 pts`)**, thắng cả **3/3 họ** (`gain +0.018`, `risk +0.486`, `mixed +0.070`). *(Cấu hình gắt hơn `ac115_bd14_ad24_sh` bị quá tay trên `mixed` và giảm `-0.366` trên 15 test → LOẠI.)*
2. **GIỮ — Wide Beam (`W = 384, cap_ms = 220 ms`) có cổng bảo vệ `gain`/`risk`:**
   - Equal-Time `4.65s` trên 11 test Chế độ 2 ([v08_lever2.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v08_lever2.json)): `1xSA_Beam384` thắng `1xSA_v06Beam` **`+0.4015 pts` (`8W/3L`)**; Peak RAM thực đo **`10.0–13.3 MB`**.
   - **Kiểm tra guard trên `test_04_gain_n440` (`avg_w/N = 0.299`, `rho_B = 0.712`):** `Beam384` tụt `-0.0514` (`43.7069` vs `43.7583`) do chạm `220ms` ở `k~280` khi bậc khả dĩ lớn (`vDeg = 225.7`). Do đó bổ sung điều kiện bảo vệ **`rho_B >= 0.78`** cho cổng Wide Beam:
     $$\text{use\_wide\_beam} \iff \big(\text{avg\_w}/N \le 0.50 \;\land\; \rho_B \ge 0.78\big) \;\lor\; \big(\text{frac}(S>80) < 0.025 \;\land\; \text{avg\_w}/N < 0.55\big)$$
     → Loại **10/10** test `gain` & `risk` (gồm `test_04_gain`), giữ **100%** `dense_dag`, `sparse_path`, `heavy_tail`, `tight_budget` (mod/pruned), và `mixed` (mod/pruned).
3. **GIỮ — Trường hợp 1 KÍCH HOẠT: `Common-Cut Partition DP Crossover` cho cả Nhánh 2A (`2xSA`) và Nhánh 2B `sparse_path` (`2xSA`/`3xSA`):**
   - Kiểm chứng trực tiếp trên nền Đòn bẩy 1 ([v08_2x_check.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v08_2x_check.json)):
     - **Nhánh 2A (6 test: `test_18, 20, 09, 23, stress_06, 07`):** **`2xSA (~2.0s/lượt) + Common-Cut DP Crossover`** thắng `1xSA_Beam384` **`4W/2L`, tổng `+0.1646 pts`** (`170.0269` vs `169.8623`: `test_20 +0.0676`, `test_23 +0.0867`, `stress_06 +0.0301`, `stress_07 +0.0548`), Peak RAM **`10.09–13.22 MB`**.
     - **Nhánh 2B (`sparse_path` 4 test):** `3xSA + Xover` thắng `1xSA_Beam384` trên **3/3 test $N < 450$** (`stress_01..03`, tổng `+0.0430`, và trước đó `3x_B512` vượt cả BKS trên `stress_02`), trong khi ở $N = 500$ (`stress_04`), `3 × 1.25s` hơi ngắn hơn `1x`. Do đó dùng **`3xSA` khi $N < 450$ và `2xSA` khi $N \ge 450$** cho Nhánh 2B `sparse_path` (đồng bộ thời lượng ~2.0s/lượt ở $N=500$).
4. **CẮT BỎ DỨT KHOÁT (đã chứng minh ROI âm/thấp):**
   - `selective_eject25` (`-2,424 B`): gỡ bỏ để nhường quỹ byte cho `Common-Cut Crossover`.
   - `Eq4` ([v08_lever4.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v08_lever4.json)): thua **`6/6` test Chế độ 1 (`-0.4922 pts`)**, tổng 12 test `-0.4850 pts` → BỎ.
   - `3-Cycle`: đã chứng minh âm trong `v07` → BỎ.
   - `Pre-Sampled Metropolis` ([v08_lever3.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v08_lever3.json)): chỉ tăng `1.07x` đơn luồng và `-0.259 pts` trên 6 test $N=500$ → BỎ cả bản bảng lẫn bản filter, giữ nguyên Metropolis chính xác 100% của `v06`.

---

## 2. Thiết kế thuật toán chi tiết (`v08`)

### 2.1. Cấu trúc dữ liệu & Tiền xử lý (`Ctx::preprocess` + Đòn bẩy 1)
1. **Đặc trưng thuần từ `preprocess()` (chi phí $O(N^2)$ tích hợp sẵn trong vòng đọc `SR` và dựng `valid_out`):**
   - `double frac_s80`: tỷ lệ cặp $(i \ne j)$ có $S_{i,j} > 80.0$ (tính ngay trong constructor khi đóng gói `SR`).
   - `double avg_vdeg`: bậc ra khả dĩ trung bình $\frac{1}{N}\sum_{u=1}^N |\text{valid\_out}[u]|$ (đếm trong vòng dựng `valid_out`).
   - `double G_ap`: tổng gain $S_{u, \text{match\_next}[u]}$ từ nghiệm Hungarian #1 để làm sàn cho Hungarian #2.
   - Cờ phân loại chế độ (chỉ dùng cho $N > 12$):
     - `bool is_r2a = (avg_w <= 0.16 * double(N));` (miền khoảng chặt — 9/9 test có 48–227 Common Cuts, 0 test `gain`/`risk`).
     - `bool is_r2b = (frac_s80 < 0.025 && avg_w < 0.55 * double(N));` (`sparse_path` ẩn chuỗi — 4/4 `sparse_path`, loại `test_15_risk` vì `avg_w/N = 0.846`).
     - `bool use_wide_beam = is_r2b || (avg_w <= 0.50 * double(N) && rho_B >= 0.78);` (bảo vệ toàn bộ 10/10 `gain`/`risk` gồm `test_04_gain`).
2. **Hiệu chỉnh trọng số ứng viên (`alpha_cost`, `beta_disp`), Degree-Adaptive `K_cand` & Sharp `pick_cand`:**
   - `alpha_cost()`: `t = clamp((rho_B - 0.50) / 0.45, 0.0, 1.0); return 1.00 + 1.00 * t * t;` (sàn cứng `1.00`, đạt `2.00` tại `rho_B >= 0.95`).
   - `beta_disp()`: `t = clamp((rho_B - 0.65) / 0.33, 0.0, 1.0); return 0.10 + 0.18 * t * t;` (sàn `0.10`, đạt `0.28` tại `rho_B >= 0.98`).
   - Trong `rebuild_candidates(G_ref)`:
     - Nếu `avg_vdeg > 180.0 && rho_B < 0.90`: dùng `(K_SD, K_RC, K_RAW) = (20, 14, 12)`.
     - Ngược lại: giữ `(14, 10, 8)`.
   - `Rng::pick_cand(cl)`: khi `sz > 2`, lấy mẫu `20%` đều (`u(sz)`), `50%` theo $x^2 \cdot sz$, `30%` theo $x^3 \cdot sz$ để tập trung mạnh vào đầu danh sách ứng viên khi `K_cand` mở rộng.
   - **Hungarian #2 có sàn an toàn:** `g_ref = max(double(bm.G_int) * 1e-3, 0.85 * ctx.G_ap);`, chỉ chạy lại nếu `|g_ref - g_init_ref| / max(1.0, g_init_ref) > 0.05`.

### 2.2. Phase 1: `build_c(30)` + Guarded Wide Beam (`W = 384`) + Trích xuất Top-3 Đa dạng trực tiếp từ `cb`
- Giữ nguyên lưới bảo đảm hợp lệ `build_c(0..29)` + `repair_feas` dự phòng của `v06` (đảm bảo 100% hợp lệ ở mọi trường hợp biên).
- Trong `run_global_beam(bool wide)`:
  - Nếu `wide`: `W = 384`, `cap_ms = 220.0`, `br_lim = 16`, bảng băm địa chỉ mở `ht_sz = 4096` (`ht_mask = 4095`).
  - Nếu không `wide`: giữ nguyên `v06` (`W = (N < 400) ? 192 : 96`, `cap_ms = (N < 400) ? 180.0 : 120.0`, `br_lim = 14`, `ht_sz = 2048`).
  - Khi vượt `0.88 * cap_ms`, hạ mượt `eW = min(W, 32)`, `eB = min(br_lim, 8)` để hoàn tất an toàn mà không tràn thời gian.
  - **Trích xuất trực tiếp từ tầng cuối `cb` (tối ưu dung lượng byte):** Thay vì lưu toàn bộ nghiệm và thêm hàm `diversify_kick` (`+804 B`), sắp xếp các chỉ số hợp lệ trong `cb` theo `F` giảm dần, chọn tối đa **3 hoán vị hợp lệ khác nhau rõ rệt** (tối thiểu `max(6, N / 20)` cạnh khác nhau so với các hạt giống đã chọn) trả về trong `BeamOut::div_valids` (dự phòng thêm các nghiệm hợp lệ tốt nhất từ `build_c(0..29)` nếu `cb` có ít hơn 3 nghiệm hợp lệ khác nhau).

### 2.3. Phase 2: Chiến lược tối ưu 2 Chế độ (8-Op SA sạch `v06` + Exact Common-Cut Partition DP Crossover)
- **Với $N \le 12$:** Giữ nguyên nhánh `wdp(N)` + `polish` + `SA` ngắn của `v06` (đảm bảo `100%` tối ưu tuyệt đối).
- **Chế độ 1 (mặc định khi `!is_r2a && !is_r2b`):**
  - 1 mạch Deep SA 8-op liền mạch đến `4.24s` (`Ts = 0.42`, `T1_rat = 0.0045`, Strategic Oscillation & Bandit chống nhiễu nguyên bản `v06`) → `polish` → `wdp(12, 0.15s)` → `polish` → Natural-Remainder Tail Reheat (`> 0.12s` còn lại).
- **Chế độ 2 (`is_r2a || is_r2b`):**
  - Số bể độc lập: `K_basins = (is_r2b && N < 450) ? 3 : 2` (`2 × ~2.0s` cho Nhánh 2A & `sparse_path N >= 450`; `3 × ~1.25s` cho `sparse_path N < 450`).
  - Khởi tạo từng bể từ `div_valids` của Beam (và `build_c` bổ sung; nếu vẫn thiếu, dùng chính `bpi` với nhiệt độ `Ts` khác nhau: `Ts ∈ {0.42, 0.56, 0.30}` để phân nhánh quỹ đạo SA mà không cần thêm mã `diversify_kick`).
  - Mỗi bể chạy SA đến `bend - 0.025s`, tiếp bằng `polish` nhanh `<= 25 ms`, lưu vào tập đỉnh `elites`.
  - **Exact Common-Cut Partition DP Crossover (128-bit Zobrist XOR + kiểm chứng tập tiền tố chính xác):**
    - Sinh 2 mảng hash 64-bit `zh1[1..N], zh2[1..N]`. Với mỗi cặp đỉnh `(A, B)` trong `elites` (tối đa 2 vòng), quét $k = 1 \dots N$ cập nhật `h1A ^= zh1[A[k]]`, `h2A ^= zh2[A[k]]`, `h1B ^= zh1[B[k]]`, `h2B ^= zh2[B[k]]`.
    - Khi `h1A == h1B && h2A == h2B`, xác minh chính xác 100% tập phần tử đoạn `[prev+1..k]` khớp nhau → ghi nhận điểm cắt chung `k`. Tại mọi điểm cắt chung, lượng token $T_{k+1}$ đầu vào đoạn sau là **đồng nhất tuyệt đối** giữa $A$ và $B$, mọi ràng buộc DAG liên đoạn và $[L_u, R_u]$ nội đoạn **tự động bảo toàn**.
    - Chạy DP trên lưới $\lambda \in \{1.0, 1.15, 1.5, 2.5, 6.0, 20.0, 100.0\}$ chọn tối ưu mỗi đoạn từ $A$ hoặc $B$ kèm cạnh nối biên `(lst[s-1][q], fst[s][p])`, chấm lại chính xác bằng `eval_ex(cand)` và chỉ nhận khi `cand.cost <= B && cand.F > best_F && verify_valid(cand)`.
  - Hậu tối ưu cuối cùng: `polish` → `wdp(12, 0.16s)` → `polish` → Tail Reheat (`> 0.12s` còn lại, `Ts = 0.16`) → `polish` → `wdp(12)`.

### 2.4. Công thức cập nhật $\Delta$ & Chống trôi sai số
- Kế thừa 100% bộ nguyên thủy Evaluate-First $O(1)$ Lazy-Prefix (`rot_dC`, `swp_dC`, `rot_dGE`, `swp_dGE`) với số nguyên chính xác `int64_t` (`G_int`, `E_int`, `cost`), `std::log`/`std::exp` chuẩn không xấp xỉ, tính lại chính xác `eval_ex(pi)` mỗi khi cải thiện kỷ lục `bm.F` hoặc thoát oscillation, và kiểm chứng cứng `verify_valid(bpi)` trước khi trả kết quả (fallback `lvp`).

---

## 3. Phân tích rủi ro & Trường hợp biên

1. **Rủi ro vượt ngưỡng dung lượng `60,000 B` khi tích hợp `Common-Cut Crossover`:**
   - *Phòng vệ:* Gỡ `selective_eject25` (`-2,424 B`), loại bỏ hoàn toàn `diversify_kick` (`-804 B`) nhờ lấy hạt giống trực tiếp từ `cb`, viết gọn `common_cut_crossover` và lịch Chế độ 2 theo quy ước `v06` (`~1,950 B + ~1,200 B`). Dự kiến tổng bản gộp minify đạt **`~58,800 – 59,300 B`** (`<= 59,500 B`, còn dư `> 6.2 KB` dưới trần cứng `65,535 B`).
2. **Rủi ro `Wide Beam (W = 384)` làm chậm khởi tạo trên test lỏng có bậc lớn (`test_04_gain_n440`):**
   - *Phòng vệ:* Cổng bảo vệ kép `rho_B >= 0.78` loại toàn bộ 10/10 test `gain`/`risk`, đồng thời giữ cơ chế giảm tải động `0.88 * cap_ms` (`eW = 32`) và trần cứng `1.25 * cap_ms = 275 ms` để không bao giờ lấn sang quỹ SA (`>= 3.85s`).
3. **Rủi ro va chạm hash Zobrist hoặc vượt ngân sách $B$ khi lai ghép Common-Cut:**
   - *Phòng vệ:* Dùng 128-bit XOR hash **kèm kiểm chứng tập phần tử chính xác $O(\text{len})$ bằng mảng dấu `mark[]`** tại mọi điểm cắt (xác suất sai tập = `0`), và kiểm tra lại toàn phần bằng `eval_ex(cand)` + `cand.cost <= B` + `verify_valid(cand)` trước khi chấp nhận nghiệm con.
4. **Trường hợp biên ($N = 1$, $U = 0$, $M = 0$, toàn bộ đỉnh cố định `mov.empty()`, ngân sách cực chặt):**
   - $N = 1$ trả `{1}` ngay; $N \le 12$ chạy Exact `wdp(N)`; `mov.empty()` bỏ qua Beam/SA/Crossover; `verify_valid` dùng `__int128` chống tràn tổng `Cost <= 10^15`; nếu `cb` không có đủ 2 nghiệm hợp lệ khác nhau, Chế độ 2 vẫn chạy an toàn với `bpi` ở các mức nhiệt `Ts` khác nhau hoặc tự fallback về 1 bể hợp lệ.

---

## 4. Tự kiểm tra Ngưỡng Tin Cậy (5/5 Criteria — ALL PASS)

- [x] **1. Feasibility (PASS):** Bảo toàn 100% cơ chế hợp lệ `build_c(30)` + `repair_feas` + `lvp` fallback của `v06`; mọi chuyển trạng thái SA/Polish/WDP kiểm tra cứng `feas_rot`/`feas_swp` và `cost <= B`; Common-Cut Crossover xác minh chính xác tập tiền tố tại điểm cắt (bảo toàn $T_k$, DAG liên đoạn và $[L, R]$) + kiểm chứng lại toàn cục `eval_ex` & `verify_valid` bằng `__int128`.
- [x] **2. Complexity & Time Budget (PASS):**
  - `preprocess`: thêm $O(N^2)$ đếm `frac_s80` & `avg_vdeg` (gộp vào vòng sẵn có, `+0.2 ms`).
  - `Wide Beam (W = 384)`: trần cứng `220–275 ms` (thực đo `100–245 ms`), Peak RAM thực đo trên $N=500$ là **`10.09 – 13.32 MB`** ($\le 24\text{ MB} \ll 256\text{ MB}$).
  - `SA 8-op`: Evaluate-First $O(1)$ Lazy-Prefix (`~8.5–12 M iter/s` trên $N=500$), tổng thời gian CPU khóa cứng `TL = 4.65s`, `WALL_TL = 12.50s`.
  - `Common-Cut Crossover`: $O(N)$ tìm cắt + $O(7 \cdot M_{\text{seg}})$ DP (`< 0.5 ms` mỗi cặp).
- [x] **3. Numerical, C++17 & Source Size Safety (PASS):**
  - Số nguyên chính xác `int64_t` cho `G_int, E_int, cost`, `__int128` trong `verify_valid`; không dùng tính năng C++20; tương thích tuyệt đối `GNU G++17 7.3.0`.
  - **Ước lượng dung lượng minify (`submit/solution.cpp`):**
    - Nền `v06` (`57,137 B`) $-$ `selective_eject25` (`-2,424 B`) = `54,713 B`
    - $+$ Đòn bẩy 1 (`ac100/bd10/ad20/sharp/G_ap/frac_s80`: `+420 B`) $+$ Wide Beam `384` & trích `cb` (`+550 B`) $+$ `common_cut_crossover` gọn (`+1,950 B`) $+$ lịch Chế độ 2 (`+1,250 B`) $\approx$ **`58,880 B` (`89.8%` trần `65,535 B`, an toàn dưới `59,500 B` & `60,000 B`)**.
- [x] **4. Multi-Family Balance (PASS):**
  - `gain`, `risk`, `mixed` (loose): hưởng trọn Đòn bẩy 1 (`+0.5738` trên 15 test, thắng 3/3 họ), hoàn toàn không bị `Wide Beam` hay `Multi-Basin` làm hụt (`0/10` phân loại nhầm nhờ cổng `rho_B >= 0.78`).
  - `dense_dag`, `tight_budget` (pruned), `mixed` (pruned), `heavy_tail`: hưởng trọn `Wide Beam W=384` (`+0.4015`) + `2xSA + Common-Cut Crossover` (`+0.1646` bổ sung trên 6 test Nhánh 2A).
  - `sparse_path`: hưởng `Wide Beam W=384` + `3xSA`/`2xSA` + `Common-Cut Crossover` (đã chứng minh vượt cả BKS ở `stress_02`).
- [x] **5. Quantitative Acceptance Criteria (PASS):**
  Bản `v08` (đã gộp `submit/solution.cpp`, biên dịch `-O2 -std=c++17 -Wall -Wextra`, `0` warnings) chỉ được **GIỮ (KEEP)** khi thỏa đồng thời cả 6 mốc sau:
  1. **Tính hợp lệ & thời gian:** `0` Invalid / `0` TLE trên toàn bộ **51 test** (`2` samples + `25` `STD_25` + `8` `STRESS_8` + `14` `exact_mini` + `2` biên $N=1, U=0$), `Max CPU <= 4.72s`.
  2. **Dung lượng & Bộ nhớ:** `submit/solution.cpp <= 59,500 B` (bắt buộc `<= 65,535 B`), `PeakWS <= 24 MB` trên mọi test $N=500$.
  3. **Exact Mini-Suite (`exact_mini.json`):** Đạt đúng **`16 / 16 = 100.00%` Global Optimum** (`2` samples + `14` mini-tests).
  4. **25 Test Chuẩn (`STD_25` vs `v06 = 883.8325`):** Tổng điểm đạt **`>= 884.70`** (tăng ròng **`>= +0.85 pts`** so với `v06`, thu hẹp `>= 18%` khoảng trống tới BKS `888.4324`), và **không họ nào trong 5 họ chuẩn tụt quá `-0.05 pts`**.
  5. **8 Stress Tests (`STRESS_8` vs `v06 = 266.3702`):** Tổng điểm đạt **`>= 266.60`** (tăng ròng **`>= +0.23 pts`** so với `v06`, dương trên cả `sparse_path` và `heavy_tail`).
  6. **Tỷ lệ thắng áp đảo:** Thắng `v06` trên **`>= 20 / 33`** test tổng hợp.

---

## 5. Kết quả thực nghiệm & Chẩn đoán `NO-GO`

### 5.1. Cổng kỹ thuật (`scripts/analysis/v08_bundled_check.cpp`, `bench_v08_bun.json`)
- **Dung lượng bản gộp minify:** **`59,389 / 65,535 bytes` (`90.62%`)** — ĐẠT (`<= 59,500 B`).
- **Tương thích trình biên dịch 32-bit `GNU G++17 7.3.0`:** `0` lần xuất hiện `__int128`, đúng thứ tự `#ifdef _WIN32` → `#define NOMINMAX` → `#include <windows.h>`, biên dịch `-O2 -std=c++17 -Wall -Wextra` đạt `0 error / 0 warning`.
- **An toàn & Chính xác (`51 / 51` test):** `0 / 51` Invalid/TLE/RTE/MLE; `Max CPU = 4.6875s` (`<= 4.72s`); `Peak WS = 14.37 MB` (`<= 24 MB`); `exact_mini = 16 / 16 = 100.00%` Global Optimum; 2 ca biên (`N=1, Q_1=0, M=0` và `N=5, M=0`) đều `OK`.

### 5.2. So sánh điểm đơn luồng không nhiễu (`1 worker`, khớp môi trường 1 lõi Codeforces)
- **`STD_25`:** **`883.8239`** vs `v06 (diff_audit) = 883.8325` (**`-0.0086`**, `12W/1T/12L`; vs `v06` 1-worker `EXPERIMENTS.md = 884.2442`: `-0.4203`) — **KHÔNG ĐẠT** (`< 884.70`).
  - `gain`: `221.3684` vs `221.4908` (**`-0.1224`**, `2W/3L`, vượt ngưỡng tụt `-0.05`).
  - `tight_budget`: `141.4643` vs `141.3621` (`+0.1022`, `3W/2L`).
  - `risk`: `192.6913` vs `192.6186` (`+0.0727`, `2W/3L`).
  - `dense_dag`: `159.5441` vs `159.5975` (**`-0.0534`**, `2W/1T/2L`, vượt ngưỡng tụt `-0.05`).
  - `mixed`: `168.7558` vs `168.7635` (`-0.0077`, `3W/2L`).
- **`STRESS_8`:** **`266.3607`** vs `v06 = 266.3702` (**`-0.0095`**, `4W/0T/4L`) — **KHÔNG ĐẠT** (`< 266.60`).
  - `sparse_path`: `150.4999` vs `150.4959` (`+0.0040`, `3W/1L`; `stress_01..03` thắng `+0.0918`, nhưng `stress_04 N=500` tụt `-0.0877`).
  - `heavy_tail`: `115.8608` vs `115.8744` (**`-0.0135`**, `1W/3L`).
- **`ALL_33`:** **`1150.1846`** vs `v06 = 1150.2027` (**`-0.0181`**, `16W/1T/16L`, `0` test vượt BKS) — **KHÔNG ĐẠT** (`< 20/33`).

### 5.3. Ba nguyên nhân gốc rễ (Chẩn đoán cho vòng tiếp theo)
1. **Nhiễu đo đa luồng trong pha thăm dò (`4 workers` vs `1 worker`):** Các phép đo `v08_lever1.json`, `v08_lever2.json`, `v08_2x_check.json` chạy 4 tiến trình song song khiến CPU giảm xung & tranh chấp L3 (`~7.6–9.8 MIPS`), làm tụt nền `v06_clean` tới `-0.53 pts` trên 15 test `G+R+M` (`582.3469` vs `582.8729` chuẩn), tạo ra lợi ích ảo `+0.57 pts` cho Đòn bẩy 1 và `+0.16 pts` cho `2xSA`. Khi đo lại đơn luồng (đúng 1 lõi Codeforces) và đối đầu xen kẽ `v06` vs `v08` (`scripts/analysis/diag_v08_vs_v06.py`), `v06` đạt `302.0687` còn `v08` đạt `301.9193` (`-0.1494`). *(Quy tắc bắt buộc từ vòng sau: mọi phép đo SA Equal-Time phải chạy **đơn luồng `1 worker` xen kẽ** trực tiếp với `v06` gốc.)*
2. **Mở rộng `K_cand = 20/14/12` gây loãng trên `gain` (`N = 295..440`):** Trên `test_01_gain_n185` (`avg_vdeg = 176.7 <= 180`, giữ `14/10/8` + chỉ vá `alpha_cost >= 1.00`), `v08` **thắng `+0.1173`** (`99.77% BKS`). Ngược lại, cả 3 test `test_02, 03, 04` bật `wide_k = 20/14/12` đều **thua** (`-0.0754`, `-0.1072`, `-0.1266`) do danh sách ứng viên dài thêm ~45% làm loãng đề xuất `Dir3Opt`/`CandIns` và chậm vòng quét DLB `polish()`.
3. **Chia đôi quỹ `4.18s` thành `2 × ~2.0s` ở $N \ge 430$ (Chế độ 2) làm nông quỹ đạo SA:** Các test lớn thuộc Chế độ 2 đều tụt khi cắt nửa thời gian mỗi bể (`test_19_dense_dag N=430: -0.0840`, `stress_04_sparse N=500: -0.0877`, `stress_07_heavytail N=450: -0.0357`, và đối đầu 1-luồng `test_20_dense_dag N=500: 29.6675` vs `v06 29.7381`). Ở tốc độ 1 lõi đầy đủ, 1 mạch SA sâu `4.24s` vẫn vượt trội hơn `2 × 2.0s + Crossover` tại $N \ge 430$.

### 5.4. Hành động chốt
- **NO-GO.** Giữ nguyên `submit/solution.cpp` ở `v06` (`57,137 B`), không ghi vào `experiments/archive/`, `submit/history/`, `reports/bounds/`, hay `reports/oracle/`.
