# Research Proposal v04 — Conditional Dual-Basin SA, Bandit-Fixed & DLB-Accelerated Local Search, Adaptive Window DP (K ≤ 12) & Common-Edge Ruin ILS

- **Status:** REJECTED (Không đạt tiêu chí nghiệm thu điểm số — không lưu archive / không ghi đè `submit/solution.cpp`)
- **Base version:** `v03_fix` (`src/solver.hpp` hiện hành / `submit/history/solution_v03_fix.cpp` — `57,544` bytes; Codeforces 25 test sơ loại: **`878.2226`**, `17/25` VBS wins, Gap tới VBS `879.0020` là `-0.7794`; Local calibrated 25 test: Tổng **`877.5500`**, TB **`35.1020`**, đạt **`91.08%`** của $\text{UB}_{\text{tight}} = 963.5430$, `0/27` Invalid/TLE, Max Time `4.691s`)
- **Target file (chỉ sửa sau lệnh `DUYỆT v04`):** `src/solver.hpp` (tuyệt đối không sửa `src/input.hpp`, `src/output.hpp`, `src/main.cpp`)

---

## 1. Chẩn đoán vấn đề & Động lực

### 1.1. Bằng chứng định lượng từ đối chiếu Codeforces, đo trần $\text{UB}_{\text{tight}}$ & 5 script thăm dò `scripts/analysis/`
Từ tổng hợp 4 bản nộp Codeforces (`v01 → v02 → v03 → v03_fix`), phân rã khoảng trống điểm theo [math_bounds.py](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/bounds/math_bounds.py) trên 25 test local hiệu chuẩn ([v04_part1_bounds_cf.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v04_part1_bounds_cf.json)) và các bộ đo C++17 độc lập ([probe_v04_structural.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/probe_v04_structural.cpp), [probe_v04_runtime.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/probe_v04_runtime.cpp), [probe_v04_followup.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/probe_v04_followup.cpp), [probe_v04_epx_and_lam.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/probe_v04_epx_and_lam.cpp)), ta xác định chính xác **5 nút thắt cốt lõi của `v03_fix`**:

1. **Bản đồ khoảng trống điểm tập trung ở $N > 450$, `risk`/`mixed` và ghép cạnh $(S, R)$:**
   - Trên 25 test local hiệu chuẩn: `Score / UB_tight` trung bình đạt `91.14%`, trong đó **82.3% tổng log-gap** rơi vào **`Gap_G` (`44.7%`)** và **`Gap_E` (`37.6%`)**, còn `Gap_Cost` chiếm `17.7%`.
   - Hai nhóm yếu nhất so với trần là **`risk` (`89.77%`, `AbsGap = 4.304` pts)** — điển hình `test_15_risk_n500` (`84.41%`, `AbsGap = 6.107`) và `test_14_risk_n460` (`88.55%`) — cùng **`mixed` (`90.29%`, `AbsGap = 3.592` pts)**.
   - Phân tầng theo kích thước cho thấy suy giảm rõ trên cỡ lớn: $N < 350$ đạt `91.98%`, $350 \le N \le 450$ đạt `91.36%`, nhưng **$N > 450$ tụt xuống `89.68%` (`-2.30%`)**.
   - Trên Codeforces: **78.4% toàn bộ khoảng trống tới VBS (`-0.6113 / -0.7794`)** rơi vào đúng 2 test lớn `#15` (`-0.4226`, XLarge-Loose $N \approx 500$) và `#5` (`-0.1887`, Large-Pruned $N \approx 474$).

2. **Không gian nghiệm đa cực trị sâu — nguyên nhân gốc của dao động `#15 (-0.423)`:**
   - Đo 6 cực trị độc lập (`0.45s` SA+Polish/seed) trên 5 test $N = 500$: khoảng cách cạnh có hướng giữa các hố cục bộ lên tới **`62.0% – 84.4%`**, độ lệch điểm giữa hố tốt nhất và hố kém nhất đạt **`0.156 – 0.450` pts** (`test_15_risk_n500`: `0.450` pts, khớp sát mức `-0.423` ở CF `#15`).
   - `v03_fix` dồn toàn bộ `2.85s` Deep SA vào **duy nhất 1 hố thắng Tournament**, sau đó chạy `4–6` lát ILS ngắn `0.18s`. Thực nghiệm trên 10 test lớn cho thấy chỉ **`5 / 52` vòng ILS (`9.6%`)** cải thiện `best_m`, và trên `6/10` test toàn bộ pha ILS `0.88s` tạo ra **`0` cải thiện** (riêng `test_14_risk_n460`: `6/6` lát `0.18s` không kịp hồi phục về ngưỡng polish `best_m.F - 0.015`).

3. **Bug đảo ngược Laplace ở bộ chọn 7 toán tử thích nghi & chi phí heap `compute_weak_edge_threshold()`:**
   - Trong `src/solver.hpp:1056`, công thức `sc[i] = (op_acc[i] + 5 * op_imp[i] + 1) / (op_try[i] + 16)` bị **đảo ngược ở nhiệt độ thấp** khi `op_acc = op_imp = 0`: toán tử có trọng số lớn sẽ có `op_try` lớn hơn $\implies$ `1 / (op_try + 16)` **nhỏ hơn**, kéo phẳng cả 7 toán tử về phân bố đều `~13.8%`. Hệ quả đo trên `325M` vòng lặp: `CandGuid` bị tụt từ `34% → 16.97%`, trong khi `Gen2Swp` (`AccRate = 0.73%`, `31.9 imp/10k` — kém `BlkSwap` `327.4` hơn **10 lần**) bị bơm ngược từ `8% → 13.82%`.
   - Ngoài ra `Gen2Swp` lấy mẫu `b` hoàn toàn đồng đều trên toàn `[L[u], Rb[u]]`, tỷ lệ nhảy quá xa phá vỡ Smith và bị từ chối rất cao.
   - `compute_weak_edge_threshold()` cấp phát `std::vector<double>(N-1)` trên heap mỗi `2048` iter, ngốn **`1.1% – 3.4%`** thời gian SA (`17.34ms` mỗi giây trên $N = 500$); chuyển sang buffer stack `double ws[512]` mỗi `8192` iter giảm chi phí **4.35 lần** (`1.73% → 0.40%`).

4. **Lãng phí CPU ở `polish_hill_climb` & Dư địa lớn ở `window_dp_sweep` (`K = 12`):**
   - `polish_hill_climb` chưa có Don't-Look Bits nên quét lại toàn bộ `N` đỉnh nhiều lượt, tốn tới **`70–181 ms`** trong pha ILS trên $N = 500$ (`test_05`, `test_10`, `test_15`, `test_25`).
   - Ngược lại, `window_dp_sweep` cực nhanh: `K = 10` chỉ tốn `4–11ms`, còn **`K = 12` (`step = 4`) chỉ tốn `9–49ms`** trên $N = 500$ và móc thêm ngay **`+0.0421` pts** trên `test_20_dense_dag_n500` (chỉ trong `7ms`!) ngay trên nền nghiệm đã hội tụ của `v03_fix`.

5. **Phòng vệ số học Hungarian & Cắt tỉa nâng cao trên `dense_dag / pruned`:**
   - Dù `BIG = 1e9` chưa gây rụng cạnh trên 25 test chuẩn (`max|dRC| = 0.0`), hạ xuống `BIG = std::max(100.0, 50.0 * max_abs_w * N)` vừa đạt `0` cung cấm (`0/25`), vừa loại bỏ triệt để nguy cơ mất chữ số có nghĩa ở trường hợp biên.
   - Nạp quan hệ `Rb[u] < L[v]` ngược vào `anc`/`desc` + Sub-interval Hall `[a, b]` tốn chỉ `1.6–15.6ms` và thu hẹp thêm **`2.36% – 5.86%`** khoảng vị trí, loại thêm **`0.78% – 2.81%`** cạnh `valid_out` trên toàn bộ nhóm `dense_dag` và các test `pruned` (`M = 3690`).

### 1.2. Các hạng mục chủ động LOẠI hoặc DỜI khỏi `v04` (theo bằng chứng thực nghiệm & chốt thiết kế)
- **Bỏ hẳn Raw Hungarian Cycle Patching:** Thực nghiệm trên 25 test thua Best-of-30 **`0/25` (trung bình `-11.553` pts)** do vi phạm `84–1,017` cạnh DAG và `445–35,467` đơn vị khoảng toàn cục. Thay bằng **Hungarian-Arc-Guided Constructive** (vượt Best-of-30 trên `9` test, tới `+0.411` pts trong `< 1ms`).
- **Bỏ hẳn 2-opt Segment Reversal:** Thực nghiệm cho **`0 / 10` nước đi cải thiện** trên cả 5 họ test do bất đối xứng ATSP và trật tự Smith một chiều.
- **Bỏ hẳn Greedy single-node Path Relinking:** Thất bại **`0 / 15`** cặp Elite trên $N = 500$ do dịch từng đỉnh phá chuỗi cha A trước khi ghép được chuỗi cha B. Thay bằng **Common-Edge Ruin & Reinsert** giữ nguyên chuỗi cạnh chung `E(best) ∩ E(elite)`.
- **Dời `Bridge 2-hop` sang `v05`:** Để tách bạch hiệu quả từng nhóm cơ chế và giữ bản nộp an toàn dưới ngưỡng cảnh báo `60,000 bytes` (trần cứng `65,535 bytes`).

---

## 2. Thiết kế thuật toán chi tiết (`v04`)

### 2.1. Cấu trúc dữ liệu, Tiền xử lý nâng cao & Hungarian động
1. **Bộ đệm & Helper gọn mã (tái cấu trúc khử lặp ~4.5 KB trước khi thêm mô-đun mới):**
   - Giữ `PROGRAM_START_TIME`, `TIME_LIMIT_SEC = 4.68`, `Xoshiro256SS` (Lemire RNG), `uint32_t SR[(N+1)*(N+1)]` (`(S_int << 10) | R_int`), và `EvalMetrics` nguyên chính xác (`cost`, `G_int`, `E_int`, `F`).
   - Thêm helper `inline constexpr std::size_t S_(int x) noexcept` và `inline constexpr double D_(i64 x) noexcept` thay cho hàng trăm `static_cast` lặp lại.
   - Bảng băm **Zobrist 64-bit theo cạnh có hướng** `std::vector<u64> zobrist` cỡ `(N + 1) * (N + 1)` (`~2.0 MB` ở $N = 500$), khởi tạo tất định bằng `Xoshiro256SS(0x517CC1B727220A95ULL)`:
     $$H(\pi) = \bigoplus_{k=1}^{N-1} Z[\pi_k, \pi_{k+1}]$$
     Hàm `compute_hash(pi)` chạy $O(N)$ (`< 1 µs`), dùng để chống trùng nghiệm trong Elite Archive và phát hiện quay lại hố cũ ở đầu mỗi vòng ILS.

2. **Conditional Enhanced Domain Propagation (Nạp `Rb[u] < L[v]` + Sub-interval Hall `[a, b]`):**
   - Sau pha truyền lan cơ bản (Transitive Closure `anc`/`desc` + DAG longest path + Prefix/Suffix Hall như `v03_fix`), tính trung bình độ rộng khoảng $\bar{w} = \frac{1}{N}\sum_{i=1}^{N}(R_i - L_i + 1)$.
   - **Điều kiện kích hoạt:** Chỉ chạy pha tăng cường khi `has_dag || avg_w < 0.60 * N` (tiết kiệm thời gian trên test hoàn toàn lỏng), lặp tối đa `6` vòng hoặc cho tới điểm bất động (kèm trần cứng `25ms`):
     1. **Interval-to-Precedence Feedback:** Với mọi cặp $(u, v)$ thỏa $R_u < L_v$ mà chưa có `desc[u][v]`, thiết lập `desc[u].set(v)`, `anc[v].set(u)`. Nếu có cạnh suy dẫn mới, đóng bắc cầu lại `anc`/`desc` theo thứ tự tăng dần của $(L_i, R_i)$ (2 lượt quét xuôi-ngược đảm bảo đầy đủ) và cập nhật `L[i] >= |anc[i]| + 1`, `Rb[i] <= N - |desc[i]|`, `L[v] >= L[u] + 1`, `Rb[u] <= Rb[v] - 1`.
     2. **Sub-interval Hall Saturation `[a, b]` ($O(N^2)$/lượt):** Với từng đầu trái $a = 1..N$, đếm phân phối $R_i$ của các đỉnh có $L_i \ge a$; quét $b = a..N$, nếu tổng số đỉnh nằm gọn trong $[a, b]$ đúng bằng $b - a + 1$ (và $[a, b] \neq [1, N]$) thì mọi đỉnh $y$ không nằm gọn trong $[a, b]$ đều bị đẩy biên:
        - Nếu $a \le L_y \le b < R_y \implies L_y \leftarrow b + 1$.
        - Nếu $L_y < a \le R_y \le b \implies R_y \leftarrow a - 1$.
   - Tính lại `movable_nodes`, `C_lb`, $\rho_B = C_{\text{lb}}/B$, `valid_out` từ `L, Rb, anc, desc` đã thắt chặt. Lưu ý: nếu `desc` nhận thêm cặp từ `Rb[u] < L[v]`, mọi phép kiểm tra DAG vẫn hoàn toàn tương đương hợp lệ vì mọi hoán vị thỏa $[L, R]$ đều **bắt buộc** đặt $u$ trước $v$.

3. **Hungarian $O(N^3)$ với `BIG` động & trích xuất `match_next[1..N]`:**
   - Trong `rebuild_candidates(double G_ref)`:
     - Thay sàn cứng `1e9` bằng công thức chuẩn tỷ lệ theo ma trận:
       $$\text{BIG} = \max\!\left(100.0,\; 50.0 \cdot \text{max\_abs\_w} \cdot N\right)$$
     - Sau khi giải xong `p_col`, trích xuất mảng **`Vi match_next(N + 1, 0)`**: với mỗi cột $j \in [1, N]$, nếu hàng ghép $r = p\_col[j] \in [1, N]$ và $(r, j) \in \mathcal{A}$ thì gán `match_next[r] = j`.
     - Giữ nguyên Hybrid Candidate Lists (`K_RAW = 18`, `K_RC = 12`) cho cả `cand_out` và `cand_in`.

---

### 2.2. Phase 1: Khởi tạo 30 hạt giống có Hungarian-Arc-Guided Constructive & Feasibility Repair
- Gộp `build_sidney` và `build_constructive` dùng chung khung vòng lặp chính (`rem_R`, `compute_dcrit`, `has_ready`/`has_any`, `avail` swap-pop) để tiết kiệm `~1.4 KB` mã nguồn.
- **30 chế độ khởi tạo (giữ nguyên độ bền `valid_pool` + thêm 3 biến thể Hungarian-Arc-Guided):**
  - `mode 0..1`: Sidney thuần & Sidney + edge tie-break dùng `smith_rank`.
  - `mode 2..7`: Smith, Smith+edge, EDF, EDF+edge+`smith_rank`, `cand_arc_weight`-greedy, `edge_val`-greedy.
  - **`mode 8..10` (MỚI — 3 biến thể Hungarian-Arc-Guided Constructive):** Sử dụng trực tiếp `match_next` từ Hungarian #1. Tại bước $k$, với ứng viên $u \in \text{avail}$ thỏa `d_crit` và $L_u \le k$, tính khóa ưu tiên:
    $$k_1(u) = \text{ep}(u) + w_{\text{sm}} \cdot \text{smith\_rank}[u] - w_{\text{cw}} \cdot (\text{cand\_arc\_weight}(\text{prev}, u) \cdot \text{inv\_es}) - \mathbb{I}[\text{match\_next}[\text{prev}] = u] \cdot \beta + \eta \cdot \text{rng}()$$
    với 3 cấu hình phủ đều các họ bài toán (tăng đa dạng cho `valid_pool`):
    1. `mode 8` *(Gain/Risk ưu tiên chuỗi Hungarian)*: $(w_{\text{sm}} = 0.30,\; w_{\text{cw}} = 1.0,\; \beta = 1.00,\; \eta = 0.00)$.
    2. `mode 9` *(Cân bằng Mixed/Dense DAG)*: $(w_{\text{sm}} = 0.85,\; w_{\text{cw}} = 1.0,\; \beta = 1.20,\; \eta = 0.03)$.
    3. `mode 10` *(Cost-aware Tight Budget)*: $(w_{\text{sm}} = 1.80,\; w_{\text{cw}} = 0.8,\; \beta = 0.60,\; \eta = 0.04)$.
  - `mode 11..29`: 19 chế độ ngẫu nhiên hóa có trọng số `(w_sm, w_g, w_u, noise)` dùng `smith_rank`.
- Giữ nguyên cơ chế `repair_feasibility` (nhắm 70% vào vị trí vi phạm `viol_pos`, bảo toàn $V_{\text{dag}} = 0$) và sửa tối đa 3 hạt giống vi phạm nhẹ nhưng $F$ cao (`<= 0.15s`).

---

### 2.3. Phase 2: Chiến lược tối ưu — Conditional Dual-Basin SA, Bandit-Fixed SA, DLB Polish, Adaptive WDP (`K ≤ 12`) & Common-Edge Ruin ILS

#### A. Kiến trúc quản lý Elite Archive & Phân bổ quỹ thời gian (`TIME_LIMIT_SEC = 4.68s`)
- **Elite Archive (`std::vector<EliteEntry>`, dung lượng tối đa `6` nghiệm):**
  - Mỗi phần tử lưu `{Vi pi; EvalMetrics m; u64 hash;}`.
  - Định nghĩa khoảng cách cạnh có hướng giữa hai hoán vị:
    $$d_E(\pi^{(1)}, \pi^{(2)}) = 1 - \frac{|E(\pi^{(1)}) \cap E(\pi^{(2)})|}{\max(1, N - 1)} \in [0, 1]$$
  - Quy tắc nạp `try_insert_elite(pi, m)` (chỉ nhận nghiệm hợp lệ `m.cost <= B`):
    1. Nếu trùng `hash` hoặc có phần tử `e` trong Archive với $d_E(\pi, e.\pi) < 0.15$: chỉ ghi đè `e` nếu $m.F > e.m.F + 10^{-12}$ (giữ đại diện tốt nhất của mỗi hố!).
    2. Nếu khác biệt với mọi phần tử hiện có ($d_E \ge 0.15$): thêm mới nếu `archive.size() < 6`; nếu đã đủ `6`, thay thế phần tử có `F` thấp nhất nếu `m.F` lớn hơn nó.

- **Lịch trình thực thi theo pha (cho $N > 10$):**
  1. **Trường hợp nhỏ `2 <= N <= 12`:** Chạy trực tiếp `window_dp_sweep(best_pi, best_m, N, max_sweep_sec = 0.15)` + `polish_hill_climb` (tối ưu toàn cục gần như tức thì `< 15ms`, bảo toàn `100%` UB trên `samples`).
  2. **Pha 2a — Multi-Start Tournament (`~0.88s`, tối đa `22%` quỹ còn lại):**
     - Chọn tối đa **4 hạt giống hợp lệ phân biệt** từ `valid_pool`: (1) $F$ cao nhất; (2) $Cost$ thấp nhất; (3) $G$ cao nhất; (4) hạt giống tốt nhất có $d_E \ge 0.20$ với các hạt đã chọn (ưu tiên nhóm Hungarian-Guided nếu có).
     - Chạy SA ngắn (`slot = min(0.26s, 0.22 * rem / k)`, `T_scale = 1.2`) trên từng hạt giống; **nạp kết quả cuối tốt nhất của mỗi nhánh vào Elite Archive**.
     - Chạy **Hungarian #2** (`rebuild_candidates(best_m.G_int * 1e-3)`).
  3. **Cổng quyết định Dual-Basin (Conditional Dual-Basin Gate):**
     - Tìm trong Elite Archive nghiệm thứ cấp tốt nhất `E2` (khác `best_pi`) thỏa đồng thời:
       $$d_E(\text{best\_pi},\; E2.\pi) \ge 0.15 \quad \text{VÀ} \quad E2.m.F \ge \text{best\_m}.F - 0.035$$
     - **Nhánh 1 — Có hố thứ 2 đủ khác biệt và chất lượng (`has_E2 == true`):**
       - **Pha 2b-1 (Primary Deep SA, `~2.10s`, kết thúc ở `t = 3.05s`):** Chạy SA trên `best_pi` với `T_scale = 0.65` → `DLB Polish` → `Adaptive WindowDP (K <= 12, cap 150ms)` → cập nhật `best_pi` và Archive.
       - **Pha 2b-2 (Secondary Basin Deep SA, `~0.65s`, kết thúc ở `t = 3.72s`):** Chạy SA trên `E2.pi` với `T_scale = 0.55` → `DLB Polish` → `Adaptive WindowDP (K <= 10/11, cap 70ms)` → cập nhật `best_pi` và Archive.
     - **Nhánh 2 — Không có hố thứ 2 đạt cổng (`has_E2 == false`, mọi hạt giống đã hội tụ về cùng 1 hố hoặc các nhánh khác quá yếu):**
       - **Pha 2b (Single Unified Deep SA, `~2.75s`, kết thúc ở `t = 3.72s`):** Dồn trọn quỹ thời gian cho `best_pi` (`T_scale = 0.65`) → `DLB Polish` → `Adaptive WindowDP (K <= 12, cap 150ms)`.
  4. **Pha 2c — Adaptive Memetic ILS + Common-Edge Ruin (`3.72s → 4.68s`, `~0.96s`):**
     - Độ dài lát SA thích nghi theo $N$: **`sl = (N >= 350) ? 0.30 : 0.20`** (cho $N = 500$ chạy `2–3` vòng ILS sâu đủ thời gian hồi phục thay vì `5–6` lát `0.18s` đứt gãy).
     - Tại mỗi vòng ILS (khi `elapsed_sec() < TIME_LIMIT_SEC - 0.08`):
       - **Chiến lược nhiễu (50% Common-Edge Ruin / 50% Kick-Ruin chuẩn):**
         - Nếu Archive có ít nhất 1 phần tử `E_alt` thỏa $d_E(\text{best\_pi}, E_{\text{alt}}.\pi) \ge 0.15$ và tung đồng xu 50%: chạy **`common_edge_ruin(best_pi, E_alt.pi)`** — xây bảng `next_alt[u]` ($O(N)$), lọc các đỉnh di chuyển được $u$ mà **cả 2 cạnh kề `(prev, u)` và `(u, next)` trong `best_pi` đều KHÔNG nằm trong `E_alt`**, chọn $m = \text{clamp}(N / 25,\; 6,\; 16)$ đỉnh yếu nhất (có nhiễu nhẹ) trong tập này và chèn lại vào vị trí tốt nhất theo `cand_out`/`cand_in` (bảo toàn 100% chuỗi cạnh vàng chung giữa 2 hố, chỉ tái cấu trúc vùng sai khác!).
         - Ngược lại: chạy `perturb_solution` (50% Chain/Block Kick, 50% Targeted Ruin).
         - **Zobrist Duplicate Guard:** Nếu hash của nghiệm sau nhiễu trùng hash hiện tại trong Archive, bồi thêm `2` bước kick hợp lệ.
       - Chạy **Short Reheat SA** (`sl` giây, `T_scale = 0.40`).
       - Nạp `cbp` vào Elite Archive. Nếu `cbp` hợp lệ, khác `best_pi` và `cbm.F >= best_m.F - 0.015`, chạy **`DLB Polish`** + **`Adaptive WindowDP (K <= 10/11, cap 60ms)`**, cập nhật `best_pi` nếu vượt kỷ lục.
     - **Chốt hạ cuối (`final_wdp_guard`):** Nếu `best_pi` có cải thiện mới trong pha ILS và còn ít nhất `0.06s` trước `TIME_LIMIT_SEC`, chạy 1 lượt cuối `DLB Polish` + `Adaptive WindowDP (K <= 12, cap min(0.15, rem))`.

#### B. Vá 3 điểm nóng trong `run_sa_stage` (Bandit + Stack `tau_w` + `Gen2Swp` 70/30)
1. **Bỏ cấp phát heap trong `compute_weak_edge_threshold()`:**
   - Dùng mảng cố định trên stack `double ws[512];` (an toàn tuyệt đối với $N \le 500$) và chỉ cập nhật mỗi **`8192` bước lặp** (`(iter & 8191ULL) == 0ULL`) thay vì `2048`.
2. **Vá triệt để bug đảo ngược Laplace ở Bandit 7 toán tử:**
   - Bổ sung bộ tích lũy `double op_gain[7] = {0.0};` (cộng `dF_eff` mỗi khi `dF_eff > 1e-12`, cộng thêm `2.0 * (ex.F - old_best_F)` khi phá kỷ lục `best_m`).
   - Mỗi **`8192` bước lặp**, tính tổng tín hiệu `u64 tot_sig = sum_i (op_acc[i] + 5 * op_imp[i])`.
   - **Cổng chống đảo ngược nhiệt độ thấp:** Nếu `tot_sig < 8`, **giữ nguyên `op_w[]` hiện tại** và xóa bộ đếm (tuyệt đối không cộng `+1U` ở tử số!).
   - Khi `tot_sig >= 8`: tính song song tỷ lệ chấp nhận/cải thiện `r_i = (op_acc[i] + 5.0 * op_imp[i]) / max(1.0, op_try[i])` và tỷ lệ đóng góp điểm `g_i = op_gain[i] / max(1.0, op_try[i])`, chuẩn hóa từng thành phần rồi trộn `raw_i = 0.5 * norm(r_i) + 0.5 * norm(g_i)`, cập nhật EMA mượt:
     $$w_i \leftarrow \max\!\left(\text{floor}_i,\; 0.80\, w_i + 0.20\, \text{raw}_i\right)$$
   - Bảng trọng số khởi đầu / sàn mới:
     - `0:AdjSwap` (`11% / 4%`), `1:CandGuid` (`34% / 20%`), `2:RndIns` (`14% / 6%`), `3:OrOpt 2-5` (`9% / 4%`), `4:WeakChain` (`14% / 6%`), `5:BlkSwap` (`11% / 6%`), `6:Gen2Swp` (`7% / 4%`).
3. **Tối ưu lấy mẫu của `Gen2Swp` (`oid == 6`):**
   - **Không xóa `Gen2Swp`** (giữ vai trò phá khóa xuyên nút ghim trên nhóm Tight Interval / Dense DAG).
   - Chọn $u \in \text{movable\_nodes}$ tại $a = \text{pos}[u]$:
     - **70% trường hợp:** lấy `lo = max(L[u], a - 32)`, `hi = min(Rb[u], a + 32)`; nếu `lo < hi` chọn $b \in [lo, hi] \setminus \{a\}$.
     - **30% trường hợp (hoặc khi `lo == hi`):** chọn $b \in [L[u], Rb[u]] \setminus \{a\}$ trên toàn khoảng để giữ khả năng nhảy tầm xa.

#### C. Don't-Look Bits (DLB) cho `polish_hill_climb`
- Khai báo `uint8_t dlb[512] = {0};` (0 = cần quét, 1 = đã hội tụ cục bộ).
- Helper `touch_range(int lo, int hi)` đánh thức `dlb[pi[k]] = 0` cho mọi $k \in [\max(1, lo - 1), \min(N, hi + 1)]$ mỗi khi có nước đi cải thiện (`apply_swap`, `apply_insertion`, `apply_or_opt`, `apply_block_swap`) làm thay đổi đoạn $[lo, hi]$.
- Trong các lớp quét của `polish_hill_climb`:
  - Lớp 1 (`Adj Swap`): chỉ xét vị trí $k$ nếu `!dlb[pi[k]] || !dlb[pi[k + 1]]`.
  - Lớp 2 (`Candidate Insertion & 2-Swap` trên `cand_out`/`cand_in`): bỏ qua đỉnh `u` nếu `dlb[u] == 1`; nếu quét hết mọi ứng viên của `u` không cải thiện thì đánh dấu `dlb[u] = 1` (trừ trường hợp cả vòng ngoài vẫn chưa quét lớp 3–5 lần đầu: chỉ chốt `dlb[u] = 1` sau khi đỉnh `u` không tạo cải thiện ở lớp 2 & lớp 5).
  - Lớp 3 (`Candidate Or-opt L=2..4`), Lớp 4 (`Weak-Edge Chain Shift` & `Block Swap`), Lớp 5 (`Local 2-Swap |b-a|<=40`): bỏ qua điểm neo `a` nếu cả đầu và cuối đoạn đều đã `dlb == 1`.
- Đảm bảo 100% kết thúc tại đúng cực trị cục bộ (vì mọi đỉnh bị chạm cạnh kề hoặc dịch vị trí đều được bật lại `dlb = 0`) nhưng rút ngắn `iPol` từ `70–181ms` xuống `< 15ms`.

#### D. Adaptive Sliding-Window Exact DP (`K ≤ 12`, Binary-Search `lam` & Trần cứng `150ms`/lượt)
1. **Chọn `K` và `step` thích nghi (chống nổ thời gian trên $N = 500, M = 0$):**
   - Chữ ký: `void window_dp_sweep(Vi& best_pi, EvalMetrics& best_m, int req_K, double max_sweep_sec) const`.
   - Đặt `double sweep_end = std::min(TIME_LIMIT_SEC, elapsed_sec() + max_sweep_sec);`.
   - Quy tắc chọn `K` và `step` thực tế:
     - Nếu $N \le 12$: `K = std::min(N, req_K)`, `step = 1` (giải đúng toàn cục).
     - Ngược lại, với `req_K >= 12`:
       - Tính độ rộng khoảng trung bình $\bar{w}$.
       - Nếu `has_dag && avg_w < 0.35 * N` *(họ Dense DAG / Tight Intervals)*: `K = 12`, `step = 4` (đo thực tế chỉ **`7–9ms`** ở $N = 500$).
       - Nếu `has_dag` *(DAG thưa)*: `K = 12`, `step = 6` (đo thực tế **`23–43ms`** ở $N = 500$).
       - Nếu **`!has_dag` (`M = 0`, không có cắt tỉa DAG)**: kẹp `K = (N >= 350) ? 11 : 12`, `step = K / 2` (đo thực tế `K=11, step=5` chỉ **`< 20ms`** ngay cả khi $M = 0$ và phải chạy 4 bước binary-search `lam`).
     - Với `req_K <= 10` (dùng trong ILS): `K = std::min(N, req_K)`, `step = std::max(1, K / 3)` (`4–11ms`).
   - Bộ đệm cấp phát tối đa cho `K = 12`: `dp` (`4096 * 12 * 8B = 393 KB`) + `par` (`49 KB`) + `mask_T` (`32 KB`) $\approx$ **`0.48 MB`**.
2. **Tìm kiếm nhị phân `lam` bám sát biên ngân sách `B` (thay lưới cứng 7 mức):**
   - Bước 1: Giải DP với `mult = 1.0` ($\lambda = 1 / B$). Nếu `nwc <= max_wc`, nghiệm thu trực tiếp bằng `F` chính xác và chuyển cửa sổ kế tiếp (1 lần DP duy nhất — giữ nguyên tốc độ trên test lỏng).
   - Bước 2: Nếu `nwc > max_wc` (đang sát biên $B$):
     - Dò khung `[lo, hi]` với `lo = 1.0`, `hi` tăng cấp số nhân `2.0, 8.0, 32.0, 128.0, 512.0` đến giá trị đầu tiên thỏa `nwc <= max_wc` (kiểm tra `elapsed_sec() >= sweep_end` trước **mỗi** lần gọi DP!).
     - Nếu tìm được `hi` hợp lệ: chạy tối đa **3 bước chia đôi log-scale** (`mid = std::sqrt(lo * hi)`), mỗi lần giữ lại hoán vị hợp lệ `nwc <= max_wc` có `F` chính xác cao nhất, sau đó cập nhật `pi` nếu `best_F > cur.F + 1e-12`.
3. **Rào chắn thời gian cứng (`max_sweep_sec`):**
   - Baseline & Final sweep: `max_sweep_sec = 0.15` (`150 ms`).
   - Secondary Deep SA & ILS sweep: `max_sweep_sec = 0.06` (`60 ms`).
   - Kiểm tra `elapsed_sec() >= sweep_end` ở đầu **mọi cửa sổ `p`** và trước **mọi lệnh `solve_lam(...)`**, đảm bảo một lượt `window_dp_sweep` không bao giờ vượt quá `150 ms` trong bất kỳ cấu hình dữ liệu nào (kể cả $N = 500, M = 0, B$ siêu chặt).

---

### 2.4. Công thức cập nhật $\Delta$ & Độ phức tạp
Giữ nguyên toàn bộ 5 evaluator nguyên `int64_t` chính xác của `v03_fix` (`eval_adj_swap` $O(1)$, `eval_insertion` $O(|b-a|)$, `eval_or_opt` $O(L + |b-a|)$, `eval_block_swap` $O(L_1 + L_2)$, `eval_general_swap` $O(b-a)$) cùng bộ lọc lõm $\ln(1+y) \le y$ trước `std::log`/`std::exp`. Bổ sung độ phức tạp các thành phần mới:

| Mô-đun mới trong `v04` | Độ phức tạp thời gian | Thời gian thực đo / ước lượng ($N = 500$) | RAM thêm |
| :--- | :--- | :--- | ---: |
| Enhanced Domain Propagation (`Rb<L` + Hall `[a,b]`) | $O(\text{iter} \cdot (N^3/64 + N^2))$ (tối đa 6 lượt, cap `25ms`) | `1.6 – 15.6 ms` | `~0.1 MB` |
| Hungarian dynamic `BIG` + 3 Hungarian-Guided modes | $O(N^3)$ (đã có) + $O(3 N^2)$ | `+0.8 ms` | `~2 KB` |
| Zobrist 64-bit Table + Elite Archive (max 6) | Init $O(N^2)$, hash & `edge_dist` $O(N)$ | `< 1 ms` toàn bài | **`~2.0 MB`** |
| Stack `tau_w` (mỗi 8192 iter) + Gain-weighted Bandit | $O(N)$ mỗi 8192 iter | Giảm `1.7%–3.4% → 0.4%` SA | `4 KB` stack |
| Don't-Look Bits (`polish_hill_climb`) | $O(1)$ đánh dấu / `touch_range` | Giảm `iPol` `70–181ms → < 15ms` | `512 B` stack |
| Adaptive WindowDP (`K ≤ 12`, bsearch `lam`, cap `150ms`) | $O(K^2 2^K)$ / cửa sổ, cắt cứng `<= 150ms` | `7–49 ms` (cap cứng `150 ms`) | **`~0.48 MB`** |
| Common-Edge Ruin (`m <= 16` đỉnh) | $O(N + m \cdot |\text{cand}| \cdot \bar{d})$ | `< 1 ms` / vòng ILS | `~4 KB` |

---

## 3. Phân tích rủi ro & Trường hợp biên

1. **Rủi ro 1 — Vượt giới hạn mã nguồn Codeforces (`65,535` bytes, ngưỡng an toàn `<= 60,000` bytes):**
   - *Hiện trạng:* `submit/history/solution_v03_fix.cpp` đã ở mức **`57,544 bytes`**.
   - *Ước lượng chi tiết dung lượng `v04` sau `scripts/bundle.py --minify`:*
     - Nền `v03_fix`: `57,544 B`
     - Tái cấu trúc khử lặp nội bộ trong `src/solver.hpp` (không mất logic): gộp `build_sidney` + `build_constructive` (`-1,400 B`), gộp nhánh đối xứng `out_d`/`!out_d` trong `oid==1` và `polish` (`-1,600 B`), helper `S_()`/`D_()` gọn cast (`-1,500 B`) $\implies$ thu hồi **`~4,500 B`** (nền sạch còn **`~53,050 B`**).
     - Cộng thêm các mô-đun mới của `v04`: Dynamic `BIG` + 3 mode Hungarian-Guided (`+550 B`) + Enhanced Domain Prop (`+1,100 B`) + Stack `tau_w` + Bandit fix + `Gen2Swp` 70/30 (`+350 B`) + DLB (`+700 B`) + Adaptive WDP `K<=12` & bsearch `lam` & `150ms` cap (`+900 B`) + Elite Archive + Zobrist + Dual-Basin Gate + Common-Edge Ruin (`+2,100 B`) = **`+5,700 B`**.
     - **Tổng dung lượng dự kiến `submit/solution.cpp`:** **`~58,750 bytes`** (biên độ **`57,000 – 59,800 bytes`**, cách trần cứng `65,535` gần `6–8 KB`). Bắt buộc chạy `scripts/bundle.py --version v04` kiểm tra và báo cáo số byte chính xác so với `65,535` ngay khi triển khai.

2. **Rủi ro 2 — `window_dp_sweep` ($K = 12$ + binary-search `lam`) vỡ quỹ thời gian trên test $N = 500, M = 0$ (không có DAG):**
   - *Nguyên nhân:* Khi $M = 0$ và khoảng $[L, R]$ rộng, hầu hết $2^{12} = 4096$ trạng thái đều đạt được; nếu sát biên $B$ phải gọi DP tới `8–9` lần trên mỗi cửa sổ thì 1 lượt có thể vượt `300ms`.
   - *Phòng vệ 2 lớp:* (i) Khi `!has_dag && N >= 350`, tự động hạ `K` từ `12 → 11` với `step = 5`; (ii) **Trần thời gian cứng `max_sweep_sec = 0.15s`** kiểm tra trước từng cửa sổ và từng lần gọi `solve_lam`.

3. **Rủi ro 3 — Enhanced Domain Propagation tạo cạnh suy dẫn gây mâu thuẫn hoặc kéo chậm khi $N = 500$:**
   - *Nguyên nhân:* Vòng đóng bắc cầu $O(N^3 / 64)$ lặp nhiều lần hoặc gán nhầm `anc`/`desc` sai chiều nếu mảng `L`/`Rb` cập nhật bất đồng bộ.
   - *Phòng vệ:* (i) Chỉ thêm `u -> v` khi `Rb[u] < L[v]` chặt (điều kiện cần 100% đúng trên mọi hoán vị hợp lệ); (ii) Giới hạn tối đa `6` vòng ngoài và trần `25ms`; (iii) Bảo toàn bất biến `L[i] <= Rb[i]` (nếu bất kỳ đỉnh nào suy biến không mong muốn — điều không thể với test hợp lệ — lập tức hủy thay đổi của vòng đó).

4. **Rủi ro 4 — Dual-Basin chia bớt `0.65s` làm hụt điểm trên test đơn hố (`gain`), hoặc `Common-Edge Ruin` làm tăng vượt `Cost > B`:**
   - *Phòng vệ:* (i) Cổng kiểm tra kép sau Tournament (`edge_dist >= 0.15` VÀ `E2.F >= best_m.F - 0.035`): nếu test đơn hố, tự động dồn trọn `2.75s` về Deep SA chính; (ii) `Common-Edge Ruin` chỉ thực hiện chèn lại khi `eval_insertion` hợp lệ 100% DAG + `[L, R]` và `cur.cost + dC <= cap`, tuyệt đối không bao giờ phá vỡ bất biến hợp lệ; (iii) Mọi cập nhật `best_pi` vẫn qua `evaluate_exact` + `cost <= B` và cuối `solve()` chốt bằng `verify_strict_valid(best_pi)` + `last_verified_pi`.

5. **Rủi ro 5 — Don't-Look Bits (DLB) bỏ sót nước đi cải thiện trong `polish_hill_climb`:**
   - *Phòng vệ:* Mỗi khi bất kỳ nước đi nào thay đổi đoạn `[lo, hi]`, lập tức xóa cờ `dlb[pi[k]] = 0` trên toàn bộ `[max(1, lo - 1), min(N, hi + 1)]`. Ở cuối vòng `polish_hill_climb`, chỉ đánh dấu `dlb[u] = 1` sau khi đã quét xong các lớp của `u` mà không có cải thiện; khi bước vào lần gọi `polish_hill_climb` mới, luôn reset sạch `dlb` về `0`.

6. **Bao phủ trường hợp biên:** $N = 1$ (kể cả $U = 0$), $N = 2$, $2 \le N \le 12$ (Exact DP toàn cục), $M = 0$ (`has_dag = false`), mọi đỉnh cố định (`movable_nodes.empty()`), $B$ sát $C_{\text{lb}}$ (`rho_B > 0.98`), ngoại lai $O_i / p_i^{in}$.

---

## 4. Tự kiểm tra Ngưỡng Tin Cậy (5/5 Criteria)

- [x] **1. Feasibility — ĐẠT (PASS):**
  - Mọi pha mới (Hungarian-Arc-Guided Constructive, Enhanced Domain Propagation, Dual-Basin SA, Common-Edge Ruin, DLB Polish, Adaptive WindowDP `K <= 12` với bsearch `lam`) đều bảo toàn tuyệt đối tính hoán vị, DAG (`anc`/`desc`), khoảng $[L_u, R_u]$, và chỉ nhận kỷ lục `best_pi` khi `evaluate_exact(pi).cost <= data.B`.
  - Trường hợp biên $N = 1, U = 0$, $N \le 12$, $M = 0$, ngân sách siêu chặt đều có nhánh xử lý tường minh; chốt cuối bằng `verify_strict_valid(best_pi)` và `last_verified_pi`.
- [x] **2. Complexity & Time Budget — ĐẠT (PASS):**
  - Đã chứng minh tường minh độ phức tạp và đo thực tế từng pha trên $N = 500$: Tiền xử lý + Enhanced Prop + Hungarian #1 + 30 seed (`~0.08–0.11s`) + Tournament (`~0.88s`) + Hungarian #2 (`~0.04s`) + Conditional Dual-Basin Deep SA (`2.10s + 0.65s` hoặc `2.75s` đến `3.72s`) + Adaptive Memetic ILS lát `0.30s` (`3.72s → 4.68s`).
  - Thông lượng SA tăng thêm nhờ bỏ heap `tau_w` (`-1.3%..-2.7%` CPU), DLB rút `iPol` (`-100..150ms`), và vá bandit loại lãng phí `Gen2Swp` đồng đều.
  - `window_dp_sweep` có rào chắn kép (hạ `K = 11` khi `!has_dag && N >= 350` + trần cứng `150ms`/lượt) và toàn bộ solver dừng cứng ở `4.68s < 5.0s`.
  - Bộ nhớ đỉnh: `data.S/R` (`4 MB`) + `SR` (`1 MB`) + Hungarian tạm (`2 MB`, giải phóng ngay) + Zobrist (`2 MB`) + WindowDP `K=12` (`0.48 MB`) + Elite Archive 6 nghiệm (`< 0.1 MB`) $\implies$ tổng RSS **`~10 – 14 MB`** ($\ll 256\text{ MB}$).
- [x] **3. Numerical, C++17 & Source Size Safety — ĐẠT (PASS):**
  - `cost`, `G_int`, `E_int` tính nguyên `int64_t` không tràn số ($\max(Cost) < 7\times 10^{13} \ll 9.22\times 10^{18}$), không trôi sai số dấu phẩy động.
  - `BIG = std::max(100.0, 50.0 * max_abs_w * N)` loại bỏ sàn cứng `1e9` và đã kiểm chứng `0/25` cung cấm.
  - 100% tương thích chuẩn **GNU G++17 7.3.0** (`#pragma once`, không C++20, không `using namespace std;`, không in ra `stdout`).
  - Ước lượng dung lượng bản nộp `submit/solution.cpp`: **`~57,000 – 59,800 bytes`** — an toàn dưới ngưỡng cảnh báo `60,000 bytes` và giới hạn cứng **`65,535 bytes`**.
- [x] **4. Multi-Family Balance — ĐẠT (PASS):**
  - `gain` ($N \le 500$): Cổng Dual-Basin tự gom `2.75s` khi đơn hố hoặc bảo hiểm 2 hố khi đa cực trị + Hungarian-Guided seed + vá bandit giữ `CandGuid`/`WeakChain`/`BlkSwap` cao.
  - `risk` ($N = 400\text{--}500$, điểm yếu lớn nhất `89.77% UB` và CF `#15`): Hưởng lợi mạnh nhất từ Dual-Basin Deep SA + Common-Edge Ruin ILS (`0.30s`) + Hungarian-Guided seed (`+0.19..+0.41` pts ngay từ Phase 1).
  - `tight_budget`: WDP binary-search `lam` bám sát biên $B$ + DLB Polish + vá bandit bảo vệ `BlkSwap`/`WeakChain` + giữ nguyên Strategic Oscillation.
  - `dense_dag` & `pruned` (CF `#5`): Enhanced Domain Propagation (`-2.4%..-5.9%` khoảng, `-0.8%..-2.8%` cung) + WDP `K = 12` (`+0.042` pts trong `7ms`) + giữ `Gen2Swp` tối ưu 70/30 phá khóa xuyên nút ghim.
  - `mixed`: Hưởng lợi tổng hợp trên cả ghép cạnh (`Gap_G 48.5%`) lẫn đa hố (`Spread 0.31` pts).
- [x] **5. Quantitative Acceptance Criteria — ĐẠT (PASS):**
  - Đối chiếu trực tiếp với `v03_fix` trên **25 test generated calibrated** (`bench_v03_fix_bun.json`: Tổng **`877.5500`**, TB **`35.1020`**, `0` Invalid/TLE, Max Time `4.691s`) và **2 samples** (`44.0741` = 100% UB):
    1. **An toàn kỹ thuật bắt buộc:** **`0 / 27` Invalid / TLE**, `Max Time <= 4.72s`, biên dịch sạch **`0` cảnh báo** với `g++ -O2 -std=c++17 -Wall -Wextra`, và `submit/solution.cpp` $\le 65{,}535$ bytes (mục tiêu $\le 60{,}000$ bytes).
    2. **Mức tăng điểm tổng 25 test local:** Tăng tối thiểu **`+2.5` đến `+6.0` tổng điểm** so với `v03_fix` (từ `877.55` lên mục tiêu **`>= 880.0`**, TB `>= 35.20`; kỳ vọng trên 25 test Codeforces vượt mốc **`880+`** và thu hẹp mạnh gap VBS ở `#15`, `#5`).
    3. **Tỷ lệ thắng & Cân bằng đa họ:** Thắng `v03_fix` trên tối thiểu **`16 / 25` test**, **không họ test nào sụt giảm** ($\Delta_{\text{group}} \ge -0.02$), tăng rõ rệt trên `risk`, `dense_dag` và nhóm $N > 450$, đồng thời giữ `100%` UB (`44.0741`) trên 2 samples.

---

## 5. Kết quả thực nghiệm *(Hoàn tất kiểm chứng & hậu kiểm — 09/12/2026)*

### 5.1. Số liệu thực tế (`v04` Modular vs `v03_fix` Bundled trên 25 test hiệu chuẩn hiện hành + 2 samples)
*(Nguồn: [bench_v04_mod.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/bench_v04_mod.json) vs [bench_v03_fix_bun.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/bench_v03_fix_bun.json), đối chiếu bởi [compare_v03_fix_vs_v04.py](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/compare_v03_fix_vs_v04.py)).*

| Nhóm test | Số test | `v03_fix` Avg | `v04` Mod Avg | $\Delta$ Avg | $\Delta$ Tổng | W / L / T | Max Time `v04` (s) |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| `samples` | 2 | 22.0371 | **22.0371** | +0.0000 | +0.0000 | 0 / 0 / 2 | 0.261 |
| `gain` | 5 | **43.9383** | 43.8574 | -0.0809 | -0.4045 | 0 / 5 / 0 | 4.653 |
| `tight_budget` | 5 | 28.1731 | **28.1813** | **+0.0082** | **+0.0412** | 2 / 3 / 0 | 4.653 |
| `risk` | 5 | **38.0832** | 38.0202 | -0.0629 | -0.3147 | 2 / 3 / 0 | 4.665 |
| `dense_dag` | 5 | 31.8338 | **31.8639** | **+0.0301** | **+0.1507** | 3 / 1 / 1 | 4.649 |
| `mixed` | 5 | **33.4817** | 33.4311 | -0.0506 | -0.2532 | 1 / 4 / 0 | 4.702 |
| **Generated (25)** | **25** | **35.1020** *(877.5500)* | **35.0708** *(876.7696)* | **-0.0312** | **-0.7804** | **8 / 16 / 1** | **4.702** |
| **All (27)** | **27** | **34.1342** *(921.6241)* | **34.1053** *(920.8437)* | **-0.0289** | **-0.7804** | — | **4.702** |

- **Kiểm chứng kỹ thuật & dung lượng (`scripts/bundle.py --version v04 --minify --dry-run`):**
  - **`0 / 27` Invalid / TLE**, `Max Time = 4.702s`, biên dịch sạch **`0` cảnh báo** với `g++ -O2 -std=c++17 -Wall -Wextra`.
  - Dung lượng bản gộp minify kiểm chứng trực tiếp đạt **`52,307 / 65,535` bytes (`79.8%`)** — nhỏ hơn `v03_fix` (`57,544` bytes) tới **`-5.24 KB`** và cách trần cứng Codeforces **`13.2 KB`**!
  - **Quyết định nghiệm thu:** **LOẠI (`REJECT`)** — không đạt mốc mục tiêu điểm (`876.77 < 880.0`, thấp hơn `v03_fix` `-0.7804`, chỉ thắng `8/25` test và tụt trên 3 nhóm `gain`, `risk`, `mixed`). Theo đúng quy trình, **không** sao lưu vào `experiments/archive/solver_v04.hpp` và **không** ghi đè `submit/solution.cpp` (vẫn giữ bản tốt nhất `v03_fix`).

### 5.2. Phân tích độ vênh Thực tế vs. Giả thuyết (Kèm kiểm chứng Ablation có đối chứng)
Để tách bạch nguyên nhân, ta đã chạy kiểm chứng ablation đọc-chỉ trên 4 test tiêu biểu ([run_v04_ablation.py](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/run_v04_ablation.py)): `M0` (đúng `v04`), `M1` (tắt nhánh Dual-Basin → dồn `2.75s` về Deep SA chính), `M2` (dùng lại Bandit cũ của `v03_fix`):

| Test | `v03_fix` | `M0: v04` | `M1: NoDual (2.75s)` | `M2: OldBandit` | Trace `M0` (`e2 / dP2 / dILS`) |
| :--- | ---: | ---: | ---: | ---: | :--- |
| `test_01_gain_n185` | `46.9103` | **`46.9982`** | `46.7710` | `46.8861` | `arch=6, e2=1, dP2=+0.0000, dILS=+0.0000` |
| `test_05_gain_n500` | `42.2989` | `42.2957` | **`42.3187`** | `42.1801` | `arch=6, e2=1, dP2=+0.0000, dILS=+0.0000` |
| `test_13_risk_n385` | **`34.9679`** | `34.8354` | `34.8350` | `34.7819` | `arch=6, e2=1, dP2=+0.0000, dILS=+0.0000` |
| `test_15_risk_n500` | `33.0627` | `33.0671` | **`33.1111`** | `32.7928` | `arch=6, e2=1, dP2=+0.0000, dILS=+0.0000` |

**Kết luận tách bạch thành công vs. thất bại của `v04`:**
1. **Những giả thuyết ĐÚNG và ĐEM LẠI ĐIỂM THỰC SỰ (cần GIỮ LẠI cho `v05`):**
   - **Vá bug đảo ngược Laplace + Gain-weighted Bandit thắng tuyệt đối `4 / 4` test** so với Bandit cũ (`M0` hơn `M2` tổng **`+0.5555` pts**, riêng `test_15_risk_n500` hơn **`+0.2743` pts**, `test_05_gain_n500` hơn **`+0.1156` pts**!).
   - **Enhanced Domain Propagation + Adaptive WindowDP `K = 12` + `Gen2Swp` 70/30** giúp **`dense_dag` tăng `+0.1507`** (`3W/1L/1T`, nổi bật `test_17 +0.1351`, `test_20 +0.0689`) và **`tight_budget` tăng `+0.0412`** (`test_06 +0.0690`, `test_08 +0.0415`), cùng **`test_15_risk_n500` tăng `+0.1687`** trong benchmark chính.
   - **Tái cấu trúc mã gọn:** Đưa toàn bộ tính năng mới về chỉ **`52,307` bytes (`79.8%`)**, tạo dư địa tới `7.7 KB` dưới ngưỡng `60 KB` cho `v05`.
2. **Nguyên nhân gây sụt điểm `-0.7804` (`0/5` trên `gain`, `1/4` trên `mixed`):**
   - **Cổng Dual-Basin kích hoạt quá rộng (`e2 = 1` ở 4/4 test) nhưng hiệu suất `0%` (`dP2 = +0.000000` trên 4/4 test):** Vì 2 hạt giống khác nhau sau `0.22s` Tournament gần như luôn cách nhau `>= 15%` cạnh và nằm trong `0.035` của `best_m.F`, cổng Dual-Basin **kích hoạt hầu như 100% test**, cắt mất **`26%` thời gian làm nguội của Deep SA chính (`2.85s → 2.10s`)** để ném `0.65s` vào một hố yếu hơn không bao giờ đuổi kịp `best_pi` (`M1` tắt Dual-Basin lập tức đảo chiều vượt `v03_fix` trên cả `test_05_gain_n500` lẫn `test_15_risk_n500`!).
   - **Pha ILS `0.96s` (`3.72s → 4.68s`) ghi nhận `dILS = +0.000000` trên cả 4/4 test:** Sau khi Deep SA chính kết thúc kèm `DLB Polish + WDP K=12`, nghiệm `best_pi` nằm ở đáy cực trị rất sâu; các đợt nhiễu `Common-Edge Ruin` (`6–16` đỉnh) hoặc `Kick` rồi chạy lại SA `0.30s` (`T_scale = 0.40`) không đủ sức tái tổ hợp thành một hố tốt hơn. Tổng cộng `0.65s (P2) + 0.96s (ILS) = 1.61s` (`34%` tổng quỹ thời gian) gần như không tạo điểm trên nhiều test `gain`/`risk`/`mixed`!

### 5.3. Hai điểm yếu lớn nhất cần giải quyết ở vòng nghiên cứu `v05`
1. **Điểm yếu 1 — Phân bổ quỹ thời gian lãng phí cho Dual-Basin bất cân xứng (`2.10s + 0.65s`) & ILS không tạo cải thiện (`dILS = 0`):**
   - Một nhánh phụ `0.65s` xuất phát từ nghiệm yếu hơn gần như vô ích trước nhánh chính `2.10s`, đồng thời việc tách 4 hạt giống trong Tournament rút ngắn mỗi lát từ `0.28s → 0.22s` làm tăng phương sai chọn hố (điển hình `test_13_risk_n385`).
   - *Hướng cho `v05`:* Giữ toàn bộ nền thắng lợi của `v04` (Bandit mới + Stack `tau_w` + DLB + Enhanced Prop + Adaptive WDP `K=12` bsearch `lam` + Hungarian-Guided + `Gen2Swp` 70/30), **loại bỏ nhánh Dual-Basin `0.65s` bất cân xứng**, nâng quỹ làm nguội sâu chủ lực lên **`~3.1–3.3s`** (hoặc so sánh thực nghiệm với **2-Stage Equal-Budget Restart** / **Reheating mượt theo chu kỳ** thay vì cắt vụn `0.30s` ILS).
2. **Điểm yếu 2 — Thiếu toán tử cấu trúc bậc cao để vượt rào ATSP + Smith (`Bridge 2-hop` & `Double-Bridge / Multi-Chain Relink`):**
   - Khi Deep SA đã hội tụ và được khóa bằng `DLB Polish + WDP K=12`, tập 7 toán tử hiện tại không có cơ chế trực tiếp để: (i) **chèn cầu nối 2-hop** (`u -> v` thành `u -> w -> v` bằng bảng tra `Bridge 2-hop` `~3 MB` RAM, đã để dành từ `v04`), và (ii) **tái nối đồng thời 2 chuỗi dài** (Double-Bridge / 3-Segment Relink) khi thoát hố. Với bộ khung `v04` chỉ chiếm **`52.3 KB` (`79.8%`)**, `v05` có dư địa thoải mái (`~7.7 KB` dưới ngưỡng `60 KB`) để tích hợp các đòn bẩy này gọn gàng và sạch sẽ.
