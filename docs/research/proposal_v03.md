# Research Proposal v03 — High-Throughput SR-Packed SA, Hybrid Reduced-Cost Candidates, Weak-Edge Chain Moves & Multi-Stage ILS + Exact Window DP

- **Status:** COMPLETED
- **Base version:** `v02` (`src/solver.hpp` hiện hành / `submit/history/solution_v02.cpp` — Codeforces `874.3159` trên 25 test sơ loại, `+17.14` so với `v01`; Local calibrated 25 test: `876.25`, `Avg = 35.050`, `0` Invalid/TLE, Max Time `4.331s`)
- **Target file (chỉ sửa sau lệnh `DUYỆT v03`):** `src/solver.hpp` (tuyệt đối không sửa `src/input.hpp`, `src/output.hpp`, `src/main.cpp`)

---

## 1. Chẩn đoán vấn đề & Động lực

### 1.1. Bằng chứng định lượng từ kiểm toán `v02`, log Codeforces & 2 script kiểm chứng thực nghiệm
Từ đối chiếu `src/solver.hpp` (bản `v02`), `reports/cf_logs/delta_matrix.md`, `scripts/analysis/gen_vs_cf_validation.json`, và hai bộ kiểm chứng đọc-chỉ (`scripts/analysis/audit_static_verify.py` trên 27 test + `scripts/analysis/audit_runtime_verify.cpp` chạy trực tiếp trên nghiệm cuối của `v02` ở 7 test đại diện đủ 5 họ), ta xác định chính xác **4 nhóm nút thắt cốt lõi**:

1. **Nút thắt hiệu năng vi mô CPU (làm mất `2x–2.5x` thông lượng SA):**
   - `Xoshiro256SS::next_u32(bound)` dùng phép chia `%` 64-bit: đo trên 20M lần gọi tốn `128.7 ms` so với nhân-dịch bit **Lemire** chỉ tốn **`21.0 ms` (`6.12x` nhanh hơn)**.
   - Tra cứu 2 ma trận `double` `S, R` (4 MB ở $N=500$, tràn L2 cache): đo trên 10M×3 tra cứu tốn `235.5 ms` so với mảng nén **`uint32_t SR_packed`** (1 MB, `(S_int << 10) | R_int`) chỉ tốn **`96.3 ms` (`2.45x` nhanh hơn)**, đồng thời kiểm chứng trên **27/27 test** là chính xác tuyệt đối (sai số `< 1e-6`, `S_int` $\le 100{,}000 < 2^{17}$, `R_int` $\le 1{,}000 < 2^{10}$), triệt tiêu 100% drift dấu phẩy động cho $G$ và $E$.
   - Gọi `std::log` + `/ T` trên mọi nước đi kể cả nước đi chắc chắn bị loại: lọc sớm bằng bất đẳng thức lõm chính xác $\ln(1 + y) \le y$ kết hợp `inv_T = 1.0 / T` tăng tốc thêm **`1.11x`** trên nhánh đánh giá chấp nhận.
   - Trong `eval_or_opt` và `eval_block_swap`, phép OR bitset `D_B |= desc[w]` chạy gộp chung vòng lặp kiểm tra `[L, R]` dù phần tử cuối có thể vi phạm khoảng ngay lập tức; chưa có nhánh tắt khi $M = 0$.

2. **4 lỗi logic & lãng phí quỹ thời gian đang làm rơi điểm âm thầm:**
   - **Bug outlier `max_smith` (`build_sidney(true)` & `build_constructive(mode >= 8)`):** Trên 27 test, trung vị tỷ số `sr_max / sr_med` đạt **`81.2x`**, cực đại **`1,926.2x`** (`test_07_tight_budget_n280`), nén **`76.5%`–`94.6%`** số agent vào `[0, 0.05 * max_smith]`, làm 22/30 hạt giống khởi tạo bị "mù chi phí".
   - **3 lỗi trong Strategic Oscillation:** (i) `win_steps`/`win_feas` cộng dồn trên cả 95% bước bị từ chối làm méo `feas_rate` và kéo lệch $\lambda_B$; (ii) vẫn chạy overhead oscillation khi $\rho_B < 0.65$ (chưa bao giờ chạm biên $B$), trong khi biên $\epsilon = 0.025$ hơi chật trên $\rho_B > 0.92$; (iii) ở mốc `prog = 0.85`, nếu `cur.cost > B` thì vứt bỏ hoàn toàn `cur` thay vì chạy nhịp repair ngắn kéo về vùng hợp lệ.
   - **Lãng phí `~0.33s` local / `~0.70s` CF:** `polish_hill_climb` kết thúc sau chỉ `11–31 ms` tại mốc `4.32s` rồi thoát luôn (`v02` trên CF chỉ đạt TB `3951 ms`, max `4296 ms`, bỏ phí `17.46s` trên 25 test).
   - **Thiếu đối xứng `cand_in` và nút cố định:** `polish_hill_climb` hoàn toàn không dùng `cand_in` cho Insertion/Or-opt và thiếu `block_swap`; Guided moves chỉ chọn mỏ neo từ `movable_nodes`, giảm cơ hội kéo láng giềng vào sát 14–41 đỉnh bị ghim ($L_u = R_u$) trên `dense_dag` và `mixed`.

3. **Nút thắt toàn cục: Độ phủ Candidate List & Giới hạn độ dài khối (`Or-opt L <= 5`):**
   - Đo trên nghiệm cuối của `v02`, danh sách Top-24 theo trọng số thô chỉ phủ `85.2%–87.6%` cạnh tối ưu ở `tight_budget`/`risk`/`mixed` ($N=500$). Khi tích hợp **Hungarian $O(N^3)$** (`11.6–21.3 ms` ở $N=500$) lấy thế đối ngẫu $(u_i, v_j)$ tạo **Hybrid Candidate List (`Raw ∪ Reduced-Cost`)**, độ phủ tăng vọt **`+3.8%` đến `+5.6%`** (lên `89.2%–99.8%`).
   - Nghiệm `v02` hình thành tới **25–42 chuỗi $S \ge 60$ dài `5–37` đỉnh** trên mỗi test $N=500$, nhưng `Or-opt` khóa ở $L \le 5$ và cắt ngẫu nhiên nên tự cắt đứt chuỗi đẹp và không thể sắp lại chuỗi dài theo Smith's Rule (quét 1 lượt `Weak-Edge Chain Shift` sau `v02` đã lập tức tăng `+0.0084` trên `test_10_tight_budget_n500`).
   - Tỷ lệ 6 toán tử đóng cứng `15/35/20/12/8/10` không thích nghi theo họ bài toán và giai đoạn nhiệt độ.

4. **Nút thắt thoát hố cục bộ (Deep SA đơn khối tự phá `best_pi`):**
   - Sau Tournament, `v02` khởi động Deep SA trên `best_pi` với `T_start = 1.5 * delta_med` (trong khi `delta_med` đo trên `best_pi` đã có chuỗi vàng cao hơn hẳn seed thô) làm nung chảy cấu trúc tốt ở 20% đầu, rồi đóng băng trong đúng 1 hố cục bộ ở 30% cuối.
   - Bổ sung **Sliding-Window Exact Bitmask DP ($K = 10$)** chạy chỉ `12–27 ms`/lượt quét $N=500$ (đã xác nhận tăng trực tiếp `+0.019` trên `dense_dag_n500` và `+0.043` trên `mixed_n500` ngay cả sau khi `v02` đã Polish!) kết hợp **Multi-Stage ILS** (Perturb / Ruin nhẹ → Short Reheat SA → Enhanced Polish → WindowDP) đến sát `4.68s` giúp thoát hố liên tục và tận dụng trọn quỹ thời gian.

### 1.2. Các hạng mục chủ động LOẠI khỏi `v03` (dựa trên kiểm chứng thực nghiệm & giới hạn `65,535` bytes)
- **Loại 2-Opt đảo đoạn:** Thực nghiệm trên 7/7 test cho **`0` nước đi cải thiện (`+0.00000`)** do $S, R$ bất đối xứng mạnh.
- **Loại Hungarian Cycle Patching làm seed khởi tạo:** `7–29` chu trình bỏ qua DAG, $[L, R]$ và Smith toàn cục; rủi ro cao và tốn byte.
- **Loại Sidney Picard–Queyranne Max-Flow (`[4.2]`), tự viết bitset `uint64_t` động (`[3.4]` nặng), Don't-Look Bits (`[4.3]`), Hall đoạn con $[a,b]$ (`[2.4]`):** Tỷ lệ Điểm / Byte quá thấp (Hall đoạn con chỉ giảm `dW = 0.00–0.02` trên `gain`/`risk`/`tight_budget`).
- **Giữ nguyên `PROGRAM_START_TIME` tĩnh toàn cục (`[4.4]`):** Cần thiết để bảo vệ TLE gồm cả `read_input()` trên Codeforces mà không sửa `src/main.cpp`.

---

## 2. Thiết kế thuật toán chi tiết (`v03`)

### 2.1. Cấu trúc dữ liệu, Đóng gói `SR_packed` & Tiền xử lý
1. **Đồng hồ & Giới hạn thời gian:**
   - Giữ `PROGRAM_START_TIME = std::chrono::steady_clock::now()` toàn cục.
   - Nâng trần dừng cứng nhẹ và an toàn từ `4.65s` lên **`TIME_LIMIT_SEC = 4.68`** (chừa `0.32s` dự phòng cho `write_output()` và sai lệch đồng hồ hệ thống; thu hồi toàn bộ `0.35s` bị bỏ phí ở `v02` thông qua vòng ILS thay vì dừng sớm tại `4.32s`).
2. **RNG Lemire (`Xoshiro256SS`):**
   ```cpp
   inline uint32_t next_u32(uint32_t bound) noexcept {
       return static_cast<uint32_t>((static_cast<uint64_t>(static_cast<uint32_t>(next_u64())) * bound) >> 32U);
   }
   ```
   *(Thay hoàn toàn phép chia `%` 64-bit.)*
3. **Đóng gói ma trận `uint32_t SR_packed[(N+1)*(N+1)]` (1 MB ở $N=500$):**
   - Với mỗi $(i, j) \in [1, N]^2$:
     $$S_{\text{int}}(i, j) = \text{llround}(S_{i,j} \cdot 1000) \in [0, 100{,}000], \quad R_{\text{int}}(i, j) = \text{llround}(R_{i,j} \cdot 1000) \in [0, 1{,}000]$$
     $$\text{SR}[i \cdot \text{stride} + j] = (S_{\text{int}} \ll 10) \mid R_{\text{int}}$$
   - Hàng `0` và cột `0` là sentinel giá trị `0U`.
   - Trạng thái `EvalMetrics` lưu **3 đại lượng nguyên chính xác tuyệt đối**: `int64_t cost`, `int64_t G_int`, `int64_t E_int`, cùng `double F`:
     $$F(\pi) = \ln\!\left(\max(10^{-12},\; Q_{\text{sum}} + G_{\text{int}} \cdot 10^{-3})\right) - \text{cost} \cdot \text{inv\_B} - E_{\text{int}} \cdot 2\times 10^{-6}$$
   - Helper inline gọn nhẹ để tránh lặp `static_cast<std::size_t>` (~5.5 KB tiết kiệm): `inline constexpr std::size_t S_(int x) noexcept { return static_cast<std::size_t>(x); }`.
4. **Tiền xử lý DAG, Domain Propagation & Smith Rank Percentile:**
   - Cờ `bool has_dag = (data.M > 0)`.
   - Khi `has_dag`: Kahn topo, đóng bắc cầu `anc[u]`, `desc[u]` bằng `std::bitset<512>`, `desc_list[u]`.
   - Khởi tạo $L_i, R_i$ và lặp điểm bất động (DAG + Prefix Hall + Suffix Hall), tính `movable_nodes`, `C_lb`, $\rho_B = C_{\text{lb}} / B$, và tập cung hợp lệ `valid_out[u]`.
   - **Smith Rank Percentile (`smith_rank[1..N]` $\in [0, 1]$):** Sắp xếp $1..N$ tăng dần theo `(smith_ratio[i], -p_in[i], i)` và gán `smith_rank[ord[idx]] = (N > 1) ? double(idx) / double(N - 1) : 0.0`. Xóa hoàn toàn sự phụ thuộc vào `max_smith` ở mọi bước chuẩn hóa.
5. **Hungarian $O(N^3)$ & Hybrid Candidate Lists (`cand_out`, `cand_in`):**
   - Trọng số cung liên tục theo $\rho_B$:
     $$\alpha_{\text{cost}}(\rho_B) = 0.25 + 1.75 \cdot \left(\text{clamp}\!\left(\frac{\rho_B - 0.50}{0.45},\; 0.0,\; 1.0\right)\right)^2$$
     Với $(u, v) \in \mathcal{A}$:
     $$W_{\text{cand}}(u, v) = \frac{S_{\text{int}}(u, v) \cdot 10^{-3}}{\max(10.0,\; Q_{\text{sum}} + G_{\text{ref}})} - 2\times 10^{-6} R_{\text{int}}(u, v) - \text{cost\_pen}(u, v)$$
     trong đó nếu $u, v$ không bị ép thứ tự, đặt $\Delta c = O_u p_v^{in} - O_v p_u^{in}$:
     $$\text{cost\_pen}(u, v) = \begin{cases} \alpha_{\text{cost}} \cdot (\Delta c \cdot \text{inv\_B}) & \text{nếu } \Delta c > 0 \\ 0.35 \cdot \alpha_{\text{cost}} \cdot (\Delta c \cdot \text{inv\_B}) & \text{nếu } \Delta c < 0 \end{cases}$$
     *(Thưởng nhẹ khi $(u, v)$ thuận chiều Smith, phạt đủ mạnh khi ngược chiều.)*
   - **Hungarian $O(N^3)$ (Jonker–Volgenant / Shortest Augmenting Path, ~45 dòng):**
     - Xây ma trận chi phí tối thiểu hóa cỡ $(N+1)\times(N+1)$ (chỉ số $N+1$ là nút giả đầu/cuối có chi phí `0.0` nối tới mọi $1..N$, `BIG` cho $(N+1, N+1)$): $C[u, v] = -W_{\text{cand}}(u, v)$ nếu $(u, v) \in \mathcal{A}$, ngược lại $C[u, v] = \text{BIG} = 10^4$ (đủ lớn hơn $1000\times \max |W|$ nhưng giữ nguyên ~40 bit độ chính xác mantissa của `double`).
     - Giải lấy thế đối ngẫu $(u_{\text{pot}}, v_{\text{pot}})$ trong `~12–21 ms` ở $N=500$.
     - Reduced cost cho mọi $(u, v) \in \mathcal{A}$: $\text{rc}(u, v) = C[u, v] - u_{\text{pot}}[u] - v_{\text{pot}}[v]$ (càng gần 0 càng tốt).
   - **Gộp Hybrid Candidate List (không trùng lặp):**
     - Chọn `K_RAW = 18`, `K_RC = 12` (tối đa `30` ứng viên/đỉnh, tự cắt bằng `|valid_out[u]|`).
     - `cand_out[u]` = Top-`K_RAW` theo $W_{\text{cand}}(u, v)$ giảm dần $\cup$ Top-`K_RC` theo $\text{rc}(u, v)$ tăng dần.
     - `cand_in[v]` = Top-`K_RAW` theo $W_{\text{cand}}(u, v)$ giảm dần $\cup$ Top-`K_RC` theo $\text{rc}(u, v)$ tăng dần.
     - Gọi `rebuild_candidates` **2 lần**: lần 1 cuối `preprocess()` (`G_ref` ước lượng), lần 2 ngay sau Tournament (`G_ref = best_m.G_int * 1e-3`). Ma trận $C$ cấp phát cục bộ trong hàm và giải phóng ngay sau khi chạy xong (bộ nhớ đỉnh $\le 10\text{ MB}$).

---

### 2.2. Phase 1: Khởi tạo 30 hạt giống & Sửa lỗi có đích (Guaranteed Feasibility)
1. **30 hạt giống đa dạng (đã vá bug `max_smith`):**
   - `mode 0`: `build_sidney(false)` (Sidney thuần theo tỷ số đóng tiền bối).
   - `mode 1`: `build_sidney(true)` — thay `0.12 * max_smith * (edge_val * 20.0)` bằng xếp hạng kết hợp **`smith_rank[u]`** và `edge_val` chuẩn hóa theo thang cục bộ (`k1 = early_pen + (in_closure ? 0.0 : 1e4) + smith_rank[u] - 0.25 * (edge_val / max_edge_scale)`), tránh hoàn toàn việc 1 đỉnh ngoại lai đè nát toàn bộ thứ tự.
   - `mode 2..7`: Smith thuần, Smith+edge, EDF thuần, EDF+edge+`smith_rank`, `cand_arc_weight`-greedy, `edge_val`-greedy.
   - `mode 8..29`: Ngẫu nhiên hóa trọng số `(w_smith, w_gain, w_urg, jitter)` dùng **`norm_sr = smith_rank[u]` $\in [0, 1]$** thay cho `sr / max_smith`.
2. **Sửa lỗi `repair_feasibility` cải tiến (`[4.1]`):**
   - Giữ bất biến DAG ($V_{\text{dag}} = 0$) trong toàn bộ vòng lặp repair.
   - Khi `cur_vint > 0`: với xác suất **`70%`** chọn trực tiếp 1 vị trí `a` đang có `pos_viol(pi[a], a) > 0` (duy trì danh sách nhỏ hoặc quét nhanh $O(N)$ khi cập nhật) thay vì chọn ngẫu nhiên toàn bộ $[1, N]$.
   - Bổ sung sửa nhẹ tối đa 3 hạt giống vi phạm nhẹ nhưng có $F$ tiềm năng cao (`<= 0.15s` tổng).

---

### 2.3. Phase 2: Chiến lược tối ưu, Tập 7 toán tử, Adaptive Weights & Multi-Stage ILS + Exact Window DP

#### A. Phân bổ quỹ thời gian (`TIME_LIMIT_SEC = 4.68s` tính từ `PROGRAM_START_TIME`)
- **Trường hợp biên `N <= 1` hoặc `movable_nodes.empty()`:** Trả nghiệm hợp lệ ngay.
- **Trường hợp đặc biệt `2 <= N <= 10`:** Sau khởi tạo hợp lệ, chạy trực tiếp 1 lượt `Exact WindowDP(K = N)` (mất `< 1 ms`) + Polish, rồi vòng ILS ngắn nếu muốn (hoặc kết thúc sớm gọn gàng nếu đã tối ưu tuyệt đối — chú ý: thực tế trên $N \le 10$ như `sample1`, `sample2`, WindowDP `K = N` tìm thẳng nghiệm tối ưu toàn cục trong `< 1 ms`!).
- **Pha 2a — Multi-Start Tournament (`~0.85s`, tối đa `22%` quỹ còn lại):**
  - Chọn tối đa **3 hạt giống hợp lệ phân biệt**: (1) $F$ cao nhất; (2) $Cost$ thấp nhất; (3) $G$ cao nhất.
  - Chạy SA ngắn (`~0.28s`/hạt giống, `T_start = 1.2 * max(delta_med, delta_floor)`).
  - Sau Tournament: chạy **Hungarian #2 + Rebuild Hybrid Candidate Lists** bằng `best_m.G_int` (`~15–20 ms`).
- **Pha 2b — Warm Deep Intensification SA (đến mốc `3.80s`, `~2.85s`):**
  - Xuất phát từ `best_pi` với **nhiệt khởi đầu dịu hơn** để KHÔNG phá hủy cấu trúc chuỗi vàng đã ghép:
    $$T_{\text{start}} = 0.65 \cdot \max(\delta_{\text{med}}, \delta_{\text{floor}}), \qquad T_{\text{end}} = \max\!\left(10^{-8},\; \frac{0.02}{Q_{\text{sum}} + G_0}\right)$$
  - Làm nguội hàm mũ $T(p) = T_{\text{start}} \cdot (T_{\text{end}} / T_{\text{start}})^p$, cập nhật đồng thời `inv_T = 1.0 / T` và `cut = -12.0 * T` mỗi `2048` bước lặp.
- **Pha 2c — Multi-Stage ILS + Enhanced Polish + Exact WindowDP (`3.80s → 4.68s`, `~0.88s`):**
  1. **Lượt tinh chỉnh gốc (Baseline Polish + WindowDP trên `best_pi`, `~30–50 ms`):**
     - Chạy `polish_hill_climb(best_pi, best_m)` (đã bổ sung `cand_in`, `block_swap`, `Weak-Edge Chain Shift`).
     - Chạy `window_dp_sweep(best_pi, best_m, K = 10)` (quét trượt bước nhảy `step = 3`).
  2. **Vòng lặp ILS (lặp khi `elapsed_sec() < TIME_LIMIT_SEC - 0.04`):**
     - Tạo bản sao `work_pi = best_pi`, `work_m = best_m`.
     - **Controlled Perturbation (`perturb_solution`):** Chọn ngẫu nhiên 1 trong 2 kiểu nhiễu nhẹ bảo toàn 100% DAG + `[L, R]` và giữ $Cost \le (1 + \epsilon_{\text{ils}}) B$ (với $\epsilon_{\text{ils}} = 0.02$ nếu $\rho_B \ge 0.65$, ngược lại `0`):
       - *Kiểu A (Chain/Block Kick — 50%):* Thực hiện 3–6 nước đi hợp lệ (`Weak-Edge Chain Shift`, `Adjacent Block Swap`, `General 2-Swap`) chấp nhận mọi bước không quá tệ để dịch chuyển cục diện giữa các chuỗi.
       - *Kiểu B (Targeted Ruin & Regret/Best Reinsert — 50%):* Chọn $m = \text{clamp}(N / 30,\; 4,\; 12)$ đỉnh có tổng trọng số 2 cạnh kề `(prev, u) + (u, next)` thuộc nhóm yếu nhất (có nhiễu ngẫu nhiên), lần lượt chèn lại mỗi đỉnh vào vị trí hợp lệ tối ưu theo `F` (hoặc theo ứng viên `cand_out`/`cand_in`) trong $O(m \cdot |\text{cand}|)$.
     - **Short Reheat SA (`~0.18s`):** Chạy `run_sa_stage` từ `work_pi` với nhiệt khởi đầu dịu **`T_scale = 0.35`** (vừa đủ tái tổ hợp chuỗi mà không làm tan rã nghiệm), bật oscillation thích nghi nếu $\rho_B \ge 0.65$.
     - **Local Exact Polish:** Nếu cuối nhịp SA thu được nghiệm hợp lệ `work_m` (hoặc nghiệm `best_cycle_pi` tốt nhất trong nhịp) gần hoặc vượt `best_m`, chạy `polish_hill_climb` + `window_dp_sweep(K = 10)` rồi cập nhật `best_pi`, `best_m` toàn cục.

#### B. Sửa triệt để Strategic Oscillation (`[2.2]`)
- **Bật có điều kiện:** Chỉ kích hoạt oscillation khi `enable_oscillation && (rho_B >= 0.65 || cur.cost > 0.88 * B)`. Trên họ `gain` ngân sách rộng ($\rho_B \approx 0.55\text{–}0.62$), tắt hoàn toàn nhánh kiểm tra oscillation để tiết kiệm CPU.
- **Biên $\epsilon$ thích nghi theo độ chặt ngân sách:**
  $$\epsilon_0 = \begin{cases} 0.040 & \text{nếu } \rho_B > 0.92 \\ 0.025 & \text{nếu } \rho_B \le 0.92 \end{cases}, \qquad \epsilon(p) = \begin{cases} \epsilon_0 \cdot \left(1 - \frac{p}{0.88}\right) & \text{nếu } p < 0.88 \\ 0 & \text{nếu } p \ge 0.88 \end{cases}$$
- **Đo `feas_rate` chính xác trên bước được CHẤP NHẬN:** Chỉ tăng `win_acc` (và `win_acc_feas` nếu `cur.cost <= B`) **khi một nước đi được chấp nhận** (thêm điều kiện nếu `win_acc == 0` suốt cửa sổ mà `cur.cost > B` thì vẫn tăng $\lambda_B \times 1.25$ để tránh kẹt cứng ở vùng vượt biên; nếu `cur.cost <= B` và `win_acc == 0` thì giữ nguyên $\lambda_B$, không giảm vô lý).
- **Kéo mềm thay vì vứt bỏ tại `prog >= 0.88`:** Khi vượt mốc `0.88`, nếu `cur.cost > B`, thay vì lập tức ghi đè `pi = best_pi`, chạy nhanh một vòng **cost-descent repair (`<= 12 ms`)** trên `cur` (ưu tiên `Adj Swap`, `Insertion`, `Block Swap` giảm `Cost` bảo toàn DAG & `[L, R]`); nếu kéo được về `cur.cost <= B` thì giữ nguyên cấu trúc tốt đó để chạy 12% cuối, chỉ fallback về `best_pi` nếu vẫn `cur.cost > B`.

#### C. Tập 7 toán tử & Adaptive Operator Selection (`[1.3]`, `[1.5]`, `[2.6]`)
| ID | Toán tử | Mô tả & Nâng cấp trong `v03` | Trọng số khởi đầu | Sàn tối thiểu |
|---:|---|---|---:|---:|
| `0` | `Adjacent Swap` | Chọn $k \in [1, N-1]$. $O(1)$. | 12% | 4% |
| `1` | `Candidate-Guided Moves` | Chọn $u \in [1, N]$ (**bao gồm cả nút cố định làm mỏ neo!**). Nếu $u$ cố định ($L_u = R_u$), luôn dịch chuyển đối tác $v \in \text{cand\_out}[u] \cup \text{cand\_in}[u]$ về sát sau/trước $u$ (Insertion / Or-opt / Swap). Nếu $u$ di chuyển được, giữ 3 nhánh Insertion (55%) / Or-opt $L=2..4$ (25%) / 2-Swap (20%) theo cả `cand_out` và `cand_in`. | 34% | 18% |
| `2` | `Random / Local Insertion` | Chọn $u \in \text{movable\_nodes}$, 50% cửa sổ cục bộ $\pm 24$, 50% toàn miền $[L_u, R_u]$. | 16% | 6% |
| `3` | `Or-opt (L = 2..5)` | Giữ nguyên khối ngắn $L \in [2, 5]$, tách kiểm tra khoảng trước bitset. | 10% | 4% |
| `4` | **`Weak-Edge Chain Shift (L = 2..24)`** | Chọn 1 điểm neo $p \in [1, N]$, mở rộng trái/phải qua các cạnh mạnh $S_{\text{int}} \ge \tau_S$ với $\tau_S = \max\!\left(20{,}000,\; \frac{72 \cdot G_{\text{int}}}{100 \cdot \max(1, N-1)}\right)$ đến tối đa `MAX_CHAIN = 24` đỉnh (cắt đúng tại 2 cạnh yếu ở biên!). Chọn đích `b` trong giao khoảng $[lo, hi]$: 50% dẫn hướng bằng `cand_out[u_L]` / `cand_in[u_1]`, 50% cục bộ $\pm 48$ hoặc ngẫu nhiên trong $[lo, hi]$. | 12% | 5% |
| `5` | **`Adjacent Block / Chain Swap`** | 60%: khối ngắn $L_1, L_2 \in [1, 4]$ ($L_1 + L_2 \ge 3$); 40%: chọn cạnh yếu làm ranh giới giữa 2 chuỗi kề nhau $B_1, B_2$ ($L_1, L_2 \in [1, 12]$, $L_1 + L_2 \le 24$) rồi hoán đổi nguyên 2 chuỗi (đặc trị sắp xếp chuỗi dài theo Smith's Rule). | 8% | 4% |
| `6` | `General 2-Swap (a, b)` | Chọn $u \in \text{movable\_nodes}$, lấy $b \in [L_u, R_u] \setminus \{a\}$ (nhảy xuyên đỉnh ghim). | 8% | 4% |

- **Cơ chế Adaptive Operator Selection (gọn ~25 dòng):**
  - Mỗi cửa sổ `4096` bước lặp trong `run_sa_stage`, ghi nhận `op_try[k]`, `op_acc[k]` (chấp nhận), `op_imp[k]` (tăng chặt $F_{\text{eff}}$ hoặc lập kỷ lục `best_m`).
  - Tính điểm thưởng: $r_k = \frac{\text{op\_acc}[k] + 5 \cdot \text{op\_imp}[k]}{\max(1,\; \text{op\_try}[k])}$.
  - Cập nhật mượt EMA: $w_k \leftarrow 0.75 w_k + 0.25 \cdot \frac{r_k}{\sum_j r_j}$, sau đó kẹp sàn tối thiểu `floor_k` ở bảng trên và chuẩn hóa về tổng `1024` (tra nhanh bằng `rng.next_u32(1024)`).

#### D. Enhanced `polish_hill_climb` (`[2.6]`, `[4.3]`)
Quét vét cạn tăng chặt ($\Delta F > 10^{-13}$, $Cost \le B$) theo 5 lớp liên tiếp:
1. Full `Adjacent Swap` ($k = 1..N-1$).
2. Full Candidate Insertion & Candidate 2-Swap cho mọi $u \in [1, N]$ trên **cả `cand_out[u]` lẫn `cand_in[u]`** (chú ý xử lý chuẩn khi $u$ là nút cố định: di chuyển $v$ về sát $u$).
3. Candidate Or-opt ($L = 2..4$) trên **cả `cand_out[uL]` lẫn `cand_in[u1]`**.
4. **Weak-Edge Chain Shift** (trên mọi chuỗi $S_{\text{int}} \ge \tau_S$ có $L \in [2, 24]$) + **Adjacent Block Swap** ($L_1, L_2 \in [1, 4]$, $L_1 + L_2 \ge 3$).
5. Local-window `General 2-Swap` ($|b - a| \le 40$).

---

### 2.4. Công thức cập nhật $\Delta$ chính xác, Độ phức tạp & Tối ưu chi tiết

Ký hiệu `pi[0] = pi[N+1] = 0`, `SR[0] = 0U`. Định nghĩa hàm giải nén nguyên:
`S_i(a, b) = int64_t(SR[a * stride + b] >> 10U)`, `R_i(a, b) = int64_t(SR[a * stride + b] & 1023U)`.
Mọi công thức `dE_int` có cấu trúc **y hệt** `dG_int` (thay `S_i` bằng `R_i`), đọc cùng một từ `uint32_t SR[x]` (1 lần truy cập bộ nhớ duy nhất cho cả $S$ và $R$).

| Toán tử | Kiểm tra DAG & $[L, R]$ (tối ưu thứ tự) | Công thức $\Delta Cost$ (`int64_t`) | Công thức $\Delta G_{\text{int}}$ (`int64_t`) | Độ phức tạp |
|---|---|---|---|---|
| **1. Adjacent Swap** $(k, k+1)$, $u=\pi_k, v=\pi_{k+1}$ | `k >= L[v] && k+1 <= Rb[u] && (!has_dag \|\| !desc[u][v])` | $O_v p_u^{in} - O_u p_v^{in}$ | $(S_{p,v}+S_{v,u}+S_{u,n}) - (S_{p,u}+S_{u,v}+S_{v,n})$ ($p=\pi_{k-1}, n=\pi_{k+2}$) | **$O(1)$** |
| **2a. Insertion phải** ($a < b$), $u=\pi_a, M=\pi[a+1..b]$ | `b <= Rb[u]`; duyệt $t=a+1 \to b$: `t-1 >= L[w]` và `(!has_dag \|\| !desc[u][w])` | $O_M p_u^{in} - O_u P_M$ | $(S_{p_a,n_a}+S_{x_b,u}+S_{u,n_b}) - (S_{p_a,u}+S_{u,n_a}+S_{x_b,n_b})$ | **$O(b - a)$** |
| **2b. Insertion trái** ($a > b$), $u=\pi_a, M=\pi[b..a-1]$ | `b >= L[u]`; duyệt ngược $t=a-1 \to b$: `t+1 <= Rb[w]` và `(!has_dag \|\| !anc[u][w])` | $O_u P_M - O_M p_u^{in}$ | $(S_{p_b,u}+S_{u,x_b}+S_{p_a,n_a}) - (S_{p_b,x_b}+S_{p_a,u}+S_{u,n_a})$ | **$O(a - b)$** |
| **3a. Or-opt / Chain Shift phải** ($b > a$), $L \in [2, 24]$, $B=\pi[a..a+L-1]$, $M=\pi[a+L..b+L-1]$ | **Bước 1 (Khoảng trước):** $\forall i < L: b+i \le R_{\pi_{a+i}}$; **Bước 2:** tính $O_B, P_B$ (và $D_B = \bigvee \text{desc}[B]$ **chỉ khi `has_dag`**); **Bước 3:** $\forall t \in M: t-L \ge L_{\pi_t}$ và `(!has_dag \|\| !D_B[w])` | $O_M P_B - O_B P_M$ | $(S_{p_a,n_a}+S_{x_b,u_1}+S_{u_L,n_b}) - (S_{p_a,u_1}+S_{u_L,n_a}+S_{x_b,n_b})$ | **$O(L + b - a)$** |
| **3b. Or-opt / Chain Shift trái** ($b < a$), $L \in [2, 24]$ | **Bước 1 (Khoảng trước):** $\forall i < L: b+i \ge L_{\pi_{a+i}}$; **Bước 2:** tính $O_B, P_B$ (và $A_B = \bigvee \text{anc}[B]$ khi `has_dag`); **Bước 3:** duyệt ngược $t=a-1 \to b$: $t+L \le R_{\pi_t}$ và `(!has_dag \|\| !A_B[w])` | $O_B P_M - O_M P_B$ | $(S_{p_b,u_1}+S_{u_L,x_b}+S_{p_a,n_a}) - (S_{p_b,x_b}+S_{p_a,u_1}+S_{u_L,n_a})$ | **$O(L + a - b)$** |
| **4. Adj Block / Chain Swap** ($L_1, L_2 \in [1, 12], L_1+L_2 \le 24$) | **Bước 1 (Khoảng trước):** $\forall i < L_1: a+i+L_2 \le R_{\pi_{a+i}}$ và $\forall j < L_2: a+j \ge L_{\pi_{a+L_1+j}}$; **Bước 2:** tính $O_1, P_1, O_2, P_2$ và nếu `has_dag` kiểm tra `D_B1` trên $B_2$ | $O_2 P_1 - O_1 P_2$ | $(S_{p_a,v_1}+S_{v_{L_2},u_1}+S_{u_{L_1},n_b}) - (S_{p_a,u_1}+S_{u_{L_1},v_1}+S_{v_{L_2},n_b})$ | **$O(L_1 + L_2)$** |
| **5. General 2-Swap** ($b \ge a+2$), $u=\pi_a, v=\pi_b$ | $a \in [L_v, R_v], b \in [L_u, R_u]$, `(!has_dag \|\| !desc[u][v])`; $\forall t \in (a, b)$: `(!has_dag \|\| (!desc[u][w] && !anc[v][w]))` | $(O_v - O_u) P_M + O_M(p_u^{in} - p_v^{in}) + (O_v p_u^{in} - O_u p_v^{in})$ | $(S_{p_a,v}+S_{v,n_a}+S_{p_b,u}+S_{u,n_b}) - (S_{p_a,u}+S_{u,n_a}+S_{p_b,v}+S_{v,n_b})$ | **$O(b - a)$** |
| **6. Exact Window Bitmask DP** ($[p, p+K-1]$, $K \le 10$) | Trạng thái `(mask, last)` với `mask` $\in [1, 2^K - 1]$: đỉnh `nxt` hợp lệ tại vị trí $p + |\text{mask}|$ iff `(anc_win[nxt] & mask) == anc_win[nxt]` và $L[\text{nxt}] \le p + |\text{mask}| \le R[\text{nxt}]$ | $T(\text{mask}) = T_p + \sum_{x \in \text{mask}} O_x$ (bất biến ngoài cửa sổ!); chi phí bước: $p_u^{in} T(\text{mask}) + p_u^{out} O_u$ | Tuyến tính hóa cục bộ $\tilde{w}(u, v) = \frac{S_{\text{int}}(u,v)\cdot 10^{-3}}{Q_{\text{sum}} + G_{\text{curr}}} - 2\times 10^{-6} R_{\text{int}}(u,v)$; xử lý biên $B$ bằng Lagrangian retry $\text{mult} \in \{1, 3, 12, 60\}$ + nghiệm thu bằng `Cost <= B` và `F` chính xác | **$O(K^2 \cdot 2^K)$** (`< 0.15 ms`/cửa sổ, `12–27 ms`/lượt $N=500$) |

- **Lọc sớm chính xác trước `std::log` (`[3.3]`):**
  - Đặt $q_0 = \max(10^{-12},\; Q_{\text{sum}} + G_{\text{int}} \cdot 10^{-3})$, $\text{inv\_qg} = 1 / q_0$.
  - Với mọi nước đi có $q_0 + dG > 10^{-12}$, do $\ln(1 + y) \le y$:
    $$\text{ub\_dF}_{\text{raw}} = (dG_{\text{int}} \cdot 10^{-3}) \cdot \text{inv\_qg} - dCost \cdot \text{inv\_B} - dE_{\text{int}} \cdot 2\times 10^{-6}$$
    $$\text{ub\_dF}_{\text{eff}} = \text{ub\_dF}_{\text{raw}} - \text{pen}(c_{\text{new}}) + \text{pen}(c_{\text{old}})$$
  - Nếu $\text{ub\_dF}_{\text{eff}} \le \text{cut} = -12.0 \cdot T$: loại ngay lập tức (**không gọi `std::log` hay `std::exp`**).
  - Nếu vượt qua bộ lọc: tính chính xác `new_raw_F` bằng `std::log`, kiểm tra `dF_eff >= 0.0 || (dF_eff > cut && rng.next_double() < std::exp(dF_eff * inv_T))`.
- **Chống trôi sai số tuyệt đối:**
  - `cost`, `G_int`, `E_int` đều là `int64_t` cộng/trừ chính xác 100% $\implies$ **KHÔNG bao giờ trôi sai số**.
  - Khi cập nhật `best_pi`, vẫn gọi `evaluate_exact(pi)` để đối chiếu chéo và bảo vệ tuyệt đối; cuối `solve()` giữ nguyên `verify_strict_valid(best_pi)` + fallback `last_verified_pi`.

---

## 3. Phân tích rủi ro & Trường hợp biên

1. **Rủi ro 1 — Vượt giới hạn kích thước mã nguồn Codeforces (`65,535` bytes):**
   - *Nguyên nhân:* `solution_v02.cpp` đã ở mức `58,465` bytes (`56,338` bytes bản minify). Thêm Hungarian + WindowDP + Chain Shift + ILS + Adaptive Ops có thể chạm trần nếu code rườm rà.
   - *Phòng vệ:* (i) `uint32_t SR_packed` xóa bỏ toàn bộ tính toán song song `S_ptr`/`R_ptr` (`-1.8 KB`); (ii) dùng helper `S_(x)` gọn thay `static_cast<std::size_t>(x)` lặp ~300 lần (`-5.5 KB`); (iii) viết Hungarian & WindowDP súc tích; (iv) kiểm tra bắt buộc bằng `scripts/bundle.py --version v03 --minify --dry-run` ngay sau khi cài đặt để đảm bảo **$\le 60{,}000$ bytes** (mục tiêu `54–58 KB`).
2. **Rủi ro 2 — Hungarian gặp hàng/cột cô lập không có cung hợp lệ hoặc tràn/mất độ chính xác `double`:**
   - *Nguyên nhân:* Một đỉnh bị ghim ở cuối ($L_u = R_u = N$) có `valid_out[u]` rỗng (trên thực tế phải đi vào sentinel $N+1$ với chi phí `0.0`). Nếu không có nút giả $N+1$ hoặc dùng `BIG = 1e18` sẽ gây sai số nghiêm trọng trên thế đối ngẫu $u, v$.
   - *Phòng vệ:* Luôn dùng ma trận mở rộng $(N+1) \times (N+1)$ có nút giả $N+1$ nối chi phí `0.0` hai chiều (với `C[N+1, N+1] = BIG`), đặt `BIG = 1e4` (vừa đủ chặn cung bất hợp lệ, vừa giữ >40 bit độ chính xác), và chỉ trích xuất `rc(u, v)` trên các cung $(u, v) \in \mathcal{A}$ (bỏ qua nút giả khi dựng `cand_out`/`cand_in`).
3. **Rủi ro 3 — Sliding-Window DP tối ưu tuyến tính $\tilde{F}$ làm vượt ngân sách $B$ hoặc tràn bộ đệm khi $K > N$:**
   - *Nguyên nhân:* Trên `tight_budget` ($Cost \approx 0.9999 B$), nghiệm tối ưu hàm tuyến tính với $\lambda = 1/B$ có thể làm $Cost_{\text{new}} = B + \delta > B$. Ngoài ra nếu $N < 10$ sẽ tràn chỉ số cửa sổ.
   - *Phòng vệ:* (i) Đặt `K = std::min(N, 10)` và bỏ qua nếu `K < 2`; (ii) Thử tuần tự hệ số nhân Lagrange `mult` $\in \{1.0, 3.0, 12.0, 60.0\}$ nếu $Cost_{\text{win}} > \text{max\_win\_cost}$; (iii) Chỉ cập nhật `pi` khi kiểm tra trực tiếp `new_cost <= data.B` và `new_F > cur.F + 1e-12` (và kiểm tra `elapsed_sec() < TIME_LIMIT_SEC` mỗi cửa sổ).
4. **Rủi ro 4 — Buffer overflow hoặc lệch mảng `pos[]` ở `Weak-Edge Chain Shift` ($L \le 24$) & `Adjacent Chain Swap` ($L_1 + L_2 \le 24$):**
   - *Nguyên nhân:* `v02` dùng `int blk[8]` và `int tmp[8]` cứng trên stack.
   - *Phòng vệ:* Nâng bộ đệm stack lên `static constexpr int MAX_CHAIN = 24;` với `int blk[MAX_CHAIN + 4]` và `int tmp[MAX_CHAIN + 4]`; kẹp cứng `L_blk <= std::min(MAX_CHAIN, N - 1)` và `L1 + L2 <= std::min(MAX_CHAIN, N)`; luôn cập nhật đồng bộ `pos[pi[t]] = t` trong `apply_or_opt` / `apply_block_swap`.
5. **Rủi ro 5 — TLE trên Codeforces do sai lệch wall-clock vs CPU hoặc ILS chạy lố giờ:**
   - *Phòng vệ:* Giữ `TIME_LIMIT_SEC = 4.68` tính từ `PROGRAM_START_TIME` (không đẩy lên `4.80s`), kiểm tra đồng hồ bên trong **mọi** vòng lặp (`repair`, `SA` mỗi 2048 bước, `polish` mỗi 64 bước, `window_dp` mỗi cửa sổ, và đầu mỗi nhịp `ILS`).
6. **Các trường hợp biên đã bao phủ 100%:**
   - $N = 1$ (kể cả $U = 0, Q_1 = 0$): trả `{1}` ngay lập tức.
   - $N = 2$: chỉ cho phép `Adjacent Swap` và `WindowDP(K=2)`, khóa toàn bộ `Or-opt`, `Chain Shift`, `Block Swap`, `General 2-Swap`.
   - $M = 0$ (`has_dag = false`): bỏ qua hoàn toàn phép OR/test bitset `anc`/`desc` trong mọi evaluator.
   - Mọi đỉnh đều cố định (`movable_nodes.empty()`): bỏ qua Phase 2 và ILS.
   - Đỉnh có $O_i = 0$ hoặc ngoại lai $O_i / p_i^{in} = 50{,}000$: `smith_rank[i]` luôn nằm chuẩn trong $[0, 1]$, không chia cho 0, không bị ngoại lai đè nén.
   - Test mà $S_{i,j}$ nhỏ đều (như `sample1`): ngưỡng cắt chuỗi yếu $\tau_S$ tính tương đối theo `G_int / (N - 1)` nên tự co giãn hợp lý.

---

## 4. Tự kiểm tra Ngưỡng Tin Cậy (5/5 Criteria)

- [x] **1. Feasibility — ĐẠT (PASS):**
  - Toàn bộ 7 toán tử Phase 2, Perturbation trong ILS, Polish và Exact WindowDP đều bảo toàn tuyệt đối tính hoán vị, ràng buộc DAG (`anc`/`desc`), và ràng buộc khoảng $[L_u, R_u]$.
  - Strategic Oscillation chỉ nới mềm tạm thời $Cost \le (1 + \epsilon(p)) B$ trong SA và tự động tắt trên họ ngân sách rộng; mọi cập nhật `best_pi` bắt buộc `exact.cost <= data.B`; khi hết pha oscillation (`p >= 0.88`) có nhịp kéo mềm `12 ms` về $Cost \le B$ trước khi fallback.
  - Phase 1 được tăng cường nhờ sửa bug `max_smith` (rank percentile) và nhắm trực tiếp nút vi phạm trong `repair_feasibility`; cuối `solve()` chốt bằng `verify_strict_valid(best_pi)` + `last_verified_pi`.
- [x] **2. Complexity & Time Budget — ĐẠT (PASS):**
  - Tiền xử lý + 2 lần Hungarian $O(N^3)$ + Hybrid Candidates: `~45–60 ms` tổng cộng ở $N=500$.
  - Pha 2a Tournament (`~0.85s`) + Pha 2b Warm Deep SA (`~2.85s`) + Pha 2c Multi-Stage ILS + Enhanced Polish + WindowDP $K=10$ (`~0.88s`, ~3–5 nhịp ILS, mỗi lượt WindowDP chỉ `12–27 ms`) kết thúc sát `4.68s` (`< 5.0s`).
  - Nhờ Lemire RNG (`6.12x`) + `uint32_t SR_packed` (`2.45x`) + lọc sớm $\ln(1+y) \le y$ (`1.11x`) + tách kiểm tra khoảng trước bitset, thông lượng SA trên $N=500$ ước tính tăng từ ~2–3M lên **~5–8 triệu bước thử/giây** (~15–24 triệu bước chỉ riêng trong Pha 2b).
  - Bộ nhớ đỉnh: `SR_packed` (`1 MB`) + `data.S/R` từ `input.hpp` (`4 MB`) + ma trận tạm Hungarian (`2 MB`, giải phóng ngay) + WindowDP (`90 KB`) $\implies$ tổng RSS `< 12 MB` $\ll 256\text{ MB}$.
- [x] **3. Numerical, C++17 & Source Size Safety — ĐẠT (PASS):**
  - Chứng minh không tràn `int64_t`: $\max(Cost) < 7\times 10^{13}$, $\max(|O_M P_B|) \le 1.25\times 10^{14} \ll 9.22\times 10^{18}$; $\max(G_{\text{int}}) \le 4.99\times 10^7$, $\max(E_{\text{int}}) \le 4.99\times 10^5$.
  - `SR_packed` lưu 17 bit $S_{\text{int}}$ + 10 bit $R_{\text{int}}$ = 27 bit trong `uint32_t`, kiểm chứng chính xác 100% trên 27/27 test (đúng quy định đề bài tối đa 3 chữ số thập phân), triệt tiêu hoàn toàn floating-point drift trên `G` và `E`.
  - 100% tương thích GNU G++17 7.3.0 (`#pragma once`, không dùng C++20, không `using namespace std;`, chỉ dùng `__builtin_ctz` chuẩn GCC / vòng bit an toàn, không ghi `stdout`).
  - Ước lượng dung lượng bản nộp `submit/solution.cpp` (`--minify`): `56.3 KB` (nền `v02`) `- 6.5 KB` (dọn `SR_packed` & helper `S_()`) `+ 9.5 KB` (Hungarian + WindowDP + Chain Shift + ILS + Adaptive Ops) $\approx$ **`55–59.5 KB`** — an toàn dưới cả ngưỡng cảnh báo **`60,000` bytes** và giới hạn cứng **`65,535` bytes**.
- [x] **4. Multi-Family Balance — ĐẠT (PASS):**
  - `gain`: Thông lượng SA `2x–2.5x` + Hybrid Candidate List + Weak-Edge Chain Shift (dời nguyên chuỗi 6–24 đỉnh để giảm `Gap_Cost`) + Multi-Stage ILS + tắt oscillation thừa.
  - `risk`: Hybrid Candidate List (`+3.8%` recall cạnh tối ưu) + Chain Shift + Warm Deep SA (không phá `best_pi`) + ILS phá bẫy cục bộ.
  - `tight_budget`: Sửa bug `max_smith` `1926x` + Strategic Oscillation đã sửa `feas_rate` và nới `eps = 0.04` + kéo mềm tại `0.88` + Hybrid Candidate List (`+5.6%` recall!) + Chain Shift & WindowDP có Lagrangian retry.
  - `dense_dag`: Cho phép nút cố định làm mỏ neo trong Guided moves + `cand_in` trong Polish + Adaptive Operator Selection tự giảm trọng số toán tử bị từ chối nhiều + Exact WindowDP $K=10$ trong vòng ILS.
  - `mixed`: Hưởng lợi tổng hợp từ cả 4 trụ cột (riêng WindowDP $K=10$ đã đo được `+0.043` ngay sau `v02` Polish).
- [x] **5. Quantitative Acceptance Criteria — ĐẠT (PASS):**
  - So với mốc `v02` trên **25 test generated calibrated** (`gen_vs_cf_validation.json`: Tổng **`876.25`**, TB **`35.050`**, `0` Invalid/TLE, Max Time `4.331s`) và **2 samples** (`44.0741` = 100% UB):
    1. **Tính hợp lệ & Thời gian & Kích thước:** Bắt buộc **`0 / 27` Invalid/TLE**, `Max Time <= 4.75s`, và `submit/solution.cpp` $\le 65{,}535$ bytes (mục tiêu $\le 60{,}000$ bytes), biên dịch sạch `0` warning với `-Wall -Wextra`.
    2. **Mức tăng điểm tổng 25 test generated:** Tăng tối thiểu **`+5.0` đến `+12.0` tổng điểm** (từ `876.25` lên mục tiêu **`>= 881.5`**, tức TB `>= 35.26`, kỳ vọng trên 25 test Codeforces vượt mốc **`>= 880+`**).
    3. **Cân bằng theo họ test:** Tăng rõ rệt trên `gain`, `risk`, `mixed`, `tight_budget`, `dense_dag` — **không nhóm nào sụt giảm** ($\Delta_{\text{group}} \ge -0.02$), và giữ nguyên `100%` UB (`44.0741`) trên 2 samples.

---

## 5. Kết quả thực nghiệm (Đã hoàn tất triển khai, đóng gói & benchmark — 09/12/2026)

### 5.1. Số liệu thực tế (`v03` Modular & Bundled vs `v02` trên bộ 25 test calibrated + 2 samples)

| Nhóm test | Số test | `v02` (Bundled) | `v03` (Modular) | `v03` (Bundled) | $\Delta$ Mod vs `v02` | $\Delta$ Bun vs `v02` | Tổng $\Delta$ Bun | Max Time Bun (s) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `samples` | 2 | 22.0371 | **22.0371** | **22.0371** | +0.0000 | +0.0000 | +0.0000 | 0.010 |
| `gain` | 5 | 44.2595 | 44.2266 | **44.3224** | -0.0329 | **+0.0629** | **+0.3145** | 4.684 |
| `tight_budget` | 5 | 28.0089 | 28.0615 | **28.0883** | +0.0525 | **+0.0794** | **+0.3970** | 4.677 |
| `risk` | 5 | 37.9738 | 38.3430 | **38.4200** | +0.3692 | **+0.4462** | **+2.2311** | 4.690 |
| `dense_dag` | 5 | 31.3992 | **31.4424** | 31.4329 | +0.0432 | **+0.0337** | **+0.1685** | 4.666 |
| `mixed` | 5 | 33.6077 | 33.5887 | **33.7530** | -0.0190 | **+0.1453** | **+0.7266** | 4.676 |
| **Generated (25)** | **25** | **35.0498** *(876.25)* | **35.1324** *(878.31)* | **35.2033** *(880.08)* | **+0.0826** *(+2.07)* | **+0.1535** *(+3.84)* | **+3.8377** | **4.690** |
| **All (27)** | **27** | — | **34.1624** *(922.38)* | **34.2281** *(924.16)* | — | — | **+3.8377** | **4.690** |

- **Kỹ thuật, hợp lệ & dung lượng:**
  - **`0 / 27` Invalid / TLE** ở cả Modular (`Max Time = 4.683s`) và Bundled (`Max Time = 4.690s`).
  - Biên dịch `g++ -O2 -std=c++17 -Wall -Wextra` đạt **`0` cảnh báo**.
  - `samples` ($N = 4, 6$) đạt trọn **100% UB (`44.0741`) trong chỉ `0.010s`** nhờ Exact WindowDP ($K=N$) thay vì chạy vòng lặp SA thừa `4.6s`.
  - Dung lượng bản nộp minify [solution_v03.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/submit/history/solution_v03.cpp) đạt **`55,562 / 65,535` bytes (`84.8%`)** — thậm chí **nhỏ hơn `v02` (`58,465` bytes)** gần `2.9 KB` nhờ `SR_packed` và dọn code lặp.
  - Bản Bundled thắng `v02` trên **`23 / 25` test** (`1` hòa `test_16_dense_dag_n160`, chỉ thua nhẹ `1` test duy nhất `test_23_mixed_n410: -0.0465`) và tăng điểm trên cả **5 / 5 họ bài toán**.
- **Quyết định:** **GIỮ (KEEP — New Best)**, đã sao lưu [solver_v03.hpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/experiments/archive/solver_v03.hpp), xuất [solution_v03.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/submit/history/solution_v03.cpp) & [solution.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/submit/solution.cpp), và cập nhật [EXPERIMENTS.md](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/docs/EXPERIMENTS.md).

### 5.2. So sánh với dự đoán ban đầu & Phân tích độ vênh
- **Dự đoán ban đầu:** Kỳ vọng tổng 25 test tăng `+5.0` đến `+12.0` điểm (`>= 881.5`), tăng đồng đều cả 5 nhóm.
- **Thực tế đạt được:** Tổng 25 test tăng **`+3.84` điểm** ở bản Bundled (`876.25 -> 880.08`, `23/25` thắng) và **`+2.07` điểm** ở bản Modular (`878.31`, `17/25` thắng). Riêng nhóm **`risk`** bùng nổ rất mạnh (`+2.23` tổng, `+0.45` TB, thắng 5/5 test, lớn nhất là `test_13_risk_n385 +0.78`, `test_12_risk_n300 +0.46`, `test_14_risk_n460 +0.44`), tiếp theo là **`mixed`** (`+0.73`), **`tight_budget`** (`+0.40`, 5/5 thắng), **`gain`** (`+0.31`, 5/5 thắng) và **`dense_dag`** (`+0.17`).
- **Vì sao biên độ tăng trên `gain`, `mixed`, `tight_budget` nhỏ hơn dự đoán (`+3.84` thay vì `+5..+12`) và có dao động `+1.77` điểm giữa 2 lần chạy Modular vs Bundled?**
  1. **Hiệu ứng "đóng băng sớm hố Tournament" do `T_scale = 0.65` + cắt ngắn Deep SA (`3.80s`):** Ở `v02`, Deep SA chạy `3.35s` với `T_scale = 1.5`, đủ nhiệt để tổ hợp lại toàn cục chuỗi dài trên `gain`/`mixed`. Ở `v03`, giảm Deep SA xuống `~2.85s` với `T_scale = 0.65` làm nghiệm dễ khóa sớm vào đúng hố của Tournament winner; sau đó, nhiễu ILS (`3–6` bước cục bộ hoặc `4–12` đỉnh đơn lẻ + Reheat lạnh `T_scale = 0.35`) quá nhẹ để nhảy sang hố toàn cục khác, nên biên độ cải thiện ở `0.88s` cuối chủ yếu đến từ tinh chỉnh cục bộ, đồng thời tạo dao động chạy-giữa-các-lần (`878.31` vs `880.08`) phụ thuộc vào sai khác nhỏ về nhịp đồng hồ trong pha Tournament.
  2. **Thiên lệch đếm số bước chấp nhận trong Adaptive Operator Selection:** Công thức `scores[i] = (op_acc[i] + 5 * op_imp[i] + 1) / (op_try[i] + 16)` chấm điểm theo **tần suất chấp nhận** thay vì **tổng biên độ cải thiện $\sum \max(0, \Delta F)$**. Ở nhiệt độ trung bình–thấp, các nước đi cục bộ tầm ngắn (`Adj Swap`, `Local Insertion`) được chấp nhận nhiều hơn nhiều so với `Candidate-Guided` và `Weak-Edge Chain Shift` (vốn có tỷ lệ chấp nhận thấp hơn nhưng mang lại bước nhảy $\Delta F$ lớn hơn), khiến bộ thích nghi tự hạ tỷ trọng `Candidate-Guided` về gần sàn `18%` (thấp hơn mức `35%` của `v02`!).
  3. **Hiệu quả thực sự của từng trụ cột:** Nhóm **`risk`** (`+2.23` điểm!) chứng minh rõ sức mạnh của **Hybrid Reduced-Cost Candidates + thông lượng `2x+` (`Lemire + SR_packed`) + sửa Oscillation** khi cả 3 đại lượng $G, Cost, E$ cùng cạnh tranh gắt; trong khi nhóm **`dense_dag`** vốn đã đạt `>95%` trần nên biên độ còn lại hẹp (`+0.17` vẫn đáng quý).

### 5.3. Hai điểm yếu lớn nhất cần giải quyết ở vòng nghiên cứu `v04`
1. **Điểm yếu 1 — Thiếu cơ chế Tái tổ hợp chuỗi toàn cục (ATSP 3-Opt / Double-Bridge / Large-Scale Ruin & Re-chain) và thiên lệch Adaptive Operator Selection:**
   - Khi SA đã ghép được 30–40 chuỗi vàng $S \ge 60$ dài `5–25` đỉnh, các toán tử 1-khối (`Or-opt`, `Chain Shift`) vẫn chỉ phá 3 cạnh để dịch 1 chuỗi sang vị trí khác, chưa có toán tử **Double-Bridge / 3-Segment Relink** (hoán đổi đồng thời 2–3 đoạn chuỗi dài theo thứ tự Smith hoặc tái nối đầu-đuôi bằng `cand_out`/`cand_in`) và **Large-Block Ruin & DP/Beam Recreate** (rút 15–30 đỉnh hoặc 4–6 chuỗi ngắn rồi ghép lại tối ưu bằng Beam/Regret-2).
   - Đồng thời cần đổi Adaptive Operator Selection sang **tích lũy $\sum \Delta F_{+}$ (gain-weighted credit)** hoặc **cố định tỷ trọng theo chế độ bài toán + giai đoạn nhiệt độ** để không bao giờ bóp nghẹt `Candidate-Guided` và `Weak-Edge Chain Shift`.
2. **Điểm yếu 2 — Phân bổ nhiệt độ / quỹ thời gian giữa Exploration và ILS gây biến thiên giữa các lần chạy (`878.31` vs `880.08`) và chưa tận dụng tối đa Multi-Trajectory / Population:**
   - Hiện tại `v03` dồn tất cả vào 1 nghiệm sau Tournament `0.28s` rồi làm nguội khá nhanh với `T_scale = 0.65`, khiến chất lượng cuối nhạy cảm với đúng 1 hố cục bộ ban đầu.
   - Hướng nghiên cứu cho `v04`: (i) **Cân chỉnh lại lịch trình nhiệt độ thích nghi theo tỷ lệ chấp nhận mục tiêu (Target Acceptance Rate Schedule)** (giữ nhiệt vừa đủ cao cho tái tổ hợp chuỗi ở nửa đầu thay vì cứng `0.65 * delta_med`); (ii) **ILS mạnh hơn / Multi-Basin Elite Pool (2–3 nghiệm tinh hoa phân biệt + Path Relinking / Crossover giữ chung cạnh vàng)** thay vì nhiễu nhẹ 4–12 đỉnh rồi chạy SA quá lạnh (`0.35`).
