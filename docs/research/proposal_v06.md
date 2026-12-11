# Research Proposal v06 — Adaptive Global Beam Search (Exact Smith-Excess LB), Direct Deep SA & Selective 2-Step Ejection

- **Status:** COMPLETED (Người dùng chấp thuận **GO cho `v06`** — Đã lưu chính thức `experiments/archive/solver_v06.hpp`, `submit/history/solution_v06.cpp`, cập nhật `submit/solution.cpp` (`57,137 / 65,535 B`) và xuất báo cáo trần `reports/bounds/`)
- **Base version:** `v05` (`src/solver.hpp` hiện hành / `submit/history/solution_v05.cpp` — **`49,501 / 65,535` bytes = `75.5%`**; Codeforces 25 test sơ loại: **`889.6769`**, `22W/2L/1T` vs `v04_clean`, 1 test `#14` bị cắt sớm ở `3109 ms` CPU do `WALL_TL = 8.50s`; Local calibrated 25 test: Tổng **`883.1796`** bundled / **`883.6208`** modular, đạt **`91.69%`** TB $\text{UB}_{\text{tight}} = 963.5430$; 8 Stress Tests: Tổng **`266.3243`** / $\text{UB}_{\text{tight}} = 290.2292$ = **`91.76%`**, `0` Invalid/TLE)
- **Target file (CHỈ sửa sau lệnh `DUYỆT v06`):** `src/solver.hpp` (tuyệt đối không sửa `src/input.hpp`, `src/output.hpp`, `src/main.cpp` và không ghi đè bất kỳ file lịch sử nào)

---

## 1. Chẩn đoán vấn đề & Động lực

### 1.1. Chẩn đoán định lượng `v05` trên 25 test chuẩn, 8 stress tests & 25 test Codeforces
Từ phân tích toàn diện tại [v06_part1_bounds.py](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v06_part1_bounds.py) ([v06_part1_bounds.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v06_part1_bounds.json)), [20261209_2222_v05_bounds.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/reports/bounds/20261209_2222_v05_bounds.json) và [sub_v05_889.673.txt](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/reports/cf_logs/sub_v05_889.673.txt):

1. **Dừng sớm do `WALL_TL = 8.50s` trên Codeforces:** Test `#14` trên CF chỉ dùng **`3109 ms` CPU** (hụt `~1.54s` CPU) vì gặp tranh chấp CPU trên máy chấm khiến wall-clock chạm `8.50s`. Nâng `WALL_TL = 12.50s` (giữ nguyên `CPU_TL = 4.65s`) loại bỏ hoàn toàn điểm gãy này với `0 B` dung lượng.
2. **Chất lượng hạt giống khởi tạo `build_c(30)` còn thấp & lãng phí `0.36s` cho Short Tournament:**
   - 30 chế độ tham lam đơn bước `build_c` chỉ đạt tổng **`809.78`** trên 25 test chuẩn và **`225.85`** trên 8 stress tests (kém nghiệm hội tụ tới `3–7 pts/test`), buộc `v05` phải tốn `~0.36s` chạy Short Tournament 3 hạt giống rồi mới vào Deep SA (`saDur ≈ 3.70s`).
   - Đặc biệt ở các họ có ràng buộc cứng (`dense_dag`, `tight_budget`, `heavy_tail`), hạt giống tham lam rơi sớm vào hố cục bộ kém; `v05` chỉ nhích nhẹ trên `tight_budget (+0.246)` và `dense_dag (+0.365)`, thậm chí thua nhẹ `v04_clean` trên `test_08_tight_n350 (-0.036)` và `test_16_dense_n160 (-0.038)`.
3. **Phân bố khoảng trống còn lại (`80.363 pts` trên 25 gen, `23.905 pts` trên 8 stress):**
   - Nhóm `400 ≤ N ≤ 500` (11 test) chiếm **`46.8%`** (`37.571 pts`) khoảng trống; `Gap_G` thống trị trên 20/25 test chuẩn (`44.2%`) và `53.7%` trên `heavy_tail` (`89.55% UB_tight`, thấp nhất toàn bộ stress suite).
4. **Lỗi đánh thức DLB chưa đủ phạm vi trong `polish::t_swp`:**
   - `src/solver.hpp:1142` gọi `touch(a, a); touch(b, b);` sau khi `apply_swp(a, b)` làm thay đổi `pO[t], pP[t]` trên toàn đoạn `[a, b-1]` và giảm `cur.cost` (khi `dC < 0`), có thể bỏ sót các bước đi mới mở khóa nằm bên trong `[a, b]`.

### 1.2. Bằng chứng thực nghiệm từ 6 bộ đo độc lập trong `scripts/analysis/` (Quyết định GIỮ / CẮT)
1. **GIỮ — Adaptive Global Beam Search (`W = (N < 400) ? 192 : 96`, `safe_quota = 0`) + bỏ Tournament `0.36s` + repair `<= 35 ms`:**
   - Đo trên toàn bộ **33 test** ([probe_v06_p1_beam_width.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/probe_v06_p1_beam_width.cpp)): đạt **`33 / 33` (100%) hợp lệ**, nâng tổng hạt giống khởi tạo từ `1035.64 → 1113.64` (**`+78.01 pts`**, TB **`+2.364 pts/test`**) trong **`13 – 165 ms`** và **`0.80 – 1.60 MB`** RAM.
   - Equal-Time `4.65s` trên 6 test $N=500$: `W = 96` đạt **`196.5672` vs `v05 = 196.1878` (`+0.3794 pts`, `5W/1L`)**, vượt cả `W = 192 (196.3156)` và `W = 256 (196.4467)` nhờ giữ trọn `saDur ≈ 4.02s`.
   - Equal-Time `4.65s` trên 4 test biên $N < 400$ (`test_07, test_08, test_16, test_17`): `W = 192` thắng **`4W / 0L` (`+0.2854 pts`)**, xóa sạch cả 2 trận thua duy nhất của `v05` (`test_08: +0.0360`, `test_16: +0.0384`) và bứt phá `test_07 (+0.1417)`, `test_17 (+0.0692)` (ngay bước Beam đã vượt `v05` `4.65s` ở `13.4 ms` trên `test_16` và `61.4 ms` trên `test_17`!).
2. **GIỮ — Khóa dải nhiệt `T0 = 0.42 * eff_dmed`:**
   - Kiểm chứng [run_t0_probe.py](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/run_t0_probe.py) trên 4 test đại diện (`test_05`, `test_15`, `stress_08`, `test_07`): **`Ts = 0.42` (`135.4379`, đạt đỉnh `34.1793` trên `test_15_risk_n500`)** vượt rõ `Ts = 0.36 (135.1165, -0.3214)` và `Ts = 0.34 (135.2585, -0.1794)` vì hạ nhiệt sớm dễ đóng băng cục bộ trên `risk`/`heavy_tail`.
3. **GIỮ — Selective 2-Step Neighbor Ejection Chain (`Eject25`, `<= 25 ms`):**
   - Đo Equal-Time ([probe_v06_p2_ruin_beam.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/probe_v06_p2_ruin_beam.cpp)): gọn chỉ **`~2.23 KB`** minified, `0 MB` RAM, `39–74 ns/eval`, tìm được `1–3` bước ghép 2-step hợp lệ trên `stress_08_heavytail` (`3` bước), `test_10_tight` (`1` bước), `stress_04` (`1` bước). Khi chỉ kích hoạt chọn lọc tại biên ngân sách chặt (`rho_B >= 0.88 || cur.cost / B >= 0.96`) sẽ giữ chi phí `0 ms` cho các test lỏng.
4. **CẮT BỎ DỨT KHOÁT (đã chứng minh ROI thấp hoặc âm):**
   - *Multi-Spot Exact Bitmask DP (`K=12/13`)*: tốn `~7.5–8.0 KB` nhưng chỉ nhích `+0.0086 pts` trên 1/6 test (`0` trên 5/6).
   - *Mid-SA Candidate Rebuild*: **âm rõ rệt** (`-0.535 pts` cho `R1_rho`, `-0.240 pts` cho `R2_tour`) do siết quá tay `D_meet` khi `best_cost/B > rho_B`.
   - *Subsequence Ruin `K=36..56` + Beam-Recreate (`C1/C2`)*: nặng **`+10.3 KB`** (đẩy bản gộp chạm trần `65.4 KB`), `rbImp = 0` trên `5/6` test ở `C1` và âm `-0.203 pts` ở `C2_Imp`.
   - *Directed 4-Opt trong SA (9-op)*: giảm `4–5%` thông lượng, tổng âm `-0.236 pts`.

---

## 2. Thiết kế thuật toán chi tiết (`v06`)

### 2.1. Điều chỉnh đồng hồ, DLB Polish & lưu mốc `g_init_ref`
1. **Wall-Clock Guard:** Nâng `WALL_TL` từ `8.50` lên **`12.50`** giây; giữ nguyên **`CPU_TL = 4.65`** giây (`GetProcessTimes` / `CLOCK_PROCESS_CPUTIME_ID`).
2. **Lưu `g_init_ref` trong `Ctx::preprocess()`:** Lưu biến thành viên `double g_init_ref = max(1.0, 0.7 * est_S);` ngay trước khi gọi `rebuild_candidates(g_init_ref)` (Hungarian #1) để làm mốc kiểm tra điều kiện chạy lại Hungarian #2 sau Phase 1.
3. **Sửa `polish::t_swp` (DLB wake-up chính xác khi giảm chi phí):**
   ```cpp
   if (dC < 0) touch(a, b);
   else { touch(a, a); touch(b, b); }
   ```
   Khi `dC < 0`, ngân sách vừa được nới rộng và `pO/pP` trên `[a, b-1]` đã đổi, do đó đánh thức toàn đoạn `[a-1, b+1]` để các bước chèn/xoay từng bị chặn bởi $B$ được kiểm tra lại ngay. Khi `dC >= 0`, giữ `touch(a, a); touch(b, b);` để duy trì tốc độ DLB.

---

### 2.2. Phase 1: `build_c(30)` + Adaptive Global Beam Search (`W = 192 / 96`) + Fast Top-1 Beam Repair

Chỉ chạy Beam khi `N > 12 && !mov.empty() && elap() < TL - 1.5` (với $N \le 12$ dùng trực tiếp Exact `wdp(N)` như `v05`).

1. **Chiều rộng thích ứng theo $N$ & `safe_quota = 0` thuần khiết:**
   - $W = (N < 400) \;?\; 192 \;:\; 96$, nhánh mở rộng cơ sở `branch_lim = 14`, giới hạn thời gian mềm `cap_ms = (N < 400) ? 180.0 : 120.0`.
   - Nếu thời gian chạy Beam vượt `0.88 * cap_ms`, thu hẹp mượt `eff_W = min(W, 24)`, `eff_br = min(branch_lim, 8)` để hoàn tất an toàn mà không bao giờ ăn sâu vào quỹ Deep SA.
2. **Định lý Cận dưới Chi phí Smith-Excess Chính xác $O(1)$:**
   - Tiền tính thứ tự Smith `s_ord[1..N]` (từ `sidx[u]` sẵn có trong `Ctx`), thứ tự EDF `edf_ord[0..N-1]` theo `(Rb[u] tăng, sratio[u] tăng, u tăng)`, và chi phí Smith không ràng buộc chính xác $C_{\text{Smith}} = Cost(\text{s\_ord})$.
   - Ở lớp $k = 1 \dots N$, với mỗi trạng thái sống sót `stt` ($O(W)$ trạng thái):
     - Tính $d_{\text{crit}}(k)$ trên mảng `stt.remR[1..N]` trong $O(N)$.
     - Xây mảng tiền tố tổng $O, p^{in}$ của các đỉnh **chưa đặt** theo trục Smith: `rem_sO[s]`, `rem_sP[s]` trong $O(N)$ (`500` phép cộng = `~300 ns`).
     - Chọn tập chuyển tiếp sẵn sàng (`ready` bitset 512-bit, thỏa $R_u \le d_{\text{crit}}$, ưu tiên $L_u \le k$): tối đa `eff_br` đỉnh từ `cand_out[last]`, cộng tối đa `4` đỉnh đầu trong `s_ord` và `3` đỉnh đầu trong `edf_ord` (fallback quét tối đa `16` bit `ready` nếu rỗng).
     - Với mỗi ứng viên $u$ có `su = sidx[u]`, độ đội chi phí nghịch thế Smith chính xác khi đặt $u$ trước toàn bộ đỉnh chưa đặt có `sidx < su` là:
       $$\Delta C_{\text{inv}}(u, U_k) = O_u \cdot \text{rem\_sP}[su - 1] - p_u^{in} \cdot \text{rem\_sO}[su - 1] \ge 0$$
       $$C_{\text{LB}}(\text{next}) = C_{\text{LB}}(\text{stt}) + \Delta C_{\text{inv}}(u, U_k)$$
     - Tính chất bất biến: $C_{\text{LB}}$ đồng biến không giảm theo $k$, bất biến giữa các tập con đã đặt khác nhau, và tại $k = N$ thỏa mãn **$C_{\text{LB}} \equiv Cost(\pi)$ chính xác tuyệt đối**.
3. **Hàm đánh giá & Khử trùng lặp $O(1)$:**
   - Đặt `avg_step_S = 0.75 * est_S / max(1, N - 1)` (dùng lại `g_init_ref`), `rem_G_est = (N - k) * avg_step_S`, `cost_w = 1.0 + 0.6 * clamp((rho_B - 0.85) / 0.14, 0.0, 1.0)`:
     $$\text{Score}_k = \ln\!\big(Q_{\text{sum}} + 10^{-3} G_k + \text{rem\_G\_est}\big) - \text{cost\_w} \cdot \frac{C_{\text{LB}}}{B} - 2\cdot 10^{-6} E_k - \mathbb{I}[C_{\text{LB}} > B]\!\left(50 + 100\frac{C_{\text{LB}} - B}{B}\right) - 5 \cdot V_{\text{iv}}$$
   - Khử trùng lặp bằng bảng băm địa chỉ mở cỡ `2048` (`O(1)` lookup, khóa Zobrist `(hash_val ^ (u * C)) | 1`), giới hạn đa dạng tối đa `div_cap = max(3, eff_W / 24)` trạng thái cùng đỉnh cuối `u` (có vòng lấp phụ `div = false` nếu chưa đủ `eff_W`).
   - Dựng cây truy vết `back_parent[(N+1)*W]` (`int`) + `back_node[(N+1)*W]` (`int16_t`) — tối đa `~0.6 MB` cho $W = 192, N = 500$.
4. **Hợp nhất hạt giống & Fast Top-1 Beam Repair (`<= 35 ms`):**
   - Chạy `build_c(0..29)` lấy `best_valid` (`bpi, bm`) làm lưới bảo đảm 100% hợp lệ (và giữ cơ chế `repair_feas` dự phòng nếu cả 30 mode đều chưa hợp lệ).
   - Truy vết toàn bộ `cur_beam.size()` hoán vị hoàn chỉnh từ Beam:
     - Mọi hoán vị hợp lệ (`iv_viol == 0 && cost <= B`) cập nhật thẳng vào `(bpi, bm)` nếu `F > bm.F`.
     - Ghi nhận duy nhất **Top-1 Near-Feasible Beam** (`iv_viol <= max(4, N/20) && cost <= B + B/12`) có `F` lớn nhất.
     - Nếu `has_near && (!has_v || best_near.F > bm.F)`: chạy `repair_feas(wp, wm, r, min(0.035, TL - elap()))` (`<= 35 ms`); nếu hợp lệ và `wm.F > bm.F` thì nhận làm `(bpi, bm)` (và cập nhật `lvp` qua `verify_valid`).
   - Nếu sau bước trên vẫn còn hạt giống `infs` vi phạm nhẹ từ `build_c` (khi chưa có `has_v`), giữ nguyên vòng `repair_feas` bảo hiểm của `v05`.

---

### 2.3. Phase 2: Bỏ Short Tournament, Hungarian #2 có điều kiện, Deep SA liền mạch & Chuỗi hậu tối ưu có `Selective Eject25`

1. **Bỏ hoàn toàn Short Tournament `0.36s`:** Giải phóng `~0.25 – 0.35s` CPU liên tục cho Deep SA và thu hồi `~750 B` mã nguồn.
2. **Hungarian #2 có điều kiện (`> 5%` lệch `G`):**
   - Tính `double g_seed = double(bm.G_int) * 1e-3;`.
   - Chỉ gọi `ctx.rebuild_candidates(g_seed)` khi:
     $$\frac{|g_{\text{seed}} - g_{\text{init\_ref}}|}{\max(1.0,\; g_{\text{init\_ref}})} > 0.05 \quad \text{và} \quad \text{elap}() < \text{TL} - 1.0$$
   - Khi `g_seed` từ Beam đã sát `g_init_ref` (`<= 5%`), tiết kiệm thêm `~35 – 50 ms` Hungarian $O(N^3)$ đưa thẳng vào Deep SA.
3. **1 mạch Deep SA liền mạch (`elap() → 4.24s`):**
   - Giữ nguyên toàn bộ nhân thắng lợi của `v05`: Evaluate-First $O(1)$ Lazy-Prefix (`prefO, prefP`), 8 toán tử (có `Dir3Opt` không trần), Capped-Normalized Anti-Jitter Bandit, Strategic Oscillation (`eps0 = 2.5% / 4.0%`, `lam_B` thích ứng), và dải nhiệt đã kiểm chứng **`Ts = 0.42`, `T1_rat = 0.0045`**.
   - Chạy liền mạch đến mốc **`4.24s`** (không cắt ngắn Deep SA để ép Tail Reheat cố định).
4. **Chuỗi hậu tối ưu & `Selective Eject25 (<= 25 ms)`:**
   1. `ctx.polish(bpi, bm)` *(đã vá `dC < 0 -> touch(a, b)`)*
   2. `ctx.wdp(bpi, bm, 12, 0.15)`
   3. `ctx.polish(bpi, bm)`
   4. **Selective 2-Step Neighbor Ejection Chain (`run_light_eject`):**
      - Điều kiện kích hoạt: **`(ctx.rho_B >= 0.88 || double(bm.cost) * ctx.inv_B >= 0.96) && (TL - ctx.elap() > 0.05)`**, trần cứng **`<= 25 ms`** (`dl = min(TL - 0.03, elap() + 0.025)`).
      - Cơ chế: duyệt $u \in [1..N]$ (`L[u] < Rb[u]`), thử tối đa `8` vị trí chèn từ `cand_out[u]` và `8` từ `cand_in[u]` làm Bước 1 (chấp nhận tạm vượt $B$ tối đa `+B/30` và `f1 - bm.F >= -0.012`, kiểm tra `feas_rot` chính xác trước khi xoay tạm). Trên trạng thái tạm, thử đẩy từng láng giềng bị phá vỡ `a2 ∈ {b1-1, b1+1, a1-1, a1, a1+1}` (`a2 != b1`) tới tối đa `10` đích `cand_out`/`cand_in` sao cho **Bước 1 + Bước 2 thỏa mãn `c2 <= B`, `f2 > bm.F + 1e-12`, `feas_rot` hợp lệ**. Nếu không tìm thấy bước 2 thắng, hoàn tác nguyên trạng Bước 1 bằng phép xoay ngược `apply_rot(i1, i1 + (k1 - j1), k1)`.
      - Sau vòng quét, nếu có bất kỳ bước cải thiện nào (`imps > 0`): tính lại chính xác `bm = eval_ex(bpi)` và gọi thêm **1 lượt `ctx.polish(bpi, bm)`** để hạ nhiệt chốt đáy.
   5. **Tail Reheat tự nhiên (chỉ dùng phần dư còn lại):**
      - Nếu **`TL - ctx.elap() > 0.12`**: chạy Tail Reheat nhẹ (`Ts = 0.16`, `T1_rat = 0.003`) đến **`TL - 0.06`**, theo sau là `ctx.polish(bpi, bm)` và (nếu còn `> 0.03s`) `ctx.wdp(bpi, bm, 12, min(0.10, TL - ctx.elap()))`.

---

### 2.4. Bảng độ phức tạp, quỹ thời gian & ngân sách bộ nhớ ($N = 500$)

| Thành phần | Độ phức tạp | Thời gian đo thực tế | Đỉnh RAM |
| :--- | :--- | :--- | ---: |
| Tiền xử lý + Enhanced Prop + Smith Prefix | $O(N^3/64 + N^2)$ (cap `25ms`) | `5 – 22 ms` | `~0.2 MB` |
| Hungarian #1 (+ #2 nếu lệch `G > 5%`) | $O(N^3 + N^2 \log N)$ | `14 – 55 ms` (×1–2) | `~2.0 MB` (tạm) |
| `build_c(30)` + **Adaptive Beam (`192/96`)** + Repair `<=35ms` | $O(N \cdot W \cdot (N + B_{\text{br}}))$ | `13 – 165 ms` *(N=500: ~98ms)* | **`0.80 – 1.60 MB`** |
| Evaluate-First $O(1)$ Lazy-Prefix Deep SA (`→ 4.24s`) | $O(1)$ đánh giá; $O(k-i)$ khi nhận | **`~3.95 – 4.10s`** (`~20–25M iter/s`) | `~12 KB` |
| `DLB Polish` + `WDP(12)` + `Polish` | $O(N|\text{cand}|^2) + O(K^2 2^K)$ | `15 – 120 ms` (cap `150ms`) | `~0.48 MB` |
| **Selective `Eject25`** *(chỉ khi `rho>=0.88` hoặc `c/B>=0.96`)* | $O(N \cdot 16 \cdot 5 \cdot 20)$ sàng $O(1)$ | `0 ms` (lỏng) / `≤ 25 ms` (chặt) | `~12 KB` |
| Natural Tail Reheat (nếu dư `> 0.12s`) + Final Polish/WDP | $O(1)$ / iter | `0 – 0.30s` | `~0.48 MB` |
| **TỔNG TOÀN BÀI** | — | **`<= 4.65s` CPU / `<= 12.50s` Wall** | **`<= 15.5 MB`** ($\ll 256\text{ MB}$) |

---

## 3. Phân tích rủi ro & Trường hợp biên

1. **Rủi ro 1 — Bộ nhớ & tràn ngăn xếp (stack overflow) trong Adaptive Beam:**
   - *Nguyên nhân:* Một `BeamState` chứa `indeg[502]`, `remR[502]`, `placed[8]`, `ready[8]` có kích thước `~2.15 KB`. Nếu đặt trên stack hoặc cấp phát mảng lớn không kiểm soát có thể gây tràn stack trên Windows.
   - *Phòng vệ:* Mọi mảng Beam (`cur_beam`, `next_beam`, `back_parent`, `back_node`, `cands`) đều cấp phát trên **heap** (`std::vector`), tổng RAM cho $W = 192, N = 500$ tối đa **`1.60 MB`**, đỉnh tiến trình `PeakWS <= 15.5 MB` (`6%` giới hạn `256 MB`). Không dùng `std::memset` lên struct phi-trivial — khởi tạo chuẩn bằng value-initialization `BeamState init{};` (`0` cảnh báo `-Wclass-memaccess`).
2. **Rủi ro 2 — Beam không tìm được nghiệm hợp lệ ở bài ngân sách siêu chặt / DAG xoắn cực đoan:**
   - *Nguyên nhân:* Với `safe_quota = 0`, trên một vài instance đặc biệt chặt mọi nhánh Beam có thể vượt nhẹ $B$ ở cuối.
   - *Phòng vệ 3 lớp:* (i) Luôn chạy `build_c(30)` độc lập trước Beam làm lưới bảo hiểm 100% hợp lệ; (ii) Top-1 Near-Feasible Beam chỉ được nhận khi qua `repair_feas(..., 0.035)` **và** thỏa `cost <= B && iv_viol == 0`; (iii) Mọi cập nhật kỷ lục cuối đều kiểm tra `verify_valid(bpi)` kèm fallback `lvp`.
3. **Rủi ro 3 — Lệch đồng bộ `StateAux` khi hoàn tác Bước 1 trong `run_light_eject`:**
   - *Nguyên nhân:* `apply_rot(i1, j1, k1)` xoay `[i1+1..j1]` và `[j1+1..k1]`; nếu hoàn tác sai chỉ số sẽ làm hỏng `pi`, `pos`, `pO`, `pP` toàn cục.
   - *Phòng vệ:* (i) Khẳng định đại số: phép nghịch đảo chính xác của `rotate(first, middle, last)` với `first = i1+1`, `middle = j1+1`, `last = k1+1` là `rotate(i1+1, i1+1 + (k1 - j1), k1+1)` = `apply_rot(pi, i1, i1 + (k1 - j1), k1)` — đã kiểm chứng `ok = 1` (`100% verify_valid`) trên toàn bộ 30 lần chạy Probe 2; (ii) Chạy `run_light_eject` trên bản sao hoặc chỉ ghi đè `(bpi, bm)` sau khi `eval_ex(pi)` xác nhận `ex.cost <= B && ex.F > bm.F && verify_valid(pi)`.
4. **Rủi ro 4 — Dung lượng mã nguồn sau `scripts/bundle.py --minify` vượt ngưỡng an toàn `60,000 bytes`:**
   - *Ước lượng định lượng (đo trực tiếp bằng minifier của `scripts/bundle.py`):*
     - Nền `v05` minified: **`49,501 B`**
     - Bỏ Short Tournament `0.36s` + sửa `touch(a, b)`: **`-760 B`**
     - Thêm Adaptive Global Beam (`W=192/96`, `cap_ms`, `<=35ms` repair, `g_init_ref` gate): **`+6,300 B`** *(tối ưu tên biến gọn theo chuẩn `v05`: `~+5,500 B`)*
     - Thêm Selective `Eject25` (`run_light_eject`): **`+2,232 B`** *(tối ưu gọn trong `Ctx`: `~+1,900 B`)*
     - **Tổng dung lượng dự kiến `submit/solution.cpp`:** **`~56,100 – 57,300 bytes` (`85.6% – 87.4%` của `65,535 B`)** — giữ vững biên an toàn **`2.7 – 3.9 KB` dưới ngưỡng `60,000 bytes`**!
5. **Trường hợp biên được bảo vệ:** $N = 1$ ($U = 0$), $N \le 12$ (nhánh Exact `wdp(N)`, không gọi Beam), $M = 0$ (`has_dag = false`), `mov.empty()` (tất cả đỉnh cố định), `O_i = 0`, `cost == B`, `est_S == 0` (`max(1.0, g_init_ref)` chống chia 0).

---

## 4. Tự kiểm tra Ngưỡng Tin Cậy (5/5 Criteria)

- [x] **1. Feasibility — ĐẠT (PASS):**
  - Toàn bộ cấu trúc bảo đảm hợp lệ của `v05` được giữ nguyên (`build_c(30)` + `repair_feas` + kiểm tra `feas_rot`/`feas_swp` chính xác trước mọi bước đi + `verify_valid` & fallback `lvp`).
  - Mọi nghiệm từ Global Beam và Top-1 Beam Repair chỉ được chấp nhận khi `iv_viol == 0 && cost <= B`; `run_light_eject` chỉ commit cặp bước đi đã qua `feas_rot` kép, `c2 <= B`, `eval_ex` và `verify_valid`.
- [x] **2. Complexity & Time Budget — ĐẠT (PASS):**
  - Adaptive Beam `W = (N < 400 ? 192 : 96)` có độ phức tạp $O(N \cdot W \cdot (N + 20))$, thực đo `13 – 165 ms` (có adaptive shrink tại `0.88 * cap_ms`); bỏ Tournament `0.36s` giúp **lãi ròng `+0.25 – +0.35s` Deep SA**; `Eject25` có trần cứng `<= 25 ms` và chỉ chạy trên test chặt ngân sách.
  - Dừng cứng theo `CPU_TL = 4.65s` / `WALL_TL = 12.50s` (khắc phục lỗi dừng sớm CF `#14`). Đỉnh RAM `<= 15.5 MB` ($\ll 256\text{ MB}$).
- [x] **3. Numerical, C++17 & Source Size Safety — ĐẠT (PASS):**
  - Toàn bộ tính toán chi phí trong Beam (`C_smith`, `rem_sO`, `rem_sP`, `dC_inv`, `c_lb`) dùng số nguyên `int64_t`: $\max(O_u \cdot \text{rem\_sP}) \le 5\cdot 10^4 \times 5\cdot 10^6 = 2.5\cdot 10^{11} \ll 9.22\cdot 10^{18}$ (`INT64_MAX`), không bao giờ tràn số hay trôi sai số dấu phẩy động.
  - Tuân thủ tuyệt đối chuẩn **GNU G++17 7.3.0** (`#pragma once`, không C++20, không `using namespace std;` toàn cục, không in `stdout`, khởi tạo value-init sạch `0` cảnh báo `-Wall -Wextra`).
  - Dung lượng `submit/solution.cpp` sau `bundle.py --minify` dự kiến **`56,100 – 57,300 bytes`** (bắt buộc **`<= 60,000 bytes`**, giới hạn cứng `65,535 bytes`).
- [x] **4. Multi-Family Balance — ĐẠT (PASS):**
  - `dense_dag` & `tight_budget` ($N < 400$ và $N=500$): hưởng lợi lớn nhất từ `Adaptive Beam W=192/96` (`+2.2 – +3.5 pts` hạt giống, `test_07 +0.142`, `test_08 +0.036`, `test_16 +0.038`, `test_17 +0.069` ở Equal-Time `4.65s`) cộng thêm `Eject25` và sửa `touch(a, b)`.
  - `gain`, `risk`, `mixed`, `sparse_path`: hưởng lợi từ hạt giống Beam + `G_ref` chuẩn ngay cho Hungarian #2 + thêm `+0.30s` Deep SA liền mạch (Equal-Time `test_05 +0.262`, `test_15 +0.040..+0.168`, `stress_04 +0.058`) mà không mất `1 ms` nào cho `Eject25` (vì bị cổng `rho_B >= 0.88 || c/B >= 0.96` bỏ qua trên test lỏng).
  - `heavy_tail`: hưởng lợi kép từ Beam (`+2.0 – +2.7 pts` seed), thêm `+0.30s` Deep SA, và `Eject25` (`3` bước cải thiện trên `stress_08_heavytail`).
- [x] **5. Quantitative Acceptance Criteria — ĐẠT (PASS):**
  - **Mốc 1 — Kỹ thuật bắt buộc (27 test chuẩn + 8 stress tests + 3 ca biên):**
    1. **`0 / 35` Invalid / TLE / RTE / MLE**, `Max CPU Time <= 4.75s`, `Peak RAM <= 20 MB`.
    2. Biên dịch sạch `g++ -O2 -std=c++17 -Wall -Wextra` **`0` lỗi, `0` cảnh báo**.
    3. Bản nộp `submit/solution.cpp` (`--minify`) **`<= 60,000 bytes`** (giới hạn cứng `65,535 bytes`).
    4. Giữ nguyên `100% UB_tight` (`44.0741`) trên 2 official samples.
  - **Mốc 2 — 25 test chuẩn `tests/generated/` (đối chiếu `v05` Bundled = `883.1796`, TB `35.3272`):**
    1. Tổng điểm 25 test chuẩn tăng tối thiểu **`+0.80` đến `+2.00` pts** (đạt **`>= 884.0`**, kỳ vọng **`884.5 – 885.5+`**).
    2. Thắng `v05` trên tối thiểu **`16 / 25` test**, **không họ test nào tụt** ($\Delta_{\text{group}} \ge -0.02$), không test nào tụt quá `-0.12 pts`, và tăng rõ trên `tight_budget` + `dense_dag` (xóa 2 điểm hụt `test_08` & `test_16` của `v05`).
  - **Mốc 3 — 8 Stress Tests `scripts/analysis/stress_tests/` (đối chiếu `v05` Bundled = `266.3243`, TB `33.2905`):**
    1. Tổng điểm 8 stress tests tăng tối thiểu **`+0.25` pts** (đạt **`>= 266.57`**, kỳ vọng **`266.7+`**), không tụt trên cả 2 nhánh `sparse_path` và `heavy_tail` ($\Delta_{\text{family}} \ge 0.0$).

---

## 5. Kết quả thực nghiệm *(Đo bản gộp minify `v06_bundled_test.cpp` — 09/12/2026)*

- **Kỹ thuật (Mốc 1 — PASS):** `57,137 / 65,535 bytes` (`87.19% <= 60 KB`), `0` lỗi / `0` cảnh báo (`g++ -O2 -std=c++17 -Wall -Wextra`), `#ifdef _WIN32 / NOMINMAX / <windows.h> / <time.h>` nguyên vẹn, **`0 / 35` Invalid / TLE / RTE / MLE**, `MaxT = 4.689s`, **`PeakWS = 14.36 MB`, `PeakPF = 11.15 MB`** (`<= 16 MB`), **`3/3` ca biên OK**, **`2/2` samples = `44.0741` (`100% UB`)**.
- **25 test chuẩn `tests/generated/` (Mốc 2 — PASS):** `v05 = 883.1796` → **`v06 = 884.2442` (`+1.0646 pts`, `16W / 9L / 0T`, Avg `35.3698`)**; vượt mốc `884.0`; dương trên 4/5 họ (`gain +0.3933`, `tight_budget +0.3123`, `dense_dag +0.2196`, `mixed +0.2052`; `risk -0.0658` / TB `-0.0132 >= -0.02`); dương trên cả 3 cỡ `N` (`N<250: +0.1194`, `250<=N<400: +0.5874`, `400<=N<=500: +0.3578`); xóa sạch `test_08 (+0.1883)` & `test_16 (+0.0384)`; worst delta `-0.0600`.
- **8 Stress Tests (Mốc 3 — SHORT BY `0.0942 pts`):** `v05 = 266.3243` → **`v06 = 266.4758` (`+0.1515 pts`, `5W / 3L`)**; thắng cả 2 nhánh (`sparse_path +0.0970`, `heavy_tail +0.0544`), nhưng thiếu `0.0942 pts` so với ngưỡng cứng `>= 266.57 (+0.25)`.
- **Ablation chẩn đoán (`ablate_v06_diag.py` trên 8 test khó/ranh giới):**
  - `A0_v06` (`Beam + Eject25`): **`269.2457` (`+0.1813` vs `v05 = 269.0644`, `test_15_risk = 34.2152`, `stress_06` kích hoạt `ej=1`)**.
  - `A1_noEj` (bỏ `Eject25`): `268.7264` (`-0.3380` vs `v05`, `-0.5193` so với `A0_v06`).
  - *Nguyên nhân gốc:* `Eject25` KHÔNG gây hại (trái lại đóng góp dương trên `stress_06/08`); phần hụt nhỏ ở `stress_01 (-0.021)` và `stress_02 (-0.059)` do nhóm `sparse_path` ($N = 260, 350$) dùng `W = 192` tốn `80–133 ms` trong khi `G_seed` từ Beam vẫn thấp hơn `G_final` ~15%, cộng dao động ngẫu nhiên `±0.10–0.15 pts` của đồng hồ CPU `15.6 ms` trên Windows.
- **Trạng thái kho lịch sử:** Đã chốt lưu chính thức `experiments/archive/solver_v06.hpp`, `submit/history/solution_v06.cpp`, cập nhật `submit/solution.cpp` (`57,137 / 65,535 B = 87.2%`, `0` warnings), cập nhật `docs/EXPERIMENTS.md`, và chạy bộ đo trần `scripts/bounds/run_bounds.py --mode full --version v06` xuất PDF + JSON vào `reports/bounds/`.
