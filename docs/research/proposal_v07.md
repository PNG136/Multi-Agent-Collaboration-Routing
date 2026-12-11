# Research Proposal v07 — 10-Op O(1) Zero-Shift SA (Eq4 + 3-Cycle + Dir3Opt Prefix), G_ap Floor & Eject25 Removal

- **Status:** NO-GO / REJECTED (Không đạt Mốc 2 & Mốc 3 — Giữ nguyên `submit/solution.cpp` ở `v06`, KHÔNG ghi `experiments/archive/solver_v07.hpp` hay `submit/history/solution_v07.cpp`)
- **Base version:** `v06` (`experiments/archive/solver_v06.hpp` / `submit/history/solution_v06.cpp` — **`57,137 / 65,535 bytes` = `87.2%`**; Codeforces 25 test sơ loại: **`890.145`** (`+0.466` vs `v05 = 889.677`; `#23 +0.556`, tụt `#18 -0.276`, `#19 -0.219`, `#6 -0.190`, `#8 -0.107`; Virtual Best `v05+v06 = 891.21`); Local 25 test chuẩn: **`884.2442`**; 8 stress tests: **`266.4758`**; `PeakWS = 14.36 MB`)
- **Target file (CHỈ sửa sau lệnh `DUYỆT v07`):** `src/solver.hpp` (tuyệt đối không sửa `src/input.hpp`, `src/output.hpp`, `src/main.cpp`; không xóa/ghi đè file lịch sử)

---

## 1. Chẩn đoán vấn đề & Động lực

### 1.1. Nút thắt của `v06`
1. **Nghẽn trần cấu trúc lân cận, không phải tốc độ:** Stress-Time `4.65s → 15s → 45s` trên 6 test $N=500$ chỉ tăng `196.300 → 196.950 (+0.650) → 197.545 (+1.245)` ([probe_v07_stress_time.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/probe_v07_stress_time.cpp)); tăng tốc SA kiểu FastSA chỉ đạt `1.052×` (`+0.009 pts`). Đòn bẩy hiệu quả còn lại là **mở rộng tập lân cận $O(1)$** để SA thoát được các hố mà 8 toán tử hiện tại không chạm tới.
2. **Khoảng trống còn lại nằm ở `Gap_G + Gap_E`:** `heavy_tail` có `Gap_G = 53.8%` + `Gap_E = 35.2%` = `89.0%` khoảng trống ([v07_gap_breakdown.py](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v07_gap_breakdown.py)) → cần các phép đổi chỗ "0-dịch chuyển" thay cạnh tour mà không làm vỡ cấu trúc chi phí của đoạn giữa.
3. **`selective_eject25` gần như không đóng góp:** Kiểm toán cùng quỹ đạo (trước/sau trên cùng một lần chạy, loại hoàn toàn nhiễu) trên **33 test** ([audit_v06_eject25.py](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/audit_v06_eject25.py)): kích hoạt `14/33`, cải thiện chỉ **`2/33`** (`test_08 +0.00103`, `test_18 +0.00476`) → tổng **`+0.0058 pts`** cho **`2,425 B`** minified.
   > Ghi chú trung thực: ablation `A1_noEj = -0.519` trong `proposal_v06.md` §5 là so sánh hai lần chạy độc lập và bị chi phối bởi clock-jitter (`±0.18–0.45 pts/test`); số đo cùng quỹ đạo ở trên thay thế kết luận đó.

### 1.2. Bằng chứng thực nghiệm Equal-Time `4.65s` (GIỮ / LOẠI)
Tất cả trong `scripts/analysis/`: [probe_v07_q1_q2.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/probe_v07_q1_q2.cpp), [probe_v07_q3_q5.cpp](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/probe_v07_q3_q5.cpp), [run_v07_confirm.py](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/run_v07_confirm.py) ([v07_confirm_3seed.json](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/v07_confirm_3seed.json)), [run_v07_ginit.py](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/run_v07_ginit.py), [estimate_v07_bytes.py](file:///c:/Users/THINKPAD/Desktop/ICPC%20Huawei%202026/scripts/analysis/estimate_v07_bytes.py).

**Bảng A — Trung bình 3 seed độc lập (18 lần chạy/cấu hình, 6 test $N=500$, mọi nghiệm `verify_valid = 1`):**

| Test | `V06_8op` | `Eq4_2..4` | `10op_C3` (**chọn**) |
|---|---:|---:|---:|
| `test_05_gain_n500` | 42.7249 | 42.8561 | 42.8334 |
| `test_10_tight_n500` | 23.1052 | 23.1057 | 23.1093 |
| `test_15_risk_n500` | 33.8502 | 33.9720 | 33.9637 |
| `test_20_dense_n500` | 29.6793 | 29.6751 | 29.6998 |
| `stress_04_sparse_n500` | 37.8141 | 37.7816 | 37.8123 |
| `stress_08_heavytail_n500` | 28.9835 | 28.9852 | 28.9972 |
| **Tổng** | **196.1571** | **196.3757** (`+0.2186`) | **196.4156** (**`+0.2585`**) |
| Thắng theo seed | — | 3/3 | **3/3** (`+0.52 / +0.05 / +0.20`) |
| Test thắng (TB) | — | 4/6 | **5/6** (test duy nhất hụt: `sparse −0.0018`) |
| Thông lượng TB | 10.46 M/s | 10.71 M/s | 10.56 M/s |

- Lượt accept thực tế của `10op_C3`: `Eq4` `557–17,709`/test, `3-Cycle` `1,440–30,276`/test (mạnh nhất trên `risk`, `sparse`, `gain`).
- **LOẠI (đo trượt):** `L1 cur_sr + FlatCand` (`0.989×`), `Hot-Melt 2-stage` (`+0.030`, 1/3 seed; ghép `10op` còn `−0.207`), `K = 16/14/14 + eps0 0.10/0.15` (`0W/4L` trên 4 test `heavy_tail`, `−0.19 … −0.25`), `Chain-ALNS + 25ms Micro-SA` (cải thiện trực tiếp `+0.048`, `2/6` test, `+3,992 B`), chia SA `2 × 2.1s` (`−0.140`).

**Bảng B — Kiểm tra nhanh `g_init_ref = 0.85·est_S` (chỉ cho Hungarian #1; `avg_step_S` của Beam giữ nguyên) trên engine `10op_C3` + `G_ap` floor, không `eject25`, 2 seed:**

| Test | Δ điểm hạt giống | Δ điểm cuối (TB 2 seed) | seed0 / seed1 |
|---|---:|---:|---|
| `test_11_risk_n175` | −0.1674 | −0.0264 | −0.018 / −0.034 |
| `test_12_risk_n300` | +0.0323 | −0.1447 | −0.139 / −0.151 |
| `test_13_risk_n385` | +0.1195 | +0.0501 | +0.023 / +0.077 |
| `test_14_risk_n460` | +0.1754 | −0.1407 | −0.097 / −0.184 |
| `test_15_risk_n500` | −0.2603 | −0.0712 | −0.103 / −0.040 |
| `test_04_gain_n440` | +0.0905 | +0.0962 | −0.043 / +0.236 |
| `test_08_tight_n350` | −0.0972 | −0.0829 | −0.105 / −0.061 |
| `test_18_dense_n350` | +0.0378 | −0.0400 | −0.066 / −0.014 |
| **Tổng** | **−0.0695** | **−0.3595** (`risk −0.333`) | 6/8 test âm |

→ **Kết luận: GIỮ NGUYÊN `g_init_ref = 0.70·est_S`** (0.85 âm rõ trên `risk` ở cả hai seed). Không đưa vào `v07`.

---

## 2. Thiết kế thuật toán chi tiết (`v07`)

Mọi thứ không nêu dưới đây **giữ nguyên `v06`** (`WALL_TL = 12.50s`, `CPU_TL = 4.65s`, tiền xử lý, Hungarian #1 với `g_init_ref = 0.70·est_S`, `build_c(30)`, Adaptive Global Beam `W = (N<400) ? 192 : 96`, repair `≤ 35 ms`, nhánh $N \le 12$, `polish` (kèm sửa `touch(a,b)`), `wdp(12)`, Tail Reheat, `verify_valid` + fallback `lvp`).

### 2.1. Cấu trúc dữ liệu & Tiền xử lý
- **Giữ nguyên** `SR` (`u32`, `G<<10 | E`), `cand_out`/`cand_in` (`std::vector<Vi>`), `K_SD/K_RC/K_RAW = 14/10/8`, `StateAux` (`pos`, `pO`, `pP`). **Không** thêm `cur_sr`/`FlatCand`.
- **Mới — `double G_ap` (thành viên `Ctx`):** tính ngay sau Hungarian #1 trong `preprocess()`:
  $$G_{ap} = 10^{-3}\sum_{u:\,\text{match\_next}[u] \ge 1} (SR[u\cdot st + \text{match\_next}[u]] \gg 10)$$

### 2.2. Phase 1 → Hungarian #2 (lưới an toàn `G_ap`)
```cpp
double g_ref = max(g_seed, 0.85 * ctx.G_ap);
if (ctx.elap() < TL - 1.0 && abs(g_ref - ctx.g_init_ref) / max(1.0, ctx.g_init_ref) > 0.05)
    ctx.rebuild_candidates(g_ref);
```
- Trên 5/5 test `risk` cục bộ `g_seed > 0.85·G_ap` → **NO-OP** (hành vi trùng `v06`); chỉ có tác dụng khi Beam trả về `g_seed` thấp bất thường (ca ẩn CF). Chi phí `+140 B`.

### 2.3. Phase 2 — SA 10 toán tử trong Gain-Weighted Bandit
Giữ nguyên toàn bộ khung `run_sa` (Evaluate-First: `cost_cap → linear-log cut → Metropolis → lazy feasibility`, dao động ngân sách `eps0`, `lam_B`, lịch nhiệt `T0 = 0.42·eff_dmed → T1 = 0.0045·eff_dmed`, 1 mạch sâu đến `4.24s`, cập nhật Bandit mỗi `8192` vòng). Mở rộng `mt` thành 4 loại: `1 = rot`, `2 = swp`, **`3 = eq4`**, **`4 = cyc3`**.

**(a) `oid = 8` — Equal-Length Directed 4-Opt (`Eq4`, $L_1 = L_2 = L \in \{2,3,4\}$), chỉ khi $N \ge 6$:**
- Chọn `L = rng(2, min(4, N/3))`; `a0` = vị trí sau cạnh yếu (`wpos`, xác suất 1/2) hoặc ngẫu nhiên; `b0` dẫn đường ứng viên: `pos[pick(cand_out[pi[a0-1]])]` (xs 1/2) hoặc `pos[pick(cand_in[pi[a0+L]])] − L + 1` (xs 1/4), fallback `a0 ± 32`. Đặt `a = min, b = max`, yêu cầu `a + L < b` (đoạn giữa `M` không rỗng).
- **ΔCost $O(1)$** (`X = [a, a+L−1]`, `M = [a+L, b−1]`, `Y = [b, b+L−1]`, tổng tiền tố `pO/pP`):
  $$\Delta C = (O_Y - O_X)\,P_M + O_M\,(P_X - P_Y) + (O_Y P_X - O_X P_Y)$$
- **ΔG, ΔE $O(1)$:** 4 cạnh mới `(pi[a−1],pi[b])`, `(pi[b+L−1],pi[a+L])`, `(pi[b−1],pi[a])`, `(pi[a+L−1],pi[b+L])` trừ 4 cạnh cũ `(pi[a−1],pi[a])`, `(pi[a+L−1],pi[a+L])`, `(pi[b−1],pi[b])`, `(pi[b+L−1],pi[b+L])` — 8 lần đọc `SR`.
- **Khả thi (chỉ sau Metropolis):** khoảng `a+i+d ≤ Rb[pi[a+i]]`, `b+i−d ≥ L[pi[b+i]]` (`d = b − a`); DAG: `DX = ∪desc(X)`, `AY = ∪anc(Y)`, yêu cầu `DX ∩ (Y ∪ M) = ∅` và `AY ∩ M = ∅`.
- **Áp dụng:** hoán đổi `L` cặp phần tử, `aux.rebuild(a, b+L−1)` (cập nhật `pos/pO/pP` trên `[a, b+L−1]`).

**(b) `oid = 9` — Candidate-Guided 3-Cycle Node Swap, chỉ khi $N \ge 6$:**
- `p1` = vị trí cạnh yếu (xs 1/2) hoặc vị trí của một nút `mov` ngẫu nhiên; `p2 = pos[pick(cand_out[pi[p1−1]])]` (hoặc `cand_in[pi[p1+1]]`), `p3` tương tự từ `p2`; fallback `±32`. Sắp xếp thành `a < b < c`, yêu cầu **không kề nhau** (`a+1 < b`, `b+1 < c`). Hướng `dir` chọn sao cho `pi[p2]` được đưa vào `p1` (nếu xác định được), ngược lại ngẫu nhiên.
- Với `u, v, w = pi[a], pi[b], pi[c]`: `dir = 0 → (x, y, z) = (w, u, v)`, `dir = 1 → (v, w, u)`; đặt `x→a, y→b, z→c`. Lọc sớm khoảng `[L, Rb]` tại đúng 3 vị trí trước khi đánh giá.
- **ΔCost $O(1)$** (`M1 = (a, b)`, `M2 = (b, c)`; $O_1, P_1, O_2, P_2$ từ `pO/pP`), đã kiểm chứng đại số (dùng $\{x,y,z\} = \{u,v,w\}$):
  $$\Delta C = (O_x - O_u)P_1 - O_1(P_x - P_u) + O_2(P_z - P_w) - (O_z - O_w)P_2 + (O_xP_y + O_xP_z + O_yP_z) - (O_uP_v + O_uP_w + O_vP_w)$$
- **ΔG, ΔE $O(1)$:** 6 cạnh mới / 6 cạnh cũ quanh `a, b, c` (12 lần đọc `SR`).
- **Khả thi DAG đầy đủ (sau Metropolis):** `anc(x) ∩ ({y, z} ∪ M1 ∪ M2) = ∅`, `anc(y) ∩ ({z} ∪ M2) = ∅`, `desc(y) ∩ M1 = ∅`, `desc(z) ∩ (M1 ∪ M2) = ∅` (bao phủ đủ mọi cặp có thứ tự thay đổi; các nút ngoài `[a, c]` không đổi thứ tự tương đối).
- **Áp dụng $O(c − a)$:** gán 3 vị trí + `pos`; `pO/pP[t] += dO1/dP1` trên `[a, b−1]`, `+= dO2/dP2` trên `[b, c−1]` với `dO1 = O_x − O_u`, `dO2 = dO1 + O_y − O_v` (tương tự cho `P`). **0 dịch chuyển** phần tử của `M1, M2`.

**(c) `oid = 2` — Vá nhánh tiền tố `i = 0` trong `Dir3Opt`:**
- Với xác suất `1/16`: `k = pos[pick(cand_in[pi[1]])]` (yêu cầu `k ≥ 2`), `j = pos[pick(cand_in[pi[k+1]])]` (xs 1/2, khi `k < N`) hoặc `rng(1, k−1)`; nếu `1 ≤ j < k` đặt `rot(0, j, k)` — xoay `[1..j]` ra sau `[j+1..k]` (dùng nguyên `rot_dC/rot_dGE/feas_rot/apply_rot` hiện có; `pi[0] = 0` là lính canh như nhánh `i ≥ 0` sẵn có của `v06`). Còn lại `15/16` giữ nguyên logic `v06`.

**(d) Bảng trọng số Bandit 10 toán tử** (đúng cấu hình đã đo trong Bảng A). Tổng sàn của 4 toán tử ngẫu nhiên yếu `{0,3,4,7}` giữ ở `0.16` (bằng `v06`, không nâng), còn trọng số khởi tạo của nhóm này giảm `0.30 → 0.26`; nhóm dẫn đường `{1,2,8,9}` tăng `0.46 → 0.53`:

| `oid` | Toán tử | Loại | `fl` (sàn) | `mx` (trần) | `ow` (khởi tạo) | `v06` `ow` |
|---:|---|---|---:|---:|---:|---:|
| 0 | Adjacent swap | ngẫu nhiên | 0.03 | 0.10 | 0.06 | 0.07 |
| 1 | **Cand-Ins / Or-2..4 / Swap** | dẫn đường | 0.17 | 0.35 | **0.24** | 0.26 |
| 2 | **Dir3Opt (+ prefix `i=0`)** | dẫn đường | 0.15 | 0.34 | **0.20** | 0.20 |
| 3 | Random insert (±24) | ngẫu nhiên | 0.05 | 0.14 | 0.09 | 0.10 |
| 4 | Random or-opt 2..5 | ngẫu nhiên | 0.04 | 0.10 | 0.05 | 0.06 |
| 5 | Weak-chain or-opt | cạnh yếu | 0.06 | 0.20 | 0.11 | 0.13 |
| 6 | Block swap / weak 3-opt | cạnh yếu | 0.06 | 0.18 | 0.10 | 0.11 |
| 7 | Random swap (±32) | ngẫu nhiên | 0.04 | 0.12 | 0.06 | 0.07 |
| 8 | **Eq4 ($L \in \{2,3,4\}$)** | dẫn đường | 0.02 | 0.16 | **0.05** | — |
| 9 | **3-Cycle Node Swap** | dẫn đường | 0.02 | 0.14 | **0.04** | — |

- Sàn của `Eq4`/`3-Cycle` để thấp (`0.02`) và trần cao (`0.16/0.14`) để Bandit tự đẩy trọng số lên trên test có tỷ lệ accept cao (`risk`, `sparse`, `gain`) và tự co lại trên `dense_dag` (accept chỉ `557 / 1,440`).
- Thông lượng đã đo của cấu hình này: `10.56 M/s` (3–4 tiến trình song song) so với `10.46 M/s` của `v06` — **không mất tốc độ**.

### 2.4. Chuỗi hậu tối ưu (bỏ `selective_eject25`)
`run_sa(→4.24s)` → `polish` → `wdp(12, 0.15)` → `polish` → *(nếu `TL − elap() > 0.12`)* Tail Reheat `run_sa(Ts=0.16, T1_rat=0.003, →TL−0.06)` → `polish` → `wdp(12, min(0.10, rem))`.
- **Xóa hoàn toàn** hàm `Ctx::selective_eject25` và dòng gọi `if (ctx.selective_eject25(bpi, bm)) ctx.polish(bpi, bm);` (`−2,425 B`). Phần thời gian `≤ 25 ms` được trả lại tự nhiên cho Tail Reheat.

### 2.5. Chống trôi sai số
- `cur.cost`, `G_int`, `E_int` cập nhật bằng `int64_t` chính xác tuyệt đối; mỗi khi `nc ≤ B && nr > bm.F + 1e-13` đều tính lại `eval_ex(pi)` và gán `cur = ex` (cơ chế `v06`), nên mọi sai lệch nếu có sẽ bị hiệu chỉnh tại mỗi kỷ lục mới. Kỷ lục cuối luôn qua `verify_valid`.

### 2.6. Độ phức tạp, quỹ thời gian & bộ nhớ ($N = 500$)

| Thành phần | Đánh giá | Khi nhận | Thời gian | RAM thêm |
|---|---|---|---|---:|
| `Eq4` | $O(1)$ (ΔC 9 phép, 8 đọc `SR`) | $O(b + L − a)$ + DAG $O(L\cdot 8 + b − a)$ | trong quỹ SA | 128 B stack (2 `Bs`) |
| `3-Cycle` | $O(1)$ (ΔC ~20 phép, 12 đọc `SR`) | $O(c − a)$ | trong quỹ SA | 0 |
| `Dir3Opt i=0` | $O(1)$ như `rot` | $O(k)$ | trong quỹ SA | 0 |
| `G_ap` | $O(N)$ một lần | — | `< 0.01 ms` | 8 B |
| Bỏ `eject25` | — | — | `−0 … −25 ms` | `−12 KB` |
| **Tổng toàn bài** | — | — | **`≤ 4.65s CPU / ≤ 12.50s Wall`** | **`≤ 15 MB`** (như `v06` `14.36 MB`) |

---

## 3. Phân tích rủi ro & Trường hợp biên

1. **Rủi ro 1 — Kiểm tra DAG của `3-Cycle` sai chiều → nghiệm không hợp lệ.**
   - *Đã xảy ra trong probe:* phiên bản đầu dùng `desc(x)/anc(y)/anc(z)` (đảo chiều) cho `ok = 0` trên `4/6` test. Đã sửa thành điều kiện ở §2.3(b) và kiểm chứng **`ok = 1` trên 18/18 + 6/6 + 3/3 lần chạy** có `10op_C3`.
   - *Phòng vệ khi triển khai:* sao chép nguyên văn điều kiện đã kiểm chứng; nhánh `feas_*` luôn chạy trước `apply_*`; `verify_valid` + fallback `lvp` ở cuối; nghiệm thu bắt buộc `0/35 Invalid`.
2. **Rủi ro 2 — Lệch đồng bộ `pO/pP/pos` sau `apply_cyc3` / `apply_eq4`.**
   - *Phòng vệ:* `Eq4` dùng `aux.rebuild(a, b+L−1)` sẵn có (không tự cập nhật thủ công); `3-Cycle` cập nhật đúng 2 dải `[a, b−1]` và `[b, c−1]` với độ lệch tích lũy (`dO2 = dO1 + O_y − O_v`), vị trí `c` trở đi không đổi vì tổng `O` của `{x, y, z}` bằng `{u, v, w}`. Mọi kỷ lục được tính lại bằng `eval_ex` — sai lệch bất kỳ sẽ lộ ra ngay ở bước nghiệm thu (`ok`).
3. **Rủi ro 3 — Chỉ số biên (`a − 1 = 0`, `b + L = N + 1`, `c + 1 = N + 1`).**
   - *Phòng vệ:* `pi` có kích thước `N + 2` với lính canh `pi[0] = pi[N+1] = 0` (như `v06`); `Eq4` yêu cầu `a ≥ 1`, `b + L − 1 ≤ N`; `3-Cycle` yêu cầu `a ≥ 1`, `c ≤ N`; nhánh prefix yêu cầu `1 ≤ j < k ≤ N`.
4. **Rủi ro 4 — Mức tăng đo trên probe có dùng `L1 cur_sr` nhưng `v07` không dùng.**
   - *Đánh giá:* `L1 cur_sr` đo được chậm hơn (`0.989×`) nên bản không-L1 có thông lượng bằng hoặc cao hơn; logic toán tử giống hệt. Rủi ro thấp, sẽ được xác nhận bởi Mốc 2/3.
5. **Rủi ro 5 — Nhiễu clock-jitter (`±0.18–0.45 pts/test` một lần chạy) làm sai quyết định GO/NO-GO.**
   - *Phòng vệ:* nếu Mốc 2 hoặc 3 hụt trong biên `≤ 0.30 pts`, chạy thêm 2 lượt benchmark đầy đủ và quyết định theo trung bình 3 lượt.
6. **Rủi ro 6 — Dung lượng vượt `60,000 B`.**
   - *Ước lượng (minifier thật của `bundle.py`):* `57,137 − 2,425 (eject25) + 1,821 (Eq4) + 2,209 (3-Cycle + prefix) + 140 (G_ap) ≈` **`58,882 B`** (`89.8%`), sai số ước lượng `±500 B` → khoảng **`58,400 – 59,400 B`**.
   - *Dự phòng nếu vượt:* dùng chung khối tính ΔG/ΔE 4 cạnh của `Eq4` với `swp_dGE`, gộp lambda chọn ứng viên; phương án cuối cùng là bỏ nhánh prefix `i = 0` (`~250 B`).
7. **Trường hợp biên được bảo vệ:** $N = 1$ (trả `{1}`), $N \le 12$ (nhánh `wdp(N)`, Beam không chạy; `Eq4`/`3-Cycle` chỉ bật khi $N \ge 6$ và tự trả `mt = 0` khi không đủ chỗ), $M = 0$ (`has_dag = false` → bỏ qua kiểm tra DAG), nút cố định `L = Rb` (bị loại bởi kiểm tra khoảng tại vị trí đích), `mov.empty()` (SA không chạy), `tight_budget` (`ccap` chặn trước khi tính ΔG/ΔE).

---

## 4. Tự kiểm tra Ngưỡng Tin Cậy (5/5 Criteria)

- [x] **1. Feasibility — ĐẠT (PASS):** Hai toán tử mới chỉ được commit sau khi qua (i) `nc ≤ ccap`, (ii) cửa Metropolis, (iii) kiểm tra khoảng `[L, Rb]` chính xác cho mọi nút đổi vị trí, (iv) kiểm tra DAG đầy đủ (§2.3); `Eq4` không đổi thứ tự trong khối, `3-Cycle` chỉ đổi 3 vị trí. Giữ nguyên `build_c(30)` + Beam + `repair_feas` + `verify_valid` + `lvp`. Probe: **100% `ok = 1`** sau khi sửa điều kiện DAG.
- [x] **2. Complexity & Time Budget — ĐẠT (PASS):** Đánh giá $O(1)$ cho cả 10 toán tử; chi phí nhận $O(\text{đoạn})$ như `rot` hiện có. Thông lượng đo `10.56` vs `10.46 M/s` (`v06`). Không thêm pha mới; bỏ `eject25` trả `≤ 25 ms` cho Tail Reheat. RAM `≤ 15 MB`.
- [x] **3. Numerical, C++17 & Source Size — ĐẠT (PASS):** ΔC dùng `int64_t` với cùng cận đã dùng cho Beam ở `v06`: mỗi tích $O \cdot P_{\text{đoạn}} \le 5\cdot10^4 \times 5\cdot10^6 = 2.5\cdot10^{11}$; `3-Cycle` có ~10 hạng tử nên $|\Delta C| < 3\cdot10^{12} \ll 9.22\cdot10^{18}$. ΔG/ΔE từ `u32` đóng gói, cộng trong `i64`. Không dùng C++20; `#pragma once`, không `using namespace std;` toàn cục, không in `stdout`. Dung lượng dự kiến **`~58,880 B` (`≤ 60,000 B`)**.
- [x] **4. Multi-Family Balance — ĐẠT (PASS):** Theo Bảng A (TB 3 seed): `gain +0.109`, `risk +0.114`, `dense +0.021`, `heavy_tail +0.014`, `tight +0.004`, `sparse −0.002` (≈ 0). Toán tử mới có sàn thấp nên tự co trên họ ít accept (`dense_dag`). `G_ap` floor là NO-OP trên dữ liệu hiện có. `g_init_ref` giữ `0.70` (0.85 làm tụt `risk −0.333`).
- [x] **5. Quantitative Acceptance Criteria — ĐẠT (PASS):**
  - **Mốc 1 — Kỹ thuật (27 test chuẩn + 8 stress + 3 ca biên `N=1/Q=0`, `M=0`, `l_i = r_i`):** `0/35` Invalid/TLE/RTE/MLE; `Max CPU ≤ 4.75s`; `PeakWS ≤ 16 MB`; `g++ -O2 -std=c++17 -Wall -Wextra` **0 lỗi / 0 cảnh báo** (cả `src/main.cpp` lẫn bản gộp); `submit/solution.cpp` (`--minify`) **`≤ 60,000 B`**; 2 samples giữ `100% UB` (`44.0741`).
  - **Mốc 2 — 25 test chuẩn `tests/generated/` (đối chiếu `v06 = 884.2442`):** tổng **`≥ 884.60`** (`+0.36`; kỳ vọng `884.8 – 885.3`); thắng `≥ 14/25` test; không họ nào tụt quá `Δ_family ≥ −0.05`; không test nào tụt quá `−0.25`.
  - **Mốc 3 — 8 stress tests (đối chiếu `v06 = 266.4758`):** tổng **`≥ 266.58`** (`+0.10`); cả hai nhánh `sparse_path` và `heavy_tail` `Δ_family ≥ −0.05`.
  - **Quy tắc nhiễu:** hụt Mốc 2/3 trong biên `≤ 0.30 pts` → chạy thêm 2 lượt, quyết định theo trung bình 3 lượt.
  - **Nếu NO-GO:** giữ `submit/solution.cpp` ở `v06`, không ghi `experiments/archive/` hay `submit/history/`; chạy ablation `A1 = 9-op (bỏ 3-Cycle)` và `A2 = 8-op chỉ bỏ eject25` để tách nguyên nhân.

---

## 5. Kết quả thực nghiệm *(Đo bản gộp minify `scripts/analysis/v07_bundled_test.cpp` — 10/12/2026)*

- **Mốc 1 — Kỹ thuật (PASS 100%):**
  - Dung lượng minify: **`59,180 / 65,535 bytes` (`90.30% <= 60,000 B`)** (giữ nguyên cả nhánh `Dir3Opt i = 0`, gộp `sr_diff4` và lambda chọn ứng viên `po/pin`).
  - Khối `#ifdef _WIN32 / #ifndef NOMINMAX / #include <windows.h> / #include <time.h>` nguyên vẹn tại dòng 146; không có `using namespace std;` toàn cục.
  - Biên dịch sạch `g++ -O2 -std=c++17 -Wall -Wextra` **0 lỗi, 0 cảnh báo** trên cả `src/main.cpp` lẫn `v07_bundled_test.cpp`.
  - **`0 / 35` Invalid / TLE / RTE / MLE**, `MaxT = 4.696s`, **`PeakWS = 14.34 MB`, `PeakPF = 11.17 MB`** (`<= 15 MB`), **`3 / 3` ca biên PASS** (`edge_n1_q0`, `edge_m0_n25`, `edge_all_pinned_n15`), **`2 / 2` official samples = `44.0741` (`100% UB`)**.
- **Mốc 2 — 25 test chuẩn `tests/generated/` (FAIL — đối chiếu `bench_v06_bun.json = 884.2442`):**
  - Chạy tuần tự 1 luồng: `v06 = 884.2442` → **`v07 = 884.0676` (`-0.1766 pts`, `11W / 13L / 1T`)** — thấp hơn ngưỡng `884.60` tới `0.5324 pts` (vượt ngoài biên nhiễu `0.30`).
  - Theo họ: `risk +0.2919` (`test_15 +0.2145`, `test_12 +0.1887`), `tight_budget +0.0252`, `mixed +0.0169`, nhưng tụt trên `gain -0.3806` (`test_04 -0.2652`, `test_03 -0.1422`) và `dense_dag -0.1301` (`test_18 -0.1208`).
- **Mốc 3 — 8 Stress Tests (FAIL — đối chiếu `stress_v06_bun.json = 266.4758`):**
  - Chạy tuần tự 1 luồng: `v06 = 266.4758` → **`v07 = 266.4477` (`-0.0280 pts`)** (`sparse_path -0.0512`, `heavy_tail +0.0232`) — dưới ngưỡng `266.58`.
- **Ablation chẩn đoán song song toàn bộ 33 test (`ablate_v07_25.py`, 4 tiến trình cùng tải, đo thêm thông lượng SA):**
  - `V06` (chạy mới): 25 gen = `883.6789`, 8 stress = `266.1565`, tổng 33 test = **`1149.8354`** (`11.58 M/s`).
  - `A2_8op` (`V06` chỉ bỏ `eject25`): 25 gen = `883.7279 (+0.049)`, 8 stress = `266.3810 (+0.224)`, tổng 33 test = **`1150.1089 (+0.274)`** (`11.85 M/s`, nhanh nhất).
  - `A1_9op` (`Eq4` + `Dir3Opt i=0`, bỏ `3-Cycle` & `eject25`): 25 gen = `883.9281 (+0.249)`, 8 stress = `266.0973 (-0.059)`, tổng 33 test = **`1150.0255 (+0.190)`** (`11.65 M/s`).
  - `V07_10op` (Gói B): 25 gen = `883.8999 (+0.221)`, 8 stress = `266.2925 (+0.136)`, tổng 33 test = **`1150.1924 (+0.357)`** (`11.35 M/s`, chậm hơn `A2_8op` `4.2%`).
- **Bài học rút ra cho vòng sau:**
  1. **Điểm thắng của `10op_C3` tập trung ở cỡ lớn (`N = 430–500`) & `dense_dag (+0.244)` / `mixed (+0.160)` / `sparse_path (+0.168)`**, nhưng trên trọn bộ 33 test (nhất là $N < 400$ và `tight_budget`), chi phí **giảm `4.2%` thông lượng SA** (`11.85 → 11.35 M/s`) và chia sẻ ngân sách thử làm lợi ích ròng so với `A2_8op` chỉ còn **`+0.0835 pts` / 33 test** cho `+4.47 KB` code — không đủ để vượt mốc `GO` và không đủ tạo bước nhảy lên `900+`.
  2. **Chỉ cắt `selective_eject25` (`A2_8op`)** lại đạt thông lượng cao nhất (`11.85 M/s`) và dương `+0.274 pts` trên 33 test trong khi giảm dung lượng xuống `~54.7 KB` — xác nhận chắc chắn không nên giữ `eject25`.
  3. **Bản chất nút thắt `900+`:** Tinh chỉnh toán tử lân cận $O(1)$ cục bộ trong SA đã chạm trần biên lợi nhuận giảm dần (`+0.2–0.3 pts` toàn suite, ngang biên nhiễu đồng hồ). Để phá mốc `902+`, vòng nghiên cứu tới cần đòn bẩy cấu trúc ở tầng **tối ưu hóa toàn cục / phân rã khối lớn / tối ưu khớp cạnh chất lượng cao (`Gap_G + Gap_E` chiếm 82–89% khoảng trống)** thay vì chỉ thêm toán tử xoay nhỏ vào vòng SA.
