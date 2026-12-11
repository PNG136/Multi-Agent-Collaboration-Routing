# Algorithm Specification & Optimization Blueprint (CF 2291A)

> **Scope:** Toàn bộ thiết kế dưới đây chỉ áp dụng cho `src/solver.hpp` (File 2).
> KHÔNG chỉnh sửa `src/input.hpp`, `src/output.hpp`, `src/main.cpp`.
> Đối chiếu định nghĩa đề bài gốc tại `docs/PROBLEM.md`.

## 1. Mathematical Decomposition & Numerical Safety

### 1.1. Tách thành phần bất biến của `Cost`
Ta khai triển hàm tổng chi phí:
$$Cost(\pi) = \underbrace{L_0 \sum_{i=1}^{N} p_i^{in} + \sum_{i=1}^{N} p_i^{out} O_i}_{C_{\text{const}}} + \underbrace{\sum_{1 \le h < k \le N} O_{\pi_h} \cdot p_{\pi_k}^{in}}_{C_{\text{var}}(\pi)}$$

- **Nhận xét Smith's Rule:** Nếu bỏ qua mọi ràng buộc và chỉ tối thiểu hóa $Cost$, thứ tự tối ưu toàn cục là sắp xếp các agent tăng dần theo tỷ số $O_i / p_i^{in}$ (quy ước $O_i = 0$ đứng đầu tiên).
- **Giới hạn kiểu số (Overflow Check):**
  - Với $N \le 500, L_0 \le 2\cdot 10^5, O_i \le 5\cdot 10^4, p_i^{in}, p_i^{out} \le 10^4$:
    $\max(T_k) \le 2.52 \times 10^7$, suy ra $\max(Cost) < 7 \times 10^{13} \ll 9.22 \times 10^{18}$ (`INT64_MAX`).
  - Do đó `int64_t` hoàn toàn an toàn, không bao giờ tràn số khi tính `Cost` hay $\Delta Cost$.

### 1.2. Biến đổi hàm mục tiêu sang dạng Log
Do $\ln(\cdot)$ đồng biến và $U, 100$ là hằng số trên mỗi test, tối đa hóa $Points$ tương đương tối đa hóa:
$$F(\pi) = \ln(Q + G(\pi)) - \frac{Cost(\pi)}{B} - 0.002 \cdot E(\pi)$$
*(Trường hợp biên $U = 0 \iff N = 1, Q_1 = 0$: chỉ có duy nhất hoán vị `[1]`.)*

- **Lợi ích:** Khi đánh giá hàng triệu nước đi trong Local Search / Simulated Annealing, chỉ cần tính $\Delta G, \Delta E, \Delta Cost$ và gọi duy nhất 1 phép `std::log` (hoặc xấp xỉ/bảng tra nếu cần) thay vì tính lại 2 hàm `std::exp` và nhân chia từ đầu.
- **Độ nhạy tương đối giữa 3 đại lượng (để chỉnh trọng số heuristic):**
  - Tăng $\Delta G = +1$ làm tăng $F$ khoảng $\frac{1}{Q + G}$.
  - Giảm $\Delta Cost$ làm tăng $F$ đúng bằng $\frac{-\Delta Cost}{B}$.
  - Giảm $\Delta E$ làm tăng $F$ đúng bằng $-0.002 \cdot \Delta E$.
  - Vì vậy, có thể chuẩn hóa trọng số cạnh cục bộ giữa $i \to j$ xung quanh nghiệm hiện tại:
    $$w_{\text{edge}}(i, j) \approx \frac{S_{i,j}}{Q + G_{\text{curr}}} - 0.002 \cdot R_{i,j}$$

## 2. Mandatory Preprocessing (Tiền xử lý trước khi giải)

1. **Đóng bắc cầu (Transitive Closure):**
   - Dùng `std::bitset<501>` tính tập tiền bối `anc[u]` và hậu bối `desc[u]` cho mọi $u \in [1, N]$ trong $O(N(N+M)/64)$.
   - Kiểm tra quan hệ thứ tự giữa 2 đỉnh bất kỳ $(u, v)$ trong $O(1)$.
2. **Thắt chặt khoảng vị trí (Interval Tightening — Domain Propagation):**
   - Khởi tạo $[l_i, r_i]$ từ input. Lặp đến điểm bất động:
     - Với mọi cạnh $u \to v$: $l_v = \max(l_v, l_u + 1)$ và $r_u = \min(r_u, r_v - 1)$.
     - Theo kích thước tập tiền bối/hậu bối: $l_u = \max(l_u, |\text{anc}[u]| + 1)$ và $r_u = \min(r_u, N - |\text{desc}[u]|)$.
   - Các khoảng $[l_i, r_i]$ hẹp giúp thu nhỏ cực mạnh miền tìm kiếm và phát hiện ngay vị trí cố định ($l_i = r_i$).

## 3. Required Two-Phase Solver Architecture

Vì bất kỳ vi phạm nào ($pos$, DAG, hoặc $Cost > B$) đều bị **0 điểm**, `src/solver.hpp` phải đảm bảo tính hợp lệ tuyệt đối trước khi tối ưu điểm.

### Phase 1: Guaranteed Feasibility (Tìm nghiệm hợp lệ)
Phải xử lý đồng thời cả 3 loại ràng buộc (DAG + $[l_i, r_i]$ + $Cost \le B$):
1. **Khởi tạo nhanh (Constructive Heuristics — đa khởi tạo):**
   - Thử nhiều thứ tự topo ưu tiên theo các tiêu chí khác nhau:
     - EDF (Earliest Deadline First: ưu tiên $r_u$ nhỏ nhất, tie-break bằng Smith's ratio $O_u / p_u^{in}$).
     - Smith-first (giảm $Cost$ tối đa cho các test ngân sách cực chặt như Sample 2).
     - Combined score (cân bằng $r_u$, Smith's ratio và $w_{\text{edge}}$).
2. **Sửa lỗi (Feasibility Repair — Penalty Minimization):**
   - Nếu nghiệm khởi tạo vi phạm $[l_i, r_i]$ hoặc $Cost > B$, chạy vòng lặp Local Search / Simulated Annealing chuyên biệt để giảm hàm phạt về 0:
     $$\text{Penalty}(\pi) = W_{\text{dag}} \cdot V_{\text{dag}} + W_{\text{int}} \cdot \sum_i \left(\max(0, l_i - pos(i)) + \max(0, pos(i) - r_i)\right) + W_{\text{bud}} \cdot \max\left(0, \frac{Cost - B}{B}\right)$$
   - Chú ý: luôn giữ $V_{\text{dag}} = 0$ bằng cách chỉ xét nước đi bảo toàn DAG (hoặc phạt $W_{\text{dag}}$ rất lớn), tập trung sửa vi phạm interval và budget.
   - Đề bài đảm bảo luôn tồn tại ít nhất 1 nghiệm hợp lệ -> Phase 1 cần đa khởi tạo / restart cho đến khi tìm được nghiệm hợp lệ đầu tiên.

### Phase 2: Multi-Neighborhood Optimization (Tối ưu điểm đến ngưỡng thời gian)
Từ nghiệm hợp lệ tốt nhất (hoặc đa khởi tạo nhiều nghiệm hợp lệ), tối ưu hóa $F(\pi)$ với cơ chế quản lý thời gian chặt chẽ:

### Tập nước đi (Neighborhood Operators) & Độ phức tạp tính $\Delta$
Giữ mảng vị trí `pos[u]`, hoán vị `pi[1..N]` để kiểm tra DAG + interval nhanh:
1. **Adjacent Swap $(k, k+1)$:**
   - Kiểm tra hợp lệ trong $O(1)$: không có cạnh $\pi_k \to \pi_{k+1}$, và $k+1 \le r_{\pi_k}$, $k \ge l_{\pi_{k+1}}$.
   - $\Delta Cost = O_{\pi_{k+1}} p_{\pi_k}^{in} - O_{\pi_k} p_{\pi_{k+1}}^{in}$ tính trong $O(1)$.
   - $\Delta G, \Delta E$ chỉ đổi ở 3 cạnh liên tiếp $(k-1, k), (k, k+1), (k+1, k+2)$ -> $O(1)$.
2. **Single-Node Insertion / Relocate (chuyển phần tử từ $a$ sang $b$):**
   - Nếu $a < b$: chỉ cần không có cạnh $\pi_a \to \pi_t$ với $t \in [a+1, b]$, mọi $t \in [a+1, b]$ thỏa $t-1 \ge l_{\pi_t}$, và $b \le r_{\pi_a}$.
   - $\Delta Cost$ cập nhật trong $O(|a - b|)$ (hoặc tính gộp bằng tổng $O$ và tổng $p^{in}$ trên đoạn giữa trong lúc quét kiểm tra hợp lệ -> chỉ 1 vòng lặp duy nhất).
   - $\Delta G, \Delta E$ đổi ở tối đa 6 cạnh -> $O(1)$.
3. **General Swap $(a, b)$ ($a < b$):**
   - Hữu ích khi hai phần tử bị khóa interval không thể trượt dần qua nhau.
   - Kiểm tra DAG trên đoạn $(a, b)$ và interval của 2 đầu mút; tính $\Delta Cost$ trong $O(b - a)$ bằng tổng $O$ và tổng $p^{in}$ trên đoạn $(a+1 \dots b-1)$.
4. **Block Shift / Or-opt (di chuyển chuỗi kề nhau độ dài $L \in \{2, 3, 4\}$):**
   - Cực kỳ quan trọng để bảo toàn các chuỗi cộng tác $S_{i,j}$ cao đã ghép được khi cần dịch chuyển khối để giảm $Cost$ hoặc né rủi ro $R$.
5. **Segment Reversal (2-opt):**
   - Chỉ áp dụng cho các đoạn $[a, b]$ nhỏ không chứa cạnh DAG nội bộ và vẫn nằm trong interval sau khi đảo ngược.
6. **Ruin & Recreate / Small-Window Exact DP (Nâng cao cho các phiên bản sau):**
   - Khi SA hội tụ cục bộ, chọn 1 cửa sổ $K \in [6, 10]$ phần tử liên tiếp (hoặc 1 nhóm phần tử có interval giao nhau) rồi tối ưu lại bằng Beam Search hoặc Bitmask DP giữ nguyên phần còn lại.

### Các nhóm test đặc thù cần chú ý (Test Families)
Theo đề bài, bộ test cuối gồm nhiều nhóm được thiết kế để từng thành phần đều quan trọng. Thuật toán KHÔNG được thiên lệch cố định vào 1 đại lượng:
- **Family 1 — Gain-dominated ($S$ phân hóa mạnh, $B$ rộng):** Ưu tiên ghép chuỗi $S_{i,j}$ lớn (giống Asymmetric TSP có ràng buộc).
- **Family 2 — Tight Budget ($B$ rất sát $Cost_{\min}$):** Chỉ một vài thứ tự gần Smith's Rule mới hợp lệ; cần Feasibility Repair mạnh và bước đi giảm $Cost$.
- **Family 3 — Risk-dominated ($N$ lớn, $R_{i,j}$ phân hóa mạnh):** Tránh các cạnh có $R_{i,j}$ lớn và cân bằng giữa $S_{i,j}$ với $0.002 R_{i,j}$.
- **Family 4 — Dense DAG / Tight Intervals ($M$ lớn hoặc $r_i - l_i$ hẹp):** Không gian hợp lệ bị phân mảnh, cần Interval Tightening tốt và toán tử Block Shift / Swap.

## 4. Engineering & Time Budget Rules
- **Time budget:** Giới hạn Codeforces là `5.0s`. Đặt ngưỡng dừng cứng trong `solver.hpp` ở **`4.65s`** (kiểm tra đồng hồ định kỳ mỗi 1024 hoặc 2048 bước lặp để không tốn overhead `chrono::now()`).
- **Memory budget:** Dưới 256 MB (thực tế mảng $N \le 500$ chỉ tốn dưới 10–20 MB).
- **Determinism:** Dùng PRNG nhanh (`xoshiro256**` hoặc `splitmix64`) với seed cố định để kết quả benchmark tái lập được hoàn toàn khi so sánh giữa các phiên bản.
- **Self-check nội bộ:** Trước khi trả về `order`, nên giữ một biến `best_valid_order` chỉ cập nhật khi nghiệm mới hợp lệ tuyệt đối (tránh trường hợp SA đang đi vào vùng phạt mà hết giờ).

## 5. Experiment & Benchmarking Protocol
1. Luôn đo điểm bằng chính `tools/local_scorer` của ban tổ chức (không chỉ dựa vào hàm tính điểm tự viết trong `solver.hpp`).
2. Bộ benchmark local cần gồm:
   - `tests/samples/`: 2 sample chính thức.
   - `tests/generated/`: 25–30 test đa dạng các cỡ $N \in [20, 500]$ phủ đủ 4 nhóm test đặc thù ở mục 3, và **mọi test sinh ra đều đảm bảo có sẵn ít nhất 1 hoán vị hợp lệ ẩn (planted valid permutation)**.
3. Mọi lần cải tiến thuật toán phải ghi vào `docs/EXPERIMENTS.md` theo bảng:
   `| Version | Date | Hypothesis / Change | Avg Score | Min Score | Invalid/TLE | Max Time (s) | Decision |`
4. Chỉ giữ thay đổi (và lưu bản sao vào `experiments/archive/solver_vXX.hpp`) khi:
   - Số test `Invalid / TLE = 0`.
   - Tổng điểm / điểm trung bình trên toàn bộ benchmark tăng rõ rệt, và không làm sụt giảm nghiêm trọng trên một nhóm test cụ thể nào.