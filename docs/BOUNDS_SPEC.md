# Theoretical Upper-Bound & Algorithm Ceiling Suite Specification (CF 2291A)

> **Mục đích:** Xây dựng hệ thống đo lường song song **Trần lý thuyết bài toán** ($\text{UB}_{\text{bài toán}}$) và **Trần hội tụ của thuật toán** ($\text{Ceiling}_{\text{algo}}$), đồng thời xuất báo cáo PDF chuyên nghiệp kèm đầy đủ chứng minh toán học, bảng số liệu và biểu đồ để lưu trữ và phân tích lại.

## 1. Hai chế độ vận hành bắt buộc

Hệ thống đặt trong `scripts/bounds/` cần hỗ trợ chạy qua dòng lệnh với 2 chế độ:

1. **Mode 1 — Problem Ceiling Only (`--mode problem`):**
   - Chỉ cần bộ test trong `tests/samples/` và `tests/generated/` (chưa cần `solver.hpp` hoàn chỉnh).
   - Tính $\text{UB}_1$, $\text{UB}_2$, $\text{UB}_3$, $\text{UB}_{\text{tight}} = \min(\text{UB}_2, \text{UB}_3)$, số lượng chu trình con (subtours) của lời giải gán, độ thu hẹp khoảng $[l_i, r_i]$, và khoảng cách $C_{\text{LB}} / B$ cho từng test.
   - Mục tiêu: Hiểu giới hạn trần thực sự của từng nhóm test trước khi thiết kế thuật toán `v01`.

2. **Mode 2 — Full Diagnosis & Algorithm Ceiling (`--mode full --version vXX`):**
   - Thực thi thêm trên bản biên dịch hiện tại của `src/solver.hpp` (ở mốc chuẩn `4.65s`, và tùy chọn `--stress-time 30` hoặc nhiều seed để ước lượng trần hội tụ $P_{\infty}$ của kiến trúc hiện tại).
   - Tính thêm `Gap (%) = Score / UB_tight`, phân rã 3 thành phần mất điểm ($\text{Gap}_G$, $\text{Gap}_{Cost}$, $\text{Gap}_E$), và đưa ra khuyến nghị tự động (tối ưu tiếp hay đổi kiến trúc thuật toán).

## 2. Hệ thống toán học bắt buộc chứng minh và tính toán

Mọi báo cáo PDF xuất ra phải chứa đầy đủ 4 định lý/chứng minh toán học dưới đây (trình bày dạng chuẩn học thuật) và áp dụng đúng công thức đó trong mã tính toán:

### 2.1. Tiền xử lý & Tập cạnh chuyển tiếp trực tiếp hợp lệ $\mathcal{A}$
- Tính đóng bắc cầu DAG (`anc[u]`, `desc[u]`) và lặp Domain Propagation đến điểm bất động:
  - $l_v \leftarrow \max(l_v, l_u + 1, |\text{anc}[v]| + 1)$
  - $r_u \leftarrow \min(r_u, r_v - 1, N - |\text{desc}[u]|)$
- Một cặp có thứ tự $(i, j)$ chỉ có thể đứng liên tiếp $(\pi_k = i, \pi_{k+1} = j)$ nếu thỏa đồng thời 4 điều kiện:
  1. $i \ne j$.
  2. $j \notin \text{anc}[i]$.
  3. $\text{desc}[i] \cap \text{anc}[j] = \emptyset$ (không có đỉnh trung gian bị kẹp giữa $i$ và $j$).
  4. $\max(l_i + 1, l_j) \le \min(r_i + 1, r_j)$.
- Đỉnh giả $0$: cho phép cạnh $0 \to j$ khi và chỉ khi $l_j = 1$; cho phép cạnh $i \to 0$ khi và chỉ khi $r_i = N$ (trọng số bằng $0$).

### 2.2. Định lý 1 — Cận dưới chặt của chi phí $C_{\text{LB}}$
Khai triển $Cost(\pi) = C_{\text{const}} + \sum_{1 \le h < k \le N} O_{\pi_h} p_{\pi_k}^{in}$.
Vì mọi cặp không thứ tự $\{u, v\}$ xuất hiện đúng 1 lần theo chiều $u \prec v$ hoặc $v \prec u$:
- Nếu $u \in \text{anc}[v]$ hoặc $r_u < l_v$ (ép $u \prec v$): đóng góp cố định $O_u p_v^{in}$.
- Nếu $\{u, v\}$ tự do: đóng góp ít nhất $\min(O_u p_v^{in}, O_v p_u^{in})$.
Suy ra mọi hoán vị hợp lệ $\pi$ thỏa:
$$Cost(\pi) \ge C_{\text{LB}} = C_{\text{const}} + \sum_{\text{ép } u \prec v} O_u p_v^{in} + \sum_{\text{tự do } \{u,v\}} \min(O_u p_v^{in}, O_v p_u^{in})$$

### 2.3. Định lý 2 — Trần nhanh $\text{UB}_1$ ($O(N^2)$) và Trần tách rời $\text{UB}_2$ ($O(N^3)$)
- **$\text{UB}_1$:** Lấy cận bậc vào/bậc ra cực đại trên $\mathcal{A}$ để thu $G_{\text{UB}}^{(1)}$ và $E_{\text{LB}}^{(1)}$.
- **$\text{UB}_2$:** Giải Bài toán Gán (Linear Sum Assignment) trên ma trận $(N+1) \times (N+1)$ hợp lệ cho cực đại $S_{i,j}$ (ra $G_{\text{UB}}^{\text{AP}}$) và cực tiểu $R_{i,j}$ (ra $E_{\text{LB}}^{\text{AP}}$):
  $$\text{UB}_2 = 100 \cdot \text{Qual}(G_{\text{UB}}^{\text{AP}}) \cdot e^{-C_{\text{LB}}/B} \cdot e^{-0.002 E_{\text{LB}}^{\text{AP}}}$$
  (với $\text{Qual}(G) = 1$ nếu $U = 0$, ngược lại $\frac{Q + G}{U}$).

### 2.4. Định lý 3 — Trần gộp chặt cả 3 mục tiêu $\text{UB}_3$ ($O(N^3)$)
1. Vì $\ln(x)$ lõm trên $(0, \infty)$, với mọi $x_0 > 0$: $\ln(Q + G) \le \ln(x_0) - 1 + \frac{Q}{x_0} + \frac{G}{x_0}$.
2. Do $N-1$ cặp liên tiếp $(\pi_k, \pi_{k+1})$ là các cặp không thứ tự **đôi một phân biệt**, phần chi phí đội thêm khi đi qua cạnh $(i, j)$ tự do:
   $$\Delta c(i, j) = \begin{cases} 0 & \text{nếu } i \prec j \text{ bị ép} \\ \max(0, O_i p_j^{in} - O_j p_i^{in}) & \text{nếu } \{i, j\} \text{ tự do} \end{cases}$$
   không bao giờ bị đếm trùng, đảm bảo $Cost(\pi) \ge C_{\text{LB}} + \sum_{k=1}^{N-1} \Delta c(\pi_k, \pi_{k+1})$.
3. Giải Bài toán Gán cực đại trên trọng số $W(i, j) = \frac{S_{i,j}}{x_0} - 0.002 R_{i,j} - \frac{\Delta c(i, j)}{B}$ ra giá trị $M(x_0)$:
   $$\text{UB}_3(x_0) = \frac{100}{U} \cdot \exp\left(\ln(x_0) - 1 + \frac{Q}{x_0} - \frac{C_{\text{LB}}}{B} + M(x_0)\right)$$
4. Tối ưu $x_0 \in [Q + \varepsilon, Q + G_{\text{UB}}^{\text{AP}}]$ bằng tìm kiếm tam phân (12–15 bước) hoặc tìm kiếm lưới + tinh chỉnh để lấy $\text{UB}_3 = \min_{x_0} \text{UB}_3(x_0)$ và $\text{UB}_{\text{tight}} = \min(\text{UB}_2, \text{UB}_3)$.

### 2.5. Định lý 4 — Phân rã khoảng trống điểm (Log-Gap Decomposition)
Khi có nghiệm hợp lệ $\pi$ từ `solver.hpp`, phân rã chính xác tỷ số điểm so với $\text{UB}_2$:
$$\ln\frac{\text{UB}_2}{Points(\pi)} = \underbrace{\ln\frac{Q + G_{\text{UB}}^{\text{AP}}}{Q + G(\pi)}}_{\text{Gap}_G} + \underbrace{\frac{Cost(\pi) - C_{\text{LB}}}{B}}_{\text{Gap}_{Cost}} + \underbrace{0.002\big(E(\pi) - E_{\text{LB}}^{\text{AP}}\big)}_{\text{Gap}_E}$$
Cũng đếm số **chu trình con (subtours)** trong phép gán tối ưu của $\text{UB}_3$ để đánh giá độ chặt của trần (subtours ít = trần rất sát nghiệm tối ưu thật $P^*$).

## 3. Quy chuẩn xuất báo cáo PDF & Lưu trữ

### 3.1. Công cụ biên dịch PDF
- Ưu tiên biên soạn bằng **LaTeX** (`xelatex` hoặc `pdflatex` hỗ trợ UTF-8 tiếng Việt sạch, công thức toán chuẩn vector, bảng `booktabs` tự động ngắt trang bằng `longtable`, nhúng đồ thị từ `matplotlib` dưới dạng PDF/PNG độ phân giải 300 DPI).
- Tự động phát hiện trình biên dịch LaTeX có sẵn trên máy; nếu máy không có sẵn LaTeX trong `PATH`, tự động chuyển sang fallback Python (ví dụ `weasyprint` hoặc `reportlab`) nhưng vẫn giữ nguyên cấu trúc báo cáo.
- Lưu song song tại `reports/bounds/`:
  - `<YYYYMMDD_HHMM>_<tag>.pdf`: Báo cáo hoàn chỉnh để đọc và lưu trữ.
  - `<YYYYMMDD_HHMM>_<tag>.json`: Dữ liệu số chi tiết để các lần chạy sau có thể vẽ biểu đồ so sánh tiến độ giữa các phiên bản (`v01` -> `v02` -> ...).
  - Giữ lại nguồn `.tex` (trong thư mục phụ `reports/bounds/tex_src/`) nếu cần tra cứu lại.

### 3.2. Bố cục bắt buộc của mỗi file PDF báo cáo
1. **Trang đầu — Tóm tắt điều hành (Executive Summary):**
   - Thông tin phiên chạy (ngày giờ, phiên bản `solver.hpp`, số lượng test, cấu hình thời gian).
   - Bảng KPI tổng hợp: Tổng điểm đạt được (nếu ở Mode 2), Tổng $\text{UB}_{\text{tight}}$, Tỷ lệ đạt trần (`%`), Ước lượng quy đổi tương ứng trên thang **25 test Codeforces**, và **Kết luận định hướng** (nên tối ưu tốc độ/tham số hay đổi kiến trúc thuật toán).
2. **Phần 1 — Cơ sở toán học & Chứng minh ngưỡng trần:**
   - Trình bày đầy đủ, mạch lạc 4 định lý ở Mục 2 dưới dạng khung `Theorem / Proof` để người đọc có thể kiểm tra lại lập luận toán học bất kỳ lúc nào.
3. **Phần 2 — Kết quả tính toán chi tiết theo từng test & từng nhóm test:**
   - Bảng tổng hợp theo từng nhóm (Samples, Gain-dominated, Tight Budget, Risk-dominated, Dense DAG / Tight Intervals, Mixed).
   - Bảng chi tiết từng test (`Test ID`, `N`, `M`, `C_LB/B`, `UB1`, `UB2`, `UB3`, `UB_tight`, `Subtours`, và ở Mode 2 thêm `Score`, `Ratio%`, `Gap_G`, `Gap_Cost`, `Gap_E`).
4. **Phần 3 — Phân tích trực quan (Biểu đồ):**
   - Biểu đồ 1: So sánh `UB1` vs `UB2` vs `UB3` (và `Score` ở Mode 2) theo từng nhóm test.
   - Biểu đồ 2: Biểu đồ cột chồng (Stacked Bar) phân rã tỷ trọng 3 nguồn mất điểm $\text{Gap}_G / \text{Gap}_{Cost} / \text{Gap}_E$ (Mode 2) hoặc phân bố độ chặt ngân sách $C_{\text{LB}}/B$ & tỷ lệ cạnh bị loại sau tiền xử lý (Mode 1).
   - Biểu đồ 3 (khi bật stress-test): Đường cong hội tụ điểm theo thời gian (`0.5s`, `1.5s`, `4.65s`, `15s`, `30s`) để nhìn trực quan trần hội tụ $P_{\infty}$ của thuật toán.
5. **Phần 4 — Chẩn đoán & Đề xuất hành động cho vòng nghiên cứu tiếp theo:**
   - Ánh xạ tự động số liệu đo được sang Ma trận ra quyết định (nhóm test nào còn dư địa lớn nhất, nguyên nhân do $G$, $Cost$, $E$ hay do bị kẹt cục bộ).

## 4. Tiêu chí nghiệm thu (Bắt buộc kiểm tra tự động)
1. **Bất biến toán học (Zero Violation):** Trên mọi test có nghiệm hợp lệ biết trước (bao gồm Sample 1 đạt `14.07149`, Sample 2 đạt `0.18363`, và nghiệm planted của 25 test local), hệ thống PHẢI tự động assert:
   - $C_{\text{LB}} \le Cost(\pi) \le B$
   - $Points(\pi) \le \text{UB}_{\text{tight}} + 10^{-7}$
   - $\text{UB}_{\text{tight}} \le \text{UB}_2 \le \text{UB}_1 + 10^{-7} \le 100 + 10^{-7}$
2. **Hiệu năng:** Thời gian tính đủ 3 tầng trần ($\text{UB}_1, \text{UB}_2, \text{UB}_3$) cho 1 test $N = 500$ không quá vài giây bằng Python (`scipy` + `numpy`).
3. **Chất lượng PDF:** Biên dịch sạch không lỗi, không vỡ bảng tràn lề, không lỗi font tiếng Việt, nhúng đầy đủ công thức toán và biểu đồ rõ nét.