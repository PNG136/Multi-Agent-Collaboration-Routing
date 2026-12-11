# Collaborative Research Protocol & Confidence Gate

## 1. Chu trình nghiên cứu 4 giai đoạn (cho mỗi phiên bản `vXX`)

### Giai đoạn A — Khảo sát & Chẩn đoán (Diagnosis)
- Phân tích cấu trúc toán học từ `docs/PROBLEM.md`, `docs/ALGO_SPEC.md` và đặc tính thực tế của bộ test trong `tests/`.
- Nếu đã có phiên bản trước (`v(XX-1)`), phân tích bảng điểm `docs/EXPERIMENTS.md` theo từng nhóm test để chỉ ra đúng nút thắt (nút thắt về tính hợp lệ, về $G$, về $Cost$, về $E$, hay về tốc độ hội tụ).
- Được phép chạy script đọc dữ liệu trong `scripts/analysis/` để lấy bằng chứng định lượng (ví dụ: độ chặt của $B$ so với $Cost_{\text{Smith}}$, độ dày DAG, tỷ lệ khoảng $[l_i, r_i]$ bị thu hẹp sau Domain Propagation).

### Giai đoạn B — Thảo luận & Phản biện (Co-Design Debate)
- AI đề xuất **2 đến 3 hướng tiếp cận** khác nhau kèm ưu/nhược điểm rõ ràng thay vì chỉ đưa 1 phương án duy nhất.
- Người dùng và AI trao đổi, đặt câu hỏi phản biện, loại bỏ điểm yếu, ghép ý tưởng và tinh chỉnh chi tiết toán học/cấu trúc dữ liệu.
- **Tuyệt đối không sửa `src/solver.hpp` trong giai đoạn này.**

### Giai đoạn C — Chốt đề xuất & Kiểm tra Ngưỡng Tin Cậy (Confidence Gate)
Khi hai bên thống nhất hướng đi, AI tổng hợp thành file `docs/research/proposal_vXX.md` và tự chấm điểm dựa trên **5 tiêu chí ngưỡng tin cậy** dưới đây. Một đề xuất chỉ đạt ngưỡng xin duyệt khi cả 5 tiêu chí đều **ĐẠT (PASS)**:

| # | Tiêu chí tin cậy | Yêu cầu bắt buộc để ĐẠT |
|---|---|---|
| 1 | **Đảm bảo tính hợp lệ (Feasibility)** | Chỉ rõ cơ chế giữ hoặc khôi phục 100% ràng buộc (hoán vị, DAG, $[l_i, r_i]$, $Cost \le B$), bao gồm các trường hợp biên ($N=1$, $U=0$, ngân sách cực chặt, khoảng $[l_i, r_i]$ cố định). |
| 2 | **Chứng minh độ phức tạp & Quỹ thời gian** | Phân tích tường minh độ phức tạp tính $\Delta G, \Delta E, \Delta Cost$ và kiểm tra hợp lệ của từng toán tử; ước lượng số vòng lặp/giây trên $N=500$ để đảm bảo hiệu quả trong `4.65s` và bộ nhớ $\ll 256\text{ MB}$. |
| 3 | **An toàn số học & Kỹ thuật** | Chứng minh không tràn số (`int64_t` vs `double`), không sai số cộng dồn (drift) khi cập nhật $\Delta$ hàng triệu lần (có cơ chế tính lại hoặc kiểm chứng cuối), tương thích chặt GNU G++17 7.3.0. |
| 4 | **Cân bằng đa nhóm test** | Chỉ rõ tác động của thuật toán lên đủ 4 nhóm test (Gain-dominated, Tight Budget, Risk-dominated, Dense DAG / Tight Intervals) — không cải thiện nhóm này bằng cách phá hỏng nhóm khác. |
| 5 | **Tiêu chí nghiệm thu định lượng** | Đặt trước mốc kỳ vọng cụ thể (tỷ lệ hợp lệ, mức tăng điểm trung bình/từng nhóm, thời gian chạy tối đa) để sau khi chạy `benchmark.py` có căn cứ quyết định GIỮ hay BỎ. |

### Giai đoạn D — Lệnh duyệt, Triển khai & Hậu kiểm (Approve -> Build -> Review)
- Chỉ khi người dùng gửi lệnh **`DUYỆT vXX`**, AI mới tiến hành xây dựng/cập nhật `src/solver.hpp`.
- Sau khi triển khai: biên dịch sạch, chạy `scripts/benchmark.py`, kiểm tra 0 lỗi/invalid/TLE, cập nhật `docs/EXPERIMENTS.md`, lưu `experiments/archive/solver_vXX.hpp` nếu đạt tiêu chí nghiệm thu, và viết mục **Kết quả thực tế vs. Dự đoán** vào cuối `docs/research/proposal_vXX.md` làm đầu vào cho chu kỳ kế tiếp.

---

## 2. Mẫu cấu trúc bắt buộc của `docs/research/proposal_vXX.md`

```markdown
# Research Proposal vXX — <Tên của gọn ngắn tưởng ý>

- **Status:** DRAFT / READY FOR REVIEW / APPROVED / COMPLETED / REJECTED
- **Base version:** (ví dụ: `none` hoặc `v01`)

## 1. Chẩn đoán vấn đề & Động lực
(Dẫn số liệu từ phân tích bộ test hoặc điểm yếu của phiên bản trước.)

## 2. Thiết kế thuật toán chi tiết
- **Cấu trúc dữ liệu & Tiền xử lý:**
- **Cơ chế đảm bảo hợp lệ (Phase 1):**
- **Chiến lược tối ưu & Tập toán tử (Phase 2):**
- **Công thức cập nhật $\Delta$ nhanh & Chống trôi sai số:**
- **Quản lý thời gian & Lịch trình nhiệt độ / Restart:**

## 3. Phân tích rủi ro & Trường hợp biên
(Liệt kê ít nhất 3 rủi ro dễ gây bug hoặc 0 điểm và cách phòng vệ.)

## 4. Tự kiểm tra Ngưỡng Tin Cậy (5/5 Criteria)
- [ ] 1. Feasibility: ...
- [ ] 2. Complexity & Time Budget: ...
- [ ] 3. Numerical & C++17 Safety: **An toàn số học, C++17 & Giới hạn kích thước** | Chứng minh không tràn số (`int64_t` vs `double`), không sai số cộng dồn (drift) khi cập nhật $\Delta$, tương thích chặt GNU G++17 7.3.0, và ước lượng kích thước mã nguồn sau khi gộp `submit/solution.cpp` nằm an toàn dưới **65,535 bytes**. |
- [ ] 4. Multi-Family Balance: ...
- [ ] 5. Quantitative Acceptance Criteria: ...

## 5. Kết quả thực nghiệm (Điền sau khi được duyệt và chạy benchmark)
- So sánh với dự đoán ban đầu:
- Bài học rút ra cho vòng sau:

