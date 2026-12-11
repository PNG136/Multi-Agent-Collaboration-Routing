# Project Architecture & Rules — ICPC Huawei 2026 (CF 2291A)

## 1. Core Architecture (3-File Modular Design)
Dự án chia chương trình C++17 thành 3 thành phần tách biệt để nghiên cứu tối ưu thuật toán, sau đó gộp thành 1 file `.cpp` duy nhất khi nộp bài:

- `src/input.hpp`  **[FILE 1 - CỨNG]**: Định nghĩa cấu trúc dữ liệu bài toán và bộ đọc Fast I/O từ `stdin` (Codeforces).
- `src/solver.hpp` **[FILE 2 - ĐỘNG]**: Thuật toán chính. Đây là file DUY NHẤT được phép chỉnh sửa liên tục trong giai đoạn nghiên cứu và tối ưu điểm số.
- `src/output.hpp` **[FILE 3 - CỨNG]**: Xuất kết quả hoán vị ra `stdout` đúng chuẩn Codeforces.
- `src/main.cpp`   **[CỨNG]**: Điểm vào local kết nối 3 file trên (`read_input` -> `solve` -> `write_output`).

## 2. Directory Layout
.
├── AGENTS.md               # Luật dự án và kiến trúc tổng thể
├── docs/
│   ├── PROBLEM.md          # Đề bài gốc chính thức (nguồn chuẩn duy nhất khi cần đối chiếu quy định, biên dữ liệu và ví dụ).
│   ├── IO_SPEC.md          # Đặc tả cứng cho File 1 (input) & File 3 (output)
│   ├── ALGO_SPEC.md        # Đặc tả bài toán & hàm điểm (sẽ tạo ở bước sau)
│   └── EXPERIMENTS.md      # Nhật ký tối ưu thuật toán (sẽ tạo ở bước sau)
├── src/
│   ├── input.hpp           # File 1 (LOCKED sau khi nghiệm thu)
│   ├── solver.hpp          # File 2 (vùng nghiên cứu chính)
│   ├── output.hpp          # File 3 (LOCKED sau khi nghiệm thu)
│   └── main.cpp            # Entry point chạy local
├── scripts/
│   └── bounds/                 # Bộ đo trần độc lập (tính UB, đo trần thuật toán, sinh PDF)
└── reports/
    └── bounds/
        ├── 2026-12-08_baseline_bounds.pdf
        ├── 2026-12-08_baseline_bounds.json
        └── figures/            # Biểu đồ trích xuất (PNG/PDF vector) dùng để nhúng vào báo cáo                # Các script hỗ trợ (benchmark, test gen, bundle nộp bài)
    └── cf_logs/
        ├── sub_v01_857.241.txt      # Dán nguyên văn log 25 dòng từ Codeforces
        ├── sub_v02_874.314.txt
        └── cf_analysis.json        # Dữ liệu tổng hợp lịch sử các lần nộp                 # Kho lưu trữ PDF & JSON đối chiếu theo từng phiên bản
        
├── tools/                  # Chứa local_scorer.cpp từ ban tổ chức
├── tests/                  # Chứa sample tests và generated tests
├── experiments/archive/    # Lưu các bản solver.hpp đạt kỷ lục điểm
└── submit/                 # Chứa file .cpp duy nhất đã gộp để nộp Codeforces

## 3. Synchronization & Bundling Rules
Để quá trình gộp 3 file (input.hpp + solver.hpp + output.hpp) thành 1 file nộp bài không bao giờ phát sinh xung đột:

- Chỉ dùng thư viện chuẩn C++17 tương thích GNU G++17 7.3.0 (cấm tính năng C++20 như std::ranges, std::span, std::bit_cast).

- Mỗi file .hpp phải dùng #pragma once, tự khai báo đầy đủ #include <...> chuẩn mà nó sử dụng.

- TUYỆT ĐỐI KHÔNG dùng using namespace std; ở phạm vi toàn cục trong bất kỳ file .hpp nào.

- Các hàm/biến nội bộ trong mỗi file .hpp phải đặt trong namespace riêng (io_detail, solver_detail, out_detail) để tránh trùng tên khi gộp.

- Không in bất kỳ log hay ký tự thừa nào ra stdout ngoài src/output.hpp. Mọi log debug phải ghi ra stderr và bọc trong #ifdef LOCAL.

## 4. Immutability Policy (Chính sách khóa file)
- Sau khi src/input.hpp và src/output.hpp đã qua bước nghiệm thu, đánh dấu chúng là LOCKED.

- Trong toàn bộ quá trình nghiên cứu thuật toán về sau, TUYỆT ĐỐI KHÔNG sửa src/input.hpp, src/output.hpp, hay chữ ký hàm giao tiếp của chúng trừ khi có yêu cầu tường minh từ người dùng.

## 5. Collaborative Research Gate (BẮT BUỘC TỪ BƯỚC 3)
1. **Cấm tự ý code `src/solver.hpp`:** Ở mọi chu kỳ nghiên cứu, `src/solver.hpp` ở trạng thái **CHỈ ĐỌC (READ-ONLY)** cho đến khi người dùng xác nhận duyệt phương án bằng lệnh tường minh (ví dụ: `DUYỆT vXX` hoặc `APPROVE vXX`).
2. **Tuân thủ quy trình trong `docs/RESEARCH_PROTOCOL.md`:** Trước khi xin duyệt, AI phải hoàn thành phân tích bài toán/dữ liệu, thảo luận phản biện cùng người dùng và lập bản đề xuất tại `docs/research/proposal_vXX.md`.
3. **Vùng thăm dò cho phép (Sandbox):** Trong quá trình nghiên cứu, AI ĐƯỢC PHÉP viết các script phân tích dữ liệu, đo cận trên lý thuyết hoặc mô phỏng nhỏ trong `scripts/analysis/` để kiểm chứng giả thuyết bằng số liệu thực tế, nhưng tuyệt đối không thay đổi mã nguồn chính trong `src/`.
4. **Chỉ triển khai đúng những gì đã duyệt:** Sau khi nhận lệnh duyệt, chỉ cài đặt đúng kiến trúc và tham số đã thống nhất trong `proposal_vXX.md`, không tự ý thêm cơ chế ngoài phạm vi thảo luận.
5. Bộ đo trần đặt trong scripts/bounds/ là công cụ chẩn đoán độc lập; được phép đọc tests/, chạy file thực thi đã biên dịch của src/main.cpp (chỉ đọc) và xuất báo cáo vào reports/bounds/, tuyệt đối không chỉnh sửa src/.
6. **Codeforces Source Size Limit (Tối đa 65,535 ký tự / bytes):**
   - File nộp bài cuối cùng `submit/solution.cpp` BẮT BUỘC có dung lượng **$\le 65{,}535$ bytes** (khuyến nghị giữ ngưỡng an toàn **$\le 60{,}000$ bytes** để luôn có dư địa).
   - Trong `src/solver.hpp`: viết code gọn, tránh lặp logic, xóa bỏ hoàn toàn mã thử nghiệm đã loại (dead code), và không nhúng mảng hằng/bảng tra kích thước lớn.
   - `scripts/bundle.py` phải tự động kiểm tra kích thước file sau khi gộp:
     - Loại bỏ toàn bộ khối `#ifdef LOCAL ... #endif` và comment thừa (nếu cần) khi đóng gói bản nộp, nhưng giữ nguyên mã gốc trong `src/` sạch đẹp để đọc.
     - In báo cáo dung lượng thực tế (`bytes / 65535`, phần trăm sử dụng) sau mỗi lần chạy.
     - Trả về mã lỗi (exit code khác 0) nếu `submit/solution.cpp` vượt quá `65,535` bytes để chặn nộp nhầm.
## 7. Append-Only History Policy (CẤM XÓA / GHI ĐÈ LỊCH SỬ)
1. Các thư mục sau là vùng **CHỈ THÊM MỚI (APPEND-ONLY)**:
   - `experiments/archive/` (lưu `solver_vXX.hpp`)
   - `submit/history/` (lưu `solution_vXX.cpp` khớp chính xác bản đã nộp Codeforces)
   - `reports/cf_logs/` (lưu `vXX_cf.txt` và `vXX_meta.json`)
   - `reports/bounds/` (lưu báo cáo PDF/JSON từng mốc)
2. **TUYỆT ĐỐI CẤM** dùng lệnh xóa (`rm`, `del`, `Remove-Item`), đổi tên, hoặc ghi đè bất kỳ file nào đã tồn tại trong 4 thư mục trên.
3. **Quy trình bắt buộc khi tạo phiên bản mới `v(N+1)`:**
   - Trước khi chỉnh sửa `src/solver.hpp`, phải đảm bảo bản hiện tại `vN` đã được sao lưu nguyên trạng vào `experiments/archive/solver_vN.hpp`.
   - Khi chạy `scripts/bundle.py --version vXX`, script phải tự động xuất đồng thời 2 bản:
     - `submit/history/solution_vXX.cpp` (báo lỗi và dừng nếu file `vXX` đã tồn tại — chống ghi đè nhầm).
     - `submit/solution.cpp` (bản mới nhất để tiện chọn nộp trên Codeforces).
4. Mọi phiên bản đã nộp lên Codeforces phải được ghi 1 dòng mô tả thay đổi thuật toán vào `reports/cf_logs/versions.md` để liên kết giữa **thay đổi thuật toán $\leftrightarrow$ biến thiên điểm trên 25 test**.