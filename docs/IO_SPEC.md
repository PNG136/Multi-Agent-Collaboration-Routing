# I/O Specification & Interface Contract (CF 2291A)

## 1. Input Format (Codeforces `stdin`)
Một bộ test chứa đúng 1 instance. Các token phân tách bởi ASCII whitespace (space, tab, newline); **parser tuyệt đối không được phụ thuộc vào cấu trúc xuống dòng**.

1. **Dòng đầu**: 3 số nguyên `N`, `L0`, `B`
   - `1 <= N <= 500`
   - `1 <= L0 <= 200,000`
   - `1 <= B <= 10^15`
2. **N cụm thông số agent** (từ agent `1` đến `N`), mỗi cụm gồm 4 giá trị:
   - `Q_i`: số thực (`0 <= Q_i <= 100`)
   - `O_i`: số nguyên (`0 <= O_i <= 50,000`)
   - `p_in_i`: số nguyên (`1 <= p_in_i <= 10,000`)
   - `p_out_i`: số nguyên (`1 <= p_out_i <= 10,000`)
3. **Ma trận cộng tác `S`** (`N x N` số thực): `S[i][j]` với `0 <= S[i][j] <= 100`, `S[i][i] = 0`, không đối xứng.
4. **Ma trận rủi ro `R`** (`N x N` số thực): `R[i][j]` với `0 <= R[i][j] <= 1`, `R[i][i] = 0`, không đối xứng.
5. **Ràng buộc thứ tự (Precedence DAG)**:
   - Số nguyên `M` (`0 <= M <= 5,000`)
   - `M` cặp số nguyên `(u, v)` với `1 <= u, v <= N`, `u != v`, đồ thị không chu trình, các cạnh phân biệt.
6. **Khoảng vị trí cho phép**:
   - `N` cặp số nguyên `(l_i, r_i)` với `1 <= l_i <= r_i <= N` cho từng agent `1..N`.

### Quy cách số thực trong Input
- Gồm 1 đến 3 chữ số trước dấu chấm thập phân (tùy chọn).
- Nếu có dấu chấm `.`, sau dấu chấm có 1 đến 3 chữ số.
- Không có dấu `+`/`-`, không có ký hiệu khoa học (`1e-3`), không có `NaN`/`inf`.
- Ở kích thước lớn nhất (`N = 500`), hai ma trận chứa tới **500,000 số thực** -> **bắt buộc dùng Buffered Fast Input (`fread`)** để thời gian đọc dưới 20ms, nhường tối đa quỹ thời gian 5.0s cho thuật toán.

## 2. Output Format (Codeforces `stdout`)
- In đúng `N` số nguyên thập phân `pi_1 pi_2 ... pi_N`, là hoán vị của `1..N`.
- Phân tách bởi dấu cách, kết thúc bằng 1 ký tự xuống dòng `\n`.
- Không có dấu, tối đa 10 chữ số mỗi số.
- Tuyệt đối không in điểm số, cảnh báo hay bất kỳ thông tin thừa nào ra `stdout`.
- Khuyến nghị dùng buffered output (`fwrite` hoặc gom chuỗi trước khi in) cho gọn và sạch.

## 3. Data Structure & Interface Contract (Giao ước cứng với `solver.hpp`)

### Trong `src/input.hpp`:
1. Định nghĩa `struct ProblemData` lưu trữ dữ liệu **đánh chỉ số 1-based (`1..N`)** để khớp trực tiếp với đề bài và tránh lỗi lệch chỉ số:
   - `int N`
   - `int64_t L0, B`
   - `std::vector<double> Q` (kích thước `N + 1`)
   - `std::vector<int64_t> O, p_in, p_out` (kích thước `N + 1`)
   - `std::vector<double> S, R` (ma trận trải phẳng 1D kích thước `(N + 1) * (N + 1)` để tối ưu cache khi chạy tìm kiếm cục bộ)
   - Hàm truy cập inline tiện lợi trên `ProblemData`: `get_S(int i, int j)` và `get_R(int i, int j)`
   - `int M`
   - `std::vector<std::pair<int, int>> edges` (kích thước `M`)
   - `std::vector<int> l, r` (kích thước `N + 1`)
2. Cung cấp hàm công khai duy nhất:
   - `inline ProblemData read_input()`

### Trong `src/output.hpp`:
1. Cung cấp hàm công khai duy nhất:
   - `inline void write_output(const std::vector<int>& order)`

### Trong `src/solver.hpp` (chữ ký cố định để đồng bộ):
1. Cung cấp hàm công khai duy nhất:
   - `inline std::vector<int> solve(const ProblemData& data)`
   (Trả về vector kích thước `N` chứa hoán vị `1..N`.)

## 4. Verification Requirements (Nghiệm thu File 1 & File 3)
Trước khi khóa File 1 và File 3, phải kiểm chứng:
1. Biên dịch sạch không warning với `g++ -O2 -std=c++17 -Wall -Wextra -Werror`.
2. Đọc chính xác tuyệt đối toàn bộ giá trị (số nguyên 64-bit, số thực có và không có dấu chấm, ma trận `S` và `R`, `edges`, `l/r`) trên cả trường hợp input xuống dòng bất thường (nhiều dấu cách, gộp 1 dòng, tab).
3. Test benchmark thời gian đọc trên 1 trường hợp giả lập tối đa `N = 500, M = 5000` (500,000 số thực): thời gian đọc phải dưới **50 ms** và bộ nhớ tiêu thụ rất nhỏ (vài MB).