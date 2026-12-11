#pragma once

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <utility>
#include <vector>

struct ProblemData {
    int N = 0;
    int64_t L0 = 0;
    int64_t B = 0;
    std::vector<double> Q;
    std::vector<int64_t> O;
    std::vector<int64_t> p_in;
    std::vector<int64_t> p_out;
    std::vector<double> S;
    std::vector<double> R;
    int M = 0;
    std::vector<std::pair<int, int>> edges;
    std::vector<int> l;
    std::vector<int> r;

    inline double get_S(int i, int j) const noexcept {
        return S[static_cast<std::size_t>(i * (N + 1) + j)];
    }

    inline double get_R(int i, int j) const noexcept {
        return R[static_cast<std::size_t>(i * (N + 1) + j)];
    }
};

namespace io_detail {

class FastScanner {
public:
    static constexpr std::size_t BUF_SIZE = 1U << 18; // 256 KB buffer

    FastScanner() : buf_(BUF_SIZE), pos_(0), len_(0) {}

    inline int64_t read_int64() {
        int c = next_char();
        while (c != EOF && c <= ' ') {
            c = next_char();
        }
        bool neg = false;
        if (c == '-') {
            neg = true;
            c = next_char();
        }
        uint64_t val = 0;
        while (c >= '0' && c <= '9') {
            val = val * 10U + static_cast<uint64_t>(c - '0');
            c = next_char();
        }
        return neg ? -static_cast<int64_t>(val) : static_cast<int64_t>(val);
    }

    inline int read_int() {
        return static_cast<int>(read_int64());
    }

    inline double read_double() {
        int c = next_char();
        while (c != EOF && c <= ' ') {
            c = next_char();
        }
        uint64_t val = 0;
        while (c >= '0' && c <= '9') {
            val = val * 10U + static_cast<uint64_t>(c - '0');
            c = next_char();
        }
        if (c == '.') {
            c = next_char();
            uint64_t div = 1;
            while (c >= '0' && c <= '9') {
                val = val * 10U + static_cast<uint64_t>(c - '0');
                div *= 10U;
                c = next_char();
            }
            return static_cast<double>(val) / static_cast<double>(div);
        }
        return static_cast<double>(val);
    }

private:
    std::vector<char> buf_;
    std::size_t pos_;
    std::size_t len_;

    inline int next_char() {
        if (pos_ >= len_) {
            len_ = std::fread(buf_.data(), 1, BUF_SIZE, stdin);
            pos_ = 0;
            if (len_ == 0) {
                return EOF;
            }
        }
        return static_cast<unsigned char>(buf_[pos_++]);
    }
};

} // namespace io_detail

inline ProblemData read_input() {
    io_detail::FastScanner scanner;
    ProblemData data;

    data.N = scanner.read_int();
    data.L0 = scanner.read_int64();
    data.B = scanner.read_int64();

    const int stride = data.N + 1;
    const std::size_t sz = static_cast<std::size_t>(stride);

    data.Q.assign(sz, 0.0);
    data.O.assign(sz, 0);
    data.p_in.assign(sz, 0);
    data.p_out.assign(sz, 0);
    data.S.assign(sz * sz, 0.0);
    data.R.assign(sz * sz, 0.0);
    data.l.assign(sz, 0);
    data.r.assign(sz, 0);

    for (int i = 1; i <= data.N; ++i) {
        const std::size_t idx = static_cast<std::size_t>(i);
        data.Q[idx] = scanner.read_double();
        data.O[idx] = scanner.read_int64();
        data.p_in[idx] = scanner.read_int64();
        data.p_out[idx] = scanner.read_int64();
    }

    for (int i = 1; i <= data.N; ++i) {
        const int row_offset = i * stride;
        for (int j = 1; j <= data.N; ++j) {
            data.S[static_cast<std::size_t>(row_offset + j)] = scanner.read_double();
        }
    }

    for (int i = 1; i <= data.N; ++i) {
        const int row_offset = i * stride;
        for (int j = 1; j <= data.N; ++j) {
            data.R[static_cast<std::size_t>(row_offset + j)] = scanner.read_double();
        }
    }

    data.M = scanner.read_int();
    data.edges.resize(static_cast<std::size_t>(data.M));
    for (int k = 0; k < data.M; ++k) {
        const int u = scanner.read_int();
        const int v = scanner.read_int();
        data.edges[static_cast<std::size_t>(k)] = {u, v};
    }

    for (int i = 1; i <= data.N; ++i) {
        const std::size_t idx = static_cast<std::size_t>(i);
        data.l[idx] = scanner.read_int();
        data.r[idx] = scanner.read_int();
    }

    return data;
}
