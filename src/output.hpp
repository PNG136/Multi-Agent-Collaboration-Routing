#pragma once

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

namespace out_detail {

inline void append_int(std::string& out, int v) {
    if (v == 0) {
        out.push_back('0');
        return;
    }
    uint32_t u = 0;
    if (v < 0) {
        out.push_back('-');
        u = static_cast<uint32_t>(-static_cast<int64_t>(v));
    } else {
        u = static_cast<uint32_t>(v);
    }
    char digits[16];
    int len = 0;
    while (u > 0) {
        digits[len++] = static_cast<char>('0' + (u % 10U));
        u /= 10U;
    }
    while (len > 0) {
        out.push_back(digits[--len]);
    }
}

} // namespace out_detail

inline void write_output(const std::vector<int>& order) {
    std::string out;
    out.reserve(order.size() * 6U + 2U);

    for (std::size_t i = 0; i < order.size(); ++i) {
        if (i > 0) {
            out.push_back(' ');
        }
        out_detail::append_int(out, order[i]);
    }
    out.push_back('\n');

    const char* ptr = out.data();
    std::size_t rem = out.size();
    while (rem > 0) {
        const std::size_t written = std::fwrite(ptr, 1, rem, stdout);
        if (written == 0) {
            break;
        }
        ptr += written;
        rem -= written;
    }
    std::fflush(stdout);
}
