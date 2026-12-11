#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#define PSAPI_VERSION 2
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#endif

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "../src/input.hpp"
#include "../src/output.hpp"
#include "../src/solver.hpp"

namespace {

void require_true(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "[FAIL] " << msg << "\n";
        std::exit(1);
    }
}

ProblemData read_from_file(const std::string& path) {
    std::FILE* fp = std::freopen(path.c_str(), "rb", stdin);
    require_true(fp != nullptr, "Failed to freopen input file");
    return read_input();
}

void write_binary_file(const std::string& path, const std::string& content) {
    std::ofstream ofs(path, std::ios::binary);
    require_true(static_cast<bool>(ofs), "Failed to open file for writing");
    ofs.write(content.data(), static_cast<std::streamsize>(content.size()));
    ofs.close();
}

std::string read_binary_file(const std::string& path) {
    std::ifstream ifs(path, std::ios::binary);
    require_true(static_cast<bool>(ifs), "Failed to open file for reading");
    std::ostringstream oss;
    oss << ifs.rdbuf();
    return oss.str();
}

double get_peak_rss_mb() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS pmc{};
    if (GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof(pmc))) {
        return static_cast<double>(pmc.PeakWorkingSetSize) / (1024.0 * 1024.0);
    }
    return 0.0;
#else
    struct rusage usage {};
    if (getrusage(RUSAGE_SELF, &usage) == 0) {
        return static_cast<double>(usage.ru_maxrss) / 1024.0;
    }
    return 0.0;
#endif
}

double compute_problem_data_mb(const ProblemData& d) {
    std::size_t bytes = sizeof(ProblemData);
    bytes += d.Q.capacity() * sizeof(double);
    bytes += d.O.capacity() * sizeof(int64_t);
    bytes += d.p_in.capacity() * sizeof(int64_t);
    bytes += d.p_out.capacity() * sizeof(int64_t);
    bytes += d.S.capacity() * sizeof(double);
    bytes += d.R.capacity() * sizeof(double);
    bytes += d.edges.capacity() * sizeof(std::pair<int, int>);
    bytes += d.l.capacity() * sizeof(int);
    bytes += d.r.capacity() * sizeof(int);
    return static_cast<double>(bytes) / (1024.0 * 1024.0);
}

void test_sample1() {
    const ProblemData d = read_from_file("tests/sample1.in");
    require_true(d.N == 4, "Sample1: N == 4");
    require_true(d.L0 == 10, "Sample1: L0 == 10");
    require_true(d.B == 150, "Sample1: B == 150");

    const double exp_Q[5] = {0.0, 20.0, 18.0, 25.0, 15.0};
    const int64_t exp_O[5] = {0, 4, 2, 6, 1};
    const int64_t exp_pin[5] = {0, 1, 3, 2, 1};
    const int64_t exp_pout[5] = {0, 2, 1, 1, 1};

    for (int i = 1; i <= 4; ++i) {
        const std::size_t idx = static_cast<std::size_t>(i);
        require_true(d.Q[idx] == exp_Q[i], "Sample1: Q mismatch");
        require_true(d.O[idx] == exp_O[i], "Sample1: O mismatch");
        require_true(d.p_in[idx] == exp_pin[i], "Sample1: p_in mismatch");
        require_true(d.p_out[idx] == exp_pout[i], "Sample1: p_out mismatch");
    }

    const double exp_S[4][4] = {
        {0.0, 3.0, 15.0, 2.0},
        {8.0, 0.0, 7.0, 1.0},
        {4.0, 5.0, 0.0, 12.0},
        {1.0, 1.0, 1.0, 0.0},
    };
    const double exp_R[4][4] = {
        {0.0, 0.08, 0.04, 0.10},
        {0.03, 0.0, 0.06, 0.09},
        {0.07, 0.05, 0.0, 0.02},
        {0.10, 0.10, 0.10, 0.0},
    };

    for (int i = 1; i <= 4; ++i) {
        for (int j = 1; j <= 4; ++j) {
            require_true(d.get_S(i, j) == exp_S[i - 1][j - 1], "Sample1: S mismatch");
            require_true(d.get_R(i, j) == exp_R[i - 1][j - 1], "Sample1: R mismatch");
        }
    }

    require_true(d.M == 2, "Sample1: M == 2");
    require_true(d.edges.size() == 2U, "Sample1: edges.size() == 2");
    require_true(d.edges[0] == std::make_pair(1, 3), "Sample1: edge 0");
    require_true(d.edges[1] == std::make_pair(3, 4), "Sample1: edge 1");

    const int exp_l[5] = {0, 1, 1, 2, 4};
    const int exp_r[5] = {0, 3, 2, 3, 4};
    for (int i = 1; i <= 4; ++i) {
        const std::size_t idx = static_cast<std::size_t>(i);
        require_true(d.l[idx] == exp_l[i], "Sample1: l mismatch");
        require_true(d.r[idx] == exp_r[i], "Sample1: r mismatch");
    }

    const std::vector<int> order = solve(d);
    require_true(order == std::vector<int>({1, 2, 3, 4}), "Sample1: stub solve");

    std::cout << "[PASS] Test 1: Official Sample 1 verified.\n";
}

void test_boundaries_and_whitespace() {
    // Subtest 2A: Min bounds N=1, L0=1, B=1, M=0, single mixed-whitespace line without trailing newline
    const std::string path_min = "tests/tmp_min_boundary.in";
    write_binary_file(path_min, " \t\r\n 1\t1   1 \r\n\r\n 0\t0  1 1 \t 0   0 \n\n\t 0 \t 1   1");
    {
        const ProblemData d = read_from_file(path_min);
        require_true(d.N == 1, "MinBoundary: N == 1");
        require_true(d.L0 == 1, "MinBoundary: L0 == 1");
        require_true(d.B == 1, "MinBoundary: B == 1");
        require_true(d.Q[1] == 0.0, "MinBoundary: Q[1] == 0");
        require_true(d.O[1] == 0, "MinBoundary: O[1] == 0");
        require_true(d.p_in[1] == 1 && d.p_out[1] == 1, "MinBoundary: p_in/p_out == 1");
        require_true(d.get_S(1, 1) == 0.0 && d.get_R(1, 1) == 0.0, "MinBoundary: S/R == 0");
        require_true(d.M == 0 && d.edges.empty(), "MinBoundary: M == 0");
        require_true(d.l[1] == 1 && d.r[1] == 1, "MinBoundary: l=r=1");
    }

    // Subtest 2B: Max numeric bounds (B = 10^15, L0 = 200000, O = 50000, p = 10000),
    // real formats (0, 12.5, 100.000, 0.001, 99.999, 100, 0.10, 1.000),
    // random tabs/spaces/CRLF/LF, AND token split right across the 256 KB (262144-byte) fread boundary!
    const std::string path_edge = "tests/tmp_edge_boundary.in";
    std::string raw;
    raw.reserve(550000);
    for (std::size_t k = 0; k < 262130; ++k) {
        const char ws[4] = {' ', '\t', '\r', '\n'};
        raw.push_back(ws[k & 3U]);
    }
    // Places "1000000000000000" directly across byte 262144 (chunk 1 -> chunk 2)
    raw += "4\t200000 1000000000000000\r\n";
    raw += "0\t\t0 1 10000   12.5\r\n\r\n50000\t10000\t1\n";
    for (std::size_t k = 0; k < 262095; ++k) {
        raw.push_back((k % 7U == 0U) ? '\n' : ((k % 3U == 0U) ? '\t' : ' '));
    }
    // Places "100.000" across second 256 KB boundary (byte 524288)
    raw += "100.000   25000\t5000\t5000   0.001\t12345\t9999\t42\r\n";
    raw += "0\t12.5\t100.000\t0.001   99.999 0   100   0.10\r\n\t\t0.010 50.25 0 7.125\n\n\n1 2.2 3.33 0\t";
    raw += "0 0.001 1.000 0.5\t\t0.250 0 0.999 0.01\r\n0.100 0.2 0 1\t0.333 0.666 0.001 0";
    raw += "\r\n\t3   1\t2   2\t4   1\t4\r\n1 4\t2 3\t1 4\t3 4";

    write_binary_file(path_edge, raw);
    {
        const ProblemData d = read_from_file(path_edge);
        require_true(d.N == 4, "EdgeBoundary: N == 4");
        require_true(d.L0 == 200000, "EdgeBoundary: L0 == 200000");
        require_true(d.B == 1000000000000000LL, "EdgeBoundary: B == 10^15");

        require_true(d.Q[1] == 0.0 && d.O[1] == 0 && d.p_in[1] == 1 && d.p_out[1] == 10000, "EdgeBoundary: Agent 1");
        require_true(d.Q[2] == 12.5 && d.O[2] == 50000 && d.p_in[2] == 10000 && d.p_out[2] == 1, "EdgeBoundary: Agent 2");
        require_true(d.Q[3] == 100.0 && d.O[3] == 25000 && d.p_in[3] == 5000 && d.p_out[3] == 5000, "EdgeBoundary: Agent 3");
        require_true(d.Q[4] == 0.001 && d.O[4] == 12345 && d.p_in[4] == 9999 && d.p_out[4] == 42, "EdgeBoundary: Agent 4");

        const double exp_S[4][4] = {
            {0.0, 12.5, 100.0, 0.001},
            {99.999, 0.0, 100.0, 0.1},
            {0.01, 50.25, 0.0, 7.125},
            {1.0, 2.2, 3.33, 0.0},
        };
        const double exp_R[4][4] = {
            {0.0, 0.001, 1.0, 0.5},
            {0.25, 0.0, 0.999, 0.01},
            {0.1, 0.2, 0.0, 1.0},
            {0.333, 0.666, 0.001, 0.0},
        };
        for (int i = 1; i <= 4; ++i) {
            for (int j = 1; j <= 4; ++j) {
                require_true(d.get_S(i, j) == exp_S[i - 1][j - 1], "EdgeBoundary: S mismatch");
                require_true(d.get_R(i, j) == exp_R[i - 1][j - 1], "EdgeBoundary: R mismatch");
            }
        }

        require_true(d.M == 3, "EdgeBoundary: M == 3");
        require_true(d.edges[0] == std::make_pair(1, 2), "EdgeBoundary: edge 0");
        require_true(d.edges[1] == std::make_pair(2, 4), "EdgeBoundary: edge 1");
        require_true(d.edges[2] == std::make_pair(1, 4), "EdgeBoundary: edge 2");
        require_true(d.l[1] == 1 && d.r[1] == 4, "EdgeBoundary: interval 1");
        require_true(d.l[2] == 2 && d.r[2] == 3, "EdgeBoundary: interval 2");
        require_true(d.l[3] == 1 && d.r[3] == 4, "EdgeBoundary: interval 3");
        require_true(d.l[4] == 3 && d.r[4] == 4, "EdgeBoundary: interval 4");
    }

    std::remove(path_min.c_str());
    std::remove(path_edge.c_str());
    std::cout << "[PASS] Test 2: Boundary values (B=10^15, 0, 12.5, 100.000, 0.001), buffer-boundary splits & random whitespace verified.\n";
}

void test_output_format(const char* self_exe) {
    const std::string out_path = "tests/tmp_stdout_check.out";
#ifdef _WIN32
    const std::string cmd = std::string("\"\"") + self_exe + "\" --emit-output > \"" + out_path + "\"\"";
#else
    const std::string cmd = std::string("\"") + self_exe + "\" --emit-output > \"" + out_path + "\"";
#endif
    const int rc = std::system(cmd.c_str());
    require_true(rc == 0, "Subprocess --emit-output failed");

    const std::string content = read_binary_file(out_path);
    std::remove(out_path.c_str());
    require_true(
        content == "4 2 1 3 500\n" || content == "4 2 1 3 500\r\n",
        "write_output exact byte check failed"
    );
    std::cout << "[PASS] Test 3: write_output exact permutation format verified.\n";
}

void append_scaled_3dec(std::string& buf, uint32_t milli) {
    const uint32_t whole = milli / 1000U;
    const uint32_t frac = milli % 1000U;
    buf += std::to_string(whole);
    if (frac == 0U) {
        if ((whole & 1U) == 1U) {
            buf += ".000";
        }
    } else if (frac % 100U == 0U) {
        buf.push_back('.');
        buf.push_back(static_cast<char>('0' + (frac / 100U)));
    } else {
        buf.push_back('.');
        buf.push_back(static_cast<char>('0' + (frac / 100U)));
        buf.push_back(static_cast<char>('0' + ((frac / 10U) % 10U)));
        buf.push_back(static_cast<char>('0' + (frac % 10U)));
    }
}

void test_benchmark_max_scale(bool keep_max_file) {
    constexpr int N = 500;
    constexpr int64_t L0 = 200000;
    constexpr int64_t B = 1000000000000000LL;
    constexpr int M = 5000;

    std::vector<double> exp_Q(N + 1, 0.0);
    std::vector<int64_t> exp_O(N + 1, 0);
    std::vector<int64_t> exp_pin(N + 1, 0);
    std::vector<int64_t> exp_pout(N + 1, 0);
    std::vector<double> exp_S(static_cast<std::size_t>((N + 1) * (N + 1)), 0.0);
    std::vector<double> exp_R(static_cast<std::size_t>((N + 1) * (N + 1)), 0.0);
    std::vector<std::pair<int, int>> exp_edges;
    exp_edges.reserve(M);
    std::vector<int> exp_l(N + 1, 1);
    std::vector<int> exp_r(N + 1, N);

    uint64_t seed = 20262291ULL;
    auto next_rng = [&seed]() -> uint32_t {
        seed ^= seed << 13U;
        seed ^= seed >> 7U;
        seed ^= seed << 17U;
        return static_cast<uint32_t>(seed & 0xFFFFFFFFULL);
    };

    std::string raw;
    raw.reserve(4U * 1024U * 1024U);
    raw += std::to_string(N) + " " + std::to_string(L0) + " " + std::to_string(B) + "\n";

    for (int i = 1; i <= N; ++i) {
        const uint32_t q_milli = next_rng() % 100001U;
        exp_Q[static_cast<std::size_t>(i)] = static_cast<double>(q_milli) / 1000.0;
        exp_O[static_cast<std::size_t>(i)] = static_cast<int64_t>(next_rng() % 50001U);
        exp_pin[static_cast<std::size_t>(i)] = static_cast<int64_t>(1U + (next_rng() % 10000U));
        exp_pout[static_cast<std::size_t>(i)] = static_cast<int64_t>(1U + (next_rng() % 10000U));

        append_scaled_3dec(raw, q_milli);
        raw += ' ';
        raw += std::to_string(exp_O[static_cast<std::size_t>(i)]) + ' ';
        raw += std::to_string(exp_pin[static_cast<std::size_t>(i)]) + ' ';
        raw += std::to_string(exp_pout[static_cast<std::size_t>(i)]) + '\n';
    }

    for (int i = 1; i <= N; ++i) {
        for (int j = 1; j <= N; ++j) {
            uint32_t s_milli = 0U;
            if (i != j) {
                s_milli = next_rng() % 100001U;
            }
            exp_S[static_cast<std::size_t>(i * (N + 1) + j)] = static_cast<double>(s_milli) / 1000.0;
            append_scaled_3dec(raw, s_milli);
            raw.push_back((j == N) ? '\n' : ' ');
        }
    }

    for (int i = 1; i <= N; ++i) {
        for (int j = 1; j <= N; ++j) {
            uint32_t r_milli = 0U;
            if (i != j) {
                r_milli = next_rng() % 1001U;
            }
            exp_R[static_cast<std::size_t>(i * (N + 1) + j)] = static_cast<double>(r_milli) / 1000.0;
            append_scaled_3dec(raw, r_milli);
            raw.push_back((j == N) ? '\n' : ' ');
        }
    }

    raw += std::to_string(M) + "\n";
    for (int u = 1; u <= N && static_cast<int>(exp_edges.size()) < M; ++u) {
        for (int v = u + 1; v <= N && static_cast<int>(exp_edges.size()) < M; ++v) {
            exp_edges.emplace_back(u, v);
            raw += std::to_string(u) + " " + std::to_string(v) + "\n";
        }
    }

    for (int i = 1; i <= N; ++i) {
        int a = 1 + static_cast<int>(next_rng() % static_cast<uint32_t>(N));
        int b = 1 + static_cast<int>(next_rng() % static_cast<uint32_t>(N));
        if (a > b) {
            std::swap(a, b);
        }
        a = std::min(a, i);
        b = std::max(b, i);
        exp_l[static_cast<std::size_t>(i)] = a;
        exp_r[static_cast<std::size_t>(i)] = b;
        raw += std::to_string(a) + " " + std::to_string(b) + "\n";
    }

    const std::string max_path = "tests/tmp_max_500_5000.in";
    write_binary_file(max_path, raw);
    const double file_size_mb = static_cast<double>(raw.size()) / (1024.0 * 1024.0);
    raw.clear();
    raw.shrink_to_fit();

    constexpr int RUNS = 7;
    std::vector<double> times_ms;
    times_ms.reserve(RUNS);
    ProblemData last_data;

    for (int run = 0; run < RUNS; ++run) {
        std::FILE* fp = std::freopen(max_path.c_str(), "rb", stdin);
        require_true(fp != nullptr, "Failed to open max benchmark file");

        const auto t0 = std::chrono::steady_clock::now();
        ProblemData d = read_input();
        const auto t1 = std::chrono::steady_clock::now();

        const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        times_ms.push_back(ms);
        if (run == RUNS - 1) {
            last_data = std::move(d);
        }
    }

    require_true(last_data.N == N && last_data.L0 == L0 && last_data.B == B, "MaxBench: header mismatch");
    for (int i = 1; i <= N; ++i) {
        const std::size_t idx = static_cast<std::size_t>(i);
        require_true(last_data.Q[idx] == exp_Q[idx], "MaxBench: Q mismatch");
        require_true(last_data.O[idx] == exp_O[idx], "MaxBench: O mismatch");
        require_true(last_data.p_in[idx] == exp_pin[idx], "MaxBench: p_in mismatch");
        require_true(last_data.p_out[idx] == exp_pout[idx], "MaxBench: p_out mismatch");
        require_true(last_data.l[idx] == exp_l[idx], "MaxBench: l mismatch");
        require_true(last_data.r[idx] == exp_r[idx], "MaxBench: r mismatch");
    }
    for (int i = 1; i <= N; ++i) {
        for (int j = 1; j <= N; ++j) {
            const std::size_t flat = static_cast<std::size_t>(i * (N + 1) + j);
            require_true(last_data.get_S(i, j) == exp_S[flat], "MaxBench: S mismatch");
            require_true(last_data.get_R(i, j) == exp_R[flat], "MaxBench: R mismatch");
        }
    }
    require_true(last_data.M == M && last_data.edges == exp_edges, "MaxBench: edges mismatch");

    if (!keep_max_file) {
        std::remove(max_path.c_str());
    }

    const double min_ms = *std::min_element(times_ms.begin(), times_ms.end());
    const double max_ms = *std::max_element(times_ms.begin(), times_ms.end());
    const double avg_ms = std::accumulate(times_ms.begin(), times_ms.end(), 0.0) / static_cast<double>(RUNS);
    const double struct_mb = compute_problem_data_mb(last_data);
    const double peak_rss_mb = get_peak_rss_mb();

    std::cout << std::fixed << std::setprecision(3);
    std::cout << "[PASS] Test 4: Max-scale N=500, M=5000 (513,004 tokens, " << file_size_mb << " MB input) bit-exact match.\n";
    std::cout << "       Read time (" << RUNS << " runs): min = " << min_ms
              << " ms | avg = " << avg_ms << " ms | max = " << max_ms << " ms\n";
    std::cout << "       ProblemData heap footprint: " << struct_mb
              << " MB (+ 0.250 MB temporary fread buffer)\n";
    std::cout << "       Test runner Peak Working Set: " << peak_rss_mb << " MB\n";
}

} // namespace

int main(int argc, char** argv) {
    if (argc > 1 && std::string(argv[1]) == "--emit-output") {
        write_output({4, 2, 1, 3, 500});
        return 0;
    }
    const bool keep_max = (argc > 1 && std::string(argv[1]) == "--keep-max");
    test_output_format(argv[0]);
    test_sample1();
    test_boundaries_and_whitespace();
    test_benchmark_max_scale(keep_max);
    std::cout << "=== ALL I/O VERIFICATION TESTS PASSED ===\n";
    return 0;
}
