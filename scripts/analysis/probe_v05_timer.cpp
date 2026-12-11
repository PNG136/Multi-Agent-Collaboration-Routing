// Probe 2(d): Verify Process CPU Time measurement on Windows MinGW G++17 (GetProcessTimes)
// and Linux (CLOCK_PROCESS_CPUTIME_ID), avoiding windows.h min/max macro pollution,
// plus safe wall-clock guard test.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <thread>

#ifdef _WIN32
  #ifndef NOMINMAX
    #define NOMINMAX
  #endif
  #ifndef WIN32_LEAN_AND_MEAN
    #define WIN32_LEAN_AND_MEAN
  #endif
  #include <windows.h>
#else
  #include <time.h>
#endif

namespace timer_test {

inline double process_cpu_sec() noexcept {
#ifdef _WIN32
    FILETIME ct, et, kt, ut;
    if (GetProcessTimes(GetCurrentProcess(), &ct, &et, &kt, &ut)) {
        uint64_t k = (uint64_t(kt.dwHighDateTime) << 32) | uint64_t(kt.dwLowDateTime);
        uint64_t u = (uint64_t(ut.dwHighDateTime) << 32) | uint64_t(ut.dwLowDateTime);
        return double(k + u) * 1e-7; // 100-nanosecond intervals -> seconds
    }
    return -1.0;
#else
    struct timespec ts;
    if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts) == 0) {
        return double(ts.tv_sec) + double(ts.tv_nsec) * 1e-9;
    }
    return -1.0;
#endif
}

struct SafeTimer {
    std::chrono::steady_clock::time_point wall_start;
    double cpu_start;
    double cpu_limit;
    double wall_limit;

    SafeTimer(double cpu_lim, double wall_lim) noexcept
        : wall_start(std::chrono::steady_clock::now()),
          cpu_start(process_cpu_sec()),
          cpu_limit(cpu_lim),
          wall_limit(wall_lim) {}

    inline double cpu_elap() const noexcept {
        double c = process_cpu_sec();
        return (c >= 0.0 && cpu_start >= 0.0) ? (c - cpu_start) : wall_elap();
    }
    inline double wall_elap() const noexcept {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - wall_start).count();
    }
    // Effective elapsed time for scheduling/termination: max(cpu_elap, wall_elap * ratio_guard)
    // Hard stop if cpu_elap >= cpu_limit OR wall_elap >= wall_limit
    inline bool expired() const noexcept {
        return cpu_elap() >= cpu_limit || wall_elap() >= wall_limit;
    }
};

} // namespace timer_test

int main() {
    using std::min;
    using std::max;
    // Verify no macro clash with std::min / std::max
    int a = min(3, 5), b = max(3, 5);
    std::printf("NOMINMAX check: min(3,5)=%d max(3,5)=%d\n", a, b);

    timer_test::SafeTimer tm(4.65, 12.0);
    double c0 = tm.cpu_elap(), w0 = tm.wall_elap();

    // 1. Sleep 300ms (simulating CF host CPU preemption / throttling stall)
    std::this_thread::sleep_for(std::chrono::milliseconds(300));
    double c1 = tm.cpu_elap(), w1 = tm.wall_elap();

    // 2. Burn CPU ~250ms
    volatile double acc = 0.0;
    auto t_burn = std::chrono::steady_clock::now();
    while (std::chrono::duration<double>(std::chrono::steady_clock::now() - t_burn).count() < 0.25) {
        for (int i = 1; i <= 10000; ++i) acc += std::sin(double(i) * 0.001);
    }
    double c2 = tm.cpu_elap(), w2 = tm.wall_elap();

    // 3. Measure overhead of 100,000 calls to process_cpu_sec()
    auto t_ov0 = std::chrono::steady_clock::now();
    volatile double sum_c = 0.0;
    for (int i = 0; i < 100000; ++i) sum_c += timer_test::process_cpu_sec();
    double ov_ms = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_ov0).count() * 1000.0;

    std::printf("Start      : cpu=%.4fs wall=%.4fs\n", c0, w0);
    std::printf("After 300ms sleep: cpu=%.4fs wall=%.4fs (CPU did NOT advance during sleep!)\n", c1, w1);
    std::printf("After 250ms burn : cpu=%.4fs wall=%.4fs (dCPU=%.4fs, dWall=%.4fs)\n", c2, w2, c2 - c1, w2 - w1);
    std::printf("Overhead of 100,000 GetProcessTimes calls: %.2f ms (%.1f ns/call) [acc=%.2f, sum=%.1f]\n",
                ov_ms, ov_ms * 10.0, acc, sum_c);
    return 0;
}
