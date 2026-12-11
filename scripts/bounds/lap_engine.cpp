#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#ifdef _WIN32
#define EXPORT_API __declspec(dllexport)
#else
#define EXPORT_API
#endif

extern "C" {

// Exact O(n^3) Hungarian / Shortest Augmenting Path algorithm for n x n minimization.
// Input:
//   n          : matrix dimension (n >= 1)
//   cost_mat   : row-major n * n double matrix (row i, col j at i * n + j)
// Output:
//   row_to_col : length-n int array where row i is assigned to column row_to_col[i] (0-based)
//   out_obj    : pointer to optimal objective sum_{i=0}^{n-1} cost_mat[i * n + row_to_col[i]]
// Returns 0 on success, non-zero on invalid input.
EXPORT_API int solve_lap_min(int n, const double* cost_mat, int* row_to_col, double* out_obj) {
    if (n <= 0 || !cost_mat || !row_to_col || !out_obj) {
        return 1;
    }

    const double INF = std::numeric_limits<double>::infinity();
    std::vector<double> u(static_cast<std::size_t>(n + 1), 0.0);
    std::vector<double> v(static_cast<std::size_t>(n + 1), 0.0);
    std::vector<int> p(static_cast<std::size_t>(n + 1), 0);
    std::vector<int> way(static_cast<std::size_t>(n + 1), 0);
    std::vector<double> minv(static_cast<std::size_t>(n + 1), 0.0);
    std::vector<uint8_t> used(static_cast<std::size_t>(n + 1), 0);

    for (int i = 1; i <= n; ++i) {
        p[0] = i;
        int j0 = 0;
        std::fill(minv.begin(), minv.end(), INF);
        std::fill(used.begin(), used.end(), 0);

        do {
            used[static_cast<std::size_t>(j0)] = 1;
            const int i0 = p[static_cast<std::size_t>(j0)];
            const double* row_ptr = cost_mat + static_cast<std::size_t>(i0 - 1) * static_cast<std::size_t>(n);
            const double u_i0 = u[static_cast<std::size_t>(i0)];

            double delta = INF;
            int j1 = 0;

            for (int j = 1; j <= n; ++j) {
                if (!used[static_cast<std::size_t>(j)]) {
                    const double cur = row_ptr[j - 1] - u_i0 - v[static_cast<std::size_t>(j)];
                    if (cur < minv[static_cast<std::size_t>(j)]) {
                        minv[static_cast<std::size_t>(j)] = cur;
                        way[static_cast<std::size_t>(j)] = j0;
                    }
                    if (minv[static_cast<std::size_t>(j)] < delta) {
                        delta = minv[static_cast<std::size_t>(j)];
                        j1 = j;
                    }
                }
            }

            for (int j = 0; j <= n; ++j) {
                if (used[static_cast<std::size_t>(j)]) {
                    u[static_cast<std::size_t>(p[static_cast<std::size_t>(j)])] += delta;
                    v[static_cast<std::size_t>(j)] -= delta;
                } else {
                    minv[static_cast<std::size_t>(j)] -= delta;
                }
            }

            j0 = j1;
        } while (p[static_cast<std::size_t>(j0)] != 0);

        do {
            const int j1 = way[static_cast<std::size_t>(j0)];
            p[static_cast<std::size_t>(j0)] = p[static_cast<std::size_t>(j1)];
            j0 = j1;
        } while (j0 != 0);
    }

    for (int j = 1; j <= n; ++j) {
        if (p[static_cast<std::size_t>(j)] >= 1 && p[static_cast<std::size_t>(j)] <= n) {
            row_to_col[p[static_cast<std::size_t>(j)] - 1] = j - 1;
        }
    }

    double total = 0.0;
    for (int i = 0; i < n; ++i) {
        total += cost_mat[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) +
                          static_cast<std::size_t>(row_to_col[i])];
    }
    *out_obj = total;
    return 0;
}

} // extern "C"
