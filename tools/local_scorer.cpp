#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

[[noreturn]] void fail_invalid(const std::string& reason) {
    std::cout << "0.0000000000\n";
    std::cerr << "INVALID: " << reason << "\n";
    std::exit(0);
}

[[noreturn]] void fail_usage(const std::string& msg) {
    std::cerr << "ERROR: " << msg << "\n";
    std::exit(2);
}

bool parse_strict_int(const std::string& tok, int& out_val) {
    if (tok.empty()) {
        return false;
    }
    std::size_t idx = 0;
    for (char c : tok) {
        if (c < '0' || c > '9') {
            return false;
        }
    }
    try {
        long long v = std::stoll(tok, &idx, 10);
        if (idx != tok.size() || v < -2147483648LL || v > 2147483647LL) {
            return false;
        }
        out_val = static_cast<int>(v);
        return true;
    } catch (...) {
        return false;
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        fail_usage("Usage: local_scorer <INSTANCE_FILE> <OUTPUT_FILE>");
    }

    std::ifstream fin(argv[1]);
    if (!fin) {
        fail_usage(std::string("Cannot open instance file: ") + argv[1]);
    }

    int N = 0;
    int64_t L0 = 0;
    int64_t B = 0;
    if (!(fin >> N >> L0 >> B) || N < 1 || N > 500 || L0 < 1 || B < 1) {
        fail_usage("Invalid instance header (N, L0, B)");
    }

    std::vector<double> Q(static_cast<std::size_t>(N + 1), 0.0);
    std::vector<int64_t> O(static_cast<std::size_t>(N + 1), 0);
    std::vector<int64_t> p_in(static_cast<std::size_t>(N + 1), 0);
    std::vector<int64_t> p_out(static_cast<std::size_t>(N + 1), 0);

    for (int i = 1; i <= N; ++i) {
        const std::size_t idx = static_cast<std::size_t>(i);
        if (!(fin >> Q[idx] >> O[idx] >> p_in[idx] >> p_out[idx])) {
            fail_usage("Failed reading agent tuples");
        }
    }

    const int stride = N + 1;
    std::vector<double> S(static_cast<std::size_t>(stride * stride), 0.0);
    std::vector<double> R(static_cast<std::size_t>(stride * stride), 0.0);

    for (int i = 1; i <= N; ++i) {
        for (int j = 1; j <= N; ++j) {
            if (!(fin >> S[static_cast<std::size_t>(i * stride + j)])) {
                fail_usage("Failed reading matrix S");
            }
        }
    }

    for (int i = 1; i <= N; ++i) {
        for (int j = 1; j <= N; ++j) {
            if (!(fin >> R[static_cast<std::size_t>(i * stride + j)])) {
                fail_usage("Failed reading matrix R");
            }
        }
    }

    int M = 0;
    if (!(fin >> M) || M < 0) {
        fail_usage("Failed reading M");
    }
    std::vector<std::pair<int, int>> edges(static_cast<std::size_t>(M));
    for (int k = 0; k < M; ++k) {
        int u = 0;
        int v = 0;
        if (!(fin >> u >> v)) {
            fail_usage("Failed reading precedence edge");
        }
        edges[static_cast<std::size_t>(k)] = {u, v};
    }

    std::vector<int> l(static_cast<std::size_t>(N + 1), 0);
    std::vector<int> r(static_cast<std::size_t>(N + 1), 0);
    for (int i = 1; i <= N; ++i) {
        const std::size_t idx = static_cast<std::size_t>(i);
        if (!(fin >> l[idx] >> r[idx])) {
            fail_usage("Failed reading position intervals");
        }
    }

    // Read candidate output
    std::ifstream fout(argv[2]);
    if (!fout) {
        fail_usage(std::string("Cannot open output file: ") + argv[2]);
    }

    std::vector<int> pi(static_cast<std::size_t>(N + 1), 0);
    std::vector<int> pos(static_cast<std::size_t>(N + 1), 0);

    for (int k = 1; k <= N; ++k) {
        std::string tok;
        if (!(fout >> tok)) {
            fail_invalid("Expected " + std::to_string(N) + " tokens, got " + std::to_string(k - 1));
        }
        int agent = 0;
        if (!parse_strict_int(tok, agent)) {
            fail_invalid("Non-integer or signed token '" + tok + "' at position " + std::to_string(k));
        }
        if (agent < 1 || agent > N) {
            fail_invalid("Agent index " + std::to_string(agent) + " out of range [1, " + std::to_string(N) + "]");
        }
        if (pos[static_cast<std::size_t>(agent)] != 0) {
            fail_invalid("Duplicate agent " + std::to_string(agent) + " at positions " +
                         std::to_string(pos[static_cast<std::size_t>(agent)]) + " and " + std::to_string(k));
        }
        pi[static_cast<std::size_t>(k)] = agent;
        pos[static_cast<std::size_t>(agent)] = k;
    }

    std::string extra_tok;
    if (fout >> extra_tok) {
        fail_invalid("Extra trailing token in output: '" + extra_tok + "'");
    }

    // Check precedence DAG constraints
    for (int k = 0; k < M; ++k) {
        const int u = edges[static_cast<std::size_t>(k)].first;
        const int v = edges[static_cast<std::size_t>(k)].second;
        if (!(pos[static_cast<std::size_t>(u)] < pos[static_cast<std::size_t>(v)])) {
            fail_invalid("Precedence violated for edge " + std::to_string(u) + " -> " + std::to_string(v) +
                         " (pos[" + std::to_string(u) + "]=" + std::to_string(pos[static_cast<std::size_t>(u)]) +
                         ", pos[" + std::to_string(v) + "]=" + std::to_string(pos[static_cast<std::size_t>(v)]) + ")");
        }
    }

    // Check position intervals
    for (int i = 1; i <= N; ++i) {
        const std::size_t idx = static_cast<std::size_t>(i);
        const int p = pos[idx];
        if (p < l[idx] || p > r[idx]) {
            fail_invalid("Interval violated for agent " + std::to_string(i) + ": pos=" + std::to_string(p) +
                         " not in [" + std::to_string(l[idx]) + ", " + std::to_string(r[idx]) + "]");
        }
    }

    // Compute Token Cost (using __int128 accumulator to guard against any overflow)
    __int128 total_cost_128 = 0;
    int64_t T_curr = L0;
    for (int k = 1; k <= N; ++k) {
        const std::size_t a = static_cast<std::size_t>(pi[static_cast<std::size_t>(k)]);
        const __int128 step_cost =
            static_cast<__int128>(p_in[a]) * static_cast<__int128>(T_curr) +
            static_cast<__int128>(p_out[a]) * static_cast<__int128>(O[a]);
        total_cost_128 += step_cost;
        T_curr += O[a];
    }

    if (total_cost_128 > static_cast<__int128>(B)) {
        const int64_t capped_cost = (total_cost_128 > static_cast<__int128>(INT64_MAX))
                                        ? INT64_MAX
                                        : static_cast<int64_t>(total_cost_128);
        fail_invalid("Budget exceeded: Cost=" + std::to_string(capped_cost) + " > B=" + std::to_string(B));
    }

    const int64_t total_cost = static_cast<int64_t>(total_cost_128);

    // Compute Objective Score
    double Q_sum = 0.0;
    for (int i = 1; i <= N; ++i) {
        Q_sum += Q[static_cast<std::size_t>(i)];
    }

    double G = 0.0;
    double E = 0.0;
    for (int k = 1; k < N; ++k) {
        const int u = pi[static_cast<std::size_t>(k)];
        const int v = pi[static_cast<std::size_t>(k + 1)];
        const std::size_t flat = static_cast<std::size_t>(u * stride + v);
        G += S[flat];
        E += R[flat];
    }

    const double U = Q_sum + 100.0 * static_cast<double>(N - 1);
    const double quality = (U > 0.0) ? ((Q_sum + G) / U) : 1.0;
    const double cost_factor = std::exp(-static_cast<double>(total_cost) / static_cast<double>(B));
    const double risk_factor = std::exp(-0.002 * E);
    const double points = 100.0 * quality * cost_factor * risk_factor;

    std::cout << std::fixed << std::setprecision(10) << points << "\n";
    std::cerr << std::fixed << std::setprecision(6)
              << "VALID | Points=" << points
              << " | Q=" << Q_sum
              << " | G=" << G
              << " | Cost=" << total_cost << "/" << B
              << " (" << (100.0 * static_cast<double>(total_cost) / static_cast<double>(B)) << "%)"
              << " | E=" << E << "\n";
    return 0;
}
