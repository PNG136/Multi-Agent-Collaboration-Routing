// Read-only Exact Candidate-List Extractor for Diff Audit
// Includes src/input.hpp and src/solver.hpp (READ-ONLY) to dump v07's EXACT cand_out & cand_in
// at a specified G_ref (or post-seed G_ref matching v07's conditional Hungarian #2).
// Compile: g++ -O2 -std=c++17 -Isrc scripts/oracle/cand_dump.cpp -o scripts/oracle/cand_dump.exe

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "input.hpp"
#include "solver.hpp"

int main(int argc, char** argv) {
    double g_ref_override = -1.0;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--gref" && i + 1 < argc) g_ref_override = std::stod(argv[++i]);
    }
    ProblemData data = read_input();
    solver_detail::Ctx ctx(data);
    ctx.preprocess();
    if (g_ref_override > 0.0) {
        double g_ref = std::max(g_ref_override, 0.85 * ctx.G_ap);
        if (std::abs(g_ref - ctx.g_init_ref) / std::max(1.0, ctx.g_init_ref) > 0.05) {
            ctx.rebuild_candidates(g_ref);
        }
    }
    std::cout << "{\"N\":" << data.N
              << ",\"rho_B\":" << ctx.rho_B
              << ",\"G_ap\":" << ctx.G_ap
              << ",\"g_init_ref\":" << ctx.g_init_ref
              << ",\"cand_out\":[";
    for (int u = 1; u <= data.N; ++u) {
        if (u > 1) std::cout << ",";
        std::cout << "[";
        for (size_t i = 0; i < ctx.cand_out[u].size(); ++i) {
            if (i) std::cout << ",";
            std::cout << ctx.cand_out[u][i];
        }
        std::cout << "]";
    }
    std::cout << "],\"cand_in\":[";
    for (int v = 1; v <= data.N; ++v) {
        if (v > 1) std::cout << ",";
        std::cout << "[";
        for (size_t i = 0; i < ctx.cand_in[v].size(); ++i) {
            if (i) std::cout << ",";
            std::cout << ctx.cand_in[v][i];
        }
        std::cout << "]";
    }
    std::cout << "]}\n";
    return 0;
}
