#pragma GCC optimize("O3,unroll-loops")
#include <vector>
#include "../../src/input.hpp"
#include "../../src/output.hpp"
#include "v14x_T4_check2.hpp"
int main() { const ProblemData data = read_input(); write_output(solve(data)); return 0; }
