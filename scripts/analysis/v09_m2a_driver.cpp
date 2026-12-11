#include <vector>
#include "input.hpp"
#include "output.hpp"
#include "v09_m2a_solver.hpp"
int main() {
    const ProblemData data = read_input();
    const std::vector<int> order = solve(data);
    write_output(order);
    return 0;
}
