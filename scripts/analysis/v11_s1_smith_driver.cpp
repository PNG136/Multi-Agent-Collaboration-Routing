#include <vector>
#include "input.hpp"
#include "output.hpp"
#include "v11_s1_smith_solver.hpp"
int main() {
    const ProblemData data = read_input();
    const std::vector<int> order = solve(data);
    write_output(order);
    return 0;
}
