#include <cassert>
#include <cstdio>
#include <iostream>

// Reuse the exact Arch1 implementation by stripping main() via macro trick? Easier: compile with -Dmain=arch1_main!
#define main arch1_main
#include "v14_sol_arch1.cpp"
#undef main

int main() {
    if (!std::freopen("scripts/analysis/ext_tests/ext_03_sym_dag_n450.in", "rb", stdin)) return 2;
    ProblemData data = read_input();
    solver_detail::Ctx ctx(data);
    ctx.preprocess();
    solver_detail::Rng rng(12345ULL);

    auto pi = ctx.build_c(0, rng);
    auto cur = ctx.eval_ex(pi);
    solver_detail::StateAux aux;
    aux.init(pi, ctx.O_, ctx.Pi_, data.N, ctx.SR.data(), ctx.st);

    int ok_rev = 0, ok_rot = 0, ok_swp = 0;
    for (int it = 0; it < 3000; ++it) {
        int tp = int(rng.u(3));
        if (tp == 0) {
            int a = rng.rng(1, data.N - 1), b = rng.rng(a + 1, data.N);
            auto dC = ctx.rev_dC(aux, a, b);
            solver_detail::i64 dG = 0, dE = 0;
            ctx.rev_dGE(aux, pi, a, b, dG, dE);
            aux.apply_rev(pi, a, b, ctx.O_, ctx.Pi_);
            cur.cost += dC; cur.G_int += dG; cur.E_int += dE;
            auto ex = ctx.eval_ex(pi);
            if (cur.cost != ex.cost || cur.G_int != ex.G_int || cur.E_int != ex.E_int) {
                std::fprintf(stderr, "REV MISMATCH it=%d [%d,%d]: C %lld vs %lld, G %lld vs %lld, E %lld vs %lld\n",
                             it, a, b, (long long)cur.cost, (long long)ex.cost, (long long)cur.G_int, (long long)ex.G_int, (long long)cur.E_int, (long long)ex.E_int);
                return 1;
            }
            ++ok_rev;
        } else if (tp == 1) {
            int i = rng.rng(0, data.N - 2), j = rng.rng(i + 1, data.N - 1), k = rng.rng(j + 1, data.N);
            auto dC = ctx.rot_dC(aux, i, j, k);
            solver_detail::i64 dG = 0, dE = 0;
            ctx.rot_dGE(pi, i, j, k, dG, dE);
            aux.apply_rot(pi, i, j, k, ctx.O_, ctx.Pi_);
            cur.cost += dC; cur.G_int += dG; cur.E_int += dE;
            auto ex = ctx.eval_ex(pi);
            if (cur.cost != ex.cost || cur.G_int != ex.G_int || cur.E_int != ex.E_int) {
                std::fprintf(stderr, "ROT MISMATCH it=%d\n", it);
                return 1;
            }
            ++ok_rot;
        } else {
            int a = rng.rng(1, data.N - 2), b = rng.rng(a + 2, data.N);
            auto dC = ctx.swp_dC(aux, pi, a, b);
            solver_detail::i64 dG = 0, dE = 0;
            ctx.swp_dGE(pi, a, b, dG, dE);
            aux.apply_swp(pi, a, b, ctx.O_, ctx.Pi_);
            cur.cost += dC; cur.G_int += dG; cur.E_int += dE;
            auto ex = ctx.eval_ex(pi);
            if (cur.cost != ex.cost || cur.G_int != ex.G_int || cur.E_int != ex.E_int) {
                std::fprintf(stderr, "SWP MISMATCH it=%d\n", it);
                return 1;
            }
            ++ok_swp;
        }
    }
    std::printf("EXACT_OK rev=%d rot=%d swp=%d (0 drift!)\n", ok_rev, ok_rot, ok_swp);
    return 0;
}
