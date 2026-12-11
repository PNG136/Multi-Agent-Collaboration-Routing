#include <cstdio>
#define main y2_main
#include "v14_arch_y2.cpp"
#undef main

int main() {
    if (!std::freopen("tests/generated/test_24_mixed_n465.in", "rb", stdin)) return 2;
    ProblemData data = read_input();
    solver_detail::Ctx ctx(data);
    ctx.preprocess();
    solver_detail::Rng rng(7777ULL);
    auto pi = ctx.build_c(0, rng);
    auto cur = ctx.eval_ex(pi);
    solver_detail::StateAux aux;
    aux.init(pi, ctx.O_, ctx.Pi_, data.N);

    for (int it = 0; it < 2000; ++it) {
        int a1 = rng.rng(1, data.N - 6);
        int b1 = rng.rng(a1 + 1, std::min(data.N - 4, a1 + 15));
        int a2 = rng.rng(b1 + 2, data.N - 2);
        int b2 = rng.rng(a2 + 1, std::min(data.N, a2 + 15));
        auto dC = ctx.fopt_dC(aux, a1, b1, a2, b2);
        solver_detail::i64 dG = 0, dE = 0;
        ctx.fopt_dGE(pi, a1, b1, a2, b2, dG, dE);
        ctx.apply_4opt(aux, pi, a1, b1, a2, b2);
        cur.cost += dC; cur.G_int += dG; cur.E_int += dE;
        auto ex = ctx.eval_ex(pi);
        if (cur.cost != ex.cost || cur.G_int != ex.G_int || cur.E_int != ex.E_int) {
            std::fprintf(stderr, "4OPT MISMATCH it=%d\n", it);
            return 1;
        }
    }
    std::printf("4OPT_EXACT_OK 2000/2000 (0 drift!)\n");
    return 0;
}
