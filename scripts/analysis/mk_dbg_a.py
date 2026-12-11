code = open("scripts/analysis/v14_arch_a.cpp").read()
code = code.replace(
    "if (nm == 0) continue;",
    'if (stats.iters < 12 && li == 1) { int okc=0; for(auto x:okm) okc+=x; std::fprintf(stderr, "DBG it=%d strat=%d K=%d ok_avg=%.1f nm=%d mc=%d\\n", stats.iters, strat, K, double(okc)/K, nm, mc); } if (nm == 0) continue;',
    1
)
code = code.replace(
    "EvalMetrics em = ctx.eval_ex(cand_pi);",
    'EvalMetrics em = ctx.eval_ex(cand_pi); if (stats.iters < 12 && li == 1) { double lin_df=0; for(int i=0;i<K;++i){ int j=assign[i]; lin_df += (Wed[i*K+j]-lam*Clin[i*K+j]) - (Wed[i*K+i]-lam*Clin[i*K+i]); } std::fprintf(stderr, "  EVAL it=%d K=%d nm=%d mc=%d lin_dF=%+.6f real_dF=%+.6f dC/B=%+.5f valid=%d\\n", stats.iters, K, nm, mc, lin_df, em.F-cur.F, double(em.cost-cur.cost)*ctx.inv_B, int(ctx.verify_valid(cand_pi))); }',
    1
)
open("scripts/analysis/v14_arch_a_dbg.cpp", "w").write(code)
