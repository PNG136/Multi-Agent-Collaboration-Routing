// Follow-up fast probe:
// 1. Check max |u_pot|, |v_pot| in Hungarian (BIG=1e9 vs BIG_new) on all 25 tests + permuted node order / tight bottleneck
// 2. Compare Raw Cycle Patching vs Hungarian-Arc-Guided Constructive (preserving matched arcs inside DAG+Interval+Smith constructive)

#include <algorithm>
#include <bitset>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

#include "../../src/input.hpp"

using i64 = int64_t;
using u32 = uint32_t;
using u64 = uint64_t;
using Vi = std::vector<int>;
using Bs = std::bitset<512>;

static ProblemData read_file_instance(const std::string& path) {
    std::ifstream in(path);
    ProblemData d;
    in >> d.N >> d.L0 >> d.B;
    int st = d.N + 1;
    d.Q.assign(st, 0.0); d.O.assign(st, 0); d.p_in.assign(st, 0); d.p_out.assign(st, 0);
    d.S.assign(st * st, 0.0); d.R.assign(st * st, 0.0);
    d.l.assign(st, 0); d.r.assign(st, 0);
    for (int i = 1; i <= d.N; ++i) in >> d.Q[i] >> d.O[i] >> d.p_in[i] >> d.p_out[i];
    for (int i = 1; i <= d.N; ++i) for (int j = 1; j <= d.N; ++j) in >> d.S[i * st + j];
    for (int i = 1; i <= d.N; ++i) for (int j = 1; j <= d.N; ++j) in >> d.R[i * st + j];
    in >> d.M;
    d.edges.resize(d.M);
    for (int k = 0; k < d.M; ++k) in >> d.edges[k].first >> d.edges[k].second;
    for (int i = 1; i <= d.N; ++i) in >> d.l[i] >> d.r[i];
    return d;
}

struct FastCtx {
    const ProblemData& data;
    int N, stride;
    bool has_dag;
    double Q_sum = 0.0, U = 0.0, inv_B = 1.0, rho_B = 0.0;
    std::vector<u32> SR;
    std::vector<Vi> adj, valid_out;
    Vi base_in_deg, topo, L, Rb;
    std::vector<Bs> anc, desc;
    std::vector<double> smith_ratio, smith_rank;

    explicit FastCtx(const ProblemData& d)
        : data(d), N(d.N), stride(d.N + 1), has_dag(d.M > 0), SR((d.N + 1) * (d.N + 1), 0U),
          adj(d.N + 1), valid_out(d.N + 1), base_in_deg(d.N + 1, 0), L(d.N + 1, 1), Rb(d.N + 1, d.N),
          anc(d.N + 1), desc(d.N + 1), smith_ratio(d.N + 1, 0.0), smith_rank(d.N + 1, 0.0) {
        inv_B = 1.0 / data.B;
        for (int i = 1; i <= N; ++i) { Q_sum += data.Q[i]; smith_ratio[i] = (double)data.O[i] / data.p_in[i]; }
        U = Q_sum + 100.0 * (N - 1);
        for (int i = 1; i <= N; ++i)
            for (int j = 1; j <= N; ++j)
                SR[i * stride + j] = ((u32)std::llround(data.S[i * stride + j] * 1000.0) << 10U) | ((u32)std::llround(data.R[i * stride + j] * 1000.0) & 1023U);
        Vi s_ord(N); std::iota(s_ord.begin(), s_ord.end(), 1);
        std::sort(s_ord.begin(), s_ord.end(), [&](int a, int b) {
            if (smith_ratio[a] != smith_ratio[b]) return smith_ratio[a] < smith_ratio[b];
            return data.p_in[a] > data.p_in[b];
        });
        for (int i = 0; i < N; ++i) smith_rank[s_ord[i]] = (double)i / std::max(1, N - 1);
        if (has_dag) {
            for (auto& e : data.edges) { adj[e.first].push_back(e.second); ++base_in_deg[e.second]; }
            Vi id = base_in_deg;
            for (int i = 1; i <= N; ++i) if (id[i] == 0) topo.push_back(i);
            for (size_t h = 0; h < topo.size(); ++h) for (int v : adj[topo[h]]) if (--id[v] == 0) topo.push_back(v);
            for (int u : topo) for (int v : adj[u]) { anc[v].set(u); anc[v] |= anc[u]; }
            for (int i = N - 1; i >= 0; --i) { int u = topo[i]; for (int v : adj[u]) { desc[u].set(v); desc[u] |= desc[v]; } }
        } else for (int i = 1; i <= N; ++i) topo.push_back(i);
        for (int i = 1; i <= N; ++i) {
            L[i] = std::max(1, data.l[i]); Rb[i] = std::min(N, data.r[i]);
            if (has_dag) { L[i] = std::max(L[i], (int)anc[i].count() + 1); Rb[i] = std::min(Rb[i], N - (int)desc[i].count()); }
        }
        Vi cnt(N + 2, 0); bool ch = true;
        for (int g = 0; ch && g < N + 5; ++g) {
            ch = false;
            if (has_dag) {
                for (int u : topo) for (int v : adj[u]) if (L[u] + 1 > L[v]) { L[v] = L[u] + 1; ch = true; }
                for (int i = N - 1; i >= 0; --i) { int u = topo[i], ru = Rb[u]; for (int v : adj[u]) ru = std::min(ru, Rb[v] - 1); if (ru < Rb[u]) { Rb[u] = ru; ch = true; } }
            }
            std::fill(cnt.begin(), cnt.end(), 0); for (int i = 1; i <= N; ++i) ++cnt[std::clamp(Rb[i], 1, N)];
            for (int p = 1, c = 0; p < N; ++p) { c += cnt[p]; if (c == p) for (int y = 1; y <= N; ++y) if (Rb[y] > p && L[y] <= p) { L[y] = p + 1; ch = true; } }
            std::fill(cnt.begin(), cnt.end(), 0); for (int i = 1; i <= N; ++i) ++cnt[std::clamp(L[i], 1, N)];
            for (int p = N, c = 0; p > 1; --p) { c += cnt[p]; if (c == N - p + 1) for (int y = 1; y <= N; ++y) if (L[y] < p && Rb[y] >= p) { Rb[y] = p - 1; ch = true; } }
        }
        i64 sp = 0, cc = 0, cv = 0;
        for (int i = 1; i <= N; ++i) { sp += data.p_in[i]; cc += data.p_out[i] * data.O[i]; }
        cc += data.L0 * sp;
        for (int i = 1; i <= N; ++i) for (int j = i + 1; j <= N; ++j) {
            bool ibj = (has_dag && desc[i].test(j)) || (Rb[i] < L[j]);
            bool jbi = (has_dag && anc[i].test(j)) || (Rb[j] < L[i]);
            if (ibj) cv += data.O[i] * data.p_in[j]; else if (jbi) cv += data.O[j] * data.p_in[i]; else cv += std::min(data.O[i] * data.p_in[j], data.O[j] * data.p_in[i]);
            if (!jbi && std::max(L[i] + 1, L[j]) <= std::min(Rb[i] + 1, Rb[j]) && (!has_dag || (desc[i] & anc[j]).none())) valid_out[i].push_back(j);
            if (!ibj && std::max(L[j] + 1, L[i]) <= std::min(Rb[j] + 1, Rb[i]) && (!has_dag || (desc[j] & anc[i]).none())) valid_out[j].push_back(i);
        }
        rho_B = (double)(cc + cv) * inv_B;
    }

    double alpha_cost() const { double t = std::clamp((rho_B - 0.50) / 0.45, 0.0, 1.0); return 0.25 + 1.75 * t * t; }
    double cand_w(int u, int v, double inv_qg, double ac) const {
        u32 pk = SR[u * stride + v];
        double w = (pk >> 10U) * (1e-3 * inv_qg) - (pk & 1023U) * 2e-6;
        if ((!has_dag || !desc[u].test(v)) && Rb[u] >= L[v]) {
            i64 dc = data.O[u] * data.p_in[v] - data.O[v] * data.p_in[u];
            if (dc > 0) w -= ac * dc * inv_B; else if (dc < 0) w -= 0.35 * ac * dc * inv_B;
        }
        return w;
    }
    int compute_dcrit(int k, const Vi& rem_R) const {
        int c = 0; for (int d = 1; d < k; ++d) c += rem_R[d];
        for (int d = k; d <= N; ++d) { c += rem_R[d]; if (c >= d - k + 1) return d; }
        return N;
    }
    double eval_pts(const Vi& pi, bool& feas) const {
        Vi pos(N + 1, 0); i64 t = data.L0, cost = 0, G = 0, E = 0; int vi = 0, vd = 0;
        for (int k = 1; k <= N; ++k) { int a = pi[k]; pos[a] = k; if (k < data.l[a] || k > data.r[a]) ++vi; cost += data.p_in[a] * t + data.p_out[a] * data.O[a]; t += data.O[a]; }
        for (auto& e : data.edges) if (!(pos[e.first] < pos[e.second])) ++vd;
        for (int k = 1; k < N; ++k) { u32 pk = SR[pi[k] * stride + pi[k + 1]]; G += pk >> 10U; E += pk & 1023U; }
        feas = (vi == 0 && vd == 0 && cost <= data.B);
        return 100.0 * ((Q_sum + G * 1e-3) / U) * std::exp(-cost * inv_B - E * 2e-6);
    }

    // Run Hungarian with optional row permutation to test when BIG gets touched!
    void run_hung(double G_ref, bool big_new, bool rev_rows, Vi& match_next, double& max_pot, double& max_rc_err, std::vector<Vi>& top12_out) const {
        double inv_qg = 1.0 / std::max(10.0, Q_sum + G_ref), ac = alpha_cost();
        int sz = N + 1; const double INF = 1e300;
        std::vector<double> C(sz * sz, INF);
        double maw = 0.0;
        for (int u = 1; u <= N; ++u) for (int v : valid_out[u]) { double w = cand_w(u, v, inv_qg, ac); C[(u - 1) * sz + (v - 1)] = -w; maw = std::max(maw, std::abs(w)); }
        double BIG = big_new ? std::max(100.0, 50.0 * maw * N) : std::max(1e9, 100.0 * maw + 1e6);
        for (double& x : C) if (x >= 1e299) x = BIG;
        bool as = false, ae = false;
        for (int i = 1; i <= N; ++i) {
            if (Rb[i] == N) { C[(i - 1) * sz + N] = 0.0; ae = true; }
            if (L[i] == 1) { C[N * sz + (i - 1)] = 0.0; as = true; }
        }
        if (!ae) for (int i = 1; i <= N; ++i) C[(i - 1) * sz + N] = 0.0;
        if (!as) for (int i = 1; i <= N; ++i) C[N * sz + (i - 1)] = 0.0;
        C[N * sz + N] = BIG;

        // Permute rows if rev_rows
        Vi perm(sz); std::iota(perm.begin(), perm.end(), 0);
        if (rev_rows) std::reverse(perm.begin(), perm.end());
        std::vector<double> Cp(sz * sz);
        for (int i = 0; i < sz; ++i) for (int j = 0; j < sz; ++j) Cp[i * sz + j] = C[perm[i] * sz + j];

        std::vector<double> up(sz + 1, 0.0), vp(sz + 1, 0.0), mv(sz + 1, 0.0);
        Vi pc(sz + 1, 0), way(sz + 1, 0); std::vector<uint8_t> us(sz + 1, 0);
        for (int i = 1; i <= sz; ++i) {
            pc[0] = i; int j0 = 0; std::fill(mv.begin(), mv.end(), INF); std::fill(us.begin(), us.end(), 0);
            do {
                us[j0] = 1; int i0 = pc[j0], j1 = 0; const double* rp = Cp.data() + (i0 - 1) * sz;
                double ui0 = up[i0], delta = INF;
                for (int j = 1; j <= sz; ++j) if (!us[j]) {
                    double cv = rp[j - 1] - ui0 - vp[j];
                    if (cv < mv[j]) { mv[j] = cv; way[j] = j0; }
                    if (mv[j] < delta) { delta = mv[j]; j1 = j; }
                }
                if (j1 == 0) break;
                for (int j = 0; j <= sz; ++j) { if (us[j]) { up[pc[j]] += delta; vp[j] -= delta; } else mv[j] -= delta; }
                j0 = j1;
            } while (pc[j0] != 0);
            while (j0 != 0) { int j1 = way[j0]; pc[j0] = pc[j1]; j0 = j1; }
        }
        max_pot = 0; max_rc_err = 0;
        for (int i = 1; i <= sz; ++i) max_pot = std::max({max_pot, std::abs(up[i]), std::abs(vp[i])});
        match_next.assign(N + 1, 0);
        std::vector<double> u_orig(sz + 1, 0.0);
        for (int i = 0; i < sz; ++i) u_orig[perm[i] + 1] = up[i + 1];
        for (int j = 1; j <= sz; ++j) {
            int orig_r = perm[pc[j] - 1];
            double rc = C[orig_r * sz + (j - 1)] - u_orig[orig_r + 1] - vp[j];
            max_rc_err = std::max(max_rc_err, std::abs(rc));
            if (orig_r < N && j <= N) match_next[orig_r + 1] = j;
        }
        top12_out.assign(N + 1, {});
        for (int u = 1; u <= N; ++u) {
            std::vector<std::pair<double, int>> b;
            for (int v : valid_out[u]) b.push_back({C[(u - 1) * sz + (v - 1)] - u_orig[u] - vp[v], v});
            std::sort(b.begin(), b.end());
            for (size_t k = 0; k < std::min<size_t>(12, b.size()); ++k) top12_out[u].push_back(b[k].second);
        }
    }

    // Hungarian-Guided Constructive (adds bonus for matched arc prev -> u, plus RC-guided mode)
    Vi build_hung_guided(const Vi& match_next, double bonus, double w_sm) const {
        Vi pi(N + 2, 0), in_deg = base_in_deg, avail, rem_R(N + 2, 0);
        for (int i = 1; i <= N; ++i) { if (in_deg[i] == 0) avail.push_back(i); ++rem_R[std::clamp(Rb[i], 1, N)]; }
        double q_scale = 1.0 / std::max(100.0, Q_sum + 25.0 * N), inv_es = 1.0 / std::max(1e-4, 50.0 * q_scale), ac = alpha_cost();
        int prev = 0;
        for (int k = 1; k <= N; ++k) {
            int dc = compute_dcrit(k, rem_R); bool hr = false, ha = false;
            for (int u : avail) if (Rb[u] <= dc) { ha = true; if (L[u] <= k) { hr = true; break; } }
            int bi = -1; double bk1 = 1e300;
            for (size_t idx = 0; idx < avail.size(); ++idx) {
                int u = avail[idx];
                if ((ha && Rb[u] > dc) || (hr && L[u] > k)) continue;
                double ep = (L[u] > k) ? (L[u] - k) * 1e6 : 0.0;
                double cw = (prev > 0) ? cand_w(prev, u, q_scale, ac) * inv_es : 0.0;
                double mb = (prev > 0 && match_next[prev] == u) ? bonus : 0.0;
                double k1 = ep + w_sm * smith_rank[u] - cw - mb;
                if (k1 < bk1) { bk1 = k1; bi = (int)idx; }
            }
            int ch = avail[bi]; avail[bi] = avail.back(); avail.pop_back();
            pi[k] = ch; --rem_R[std::clamp(Rb[ch], 1, N)]; prev = ch;
            if (has_dag) for (int v : adj[ch]) if (--in_deg[v] == 0) avail.push_back(v);
        }
        return pi;
    }
};

int main() {
    std::vector<std::string> files;
    for (auto& e : std::filesystem::directory_iterator("tests/generated"))
        if (e.path().extension() == ".in") files.push_back(e.path().string());
    std::sort(files.begin(), files.end());

    std::printf("=== CHECK (a) REVERSED-ROW & NORMAL-ROW MAX POTENTIAL (WHEN DOES BIG=1e9 CORRUPT RC?) ===\n");
    std::printf("%-28s | %3s | %9s %9s | %9s %9s | %7s | %7s %7s\n",
                "Test", "N", "potOld_N", "potOld_R", "errOld_R", "errNew_R", "drop12R", "HG_Pts", "HG_ok");
    int big_touched_normal = 0, big_touched_rev = 0;
    double max_drop_rev = 0.0;
    int hg_feas = 0; double sum_hg = 0.0;
    for (const auto& p : files) {
        std::string fn = std::filesystem::path(p).filename().string();
        ProblemData d = read_file_instance(p);
        FastCtx ctx(d);
        double est = 0; for (int u = 1; u <= d.N; ++u) { i64 bs = 0; for (int v : ctx.valid_out[u]) bs = std::max(bs, (i64)(ctx.SR[u * ctx.stride + v] >> 10U)); est += bs * 1e-3; }
        double G_ref = std::max(1.0, 0.7 * est);
        Vi mn1, mn2, mn3; double p_old_n, e_old_n, p_old_r, e_old_r, p_new_r, e_new_r;
        std::vector<Vi> t_old_n, t_old_r, t_new_r;
        ctx.run_hung(G_ref, false, false, mn1, p_old_n, e_old_n, t_old_n);
        ctx.run_hung(G_ref, false, true, mn2, p_old_r, e_old_r, t_old_r);
        ctx.run_hung(G_ref, true, true, mn3, p_new_r, e_new_r, t_new_r);
        if (p_old_n > 1e5) ++big_touched_normal;
        if (p_old_r > 1e5) ++big_touched_rev;
        int tot = 0, drop = 0;
        for (int u = 1; u <= d.N; ++u) {
            tot += (int)t_new_r[u].size();
            for (int v : t_new_r[u]) if (std::find(t_old_r[u].begin(), t_old_r[u].end(), v) == t_old_r[u].end()) ++drop;
        }
        double dp = tot > 0 ? 100.0 * drop / tot : 0.0;
        max_drop_rev = std::max(max_drop_rev, dp);

        // Best of 4 Hungarian-guided constructive variants
        double best_hg = -1.0; bool any_ok = false;
        for (double wsm : {0.2, 0.6, 1.2, 2.5}) {
            for (double bon : {0.3, 1.0, 2.5}) {
                Vi pi = ctx.build_hung_guided(mn3, bon, wsm);
                bool ok = false; double pts = ctx.eval_pts(pi, ok);
                if (ok && pts > best_hg) { best_hg = pts; any_ok = true; }
            }
        }
        if (any_ok) { ++hg_feas; sum_hg += best_hg; }
        std::printf("%-28s | %3d | %9.2e %9.2e | %9.2e %9.2e | %6.2f%% | %7.3f %7s\n",
                    fn.c_str(), d.N, p_old_n, p_old_r, e_old_r, e_new_r, dp, any_ok ? best_hg : 0.0, any_ok ? "YES" : "NO");
    }
    std::printf("Summary: BIG touched normal=%d/25, reversed=%d/25, max_drop12_rev=%.2f%% | HungGuided feas=%d/25, avg_pts=%.3f\n",
                big_touched_normal, big_touched_rev, max_drop_rev, hg_feas, hg_feas > 0 ? sum_hg / hg_feas : 0.0);
    return 0;
}
