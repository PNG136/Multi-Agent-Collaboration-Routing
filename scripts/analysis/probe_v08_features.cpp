// Probe 0: Feature extractor & Candidate-Blindness tester across all 33 tests vs BKS DB
// Based cleanly on v06 preprocess/Hungarian without modifying src/ or submit/.
// Compile: g++ -O2 -std=c++17 -Isrc scripts/analysis/probe_v08_features.cpp -o scripts/analysis/probe_v08_features.exe

#include <algorithm>
#include <bitset>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "input.hpp"

using i64 = int64_t;
using u32 = uint32_t;
using Vi = std::vector<int>;
using Bs = std::bitset<512>;
using std::abs;
using std::clamp;
using std::fill;
using std::max;
using std::min;
using std::sort;

struct ProbeCtx {
    const ProblemData& data;
    const i64 *O_, *Pi_, *Po_;
    int N, st;
    bool has_dag = false;
    double Q_sum = 0.0, inv_B = 1.0, avg_w = 0.0, avg_valid_deg = 0.0;
    double frac_S_gt80 = 0.0, o_tail_ratio = 1.0, p_tail_ratio = 1.0, pinned_pct = 0.0;

    std::vector<u32> SR;
    std::vector<Vi> adj, valid_out;
    Vi base_in, topo, L, Rb, sidx;
    std::vector<i64> SO, SP;
    std::vector<Bs> anc, desc;
    std::vector<double> sratio, sr_s;
    i64 C_lb = 0;
    double rho_B = 0.0, g_init_ref = 1.0;

    explicit ProbeCtx(const ProblemData& d)
        : data(d), O_(d.O.data()), Pi_(d.p_in.data()), Po_(d.p_out.data()),
          N(d.N), st(d.N + 1), has_dag(d.M > 0), SR(size_t(d.N + 1) * (d.N + 1), 0U),
          adj(d.N + 1), valid_out(d.N + 1), base_in(d.N + 1, 0), L(d.N + 1, 1), Rb(d.N + 1, d.N),
          sidx(d.N + 1, 0), SO(d.N + 1, 0), SP(d.N + 1, 0),
          anc(d.N + 1), desc(d.N + 1), sratio(d.N + 1, 0.0), sr_s(d.N + 1, 0.0) {
        inv_B = 1.0 / double(d.B);
        i64 cnt80 = 0;
        for (int i = 1; i <= N; ++i) { Q_sum += d.Q[i]; sratio[i] = double(O_[i]) / double(Pi_[i]); }
        for (int i = 1; i <= N; ++i) {
            int row = i * st;
            for (int j = 1; j <= N; ++j) {
                u32 sm = u32(std::llround(d.S[row + j] * 1000.0));
                u32 rm = u32(std::llround(d.R[row + j] * 1000.0));
                SR[row + j] = (sm << 10U) | (rm & 1023U);
                if (i != j && sm > 80000U) ++cnt80;
            }
        }
        frac_S_gt80 = (N > 1) ? double(cnt80) / double(N * (N - 1)) : 0.0;

        std::vector<i64> os(O_ + 1, O_ + N + 1), ps(Pi_ + 1, Pi_ + N + 1);
        sort(os.begin(), os.end());
        sort(ps.begin(), ps.end());
        i64 o_med = max<i64>(1, os[N / 2]), o_p95 = os[min(N - 1, (N * 95) / 100)];
        i64 p_med = max<i64>(1, ps[N / 2]), p_p95 = ps[min(N - 1, (N * 95) / 100)];
        o_tail_ratio = double(o_p95) / double(o_med);
        p_tail_ratio = double(p_p95) / double(p_med);
    }

    inline double ew(int u, int v, double inv_qg) const noexcept {
        u32 pk = SR[u * st + v];
        return double(pk >> 10U) * (1e-3 * inv_qg) - double(pk & 1023U) * 2e-6;
    }

    inline i64 disp_meet(int u, int v) const noexcept {
        int a = sidx[u], b = sidx[v], lo = min(a, b), hi = max(a, b);
        if (hi - lo <= 1) return 0;
        double ruv = double(O_[u] + O_[v]) / double(Pi_[u] + Pi_[v]);
        int l = lo, r = hi - 1, m = lo;
        while (l <= r) {
            int mid = (l + r) >> 1;
            if (sr_s[mid] <= ruv) { m = mid; l = mid + 1; } else r = mid - 1;
        }
        int ul = (a < b) ? u : v, uh = (a < b) ? v : u;
        i64 lc = (SO[m] - SO[lo]) * Pi_[ul] - O_[ul] * (SP[m] - SP[lo]);
        i64 rc = O_[uh] * (SP[hi - 1] - SP[m]) - (SO[hi - 1] - SO[m]) * Pi_[uh];
        return max<i64>(0, lc) + max<i64>(0, rc);
    }

    inline double cand_w(int u, int v, double inv_qg, double ac, double bd) const noexcept {
        double w = ew(u, v, inv_qg);
        if ((!has_dag || !desc[u].test(v)) && Rb[u] >= L[v]) {
            i64 dc = O_[u] * Pi_[v] - O_[v] * Pi_[u];
            if (dc > 0) w -= ac * double(dc) * inv_B;
            w -= (bd * ac) * double(disp_meet(u, v)) * inv_B;
        }
        return w;
    }

    void preprocess() {
        Vi s_ord(N);
        for (int i = 0; i < N; ++i) s_ord[i] = i + 1;
        sort(s_ord.begin(), s_ord.end(), [&](int a, int b) {
            if (sratio[a] != sratio[b]) return sratio[a] < sratio[b];
            if (Pi_[a] != Pi_[b]) return Pi_[a] > Pi_[b];
            return a < b;
        });
        for (int i = 0; i < N; ++i) {
            int u = s_ord[i], k = i + 1;
            sidx[u] = k; sr_s[k] = sratio[u];
            SO[k] = SO[k - 1] + O_[u]; SP[k] = SP[k - 1] + Pi_[u];
        }
        topo.reserve(N);
        if (has_dag) {
            for (const auto& e : data.edges) { adj[e.first].push_back(e.second); ++base_in[e.second]; }
            Vi id = base_in;
            for (int i = 1; i <= N; ++i) if (id[i] == 0) topo.push_back(i);
            for (size_t h = 0; h < topo.size(); ++h)
                for (int v : adj[topo[h]]) if (--id[v] == 0) topo.push_back(v);
            for (int u : topo) for (int v : adj[u]) { anc[v].set(u); anc[v] |= anc[u]; }
            for (int i = N - 1; i >= 0; --i) { int u = topo[i]; for (int v : adj[u]) { desc[u].set(v); desc[u] |= desc[v]; } }
        } else for (int i = 1; i <= N; ++i) topo.push_back(i);

        for (int i = 1; i <= N; ++i) {
            L[i] = max(1, data.l[i]); Rb[i] = min(N, data.r[i]);
            if (has_dag) { L[i] = max(L[i], int(anc[i].count()) + 1); Rb[i] = min(Rb[i], N - int(desc[i].count())); }
        }
        Vi cnt(N + 2, 0);
        bool ch = true;
        for (int g = 0; ch && g < N + 5; ++g) {
            ch = false;
            if (has_dag) {
                for (int u : topo) for (int v : adj[u]) if (L[u] + 1 > L[v]) { L[v] = L[u] + 1; ch = true; }
                for (int i = N - 1; i >= 0; --i) {
                    int u = topo[i], ru = Rb[u];
                    for (int v : adj[u]) ru = min(ru, Rb[v] - 1);
                    if (ru < Rb[u]) { Rb[u] = ru; ch = true; }
                }
            }
            fill(cnt.begin(), cnt.end(), 0);
            for (int i = 1; i <= N; ++i) ++cnt[clamp(Rb[i], 1, N)];
            for (int p = 1, c = 0; p < N; ++p) { c += cnt[p]; if (c == p) for (int y = 1; y <= N; ++y) if (Rb[y] > p && L[y] <= p) { L[y] = p + 1; ch = true; } }
            fill(cnt.begin(), cnt.end(), 0);
            for (int i = 1; i <= N; ++i) ++cnt[clamp(L[i], 1, N)];
            for (int p = N, c = 0; p > 1; --p) { c += cnt[p]; if (c == N - p + 1) for (int y = 1; y <= N; ++y) if (L[y] < p && Rb[y] >= p) { Rb[y] = p - 1; ch = true; } }
        }

        auto calc_aw = [&]() { double sw = 0.0; for (int i = 1; i <= N; ++i) sw += double(Rb[i] - L[i] + 1); return N > 0 ? sw / double(N) : 0.0; };
        avg_w = calc_aw();

        std::vector<Bs> pAnc = anc, pDesc = desc;
        if (N >= 4 && (has_dag || avg_w < 0.60 * double(N))) {
            Vi ord(N), rcnt(N + 2, 0);
            for (int i = 0; i < N; ++i) ord[i] = i + 1;
            for (int it = 0; it < 6; ++it) {
                Vi bL = L, bR = Rb;
                bool any = false, addp = false;
                for (int u = 1; u <= N; ++u) {
                    int ru = Rb[u];
                    for (int v = 1; v <= N; ++v) if (u != v && ru < L[v] && !pDesc[u].test(v)) { pDesc[u].set(v); pAnc[v].set(u); addp = any = true; }
                }
                if (addp) {
                    sort(ord.begin(), ord.end(), [&](int a, int b) { return L[a] != L[b] ? L[a] < L[b] : Rb[a] < Rb[b]; });
                    for (int sw = 0; sw < 2; ++sw) {
                        for (int u : ord) for (int v = 1; v <= N; ++v) if (pDesc[u].test(v)) pAnc[v] |= pAnc[u];
                        for (int i = N - 1; i >= 0; --i) { int u = ord[i]; for (int v = 1; v <= N; ++v) if (pDesc[u].test(v)) pDesc[u] |= pDesc[v]; }
                    }
                }
                for (int i = 1; i <= N; ++i) {
                    int nl = int(pAnc[i].count()) + 1, nr = N - int(pDesc[i].count());
                    if (nl > L[i]) { L[i] = nl; any = true; }
                    if (nr < Rb[i]) { Rb[i] = nr; any = true; }
                }
                for (int u = 1; u <= N; ++u) for (int v = 1; v <= N; ++v) if (pDesc[u].test(v)) {
                    if (L[u] + 1 > L[v]) { L[v] = L[u] + 1; any = true; }
                    if (Rb[v] - 1 < Rb[u]) { Rb[u] = Rb[v] - 1; any = true; }
                }
                for (int a = 1; a <= N; ++a) {
                    fill(rcnt.begin() + a, rcnt.begin() + N + 1, 0);
                    for (int i = 1; i <= N; ++i) if (L[i] >= a) ++rcnt[clamp(Rb[i], a, N)];
                    for (int b = a, c = 0; b <= N; ++b) {
                        c += rcnt[b];
                        if (c == b - a + 1 && (a > 1 || b < N)) {
                            for (int y = 1; y <= N; ++y) {
                                int ly = L[y], ry = Rb[y];
                                if (ly >= a && ry <= b) continue;
                                if (ly >= a && ly <= b && ry > b) { L[y] = b + 1; any = true; }
                                else if (ry >= a && ry <= b && ly < a) { Rb[y] = a - 1; any = true; }
                            }
                        }
                    }
                }
                bool ok = true;
                for (int i = 1; i <= N; ++i) if (L[i] > Rb[i]) { ok = false; break; }
                if (!ok) { L = std::move(bL); Rb = std::move(bR); break; }
                if (!any) break;
            }
            avg_w = calc_aw();
        }

        int pin = 0;
        for (int i = 1; i <= N; ++i) if (L[i] == Rb[i]) ++pin;
        pinned_pct = 100.0 * double(pin) / double(N);

        i64 sp = 0, cc = 0, cv = 0, tot_deg = 0;
        for (int i = 1; i <= N; ++i) { sp += Pi_[i]; cc += Po_[i] * O_[i]; }
        cc += data.L0 * sp;
        for (int i = 1; i <= N; ++i) {
            const auto &di = pDesc[i], &ai = pAnc[i];
            int li = L[i], ri = Rb[i];
            for (int j = i + 1; j <= N; ++j) {
                int lj = L[j], rj = Rb[j];
                bool ibj = di.test(j) || (ri < lj), jbi = ai.test(j) || (rj < li);
                if (ibj) cv += O_[i] * Pi_[j];
                else if (jbi) cv += O_[j] * Pi_[i];
                else cv += min(O_[i] * Pi_[j], O_[j] * Pi_[i]);
                if (!jbi && max(li + 1, lj) <= min(ri + 1, rj) && (di & pAnc[j]).none()) { valid_out[i].push_back(j); ++tot_deg; }
                if (!ibj && max(lj + 1, li) <= min(rj + 1, ri) && (pDesc[j] & ai).none()) { valid_out[j].push_back(i); ++tot_deg; }
            }
        }
        avg_valid_deg = double(tot_deg) / double(N);
        C_lb = cc + cv;
        rho_B = double(C_lb) * inv_B;

        double est_S = 0.0;
        for (int u = 1; u <= N; ++u) {
            i64 bs = 0;
            for (int v : valid_out[u]) bs = max(bs, i64(SR[u * st + v] >> 10U));
            est_S += double(bs) * 1e-3;
        }
        g_init_ref = max(1.0, 0.7 * est_S);
    }

    void build_cands(double G_ref, double ac, double bd, int K_SD, int K_RC, int K_RAW,
                     std::vector<Vi>& cand_out, std::vector<Vi>& cand_in) const {
        double inv_qg = 1.0 / max(10.0, Q_sum + G_ref);
        int sz = N + 1;
        const double INF = std::numeric_limits<double>::infinity();
        std::vector<double> C(size_t(sz) * sz, INF);
        double maw = 0.0;
        for (int u = 1; u <= N; ++u) {
            double* row = C.data() + size_t(u - 1) * sz;
            for (int v : valid_out[u]) {
                double w = cand_w(u, v, inv_qg, ac, bd);
                row[v - 1] = -w;
                maw = max(maw, abs(w));
            }
        }
        const double BIG = max(100.0, 50.0 * maw * double(N));
        for (double& x : C) if (!std::isfinite(x)) x = BIG;

        bool as = false, ae = false;
        for (int i = 1; i <= N; ++i) {
            if (Rb[i] == N) { C[size_t(i - 1) * sz + N] = 0.0; ae = true; }
            if (L[i] == 1) { C[size_t(N) * sz + (i - 1)] = 0.0; as = true; }
        }
        if (!ae) for (int i = 1; i <= N; ++i) C[size_t(i - 1) * sz + N] = 0.0;
        if (!as) for (int i = 1; i <= N; ++i) C[size_t(N) * sz + (i - 1)] = 0.0;
        C[size_t(N) * sz + N] = BIG;

        std::vector<double> up(sz + 1, 0.0), vp(sz + 1, 0.0), mv(sz + 1, 0.0);
        Vi pc(sz + 1, 0), way(sz + 1, 0);
        std::vector<uint8_t> us(sz + 1, 0);
        for (int i = 1; i <= sz; ++i) {
            pc[0] = i; int j0 = 0;
            fill(mv.begin(), mv.end(), INF); fill(us.begin(), us.end(), 0);
            do {
                us[j0] = 1;
                int i0 = pc[j0], j1 = 0;
                const double* rp = C.data() + size_t(i0 - 1) * sz;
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

        cand_out.assign(N + 1, {});
        cand_in.assign(N + 1, {});
        using Pdi = std::pair<double, int>;
        auto merge_3ch = [&](std::vector<Pdi>& sdb, std::vector<Pdi>& rcb, std::vector<Pdi>& rawb, Vi& dst, Vi& mk, int ts) {
            auto tk = [](std::vector<Pdi>& b, int lim) {
                size_t k = min<size_t>(b.size(), size_t(lim));
                if (b.size() > k) { std::partial_sort(b.begin(), b.begin() + ptrdiff_t(k), b.end()); b.resize(k); }
                else sort(b.begin(), b.end());
            };
            tk(sdb, K_SD); tk(rcb, K_RC); tk(rawb, K_RAW);
            dst.clear(); dst.reserve(sdb.size() + rcb.size() + rawb.size());
            size_t mx = max({sdb.size(), rcb.size(), rawb.size()});
            for (size_t i = 0; i < mx; ++i) {
                if (i < sdb.size() && mk[sdb[i].second] != ts) { mk[sdb[i].second] = ts; dst.push_back(sdb[i].second); }
                if (i < rcb.size() && mk[rcb[i].second] != ts) { mk[rcb[i].second] = ts; dst.push_back(rcb[i].second); }
                if (i < rawb.size() && mk[rawb[i].second] != ts) { mk[rawb[i].second] = ts; dst.push_back(rawb[i].second); }
            }
        };

        Vi mk(N + 1, 0); int ts = 0;
        std::vector<Pdi> sdb, rcb, rawb; sdb.reserve(N); rcb.reserve(N); rawb.reserve(N);
        std::vector<Vi> vin(N + 1);
        for (int u = 1; u <= N; ++u) {
            const double* rp = C.data() + size_t(u - 1) * sz;
            double ui = up[u]; sdb.clear(); rcb.clear(); rawb.clear();
            for (int v : valid_out[u]) {
                double cij = rp[v - 1];
                sdb.push_back({cij, v});
                rcb.push_back({cij - ui - vp[v], v});
                rawb.push_back({-ew(u, v, inv_qg), v});
                vin[v].push_back(u);
            }
            merge_3ch(sdb, rcb, rawb, cand_out[u], mk, ++ts);
        }
        for (int v = 1; v <= N; ++v) {
            double vj = vp[v]; sdb.clear(); rcb.clear(); rawb.clear();
            for (int u : vin[v]) {
                double cij = C[size_t(u - 1) * sz + (v - 1)];
                sdb.push_back({cij, u});
                rcb.push_back({cij - up[u] - vj, u});
                rawb.push_back({-ew(u, v, inv_qg), u});
            }
            merge_3ch(sdb, rcb, rawb, cand_in[v], mk, ++ts);
        }
    }
};

struct Cfg {
    std::string name;
    double ac_floor; // -1 = v06 original
    double bd_floor; // -1 = v06 original
    int k_sd, k_rc, k_raw;
    bool adaptive_k;
};

int main(int argc, char** argv) {
    // Args: --bks-pi <file_with_N_ints> --cur-pi <file_with_N_ints> --gref <G>
    // Reads instance from stdin.
    std::string bks_file, cur_file;
    double g_ref = -1.0;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--bks-pi" && i + 1 < argc) bks_file = argv[++i];
        else if (a == "--cur-pi" && i + 1 < argc) cur_file = argv[++i];
        else if (a == "--gref" && i + 1 < argc) g_ref = std::stod(argv[++i]);
    }
    ProblemData data = read_input();
    ProbeCtx ctx(data);
    ctx.preprocess();
    if (g_ref <= 0.0) g_ref = ctx.g_init_ref;

    Vi bks_pi, cur_pi;
    {
        std::ifstream f(bks_file); int x; while (f >> x) bks_pi.push_back(x);
    }
    {
        std::ifstream f(cur_file); int x; while (f >> x) cur_pi.push_back(x);
    }

    // Build diff edges (BKS \ Cur) and all BKS edges
    std::vector<std::pair<int, int>> all_bks, diff_edges;
    std::vector<int> cur_nxt(data.N + 1, 0);
    for (int i = 0; i + 1 < int(cur_pi.size()); ++i) cur_nxt[cur_pi[i]] = cur_pi[i + 1];
    for (int i = 0; i + 1 < int(bks_pi.size()); ++i) {
        int u = bks_pi[i], v = bks_pi[i + 1];
        all_bks.push_back({u, v});
        if (cur_nxt[u] != v) diff_edges.push_back({u, v});
    }

    std::vector<Cfg> cfgs = {
        {"v06_orig",          -1.0, -1.0, 14, 10, 8, false},
        {"ac085_bd08_k14",    0.85, 0.08, 14, 10, 8, false},
        {"ac100_bd10_k14",    1.00, 0.10, 14, 10, 8, false},
        {"ac115_bd12_k14",    1.15, 0.12, 14, 10, 8, false},
        {"ac100_bd14_k14",    1.00, 0.14, 14, 10, 8, false},
        {"ac100_bd10_ad20",   1.00, 0.10, 20, 14, 12, true},
        {"ac100_bd14_ad24",   1.00, 0.14, 24, 16, 12, true},
        {"ac115_bd14_ad24",   1.15, 0.14, 24, 16, 12, true},
        {"oracle_k28_acOrig", -1.0, -1.0, 28, 18, 14, false},
    };

    double t_ac = clamp((ctx.rho_B - 0.50) / 0.45, 0.0, 1.0);
    double t_bd = clamp((ctx.rho_B - 0.65) / 0.33, 0.0, 1.0);

    std::cout << std::fixed << std::setprecision(4)
              << "{\"N\":" << data.N
              << ",\"M\":" << data.M
              << ",\"has_dag\":" << (ctx.has_dag ? 1 : 0)
              << ",\"avg_w\":" << ctx.avg_w
              << ",\"avg_w_frac\":" << (ctx.avg_w / double(data.N))
              << ",\"avg_valid_deg\":" << ctx.avg_valid_deg
              << ",\"rho_B\":" << ctx.rho_B
              << ",\"frac_S_gt80\":" << ctx.frac_S_gt80
              << ",\"o_tail\":" << ctx.o_tail_ratio
              << ",\"p_tail\":" << ctx.p_tail_ratio
              << ",\"pinned_pct\":" << ctx.pinned_pct
              << ",\"diff_edges\":" << diff_edges.size()
              << ",\"cfgs\":{";

    for (size_t ci = 0; ci < cfgs.size(); ++ci) {
        const auto& c = cfgs[ci];
        double ac = (c.ac_floor < 0.0) ? (0.25 + 1.75 * t_ac * t_ac) : max(c.ac_floor, c.ac_floor + (2.0 - c.ac_floor) * t_ac * t_ac);
        double bd = (c.bd_floor < 0.0) ? (0.05 + 0.23 * t_bd * t_bd) : max(c.bd_floor, c.bd_floor + (0.28 - c.bd_floor) * t_bd * t_bd);
        int ksd = c.k_sd, krc = c.k_rc, kraw = c.k_raw;
        if (c.adaptive_k && !(ctx.avg_valid_deg > 180.0 && ctx.rho_B < 0.90)) {
            ksd = 14; krc = 10; kraw = 8;
        }
        std::vector<Vi> co, cin;
        ctx.build_cands(g_ref, ac, bd, ksd, krc, kraw, co, cin);
        auto has_v = [](const Vi& vec, int x) { return std::find(vec.begin(), vec.end(), x) != vec.end(); };
        int mout = 0, mboth = 0, aboth = 0;
        for (auto [u, v] : diff_edges) {
            bool in_o = has_v(co[u], v), in_i = has_v(cin[v], u);
            if (!in_o) ++mout;
            if (!in_o && !in_i) ++mboth;
        }
        for (auto [u, v] : all_bks) {
            if (!has_v(co[u], v) && !has_v(cin[v], u)) ++aboth;
        }
        double bo = diff_edges.empty() ? 0.0 : (100.0 * double(mout) / double(diff_edges.size()));
        double bb = diff_edges.empty() ? 0.0 : (100.0 * double(mboth) / double(diff_edges.size()));
        double ab = 100.0 * double(aboth) / double(max<size_t>(1, all_bks.size()));
        if (ci) std::cout << ",";
        std::cout << "\"" << c.name << "\":{\"out\":" << std::setprecision(2) << bo
                  << ",\"both\":" << bb << ",\"all_both\":" << ab << "}";
    }
    std::cout << "}}\n";
    return 0;
}
