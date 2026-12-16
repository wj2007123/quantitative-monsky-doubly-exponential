// High-performance C++17 planar-skeleton search & evolutionary topology mutator
// for the Quantitative Monsky Problem at n = 11 triangles (d = 9 parameters).
//
// Modes:
//   1. Exhaustive layer mode (for N=9, 10, 11):
//      search_n11.exe exhaustive <N> <threads> <starts> <out_jsonl> [B_min] [B_max] [report_thresh]
//   2. Evolutionary / MCMC exploration mode (for N=12, 13 where A000109 is huge):
//      search_n11.exe evolve <N> <threads> <starts> <seconds> <out_jsonl> [B_min] [B_max] [report_thresh]
//
// Strictly respects thread cap (pass <= 14 threads).
// Every candidate topology is 100% checked for:
//   - Valid simple bounded faces (exactly 11 faces)
//   - Disjoint straight-angle T-node assignments
//   - Acyclic OR cyclic (I - M) X = B linear solvability
//   - D4-invariant 64-bit structural deduplication
//   - Multi-start 9D Levenberg-Marquardt + active-set 2-level minimax Newton polish!

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>

static constexpr int N_TRI = 11;
static constexpr int D_PAR = 9;
static constexpr int MAXN = 16; // N <= 13, V = N+1 <= 14

// ---------------------------------------------------------------------------
// Step 1: 3-Connected Maximal Planar Graph Representation & Edge Flips
// ---------------------------------------------------------------------------
struct PlanarTri {
    int V;
    std::vector<std::vector<int>> adj; // CCW cyclic neighbor lists

    bool has_edge(int u, int v) const {
        for (int x : adj[u]) if (x == v) return true;
        return false;
    }

    int pos_in(int u, int v) const {
        const auto& a = adj[u];
        for (int i = 0; i < (int)a.size(); ++i) if (a[i] == v) return i;
        return -1;
    }

    static PlanarTri make_bipyramid(int V) {
        PlanarTri g;
        g.V = V;
        g.adj.resize(V);
        if (V == 4) {
            g.adj[0] = {1, 2, 3};
            g.adj[1] = {0, 3, 2};
            g.adj[2] = {0, 1, 3};
            g.adj[3] = {0, 2, 1};
            return g;
        }
        int m = V - 2;
        for (int i = 0; i < m; ++i) g.adj[0].push_back(2 + i);
        for (int i = m - 1; i >= 0; --i) g.adj[1].push_back(2 + i);
        for (int i = 0; i < m; ++i) {
            int cur = 2 + i;
            int nxt = 2 + ((i + 1) % m);
            int prv = 2 + ((i + m - 1) % m);
            g.adj[cur] = {nxt, 0, prv, 1};
        }
        return g;
    }

    bool flip_edge(int u, int v, PlanarTri& out) const {
        int pu = pos_in(u, v);
        if (pu < 0) return false;
        int du = (int)adj[u].size();
        int a = adj[u][(pu + du - 1) % du];
        int b = adj[u][(pu + 1) % du];
        if (a == b || has_edge(a, b) || du <= 3 || (int)adj[v].size() <= 3) return false;
        out = *this;
        out.adj[u].erase(out.adj[u].begin() + pu);
        int pv = out.pos_in(v, u);
        out.adj[v].erase(out.adj[v].begin() + pv);
        int pa_v = out.pos_in(a, v);
        int da = (int)out.adj[a].size();
        if (out.adj[a][(pa_v + 1) % da] != u) return false;
        out.adj[a].insert(out.adj[a].begin() + pa_v + 1, b);
        int pb_u = out.pos_in(b, u);
        int db = (int)out.adj[b].size();
        if (out.adj[b][(pb_u + 1) % db] != v) return false;
        out.adj[b].insert(out.adj[b].begin() + pb_u + 1, a);
        return true;
    }

    bool random_flip(std::mt19937_64& rng, PlanarTri& out) const {
        // Collect all edges
        std::vector<std::pair<int, int>> edges;
        edges.reserve(3 * V);
        for (int u = 0; u < V; ++u)
            for (int v : adj[u])
                if (u < v) edges.emplace_back(u, v);
        std::shuffle(edges.begin(), edges.end(), rng);
        for (auto [u, v] : edges) {
            if (flip_edge(u, v, out)) return true;
        }
        return false;
    }

    std::string canonical_code() const {
        std::string best, cur;
        cur.reserve(6 * V);
        int id[20], qv[20], qp[20];
        for (int u = 0; u < V; ++u) {
            for (int v : adj[u]) {
                for (int dir : {1, -1}) {
                    std::fill(id, id + V, -1);
                    cur.clear();
                    int next_id = 0;
                    id[u] = next_id++;
                    id[v] = next_id++;
                    int head = 0, tail = 0;
                    qv[tail] = u; qp[tail++] = v;
                    qv[tail] = v; qp[tail++] = u;
                    bool worse = false;
                    while (head < tail) {
                        int x = qv[head];
                        int par = qp[head++];
                        const auto& ax = adj[x];
                        int dx = (int)ax.size();
                        int start = 0;
                        while (ax[start] != par) ++start;
                        for (int k = 0; k < dx; ++k) {
                            int nb = ax[(start + dir * k + dx) % dx];
                            if (id[nb] == -1) {
                                id[nb] = next_id++;
                                qv[tail] = nb;
                                qp[tail++] = x;
                            }
                            cur.push_back((char)(id[nb] + 1));
                        }
                        cur.push_back((char)0);
                        if (!best.empty()) {
                            size_t cl = std::min(cur.size(), best.size());
                            if (cur.compare(0, cl, best, 0, cl) > 0) { worse = true; break; }
                        }
                    }
                    if (!worse && (best.empty() || cur < best)) best = cur;
                }
            }
        }
        return best;
    }
};

std::vector<PlanarTri> enumerate_triangulations(int V) {
    std::unordered_set<std::string> seen;
    std::vector<PlanarTri> all;
    PlanarTri start = PlanarTri::make_bipyramid(V);
    seen.insert(start.canonical_code());
    all.push_back(start);
    size_t q = 0;
    while (q < all.size()) {
        PlanarTri g = all[q++];
        for (int u = 0; u < V; ++u) {
            for (int v : g.adj[u]) {
                if (u >= v) continue;
                PlanarTri nxt;
                if (g.flip_edge(u, v, nxt)) {
                    std::string c = nxt.canonical_code();
                    if (seen.insert(c).second) all.push_back(std::move(nxt));
                }
            }
        }
    }
    return all;
}

// ---------------------------------------------------------------------------
// Step 2: Compact n=11 Topology Spec & Stack-Allocated 9D LM + Minimax Newton
// ---------------------------------------------------------------------------
struct FastSpec {
    int n_nodes;
    int kind[MAXN];      // 0=corner, 1=free, 2=aff
    int a[MAXN], b[MAXN];
    int param_off[MAXN];
    int tris[N_TRI][3];

    int aff_nodes[MAXN];
    int n_aff;
    int aff_pos[MAXN];

    bool is_cyclic;
    int acyc_node[MAXN];
    int acyc_a[MAXN];
    int acyc_b[MAXN];
    int acyc_p[MAXN];

    bool finalize() {
        int off = 0;
        n_aff = 0;
        for (int i = 0; i < n_nodes; ++i) aff_pos[i] = -1;
        for (int i = 4; i < n_nodes; ++i) {
            param_off[i] = off;
            if (kind[i] == 1) {
                off += 2;
            } else if (kind[i] == 2) {
                aff_pos[i] = n_aff;
                aff_nodes[n_aff++] = i;
                off += 1;
            } else {
                return false;
            }
        }
        if (off != D_PAR) return false;

        bool known[MAXN] = {};
        for (int i = 0; i < 4; ++i) known[i] = true;
        for (int i = 4; i < n_nodes; ++i) if (kind[i] == 1) known[i] = true;

        int placed = 0;
        while (placed < n_aff) {
            bool prog = false;
            for (int k = 0; k < n_aff; ++k) {
                int v = aff_nodes[k];
                if (known[v]) continue;
                if (known[a[v]] && known[b[v]]) {
                    acyc_node[placed] = v;
                    acyc_a[placed] = a[v];
                    acyc_b[placed] = b[v];
                    acyc_p[placed] = param_off[v];
                    known[v] = true;
                    ++placed;
                    prog = true;
                }
            }
            if (!prog) break;
        }
        is_cyclic = (placed < n_aff);

        if (is_cyclic) {
            bool reach[MAXN] = {};
            for (int i = 0; i < 4; ++i) reach[i] = true;
            for (int i = 4; i < n_nodes; ++i) if (kind[i] == 1) reach[i] = true;
            bool ch = true;
            while (ch) {
                ch = false;
                for (int k = 0; k < n_aff; ++k) {
                    int v = aff_nodes[k];
                    if (!reach[v] && (reach[a[v]] || reach[b[v]])) {
                        reach[v] = true;
                        ch = true;
                    }
                }
            }
            for (int k = 0; k < n_aff; ++k) if (!reach[aff_nodes[k]]) return false;
        }
        return true;
    }

    inline bool eval_coords(const double u[D_PAR], double cx[MAXN], double cy[MAXN]) const {
        cx[0] = 0.0; cy[0] = 0.0;
        cx[1] = 1.0; cy[1] = 0.0;
        cx[2] = 1.0; cy[2] = 1.0;
        cx[3] = 0.0; cy[3] = 1.0;
        for (int i = 4; i < n_nodes; ++i) {
            if (kind[i] == 1) {
                cx[i] = u[param_off[i]];
                cy[i] = u[param_off[i] + 1];
            }
        }
        if (!is_cyclic) {
            for (int k = 0; k < n_aff; ++k) {
                int v = acyc_node[k];
                int va = acyc_a[k];
                int vb = acyc_b[k];
                double lam = u[acyc_p[k]];
                double om = 1.0 - lam;
                cx[v] = om * cx[va] + lam * cx[vb];
                cy[v] = om * cy[va] + lam * cy[vb];
            }
            return true;
        }
        int m = n_aff;
        double M[10][12];
        for (int r = 0; r < m; ++r) {
            for (int c = 0; c < m + 2; ++c) M[r][c] = 0.0;
            M[r][r] = 1.0;
            int v = aff_nodes[r];
            double lam = u[param_off[v]];
            double om = 1.0 - lam;
            int pa = aff_pos[a[v]];
            int pb = aff_pos[b[v]];
            if (pa >= 0) M[r][pa] -= om;
            else { M[r][m] += om * cx[a[v]]; M[r][m + 1] += om * cy[a[v]]; }
            if (pb >= 0) M[r][pb] -= lam;
            else { M[r][m] += lam * cx[b[v]]; M[r][m + 1] += lam * cy[b[v]]; }
        }
        for (int col = 0; col < m; ++col) {
            int piv = col;
            double best = std::fabs(M[col][col]);
            for (int r = col + 1; r < m; ++r) {
                double val = std::fabs(M[r][col]);
                if (val > best) { best = val; piv = r; }
            }
            if (best < 1e-13) return false;
            if (piv != col) {
                for (int c = col; c < m + 2; ++c) std::swap(M[col][c], M[piv][c]);
            }
            double invp = 1.0 / M[col][col];
            for (int c = col; c < m + 2; ++c) M[col][c] *= invp;
            for (int r = 0; r < m; ++r) {
                if (r == col) continue;
                double fac = M[r][col];
                if (fac == 0.0) continue;
                for (int c = col; c < m + 2; ++c) M[r][c] -= fac * M[col][c];
            }
        }
        for (int r = 0; r < m; ++r) {
            int v = aff_nodes[r];
            cx[v] = M[r][m];
            cy[v] = M[r][m + 1];
        }
        return true;
    }

    inline bool eval_areas(const double u[D_PAR], double areas[N_TRI]) const {
        double cx[MAXN], cy[MAXN];
        if (!eval_coords(u, cx, cy)) return false;
        for (int i = 0; i < N_TRI; ++i) {
            int p0 = tris[i][0], p1 = tris[i][1], p2 = tris[i][2];
            double da = (cx[p1] - cx[p0]) * (cy[p2] - cy[p0])
                      - (cy[p1] - cy[p0]) * (cx[p2] - cx[p0]);
            areas[i] = 0.5 * da;
        }
        return true;
    }
};

template <int K>
static bool solve_kxk(double A[K][K], const double b[K], double x[K]) {
    double M[K][K + 1];
    for (int i = 0; i < K; ++i) {
        for (int j = 0; j < K; ++j) M[i][j] = A[i][j];
        M[i][K] = b[i];
    }
    for (int col = 0; col < K; ++col) {
        int piv = col;
        double best = std::fabs(M[col][col]);
        for (int r = col + 1; r < K; ++r) {
            double v = std::fabs(M[r][col]);
            if (v > best) { best = v; piv = r; }
        }
        if (best < 1e-18) return false;
        if (piv != col) {
            for (int c = col; c < K + 1; ++c) std::swap(M[col][c], M[piv][c]);
        }
        double invp = 1.0 / M[col][col];
        for (int c = col; c < K + 1; ++c) M[col][c] *= invp;
        for (int r = col + 1; r < K; ++r) {
            double fac = M[r][col];
            for (int c = col; c < K + 1; ++c) M[r][c] -= fac * M[col][c];
        }
    }
    for (int i = K - 1; i >= 0; --i) {
        double s = M[i][K];
        for (int j = i + 1; j < K; ++j) s -= M[i][j] * x[j];
        x[i] = s;
    }
    return true;
}

static inline double eval_resid(const FastSpec& sp, const double u[D_PAR], double r[N_TRI]) {
    double a[N_TRI];
    if (!sp.eval_areas(u, a)) return 1e30;
    double cost = 0.0;
    constexpr double tgt = 1.0 / (double)N_TRI;
    for (int i = 0; i < N_TRI; ++i) {
        double neg = (a[i] < 1e-5) ? (a[i] - 1e-5) : 0.0;
        r[i] = (a[i] - tgt) + 12.0 * neg;
        cost += r[i] * r[i];
    }
    return cost;
}

// Fast 2-level active-set Newton polish in C++ (10x10 system for n=11!)
static double two_level_newton_polish(const FastSpec& sp, double u[D_PAR]) {
    double a[N_TRI];
    if (!sp.eval_areas(u, a)) return 1.0;
    constexpr double tgt = 1.0 / (double)N_TRI;
    double mn = a[0], mx = a[0], sm = 0.0;
    for (int i = 0; i < N_TRI; ++i) {
        if (a[i] <= 1e-7) return 1.0;
        mn = std::min(mn, a[i]);
        mx = std::max(mx, a[i]);
        sm += a[i];
    }
    if (std::fabs(sm - 1.0) > 1e-5) return 1.0;
    double best_r = mx - mn;
    double best_u[D_PAR];
    for (int k = 0; k < D_PAR; ++k) best_u[k] = u[k];

    int is_high[N_TRI], h_cnt = 0;
    for (int i = 0; i < N_TRI; ++i) {
        is_high[i] = (a[i] >= tgt) ? 1 : 0;
        h_cnt += is_high[i];
    }
    if (h_cnt <= 0 || h_cnt >= N_TRI) return best_r;

    constexpr int M = N_TRI - 1; // 10
    double x[M];
    for (int k = 0; k < D_PAR; ++k) x[k] = u[k];
    x[D_PAR] = best_r;

    auto eval_F = [&](const double xv[M], double F[M]) -> bool {
        double aa[N_TRI];
        if (!sp.eval_areas(xv, aa)) return false;
        double rr = xv[D_PAR];
        double Lv = (1.0 - h_cnt * rr) / (double)N_TRI;
        for (int i = 0; i < M; ++i) {
            F[i] = aa[i] - (Lv + (is_high[i] ? rr : 0.0));
        }
        return true;
    };

    for (int it = 0; it < 12; ++it) {
        double F0[M];
        if (!eval_F(x, F0)) break;
        double nf = 0.0;
        for (int i = 0; i < M; ++i) nf = std::max(nf, std::fabs(F0[i]));
        if (nf < 1e-14) break;
        double J[M][M];
        double Fp[M], Fm[M];
        for (int col = 0; col < M; ++col) {
            double h = (col < D_PAR) ? 1e-7 : std::max(1e-11, std::fabs(x[col]) * 1e-5);
            double old = x[col];
            x[col] = old + h;
            bool okp = eval_F(x, Fp);
            x[col] = old - h;
            bool okm = eval_F(x, Fm);
            x[col] = old;
            if (!okp || !okm) { nf = -1.0; break; }
            double inv2h = 0.5 / h;
            for (int row = 0; row < M; ++row) J[row][col] = (Fp[row] - Fm[row]) * inv2h;
        }
        if (nf < 0.0) break;
        double rhs[M], dx[M];
        for (int i = 0; i < M; ++i) rhs[i] = -F0[i];
        if (!solve_kxk<M>(J, rhs, dx)) break;
        bool step_ok = false;
        double alpha = 1.0;
        for (int ls = 0; ls < 6; ++ls) {
            double xt[M], Ft[M];
            bool inb = true;
            for (int k = 0; k < M; ++k) {
                xt[k] = x[k] + alpha * dx[k];
                if (k < D_PAR && (xt[k] <= 1e-7 || xt[k] >= 1.0 - 1e-7)) inb = false;
            }
            if (inb && eval_F(xt, Ft)) {
                double nt = 0.0;
                for (int i = 0; i < M; ++i) nt = std::max(nt, std::fabs(Ft[i]));
                if (nt < nf) {
                    for (int k = 0; k < M; ++k) x[k] = xt[k];
                    step_ok = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if (!step_ok) break;
    }

    if (sp.eval_areas(x, a)) {
        mn = a[0]; mx = a[0]; sm = 0.0;
        bool pos = true;
        for (int i = 0; i < N_TRI; ++i) {
            if (a[i] <= 1e-7) { pos = false; break; }
            mn = std::min(mn, a[i]);
            mx = std::max(mx, a[i]);
            sm += a[i];
        }
        if (pos && std::fabs(sm - 1.0) < 1e-6 && (mx - mn) < best_r) {
            best_r = mx - mn;
            for (int k = 0; k < D_PAR; ++k) best_u[k] = x[k];
        }
    }
    for (int k = 0; k < D_PAR; ++k) u[k] = best_u[k];
    return best_r;
}

static double lm_single_start(const FastSpec& sp, const double u_in[D_PAR], double u_out[D_PAR], int max_it = 35) {
    double u[D_PAR], r[N_TRI];
    for (int k = 0; k < D_PAR; ++k) u[k] = std::max(1e-5, std::min(1.0 - 1e-5, u_in[k]));
    double cost = eval_resid(sp, u, r);
    if (cost >= 1e20) return 1.0;

    double damp = 1e-3;
    for (int it = 0; it < max_it; ++it) {
        if (cost < 1e-22) break;
        double J[N_TRI][D_PAR];
        double rp[N_TRI];
        for (int k = 0; k < D_PAR; ++k) {
            double h = 1e-6;
            double old = u[k];
            if (old + h >= 1.0 - 1e-7) h = -h;
            u[k] = old + h;
            double cp = eval_resid(sp, u, rp);
            u[k] = old;
            if (cp >= 1e20) {
                for (int i = 0; i < N_TRI; ++i) J[i][k] = 0.0;
            } else {
                double invh = 1.0 / h;
                for (int i = 0; i < N_TRI; ++i) J[i][k] = (rp[i] - r[i]) * invh;
            }
        }
        double H[D_PAR][D_PAR], g[D_PAR];
        for (int j = 0; j < D_PAR; ++j) {
            double gj = 0.0;
            for (int i = 0; i < N_TRI; ++i) gj -= J[i][j] * r[i];
            g[j] = gj;
            for (int k = j; k < D_PAR; ++k) {
                double s = 0.0;
                for (int i = 0; i < N_TRI; ++i) s += J[i][j] * J[i][k];
                H[j][k] = H[k][j] = s;
            }
        }
        bool accepted = false;
        for (int tries = 0; tries < 6; ++tries) {
            double Hd[D_PAR][D_PAR];
            for (int j = 0; j < D_PAR; ++j) {
                for (int k = 0; k < D_PAR; ++k) Hd[j][k] = H[j][k];
                Hd[j][j] += damp * (H[j][j] + 1e-6);
            }
            double du[D_PAR];
            if (!solve_kxk<D_PAR>(Hd, g, du)) { damp *= 10.0; continue; }
            double ut[D_PAR], rt[N_TRI];
            double max_step = 0.0;
            for (int k = 0; k < D_PAR; ++k) {
                ut[k] = std::max(1e-6, std::min(1.0 - 1e-6, u[k] + du[k]));
                max_step = std::max(max_step, std::fabs(ut[k] - u[k]));
            }
            if (max_step < 1e-13) { accepted = false; break; }
            double ct = eval_resid(sp, ut, rt);
            if (ct < cost) {
                for (int k = 0; k < D_PAR; ++k) u[k] = ut[k];
                for (int i = 0; i < N_TRI; ++i) r[i] = rt[i];
                double rel_imp = (cost - ct) / (cost + 1e-30);
                cost = ct;
                damp = std::max(1e-10, damp * 0.3);
                accepted = true;
                if (rel_imp < 1e-11 && cost < 1e-9) it = max_it;
                break;
            } else {
                damp = std::min(1e6, damp * 5.0);
            }
        }
        if (!accepted) break;
    }

    double a[N_TRI];
    if (!sp.eval_areas(u, a)) return 1.0;
    double mn = a[0], mx = a[0], sum = 0.0;
    for (int i = 0; i < N_TRI; ++i) {
        if (a[i] <= 1e-7) return 1.0;
        mn = std::min(mn, a[i]);
        mx = std::max(mx, a[i]);
        sum += a[i];
    }
    if (std::fabs(sum - 1.0) > 1e-5) return 1.0;
    for (int k = 0; k < D_PAR; ++k) u_out[k] = u[k];
    return mx - mn;
}

static void make_start(int idx, double u[D_PAR]) {
    if (idx == 0) {
        for (int k = 0; k < D_PAR; ++k) u[k] = 0.5;
        return;
    }
    static constexpr double alphas[D_PAR] = {
        0.6180339887498949, 0.3247179572447460, 0.2207440846057595,
        0.1673039782614187, 0.1347919937483721, 0.1127756842789412,
        0.0969262348291746, 0.0849994503491234, 0.0757128349182341
    };
    for (int k = 0; k < D_PAR; ++k) {
        double v = std::fmod(0.5 + idx * alphas[k], 1.0);
        u[k] = 0.12 + 0.76 * v;
    }
}

static double screen_spec(const FastSpec& sp, int n_starts, double best_u[D_PAR]) {
    double best_r = 1.0;
    double u0[D_PAR], u1[D_PAR];
    for (int s = 0; s < n_starts; ++s) {
        make_start(s, u0);
        double r = lm_single_start(sp, u0, u1, 35);
        if (r < best_r) {
            best_r = r;
            for (int k = 0; k < D_PAR; ++k) best_u[k] = u1[k];
        }
    }
    if (best_r < 5e-4) {
        for (int s = n_starts; s < n_starts + 14; ++s) {
            make_start(s, u0);
            double r = lm_single_start(sp, u0, u1, 60);
            if (r < best_r) {
                best_r = r;
                for (int k = 0; k < D_PAR; ++k) best_u[k] = u1[k];
            }
        }
        double r2 = two_level_newton_polish(sp, best_u);
        if (r2 < best_r) best_r = r2;
    }
    return best_r;
}

// ---------------------------------------------------------------------------
// Step 3: D4-Invariant 64-bit Structural Fingerprint
// ---------------------------------------------------------------------------
static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static uint64_t spec_hash_d4(const FastSpec& sp) {
    static constexpr int d4[8][4] = {
        {0, 1, 2, 3}, {1, 2, 3, 0}, {2, 3, 0, 1}, {3, 0, 1, 2},
        {1, 0, 3, 2}, {3, 2, 1, 0}, {0, 3, 2, 1}, {2, 1, 0, 3}
    };
    uint64_t best = UINT64_MAX;
    uint64_t lbl[MAXN], nlbl[MAXN];
    uint64_t tri_h[N_TRI];

    for (int sym = 0; sym < 8; ++sym) {
        for (int i = 0; i < 4; ++i) lbl[i] = splitmix64(100 + d4[sym][i]);
        for (int i = 4; i < sp.n_nodes; ++i) lbl[i] = splitmix64(200 + sp.kind[i]);
        for (int it = 0; it < 3; ++it) {
            uint64_t acc[MAXN] = {};
            for (int ti = 0; ti < N_TRI; ++ti) {
                uint64_t a0 = lbl[sp.tris[ti][0]];
                uint64_t a1 = lbl[sp.tris[ti][1]];
                uint64_t a2 = lbl[sp.tris[ti][2]];
                uint64_t th = splitmix64(a0 ^ a1 ^ a2) + splitmix64(a0 + a1 + a2);
                acc[sp.tris[ti][0]] += th;
                acc[sp.tris[ti][1]] += th;
                acc[sp.tris[ti][2]] += th;
            }
            for (int i = 0; i < 4; ++i) nlbl[i] = lbl[i];
            for (int i = 4; i < sp.n_nodes; ++i) {
                uint64_t x = splitmix64(lbl[i] ^ acc[i]);
                if (sp.kind[i] == 2) {
                    uint64_t ea = lbl[sp.a[i]], eb = lbl[sp.b[i]];
                    x = splitmix64(x ^ (ea + eb) ^ (ea * eb));
                }
                nlbl[i] = x;
            }
            for (int i = 0; i < sp.n_nodes; ++i) lbl[i] = nlbl[i];
        }
        for (int ti = 0; ti < N_TRI; ++ti) {
            uint64_t a0 = lbl[sp.tris[ti][0]];
            uint64_t a1 = lbl[sp.tris[ti][1]];
            uint64_t a2 = lbl[sp.tris[ti][2]];
            tri_h[ti] = splitmix64(a0 ^ a1 ^ a2) ^ splitmix64(a0 + a1 + a2);
        }
        std::sort(tri_h, tri_h + N_TRI);
        uint64_t h = splitmix64((uint64_t)sp.n_nodes * 13 + (sp.is_cyclic ? 1 : 0));
        for (int ti = 0; ti < N_TRI; ++ti) h = splitmix64(h ^ tri_h[ti]);
        if (h < best) best = h;
    }
    return best;
}

// ---------------------------------------------------------------------------
// Step 4: Planar Triangulation -> All Valid n=11 Dissection Topologies
// ---------------------------------------------------------------------------
struct BoundedFace {
    int len;
    int v[14];
};

struct HitRecord {
    int N, B, t, j, tri_idx;
    bool is_cyclic;
    double range;
    FastSpec sp;
    double best_u[D_PAR];
};

static std::string hit_to_json(const HitRecord& h, int hit_id) {
    std::ostringstream oss;
    oss << std::setprecision(16);
    oss << "{\"name\":\"cpp11_N" << h.N << "_B" << h.B << "_t" << h.t
        << "_g" << h.tri_idx << "_" << hit_id << "\""
        << ",\"family\":\"cpp_n11_N" << h.N << "\""
        << ",\"n_nodes\":" << h.sp.n_nodes
        << ",\"B\":" << h.B << ",\"t\":" << h.t << ",\"j\":" << h.j
        << ",\"is_cyclic\":" << (h.is_cyclic ? "true" : "false")
        << ",\"range\":" << h.range
        << ",\"best_u\":[";
    for (int k = 0; k < D_PAR; ++k) {
        if (k) oss << ",";
        oss << h.best_u[k];
    }
    oss << "],\"nodes\":[";
    static const char* cnames[4] = {"P", "Q", "T", "S"};
    for (int i = 0; i < h.sp.n_nodes; ++i) {
        if (i) oss << ",";
        const char* kd = (h.sp.kind[i] == 0) ? "corner" : ((h.sp.kind[i] == 1) ? "free" : "aff");
        oss << "{\"kind\":\"" << kd << "\",\"a\":" << h.sp.a[i]
            << ",\"b\":" << h.sp.b[i] << ",\"name\":\"";
        if (i < 4) oss << cnames[i];
        else oss << (h.sp.kind[i] == 1 ? "W" : "T") << i;
        oss << "\"}";
    }
    oss << "],\"triangles\":[";
    for (int i = 0; i < N_TRI; ++i) {
        if (i) oss << ",";
        oss << "[" << h.sp.tris[i][0] << "," << h.sp.tris[i][1] << "," << h.sp.tris[i][2] << "]";
    }
    oss << "]}";
    return oss.str();
}

static bool extract_bounded_faces(
    int N, int B, const std::vector<std::vector<int>>& adj,
    std::vector<BoundedFace>& faces, int expected_faces
) {
    bool vis[MAXN][MAXN] = {};
    for (int i = 0; i < B; ++i) vis[(i + 1) % B][i] = true;

    faces.clear();
    for (int u0 = 0; u0 < N; ++u0) {
        for (int v0 : adj[u0]) {
            if (vis[u0][v0]) continue;
            BoundedFace f;
            f.len = 0;
            bool in_face[MAXN] = {};
            int u = u0, v = v0;
            while (true) {
                if (vis[u][v]) return false;
                vis[u][v] = true;
                if (f.len >= 14 || in_face[u]) return false;
                in_face[u] = true;
                f.v[f.len++] = u;
                const auto& av = adj[v];
                int dv = (int)av.size();
                int pos = -1;
                for (int k = 0; k < dv; ++k) if (av[k] == u) { pos = k; break; }
                if (pos < 0) return false;
                int w = av[(pos + dv - 1) % dv];
                u = v;
                v = w;
                if (u == u0 && v == v0) break;
            }
            if (f.len < 3) return false;
            faces.push_back(f);
            if ((int)faces.size() > expected_faces) return false;
        }
    }
    return (int)faces.size() == expected_faces;
}

struct WorkerStats {
    uint64_t skeletons_checked = 0;
    uint64_t specs_evaluated = 0;
    double best_range = 1.0;
    std::vector<HitRecord> hits;
};

static double process_triangulation(
    int tri_idx, const PlanarTri& gplus, int N, int B_min, int B_max,
    int n_starts, double report_thresh, int max_specs_per_graph,
    std::unordered_set<uint64_t>& global_seen, std::mutex& seen_mtx,
    WorkerStats& stats, std::mt19937_64* rng_ptr = nullptr
) {
    int V = N + 1;
    int j = (N_TRI + 2) - N; // 13 - N
    int max_bt = D_PAR - 2 * j; // 9 - 2j
    double graph_best = 1.0;
    int graph_evals = 0;
    std::unordered_set<uint64_t> local_seen;

    std::vector<int> apex_order(V);
    for (int i = 0; i < V; ++i) apex_order[i] = i;
    if (rng_ptr && max_specs_per_graph > 0) std::shuffle(apex_order.begin(), apex_order.end(), *rng_ptr);

    for (int apex : apex_order) {
        if (max_specs_per_graph > 0 && graph_evals >= max_specs_per_graph) break;
        int B = (int)gplus.adj[apex].size();
        if (B < B_min || B > B_max) continue;
        int b = B - 4;
        int t = max_bt - b;
        if (t < 0) continue;

        int old_to_new[MAXN + 1];
        std::fill(old_to_new, old_to_new + V, -1);
        const auto& a_ap = gplus.adj[apex];
        for (int i = 0; i < B; ++i) old_to_new[a_ap[B - 1 - i]] = i;
        int nxt_id = B;
        for (int ov = 0; ov < V; ++ov) if (ov != apex && old_to_new[ov] == -1) old_to_new[ov] = nxt_id++;

        std::vector<std::vector<int>> adj(N);
        std::vector<std::pair<int, int>> int_edges;
        bool is_bd_edge[MAXN][MAXN] = {};
        for (int i = 0; i < B; ++i) {
            int j_i = (i + 1) % B;
            is_bd_edge[i][j_i] = is_bd_edge[j_i][i] = true;
        }
        for (int ov = 0; ov < V; ++ov) {
            if (ov == apex) continue;
            int u = old_to_new[ov];
            for (int onb : gplus.adj[ov]) {
                if (onb == apex) continue;
                int v = old_to_new[onb];
                adj[u].push_back(v);
                if (u < v && !is_bd_edge[u][v]) int_edges.emplace_back(u, v);
            }
        }
        if (rng_ptr && max_specs_per_graph > 0) std::shuffle(int_edges.begin(), int_edges.end(), *rng_ptr);

        int deg[MAXN];
        for (int u = 0; u < N; ++u) deg[u] = (int)adj[u].size();
        int deg2_bd = 0;
        bool ok_deg = true;
        for (int u = 0; u < B; ++u) if (deg[u] == 2) ++deg2_bd;
        for (int u = B; u < N; ++u) if (deg[u] < 3) ok_deg = false;
        if (!ok_deg || deg2_bd > 4) continue;

        int E_int = (int)int_edges.size();
        if (E_int < t) continue;

        auto on_skeleton = [&](const std::vector<std::vector<int>>& cur_adj, const int cur_deg[MAXN]) {
            if (max_specs_per_graph > 0 && graph_evals >= max_specs_per_graph) return;
            std::vector<BoundedFace> faces;
            if (!extract_bounded_faces(N, B, cur_adj, faces, N_TRI)) return;
            stats.skeletons_checked++;

            int extra_sum = 0;
            for (const auto& f : faces) {
                int need = f.len - 3;
                extra_sum += need;
                if (need > 0) {
                    int cnt_int = 0;
                    for (int k = 0; k < f.len; ++k) if (f.v[k] >= B) ++cnt_int;
                    if (cnt_int < need) return;
                }
            }
            if (extra_sum != t) return;

            int face_t_mask[N_TRI] = {};
            bool t_used[MAXN] = {};

            auto on_t_assigned = [&]() {
                if (max_specs_per_graph > 0 && graph_evals >= max_specs_per_graph) return;
                int f_corners[N_TRI][3];
                int t_parent_a[MAXN], t_parent_b[MAXN];
                std::fill(t_parent_a, t_parent_a + N, -1);
                std::fill(t_parent_b, t_parent_b + N, -1);

                for (int fi = 0; fi < N_TRI; ++fi) {
                    const auto& f = faces[fi];
                    int c_pos[3], nc = 0;
                    for (int k = 0; k < f.len; ++k) {
                        if (!(face_t_mask[fi] & (1 << k))) c_pos[nc++] = k;
                    }
                    if (nc != 3) return;
                    f_corners[fi][0] = f.v[c_pos[0]];
                    f_corners[fi][1] = f.v[c_pos[1]];
                    f_corners[fi][2] = f.v[c_pos[2]];

                    for (int s = 0; s < 3; ++s) {
                        int p_start = c_pos[s];
                        int p_end = c_pos[(s + 1) % 3];
                        int v_start = f.v[p_start];
                        int v_end = f.v[p_end];
                        int prev_v = v_start;
                        int pos = (p_start + 1) % f.len;
                        while (pos != p_end) {
                            int tv = f.v[pos];
                            t_parent_a[tv] = prev_v;
                            t_parent_b[tv] = v_end;
                            prev_v = tv;
                            pos = (pos + 1) % f.len;
                        }
                    }
                }

                int req_mask = 0, req_cnt = 0;
                for (int u = 0; u < B; ++u) if (cur_deg[u] == 2) { req_mask |= (1 << u); ++req_cnt; }
                if (req_cnt > 4) return;

                for (int c0 = 0; c0 < B; ++c0)
                for (int c1 = c0 + 1; c1 < B; ++c1)
                for (int c2 = c1 + 1; c2 < B; ++c2)
                for (int c3 = c2 + 1; c3 < B; ++c3) {
                    if (max_specs_per_graph > 0 && graph_evals >= max_specs_per_graph) return;
                    int cmask = (1 << c0) | (1 << c1) | (1 << c2) | (1 << c3);
                    if ((cmask & req_mask) != req_mask) continue;

                    int cs[4] = {c0, c1, c2, c3};
                    int side_mask[4] = {};
                    for (int s = 0; s < 4; ++s) {
                        int p = cs[s];
                        while (true) {
                            side_mask[s] |= (1 << p);
                            if (p == cs[(s + 1) % 4]) break;
                            p = (p + 1) % B;
                        }
                    }
                    bool deg_tri = false;
                    for (int fi = 0; fi < N_TRI; ++fi) {
                        int a0 = f_corners[fi][0], a1 = f_corners[fi][1], a2 = f_corners[fi][2];
                        if (a0 < B && a1 < B && a2 < B) {
                            int fm = (1 << a0) | (1 << a1) | (1 << a2);
                            for (int s = 0; s < 4; ++s) if ((fm & side_mask[s]) == fm) { deg_tri = true; break; }
                            if (deg_tri) break;
                        }
                    }
                    if (deg_tri) continue;

                    bool has_diag = false;
                    for (int nb : cur_adj[c0]) if (nb == c2) has_diag = true;
                    if (!has_diag) for (int nb : cur_adj[c1]) if (nb == c3) has_diag = true;
                    if (has_diag) continue;

                    int map_v[MAXN];
                    std::fill(map_v, map_v + N, -1);
                    map_v[c0] = 0; map_v[c1] = 1; map_v[c2] = 2; map_v[c3] = 3;
                    int nxt = 4;
                    for (int u = 0; u < N; ++u) if (map_v[u] == -1) map_v[u] = nxt++;

                    FastSpec sp;
                    sp.n_nodes = N;
                    for (int i = 0; i < 4; ++i) { sp.kind[i] = 0; sp.a[i] = -1; sp.b[i] = -1; }
                    for (int s = 0; s < 4; ++s) {
                        int p_start = cs[s];
                        int p_end = cs[(s + 1) % 4];
                        int prev_nv = map_v[p_start];
                        int end_nv = map_v[p_end];
                        int p = (p_start + 1) % B;
                        while (p != p_end) {
                            int nv = map_v[p];
                            sp.kind[nv] = 2;
                            sp.a[nv] = prev_nv;
                            sp.b[nv] = end_nv;
                            prev_nv = nv;
                            p = (p + 1) % B;
                        }
                    }
                    for (int u = B; u < N; ++u) {
                        int nv = map_v[u];
                        if (t_used[u]) {
                            sp.kind[nv] = 2;
                            sp.a[nv] = map_v[t_parent_a[u]];
                            sp.b[nv] = map_v[t_parent_b[u]];
                        } else {
                            sp.kind[nv] = 1;
                            sp.a[nv] = -1;
                            sp.b[nv] = -1;
                        }
                    }
                    for (int fi = 0; fi < N_TRI; ++fi) {
                        sp.tris[fi][0] = map_v[f_corners[fi][0]];
                        sp.tris[fi][1] = map_v[f_corners[fi][1]];
                        sp.tris[fi][2] = map_v[f_corners[fi][2]];
                    }
                    if (!sp.finalize()) continue;

                    uint64_t h = spec_hash_d4(sp);
                    if (!local_seen.insert(h).second) continue;
                    {
                        std::lock_guard<std::mutex> lk(seen_mtx);
                        if (!global_seen.insert(h).second) continue;
                    }

                    double best_u[D_PAR] = {};
                    double r_val = screen_spec(sp, n_starts, best_u);
                    stats.specs_evaluated++;
                    graph_evals++;
                    if (r_val < graph_best) graph_best = r_val;
                    if (r_val < stats.best_range) stats.best_range = r_val;
                    if (r_val < report_thresh) {
                        HitRecord hr;
                        hr.N = N; hr.B = B; hr.t = t; hr.j = j;
                        hr.tri_idx = tri_idx;
                        hr.is_cyclic = sp.is_cyclic;
                        hr.range = r_val;
                        hr.sp = sp;
                        for (int k = 0; k < D_PAR; ++k) hr.best_u[k] = best_u[k];
                        stats.hits.push_back(hr);
                    }
                }
            };

            auto assign_face = [&](auto&& self, int fi) -> void {
                if (max_specs_per_graph > 0 && graph_evals >= max_specs_per_graph) return;
                if (fi == N_TRI) { on_t_assigned(); return; }
                const auto& f = faces[fi];
                int need = f.len - 3;
                if (need == 0) {
                    face_t_mask[fi] = 0;
                    self(self, fi + 1);
                    return;
                }
                int cand[14], nc = 0;
                for (int k = 0; k < f.len; ++k) {
                    int v = f.v[k];
                    if (v >= B && !t_used[v]) cand[nc++] = k;
                }
                if (nc < need) return;
                auto pick = [&](auto&& pick_self, int idx, int left, int mask) -> void {
                    if (max_specs_per_graph > 0 && graph_evals >= max_specs_per_graph) return;
                    if (left == 0) {
                        face_t_mask[fi] = mask;
                        self(self, fi + 1);
                        return;
                    }
                    if (nc - idx < left) return;
                    for (int c = idx; c <= nc - left; ++c) {
                        int k = cand[c];
                        int v = f.v[k];
                        t_used[v] = true;
                        pick_self(pick_self, c + 1, left - 1, mask | (1 << k));
                        t_used[v] = false;
                    }
                };
                pick(pick, 0, need, 0);
            };
            assign_face(assign_face, 0);
        };

        std::vector<std::vector<int>> cur_adj = adj;
        int cur_deg[MAXN];
        for (int u = 0; u < N; ++u) cur_deg[u] = deg[u];

        auto remove_edges = [&](auto&& self, int e_idx, int left, int cur_deg2_bd) -> void {
            if (max_specs_per_graph > 0 && graph_evals >= max_specs_per_graph) return;
            if (left == 0) {
                on_skeleton(cur_adj, cur_deg);
                return;
            }
            if (E_int - e_idx < left) return;
            for (int ei = e_idx; ei <= E_int - left; ++ei) {
                if (max_specs_per_graph > 0 && graph_evals >= max_specs_per_graph) return;
                int u = int_edges[ei].first;
                int v = int_edges[ei].second;
                if (u >= B && cur_deg[u] <= 3) continue;
                if (v >= B && cur_deg[v] <= 3) continue;
                if (u < B && cur_deg[u] <= 2) continue;
                if (v < B && cur_deg[v] <= 2) continue;
                int add_d2 = ((u < B && cur_deg[u] == 3) ? 1 : 0) + ((v < B && cur_deg[v] == 3) ? 1 : 0);
                if (cur_deg2_bd + add_d2 > 4) continue;

                auto& au = cur_adj[u];
                auto& av = cur_adj[v];
                auto it_u = std::find(au.begin(), au.end(), v);
                auto it_v = std::find(av.begin(), av.end(), u);
                int pos_u = (int)(it_u - au.begin());
                int pos_v = (int)(it_v - av.begin());
                au.erase(it_u);
                av.erase(it_v);
                cur_deg[u]--;
                cur_deg[v]--;

                self(self, ei + 1, left - 1, cur_deg2_bd + add_d2);

                au.insert(au.begin() + pos_u, v);
                av.insert(av.begin() + pos_v, u);
                cur_deg[u]++;
                cur_deg[v]++;
            }
        };
        remove_edges(remove_edges, 0, t, deg2_bd);
    }
    return graph_best;
}

int main(int argc, char** argv) {
    if (argc < 6) {
        std::cerr << "Usage:\n"
                  << "  search_n11 exhaustive <N> <threads> <starts> <out_jsonl> [B_min] [B_max] [report_thresh]\n"
                  << "  search_n11 evolve <N> <threads> <starts> <seconds> <out_jsonl> [B_min] [B_max] [report_thresh]\n";
        return 1;
    }
    std::string mode = argv[1];
    int N = std::stoi(argv[2]);
    int n_threads = std::min(14, std::stoi(argv[3]));
    int n_starts = std::stoi(argv[4]);
    int j = (N_TRI + 2) - N;
    int B_lo = 4;
    int B_hi = (N_TRI + 2) - 2 * j;

    auto t0 = std::chrono::steady_clock::now();
    std::unordered_set<uint64_t> global_seen;
    global_seen.reserve(1 << 20);
    std::mutex seen_mtx;
    std::mutex print_mtx;
    std::vector<WorkerStats> wstats(n_threads);
    std::string out_path;
    double report_thresh = 1e-5;

    if (mode == "exhaustive") {
        out_path = argv[5];
        int B_min = (argc >= 7) ? std::max(B_lo, std::stoi(argv[6])) : B_lo;
        int B_max = (argc >= 8) ? std::min(B_hi, std::stoi(argv[7])) : B_hi;
        report_thresh = (argc >= 9) ? std::stod(argv[8]) : 1e-5;

        auto tris = enumerate_triangulations(N + 1);
        auto t1 = std::chrono::steady_clock::now();
        std::cout << "=== C++ EXHAUSTIVE n=11 SEARCH: N=" << N << " (j=" << j
                  << ", B in [" << B_min << "," << B_max << "]) ===\n"
                  << "Maximal planar graphs V=" << (N + 1) << ": " << tris.size()
                  << " | Threads=" << n_threads << " | Starts=" << n_starts
                  << " | Thresh=" << report_thresh << std::endl;

        std::atomic<size_t> next_idx{0}, done_cnt{0};
        std::vector<std::thread> workers;
        for (int tid = 0; tid < n_threads; ++tid) {
            workers.emplace_back([&, tid]() {
                auto& st = wstats[tid];
                while (true) {
                    size_t idx = next_idx.fetch_add(1);
                    if (idx >= tris.size()) break;
                    process_triangulation(
                        (int)idx, tris[idx], N, B_min, B_max,
                        n_starts, report_thresh, 0, global_seen, seen_mtx, st
                    );
                    size_t dc = done_cnt.fetch_add(1) + 1;
                    if (dc % std::max<size_t>(1, tris.size() / 10) == 0 || dc == tris.size()) {
                        std::lock_guard<std::mutex> lk(print_mtx);
                        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
                        uint64_t tot_eval = 0;
                        double cur_best = 1.0;
                        for (const auto& ws : wstats) {
                            tot_eval += ws.specs_evaluated;
                            cur_best = std::min(cur_best, ws.best_range);
                        }
                        std::cout << "  [" << dc << "/" << tris.size() << "] "
                                  << std::fixed << std::setprecision(1) << el << "s | eval="
                                  << tot_eval << " (" << (int)(tot_eval / std::max(el, 1e-6)) << "/s) | best="
                                  << std::scientific << std::setprecision(6) << cur_best << std::endl;
                    }
                }
            });
        }
        for (auto& th : workers) th.join();
    } else if (mode == "evolve") {
        if (argc < 7) return 1;
        double max_secs = std::stod(argv[5]);
        out_path = argv[6];
        int B_min = (argc >= 8) ? std::max(B_lo, std::stoi(argv[7])) : std::max(6, B_lo);
        int B_max = (argc >= 9) ? std::min(B_hi, std::stoi(argv[8])) : std::min(10, B_hi);
        report_thresh = (argc >= 10) ? std::stod(argv[9]) : 5e-6;

        std::cout << "=== C++ EVOLUTIONARY n=11 SEARCH: N=" << N << " (j=" << j
                  << ", B in [" << B_min << "," << B_max << "]) ===\n"
                  << "Duration=" << max_secs << "s | Threads=" << n_threads
                  << " | Starts=" << n_starts << " | Thresh=" << report_thresh << std::endl;

        // Shared elite pool of best maximal planar graphs
        struct EliteGraph {
            double best_r;
            PlanarTri g;
        };
        std::vector<EliteGraph> elite;
        std::mutex elite_mtx;
        std::atomic<int> graph_counter{0};
        auto t1 = std::chrono::steady_clock::now();

        std::vector<std::thread> workers;
        for (int tid = 0; tid < n_threads; ++tid) {
            workers.emplace_back([&, tid]() {
                auto& st = wstats[tid];
                std::mt19937_64 rng(20261216ULL + 1000003ULL * (tid + 1));
                PlanarTri cur = PlanarTri::make_bipyramid(N + 1);
                // Burn-in random flips to diversify initial island
                for (int f = 0; f < 40 + 7 * tid; ++f) {
                    PlanarTri nxt;
                    if (cur.random_flip(rng, nxt)) cur = std::move(nxt);
                }
                int iter = 0;
                while (true) {
                    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
                    if (el >= max_secs) break;
                    ++iter;

                    // Choose next graph: 45% 1-2 flips from an elite graph, 35% local flip walk, 20% deep jump
                    int roll = (int)(rng() % 100);
                    if (roll < 45) {
                        std::lock_guard<std::mutex> lk(elite_mtx);
                        if (!elite.empty()) {
                            cur = elite[rng() % elite.size()].g;
                        }
                        int kfl = 1 + (int)(rng() % 2);
                        for (int f = 0; f < kfl; ++f) {
                            PlanarTri nxt;
                            if (cur.random_flip(rng, nxt)) cur = std::move(nxt);
                        }
                    } else if (roll < 80) {
                        int kfl = 1 + (int)(rng() % 4);
                        for (int f = 0; f < kfl; ++f) {
                            PlanarTri nxt;
                            if (cur.random_flip(rng, nxt)) cur = std::move(nxt);
                        }
                    } else {
                        for (int f = 0; f < 18; ++f) {
                            PlanarTri nxt;
                            if (cur.random_flip(rng, nxt)) cur = std::move(nxt);
                        }
                    }

                    int gid = graph_counter.fetch_add(1);
                    // Cap specs per graph at 220 so high-t graphs don't stall a thread
                    double gr = process_triangulation(
                        gid, cur, N, B_min, B_max,
                        n_starts, report_thresh, 260, global_seen, seen_mtx, st, &rng
                    );
                    if (gr < 5e-4) {
                        std::lock_guard<std::mutex> lk(elite_mtx);
                        if (elite.size() < 48) {
                            elite.push_back({gr, cur});
                        } else {
                            auto worst = std::max_element(elite.begin(), elite.end(),
                                [](const EliteGraph& a, const EliteGraph& b) { return a.best_r < b.best_r; });
                            if (gr < worst->best_r) *worst = {gr, cur};
                        }
                    }
                    if (tid == 0 && iter % 25 == 0) {
                        std::lock_guard<std::mutex> lk(print_mtx);
                        uint64_t tot_eval = 0;
                        double cur_best = 1.0;
                        size_t tot_hits = 0;
                        for (const auto& ws : wstats) {
                            tot_eval += ws.specs_evaluated;
                            cur_best = std::min(cur_best, ws.best_range);
                            tot_hits += ws.hits.size();
                        }
                        std::cout << "  [" << std::fixed << std::setprecision(1) << el << "/" << max_secs
                                  << "s | graphs=" << graph_counter.load()
                                  << "] eval=" << tot_eval << " (" << (int)(tot_eval / std::max(el, 1e-6))
                                  << "/s) | hits=" << tot_hits << " | best="
                                  << std::scientific << std::setprecision(6) << cur_best << std::endl;
                    }
                }
            });
        }
        for (auto& th : workers) th.join();
    } else {
        std::cerr << "Unknown mode: " << mode << "\n";
        return 1;
    }

    uint64_t total_skel = 0, total_eval = 0;
    double best_r = 1.0;
    std::vector<HitRecord> all_hits;
    for (auto& ws : wstats) {
        total_skel += ws.skeletons_checked;
        total_eval += ws.specs_evaluated;
        best_r = std::min(best_r, ws.best_range);
        for (auto& h : ws.hits) all_hits.push_back(std::move(h));
    }
    std::sort(all_hits.begin(), all_hits.end(), [](const HitRecord& a, const HitRecord& b) {
        return a.range < b.range;
    });

    std::ofstream ofs(out_path);
    int hid = 0;
    for (const auto& h : all_hits) ofs << hit_to_json(h, hid++) << "\n";
    ofs.close();

    double total_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "\n=== DONE (" << mode << " N=" << N << ") in " << std::fixed << std::setprecision(2)
              << total_s << "s ===\n"
              << "Skeletons=" << total_skel << " | Unique topologies evaluated=" << total_eval
              << " | Hits (<" << report_thresh << ")=" << all_hits.size()
              << " | Best range=" << std::scientific << std::setprecision(10) << best_r << "\n";
    for (size_t i = 0; i < std::min<size_t>(20, all_hits.size()); ++i) {
        const auto& h = all_hits[i];
        std::cout << "  #" << std::setw(2) << (i + 1)
                  << "  R=" << std::scientific << std::setprecision(10) << h.range
                  << "  [N=" << h.N << " B=" << h.B << " t=" << h.t << " j=" << h.j
                  << " cyc=" << (h.is_cyclic ? "Y" : "N") << "]\n";
    }
    return 0;
}
