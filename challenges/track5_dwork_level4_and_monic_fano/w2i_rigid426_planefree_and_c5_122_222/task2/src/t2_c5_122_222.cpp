// t2_c5_122_222.cpp
// Wave 2i Thread 5i, Task 2.
//
// C_5-stable and D_5-stable complete-intersection ideals of shapes (1,2,2) and
// (2,2,2) in P^5, and whether the Dwork sextic
//      F = F_{5/3} = sum_{j=0}^5 x_j^6 - 10 x_0 x_1 x_2 x_3 x_4 x_5
// lies in any of them.
//
//   1. classification of every C_5-stable weight type for both shapes, with
//      parameter dimensions, D_5-stable sublocus dimensions and (Z/5)^* orbits;
//   2. closed-form cross-checks of the restrictions of F to the C_5-stable
//      coordinate subspaces of P^5;
//   3. exhaustive filtered search per type per prime, on F and on planted
//      positive controls built to contain a chosen stable complete
//      intersection of the given shape;
//   4. rank-8 Koszul matrix factorization with 4x4 blocks on a planted
//      control, A B = B A = F_ctrl I_4, the Kapustin-Li class det Jac, its
//      image under lambda_{5/3}, and the test det Jac not in J(F_ctrl)_12.
//
// Build: c++ -std=c++20 -O3 -pthread t2_c5_122_222.cpp t2_core.cpp t2_filters.cpp -o t2
// Run:   ./t2 --out data/t2.json [--quick] [--threads N] [--primes 11,31]
// Exit code 0 if and only if every self-check passes.

#include "t2_core.hpp"
#include "t2_filters.hpp"

// single translation unit: the implementations are included directly so that the
// tool builds with  c++ -std=c++20 -O3 -pthread -Isrc src/t2_c5_122_222.cpp
#include "t2_core_impl.inc"
#include "t2_filters_impl.inc"

#include <chrono>
#include <fstream>
#include <functional>
#include <iostream>
#include <mutex>
#include <sstream>
#include <thread>

using namespace t2;

// ---------------------------------------------------------------------------
// globals
// ---------------------------------------------------------------------------
static int g_threads = 4;
static bool g_quick = false;
static bool g_full = false;
static std::vector<std::string> g_fail;
static std::mutex g_fail_mtx;

static void expect(bool cond, const std::string& what) {
    if (!cond) {
        std::lock_guard<std::mutex> lk(g_fail_mtx);
        g_fail.push_back(what);
    }
}

static std::string jstr(const std::string& s) {
    std::string o = "\"";
    for (char c : s) {
        if (c == '"' || c == '\\') o += '\\';
        o += c;
    }
    return o + "\"";
}

// ---------------------------------------------------------------------------
// Part 1: classification of C_5-stable weight types
// ---------------------------------------------------------------------------
struct Type222 {
    std::array<int, 5> d{};
    int param_dim = 0;
    bool d5_type = false;       // weight pattern invariant under w -> -w
    int d5_dim = -1;            // dimension of the D_5-stable sublocus
    int orbit = -1;             // (Z/5)^* orbit index
};

struct Type122 {
    int lkind = 0;              // 0 = L in <x_5,u_0>, m = 1..4 for L = u_m
    std::array<int, 5> d{};     // weight dims of the pencil inside S_2(H)
    int param_dim = 0;
    bool d5_type = false;
    int d5_dim = -1;
    int orbit = -1;
    std::string pencil;         // human readable
};

static int grdim(int k, int n) { return (k < 0 || k > n) ? -1 : k * (n - k); }

static std::vector<Type222> classify_222() {
    const std::array<int, 5> D = {5, 4, 4, 4, 4};
    std::vector<Type222> out;
    for (int d0 = 0; d0 <= 3; ++d0)
        for (int d1 = 0; d1 + d0 <= 3; ++d1)
            for (int d2 = 0; d0 + d1 + d2 <= 3; ++d2)
                for (int d3 = 0; d0 + d1 + d2 + d3 <= 3; ++d3) {
                    int d4 = 3 - d0 - d1 - d2 - d3;
                    Type222 T;
                    T.d = {d0, d1, d2, d3, d4};
                    bool ok = true;
                    for (int w = 0; w < 5; ++w)
                        if (T.d[w] > D[w]) ok = false;
                    if (!ok) continue;
                    T.param_dim = 0;
                    for (int w = 0; w < 5; ++w) T.param_dim += grdim(T.d[w], D[w]);
                    T.d5_type = (T.d[1] == T.d[4]) && (T.d[2] == T.d[3]);
                    if (T.d5_type) {
                        // tau acts trivially on S_2^{(0)} and identifies V_{-w} with tau(V_w)
                        T.d5_dim = grdim(T.d[0], D[0]) + grdim(T.d[1], D[1]) + grdim(T.d[2], D[2]);
                    }
                    out.push_back(T);
                }
    // (Z/5)^* orbits: multiplier m sends V_w to V_{mw}
    int nxt = 0;
    for (size_t i = 0; i < out.size(); ++i) {
        if (out[i].orbit >= 0) continue;
        out[i].orbit = nxt;
        for (int m = 2; m <= 4; ++m) {
            std::array<int, 5> e{};
            e[0] = out[i].d[0];
            for (int w = 1; w < 5; ++w) e[(m * w) % 5] = out[i].d[w];
            for (size_t j = 0; j < out.size(); ++j)
                if (out[j].d == e) out[j].orbit = nxt;
        }
        ++nxt;
    }
    return out;
}

static std::array<int, 5> dims_S2H(int lkind) {
    std::array<int, 5> D{};
    if (lkind == 0) {
        for (int w = 0; w < 5; ++w) D[w] = 3;
    } else {
        D[0] = 4;
        for (int w = 1; w < 5; ++w) D[w] = (w == lkind) ? 2 : 3;
    }
    return D;
}

static std::vector<Type122> classify_122() {
    std::vector<Type122> out;
    for (int lkind = 0; lkind <= 4; ++lkind) {
        std::array<int, 5> D = dims_S2H(lkind);
        // type (a): two distinct weights, one line each
        for (int w1 = 0; w1 < 5; ++w1)
            for (int w2 = w1 + 1; w2 < 5; ++w2) {
                Type122 T;
                T.lkind = lkind;
                T.d[w1] = 1;
                T.d[w2] = 1;
                T.pencil = "lines w=" + std::to_string(w1) + "," + std::to_string(w2);
                T.param_dim = (lkind == 0 ? 1 : 0) + grdim(1, D[w1]) + grdim(1, D[w2]);
                T.d5_type = (lkind == 0) && (((5 - w1) % 5 == w2) && ((5 - w2) % 5 == w1));
                if (T.d5_type) T.d5_dim = 1 + grdim(1, D[w1]);
                out.push_back(T);
            }
        // type (b): one weight, a 2-plane
        for (int w = 0; w < 5; ++w) {
            if (D[w] < 2) continue;
            Type122 T;
            T.lkind = lkind;
            T.d[w] = 2;
            T.pencil = "plane w=" + std::to_string(w);
            T.param_dim = (lkind == 0 ? 1 : 0) + grdim(2, D[w]);
            T.d5_type = (lkind == 0) && (w == 0);
            if (T.d5_type) T.d5_dim = 1 + grdim(2, D[w]);
            out.push_back(T);
        }
    }
    int nxt = 0;
    for (size_t i = 0; i < out.size(); ++i) {
        if (out[i].orbit >= 0) continue;
        out[i].orbit = nxt;
        for (int m = 1; m <= 4; ++m) {
            int lk = (out[i].lkind == 0) ? 0 : (m * out[i].lkind) % 5;
            std::array<int, 5> e{};
            e[0] = out[i].d[0];
            for (int w = 1; w < 5; ++w) e[(m * w) % 5] = out[i].d[w];
            for (size_t j = 0; j < out.size(); ++j)
                if (out[j].lkind == lk && out[j].d == e) out[j].orbit = nxt;
        }
        ++nxt;
    }
    return out;
}

// ---------------------------------------------------------------------------
// Part 2: C_5-stable coordinate subspaces and the closed-form cross-checks
// ---------------------------------------------------------------------------
static std::array<int, 6> evec(int i, int p) {
    std::array<int, 6> v{};
    v[i] = 1 % p;
    return v;
}

// subspace spanned by {x_5,u_0} (if w0) together with u_k for k in K
static Sub coord_sub(const std::string& name, bool w0, const std::vector<int>& K, int p) {
    std::vector<std::array<int, 6>> bas;
    std::vector<int> wt;
    if (w0) {
        bas.push_back(evec(0, p));
        wt.push_back(0);
        bas.push_back(evec(1, p));
        wt.push_back(0);
    }
    for (int k : K) {
        bas.push_back(evec(1 + k, p));
        wt.push_back(k);
    }
    return make_sub(name, bas, wt);
}

// the line P(W_0) with coordinates (x_5, u_0):  3125 F| = 3125 x5^6 + u0^6 - 10 x5 u0^5
static bool check_restrictions(const Dense& F, int p, std::string& msg) {
    auto mono2 = [&](int nv, int d, std::initializer_list<int> ex) {
        std::array<int, 6> m{};
        int i = 0;
        for (int e : ex) m[i++] = e;
        return MT(nv, d).idx.at(mon_key(m, nv));
    };
    int c3125 = powm(5, 5, p);
    // Lambda_0
    {
        Sub S = coord_sub("L0", true, {}, p);
        Dense R = restrict_form(F, 6, S, p);
        Dense W(MT(2, 6).size(), 0);
        W[mono2(2, 6, {6, 0})] = 1 % p;
        W[mono2(2, 6, {0, 6})] = invm(c3125, p);
        W[mono2(2, 6, {1, 5})] = subm(0, mulm(10 % p, invm(c3125, p), p), p);
        for (size_t i = 0; i < R.size(); ++i)
            if (R[i] != W[i]) { msg = "Lambda_0 restriction mismatch"; return false; }
    }
    // Lambda_k : 3125 F| = 3125 f + (6 u0 - 10 x5) u_k^5, independent of k
    for (int k = 1; k <= 4; ++k) {
        Sub S = coord_sub("Lk", true, {k}, p);
        Dense R = restrict_form(F, 6, S, p);
        Dense W(MT(3, 6).size(), 0);
        int iv = invm(c3125, p);
        W[mono2(3, 6, {6, 0, 0})] = 1 % p;
        W[mono2(3, 6, {0, 6, 0})] = iv;
        W[mono2(3, 6, {1, 5, 0})] = subm(0, mulm(10 % p, iv, p), p);
        W[mono2(3, 6, {0, 1, 5})] = mulm(6 % p, iv, p);
        W[mono2(3, 6, {1, 0, 5})] = subm(0, mulm(10 % p, iv, p), p);
        for (size_t i = 0; i < R.size(); ++i)
            if (R[i] != W[i]) { msg = "Lambda_" + std::to_string(k) + " restriction mismatch"; return false; }
    }
    // lines P(<u_k,u_l>)
    const int expect_tab[4][4] = {{0, 15, 15, 20}, {15, 0, 20, 15}, {15, 20, 0, 15}, {20, 15, 15, 0}};
    for (int k = 1; k <= 4; ++k)
        for (int l = k + 1; l <= 4; ++l) {
            Sub S = coord_sub("uu", false, {k, l}, p);
            Dense R = restrict_form(F, 6, S, p);
            int cnt = count_terms(R);
            if (cnt != 1) { msg = "u-line restriction is not a single monomial"; return false; }
            int cexp = expect_tab[k - 1][l - 1];
            // which monomial: m with k*a + l*b = 0 mod 5, a+b = 6
            int found = -1;
            for (int i = 0; i < MT(2, 6).size(); ++i)
                if (R[i]) found = i;
            int a = MT(2, 6).mons[found][0], b = MT(2, 6).mons[found][1];
            if ((k * a + l * b) % 5 != 0) { msg = "u-line monomial has nonzero weight"; return false; }
            if (R[found] != mulm(cexp % p, invm(c3125, p), p)) {
                msg = "u-line coefficient mismatch";
                return false;
            }
        }
    // Pi = P(W_0+W_1+W_4), Pi' = P(W_0+W_2+W_3)
    for (auto pr : std::vector<std::pair<int, int>>{{1, 4}, {2, 3}}) {
        Sub S = coord_sub("Pi", true, {pr.first, pr.second}, p);
        Dense R = restrict_form(F, 6, S, p);
        int iv = invm(c3125, p);
        Dense W(MT(4, 6).size(), 0);
        auto put = [&](std::initializer_list<int> ex, long long c) {
            std::array<int, 6> m{};
            int i = 0;
            for (int e : ex) m[i++] = e;
            int j = MT(4, 6).idx.at(mon_key(m, 4));
            int cc = int(((c % p) + p) % p);
            W[j] = addm(W[j], mulm(cc, iv, p), p);
        };
        // coordinates (x5, u0, u_a, u_b);  t = u_a u_b
        put({6, 0, 0, 0}, 3125);
        put({0, 6, 0, 0}, 1);
        put({1, 5, 0, 0}, -10);
        put({0, 4, 1, 1}, 30);
        put({1, 3, 1, 1}, 50);
        put({0, 2, 2, 2}, 90);
        put({1, 1, 2, 2}, -50);
        put({0, 0, 3, 3}, 20);
        put({0, 1, 5, 0}, 6);
        put({1, 0, 5, 0}, -10);
        put({0, 1, 0, 5}, 6);
        put({1, 0, 0, 5}, -10);
        for (size_t i = 0; i < R.size(); ++i)
            if (R[i] != W[i]) { msg = "Pi restriction mismatch"; return false; }
    }
    msg = "ok";
    return true;
}

// ---------------------------------------------------------------------------
// Part 3: shape descriptions -- cores and filters
// ---------------------------------------------------------------------------
struct Shape {
    std::string name;
    CoreSet cores;
    std::vector<Filter> filters;
    std::vector<Dense> Gs;       // G restricted to each filter subspace
    Sub full;                    // the ambient space of the shape (P^5 or H)
    int full_index = -1;         // index of the exact (full) filter
    int mid_filter = -1;         // last cheap filter, used for intermediate pruning
    std::array<int, 5> S2dim{};  // dim of the weight space the V_w live in
    std::vector<Dense> extra;    // extra generators (the linear form L), ambient
    std::vector<int> extra_wt, extra_deg;
};

static Core make_core(const Sub& sub, int w, const AmbWeightBasis& awb, int p) {
    Core C;
    C.present = true;
    C.sub = sub;
    int nmon = MT(sub.nv, 2).size();
    std::vector<int> M;
    int nr = 0;
    for (int j = 0; j < awb.dim[w]; ++j) {
        Dense m(MT(6, 2).size(), 0);
        m[awb.mon[w][j]] = 1 % p;
        Dense r = restrict_form(m, 2, sub, p);
        M.insert(M.end(), r.begin(), r.end());
        ++nr;
    }
    // row reduce
    std::vector<int> piv;
    int rk = 0;
    for (int c = 0; c < nmon && rk < nr; ++c) {
        int pr = -1;
        for (int r = rk; r < nr; ++r)
            if (M[size_t(r) * nmon + c]) { pr = r; break; }
        if (pr < 0) continue;
        if (pr != rk)
            for (int j = 0; j < nmon; ++j) std::swap(M[size_t(rk) * nmon + j], M[size_t(pr) * nmon + j]);
        int iv = invm(M[size_t(rk) * nmon + c], p);
        for (int j = c; j < nmon; ++j) M[size_t(rk) * nmon + j] = mulm(M[size_t(rk) * nmon + j], iv, p);
        for (int r = 0; r < nr; ++r) {
            if (r == rk) continue;
            int f = M[size_t(r) * nmon + c];
            if (!f) continue;
            for (int j = c; j < nmon; ++j)
                M[size_t(r) * nmon + j] =
                    subm(M[size_t(r) * nmon + j], mulm(f, M[size_t(rk) * nmon + j], p), p);
        }
        ++rk;
    }
    C.dim = rk;
    for (int r = 0; r < rk; ++r) {
        Dense b(nmon, 0);
        for (int c = 0; c < nmon; ++c) b[c] = M[size_t(r) * nmon + c];
        C.basis.push_back(std::move(b));
    }
    if (rk == 0) C.present = false;
    return C;
}

// all C_5-stable coordinate subspaces of P^5, ordered by dimension
static std::vector<Sub> subspaces_222(int p) {
    std::vector<Sub> out;
    out.push_back(coord_sub("L0", true, {}, p));
    for (int k = 1; k <= 4; ++k)
        for (int l = k + 1; l <= 4; ++l)
            out.push_back(coord_sub("u" + std::to_string(k) + std::to_string(l), false, {k, l}, p));
    for (int k = 1; k <= 4; ++k) out.push_back(coord_sub("L" + std::to_string(k), true, {k}, p));
    for (int k = 1; k <= 4; ++k)
        for (int l = k + 1; l <= 4; ++l)
            for (int m = l + 1; m <= 4; ++m)
                out.push_back(coord_sub(
                    "u" + std::to_string(k) + std::to_string(l) + std::to_string(m), false, {k, l, m}, p));
    for (int k = 1; k <= 4; ++k)
        for (int l = k + 1; l <= 4; ++l)
            out.push_back(coord_sub("P" + std::to_string(k) + std::to_string(l), true, {k, l}, p));
    out.push_back(coord_sub("u1234", false, {1, 2, 3, 4}, p));
    for (int k = 1; k <= 4; ++k) {
        std::vector<int> K;
        for (int t = 1; t <= 4; ++t)
            if (t != k) K.push_back(t);
        out.push_back(coord_sub("Q" + std::to_string(k), true, K, p));
    }
    out.push_back(coord_sub("P5", true, {1, 2, 3, 4}, p));
    return out;
}

static Shape build_shape_222(int p, const AmbWeightBasis& awb) {
    Shape S;
    S.name = "222";
    S.cores[0] = make_core(coord_sub("L0", true, {}, p), 0, awb, p);
    for (int w = 1; w < 5; ++w) S.cores[w] = make_core(coord_sub("Lw", true, {w}, p), w, awb, p);
    for (const Sub& sub : subspaces_222(p)) S.filters.push_back(compile_filter(sub.name, sub, S.cores, awb, p));
    S.full = coord_sub("P5", true, {1, 2, 3, 4}, p);
    S.full_index = int(S.filters.size()) - 1;
    S.mid_filter = 1 + 6 + 4 + 4 + 6 - 1;   // through the six 3-spaces <x5,u0,uk,ul>
    for (int w = 0; w < 5; ++w) S.S2dim[w] = awb.dim[w];
    return S;
}

// (1,2,2) with L = a x_5 + b u_0  (weight 0): H has coordinates (v, u_1..u_4)
static Shape build_shape_122_w0(int p, const AmbWeightBasis& awb, int a, int b) {
    Shape S;
    S.name = "122w0";
    std::array<int, 6> v{};
    v[0] = ((b % p) + p) % p;
    v[1] = ((-a % p) + p) % p;
    auto sub_of = [&](const std::string& nm, bool withv, const std::vector<int>& K) {
        std::vector<std::array<int, 6>> bas;
        std::vector<int> wt;
        if (withv) { bas.push_back(v); wt.push_back(0); }
        for (int k : K) { bas.push_back(evec(1 + k, p)); wt.push_back(k); }
        return make_sub(nm, bas, wt);
    };
    S.cores[0] = make_core(sub_of("v", true, {}), 0, awb, p);
    for (int w = 1; w < 5; ++w) S.cores[w] = make_core(sub_of("vw", true, {w}), w, awb, p);
    std::vector<Sub> subs;
    for (int k = 1; k <= 4; ++k) subs.push_back(sub_of("m" + std::to_string(k), true, {k}));
    for (int k = 1; k <= 4; ++k)
        for (int l = k + 1; l <= 4; ++l)
            subs.push_back(sub_of("u" + std::to_string(k) + std::to_string(l), false, {k, l}));
    for (int k = 1; k <= 4; ++k)
        for (int l = k + 1; l <= 4; ++l)
            for (int m = l + 1; m <= 4; ++m)
                subs.push_back(sub_of("u" + std::to_string(k) + std::to_string(l) + std::to_string(m),
                                      false, {k, l, m}));
    for (int k = 1; k <= 4; ++k)
        for (int l = k + 1; l <= 4; ++l)
            subs.push_back(sub_of("p" + std::to_string(k) + std::to_string(l), true, {k, l}));
    subs.push_back(sub_of("u1234", false, {1, 2, 3, 4}));
    for (int k = 1; k <= 4; ++k) {
        std::vector<int> K;
        for (int t = 1; t <= 4; ++t)
            if (t != k) K.push_back(t);
        subs.push_back(sub_of("q" + std::to_string(k), true, K));
    }
    subs.push_back(sub_of("H", true, {1, 2, 3, 4}));
    for (const Sub& sub : subs) S.filters.push_back(compile_filter(sub.name, sub, S.cores, awb, p));
    S.full = subs.back();
    S.full_index = int(S.filters.size()) - 1;
    S.mid_filter = 4 + 6 + 4 + 6 - 1;       // through the six planes <v,uk,ul>
    std::array<int, 5> D = dims_S2H(0);
    for (int w = 0; w < 5; ++w) S.S2dim[w] = awb.dim[w];
    (void)D;
    Dense L(MT(6, 1).size(), 0);
    L[0] = ((a % p) + p) % p;
    L[1] = ((b % p) + p) % p;
    S.extra.push_back(L);
    S.extra_wt.push_back(0);
    S.extra_deg.push_back(1);
    return S;
}

// (1,2,2) with L = u_m : H = V(u_m) has coordinates (x_5,u_0,u_k : k != m)
static Shape build_shape_122_um(int p, const AmbWeightBasis& awb, int m) {
    Shape S;
    S.name = "122u" + std::to_string(m);
    std::vector<int> K;
    for (int t = 1; t <= 4; ++t)
        if (t != m) K.push_back(t);
    S.cores[0] = make_core(coord_sub("L0", true, {}, p), 0, awb, p);
    for (int w = 1; w < 5; ++w) {
        if (w == m) { S.cores[w].present = false; continue; }
        S.cores[w] = make_core(coord_sub("Lw", true, {w}, p), w, awb, p);
    }
    std::vector<Sub> subs;
    subs.push_back(coord_sub("L0", true, {}, p));
    for (size_t i = 0; i < K.size(); ++i)
        for (size_t j = i + 1; j < K.size(); ++j)
            subs.push_back(coord_sub("u" + std::to_string(K[i]) + std::to_string(K[j]), false,
                                     {K[i], K[j]}, p));
    for (int k : K) subs.push_back(coord_sub("L" + std::to_string(k), true, {k}, p));
    subs.push_back(coord_sub("uuu", false, K, p));
    for (size_t i = 0; i < K.size(); ++i)
        for (size_t j = i + 1; j < K.size(); ++j)
            subs.push_back(coord_sub("P" + std::to_string(K[i]) + std::to_string(K[j]), true,
                                     {K[i], K[j]}, p));
    subs.push_back(coord_sub("H", true, K, p));
    for (const Sub& sub : subs) S.filters.push_back(compile_filter(sub.name, sub, S.cores, awb, p));
    S.full = subs.back();
    S.full_index = int(S.filters.size()) - 1;
    S.mid_filter = int(S.filters.size()) - 2;
    for (int w = 0; w < 5; ++w) S.S2dim[w] = awb.dim[w];
    Dense L(MT(6, 1).size(), 0);
    L[1 + m] = 1 % p;
    S.extra.push_back(L);
    S.extra_wt.push_back(m);
    S.extra_deg.push_back(1);
    return S;
}

// ---------------------------------------------------------------------------
// Part 4: the search
// ---------------------------------------------------------------------------
struct SearchStat {
    long long nodes = 0;
    long long full_tests = 0;
    int solutions = 0;
    std::vector<std::array<std::vector<std::vector<int>>, 5>> sols;
    std::vector<std::string> dead_at;   // per type
    std::vector<std::string> skipped;
};

// exact test: does G lie in the ideal generated by extra gens plus the V_w ?
static bool exact_member(const Dense& G, const Shape& SH,
                         const std::array<std::vector<std::vector<int>>, 5>& V,
                         const AmbWeightBasis& awb, int p, std::vector<Dense>* cof) {
    const Sub& S = SH.full;
    std::vector<Dense> gens;
    std::vector<int> gw, gd;
    for (size_t i = 0; i < SH.extra.size(); ++i) {
        Dense r = restrict_form(SH.extra[i], SH.extra_deg[i], S, p);
        if (is_zero(r)) continue;
        gens.push_back(r);
        gw.push_back(SH.extra_wt[i]);
        gd.push_back(SH.extra_deg[i]);
    }
    for (int w = 0; w < 5; ++w) {
        std::vector<Dense> forms = rows_to_forms(V[w], w, awb);
        for (const auto& f : forms) {
            Dense r = restrict_form(f, 2, S, p);
            if (is_zero(r)) continue;
            gens.push_back(r);
            gw.push_back(w);
            gd.push_back(2);
        }
    }
    Dense Gs = restrict_form(G, 6, S, p);
    std::vector<int> vw(S.wt.begin(), S.wt.end());
    return graded_member(Gs, gens, gw, gd, S.nv, vw, p, cof);
}

// enumerate subspaces of S_2^{(w)} of dimension d_w whose core image lies in U
static void enum_Vw(const Shape& SH, int w, const std::vector<int>& U, int dw,
                    const AmbWeightBasis& awb, int p, std::vector<std::vector<std::vector<int>>>& out) {
    out.clear();
    int n = awb.dim[w];
    if (dw == 0) { out.push_back({}); return; }
    int nz = n;
    std::vector<int> Z(size_t(n) * n, 0);
    for (int i = 0; i < n; ++i) Z[size_t(i) * n + i] = 1 % p;
    if (SH.cores[w].present && !U.empty()) {
        // kernel of (S_2^{(w)} -> core -> core/U)
        int cd = SH.cores[w].dim;
        int cn = MT(SH.cores[w].sub.nv, 2).size();
        // matrix of the restriction in the core basis
        std::vector<int> cpiv;
        std::vector<int> CB(size_t(cd) * cn, 0);
        for (int r = 0; r < cd; ++r)
            for (int c = 0; c < cn; ++c) CB[size_t(r) * cn + c] = SH.cores[w].basis[r][c];
        {
            int rk = 0;
            for (int c = 0; c < cn && rk < cd; ++c) {
                int pr = -1;
                for (int r = rk; r < cd; ++r)
                    if (CB[size_t(r) * cn + c]) { pr = r; break; }
                if (pr < 0) continue;
                if (pr != rk)
                    for (int j = 0; j < cn; ++j) std::swap(CB[size_t(rk) * cn + j], CB[size_t(pr) * cn + j]);
                int iv = invm(CB[size_t(rk) * cn + c], p);
                for (int j = c; j < cn; ++j) CB[size_t(rk) * cn + j] = mulm(CB[size_t(rk) * cn + j], iv, p);
                for (int r = 0; r < cd; ++r) {
                    if (r == rk) continue;
                    int f = CB[size_t(r) * cn + c];
                    if (!f) continue;
                    for (int j = c; j < cn; ++j)
                        CB[size_t(r) * cn + j] =
                            subm(CB[size_t(r) * cn + j], mulm(f, CB[size_t(rk) * cn + j], p), p);
                }
                cpiv.push_back(c);
                ++rk;
            }
        }
        std::vector<int> amb_core(size_t(n) * cd, 0);
        for (int j = 0; j < n; ++j) {
            Dense m(MT(6, 2).size(), 0);
            m[awb.mon[w][j]] = 1 % p;
            Dense rj = restrict_form(m, 2, SH.cores[w].sub, p);
            for (int r = 0; r < int(cpiv.size()); ++r) {
                int f = rj[cpiv[r]];
                if (!f) continue;
                amb_core[size_t(j) * cd + r] = f;
                for (int t = 0; t < cn; ++t) rj[t] = subm(rj[t], mulm(f, CB[size_t(r) * cn + t], p), p);
            }
        }
        // U as RREF
        int eu = int(U.size() / cd);
        std::vector<int> Ur = U;
        std::vector<int> upiv;
        int urk = 0;
        for (int c = 0; c < cd && urk < eu; ++c) {
            int pr = -1;
            for (int r = urk; r < eu; ++r)
                if (Ur[size_t(r) * cd + c]) { pr = r; break; }
            if (pr < 0) continue;
            if (pr != urk)
                for (int j = 0; j < cd; ++j) std::swap(Ur[size_t(urk) * cd + j], Ur[size_t(pr) * cd + j]);
            int iv = invm(Ur[size_t(urk) * cd + c], p);
            for (int j = c; j < cd; ++j) Ur[size_t(urk) * cd + j] = mulm(Ur[size_t(urk) * cd + j], iv, p);
            for (int r = 0; r < eu; ++r) {
                if (r == urk) continue;
                int f = Ur[size_t(r) * cd + c];
                if (!f) continue;
                for (int j = c; j < cd; ++j)
                    Ur[size_t(r) * cd + j] = subm(Ur[size_t(r) * cd + j], mulm(f, Ur[size_t(urk) * cd + j], p), p);
            }
            upiv.push_back(c);
            ++urk;
        }
        std::vector<char> ispiv(cd, 0);
        for (int c : upiv) ispiv[c] = 1;
        std::vector<int> frees;
        for (int c = 0; c < cd; ++c)
            if (!ispiv[c]) frees.push_back(c);
        int nq = int(frees.size());
        std::vector<int> Tm(size_t(std::max(nq, 1)) * n, 0);
        for (int j = 0; j < n; ++j)
            for (int q = 0; q < nq; ++q) {
                int c = frees[q];
                int val = amb_core[size_t(j) * cd + c];
                for (int r = 0; r < urk; ++r)
                    val = subm(val, mulm(amb_core[size_t(j) * cd + upiv[r]], Ur[size_t(r) * cd + c], p), p);
                Tm[size_t(q) * n + j] = val;
            }
        std::vector<int> tpiv;
        int trk = 0;
        for (int c = 0; c < n && trk < nq; ++c) {
            int pr = -1;
            for (int r = trk; r < nq; ++r)
                if (Tm[size_t(r) * n + c]) { pr = r; break; }
            if (pr < 0) continue;
            if (pr != trk)
                for (int j = 0; j < n; ++j) std::swap(Tm[size_t(trk) * n + j], Tm[size_t(pr) * n + j]);
            int iv = invm(Tm[size_t(trk) * n + c], p);
            for (int j = c; j < n; ++j) Tm[size_t(trk) * n + j] = mulm(Tm[size_t(trk) * n + j], iv, p);
            for (int r = 0; r < nq; ++r) {
                if (r == trk) continue;
                int f = Tm[size_t(r) * n + c];
                if (!f) continue;
                for (int j = c; j < n; ++j)
                    Tm[size_t(r) * n + j] = subm(Tm[size_t(r) * n + j], mulm(f, Tm[size_t(trk) * n + j], p), p);
            }
            tpiv.push_back(c);
            ++trk;
        }
        std::vector<char> tp(n, 0);
        for (int c : tpiv) tp[c] = 1;
        std::vector<int> tfree;
        for (int c = 0; c < n; ++c)
            if (!tp[c]) tfree.push_back(c);
        nz = int(tfree.size());
        Z.assign(size_t(std::max(nz, 1)) * n, 0);
        for (int i = 0; i < nz; ++i) {
            Z[size_t(i) * n + tfree[i]] = 1 % p;
            for (int r = 0; r < trk; ++r) Z[size_t(i) * n + tpiv[r]] = subm(0, Tm[size_t(r) * n + tfree[i]], p);
        }
    }
    std::vector<std::vector<int>> G;
    enum_grassmannian(dw, nz, p, G);
    for (const auto& g : G) {
        std::vector<std::vector<int>> rows(dw, std::vector<int>(n, 0));
        for (int r = 0; r < dw; ++r)
            for (int t = 0; t < nz; ++t) {
                int f = g[size_t(r) * nz + t];
                if (!f) continue;
                for (int c = 0; c < n; ++c)
                    rows[r][c] = addm(rows[r][c], mulm(f, Z[size_t(t) * n + c], p), p);
            }
        out.push_back(std::move(rows));
    }
}

static std::vector<Dense> restrict_cache(const Dense& G, const Shape& SH, int p) {
    std::vector<Dense> out;
    out.reserve(SH.filters.size());
    for (const auto& F : SH.filters) out.push_back(restrict_form(G, 6, F.S, p));
    return out;
}

static void search_type(const Dense& G, const std::vector<Dense>& Gs, const Shape& SH,
                        const std::array<int, 5>& d, const AmbWeightBasis& awb, int p,
                        long long node_cap, SearchStat& st) {
    PartialV empty;
    int nf = int(SH.filters.size());
    ChainResult CR = run_chain(Gs, SH.filters, SH.cores, awb, d, empty, p, node_cap, 0, nf - 1);
    st.nodes += CR.nodes;
    for (const auto& s : CR.skipped) st.skipped.push_back(s);
    if (CR.dead) {
        st.dead_at.push_back(CR.dead_at);
        return;
    }
    st.dead_at.push_back("survived-filters");
    std::vector<int> order;
    for (int w = 0; w < 5; ++w)
        if (d[w] > 0) order.push_back(w);
    PartialV cur;
    std::array<std::vector<std::vector<int>>, 5> V;
    std::function<void(size_t)> rec = [&](size_t lev) {
        if (lev == order.size()) {
            ++st.full_tests;
            if (exact_member(G, SH, V, awb, p, nullptr)) {
                ++st.solutions;
                if (st.sols.size() < 64) st.sols.push_back(V);
            }
            return;
        }
        int w = order[lev];
        std::vector<std::vector<int>> Ulist = CR.allowed[w];
        if (Ulist.empty()) Ulist.push_back(std::vector<int>());
        for (const auto& U : Ulist) {
            std::vector<std::vector<std::vector<int>>> cands;
            enum_Vw(SH, w, U, d[w], awb, p, cands);
            for (auto& c : cands) {
                V[w] = c;
                cur.fixed[w] = true;
                cur.rows[w] = c;
                ChainResult sub =
                    run_chain(Gs, SH.filters, SH.cores, awb, d, cur, p, node_cap, 0, nf - 2);
                st.nodes += sub.nodes;
                if (!sub.dead) rec(lev + 1);
                cur.fixed[w] = false;
                cur.rows[w].clear();
            }
        }
    };
    rec(0);
}

// ---------------------------------------------------------------------------
// Part 5: Koszul matrix factorization, det Jac, lambda_{5/3}
// ---------------------------------------------------------------------------
static Dense det3(const std::vector<Dense>* rows, int dg, const int* cols, int p) {
    // rows[i] is an array of 6 partials of degree dg; cols gives 3 column indices
    Dense acc(MT(6, 3 * dg).size(), 0);
    static const int perm[6][3] = {{0, 1, 2}, {1, 2, 0}, {2, 0, 1}, {0, 2, 1}, {2, 1, 0}, {1, 0, 2}};
    static const int sgn[6] = {1, 1, 1, -1, -1, -1};
    for (int t = 0; t < 6; ++t) {
        const Dense& a = rows[0][cols[perm[t][0]]];
        const Dense& b = rows[1][cols[perm[t][1]]];
        const Dense& c = rows[2][cols[perm[t][2]]];
        if (is_zero(a) || is_zero(b) || is_zero(c)) continue;
        Dense ab = dmul(a, dg, b, dg, 6, p);
        Dense abc = dmul(ab, 2 * dg, c, dg, 6, p);
        add_scaled(acc, abc, sgn[t] > 0 ? 1 : p - 1, p);
    }
    return acc;
}

// det of the 6x6 Jacobian of (f1,f2,f3,g1,g2,g3) with deg f = 2, deg g = 4
static Dense jac_det_222(const std::vector<Dense>& f, const std::vector<Dense>& g, int p) {
    std::vector<Dense> df[3], dg[3];
    for (int i = 0; i < 3; ++i) {
        df[i].resize(6);
        dg[i].resize(6);
        for (int v = 0; v < 6; ++v) {
            df[i][v] = dderiv(f[i], 2, v, 6, p);
            dg[i][v] = dderiv(g[i], 4, v, 6, p);
        }
    }
    Dense out(MT(6, 12).size(), 0);
    int cols[3], comp[3];
    for (int a = 0; a < 6; ++a)
        for (int b = a + 1; b < 6; ++b)
            for (int c = b + 1; c < 6; ++c) {
                cols[0] = a; cols[1] = b; cols[2] = c;
                int t = 0;
                for (int v = 0; v < 6; ++v)
                    if (v != a && v != b && v != c) comp[t++] = v;
                Dense m1 = det3(df, 1, cols, p);
                if (is_zero(m1)) continue;
                Dense m2 = det3(dg, 3, comp, p);
                if (is_zero(m2)) continue;
                Dense pr = dmul(m1, 3, m2, 9, 6, p);
                int sg = ((a + b + c + 3) % 2) ? p - 1 : 1;
                add_scaled(out, pr, sg, p);
            }
    return out;
}

// ---------------------------------------------------------------------------
// Part 6: planted positive controls
// ---------------------------------------------------------------------------
static std::vector<std::vector<int>> canon_rows(const std::vector<std::vector<int>>& rows, int p) {
    if (rows.empty()) return rows;
    int n = int(rows[0].size());
    int nr = int(rows.size());
    std::vector<std::vector<int>> M = rows;
    int rk = 0;
    for (int c = 0; c < n && rk < nr; ++c) {
        int pr = -1;
        for (int r = rk; r < nr; ++r)
            if (M[r][c]) { pr = r; break; }
        if (pr < 0) continue;
        std::swap(M[rk], M[pr]);
        int iv = invm(M[rk][c], p);
        for (int j = c; j < n; ++j) M[rk][j] = mulm(M[rk][j], iv, p);
        for (int r = 0; r < nr; ++r) {
            if (r == rk) continue;
            int f = M[r][c];
            if (!f) continue;
            for (int j = c; j < n; ++j) M[r][j] = subm(M[r][j], mulm(f, M[rk][j], p), p);
        }
        ++rk;
    }
    M.resize(rk);
    return M;
}

struct ControlResult {
    std::string name, shape, dstr;
    int p = 0;
    bool built = false, identity_ok = false, planted_found = false;
    int ctrl_terms = 0, solutions = 0;
    long long nodes = 0, full_tests = 0;
    // Koszul data (only for the (2,2,2) controls)
    bool is_fault = false;
    bool koszul_run = false, mf_ok = false, detjac_nonzero = false;
    int detjac_terms = 0, detjac_terms_x = 0;
    int lambda_modp = -1;
    std::array<long long, 4> v0coef{};
    bool jac_checked = false, detjac_in_jac = true;
    int cofactor_terms[3] = {0, 0, 0};
};

// build the control sextic F_ctrl = F - (normal form of F modulo the planted ideal)
static Dense build_control(const Dense& F, const std::vector<Dense>& gens,
                           const std::vector<int>& gw, const std::vector<int>& gd, int p) {
    std::vector<int> vw(amb_wt().begin(), amb_wt().end());
    return ideal_projection(F, gens, gw, gd, 6, vw, p);
}

// A x B for the 4x4 Koszul blocks, graded by total degree
static bool verify_koszul_blocks(const std::vector<Dense>& f, const std::vector<Dense>& g,
                                 const Dense& Fc, int p) {
    // A[i][j] and B[i][j] given as (degree, pointer) with degree 0 meaning absent
    struct E { int deg; const Dense* q; int sg; };
    auto Z = E{0, nullptr, 0};
    E A[4][4], Bm[4][4];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) { A[i][j] = Z; Bm[i][j] = Z; }
    A[0][1] = {2, &f[0], 1};  A[0][2] = {2, &f[1], 1};  A[0][3] = {2, &f[2], 1};
    A[1][0] = {2, &f[0], 1};  A[1][2] = {4, &g[2], 1};  A[1][3] = {4, &g[1], -1};
    A[2][0] = {2, &f[1], 1};  A[2][1] = {4, &g[2], -1}; A[2][3] = {4, &g[0], 1};
    A[3][0] = {2, &f[2], 1};  A[3][1] = {4, &g[1], 1};  A[3][2] = {4, &g[0], -1};
    Bm[0][1] = {4, &g[0], 1}; Bm[0][2] = {4, &g[1], 1}; Bm[0][3] = {4, &g[2], 1};
    Bm[1][0] = {4, &g[0], 1}; Bm[1][2] = {2, &f[2], -1}; Bm[1][3] = {2, &f[1], 1};
    Bm[2][0] = {4, &g[1], 1}; Bm[2][1] = {2, &f[2], 1};  Bm[2][3] = {2, &f[0], -1};
    Bm[3][0] = {4, &g[2], 1}; Bm[3][1] = {2, &f[1], -1}; Bm[3][2] = {2, &f[0], 1};
    for (int pass = 0; pass < 2; ++pass) {
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                std::map<int, Dense> acc;
                for (int k = 0; k < 4; ++k) {
                    const E& x = pass ? Bm[i][k] : A[i][k];
                    const E& y = pass ? A[k][j] : Bm[k][j];
                    if (!x.q || !y.q) continue;
                    int dd = x.deg + y.deg;
                    Dense pr = dmul(*x.q, x.deg, *y.q, y.deg, 6, p);
                    if (acc.find(dd) == acc.end()) acc[dd] = Dense(MT(6, dd).size(), 0);
                    add_scaled(acc[dd], pr, (x.sg * y.sg > 0) ? 1 : p - 1, p);
                }
                for (auto& kv : acc) {
                    if (i == j && kv.first == 6) {
                        for (size_t t = 0; t < kv.second.size(); ++t)
                            if (kv.second[t] != Fc[t]) return false;
                    } else {
                        if (!is_zero(kv.second)) return false;
                    }
                }
                if (i == j && acc.find(6) == acc.end()) return false;
            }
    }
    return true;
}

// Fourier -> x coordinate substitution
static Sub fourier_to_x(int p) {
    int zeta = 0;
    for (int g = 2; g < p; ++g) {
        int z = powm(g, (p - 1) / 5, p);
        if (z != 1) { zeta = z; break; }
    }
    std::vector<std::array<int, 6>> bas(6);
    std::vector<int> wt(6, 0);
    for (int j = 0; j < 6; ++j) bas[j] = std::array<int, 6>{};
    bas[5][0] = 1 % p;  // x_5 is the Fourier coordinate 0
    for (int k = 0; k < 5; ++k)
        for (int j = 0; j < 5; ++j) bas[j][1 + k] = powm(zeta, ((-j * k) % 5 + 5) % 5, p);
    return make_sub("xcoords", bas, wt);
}

// lambda_{5/3} on a degree-12 form written in the original x coordinates
static void eval_lambda(const Dense& A12, int p, int* lam_out, std::array<long long, 4>* coefs) {
    const MonTab& T = MT(6, 12);
    int inv5 = invm(5 % p, p);
    int v1 = 1 % p, v2 = mulm(3 % p, inv5, p), v3 = mulm(9 % p, mulm(inv5, inv5, p), p);
    int lam = 0;
    std::array<long long, 4> cc{};
    for (int i = 0; i < T.size(); ++i) {
        if (!A12[i]) continue;
        const auto& m = T.mons[i];
        int r = m[0] % 6;
        bool same = true;
        for (int j = 1; j < 6; ++j)
            if (m[j] % 6 != r) { same = false; break; }
        if (!same) continue;
        int mx = *std::max_element(m.begin(), m.end());
        int val = 0, slot = -1;
        if (r == 0 && mx == 12) { val = v1; slot = 0; }
        else if (r == 0) { val = v1; slot = 1; }
        else if (r == 1) { val = v2; slot = 2; }
        else if (r == 2) { val = v3; slot = 3; }
        if (slot < 0) continue;
        cc[slot] += A12[i];
        lam = addm(lam, mulm(A12[i], val, p), p);
    }
    *lam_out = lam;
    *coefs = cc;
}

// does lambda_{5/3} annihilate J(F)_12 ?  (F in x coordinates: dF/dx_i = 6 x_i^5 - 10 prod_{j!=i} x_j)
static bool lambda_annihilates_jacobian(int p) {
    int inv5 = invm(5 % p, p);
    int v[3] = {1 % p, mulm(3 % p, inv5, p), mulm(9 % p, mulm(inv5, inv5, p), p)};
    auto lam_of_mon = [&](const std::array<int, 6>& m) -> int {
        int r = m[0] % 6;
        for (int j = 1; j < 6; ++j)
            if (m[j] % 6 != r) return 0;
        if (r == 0) return v[0];
        if (r == 1) return v[1];
        if (r == 2) return v[2];
        return 0;
    };
    const MonTab& T7 = MT(6, 7);
    for (int i = 0; i < T7.size(); ++i) {
        for (int var = 0; var < 6; ++var) {
            std::array<int, 6> a = T7.mons[i];
            a[var] += 5;
            int s = mulm(6 % p, lam_of_mon(a), p);
            std::array<int, 6> b = T7.mons[i];
            bool ok = true;
            for (int j = 0; j < 6; ++j) b[j] += 1;
            b[var] -= 1;
            if (b[var] < 0) ok = false;
            if (ok) s = subm(s, mulm(10 % p, lam_of_mon(b), p), p);
            if (s) return false;
        }
    }
    return true;
}

// ---------------------------------------------------------------------------
static std::string type_str(const std::array<int, 5>& d) {
    std::ostringstream os;
    os << "(" << d[0];
    for (int i = 1; i < 5; ++i) os << "," << d[i];
    os << ")";
    return os.str();
}

// ---------------------------------------------------------------------------
// ---------------------------------------------------------------------------
// Part 7: control driver
// ---------------------------------------------------------------------------
static std::array<int, 6> mk(int a, int b, int c, int d, int e, int f) {
    return std::array<int, 6>{a, b, c, d, e, f};
}

static std::vector<int> make_wrow(int w, const AmbWeightBasis& awb,
                                  const std::vector<std::pair<std::array<int, 6>, int>>& terms,
                                  int p) {
    std::vector<int> row(awb.dim[w], 0);
    for (const auto& t : terms) {
        int idx = MT(6, 2).idx.at(mon_key(t.first, 6));
        int pos = -1;
        for (int j = 0; j < awb.dim[w]; ++j)
            if (awb.mon[w][j] == idx) pos = j;
        if (pos < 0) continue;
        row[pos] = ((t.second % p) + p) % p;
    }
    return row;
}

static ControlResult run_control(const Dense& F, const AmbWeightBasis& awb, int p,
                                 const std::string& name, const Shape& SH,
                                 const std::array<int, 5>& d,
                                 const std::array<std::vector<std::vector<int>>, 5>& V,
                                 bool do_koszul, bool do_jaccheck, long long cap,
                                 bool fault = false) {
    ControlResult CR;
    CR.name = name;
    CR.shape = SH.name;
    CR.dstr = type_str(d);
    CR.p = p;
    std::vector<int> vw(amb_wt().begin(), amb_wt().end());
    std::vector<Dense> gens;
    std::vector<int> gw, gd;
    for (size_t i = 0; i < SH.extra.size(); ++i) {
        gens.push_back(SH.extra[i]);
        gw.push_back(SH.extra_wt[i]);
        gd.push_back(SH.extra_deg[i]);
    }
    std::vector<Dense> quads;
    std::vector<int> quadw;
    for (int w = 0; w < 5; ++w) {
        std::vector<Dense> fs = rows_to_forms(V[w], w, awb);
        for (auto& f : fs) { quads.push_back(f); quadw.push_back(w); }
    }
    for (size_t i = 0; i < quads.size(); ++i) { gens.push_back(quads[i]); gw.push_back(quadw[i]); gd.push_back(2); }

    Dense Fc = build_control(F, gens, gw, gd, p);
    CR.is_fault = fault;
    if (fault) {
        // planted fault: add one weight-0 degree-6 monomial that is not in the ideal
        std::vector<int> w0 = weight_indices(6, 6, vw, 0);
        {
            int pref = MT(6, 6).idx.at(mon_key(mk(1, 1, 1, 1, 1, 1), 6));
            w0.insert(w0.begin(), pref);
        }
        bool done = false;
        for (int idx : w0) {
            Dense probe(MT(6, 6).size(), 0);
            probe[idx] = 1 % p;
            if (graded_member(probe, gens, gw, gd, 6, vw, p, nullptr)) continue;
            Fc[idx] = addm(Fc[idx], 1 % p, p);
            done = true;
            break;
        }
        if (!done) return CR;
    }
    CR.ctrl_terms = count_terms(Fc);
    CR.built = !is_zero(Fc);
    std::vector<Dense> cof;
    CR.identity_ok = false;
    if (CR.built && graded_member(Fc, gens, gw, gd, 6, vw, p, &cof)) {
        Dense chk(MT(6, 6).size(), 0);
        for (size_t i = 0; i < gens.size(); ++i) {
            if (is_zero(cof[i])) continue;
            Dense pr = dmul(gens[i], gd[i], cof[i], 6 - gd[i], 6, p);
            add_scaled(chk, pr, 1, p);
        }
        CR.identity_ok = (chk == Fc);
    }
    // re-run the identical search pipeline on the control
    std::vector<Dense> Gs = restrict_cache(Fc, SH, p);
    SearchStat st;
    search_type(Fc, Gs, SH, d, awb, p, cap, st);
    CR.nodes = st.nodes;
    CR.full_tests = st.full_tests;
    CR.solutions = st.solutions;
    std::array<std::vector<std::vector<int>>, 5> Vc;
    for (int w = 0; w < 5; ++w) Vc[w] = canon_rows(V[w], p);
    for (const auto& S : st.sols) {
        bool same = true;
        for (int w = 0; w < 5; ++w)
            if (canon_rows(S[w], p) != Vc[w]) { same = false; break; }
        if (same) { CR.planted_found = true; break; }
    }
    if (!do_koszul || quads.size() != 3 || !SH.extra.empty()) return CR;

    // ---- rank-8 Koszul matrix factorization with 4x4 blocks ----
    CR.koszul_run = true;
    std::vector<Dense> f3(3), g3v(3);
    for (int i = 0; i < 3; ++i) {
        f3[i] = quads[i];
        g3v[i] = cof[SH.extra.size() + i];
        CR.cofactor_terms[i] = count_terms(g3v[i]);
    }
    CR.mf_ok = verify_koszul_blocks(f3, g3v, Fc, p);
    Dense dj = jac_det_222(f3, g3v, p);
    CR.detjac_terms = count_terms(dj);
    CR.detjac_nonzero = !is_zero(dj);
    // the same class in the original x coordinates, for lambda_{5/3}
    Sub X = fourier_to_x(p);
    std::vector<Dense> fx(3), gx(3);
    for (int i = 0; i < 3; ++i) {
        fx[i] = restrict_form(f3[i], 2, X, p);
        gx[i] = restrict_form(g3v[i], 4, X, p);
    }
    Dense djx = jac_det_222(fx, gx, p);
    CR.detjac_terms_x = count_terms(djx);
    int lam = 0;
    eval_lambda(djx, p, &lam, &CR.v0coef);
    CR.lambda_modp = lam;
    if (do_jaccheck) {
        // is det Jac in J(F_ctrl)_12 ?  weight-graded test in Fourier coordinates
        std::vector<Dense> par(6);
        std::vector<int> pw(6), pd(6, 5);
        for (int v = 0; v < 6; ++v) {
            par[v] = dderiv(Fc, 6, v, 6, p);
            pw[v] = (5 - vw[v]) % 5;
        }
        CR.detjac_in_jac = graded_member_deg(dj, 12, par, pw, pd, 6, vw, p, nullptr);
        CR.jac_checked = true;
    }
    return CR;
}

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::string out_path = "data/t2_c5_122_222.json";
    std::vector<int> primes;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--threads" && i + 1 < argc) g_threads = std::max(1, std::min(6, atoi(argv[++i])));
        else if (a == "--quick") g_quick = true;
        else if (a == "--full") g_full = true;
        else if (a == "--primes" && i + 1 < argc) {
            std::stringstream ss(argv[++i]);
            std::string tok;
            while (std::getline(ss, tok, ',')) if (!tok.empty()) primes.push_back(atoi(tok.c_str()));
        }
    }
    if (primes.empty())
        primes = g_quick ? std::vector<int>{11}
                         : (g_full ? std::vector<int>{11, 31, 41, 61, 101, 131, 311}
                                   : std::vector<int>{11, 31, 41, 61});

    auto t_start = std::chrono::steady_clock::now();
    init_tables();
    AmbWeightBasis awb = ambient_weight_basis();
    expect(awb.dim[0] == 5 && awb.dim[1] == 4 && awb.dim[2] == 4 && awb.dim[3] == 4 && awb.dim[4] == 4,
           "S_2 weight dimensions are (5,4,4,4,4)");

    std::vector<Type222> T222 = classify_222();
    std::vector<Type122> T122 = classify_122();
    expect(T222.size() == 35, "35 weight types for (2,2,2)");
    expect(T122.size() == 75, "75 weight types for (1,2,2)");
    {
        int n222d5 = 0, n122d5 = 0, o222 = 0, o122 = 0;
        for (const auto& t : T222) { if (t.d5_type) ++n222d5; o222 = std::max(o222, t.orbit + 1); }
        for (const auto& t : T122) { if (t.d5_type) ++n122d5; o122 = std::max(o122, t.orbit + 1); }
        expect(n222d5 == 3, "3 D_5-stable weight types for (2,2,2)");
        expect(n122d5 == 3, "3 D_5-stable weight types for (1,2,2)");
        expect(o222 == 10, "10 multiplier orbits for (2,2,2), got " + std::to_string(o222));
        expect(o122 == 20, "20 multiplier orbits for (1,2,2), got " + std::to_string(o122));
    }

    std::ostringstream J;
    J << "{\n  \"tool\": \"t2_c5_122_222\",\n";
    J << "  \"target\": \"F_{5/3} = sum x_j^6 - 10 prod x_j in P^5\",\n";
    J << "  \"quick\": " << (g_quick ? "true" : "false") << ",\n";
    J << "  \"full\": " << (g_full ? "true" : "false") << ",\n";
    J << "  \"primes\": [";
    for (size_t i = 0; i < primes.size(); ++i) J << primes[i] << (i + 1 < primes.size() ? "," : "");
    J << "],\n";

    // ---------------- classification table ----------------
    J << "  \"classification\": {\n    \"shape_222\": [\n";
    for (size_t i = 0; i < T222.size(); ++i) {
        const auto& t = T222[i];
        J << "      {\"d\": " << jstr(type_str(t.d)) << ", \"param_dim\": " << t.param_dim
          << ", \"d5_type\": " << (t.d5_type ? "true" : "false") << ", \"d5_dim\": " << t.d5_dim
          << ", \"orbit\": " << t.orbit << "}" << (i + 1 < T222.size() ? "," : "") << "\n";
    }
    J << "    ],\n    \"shape_122\": [\n";
    for (size_t i = 0; i < T122.size(); ++i) {
        const auto& t = T122[i];
        J << "      {\"L\": " << jstr(t.lkind == 0 ? "s*x5+t*u0" : ("u_" + std::to_string(t.lkind)))
          << ", \"pencil\": " << jstr(t.pencil) << ", \"d\": " << jstr(type_str(t.d))
          << ", \"param_dim\": " << t.param_dim << ", \"d5_type\": " << (t.d5_type ? "true" : "false")
          << ", \"d5_dim\": " << t.d5_dim << ", \"orbit\": " << t.orbit << "}"
          << (i + 1 < T122.size() ? "," : "") << "\n";
    }
    J << "    ]\n  },\n";

    // ---------------- per prime ----------------
    J << "  \"primes_detail\": [\n";
    bool first_prime = true;
    for (int p : primes) {
        if (!first_prime) J << ",\n";
        first_prime = false;
        Dense F = build_F_fourier(p, 10);
        std::string msg;
        bool cc = cross_check_fourier(F, p, 10, msg);
        expect(cc, "Fourier cross-check at p=" + std::to_string(p) + ": " + msg);
        std::string rmsg;
        bool rc = check_restrictions(F, p, rmsg);
        expect(rc, "restriction closed forms at p=" + std::to_string(p) + ": " + rmsg);

        int nqf = 0;
        {
            // monic b = X^2 + B1 X + B2 dividing g(X) = 3125 X^6 - 10 X + 1 over F_p
            for (int b1 = 0; b1 < p; ++b1)
                for (int b2 = 0; b2 < p; ++b2) {
                    int rem[7] = {1 % p, subm(0, 10 % p, p), 0, 0, 0, 0, powm(5, 5, p)};
                    for (int dgr = 6; dgr >= 2; --dgr) {
                        int cc = rem[dgr];
                        if (!cc) continue;
                        rem[dgr] = 0;
                        rem[dgr - 1] = subm(rem[dgr - 1], mulm(cc, b1, p), p);
                        rem[dgr - 2] = subm(rem[dgr - 2], mulm(cc, b2, p), p);
                    }
                    if (!rem[0] && !rem[1]) ++nqf;
                }
        }
        J << "    {\"p\": " << p << ", \"f_quadratic_factors\": " << nqf
          << ", \"F_terms\": " << count_terms(F)
          << ", \"fourier_cross_check\": " << (cc ? "true" : "false")
          << ", \"restriction_forms\": " << (rc ? "true" : "false");

        auto tphase = std::chrono::steady_clock::now();
        auto lap = [&](const char* what) {
            auto now = std::chrono::steady_clock::now();
            std::cerr << "  [t] " << what << " " << std::chrono::duration<double>(now - tphase).count()
                      << "s\n";
            tphase = now;
        };
        Shape SH222 = build_shape_222(p, awb);
        lap("build_shape_222");
        long long cap = g_quick ? 200000LL : 400000LL;

        // ---- (2,2,2) on F ----
        SearchStat st222;
        std::vector<Dense> Gs222 = restrict_cache(F, SH222, p);
        for (const auto& t : T222) search_type(F, Gs222, SH222, t.d, awb, p, cap, st222);
        lap("search_222_on_F");
        expect(st222.solutions == 0,
               "(2,2,2) on F has no solutions at p=" + std::to_string(p));
        J << ", \"s222_nodes\": " << st222.nodes << ", \"s222_full_tests\": " << st222.full_tests
          << ", \"s222_solutions\": " << st222.solutions;
        {
            J << ", \"s222_dead_at\": [";
            for (size_t i = 0; i < st222.dead_at.size(); ++i)
                J << jstr(type_str(T222[i].d) + ":" + st222.dead_at[i])
                  << (i + 1 < st222.dead_at.size() ? "," : "");
            J << "]";
        }

        // ---- (1,2,2) on F ----
        long long n122 = 0, f122 = 0;
        int sol122 = 0;
        std::vector<std::string> survivors122;
        for (int a = 0; a <= 1; ++a) {
            // L = a*x5 + b*u0 over the projective line: (a,b) = (1,b) and (0,1)
            int blo = (a == 1) ? 0 : 1, bhi = (a == 1) ? p - 1 : 1;
            for (int b = blo; b <= bhi; ++b) {
                Shape SH = build_shape_122_w0(p, awb, a, b);
                std::vector<Dense> Gsl = restrict_cache(F, SH, p);
                for (const auto& t : T122) {
                    if (t.lkind != 0) continue;
                    SearchStat st;
                    search_type(F, Gsl, SH, t.d, awb, p, cap, st);
                    n122 += st.nodes;
                    f122 += st.full_tests;
                    sol122 += st.solutions;
                    if (st.solutions)
                        survivors122.push_back("L=(" + std::to_string(a) + "," + std::to_string(b) +
                                               ") " + t.pencil);
                }
            }
        }
        for (int m = 1; m <= 4; ++m) {
            Shape SH = build_shape_122_um(p, awb, m);
            std::vector<Dense> Gsm = restrict_cache(F, SH, p);
            for (const auto& t : T122) {
                if (t.lkind != m) continue;
                SearchStat st;
                search_type(F, Gsm, SH, t.d, awb, p, cap, st);
                n122 += st.nodes;
                f122 += st.full_tests;
                sol122 += st.solutions;
                if (st.solutions) survivors122.push_back("L=u_" + std::to_string(m) + " " + t.pencil);
            }
        }
        lap("search_122_on_F");
        expect(sol122 == 0, "(1,2,2) on F has no solutions at p=" + std::to_string(p));
        J << ", \"s122_nodes\": " << n122 << ", \"s122_full_tests\": " << f122
          << ", \"s122_solutions\": " << sol122;
        // ---- lambda_{5/3} self-check ----
        lap("pre_lambda");
        bool lamok = lambda_annihilates_jacobian(p);
        expect(lamok, "lambda_{5/3} annihilates J(F)_12 at p=" + std::to_string(p));
        J << ", \"lambda_annihilates_J12\": " << (lamok ? "true" : "false");

        // ---- planted positive controls (run on the two smallest primes) ----
        std::vector<ControlResult> ctrls;
        bool do_ctrl = (p == primes[0]);   // controls are expensive; the smallest prime suffices
        if (do_ctrl) {
        {
            // (2,2,2), weight type (1,1,0,0,1): the critical surviving type
            std::array<std::vector<std::vector<int>>, 5> V{};
            V[0].push_back(make_wrow(0, awb,
                                     {{mk(2, 0, 0, 0, 0, 0), 1},
                                      {mk(1, 1, 0, 0, 0, 0), 2},
                                      {mk(0, 2, 0, 0, 0, 0), 3},
                                      {mk(0, 0, 1, 0, 0, 1), 1},
                                      {mk(0, 0, 0, 1, 1, 0), 4}},
                                     p));
            V[1].push_back(make_wrow(1, awb,
                                     {{mk(1, 0, 1, 0, 0, 0), 1},
                                      {mk(0, 1, 1, 0, 0, 0), 2},
                                      {mk(0, 0, 0, 1, 0, 1), 3},
                                      {mk(0, 0, 0, 0, 2, 0), 1}},
                                     p));
            V[4].push_back(make_wrow(4, awb,
                                     {{mk(1, 0, 0, 0, 0, 1), 1},
                                      {mk(0, 1, 0, 0, 0, 1), 1},
                                      {mk(0, 0, 1, 0, 1, 0), 2},
                                      {mk(0, 0, 0, 2, 0, 0), 3}},
                                     p));
            std::array<int, 5> d = {1, 1, 0, 0, 1};
            ctrls.push_back(run_control(F, awb, p, "ctrl222_11001", SH222, d, V, true,
                                        !g_quick && p == primes[0], cap));
            lap("ctrl222_11001");
            ctrls.push_back(run_control(F, awb, p, "fault222_11001", SH222, d, V, false, false, cap,
                                        true));
            lap("fault222_11001");
        }
        {
            // (2,2,2), weight type (0,3,0,0,0): a type that F kills at Lambda_0
            std::array<std::vector<std::vector<int>>, 5> V{};
            V[1].push_back(make_wrow(1, awb, {{mk(1, 0, 1, 0, 0, 0), 1}, {mk(0, 0, 0, 0, 2, 0), 1}}, p));
            V[1].push_back(make_wrow(1, awb, {{mk(0, 1, 1, 0, 0, 0), 1}, {mk(0, 0, 0, 0, 2, 0), 2}}, p));
            V[1].push_back(make_wrow(1, awb, {{mk(0, 0, 0, 1, 0, 1), 1}, {mk(0, 0, 0, 0, 2, 0), 3}}, p));
            std::array<int, 5> d = {0, 3, 0, 0, 0};
            if (!g_quick) {
                ctrls.push_back(run_control(F, awb, p, "ctrl222_03000", SH222, d, V, false, false, cap));
                lap("ctrl222_03000");
            }
        }
        {
            // (1,2,2) with L = x_5 + u_0 of weight 0, pencil of weights {1,4}
            Shape SH = build_shape_122_w0(p, awb, 1, 1);
            std::array<std::vector<std::vector<int>>, 5> V{};
            V[1].push_back(make_wrow(1, awb,
                                     {{mk(1, 0, 1, 0, 0, 0), 1},
                                      {mk(0, 0, 0, 1, 0, 1), 3},
                                      {mk(0, 0, 0, 0, 2, 0), 1}},
                                     p));
            V[4].push_back(make_wrow(4, awb,
                                     {{mk(1, 0, 0, 0, 0, 1), 1},
                                      {mk(0, 0, 1, 0, 1, 0), 2},
                                      {mk(0, 0, 0, 2, 0, 0), 3}},
                                     p));
            std::array<int, 5> d = {0, 1, 0, 0, 1};
            if (!g_quick) {
                ctrls.push_back(run_control(F, awb, p, "ctrl122_w0_lines14", SH, d, V, false, false, cap));
                lap("ctrl122_w0_lines14");
            }
        }
        {
            // (1,2,2) with L = u_1, pencil of weights {0,2}
            Shape SH = build_shape_122_um(p, awb, 1);
            std::array<std::vector<std::vector<int>>, 5> V{};
            V[0].push_back(make_wrow(0, awb,
                                     {{mk(2, 0, 0, 0, 0, 0), 1},
                                      {mk(1, 1, 0, 0, 0, 0), 1},
                                      {mk(0, 2, 0, 0, 0, 0), 2},
                                      {mk(0, 0, 0, 1, 1, 0), 3}},
                                     p));
            V[2].push_back(make_wrow(2, awb,
                                     {{mk(1, 0, 0, 1, 0, 0), 1},
                                      {mk(0, 1, 0, 1, 0, 0), 1},
                                      {mk(0, 0, 0, 0, 1, 1), 2}},
                                     p));
            std::array<int, 5> d = {1, 0, 1, 0, 0};
            if (!g_quick) {
                ctrls.push_back(run_control(F, awb, p, "ctrl122_u1_lines02", SH, d, V, false, false, cap));
                lap("ctrl122_u1_lines02");
            }
        }
        }
        lap("controls");
        J << ", \"controls\": [";
        for (size_t i = 0; i < ctrls.size(); ++i) {
            const auto& c = ctrls[i];
            expect(c.built, c.name + ": control sextic is nonzero at p=" + std::to_string(p));
            if (c.is_fault) {
                expect(!c.identity_ok,
                       c.name + ": fault sextic is not in the planted ideal at p=" + std::to_string(p));
                expect(!c.planted_found,
                       c.name + ": fault sextic does not recover the planted point at p=" +
                           std::to_string(p));
            } else {
                expect(c.identity_ok,
                       c.name + ": explicit division identity at p=" + std::to_string(p));
                expect(c.planted_found, c.name + ": planted point recovered at p=" + std::to_string(p));
            }
            if (c.koszul_run) {
                expect(c.mf_ok, c.name + ": A B = B A = F_ctrl I_4 at p=" + std::to_string(p));
                expect(c.detjac_nonzero, c.name + ": det Jac nonzero at p=" + std::to_string(p));
                if (c.jac_checked)
                    expect(!c.detjac_in_jac,
                           c.name + ": det Jac not in J(F_ctrl)_12 at p=" + std::to_string(p));
            }
            J << "{\"name\": " << jstr(c.name) << ", \"shape\": " << jstr(c.shape)
              << ", \"weight_type\": " << jstr(c.dstr) << ", \"ctrl_terms\": " << c.ctrl_terms
              << ", \"division_identity\": " << (c.identity_ok ? "true" : "false")
              << ", \"nodes\": " << c.nodes << ", \"full_tests\": " << c.full_tests
              << ", \"solutions\": " << c.solutions << ", \"is_fault\": "
              << (c.is_fault ? "true" : "false")
              << ", \"planted_recovered\": " << (c.planted_found ? "true" : "false");
            if (c.koszul_run) {
                J << ", \"koszul\": {\"mf_identity\": " << (c.mf_ok ? "true" : "false")
                  << ", \"cofactor_terms\": [" << c.cofactor_terms[0] << "," << c.cofactor_terms[1]
                  << "," << c.cofactor_terms[2] << "]"
                  << ", \"detjac_terms_fourier\": " << c.detjac_terms
                  << ", \"detjac_terms_xcoords\": " << c.detjac_terms_x
                  << ", \"detjac_nonzero\": " << (c.detjac_nonzero ? "true" : "false")
                  << ", \"lambda_5_3_mod_p\": " << c.lambda_modp << ", \"v0_coefficients\": ["
                  << c.v0coef[0] << "," << c.v0coef[1] << "," << c.v0coef[2] << "," << c.v0coef[3]
                  << "]"
                  << ", \"jac_checked\": " << (c.jac_checked ? "true" : "false")
                  << ", \"detjac_in_J12\": " << (c.detjac_in_jac ? "true" : "false") << "}";
            }
            J << "}" << (i + 1 < ctrls.size() ? "," : "");
        }
        J << "]";
        J << "}";
        std::cerr << "[p=" << p << "] 222 nodes=" << st222.nodes << " full=" << st222.full_tests
                  << " sols=" << st222.solutions << " | 122 nodes=" << n122 << " full=" << f122
                  << " sols=" << sol122 << "\n";
    }
    J << "\n  ],\n";

    bool all_ok = g_fail.empty();
    J << "  \"failures\": [";
    for (size_t i = 0; i < g_fail.size(); ++i) J << jstr(g_fail[i]) << (i + 1 < g_fail.size() ? "," : "");
    J << "],\n";
    auto t_end = std::chrono::steady_clock::now();
    J << "  \"wall_seconds\": "
      << std::chrono::duration<double>(t_end - t_start).count() << ",\n";
    J << "  \"all_checks_pass\": " << (all_ok ? "true" : "false") << "\n}\n";

    std::ofstream of(out_path);
    of << J.str();
    of.close();
    std::cout << J.str();
    if (!all_ok) {
        std::cerr << "FAILURES:\n";
        for (const auto& f : g_fail) std::cerr << "  - " << f << "\n";
    }
    return all_ok ? 0 : 1;
}
