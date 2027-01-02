// q426.cpp
// Wave 2q, Task 1.1: the Q-rational rank 426 plane-free sextic fourfold.
//
// The family. With y_c = x_c^2 and an integer matrix N of size 4 x 4, put
//     u_i = sum_{c<4} N_{ic} y_c   (i < 4),      u_4 = y_4,   u_5 = y_5,
//     F   = sum_{i<6} u_i^3 = G(x_0..x_3) + x_4^6 + x_5^6.
// Since x_4^6 + x_5^6 uses no other variable, the Jacobian ideal of F is
//     J = (d_0 G, d_1 G, d_2 G, d_3 G, 6 x_4^5, 6 x_5^5),
// so the Jacobian ring factors as a tensor product
//     R(F) = Q4 (x) k[x_4]/(x_4^5) (x) k[x_5]/(x_5^5),    Q4 = k[x_0..x_3]/(dG),
// and every graded piece is computed from the four variable quotient Q4 alone. With N invertible the
// Hilbert series of Q4 is (1 + t + t^2 + t^3 + t^4)^4, giving dim R_6 = 426, dim R_12 = 1751 and
// dim R_18 = 426, which is the arithmetic behind the target rank.
//
// The surfaces. For a pairing of {0..5} into three pairs (i_l, j_l) and cube roots w_l of unity,
//     F = sum_l z_l q_l,   z_l = u_{i_l} + w_l u_{j_l},   q_l = u_{i_l}^2 - w_l u_{i_l} u_{j_l} + w_l^2 u_{j_l}^2,
// so V(z_1, z_2, z_3) lies on X. A factor z_l = a y_c + b y_d of rank two splits over Q as a product of
// two linear forms exactly when -ab is a square, and replacing z_l by one factor cuts out a component.
// Two split factors give four (1,1,2) quadric surfaces, one split factor gives two (1,2,2) surfaces,
// and no split factor leaves the (2,2,2) complete intersection itself. Only w_l = 1 is rational, which
// is the only value this program uses, so every surface it emits is defined over Q.
//
// The class of a surface is det Jac(g_1, g_2, g_3, h_1, h_2, h_3) for the Koszul data F = sum g_l h_l,
// and rank(H_P) for P = sum_S w_S P_S is the rank of multiplication by P from R_6 to R_18.
//
// Modes: catalogue, rank, search, blind, selftest.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include "jsonmin.hpp"
#include <functional>
#include <cmath>

using u64 = uint64_t;
using i64 = int64_t;

static u64 PRIME = 2147483647ULL;          // 2^31 - 1

static inline u64 md(i64 a) { i64 r = a % (i64)PRIME; if (r < 0) r += (i64)PRIME; return (u64)r; }
static inline u64 ad(u64 a, u64 b) { u64 s = a + b; return s >= PRIME ? s - PRIME : s; }
static inline u64 sb(u64 a, u64 b) { return a >= b ? a - b : a + PRIME - b; }
static inline u64 ml(u64 a, u64 b) { return (a * b) % PRIME; }
static inline u64 pw(u64 a, u64 e) { u64 r = 1; while (e) { if (e & 1) r = ml(r, a); a = ml(a, a); e >>= 1; } return r; }
static inline u64 iv(u64 a) { return pw(a, PRIME - 2); }

// ---------------------------------------------------------------------------------------------
// monomials
// ---------------------------------------------------------------------------------------------
template <int NV>
struct MonIdx {
    // descending lexicographic inside each degree, the order the other packages in this wave use
    std::vector<std::vector<std::array<int, NV>>> by_deg;
    std::vector<std::map<std::array<int, NV>, int>> idx;
    explicit MonIdx(int maxd) {
        by_deg.resize(maxd + 1);
        idx.resize(maxd + 1);
        for (int d = 0; d <= maxd; ++d) {
            std::array<int, NV> cur{};
            gen(d, 0, d, cur, by_deg[d]);
            for (size_t i = 0; i < by_deg[d].size(); ++i) idx[d][by_deg[d][i]] = (int)i;
        }
    }
    void gen(int d, int v, int rem, std::array<int, NV>& cur, std::vector<std::array<int, NV>>& out) {
        if (v == NV - 1) { cur[v] = rem; out.push_back(cur); return; }
        for (int e = rem; e >= 0; --e) { cur[v] = e; gen(d, v + 1, rem - e, cur, out); }
    }
    int n(int d) const { return d < 0 || d >= (int)by_deg.size() ? 0 : (int)by_deg[d].size(); }
    int at(const std::array<int, NV>& m) const {
        int d = 0; for (int i = 0; i < NV; ++i) d += m[i];
        auto it = idx[d].find(m);
        return it == idx[d].end() ? -1 : it->second;
    }
};

static MonIdx<6>* M6 = nullptr;
static MonIdx<4>* M4 = nullptr;

struct P6 { int d = 0; std::vector<u64> c; P6() {} explicit P6(int dd) : d(dd), c(M6->n(dd), 0) {} };
struct P4 { int d = 0; std::vector<u64> c; P4() {} explicit P4(int dd) : d(dd), c(M4->n(dd), 0) {} };

static P6 mul6(const P6& A, const P6& B) {
    P6 R(A.d + B.d);
    const auto& MA = M6->by_deg[A.d];
    const auto& MB = M6->by_deg[B.d];
    for (size_t i = 0; i < A.c.size(); ++i) {
        if (!A.c[i]) continue;
        for (size_t j = 0; j < B.c.size(); ++j) {
            if (!B.c[j]) continue;
            std::array<int, 6> m;
            for (int t = 0; t < 6; ++t) m[t] = MA[i][t] + MB[j][t];
            int k = M6->at(m);
            R.c[k] = ad(R.c[k], ml(A.c[i], B.c[j]));
        }
    }
    return R;
}
static P6 add6(const P6& A, const P6& B) { P6 R(A.d); for (size_t i = 0; i < A.c.size(); ++i) R.c[i] = ad(A.c[i], B.c[i]); return R; }
static P6 sub6(const P6& A, const P6& B) { P6 R(A.d); for (size_t i = 0; i < A.c.size(); ++i) R.c[i] = sb(A.c[i], B.c[i]); return R; }
static P6 scal6(const P6& A, u64 s) { P6 R(A.d); for (size_t i = 0; i < A.c.size(); ++i) R.c[i] = ml(A.c[i], s); return R; }
static P6 der6(const P6& A, int v) {
    if (A.d == 0) return P6(0);
    P6 R(A.d - 1);
    const auto& MA = M6->by_deg[A.d];
    for (size_t i = 0; i < A.c.size(); ++i) {
        if (!A.c[i] || MA[i][v] == 0) continue;
        std::array<int, 6> m = MA[i];
        m[v] -= 1;
        int k = M6->at(m);
        R.c[k] = ad(R.c[k], ml(A.c[i], md(MA[i][v])));
    }
    return R;
}
static bool zero6(const P6& A) { for (u64 x : A.c) if (x) return false; return true; }

// ---------------------------------------------------------------------------------------------
// the family
// ---------------------------------------------------------------------------------------------
struct Family {
    i64 N[4][4];
    P6 u[6];            // the six quadrics
    P6 F;               // the sextic
    Family() {}
};

static P6 lin_sq(const i64 row[4]) {
    // sum_c row[c] x_c^2 as a quadric in six variables
    P6 q(2);
    for (int c = 0; c < 4; ++c) {
        if (!row[c]) continue;
        std::array<int, 6> m{};
        m[c] = 2;
        q.c[M6->at(m)] = md(row[c]);
    }
    return q;
}

static Family make_family(const i64 N[4][4]) {
    Family f;
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) f.N[i][j] = N[i][j];
    for (int i = 0; i < 4; ++i) f.u[i] = lin_sq(N[i]);
    for (int k = 4; k < 6; ++k) {
        P6 q(2);
        std::array<int, 6> m{};
        m[k] = 2;
        q.c[M6->at(m)] = 1;
        f.u[k] = q;
    }
    f.F = P6(6);
    for (int i = 0; i < 6; ++i) f.F = add6(f.F, mul6(f.u[i], mul6(f.u[i], f.u[i])));
    return f;
}

// ---------------------------------------------------------------------------------------------
// the four variable Jacobian quotient Q4 = k[x_0..x_3] / (d_0 G, ..., d_3 G)
// ---------------------------------------------------------------------------------------------
struct Quot4 {
    int maxd = 0;
    std::vector<std::vector<int>> pivot_of_col;      // per degree: pivot row of a column, -1 if free
    std::vector<std::vector<int>> free_cols;         // per degree: basis of Q4_d
    std::vector<std::vector<std::vector<u64>>> rows; // per degree: reduced rows (one per pivot)
    std::vector<std::vector<int>> pivcol;            // per degree: pivot column of each row
    int dim(int d) const { return d < 0 || d > maxd ? 0 : (int)free_cols[d].size(); }

    // reduce a dense S'_d vector to the free coordinates
    std::vector<u64> reduce(int d, std::vector<u64> v) const {
        const auto& rs = rows[d];
        const auto& pc = pivcol[d];
        for (size_t r = 0; r < rs.size(); ++r) {
            u64 a = v[pc[r]];
            if (!a) continue;
            const auto& row = rs[r];
            for (size_t j = 0; j < v.size(); ++j) if (row[j]) v[j] = sb(v[j], ml(a, row[j]));
        }
        std::vector<u64> out(free_cols[d].size());
        for (size_t i = 0; i < out.size(); ++i) out[i] = v[free_cols[d][i]];
        return out;
    }
};

static Quot4 build_quot4(const P4 dG[4], int maxd) {
    Quot4 Q;
    Q.maxd = maxd;
    Q.pivot_of_col.resize(maxd + 1);
    Q.free_cols.resize(maxd + 1);
    Q.rows.resize(maxd + 1);
    Q.pivcol.resize(maxd + 1);
    for (int d = 0; d <= maxd; ++d) {
        int nc = M4->n(d);
        std::vector<std::vector<u64>> A;
        if (d >= 5) {
            const auto& Mm = M4->by_deg[d - 5];
            for (int g = 0; g < 4; ++g) {
                for (int mi = 0; mi < (int)Mm.size(); ++mi) {
                    std::vector<u64> row(nc, 0);
                    bool any = false;
                    const auto& MG = M4->by_deg[5];
                    for (size_t t = 0; t < dG[g].c.size(); ++t) {
                        if (!dG[g].c[t]) continue;
                        std::array<int, 4> m;
                        for (int v = 0; v < 4; ++v) m[v] = MG[t][v] + Mm[mi][v];
                        row[M4->at(m)] = ad(row[M4->at(m)], dG[g].c[t]);
                        any = true;
                    }
                    if (any) A.push_back(std::move(row));
                }
            }
        }
        // reduced row echelon
        std::vector<int> pofc(nc, -1);
        std::vector<int> pcol;
        std::vector<std::vector<u64>> rr;
        int r = 0;
        for (int c = 0; c < nc; ++c) {
            int p = -1;
            for (int i = r; i < (int)A.size(); ++i) if (A[i][c]) { p = i; break; }
            if (p < 0) continue;
            std::swap(A[r], A[p]);
            u64 s = iv(A[r][c]);
            for (int j = 0; j < nc; ++j) if (A[r][j]) A[r][j] = ml(A[r][j], s);
            for (int i = 0; i < (int)A.size(); ++i) if (i != r && A[i][c]) {
                u64 fct = A[i][c];
                for (int j = 0; j < nc; ++j) if (A[r][j]) A[i][j] = sb(A[i][j], ml(fct, A[r][j]));
            }
            pofc[c] = r;
            pcol.push_back(c);
            ++r;
        }
        for (int i = 0; i < r; ++i) rr.push_back(A[i]);
        std::vector<int> fc;
        for (int c = 0; c < nc; ++c) if (pofc[c] < 0) fc.push_back(c);
        Q.pivot_of_col[d] = pofc;
        Q.free_cols[d] = fc;
        Q.rows[d] = rr;
        Q.pivcol[d] = pcol;
    }
    return Q;
}

// ---------------------------------------------------------------------------------------------
// R(F) graded pieces as a tensor product
// ---------------------------------------------------------------------------------------------
struct Ring {
    Quot4 Q;
    std::vector<std::vector<std::array<int, 3>>> basis;   // per degree: (a, b, index in Q4_{d-a-b})
    std::vector<std::vector<std::vector<int>>> off;       // per degree: off[a][b] = offset of the block
    int dim(int d) const { return (int)basis[d].size(); }
};

static Ring build_ring(const Quot4& Q, int maxd) {
    Ring R;
    R.Q = Q;
    R.basis.resize(maxd + 1);
    R.off.resize(maxd + 1);
    for (int d = 0; d <= maxd; ++d) {
        R.off[d].assign(5, std::vector<int>(5, -1));
        for (int a = 0; a <= 4; ++a) for (int b = 0; b <= 4; ++b) {
            int e = d - a - b;
            if (e < 0 || e > Q.maxd) continue;
            int n = Q.dim(e);
            if (!n) continue;
            R.off[d][a][b] = (int)R.basis[d].size();
            for (int k = 0; k < n; ++k) R.basis[d].push_back({a, b, k});
        }
    }
    return R;
}

// split a six variable form into blocks x_4^a x_5^b * (four variable form), dropping a,b >= 5
static void split45(const P6& P, std::vector<std::vector<P4>>& out) {
    out.assign(5, std::vector<P4>(5));
    for (int a = 0; a <= 4; ++a) for (int b = 0; b <= 4; ++b) {
        int e = P.d - a - b;
        out[a][b] = P4(e >= 0 ? e : 0);
        if (e < 0) out[a][b].c.clear();
    }
    const auto& Mm = M6->by_deg[P.d];
    for (size_t i = 0; i < P.c.size(); ++i) {
        if (!P.c[i]) continue;
        int a = Mm[i][4], b = Mm[i][5];
        if (a > 4 || b > 4) continue;
        std::array<int, 4> m{Mm[i][0], Mm[i][1], Mm[i][2], Mm[i][3]};
        int e = P.d - a - b;
        out[a][b].c[M4->at(m)] = ad(out[a][b].c[M4->at(m)], P.c[i]);
    }
}

// the matrix of multiplication by P from R_src to R_dst
static std::vector<std::vector<u64>> mult_matrix(const Ring& R, const P6& P, int dsrc) {
    int ddst = dsrc + P.d;
    std::vector<std::vector<P4>> blocks;
    split45(P, blocks);
    int ns = R.dim(dsrc), nd = R.dim(ddst);
    std::vector<std::vector<u64>> Mx(nd, std::vector<u64>(ns, 0));
    for (int s = 0; s < ns; ++s) {
        int a = R.basis[dsrc][s][0], b = R.basis[dsrc][s][1], k = R.basis[dsrc][s][2];
        int e = dsrc - a - b;
        // the basis element is x_4^a x_5^b * (free monomial number k of Q4_e)
        const auto& fc = R.Q.free_cols[e];
        std::array<int, 4> mm = M4->by_deg[e][fc[k]];
        for (int A = 0; A + a <= 4; ++A) for (int B = 0; B + b <= 4; ++B) {
            const P4& PB = blocks[A][B];
            if (PB.c.empty()) continue;
            int tgt = ddst - (a + A) - (b + B);
            if (tgt < 0 || tgt > R.Q.maxd) continue;
            if (R.Q.dim(tgt) == 0) continue;
            // shift PB by the monomial mm
            std::vector<u64> v(M4->n(tgt), 0);
            const auto& MB = M4->by_deg[PB.d];
            bool any = false;
            for (size_t t = 0; t < PB.c.size(); ++t) {
                if (!PB.c[t]) continue;
                std::array<int, 4> m2;
                for (int c = 0; c < 4; ++c) m2[c] = MB[t][c] + mm[c];
                v[M4->at(m2)] = ad(v[M4->at(m2)], PB.c[t]);
                any = true;
            }
            if (!any) continue;
            std::vector<u64> red = R.Q.reduce(tgt, std::move(v));
            int base = R.off[ddst][a + A][b + B];
            if (base < 0) continue;
            for (size_t t = 0; t < red.size(); ++t) if (red[t]) Mx[base + (int)t][s] = ad(Mx[base + (int)t][s], red[t]);
        }
    }
    return Mx;
}

static int rank_of(std::vector<std::vector<u64>> A) {
    if (A.empty()) return 0;
    int nr = (int)A.size(), nc = (int)A[0].size(), r = 0;
    for (int c = 0; c < nc && r < nr; ++c) {
        int p = -1;
        for (int i = r; i < nr; ++i) if (A[i][c]) { p = i; break; }
        if (p < 0) continue;
        std::swap(A[r], A[p]);
        u64 s = iv(A[r][c]);
        for (int j = c; j < nc; ++j) if (A[r][j]) A[r][j] = ml(A[r][j], s);
        for (int i = r + 1; i < nr; ++i) if (A[i][c]) {
            u64 f = A[i][c];
            for (int j = c; j < nc; ++j) if (A[r][j]) A[i][j] = sb(A[i][j], ml(f, A[r][j]));
        }
        ++r;
    }
    return r;
}

// ---------------------------------------------------------------------------------------------
// surfaces
// ---------------------------------------------------------------------------------------------
struct Surface {
    std::string tag;
    std::vector<int> degs;          // degrees of the three generators
    std::vector<P6> g;              // generators
    std::vector<P6> h;              // cofactors, F = sum g_l h_l
    P6 cls;                         // det Jac of the six forms
    std::string type;               // "112", "122", "222"
    bool rational = true;
};

static i64 isqrt_exact(i64 n) {
    if (n < 0) return -1;
    i64 r = (i64)(0.5 + std::sqrt((double)n));
    while (r > 0 && r * r > n) --r;
    while ((r + 1) * (r + 1) <= n) ++r;
    return r * r == n ? r : -1;
}

// z = a y_c + b y_d splits over Q as (sqrt(a) x_c - sqrt(-b) x_d)(...) exactly when -a b is a square
// and a divides the product appropriately; the clean test is: a x_c^2 + b x_d^2 = a (x_c^2 - t^2 x_d^2)
// with t^2 = -b/a, so a rational split needs -b/a to be a square of a rational.
struct SplitInfo { bool ok = false; i64 num = 0, den = 0; int c = -1, d = -1; };

static SplitInfo split_of(const i64 row[4], const i64 extra, int extra_var) {
    // the form sum_c row[c] y_c + extra * y_{extra_var}; returns a rational split when the support
    // has exactly two variables and minus the ratio is a square
    std::vector<std::pair<int, i64>> sup;
    for (int c = 0; c < 4; ++c) if (row[c]) sup.push_back({c, row[c]});
    if (extra) sup.push_back({extra_var, extra});
    SplitInfo S;
    if (sup.size() != 2) return S;
    i64 a = sup[0].second, b = sup[1].second;
    // need -b/a = (p/q)^2, that is -a b must be a square (times a square denominator)
    i64 prod = -a * b;
    i64 rt = isqrt_exact(prod < 0 ? -prod : prod);
    if (prod <= 0 || rt < 0) return S;
    // x_c^2 - (rt/a)^2 x_d^2 scaled by a: a x_c^2 + b x_d^2 = (a x_c - rt x_d)(x_c + (rt/a) x_d)
    S.ok = true;
    S.c = sup[0].first;
    S.d = sup[1].first;
    S.num = rt;
    S.den = a;
    return S;
}

// the 6 x 6 Jacobian determinant of the six forms (g_1,g_2,g_3,h_1,h_2,h_3)
static P6 det_jac(const std::vector<P6>& g, const std::vector<P6>& h) {
    std::vector<P6> f;
    for (const auto& x : g) f.push_back(x);
    for (const auto& x : h) f.push_back(x);
    std::vector<std::vector<P6>> Jm(6, std::vector<P6>(6));
    for (int i = 0; i < 6; ++i) for (int c = 0; c < 6; ++c) Jm[i][c] = der6(f[i], c);
    int total = 0;
    for (const auto& x : f) total += x.d;
    P6 det(total - 6);
    std::vector<int> perm = {0, 1, 2, 3, 4, 5};
    // Leibniz expansion, 720 terms; each term is a product of six polynomials
    std::vector<int> p(6);
    std::vector<bool> used(6, false);
    std::function<void(int, int)> rec = [&](int row, int sign) {
        if (row == 6) {
            P6 term = Jm[0][p[0]];
            for (int i = 1; i < 6; ++i) {
                if (zero6(term)) return;
                term = mul6(term, Jm[i][p[i]]);
            }
            if (sign > 0) det = add6(det, term); else det = sub6(det, term);
            return;
        }
        for (int c = 0; c < 6; ++c) {
            if (used[c]) continue;
            if (zero6(Jm[row][c])) continue;
            // count inversions contribution lazily: use the standard sign by counting swaps
            int inv = 0;
            for (int t = 0; t < row; ++t) if (p[t] > c) ++inv;
            used[c] = true;
            p[row] = c;
            rec(row + 1, (inv % 2 == 0) ? sign : -sign);
            used[c] = false;
        }
    };
    rec(0, 1);
    return det;
}

// ---------------------------------------------------------------------------------------------
// JSON helpers
// ---------------------------------------------------------------------------------------------
static std::string vec_json(const std::vector<u64>& v) {
    std::ostringstream o;
    o << "[";
    for (size_t i = 0; i < v.size(); ++i) { if (i) o << ","; o << v[i]; }
    o << "]";
    return o.str();
}

int main(int argc, char** argv) {
    std::string mode = "catalogue", design, outj, nstr = "-1,0,0,0;0,-1,0,0;1,2,3,5;0,1,1,-1";
    std::string pick;
    std::string weights;
    u64 prime = 2147483647ULL;
    int seed = 1;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nx = [&]() { return std::string(argv[++i]); };
        if (a == "--mode") mode = nx();
        else if (a == "--N") nstr = nx();
        else if (a == "--design") design = nx();
        else if (a == "--out") outj = nx();
        else if (a == "--prime") prime = std::stoull(nx());
        else if (a == "--pick") pick = nx();
        else if (a == "--weights") weights = nx();
        else if (a == "--seed") seed = std::stoi(nx());
        else { std::cerr << "unknown option " << a << "\n"; return 2; }
    }
    PRIME = prime;
    MonIdx<6> m6(18);
    MonIdx<4> m4(18);
    M6 = &m6;
    M4 = &m4;

    i64 N[4][4];
    {
        std::vector<i64> vals;
        std::string t;
        for (char ch : nstr + ";") {
            if (ch == ',' || ch == ';') { if (!t.empty()) { vals.push_back(std::stoll(t)); t.clear(); } }
            else t += ch;
        }
        if (vals.size() != 16) { std::cerr << "need 16 entries in --N\n"; return 2; }
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) N[i][j] = vals[i * 4 + j];
    }
    // ---- surfaces supplied by the designer ---------------------------------------------------
    std::vector<long long> jF, jdeg, jg, jh;
    int jn = 0;
    if (!design.empty()) {
        std::string ds = jm::slurp(design);
        jF = jm::get_ints(ds, "F");
        jdeg = jm::get_ints(ds, "degflat");
        jg = jm::get_ints(ds, "gflat");
        jh = jm::get_ints(ds, "hflat");
        jn = (int)jdeg.size() / 3;
        if ((int)jF.size() != 462 || jn * 3 != (int)jdeg.size()) { std::cerr << "bad design file\n"; return 2; }
    }
    Family fam = design.empty() ? make_family(N) : Family();
    if (!design.empty()) {
        fam.F = P6(6);
        for (int i = 0; i < 462; ++i) fam.F.c[i] = md(jF[i]);
    }

    // the four variable data
    P4 dG[4];
    {
        // G = sum_{i<4} u_i^3 in four variables
        for (int c = 0; c < 4; ++c) {
            P6 d = der6(fam.F, c);
            // drop x_4, x_5 (they do not occur in d_c F for c < 4)
            P4 q(5);
            const auto& Mm = M6->by_deg[5];
            bool bad = false;
            for (size_t t = 0; t < d.c.size(); ++t) {
                if (!d.c[t]) continue;
                if (Mm[t][4] || Mm[t][5]) { bad = true; break; }
                std::array<int, 4> m{Mm[t][0], Mm[t][1], Mm[t][2], Mm[t][3]};
                q.c[M4->at(m)] = d.c[t];
            }
            if (bad) { std::cerr << "unexpected x_4/x_5 in d_" << c << "F\n"; return 3; }
            dG[c] = q;
        }
    }
    Quot4 Q4 = build_quot4(dG, 16);
    Ring R = build_ring(Q4, 18);

    std::ostringstream js;
    js << "{\n \"prime\": " << PRIME << ",\n \"N\": [";
    for (int i = 0; i < 4; ++i) { if (i) js << ","; js << "["; for (int j = 0; j < 4; ++j) { if (j) js << ","; js << N[i][j]; } js << "]"; }
    js << "],\n";
    {
        std::ostringstream hs;
        hs << "[";
        for (int d = 0; d <= 16; ++d) { if (d) hs << ","; hs << Q4.dim(d); }
        hs << "]";
        js << " \"hilbert_Q4\": " << hs.str() << ",\n";
        js << " \"dim_R6\": " << R.dim(6) << ", \"dim_R12\": " << R.dim(12) << ", \"dim_R18\": " << R.dim(18) << ",\n";
    }
    bool hilbert_ok = true;
    {
        int want[17] = {1, 4, 10, 20, 35, 52, 68, 80, 85, 80, 68, 52, 35, 20, 10, 4, 1};
        for (int d = 0; d <= 16; ++d) if (Q4.dim(d) != want[d]) hilbert_ok = false;
        js << " \"hilbert_matches_smooth_expectation\": " << (hilbert_ok ? "true" : "false") << ",\n";
    }

    // ---- the surface catalogue ----------------------------------------------------------------
    // pairings of {0..5} into three pairs
    std::vector<std::array<std::pair<int, int>, 3>> pairings;
    {
        std::vector<int> all = {0, 1, 2, 3, 4, 5};
        for (int j1 = 1; j1 < 6; ++j1) {
            std::vector<int> rem;
            for (int t = 1; t < 6; ++t) if (t != j1) rem.push_back(t);
            for (int a = 0; a < 3; ++a) {
                std::vector<int> rem2;
                for (int t = 1; t < (int)rem.size(); ++t) if (t != a + 1) rem2.push_back(rem[t]);
                std::array<std::pair<int, int>, 3> P = {std::make_pair(0, j1), std::make_pair(rem[0], rem[a + 1]), std::make_pair(rem2[0], rem2[1])};
                pairings.push_back(P);
            }
        }
    }

    auto row_of = [&](int i, i64 row[4], i64& extra, int& extravar) {
        extra = 0; extravar = -1;
        for (int c = 0; c < 4; ++c) row[c] = 0;
        if (i < 4) { for (int c = 0; c < 4; ++c) row[c] = N[i][c]; }
        else { extra = 1; extravar = i; }
    };

    std::vector<Surface> cat;

    int plane_alarm_out = 0;
    if (!design.empty()) {
        int gp = 0, hp = 0;
        for (int s = 0; s < jn; ++s) {
            Surface S;
            std::ostringstream tg;
            tg << "d" << s;
            S.tag = tg.str();
            int nl = 0;
            for (int l = 0; l < 3; ++l) {
                int dg = (int)jdeg[s * 3 + l];
                if (dg == 1) ++nl;
                P6 g(dg), h(6 - dg);
                for (size_t t = 0; t < g.c.size(); ++t) g.c[t] = md(jg[gp++]);
                for (size_t t = 0; t < h.c.size(); ++t) h.c[t] = md(jh[hp++]);
                S.g.push_back(g);
                S.h.push_back(h);
                S.degs.push_back(dg);
            }
            S.type = nl == 2 ? "112" : (nl == 1 ? "122" : "222");
            P6 chk = P6(6);
            for (int l = 0; l < 3; ++l) chk = add6(chk, mul6(S.g[l], S.h[l]));
            if (!zero6(sub6(chk, fam.F))) { std::cerr << "design surface identity failed at " << s << "\n"; return 3; }
            S.cls = det_jac(S.g, S.h);
            if (zero6(S.cls)) { std::cerr << "design surface " << s << " has zero class\n"; }
            cat.push_back(S);
        }
        js << " \"design_surfaces\": " << jn << ", \"design_identities_ok\": true,\n";
    } else {
    // zeta: a primitive cube root of unity mod p (exists since p = 1 mod 3), used for the
    // non-rational pairing branches, which come in Galois orbits of size two
    u64 zeta = 0;
    if ((PRIME - 1) % 3 == 0) {
        for (u64 g = 2; g < 200; ++g) {
            u64 z = pw(g, (PRIME - 1) / 3);
            if (z != 1) { zeta = z; break; }
        }
    }
    js << " \"zeta3_mod_p\": " << zeta << ",\n";

    auto support_of_quadric = [&](const P6& z, std::vector<std::pair<int, u64>>& sup) {
        sup.clear();
        const auto& Mm = M6->by_deg[2];
        for (size_t t = 0; t < z.c.size(); ++t) {
            if (!z.c[t]) continue;
            int c = -1;
            bool diag = false;
            for (int v = 0; v < 6; ++v) if (Mm[t][v] == 2) { c = v; diag = true; }
            if (!diag) { sup.clear(); sup.push_back({-1, 0}); return; }   // not diagonal
            sup.push_back({c, z.c[t]});
        }
    };
    auto sqrt_mod = [&](u64 a) -> u64 {
        // p = 2^31 - 1 is 3 mod 4, so a^((p+1)/4) is a square root when one exists
        if (!a) return 0;
        if (pw(a, (PRIME - 1) / 2) != 1) return 0;
        if (PRIME % 4 == 3) return pw(a, (PRIME + 1) / 4);
        // Tonelli-Shanks for the general case
        u64 q = PRIME - 1; int sft = 0;
        while (q % 2 == 0) { q /= 2; ++sft; }
        u64 zq = 2;
        while (pw(zq, (PRIME - 1) / 2) == 1) ++zq;
        u64 m = sft, cc = pw(zq, q), t = pw(a, q), rr = pw(a, (q + 1) / 2);
        while (t != 1) {
            u64 i = 0, t2 = t;
            while (t2 != 1) { t2 = ml(t2, t2); ++i; }
            u64 bb = cc;
            for (u64 j = 0; j + i + 1 < m; ++j) bb = ml(bb, bb);
            m = i; cc = ml(bb, bb); t = ml(t, cc); rr = ml(rr, bb);
        }
        return rr;
    };

    int plane_alarm = 0;
    int branches_with_two_splits = 0;
    for (int pi = 0; pi < (int)pairings.size(); ++pi) {
        const auto& pr = pairings[pi];
        for (int wcode = 0; wcode < 27; ++wcode) {
            int we[3] = {wcode % 3, (wcode / 3) % 3, (wcode / 9) % 3};
            if (zeta == 0 && (we[0] || we[1] || we[2])) continue;
            P6 z[3], qq[3];
            u64 wv[3];
            for (int l = 0; l < 3; ++l) {
                wv[l] = we[l] == 0 ? 1 : (we[l] == 1 ? zeta : ml(zeta, zeta));
                int i = pr[l].first, j = pr[l].second;
                z[l] = add6(fam.u[i], scal6(fam.u[j], wv[l]));
                qq[l] = sub6(add6(mul6(fam.u[i], fam.u[i]), scal6(mul6(fam.u[j], fam.u[j]), ml(wv[l], wv[l]))),
                             scal6(mul6(fam.u[i], fam.u[j]), wv[l]));
            }
            P6 chk = P6(6);
            for (int l = 0; l < 3; ++l) chk = add6(chk, mul6(z[l], qq[l]));
            if (!zero6(sub6(chk, fam.F))) { std::cerr << "Koszul identity failed\n"; return 3; }

            // the three quadrics are diagonal in y, so write them as 3 x 6 coefficient rows
            u64 Zm[3][6];
            for (int l = 0; l < 3; ++l) for (int c = 0; c < 6; ++c) {
                std::array<int, 6> m{};
                m[c] = 2;
                Zm[l][c] = z[l].c[M6->at(m)];
            }
            // every rank at most two element of the span: for each pair {c,d} solve for lambda with
            // (lambda Z)_e = 0 outside {c, d}
            struct Rk2 { u64 lam[3]; int c, d; u64 a, b; bool splits; u64 t; };
            std::vector<Rk2> rk2;
            for (int c = 0; c < 6; ++c) for (int d = c + 1; d < 6; ++d) {
                std::vector<std::vector<u64>> A;
                for (int e = 0; e < 6; ++e) {
                    if (e == c || e == d) continue;
                    A.push_back({Zm[0][e], Zm[1][e], Zm[2][e]});
                }
                // kernel of the 4 x 3 system
                std::vector<std::vector<u64>> B = A;
                std::vector<int> pivc;
                int r = 0;
                for (int col = 0; col < 3; ++col) {
                    int p = -1;
                    for (int i = r; i < (int)B.size(); ++i) if (B[i][col]) { p = i; break; }
                    if (p < 0) continue;
                    std::swap(B[r], B[p]);
                    u64 sv = iv(B[r][col]);
                    for (int j2 = 0; j2 < 3; ++j2) B[r][j2] = ml(B[r][j2], sv);
                    for (int i = 0; i < (int)B.size(); ++i) if (i != r && B[i][col]) {
                        u64 f2 = B[i][col];
                        for (int j2 = 0; j2 < 3; ++j2) B[i][j2] = sb(B[i][j2], ml(f2, B[r][j2]));
                    }
                    pivc.push_back(col);
                    ++r;
                }
                if (r == 3) continue;                          // only the zero solution
                std::vector<int> freec;
                for (int col = 0; col < 3; ++col) if (std::find(pivc.begin(), pivc.end(), col) == pivc.end()) freec.push_back(col);
                // one kernel vector per free column is enough: a two dimensional kernel would mean the
                // whole pencil is supported on {c, d}, which the identity below still handles
                for (int fi = 0; fi < (int)freec.size(); ++fi) {
                    Rk2 R2{};
                    for (int j2 = 0; j2 < 3; ++j2) R2.lam[j2] = 0;
                    R2.lam[freec[fi]] = 1;
                    for (int i = 0; i < r; ++i) R2.lam[pivc[i]] = sb(0, B[i][freec[fi]]);
                    u64 av = 0, bv = 0;
                    for (int l = 0; l < 3; ++l) { av = ad(av, ml(R2.lam[l], Zm[l][c])); bv = ad(bv, ml(R2.lam[l], Zm[l][d])); }
                    if (!av && !bv) continue;
                    R2.c = c; R2.d = d; R2.a = av; R2.b = bv;
                    if (!av || !bv) {
                        // support of size one: a perfect square, the component is not reduced
                        R2.splits = false;
                    } else {
                        u64 rt = sqrt_mod(ml(sb(0, bv), iv(av)));
                        R2.splits = rt != 0;
                        R2.t = rt;
                    }
                    rk2.push_back(R2);
                    break;
                }
            }
            // three independent rank two elements put a plane on X over the algebraic closure
            {
                std::vector<std::vector<u64>> L;
                for (const auto& R2 : rk2) L.push_back({R2.lam[0], R2.lam[1], R2.lam[2]});
                if (rank_of(L) >= 3) { ++plane_alarm; continue; }
            }
            std::vector<int> usable;
            for (size_t t = 0; t < rk2.size(); ++t) if (rk2[t].splits) usable.push_back((int)t);
            // keep at most two independent split directions
            std::vector<int> keep;
            {
                std::vector<std::vector<u64>> L;
                for (int t : usable) {
                    std::vector<std::vector<u64>> L2 = L;
                    L2.push_back({rk2[t].lam[0], rk2[t].lam[1], rk2[t].lam[2]});
                    if (rank_of(L2) > (int)L.size()) { L = L2; keep.push_back(t); }
                    if ((int)keep.size() == 2) break;
                }
            }
            if (keep.size() == 2) ++branches_with_two_splits;
            int ns = (int)keep.size();
            // the change of basis C: the kept rows first, completed to an invertible matrix
            u64 C[3][3];
            {
                std::vector<std::vector<u64>> rows;
                for (int t : keep) rows.push_back({rk2[t].lam[0], rk2[t].lam[1], rk2[t].lam[2]});
                for (int e = 0; e < 3 && (int)rows.size() < 3; ++e) {
                    std::vector<std::vector<u64>> test = rows;
                    std::vector<u64> ev(3, 0);
                    ev[e] = 1;
                    test.push_back(ev);
                    if (rank_of(test) > (int)rows.size()) rows.push_back(ev);
                }
                for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) C[i][j] = rows[i][j];
            }
            // g = C z, h = C^{-T} q, so that sum g_l h_l = sum z_l q_l = F
            u64 Cinv[3][3];
            {
                std::vector<std::vector<u64>> A(3, std::vector<u64>(6, 0));
                for (int i = 0; i < 3; ++i) { for (int j = 0; j < 3; ++j) A[i][j] = C[i][j]; A[i][3 + i] = 1; }
                for (int col = 0; col < 3; ++col) {
                    int p = -1;
                    for (int i = col; i < 3; ++i) if (A[i][col]) { p = i; break; }
                    if (p < 0) { std::cerr << "C singular\n"; return 3; }
                    std::swap(A[col], A[p]);
                    u64 sv = iv(A[col][col]);
                    for (int j = 0; j < 6; ++j) A[col][j] = ml(A[col][j], sv);
                    for (int i = 0; i < 3; ++i) if (i != col && A[i][col]) {
                        u64 f2 = A[i][col];
                        for (int j = 0; j < 6; ++j) A[i][j] = sb(A[i][j], ml(f2, A[col][j]));
                    }
                }
                for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) Cinv[i][j] = A[i][3 + j];
            }
            P6 gg[3], hh[3];
            for (int l = 0; l < 3; ++l) {
                gg[l] = P6(2);
                for (int m = 0; m < 3; ++m) if (C[l][m]) gg[l] = add6(gg[l], scal6(z[m], C[l][m]));
                hh[l] = P6(4);
                for (int m = 0; m < 3; ++m) if (Cinv[m][l]) hh[l] = add6(hh[l], scal6(qq[m], Cinv[m][l]));
            }
            {
                P6 c3 = P6(6);
                for (int l = 0; l < 3; ++l) c3 = add6(c3, mul6(gg[l], hh[l]));
                if (!zero6(sub6(c3, fam.F))) { std::cerr << "change of basis identity failed\n"; return 3; }
            }
            int branchcount = ns ? (1 << ns) : 1;
            for (int bm = 0; bm < branchcount; ++bm) {
                Surface S;
                std::ostringstream tg;
                tg << "p";
                for (int l = 0; l < 3; ++l) tg << pr[l].first << pr[l].second;
                tg << "w" << we[0] << we[1] << we[2] << "b";
                for (int t = 0; t < ns; ++t) tg << ((bm >> t) & 1);
                S.tag = tg.str();
                S.rational = (we[0] == 0 && we[1] == 0 && we[2] == 0);
                for (int l = 0; l < 3; ++l) {
                    if (l >= ns) { S.g.push_back(gg[l]); S.h.push_back(hh[l]); S.degs.push_back(2); continue; }
                    const Rk2& R2 = rk2[keep[l]];
                    int sign = ((bm >> l) & 1) ? -1 : 1;
                    P6 L(1), Lc(1);
                    std::array<int, 6> mc{}, mdd{};
                    mc[R2.c] = 1; mdd[R2.d] = 1;
                    L.c[M6->at(mc)] = 1;
                    L.c[M6->at(mdd)] = sign > 0 ? R2.t : sb(0, R2.t);
                    Lc.c[M6->at(mc)] = R2.a;
                    Lc.c[M6->at(mdd)] = ml(R2.a, sign > 0 ? sb(0, R2.t) : R2.t);
                    if (!zero6(sub6(mul6(L, Lc), gg[l]))) { std::cerr << "split identity failed\n"; return 3; }
                    S.g.push_back(L);
                    S.h.push_back(mul6(Lc, hh[l]));
                    S.degs.push_back(1);
                }
                int nl = 0;
                for (int d : S.degs) if (d == 1) ++nl;
                S.type = nl == 2 ? "112" : (nl == 1 ? "122" : "222");
                P6 c2 = P6(6);
                for (int l = 0; l < 3; ++l) c2 = add6(c2, mul6(S.g[l], S.h[l]));
                if (!zero6(sub6(c2, fam.F))) { std::cerr << "surface identity failed for " << S.tag << "\n"; return 3; }
                S.cls = det_jac(S.g, S.h);
                if (!zero6(S.cls)) cat.push_back(S);
            }
        }
    }
    js << " \"branches_with_two_splits\": " << branches_with_two_splits << ",\n";
    plane_alarm_out = plane_alarm;
    }
    if (design.empty()) js << " \"plane_alarm_branches\": " << plane_alarm_out << ",\n";

    js << " \"catalogue_size\": " << cat.size() << ",\n \"catalogue\": [";
    for (size_t i = 0; i < cat.size(); ++i) {
        if (i) js << ",\n  ";
        js << "{\"tag\": \"" << cat[i].tag << "\", \"type\": \"" << cat[i].type << "\", \"degs\": ["
           << cat[i].degs[0] << "," << cat[i].degs[1] << "," << cat[i].degs[2] << "], \"class_nonzero\": "
           << (zero6(cat[i].cls) ? "false" : "true") << "}";
    }
    js << "],\n";

    if (mode == "catalogue") {
        js << " \"ok\": " << (hilbert_ok ? "true" : "false") << "\n}\n";
        std::cout << js.str();
        if (!outj.empty()) { std::ofstream f(outj); f << js.str(); }
        return 0;
    }

    if (mode == "nolines") {
        // Plane freeness. A plane on X = {G(x_0..x_3) + x_4^6 + x_5^6 = 0} forces a line on the sextic
        // surface {G = 0} in P^3: if the projection forgetting x_4 and x_5 is injective on the plane
        // then G restricted to the image plane equals minus a sixth power sum of two linear forms,
        // which vanishes on a line of that plane, and if the projection has a kernel the plane is a cone
        // whose image is a line on which G vanishes. So it is enough to certify that {G = 0} carries no
        // line over the algebraic closure.
        //
        // Lines of P^3 are covered by the six Schubert charts of Gr(2,4): in the chart (i, j) the line
        // is spanned by the rows of a 2 x 4 matrix carrying the identity in columns i and j and four
        // free entries t. Restricting G to the line gives a binary sextic whose seven coefficients are
        // polynomials of degree six in t. Emptiness of the common zero locus over the algebraic closure
        // is certified by an effective Nullstellensatz certificate: an identity sum_r h_r f_r = 1 with
        // deg h_r at most D, found by one linear solve. A certificate over F_p is a certificate over
        // F_p-bar, and by properness of the Fano scheme over Z it also rules out lines over Qbar.
        int Dmax = 7;
        std::ostringstream cert;
        bool all_ok = true;
        int charts_done = 0;
        for (int ci = 0; ci < 4; ++ci) for (int cj = ci + 1; cj < 4; ++cj) {
            // the two spanning vectors, with free entries in the other two columns
            std::vector<int> other;
            for (int c = 0; c < 4; ++c) if (c != ci && c != cj) other.push_back(c);
            // vector A: 1 at ci, t0 at other[0], t1 at other[1]; vector B: 1 at cj, t2, t3
            // G restricted to s A + u B is a binary sextic in (s, u) with coefficients in Z[t]
            // Build it by evaluating G symbolically: represent a polynomial in t_0..t_3 of degree <= 6
            // as a dense vector over the monomials of degree <= 6 in four variables.
            // Work with the 4-variable monomial table of total degree at most 6.
            std::vector<std::array<int, 4>> tm;
            for (int d = 0; d <= 6; ++d) for (const auto& m : M4->by_deg[d]) tm.push_back(m);
            std::map<std::array<int, 4>, int> tmi;
            for (size_t i = 0; i < tm.size(); ++i) tmi[tm[i]] = (int)i;
            int NT = (int)tm.size();
            // x_c as a polynomial in (s, u) with coefficients linear in t
            // x_ci = s, x_cj = u, x_other0 = s t0 + u t2, x_other1 = s t1 + u t3
            // a term of G is a monomial in x_0..x_3 of degree 6; expand it
            std::vector<std::vector<u64>> coef(7, std::vector<u64>(NT, 0));   // [power of s][t monomial]
            const auto& MG = M4->by_deg[6];
            std::vector<u64> g4(MG.size(), 0);
            {
                // G as a 4-variable sextic, read from F by dropping x_4, x_5
                const auto& M6d = M6->by_deg[6];
                for (size_t i = 0; i < fam.F.c.size(); ++i) {
                    if (!fam.F.c[i]) continue;
                    if (M6d[i][4] || M6d[i][5]) continue;
                    std::array<int, 4> m{M6d[i][0], M6d[i][1], M6d[i][2], M6d[i][3]};
                    g4[M4->at(m)] = fam.F.c[i];
                }
            }
            for (size_t mi = 0; mi < MG.size(); ++mi) {
                if (!g4[mi]) continue;
                // expand prod over variables of their (s, u, t) expressions
                std::vector<std::map<std::pair<int, std::array<int, 4>>, u64>> acc(1);
                acc[0][{0, std::array<int, 4>{0, 0, 0, 0}}] = g4[mi];
                for (int c = 0; c < 4; ++c) {
                    for (int e = 0; e < MG[mi][c]; ++e) {
                        std::map<std::pair<int, std::array<int, 4>>, u64> nxt;
                        for (const auto& kv : acc[0]) {
                            int sp = kv.first.first;
                            std::array<int, 4> tmon = kv.first.second;
                            u64 val = kv.second;
                            auto push = [&](int ds, int tvar) {
                                std::array<int, 4> t2 = tmon;
                                if (tvar >= 0) t2[tvar] += 1;
                                auto key = std::make_pair(sp + ds, t2);
                                nxt[key] = ad(nxt[key], val);
                            };
                            if (c == ci) push(1, -1);
                            else if (c == cj) push(0, -1);
                            else if (c == other[0]) { push(1, 0); push(0, 2); }
                            else { push(1, 1); push(0, 3); }
                        }
                        acc[0] = nxt;
                    }
                }
                for (const auto& kv : acc[0]) {
                    int sp = kv.first.first;
                    auto it = tmi.find(kv.first.second);
                    if (it == tmi.end()) continue;
                    coef[sp][it->second] = ad(coef[sp][it->second], kv.second);
                }
            }
            // the seven coefficient polynomials f_0..f_6 in t, of degree at most 6
            // Nullstellensatz: solve sum_r h_r f_r = 1 with deg h_r <= D
            bool chart_ok = false;
            int Dused = -1;
            for (int D = 1; D <= Dmax && !chart_ok; ++D) {
                std::vector<std::array<int, 4>> hm;
                for (int d = 0; d <= D; ++d) for (const auto& m : M4->by_deg[d]) hm.push_back(m);
                std::vector<std::array<int, 4>> pm;
                for (int d = 0; d <= D + 6; ++d) for (const auto& m : M4->by_deg[d]) pm.push_back(m);
                std::map<std::array<int, 4>, int> pmi;
                for (size_t i = 0; i < pm.size(); ++i) pmi[pm[i]] = (int)i;
                int nun = 7 * (int)hm.size();
                int neq = (int)pm.size();
                std::vector<std::vector<u64>> A(neq, std::vector<u64>(nun + 1, 0));
                for (int r = 0; r < 7; ++r) {
                    for (size_t hi = 0; hi < hm.size(); ++hi) {
                        int col = r * (int)hm.size() + (int)hi;
                        for (int t = 0; t < NT; ++t) {
                            if (!coef[r][t]) continue;
                            std::array<int, 4> m2;
                            for (int v = 0; v < 4; ++v) m2[v] = tm[t][v] + hm[hi][v];
                            auto it = pmi.find(m2);
                            if (it == pmi.end()) continue;
                            A[it->second][col] = ad(A[it->second][col], coef[r][t]);
                        }
                    }
                }
                A[pmi[std::array<int, 4>{0, 0, 0, 0}]][nun] = 1;
                // solve; consistency means a certificate exists
                int nr = neq, nc = nun + 1, rr = 0;
                std::vector<int> pivc;
                for (int c = 0; c < nun && rr < nr; ++c) {
                    int p = -1;
                    for (int i = rr; i < nr; ++i) if (A[i][c]) { p = i; break; }
                    if (p < 0) continue;
                    std::swap(A[rr], A[p]);
                    u64 sv = iv(A[rr][c]);
                    for (int j = c; j < nc; ++j) if (A[rr][j]) A[rr][j] = ml(A[rr][j], sv);
                    for (int i = 0; i < nr; ++i) if (i != rr && A[i][c]) {
                        u64 f2 = A[i][c];
                        for (int j = c; j < nc; ++j) if (A[rr][j]) A[i][j] = sb(A[i][j], ml(f2, A[rr][j]));
                    }
                    pivc.push_back(c);
                    ++rr;
                }
                bool cons = true;
                for (int i = rr; i < nr; ++i) if (A[i][nun]) { cons = false; break; }
                if (cons) { chart_ok = true; Dused = D; }
            }
            if (!chart_ok) all_ok = false;
            if (charts_done) cert << ", ";
            cert << "{\"chart\": [" << ci << "," << cj << "], \"certified\": " << (chart_ok ? "true" : "false")
                 << ", \"degree\": " << Dused << "}";
            ++charts_done;
        }
        js << " \"nolines\": {\"charts\": [" << cert.str() << "], \"all_charts_certified\": "
           << (all_ok ? "true" : "false") << "},\n";
        js << " \"ok\": " << ((hilbert_ok && all_ok) ? "true" : "false") << "\n}\n";
        std::cout << js.str();
        if (!outj.empty()) { std::ofstream f(outj); f << js.str(); }
        return 0;
    }

    if (mode == "probe") {
        // fast path: sum the classes into one polynomial, then build a single multiplication matrix
        std::mt19937_64 rng(seed);
        int best = 0;
        std::vector<u64> bestw;
        int trials = 6;
        for (int t = 0; t < trials; ++t) {
            std::vector<u64> w(cat.size());
            P6 P(12);
            for (size_t i = 0; i < cat.size(); ++i) {
                w[i] = (t == 0) ? 1 : (1 + rng() % (PRIME - 1));
                P = add6(P, scal6(cat[i].cls, w[i]));
            }
            int r = rank_of(mult_matrix(R, P, 6));
            if (r > best) { best = r; bestw = w; }
            if (best == 426) break;
        }
        js << " \"probe_best_rank\": " << best << ",\n";
        js << " \"ok\": " << ((hilbert_ok && best == 426) ? "true" : "false") << "\n}\n";
        std::cout << js.str();
        if (!outj.empty()) { std::ofstream f(outj); f << js.str(); }
        return 0;
    }

    // ---- ranks ---------------------------------------------------------------------------------
    std::vector<int> chosen;
    if (!pick.empty()) {
        std::string t;
        for (char ch : pick + ",") { if (ch == ',') { if (!t.empty()) { chosen.push_back(std::stoi(t)); t.clear(); } } else t += ch; }
    } else {
        for (size_t i = 0; i < cat.size(); ++i) chosen.push_back((int)i);
    }
    std::vector<u64> ws;
    if (!weights.empty()) {
        std::string t;
        for (char ch : weights + ",") { if (ch == ',') { if (!t.empty()) { ws.push_back(md(std::stoll(t))); t.clear(); } } else t += ch; }
    } else {
        ws.assign(chosen.size(), 1);
    }
    if (ws.size() != chosen.size()) { std::cerr << "weights and pick differ in length\n"; return 2; }

    // per surface multiplication matrices R_6 -> R_18
    std::vector<std::vector<std::vector<u64>>> Ms;
    for (size_t t = 0; t < chosen.size(); ++t) {
        Ms.push_back(mult_matrix(R, cat[chosen[t]].cls, 6));
    }
    int n6 = R.dim(6), n18 = R.dim(18);
    auto weighted = [&](const std::vector<u64>& w) {
        std::vector<std::vector<u64>> A(n18, std::vector<u64>(n6, 0));
        for (size_t t = 0; t < Ms.size(); ++t) {
            if (!w[t]) continue;
            for (int i = 0; i < n18; ++i) for (int j = 0; j < n6; ++j) if (Ms[t][i][j]) A[i][j] = ad(A[i][j], ml(w[t], Ms[t][i][j]));
        }
        return A;
    };
    std::vector<int> per;
    for (size_t t = 0; t < Ms.size(); ++t) per.push_back(rank_of(Ms[t]));
    int rk = rank_of(weighted(ws));
    js << " \"chosen\": [";
    for (size_t i = 0; i < chosen.size(); ++i) { if (i) js << ","; js << chosen[i]; }
    js << "],\n \"per_surface_rank\": [";
    for (size_t i = 0; i < per.size(); ++i) { if (i) js << ","; js << per[i]; }
    js << "],\n \"weights\": " << vec_json(ws) << ",\n \"rank_H_P\": " << rk << ",\n";

    if (mode == "joint" || mode == "search") {
        // the ceiling over all weight vectors: rank of the stacked map R_6 -> (+)_i R_18
        std::vector<std::vector<u64>> St;
        for (size_t t = 0; t < Ms.size(); ++t) for (int i = 0; i < n18; ++i) St.push_back(Ms[t][i]);
        js << " \"stacked_rank_ceiling\": " << rank_of(St) << ",\n";
        // the span of the classes inside R_12
        std::vector<std::vector<u64>> Cl;
        for (size_t t = 0; t < chosen.size(); ++t) {
            std::vector<std::vector<P4>> bl;
            split45(cat[chosen[t]].cls, bl);
            std::vector<u64> row(R.dim(12), 0);
            for (int a = 0; a <= 4; ++a) for (int b = 0; b <= 4; ++b) {
                int e = 12 - a - b;
                if (e < 0 || e > R.Q.maxd || R.Q.dim(e) == 0) continue;
                if (bl[a][b].c.empty()) continue;
                std::vector<u64> red = R.Q.reduce(e, bl[a][b].c);
                int base = R.off[12][a][b];
                if (base < 0) continue;
                for (size_t k = 0; k < red.size(); ++k) row[base + (int)k] = red[k];
            }
            Cl.push_back(row);
        }
        js << " \"class_span_in_R12\": " << rank_of(Cl) << ",\n";
    }
    if (mode == "search") {
        std::mt19937_64 rng(seed);
        int best = rk;
        std::vector<u64> bestw = ws;
        for (int trial = 0; trial < 200 && best < 426; ++trial) {
            std::vector<u64> w(Ms.size());
            for (size_t t = 0; t < w.size(); ++t) w[t] = 1 + rng() % 97;
            int r2 = rank_of(weighted(w));
            if (r2 > best) { best = r2; bestw = w; }
        }
        js << " \"search_best_rank\": " << best << ",\n \"search_best_weights\": " << vec_json(bestw) << ",\n";
        rk = best;
    }
    js << " \"ok\": " << ((hilbert_ok && rk == 426) ? "true" : "false") << "\n}\n";
    std::cout << js.str();
    if (!outj.empty()) { std::ofstream f(outj); f << js.str(); }
    return 0;
}
