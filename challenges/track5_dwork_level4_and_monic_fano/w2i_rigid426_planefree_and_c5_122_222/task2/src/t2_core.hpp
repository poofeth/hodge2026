// t2_core.hpp
// Wave 2i Thread 5i, Task 2.  Shared machinery for the C_5 / D_5 equivariant
// (1,2,2) and (2,2,2) search on the Dwork sextic fourfold at psi = 5/3.
//
// Coordinates are the Fourier coordinates  y = (x_5, u_0, u_1, u_2, u_3, u_4)
// with C_5-weights  (0, 0, 1, 2, 3, 4)  and
//   u_k = sum_{j=0}^{4} zeta^{-jk} x_j,      x_j = (1/5) sum_k zeta^{jk} u_k.
//
// Everything is over F_p with p = 1 mod 5 so that zeta lies in F_p and every
// C_5-stable subspace is the direct sum of its weight pieces.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

namespace t2 {

// ---------------------------------------------------------------------------
// modular arithmetic
// ---------------------------------------------------------------------------
inline int addm(int a, int b, int p) { int r = a + b; return r >= p ? r - p : r; }
inline int subm(int a, int b, int p) { int r = a - b; return r < 0 ? r + p : r; }
inline int mulm(int a, int b, int p) { return int((long long)a * b % p); }

inline int powm(long long a, long long e, int p) {
    long long r = 1 % p;
    a %= p;
    if (a < 0) a += p;
    while (e > 0) {
        if (e & 1) r = r * a % p;
        a = a * a % p;
        e >>= 1;
    }
    return int(r);
}
inline int invm(int a, int p) { return powm(a, p - 2, p); }

// ---------------------------------------------------------------------------
// monomial tables: monomials of degree d in nv variables, 1 <= nv <= 6,
// 0 <= d <= 12.  Index order is the one produced by gen_mon_rec.
// ---------------------------------------------------------------------------
struct MonTab {
    int nv = 0, deg = 0;
    std::vector<std::array<int, 6>> mons;
    std::unordered_map<uint64_t, int> idx;
    int size() const { return int(mons.size()); }
};

inline uint64_t mon_key(const std::array<int, 6>& m, int nv) {
    uint64_t k = 0;
    for (int i = nv - 1; i >= 0; --i) k = k * 16u + uint64_t(m[i]);
    return k;
}

inline void gen_mon_rec(int i, int nv, int rem, std::array<int, 6>& cur,
                        std::vector<std::array<int, 6>>& out) {
    if (i == nv - 1) {
        cur[i] = rem;
        out.push_back(cur);
        return;
    }
    for (int v = rem; v >= 0; --v) {
        cur[i] = v;
        gen_mon_rec(i + 1, nv, rem - v, cur, out);
    }
}

// tabs[nv][deg]
extern std::array<std::array<MonTab, 13>, 7> g_tabs;
// mul tables: g_mul[nv][da][db] -> flat vector of size n_da * n_db with indices into deg da+db
extern std::array<std::array<std::array<std::vector<int>, 13>, 13>, 7> g_mul;

void init_tables();

inline const MonTab& MT(int nv, int d) { return g_tabs[nv][d]; }

inline const std::vector<int>& MUL(int nv, int da, int db) { return g_mul[nv][da][db]; }

// ---------------------------------------------------------------------------
// dense polynomials: a homogeneous form of degree d in nv variables is a
// vector<int> of length MT(nv,d).size()
// ---------------------------------------------------------------------------
using Dense = std::vector<int>;

inline bool is_zero(const Dense& a) {
    for (int v : a)
        if (v) return false;
    return true;
}

inline int count_terms(const Dense& a) {
    int c = 0;
    for (int v : a)
        if (v) ++c;
    return c;
}

inline void add_scaled(Dense& dst, const Dense& src, int sc, int p) {
    sc %= p;
    if (sc < 0) sc += p;
    if (!sc) return;
    for (size_t i = 0; i < dst.size(); ++i)
        if (src[i]) dst[i] = addm(dst[i], mulm(sc, src[i], p), p);
}

inline Dense dmul(const Dense& A, int da, const Dense& B, int db, int nv, int p) {
    const std::vector<int>& T = MUL(nv, da, db);
    int nb = MT(nv, db).size();
    Dense C(MT(nv, da + db).size(), 0);
    for (int i = 0; i < int(A.size()); ++i) {
        int a = A[i];
        if (!a) continue;
        const int* row = &T[size_t(i) * nb];
        for (int j = 0; j < nb; ++j) {
            int b = B[j];
            if (!b) continue;
            int k = row[j];
            C[k] = addm(C[k], mulm(a, b, p), p);
        }
    }
    return C;
}

// derivative with respect to variable v
inline Dense dderiv(const Dense& A, int d, int v, int nv, int p) {
    const MonTab& S = MT(nv, d);
    const MonTab& Tt = MT(nv, d - 1);
    Dense D(Tt.size(), 0);
    for (int i = 0; i < S.size(); ++i) {
        if (!A[i]) continue;
        std::array<int, 6> m = S.mons[i];
        if (m[v] == 0) continue;
        int e = m[v];
        m[v] -= 1;
        int j = Tt.idx.at(mon_key(m, nv));
        D[j] = addm(D[j], mulm(A[i], e % p, p), p);
    }
    return D;
}

// ---------------------------------------------------------------------------
// weights
// ---------------------------------------------------------------------------
// ambient weights of (x_5, u_0, u_1, u_2, u_3, u_4)
inline const std::array<int, 6>& amb_wt() {
    static const std::array<int, 6> w = {0, 0, 1, 2, 3, 4};
    return w;
}

inline int mon_weight(const std::array<int, 6>& m, const std::vector<int>& vw, int nv) {
    int s = 0;
    for (int i = 0; i < nv; ++i) s += m[i] * vw[i];
    return ((s % 5) + 5) % 5;
}

// indices of degree-d monomials in nv variables of a given weight
std::vector<int> weight_indices(int nv, int d, const std::vector<int>& vw, int w);

// ---------------------------------------------------------------------------
// F_psi in Fourier coordinates as a dense degree-6 form in 6 variables
//   F = x_5^6 + 5^{-5} sum_{|c|=6, weight(c)=0 mod 5} multinomial(6;c) u^c
//       - (six_psi / 5^5) x_5 * prod_{j} (sum_k zeta^{jk} u_k) / ... (circulant)
// ---------------------------------------------------------------------------
Dense build_F_fourier(int p, int six_psi);
bool cross_check_fourier(const Dense& F, int p, int six_psi, std::string& msg);

// ---------------------------------------------------------------------------
// linear subspaces of P^5 spanned by C_5-weight vectors
// ---------------------------------------------------------------------------
struct Sub {
    std::string name;
    int nv = 0;                              // number of coordinates y_0..y_{nv-1}
    std::vector<std::array<int, 6>> basis;   // basis[j] in ambient coordinates
    std::vector<int> wt;                     // C_5 weight of y_j
};

// restrict an ambient homogeneous form of degree d to the subspace
Dense restrict_form(const Dense& A, int d, const Sub& S, int p);

// ---------------------------------------------------------------------------
// graded ideal membership in the coordinate ring of a subspace
//   target T: degree 6, weight 0.  gens: degree-2 forms with given weights.
//   returns true iff T lies in sum_i gens_i * S_4.
//   if coeffs != nullptr the cofactors are written there (degree-4 forms).
// ---------------------------------------------------------------------------
bool graded_member(const Dense& T, const std::vector<Dense>& gens,
                   const std::vector<int>& genwt, const std::vector<int>& gendeg,
                   int nv, const std::vector<int>& vw, int p,
                   std::vector<Dense>* coeffs);

// same with an arbitrary target degree
bool graded_member_deg(const Dense& T, int tdeg, const std::vector<Dense>& gens,
                       const std::vector<int>& genwt, const std::vector<int>& gendeg,
                       int nv, const std::vector<int>& vw, int p,
                       std::vector<Dense>* coeffs);

// normal form: returns T minus its component outside the ideal, using the
// reduced row echelon basis of the degree-6 weight-0 part of the ideal.
Dense ideal_projection(const Dense& T, const std::vector<Dense>& gens,
                       const std::vector<int>& genwt, const std::vector<int>& gendeg,
                       int nv, const std::vector<int>& vw, int p);

// ---------------------------------------------------------------------------
// Grassmannian enumeration over F_p by reduced row echelon form
// ---------------------------------------------------------------------------
// all k-dimensional subspaces of F_p^n, each as a k x n RREF matrix (row-major)
void enum_grassmannian(int k, int n, int p, std::vector<std::vector<int>>& out);
long long gaussian_binom(int k, int n, int p);

}  // namespace t2
