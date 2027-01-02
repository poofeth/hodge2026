// surf.hpp
// Split (1,1,2) quadric surfaces over Z / 13^K: canonical presentation, exact Koszul division of a
// sextic along the surface, the 8x8 Koszul matrix factorisation, the Jacobian determinant class in
// degree 12, and the Grothendieck residue of the six-form complete intersection.
//
// Canonical presentation. A surface is given by a 4 x 6 matrix V whose rows span the 3-plane Lambda,
// the surface being the image of the Segre quadric z_0 z_3 = z_1 z_2 under z -> sum_r z_r V_r with
// z = (s u, s v, t u, t v). Everything downstream is built from the point set alone:
//   * L1, L2 are the reduced row echelon basis of the two linear forms vanishing on Lambda, so the
//     two pivot variables of that echelon form are determined by Lambda and the other four variables
//     are free coordinates on Lambda;
//   * q is the unique quadric in the four free variables vanishing on the surface, scaled so that its
//     first coefficient that is a unit modulo 13 equals 1.
// Two matrices V differing by the seven-dimensional subgroup of GL_4 that preserves the Segre quadric
// give the same L1, L2 and q, so the Koszul data, the class P_S and the residue depend only on the
// surface, which is what the blind solver needs.
#pragma once

#include "poly6.hpp"

#include <array>
#include <stdexcept>

namespace sf {

using zp::Z;
using p6::Poly;
using p6::BiForm;
using p6::Mon;

struct Surface {
    Z V[4][6]{};
    Poly L[2];              // degree 1, reduced echelon
    int piv[2]{-1, -1};     // pivot variables of the echelon basis of the linear forms
    int freev[4]{};         // the other four variables, increasing
    Poly q;                 // degree 2, supported on the free variables only
    bool ok = false;
};

// Reduced row echelon of a matrix over Z / 13^K with unit pivots.
inline bool rref_rows(std::vector<std::vector<Z>>& A, int ncols, std::vector<int>& pivcols) {
    int nr = static_cast<int>(A.size());
    pivcols.clear();
    int r = 0;
    for (int c = 0; c < ncols && r < nr; ++c) {
        int p = -1;
        for (int i = r; i < nr; ++i) if (zp::is_unit(A[i][c])) { p = i; break; }
        if (p < 0) continue;
        std::swap(A[r], A[p]);
        Z iv = zp::inv(A[r][c]);
        for (int j = 0; j < ncols; ++j) A[r][j] = zp::mul(A[r][j], iv);
        for (int i = 0; i < nr; ++i) if (i != r && !zp::is_zero(A[i][c])) {
            Z f = A[i][c];
            for (int j = 0; j < ncols; ++j) A[i][j] = zp::sub(A[i][j], zp::mul(f, A[r][j]));
        }
        pivcols.push_back(c);
        ++r;
    }
    return true;
}

// Build the canonical presentation from V.
inline Surface make_surface(const Z V[4][6]) {
    Surface S;
    for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) S.V[r][c] = V[r][c];
    std::vector<std::vector<Z>> A(4, std::vector<Z>(6));
    for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) A[r][c] = V[r][c];
    std::vector<int> pv;
    rref_rows(A, 6, pv);
    if (static_cast<int>(pv.size()) != 4) return S;       // Lambda is not a 3-plane
    // Linear forms vanishing on Lambda: one per non-pivot column of V.
    std::vector<int> nonpv;
    for (int c = 0; c < 6; ++c) if (std::find(pv.begin(), pv.end(), c) == pv.end()) nonpv.push_back(c);
    std::vector<std::vector<Z>> Lm(2, std::vector<Z>(6));
    for (int k = 0; k < 2; ++k) {
        int fc = nonpv[k];
        Lm[k][fc] = zp::from_i64(1);
        for (int r = 0; r < 4; ++r) Lm[k][pv[r]] = zp::neg(A[r][fc]);
    }
    std::vector<int> lp;
    rref_rows(Lm, 6, lp);
    if (static_cast<int>(lp.size()) != 2) return S;
    for (int k = 0; k < 2; ++k) {
        S.L[k] = Poly(1);
        for (int c = 0; c < 6; ++c) S.L[k].c[c] = Lm[k][c];
        S.piv[k] = lp[k];
    }
    int nf = 0;
    for (int c = 0; c < 6; ++c) if (c != S.piv[0] && c != S.piv[1]) S.freev[nf++] = c;
    // The free coordinates of a surface point: y_i = sum_r z_r V[r][freev[i]], a 4 x 4 matrix W.
    std::vector<std::vector<Z>> W(4, std::vector<Z>(8));
    for (int r = 0; r < 4; ++r) {
        for (int i = 0; i < 4; ++i) W[r][i] = V[r][S.freev[i]];
        W[r][4 + r] = zp::from_i64(1);
    }
    std::vector<int> wp;
    rref_rows(W, 8, wp);
    bool full = (wp.size() == 4);
    for (int i = 0; i < 4 && full; ++i) if (wp[i] != i) full = false;
    if (!full) return S;                                   // Lambda does not project isomorphically
    // z = y Winv with Winv[i][r] = W[i][4 + r] after the reduction.
    // q(y) = (y Winv)_0 (y Winv)_3 - (y Winv)_1 (y Winv)_2 in the four free variables.
    Poly zf[4];
    for (int r = 0; r < 4; ++r) {
        zf[r] = Poly(1);
        for (int i = 0; i < 4; ++i) zf[r].c[S.freev[i]] = W[i][4 + r];
    }
    Poly qq = p6::pmul(zf[0], zf[3]);
    p6::psub(qq, p6::pmul(zf[1], zf[2]));
    int lead = -1;
    for (size_t i = 0; i < qq.c.size(); ++i) if (zp::is_unit(qq.c[i])) { lead = static_cast<int>(i); break; }
    if (lead < 0) return S;
    S.q = p6::pscale(qq, zp::inv(qq.c[lead]));
    S.ok = true;
    return S;
}

// Synthetic division of A by (x_v - l), where l is the linear form  x_v - L  with L monic in x_v.
// Returns the quotient; R is set to the remainder, which is free of x_v.
inline Poly divide_by_linear(const Poly& A, const Poly& L, int v, Poly& R) {
    // L = x_v - l, so l = x_v - L.
    Poly l(1);
    l.c[v] = zp::from_i64(1);
    p6::psub(l, L);
    // Split A by the power of x_v.
    int D = A.d;
    std::vector<Poly> co(D + 1);                     // co[e] = coefficient of x_v^e, degree D - e
    for (int e = 0; e <= D; ++e) co[e] = Poly(D - e);
    const auto& M = p6::mons()[D];
    for (size_t i = 0; i < A.c.size(); ++i) {
        if (zp::is_zero(A.c[i])) continue;
        Mon m = M[i];
        int e = m[v];
        m[v] = 0;
        co[e].c[p6::mon_index(m)] = A.c[i];
    }
    // a_{e-1} = c_e + l a_e, from the top.
    std::vector<Poly> aa(D + 1);
    for (int e = 0; e <= D; ++e) aa[e] = Poly(std::max(0, D - 1 - e));
    Poly zero0(0);
    for (int e = D; e >= 1; --e) {
        Poly t = co[e];
        if (e < D) { Poly prod = p6::pmul(l, aa[e]); p6::padd(t, prod); }
        aa[e - 1] = t;
    }
    // quotient = sum_{e=0}^{D-1} x_v^e a_e  (a_e has degree D-1-e)
    Poly Qt(D - 1);
    for (int e = 0; e <= D - 1; ++e) {
        const auto& Me = p6::mons()[D - 1 - e];
        for (size_t i = 0; i < aa[e].c.size(); ++i) {
            if (zp::is_zero(aa[e].c[i])) continue;
            Mon m = Me[i]; m[v] += e;
            Qt.c[p6::mon_index(m)] = zp::add(Qt.c[p6::mon_index(m)], aa[e].c[i]);
        }
    }
    // remainder = c_0 + l a_0
    R = co[0];
    { Poly prod = p6::pmul(l, aa[0]); p6::padd(R, prod); }
    return Qt;
}

struct Koszul {
    Poly f[3];      // L1, L2, q
    Poly g[3];      // Q1, Q2, G4   with F = f0 g0 + f1 g1 + f2 g2
    bool ok = false;
};

// Exact division F = L1 Q1 + L2 Q2 + q G4 over Z / 13^K.
inline Koszul koszul_divide(const Surface& S, const Poly& F) {
    Koszul K;
    K.f[0] = S.L[0]; K.f[1] = S.L[1]; K.f[2] = S.q;
    Poly R1, R2;
    Poly A1 = divide_by_linear(F, S.L[0], S.piv[0], R1);
    Poly A2 = divide_by_linear(R1, S.L[1], S.piv[1], R2);
    // R2 is a sextic in the four free variables; divide it by q.
    const auto& M6 = p6::mons()[6];
    const auto& M4 = p6::mons()[4];
    std::vector<int> rows;                 // degree 6 monomials in the free variables
    std::vector<int> cols;                 // degree 4 monomials in the free variables
    auto only_free = [&](const Mon& m) { return m[S.piv[0]] == 0 && m[S.piv[1]] == 0; };
    for (size_t i = 0; i < M6.size(); ++i) if (only_free(M6[i])) rows.push_back(static_cast<int>(i));
    for (size_t i = 0; i < M4.size(); ++i) if (only_free(M4[i])) cols.push_back(static_cast<int>(i));
    std::vector<int> rowpos(M6.size(), -1);
    for (size_t i = 0; i < rows.size(); ++i) rowpos[rows[i]] = static_cast<int>(i);
    int NR = static_cast<int>(rows.size());      // 84
    int NC = static_cast<int>(cols.size());      // 35
    std::vector<std::vector<Z>> Mx(NR, std::vector<Z>(NC + 1));
    for (int j = 0; j < NC; ++j) {
        Poly mm(4); mm.c[cols[j]] = zp::from_i64(1);
        Poly pr = p6::pmul(S.q, mm);
        for (int i = 0; i < NR; ++i) Mx[i][j] = pr.c[rows[i]];
    }
    for (int i = 0; i < NR; ++i) Mx[i][NC] = R2.c[rows[i]];
    // every degree 6 monomial outside the free set must already be absent from R2
    for (size_t i = 0; i < M6.size(); ++i) if (rowpos[i] < 0 && !zp::is_zero(R2.c[i])) return K;
    std::vector<std::vector<Z>> MM = Mx;
    zp::Echelon E = zp::rref(MM, NC);
    if (E.rank != NC) return K;
    std::vector<Z> sol(NC);
    // re-run with the augmented column
    MM = Mx;
    zp::Echelon E2 = zp::rref(MM, NC + 1);
    if (E2.col_piv[NC] >= 0) return K;            // inconsistent: no exact division
    for (int r = 0; r < NC; ++r) sol[E2.piv_col[r]] = MM[r][NC];
    Poly G4(4);
    for (int j = 0; j < NC; ++j) G4.c[cols[j]] = sol[j];
    // verify the division exactly
    Poly chk = p6::pmul(S.q, G4);
    p6::psub(chk, R2);
    if (!chk.is_zero()) return K;
    K.g[0] = A1; K.g[1] = A2; K.g[2] = G4;
    // full identity F = L1 A1 + L2 A2 + q G4
    Poly tot = p6::pmul(K.f[0], K.g[0]);
    p6::padd(tot, p6::pmul(K.f[1], K.g[1]));
    p6::padd(tot, p6::pmul(K.f[2], K.g[2]));
    p6::psub(tot, F);
    if (!tot.is_zero()) return K;
    K.ok = true;
    return K;
}

// The 8x8 Koszul operator of F = f0 g0 + f1 g1 + f2 g2 on the exterior algebra of a rank 3 free
// module, split by parity. Basis of even part: 1, e12, e13, e23. Odd part: e1, e2, e3, e123.
// d = sum_i f_i (e_i wedge -) + sum_i g_i (contraction by e_i^*).
inline void koszul_blocks(const Koszul& K, Poly A[4][4], Poly B[4][4]) {
    auto Zero = [&](int d) { return Poly(d); };
    // even -> odd:  A[odd][even]
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) { A[i][j] = Poly(0); B[i][j] = Poly(0); }
    // index maps
    // even: 0 -> 1, 1 -> e12, 2 -> e13, 3 -> e23
    // odd : 0 -> e1, 1 -> e2, 2 -> e3, 3 -> e123
    // wedge part on even basis
    // e_i ^ 1 = e_i
    auto setA = [&](int oi, int ej, const Poly& p, int sign) {
        Poly t = (sign > 0) ? p : p6::pneg(p);
        if (A[oi][ej].c.size() != t.c.size()) A[oi][ej] = Poly(t.d);
        p6::padd(A[oi][ej], t);
    };
    auto setB = [&](int ei, int oj, const Poly& p, int sign) {
        Poly t = (sign > 0) ? p : p6::pneg(p);
        if (B[ei][oj].c.size() != t.c.size()) B[ei][oj] = Poly(t.d);
        p6::padd(B[ei][oj], t);
    };
    // A: from 1 (even 0): f_i e_i
    for (int i = 0; i < 3; ++i) setA(i, 0, K.f[i], +1);
    // A: from e12 (even 1): wedge f_3 e_3 ^ e12 = f_3 e123 ; contraction g_1 ι_1 e12 = g_1 e_2,
    //    g_2 ι_2 e12 = -g_2 e_1
    setA(3, 1, K.f[2], +1);
    setA(1, 1, K.g[0], +1);
    setA(0, 1, K.g[1], -1);
    // A: from e13 (even 2): f_2 e_2 ^ e13 = -f_2 e123 ; g_1 ι_1 e13 = g_1 e_3 ; g_3 ι_3 e13 = -g_3 e_1
    setA(3, 2, K.f[1], -1);
    setA(2, 2, K.g[0], +1);
    setA(0, 2, K.g[2], -1);
    // A: from e23 (even 3): f_1 e_1 ^ e23 = f_1 e123 ; g_2 ι_2 e23 = g_2 e_3 ; g_3 ι_3 e23 = -g_3 e_2
    setA(3, 3, K.f[0], +1);
    setA(2, 3, K.g[1], +1);
    setA(1, 3, K.g[2], -1);
    // B: from e1 (odd 0): f_2 e_2 ^ e1 = -f_2 e12 ; f_3 e_3 ^ e1 = -f_3 e13 ; g_1 ι_1 e1 = g_1 * 1
    setB(1, 0, K.f[1], -1);
    setB(2, 0, K.f[2], -1);
    setB(0, 0, K.g[0], +1);
    // B: from e2 (odd 1): f_1 e_1 ^ e2 = f_1 e12 ; f_3 e_3 ^ e2 = -f_3 e23 ; g_2 ι_2 e2 = g_2
    setB(1, 1, K.f[0], +1);
    setB(3, 1, K.f[2], -1);
    setB(0, 1, K.g[1], +1);
    // B: from e3 (odd 2): f_1 e_1 ^ e3 = f_1 e13 ; f_2 e_2 ^ e3 = f_2 e23 ; g_3 ι_3 e3 = g_3
    setB(2, 2, K.f[0], +1);
    setB(3, 2, K.f[1], +1);
    setB(0, 2, K.g[2], +1);
    // B: from e123 (odd 3): wedge is zero ; g_1 ι_1 e123 = g_1 e23 ; g_2 ι_2 e123 = -g_2 e13 ;
    //    g_3 ι_3 e123 = g_3 e12
    setB(3, 3, K.g[0], +1);
    setB(2, 3, K.g[1], -1);
    setB(1, 3, K.g[2], +1);
}

// Verify A B = B A = F I_4 exactly.
inline bool koszul_check(const Koszul& K, const Poly& F) {
    Poly A[4][4], B[4][4];
    koszul_blocks(K, A, B);
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) {
        // (A B)_{ij} = sum_k A[i][k] B[k][j]; terms can have different degrees, so accumulate by degree
        std::vector<Poly> acc;
        auto addterm = [&](const Poly& p) {
            if (p.is_zero()) return;
            for (auto& q : acc) if (q.d == p.d) { p6::padd(q, p); return; }
            acc.push_back(p);
        };
        for (int k = 0; k < 4; ++k) { if (!A[i][k].is_zero() && !B[k][j].is_zero()) addterm(p6::pmul(A[i][k], B[k][j])); }
        for (const auto& q : acc) {
            Poly t = q;
            if (i == j && q.d == 6) p6::psub(t, F);
            if (!t.is_zero()) return false;
        }
        if (i == j) { bool has6 = false; for (const auto& q : acc) if (q.d == 6) has6 = true; if (!has6) return false; }
        acc.clear();
        for (int k = 0; k < 4; ++k) { if (!B[i][k].is_zero() && !A[k][j].is_zero()) addterm(p6::pmul(B[i][k], A[k][j])); }
        for (const auto& q : acc) {
            Poly t = q;
            if (i == j && q.d == 6) p6::psub(t, F);
            if (!t.is_zero()) return false;
        }
    }
    return true;
}

// det of the 6 x 6 Jacobian of (L1, L2, q, Q1, Q2, G4), a form of degree 12.
inline Poly class_detjac(const Koszul& K) {
    const Poly* rows[6] = {&K.f[0], &K.f[1], &K.f[2], &K.g[0], &K.g[1], &K.g[2]};
    // gradients
    std::vector<std::vector<Poly>> G(6, std::vector<Poly>(6));
    for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) G[i][j] = p6::pderiv(*rows[i], j);
    // rows 0 and 1 have constant gradients
    // det = sum_{c1 < c2} (-1)^{1 + c1 + c2} det2(rows 0,1 ; c1,c2) * det4(rows 2..5 ; complement)
    // det4 by Laplace along rows 2,3 inside the four remaining columns.
    // precompute det2 of rows (2,3) and rows (4,5) on all column pairs
    Poly d23[6][6], d45[6][6];
    for (int a = 0; a < 6; ++a) for (int b = a + 1; b < 6; ++b) {
        Poly t = p6::pmul(G[2][a], G[3][b]);
        p6::psub(t, p6::pmul(G[2][b], G[3][a]));
        d23[a][b] = t;
        Poly t2 = p6::pmul(G[4][a], G[5][b]);
        p6::psub(t2, p6::pmul(G[4][b], G[5][a]));
        d45[a][b] = t2;
    }
    Poly out(12);
    for (int c1 = 0; c1 < 6; ++c1) for (int c2 = c1 + 1; c2 < 6; ++c2) {
        Z m01 = zp::sub(zp::mul(G[0][c1].c[0], G[1][c2].c[0]), zp::mul(G[0][c2].c[0], G[1][c1].c[0]));
        if (zp::is_zero(m01)) continue;
        int rest[4], nr = 0;
        for (int c = 0; c < 6; ++c) if (c != c1 && c != c2) rest[nr++] = c;
        // det4 on columns rest[0..3]; rows 2..5 have gradient degrees 1, 4, 4, 3, so the minor has
        // degree 12 and the two constant rows contribute the scalar m01.
        Poly d4(12);
        for (int a = 0; a < 4; ++a) for (int b = a + 1; b < 4; ++b) {
            int ca = rest[a], cb = rest[b];
            int oth[2], no = 0;
            for (int t = 0; t < 4; ++t) if (t != a && t != b) oth[no++] = rest[t];
            int sgn = ((1 + a + b) % 2 == 0) ? +1 : -1;
            Poly pr = p6::pmul(d23[ca][cb], d45[oth[0]][oth[1]]);
            if (sgn > 0) p6::padd(d4, pr); else p6::psub(d4, pr);
        }
        int sgn2 = ((1 + c1 + c2) % 2 == 0) ? +1 : -1;
        Poly term = p6::pscale(d4, m01);
        // term has degree 11 and must be promoted: rows 0,1 contributed degree 0 each, so the total
        // degree is 0 + 0 + 1 + 4 + 4 + 3 = 12 and d4 already carries degree 1 + 4 + 4 + 3 = 12.
        if (sgn2 > 0) p6::padd(out, term); else p6::psub(out, term);
    }
    return out;
}

// ------------------------------------------------------------------------------------------
// The Grothendieck residue of the complete intersection (L1, L2, q, Q1, Q2, G4).
// The quotient by (L1, L2, q) is the coordinate ring of the surface, so the residue is a functional
// on the bidegree (12,12) forms annihilating Q1|_S H^0(O(7,7)) + Q2|_S H^0(O(7,7)) + G4|_S H^0(O(8,8)),
// a space of codimension one. It is normalised by phi(det Jac) = product of the six degrees = 200.
// ------------------------------------------------------------------------------------------
struct Residue {
    std::vector<Z> psi;     // 169 values, dual to the monomials of bidegree (12,12)
    int rank = -1;          // rank of the 209 x 169 generator matrix, must be 168
    int reason = 0;         // 1 rank, 2 annihilation, 3 normalisation
    int bad_rows = 0, bad_val = -1;
    bool ok = false;
};

inline Residue residue_functional(const Surface& S, const Koszul& K, const Poly& P) {
    Residue R;
    BiForm q1 = p6::restrict_to_surface(K.g[0], S.V);
    BiForm q2 = p6::restrict_to_surface(K.g[1], S.V);
    BiForm g4 = p6::restrict_to_surface(K.g[2], S.V);
    const int N = 169;
    std::vector<std::vector<Z>> M;
    auto push_mults = [&](const BiForm& f, int ma, int mb) {
        for (int i = 0; i <= ma; ++i) for (int j = 0; j <= mb; ++j) {
            BiForm mm(ma, mb); mm.at(i, j) = zp::from_i64(1);
            BiForm pr = p6::bmul(f, mm);
            std::vector<Z> row(N);
            for (int k = 0; k < N; ++k) row[k] = pr.c[k];
            M.push_back(row);
        }
    };
    push_mults(q1, 7, 7);
    push_mults(q2, 7, 7);
    push_mults(g4, 8, 8);
    std::vector<std::vector<Z>> MM = M;
    zp::Echelon E = zp::rref(MM, N);
    R.rank = E.rank;
    if (E.rank != N - 1) { R.reason = 1; return R; }
    int freec = -1;
    for (int c = 0; c < N; ++c) if (E.col_piv[c] < 0) { freec = c; break; }
    std::vector<Z> psi(N);
    psi[freec] = zp::from_i64(1);
    for (int r = 0; r < E.rank; ++r) psi[E.piv_col[r]] = zp::neg(MM[r][freec]);
    // verify: every generator is annihilated
    {
        int bad = 0, minval = zp::g_K;
        for (const auto& row : M) {
            Z s;
            for (int k = 0; k < N; ++k) if (!zp::is_zero(row[k])) s = zp::add(s, zp::mul(row[k], psi[k]));
            if (!zp::is_zero(s)) { ++bad; minval = std::min(minval, zp::val13(s)); }
        }
        R.bad_rows = bad;
        R.bad_val = bad ? minval : zp::g_K;
        if (bad) { R.reason = 2; return R; }
    }
    // normalise by phi(P) = 200
    BiForm Ps = p6::restrict_to_surface(P, S.V);
    Z val;
    for (int k = 0; k < N; ++k) if (!zp::is_zero(Ps.c[k])) val = zp::add(val, zp::mul(Ps.c[k], psi[k]));
    if (!zp::is_unit(val)) { R.reason = 3; return R; }
    Z scale = zp::mul(zp::from_i64(200), zp::inv(val));
    for (int k = 0; k < N; ++k) psi[k] = zp::mul(psi[k], scale);
    R.psi = psi;
    R.ok = true;
    return R;
}

// The Koszul syzygies of F = f0 g0 + f1 g1 + f2 g2 let the cofactors move by
//   g0 -> g0 + a f1 + b f2,  g1 -> g1 - a f0 + c f2,  g2 -> g2 - b f0 - c f1
// with deg a = 4, deg b = deg c = 3. Two Koszul divisions of the same F along the same surface give
// homotopy equivalent matrix factorisations, hence the same class in R(F)_12, so a shifted division
// may be used to build the residue while the canonical division still defines the class P_S. A shift
// is needed exactly when the canonical cofactors fail to be a regular sequence on the surface, which
// happens for a small minority of the surfaces.
inline Koszul syzygy_shift(const Koszul& K, int tag) {
    Koszul R = K;
    unsigned s = 0x9e3779b9u ^ static_cast<unsigned>(tag) * 2654435761u;
    auto nextv = [&]() { s = s * 1103515245u + 12345u; return static_cast<int>((s >> 16) % 13u); };
    Poly a(4), b(3), c(3);
    for (auto& v : a.c) v = zp::from_i64(nextv());
    for (auto& v : b.c) v = zp::from_i64(nextv());
    for (auto& v : c.c) v = zp::from_i64(nextv());
    R.g[0] = K.g[0]; p6::padd(R.g[0], p6::pmul(a, K.f[1])); p6::padd(R.g[0], p6::pmul(b, K.f[2]));
    R.g[1] = K.g[1]; p6::psub(R.g[1], p6::pmul(a, K.f[0])); p6::padd(R.g[1], p6::pmul(c, K.f[2]));
    R.g[2] = K.g[2]; p6::psub(R.g[2], p6::pmul(b, K.f[0])); p6::psub(R.g[2], p6::pmul(c, K.f[1]));
    return R;
}
inline bool koszul_identity_holds(const Koszul& K, const Poly& F) {
    Poly tot = p6::pmul(K.f[0], K.g[0]);
    p6::padd(tot, p6::pmul(K.f[1], K.g[1]));
    p6::padd(tot, p6::pmul(K.f[2], K.g[2]));
    p6::psub(tot, F);
    return tot.is_zero();
}

// phi_S(m) for every monomial m of degree 12, by a depth first walk of the monomial tree.
struct PhiCtx {
    const Z* psi;
    std::vector<Z>* out;
    std::vector<BiForm> xc;
};
inline void phi_rec(PhiCtx& ctx, int var, int rem, Mon& cur, const BiForm& acc) {
    if (var == 5) {
        cur[5] = rem;
        BiForm a = acc;
        for (int e = 0; e < rem; ++e) a = p6::bmul(a, ctx.xc[5]);
        Z s;
        for (size_t k = 0; k < a.c.size(); ++k) if (!zp::is_zero(a.c[k])) s = zp::add(s, zp::mul(a.c[k], ctx.psi[k]));
        (*ctx.out)[p6::mon_index(cur)] = s;
        return;
    }
    BiForm a = acc;
    for (int e = 0; e <= rem; ++e) {
        cur[var] = e;
        phi_rec(ctx, var + 1, rem - e, cur, a);
        if (e < rem) a = p6::bmul(a, ctx.xc[var]);
    }
}
inline std::vector<Z> phi_on_degree12(const Surface& S, const Residue& R) {
    std::vector<Z> out(p6::nm(12));
    PhiCtx ctx;
    ctx.psi = R.psi.data();
    ctx.out = &out;
    ctx.xc.resize(6);
    for (int c = 0; c < 6; ++c) ctx.xc[c] = p6::coord_biform(S.V, c);
    BiForm one(0, 0); one.at(0, 0) = zp::from_i64(1);
    Mon cur{};
    phi_rec(ctx, 0, 12, cur, one);
    return out;
}

}   // namespace sf
