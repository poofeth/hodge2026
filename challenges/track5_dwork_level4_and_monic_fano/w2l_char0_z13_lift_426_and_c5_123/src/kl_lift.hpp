// kl_lift.hpp
// Exact division F = L1 Q1 + L2 Q2 + q G4 along a split (1,1,2) quadric surface and the Koszul
// matrix factorisation of F, over Z / 13^K rather than over a field. Every division is by a unit, so
// the same peeling as in characteristic 13 works verbatim over the ring.
//   A = [[0,f1,f2,f3],[f1,0,g3,-g2],[f2,-g3,0,g1],[f3,g2,-g1,0]]
//   B = [[0,g1,g2,g3],[g1,0,-f3,f2],[g2,f3,0,-f1],[g3,-f2,f1,0]]
// with (f1,f2,f3) = (L1,L2,q) and (g1,g2,g3) = (Q1,Q2,G4), so A B = B A = F I_4 and the odd operator
// Q = [[0,A],[B,0]] satisfies Q^2 = F I_8.
#pragma once

#include "incdata.hpp"

namespace w2j {

struct ZPoly {
    int d = 0;
    std::vector<u64> c;
    ZPoly() = default;
    explicit ZPoly(int deg) : d(deg), c(mons()[deg].size(), 0) {}
    bool is_zero() const { for (u64 x : c) if (x) return false; return true; }
};

inline ZPoly zp_mul(const ZPoly& A, const ZPoly& B) {
    ZPoly R(A.d + B.d);
    const auto& MA = mons()[A.d];
    const auto& MB = mons()[B.d];
    for (size_t i = 0; i < A.c.size(); ++i) {
        if (!A.c[i]) continue;
        for (size_t j = 0; j < B.c.size(); ++j) {
            if (!B.c[j]) continue;
            int id = mon_index(h41::mon_mul(MA[i], MB[j]));
            R.c[id] = zl::zadd(R.c[id], zl::zmul(A.c[i], B.c[j]));
        }
    }
    return R;
}
inline void zp_addto(ZPoly& A, const ZPoly& B, bool negate = false) {
    for (size_t i = 0; i < A.c.size(); ++i) if (B.c[i]) A.c[i] = negate ? zl::zsub(A.c[i], B.c[i]) : zl::zadd(A.c[i], B.c[i]);
}
inline ZPoly zp_neg(const ZPoly& A) { ZPoly R = A; for (auto& x : R.c) x = zl::zneg(x); return R; }
inline ZPoly zp_linear(const std::array<u64, 6>& L) {
    ZPoly P(1);
    for (int k = 0; k < 6; ++k) { Mon m{}; m[k] = 1; P.c[mon_index(m)] = L[k]; }
    return P;
}
inline ZPoly zp_quadric(const std::array<u64, 21>& q) { ZPoly P(2); for (int i = 0; i < 21; ++i) P.c[i] = q[i]; return P; }
inline ZPoly zp_sextic(const std::array<u64, 462>& F) { ZPoly P(6); for (int i = 0; i < 462; ++i) P.c[i] = F[i]; return P; }

struct ZDecomp {
    bool ok = false;
    ZPoly L1, L2, q, Q1, Q2, G4;
    std::string why;
};

// q reduced modulo (L1, L2) using the RREF pivots, then normalised so that its leading coefficient
// in descending lexicographic order is 1.
inline std::array<u64, 21> reduce_quadric(const ZSurf& S, int& lead_out) {
    std::array<u64, 21> q = S.q2;
    const auto& M2 = mons()[2];
    for (int r = 0; r < 2; ++r) {
        int p = S.Lpiv[r];
        // Descending degree in x_p: multiplying the cofactor by L_r lowers that degree, because the
        // RREF form L_r has coefficient 1 at its own pivot and 0 at the other pivot.
        for (int dd = 2; dd >= 1; --dd)
            for (int i = 0; i < 21; ++i) {
                if (!q[i] || M2[i][p] != dd) continue;
                u64 cf = q[i];
                Mon m1 = M2[i]; m1[p] -= 1;
                for (int c = 0; c < 6; ++c) if (S.L[r][c]) {
                    Mon m2 = m1; m2[c] += 1;
                    int id = mon_index(m2);
                    q[id] = zl::zsub(q[id], zl::zmul(cf, S.L[r][c]));
                }
            }
        for (int i = 0; i < 21; ++i) if (q[i] && M2[i][p]) throw std::runtime_error("quadric reduction failed");
    }
    // The index of the first coefficient that is a unit, which is the leading monomial of the
    // reduction modulo 13. The quadric is left unnormalised: over Z/13^K a lex-earlier coefficient
    // may be a nonzero non-unit, which is why the division below is done by linear algebra with a
    // unit minor rather than by term rewriting.
    lead_out = -1;
    for (int i = 0; i < 21; ++i) if (zl::is_unit(q[i])) { lead_out = i; break; }
    return q;
}

inline ZDecomp zdecompose(const std::array<u64, 462>& F, const ZSurf& S) {
    ZDecomp D;
    int lead = -1;
    auto qr = reduce_quadric(S, lead);
    if (lead < 0) { D.why = "the reduced quadric has no unit coefficient"; return D; }
    const auto& M6 = mons()[6];
    const auto& M2 = mons()[2];
    std::vector<u64> R(462);
    for (int i = 0; i < 462; ++i) R[i] = F[i];
    ZPoly Q1(5), Q2(5), G4(4);
    for (int r = 0; r < 2; ++r) {
        ZPoly& Qr = (r == 0) ? Q1 : Q2;
        int p = S.Lpiv[r];
        for (int dd = 6; dd >= 1; --dd)
            for (int i = 0; i < 462; ++i) {
                if (M6[i][p] != dd || !R[i]) continue;
                u64 cf = R[i];
                Mon m5 = M6[i]; m5[p] -= 1;
                int i5 = mon_index(m5);
                Qr.c[i5] = zl::zadd(Qr.c[i5], cf);
                for (int c = 0; c < 6; ++c) if (S.L[r][c]) {
                    Mon m6 = m5; m6[c] += 1;
                    int id = mon_index(m6);
                    R[id] = zl::zsub(R[id], zl::zmul(cf, S.L[r][c]));
                }
            }
    }
    (void)lead;
    // Divide the remainder by the reduced quadric. Both live in the polynomial ring on the four
    // non-pivot variables, so this is a linear system of 84 equations in the 35 coefficients of a
    // quartic; multiplication by q is injective because q has a unit coefficient, so the system has
    // rank 35 modulo 13 and a unit 35 x 35 minor solves it over Z/13^K.
    std::array<int, 4> fv{};
    {
        int n = 0;
        for (int c = 0; c < 6; ++c) if (c != S.Lpiv[0] && c != S.Lpiv[1]) fv[n++] = c;
        if (n != 4) { D.why = "bad pivot pattern"; return D; }
    }
    auto only_free = [&](const Mon& m) { return m[S.Lpiv[0]] == 0 && m[S.Lpiv[1]] == 0; };
    for (int i = 0; i < 462; ++i) if (R[i] && !only_free(M6[i])) { D.why = "remainder still uses a pivot variable"; return D; }
    std::vector<int> deg4, deg6;
    for (size_t mi = 0; mi < mons()[4].size(); ++mi) if (only_free(mons()[4][mi])) deg4.push_back(static_cast<int>(mi));
    for (int mi = 0; mi < 462; ++mi) if (only_free(M6[mi])) deg6.push_back(mi);
    int n4 = static_cast<int>(deg4.size()), n6 = static_cast<int>(deg6.size());
    std::vector<int> row_of(462, -1);
    for (int r = 0; r < n6; ++r) row_of[deg6[r]] = r;
    std::vector<std::vector<u64>> Mcol(n4, std::vector<u64>(n6, 0));
    for (int cidx = 0; cidx < n4; ++cidx) {
        const Mon& m4 = mons()[4][deg4[cidx]];
        for (int j = 0; j < 21; ++j) if (qr[j]) {
            int id = mon_index(h41::mon_mul(m4, M2[j]));
            Mcol[cidx][row_of[id]] = zl::zadd(Mcol[cidx][row_of[id]], qr[j]);
        }
    }
    std::vector<int> prow;
    {
        zl::F13Elim El(n6, n4);
        for (int cidx = 0; cidx < n4; ++cidx) for (int r = 0; r < n6; ++r) El.set(r, cidx, Mcol[cidx][r]);
        int rk = El.eliminate();
        if (rk != n4) { D.why = "multiplication by q is not injective modulo 13"; return D; }
        prow = El.piv_row;
    }
    {
        zl::LUZ lu(n4);
        std::vector<u64> rhs(n4);
        for (int r = 0; r < n4; ++r) {
            for (int cidx = 0; cidx < n4; ++cidx) lu.at(r, cidx) = Mcol[cidx][prow[r]];
            rhs[r] = R[deg6[prow[r]]];
        }
        if (!lu.factor()) { D.why = "q block is not invertible over Z/13^K"; return D; }
        auto sol = lu.solve(rhs);
        for (int cidx = 0; cidx < n4; ++cidx) G4.c[deg4[cidx]] = sol[cidx];
    }
    for (int cidx = 0; cidx < n4; ++cidx) {
        u64 g = G4.c[deg4[cidx]];
        if (!g) continue;
        for (int r = 0; r < n6; ++r) if (Mcol[cidx][r]) R[deg6[r]] = zl::zsub(R[deg6[r]], zl::zmul(g, Mcol[cidx][r]));
    }
    for (int i = 0; i < 462; ++i) if (R[i]) { D.why = "nonzero remainder after q division"; return D; }
    D.L1 = zp_linear(S.L[0]); D.L2 = zp_linear(S.L[1]); D.q = zp_quadric(qr);
    D.Q1 = Q1; D.Q2 = Q2; D.G4 = G4;
    ZPoly chk(6);
    zp_addto(chk, zp_mul(D.L1, Q1));
    zp_addto(chk, zp_mul(D.L2, Q2));
    zp_addto(chk, zp_mul(D.q, G4));
    for (int i = 0; i < 462; ++i) if (chk.c[i] != F[i]) { D.why = "identity check failed"; return D; }
    D.ok = true;
    return D;
}

// The 8x8 odd operator Q with Q^2 = F I_8, verified entry by entry.
struct MFCheck {
    bool ok = false;
    int entries_checked = 0;
    std::string why;
};
inline MFCheck verify_mf8(const std::array<u64, 462>& F, const ZDecomp& D, int corrupt_entry = -1, u64 corrupt_delta = 0) {
    MFCheck C;
    struct Ent { int which; int sign; };
    const Ent A[4][4] = {{{0, 0}, {1, 1}, {2, 1}, {3, 1}},
                         {{1, 1}, {0, 0}, {6, 1}, {5, -1}},
                         {{2, 1}, {6, -1}, {0, 0}, {4, 1}},
                         {{3, 1}, {5, 1}, {4, -1}, {0, 0}}};
    const Ent Bm[4][4] = {{{0, 0}, {4, 1}, {5, 1}, {6, 1}},
                          {{4, 1}, {0, 0}, {3, -1}, {2, 1}},
                          {{5, 1}, {3, 1}, {0, 0}, {1, -1}},
                          {{6, 1}, {2, -1}, {1, 1}, {0, 0}}};
    ZPoly src[7];
    src[1] = D.L1; src[2] = D.L2; src[3] = D.q; src[4] = D.Q1; src[5] = D.Q2; src[6] = D.G4;
    if (corrupt_entry >= 1 && corrupt_entry <= 6) src[corrupt_entry].c[0] = zl::zadd(src[corrupt_entry].c[0], corrupt_delta);
    auto ent = [&](const Ent& e) { ZPoly p = src[e.which]; if (e.sign < 0) p = zp_neg(p); return p; };
    // The 8x8 block operator squares to diag(A B, B A); check both products entry by entry. Products
    // of different total degree occur in the same entry, so they are accumulated degree by degree.
    for (int pass = 0; pass < 2; ++pass)
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                // Entries of A and B have degrees 1, 2, 4 and 5, so a single product can reach
                // degree 10 (two degree-5 entries); those high degree terms cancel in pairs, but the
                // accumulator must still have room for them.
                const int MAXD = 12;
                std::vector<ZPoly> acc(MAXD + 1);
                std::vector<bool> used(MAXD + 1, false);
                for (int k = 0; k < 4; ++k) {
                    const Ent& e1 = (pass == 0) ? A[i][k] : Bm[i][k];
                    const Ent& e2 = (pass == 0) ? Bm[k][j] : A[k][j];
                    if (!e1.which || !e2.which) continue;
                    ZPoly pr = zp_mul(ent(e1), ent(e2));
                    if (!used[pr.d]) { acc[pr.d] = ZPoly(pr.d); used[pr.d] = true; }
                    zp_addto(acc[pr.d], pr);
                }
                ++C.entries_checked;
                for (int d = 0; d <= MAXD; ++d) {
                    if (!used[d]) continue;
                    if (i == j && d == 6) {
                        for (int t = 0; t < 462; ++t) if (acc[d].c[t] != F[t]) { C.why = "diagonal entry is not F"; return C; }
                    } else {
                        for (size_t t = 0; t < acc[d].c.size(); ++t) if (acc[d].c[t]) {
                            C.why = (i == j) ? "diagonal entry has a spurious lower degree part" : "off diagonal entry is not zero";
                            return C;
                        }
                    }
                }
                if (i == j && !used[6]) { C.why = "diagonal entry has no degree 6 part"; return C; }
            }
    C.ok = true;
    return C;
}

}  // namespace w2j
