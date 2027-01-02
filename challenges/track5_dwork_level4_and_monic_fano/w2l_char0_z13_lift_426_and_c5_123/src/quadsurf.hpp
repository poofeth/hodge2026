// quadsurf.hpp
// Split (1,1,2) quadric surfaces S = V(L1, L2, q) in P^5 over F_{13^3}, parametrized by
//   (s:t) x (u:v) -> su*V0 + sv*V1 + tu*V2 + tv*V3   (image of z0*z3 = z1*z2 in Lambda = span V).
// Also: incidence helpers for ruling lines and P^3 sections, exact h_Z (conditions imposed on
// sextics) and the joint normal-bundle obstruction rank nb_rk. Geometry helpers are ported from the
// Wave 2g seed builder; grids, signs and normalizations are unchanged.
#pragma once

#include "ff13.hpp"

#include <random>
#include <set>

namespace h41 {

using Vec6 = std::array<FP3, 6>;

struct QuadSurf {
    std::array<Vec6, 4> V{};
    std::array<Vec6, 2> L{};       // RREF basis of the linear forms vanishing on Lambda
    std::array<FP3, 21> q2{};      // z0*z3 - z1*z2 written in x (monomials(2) order)
    int orbit_size = 1;
    bool valid = false;
};

inline const std::vector<Mon>& M2() { return mons()[2]; }

inline QuadSurf make_quadsurf(const std::array<Vec6, 4>& Vin, int orb) {
    QuadSurf S{};
    S.V = Vin;
    S.orbit_size = orb;
    std::array<std::array<FP3, 10>, 4> aug{};
    for (int r = 0; r < 4; ++r) {
        for (int c = 0; c < 6; ++c) aug[r][c] = Vin[r][c];
        aug[r][6 + r] = {1, 0, 0};
    }
    int rk = 0;
    std::array<int, 4> pivs{};
    for (int c = 0; c < 6 && rk < 4; ++c) {
        int piv = -1;
        for (int r = rk; r < 4; ++r) if (!aug[r][c].is_zero()) { piv = r; break; }
        if (piv < 0) continue;
        std::swap(aug[rk], aug[piv]);
        FP3 iv = inv(aug[rk][c]);
        for (int j = c; j < 10; ++j) aug[rk][j] = mul(aug[rk][j], iv);
        for (int r = 0; r < 4; ++r) if (r != rk && !aug[r][c].is_zero()) {
            FP3 f = aug[r][c];
            for (int j = c; j < 10; ++j) aug[r][j] = sub(aug[r][j], mul(f, aug[rk][j]));
        }
        pivs[rk++] = c;
    }
    if (rk < 4) return S;
    S.valid = true;
    int li = 0;
    for (int fc = 0; fc < 6; ++fc) {
        if (fc == pivs[0] || fc == pivs[1] || fc == pivs[2] || fc == pivs[3]) continue;
        S.L[li][fc] = {1, 0, 0};
        for (int r = 0; r < 4; ++r) S.L[li][pivs[r]] = neg(aug[r][fc]);
        ++li;
    }
    int lrk = 0;
    for (int c = 0; c < 6 && lrk < 2; ++c) {
        int piv = -1;
        for (int r = lrk; r < 2; ++r) if (!S.L[r][c].is_zero()) { piv = r; break; }
        if (piv < 0) continue;
        std::swap(S.L[lrk], S.L[piv]);
        FP3 iv = inv(S.L[lrk][c]);
        for (int j = c; j < 6; ++j) S.L[lrk][j] = mul(S.L[lrk][j], iv);
        for (int r = 0; r < 2; ++r) if (r != lrk && !S.L[r][c].is_zero()) {
            FP3 f = S.L[r][c];
            for (int j = c; j < 6; ++j) S.L[r][j] = sub(S.L[r][j], mul(f, S.L[lrk][j]));
        }
        ++lrk;
    }
    // Dual coordinates zf[b] with zf[b](V_a) = delta_ab (supported on the pivot columns).
    std::array<Vec6, 4> zf{};
    for (int b = 0; b < 4; ++b)
        for (int r = 0; r < 4; ++r) zf[b][pivs[r]] = aug[r][6 + b];
    for (int i = 0; i < 6; ++i)
        for (int j = i; j < 6; ++j) {
            Mon m{}; m[i] += 1; m[j] += 1;
            int idx = mon_index(m);
            FP3 t03 = (i == j) ? mul(zf[0][i], zf[3][i]) : add(mul(zf[0][i], zf[3][j]), mul(zf[0][j], zf[3][i]));
            FP3 t12 = (i == j) ? mul(zf[1][i], zf[2][i]) : add(mul(zf[1][i], zf[2][j]), mul(zf[1][j], zf[2][i]));
            S.q2[idx] = sub(t03, t12);
        }
    return S;
}

inline QuadSurf frob_surf(const QuadSurf& S, int k) {
    if ((k % 3) == 0) return S;
    std::array<Vec6, 4> Vk{};
    for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) Vk[r][c] = frob(S.V[r][c], k);
    return make_quadsurf(Vk, S.orbit_size);
}

// Grid on P^1: index a in 0..n-2 -> (1:a), index n-1 -> (0:1).
inline void p1_grid(int a, int n, FP3& s, FP3& t) {
    if (a == n - 1) { s = {0, 0, 0}; t = {1, 0, 0}; }
    else { s = {1, 0, 0}; t = FP3::k(a); }
}
inline Vec6 surf_point(const QuadSurf& S, FP3 s, FP3 t, FP3 u, FP3 v) {
    FP3 z[4] = {mul(s, u), mul(s, v), mul(t, u), mul(t, v)};
    Vec6 pt{};
    for (int r = 0; r < 4; ++r)
        for (int k = 0; k < 6; ++k) pt[k] = add(pt[k], mul(z[r], S.V[r][k]));
    return pt;
}

// Values of all monomials of degree d at x.
inline std::vector<FP3> mon_values(const Vec6& x, int d) {
    FP3 pw[6][26];
    for (int k = 0; k < 6; ++k) {
        pw[k][0] = {1, 0, 0};
        for (int e = 1; e <= d; ++e) pw[k][e] = mul(pw[k][e - 1], x[k]);
    }
    const auto& Md = mons()[d];
    std::vector<FP3> out(Md.size());
    for (size_t i = 0; i < Md.size(); ++i) {
        FP3 val = pw[0][Md[i][0]];
        for (int k = 1; k < 6; ++k) if (Md[i][k]) val = mul(val, pw[k][Md[i][k]]);
        out[i] = val;
    }
    return out;
}

// Dense echelon over F_13 on 462 columns (sextic coefficient space).
struct RREF462 {
    std::vector<std::array<int16_t, 462>> row;
    std::array<uint8_t, 462> has{};
    int rk = 0;
    RREF462() : row(462) {}
    bool insert(std::array<int, 462> r) {
        for (int c = 0; c < 462; ++c) {
            int v = md(r[c]);
            if (!v) continue;
            if (!has[c]) {
                int iv = INV13[v];
                for (int j = c; j < 462; ++j) row[c][j] = static_cast<int16_t>(md(r[j]) * iv % 13);
                has[c] = 1;
                ++rk;
                return true;
            }
            int m = 13 - v;
            r[c] = 0;
            const int16_t* pr = row[c].data();
            for (int j = c + 1; j < 462; ++j) if (pr[j]) r[j] += m * pr[j];
        }
        return false;
    }
    // Uniformly random element of the orthogonal complement {x : row . x = 0 for all rows}.
    Sextic random_nullvec(std::mt19937& rng) const {
        Sextic x{};
        for (int c = 0; c < 462; ++c) if (!has[c]) x[c] = static_cast<int>(rng() % 13);
        for (int c = 461; c >= 0; --c) if (has[c]) {
            int acc = 0;
            for (int j = c + 1; j < 462; ++j) if (row[c][j] && x[j]) acc += row[c][j] * x[j];
            int m = acc % 13;
            x[c] = m ? 13 - m : 0;
        }
        return x;
    }
};

// Insert the F_13-components of the evaluation functionals of the 7x7 grid of S (degree 6).
// For an orbit of size 3 the three components span the functionals of all three conjugates.
inline void insert_surface_conditions(const QuadSurf& S, RREF462& rr) {
    for (int a = 0; a < 7; ++a)
        for (int b = 0; b < 7; ++b) {
            FP3 s, t, u, v;
            p1_grid(a, 7, s, t); p1_grid(b, 7, u, v);
            auto vals = mon_values(surf_point(S, s, t, u, v), 6);
            std::array<int, 462> r0{}, r1{}, r2{};
            for (int i = 0; i < 462; ++i) { r0[i] = vals[i].c0; r1[i] = vals[i].c1; r2[i] = vals[i].c2; }
            rr.insert(r0);
            if (S.orbit_size == 3) { rr.insert(r1); rr.insert(r2); }
        }
}

// dim of (I_Z)_d for d in 2..5 (grid of size (d+1)^2 suffices for bidegree (d,d)).
inline int ideal_dim(const std::vector<QuadSurf>& orbs, int d) {
    const auto& Md = mons()[d];
    int nm = static_cast<int>(Md.size());
    Echelon13 E(nm);
    for (const auto& S : orbs) {
        for (int a = 0; a <= d && E.rank() < nm; ++a)
            for (int b = 0; b <= d && E.rank() < nm; ++b) {
                FP3 s, t, u, v;
                p1_grid(a, d + 1, s, t); p1_grid(b, d + 1, u, v);
                auto vals = mon_values(surf_point(S, s, t, u, v), d);
                std::vector<int> r0(nm), r1(nm), r2(nm);
                for (int i = 0; i < nm; ++i) { r0[i] = vals[i].c0; r1[i] = vals[i].c1; r2[i] = vals[i].c2; }
                E.insert(r0);
                if (S.orbit_size == 3) { E.insert(r1); E.insert(r2); }
            }
    }
    return nm - E.rank();
}

struct NBResult {
    int nb_rk = 0;
    bool smooth_on_Z = true;
    int fail_surface = -1;
    int fail_kind = 0;   // 1: conormal rank < 3, 2: dF = 0 on Z, 3: obstruction span rank != 17
};

// Joint normal-bundle obstruction rank: rank of S_6 -> (+)_S (S / (L1, L2, q, Q1, Q2, G4))_6 where
// F = L1 Q1 + L2 Q2 + q G4 near each surface. Computed from values on the 7x7 grid: at each grid point
// dF = Q1 dL1 + Q2 dL2 + G4 dq gives (Q1, Q2, G4) there; the 33 products x_k Q1, x_k Q2, m2 G4 span the
// 17-dim obstruction-free part of H^0(O_S(6)) and its 32-dim annihilator gives functionals on S_6.
inline NBResult compute_nb_rank(const std::vector<QuadSurf>& orbs, const Sextic& F) {
    NBResult res;
    std::vector<Term> terms = sextic_terms(F);
    RREF462 rr;
    std::vector<std::vector<FP3>> ev(49);
    for (size_t si = 0; si < orbs.size(); ++si) {
        const auto& S = orbs[si];
        std::vector<std::array<FP3, 49>> span(33);
        int g = 0;
        for (int a = 0; a < 7; ++a)
            for (int b = 0; b < 7; ++b, ++g) {
                FP3 s, t, u, v;
                p1_grid(a, 7, s, t); p1_grid(b, 7, u, v);
                Vec6 pt = surf_point(S, s, t, u, v);
                FP3 pw[6][7];
                for (int k = 0; k < 6; ++k) { pw[k][0] = {1, 0, 0}; for (int e = 1; e <= 6; ++e) pw[k][e] = mul(pw[k][e - 1], pt[k]); }
                ev[g] = mon_values(pt, 6);
                Vec6 dF{}, dq{};
                for (const auto& tm : terms)
                    for (int k = 0; k < 6; ++k) if (tm.m[k] > 0) {
                        FP3 pr = FP3::k(tm.c * tm.m[k]);
                        for (int j = 0; j < 6; ++j) { int e = tm.m[j] - (j == k ? 1 : 0); if (e) pr = mul(pr, pw[j][e]); }
                        dF[k] = add(dF[k], pr);
                    }
                for (int qi = 0; qi < 21; ++qi) if (!S.q2[qi].is_zero()) {
                    const auto& m = M2()[qi];
                    for (int k = 0; k < 6; ++k) if (m[k] > 0) {
                        FP3 pr = mul(S.q2[qi], FP3::k(m[k]));
                        for (int j = 0; j < 6; ++j) { int e = m[j] - (j == k ? 1 : 0); if (e) pr = mul(pr, pt[j]); }
                        dq[k] = add(dq[k], pr);
                    }
                }
                FP3 M[6][4];
                for (int k = 0; k < 6; ++k) { M[k][0] = S.L[0][k]; M[k][1] = S.L[1][k]; M[k][2] = dq[k]; M[k][3] = dF[k]; }
                int rk3 = 0;
                for (int c = 0; c < 3; ++c) {
                    int piv = -1;
                    for (int r = rk3; r < 6; ++r) if (!M[r][c].is_zero()) { piv = r; break; }
                    if (piv < 0) continue;
                    for (int j = c; j < 4; ++j) std::swap(M[rk3][j], M[piv][j]);
                    FP3 iv = inv(M[rk3][c]);
                    for (int j = c; j < 4; ++j) M[rk3][j] = mul(M[rk3][j], iv);
                    for (int r = 0; r < 6; ++r) if (r != rk3 && !M[r][c].is_zero()) {
                        FP3 f = M[r][c];
                        for (int j = c; j < 4; ++j) M[r][j] = sub(M[r][j], mul(f, M[rk3][j]));
                    }
                    ++rk3;
                }
                if (rk3 < 3) { res.smooth_on_Z = false; res.fail_surface = static_cast<int>(si); res.fail_kind = 1; return res; }
                FP3 Q1v = M[0][3], Q2v = M[1][3], G4v = M[2][3];
                if (Q1v.is_zero() && Q2v.is_zero() && G4v.is_zero()) { res.smooth_on_Z = false; res.fail_surface = static_cast<int>(si); res.fail_kind = 2; return res; }
                for (int k = 0; k < 6; ++k) { span[k][g] = mul(pt[k], Q1v); span[6 + k][g] = mul(pt[k], Q2v); }
                for (int qi = 0; qi < 21; ++qi) {
                    const auto& m = M2()[qi];
                    FP3 mv = {1, 0, 0};
                    for (int k = 0; k < 6; ++k) for (int e = 0; e < m[k]; ++e) mv = mul(mv, pt[k]);
                    span[12 + qi][g] = mul(mv, G4v);
                }
            }
        std::vector<std::array<FP3, 49>> A = span;
        int rk = 0;
        std::vector<int> pv;
        std::array<bool, 49> isp{};
        for (int c = 0; c < 49 && rk < 33; ++c) {
            int piv = -1;
            for (int r = rk; r < 33; ++r) if (!A[r][c].is_zero()) { piv = r; break; }
            if (piv < 0) continue;
            std::swap(A[rk], A[piv]);
            FP3 iv = inv(A[rk][c]);
            for (int j = c; j < 49; ++j) A[rk][j] = mul(A[rk][j], iv);
            for (int r = 0; r < 33; ++r) if (r != rk && !A[r][c].is_zero()) {
                FP3 f = A[r][c];
                for (int j = c; j < 49; ++j) A[r][j] = sub(A[r][j], mul(f, A[rk][j]));
            }
            pv.push_back(c); isp[c] = true; ++rk;
        }
        if (rk != 17) { res.smooth_on_Z = false; res.fail_surface = static_cast<int>(si); res.fail_kind = 3; return res; }
        for (int fc = 0; fc < 49; ++fc) {
            if (isp[fc]) continue;
            std::array<FP3, 49> dual{};
            dual[fc] = {1, 0, 0};
            for (int ri = 0; ri < rk; ++ri) dual[pv[ri]] = neg(A[ri][fc]);
            std::array<int, 462> r0{}, r1{}, r2{};
            for (int mi = 0; mi < 462; ++mi) {
                FP3 acc{};
                for (int gg = 0; gg < 49; ++gg) if (!dual[gg].is_zero()) acc = add(acc, mul(dual[gg], ev[gg][mi]));
                r0[mi] = acc.c0; r1[mi] = acc.c1; r2[mi] = acc.c2;
            }
            rr.insert(r0);
            if (S.orbit_size == 3) { rr.insert(r1); rr.insert(r2); }
        }
    }
    res.nb_rk = rr.rk;
    return res;
}

// ---------------------------------------------------------------------------------------------
// Incidence helpers (ported from the seed builder).
// ---------------------------------------------------------------------------------------------
// Ruling line of S: family 0 is {t fixed}: span(a V0 + b V2, a V1 + b V3); family 1 is {u fixed}.
inline void ruling_line(const QuadSurf& S, int fam, FP3 a, FP3 b, Vec6& P0, Vec6& P1) {
    for (int k = 0; k < 6; ++k) {
        if (fam == 0) {
            P0[k] = add(mul(a, S.V[0][k]), mul(b, S.V[2][k]));
            P1[k] = add(mul(a, S.V[1][k]), mul(b, S.V[3][k]));
        } else {
            P0[k] = add(mul(a, S.V[0][k]), mul(b, S.V[1][k]));
            P1[k] = add(mul(a, S.V[2][k]), mul(b, S.V[3][k]));
        }
    }
}
// Parameter id in 0..13 over P^1(F_13): 13 means (0:1).
inline void ruling_line13(const QuadSurf& S, int fam, int pid, Vec6& P0, Vec6& P1) {
    if (pid == 13) ruling_line(S, fam, {0, 0, 0}, {1, 0, 0}, P0, P1);
    else ruling_line(S, fam, {1, 0, 0}, FP3::k(pid), P0, P1);
}
// Parameter id in 0..2197 over P^1(F_{13^3}): 2197 means (0:1).
inline void ruling_line3(const QuadSurf& S, int fam, int pid, Vec6& P0, Vec6& P1) {
    if (pid == 2197) ruling_line(S, fam, {0, 0, 0}, {1, 0, 0}, P0, P1);
    else ruling_line(S, fam, {1, 0, 0}, FP3::from_id(pid), P0, P1);
}

inline FP3 eval_q2(const QuadSurf& S, const Vec6& X) {
    FP3 q{};
    for (int qi = 0; qi < 21; ++qi) if (!S.q2[qi].is_zero()) {
        const auto& m = M2()[qi];
        FP3 pr = S.q2[qi];
        for (int k = 0; k < 6; ++k) for (int e = 0; e < m[k]; ++e) pr = mul(pr, X[k]);
        q = add(q, pr);
    }
    return q;
}
inline bool pt_on_surf(const QuadSurf& S, const Vec6& X) {
    for (int i = 0; i < 2; ++i) {
        FP3 s{};
        for (int k = 0; k < 6; ++k) s = add(s, mul(S.L[i][k], X[k]));
        if (!s.is_zero()) return false;
    }
    return eval_q2(S, X).is_zero();
}

// Quadric through two skew lines span(W0,W1), span(W2,W3) with coefficient vector m on
// (z0 z2, z0 z3, z1 z2, z1 z3); smooth iff m1 m2 - m0 m3 != 0.
inline QuadSurf quad_from_two_lines(const std::array<Vec6, 4>& W, const std::array<FP3, 4>& m, int orb) {
    FP3 det = sub(mul(m[2], m[1]), mul(m[3], m[0]));
    if (det.is_zero()) return QuadSurf{};
    FP3 idet = inv(det);
    std::array<Vec6, 4> Vp{};
    Vp[0] = W[0];
    for (int k = 0; k < 6; ++k) Vp[1][k] = neg(W[1][k]);
    for (int k = 0; k < 6; ++k) {
        Vp[2][k] = mul(idet, sub(mul(m[1], W[2][k]), mul(m[0], W[3][k])));
        Vp[3][k] = mul(idet, sub(mul(m[2], W[3][k]), mul(m[3], W[2][k])));
    }
    return make_quadsurf(Vp, orb);
}

// Intersection of surface Sc with the P^3 spanned by W (as z-coordinates on W). Returns the number of
// F_{13^3}-rational points (0..2) or -1 if W meets Lambda_c in more than a line or the line lies on Sc.
inline int intersect_surf_with_p3(const QuadSurf& Sc, const std::array<Vec6, 4>& W, std::array<std::array<FP3, 4>, 2>& out_z) {
    FP3 A[2][4]{};
    for (int i = 0; i < 2; ++i)
        for (int r = 0; r < 4; ++r)
            for (int k = 0; k < 6; ++k) A[i][r] = add(A[i][r], mul(Sc.L[i][k], W[r][k]));
    int rk = 0, pivs[2]{-1, -1};
    for (int c = 0; c < 4 && rk < 2; ++c) {
        int piv = -1;
        for (int r = rk; r < 2; ++r) if (!A[r][c].is_zero()) { piv = r; break; }
        if (piv < 0) continue;
        for (int j = c; j < 4; ++j) std::swap(A[rk][j], A[piv][j]);
        FP3 iv = inv(A[rk][c]);
        for (int j = c; j < 4; ++j) A[rk][j] = mul(A[rk][j], iv);
        for (int r = 0; r < 2; ++r) if (r != rk && !A[r][c].is_zero()) {
            FP3 f = A[r][c];
            for (int j = c; j < 4; ++j) A[r][j] = sub(A[r][j], mul(f, A[rk][j]));
        }
        pivs[rk++] = c;
    }
    if (rk != 2) return -1;
    std::array<FP3, 4> B0{}, B1{};
    int bi = 0;
    for (int fc = 0; fc < 4; ++fc) {
        if (fc == pivs[0] || fc == pivs[1]) continue;
        auto& B = (bi == 0) ? B0 : B1;
        B[fc] = {1, 0, 0};
        for (int ri = 0; ri < 2; ++ri) B[pivs[ri]] = neg(A[ri][fc]);
        ++bi;
    }
    Vec6 X0{}, X1{}, Xs{};
    for (int r = 0; r < 4; ++r)
        for (int k = 0; k < 6; ++k) { X0[k] = add(X0[k], mul(B0[r], W[r][k])); X1[k] = add(X1[k], mul(B1[r], W[r][k])); }
    for (int k = 0; k < 6; ++k) Xs[k] = add(X0[k], X1[k]);
    FP3 c00 = eval_q2(Sc, X0), c11 = eval_q2(Sc, X1), c01 = sub(eval_q2(Sc, Xs), add(c00, c11));
    if (c00.is_zero() && c01.is_zero() && c11.is_zero()) return -1;
    int np = 0;
    if (c11.is_zero()) {
        out_z[np++] = B1;
        if (!c01.is_zero()) {
            FP3 beta = neg(mul(c00, inv(c01)));
            for (int r = 0; r < 4; ++r) out_z[np][r] = add(B0[r], mul(beta, B1[r]));
            ++np;
        }
    } else {
        FP3 disc = sub(mul(c01, c01), mul(FP3::k(4), mul(c00, c11)));
        int sid = fp3_sqrt_id(disc);
        if (sid >= 0) {
            FP3 sd = FP3::from_id(sid), i2c = inv(add(c11, c11));
            for (int r = 0; r < 4; ++r) out_z[np][r] = add(B0[r], mul(mul(sub(sd, c01), i2c), B1[r]));
            ++np;
            if (!sd.is_zero()) {
                FP3 b2 = mul(neg(add(sd, c01)), i2c);
                for (int r = 0; r < 4; ++r) out_z[np][r] = add(B0[r], mul(b2, B1[r]));
                ++np;
            }
        }
    }
    return np;
}

// Points of the line span(P0,P1) that lie on So (appended to out).
inline void line_surf_pts(const Vec6& P0, const Vec6& P1, const QuadSurf& So, std::vector<Vec6>& out) {
    FP3 a00{}, a01{}, a10{}, a11{};
    for (int k = 0; k < 6; ++k) {
        a00 = add(a00, mul(So.L[0][k], P0[k])); a01 = add(a01, mul(So.L[0][k], P1[k]));
        a10 = add(a10, mul(So.L[1][k], P0[k])); a11 = add(a11, mul(So.L[1][k], P1[k]));
    }
    FP3 det = sub(mul(a00, a11), mul(a01, a10));
    if (!det.is_zero()) return;
    if (a00.is_zero() && a01.is_zero() && a10.is_zero() && a11.is_zero()) {
        Vec6 Ps{};
        for (int k = 0; k < 6; ++k) Ps[k] = add(P0[k], P1[k]);
        FP3 c00 = eval_q2(So, P0), c11 = eval_q2(So, P1), c01 = sub(eval_q2(So, Ps), add(c00, c11));
        if (c00.is_zero() && c01.is_zero() && c11.is_zero()) { out.push_back(P0); out.push_back(P1); return; }
        if (c11.is_zero()) {
            out.push_back(P1);
            if (!c01.is_zero()) {
                FP3 beta = neg(mul(c00, inv(c01)));
                Vec6 X{}; for (int k = 0; k < 6; ++k) X[k] = add(P0[k], mul(beta, P1[k]));
                out.push_back(X);
            }
        } else {
            FP3 disc = sub(mul(c01, c01), mul(FP3::k(4), mul(c00, c11)));
            int sid = fp3_sqrt_id(disc);
            if (sid >= 0) {
                FP3 sd = FP3::from_id(sid), i2c = inv(add(c11, c11));
                FP3 b1 = mul(sub(sd, c01), i2c);
                Vec6 X1{}; for (int k = 0; k < 6; ++k) X1[k] = add(P0[k], mul(b1, P1[k]));
                out.push_back(X1);
                if (!sd.is_zero()) {
                    FP3 b2 = mul(neg(add(sd, c01)), i2c);
                    Vec6 X2{}; for (int k = 0; k < 6; ++k) X2[k] = add(P0[k], mul(b2, P1[k]));
                    out.push_back(X2);
                }
            }
        }
        return;
    }
    FP3 alpha{}, beta{};
    if (!a00.is_zero() || !a01.is_zero()) { alpha = a01; beta = neg(a00); }
    else { alpha = a11; beta = neg(a10); }
    if (!add(mul(a00, alpha), mul(a01, beta)).is_zero()) return;
    if (!add(mul(a10, alpha), mul(a11, beta)).is_zero()) return;
    Vec6 X{};
    for (int k = 0; k < 6; ++k) X[k] = add(mul(alpha, P0[k]), mul(beta, P1[k]));
    if (pt_on_surf(So, X)) out.push_back(X);
}

// Append a basis of the affine tangent space T_X S (3-dim cone) to rows.
inline void add_tangent_cone(const QuadSurf& S, const Vec6& X, std::vector<Vec6>& rows) {
    std::array<Vec6, 3> C{};
    C[0] = S.L[0]; C[1] = S.L[1];
    for (int qi = 0; qi < 21; ++qi) if (!S.q2[qi].is_zero()) {
        const auto& m = M2()[qi];
        for (int k = 0; k < 6; ++k) if (m[k] > 0) {
            FP3 pr = mul(S.q2[qi], FP3::k(m[k]));
            for (int j = 0; j < 6; ++j) { int e = m[j] - (j == k ? 1 : 0); if (e) pr = mul(pr, X[j]); }
            C[2][k] = add(C[2][k], pr);
        }
    }
    int rk = 0, pivs[3]{-1, -1, -1};
    bool isp[6]{};
    for (int c = 0; c < 6 && rk < 3; ++c) {
        int piv = -1;
        for (int r = rk; r < 3; ++r) if (!C[r][c].is_zero()) { piv = r; break; }
        if (piv < 0) continue;
        std::swap(C[rk], C[piv]);
        FP3 iv = inv(C[rk][c]);
        for (int j = c; j < 6; ++j) C[rk][j] = mul(C[rk][j], iv);
        for (int r = 0; r < 3; ++r) if (r != rk && !C[r][c].is_zero()) {
            FP3 f = C[r][c];
            for (int j = c; j < 6; ++j) C[r][j] = sub(C[r][j], mul(f, C[rk][j]));
        }
        pivs[rk] = c; isp[c] = true; ++rk;
    }
    for (int fc = 0; fc < 6; ++fc) if (!isp[fc]) {
        Vec6 v{}; v[fc] = {1, 0, 0};
        for (int r = 0; r < rk; ++r) v[pivs[r]] = neg(C[r][fc]);
        rows.push_back(v);
    }
}
inline int span_rank(std::vector<Vec6> rows) {
    int rk = 0, nr = static_cast<int>(rows.size());
    for (int c = 0; c < 6 && rk < nr; ++c) {
        int piv = -1;
        for (int r = rk; r < nr; ++r) if (!rows[r][c].is_zero()) { piv = r; break; }
        if (piv < 0) continue;
        std::swap(rows[rk], rows[piv]);
        FP3 iv = inv(rows[rk][c]);
        for (int j = c; j < 6; ++j) rows[rk][j] = mul(rows[rk][j], iv);
        for (int r = rk + 1; r < nr; ++r) if (!rows[r][c].is_zero()) {
            FP3 f = rows[r][c];
            for (int j = c; j < 6; ++j) rows[r][j] = sub(rows[r][j], mul(f, rows[rk][j]));
        }
        ++rk;
    }
    return rk;
}

// Rank of [A.L; B.L] (4 linear forms): 4 means Lambda_A + Lambda_B = P^5 (they meet in a line).
inline int p3_pair_rank(const QuadSurf& A, const QuadSurf& B) {
    std::vector<Vec6> rows = {A.L[0], A.L[1], B.L[0], B.L[1]};
    return span_rank(rows);
}

// Kernel vector of three 4-vectors (generalized cross product), normalized; false if rank < 3.
inline bool cross4(const std::array<FP3, 4>& a, const std::array<FP3, 4>& b, const std::array<FP3, 4>& c, std::array<FP3, 4>& out) {
    auto det3 = [&](int i, int j, int k) {
        FP3 t0 = mul(a[i], sub(mul(b[j], c[k]), mul(b[k], c[j])));
        FP3 t1 = mul(a[j], sub(mul(b[k], c[i]), mul(b[i], c[k])));
        FP3 t2 = mul(a[k], sub(mul(b[i], c[j]), mul(b[j], c[i])));
        return add(t0, add(t1, t2));
    };
    out[0] = det3(1, 2, 3); out[1] = neg(det3(0, 2, 3)); out[2] = det3(0, 1, 3); out[3] = neg(det3(0, 1, 2));
    for (int i = 0; i < 4; ++i) if (!out[i].is_zero()) {
        FP3 iv = inv(out[i]);
        for (int j = i; j < 4; ++j) out[j] = mul(out[j], iv);
        return true;
    }
    return false;
}
inline std::array<FP3, 4> bilin_u(const std::array<FP3, 4>& z) {
    std::array<FP3, 4> u = {mul(z[0], z[2]), mul(z[0], z[3]), mul(z[1], z[2]), mul(z[1], z[3])};
    for (int i = 0; i < 4; ++i) if (!u[i].is_zero()) {
        FP3 iv = inv(u[i]);
        for (int j = i; j < 4; ++j) u[j] = mul(u[j], iv);
        break;
    }
    return u;
}
inline bool off_both_lines(const std::array<FP3, 4>& z) {
    return !(z[0].is_zero() && z[1].is_zero()) && !(z[2].is_zero() && z[3].is_zero());
}

// Canonical key of a surface (Lambda in RREF + q2 reduced mod Lambda and made monic) for dedup.
struct SurfKey {
    std::array<Vec6, 2> L;
    std::array<FP3, 21> q;
    bool operator<(const SurfKey& o) const { return L != o.L ? L < o.L : q < o.q; }
    bool operator==(const SurfKey& o) const { return L == o.L && q == o.q; }
};
inline SurfKey surf_key(const QuadSurf& S) {
    SurfKey K{S.L, S.q2};
    int pivs[2]{-1, -1};
    for (int r = 0; r < 2; ++r) for (int c = 0; c < 6; ++c) if (!S.L[r][c].is_zero()) { pivs[r] = c; break; }
    for (int pass = 0; pass < 2; ++pass)
        for (int r = 0; r < 2; ++r) {
            int p = pivs[r];
            std::array<FP3, 21> nq{};
            for (int qi = 0; qi < 21; ++qi) if (!K.q[qi].is_zero()) {
                Mon m = M2()[qi];
                FP3 cf = K.q[qi];
                if (m[p] == 0) nq[qi] = add(nq[qi], cf);
                else if (m[p] == 1) {
                    int other = -1;
                    for (int k = 0; k < 6; ++k) if (k != p && m[k] == 1) other = k;
                    for (int j = 0; j < 6; ++j) if (j != p && !S.L[r][j].is_zero()) {
                        Mon nm{}; nm[other] += 1; nm[j] += 1;
                        int id = mon_index(nm);
                        nq[id] = sub(nq[id], mul(cf, S.L[r][j]));
                    }
                } else {
                    for (int j = 0; j < 6; ++j) if (j != p && !S.L[r][j].is_zero())
                        for (int k = 0; k < 6; ++k) if (k != p && !S.L[r][k].is_zero()) {
                            Mon nm{}; nm[j] += 1; nm[k] += 1;
                            int id = mon_index(nm);
                            nq[id] = add(nq[id], mul(cf, mul(S.L[r][j], S.L[r][k])));
                        }
                }
            }
            K.q = nq;
        }
    for (int qi = 0; qi < 21; ++qi) if (!K.q[qi].is_zero()) {
        FP3 iv = inv(K.q[qi]);
        for (int j = qi; j < 21; ++j) K.q[j] = mul(K.q[j], iv);
        break;
    }
    return K;
}

}  // namespace h41
