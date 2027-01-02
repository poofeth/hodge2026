// recover426.hpp
// Blind recovery of split (1,1,2) quadric surfaces on X = V(F) from lines of X.
//  * All F_13-lines of X: at each F_13-point v, directions w in P(T_v X / v) = P^3(F_13) with
//    Q_v(w) = 0 (second fundamental form) and F(v + lambda w) = 0 for lambda = 1..4 (with the first three
//    Taylor coefficients zero, four values force the remaining four coefficients to vanish).
//  * A surface S containing a line l is found from three further lines m_i of X through distinct points
//    p_i of l that lie in one P^3 Lambda together with l: the quadrics of Lambda through l, m_1, m_2, m_3
//    form a 1-dimensional space (9 independent conditions). The candidate is kept only if F lies in the
//    ideal (L1, L2, q) (exact division), which proves S subset X.
#pragma once

#include "ff13.hpp"
#include "kl426.hpp"
#include "quadsurf.hpp"

#include <functional>

namespace h41 {

struct LineRec { Vec6 p, d; };   // the line span(p, d)

// Projective normalization: first nonzero coordinate 1.
inline Vec6 normalize6(Vec6 x) {
    for (int k = 0; k < 6; ++k) if (!x[k].is_zero()) { FP3 iv = inv(x[k]); for (int j = k; j < 6; ++j) x[j] = mul(x[j], iv); break; }
    return x;
}

// All F_13-lines of X through the F_13-point v.
inline std::vector<Vec6> f13_lines_at(const std::vector<Term>& terms, const Vec6& v) {
    std::vector<Vec6> out;
    // gradient and Hessian at v (values in F_13)
    Vec6 grad{};
    FP3 H[6][6]{};
    for (const auto& t : terms) {
        for (int i = 0; i < 6; ++i) if (t.m[i] > 0) {
            FP3 pr = FP3::k(t.c * t.m[i]);
            for (int k = 0; k < 6; ++k) { int e = t.m[k] - (k == i); for (int q = 0; q < e; ++q) pr = mul(pr, v[k]); }
            grad[i] = add(grad[i], pr);
            for (int j = i; j < 6; ++j) {
                int mi = t.m[i], mj = t.m[j];
                int coef = (i == j) ? mi * (mi - 1) : mi * mj;
                if (!coef || (i == j && mi < 2) || (i != j && mj < 1)) continue;
                FP3 h = FP3::k(t.c * coef);
                for (int k = 0; k < 6; ++k) { int e = t.m[k] - (k == i) - (k == j); for (int q = 0; q < e; ++q) h = mul(h, v[k]); }
                H[i][j] = add(H[i][j], h);
            }
        }
    }
    for (int i = 0; i < 6; ++i) for (int j = 0; j < i; ++j) H[i][j] = H[j][i];
    int piv = -1, cv = -1;
    for (int k = 0; k < 6; ++k) if (!grad[k].is_zero()) { piv = k; break; }
    if (piv < 0) return out;
    for (int k = 0; k < 6; ++k) if (k != piv && !v[k].is_zero()) { cv = k; break; }
    if (cv < 0) return out;
    int idx[4], ni = 0;
    for (int k = 0; k < 6; ++k) if (k != piv && k != cv) idx[ni++] = k;
    Vec6 E[4]{};
    FP3 ig = inv(grad[piv]);
    for (int a = 0; a < 4; ++a) { E[a][idx[a]] = {1, 0, 0}; E[a][piv] = neg(mul(grad[idx[a]], ig)); }
    FP3 Qm[4][4];
    for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) {
        FP3 acc{};
        for (int i = 0; i < 6; ++i) if (!E[a][i].is_zero()) for (int j = 0; j < 6; ++j) if (!E[b][j].is_zero()) acc = add(acc, mul(E[a][i], mul(H[i][j], E[b][j])));
        Qm[a][b] = acc;
    }
    // enumerate P^3(F_13)
    auto test = [&](const std::array<int, 4>& y) {
        FP3 q{};
        for (int a = 0; a < 4; ++a) if (y[a]) for (int b = 0; b < 4; ++b) if (y[b]) q = add(q, scale(Qm[a][b], y[a] * y[b]));
        if (!q.is_zero()) return;
        Vec6 w{};
        for (int a = 0; a < 4; ++a) if (y[a]) for (int k = 0; k < 6; ++k) w[k] = add(w[k], scale(E[a][k], y[a]));
        for (int lam = 1; lam <= 4; ++lam) {
            Vec6 x;
            for (int k = 0; k < 6; ++k) x[k] = add(v[k], scale(w[k], lam));
            if (!eval_terms3(terms, x).is_zero()) return;
        }
        out.push_back(w);
    };
    for (int a = 0; a < 13; ++a) for (int b = 0; b < 13; ++b) for (int c = 0; c < 13; ++c) test({1, a, b, c});
    for (int b = 0; b < 13; ++b) for (int c = 0; c < 13; ++c) test({0, 1, b, c});
    for (int c = 0; c < 13; ++c) test({0, 0, 1, c});
    test({0, 0, 0, 1});
    return out;
}

// Rank of a list of 6-vectors over F_{13^3}.
inline int rank6(const std::vector<Vec6>& rows) { return span_rank(rows); }

// Coordinates of x in the basis B (4 vectors spanning Lambda); returns false if x not in span.
inline bool coords4(const std::array<Vec6, 4>& B, const Vec6& x, std::array<FP3, 4>& z) {
    // solve sum z_r B_r = x: 6 equations, 4 unknowns
    FP3 A[6][5];
    for (int k = 0; k < 6; ++k) { for (int r = 0; r < 4; ++r) A[k][r] = B[r][k]; A[k][4] = x[k]; }
    int rk = 0, pc[4] = {-1, -1, -1, -1};
    for (int c = 0; c < 4 && rk < 6; ++c) {
        int piv = -1;
        for (int r = rk; r < 6; ++r) if (!A[r][c].is_zero()) { piv = r; break; }
        if (piv < 0) continue;
        for (int j = 0; j < 5; ++j) std::swap(A[rk][j], A[piv][j]);
        FP3 iv = inv(A[rk][c]);
        for (int j = 0; j < 5; ++j) A[rk][j] = mul(A[rk][j], iv);
        for (int r = 0; r < 6; ++r) if (r != rk && !A[r][c].is_zero()) { FP3 f = A[r][c]; for (int j = 0; j < 5; ++j) A[r][j] = sub(A[r][j], mul(f, A[rk][j])); }
        pc[rk++] = c;
    }
    if (rk < 4) return false;
    for (int r = 4; r < 6; ++r) if (!A[r][4].is_zero()) return false;
    for (int r = 0; r < 4; ++r) z[pc[r]] = A[r][4];
    return true;
}

// Given a line l = span(A, Bv) of X and lines m_i = span(p_i, d_i) of X through points p_i of l, return
// all quadric surfaces (as QuadSurf with L and q2 set, orbit_size 1 or 3) that contain l and at least
// three of the m_i, verified by exact division of F.
inline void surfaces_through_line(const Sextic& F, const Vec6& A, const Vec6& Bv, const std::vector<LineRec>& ms,
                                  std::vector<QuadSurf>& out, std::set<SurfKey>& seen) {
    int n = static_cast<int>(ms.size());
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            if (normalize6(ms[i].p) == normalize6(ms[j].p)) continue;
            std::array<Vec6, 4> B = {A, Bv, ms[i].d, ms[j].d};
            std::vector<Vec6> rows(B.begin(), B.end());
            if (rank6(rows) < 4) continue;
            // points on lines inside Lambda
            std::vector<std::array<FP3, 4>> zp;
            auto addpt = [&](const Vec6& x) { std::array<FP3, 4> z; if (coords4(B, x, z)) zp.push_back(z); return true; };
            Vec6 AB; for (int k = 0; k < 6; ++k) AB[k] = add(A[k], Bv[k]);
            addpt(A); addpt(Bv); addpt(AB);
            int nl = 0;
            for (int t = 0; t < n; ++t) {
                std::array<FP3, 4> zz;
                if (!coords4(B, ms[t].d, zz)) continue;
                // m_t must not lie in the plane span(l, m_i) etc.: skip lines through the same point as another used
                Vec6 x1, x2;
                for (int k = 0; k < 6; ++k) { x1[k] = add(ms[t].p[k], ms[t].d[k]); x2[k] = add(ms[t].p[k], scale(ms[t].d[k], 2)); }
                addpt(ms[t].p); addpt(x1); addpt(x2);
                ++nl;
            }
            if (nl < 3) continue;
            // quadric coefficients on monomials z_a z_b (a <= b): 10 unknowns
            std::vector<std::array<FP3, 10>> eqs;
            for (const auto& z : zp) {
                std::array<FP3, 10> r{};
                int c = 0;
                for (int a = 0; a < 4; ++a) for (int b = a; b < 4; ++b) r[c++] = mul(z[a], z[b]);
                eqs.push_back(r);
            }
            int ne = static_cast<int>(eqs.size()), rk = 0;
            int pc[10];
            bool isp[10] = {false};
            for (int c = 0; c < 10 && rk < ne; ++c) {
                int piv = -1;
                for (int r = rk; r < ne; ++r) if (!eqs[r][c].is_zero()) { piv = r; break; }
                if (piv < 0) continue;
                std::swap(eqs[rk], eqs[piv]);
                FP3 iv = inv(eqs[rk][c]);
                for (int jj = 0; jj < 10; ++jj) eqs[rk][jj] = mul(eqs[rk][jj], iv);
                for (int r = 0; r < ne; ++r) if (r != rk && !eqs[r][c].is_zero()) { FP3 f = eqs[r][c]; for (int jj = 0; jj < 10; ++jj) eqs[r][jj] = sub(eqs[r][jj], mul(f, eqs[rk][jj])); }
                pc[rk] = c; isp[c] = true; ++rk;
            }
            if (rk != 9) continue;
            int fc = -1;
            for (int c = 0; c < 10; ++c) if (!isp[c]) fc = c;
            std::array<FP3, 10> qc{};
            qc[fc] = {1, 0, 0};
            for (int r = 0; r < rk; ++r) qc[pc[r]] = neg(eqs[r][fc]);
            // Express q in x-coordinates: z = dual coordinates of B (zf[b](B_a) = delta_ab).
            QuadSurf Lam = make_quadsurf(B, 1);
            if (!Lam.valid) continue;
            // dual coordinates: recompute as in make_quadsurf
            std::array<std::array<FP3, 10>, 4> aug{};
            for (int r = 0; r < 4; ++r) { for (int c = 0; c < 6; ++c) aug[r][c] = B[r][c]; aug[r][6 + r] = {1, 0, 0}; }
            int rr = 0; std::array<int, 4> pv{};
            for (int c = 0; c < 6 && rr < 4; ++c) {
                int piv = -1;
                for (int r = rr; r < 4; ++r) if (!aug[r][c].is_zero()) { piv = r; break; }
                if (piv < 0) continue;
                std::swap(aug[rr], aug[piv]);
                FP3 iv = inv(aug[rr][c]);
                for (int jj = c; jj < 10; ++jj) aug[rr][jj] = mul(aug[rr][jj], iv);
                for (int r = 0; r < 4; ++r) if (r != rr && !aug[r][c].is_zero()) { FP3 f = aug[r][c]; for (int jj = c; jj < 10; ++jj) aug[r][jj] = sub(aug[r][jj], mul(f, aug[rr][jj])); }
                pv[rr++] = c;
            }
            std::array<Vec6, 4> zf{};
            for (int b = 0; b < 4; ++b) for (int r = 0; r < 4; ++r) zf[b][pv[r]] = aug[r][6 + b];
            QuadSurf S{};
            S.L = Lam.L;
            int c = 0;
            for (int a = 0; a < 4; ++a) for (int b = a; b < 4; ++b, ++c) {
                if (qc[c].is_zero()) continue;
                for (int x = 0; x < 6; ++x) for (int y = x; y < 6; ++y) {
                    Mon m{}; m[x] += 1; m[y] += 1;
                    FP3 pr = (x == y) ? mul(zf[a][x], zf[b][x]) : add(mul(zf[a][x], zf[b][y]), mul(zf[a][y], zf[b][x]));
                    int id = mon_index(m);
                    S.q2[id] = add(S.q2[id], mul(qc[c], pr));
                }
            }
            S.orbit_size = 1;
            for (const auto& row : S.L) for (const auto& x : row) if (!x.is_f13()) S.orbit_size = 3;
            for (const auto& x : S.q2) if (!x.is_f13()) S.orbit_size = 3;
            S.valid = true;
            SurfKey K = surf_key(S);
            if (seen.count(K)) continue;
            // smoothness of the quadric: rank 4 on Lambda (10 coefficient symmetric form)
            FP3 Qs[4][4];
            c = 0;
            for (int a = 0; a < 4; ++a) for (int b = a; b < 4; ++b, ++c) { if (a == b) Qs[a][a] = add(qc[c], qc[c]); else { Qs[a][b] = qc[c]; Qs[b][a] = qc[c]; } }
            std::vector<Vec6> qrows;
            for (int a = 0; a < 4; ++a) { Vec6 r{}; for (int b = 0; b < 4; ++b) r[b] = Qs[a][b]; qrows.push_back(r); }
            if (rank6(qrows) < 4) continue;
            SurfDecomp D = decompose(F, S);
            if (!D.ok) continue;
            // Parametrization from the two skew lines m_i, m_j of one ruling family.
            std::array<Vec6, 4> W = {ms[i].p, ms[i].d, ms[j].p, ms[j].d};
            auto qv = [&](int a, int b) { Vec6 x; for (int k = 0; k < 6; ++k) x[k] = add(W[a][k], W[b][k]); return eval_q2(S, x); };
            std::array<FP3, 4> mm = {qv(0, 2), qv(0, 3), qv(1, 2), qv(1, 3)};
            QuadSurf Sp = quad_from_two_lines(W, mm, S.orbit_size);
            if (!Sp.valid || !(surf_key(Sp) == K)) continue;
            seen.insert(K);
            out.push_back(Sp);
        }
}

}  // namespace h41
