// kl426.hpp
// Homogeneous polynomials over F_{13^3} (dense on monomials(d)), exact division
// F = L1 Q1 + L2 Q2 + q G4 along a (1,1,2) quadric surface, the 4x4 Koszul matrix factorization
// (and its 12x12 Weil restriction to F_13), the Jacobian determinant class
// det d(L1, L2, q, Q1, Q2, G4)/dx in S_12, and the residue functional of S/(L1,L2,q,Q1,Q2,G4) in
// degree 12 computed on a 13x13 grid of P^1 x P^1.
#pragma once

#include "ff13.hpp"
#include "quadsurf.hpp"

namespace h41 {

struct HPoly {
    int d = 0;
    std::vector<FP3> c;   // indexed by monomials(d)
    HPoly() = default;
    explicit HPoly(int deg) : d(deg), c(mons()[deg].size()) {}
    bool is_zero() const { for (const auto& x : c) if (!x.is_zero()) return false; return true; }
};
inline HPoly hp_mul(const HPoly& A, const HPoly& B) {
    HPoly R(A.d + B.d);
    const auto& MA = mons()[A.d];
    const auto& MB = mons()[B.d];
    for (size_t i = 0; i < A.c.size(); ++i) if (!A.c[i].is_zero())
        for (size_t j = 0; j < B.c.size(); ++j) if (!B.c[j].is_zero()) {
            int id = mon_index(mon_mul(MA[i], MB[j]));
            R.c[id] = add(R.c[id], mul(A.c[i], B.c[j]));
        }
    return R;
}
inline void hp_addto(HPoly& A, const HPoly& B, FP3 s = {1, 0, 0}) {
    if (A.c.empty()) { A = HPoly(B.d); }
    if (A.d != B.d) throw std::runtime_error("degree mismatch in hp_addto");
    for (size_t i = 0; i < A.c.size(); ++i) if (!B.c[i].is_zero()) A.c[i] = add(A.c[i], mul(s, B.c[i]));
}
inline HPoly hp_deriv(const HPoly& A, int k) {
    if (A.d == 0) return HPoly(0);
    HPoly R(A.d - 1);
    const auto& M = mons()[A.d];
    for (size_t i = 0; i < A.c.size(); ++i) if (!A.c[i].is_zero() && M[i][k] > 0) {
        Mon m = M[i]; m[k] -= 1;
        int id = mon_index(m);
        R.c[id] = add(R.c[id], scale(A.c[i], M[i][k]));
    }
    return R;
}
inline FP3 hp_eval(const HPoly& A, const Vec6& x) {
    auto vals = mon_values(x, A.d);
    FP3 s{};
    for (size_t i = 0; i < A.c.size(); ++i) if (!A.c[i].is_zero()) s = add(s, mul(A.c[i], vals[i]));
    return s;
}
inline HPoly hp_from_sextic(const Sextic& F) { HPoly P(6); for (int i = 0; i < 462; ++i) P.c[i] = FP3::k(F[i]); return P; }
inline HPoly hp_linear(const Vec6& L) { HPoly P(1); for (int k = 0; k < 6; ++k) P.c[mon_index(Mon{k == 0, k == 1, k == 2, k == 3, k == 4, k == 5})] = L[k]; return P; }
inline HPoly hp_quadric(const std::array<FP3, 21>& q) { HPoly P(2); for (int i = 0; i < 21; ++i) P.c[i] = q[i]; return P; }

struct SurfDecomp {
    bool ok = false;
    HPoly L1, L2, q, Q1, Q2, G4;
    std::string why;
};

// Exact division of F by (L1, L2, q): peel off the two pivot variables of the RREF linear forms, then
// divide the remainder (a polynomial in the 4 free variables) by q reduced modulo (L1, L2).
inline SurfDecomp decompose(const Sextic& F, const QuadSurf& S) {
    SurfDecomp D;
    SurfKey K = surf_key(S);     // q reduced mod L, first nonzero coefficient 1
    int piv[2] = {-1, -1};
    for (int r = 0; r < 2; ++r) for (int c = 0; c < 6; ++c) if (!K.L[r][c].is_zero()) { piv[r] = c; break; }
    if (piv[0] < 0 || piv[1] < 0) { D.why = "bad L"; return D; }
    const auto& M6 = mons()[6];
    const auto& M5 = mons()[5];
    const auto& M2v = mons()[2];
    std::vector<FP3> R(462);
    for (int i = 0; i < 462; ++i) R[i] = FP3::k(F[i]);
    HPoly Q1(5), Q2(5), G4(4);
    for (int r = 0; r < 2; ++r) {
        HPoly& Qr = (r == 0) ? Q1 : Q2;
        int p = piv[r];
        for (int dd = 6; dd >= 1; --dd)
            for (int i = 0; i < 462; ++i) {
                if (M6[i][p] != dd || R[i].is_zero()) continue;
                FP3 cf = R[i];
                Mon m5 = M6[i]; m5[p] -= 1;
                int i5 = mon_index(m5);
                Qr.c[i5] = add(Qr.c[i5], cf);
                for (int c = 0; c < 6; ++c) if (!K.L[r][c].is_zero()) {
                    Mon m6 = m5; m6[c] += 1;
                    int id = mon_index(m6);
                    R[id] = sub(R[id], mul(cf, K.L[r][c]));
                }
            }
    }
    (void)M5;
    int lead = -1;
    for (int i = 0; i < 21; ++i) if (!K.q[i].is_zero()) { lead = i; break; }
    if (lead < 0) { D.why = "q vanishes mod L"; return D; }
    Mon mq = M2v[lead];
    FP3 iq = inv(K.q[lead]);
    for (int i = 0; i < 462; ++i) {
        if (R[i].is_zero()) continue;
        Mon mg{};
        for (int k = 0; k < 6; ++k) { if (M6[i][k] < mq[k]) { D.why = "nonzero remainder"; return D; } mg[k] = M6[i][k] - mq[k]; }
        FP3 fac = mul(R[i], iq);
        int ig = mon_index(mg);
        G4.c[ig] = add(G4.c[ig], fac);
        for (int j = lead; j < 21; ++j) if (!K.q[j].is_zero()) {
            int id = mon_index(mon_mul(mg, M2v[j]));
            R[id] = sub(R[id], mul(fac, K.q[j]));
        }
    }
    for (int i = 0; i < 462; ++i) if (!R[i].is_zero()) { D.why = "nonzero remainder"; return D; }
    D.L1 = hp_linear(K.L[0]); D.L2 = hp_linear(K.L[1]); D.q = hp_quadric(K.q);
    D.Q1 = Q1; D.Q2 = Q2; D.G4 = G4;
    // Exact identity check F == L1 Q1 + L2 Q2 + q G4.
    HPoly chk(6);
    hp_addto(chk, hp_mul(D.L1, Q1)); hp_addto(chk, hp_mul(D.L2, Q2)); hp_addto(chk, hp_mul(D.q, G4));
    HPoly Fp = hp_from_sextic(F);
    for (int i = 0; i < 462; ++i) if (chk.c[i] != Fp.c[i]) { D.why = "identity check failed"; return D; }
    D.ok = true;
    return D;
}

// 4x4 Koszul factorization: A = [[0,f1,f2,f3],[f1,0,g3,-g2],[f2,-g3,0,g1],[f3,g2,-g1,0]],
//                           B = [[0,g1,g2,g3],[g1,0,-f3,f2],[g2,f3,0,-f1],[g3,-f2,f1,0]].
struct Entry { int which; int sign; };   // which: 0 none, 1..3 f_i, 4..6 g_i
inline void koszul_pattern(std::array<std::array<Entry, 4>, 4>& A, std::array<std::array<Entry, 4>, 4>& B) {
    A = {{{{{0, 0}, {1, 1}, {2, 1}, {3, 1}}}, {{{1, 1}, {0, 0}, {6, 1}, {5, -1}}}, {{{2, 1}, {6, -1}, {0, 0}, {4, 1}}}, {{{3, 1}, {5, 1}, {4, -1}, {0, 0}}}}};
    B = {{{{{0, 0}, {4, 1}, {5, 1}, {6, 1}}}, {{{4, 1}, {0, 0}, {3, -1}, {2, 1}}}, {{{5, 1}, {3, 1}, {0, 0}, {1, -1}}}, {{{6, 1}, {2, -1}, {1, 1}, {0, 0}}}}};
}

// Verify A B = B A = F I_4 over F_{13^3}[x] exactly. Optionally corrupt one coefficient (planted fault).
inline bool verify_koszul4(const Sextic& F, const SurfDecomp& D, bool corrupt = false) {
    std::array<std::array<Entry, 4>, 4> A, B;
    koszul_pattern(A, B);
    const HPoly* src[7] = {nullptr, &D.L1, &D.L2, &D.q, &D.Q1, &D.Q2, &D.G4};
    auto ent = [&](const Entry& e) { HPoly p = *src[e.which]; if (e.sign < 0) for (auto& x : p.c) x = neg(x); return p; };
    HPoly Fp = hp_from_sextic(F);
    for (int pass = 0; pass < 2; ++pass)
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                HPoly acc;
                int accd = -1;
                for (int k = 0; k < 4; ++k) {
                    const Entry& e1 = pass == 0 ? A[i][k] : B[i][k];
                    const Entry& e2 = pass == 0 ? B[k][j] : A[k][j];
                    if (!e1.which || !e2.which) continue;
                    HPoly x = ent(e1), y = ent(e2);
                    if (corrupt && pass == 0 && i == 1 && k == 2) { x.c[0] = add(x.c[0], {1, 0, 0}); }
                    HPoly pr = hp_mul(x, y);
                    if (accd < 0) { acc = pr; accd = pr.d; } else hp_addto(acc, pr);
                }
                if (i == j) {
                    if (accd != 6) return false;
                    for (int t = 0; t < 462; ++t) if (acc.c[t] != Fp.c[t]) return false;
                } else if (accd >= 0 && !acc.is_zero()) return false;
            }
    return true;
}

// 12x12 Weil restriction over F_13: an F_{13^3} entry c0 + c1 t + c2 t^2 becomes the 3x3 matrix of
// multiplication by it on the basis (1, t, t^2) with t^3 = 2: [[c0, 2c2, 2c1], [c1, c0, 2c2], [c2, c1, c0]].
// Verifies A12 B12 = B12 A12 = F I_12 over F_13[x].
inline bool verify_weil12(const Sextic& F, const SurfDecomp& D, bool corrupt = false) {
    std::array<std::array<Entry, 4>, 4> A, B;
    koszul_pattern(A, B);
    const HPoly* src[7] = {nullptr, &D.L1, &D.L2, &D.q, &D.Q1, &D.Q2, &D.G4};
    // Build 12x12 matrices of F_13 polynomials (stored as HPoly with c1 = c2 = 0).
    auto weil = [&](const std::array<std::array<Entry, 4>, 4>& Pat, bool is_A) {
        std::vector<std::vector<HPoly>> W(12, std::vector<HPoly>(12));
        std::vector<std::vector<int>> dg(12, std::vector<int>(12, -1));
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) {
            const Entry& e = Pat[i][j];
            if (!e.which) continue;
            const HPoly& p = *src[e.which];
            for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) {
                HPoly h(p.d);
                for (size_t t = 0; t < p.c.size(); ++t) {
                    FP3 v = p.c[t];
                    int blk[3][3] = {{v.c0, 2 * v.c2 % 13, 2 * v.c1 % 13}, {v.c1, v.c0, 2 * v.c2 % 13}, {v.c2, v.c1, v.c0}};
                    int x = blk[r][c];
                    if (e.sign < 0) x = md(-x);
                    h.c[t] = FP3::k(x);
                }
                if (corrupt && is_A && i == 0 && j == 1 && r == 0 && c == 0) h.c[0] = add(h.c[0], {1, 0, 0});
                W[3 * i + r][3 * j + c] = h;
                dg[3 * i + r][3 * j + c] = p.d;
            }
        }
        return std::make_pair(W, dg);
    };
    auto [WA, dA] = weil(A, true);
    auto [WB, dB] = weil(B, false);
    HPoly Fp = hp_from_sextic(F);
    for (int pass = 0; pass < 2; ++pass)
        for (int i = 0; i < 12; ++i)
            for (int j = 0; j < 12; ++j) {
                HPoly acc; int accd = -1;
                for (int k = 0; k < 12; ++k) {
                    const auto& X = pass == 0 ? WA : WB;
                    const auto& Y = pass == 0 ? WB : WA;
                    const auto& dx = pass == 0 ? dA : dB;
                    const auto& dy = pass == 0 ? dB : dA;
                    if (dx[i][k] < 0 || dy[k][j] < 0) continue;
                    HPoly pr = hp_mul(X[i][k], Y[k][j]);
                    if (accd < 0) { acc = pr; accd = pr.d; } else hp_addto(acc, pr);
                }
                if (i == j) {
                    if (accd != 6) return false;
                    for (int t = 0; t < 462; ++t) if (acc.c[t] != Fp.c[t]) return false;
                } else if (accd >= 0 && !acc.is_zero()) return false;
            }
    return true;
}

// det of the 6x6 Jacobian matrix with rows grad(L1), grad(L2), grad(q), grad(Q1), grad(Q2), grad(G4).
inline HPoly jacobian_det(const SurfDecomp& D) {
    std::array<std::array<HPoly, 6>, 6> J;
    const HPoly* rows[6] = {&D.L1, &D.L2, &D.q, &D.Q1, &D.Q2, &D.G4};
    for (int r = 0; r < 6; ++r) for (int k = 0; k < 6; ++k) J[r][k] = hp_deriv(*rows[r], k);
    // Laplace expansion along rows 0,1 (constants) and then rows (2,5) x (3,4) of the 4x4 minor.
    HPoly det(12);
    for (int c0 = 0; c0 < 6; ++c0)
        for (int c1 = c0 + 1; c1 < 6; ++c1) {
            FP3 mL = sub(mul(J[0][c0].c[0], J[1][c1].c[0]), mul(J[0][c1].c[0], J[1][c0].c[0]));
            if (mL.is_zero()) continue;
            int rem[4], nr = 0;
            for (int c = 0; c < 6; ++c) if (c != c0 && c != c1) rem[nr++] = c;
            FP3 sL = ((c0 + c1 + 1) & 1) ? neg(mL) : mL;
            // 4x4 determinant of rows 2..5 on columns rem via permutations.
            HPoly sub4(12);
            int perm[4] = {0, 1, 2, 3};
            do {
                int inv_cnt = 0;
                for (int a = 0; a < 4; ++a) for (int b = a + 1; b < 4; ++b) if (perm[a] > perm[b]) ++inv_cnt;
                HPoly t = hp_mul(hp_mul(J[2][rem[perm[0]]], J[3][rem[perm[1]]]), hp_mul(J[4][rem[perm[2]]], J[5][rem[perm[3]]]));
                hp_addto(sub4, t, (inv_cnt & 1) ? FP3{12, 0, 0} : FP3{1, 0, 0});
            } while (std::next_permutation(perm, perm + 4));
            hp_addto(det, sub4, sL);
        }
    return det;
}

// Numeric supertrace STr of the antisymmetrized product of the six partial derivatives of the 8x8
// odd operator Q = [[0, A], [B, 0]] at a point x, i.e. sum_sigma sgn(sigma) STr(d_{s1}Q ... d_{s6}Q).
inline FP3 koszul_supertrace6(const SurfDecomp& D, const Vec6& x) {
    std::array<std::array<Entry, 4>, 4> A, B;
    koszul_pattern(A, B);
    const HPoly* src[7] = {nullptr, &D.L1, &D.L2, &D.q, &D.Q1, &D.Q2, &D.G4};
    // dQ_k at x as 8x8 matrices.
    std::array<std::array<std::array<FP3, 8>, 8>, 6> dQ{};
    for (int k = 0; k < 6; ++k)
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) {
            if (A[i][j].which) { FP3 v = hp_eval(hp_deriv(*src[A[i][j].which], k), x); dQ[k][i][4 + j] = A[i][j].sign < 0 ? neg(v) : v; }
            if (B[i][j].which) { FP3 v = hp_eval(hp_deriv(*src[B[i][j].which], k), x); dQ[k][4 + i][j] = B[i][j].sign < 0 ? neg(v) : v; }
        }
    int perm[6] = {0, 1, 2, 3, 4, 5};
    FP3 total{};
    do {
        int inv_cnt = 0;
        for (int a = 0; a < 6; ++a) for (int b = a + 1; b < 6; ++b) if (perm[a] > perm[b]) ++inv_cnt;
        std::array<std::array<FP3, 8>, 8> M = dQ[perm[0]];
        for (int s = 1; s < 6; ++s) {
            std::array<std::array<FP3, 8>, 8> N{};
            for (int i = 0; i < 8; ++i) for (int k = 0; k < 8; ++k) if (!M[i][k].is_zero())
                for (int j = 0; j < 8; ++j) if (!dQ[perm[s]][k][j].is_zero()) N[i][j] = add(N[i][j], mul(M[i][k], dQ[perm[s]][k][j]));
            M = N;
        }
        FP3 str{};
        for (int i = 0; i < 4; ++i) str = add(str, M[i][i]);
        for (int i = 4; i < 8; ++i) str = sub(str, M[i][i]);
        total = (inv_cnt & 1) ? sub(total, str) : add(total, str);
    } while (std::next_permutation(perm, perm + 6));
    return total;
}

// Residue functional of the Artinian complete intersection S/(L1, L2, q, Q1, Q2, G4) in its socle degree
// 12, as weights c_g on the 13x13 grid points pt_g of S: phi(h) = sum_g c_g h(pt_g) for h in S_12.
// It is the unique (up to scale) functional on H^0(O_S(12)) killing Q1|S*H^0(O(7)), Q2|S*H^0(O(7)),
// G4|S*H^0(O(8)). Returns false if the annihilator is not exactly 1-dimensional.
struct Residue { bool ok = false; std::vector<Vec6> pts; std::vector<FP3> c; int nullity = -1; };
inline Residue residue_functional(const QuadSurf& S, const SurfDecomp& D) {
    Residue R;
    const int n = 13;
    std::vector<FP3> sv, tv, uv, vv;
    for (int a = 0; a < n; ++a) { FP3 s, t; p1_grid(a, n, s, t); sv.push_back(s); tv.push_back(t); }
    uv = sv; vv = tv;
    std::vector<FP3> q1v, q2v, g4v;
    for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) {
        Vec6 pt = surf_point(S, sv[a], tv[a], uv[b], vv[b]);
        R.pts.push_back(pt);
        q1v.push_back(hp_eval(D.Q1, pt)); q2v.push_back(hp_eval(D.Q2, pt)); g4v.push_back(hp_eval(D.G4, pt));
    }
    // rows: constraints sum_g c_g * f(g) * mono(g) = 0
    std::vector<std::vector<FP3>> rows;
    auto bimono = [&](int g, int d1, int e1, int d2, int e2) {
        int a = g / n, b = g % n;
        FP3 r{1, 0, 0};
        for (int i = 0; i < d1; ++i) r = mul(r, sv[a]);
        for (int i = 0; i < e1; ++i) r = mul(r, tv[a]);
        for (int i = 0; i < d2; ++i) r = mul(r, uv[b]);
        for (int i = 0; i < e2; ++i) r = mul(r, vv[b]);
        return r;
    };
    for (int which = 0; which < 3; ++which) {
        int dd = which < 2 ? 7 : 8;
        const auto& fv = which == 0 ? q1v : (which == 1 ? q2v : g4v);
        for (int i = 0; i <= dd; ++i) for (int j = 0; j <= dd; ++j) {
            std::vector<FP3> r(n * n);
            for (int g = 0; g < n * n; ++g) r[g] = mul(fv[g], bimono(g, i, dd - i, j, dd - j));
            rows.push_back(r);
        }
    }
    // Null space of rows (209 x 169) over F_{13^3}.
    int nc = n * n, nr = static_cast<int>(rows.size());
    int rk = 0;
    std::vector<int> pivc;
    std::vector<bool> isp(nc, false);
    for (int c = 0; c < nc && rk < nr; ++c) {
        int piv = -1;
        for (int r = rk; r < nr; ++r) if (!rows[r][c].is_zero()) { piv = r; break; }
        if (piv < 0) continue;
        std::swap(rows[rk], rows[piv]);
        FP3 iv = inv(rows[rk][c]);
        for (int j = c; j < nc; ++j) rows[rk][j] = mul(rows[rk][j], iv);
        for (int r = 0; r < nr; ++r) if (r != rk && !rows[r][c].is_zero()) {
            FP3 f = rows[r][c];
            for (int j = c; j < nc; ++j) rows[r][j] = sub(rows[r][j], mul(f, rows[rk][j]));
        }
        pivc.push_back(c); isp[c] = true; ++rk;
    }
    R.nullity = nc - rk;
    if (R.nullity != 1) return R;
    int fc = -1;
    for (int c = 0; c < nc; ++c) if (!isp[c]) fc = c;
    R.c.assign(nc, FP3{});
    R.c[fc] = {1, 0, 0};
    for (int r = 0; r < rk; ++r) R.c[pivc[r]] = neg(rows[r][fc]);
    R.ok = true;
    return R;
}

}  // namespace h41
