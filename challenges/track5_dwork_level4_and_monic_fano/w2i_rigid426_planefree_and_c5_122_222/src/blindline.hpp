// blindline.hpp
// F_{13^3} line finder and (1,1,2) quadric-surface reconstruction for the blind solver.
// The geometric routines below are ported from the Wave 2g seed blind_quadric_426_solver.cpp
// (sections 3 to 5) with only a compatibility shim onto the package field API; their search logic
// is unchanged. Any surface they return is independently re-verified by the caller (49-point
// containment check plus exact division and matrix factorization checks).
#pragma once
#include "ff13.hpp"

#include <set>

namespace seedport {
using h41::FP3;
using Monom = std::array<int, 6>;
inline FP3 fp3_add(FP3 a, FP3 b) { return h41::add(a, b); }
inline FP3 fp3_sub(FP3 a, FP3 b) { return h41::sub(a, b); }
inline FP3 fp3_neg(FP3 a) { return h41::neg(a); }
inline FP3 fp3_mul(FP3 a, FP3 b) { return h41::mul(a, b); }
inline FP3 fp3_scale(FP3 a, int s) { return h41::scale(a, s); }
inline FP3 fp3_frob(FP3 a, int k = 1) { return h41::frob(a, k); }
inline FP3 fp3_inv(FP3 a) { return a.is_zero() ? FP3{0, 0, 0} : h41::inv(a); }
static constexpr int INV13[13] = {0, 1, 7, 9, 10, 8, 11, 2, 5, 3, 4, 6, 12};
struct SqrtTab3 { int operator[](int id) const { return h41::fp3_sqrt_id(FP3::from_id(id)); } };
static const SqrtTab3 SQRT_TAB3{};
inline std::vector<Monom> gen_monoms(int d) { return h41::monomials(d); }

struct UPoly3 {
    int deg = -1;
    std::array<FP3, 13> c{};
    void trim() { while (deg >= 0 && c[deg].is_zero()) --deg; }
};

UPoly3 upoly3_make_monic(UPoly3 p) {
    p.trim();
    if (p.deg < 0) return p;
    FP3 inv = fp3_inv(p.c[p.deg]);
    for (int i = 0; i <= p.deg; ++i) p.c[i] = fp3_mul(p.c[i], inv);
    return p;
}

UPoly3 upoly3_mod(UPoly3 a, const UPoly3& b) {
    a.trim();
    if (b.deg < 0) return a;
    FP3 inv_lead = fp3_inv(b.c[b.deg]);
    while (a.deg >= b.deg && a.deg >= 0) {
        int shift = a.deg - b.deg;
        FP3 factor = fp3_mul(a.c[a.deg], inv_lead);
        a.c[a.deg] = {0, 0, 0};
        for (int i = 0; i < b.deg; ++i)
            if (!b.c[i].is_zero()) a.c[i + shift] = fp3_sub(a.c[i + shift], fp3_mul(factor, b.c[i]));
        a.trim();
    }
    return a;
}

UPoly3 upoly3_mul_mod(const UPoly3& a, const UPoly3& b, const UPoly3& modp) {
    if (a.deg < 0 || b.deg < 0) return UPoly3{};
    UPoly3 prod; prod.deg = a.deg + b.deg;
    for (int i = 0; i <= a.deg; ++i) if (!a.c[i].is_zero())
        for (int j = 0; j <= b.deg; ++j) if (!b.c[j].is_zero())
            prod.c[i + j] = fp3_add(prod.c[i + j], fp3_mul(a.c[i], b.c[j]));
    return upoly3_mod(prod, modp);
}

UPoly3 upoly3_gcd(UPoly3 a, UPoly3 b) {
    a.trim(); b.trim();
    while (b.deg >= 0) { UPoly3 r = upoly3_mod(a, b); a = b; b = r; }
    return upoly3_make_monic(a);
}

UPoly3 upoly3_pow_mod(UPoly3 base, int exp, const UPoly3& modp) {
    UPoly3 res; res.deg = 0; res.c[0] = {1, 0, 0};
    res = upoly3_mod(res, modp);
    while (exp > 0) {
        if (exp & 1) res = upoly3_mul_mod(res, base, modp);
        base = upoly3_mul_mod(base, base, modp);
        exp >>= 1;
    }
    return res;
}

void factor_split_roots3(const UPoly3& f, std::vector<FP3>& roots, int seed_idx = 0) {
    if (f.deg <= 0) return;
    if (f.deg == 1) { roots.push_back(fp3_neg(fp3_mul(f.c[0], fp3_inv(f.c[1])))); return; }
    if (f.deg == 2) {
        FP3 b = fp3_mul(f.c[1], fp3_inv(f.c[2])), c = fp3_mul(f.c[0], fp3_inv(f.c[2]));
        FP3 disc = fp3_sub(fp3_mul(b, b), fp3_scale(c, 4));
        int sid = SQRT_TAB3[disc.id()];
        if (sid >= 0) {
            FP3 s = FP3::from_id(sid), inv2 = {7, 0, 0};
            roots.push_back(fp3_mul(fp3_sub(s, b), inv2));
            if (!s.is_zero()) roots.push_back(fp3_mul(fp3_neg(fp3_add(s, b)), inv2));
        }
        return;
    }
    for (int id = seed_idx + 1; id < 2197; ++id) {
        UPoly3 lin; lin.deg = 1; lin.c[1] = {1, 0, 0}; lin.c[0] = FP3::from_id(id);
        UPoly3 pw = upoly3_pow_mod(lin, 1098, f);
        pw.c[0] = fp3_sub(pw.c[0], {1, 0, 0}); pw.trim();
        if (pw.deg < 0) continue;
        UPoly3 g = upoly3_gcd(f, pw);
        if (g.deg > 0 && g.deg < f.deg) {
            UPoly3 q, rem = f; q.deg = f.deg - g.deg;
            FP3 inv_gl = fp3_inv(g.c[g.deg]);
            while (rem.deg >= g.deg) {
                int sh = rem.deg - g.deg;
                FP3 fac = fp3_mul(rem.c[rem.deg], inv_gl);
                q.c[sh] = fac; rem.c[rem.deg] = {0, 0, 0};
                for (int i = 0; i < g.deg; ++i) rem.c[i + sh] = fp3_sub(rem.c[i + sh], fp3_mul(fac, g.c[i]));
                rem.trim();
            }
            q.trim();
            factor_split_roots3(g, roots, id);
            factor_split_roots3(q, roots, id);
            return;
        }
    }
}

void find_fp3_roots_deg6(UPoly3 g, std::vector<FP3>& roots) {
    roots.clear();
    g.trim();
    if (g.deg <= 0) return;
    if (g.c[0].is_zero()) {
        roots.push_back({0, 0, 0});
        int sh = 0; while (sh <= g.deg && g.c[sh].is_zero()) ++sh;
        UPoly3 g2; g2.deg = g.deg - sh;
        for (int i = 0; i <= g2.deg; ++i) g2.c[i] = g.c[i + sh];
        g = g2;
    }
    if (g.deg <= 0) return;
    if (g.deg <= 2) { factor_split_roots3(g, roots, 0); return; }
    g = upoly3_make_monic(g);
    UPoly3 xpoly; xpoly.deg = 1; xpoly.c[1] = {1, 0, 0};
    UPoly3 xp = upoly3_pow_mod(xpoly, 2197, g);
    if (xp.deg < 1) xp.deg = 1;
    xp.c[1] = fp3_sub(xp.c[1], {1, 0, 0}); xp.trim();
    UPoly3 h = (xp.deg < 0) ? g : upoly3_gcd(g, xp);
    if (h.deg > 0) factor_split_roots3(h, roots, 0);
}

struct FTerm { Monom m; int c; };

FP3 eval_F_fp3(const std::vector<FTerm>& terms, const std::array<FP3, 6>& pt) {
    FP3 pw[6][7];
    for (int k = 0; k < 6; ++k) {
        pw[k][0] = {1, 0, 0};
        for (int e = 1; e <= 6; ++e) pw[k][e] = fp3_mul(pw[k][e - 1], pt[k]);
    }
    int s0 = 0, s1 = 0, s2 = 0;
    for (const auto& t : terms) {
        FP3 pr = pw[0][t.m[0]];
        for (int k = 1; k < 6; ++k) if (t.m[k]) pr = fp3_mul(pr, pw[k][t.m[k]]);
        s0 += t.c * pr.c0; s1 += t.c * pr.c1; s2 += t.c * pr.c2;
    }
    return {s0 % 13, s1 % 13, s2 % 13};
}

int eval_F_f13(const std::vector<FTerm>& terms, const std::array<int, 6>& pt) {
    int pw[6][7];
    for (int k = 0; k < 6; ++k) {
        pw[k][0] = 1;
        for (int e = 1; e <= 6; ++e) pw[k][e] = (pw[k][e - 1] * pt[k]) % 13;
    }
    int s = 0;
    for (const auto& t : terms) {
        int pr = pw[0][t.m[0]];
        for (int k = 1; k < 6; ++k) if (t.m[k]) pr = (pr * pw[k][t.m[k]]) % 13;
        s += t.c * pr;
    }
    return s % 13;
}

using PlaneEq3 = std::array<std::array<FP3, 6>, 3>;
static constexpr int INV2_13 = 7;
static constexpr int C2_TAB[7] = {0, 0, 1, 3, 6, 10, 2};

struct PointDerivs3 {
    std::array<FP3, 6> grad{};
    FP3 H2[6][6]{};
};

void compute_grad_hess3(const std::vector<FTerm>& terms, const std::array<FP3, 6>& pt, PointDerivs3& out) {
    FP3 pw[6][7];
    for (int k = 0; k < 6; ++k) {
        pw[k][0] = {1, 0, 0};
        for (int e = 1; e <= 6; ++e) pw[k][e] = fp3_mul(pw[k][e - 1], pt[k]);
    }
    int g0[6]{}, g1[6]{}, g2[6]{}, h0[6][6]{}, h1[6][6]{}, h2[6][6]{};
    for (const auto& t : terms) {
        FP3 pre[7], suf[7];
        pre[0] = {1, 0, 0};
        for (int k = 0; k < 6; ++k) pre[k + 1] = t.m[k] ? fp3_mul(pre[k], pw[k][t.m[k]]) : pre[k];
        suf[6] = {1, 0, 0};
        for (int k = 5; k >= 0; --k) suf[k] = t.m[k] ? fp3_mul(suf[k + 1], pw[k][t.m[k]]) : suf[k + 1];
        for (int i = 0; i < 6; ++i) {
            int mi = t.m[i]; if (!mi) continue;
            FP3 rest_i = fp3_mul(pre[i], suf[i + 1]);
            FP3 gi = fp3_mul(rest_i, pw[i][mi - 1]);
            int cm = (t.c * mi) % 13;
            g0[i] += cm * gi.c0; g1[i] += cm * gi.c1; g2[i] += cm * gi.c2;
            if (mi >= 2) {
                FP3 hii = fp3_mul(rest_i, pw[i][mi - 2]);
                int cii = (t.c * C2_TAB[mi]) % 13;
                h0[i][i] += cii * hii.c0; h1[i][i] += cii * hii.c1; h2[i][i] += cii * hii.c2;
            }
            FP3 mid = fp3_mul(pre[i], pw[i][mi - 1]);
            for (int j = i + 1; j < 6; ++j) {
                int mj = t.m[j];
                if (mj) {
                    FP3 hij = fp3_mul(mid, fp3_mul(pw[j][mj - 1], suf[j + 1]));
                    int cij = (t.c * mi * mj * INV2_13) % 13;
                    h0[i][j] += cij * hij.c0; h1[i][j] += cij * hij.c1; h2[i][j] += cij * hij.c2;
                    mid = fp3_mul(mid, pw[j][mj]);
                }
            }
        }
    }
    for (int i = 0; i < 6; ++i) {
        out.grad[i] = {g0[i] % 13, g1[i] % 13, g2[i] % 13};
        out.H2[i][i] = {h0[i][i] % 13, h1[i][i] % 13, h2[i][i] % 13};
        for (int j = i + 1; j < 6; ++j) {
            out.H2[i][j] = {h0[i][j] % 13, h1[i][j] % 13, h2[i][j] % 13};
            out.H2[j][i] = out.H2[i][j];
        }
    }
}

bool verify_plane_on_F3(const std::vector<FTerm>& terms, const std::array<FP3, 6>& v0,
                        const std::array<FP3, 6>& v1, const std::array<FP3, 6>& v2) {
    for (int a = 0; a <= 6; ++a)
        for (int b = 0; b <= 6 - a; ++b) {
            std::array<FP3, 6> pt;
            if (a == 0 && b == 0) pt = v2;
            else for (int k = 0; k < 6; ++k) pt[k] = fp3_add(v0[k], fp3_add(fp3_scale(v1[k], a), fp3_scale(v2[k], b)));
            if (!eval_F_fp3(terms, pt).is_zero()) return false;
        }
    return true;
}

bool rref_3x6_fp3(PlaneEq3& L) {
    int rk = 0;
    for (int c = 0; c < 6 && rk < 3; ++c) {
        int piv = -1;
        for (int r = rk; r < 3; ++r) if (!L[r][c].is_zero()) { piv = r; break; }
        if (piv == -1) continue;
        std::swap(L[rk], L[piv]);
        FP3 inv = fp3_inv(L[rk][c]);
        for (int j = c; j < 6; ++j) L[rk][j] = fp3_mul(L[rk][j], inv);
        for (int r = 0; r < 3; ++r) if (r != rk && !L[r][c].is_zero()) {
            FP3 f = L[r][c];
            for (int j = c; j < 6; ++j) L[r][j] = fp3_sub(L[r][j], fp3_mul(f, L[rk][j]));
        }
        ++rk;
    }
    return rk == 3;
}

PlaneEq3 plane_from_3pts(const std::array<FP3, 6>& v0, const std::array<FP3, 6>& v1, const std::array<FP3, 6>& v2) {
    std::array<std::array<FP3, 6>, 3> V = {v0, v1, v2};
    int rk = 0; std::array<int, 3> pivs{};
    for (int c = 0; c < 6 && rk < 3; ++c) {
        int piv = -1;
        for (int r = rk; r < 3; ++r) if (!V[r][c].is_zero()) { piv = r; break; }
        if (piv == -1) continue;
        std::swap(V[rk], V[piv]);
        FP3 inv = fp3_inv(V[rk][c]);
        for (int j = c; j < 6; ++j) V[rk][j] = fp3_mul(V[rk][j], inv);
        for (int r = 0; r < 3; ++r) if (r != rk && !V[r][c].is_zero()) {
            FP3 f = V[r][c];
            for (int j = c; j < 6; ++j) V[r][j] = fp3_sub(V[r][j], fp3_mul(f, V[rk][j]));
        }
        pivs[rk++] = c;
    }
    PlaneEq3 L{};
    if (rk < 3) return L;
    int fi = 0;
    for (int fc = 0; fc < 6; ++fc) {
        if (fc == pivs[0] || fc == pivs[1] || fc == pivs[2]) continue;
        L[fi][fc] = {1, 0, 0};
        for (int r = 0; r < 3; ++r) L[fi][pivs[r]] = fp3_neg(V[r][fc]);
        ++fi;
    }
    rref_3x6_fp3(L);
    return L;
}

UPoly3 interp_deg6_fp3(const FP3 y[7]) {
    FP3 diff[7];
    for (int i = 0; i < 7; ++i) diff[i] = y[i];
    FP3 newton[7]; newton[0] = diff[0];
    for (int step = 1; step <= 6; ++step) {
        for (int i = 0; i <= 6 - step; ++i) diff[i] = fp3_sub(diff[i + 1], diff[i]);
        newton[step] = diff[0];
    }
    UPoly3 res; res.deg = 6;
    UPoly3 basis; basis.deg = 0; basis.c[0] = {1, 0, 0};
    int fact = 1;
    for (int k = 0; k <= 6; ++k) {
        if (k > 0) fact = (fact * k) % 13;
        FP3 coeff = fp3_scale(newton[k], INV13[fact]);
        if (!coeff.is_zero())
            for (int d = 0; d <= basis.deg; ++d) res.c[d] = fp3_add(res.c[d], fp3_mul(coeff, basis.c[d]));
        if (k < 6) {
            UPoly3 nxt; nxt.deg = basis.deg + 1;
            int neg_k = (13 - k) % 13;
            for (int d = 0; d <= basis.deg; ++d) {
                nxt.c[d + 1] = fp3_add(nxt.c[d + 1], basis.c[d]);
                nxt.c[d] = fp3_add(nxt.c[d], fp3_scale(basis.c[d], neg_k));
            }
            basis = nxt;
        }
    }
    res.trim();
    return res;
}

struct QuadSurf3 {
    std::array<std::array<FP3, 6>, 2> L{}; // 2x6 RREF over F_{13^3}
    std::array<FP3, 21> q2{};              // reduced mod (L[0], L[1]) and monic in first nonzero M2 entry!
    int orbit_size = 1;
    bool operator<(const QuadSurf3& o) const {
        if (L != o.L) return L < o.L;
        return q2 < o.q2;
    }
    bool operator<=(const QuadSurf3& o) const { return !(o < *this); }
    bool operator==(const QuadSurf3& o) const { return L == o.L && q2 == o.q2; }
};

static std::vector<Monom> M2_GLOB, M4_GLOB, M5_GLOB, M6_GLOB, M12_GLOB;
static std::map<Monom, int> IDX2_GLOB, IDX4_GLOB, IDX5_GLOB, IDX6_GLOB;

void init_global_monoms() {
    M2_GLOB = gen_monoms(2);
    M4_GLOB = gen_monoms(4);
    M5_GLOB = gen_monoms(5);
    M6_GLOB = gen_monoms(6);
    for (int i = 0; i < 21; ++i) IDX2_GLOB[M2_GLOB[i]] = i;
    for (int i = 0; i < 126; ++i) IDX4_GLOB[M4_GLOB[i]] = i;
    for (int i = 0; i < 252; ++i) IDX5_GLOB[M5_GLOB[i]] = i;
    for (int i = 0; i < 462; ++i) IDX6_GLOB[M6_GLOB[i]] = i;
}

bool canonicalize_quadsurf(QuadSurf3& S) {
    int rk = 0;
    int pivs[2]{-1, -1};
    for (int c = 0; c < 6 && rk < 2; ++c) {
        int piv = -1;
        for (int r = rk; r < 2; ++r) if (!S.L[r][c].is_zero()) { piv = r; break; }
        if (piv == -1) continue;
        std::swap(S.L[rk], S.L[piv]);
        FP3 iv = fp3_inv(S.L[rk][c]);
        for (int j = c; j < 6; ++j) S.L[rk][j] = fp3_mul(S.L[rk][j], iv);
        for (int r = 0; r < 2; ++r) if (r != rk && !S.L[r][c].is_zero()) {
            FP3 f = S.L[r][c];
            for (int j = c; j < 6; ++j) S.L[r][j] = fp3_sub(S.L[r][j], fp3_mul(f, S.L[rk][j]));
        }
        pivs[rk++] = c;
    }
    if (rk < 2) return false;

    // Eliminate pivot variables pivs[0], pivs[1] from q2 using x_{pivs[r]} == -sum_{j != pivs} L[r][j] x_j:
    for (int pass = 0; pass < 2; ++pass) {
        for (int r = 0; r < 2; ++r) {
            int p = pivs[r];
            std::array<FP3, 21> nq{};
            for (int qi = 0; qi < 21; ++qi) if (!S.q2[qi].is_zero()) {
                Monom m = M2_GLOB[qi];
                FP3 cf = S.q2[qi];
                if (m[p] == 0) {
                    nq[qi] = fp3_add(nq[qi], cf);
                } else if (m[p] == 1) {
                    int other = -1;
                    for (int k = 0; k < 6; ++k) if (k != p && m[k] == 1) other = k;
                    for (int j = 0; j < 6; ++j) if (j != p && !S.L[r][j].is_zero()) {
                        Monom nm{}; nm[other] += 1; nm[j] += 1;
                        nq[IDX2_GLOB[nm]] = fp3_sub(nq[IDX2_GLOB[nm]], fp3_mul(cf, S.L[r][j]));
                    }
                } else { // m[p] == 2
                    for (int j = 0; j < 6; ++j) if (j != p && !S.L[r][j].is_zero())
                        for (int k = 0; k < 6; ++k) if (k != p && !S.L[r][k].is_zero()) {
                            Monom nm{}; nm[j] += 1; nm[k] += 1;
                            nq[IDX2_GLOB[nm]] = fp3_add(nq[IDX2_GLOB[nm]], fp3_mul(cf, fp3_mul(S.L[r][j], S.L[r][k])));
                        }
                }
            }
            S.q2 = nq;
        }
    }
    // Check 4x4 symmetric matrix of q2 in the 4 free variables has rank 4 (smooth quadric surface!):
    int frees[4], nf = 0;
    for (int c = 0; c < 6; ++c) if (c != pivs[0] && c != pivs[1]) frees[nf++] = c;
    FP3 M4[4][4]{};
    for (int a = 0; a < 4; ++a)
        for (int b = a; b < 4; ++b) {
            Monom m{}; m[frees[a]] += 1; m[frees[b]] += 1;
            FP3 v = S.q2[IDX2_GLOB[m]];
            if (a == b) M4[a][a] = v;
            else M4[a][b] = M4[b][a] = fp3_scale(v, INV2_13);
        }
    int mrk = 0;
    for (int c = 0; c < 4; ++c) {
        int piv = -1;
        for (int r = mrk; r < 4; ++r) if (!M4[r][c].is_zero()) { piv = r; break; }
        if (piv == -1) continue;
        for (int j = c; j < 4; ++j) std::swap(M4[mrk][j], M4[piv][j]);
        FP3 iv = fp3_inv(M4[mrk][c]);
        for (int j = c; j < 4; ++j) M4[mrk][j] = fp3_mul(M4[mrk][j], iv);
        for (int r = mrk + 1; r < 4; ++r) if (!M4[r][c].is_zero()) {
            FP3 f = M4[r][c];
            for (int j = c; j < 4; ++j) M4[r][j] = fp3_sub(M4[r][j], fp3_mul(f, M4[mrk][j]));
        }
        ++mrk;
    }
    if (mrk < 4) return false;

    for (int qi = 0; qi < 21; ++qi) if (!S.q2[qi].is_zero()) {
        FP3 iv = fp3_inv(S.q2[qi]);
        for (int j = qi; j < 21; ++j) S.q2[j] = fp3_mul(S.q2[j], iv);
        S.orbit_size = 1;
        for (int r = 0; r < 2; ++r) for (int c = 0; c < 6; ++c) if (!S.L[r][c].is_f13()) S.orbit_size = 3;
        for (int j = 0; j < 21; ++j) if (!S.q2[j].is_f13()) S.orbit_size = 3;
        return true;
    }
    return false;
}

QuadSurf3 frob_quadsurf(const QuadSurf3& S, int k) {
    if ((k % 3) == 0) return S;
    QuadSurf3 out = S;
    for (int r = 0; r < 2; ++r) for (int c = 0; c < 6; ++c) out.L[r][c] = fp3_frob(S.L[r][c], k);
    for (int j = 0; j < 21; ++j) out.q2[j] = fp3_frob(S.q2[j], k);
    canonicalize_quadsurf(out);
    return out;
}

// General univariate solver over F_{13^3} (degree <= 28 for the 4x4 Bezout determinant in s).
struct UPolyBig3 {
    int deg = -1;
    std::vector<FP3> c;
    void trim() { while (deg >= 0 && (deg >= static_cast<int>(c.size()) || c[deg].is_zero())) --deg; if (deg >= 0) c.resize(deg + 1); else c.clear(); }
};

UPolyBig3 ub3_make_monic(UPolyBig3 p) {
    p.trim(); if (p.deg < 0) return p;
    FP3 iv = fp3_inv(p.c[p.deg]);
    for (int i = 0; i <= p.deg; ++i) p.c[i] = fp3_mul(p.c[i], iv);
    return p;
}
UPolyBig3 ub3_mod(UPolyBig3 a, const UPolyBig3& b) {
    a.trim(); if (b.deg < 0) return a;
    FP3 iv = fp3_inv(b.c[b.deg]);
    while (a.deg >= b.deg && a.deg >= 0) {
        int sh = a.deg - b.deg;
        FP3 f = fp3_mul(a.c[a.deg], iv);
        a.c[a.deg] = {0, 0, 0};
        for (int i = 0; i < b.deg; ++i) if (!b.c[i].is_zero()) a.c[i + sh] = fp3_sub(a.c[i + sh], fp3_mul(f, b.c[i]));
        a.trim();
    }
    return a;
}
UPolyBig3 ub3_mul_mod(const UPolyBig3& a, const UPolyBig3& b, const UPolyBig3& m) {
    if (a.deg < 0 || b.deg < 0) return {};
    UPolyBig3 pr; pr.deg = a.deg + b.deg; pr.c.assign(pr.deg + 1, {0,0,0});
    for (int i = 0; i <= a.deg; ++i) if (!a.c[i].is_zero())
        for (int j = 0; j <= b.deg; ++j) if (!b.c[j].is_zero())
            pr.c[i + j] = fp3_add(pr.c[i + j], fp3_mul(a.c[i], b.c[j]));
    return ub3_mod(pr, m);
}
UPolyBig3 ub3_gcd(UPolyBig3 a, UPolyBig3 b) {
    a.trim(); b.trim();
    while (b.deg >= 0) { auto r = ub3_mod(a, b); a = std::move(b); b = std::move(r); }
    return ub3_make_monic(std::move(a));
}
UPolyBig3 ub3_pow_mod(UPolyBig3 base, int exp, const UPolyBig3& m) {
    UPolyBig3 res; res.deg = 0; res.c = {{1, 0, 0}}; res = ub3_mod(res, m);
    while (exp > 0) {
        if (exp & 1) res = ub3_mul_mod(res, base, m);
        base = ub3_mul_mod(base, base, m);
        exp >>= 1;
    }
    return res;
}
void ub3_factor_split(const UPolyBig3& f, std::vector<FP3>& roots, int seed = 0) {
    if (f.deg <= 0) return;
    if (f.deg == 1) { roots.push_back(fp3_neg(fp3_mul(f.c[0], fp3_inv(f.c[1])))); return; }
    if (f.deg == 2) {
        FP3 b = fp3_mul(f.c[1], fp3_inv(f.c[2])), c = fp3_mul(f.c[0], fp3_inv(f.c[2]));
        int sid = SQRT_TAB3[fp3_sub(fp3_mul(b, b), fp3_scale(c, 4)).id()];
        if (sid >= 0) {
            FP3 s = FP3::from_id(sid), inv2 = {7, 0, 0};
            roots.push_back(fp3_mul(fp3_sub(s, b), inv2));
            if (!s.is_zero()) roots.push_back(fp3_mul(fp3_neg(fp3_add(s, b)), inv2));
        }
        return;
    }
    for (int id = seed + 1; id < 2197; ++id) {
        UPolyBig3 lin; lin.deg = 1; lin.c = {FP3::from_id(id), {1, 0, 0}};
        auto pw = ub3_pow_mod(lin, 1098, f);
        if (pw.deg < 0) pw.c = {{0,0,0}};
        if (pw.c.empty()) pw.c.push_back({0,0,0});
        pw.c[0] = fp3_sub(pw.c[0], {1, 0, 0}); if (pw.deg < 0) pw.deg = 0; pw.trim();
        if (pw.deg < 0) continue;
        auto g = ub3_gcd(f, pw);
        if (g.deg > 0 && g.deg < f.deg) {
            UPolyBig3 q, rem = f; q.deg = f.deg - g.deg; q.c.assign(q.deg + 1, {0,0,0});
            FP3 iv = fp3_inv(g.c[g.deg]);
            while (rem.deg >= g.deg) {
                int sh = rem.deg - g.deg;
                FP3 fac = fp3_mul(rem.c[rem.deg], iv);
                q.c[sh] = fac; rem.c[rem.deg] = {0,0,0};
                for (int i = 0; i < g.deg; ++i) rem.c[i + sh] = fp3_sub(rem.c[i + sh], fp3_mul(fac, g.c[i]));
                rem.trim();
            }
            q.trim();
            ub3_factor_split(g, roots, id);
            ub3_factor_split(q, roots, id);
            return;
        }
    }
}
void find_fp3_roots_big(UPolyBig3 g, std::vector<FP3>& roots) {
    roots.clear(); g.trim();
    if (g.deg <= 0) return;
    if (g.c[0].is_zero()) {
        roots.push_back({0, 0, 0});
        int sh = 0; while (sh <= g.deg && g.c[sh].is_zero()) ++sh;
        UPolyBig3 g2; g2.deg = g.deg - sh;
        if (g2.deg >= 0) { g2.c.resize(g2.deg + 1); for (int i = 0; i <= g2.deg; ++i) g2.c[i] = g.c[i + sh]; }
        g = std::move(g2);
    }
    if (g.deg <= 0) return;
    if (g.deg <= 2) { ub3_factor_split(g, roots, 0); return; }
    g = ub3_make_monic(std::move(g));
    UPolyBig3 xp; xp.deg = 1; xp.c = {{0,0,0}, {1,0,0}};
    xp = ub3_pow_mod(xp, 2197, g);
    if (xp.deg < 1) { xp.c.resize(2, {0,0,0}); xp.deg = 1; }
    xp.c[1] = fp3_sub(xp.c[1], {1, 0, 0}); xp.trim();
    auto h = (xp.deg < 0) ? g : ub3_gcd(g, xp);
    if (h.deg > 0) ub3_factor_split(h, roots, 0);
}

static constexpr int NVAND = 29;   // det of the 4x4 Bezout matrix = f_4(s) * Res_u(c4, c3): degree <= 4 + 24 = 28
static FP3 VAND_S[NVAND];
static FP3 VAND_INV[NVAND][NVAND];
static FP3 BIV_GRID[5];
static FP3 BIV_INV[5][5];

void init_interp_grids() {
    // 5-point grid in F_13 for bidegree <= 4 extraction:
    for (int i = 0; i < 5; ++i) BIV_GRID[i] = {i, 0, 0};
    FP3 M5[5][10]{};
    for (int r = 0; r < 5; ++r) {
        FP3 p{1, 0, 0};
        for (int c = 0; c < 5; ++c) { M5[r][c] = p; p = fp3_mul(p, BIV_GRID[r]); }
        M5[r][5 + r] = {1, 0, 0};
    }
    for (int c = 0; c < 5; ++c) {
        int piv = c; while (M5[piv][c].is_zero()) ++piv;
        for (int j = 0; j < 10; ++j) std::swap(M5[c][j], M5[piv][j]);
        FP3 iv = fp3_inv(M5[c][c]);
        for (int j = 0; j < 10; ++j) M5[c][j] = fp3_mul(M5[c][j], iv);
        for (int r = 0; r < 5; ++r) if (r != c && !M5[r][c].is_zero()) {
            FP3 f = M5[r][c];
            for (int j = 0; j < 10; ++j) M5[r][j] = fp3_sub(M5[r][j], fp3_mul(f, M5[c][j]));
        }
    }
    for (int r = 0; r < 5; ++r) for (int c = 0; c < 5; ++c) BIV_INV[r][c] = M5[r][5 + c];

    // NVAND-point grid in F_{13^3} (ids 0..NVAND-1) for interpolating det_4(Bezout) in s.
    for (int i = 0; i < NVAND; ++i) VAND_S[i] = FP3::from_id(i);
    static FP3 MV[NVAND][2 * NVAND];
    for (int r = 0; r < NVAND; ++r) {
        FP3 p{1, 0, 0};
        for (int c = 0; c < 2 * NVAND; ++c) MV[r][c] = {0, 0, 0};
        for (int c = 0; c < NVAND; ++c) { MV[r][c] = p; p = fp3_mul(p, VAND_S[r]); }
        MV[r][NVAND + r] = {1, 0, 0};
    }
    for (int c = 0; c < NVAND; ++c) {
        int piv = c; while (MV[piv][c].is_zero()) ++piv;
        for (int j = 0; j < 2 * NVAND; ++j) std::swap(MV[c][j], MV[piv][j]);
        FP3 iv = fp3_inv(MV[c][c]);
        for (int j = 0; j < 2 * NVAND; ++j) MV[c][j] = fp3_mul(MV[c][j], iv);
        for (int r = 0; r < NVAND; ++r) if (r != c && !MV[r][c].is_zero()) {
            FP3 f = MV[r][c];
            for (int j = 0; j < 2 * NVAND; ++j) MV[r][j] = fp3_sub(MV[r][j], fp3_mul(f, MV[c][j]));
        }
    }
    for (int r = 0; r < NVAND; ++r) for (int c = 0; c < NVAND; ++c) VAND_INV[r][c] = MV[r][NVAND + c];
}

FP3 det4_fp3(FP3 M[4][4]) {
    FP3 det{1, 0, 0};
    for (int c = 0; c < 4; ++c) {
        int piv = -1;
        for (int r = c; r < 4; ++r) if (!M[r][c].is_zero()) { piv = r; break; }
        if (piv == -1) return {0, 0, 0};
        if (piv != c) {
            for (int j = c; j < 4; ++j) std::swap(M[c][j], M[piv][j]);
            det = fp3_neg(det);
        }
        det = fp3_mul(det, M[c][c]);
        FP3 iv = fp3_inv(M[c][c]);
        for (int r = c + 1; r < 4; ++r) if (!M[r][c].is_zero()) {
            FP3 fac = fp3_mul(M[r][c], iv);
            for (int j = c + 1; j < 4; ++j) M[r][j] = fp3_sub(M[r][j], fp3_mul(fac, M[c][j]));
        }
    }
    return det;
}

bool is_line_on_F(const std::vector<FTerm>& terms, const std::array<FP3, 6>& v0, const std::array<FP3, 6>& w) {
    for (int t = 1; t <= 6; ++t) {
        std::array<FP3, 6> pt;
        for (int k = 0; k < 6; ++k) pt[k] = fp3_add(v0[k], fp3_scale(w[k], t));
        if (!eval_F_fp3(terms, pt).is_zero()) return false;
    }
    return true;
}

// Find ALL F_{13^3}-lines L = span(v0, w) subset V(F) passing through v0 in V(F)(F_{13^3})!
// If f13_only == true (for fast P^5(F_13) pass on rational surfaces), restricts to F_13-lines first,
// OR find_all_fp3_lines_at_point finds ALL F_{13^3}-lines through v0 in ~0.04 ms!
void find_lines_at_point_fp3(const std::vector<FTerm>& terms, const std::array<FP3, 6>& v0,
                             std::vector<std::array<FP3, 6>>& out_dirs,
                             std::set<PlaneEq3>* check_planes = nullptr) {
    out_dirs.clear();
    PointDerivs3 pd;
    compute_grad_hess3(terms, v0, pd);

    int piv = -1;
    for (int k = 0; k < 6; ++k) if (!pd.grad[k].is_zero()) { piv = k; break; }
    if (piv == -1) return;
    FP3 inv_gp = fp3_inv(pd.grad[piv]);
    int c_v0 = -1;
    for (int k = 0; k < 6; ++k) if (k != piv && !v0[k].is_zero()) { c_v0 = k; break; }
    if (c_v0 == -1) return;

    int idx4[4], ni = 0;
    for (int k = 0; k < 6; ++k) if (k != piv && k != c_v0) idx4[ni++] = k;
    std::array<FP3, 6> E[4]{};
    for (int a = 0; a < 4; ++a) {
        int col = idx4[a];
        E[a][col] = {1, 0, 0};
        E[a][piv] = fp3_neg(fp3_mul(pd.grad[col], inv_gp));
    }

    FP3 Q[4][4], M[4][4], B[4][4]{};
    for (int a = 0; a < 4; ++a) {
        FP3 HEb[6];
        for (int i = 0; i < 6; ++i) {
            FP3 acc{};
            for (int j = 0; j < 6; ++j) if (!E[a][j].is_zero()) acc = fp3_add(acc, fp3_mul(pd.H2[i][j], E[a][j]));
            HEb[i] = acc;
        }
        for (int b = a; b < 4; ++b) {
            FP3 acc{};
            for (int i = 0; i < 6; ++i) if (!E[b][i].is_zero()) acc = fp3_add(acc, fp3_mul(E[b][i], HEb[i]));
            Q[a][b] = Q[b][a] = acc;
        }
    }
    for (int i = 0; i < 4; ++i) { B[i][i] = {1, 0, 0}; for (int j = 0; j < 4; ++j) M[i][j] = Q[i][j]; }
    for (int a = 0; a < 4; ++a) {
        if (M[a][a].is_zero()) {
            int sw = -1;
            for (int b = a + 1; b < 4; ++b) if (!M[b][b].is_zero()) { sw = b; break; }
            if (sw != -1) {
                for (int k = 0; k < 4; ++k) { std::swap(M[a][k], M[sw][k]); std::swap(B[a][k], B[sw][k]); }
                for (int k = 0; k < 4; ++k) std::swap(M[k][a], M[k][sw]);
            } else {
                int nb = -1;
                for (int b = a + 1; b < 4; ++b) if (!M[a][b].is_zero()) { nb = b; break; }
                if (nb == -1) continue;
                for (int k = 0; k < 4; ++k) { M[a][k] = fp3_add(M[a][k], M[nb][k]); B[a][k] = fp3_add(B[a][k], B[nb][k]); }
                for (int k = 0; k < 4; ++k) M[k][a] = fp3_add(M[k][a], M[k][nb]);
            }
        }
        FP3 inv_d = fp3_inv(M[a][a]);
        for (int b = a + 1; b < 4; ++b) {
            if (M[b][a].is_zero()) continue;
            FP3 fac = fp3_mul(M[b][a], inv_d);
            for (int k = 0; k < 4; ++k) { M[b][k] = fp3_sub(M[b][k], fp3_mul(fac, M[a][k])); B[b][k] = fp3_sub(B[b][k], fp3_mul(fac, B[a][k])); }
            for (int k = 0; k < 4; ++k) M[k][b] = fp3_sub(M[k][b], fp3_mul(fac, M[k][a]));
        }
    }

    int nz_idx[4], z_idx[4], nnz = 0, nz = 0;
    for (int a = 0; a < 4; ++a) {
        if (!M[a][a].is_zero()) nz_idx[nnz++] = a;
        else z_idx[nz++] = a;
    }

    auto build_vec6 = [&](const FP3 c4[4]) {
        std::array<FP3, 6> out{};
        for (int a = 0; a < 4; ++a) if (!c4[a].is_zero())
            for (int k = 0; k < 6; ++k) if (!E[a][k].is_zero()) out[k] = fp3_add(out[k], fp3_mul(c4[a], E[a][k]));
        return out;
    };

    auto push_unique_dir = [&](std::array<FP3, 6> w) {
        // Projectively normalize w modulo v0? Note w is already in span(E[0..3]) where w[c_v0] == 0!
        for (int k = 0; k < 6; ++k) if (!w[k].is_zero()) {
            FP3 iv = fp3_inv(w[k]);
            for (int j = k; j < 6; ++j) w[j] = fp3_mul(w[j], iv);
            break;
        }
        for (const auto& ex : out_dirs) if (ex == w) return;
        out_dirs.push_back(w);
    };

    if (nnz == 4) {
        FP3 d0 = M[nz_idx[0]][nz_idx[0]], d1 = M[nz_idx[1]][nz_idx[1]];
        FP3 d2 = M[nz_idx[2]][nz_idx[2]], d3 = M[nz_idx[3]][nz_idx[3]];
        FP3 det = fp3_mul(fp3_mul(d0, d1), fp3_mul(d2, d3));
        if (SQRT_TAB3[det.id()] < 0) return;

        int pair_k = -1, sid_a = -1;
        for (int k = 1; k <= 3; ++k) {
            int s = SQRT_TAB3[fp3_neg(fp3_mul(d0, M[nz_idx[k]][nz_idx[k]])).id()];
            if (s >= 0) { pair_k = k; sid_a = s; break; }
        }
        int rem1 = (pair_k == 1) ? 2 : 1, rem2 = (pair_k == 3) ? 2 : 3;
        FP3 dr1 = M[nz_idx[rem1]][nz_idx[rem1]], dr2 = M[nz_idx[rem2]][nz_idx[rem2]];
        int sid_b = SQRT_TAB3[fp3_neg(fp3_mul(dr1, dr2)).id()];
        if (sid_b < 0) return;

        FP3 alpha = fp3_mul(FP3::from_id(sid_a), fp3_inv(d0));
        FP3 beta = fp3_mul(FP3::from_id(sid_b), fp3_inv(dr1));
        FP3 inv2 = {7, 0, 0};
        FP3 inv_d0 = fp3_inv(d0), inv_dr1 = fp3_inv(dr1);
        FP3 inv_2a = fp3_mul(inv2, fp3_inv(alpha)), inv_2b = fp3_mul(inv2, fp3_inv(beta));

        auto z_to_vec6 = [&](FP3 z0, FP3 z1, FP3 z2, FP3 z3) {
            FP3 y[4]{};
            FP3 z0_d0 = fp3_mul(z0, inv_d0), nz1_dr1 = fp3_neg(fp3_mul(z1, inv_dr1));
            y[nz_idx[0]] = fp3_mul(fp3_add(z0_d0, z3), inv2);
            y[nz_idx[pair_k]] = fp3_mul(fp3_sub(z0_d0, z3), inv_2a);
            y[nz_idx[rem1]] = fp3_mul(fp3_add(nz1_dr1, z2), inv2);
            y[nz_idx[rem2]] = fp3_mul(fp3_sub(nz1_dr1, z2), inv_2b);
            FP3 c4[4]{};
            for (int a = 0; a < 4; ++a) for (int j = 0; j < 4; ++j) c4[j] = fp3_add(c4[j], fp3_mul(y[a], B[a][j]));
            return build_vec6(c4);
        };
        auto Z0 = z_to_vec6({1,0,0}, {0,0,0}, {0,0,0}, {0,0,0}); // z = (1, u, s, s*u) => z0*z3 - z1*z2 == 0!
        auto Z1 = z_to_vec6({0,0,0}, {1,0,0}, {0,0,0}, {0,0,0});
        auto Z2 = z_to_vec6({0,0,0}, {0,0,0}, {1,0,0}, {0,0,0});
        auto Z3 = z_to_vec6({0,0,0}, {0,0,0}, {0,0,0}, {1,0,0});

        if (check_planes) {
            auto test_rf = [&](const std::array<FP3,6>& U0, const std::array<FP3,6>& U1,
                               const std::array<FP3,6>& U2, const std::array<FP3,6>& U3) {
                std::array<FP3,6> p1, p2;
                for (int k = 0; k < 6; ++k) { p1[k] = fp3_add(v0[k], U1[k]); p2[k] = fp3_add(v0[k], fp3_scale(U1[k], 2)); }
                if (eval_F_fp3(terms, p1).is_zero() && eval_F_fp3(terms, p2).is_zero() && verify_plane_on_F3(terms, v0, U1, U3))
                    check_planes->insert(plane_from_3pts(v0, U1, U3));
                FP3 y1[7], y2[7], y3[7];
                for (int m = 0; m < 7; ++m) {
                    std::array<FP3,6> w1, w2, pt1, pt2, pt3;
                    for (int k = 0; k < 6; ++k) {
                        w1[k] = fp3_add(U0[k], fp3_scale(U1[k], m));
                        w2[k] = fp3_add(U2[k], fp3_scale(U3[k], m));
                        pt1[k] = fp3_add(v0[k], w1[k]); pt2[k] = fp3_add(v0[k], fp3_scale(w1[k], 2)); pt3[k] = fp3_add(v0[k], w2[k]);
                    }
                    y1[m] = eval_F_fp3(terms, pt1); y2[m] = eval_F_fp3(terms, pt2); y3[m] = eval_F_fp3(terms, pt3);
                }
                UPoly3 pl1 = interp_deg6_fp3(y1), pl2 = interp_deg6_fp3(y2);
                UPoly3 g = (pl1.deg < 0) ? pl2 : ((pl2.deg < 0) ? pl1 : upoly3_gcd(pl1, pl2));
                if (pl1.deg >= 0 && pl2.deg >= 0 && g.deg <= 0) return;
                UPoly3 pl3 = interp_deg6_fp3(y3);
                if (pl3.deg >= 0) {
                    g = (g.deg < 0 && pl1.deg < 0 && pl2.deg < 0) ? pl3 : upoly3_gcd(g, pl3);
                    if (g.deg <= 0) return;
                }
                if (g.deg > 0) {
                    std::vector<FP3> rts; find_fp3_roots_deg6(g, rts);
                    for (FP3 mu : rts) {
                        std::array<FP3,6> w1, w2;
                        for (int k = 0; k < 6; ++k) { w1[k] = fp3_add(U0[k], fp3_mul(mu, U1[k])); w2[k] = fp3_add(U2[k], fp3_mul(mu, U3[k])); }
                        if (verify_plane_on_F3(terms, v0, w1, w2)) check_planes->insert(plane_from_3pts(v0, w1, w2));
                    }
                }
            };
            test_rf(Z0, Z1, Z2, Z3);
            test_rf(Z0, Z2, Z1, Z3);
        }

        // Now extract ALL isolated lines w(s, u) on {Q = 0}:
        //   1) Boundary s = infinity: w = Z2 + u * Z3  (1D deg-6 poly in u!)
        //   2) Boundary u = infinity (s finite): w = Z1 + s * Z3 (1D deg-6 poly in s!)
        auto scan_1d_boundary = [&](const std::array<FP3,6>& A0, const std::array<FP3,6>& A1) {
            if (is_line_on_F(terms, v0, A1)) push_unique_dir(A1);
            FP3 y1[7], y2[7];
            for (int m = 0; m < 7; ++m) {
                std::array<FP3,6> w, p1, p2;
                for (int k = 0; k < 6; ++k) {
                    w[k] = fp3_add(A0[k], fp3_scale(A1[k], m));
                    p1[k] = fp3_add(v0[k], w[k]);
                    p2[k] = fp3_add(v0[k], fp3_scale(w[k], 2));
                }
                y1[m] = eval_F_fp3(terms, p1);
                y2[m] = eval_F_fp3(terms, p2);
            }
            UPoly3 p1 = interp_deg6_fp3(y1), p2 = interp_deg6_fp3(y2);
            UPoly3 g = (p1.deg < 0) ? p2 : ((p2.deg < 0) ? p1 : upoly3_gcd(p1, p2));
            if (g.deg > 0) {
                std::vector<FP3> rts; find_fp3_roots_deg6(g, rts);
                for (FP3 mu : rts) {
                    std::array<FP3,6> w;
                    for (int k = 0; k < 6; ++k) w[k] = fp3_add(A0[k], fp3_mul(mu, A1[k]));
                    if (is_line_on_F(terms, v0, w)) push_unique_dir(w);
                }
            }
        };
        scan_1d_boundary(Z2, Z3);
        scan_1d_boundary(Z1, Z3);

        //   3) Affine cell w(s, u) = Z0 + u*Z1 + s*Z2 + (s*u)*Z3:
        //      Extract exact bidegree-(3,3) c3(s, u) and bidegree-(4,4) c4(s, u) via 5x5 grid s, u in {0..4}:
        //      Evaluating at lambda in {1, 2, 3, 4} solves (c3, c4) in 4 additions!
        //        lam=1: [1, 1, 1, 1]
        //        lam=2: [8, 3, 6, 12]
        //        lam=3: [1, 3, 9, 1]
        //        lam=4: [12, 9, 10, 1]!
        static int INV_LAM4[2][4];
        static bool lam4_ready = false;
        if (!lam4_ready) {
            int L4[4][8] = {
                {1, 1, 1, 1,  1,0,0,0},
                {8, 3, 6, 12, 0,1,0,0},
                {1, 3, 9, 1,  0,0,1,0},
                {12,9,10, 1,  0,0,0,1}
            };
            for (int c = 0; c < 4; ++c) {
                int p = c; while (!L4[p][c]) ++p;
                for (int j = 0; j < 8; ++j) std::swap(L4[c][j], L4[p][j]);
                int iv = INV13[L4[c][c]];
                for (int j = 0; j < 8; ++j) L4[c][j] = (L4[c][j] * iv) % 13;
                for (int r = 0; r < 4; ++r) if (r != c && L4[r][c]) {
                    int f = L4[r][c];
                    for (int j = 0; j < 8; ++j) L4[r][j] = (L4[r][j] - f * L4[c][j] + 1300) % 13;
                }
            }
            for (int j = 0; j < 4; ++j) { INV_LAM4[0][j] = L4[0][4 + j]; INV_LAM4[1][j] = L4[1][4 + j]; }
            lam4_ready = true;
        }

        FP3 val_c3[5][5], val_c4[5][5];
        for (int si = 0; si < 5; ++si)
            for (int ui = 0; ui < 5; ++ui) {
                int su = (si * ui) % 13;
                std::array<FP3, 6> w;
                for (int k = 0; k < 6; ++k)
                    w[k] = fp3_add(fp3_add(Z0[k], fp3_scale(Z1[k], ui)),
                                   fp3_add(fp3_scale(Z2[k], si), fp3_scale(Z3[k], su)));
                FP3 fv[4];
                for (int l = 1; l <= 4; ++l) {
                    std::array<FP3, 6> pt;
                    for (int k = 0; k < 6; ++k) pt[k] = fp3_add(v0[k], fp3_scale(w[k], l));
                    fv[l - 1] = eval_F_fp3(terms, pt);
                }
                FP3 c3{}, c4{};
                for (int j = 0; j < 4; ++j) {
                    c3 = fp3_add(c3, fp3_scale(fv[j], INV_LAM4[0][j]));
                    c4 = fp3_add(c4, fp3_scale(fv[j], INV_LAM4[1][j]));
                }
                val_c3[si][ui] = c3;
                val_c4[si][ui] = c4;
            }

        // Convert 5x5 values -> monomial coeffs C3_coef[ds][du] (0<=ds,du<=3), C4_coef[ds][du] (0<=ds,du<=4):
        FP3 tmp3[5][5]{}, tmp4[5][5]{}, C3[5][5]{}, C4[5][5]{};
        for (int si = 0; si < 5; ++si)
            for (int du = 0; du < 5; ++du)
                for (int ui = 0; ui < 5; ++ui) {
                    tmp3[si][du] = fp3_add(tmp3[si][du], fp3_mul(BIV_INV[du][ui], val_c3[si][ui]));
                    tmp4[si][du] = fp3_add(tmp4[si][du], fp3_mul(BIV_INV[du][ui], val_c4[si][ui]));
                }
        for (int ds = 0; ds < 5; ++ds)
            for (int du = 0; du < 5; ++du)
                for (int si = 0; si < 5; ++si) {
                    C3[ds][du] = fp3_add(C3[ds][du], fp3_mul(BIV_INV[ds][si], tmp3[si][du]));
                    C4[ds][du] = fp3_add(C4[ds][du], fp3_mul(BIV_INV[ds][si], tmp4[si][du]));
                }

        // Evaluate det_4(B(s_k)) at the NVAND grid points (seed used 25 points for a degree-28 polynomial).
        FP3 det_vals[NVAND];
        bool any_nz_det = false;
        for (int ki = 0; ki < NVAND; ++ki) {
            FP3 s = VAND_S[ki];
            FP3 spw[5] = {{1,0,0}, s, fp3_mul(s, s), {0,0,0}, {0,0,0}};
            spw[3] = fp3_mul(spw[2], s);
            spw[4] = fp3_mul(spw[3], s);
            FP3 f[5]{}, g[5]{};
            for (int du = 0; du < 5; ++du)
                for (int ds = 0; ds < 5; ++ds) {
                    f[du] = fp3_add(f[du], fp3_mul(C4[ds][du], spw[ds]));
                    if (du <= 3 && ds <= 3) g[du] = fp3_add(g[du], fp3_mul(C3[ds][du], spw[ds]));
                }
            auto dpq = [&](int p, int q) { return fp3_sub(fp3_mul(f[p], g[q]), fp3_mul(f[q], g[p])); };
            FP3 d10 = dpq(1,0), d20 = dpq(2,0), d30 = dpq(3,0), d40 = dpq(4,0);
            FP3 d21 = dpq(2,1), d31 = dpq(3,1), d41 = dpq(4,1), d32 = dpq(3,2), d42 = dpq(4,2), d43 = dpq(4,3);
            FP3 BM[4][4] = {
                { d10, d20,               d30,               d40 },
                { d20, fp3_add(d21, d30), fp3_add(d31, d40), d41 },
                { d30, fp3_add(d31, d40), fp3_add(d32, d41), d42 },
                { d40, d41,               d42,               d43 }
            };
            det_vals[ki] = det4_fp3(BM);
            if (!det_vals[ki].is_zero()) any_nz_det = true;
        }
        if (any_nz_det) {
            UPolyBig3 Rpoly; Rpoly.deg = NVAND - 1; Rpoly.c.assign(NVAND, {0,0,0});
            for (int d = 0; d < NVAND; ++d) {
                FP3 acc{};
                for (int ki = 0; ki < NVAND; ++ki) if (!det_vals[ki].is_zero())
                    acc = fp3_add(acc, fp3_mul(VAND_INV[d][ki], det_vals[ki]));
                Rpoly.c[d] = acc;
            }
            std::vector<FP3> s_roots;
            find_fp3_roots_big(Rpoly, s_roots);
            for (FP3 s : s_roots) {
                FP3 spw[5] = {{1,0,0}, s, fp3_mul(s, s), {0,0,0}, {0,0,0}};
                spw[3] = fp3_mul(spw[2], s); spw[4] = fp3_mul(spw[3], s);
                UPoly3 fu, gu; fu.deg = 4; gu.deg = 3;
                for (int du = 0; du < 5; ++du)
                    for (int ds = 0; ds < 5; ++ds) {
                        fu.c[du] = fp3_add(fu.c[du], fp3_mul(C4[ds][du], spw[ds]));
                        if (du <= 3 && ds <= 3) gu.c[du] = fp3_add(gu.c[du], fp3_mul(C3[ds][du], spw[ds]));
                    }
                fu.trim(); gu.trim();
                UPoly3 hu = (fu.deg < 0) ? gu : ((gu.deg < 0) ? fu : upoly3_gcd(fu, gu));
                if (hu.deg > 0) {
                    std::vector<FP3> u_roots; find_fp3_roots_deg6(hu, u_roots);
                    for (FP3 u : u_roots) {
                        FP3 su = fp3_mul(s, u);
                        std::array<FP3, 6> w;
                        for (int k = 0; k < 6; ++k)
                            w[k] = fp3_add(fp3_add(Z0[k], fp3_mul(u, Z1[k])),
                                           fp3_add(fp3_mul(s, Z2[k]), fp3_mul(su, Z3[k])));
                        if (is_line_on_F(terms, v0, w)) push_unique_dir(w);
                    }
                }
            }
        }
    } else if (nnz == 3) {
        auto V_cone = build_vec6(B[z_idx[0]]);
        if (is_line_on_F(terms, v0, V_cone)) push_unique_dir(V_cone);
        FP3 d0 = M[nz_idx[0]][nz_idx[0]], d1 = M[nz_idx[1]][nz_idx[1]], d2 = M[nz_idx[2]][nz_idx[2]];
        FP3 p_y[3]{}; bool found_pt = false;
        int s01 = SQRT_TAB3[fp3_neg(fp3_mul(d0, d1)).id()];
        if (s01 >= 0) { p_y[0] = FP3::from_id(s01); p_y[1] = d0; p_y[2] = {0,0,0}; found_pt = true; }
        else {
            for (int id = 0; id < 2197 && !found_pt; ++id) {
                FP3 t = FP3::from_id(id);
                int s = SQRT_TAB3[fp3_neg(fp3_mul(d0, fp3_add(fp3_mul(d1, fp3_mul(t, t)), d2))).id()];
                if (s >= 0) { p_y[0] = fp3_mul(FP3::from_id(s), fp3_inv(d0)); p_y[1] = t; p_y[2] = {1,0,0}; found_pt = true; }
            }
        }
        if (found_pt) {
            int piv_p = (!p_y[0].is_zero()) ? 0 : ((!p_y[1].is_zero()) ? 1 : 2);
            int o1 = (piv_p + 1) % 3, o2 = (piv_p + 2) % 3;
            auto y3_to_vec6 = [&](FP3 a0, FP3 a1, FP3 a2) {
                FP3 y[4]{}; y[nz_idx[0]] = a0; y[nz_idx[1]] = a1; y[nz_idx[2]] = a2;
                FP3 c4[4]{}; for (int a = 0; a < 4; ++a) for (int j = 0; j < 4; ++j) c4[j] = fp3_add(c4[j], fp3_mul(y[a], B[a][j]));
                return build_vec6(c4);
            };
            auto test_base = [&](const std::array<FP3,6>& W_b) {
                if (is_line_on_F(terms, v0, W_b)) {
                    push_unique_dir(W_b);
                    if (check_planes && is_line_on_F(terms, v0, V_cone) && verify_plane_on_F3(terms, v0, V_cone, W_b))
                        check_planes->insert(plane_from_3pts(v0, V_cone, W_b));
                }
                for (int id = 1; id < 2197; ++id) {
                    FP3 mu = FP3::from_id(id);
                    std::array<FP3,6> w;
                    for (int k = 0; k < 6; ++k) w[k] = fp3_add(W_b[k], fp3_mul(mu, V_cone[k]));
                    if (is_line_on_F(terms, v0, w)) push_unique_dir(w);
                }
            };
            test_base(y3_to_vec6(p_y[0], p_y[1], p_y[2]));
            for (int id = 0; id < 2197; ++id) {
                FP3 m = FP3::from_id(id);
                FP3 dir[3]{}; dir[o1] = {1,0,0}; dir[o2] = m;
                FP3 d_arr[3] = {d0, d1, d2};
                FP3 pd_dot = fp3_add(fp3_mul(d_arr[0], fp3_mul(p_y[0], dir[0])),
                             fp3_add(fp3_mul(d_arr[1], fp3_mul(p_y[1], dir[1])), fp3_mul(d_arr[2], fp3_mul(p_y[2], dir[2]))));
                FP3 q_dir = fp3_add(fp3_mul(d_arr[0], fp3_mul(dir[0], dir[0])),
                            fp3_add(fp3_mul(d_arr[1], fp3_mul(dir[1], dir[1])), fp3_mul(d_arr[2], fp3_mul(dir[2], dir[2]))));
                if (q_dir.is_zero()) continue;
                FP3 t = fp3_neg(fp3_mul(fp3_scale(pd_dot, 2), fp3_inv(q_dir)));
                auto W_q = y3_to_vec6(fp3_add(p_y[0], fp3_mul(t, dir[0])),
                                      fp3_add(p_y[1], fp3_mul(t, dir[1])),
                                      fp3_add(p_y[2], fp3_mul(t, dir[2])));
                // Quick t=1 filter before 2197 cone sweep:
                std::array<FP3,6> pt1;
                for (int k = 0; k < 6; ++k) pt1[k] = fp3_add(v0[k], W_q[k]);
                if (eval_F_fp3(terms, pt1).is_zero()) test_base(W_q);
            }
        }
    } else if (nnz <= 2) {
        // Rare rank <= 2 Hessian locus:
        auto test_p2 = [&](const std::array<FP3,6>& A0, const std::array<FP3,6>& A1, const std::array<FP3,6>& A2) {
            if (check_planes && verify_plane_on_F3(terms, v0, A1, A2)) check_planes->insert(plane_from_3pts(v0, A1, A2));
            if (is_line_on_F(terms, v0, A2)) push_unique_dir(A2);
            for (int id = 0; id < 2197; ++id) {
                FP3 mu = FP3::from_id(id);
                std::array<FP3,6> w; for (int k = 0; k < 6; ++k) w[k] = fp3_add(A1[k], fp3_mul(mu, A2[k]));
                if (is_line_on_F(terms, v0, w)) push_unique_dir(w);
            }
            for (int id = 0; id < 2197; ++id) {
                FP3 mu = FP3::from_id(id);
                std::array<FP3,6> u1; for (int k = 0; k < 6; ++k) u1[k] = fp3_add(A0[k], fp3_mul(mu, A1[k]));
                std::array<FP3,6> p1; for (int k = 0; k < 6; ++k) p1[k] = fp3_add(v0[k], u1[k]);
                if (eval_F_fp3(terms, p1).is_zero() && is_line_on_F(terms, v0, u1)) push_unique_dir(u1);
            }
        };
        if (nnz == 2) {
            FP3 d0 = M[nz_idx[0]][nz_idx[0]], d1 = M[nz_idx[1]][nz_idx[1]];
            int s = SQRT_TAB3[fp3_neg(fp3_mul(d0, d1)).id()];
            if (s >= 0) {
                FP3 al = fp3_mul(FP3::from_id(s), fp3_inv(d0));
                auto Z0 = build_vec6(B[z_idx[0]]), Z1 = build_vec6(B[z_idx[1]]), N0 = build_vec6(B[nz_idx[0]]), N1 = build_vec6(B[nz_idx[1]]);
                std::array<FP3,6> Pp, Pm;
                for (int k = 0; k < 6; ++k) { Pp[k] = fp3_add(fp3_mul(al, N0[k]), N1[k]); Pm[k] = fp3_sub(N1[k], fp3_mul(al, N0[k])); }
                test_p2(Pp, Z0, Z1); test_p2(Pm, Z0, Z1);
            }
        } else if (nnz == 1) {
            test_p2(build_vec6(B[z_idx[0]]), build_vec6(B[z_idx[1]]), build_vec6(B[z_idx[2]]));
        }
    }
}

// Reconstruct and verify a smooth split (1, 1, 2) quadric surface S = V(L_1, L_2, q_2) subset V(F)
// from a point v0 in V(F) and two distinct ruling directions w1, w2 through v0!
void try_reconstruct_quadrics_from_pair(const std::vector<FTerm>& terms,
                                        const std::array<FP3, 6>& v0,
                                        const std::array<FP3, 6>& w1,
                                        const std::array<FP3, 6>& w2,
                                        std::set<QuadSurf3>& out_surfs) {
    // Move to p1 = v0 + w1 on R1 = span(v0, w1) and find all lines of V(F) through p1:
    std::array<FP3, 6> p1;
    for (int k = 0; k < 6; ++k) p1[k] = fp3_add(v0[k], w1[k]);
    std::vector<std::array<FP3, 6>> dirs1;
    find_lines_at_point_fp3(terms, p1, dirs1, nullptr);
    if (dirs1.size() < 2) return;

    for (const auto& u2 : dirs1) {
        // Check that V = [v0, w1, w2, u2] has rank 4 (i.e. R2' = span(p1, u2) is skew to R2 = span(v0, w2)!):
        std::array<std::array<FP3, 10>, 4> aug{};
        std::array<std::array<FP3, 6>, 4> Vin = {v0, w1, w2, u2};
        for (int r = 0; r < 4; ++r) {
            for (int c = 0; c < 6; ++c) aug[r][c] = Vin[r][c];
            aug[r][6 + r] = {1, 0, 0};
        }
        int rk = 0; std::array<int, 4> pivs{};
        for (int c = 0; c < 6 && rk < 4; ++c) {
            int piv = -1;
            for (int r = rk; r < 4; ++r) if (!aug[r][c].is_zero()) { piv = r; break; }
            if (piv == -1) continue;
            std::swap(aug[rk], aug[piv]);
            FP3 iv = fp3_inv(aug[rk][c]);
            for (int j = c; j < 10; ++j) aug[rk][j] = fp3_mul(aug[rk][j], iv);
            for (int r = 0; r < 4; ++r) if (r != rk && !aug[r][c].is_zero()) {
                FP3 f = aug[r][c];
                for (int j = c; j < 10; ++j) aug[r][j] = fp3_sub(aug[r][j], fp3_mul(f, aug[rk][j]));
            }
            pivs[rk++] = c;
        }
        if (rk < 4) continue;

        // Extract L[0], L[1] annihilating Lambda_S = span(v0, w1, w2, u2):
        QuadSurf3 S{};
        int li = 0;
        for (int fc = 0; fc < 6; ++fc) {
            if (fc == pivs[0] || fc == pivs[1] || fc == pivs[2] || fc == pivs[3]) continue;
            S.L[li][fc] = {1, 0, 0};
            for (int r = 0; r < 4; ++r) S.L[li][pivs[r]] = fp3_neg(aug[r][fc]);
            ++li;
        }
        // Dual forms zf[0..3] on Lambda_S for basis {W0=v0, W1=v0+w1=p1, W2=w2, W3=u2}:
        // Let's recompute dual forms for W = {v0, p1, w2, u2}:
        std::array<std::array<FP3, 6>, 4> W = {v0, p1, w2, u2};
        std::array<std::array<FP3, 10>, 4> waug{};
        for (int r = 0; r < 4; ++r) {
            for (int c = 0; c < 6; ++c) waug[r][c] = W[r][c];
            waug[r][6 + r] = {1, 0, 0};
        }
        int wrk = 0; std::array<int, 4> wpivs{};
        for (int c = 0; c < 6 && wrk < 4; ++c) {
            int piv = -1;
            for (int r = wrk; r < 4; ++r) if (!waug[r][c].is_zero()) { piv = r; break; }
            if (piv == -1) continue;
            std::swap(waug[wrk], waug[piv]);
            FP3 iv = fp3_inv(waug[wrk][c]);
            for (int j = c; j < 10; ++j) waug[wrk][j] = fp3_mul(waug[wrk][j], iv);
            for (int r = 0; r < 4; ++r) if (r != wrk && !waug[r][c].is_zero()) {
                FP3 f = waug[r][c];
                for (int j = c; j < 10; ++j) waug[r][j] = fp3_sub(waug[r][j], fp3_mul(f, waug[wrk][j]));
            }
            wpivs[wrk++] = c;
        }
        if (wrk < 4) continue;
        std::array<std::array<FP3, 6>, 4> zf{};
        for (int b = 0; b < 4; ++b)
            for (int r = 0; r < 4; ++r) zf[b][wpivs[r]] = waug[r][6 + b];

        // Any quadric in Lambda_S containing R2 = {z1=z3=0}, R2' = {z0=z2=0}, AND R1 = {z2=z3=0}:
        //   Must vanish when z1=z3=0 (=> no z0^2, z0*z2, z2^2),
        //   Must vanish when z0=z2=0 (=> no z1^2, z1*z3, z3^2),
        //   Now move to p2 = v0 + w2 on R2 (z = (1, 0, 1, 0)) AND p3 = p1 + u2 on R2' (z = (0, 1, 0, 1)),
        //   OR move to q_mid = v0 + 2*w1 on R1 (z = (-1, 2, 0, 0)) and find its line R2'' in Lambda_S!
        std::array<FP3, 6> p2;
        for (int k = 0; k < 6; ++k) p2[k] = fp3_add(v0[k], w2[k]); // z = (1, 0, 1, 0)
        std::vector<std::array<FP3, 6>> dirs2;
        find_lines_at_point_fp3(terms, p2, dirs2, nullptr);
        for (const auto& d2 : dirs2) {
            // Check d2 lies in Lambda_S (L[0].d2 == L[1].d2 == 0) and is not R2:
            bool in_lam = true;
            for (int li2 = 0; li2 < 2; ++li2) {
                FP3 dot{};
                for (int k = 0; k < 6; ++k) dot = fp3_add(dot, fp3_mul(S.L[li2][k], d2[k]));
                if (!dot.is_zero()) in_lam = false;
            }
            if (!in_lam) continue;
            // Compute z-coords of pt_a = p2 + d2 and pt_b = p2 + 2*d2 on R1' = span(p2, d2):
            auto get_z = [&](const std::array<FP3, 6>& X) {
                std::array<FP3, 4> z{};
                for (int b = 0; b < 4; ++b)
                    for (int k = 0; k < 6; ++k) z[b] = fp3_add(z[b], fp3_mul(zf[b][k], X[k]));
                return z;
            };
            std::array<FP3, 6> pta, ptb;
            for (int k = 0; k < 6; ++k) { pta[k] = fp3_add(p2[k], d2[k]); ptb[k] = fp3_add(p2[k], fp3_scale(d2[k], 2)); }
            auto za = get_z(pta), zb = get_z(ptb);
            if (za[1].is_zero() && za[3].is_zero()) continue; // this d2 was R2 itself!
            // Solve 2x3 homogeneous system for (m1, m2, m3):
            //   m1 * (z0*z3) + m2 * (z1*z2) + m3 * (z2*z3) == 0 at za and zb:
            FP3 r0[3] = { fp3_mul(za[0], za[3]), fp3_mul(za[1], za[2]), fp3_mul(za[2], za[3]) };
            FP3 r1[3] = { fp3_mul(zb[0], zb[3]), fp3_mul(zb[1], zb[2]), fp3_mul(zb[2], zb[3]) };
            FP3 m[3] = {
                fp3_sub(fp3_mul(r0[1], r1[2]), fp3_mul(r0[2], r1[1])),
                fp3_sub(fp3_mul(r0[2], r1[0]), fp3_mul(r0[0], r1[2])),
                fp3_sub(fp3_mul(r0[0], r1[1]), fp3_mul(r0[1], r1[0]))
            };
            if (m[0].is_zero() || m[1].is_zero()) continue; // smooth quadric needs m1*m2 != 0!

            // Build S.q2 = m[0]*(z0*z3) + m[1]*(z1*z2) + m[2]*(z2*z3):
            QuadSurf3 Sc = S;
            Sc.q2.fill({0, 0, 0});
            auto add_prod = [&](FP3 coeff, int b1, int b2) {
                if (coeff.is_zero()) return;
                for (int i = 0; i < 6; ++i)
                    for (int j = i; j < 6; ++j) {
                        Monom mm{}; mm[i] += 1; mm[j] += 1;
                        FP3 pr = (i == j) ? fp3_mul(zf[b1][i], zf[b2][i])
                                          : fp3_add(fp3_mul(zf[b1][i], zf[b2][j]), fp3_mul(zf[b1][j], zf[b2][i]));
                        Sc.q2[IDX2_GLOB[mm]] = fp3_add(Sc.q2[IDX2_GLOB[mm]], fp3_mul(coeff, pr));
                    }
            };
            add_prod(m[0], 0, 3);
            add_prod(m[1], 1, 2);
            add_prod(m[2], 2, 3);
            if (!canonicalize_quadsurf(Sc)) continue;

            // Verify S subset V(F) IDENTICALLY on all 49 bidegree-(6,6) grid points!
            // Parametrize q2(z) = m0*z0*z3 + m1*z1*z2 + m2*z2*z3 = 0:
            //   Write z0' = m0*z0 + m2*z2 => z0'*z3 + m1*z1*z2 == 0 => z0' = s*u, z1 = s*v, z2 = -t*u, z3 = m1*t*v
            //   => z0 = m0^{-1}*(s*u + m2*t*u)!
            FP3 im0 = fp3_inv(m[0]);
            bool all49 = true;
            for (int a = 0; a <= 6 && all49; ++a)
                for (int b = 0; b <= 6 && all49; ++b) {
                    FP3 s = (a == 6) ? FP3{0,0,0} : FP3{1,0,0};
                    FP3 t = (a == 6) ? FP3{1,0,0} : FP3{a,0,0};
                    FP3 u = (b == 6) ? FP3{0,0,0} : FP3{1,0,0};
                    FP3 v = (b == 6) ? FP3{1,0,0} : FP3{b,0,0};
                    FP3 z[4] = {
                        fp3_mul(im0, fp3_mul(u, fp3_add(s, fp3_mul(m[2], t)))),
                        fp3_mul(s, v),
                        fp3_neg(fp3_mul(t, u)),
                        fp3_mul(m[1], fp3_mul(t, v))
                    };
                    std::array<FP3, 6> pt{};
                    for (int r = 0; r < 4; ++r)
                        for (int k = 0; k < 6; ++k) pt[k] = fp3_add(pt[k], fp3_mul(z[r], W[r][k]));
                    if (!eval_F_fp3(terms, pt).is_zero()) all49 = false;
                }
            if (all49) out_surfs.insert(Sc);
        }
    }
}

}  // namespace seedport
