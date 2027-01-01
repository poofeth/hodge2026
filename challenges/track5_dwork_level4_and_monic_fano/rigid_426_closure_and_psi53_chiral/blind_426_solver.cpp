// blind_426_solver.cpp
// Standalone C++20 strict-blind Fano-2 plane solver over F_{13^3} = F_13[t]/(t^3 - 2)
// for Wave 2f Thread 5f (Frontier 1: Hypothesis H4.1 Second Half).
//
// Strict blindness contract:
//   Accepts ONLY <blind_input.txt> containing (F in S_6(F_13), P_target in S_12(F_13))
//   and writes <blind_output.json> containing the exhaustively recovered F_{13^3}-planes
//   and canonical Gal(F_{13^3}/F_13) orbits on V(F) subset P^5.
//   Never reads witness_426_p13.json, hidden orbits, hidden MFs, or hidden weights.

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <thread>
#include <utility>
#include <vector>

using Monom = std::array<int, 6>;

static int INV13[13];

struct FP3 {
    int c0 = 0, c1 = 0, c2 = 0;
    bool operator==(const FP3& o) const { return c0 == o.c0 && c1 == o.c1 && c2 == o.c2; }
    bool operator!=(const FP3& o) const { return !(*this == o); }
    bool operator<(const FP3& o) const {
        if (c0 != o.c0) return c0 < o.c0;
        if (c1 != o.c1) return c1 < o.c1;
        return c2 < o.c2;
    }
    bool is_zero() const { return c0 == 0 && c1 == 0 && c2 == 0; }
    int to_id() const { return c0 + 13 * c1 + 169 * c2; }
    static FP3 from_id(int id) { return {id % 13, (id / 13) % 13, id / 169}; }
};

static FP3 INV_TAB[2197];
static int SQRT_TAB[2197];

inline FP3 fp3_add(FP3 a, FP3 b) {
    int r0 = a.c0 + b.c0; if (r0 >= 13) r0 -= 13;
    int r1 = a.c1 + b.c1; if (r1 >= 13) r1 -= 13;
    int r2 = a.c2 + b.c2; if (r2 >= 13) r2 -= 13;
    return {r0, r1, r2};
}
inline FP3 fp3_sub(FP3 a, FP3 b) {
    int r0 = a.c0 - b.c0; if (r0 < 0) r0 += 13;
    int r1 = a.c1 - b.c1; if (r1 < 0) r1 += 13;
    int r2 = a.c2 - b.c2; if (r2 < 0) r2 += 13;
    return {r0, r1, r2};
}
inline FP3 fp3_neg(FP3 a) {
    return {a.c0 ? 13 - a.c0 : 0, a.c1 ? 13 - a.c1 : 0, a.c2 ? 13 - a.c2 : 0};
}
inline FP3 fp3_mul(FP3 a, FP3 b) {
    return {
        (a.c0 * b.c0 + 2 * (a.c1 * b.c2 + a.c2 * b.c1)) % 13,
        (a.c0 * b.c1 + a.c1 * b.c0 + 2 * a.c2 * b.c2) % 13,
        (a.c0 * b.c2 + a.c1 * b.c1 + a.c2 * b.c0) % 13
    };
}
inline FP3 fp3_scale(FP3 a, int s) {
    s %= 13; if (s < 0) s += 13;
    return {(a.c0 * s) % 13, (a.c1 * s) % 13, (a.c2 * s) % 13};
}
inline FP3 fp3_frob(FP3 a, int k = 1) {
    k %= 3;
    if (k == 0) return a;
    if (k == 1) return {a.c0, (3 * a.c1) % 13, (9 * a.c2) % 13};
    return {a.c0, (9 * a.c1) % 13, (3 * a.c2) % 13};
}
inline FP3 fp3_inv(FP3 a) { return INV_TAB[a.to_id()]; }

void init_tables() {
    INV13[0] = 0;
    for (int i = 1; i < 13; ++i) {
        int r = 1;
        for (int e = 0; e < 11; ++e) r = (r * i) % 13;
        INV13[i] = r;
    }
    for (int id = 0; id < 2197; ++id) SQRT_TAB[id] = -1;
    INV_TAB[0] = {0, 0, 0};
    for (int id = 0; id < 2197; ++id) {
        FP3 x = FP3::from_id(id);
        FP3 sq = fp3_mul(x, x);
        SQRT_TAB[sq.to_id()] = id;
        if (id > 0) {
            FP3 res{1, 0, 0}, base = x;
            int e = 2195;
            while (e > 0) {
                if (e & 1) res = fp3_mul(res, base);
                base = fp3_mul(base, base);
                e >>= 1;
            }
            INV_TAB[id] = res;
        }
    }
}

struct UPoly {
    int deg = -1;
    std::array<FP3, 13> c{};
    void trim() { while (deg >= 0 && c[deg].is_zero()) --deg; }
};

UPoly upoly_make_monic(UPoly p) {
    p.trim();
    if (p.deg < 0) return p;
    FP3 inv = fp3_inv(p.c[p.deg]);
    for (int i = 0; i <= p.deg; ++i) p.c[i] = fp3_mul(p.c[i], inv);
    return p;
}

UPoly upoly_mod(UPoly a, const UPoly& b) {
    a.trim();
    if (b.deg < 0) return a;
    FP3 inv_lead = fp3_inv(b.c[b.deg]);
    while (a.deg >= b.deg && a.deg >= 0) {
        int shift = a.deg - b.deg;
        FP3 factor = fp3_mul(a.c[a.deg], inv_lead);
        a.c[a.deg] = {0, 0, 0};
        for (int i = 0; i < b.deg; ++i) {
            if (!b.c[i].is_zero()) {
                a.c[i + shift] = fp3_sub(a.c[i + shift], fp3_mul(factor, b.c[i]));
            }
        }
        a.trim();
    }
    return a;
}

UPoly upoly_mul_mod(const UPoly& a, const UPoly& b, const UPoly& modp) {
    if (a.deg < 0 || b.deg < 0) return UPoly{};
    UPoly prod;
    prod.deg = a.deg + b.deg;
    for (int i = 0; i <= a.deg; ++i) {
        if (a.c[i].is_zero()) continue;
        for (int j = 0; j <= b.deg; ++j) {
            if (!b.c[j].is_zero()) {
                prod.c[i + j] = fp3_add(prod.c[i + j], fp3_mul(a.c[i], b.c[j]));
            }
        }
    }
    return upoly_mod(prod, modp);
}

UPoly upoly_gcd(UPoly a, UPoly b) {
    a.trim(); b.trim();
    while (b.deg >= 0) {
        UPoly r = upoly_mod(a, b);
        a = b;
        b = r;
    }
    return upoly_make_monic(a);
}

UPoly upoly_pow_mod(UPoly base, int exp, const UPoly& modp) {
    UPoly res;
    res.deg = 0; res.c[0] = {1, 0, 0};
    res = upoly_mod(res, modp);
    while (exp > 0) {
        if (exp & 1) res = upoly_mul_mod(res, base, modp);
        base = upoly_mul_mod(base, base, modp);
        exp >>= 1;
    }
    return res;
}

void factor_split_roots(const UPoly& f, std::vector<FP3>& roots, int seed_idx = 0) {
    if (f.deg <= 0) return;
    if (f.deg == 1) {
        roots.push_back(fp3_neg(fp3_mul(f.c[0], fp3_inv(f.c[1]))));
        return;
    }
    if (f.deg == 2) {
        FP3 b = fp3_mul(f.c[1], fp3_inv(f.c[2]));
        FP3 c = fp3_mul(f.c[0], fp3_inv(f.c[2]));
        FP3 disc = fp3_sub(fp3_mul(b, b), fp3_scale(c, 4));
        int sid = SQRT_TAB[disc.to_id()];
        if (sid >= 0) {
            FP3 s = FP3::from_id(sid);
            FP3 inv2 = {7, 0, 0};
            roots.push_back(fp3_mul(fp3_sub(s, b), inv2));
            if (!s.is_zero()) roots.push_back(fp3_mul(fp3_neg(fp3_add(s, b)), inv2));
        }
        return;
    }
    for (int id = seed_idx + 1; id < 2197; ++id) {
        UPoly lin;
        lin.deg = 1;
        lin.c[1] = {1, 0, 0};
        lin.c[0] = FP3::from_id(id);
        UPoly pw = upoly_pow_mod(lin, 1098, f);
        pw.c[0] = fp3_sub(pw.c[0], {1, 0, 0});
        pw.trim();
        if (pw.deg < 0) continue;
        UPoly g = upoly_gcd(f, pw);
        if (g.deg > 0 && g.deg < f.deg) {
            UPoly q;
            UPoly rem = f;
            q.deg = f.deg - g.deg;
            FP3 inv_gl = fp3_inv(g.c[g.deg]);
            while (rem.deg >= g.deg) {
                int sh = rem.deg - g.deg;
                FP3 fac = fp3_mul(rem.c[rem.deg], inv_gl);
                q.c[sh] = fac;
                rem.c[rem.deg] = {0, 0, 0};
                for (int i = 0; i < g.deg; ++i) {
                    rem.c[i + sh] = fp3_sub(rem.c[i + sh], fp3_mul(fac, g.c[i]));
                }
                rem.trim();
            }
            q.trim();
            factor_split_roots(g, roots, id);
            factor_split_roots(q, roots, id);
            return;
        }
    }
}

void find_fp3_roots_deg6(UPoly g, std::vector<FP3>& roots) {
    roots.clear();
    g.trim();
    if (g.deg <= 0) return;
    if (g.c[0].is_zero()) {
        roots.push_back({0, 0, 0});
        int sh = 0;
        while (sh <= g.deg && g.c[sh].is_zero()) ++sh;
        UPoly g2;
        g2.deg = g.deg - sh;
        for (int i = 0; i <= g2.deg; ++i) g2.c[i] = g.c[i + sh];
        g = g2;
    }
    if (g.deg <= 0) return;
    if (g.deg <= 2) {
        factor_split_roots(g, roots, 0);
        return;
    }
    g = upoly_make_monic(g);
    UPoly xpoly; xpoly.deg = 1; xpoly.c[1] = {1, 0, 0};
    UPoly xp = upoly_pow_mod(xpoly, 2197, g);
    if (xp.deg < 1) xp.deg = 1;
    xp.c[1] = fp3_sub(xp.c[1], {1, 0, 0});
    xp.trim();
    UPoly h = (xp.deg < 0) ? g : upoly_gcd(g, xp);
    if (h.deg > 0) factor_split_roots(h, roots, 0);
}

using PlaneEq = std::array<std::array<FP3, 6>, 3>;

bool rref_3x6_fp3(PlaneEq& L) {
    int rk = 0;
    for (int c = 0; c < 6 && rk < 3; ++c) {
        int piv = -1;
        for (int r = rk; r < 3; ++r) if (!L[r][c].is_zero()) { piv = r; break; }
        if (piv == -1) continue;
        std::swap(L[rk], L[piv]);
        FP3 inv = fp3_inv(L[rk][c]);
        for (int j = c; j < 6; ++j) L[rk][j] = fp3_mul(L[rk][j], inv);
        for (int r = 0; r < 3; ++r) {
            if (r != rk && !L[r][c].is_zero()) {
                FP3 f = L[r][c];
                for (int j = c; j < 6; ++j) L[r][j] = fp3_sub(L[r][j], fp3_mul(f, L[rk][j]));
            }
        }
        ++rk;
    }
    return rk == 3;
}

PlaneEq plane_from_3pts(const std::array<FP3, 6>& v0, const std::array<FP3, 6>& v1, const std::array<FP3, 6>& v2) {
    std::array<std::array<FP3, 6>, 3> V = {v0, v1, v2};
    int rk = 0;
    std::array<int, 3> pivs{};
    for (int c = 0; c < 6 && rk < 3; ++c) {
        int piv = -1;
        for (int r = rk; r < 3; ++r) if (!V[r][c].is_zero()) { piv = r; break; }
        if (piv == -1) continue;
        std::swap(V[rk], V[piv]);
        FP3 inv = fp3_inv(V[rk][c]);
        for (int j = c; j < 6; ++j) V[rk][j] = fp3_mul(V[rk][j], inv);
        for (int r = 0; r < 3; ++r) {
            if (r != rk && !V[r][c].is_zero()) {
                FP3 f = V[r][c];
                for (int j = c; j < 6; ++j) V[r][j] = fp3_sub(V[r][j], fp3_mul(f, V[rk][j]));
            }
        }
        pivs[rk++] = c;
    }
    PlaneEq L{};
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

struct FTerm {
    Monom m;
    int c;
};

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
        s0 += t.c * pr.c0;
        s1 += t.c * pr.c1;
        s2 += t.c * pr.c2;
    }
    return {s0 % 13, s1 % 13, s2 % 13};
}

bool verify_plane_on_F(const std::vector<FTerm>& terms, const std::array<FP3, 6>& v0,
                       const std::array<FP3, 6>& v1, const std::array<FP3, 6>& v2) {
    for (int a = 0; a <= 6; ++a) {
        for (int b = 0; b <= 6 - a; ++b) {
            std::array<FP3, 6> pt;
            if (a == 0 && b == 0) {
                pt = v2;
            } else {
                for (int k = 0; k < 6; ++k) {
                    pt[k] = fp3_add(v0[k], fp3_add(fp3_scale(v1[k], a), fp3_scale(v2[k], b)));
                }
            }
            if (!eval_F_fp3(terms, pt).is_zero()) return false;
        }
    }
    return true;
}

struct PointDerivs {
    std::array<FP3, 6> grad{};
    FP3 H2[6][6]{};
};

static constexpr int INV2_13 = 7;
static constexpr int C2_TAB[7] = {0, 0, 1, 3, 6, 10, 2};

void compute_grad_hess(const std::vector<FTerm>& terms, const std::array<FP3, 6>& pt, PointDerivs& out) {
    FP3 pw[6][7];
    for (int k = 0; k < 6; ++k) {
        pw[k][0] = {1, 0, 0};
        for (int e = 1; e <= 6; ++e) pw[k][e] = fp3_mul(pw[k][e - 1], pt[k]);
    }
    int g0[6]{}, g1[6]{}, g2[6]{};
    int h0[6][6]{}, h1[6][6]{}, h2[6][6]{};

    for (const auto& t : terms) {
        FP3 pre[7], suf[7];
        pre[0] = {1, 0, 0};
        for (int k = 0; k < 6; ++k) pre[k + 1] = t.m[k] ? fp3_mul(pre[k], pw[k][t.m[k]]) : pre[k];
        suf[6] = {1, 0, 0};
        for (int k = 5; k >= 0; --k) suf[k] = t.m[k] ? fp3_mul(suf[k + 1], pw[k][t.m[k]]) : suf[k + 1];

        for (int i = 0; i < 6; ++i) {
            int mi = t.m[i];
            if (!mi) continue;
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

void check_point_for_planes(const std::vector<FTerm>& terms, const std::array<FP3, 6>& v0,
                            std::set<PlaneEq>& local_planes) {
    PointDerivs pd;
    compute_grad_hess(terms, v0, pd);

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

    FP3 Q[4][4];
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

    FP3 M[4][4], B[4][4]{};
    for (int i = 0; i < 4; ++i) {
        B[i][i] = {1, 0, 0};
        for (int j = 0; j < 4; ++j) M[i][j] = Q[i][j];
    }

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
                for (int k = 0; k < 4; ++k) {
                    M[a][k] = fp3_add(M[a][k], M[nb][k]);
                    B[a][k] = fp3_add(B[a][k], B[nb][k]);
                }
                for (int k = 0; k < 4; ++k) M[k][a] = fp3_add(M[k][a], M[k][nb]);
            }
        }
        FP3 inv_d = fp3_inv(M[a][a]);
        for (int b = a + 1; b < 4; ++b) {
            if (M[b][a].is_zero()) continue;
            FP3 fac = fp3_mul(M[b][a], inv_d);
            for (int k = 0; k < 4; ++k) {
                M[b][k] = fp3_sub(M[b][k], fp3_mul(fac, M[a][k]));
                B[b][k] = fp3_sub(B[b][k], fp3_mul(fac, B[a][k]));
            }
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
        for (int a = 0; a < 4; ++a) {
            if (c4[a].is_zero()) continue;
            for (int k = 0; k < 6; ++k) {
                if (!E[a][k].is_zero()) out[k] = fp3_add(out[k], fp3_mul(c4[a], E[a][k]));
            }
        }
        return out;
    };

    auto test_ruling_family = [&](const std::array<FP3, 6>& U0, const std::array<FP3, 6>& U1,
                                  const std::array<FP3, 6>& U2, const std::array<FP3, 6>& U3) {
        {
            std::array<FP3, 6> p1, p2;
            for (int k = 0; k < 6; ++k) {
                p1[k] = fp3_add(v0[k], U1[k]);
                p2[k] = fp3_add(v0[k], fp3_scale(U1[k], 2));
            }
            if (eval_F_fp3(terms, p1).is_zero() && eval_F_fp3(terms, p2).is_zero()) {
                if (verify_plane_on_F(terms, v0, U1, U3)) {
                    local_planes.insert(plane_from_3pts(v0, U1, U3));
                }
            }
        }
        FP3 y1[7], y2[7], y3[7];
        for (int m = 0; m < 7; ++m) {
            std::array<FP3, 6> w1, w2, pt1, pt2, pt3;
            for (int k = 0; k < 6; ++k) {
                w1[k] = fp3_add(U0[k], fp3_scale(U1[k], m));
                w2[k] = fp3_add(U2[k], fp3_scale(U3[k], m));
                pt1[k] = fp3_add(v0[k], w1[k]);
                pt2[k] = fp3_add(v0[k], fp3_scale(w1[k], 2));
                pt3[k] = fp3_add(v0[k], w2[k]);
            }
            y1[m] = eval_F_fp3(terms, pt1);
            y2[m] = eval_F_fp3(terms, pt2);
            y3[m] = eval_F_fp3(terms, pt3);
        }
        auto interp_deg6 = [](const FP3 y[7]) {
            FP3 diff[7];
            for (int i = 0; i < 7; ++i) diff[i] = y[i];
            FP3 newton[7];
            newton[0] = diff[0];
            for (int step = 1; step <= 6; ++step) {
                for (int i = 0; i <= 6 - step; ++i) diff[i] = fp3_sub(diff[i + 1], diff[i]);
                newton[step] = diff[0];
            }
            UPoly res; res.deg = 6;
            UPoly basis; basis.deg = 0; basis.c[0] = {1, 0, 0};
            int fact = 1;
            for (int k = 0; k <= 6; ++k) {
                if (k > 0) fact = (fact * k) % 13;
                FP3 coeff = fp3_scale(newton[k], INV13[fact]);
                if (!coeff.is_zero()) {
                    for (int d = 0; d <= basis.deg; ++d) {
                        res.c[d] = fp3_add(res.c[d], fp3_mul(coeff, basis.c[d]));
                    }
                }
                if (k < 6) {
                    UPoly nxt; nxt.deg = basis.deg + 1;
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
        };

        UPoly p1 = interp_deg6(y1);
        UPoly p2 = interp_deg6(y2);
        UPoly g = (p1.deg < 0) ? p2 : ((p2.deg < 0) ? p1 : upoly_gcd(p1, p2));
        if (p1.deg >= 0 && p2.deg >= 0 && g.deg <= 0) return;
        UPoly p3 = interp_deg6(y3);
        if (p3.deg >= 0) {
            g = (g.deg < 0 && p1.deg < 0 && p2.deg < 0) ? p3 : upoly_gcd(g, p3);
            if (g.deg <= 0) return;
        }
        if (p1.deg < 0 && p2.deg < 0 && p3.deg < 0) {
            for (int id = 0; id < 2197; ++id) {
                FP3 mu = FP3::from_id(id);
                std::array<FP3, 6> w1, w2;
                for (int k = 0; k < 6; ++k) {
                    w1[k] = fp3_add(U0[k], fp3_mul(mu, U1[k]));
                    w2[k] = fp3_add(U2[k], fp3_mul(mu, U3[k]));
                }
                if (verify_plane_on_F(terms, v0, w1, w2)) {
                    local_planes.insert(plane_from_3pts(v0, w1, w2));
                }
            }
            return;
        }
        if (g.deg > 0) {
            std::vector<FP3> rts;
            find_fp3_roots_deg6(g, rts);
            for (FP3 mu : rts) {
                std::array<FP3, 6> w1, w2;
                for (int k = 0; k < 6; ++k) {
                    w1[k] = fp3_add(U0[k], fp3_mul(mu, U1[k]));
                    w2[k] = fp3_add(U2[k], fp3_mul(mu, U3[k]));
                }
                if (verify_plane_on_F(terms, v0, w1, w2)) {
                    local_planes.insert(plane_from_3pts(v0, w1, w2));
                }
            }
        }
    };

    if (nnz == 4) {
        FP3 d0 = M[nz_idx[0]][nz_idx[0]], d1 = M[nz_idx[1]][nz_idx[1]];
        FP3 d2 = M[nz_idx[2]][nz_idx[2]], d3 = M[nz_idx[3]][nz_idx[3]];
        FP3 det = fp3_mul(fp3_mul(d0, d1), fp3_mul(d2, d3));
        if (SQRT_TAB[det.to_id()] < 0) return;

        int pair_k = -1, sid_a = -1;
        for (int k = 1; k <= 3; ++k) {
            FP3 prod = fp3_neg(fp3_mul(d0, M[nz_idx[k]][nz_idx[k]]));
            int s = SQRT_TAB[prod.to_id()];
            if (s >= 0) { pair_k = k; sid_a = s; break; }
        }
        int rem1 = (pair_k == 1) ? 2 : 1;
        int rem2 = (pair_k == 3) ? 2 : 3;
        FP3 dr1 = M[nz_idx[rem1]][nz_idx[rem1]], dr2 = M[nz_idx[rem2]][nz_idx[rem2]];
        int sid_b = SQRT_TAB[fp3_neg(fp3_mul(dr1, dr2)).to_id()];
        if (sid_b < 0) return;

        FP3 alpha = fp3_mul(FP3::from_id(sid_a), fp3_inv(d0));
        FP3 beta = fp3_mul(FP3::from_id(sid_b), fp3_inv(dr1));
        FP3 inv2 = {7, 0, 0};
        FP3 inv_d0 = fp3_inv(d0), inv_dr1 = fp3_inv(dr1);
        FP3 inv_2a = fp3_mul(inv2, fp3_inv(alpha)), inv_2b = fp3_mul(inv2, fp3_inv(beta));

        auto z_to_vec6 = [&](FP3 z0, FP3 z1, FP3 z2, FP3 z3) {
            FP3 y[4]{};
            FP3 z0_d0 = fp3_mul(z0, inv_d0);
            FP3 nz1_dr1 = fp3_neg(fp3_mul(z1, inv_dr1));
            y[nz_idx[0]] = fp3_mul(fp3_add(z0_d0, z3), inv2);
            y[nz_idx[pair_k]] = fp3_mul(fp3_sub(z0_d0, z3), inv_2a);
            y[nz_idx[rem1]] = fp3_mul(fp3_add(nz1_dr1, z2), inv2);
            y[nz_idx[rem2]] = fp3_mul(fp3_sub(nz1_dr1, z2), inv_2b);
            FP3 c4[4]{};
            for (int a = 0; a < 4; ++a) {
                for (int j = 0; j < 4; ++j) c4[j] = fp3_add(c4[j], fp3_mul(y[a], B[a][j]));
            }
            return build_vec6(c4);
        };

        auto Ze0 = z_to_vec6({1,0,0}, {0,0,0}, {0,0,0}, {0,0,0});
        auto Ze1 = z_to_vec6({0,0,0}, {1,0,0}, {0,0,0}, {0,0,0});
        auto Ze2 = z_to_vec6({0,0,0}, {0,0,0}, {1,0,0}, {0,0,0});
        auto Ze3 = z_to_vec6({0,0,0}, {0,0,0}, {0,0,0}, {1,0,0});
        test_ruling_family(Ze0, Ze1, Ze2, Ze3);
        test_ruling_family(Ze0, Ze2, Ze1, Ze3);
    } else if (nnz == 3) {
        auto V_cone = build_vec6(B[z_idx[0]]);
        FP3 d0 = M[nz_idx[0]][nz_idx[0]], d1 = M[nz_idx[1]][nz_idx[1]], d2 = M[nz_idx[2]][nz_idx[2]];
        FP3 p_y[3]{};
        bool found_pt = false;
        int s01 = SQRT_TAB[fp3_neg(fp3_mul(d0, d1)).to_id()];
        if (s01 >= 0) {
            p_y[0] = FP3::from_id(s01); p_y[1] = d0; p_y[2] = {0, 0, 0}; found_pt = true;
        } else {
            for (int id = 0; id < 2197 && !found_pt; ++id) {
                FP3 t = FP3::from_id(id);
                FP3 rhs = fp3_neg(fp3_mul(d0, fp3_add(fp3_mul(d1, fp3_mul(t, t)), d2)));
                int s = SQRT_TAB[rhs.to_id()];
                if (s >= 0) {
                    p_y[0] = fp3_mul(FP3::from_id(s), fp3_inv(d0));
                    p_y[1] = t; p_y[2] = {1, 0, 0}; found_pt = true;
                }
            }
        }
        if (found_pt) {
            std::array<FP3, 6> pv1, pv2;
            for (int k = 0; k < 6; ++k) {
                pv1[k] = fp3_add(v0[k], V_cone[k]);
                pv2[k] = fp3_add(v0[k], fp3_scale(V_cone[k], 2));
            }
            if (eval_F_fp3(terms, pv1).is_zero() && eval_F_fp3(terms, pv2).is_zero()) {
                int piv_p = (!p_y[0].is_zero()) ? 0 : ((!p_y[1].is_zero()) ? 1 : 2);
                int o1 = (piv_p + 1) % 3, o2 = (piv_p + 2) % 3;
                auto y3_to_vec6 = [&](FP3 a0, FP3 a1, FP3 a2) {
                    FP3 y[4]{};
                    y[nz_idx[0]] = a0; y[nz_idx[1]] = a1; y[nz_idx[2]] = a2;
                    FP3 c4[4]{};
                    for (int a = 0; a < 4; ++a) for (int j = 0; j < 4; ++j) c4[j] = fp3_add(c4[j], fp3_mul(y[a], B[a][j]));
                    return build_vec6(c4);
                };
                auto W_p = y3_to_vec6(p_y[0], p_y[1], p_y[2]);
                if (verify_plane_on_F(terms, v0, V_cone, W_p)) local_planes.insert(plane_from_3pts(v0, V_cone, W_p));
                for (int id = 0; id < 2197; ++id) {
                    FP3 m = FP3::from_id(id);
                    FP3 dir[3]{}; dir[o1] = {1, 0, 0}; dir[o2] = m;
                    FP3 d_arr[3] = {d0, d1, d2};
                    FP3 pd_dot = fp3_add(fp3_mul(d_arr[0], fp3_mul(p_y[0], dir[0])),
                                 fp3_add(fp3_mul(d_arr[1], fp3_mul(p_y[1], dir[1])),
                                         fp3_mul(d_arr[2], fp3_mul(p_y[2], dir[2]))));
                    FP3 q_dir = fp3_add(fp3_mul(d_arr[0], fp3_mul(dir[0], dir[0])),
                                fp3_add(fp3_mul(d_arr[1], fp3_mul(dir[1], dir[1])),
                                        fp3_mul(d_arr[2], fp3_mul(dir[2], dir[2]))));
                    if (q_dir.is_zero()) continue;
                    FP3 t = fp3_neg(fp3_mul(fp3_scale(pd_dot, 2), fp3_inv(q_dir)));
                    FP3 qpt[3];
                    for (int r = 0; r < 3; ++r) qpt[r] = fp3_add(p_y[r], fp3_mul(t, dir[r]));
                    auto W_q = y3_to_vec6(qpt[0], qpt[1], qpt[2]);
                    std::array<FP3, 6> t1;
                    for (int k = 0; k < 6; ++k) t1[k] = fp3_add(v0[k], W_q[k]);
                    if (eval_F_fp3(terms, t1).is_zero() && verify_plane_on_F(terms, v0, V_cone, W_q)) {
                        local_planes.insert(plane_from_3pts(v0, V_cone, W_q));
                    }
                }
            }
        }
    } else {
        auto test_p2_in_p3 = [&](const std::array<FP3, 6>& A0, const std::array<FP3, 6>& A1, const std::array<FP3, 6>& A2) {
            if (verify_plane_on_F(terms, v0, A1, A2)) local_planes.insert(plane_from_3pts(v0, A1, A2));
            for (int id = 0; id < 2197; ++id) {
                FP3 mu = FP3::from_id(id);
                std::array<FP3, 6> u1, pt1;
                for (int k = 0; k < 6; ++k) {
                    u1[k] = fp3_add(A0[k], fp3_mul(mu, A1[k]));
                    pt1[k] = fp3_add(v0[k], u1[k]);
                }
                if (!eval_F_fp3(terms, pt1).is_zero()) continue;
                for (int id2 = 0; id2 < 2197; ++id2) {
                    FP3 nu = FP3::from_id(id2);
                    std::array<FP3, 6> u2, pt2;
                    for (int k = 0; k < 6; ++k) {
                        u2[k] = fp3_add(A1[k], fp3_mul(nu, A2[k]));
                        pt2[k] = fp3_add(v0[k], u2[k]);
                    }
                    if (eval_F_fp3(terms, pt2).is_zero() && verify_plane_on_F(terms, v0, u1, u2)) {
                        local_planes.insert(plane_from_3pts(v0, u1, u2));
                    }
                }
            }
        };
        if (nnz == 2) {
            FP3 d0 = M[nz_idx[0]][nz_idx[0]], d1 = M[nz_idx[1]][nz_idx[1]];
            int s = SQRT_TAB[fp3_neg(fp3_mul(d0, d1)).to_id()];
            if (s >= 0) {
                FP3 alpha = fp3_mul(FP3::from_id(s), fp3_inv(d0));
                auto Z0 = build_vec6(B[z_idx[0]]);
                auto Z1 = build_vec6(B[z_idx[1]]);
                auto N0 = build_vec6(B[nz_idx[0]]);
                auto N1 = build_vec6(B[nz_idx[1]]);
                std::array<FP3, 6> P_plus, P_minus;
                for (int k = 0; k < 6; ++k) {
                    P_plus[k] = fp3_add(fp3_mul(alpha, N0[k]), N1[k]);
                    P_minus[k] = fp3_sub(N1[k], fp3_mul(alpha, N0[k]));
                }
                test_p2_in_p3(P_plus, Z0, Z1);
                test_p2_in_p3(P_minus, Z0, Z1);
            }
        } else if (nnz == 1) {
            test_p2_in_p3(build_vec6(B[z_idx[0]]), build_vec6(B[z_idx[1]]), build_vec6(B[z_idx[2]]));
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <blind_input.txt> <blind_output.json>\n";
        return 1;
    }
    init_tables();
    auto t0 = std::chrono::steady_clock::now();

    std::ifstream fin(argv[1]);
    if (!fin) {
        std::cerr << "Failed to open input: " << argv[1] << "\n";
        return 1;
    }
    int nF = 0;
    fin >> nF;
    std::vector<FTerm> terms;
    terms.reserve(nF);
    for (int i = 0; i < nF; ++i) {
        FTerm t;
        for (int k = 0; k < 6; ++k) fin >> t.m[k];
        fin >> t.c;
        t.c = ((t.c % 13) + 13) % 13;
        if (t.c) terms.push_back(t);
    }

    struct S4Term { int e2, e3, e4, e5, c; };
    std::vector<S4Term> s4_terms;
    for (const auto& t : terms) {
        if (t.m[0] == 0 && t.m[1] == 0) {
            s4_terms.push_back({t.m[2], t.m[3], t.m[4], t.m[5], t.c});
        }
    }

    struct PairTask { int mode; int a, b; };
    std::vector<PairTask> tasks;
    tasks.reserve(1620000);
    for (int a = 0; a < 2197; ++a) {
        FP3 fa = FP3::from_id(a);
        int a1 = fp3_frob(fa, 1).to_id(), a2 = fp3_frob(fa, 2).to_id();
        for (int b = 0; b < 2197; ++b) {
            FP3 fb = FP3::from_id(b);
            int b1 = fp3_frob(fb, 1).to_id(), b2 = fp3_frob(fb, 2).to_id();
            auto p0 = std::make_pair(a, b);
            auto p1 = std::make_pair(a1, b1);
            auto p2 = std::make_pair(a2, b2);
            if (p0 <= p1 && p0 <= p2) tasks.push_back({0, a, b});
        }
        if (a <= a1 && a <= a2) tasks.push_back({1, a, 0});
    }
    tasks.push_back({2, 0, 0});

    static FP3 PW_ALL[2197][7];
    for (int id = 0; id < 2197; ++id) {
        FP3 x = FP3::from_id(id);
        PW_ALL[id][0] = {1, 0, 0};
        for (int e = 1; e <= 6; ++e) PW_ALL[id][e] = fp3_mul(PW_ALL[id][e - 1], x);
    }

    std::vector<std::pair<int, int>> m0_by_e3_e5[7][7];
    for (const auto& st : s4_terms) {
        m0_by_e3_e5[st.e3][st.e5].push_back({st.e4, st.c});
    }

    int nthreads = static_cast<int>(std::max(1u, std::thread::hardware_concurrency()));
    std::vector<std::set<PlaneEq>> thread_planes(nthreads);
    std::vector<uint64_t> thread_pts(nthreads, 0);

    auto worker = [&](int tid) {
        size_t n = tasks.size();
        size_t start = (n * tid) / nthreads;
        size_t end = (n * (tid + 1)) / nthreads;
        std::vector<FP3> rts;
        int prev_a = -1;
        FP3 a_coeff_e5_e4[7][7]{};

        for (size_t idx = start; idx < end; ++idx) {
            const auto& tsk = tasks[idx];
            UPoly g; g.deg = 6;
            FP3 x2{}, x3{}, x4{};
            if (tsk.mode == 0) {
                x2 = {1, 0, 0};
                x3 = FP3::from_id(tsk.a);
                x4 = FP3::from_id(tsk.b);
                if (tsk.a != prev_a) {
                    prev_a = tsk.a;
                    for (int e5 = 0; e5 <= 6; ++e5)
                        for (int e4 = 0; e4 <= 6; ++e4) a_coeff_e5_e4[e5][e4] = {0, 0, 0};
                    for (int e3 = 0; e3 <= 6; ++e3) {
                        FP3 p3 = PW_ALL[tsk.a][e3];
                        for (int e5 = 0; e5 <= 6 - e3; ++e5) {
                            for (auto [e4, c] : m0_by_e3_e5[e3][e5]) {
                                a_coeff_e5_e4[e5][e4] = fp3_add(a_coeff_e5_e4[e5][e4], fp3_scale(p3, c));
                            }
                        }
                    }
                }
                for (int e5 = 0; e5 <= 6; ++e5) {
                    int s0 = 0, s1 = 0, s2 = 0;
                    for (int e4 = 0; e4 <= 6 - e5; ++e4) {
                        FP3 cf = a_coeff_e5_e4[e5][e4];
                        if (!cf.is_zero()) {
                            FP3 pr = fp3_mul(cf, PW_ALL[tsk.b][e4]);
                            s0 += pr.c0; s1 += pr.c1; s2 += pr.c2;
                        }
                    }
                    g.c[e5] = {s0 % 13, s1 % 13, s2 % 13};
                }
            } else if (tsk.mode == 1) {
                x2 = {0, 0, 0}; x3 = {1, 0, 0}; x4 = FP3::from_id(tsk.a);
                for (const auto& st : s4_terms) {
                    if (st.e2 == 0) {
                        g.c[st.e5] = fp3_add(g.c[st.e5], fp3_scale(PW_ALL[tsk.a][st.e4], st.c));
                    }
                }
            } else {
                x2 = {0, 0, 0}; x3 = {0, 0, 0}; x4 = {1, 0, 0};
                for (const auto& st : s4_terms) {
                    if (st.e2 == 0 && st.e3 == 0) {
                        g.c[st.e5] = fp3_add(g.c[st.e5], {st.c, 0, 0});
                    }
                }
            }

            find_fp3_roots_deg6(g, rts);
            for (FP3 x5 : rts) {
                ++thread_pts[tid];
                std::array<FP3, 6> v0 = {{{0,0,0}, {0,0,0}, x2, x3, x4, x5}};
                check_point_for_planes(terms, v0, thread_planes[tid]);
            }
        }
    };

    std::vector<std::thread> pool;
    pool.reserve(nthreads);
    for (int t = 0; t < nthreads; ++t) pool.emplace_back(worker, t);
    for (auto& th : pool) th.join();

    std::array<FP3, 6> v_inf = {{{0,0,0},{0,0,0},{0,0,0},{0,0,0},{0,0,0},{1,0,0}}};
    if (eval_F_fp3(terms, v_inf).is_zero()) check_point_for_planes(terms, v_inf, thread_planes[0]);

    std::set<PlaneEq> all_planes;
    uint64_t tot_pts = 0;
    for (int t = 0; t < nthreads; ++t) {
        tot_pts += thread_pts[t];
        for (const auto& pl : thread_planes[t]) {
            for (int k = 0; k < 3; ++k) {
                PlaneEq conj{};
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 6; ++c) conj[r][c] = fp3_frob(pl[r][c], k);
                rref_3x6_fp3(conj);
                all_planes.insert(conj);
            }
        }
    }

    std::set<PlaneEq> seen;
    std::vector<PlaneEq> orbit_reps;
    for (const auto& pl : all_planes) {
        if (seen.count(pl)) continue;
        orbit_reps.push_back(pl);
        for (int k = 0; k < 3; ++k) {
            PlaneEq conj{};
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 6; ++c) conj[r][c] = fp3_frob(pl[r][c], k);
            rref_3x6_fp3(conj);
            seen.insert(conj);
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t1 - t0).count();

    std::ofstream fout(argv[2]);
    fout << "{\n"
         << "  \"frob_fibers_inspected\": " << tasks.size() << ",\n"
         << "  \"frob_slice_points_inspected\": " << tot_pts << ",\n"
         << "  \"threads\": " << nthreads << ",\n"
         << "  \"elapsed_sec\": " << elapsed << ",\n"
         << "  \"geometric_plane_count\": " << all_planes.size() << ",\n"
         << "  \"orbit_count\": " << orbit_reps.size() << ",\n"
         << "  \"orbits\": [\n";
    for (size_t oi = 0; oi < orbit_reps.size(); ++oi) {
        fout << "    [\n";
        for (int r = 0; r < 3; ++r) {
            fout << "      [";
            for (int c = 0; c < 6; ++c) {
                fout << "[" << orbit_reps[oi][r][c].c0 << "," << orbit_reps[oi][r][c].c1 << "," << orbit_reps[oi][r][c].c2 << "]"
                     << (c < 5 ? "," : "");
            }
            fout << "]" << (r < 2 ? ",\n" : "\n");
        }
        fout << "    ]" << (oi + 1 < orbit_reps.size() ? ",\n" : "\n");
    }
    fout << "  ]\n}\n";
    return 0;
}
