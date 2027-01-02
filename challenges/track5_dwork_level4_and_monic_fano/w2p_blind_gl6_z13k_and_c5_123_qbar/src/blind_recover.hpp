// blind_recover.hpp
// Blind recovery, over F_13 and from the sextic alone, of the split (1,1,2) quadric surfaces lying on
// a sextic fourfold in P^5. Nothing in this file sees the hidden scrambling matrix, the original
// surfaces, or the degree 12 class: the only input is the 462 coefficients of F modulo 13.
//
// Method.
//  1. Every line of P^5 meets a fixed hyperplane H, so enumerating the F_13 points of X cap H and
//     listing the lines of X through each of them finds every F_13 line of X. For a point p the lines
//     through p inside X are the directions v with F(p + t v) identically zero; writing
//     x = w p + sum_i y_i b_i with b_0..b_3 a basis of the tangent hyperplane modulo p turns this into
//     the vanishing of the five forms c_2, ..., c_6 of degrees 2 to 6 on P^3, which is a short
//     cascade of cheap tests.
//  2. Two disjoint lines span a 3-plane. Grouping the disjoint pairs by that 3-plane and keeping the
//     groups with three pairwise disjoint lines gives the candidate rulings, and three pairwise
//     disjoint lines in a 3-plane determine a unique split quadric surface, reconstructed here in the
//     Segre parametrisation directly rather than through its equation.
//  3. A candidate is accepted only when the restriction of F to the reconstructed surface vanishes as
//     a bidegree (6,6) form, that is when all 49 coefficients are zero.
#pragma once

#include "f13.hpp"

#include <cstdio>

namespace br {

using namespace f13;

struct Line { std::array<std::array<int, 6>, 2> b{}; };       // rows in reduced echelon form

// ---- evaluation and polar forms --------------------------------------------------------------
// Monomial values of every degree up to 6 at a point, concatenated by degree.
struct MonVals6 {
    std::vector<int> v;
    std::array<int, 8> off{};
    MonVals6() = default;
    explicit MonVals6(const std::array<int, 6>& x) {
        int tot = 0;
        for (int d = 0; d <= 6; ++d) { off[d] = tot; tot += static_cast<int>(M6()[d].size()); }
        off[7] = tot;
        v.assign(tot, 0);
        v[0] = 1;
        for (int d = 1; d <= 6; ++d) {
            const auto& Md = M6()[d];
            for (size_t k = 0; k < Md.size(); ++k) {
                auto m = Md[k];
                int j = 5; while (m[j] == 0) --j;
                auto par = m; par[j] -= 1;
                v[off[d] + static_cast<int>(k)] = md(v[off[d - 1] + MonsN<6>::index(par)] * x[j]);
            }
        }
    }
};
inline int eval6(const int* F, int d, const MonVals6& mv) {
    int s = 0;
    const int* base = mv.v.data() + mv.off[d];
    int n = static_cast<int>(M6()[d].size());
    for (int i = 0; i < n; ++i) if (F[i]) s += md(F[i]) * base[i];
    return md(s);
}

// Coefficients of the j-th polar form of F at p, as a form of degree j in v:
//   F(p + v) = sum_j P_j(v),   P_j(v) = sum_{|beta| = j} v^beta sum_{alpha >= beta} F_alpha C(alpha, beta) p^{alpha - beta}.
// The index triples and the multinomial coefficients do not depend on p, so they are tabulated once.
struct PolarEntry { int bi, ai, co, rest; };
inline const std::vector<PolarEntry>& polar_entries(int j) {
    static std::vector<std::vector<PolarEntry>> T;
    if (T.empty()) {
        T.resize(7);
        const auto& M6d = M6()[6];
        for (int jj = 0; jj <= 6; ++jj) {
            const auto& Mj = M6()[jj];
            for (size_t bi = 0; bi < Mj.size(); ++bi) {
                const auto& beta = Mj[bi];
                for (size_t ai = 0; ai < M6d.size(); ++ai) {
                    const auto& alpha = M6d[ai];
                    bool ok = true;
                    int co = 1;
                    std::array<int, 6> rest{};
                    for (int c = 0; c < 6; ++c) {
                        if (alpha[c] < beta[c]) { ok = false; break; }
                        co = md(co * static_cast<int>(binom(alpha[c], beta[c]) % 13));
                        rest[c] = alpha[c] - beta[c];
                    }
                    if (!ok || !co) continue;
                    T[jj].push_back({static_cast<int>(bi), static_cast<int>(ai), co, MonsN<6>::index(rest)});
                }
            }
        }
    }
    return T[j];
}
inline void polar_form(const int* F, int j, const MonVals6& mvp, std::vector<int>& out) {
    out.assign(M6()[j].size(), 0);
    const int* restbase = mvp.v.data() + mvp.off[6 - j];
    for (const auto& e : polar_entries(j)) {
        int fa = md(F[e.ai]);
        if (!fa) continue;
        out[e.bi] = md(out[e.bi] + md(fa * e.co) * restbase[e.rest]);
    }
}

// Substitute v = sum_i y_i b_i into a form of degree d in six variables, giving a form of degree d in
// four variables.
inline void subst4(const std::vector<int>& Pd, int d, const int b[4][6], std::vector<int>& out) {
    out.assign(M4()[d].size(), 0);
    const auto& Md = M6()[d];
    for (size_t i = 0; i < Md.size(); ++i) {
        int co = md(Pd[i]);
        if (!co) continue;
        // product over c of (sum_k y_k b[k][c])^{Md[i][c]}
        std::vector<int> acc(1, 1);
        int ad = 0;
        for (int c = 0; c < 6; ++c) for (int e = 0; e < Md[i][c]; ++e) {
            std::vector<int> nxt(M4()[ad + 1].size(), 0);
            const auto& MA = M4()[ad];
            for (size_t t = 0; t < MA.size(); ++t) {
                int av = acc[t];
                if (!av) continue;
                for (int k = 0; k < 4; ++k) {
                    int lv = md(b[k][c]);
                    if (!lv) continue;
                    auto m = MA[t]; m[k] += 1;
                    int id = MonsN<4>::index(m);
                    nxt[id] = md(nxt[id] + av * lv);
                }
            }
            acc.swap(nxt);
            ++ad;
        }
        for (size_t t = 0; t < acc.size(); ++t) if (acc[t]) out[t] = md(out[t] + co * acc[t]);
    }
}

// ---- P^3 point table in four variables ------------------------------------------------------
struct P3Table {
    std::vector<std::array<int, 4>> pts;
    std::vector<std::vector<int>> val;      // val[i] dense on mons_4(0..6), concatenated by degree
    std::vector<int> off;                   // offset of each degree inside val[i]
    P3Table() {
        off.assign(8, 0);
        int tot = 0;
        for (int d = 0; d <= 6; ++d) { off[d] = tot; tot += static_cast<int>(M4()[d].size()); }
        off[7] = tot;
        for (int lead = 0; lead < 4; ++lead) {
            int n = 1; for (int i = 0; i < 3 - lead; ++i) n *= 13;
            for (int code = 0; code < n; ++code) {
                std::array<int, 4> y{};
                y[lead] = 1;
                int cc = code;
                for (int i = lead + 1; i < 4; ++i) { y[i] = cc % 13; cc /= 13; }
                pts.push_back(y);
            }
        }
        val.resize(pts.size());
        for (size_t i = 0; i < pts.size(); ++i) {
            val[i].assign(tot, 0);
            val[i][0] = 1;
            for (int d = 1; d <= 6; ++d) {
                const auto& Md = M4()[d];
                for (size_t k = 0; k < Md.size(); ++k) {
                    auto m = Md[k];
                    int j = 3; while (m[j] == 0) --j;
                    auto par = m; par[j] -= 1;
                    val[i][off[d] + static_cast<int>(k)] = md(val[i][off[d - 1] + MonsN<4>::index(par)] * pts[i][j]);
                }
            }
        }
    }
};
inline const P3Table& p3tab() { static const P3Table T; return T; }

// ---- line search -----------------------------------------------------------------------------
// Enumerate the F_13 points of the hyperplane spanned by hb[0..4] and keep those on X.
inline std::vector<std::array<int, 6>> hyperplane_points_on_X(const int* F, const std::array<std::array<int, 6>, 5>& hb) {
    std::vector<std::array<int, 6>> out;
    const auto& M = M6()[6];
    for (int lead = 0; lead < 5; ++lead) {
        int n = 1; for (int i = 0; i < 4 - lead; ++i) n *= 13;
        for (int code = 0; code < n; ++code) {
            int y[5] = {0, 0, 0, 0, 0};
            y[lead] = 1;
            int cc = code;
            for (int i = lead + 1; i < 5; ++i) { y[i] = cc % 13; cc /= 13; }
            std::array<int, 6> x{};
            for (int c = 0; c < 6; ++c) { int s = 0; for (int k = 0; k < 5; ++k) s += y[k] * hb[k][c]; x[c] = md(s); }
            MonVals6 mv(x);
            if (!eval6(F, 6, mv)) out.push_back(x);
        }
    }
    return out;
}

inline std::vector<Line> find_lines(const int* F, const std::array<std::array<int, 6>, 5>& hb, long long* nodes = nullptr, int* npts = nullptr) {
    std::vector<Line> lines;
    std::set<std::string> seen;
    auto pts = hyperplane_points_on_X(F, hb);
    if (npts) *npts = static_cast<int>(pts.size());
    const auto& T = p3tab();
    // partial derivatives of F, computed once
    std::vector<std::vector<int>> dF(6, std::vector<int>(M6()[5].size(), 0));
    {
        const auto& M = M6()[6];
        for (size_t i = 0; i < M.size(); ++i) {
            int fc = md(F[i]);
            if (!fc) continue;
            for (int c = 0; c < 6; ++c) if (M[i][c]) {
                auto m = M[i]; m[c] -= 1;
                int id = MonsN<6>::index(m);
                dF[c][id] = md(dF[c][id] + fc * M[i][c]);
            }
        }
    }
    for (const auto& p : pts) {
        MonVals6 mvp(p);
        int grad[6];
        for (int c = 0; c < 6; ++c) grad[c] = eval6(dF[c].data(), 5, mvp);
        int gc = -1;
        for (int c = 0; c < 6; ++c) if (grad[c]) { gc = c; break; }
        if (gc < 0) continue;                      // singular point of X: skip (X is smooth)
        // basis of the tangent hyperplane, then a complement of <p> inside it
        std::vector<std::array<int, 6>> tb;
        for (int c = 0; c < 6; ++c) {
            if (c == gc) continue;
            std::array<int, 6> v{};
            v[c] = 1;
            v[gc] = md(-grad[c] * INV[md(grad[gc])]);
            tb.push_back(v);
        }
        // choose four of the five that, with p, span the tangent hyperplane
        std::array<std::array<int, 6>, 4> b{};
        {
            std::vector<std::vector<int>> cur;
            cur.push_back(std::vector<int>(p.begin(), p.end()));
            int have = 0;
            for (size_t i = 0; i < tb.size() && have < 4; ++i) {
                auto trial = cur;
                trial.push_back(std::vector<int>(tb[i].begin(), tb[i].end()));
                if (rank_of(trial, 6) == static_cast<int>(trial.size())) { cur = trial; b[have++] = tb[i]; }
            }
            if (have < 4) continue;
        }
        // The second and third polar forms of F at p, pushed into the four tangent coordinates. They
        // are the cheap part of the cascade: a direction survives them roughly one time in 169.
        int bb[4][6];
        for (int k = 0; k < 4; ++k) for (int c = 0; c < 6; ++c) bb[k][c] = md(b[k][c]);
        std::vector<int> P2, P3, c2, c3;
        polar_form(F, 2, mvp, P2);
        polar_form(F, 3, mvp, P3);
        subst4(P2, 2, bb, c2);
        subst4(P3, 3, bb, c3);
        for (size_t yi = 0; yi < T.pts.size(); ++yi) {
            if (nodes) ++*nodes;
            const int* vv = T.val[yi].data();
            {
                const int* base = vv + T.off[2];
                int s = 0;
                for (size_t k = 0; k < c2.size(); ++k) if (c2[k]) s += c2[k] * base[k];
                if (md(s)) continue;
            }
            {
                const int* base = vv + T.off[3];
                int s = 0;
                for (size_t k = 0; k < c3.size(); ++k) if (c3[k]) s += c3[k] * base[k];
                if (md(s)) continue;
            }
            std::array<int, 6> v{};
            for (int c = 0; c < 6; ++c) { int s = 0; for (int k = 0; k < 4; ++k) s += T.pts[yi][k] * b[k][c]; v[c] = md(s); }
            // full test: F vanishes at seven points of the line, hence identically on it
            bool good = true;
            for (int t = 1; t <= 5 && good; ++t) {
                std::array<int, 6> x{};
                for (int c = 0; c < 6; ++c) x[c] = md(p[c] + t * v[c]);
                MonVals6 mx(x);
                if (eval6(F, 6, mx)) good = false;
            }
            if (good) { MonVals6 mx(v); if (eval6(F, 6, mx)) good = false; }
            if (!good) continue;
            std::vector<std::vector<int>> LL = {std::vector<int>(p.begin(), p.end()), std::vector<int>(v.begin(), v.end())};
            if (rank_of(LL, 6) != 2) continue;
            auto key = span_key(LL);
            if (seen.count(key)) continue;
            seen.insert(key);
            auto bas = span_basis(LL);
            Line L;
            for (int r = 0; r < 2; ++r) for (int c = 0; c < 6; ++c) L.b[r][c] = bas[r][c];
            lines.push_back(L);
        }
    }
    return lines;
}

// ---- surface reconstruction --------------------------------------------------------------------
inline int line_pair_rank(const Line& A, const Line& B) {
    std::vector<std::vector<int>> M;
    for (int r = 0; r < 2; ++r) M.push_back(std::vector<int>(A.b[r].begin(), A.b[r].end()));
    for (int r = 0; r < 2; ++r) M.push_back(std::vector<int>(B.b[r].begin(), B.b[r].end()));
    return rank_of(M, 6);
}

// Reconstruct V from three pairwise disjoint lines spanning a 3-plane. Returns false if degenerate.
inline bool surface_from_three_lines(const Line& A1, const Line& A2, const Line& A3, int V[4][6]) {
    // coordinates of A3's basis in the basis (a0, a1, a2, a3) = (A1 rows, A2 rows)
    std::vector<std::vector<int>> Mt(4, std::vector<int>(6));
    for (int r = 0; r < 2; ++r) for (int c = 0; c < 6; ++c) Mt[r][c] = A1.b[r][c];
    for (int r = 0; r < 2; ++r) for (int c = 0; c < 6; ++c) Mt[2 + r][c] = A2.b[r][c];
    // solve Mt^T a = c for each basis vector c of A3: that is, write c as a combination of the rows
    std::array<std::array<int, 4>, 2> co{};
    for (int k = 0; k < 2; ++k) {
        std::vector<std::vector<int>> Aug(6, std::vector<int>(5, 0));
        for (int c = 0; c < 6; ++c) { for (int r = 0; r < 4; ++r) Aug[c][r] = md(Mt[r][c]); Aug[c][4] = md(A3.b[k][c]); }
        auto piv = rref(Aug, 5);
        if (!piv.empty() && piv.back() == 4) return false;        // not in the span
        std::array<int, 4> sol{};
        for (size_t r = 0; r < piv.size(); ++r) if (piv[r] < 4) sol[piv[r]] = md(Aug[r][4]);
        co[k] = sol;
    }
    // find alpha, beta with the (a0, a1) part of alpha c0 + beta c1 equal to (1,0) and to (0,1)
    int det = md(co[0][0] * co[1][1] - co[1][0] * co[0][1]);
    if (!det) return false;
    int idet = INV[det];
    int w2[2][4], cnt = 0;
    for (int target = 0; target < 2; ++target) {
        int t0 = (target == 0) ? 1 : 0, t1 = (target == 0) ? 0 : 1;
        int al = md((t0 * co[1][1] - t1 * co[1][0]) * idet);
        int be = md((t1 * co[0][0] - t0 * co[0][1]) * idet);
        for (int j = 0; j < 4; ++j) w2[cnt][j] = md(al * co[0][j] + be * co[1][j]);
        ++cnt;
    }
    for (int c = 0; c < 6; ++c) {
        V[0][c] = md(A1.b[0][c]);
        V[1][c] = md(A1.b[1][c]);
        V[2][c] = md(w2[0][2] * A2.b[0][c] + w2[0][3] * A2.b[1][c]);
        V[3][c] = md(w2[1][2] * A2.b[0][c] + w2[1][3] * A2.b[1][c]);
    }
    std::vector<std::vector<int>> chk(4, std::vector<int>(6));
    for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) chk[r][c] = V[r][c];
    return rank_of(chk, 6) == 4;
}

// Restriction of F to the surface as a bidegree (6,6) form; returns true when it vanishes.
inline bool surface_on_X(const int* F, const int V[4][6], int out49[49]) {
    // x_c as a bidegree (1,1) form with coefficients (V0c, V1c, V2c, V3c) on (su, sv, tu, tv)
    // represent bidegree (a,b) forms as (a+1) x (b+1) arrays
    auto bmul = [](const std::vector<int>& A, int aa, int ab, const std::vector<int>& B, int ba, int bb, std::vector<int>& R, int& ra, int& rb) {
        ra = aa + ba; rb = ab + bb;
        R.assign(static_cast<size_t>(ra + 1) * (rb + 1), 0);
        for (int i = 0; i <= aa; ++i) for (int j = 0; j <= ab; ++j) {
            int x = A[static_cast<size_t>(i) * (ab + 1) + j];
            if (!x) continue;
            for (int k = 0; k <= ba; ++k) for (int l = 0; l <= bb; ++l) {
                int y = B[static_cast<size_t>(k) * (bb + 1) + l];
                if (!y) continue;
                size_t id = static_cast<size_t>(i + k) * (rb + 1) + (j + l);
                R[id] = md(R[id] + x * y);
            }
        }
    };
    std::vector<std::vector<int>> xc(6, std::vector<int>(4, 0));
    for (int c = 0; c < 6; ++c) { xc[c][0] = md(V[0][c]); xc[c][1] = md(V[1][c]); xc[c][2] = md(V[2][c]); xc[c][3] = md(V[3][c]); }
    std::vector<int> acc(49, 0);
    const auto& M = M6()[6];
    for (size_t i = 0; i < M.size(); ++i) {
        int fc = md(F[i]);
        if (!fc) continue;
        std::vector<int> cur(1, 1); int ca = 0, cb = 0;
        std::vector<int> tmp; int ta, tb;
        for (int c = 0; c < 6; ++c) for (int e = 0; e < M[i][c]; ++e) { bmul(cur, ca, cb, xc[c], 1, 1, tmp, ta, tb); cur.swap(tmp); ca = ta; cb = tb; }
        for (int k = 0; k < 49; ++k) if (cur[k]) acc[k] = md(acc[k] + fc * cur[k]);
    }
    for (int k = 0; k < 49; ++k) out49[k] = acc[k];
    for (int k = 0; k < 49; ++k) if (acc[k]) return false;
    return true;
}

// Canonical key of a surface: the echelon basis of the two linear forms together with the normalised
// quadric in the four free variables. Depends only on the point set.
inline std::string surface_key(const int V[4][6]) {
    std::vector<std::vector<int>> A(4, std::vector<int>(6));
    for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) A[r][c] = md(V[r][c]);
    auto Acopy = A;
    auto pv = rref(Acopy, 6);
    if (pv.size() != 4) return "";
    std::vector<int> nonpv;
    for (int c = 0; c < 6; ++c) if (std::find(pv.begin(), pv.end(), c) == pv.end()) nonpv.push_back(c);
    std::vector<std::vector<int>> Lm(2, std::vector<int>(6, 0));
    for (int k = 0; k < 2; ++k) { Lm[k][nonpv[k]] = 1; for (int r = 0; r < 4; ++r) Lm[k][pv[r]] = md(-Acopy[r][nonpv[k]]); }
    auto lp = rref(Lm, 6);
    if (lp.size() != 2) return "";
    int freev[4], nf = 0;
    for (int c = 0; c < 6; ++c) if (c != lp[0] && c != lp[1]) freev[nf++] = c;
    // quadric in the free coordinates
    std::vector<std::vector<int>> W(4, std::vector<int>(8, 0));
    for (int r = 0; r < 4; ++r) { for (int i = 0; i < 4; ++i) W[r][i] = md(V[r][freev[i]]); W[r][4 + r] = 1; }
    auto wp = rref(W, 8);
    if (wp.size() != 4) return "";
    for (int i = 0; i < 4; ++i) if (wp[i] != i) return "";
    int zf[4][6];
    for (int r = 0; r < 4; ++r) { for (int c = 0; c < 6; ++c) zf[r][c] = 0; for (int i = 0; i < 4; ++i) zf[r][freev[i]] = md(W[i][4 + r]); }
    std::vector<int> q(M6()[2].size(), 0);
    for (int i = 0; i < 6; ++i) for (int j = i; j < 6; ++j) {
        Mon6 m{}; m[i] += 1; m[j] += 1;
        int id = MonsN<6>::index(m);
        int t03 = (i == j) ? md(zf[0][i] * zf[3][i]) : md(zf[0][i] * zf[3][j] + zf[0][j] * zf[3][i]);
        int t12 = (i == j) ? md(zf[1][i] * zf[2][i]) : md(zf[1][i] * zf[2][j] + zf[1][j] * zf[2][i]);
        q[id] = md(t03 - t12);
    }
    int lead = -1;
    for (size_t i = 0; i < q.size(); ++i) if (q[i]) { lead = static_cast<int>(i); break; }
    if (lead < 0) return "";
    int iv = INV[q[lead]];
    std::string s;
    for (int r = 0; r < 2; ++r) for (int c = 0; c < 6; ++c) s += static_cast<char>('a' + md(Lm[r][c]));
    s += '|';
    for (size_t i = 0; i < q.size(); ++i) s += static_cast<char>('a' + md(q[i] * iv));
    return s;
}

struct RecoveryStats {
    int hyperplane_points = 0;
    long long direction_nodes = 0;
    int lines = 0;
    int disjoint_pairs = 0;
    int planes_with_three = 0;
    int candidates = 0;
    int accepted = 0;
};

inline std::vector<std::array<std::array<int, 6>, 4>> recover_surfaces(const int* F,
                                                                      const std::array<std::array<int, 6>, 5>& hb,
                                                                      RecoveryStats& st) {
    auto lines = find_lines(F, hb, &st.direction_nodes, &st.hyperplane_points);
    st.lines = static_cast<int>(lines.size());
    int n = st.lines;
    std::vector<std::vector<char>> disj(n, std::vector<char>(n, 0));
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) {
        if (line_pair_rank(lines[i], lines[j]) == 4) { disj[i][j] = disj[j][i] = 1; ++st.disjoint_pairs; }
    }
    std::map<std::string, std::set<int>> planes;
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) if (disj[i][j]) {
        std::vector<std::vector<int>> M;
        for (int r = 0; r < 2; ++r) M.push_back(std::vector<int>(lines[i].b[r].begin(), lines[i].b[r].end()));
        for (int r = 0; r < 2; ++r) M.push_back(std::vector<int>(lines[j].b[r].begin(), lines[j].b[r].end()));
        auto key = span_key(M);
        planes[key].insert(i);
        planes[key].insert(j);
    }
    std::vector<std::array<std::array<int, 6>, 4>> out;
    std::set<std::string> tried;
    for (auto& [key, idxs] : planes) {
        std::vector<int> v(idxs.begin(), idxs.end());
        if (v.size() < 3) continue;
        ++st.planes_with_three;
        for (size_t a = 0; a < v.size(); ++a) for (size_t b = a + 1; b < v.size(); ++b) {
            if (!disj[v[a]][v[b]]) continue;
            for (size_t c = b + 1; c < v.size(); ++c) {
                if (!disj[v[a]][v[c]] || !disj[v[b]][v[c]]) continue;
                int V[4][6];
                ++st.candidates;
                if (!surface_from_three_lines(lines[v[a]], lines[v[b]], lines[v[c]], V)) continue;
                auto sk = surface_key(V);
                if (sk.empty() || tried.count(sk)) continue;
                tried.insert(sk);
                int r49[49];
                if (!surface_on_X(F, V, r49)) continue;
                ++st.accepted;
                std::array<std::array<int, 6>, 4> Vo{};
                for (int r = 0; r < 4; ++r) for (int cc = 0; cc < 6; ++cc) Vo[r][cc] = V[r][cc];
                out.push_back(Vo);
            }
        }
    }
    return out;
}

}   // namespace br
