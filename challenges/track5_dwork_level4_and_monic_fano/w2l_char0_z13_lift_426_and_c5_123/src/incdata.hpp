// incdata.hpp
// The incidence scheme Inc of 14 split (1,1,2) quadric surfaces in P^5 with the shared ruling lines
// and transversal intersection points of the Wave 2i witness, and its enhancement Inc+ that carries
// the sextic as well. Everything is assembled over Z / 13^K so that the same code produces
//   - the exact Jacobian over F_13 (K = 1), and
//   - the residuals and the Newton corrections of the 13-adic lift (K up to 16).
//
// Layout of Inc+ (variables):
//   [0, 336)                        V^{(i)}_{r,c}, i = 0..13, r = 0..3, c = 0..5
//   [336, 336 + 2*L)                one affine chart coordinate per side of each shared line
//   [336 + 2*L, nvar_cfg)           4*e affine chart coordinates per intersection-point incidence
//                                   (e = 1 for an F_13 point, e = 2 for a conjugate pair, Weil
//                                    restricted to F_13 / Z_13 coordinates)
//   [nvar_cfg, nvar)                the 461 sextic coefficients other than the normalised one
//
// Layout of Inc+ (equations):
//   [0, 8*L)                        line coincidence: 3x3 minors saying the two ruling lines agree
//   [8*L, neq_cfg)                  point coincidence: 2x2 minors saying the two points agree in P^5
//   [neq_cfg, neq)                  49 per surface: the (6,6) expansion of F along the surface
// The first neq_cfg equations alone define Inc.
#pragma once

#include "ff13.hpp"
#include "zlift.hpp"

#include <map>
#include <set>

namespace w2j {

using zl::u64;
using zl::Z2;
using zl::Jet;
using h41::Mon;
using h41::mons;
using h41::mon_index;

// --------------------------------------------------------------------------------------------
// Split (1,1,2) quadric surface over Z / 13^K.
// --------------------------------------------------------------------------------------------
struct ZSurf {
    std::array<std::array<u64, 6>, 4> V{};
    std::array<std::array<u64, 6>, 2> L{};
    std::array<u64, 21> q2{};
    std::array<int, 4> piv{};
    std::array<int, 2> Lpiv{};
    bool valid = false;
};

inline ZSurf make_zsurf(const std::array<std::array<u64, 6>, 4>& Vin) {
    ZSurf S;
    S.V = Vin;
    // Row reduce [V | I_4] choosing pivots at unit entries (same pivots as mod 13).
    std::array<std::array<u64, 10>, 4> aug{};
    for (int r = 0; r < 4; ++r) {
        for (int c = 0; c < 6; ++c) aug[r][c] = Vin[r][c];
        aug[r][6 + r] = 1;
    }
    int rk = 0;
    for (int c = 0; c < 6 && rk < 4; ++c) {
        int pr = -1;
        for (int r = rk; r < 4; ++r) if (zl::is_unit(aug[r][c])) { pr = r; break; }
        if (pr < 0) continue;
        std::swap(aug[rk], aug[pr]);
        u64 iv = zl::zinv(aug[rk][c]);
        for (int j = 0; j < 10; ++j) aug[rk][j] = zl::zmul(aug[rk][j], iv);
        for (int r = 0; r < 4; ++r) if (r != rk && aug[r][c]) {
            u64 f = aug[r][c];
            for (int j = 0; j < 10; ++j) aug[r][j] = zl::zsub(aug[r][j], zl::zmul(f, aug[rk][j]));
        }
        S.piv[rk++] = c;
    }
    if (rk < 4) return S;
    S.valid = true;
    int li = 0;
    for (int fc = 0; fc < 6; ++fc) {
        bool isp = false;
        for (int r = 0; r < 4; ++r) if (fc == S.piv[r]) isp = true;
        if (isp) continue;
        S.L[li][fc] = 1;
        for (int r = 0; r < 4; ++r) S.L[li][S.piv[r]] = zl::zneg(aug[r][fc]);
        ++li;
    }
    // RREF of the two linear forms.
    int lrk = 0;
    for (int c = 0; c < 6 && lrk < 2; ++c) {
        int pr = -1;
        for (int r = lrk; r < 2; ++r) if (zl::is_unit(S.L[r][c])) { pr = r; break; }
        if (pr < 0) continue;
        std::swap(S.L[lrk], S.L[pr]);
        u64 iv = zl::zinv(S.L[lrk][c]);
        for (int j = 0; j < 6; ++j) S.L[lrk][j] = zl::zmul(S.L[lrk][j], iv);
        for (int r = 0; r < 2; ++r) if (r != lrk && S.L[r][c]) {
            u64 f = S.L[r][c];
            for (int j = 0; j < 6; ++j) S.L[r][j] = zl::zsub(S.L[r][j], zl::zmul(f, S.L[lrk][j]));
        }
        S.Lpiv[lrk] = c;
        ++lrk;
    }
    // q = z0 z3 - z1 z2 in the dual coordinates.
    std::array<std::array<u64, 6>, 4> zf{};
    for (int b = 0; b < 4; ++b)
        for (int r = 0; r < 4; ++r) zf[b][S.piv[r]] = aug[r][6 + b];
    const auto& M2 = mons()[2];
    for (int i = 0; i < 6; ++i)
        for (int j = i; j < 6; ++j) {
            Mon m{}; m[i] += 1; m[j] += 1;
            int idx = mon_index(m);
            u64 t03, t12;
            if (i == j) { t03 = zl::zmul(zf[0][i], zf[3][i]); t12 = zl::zmul(zf[1][i], zf[2][i]); }
            else {
                t03 = zl::zadd(zl::zmul(zf[0][i], zf[3][j]), zl::zmul(zf[0][j], zf[3][i]));
                t12 = zl::zadd(zl::zmul(zf[1][i], zf[2][j]), zl::zmul(zf[1][j], zf[2][i]));
            }
            S.q2[idx] = zl::zsub(t03, t12);
        }
    (void)M2;
    return S;
}

// P^1 chart: chart 0 means (s,t) = (w,1), chart 1 means (s,t) = (1,w).
struct P1Chart { int chart = 0; Z2 w{}; };
inline P1Chart chart_of(Z2 s, Z2 t) {
    P1Chart c;
    bool tunit = (t.a % 13) || (t.b % 13);
    if (tunit) { c.chart = 0; Z2 iv = Z2(0); // invert t in Z2
        // (a + b u)^{-1} = (a - b u) / (a^2 - 2 b^2)
        u64 nrm = zl::zsub(zl::zmul(t.a, t.a), zl::zmul(zl::zfrom(2), zl::zmul(t.b, t.b)));
        if (!zl::is_unit(nrm)) {
            // norm is divisible by 13 although t is a unit: only possible if t is a unit times a
            // non-unit scalar, which cannot happen for a unit of the unramified extension.
            throw std::runtime_error("chart_of: non-unit norm for a unit");
        }
        u64 invn = zl::zinv(nrm);
        iv = Z2(zl::zmul(t.a, invn), zl::zneg(zl::zmul(t.b, invn)));
        c.w = zl::z2mul(s, iv);
    } else {
        c.chart = 1;
        u64 nrm = zl::zsub(zl::zmul(s.a, s.a), zl::zmul(zl::zfrom(2), zl::zmul(s.b, s.b)));
        u64 invn = zl::zinv(nrm);
        Z2 iv = Z2(zl::zmul(s.a, invn), zl::zneg(zl::zmul(s.b, invn)));
        c.w = zl::z2mul(t, iv);
    }
    return c;
}

struct LineInc {
    int a = 0, fa = 0, b = 0, fb = 0;
    int chart_a = 0, chart_b = 0;       // chart of the ruling parameter on each side
    Z2 wa{}, wb{};                      // witness values of the chart coordinates
    int c1 = 0, c2 = 0;                 // pivot columns of the 2x6 matrix of the line
};

struct PtInc {
    int a = 0, b = 0;
    int e = 1;                          // residue degree: 1 for an F_13 point, 2 for a conjugate pair
    int ch[4] = {0, 0, 0, 0};           // charts of (s:t)_a, (u:v)_a, (s:t)_b, (u:v)_b
    Z2 w[4]{};                          // witness values of the four chart coordinates
    int c0 = 0;                         // pivot column in P^5
};

// --------------------------------------------------------------------------------------------
// The full scheme.
// --------------------------------------------------------------------------------------------
struct IncScheme {
    int ns = 0;
    std::vector<LineInc> lines;
    std::vector<PtInc> pts;
    std::vector<int> pt_base;           // variable base of each point incidence
    int nvar_cfg = 0, nvar = 0;
    int neq_cfg = 0, neq = 0;
    int m0 = 0;                         // index of the normalised sextic monomial
    std::vector<int> fvar_of_mon;       // monomial index -> variable id, or -1 for m0
    std::vector<int> mon_of_fvar;

    int var_V(int i, int r, int c) const { return i * 24 + r * 6 + c; }
    int var_line(int j, int side) const { return 24 * ns + 2 * j + side; }
    int var_pt(int m, int which, int comp) const { return pt_base[m] + which * pts[m].e + comp; }
    int eq_line(int j, int k) const { return 8 * j + k; }
    int eq_pt(int m, int k) const { return 8 * static_cast<int>(lines.size()) + pt_eq_base[m] + k; }
    int eq_F(int i, int idx) const { return neq_cfg + 49 * i + idx; }
    std::vector<int> pt_eq_base;
};

// Witness configuration in the variable vector.
struct Config {
    std::vector<u64> x;                  // the variable vector
};

inline std::array<std::array<u64, 6>, 4> read_V(const Config& cfg, const IncScheme& sc, int i) {
    std::array<std::array<u64, 6>, 4> V{};
    for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) V[r][c] = cfg.x[sc.var_V(i, r, c)];
    return V;
}

// --------------------------------------------------------------------------------------------
// Sextic helpers over Z / 13^K.
// --------------------------------------------------------------------------------------------
// (d,d) bidegree forms in ((s,t),(u,v)) stored as (d+1)*(d+1) coefficients, index i*(d+1)+j with
// i the power of s and j the power of u.
struct BiForm {
    int d = 0;
    std::vector<u64> c;
    BiForm() = default;
    explicit BiForm(int dd) : d(dd), c(static_cast<size_t>(dd + 1) * (dd + 1), 0) {}
    u64& at(int i, int j) { return c[static_cast<size_t>(i) * (d + 1) + j]; }
    u64 at(int i, int j) const { return c[static_cast<size_t>(i) * (d + 1) + j]; }
};

// The four coefficients of x_c as a (1,1) form: (1,1) -> V_0, (1,0) -> V_1, (0,1) -> V_2, (0,0) -> V_3.
inline BiForm x_biform(const std::array<std::array<u64, 6>, 4>& V, int c) {
    BiForm B(1);
    B.at(1, 1) = V[0][c]; B.at(1, 0) = V[1][c]; B.at(0, 1) = V[2][c]; B.at(0, 0) = V[3][c];
    return B;
}
inline BiForm bi_mul(const BiForm& A, const BiForm& B) {
    BiForm R(A.d + B.d);
    for (int i = 0; i <= A.d; ++i) for (int j = 0; j <= A.d; ++j) {
        u64 a = A.at(i, j);
        if (!a) continue;
        for (int p = 0; p <= B.d; ++p) for (int q = 0; q <= B.d; ++q) {
            u64 b = B.at(p, q);
            if (!b) continue;
            u64& t = R.at(i + p, j + q);
            t = zl::zadd(t, zl::zmul(a, b));
        }
    }
    return R;
}

// All monomial images m(param) for degrees 0..dmax, indexed [d][monomial index].
inline std::vector<std::vector<BiForm>> mon_biforms(const std::array<std::array<u64, 6>, 4>& V, int dmax) {
    std::vector<BiForm> X(6);
    for (int c = 0; c < 6; ++c) X[c] = x_biform(V, c);
    std::vector<std::vector<BiForm>> out(dmax + 1);
    out[0].assign(1, BiForm(0));
    out[0][0].at(0, 0) = 1;
    for (int d = 1; d <= dmax; ++d) {
        const auto& Md = mons()[d];
        out[d].resize(Md.size());
        for (size_t mi = 0; mi < Md.size(); ++mi) {
            const Mon& m = Md[mi];
            int c = -1;
            for (int k = 0; k < 6; ++k) if (m[k] > 0) { c = k; break; }
            Mon m2 = m; m2[c] -= 1;
            out[d][mi] = bi_mul(out[d - 1][mon_index(m2)], X[c]);
        }
    }
    return out;
}

// --------------------------------------------------------------------------------------------
// Equation assembly. Each row carries the value of the equation and its exact gradient.
// --------------------------------------------------------------------------------------------
struct EqRow {
    u64 val = 0;
    std::vector<std::pair<int, u64>> grad;
};

// Jets for the chart coordinates of a P^1 parameter. The value is read from the variable vector so
// that the same routine serves the witness and every Newton iterate.
inline void chart_jets(int chart, const std::vector<u64>& x, int var0, int e, Jet& s, Jet& t) {
    Jet wj(Z2(x[var0], e == 2 ? x[var0 + 1] : 0));
    wj.g.clear();
    wj.g.push_back({var0, Z2(1)});
    if (e == 2) wj.g.push_back({var0 + 1, Z2(0, 1)});
    if (chart == 0) { s = wj; t = Jet(Z2(1)); }
    else { s = Jet(Z2(1)); t = wj; }
}

class IncBuilder {
public:
    IncScheme sc;
    Config cfg;
    std::vector<ZSurf> surf;             // recomputed from cfg at the current precision
    std::array<u64, 462> F{};            // sextic coefficients at the current point

    void refresh() {
        surf.resize(sc.ns);
        for (int i = 0; i < sc.ns; ++i) surf[i] = make_zsurf(read_V(cfg, sc, i));
        for (int mi = 0; mi < 462; ++mi) F[mi] = (mi == sc.m0) ? 1 : cfg.x[sc.fvar_of_mon[mi]];
    }

    // ---- line incidence rows -------------------------------------------------------------
    void line_rows(int j, std::vector<EqRow>& out) const {
        const LineInc& li = sc.lines[j];
        Jet A[2][6], B[2][6];
        build_line(li.a, li.fa, li.chart_a, sc.var_line(j, 0), A);
        build_line(li.b, li.fb, li.chart_b, sc.var_line(j, 1), B);
        int k = 0;
        for (int r = 0; r < 2; ++r)
            for (int c = 0; c < 6; ++c) {
                if (c == li.c1 || c == li.c2) continue;
                Jet M[3][3] = {{A[0][li.c1], A[0][li.c2], A[0][c]},
                               {A[1][li.c1], A[1][li.c2], A[1][c]},
                               {B[r][li.c1], B[r][li.c2], B[r][c]}};
                Jet d = zl::det3(M);
                push_real(d, out);
                ++k;
            }
    }

    // ---- point incidence rows ------------------------------------------------------------
    void pt_rows(int m, std::vector<EqRow>& out) const {
        const PtInc& pi = sc.pts[m];
        Jet Pa[6], Pb[6];
        build_point(pi.a, pi.ch[0], pi.ch[1], sc.var_pt(m, 0, 0), sc.var_pt(m, 1, 0), pi.e, Pa);
        build_point(pi.b, pi.ch[2], pi.ch[3], sc.var_pt(m, 2, 0), sc.var_pt(m, 3, 0), pi.e, Pb);
        for (int c = 0; c < 6; ++c) {
            if (c == pi.c0) continue;
            Jet d = zl::det2(Pa[pi.c0], Pa[c], Pb[pi.c0], Pb[c]);
            if (pi.e == 1) push_real(d, out); else push_z2(d, out);
        }
    }

    // ---- sextic rows ----------------------------------------------------------------------
    // The 49 coefficients of F(param_i) with exact derivatives in V^{(i)} and in the sextic.
    void sextic_rows(int i, std::vector<EqRow>& out) const {
        auto V = read_V(cfg, sc, i);
        auto MB = mon_biforms(V, 6);
        BiForm G(6);
        for (int mi = 0; mi < 462; ++mi) {
            u64 f = F[mi];
            if (!f) continue;
            const BiForm& b = MB[6][mi];
            for (size_t t = 0; t < b.c.size(); ++t) if (b.c[t]) G.c[t] = zl::zadd(G.c[t], zl::zmul(f, b.c[t]));
        }
        // partial derivatives of F
        std::array<BiForm, 6> dFp;
        const auto& M6 = mons()[6];
        for (int c = 0; c < 6; ++c) {
            BiForm D(5);
            for (int mi = 0; mi < 462; ++mi) {
                u64 f = F[mi];
                if (!f || M6[mi][c] == 0) continue;
                Mon m5 = M6[mi]; m5[c] -= 1;
                u64 coef = zl::zmul(f, zl::zfrom(M6[mi][c]));
                const BiForm& b = MB[5][mon_index(m5)];
                for (size_t t = 0; t < b.c.size(); ++t) if (b.c[t]) D.c[t] = zl::zadd(D.c[t], zl::zmul(coef, b.c[t]));
            }
            dFp[c] = D;
        }
        static const int ar[4] = {1, 1, 0, 0};
        static const int br[4] = {1, 0, 1, 0};
        for (int ii = 0; ii <= 6; ++ii)
            for (int jj = 0; jj <= 6; ++jj) {
                EqRow row;
                row.val = G.at(ii, jj);
                for (int r = 0; r < 4; ++r) {
                    int pi = ii - ar[r], pj = jj - br[r];
                    if (pi < 0 || pj < 0 || pi > 5 || pj > 5) continue;
                    for (int c = 0; c < 6; ++c) {
                        u64 d = dFp[c].at(pi, pj);
                        if (d) row.grad.push_back({sc.var_V(i, r, c), d});
                    }
                }
                for (int mi = 0; mi < 462; ++mi) {
                    if (mi == sc.m0) continue;
                    u64 d = MB[6][mi].at(ii, jj);
                    if (d) row.grad.push_back({sc.fvar_of_mon[mi], d});
                }
                std::sort(row.grad.begin(), row.grad.end());
                // merge duplicates
                std::vector<std::pair<int, u64>> mg;
                for (auto& e : row.grad) {
                    if (!mg.empty() && mg.back().first == e.first) mg.back().second = zl::zadd(mg.back().second, e.second);
                    else mg.push_back(e);
                }
                row.grad.swap(mg);
                out.push_back(std::move(row));
            }
    }

    // All configuration equations (lines then points).
    std::vector<EqRow> cfg_equations() const {
        std::vector<EqRow> out;
        out.reserve(sc.neq_cfg);
        for (size_t j = 0; j < sc.lines.size(); ++j) line_rows(static_cast<int>(j), out);
        for (size_t m = 0; m < sc.pts.size(); ++m) pt_rows(static_cast<int>(m), out);
        return out;
    }
    std::vector<EqRow> all_equations() const {
        std::vector<EqRow> out = cfg_equations();
        for (int i = 0; i < sc.ns; ++i) sextic_rows(i, out);
        return out;
    }
    // Values only (fast path for Newton residuals).
    std::vector<u64> cfg_values() const {
        std::vector<EqRow> r = cfg_equations();
        std::vector<u64> v(r.size());
        for (size_t i = 0; i < r.size(); ++i) v[i] = r[i].val;
        return v;
    }

private:
    void build_line(int si, int fam, int chart, int var0, Jet A[2][6]) const {
        Jet p, q;
        chart_jets(chart, cfg.x, var0, 1, p, q);
        int r0 = (fam == 0) ? 0 : 0, r1 = (fam == 0) ? 2 : 1, r2 = (fam == 0) ? 1 : 2, r3 = 3;
        for (int c = 0; c < 6; ++c) {
            Jet v0(Z2(cfg.x[sc.var_V(si, r0, c)]), sc.var_V(si, r0, c));
            Jet v1(Z2(cfg.x[sc.var_V(si, r1, c)]), sc.var_V(si, r1, c));
            Jet v2(Z2(cfg.x[sc.var_V(si, r2, c)]), sc.var_V(si, r2, c));
            Jet v3(Z2(cfg.x[sc.var_V(si, r3, c)]), sc.var_V(si, r3, c));
            A[0][c] = zl::jadd(zl::jmul(p, v0), zl::jmul(q, v1));
            A[1][c] = zl::jadd(zl::jmul(p, v2), zl::jmul(q, v3));
        }
    }
    void build_point(int si, int chs, int chu, int vars, int varu, int e, Jet P[6]) const {
        Jet s, t, u, v;
        chart_jets(chs, cfg.x, vars, e, s, t);
        chart_jets(chu, cfg.x, varu, e, u, v);
        Jet z[4] = {zl::jmul(s, u), zl::jmul(s, v), zl::jmul(t, u), zl::jmul(t, v)};
        for (int c = 0; c < 6; ++c) {
            Jet acc(Z2(0));
            for (int r = 0; r < 4; ++r) {
                Jet vv(Z2(cfg.x[sc.var_V(si, r, c)]), sc.var_V(si, r, c));
                acc = zl::jadd(acc, zl::jmul(z[r], vv));
            }
            P[c] = acc;
        }
    }
    static void push_real(const Jet& d, std::vector<EqRow>& out) {
        EqRow row;
        row.val = d.v.a;
        for (auto& [var, z] : d.g) if (z.a) row.grad.push_back({var, z.a});
        out.push_back(std::move(row));
    }
    static void push_z2(const Jet& d, std::vector<EqRow>& out) {
        EqRow ra, rb;
        ra.val = d.v.a; rb.val = d.v.b;
        for (auto& [var, z] : d.g) {
            if (z.a) ra.grad.push_back({var, z.a});
            if (z.b) rb.grad.push_back({var, z.b});
        }
        out.push_back(std::move(ra));
        out.push_back(std::move(rb));
    }
};

}  // namespace w2j
