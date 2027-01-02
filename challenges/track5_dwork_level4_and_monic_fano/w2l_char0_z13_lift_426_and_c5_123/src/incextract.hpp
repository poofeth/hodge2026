// incextract.hpp
// Exact extraction of the incidence pattern of the Wave 2i witness over F_13:
//   - the shared ruling lines, each with the family and the ruling parameter on both sides,
//   - the scheme-theoretic pairwise intersections S_i cap S_j = V(q_i|_l, q_j|_l) on the line
//     l = Lambda_i cap Lambda_j, with their exact degree and their points over F_13 or F_169,
//   - the triple intersections, checked to be empty,
// and the construction of the variable and equation layout of Inc and Inc+.
#pragma once

#include "incdata.hpp"

namespace w2j {

// --------------------------------------------------------------------------------------------
// F_169 = F_13[u]/(u^2 - 2) helpers at working precision K = 1 (also valid for any K, the entries
// used here are always F_13 lifts).
// --------------------------------------------------------------------------------------------
inline bool z2_is_zero_mod13(Z2 x) { return (x.a % 13) == 0 && (x.b % 13) == 0; }

// Square root in F_169 of an F_13 element, or of zero. Returns false when the input is not a
// square in F_169 (which cannot happen: every element of F_13 is a square in F_169).
inline bool sqrt_f169(int D, Z2& out) {
    D = ((D % 13) + 13) % 13;
    if (D == 0) { out = Z2(0); return true; }
    for (int t = 0; t < 13; ++t) if (t * t % 13 == D) { out = Z2(static_cast<u64>(t)); return true; }
    // D is a non-square in F_13; since 2 is a non-square, D/2 is a square and sqrt(D) = sqrt(D/2) u.
    int inv2 = 7;  // 2 * 7 = 14 = 1 mod 13
    int H = D * inv2 % 13;
    for (int t = 0; t < 13; ++t) if (t * t % 13 == H) { out = Z2(0, static_cast<u64>(t)); return true; }
    return false;
}

struct P1Pt {
    Z2 s{}, t{};
    bool rational = true;   // lies in P^1(F_13)
};
inline bool p1_equal(const P1Pt& A, const P1Pt& B) {
    Z2 d = zl::z2sub(zl::z2mul(A.s, B.t), zl::z2mul(A.t, B.s));
    return z2_is_zero_mod13(d);
}
inline P1Pt p1_norm(Z2 s, Z2 t) {
    P1Pt p;
    if (!z2_is_zero_mod13(t)) {
        u64 nrm = zl::zsub(zl::zmul(t.a, t.a), zl::zmul(zl::zfrom(2), zl::zmul(t.b, t.b)));
        u64 invn = zl::zinv(nrm);
        Z2 iv(zl::zmul(t.a, invn), zl::zneg(zl::zmul(t.b, invn)));
        p.s = zl::z2mul(s, iv); p.t = Z2(1);
    } else { p.s = Z2(1); p.t = Z2(0); }
    p.rational = ((p.s.b % 13) == 0) && ((p.t.b % 13) == 0);
    return p;
}

// Roots of A s^2 + B s t + C t^2 over F_169, with multiplicity. Returns the number of roots (2 for a
// nonzero form, -1 when the form vanishes identically).
inline int quad_roots(int A, int B, int C, P1Pt r[2]) {
    A = ((A % 13) + 13) % 13; B = ((B % 13) + 13) % 13; C = ((C % 13) + 13) % 13;
    if (!A && !B && !C) return -1;
    if (!A) {
        r[0] = p1_norm(Z2(1), Z2(0));
        if (B) {
            int invB = h41::INV13[B];
            int sv = (13 - C) % 13 * invB % 13;
            r[1] = p1_norm(Z2(static_cast<u64>(sv)), Z2(1));
        } else r[1] = p1_norm(Z2(1), Z2(0));
        return 2;
    }
    int D = ((B * B - 4 * A * C) % 13 + 13) % 13;
    Z2 sq;
    if (!sqrt_f169(D, sq)) throw std::runtime_error("sqrt_f169 failed");
    int inv2A = h41::INV13[2 * A % 13];
    Z2 nb(static_cast<u64>((13 - B) % 13));
    Z2 i2a(static_cast<u64>(inv2A));
    r[0] = p1_norm(zl::z2mul(zl::z2add(nb, sq), i2a), Z2(1));
    r[1] = p1_norm(zl::z2mul(zl::z2sub(nb, sq), i2a), Z2(1));
    return 2;
}

// --------------------------------------------------------------------------------------------
// Witness reading.
// --------------------------------------------------------------------------------------------
struct Witness {
    int ns = 0;
    std::vector<std::array<std::array<u64, 6>, 4>> V;
    std::array<u64, 462> F{};
    std::vector<int> residue_weights;
};

inline Witness read_witness(const std::string& path) {
    std::string js = h41::slurp(path);
    Witness w;
    auto Vv = h41::json_int_array(js, "orbits_V");
    if (Vv.size() % 72 != 0) throw std::runtime_error("orbits_V size");
    w.ns = static_cast<int>(Vv.size() / 72);
    w.V.resize(w.ns);
    size_t p = 0;
    for (int i = 0; i < w.ns; ++i)
        for (int r = 0; r < 4; ++r)
            for (int c = 0; c < 6; ++c) {
                long long c0 = Vv[p], c1 = Vv[p + 1], c2 = Vv[p + 2];
                p += 3;
                if (c1 % 13 || c2 % 13) throw std::runtime_error("witness surface is not F_13 rational");
                w.V[i][r][c] = zl::zfrom(c0);
            }
    auto Fv = h41::json_int_array(js, "F_coeffs");
    if (Fv.size() != 462) throw std::runtime_error("F_coeffs size");
    for (int i = 0; i < 462; ++i) w.F[i] = zl::zfrom(Fv[i]);
    auto rw = h41::json_int_array(js, "residue_weights");
    for (auto v : rw) w.residue_weights.push_back(static_cast<int>(v));
    return w;
}

// --------------------------------------------------------------------------------------------
// Geometry of one pair.
// --------------------------------------------------------------------------------------------
struct PairData {
    int i = 0, j = 0;
    int lin_rank = 0;               // rank of the four linear forms
    bool shared_line = false;
    int deg = 0;                    // degree of S_i cap S_j in the non-line case
    std::vector<P1Pt> common;       // common roots on the line, normalised in P^1(F_169)
    std::array<std::array<u64, 6>, 2> lbasis{};   // basis of the line Lambda_i cap Lambda_j
    std::array<int, 3> qi{}, qj{};  // the two binary quadratics (A, B, C)
};

// Null space of a list of linear forms over F_13, returned as a basis of the solution space.
inline std::vector<std::array<u64, 6>> null6(std::vector<std::array<u64, 6>> forms) {
    int n = static_cast<int>(forms.size());
    std::vector<int> piv;
    int rk = 0;
    for (int c = 0; c < 6 && rk < n; ++c) {
        int pr = -1;
        for (int r = rk; r < n; ++r) if (forms[r][c] % 13) { pr = r; break; }
        if (pr < 0) continue;
        std::swap(forms[rk], forms[pr]);
        u64 iv = zl::zinv(forms[rk][c]);
        for (int k = 0; k < 6; ++k) forms[rk][k] = zl::zmul(forms[rk][k], iv);
        for (int r = 0; r < n; ++r) if (r != rk && forms[r][c]) {
            u64 f = forms[r][c];
            for (int k = 0; k < 6; ++k) forms[r][k] = zl::zsub(forms[r][k], zl::zmul(f, forms[rk][k]));
        }
        piv.push_back(c);
        ++rk;
    }
    std::vector<std::array<u64, 6>> basis;
    for (int c = 0; c < 6; ++c) {
        if (std::find(piv.begin(), piv.end(), c) != piv.end()) continue;
        std::array<u64, 6> v{};
        v[c] = 1;
        for (int r = 0; r < static_cast<int>(piv.size()); ++r) v[piv[r]] = zl::zneg(forms[r][c]);
        basis.push_back(v);
    }
    return basis;
}

inline int q_eval_pair(const std::array<u64, 21>& q, const std::array<u64, 6>& x, const std::array<u64, 6>& y, int which) {
    // which = 0: q(x), 1: the mixed coefficient, 2: q(y)
    const auto& M2 = mons()[2];
    u64 acc = 0;
    for (int idx = 0; idx < 21; ++idx) {
        u64 cf = q[idx];
        if (!cf) continue;
        const Mon& m = M2[idx];
        int a = -1, b = -1;
        for (int k = 0; k < 6; ++k) { if (m[k] == 2) { a = b = k; } else if (m[k] == 1) { if (a < 0) a = k; else b = k; } }
        u64 term = 0;
        if (a == b) {
            if (which == 0) term = zl::zmul(x[a], x[a]);
            else if (which == 1) term = zl::zmul(zl::zfrom(2), zl::zmul(x[a], y[a]));
            else term = zl::zmul(y[a], y[a]);
        } else {
            if (which == 0) term = zl::zmul(x[a], x[b]);
            else if (which == 1) term = zl::zadd(zl::zmul(x[a], y[b]), zl::zmul(y[a], x[b]));
            else term = zl::zmul(y[a], y[b]);
        }
        acc = zl::zadd(acc, zl::zmul(cf, term));
    }
    return static_cast<int>(acc % 13);
}

inline PairData pair_data(const std::vector<ZSurf>& S, int i, int j) {
    PairData P;
    P.i = i; P.j = j;
    std::vector<std::array<u64, 6>> forms = {S[i].L[0], S[i].L[1], S[j].L[0], S[j].L[1]};
    auto basis = null6(forms);
    P.lin_rank = 6 - static_cast<int>(basis.size());
    if (basis.size() != 2) return P;
    P.lbasis[0] = basis[0];
    P.lbasis[1] = basis[1];
    for (int w = 0; w < 3; ++w) {
        P.qi[w] = q_eval_pair(S[i].q2, basis[0], basis[1], w);
        P.qj[w] = q_eval_pair(S[j].q2, basis[0], basis[1], w);
    }
    bool zi = !P.qi[0] && !P.qi[1] && !P.qi[2];
    bool zj = !P.qj[0] && !P.qj[1] && !P.qj[2];
    if (zi && zj) { P.shared_line = true; P.deg = -1; return P; }
    if (zi || zj) throw std::runtime_error("one quadric vanishes on the line and the other does not");
    P1Pt ri[2], rj[2];
    quad_roots(P.qi[0], P.qi[1], P.qi[2], ri);
    quad_roots(P.qj[0], P.qj[1], P.qj[2], rj);
    bool used[2] = {false, false};
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b) {
            if (used[b]) continue;
            if (p1_equal(ri[a], rj[b])) { used[b] = true; P.common.push_back(ri[a]); break; }
        }
    P.deg = static_cast<int>(P.common.size());
    return P;
}

// --------------------------------------------------------------------------------------------
// Dual coordinates of a surface: z_r(p) for p in Lambda.
// --------------------------------------------------------------------------------------------
struct SurfDual {
    std::array<std::array<u64, 6>, 4> zf{};
};
inline SurfDual dual_of(const std::array<std::array<u64, 6>, 4>& Vin) {
    SurfDual D;
    std::array<std::array<u64, 10>, 4> aug{};
    for (int r = 0; r < 4; ++r) {
        for (int c = 0; c < 6; ++c) aug[r][c] = Vin[r][c];
        aug[r][6 + r] = 1;
    }
    std::array<int, 4> piv{};
    int rk = 0;
    for (int c = 0; c < 6 && rk < 4; ++c) {
        int pr = -1;
        for (int r = rk; r < 4; ++r) if (zl::is_unit(aug[r][c])) { pr = r; break; }
        if (pr < 0) continue;
        std::swap(aug[rk], aug[pr]);
        u64 iv = zl::zinv(aug[rk][c]);
        for (int k = 0; k < 10; ++k) aug[rk][k] = zl::zmul(aug[rk][k], iv);
        for (int r = 0; r < 4; ++r) if (r != rk && aug[r][c]) {
            u64 f = aug[r][c];
            for (int k = 0; k < 10; ++k) aug[r][k] = zl::zsub(aug[r][k], zl::zmul(f, aug[rk][k]));
        }
        piv[rk++] = c;
    }
    for (int b = 0; b < 4; ++b)
        for (int r = 0; r < 4; ++r) D.zf[b][piv[r]] = aug[r][6 + b];
    return D;
}

// Parameters ((s:t),(u:v)) of a point of Lambda on the surface, from its dual coordinates.
inline void surf_params(const SurfDual& D, const std::array<Z2, 6>& p, P1Pt& st, P1Pt& uv) {
    Z2 z[4]{};
    for (int r = 0; r < 4; ++r) {
        Z2 acc(0);
        for (int c = 0; c < 6; ++c) if (D.zf[r][c]) acc = zl::z2add(acc, zl::z2scal(p[c], D.zf[r][c]));
        z[r] = acc;
    }
    // z = (s u, s v, t u, t v)
    if (!z2_is_zero_mod13(z[0]) || !z2_is_zero_mod13(z[2])) st = p1_norm(z[0], z[2]);
    else st = p1_norm(z[1], z[3]);
    if (!z2_is_zero_mod13(z[0]) || !z2_is_zero_mod13(z[1])) uv = p1_norm(z[0], z[1]);
    else uv = p1_norm(z[2], z[3]);
}

// --------------------------------------------------------------------------------------------
// Canonical key of a 2-plane in k^6 (used to match ruling lines).
// --------------------------------------------------------------------------------------------
inline std::string plane_key(std::array<std::array<u64, 6>, 2> M) {
    int rk = 0;
    for (int c = 0; c < 6 && rk < 2; ++c) {
        int pr = -1;
        for (int r = rk; r < 2; ++r) if (M[r][c] % 13) { pr = r; break; }
        if (pr < 0) continue;
        std::swap(M[rk], M[pr]);
        u64 iv = zl::zinv(M[rk][c]);
        for (int k = 0; k < 6; ++k) M[rk][k] = zl::zmul(M[rk][k], iv);
        for (int r = 0; r < 2; ++r) if (r != rk && M[r][c]) {
            u64 f = M[r][c];
            for (int k = 0; k < 6; ++k) M[r][k] = zl::zsub(M[r][k], zl::zmul(f, M[rk][k]));
        }
        ++rk;
    }
    std::string s;
    s += static_cast<char>('0' + rk);
    for (int r = 0; r < 2; ++r) for (int c = 0; c < 6; ++c) s += static_cast<char>('a' + (M[r][c] % 13));
    return s;
}

// --------------------------------------------------------------------------------------------
// Build the scheme from the witness (called at K = 1; the layout is precision independent).
// --------------------------------------------------------------------------------------------
struct Extraction {
    IncScheme sc;
    Config cfg;
    std::vector<ZSurf> surf;
    std::vector<SurfDual> dual;
    std::vector<PairData> pairs;
    // per surface: overlap data with strictly earlier surfaces
    struct Overlap {
        std::vector<std::pair<int, int>> lines;   // (family, ruling parameter chart value id in P^1(F_13))
        std::vector<P1Pt> line_param;             // the ruling parameter as a point of P^1
        std::vector<std::pair<P1Pt, P1Pt>> points;// ((s:t),(u:v)) of each earlier intersection point
        std::vector<int> point_deg;               // 1 or 2 (conjugate pair contributes one entry)
    };
    std::vector<Overlap> ov;
    int n_lines = 0, n_pts_incid = 0, n_pt_deg = 0, n_conj = 0;
};

inline Extraction extract(const Witness& w) {
    Extraction E;
    E.sc.ns = w.ns;
    E.surf.resize(w.ns);
    E.dual.resize(w.ns);
    for (int i = 0; i < w.ns; ++i) {
        E.surf[i] = make_zsurf(w.V[i]);
        if (!E.surf[i].valid) throw std::runtime_error("invalid surface in witness");
        E.dual[i] = dual_of(w.V[i]);
    }
    // ---- shared ruling lines -------------------------------------------------------------
    struct RulRec { int surf, fam, pid; };
    std::map<std::string, std::vector<RulRec>> byline;
    for (int i = 0; i < w.ns; ++i)
        for (int fam = 0; fam < 2; ++fam)
            for (int pid = 0; pid <= 13; ++pid) {
                u64 p = (pid == 13) ? 0 : 1, q = (pid == 13) ? 1 : zl::zfrom(pid);
                std::array<std::array<u64, 6>, 2> M{};
                int r0 = 0, r1 = (fam == 0) ? 2 : 1, r2 = (fam == 0) ? 1 : 2, r3 = 3;
                for (int c = 0; c < 6; ++c) {
                    M[0][c] = zl::zadd(zl::zmul(p, w.V[i][r0][c]), zl::zmul(q, w.V[i][r1][c]));
                    M[1][c] = zl::zadd(zl::zmul(p, w.V[i][r2][c]), zl::zmul(q, w.V[i][r3][c]));
                }
                byline[plane_key(M)].push_back({i, fam, pid});
            }
    for (auto& [key, recs] : byline) {
        std::set<int> ss;
        for (auto& r : recs) ss.insert(r.surf);
        if (ss.size() < 2) continue;
        if (ss.size() > 2) throw std::runtime_error("a ruling line is shared by more than two surfaces");
        if (recs.size() != 2) throw std::runtime_error("duplicate ruling parameters on a shared line");
        LineInc li;
        li.a = recs[0].surf; li.fa = recs[0].fam;
        li.b = recs[1].surf; li.fb = recs[1].fam;
        auto setchart = [](int pid, int& ch, Z2& wv) {
            if (pid == 13) { ch = 1; wv = Z2(0); }          // (p,q) = (0,1) -> chart 1 with w = 0
            else { ch = 0; wv = Z2(zl::zfrom(pid)); }        // (p,q) = (1,pid) is chart... see below
        };
        // Chart convention: chart 0 is (p,q) = (w,1), chart 1 is (p,q) = (1,w).
        // The grid uses (p,q) = (1,pid) for pid < 13 and (0,1) for pid = 13.
        (void)setchart;
        if (recs[0].pid == 13) { li.chart_a = 0; li.wa = Z2(0); } else { li.chart_a = 1; li.wa = Z2(zl::zfrom(recs[0].pid)); }
        if (recs[1].pid == 13) { li.chart_b = 0; li.wb = Z2(0); } else { li.chart_b = 1; li.wb = Z2(zl::zfrom(recs[1].pid)); }
        E.sc.lines.push_back(li);
    }
    E.n_lines = static_cast<int>(E.sc.lines.size());
    // choose pivot columns for each line from the witness
    for (auto& li : E.sc.lines) {
        u64 p = (li.chart_a == 0) ? li.wa.a : 1, q = (li.chart_a == 0) ? 1 : li.wa.a;
        std::array<std::array<u64, 6>, 2> M{};
        int r0 = 0, r1 = (li.fa == 0) ? 2 : 1, r2 = (li.fa == 0) ? 1 : 2, r3 = 3;
        for (int c = 0; c < 6; ++c) {
            M[0][c] = zl::zadd(zl::zmul(p, w.V[li.a][r0][c]), zl::zmul(q, w.V[li.a][r1][c]));
            M[1][c] = zl::zadd(zl::zmul(p, w.V[li.a][r2][c]), zl::zmul(q, w.V[li.a][r3][c]));
        }
        bool found = false;
        for (int c1 = 0; c1 < 6 && !found; ++c1)
            for (int c2 = c1 + 1; c2 < 6 && !found; ++c2) {
                u64 d = zl::zsub(zl::zmul(M[0][c1], M[1][c2]), zl::zmul(M[0][c2], M[1][c1]));
                if (zl::is_unit(d)) { li.c1 = c1; li.c2 = c2; found = true; }
            }
        if (!found) throw std::runtime_error("no unit 2x2 minor on a shared line");
    }
    // ---- pairwise intersections ------------------------------------------------------------
    std::vector<std::vector<int>> line_pairs(w.ns, std::vector<int>());
    for (int i = 0; i < w.ns; ++i)
        for (int j = i + 1; j < w.ns; ++j) {
            PairData P = pair_data(E.surf, i, j);
            if (P.lin_rank != 4) throw std::runtime_error("Lambda_i cap Lambda_j is not a line");
            E.pairs.push_back(P);
        }
    // match shared-line pairs with the ruling records
    std::set<std::pair<int, int>> lpairs;
    for (auto& li : E.sc.lines) lpairs.insert({std::min(li.a, li.b), std::max(li.a, li.b)});
    for (auto& P : E.pairs) {
        bool expect = lpairs.count({P.i, P.j}) > 0;
        if (expect != P.shared_line) throw std::runtime_error("shared-line bookkeeping mismatch");
    }
    // ---- intersection points -----------------------------------------------------------------
    for (auto& P : E.pairs) {
        if (P.shared_line) continue;
        if (P.common.empty()) continue;
        if (P.deg == 2 && P.common[0].rational != P.common[1].rational)
            throw std::runtime_error("mixed rationality in a degree 2 intersection");
        bool conj = (P.deg == 2) && !P.common[0].rational;
        int ncreate = conj ? 1 : P.deg;
        for (int k = 0; k < ncreate; ++k) {
            PtInc pi;
            pi.a = P.i; pi.b = P.j;
            pi.e = conj ? 2 : 1;
            std::array<Z2, 6> pt{};
            for (int c = 0; c < 6; ++c)
                pt[c] = zl::z2add(zl::z2scal(P.common[k].s, P.lbasis[0][c]), zl::z2scal(P.common[k].t, P.lbasis[1][c]));
            P1Pt sa, ua, sb, ub;
            surf_params(E.dual[P.i], pt, sa, ua);
            surf_params(E.dual[P.j], pt, sb, ub);
            const P1Pt* src[4] = {&sa, &ua, &sb, &ub};
            for (int q = 0; q < 4; ++q) {
                P1Chart ch = chart_of(src[q]->s, src[q]->t);
                pi.ch[q] = ch.chart;
                pi.w[q] = ch.w;
            }
            int c0 = -1;
            for (int c = 0; c < 6; ++c) if (!z2_is_zero_mod13(pt[c])) { c0 = c; break; }
            if (c0 < 0) throw std::runtime_error("zero intersection point");
            pi.c0 = c0;
            E.sc.pts.push_back(pi);
            if (conj) ++E.n_conj;
        }
    }
    E.n_pts_incid = static_cast<int>(E.sc.pts.size());
    E.n_pt_deg = 0;
    for (auto& p : E.sc.pts) E.n_pt_deg += p.e;
    // ---- layout ------------------------------------------------------------------------------
    E.sc.pt_base.resize(E.sc.pts.size());
    E.sc.pt_eq_base.resize(E.sc.pts.size());
    int base = 24 * E.sc.ns + 2 * E.n_lines;
    int ebase = 0;
    for (size_t m = 0; m < E.sc.pts.size(); ++m) {
        E.sc.pt_base[m] = base;
        base += 4 * E.sc.pts[m].e;
        E.sc.pt_eq_base[m] = ebase;
        ebase += 5 * E.sc.pts[m].e;
    }
    E.sc.nvar_cfg = base;
    E.sc.neq_cfg = 8 * E.n_lines + ebase;
    // the normalised sextic monomial: the first index where F is a unit
    E.sc.m0 = -1;
    for (int mi = 0; mi < 462; ++mi) if (zl::is_unit(w.F[mi])) { E.sc.m0 = mi; break; }
    if (E.sc.m0 < 0) throw std::runtime_error("sextic has no unit coefficient");
    E.sc.fvar_of_mon.assign(462, -1);
    int fv = E.sc.nvar_cfg;
    for (int mi = 0; mi < 462; ++mi) {
        if (mi == E.sc.m0) continue;
        E.sc.fvar_of_mon[mi] = fv++;
        E.sc.mon_of_fvar.push_back(mi);
    }
    E.sc.nvar = fv;
    E.sc.neq = E.sc.neq_cfg + 49 * E.sc.ns;
    // ---- witness variable vector ---------------------------------------------------------------
    E.cfg.x.assign(E.sc.nvar, 0);
    for (int i = 0; i < w.ns; ++i)
        for (int r = 0; r < 4; ++r)
            for (int c = 0; c < 6; ++c) E.cfg.x[E.sc.var_V(i, r, c)] = w.V[i][r][c];
    for (int j = 0; j < E.n_lines; ++j) {
        E.cfg.x[E.sc.var_line(j, 0)] = E.sc.lines[j].wa.a;
        E.cfg.x[E.sc.var_line(j, 1)] = E.sc.lines[j].wb.a;
    }
    for (size_t m = 0; m < E.sc.pts.size(); ++m)
        for (int q = 0; q < 4; ++q) {
            E.cfg.x[E.sc.var_pt(static_cast<int>(m), q, 0)] = E.sc.pts[m].w[q].a;
            if (E.sc.pts[m].e == 2) E.cfg.x[E.sc.var_pt(static_cast<int>(m), q, 1)] = E.sc.pts[m].w[q].b;
        }
    // normalise F so that coefficient m0 is one
    u64 scale = zl::zinv(w.F[E.sc.m0]);
    for (int mi = 0; mi < 462; ++mi) {
        if (mi == E.sc.m0) continue;
        E.cfg.x[E.sc.fvar_of_mon[mi]] = zl::zmul(w.F[mi], scale);
    }
    // ---- per surface overlap data with earlier surfaces -------------------------------------
    E.ov.assign(w.ns, Extraction::Overlap{});
    for (int j = 0; j < E.n_lines; ++j) {
        const LineInc& li = E.sc.lines[j];
        int later = std::max(li.a, li.b), earlier = std::min(li.a, li.b);
        int fam = (later == li.a) ? li.fa : li.fb;
        int ch = (later == li.a) ? li.chart_a : li.chart_b;
        Z2 wv = (later == li.a) ? li.wa : li.wb;
        P1Pt pp = (ch == 0) ? p1_norm(wv, Z2(1)) : p1_norm(Z2(1), wv);
        E.ov[later].lines.push_back({fam, earlier});
        E.ov[later].line_param.push_back(pp);
    }
    for (size_t m = 0; m < E.sc.pts.size(); ++m) {
        const PtInc& pi = E.sc.pts[m];
        int later = std::max(pi.a, pi.b);
        bool a_is_later = (later == pi.a);
        P1Pt st = (a_is_later) ? ((pi.ch[0] == 0) ? p1_norm(pi.w[0], Z2(1)) : p1_norm(Z2(1), pi.w[0]))
                               : ((pi.ch[2] == 0) ? p1_norm(pi.w[2], Z2(1)) : p1_norm(Z2(1), pi.w[2]));
        P1Pt uv = (a_is_later) ? ((pi.ch[1] == 0) ? p1_norm(pi.w[1], Z2(1)) : p1_norm(Z2(1), pi.w[1]))
                               : ((pi.ch[3] == 0) ? p1_norm(pi.w[3], Z2(1)) : p1_norm(Z2(1), pi.w[3]));
        E.ov[later].points.push_back({st, uv});
        E.ov[later].point_deg.push_back(pi.e);
    }
    return E;
}

}  // namespace w2j
