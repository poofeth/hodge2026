// cfg426.hpp  (Wave 2i Thread 5i)
// Shared helpers for configurations of F_13-rational split (1,1,2) quadric surfaces: small F_13 linear
// algebra, rulings, exact (h, nb, E) evaluation, intersections of a new P^3 with existing P^3s,
// bundles of point conditions (rational points and F_{13^2} conjugate pairs), quadric search, and
// construction of a split quadric surface from a quadric containing a rational line.
#pragma once
#include "ff13.hpp"
#include "quadsurf.hpp"
#include "jacring.hpp"
#include <atomic>
#include <chrono>
#include <functional>
#include <iostream>
#include <memory>
#include <mutex>
#include <random>
#include <set>
#include <tuple>
namespace cfg {
using namespace h41;
static int g_threads = 4;
template <class Fn>
static void parallel_for(size_t n, Fn&& f) {
    int T = std::max(1, g_threads);
    std::vector<std::thread> pool;
    std::atomic<size_t> next{0};
    for (int t = 0; t < T; ++t)
        pool.emplace_back([&]() {
            while (true) {
                size_t i = next.fetch_add(1);
                if (i >= n) break;
                f(i);
            }
        });
    for (auto& th : pool) th.join();
}
static uint64_t mix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

using IV = std::vector<int>;
static IV toI(const Vec6& a) { IV r(6); for (int k = 0; k < 6; ++k) { if (!a[k].is_f13()) throw std::runtime_error("non-rational"); r[k] = a[k].c0; } return r; }
static Vec6 toV(const IV& a) { Vec6 r{}; for (int k = 0; k < 6; ++k) r[k] = FP3::k(a[k]); return r; }
static int dot6(const IV& a, const IV& b) { int s = 0; for (int k = 0; k < 6; ++k) s += a[k] * b[k]; return md(s); }
static IV lin(const std::vector<IV>& W, const IV& c) {   // sum c_r W_r
    IV x(6, 0);
    for (size_t r = 0; r < W.size(); ++r) if (c[r]) for (int k = 0; k < 6; ++k) x[k] = md(x[k] + c[r] * W[r][k]);
    return x;
}
static std::vector<IV> nullspace13(std::vector<IV> A, int nc) {
    int nr = static_cast<int>(A.size()), rk = 0;
    std::vector<int> piv;
    for (int c = 0; c < nc && rk < nr; ++c) {
        int p = -1;
        for (int r = rk; r < nr; ++r) if (md(A[r][c])) { p = r; break; }
        if (p < 0) continue;
        std::swap(A[rk], A[p]);
        int iv = INV13[md(A[rk][c])];
        for (int j = 0; j < nc; ++j) A[rk][j] = md(A[rk][j] * iv);
        for (int r = 0; r < nr; ++r) if (r != rk && md(A[r][c])) {
            int f = md(A[r][c]);
            for (int j = 0; j < nc; ++j) A[r][j] = md(A[r][j] - f * A[rk][j]);
        }
        piv.push_back(c); ++rk;
    }
    std::vector<char> isp(nc, 0);
    for (int c : piv) isp[c] = 1;
    std::vector<IV> basis;
    for (int fc = 0; fc < nc; ++fc) if (!isp[fc]) {
        IV v(nc, 0); v[fc] = 1;
        for (int r = 0; r < rk; ++r) v[piv[r]] = md(-A[r][fc]);
        basis.push_back(v);
    }
    return basis;
}
static IV normalize(IV v) {
    for (size_t i = 0; i < v.size(); ++i) if (md(v[i])) { int iv = INV13[md(v[i])]; for (auto& x : v) x = md(x * iv); break; }
    return v;
}
static int q2eval(const QuadSurf& S, const IV& x) { FP3 r = eval_q2(S, toV(x)); return r.c0; }
static bool on_surf(const QuadSurf& S, const IV& x) { return pt_on_surf(S, toV(x)); }
static bool on_line(const IV& P0, const IV& P1, const IV& x) {
    std::vector<std::vector<int>> M = {P0, P1, x};
    return rank13(M) <= 2;
}

// ---------------------------------------------------------------------------------------------
// Configuration state.
// ---------------------------------------------------------------------------------------------
struct SInfo {
    QuadSurf S;
    std::set<int> used;            // family-0 ruling parameters used as shared lines (0..13)
    std::vector<IV> pts;           // incidence points on this surface
};
struct Node {
    std::vector<SInfo> s;
    std::shared_ptr<RREF462> rr;
    int h = 0, nb = 0, E = 0, L = 0, P = 0;
    std::vector<std::string> log;
};
static IV ruling0(const QuadSurf& S, int pid, IV& P0, IV& P1) {
    Vec6 A, B;
    ruling_line13(S, 0, pid, A, B);
    P0 = toI(A); P1 = toI(B);
    return P0;
}
// pid of a family-0 ruling equal to span(P0,P1), or -1.
static int find_pid(const QuadSurf& S, const IV& P0, const IV& P1) {
    for (int pid = 0; pid < 14; ++pid) {
        IV A, B; ruling0(S, pid, A, B);
        if (on_line(A, B, P0) && on_line(A, B, P1)) return pid;
    }
    return -1;
}
// A ruling of S_a is usable for sharing if unused and it contains none of S_a's incidence points.
static bool ruling_ok(const SInfo& si, int pid) {
    if (si.used.count(pid)) return false;
    IV A, B; ruling0(si.S, pid, A, B);
    for (const auto& p : si.pts) if (on_line(A, B, p)) return false;
    return true;
}

// Evaluate a configuration: h, nb (random F in (I_Z)_6), E.
struct Eval { bool ok = false; int h = 0, nb = 0, E = 0; std::shared_ptr<RREF462> rr; };

// ---------------------------------------------------------------------------------------------
// Generic joint rank over F_{13^3}. For h < 461 the member F of (I_Z)_6 is taken over F_{13^3}
// (F = v0 + t v1 + t^2 v2 with three random F_13 members), so a degeneracy that costs one condition over
// F_13 (probability 1/13) now has probability 1/2197. Rational surfaces only.
// ---------------------------------------------------------------------------------------------
using Sextic3 = std::array<FP3, 462>;
struct RREF462x3 {
    std::vector<std::array<FP3, 462>> row;
    std::array<uint8_t, 462> has{};
    int rk = 0;
    RREF462x3() : row(462) {}
    bool insert(std::array<FP3, 462> r) {
        for (int c = 0; c < 462; ++c) {
            if (r[c].is_zero()) continue;
            if (!has[c]) {
                FP3 iv = inv(r[c]);
                for (int j = c; j < 462; ++j) row[c][j] = mul(r[j], iv);
                has[c] = 1; ++rk;
                return true;
            }
            FP3 f = r[c];
            for (int j = c; j < 462; ++j) if (!row[c][j].is_zero()) r[j] = sub(r[j], mul(f, row[c][j]));
        }
        return false;
    }
};
static NBResult compute_nb_rank3(const std::vector<QuadSurf>& orbs, const Sextic3& F) {
    NBResult res;
    std::vector<std::pair<Mon, FP3>> terms;
    const auto& M6 = mons()[6];
    for (int i = 0; i < 462; ++i) if (!F[i].is_zero()) terms.push_back({M6[i], F[i]});
    RREF462x3 rr;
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
                    for (int k = 0; k < 6; ++k) if (tm.first[k] > 0) {
                        FP3 pr = mul(tm.second, FP3::k(tm.first[k]));
                        for (int j = 0; j < 6; ++j) { int e = tm.first[j] - (j == k ? 1 : 0); if (e) pr = mul(pr, pw[j][e]); }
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
            std::array<FP3, 462> r{};
            for (int mi = 0; mi < 462; ++mi) {
                FP3 acc{};
                for (int gg = 0; gg < 49; ++gg) if (!dual[gg].is_zero()) acc = add(acc, mul(dual[gg], ev[gg][mi]));
                r[mi] = acc;
            }
            rr.insert(r);
        }
    }
    res.nb_rk = rr.rk;
    return res;
}
static Sextic3 random_member3(const RREF462& rr, std::mt19937& rng) {
    Sextic3 F{};
    for (int p = 0; p < 3; ++p) {
        Sextic v = rr.random_nullvec(rng);
        for (int i = 0; i < 462; ++i) {
            int x = md(v[i]);
            if (p == 0) F[i].c0 = (F[i].c0 + x) % 13;
            else if (p == 1) F[i].c1 = (F[i].c1 + x) % 13;
            else F[i].c2 = (F[i].c2 + x) % 13;
        }
    }
    return F;
}

// nb depends on the member F of (I_Z)_6 and is lower semicontinuous: over F_13 a random member is singular at a grid
// point of Z about 85 percent of the time (a point of a shared line is singular after 2 conditions, so about 8 percent
// per line), and the nonsingular members often have smaller rank than the generic one. So when (I_Z)_6 has dimension
// > 1 the evaluation takes the maximum nb over up to `tries` random members and stops early at `target_nb`.
static Eval evaluate(const Node& nd, const QuadSurf& Sn, uint64_t seed, int target_nb = 1 << 30, int tries_max = 10) {
    Eval ev;
    auto rr = std::make_shared<RREF462>(*nd.rr);
    insert_surface_conditions(Sn, *rr);
    ev.h = rr->rk;
    if (ev.h > 461) return ev;
    std::vector<QuadSurf> orbs;
    for (const auto& x : nd.s) orbs.push_back(x.S);
    orbs.push_back(Sn);
    int tries = (ev.h < 461) ? 2 : 1;
    (void)tries_max;
    int best = -1;
    for (int t = 0; t < tries; ++t) {
        std::mt19937 rng(static_cast<uint32_t>(seed + 7919u * t));
        NBResult nbr;
        if (ev.h < 461) nbr = compute_nb_rank3(orbs, random_member3(*rr, rng));
        else nbr = compute_nb_rank(orbs, rr->random_nullvec(rng));
        if (!nbr.smooth_on_Z) continue;
        best = std::max(best, nbr.nb_rk);
        if (best >= target_nb) break;
    }
    if (best < 0) return ev;
    ev.ok = true; ev.nb = best; ev.E = ev.h - 35 - ev.nb; ev.rr = rr;
    return ev;
}
static Eval evaluate_all(const std::vector<QuadSurf>& orbs, uint64_t seed, int tries_max = 16) {
    Eval ev;
    auto rr = std::make_shared<RREF462>();
    for (const auto& S : orbs) insert_surface_conditions(S, *rr);
    ev.h = rr->rk;
    int tries = (ev.h < 461) ? 3 : 1;
    (void)tries_max;
    int best = -1;
    for (int t = 0; t < tries; ++t) {
        std::mt19937 rng(static_cast<uint32_t>(seed + 7919u * t));
        NBResult nbr;
        if (ev.h < 461) nbr = compute_nb_rank3(orbs, random_member3(*rr, rng));
        else nbr = compute_nb_rank(orbs, rr->random_nullvec(rng));
        if (!nbr.smooth_on_Z) continue;
        best = std::max(best, nbr.nb_rk);
    }
    if (best < 0) return ev;
    ev.ok = true; ev.nb = best; ev.E = ev.h - 35 - ev.nb; ev.rr = rr;
    return ev;
}

// Cheap necessary test for smoothness of V(F): no F_13-point of P^5 with F = dF = 0 (13 does not divide 6, so
// F(x) = 0 follows from dF(x) = 0 by Euler). Exact; the full test is R(F)_25 = 0.
static bool no_rational_singular_point(const Sextic& F) {
    auto terms = sextic_terms(F);
    std::vector<std::vector<Term>> dterms(6);
    for (const auto& t : terms) for (int k = 0; k < 6; ++k) if (t.m[k]) { Term d = t; d.m[k] -= 1; d.c = md(t.c * t.m[k]); dterms[k].push_back(d); }
    auto evd = [&](const std::vector<Term>& tt, const std::array<int, 6>& x) {
        int pw[6][7];
        for (int k = 0; k < 6; ++k) { pw[k][0] = 1; for (int e = 1; e <= 6; ++e) pw[k][e] = pw[k][e - 1] * x[k] % 13; }
        int s2 = 0;
        for (const auto& t : tt) { int pr = t.c; for (int k = 0; k < 6; ++k) if (t.m[k]) pr = pr * pw[k][t.m[k]] % 13; s2 += pr; }
        return s2 % 13;
    };
    // points of P^5(F_13): first nonzero coordinate 1
    std::array<int, 6> x{};
    for (int lead = 0; lead < 6; ++lead) {
        long long cnt = 1; for (int k = lead + 1; k < 6; ++k) cnt *= 13;
        for (long long c = 0; c < cnt; ++c) {
            x.fill(0); x[lead] = 1;
            long long r = c;
            for (int k = lead + 1; k < 6; ++k) { x[k] = static_cast<int>(r % 13); r /= 13; }
            if (evd(terms, x)) continue;
            bool sing = true;
            for (int k = 0; k < 6 && sing; ++k) if (evd(dterms[k], x)) sing = false;
            if (sing) return false;
        }
    }
    return true;
}

// ---------------------------------------------------------------------------------------------
// Lambda = span(W) geometry: intersections with the existing P^3s and bundles of conditions.
// ---------------------------------------------------------------------------------------------
// Monomials z_i z_j (i <= j) of the 4 coordinates on Lambda.
static const int QI[10] = {0, 0, 0, 0, 1, 1, 1, 2, 2, 3};
static const int QJ[10] = {0, 1, 2, 3, 1, 2, 3, 2, 3, 3};
static IV quad_row(const IV& y, const std::vector<int>& allowed) {
    IV r(allowed.size());
    for (size_t k = 0; k < allowed.size(); ++k) r[k] = md(y[QI[allowed[k]]] * y[QJ[allowed[k]]]);
    return r;
}
struct Bundle { int c = -1; int sz = 0; IV rows[2]; IV X; bool tangent = false; };
struct LamInfo {
    bool ok = false;
    std::vector<Bundle> bundles;      // hit candidates (1 or 2 rows each)
    std::vector<IV> tangent_rows;     // rows of tangent points (must not be hit)
};
// W: basis of Lambda (4 vectors). sources: surfaces whose Lambda must meet Lambda exactly in the shared line.
// allowed: monomials of the new quadric. Returns bundles from every other surface.
static LamInfo lambda_info(const Node& nd, const std::vector<IV>& W, const std::vector<int>& sources, const std::vector<int>& allowed,
                           const std::vector<std::pair<IV, IV>>& own_lines) {
    LamInfo li;
    {
        std::vector<std::vector<int>> M(W.begin(), W.end());
        if (rank13(M) != 4) return li;
    }
    for (size_t c = 0; c < nd.s.size(); ++c) {
        const QuadSurf& Sc = nd.s[c].S;
        IV L0 = toI(Sc.L[0]), L1 = toI(Sc.L[1]);
        std::vector<IV> M(2, IV(4));
        for (int r = 0; r < 4; ++r) { M[0][r] = dot6(L0, W[r]); M[1][r] = dot6(L1, W[r]); }
        auto ker = nullspace13(M, 4);
        if (ker.size() != 2) return li;   // Lambda cap Lambda_c must be a line
        bool is_src = std::find(sources.begin(), sources.end(), static_cast<int>(c)) != sources.end();
        if (is_src) continue;
        IV Px = lin(W, ker[0]), Qx = lin(W, ker[1]);
        IV Sx(6); for (int k = 0; k < 6; ++k) Sx[k] = md(Px[k] + Qx[k]);
        int b00 = q2eval(Sc, Px), b11 = q2eval(Sc, Qx), b01 = md(q2eval(Sc, Sx) - b00 - b11);
        if (!b00 && !b01 && !b11) return li;   // a line of S_c inside Lambda: special position, reject
        // Points of S_c on m_c: roots of b00 s^2 + b01 s t + b11 t^2.
        std::vector<std::pair<int, int>> roots;
        for (int s = 0; s <= 13; ++s) {
            int a = (s == 13) ? 0 : 1, b = (s == 13) ? 1 : s;
            if (md(b00 * a * a + b01 * a * b + b11 * b * b) == 0) roots.push_back({a, b});
        }
        int disc = md(b01 * b01 - 4 * b00 * b11);
        auto ycoord = [&](int a, int b) { IV y(4); for (int r = 0; r < 4; ++r) y[r] = md(a * ker[0][r] + b * ker[1][r]); return y; };
        auto on_own_line = [&](const IV& X) {
            for (const auto& pr : own_lines) if (on_line(pr.first, pr.second, X)) return true;
            return false;
        };
        if (disc == 0) {
            // tangent point: record as forbidden
            IV y = ycoord(roots[0].first, roots[0].second);
            IV X = lin(W, y);
            if (on_own_line(X)) return li;
            li.tangent_rows.push_back(quad_row(y, allowed));
            continue;
        }
        if (roots.size() == 2) {
            for (auto [a, b] : roots) {
                IV y = ycoord(a, b);
                IV X = lin(W, y);
                if (on_own_line(X)) return li;   // forced triple point
                // a point already on another surface would be a triple point
                bool dbl = false;
                for (size_t d = 0; d < nd.s.size() && !dbl; ++d) if (d != c && on_surf(nd.s[d].S, X)) dbl = true;
                Bundle bd; bd.c = static_cast<int>(c); bd.sz = 1; bd.rows[0] = quad_row(y, allowed); bd.X = X;
                if (dbl) { bd.tangent = true; li.tangent_rows.push_back(bd.rows[0]); continue; }
                li.bundles.push_back(bd);
            }
        } else {
            // conjugate pair over F_{13^2}: q|_m proportional to (b00, b01, b11)
            IV rP = quad_row(ker[0], allowed), rQ = quad_row(ker[1], allowed);
            IV ys(4); for (int r = 0; r < 4; ++r) ys[r] = md(ker[0][r] + ker[1][r]);
            IV rS = quad_row(ys, allowed);
            IV rM(allowed.size());
            for (size_t k = 0; k < allowed.size(); ++k) rM[k] = md(rS[k] - rP[k] - rQ[k]);
            // rows: rM*b11 - rQ*b01, rQ*b00 - rP*b11, rP*b01 - rM*b00 ; keep two independent ones
            std::vector<IV> cand(3, IV(allowed.size()));
            for (size_t k = 0; k < allowed.size(); ++k) {
                cand[0][k] = md(rM[k] * b11 - rQ[k] * b01);
                cand[1][k] = md(rQ[k] * b00 - rP[k] * b11);
                cand[2][k] = md(rP[k] * b01 - rM[k] * b00);
            }
            Bundle bd; bd.c = static_cast<int>(c); bd.sz = 2;
            int got = 0;
            std::vector<std::vector<int>> acc;
            for (int t = 0; t < 3 && got < 2; ++t) {
                auto tmp = acc; tmp.push_back(cand[t]);
                if (rank13(tmp) > got) { acc = tmp; bd.rows[got++] = cand[t]; }
            }
            if (got < 2) continue;   // the pair imposes fewer conditions (degenerate): ignore
            li.bundles.push_back(bd);
        }
    }
    li.ok = true;
    return li;
}

struct QCand { IV coef; int hits = 0; uint64_t key = 0; };
static bool row_zero(const IV& row, const IV& c) {
    int s = 0;
    for (size_t k = 0; k < row.size(); ++k) s += row[k] * c[k];
    return md(s) == 0;
}
// All quadrics (projective, in the allowed span) satisfying bundles of total size >= kmin; each quadric is
// found from a subset of bundles of total row count dim - 1 with one-dimensional kernel. Optional cap on
// the number of subsets examined (random subsets beyond the cap).
static std::vector<QCand> quad_search(const LamInfo& li, int dim, int kmin, uint64_t seed, long long cap) {
    std::vector<QCand> out;
    int nb = static_cast<int>(li.bundles.size());
    int need = dim - 1;
    std::set<IV> seen;
    auto test_subset = [&](const std::vector<int>& idx) {
        std::vector<IV> A;
        for (int i : idx) for (int r = 0; r < li.bundles[i].sz; ++r) A.push_back(li.bundles[i].rows[r]);
        auto ker = nullspace13(A, dim);
        if (ker.size() != 1) return;
        IV c = normalize(ker[0]);
        if (seen.count(c)) return;
        seen.insert(c);
        for (const auto& tr : li.tangent_rows) if (row_zero(tr, c)) return;
        int hits = 0;
        for (const auto& bd : li.bundles) {
            bool okb = true;
            for (int r = 0; r < bd.sz; ++r) if (!row_zero(bd.rows[r], c)) { okb = false; break; }
            if (okb) hits += bd.sz;
        }
        if (hits >= kmin) { QCand q; q.coef = c; q.hits = hits; out.push_back(q); }
    };
    // Enumerate subsets with total size == need, exhaustively up to cap, else random.
    long long count = 0;
    std::vector<int> cur;
    bool capped = false;
    std::function<void(int, int)> rec = [&](int start, int tot) {
        if (capped) return;
        if (tot == need) { test_subset(cur); if (++count >= cap) capped = true; return; }
        for (int i = start; i < nb && !capped; ++i) {
            int s = li.bundles[i].sz;
            if (tot + s > need) continue;
            cur.push_back(i);
            rec(i + 1, tot + s);
            cur.pop_back();
        }
    };
    rec(0, 0);
    if (capped) {
        std::mt19937_64 rng(seed);
        for (long long t = 0; t < cap; ++t) {
            std::vector<int> idx; int tot = 0; int guard = 0;
            std::vector<char> usedb(nb, 0);
            while (tot < need && guard++ < 200) {
                int i = static_cast<int>(rng() % nb);
                if (usedb[i] || tot + li.bundles[i].sz > need) continue;
                usedb[i] = 1; idx.push_back(i); tot += li.bundles[i].sz;
            }
            if (tot == need) test_subset(idx);
        }
    }
    return out;
}

// Build the surface from a quadric given in Lambda coordinates (basis W) that contains span(W0,W1) and,
// for bridges, span(W2,W3). Returns an invalid surface if singular or if no rational second ruling exists.
static QuadSurf surface_from_quadric(const std::vector<IV>& W, const std::vector<int>& allowed, const IV& coef) {
    int c[4][4] = {};
    for (size_t k = 0; k < allowed.size(); ++k) { int i = QI[allowed[k]], j = QJ[allowed[k]]; c[i][j] = md(c[i][j] + coef[k]); }
    if (c[0][0] || c[0][1] || c[1][1]) return QuadSurf{};
    // q = z0 (c02 z2 + c03 z3) + z1 (c12 z2 + c13 z3) + c22 z2^2 + c23 z2 z3 + c33 z3^2
    // second ruling skew to l = span(W0,W1): (a1 s + a2 t, b1 s + b2 t, s, t)
    std::vector<IV> M = {
        {c[0][2], 0, c[1][2], 0, md(-c[2][2])},
        {c[0][3], c[0][2], c[1][3], c[1][2], md(-c[2][3])},
        {0, c[0][3], 0, c[1][3], md(-c[3][3])},
    };
    // solve M[:, :4] x = M[:, 4] via nullspace of [M | -rhs] with last coordinate 1
    std::vector<IV> Aug(3, IV(5));
    for (int r = 0; r < 3; ++r) { for (int j = 0; j < 4; ++j) Aug[r][j] = M[r][j]; Aug[r][4] = md(-M[r][4]); }
    auto ker = nullspace13(Aug, 5);
    IV sol;
    for (const auto& v : ker) if (md(v[4])) { int iv = INV13[md(v[4])]; sol = IV(5); for (int j = 0; j < 5; ++j) sol[j] = md(v[j] * iv); break; }
    if (sol.empty()) {
        // try combinations
        for (size_t i = 0; i < ker.size() && sol.empty(); ++i) for (size_t j = i + 1; j < ker.size() && sol.empty(); ++j) {
            IV v(5); for (int t = 0; t < 5; ++t) v[t] = md(ker[i][t] + ker[j][t]);
            if (md(v[4])) { int iv = INV13[md(v[4])]; sol = IV(5); for (int t = 0; t < 5; ++t) sol[t] = md(v[t] * iv); }
        }
    }
    if (sol.empty()) return QuadSurf{};
    int a1 = sol[0], a2 = sol[1], b1 = sol[2], b2 = sol[3];
    IV w2 = {a1, b1, 1, 0}, w3 = {a2, b2, 0, 1};
    std::vector<IV> Wy = {{1, 0, 0, 0}, {0, 1, 0, 0}, w2, w3};
    auto qv = [&](const IV& y) { int s = 0; for (int i = 0; i < 4; ++i) for (int j = i; j < 4; ++j) s += c[i][j] * y[i] * y[j]; return md(s); };
    auto bil = [&](const IV& u, const IV& v) { IV s(4); for (int i = 0; i < 4; ++i) s[i] = md(u[i] + v[i]); return md(qv(s) - qv(u) - qv(v)); };
    if (qv(w2) || qv(w3) || bil(w2, w3)) return QuadSurf{};
    std::array<FP3, 4> m = {FP3::k(bil(Wy[0], w2)), FP3::k(bil(Wy[0], w3)), FP3::k(bil(Wy[1], w2)), FP3::k(bil(Wy[1], w3))};
    std::array<Vec6, 4> Wx;
    for (int r = 0; r < 4; ++r) Wx[r] = toV(lin(W, Wy[r]));
    return quad_from_two_lines(Wx, m, 1);
}

// ---------------------------------------------------------------------------------------------
// Early phase.
// ---------------------------------------------------------------------------------------------
static QuadSurf random_rational_surface(std::mt19937& rng) {
    while (true) {
        std::array<Vec6, 4> V{};
        for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) V[r][c] = FP3::k(static_cast<int>(rng() % 13));
        QuadSurf S = make_quadsurf(V, 1);
        if (S.valid) return S;
    }
}
static bool lambda_meets_in_line(const QuadSurf& A, const std::vector<IV>& W) {
    IV L0 = toI(A.L[0]), L1 = toI(A.L[1]);
    std::vector<IV> M(2, IV(4));
    for (int r = 0; r < 4; ++r) { M[0][r] = dot6(L0, W[r]); M[1][r] = dot6(L1, W[r]); }
    return nullspace13(M, 4).size() == 2;
}
// Quadric in span(W) (W = (l_a, l_b) bases) containing l_a, l_b and the line span(X0, X1) (given in x coords).
static QuadSurf close_with_line(const std::vector<IV>& W, const IV& X0, const IV& X1) {
    // coordinates of X0, X1 in basis W
    auto coords = [&](const IV& X) {
        std::vector<IV> A(6, IV(5));
        for (int k = 0; k < 6; ++k) { for (int r = 0; r < 4; ++r) A[k][r] = W[r][k]; A[k][4] = md(-X[k]); }
        auto ker = nullspace13(A, 5);
        for (auto& v : ker) if (md(v[4])) { int iv = INV13[md(v[4])]; IV y(4); for (int r = 0; r < 4; ++r) y[r] = md(v[r] * iv); return y; }
        return IV();
    };
    IV y0 = coords(X0), y1 = coords(X1);
    if (y0.empty() || y1.empty()) return QuadSurf{};
    std::vector<int> allowed = {2, 3, 5, 6};   // z0z2, z0z3, z1z2, z1z3
    IV ys(4); for (int r = 0; r < 4; ++r) ys[r] = md(y0[r] + y1[r]);
    IV r0 = quad_row(y0, allowed), r1 = quad_row(y1, allowed), rs = quad_row(ys, allowed);
    auto ker = nullspace13({r0, r1, rs}, 4);
    if (ker.size() != 1) return QuadSurf{};
    std::array<FP3, 4> m = {FP3::k(ker[0][0]), FP3::k(ker[0][1]), FP3::k(ker[0][2]), FP3::k(ker[0][3])};
    std::array<Vec6, 4> Wx;
    for (int r = 0; r < 4; ++r) Wx[r] = toV(W[r]);
    return quad_from_two_lines(Wx, m, 1);
}
static std::vector<IV> line_of_intersection(const QuadSurf& A, const std::vector<IV>& W) {
    IV L0 = toI(A.L[0]), L1 = toI(A.L[1]);
    std::vector<IV> M(2, IV(4));
    for (int r = 0; r < 4; ++r) { M[0][r] = dot6(L0, W[r]); M[1][r] = dot6(L1, W[r]); }
    auto ker = nullspace13(M, 4);
    if (ker.size() != 2) return {};
    return {lin(W, ker[0]), lin(W, ker[1])};
}
static bool lines_skew(const IV& A0, const IV& A1, const IV& B0, const IV& B1) {
    std::vector<std::vector<int>> M = {A0, A1, B0, B1};
    return rank13(M) == 4;
}

}  // namespace cfg
