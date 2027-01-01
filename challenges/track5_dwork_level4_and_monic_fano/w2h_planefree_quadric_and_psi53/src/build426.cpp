// build426.cpp
// Builder for a smooth sextic fourfold X = V(F) over F_13 carrying a rigid 426/426 Hodge class made of
// split (1,1,2) quadric surfaces: F_13-rational surfaces plus one Galois orbit of three F_{13^3}
// surfaces. The configuration Z must satisfy
//   h_Z  = rank of the conditions Z imposes on S_6 = 461   (F is the unique sextic through Z)
//   nb   = joint normal-bundle obstruction rank            = 426
//   E    = h_Z - 35 - nb (excess projective moduli)         = 0.
// Expected-dimension bookkeeping (verified exactly at every step): each surface imposes 49 conditions
// and adds 32 to nb; a ruling line shared by two surfaces removes 7 conditions and 1 from nb; a
// transversal intersection point removes 1 condition. So nb = 32 n - L and the target needs n = 14,
// L = 22, P = 71. This builder uses 3 free surfaces followed by 11 two-line bridges (each bridge adds
// 30 to nb), one of the bridges being a Frobenius orbit of three F_{13^3} bridges.
// A bridge is a quadric in W = span(l_a, l_b) containing ruling lines l_a of S_a and l_b of S_b; its
// 3 free coefficients are fixed by 3 intersection points of W with the other surfaces, and further
// coincidences lower E.
// Deterministic for a given --seed and independent of --threads.
#include "ff13.hpp"
#include "quadsurf.hpp"
#include "jacring.hpp"

#include <atomic>
#include <chrono>
#include <functional>
#include <iostream>
#include <memory>
#include <mutex>
#include <tuple>

using namespace h41;

static int g_threads = 8;
static std::atomic<long long> c_W{0}, c_rank{0}, c_int{0}, c_few{0}, c_tan{0}, c_acc{0}, c_smooth{0}, c_hits{0};

template <class F>
void parallel_for(size_t n, F&& f) {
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

struct LineTag { int orb, fam, pid; bool operator<(const LineTag& o) const { return std::tie(orb, fam, pid) < std::tie(o.orb, o.fam, o.pid); } };

struct Node {
    std::vector<QuadSurf> orbs;
    std::shared_ptr<RREF462> rr;
    int h = 0, nb = 0, E = 0;
    int n_geom = 0, n_lines = 0, n_pts = 0;
    bool has_orbit = false;
    int one_done = 0, br_done = 0;   // 1-line attachments and bridges (an orbit counts as 3 bridges)
    std::set<LineTag> used;   // ruling lines already shared (rational parameters 0..13, F_{13^3} ids + 100)
    std::vector<std::string> log;
};

static std::vector<QuadSurf> geometric(const std::vector<QuadSurf>& orbs, std::vector<int>* owner = nullptr) {
    std::vector<QuadSurf> g;
    for (size_t i = 0; i < orbs.size(); ++i)
        for (int k = 0; k < orbs[i].orbit_size; ++k) { g.push_back(frob_surf(orbs[i], k)); if (owner) owner->push_back(static_cast<int>(i)); }
    return g;
}

static QuadSurf random_rational_surface(std::mt19937& rng) {
    while (true) {
        std::array<Vec6, 4> V{};
        for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) V[r][c] = FP3::k(static_cast<int>(rng() % 13));
        QuadSurf S = make_quadsurf(V, 1);
        if (S.valid) return S;
    }
}
static Vec6 random_point_on(const QuadSurf& S, std::mt19937& rng) {
    FP3 s = {1, 0, 0}, t = FP3::k(static_cast<int>(rng() % 13)), u = {1, 0, 0}, v = FP3::k(static_cast<int>(rng() % 13));
    return surf_point(S, s, t, u, v);
}
// Random smooth split quadric surface over F_13 in Lambda = span(pts + extra random) through all pts.
static QuadSurf surface_through(const std::vector<Vec6>& pts, std::mt19937& rng) {
    for (int attempt = 0; attempt < 2000; ++attempt) {
        std::array<Vec6, 4> B{};
        for (size_t i = 0; i < pts.size() && i < 4; ++i) B[i] = pts[i];
        for (size_t i = pts.size(); i < 4; ++i) for (int c = 0; c < 6; ++c) B[i][c] = FP3::k(static_cast<int>(rng() % 13));
        QuadSurf Lam = make_quadsurf(B, 1);
        if (!Lam.valid) continue;
        // Points in Lambda coordinates w.r.t. basis B are the unit vectors e_i for i < |pts|.
        // Choose a random split quadric through them: parametrize by a random basis change T of F_13^4
        // with z = T y, quadric z0 z3 - z1 z2, and require the chosen points on it.
        // Quadric in y-coordinates: Q(y) = z0 z3 - z1 z2 with z = T y. Point e_i lies on it iff column i
        // of T lies on the cone z0 z3 = z1 z2, so those columns are drawn as (ac, ad, bc, bd).
        std::array<std::array<int, 4>, 4> T{};
        for (int i = 0; i < 4; ++i) {
            if (static_cast<size_t>(i) < pts.size()) {
                int a = static_cast<int>(rng() % 13), b = static_cast<int>(rng() % 13);
                int c = static_cast<int>(rng() % 13), d = static_cast<int>(rng() % 13);
                if ((a == 0 && b == 0) || (c == 0 && d == 0)) { a = 1; c = 1; }
                T[0][i] = a * c % 13; T[1][i] = a * d % 13; T[2][i] = b * c % 13; T[3][i] = b * d % 13;
            } else {
                for (int r = 0; r < 4; ++r) T[r][i] = static_cast<int>(rng() % 13);
            }
        }
        std::vector<std::vector<int>> Tm(4, std::vector<int>(4));
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) Tm[i][j] = T[i][j];
        if (rank13(Tm) < 4) continue;
        // Surface vertices: V_r = B * (T^{-1} e_r) in P^5.
        std::vector<std::vector<int>> aug(4, std::vector<int>(8, 0));
        for (int i = 0; i < 4; ++i) { for (int j = 0; j < 4; ++j) aug[i][j] = T[i][j]; aug[i][4 + i] = 1; }
        for (int c = 0; c < 4; ++c) {
            int piv = -1;
            for (int r = c; r < 4; ++r) if (md(aug[r][c])) { piv = r; break; }
            std::swap(aug[c], aug[piv]);
            int iv = INV13[md(aug[c][c])];
            for (int j = 0; j < 8; ++j) aug[c][j] = md(aug[c][j] * iv);
            for (int r = 0; r < 4; ++r) if (r != c && md(aug[r][c])) {
                int f = md(aug[r][c]);
                for (int j = 0; j < 8; ++j) aug[r][j] = md(aug[r][j] - f * aug[c][j]);
            }
        }
        std::array<Vec6, 4> V{};
        for (int r = 0; r < 4; ++r)
            for (int i = 0; i < 4; ++i) {
                int coef = aug[i][4 + r];   // (T^{-1})[i][r]
                for (int k = 0; k < 6; ++k) V[r][k] = add(V[r][k], scale(B[i][k], coef));
            }
        QuadSurf S = make_quadsurf(V, 1);
        if (!S.valid) continue;
        bool all_on = true;
        for (const auto& p : pts) if (!pt_on_surf(S, p)) { all_on = false; break; }
        if (all_on) return S;
    }
    return QuadSurf{};
}

struct Cand {
    int k = 0;              // intersection points hit (geometric count per conjugate)
    int a = -1, b = -1, fa = 0, fb = 0, sa = 0, sb = 0;
    bool orbit = false;
    int type = 2;           // 1: one-line attachment, 2: bridge
    QuadSurf S;
    uint64_t key = 0;
};

struct Eval {
    bool ok = false;
    int h = 0, nb = 0, E = 0;
    std::shared_ptr<RREF462> rr;
};

static Eval evaluate(const Node& nd, const Cand& c, uint64_t rng_seed) {
    Eval ev;
    auto orbs = nd.orbs;
    orbs.push_back(c.S);
    auto rr = std::make_shared<RREF462>(*nd.rr);
    insert_surface_conditions(c.S, *rr);
    int h = rr->rk;
    if (h > 461 || h <= nd.h) return ev;
    int ngeo = 0;
    for (const auto& S : orbs) ngeo += S.orbit_size;
    if (ngeo >= 4 && ideal_dim(orbs, 2) != 0) return ev;   // keep Z off quadric hypersurfaces
    std::mt19937 rng(static_cast<uint32_t>(rng_seed));
    Sextic F = rr->random_nullvec(rng);
    bool nonzero = false;
    for (int x : F) if (x) { nonzero = true; break; }
    if (!nonzero) return ev;
    NBResult nbr = compute_nb_rank(orbs, F);
    if (!nbr.smooth_on_Z) return ev;
    ev.ok = true;
    ev.h = h;
    ev.nb = nbr.nb_rk;
    ev.E = h - 35 - nbr.nb_rk;
    ev.rr = rr;
    return ev;
}

// Bridge candidates for node nd. Rational bridges use F_13 ruling lines of F_13-surfaces; orbit bridges
// use ruling lines with parameters in F_{13^3} \ F_13 on two F_13-surfaces.
static std::vector<Cand> rational_bridges(const Node& nd, int kmin) {
    std::vector<int> owner;
    auto G = geometric(nd.orbs, &owner);
    std::vector<int> rat;
    for (size_t i = 0; i < nd.orbs.size(); ++i) if (nd.orbs[i].orbit_size == 1) rat.push_back(static_cast<int>(i));
    std::vector<int> g_of(nd.orbs.size(), 0);
    { int gi = 0; for (size_t i = 0; i < nd.orbs.size(); ++i) { g_of[i] = gi; gi += nd.orbs[i].orbit_size; } }
    struct Job { int a, b, fa, fb; };
    std::vector<Job> jobs;
    for (size_t i = 0; i < rat.size(); ++i)
        for (size_t j = i + 1; j < rat.size(); ++j) {
            if (p3_pair_rank(nd.orbs[rat[i]], nd.orbs[rat[j]]) != 4) continue;
            for (int fa = 0; fa < 2; ++fa) for (int fb = 0; fb < 2; ++fb) jobs.push_back({rat[i], rat[j], fa, fb});
        }
    std::vector<std::vector<Cand>> out(jobs.size());
    parallel_for(jobs.size(), [&](size_t ji) {
        const auto& jb = jobs[ji];
        const auto& Sa = nd.orbs[jb.a];
        const auto& Sb = nd.orbs[jb.b];
        std::set<std::array<int, 4>> seen_m;
        for (int sa = 0; sa < 14; ++sa) {
            if (nd.used.count({jb.a, jb.fa, sa})) continue;
            for (int sb = 0; sb < 14; ++sb) {
                if (nd.used.count({jb.b, jb.fb, sb})) continue;
                Vec6 A0, A1, B0, B1;
                ruling_line13(Sa, jb.fa, sa, A0, A1);
                ruling_line13(Sb, jb.fb, sb, B0, B1);
                std::array<Vec6, 4> W = {A0, A1, B0, B1};
                QuadSurf Wt = make_quadsurf(W, 1);
                if (!Wt.valid) continue;
                c_W++;
                bool bad = false;
                for (size_t o = 0; o < nd.orbs.size() && !bad; ++o) {
                    // W must meet every existing Lambda transversally (in a line).
                    for (int kk = 0; kk < nd.orbs[o].orbit_size; ++kk)
                        if (p3_pair_rank(Wt, G[g_of[o] + kk]) != 4) { bad = true; break; }
                }
                if (bad) { c_rank++; continue; }
                struct Bundle { int sz; std::array<std::array<int, 4>, 3> rows; Vec6 X; bool dbl; };
                std::vector<Bundle> bundles;
                std::vector<Vec6> line_pts;
                for (size_t gi = 0; gi < G.size() && !bad; ++gi) {
                    int o = owner[gi];
                    if (o == jb.a || o == jb.b) continue;
                    std::array<std::array<FP3, 4>, 2> zs;
                    int np = intersect_surf_with_p3(G[gi], W, zs);
                    if (np < 0) { bad = true; c_int++; break; }
                    // For an orbit surface only its representative is used: hitting x forces sigma(x), sigma^2(x).
                    if (nd.orbs[o].orbit_size == 3 && static_cast<int>(gi) != g_of[o]) continue;
                    for (int pi = 0; pi < np; ++pi) {
                        const auto& z = zs[pi];
                        Vec6 X{};
                        for (int r = 0; r < 4; ++r) for (int k = 0; k < 6; ++k) X[k] = add(X[k], mul(z[r], W[r][k]));
                        if (!off_both_lines(z)) { line_pts.push_back(X); continue; }
                        bool dbl = false;
                        for (size_t g2 = 0; g2 < G.size() && !dbl; ++g2) if (g2 != gi && pt_on_surf(G[g2], X)) dbl = true;
                        auto u = bilin_u(z);
                        Bundle bd{};
                        bd.X = X; bd.dbl = dbl;
                        bool rational = true;
                        for (int q = 0; q < 4; ++q) if (!u[q].is_f13()) rational = false;
                        if (rational) { bd.sz = 1; for (int q = 0; q < 4; ++q) bd.rows[0][q] = u[q].c0; }
                        else { bd.sz = 3; for (int q = 0; q < 4; ++q) { bd.rows[0][q] = u[q].c0; bd.rows[1][q] = u[q].c1; bd.rows[2][q] = u[q].c2; } }
                        bool dup = false;
                        for (const auto& e : bundles) if (e.sz == bd.sz && e.rows == bd.rows) { dup = true; break; }
                        if (!dup) bundles.push_back(bd);
                    }
                }
                if (bad) continue;
                std::vector<std::array<int, 4>> rows;
                for (const auto& bd : bundles) for (int r = 0; r < bd.sz; ++r) rows.push_back(bd.rows[r]);
                // With fewer than 3 point conditions, pad with deterministic pseudo-random conditions so the
                // remaining coefficients of the quadric are still fixed (mirrors the seed builder).
                {
                    uint64_t hs = mix64((static_cast<uint64_t>(ji) << 16) ^ (sa * 31 + sb));
                    while (rows.size() < 3) {
                        std::array<int, 4> rr4{};
                        for (int q = 0; q < 4; ++q) { hs = mix64(hs); rr4[q] = static_cast<int>(hs % 13); }
                        rows.push_back(rr4);
                    }
                }
                int nr = static_cast<int>(rows.size());
                // Early levels: also offer quadrics that avoid the intersection points (k = 0), which keep
                // adding conditions on quadric hypersurfaces.
                if (kmin == 0) {
                    uint64_t hs2 = mix64((static_cast<uint64_t>(ji) << 20) ^ (sa * 97 + sb * 7 + 11));
                    for (int rep = 0; rep < 4; ++rep) {
                        std::array<FP3, 4> m;
                        for (int q = 0; q < 4; ++q) { hs2 = mix64(hs2); m[q] = FP3::k(static_cast<int>(hs2 % 13)); }
                        if (sub(mul(m[1], m[2]), mul(m[0], m[3])).is_zero()) continue;
                        std::array<int, 4> mk = {m[0].c0, m[1].c0, m[2].c0, m[3].c0};
                        int hits = 0;
                        for (const auto& bd : bundles) {
                            bool okb = true;
                            for (int r = 0; r < bd.sz; ++r)
                                if (md(bd.rows[r][0] * mk[0] + bd.rows[r][1] * mk[1] + bd.rows[r][2] * mk[2] + bd.rows[r][3] * mk[3]) != 0) { okb = false; break; }
                            if (okb) hits += bd.sz;
                        }
                        if (hits != 0) continue;
                        std::array<int, 4> full = {mk[0] + 13 * sa, mk[1] + 13 * sb, mk[2], mk[3]};
                        if (!seen_m.insert(full).second) continue;
                        QuadSurf Sn = quad_from_two_lines(W, m, 1);
                        if (!Sn.valid) continue;
                        bool tan_ok = true;
                        for (const auto& Xp : line_pts) if (pt_on_surf(Sn, Xp)) {
                            std::vector<Vec6> crows;
                            add_tangent_cone(Sn, Xp, crows);
                            for (const auto& Sg : G) if (pt_on_surf(Sg, Xp)) add_tangent_cone(Sg, Xp, crows);
                            if (span_rank(crows) > 5) { tan_ok = false; break; }
                        }
                        if (!tan_ok) continue;
                        Cand c;
                        c.k = 0; c.a = jb.a; c.b = jb.b; c.fa = jb.fa; c.fb = jb.fb; c.sa = sa; c.sb = sb;
                        c.S = Sn; c.orbit = false;
                        c.key = (static_cast<uint64_t>(ji) << 32) | (static_cast<uint64_t>(sa) << 24) | (static_cast<uint64_t>(sb) << 16) | (0xF000u + rep);
                        out[ji].push_back(c);
                    }
                }
                for (int i = 0; i < nr; ++i)
                    for (int j = i + 1; j < nr; ++j)
                        for (int k = j + 1; k < nr; ++k) {
                            std::array<FP3, 4> x, y, zz, m;
                            for (int q = 0; q < 4; ++q) { x[q] = FP3::k(rows[i][q]); y[q] = FP3::k(rows[j][q]); zz[q] = FP3::k(rows[k][q]); }
                            if (!cross4(x, y, zz, m)) continue;
                            if (sub(mul(m[1], m[2]), mul(m[0], m[3])).is_zero()) { c_smooth++; continue; }
                            std::array<int, 4> mk = {m[0].c0, m[1].c0, m[2].c0, m[3].c0};
                            int hits = 0;
                            std::vector<Vec6> dbl_pts;
                            for (const auto& bd : bundles) {
                                bool okb = true;
                                for (int r = 0; r < bd.sz; ++r)
                                    if (md(bd.rows[r][0] * mk[0] + bd.rows[r][1] * mk[1] + bd.rows[r][2] * mk[2] + bd.rows[r][3] * mk[3]) != 0) { okb = false; break; }
                                if (okb) { hits += bd.sz; if (bd.dbl) dbl_pts.push_back(bd.X); }
                            }
                            if (hits < kmin) { c_hits++; continue; }
                            std::array<int, 4> mkey = mk;
                            // Dedup per W by the surface itself (m determines it for fixed W).
                            std::array<int, 4> wkey = {sa, sb, 0, 0};
                            (void)wkey;
                            std::array<int, 4> full = {mk[0] + 13 * sa, mk[1] + 13 * sb, mk[2], mk[3]};
                            if (!seen_m.insert(full).second) continue;
                            QuadSurf Sn = quad_from_two_lines(W, m, 1);
                            if (!Sn.valid) continue;
                            // Tangent cone test at triple points: union of tangent spaces must span <= 5 dims.
                            bool tan_ok = true;
                            auto check_pt = [&](const Vec6& Xp) {
                                std::vector<Vec6> crows;
                                add_tangent_cone(Sn, Xp, crows);
                                for (const auto& Sg : G) if (pt_on_surf(Sg, Xp)) add_tangent_cone(Sg, Xp, crows);
                                return span_rank(crows) <= 5;
                            };
                            for (const auto& Xp : line_pts) if (pt_on_surf(Sn, Xp) && !check_pt(Xp)) { tan_ok = false; break; }
                            if (tan_ok) for (const auto& Xp : dbl_pts) if (!check_pt(Xp)) { tan_ok = false; break; }
                            if (!tan_ok) { c_tan++; continue; }
                            c_acc++;
                            Cand c;
                            c.k = hits; c.a = jb.a; c.b = jb.b; c.fa = jb.fa; c.fb = jb.fb; c.sa = sa; c.sb = sb;
                            c.S = Sn; c.orbit = false;
                            c.key = (static_cast<uint64_t>(ji) << 32) | (static_cast<uint64_t>(sa) << 24) | (static_cast<uint64_t>(sb) << 16) |
                                    static_cast<uint64_t>(mkey[0] + 13 * (mkey[1] + 13 * (mkey[2] + 13 * mkey[3])));
                            out[ji].push_back(c);
                        }
            }
        }
    });
    std::vector<Cand> all;
    for (auto& v : out) for (auto& c : v) all.push_back(c);
    std::stable_sort(all.begin(), all.end(), [](const Cand& x, const Cand& y) { return x.k != y.k ? x.k > y.k : x.key < y.key; });
    return all;
}

// Orbit bridges: parameters (xi, eta) in F_{13^3} \ F_13 with xi a Frobenius orbit representative.
static std::vector<Cand> orbit_bridges(const Node& nd, int kmin, int samples_per_job, uint64_t seed) {
    std::vector<int> owner;
    auto G = geometric(nd.orbs, &owner);
    std::vector<int> rat;
    for (size_t i = 0; i < nd.orbs.size(); ++i) if (nd.orbs[i].orbit_size == 1) rat.push_back(static_cast<int>(i));
    std::vector<int> g_of(nd.orbs.size(), 0);
    { int gi = 0; for (size_t i = 0; i < nd.orbs.size(); ++i) { g_of[i] = gi; gi += nd.orbs[i].orbit_size; } }
    std::vector<int> reps, nonrat;
    for (int id = 0; id < 2197; ++id) {
        FP3 x = FP3::from_id(id);
        if (x.is_f13()) continue;
        nonrat.push_back(id);
        int f1 = frob(x, 1).id(), f2 = frob(x, 2).id();
        if (id < f1 && id < f2) reps.push_back(id);
    }
    struct Job { int a, b, fa, fb; };
    std::vector<Job> jobs;
    for (size_t i = 0; i < rat.size(); ++i)
        for (size_t j = i + 1; j < rat.size(); ++j) {
            if (p3_pair_rank(nd.orbs[rat[i]], nd.orbs[rat[j]]) != 4) continue;
            for (int fa = 0; fa < 2; ++fa) for (int fb = 0; fb < 2; ++fb) jobs.push_back({rat[i], rat[j], fa, fb});
        }
    std::vector<std::vector<Cand>> out(jobs.size());
    parallel_for(jobs.size(), [&](size_t ji) {
        const auto& jb = jobs[ji];
        const auto& Sa = nd.orbs[jb.a];
        const auto& Sb = nd.orbs[jb.b];
        std::mt19937_64 rng(mix64(seed ^ (ji * 0x51ED27ULL)));
        for (int smp = 0; smp < samples_per_job; ++smp) {
            int xi = reps[rng() % reps.size()];
            int eta = nonrat[rng() % nonrat.size()];
            Vec6 A0, A1, B0, B1;
            ruling_line3(Sa, jb.fa, xi, A0, A1);
            ruling_line3(Sb, jb.fb, eta, B0, B1);
            std::array<Vec6, 4> W = {A0, A1, B0, B1};
            QuadSurf Wt = make_quadsurf(W, 3);
            if (!Wt.valid) continue;
            bool bad = false;
            for (size_t gi = 0; gi < G.size() && !bad; ++gi) if (p3_pair_rank(Wt, G[gi]) != 4) bad = true;
            if (bad) continue;
            if (p3_pair_rank(Wt, frob_surf(Wt, 1)) != 4) continue;   // conjugate P^3s meet in a line
            std::vector<std::array<FP3, 4>> us;
            std::vector<Vec6> line_pts, pts;
            for (size_t gi = 0; gi < G.size() && !bad; ++gi) {
                int o = owner[gi];
                if (o == jb.a || o == jb.b) continue;
                std::array<std::array<FP3, 4>, 2> zs;
                int np = intersect_surf_with_p3(G[gi], W, zs);
                if (np < 0) { bad = true; break; }
                for (int pi = 0; pi < np; ++pi) {
                    Vec6 X{};
                    for (int r = 0; r < 4; ++r) for (int k = 0; k < 6; ++k) X[k] = add(X[k], mul(zs[pi][r], W[r][k]));
                    if (!off_both_lines(zs[pi])) { line_pts.push_back(X); continue; }
                    us.push_back(bilin_u(zs[pi]));
                    pts.push_back(X);
                }
            }
            if (bad || us.size() < 3) continue;
            int nu = static_cast<int>(us.size());
            for (int i = 0; i < nu; ++i)
                for (int j = i + 1; j < nu; ++j)
                    for (int k = j + 1; k < nu; ++k) {
                        std::array<FP3, 4> m;
                        if (!cross4(us[i], us[j], us[k], m)) continue;
                        if (sub(mul(m[1], m[2]), mul(m[0], m[3])).is_zero()) continue;
                        int hits = 0;
                        std::vector<Vec6> hit_pts;
                        for (int q = 0; q < nu; ++q) {
                            FP3 d = add(add(mul(us[q][0], m[0]), mul(us[q][1], m[1])), add(mul(us[q][2], m[2]), mul(us[q][3], m[3])));
                            if (d.is_zero()) { ++hits; hit_pts.push_back(pts[q]); }
                        }
                        if (hits < kmin) continue;
                        QuadSurf Sn = quad_from_two_lines(W, m, 3);
                        if (!Sn.valid) continue;
                        // Frobenius conjugates must be new surfaces (true orbit of size 3).
                        QuadSurf S1 = frob_surf(Sn, 1);
                        if (surf_key(S1) == surf_key(Sn)) continue;
                        bool tan_ok = true;
                        auto check_pt = [&](const Vec6& Xp) {
                            std::vector<Vec6> crows;
                            add_tangent_cone(Sn, Xp, crows);
                            for (const auto& Sg : G) if (pt_on_surf(Sg, Xp)) add_tangent_cone(Sg, Xp, crows);
                            return span_rank(crows) <= 5;
                        };
                        for (const auto& Xp : line_pts) if (pt_on_surf(Sn, Xp) && !check_pt(Xp)) { tan_ok = false; break; }
                        if (!tan_ok) continue;
                        Cand c;
                        c.k = hits; c.a = jb.a; c.b = jb.b; c.fa = jb.fa; c.fb = jb.fb; c.sa = xi; c.sb = eta;
                        c.S = Sn; c.orbit = true;
                        c.key = (static_cast<uint64_t>(ji) << 40) | (static_cast<uint64_t>(xi) << 20) | static_cast<uint64_t>(eta);
                        out[ji].push_back(c);
                    }
        }
    });
    std::vector<Cand> all;
    std::set<SurfKey> seen;
    for (auto& v : out) for (auto& c : v) { if (seen.insert(surf_key(c.S)).second) all.push_back(c); }
    std::stable_sort(all.begin(), all.end(), [](const Cand& x, const Cand& y) { return x.k != y.k ? x.k > y.k : x.key < y.key; });
    return all;
}

// One-line attachments: S_new contains one F_13 ruling line l of an F_13-surface S_a. Its P^3 is
// Lambda = span(l, x, y) for sampled F_13-points x, y of Z; the quadric contains l, x, y (5-dim space
// c0 z0z2 + c1 z0z3 + c2 z1z2 + c3 z1z3 + c4 z2z3 in the basis (l.P0, l.P1, x, y)); its last 4
// coefficients are fixed by 4 further intersection points, sampled from the available ones.
static std::vector<Cand> one_line_attach(const Node& nd, int samples_per_line, int subsets, int kmin, uint64_t seed) {
    std::vector<int> owner;
    auto G = geometric(nd.orbs, &owner);
    std::vector<int> g_of(nd.orbs.size(), 0);
    { int gi = 0; for (size_t i = 0; i < nd.orbs.size(); ++i) { g_of[i] = gi; gi += nd.orbs[i].orbit_size; } }
    std::vector<int> rat;
    for (size_t i = 0; i < nd.orbs.size(); ++i) if (nd.orbs[i].orbit_size == 1) rat.push_back(static_cast<int>(i));
    std::vector<std::vector<Vec6>> RP(nd.orbs.size());
    for (int i : rat)
        for (int a = 0; a < 14; ++a) for (int b = 0; b < 14; ++b) {
            FP3 s, t, u, v; p1_grid(a, 14, s, t); p1_grid(b, 14, u, v);
            RP[i].push_back(surf_point(nd.orbs[i], s, t, u, v));
        }
    struct Job { int a, fam, pid; };
    std::vector<Job> jobs;
    for (int a : rat) for (int fam = 0; fam < 2; ++fam) for (int pid = 0; pid < 14; ++pid)
        if (!nd.used.count({a, fam, pid})) jobs.push_back({a, fam, pid});
    std::vector<std::vector<Cand>> out(jobs.size());
    parallel_for(jobs.size(), [&](size_t ji) {
        const auto& jb = jobs[ji];
        std::mt19937_64 rng(mix64(seed ^ (0x1234567ULL * (ji + 1))));
        Vec6 P0, P1;
        ruling_line13(nd.orbs[jb.a], jb.fam, jb.pid, P0, P1);
        std::vector<int> others;
        for (int b : rat) if (b != jb.a) others.push_back(b);
        int best_k = -1;
        Cand best;
        for (int smp = 0; smp < samples_per_line; ++smp) {
            Vec6 x{}, y{};
            if (others.empty()) {
                for (int k = 0; k < 6; ++k) { x[k] = FP3::k(static_cast<int>(rng() % 13)); y[k] = FP3::k(static_cast<int>(rng() % 13)); }
            } else {
                int b = others[rng() % others.size()], c = others[rng() % others.size()];
                x = RP[b][rng() % RP[b].size()];
                y = RP[c][rng() % RP[c].size()];
            }
            std::array<Vec6, 4> Bs = {P0, P1, x, y};
            QuadSurf Lam = make_quadsurf(Bs, 1);
            if (!Lam.valid) continue;
            bool bad = false;
            for (size_t gi = 0; gi < G.size() && !bad; ++gi) if (p3_pair_rank(Lam, G[gi]) != 4) bad = true;
            if (bad) continue;
            struct Bd { int sz; std::array<std::array<int, 5>, 3> rows; Vec6 X; bool dbl; };
            std::vector<Bd> bds;
            std::vector<Vec6> line_pts;
            for (size_t gi = 0; gi < G.size() && !bad; ++gi) {
                int o = owner[gi];
                if (o == jb.a) continue;
                std::array<std::array<FP3, 4>, 2> zs;
                int np = intersect_surf_with_p3(G[gi], Bs, zs);
                if (np < 0) { bad = true; break; }
                if (nd.orbs[o].orbit_size == 3 && static_cast<int>(gi) != g_of[o]) continue;
                for (int pi = 0; pi < np; ++pi) {
                    const auto& z = zs[pi];
                    Vec6 X{};
                    for (int r = 0; r < 4; ++r) for (int k = 0; k < 6; ++k) X[k] = add(X[k], mul(z[r], Bs[r][k]));
                    if (z[2].is_zero() && z[3].is_zero()) { line_pts.push_back(X); continue; }
                    bool isx = z[0].is_zero() && z[1].is_zero() && z[3].is_zero();
                    bool isy = z[0].is_zero() && z[1].is_zero() && z[2].is_zero();
                    if (isx || isy) continue;
                    std::array<FP3, 5> w = {mul(z[0], z[2]), mul(z[0], z[3]), mul(z[1], z[2]), mul(z[1], z[3]), mul(z[2], z[3])};
                    for (int i = 0; i < 5; ++i) if (!w[i].is_zero()) { FP3 iv = inv(w[i]); for (int j = i; j < 5; ++j) w[j] = mul(w[j], iv); break; }
                    bool dbl = false;
                    for (size_t g2 = 0; g2 < G.size() && !dbl; ++g2) if (g2 != gi && pt_on_surf(G[g2], X)) dbl = true;
                    Bd bd{}; bd.X = X; bd.dbl = dbl;
                    bool rational = true;
                    for (int q = 0; q < 5; ++q) if (!w[q].is_f13()) rational = false;
                    if (rational) { bd.sz = 1; for (int q = 0; q < 5; ++q) bd.rows[0][q] = w[q].c0; }
                    else { bd.sz = 3; for (int q = 0; q < 5; ++q) { bd.rows[0][q] = w[q].c0; bd.rows[1][q] = w[q].c1; bd.rows[2][q] = w[q].c2; } }
                    bool dup = false;
                    for (const auto& e : bds) if (e.sz == bd.sz && e.rows == bd.rows) { dup = true; break; }
                    if (!dup) bds.push_back(bd);
                }
            }
            if (bad) continue;
            std::vector<std::array<int, 5>> rows;
            for (const auto& bd : bds) for (int r = 0; r < bd.sz; ++r) rows.push_back(bd.rows[r]);
            while (rows.size() < 4) {
                std::array<int, 5> r5{};
                for (int q = 0; q < 5; ++q) r5[q] = static_cast<int>(rng() % 13);
                rows.push_back(r5);
            }
            int nr = static_cast<int>(rows.size());
            int tries = std::min(subsets, static_cast<int>(binom(nr, 4)));
            for (int tr = 0; tr < tries; ++tr) {
                int idx[4];
                if (binom(nr, 4) <= subsets) {
                    // enumerate all 4-subsets in lexicographic order
                    int cnt = 0, found = 0;
                    for (int i0 = 0; i0 < nr && !found; ++i0) for (int i1 = i0 + 1; i1 < nr && !found; ++i1)
                        for (int i2 = i1 + 1; i2 < nr && !found; ++i2) for (int i3 = i2 + 1; i3 < nr && !found; ++i3)
                            if (cnt++ == tr) { idx[0] = i0; idx[1] = i1; idx[2] = i2; idx[3] = i3; found = 1; }
                } else {
                    for (int q = 0; q < 4; ++q) {
                        bool again = true;
                        while (again) { idx[q] = static_cast<int>(rng() % nr); again = false; for (int p2 = 0; p2 < q; ++p2) if (idx[p2] == idx[q]) again = true; }
                    }
                }
                std::vector<std::vector<int>> M(4, std::vector<int>(5));
                for (int q = 0; q < 4; ++q) for (int j = 0; j < 5; ++j) M[q][j] = rows[idx[q]][j];
                // kernel of 4x5 matrix over F_13
                std::vector<std::vector<int>> A = M;
                int rk = 0; int piv[4] = {-1, -1, -1, -1};
                for (int c = 0; c < 5 && rk < 4; ++c) {
                    int pr = -1;
                    for (int r = rk; r < 4; ++r) if (md(A[r][c])) { pr = r; break; }
                    if (pr < 0) continue;
                    std::swap(A[rk], A[pr]);
                    int iv = INV13[md(A[rk][c])];
                    for (int j = 0; j < 5; ++j) A[rk][j] = md(A[rk][j] * iv);
                    for (int r = 0; r < 4; ++r) if (r != rk && md(A[r][c])) { int f = md(A[r][c]); for (int j = 0; j < 5; ++j) A[r][j] = md(A[r][j] - f * A[rk][j]); }
                    piv[rk++] = c;
                }
                if (rk != 4) continue;
                int freec = -1;
                for (int c = 0; c < 5; ++c) { bool isp = false; for (int r = 0; r < 4; ++r) if (piv[r] == c) isp = true; if (!isp) freec = c; }
                std::array<int, 5> cv{};
                cv[freec] = 1;
                for (int r = 0; r < 4; ++r) cv[piv[r]] = md(-A[r][freec]);
                int hits = 0;
                for (const auto& bd : bds) {
                    bool okb = true;
                    for (int r = 0; r < bd.sz; ++r) {
                        int d = 0;
                        for (int q = 0; q < 5; ++q) d += bd.rows[r][q] * cv[q];
                        if (md(d)) { okb = false; break; }
                    }
                    if (okb) hits += bd.sz;
                }
                int k = 2 + hits;
                if (k < kmin || k <= best_k) continue;
                // Symmetric matrix A2 = 2Q of q in the basis (P0, P1, x, y).
                int A2[4][4] = {{0, 0, cv[0], cv[1]}, {0, 0, cv[2], cv[3]}, {cv[0], cv[2], 0, cv[4]}, {cv[1], cv[3], cv[4], 0}};
                std::vector<std::vector<int>> Am(4, std::vector<int>(4));
                for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) Am[i][j] = A2[i][j];
                if (rank13(Am) < 4) continue;
                auto bil = [&](const std::array<int, 4>& u, const std::array<int, 4>& w) {
                    int acc = 0; for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) acc += u[i] * A2[i][j] * w[j];
                    return md(acc);
                };
                std::array<int, 4> e0 = {1, 0, 0, 0}, e1 = {0, 1, 0, 0}, e2 = {0, 0, 1, 0};
                std::array<int, 4> pM = {cv[2], md(-cv[0]), 0, 0};
                // r: kernel vector of (A2 e2)^T not in span(e2, pM)
                std::array<int, 4> g2 = {A2[0][2], A2[1][2], A2[2][2], A2[3][2]};
                std::array<int, 4> r{};
                bool got = false;
                for (int cand = 0; cand < 4 && !got; ++cand) {
                    std::array<int, 4> basisv[3] = {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 0, 1}};
                    (void)basisv;
                }
                // explicit: solve g2 . r = 0 with r in span(e0, e1, e3) and r not in span(e2, pM)
                for (int t0 = 0; t0 < 13 && !got; ++t0) for (int t1 = 0; t1 < 13 && !got; ++t1) for (int t3 = 0; t3 < 13 && !got; ++t3) {
                    if (t0 == 0 && t1 == 0 && t3 == 0) continue;
                    if (md(g2[0] * t0 + g2[1] * t1 + g2[3] * t3) != 0) continue;
                    std::array<int, 4> rr = {t0, t1, 0, t3};
                    std::vector<std::vector<int>> chk = {{e2[0], e2[1], e2[2], e2[3]}, {pM[0], pM[1], pM[2], pM[3]}, {rr[0], rr[1], rr[2], rr[3]}};
                    if (rank13(chk) == 3) { r = rr; got = true; }
                }
                if (!got) continue;
                int qr = bil(r, r), bpr = bil(pM, r);
                std::array<int, 4> n{};
                for (int i = 0; i < 4; ++i) n[i] = md(qr * pM[i] - 2 * bpr * r[i]);
                if (md(n[3]) == 0) continue;
                std::array<std::array<int, 4>, 4> bb = {e0, e1, e2, n};
                std::array<FP3, 4> mm = {FP3::k(bil(bb[0], bb[2])), FP3::k(bil(bb[0], bb[3])), FP3::k(bil(bb[1], bb[2])), FP3::k(bil(bb[1], bb[3]))};
                std::array<Vec6, 4> Wn{};
                for (int q = 0; q < 4; ++q) for (int s = 0; s < 4; ++s) for (int k6 = 0; k6 < 6; ++k6)
                    Wn[q][k6] = add(Wn[q][k6], scale(Bs[s][k6], bb[q][s]));
                QuadSurf Sn = quad_from_two_lines(Wn, mm, 1);
                if (!Sn.valid || !pt_on_surf(Sn, x) || !pt_on_surf(Sn, y)) continue;
                bool tan_ok = true;
                auto check_pt = [&](const Vec6& Xp) {
                    std::vector<Vec6> crows;
                    add_tangent_cone(Sn, Xp, crows);
                    for (const auto& Sg : G) if (pt_on_surf(Sg, Xp)) add_tangent_cone(Sg, Xp, crows);
                    return span_rank(crows) <= 5;
                };
                for (const auto& Xp : line_pts) if (!check_pt(Xp)) { tan_ok = false; break; }
                if (tan_ok) for (const auto& bd : bds) if (bd.dbl && pt_on_surf(Sn, bd.X) && !check_pt(bd.X)) { tan_ok = false; break; }
                if (tan_ok && (!check_pt(x) || !check_pt(y))) tan_ok = false;
                if (!tan_ok) continue;
                best_k = k;
                best = Cand{};
                best.k = k; best.a = jb.a; best.fa = jb.fam; best.sa = jb.pid; best.type = 1; best.S = Sn;
                best.key = (static_cast<uint64_t>(ji) << 32) | static_cast<uint64_t>(smp);
            }
        }
        if (best_k >= 0) out[ji].push_back(best);
    });
    std::vector<Cand> all;
    for (auto& v : out) for (auto& c : v) all.push_back(c);
    std::stable_sort(all.begin(), all.end(), [](const Cand& x, const Cand& y) { return x.k != y.k ? x.k > y.k : x.key < y.key; });
    return all;
}

static void write_witness(const std::string& path, const Node& nd, const Sextic& F, uint64_t seed, double secs) {
    std::ofstream f(path);
    int n13 = 0, n3 = 0, ng = 0;
    for (const auto& S : nd.orbs) { ng += S.orbit_size; if (S.orbit_size == 1) ++n13; else ++n3; }
    f << "{\n  \"builder\": \"src/build426.cpp\",\n  \"seed\": " << seed << ",\n  \"build_seconds\": " << secs << ",\n";
    f << "  \"prime\": 13,\n  \"field_extension\": \"F_13[t]/(t^3 - 2)\",\n";
    f << "  \"orbit_count\": " << nd.orbs.size() << ",\n  \"f13_orbit_count\": " << n13 << ",\n  \"fp3_orbit_count\": " << n3 << ",\n";
    f << "  \"geometric_surface_count\": " << ng << ",\n  \"shared_lines\": " << nd.n_lines << ",\n";
    f << "  \"h_Z\": " << nd.h << ",\n  \"nb_rk\": " << nd.nb << ",\n  \"e_proj\": " << nd.E << ",\n";
    f << "  \"F_coeffs\": [";
    for (int i = 0; i < 462; ++i) f << F[i] << (i < 461 ? "," : "");
    f << "],\n  \"orbit_sizes\": [";
    for (size_t i = 0; i < nd.orbs.size(); ++i) f << nd.orbs[i].orbit_size << (i + 1 < nd.orbs.size() ? "," : "");
    f << "],\n  \"orbits_V\": [\n";
    for (size_t i = 0; i < nd.orbs.size(); ++i) {
        f << "    [";
        for (int r = 0; r < 4; ++r) {
            f << "[";
            for (int c = 0; c < 6; ++c) { auto v = nd.orbs[i].V[r][c]; f << "[" << v.c0 << "," << v.c1 << "," << v.c2 << "]" << (c < 5 ? "," : ""); }
            f << "]" << (r < 3 ? "," : "");
        }
        f << "]" << (i + 1 < nd.orbs.size() ? ",\n" : "\n");
    }
    f << "  ],\n  \"build_log\": [\n";
    for (size_t i = 0; i < nd.log.size(); ++i) f << "    \"" << nd.log[i] << "\"" << (i + 1 < nd.log.size() ? ",\n" : "\n");
    f << "  ]\n}\n";
}

// Relaxed mode: three free F_13-surfaces (S1 through 2 points of S0, S2 through 2 + 2 points), then
// two-line bridges and one Frobenius orbit of bridges, stopping exactly at h_Z = 461 (unique sextic).
// Nodes are ranked by E = h - 35 - nb, so the final rank nb = 426 - E is as large as the beam finds.
static int run_relaxed(uint64_t seed, const std::string& out, int beam_w, int per_node, int orbit_samples, int starts) {
    auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    std::vector<Node> beam;
    for (int st = 0; st < starts; ++st) {
        std::mt19937 rng(static_cast<uint32_t>(mix64(seed * 1000003ULL + st)));
        for (int attempt = 0; attempt < 200; ++attempt) {
            QuadSurf S0 = random_rational_surface(rng);
            Vec6 p0 = random_point_on(S0, rng), p1 = random_point_on(S0, rng);
            QuadSurf S1 = surface_through({p0, p1}, rng);
            if (!S1.valid || p3_pair_rank(S0, S1) != 4) continue;
            Vec6 q0 = random_point_on(S0, rng), q1 = random_point_on(S0, rng);
            Vec6 r0 = random_point_on(S1, rng), r1 = random_point_on(S1, rng);
            QuadSurf S2 = surface_through({q0, q1, r0, r1}, rng);
            if (!S2.valid || p3_pair_rank(S0, S2) != 4 || p3_pair_rank(S1, S2) != 4) continue;
            Node nd;
            nd.orbs = {S0, S1, S2};
            nd.rr = std::make_shared<RREF462>();
            for (auto& S : nd.orbs) insert_surface_conditions(S, *nd.rr);
            nd.h = nd.rr->rk;
            std::mt19937 r2(static_cast<uint32_t>(mix64(seed + 77 * st + attempt)));
            Sextic F = nd.rr->random_nullvec(r2);
            NBResult nbr = compute_nb_rank(nd.orbs, F);
            if (!nbr.smooth_on_Z || ideal_dim(nd.orbs, 2) != 0) continue;
            nd.nb = nbr.nb_rk; nd.E = nd.h - 35 - nd.nb; nd.n_geom = 3;
            nd.log.push_back("start " + std::to_string(st) + " h=" + std::to_string(nd.h) + " nb=" + std::to_string(nd.nb) + " E=" + std::to_string(nd.E));
            beam.push_back(nd);
            break;
        }
    }
    std::cout << "[relaxed phase0] starts=" << beam.size() << " (" << elapsed() << "s)\n";
    Node best_final;
    bool have_final = false;
    std::vector<Node> finals;
    for (int level = 1; level <= 20 && !beam.empty(); ++level) {
        struct Move { int node; Cand c; };
        std::vector<Move> moves;
        for (size_t ni = 0; ni < beam.size(); ++ni) {
            const Node& nd = beam[ni];
            int kl = (nd.n_geom <= 3) ? 0 : (nd.n_geom <= 5 ? 1 : 3);
            auto cs = rational_bridges(nd, kl);
            int take = std::min<int>(per_node, static_cast<int>(cs.size()));
            for (int i = 0; i < take; ++i) moves.push_back({static_cast<int>(ni), cs[i]});
            if (!nd.has_orbit && nd.n_geom >= 6 && nd.h <= 461 - 75) {
                auto co = orbit_bridges(nd, 3, orbit_samples, mix64(seed ^ (level * 131 + ni)));
                int tk = std::min<int>(per_node, static_cast<int>(co.size()));
                for (int i = 0; i < tk; ++i) moves.push_back({static_cast<int>(ni), co[i]});
            }
            // Near the end, one-line attachments (32..42 new conditions) fill the gaps between bridge steps.
            if (nd.has_orbit && 461 - nd.h <= 49) {
                auto c1 = one_line_attach(nd, 1500, 48, 0, mix64(seed ^ (level * 7919 + ni)));
                int tk = std::min<int>(per_node, static_cast<int>(c1.size()));
                for (int i = 0; i < tk; ++i) moves.push_back({static_cast<int>(ni), c1[i]});
            }
        }
        std::vector<Eval> evs(moves.size());
        parallel_for(moves.size(), [&](size_t i) {
            evs[i] = evaluate(beam[moves[i].node], moves[i].c, mix64(seed ^ (0xABCDEFULL * (i + 1)) ^ (static_cast<uint64_t>(level) << 20)));
        });
        std::vector<Node> next;
        for (size_t i = 0; i < moves.size(); ++i) {
            const auto& ev = evs[i];
            if (!ev.ok) continue;
            const Node& nd = beam[moves[i].node];
            const Cand& c = moves[i].c;
            Node nn = nd;
            nn.orbs.push_back(c.S);
            nn.rr = ev.rr; nn.h = ev.h; nn.nb = ev.nb; nn.E = ev.E;
            int idx = static_cast<int>(nn.orbs.size()) - 1;
            if (c.type == 1) {
                nn.one_done += 1; nn.n_geom += 1; nn.n_lines += 1;
                nn.used.insert({c.a, c.fa, c.sa});
                nn.used.insert({idx, 0, 0});
            } else if (c.orbit) {
                nn.br_done += 3; nn.n_geom += 3; nn.n_lines += 6; nn.has_orbit = true;
                for (int kk = 0; kk < 3; ++kk) {
                    nn.used.insert({c.a, c.fa, 100 + frob(FP3::from_id(c.sa), kk).id()});
                    nn.used.insert({c.b, c.fb, 100 + frob(FP3::from_id(c.sb), kk).id()});
                }
                nn.used.insert({idx, 0, 0}); nn.used.insert({idx, 0, 13});
            } else {
                nn.br_done += 1; nn.n_geom += 1; nn.n_lines += 2;
                nn.used.insert({c.a, c.fa, c.sa});
                nn.used.insert({c.b, c.fb, c.sb});
                nn.used.insert({idx, 0, 0}); nn.used.insert({idx, 0, 13});
            }
            // The orbit needs room for 3 * (35 - k) more conditions; a node with 0 < 461 - h < 25 is dead.
            if (!nn.has_orbit && nn.h > 461 - 75) continue;
            if (nn.h < 461 && 461 - nn.h < 25) continue;
            nn.log.push_back("L" + std::to_string(level) + (c.type == 1 ? " one-line a=" : (c.orbit ? " orbit a=" : " bridge a=")) + std::to_string(c.a) + " b=" + std::to_string(c.b) +
                             " k=" + std::to_string(c.k) + " h=" + std::to_string(ev.h) + " nb=" + std::to_string(ev.nb) + " E=" + std::to_string(ev.E));
            if (nn.h == 461 && nn.has_orbit) { finals.push_back(nn); continue; }
            next.push_back(std::move(nn));
        }
        std::vector<size_t> order(next.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::stable_sort(order.begin(), order.end(), [&](size_t x, size_t y) {
            int kx = next[x].E + (next[x].has_orbit ? 0 : 4), ky = next[y].E + (next[y].has_orbit ? 0 : 4);
            return kx < ky;
        });
        std::vector<Node> kept;
        std::set<std::tuple<int, int, int, SurfKey>> seen;
        std::map<std::string, int> per_parent;
        int cap_parent = std::max(2, beam_w / 3);
        for (size_t oi : order) {
            auto& nd = next[oi];
            auto key = std::make_tuple(nd.h, nd.nb, nd.E, surf_key(nd.orbs.back()));
            if (!seen.insert(key).second) continue;
            std::string parent = nd.log.size() >= 2 ? nd.log[nd.log.size() - 2] : "root";
            if (per_parent[parent]++ >= cap_parent) continue;
            kept.push_back(std::move(nd));
            if (static_cast<int>(kept.size()) >= beam_w) break;
        }
        std::cout << "[relaxed level " << level << " (" << elapsed() << "s)] moves=" << moves.size() << " kept=" << kept.size()
                  << " finals=" << finals.size();
        for (const auto& nd : kept) std::cout << " (" << (nd.has_orbit ? "o" : "r") << nd.h << "/" << nd.nb << "/E" << nd.E << ")";
        std::cout << "\n";
        beam = std::move(kept);
    }
    // Keep the highest-nb final configuration whose unique sextic is smooth (R(F)_25 = 0).
    std::stable_sort(finals.begin(), finals.end(), [](const Node& x, const Node& y) { return x.nb > y.nb; });
    Sextic F{};
    int tested = 0;
    for (auto& nd : finals) {
        if (tested >= 60) break;
        std::mt19937 r(1);
        Sextic Fc = nd.rr->random_nullvec(r);
        for (int i = 0; i < 462; ++i) if (Fc[i]) { int iv = INV13[Fc[i]]; for (int j = i; j < 462; ++j) Fc[j] = Fc[j] * iv % 13; break; }
        ++tested;
        JacobianRing JR;
        bool sm = JR.build(Fc);
        std::cout << "  [final " << tested << "] nb=" << nd.nb << " E=" << nd.E << " smooth=" << sm << "\n";
        if (sm) { best_final = nd; F = Fc; have_final = true; break; }
    }
    if (!have_final) { std::cout << "{\"ok\":false,\"reason\":\"no smooth h=461 configuration with orbit\",\"finals\":" << finals.size() << "}\n"; return 1; }
    write_witness(out, best_final, F, seed, elapsed());
    std::cout << "{\"ok\":true,\"relaxed\":true,\"h_Z\":" << best_final.h << ",\"nb_rk\":" << best_final.nb << ",\"e_proj\":" << best_final.E
              << ",\"orbits\":" << best_final.orbs.size() << ",\"out\":\"" << out << "\"}\n";
    return 0;
}

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    uint64_t seed = 1;
    std::string out = "witness_planefree_426_p13.json";
    int beam_w = 12, per_node = 300, kmin = 4, orbit_after = 5, orbit_samples = 20000;
    int starts = 6, one_samples = 4000, one_subsets = 48, kmin1 = 8;
    bool relaxed_mode = false;
    g_threads = default_threads();
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nxt = [&]() { return std::string(argv[++i]); };
        if (a == "--seed") seed = std::stoull(nxt());
        else if (a == "--out") out = nxt();
        else if (a == "--threads") g_threads = std::stoi(nxt());
        else if (a == "--beam") beam_w = std::stoi(nxt());
        else if (a == "--per-node") per_node = std::stoi(nxt());
        else if (a == "--kmin") kmin = std::stoi(nxt());
        else if (a == "--orbit-after") orbit_after = std::stoi(nxt());
        else if (a == "--orbit-samples") orbit_samples = std::stoi(nxt());
        else if (a == "--starts") starts = std::stoi(nxt());
        else if (a == "--one-samples") one_samples = std::stoi(nxt());
        else if (a == "--one-subsets") one_subsets = std::stoi(nxt());
        else if (a == "--kmin1") kmin1 = std::stoi(nxt());
        else if (a == "--relaxed") relaxed_mode = true;
    }
    if (relaxed_mode) return run_relaxed(seed, out, beam_w, per_node, orbit_samples, starts);
    auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };

    // Schedule (expected-dimension bookkeeping, exact values checked at every step):
    //   1 free surface (nb 32) + 4 one-line attachments (nb +31 each) + 9 bridges (nb +30 each) = 426,
    //   14 surfaces, 22 shared lines. One of the bridges is a Frobenius orbit of three F_{13^3} bridges.
    std::vector<Node> beam;
    for (int st = 0; st < starts; ++st) {
        std::mt19937 rng(static_cast<uint32_t>(mix64(seed * 1000003ULL + st)));
        Node nd;
        nd.orbs = {random_rational_surface(rng)};
        nd.rr = std::make_shared<RREF462>();
        insert_surface_conditions(nd.orbs[0], *nd.rr);
        nd.h = nd.rr->rk; nd.nb = 32; nd.E = nd.h - 35 - nd.nb; nd.n_geom = 1;
        nd.log.push_back("start " + std::to_string(st));
        beam.push_back(nd);
    }
    int level = 0;
    while (true) {
        ++level;
        struct Move { int node; Cand c; };
        std::vector<Move> moves;
        for (size_t ni = 0; ni < beam.size(); ++ni) {
            const Node& nd = beam[ni];
            int br_left = 9 - nd.br_done, one_left = 4 - nd.one_done;
            bool early = nd.n_geom < 3;
            // Level 1: one-line attachment to S0. Level 2: bridge between S0 and S1. Later: free choice,
            // with the remaining one-line attachments only once at least 7 surfaces exist.
            bool allow_one = one_left > 0 && (nd.n_geom == 1 || nd.n_geom >= 7);
            bool allow_br = br_left > (nd.has_orbit ? 0 : 3) && nd.n_geom >= 2;
            bool allow_orbit = !nd.has_orbit && br_left >= 3 && nd.n_geom >= 6;
            if (early && nd.n_geom == 2) allow_one = false;
            if (allow_one) {
                auto cs = one_line_attach(nd, nd.n_geom == 1 ? 8 : one_samples, one_subsets, nd.n_geom == 1 ? 0 : kmin1,
                                          mix64(seed ^ (level * 7919 + ni)));
                int take = std::min<int>(per_node, static_cast<int>(cs.size()));
                for (int i = 0; i < take; ++i) moves.push_back({static_cast<int>(ni), cs[i]});
            }
            if (allow_br) {
                int avail = 2 * (static_cast<int>(nd.n_geom) - 2);
                (void)avail;
                int kl = (nd.n_geom <= 3) ? 0 : (nd.n_geom <= 5 ? 1 : (nd.n_geom <= 6 ? 3 : kmin));
                auto cs = rational_bridges(nd, kl);
                int take = std::min<int>(per_node, static_cast<int>(cs.size()));
                for (int i = 0; i < take; ++i) moves.push_back({static_cast<int>(ni), cs[i]});
            }
            if (allow_orbit) {
                auto cs = orbit_bridges(nd, 3, orbit_samples, mix64(seed ^ (level * 131 + ni)));
                int take = std::min<int>(per_node, static_cast<int>(cs.size()));
                for (int i = 0; i < take; ++i) moves.push_back({static_cast<int>(ni), cs[i]});
            }
        }
        std::cout << "  [bridge-gen] W=" << c_W << " rank_rej=" << c_rank << " int_rej=" << c_int << " smooth_rej=" << c_smooth << " hits_rej=" << c_hits << " tan_rej=" << c_tan << " acc=" << c_acc << "\n";
        c_W = c_rank = c_int = c_smooth = c_hits = c_tan = c_acc = 0;
        if (moves.empty()) { std::cout << "[level " << level << "] no moves\n"; break; }
        std::vector<Eval> evs(moves.size());
        parallel_for(moves.size(), [&](size_t i) {
            evs[i] = evaluate(beam[moves[i].node], moves[i].c, mix64(seed ^ (0xABCDEFULL * (i + 1)) ^ (static_cast<uint64_t>(level) << 20)));
        });
        {
            std::map<std::tuple<int, int, int, int>, int> kd;
            for (size_t i = 0; i < moves.size(); ++i) if (evs[i].ok) {
                const Node& nd0 = beam[moves[i].node];
                kd[{moves[i].c.type * 10 + (moves[i].c.orbit ? 5 : 0), moves[i].c.k, evs[i].nb - nd0.nb, evs[i].E - nd0.E}]++;
            }
            std::cout << "  [diag] (type,k,dnb,dE) top:";
            int shown = 0;
            for (auto it = kd.begin(); it != kd.end() && shown < 40; ++it, ++shown)
                std::cout << " (" << std::get<0>(it->first) << "," << std::get<1>(it->first) << "," << std::get<2>(it->first) << "," << std::get<3>(it->first) << ")x" << it->second;
            std::cout << "\n";
        }
        std::vector<Node> next;
        for (size_t i = 0; i < moves.size(); ++i) {
            const auto& ev = evs[i];
            if (!ev.ok) continue;
            const Node& nd = beam[moves[i].node];
            const Cand& c = moves[i].c;
            int dnb = c.type == 1 ? 31 : (c.orbit ? 90 : 30);
            if (ev.nb != nd.nb + dnb) continue;
            Node nn = nd;
            nn.orbs.push_back(c.S);
            nn.rr = ev.rr;
            nn.h = ev.h; nn.nb = ev.nb; nn.E = ev.E;
            int idx = static_cast<int>(nn.orbs.size()) - 1;
            if (c.type == 1) {
                nn.one_done += 1; nn.n_geom += 1; nn.n_lines += 1;
                nn.used.insert({c.a, c.fa, c.sa});
                nn.used.insert({idx, 0, 0});
            } else if (c.orbit) {
                nn.br_done += 3; nn.n_geom += 3; nn.n_lines += 6; nn.has_orbit = true;
                for (int kk = 0; kk < 3; ++kk) {
                    nn.used.insert({c.a, c.fa, 100 + frob(FP3::from_id(c.sa), kk).id()});
                    nn.used.insert({c.b, c.fb, 100 + frob(FP3::from_id(c.sb), kk).id()});
                }
                nn.used.insert({idx, 0, 0}); nn.used.insert({idx, 0, 13});
            } else {
                nn.br_done += 1; nn.n_geom += 1; nn.n_lines += 2;
                nn.used.insert({c.a, c.fa, c.sa});
                nn.used.insert({c.b, c.fb, c.sb});
                nn.used.insert({idx, 0, 0}); nn.used.insert({idx, 0, 13});
            }
            int one_left = 4 - nn.one_done, br_left = 9 - nn.br_done;
            bool done = (one_left == 0 && br_left == 0);
            if (done && !(nn.h == 461 && nn.E == 0 && nn.has_orbit)) continue;
            if (nn.h > 461) continue;
            if (nn.n_geom >= 3 && nn.E > 3 * one_left + br_left / 3 + 2) continue;
            nn.log.push_back("L" + std::to_string(level) + (c.type == 1 ? " one-line a=" : (c.orbit ? " orbit a=" : " bridge a=")) +
                             std::to_string(c.a) + (c.type == 1 ? "" : " b=" + std::to_string(c.b)) + " k=" + std::to_string(c.k) +
                             " h=" + std::to_string(ev.h) + " nb=" + std::to_string(ev.nb) + " E=" + std::to_string(ev.E));
            next.push_back(std::move(nn));
        }
        std::vector<size_t> order(next.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = i;
        auto score = [&](const Node& x) { return 4 * x.E + (x.has_orbit ? 0 : 6) + (4 - x.one_done) ; };
        std::stable_sort(order.begin(), order.end(), [&](size_t x, size_t y) { return score(next[x]) < score(next[y]); });
        std::vector<Node> kept;
        std::set<std::tuple<int, int, int, SurfKey>> seen;
        std::map<std::string, int> per_parent;
        int cap_parent = std::max(2, beam_w / 3);
        for (size_t oi : order) {
            auto& nd = next[oi];
            auto key = std::make_tuple(nd.h, nd.nb, nd.E, surf_key(nd.orbs.back()));
            if (!seen.insert(key).second) continue;
            std::string parent = nd.log.size() >= 2 ? nd.log[nd.log.size() - 2] : "root";
            if (per_parent[parent]++ >= cap_parent) continue;
            kept.push_back(std::move(nd));
            if (static_cast<int>(kept.size()) >= beam_w) break;
        }
        std::cout << "[level " << level << " (" << elapsed() << "s)] moves=" << moves.size() << " kept=" << kept.size();
        for (const auto& nd : kept) std::cout << " (" << nd.one_done << "/" << nd.br_done << (nd.has_orbit ? "o" : "") << " h" << nd.h << " nb" << nd.nb << " E" << nd.E << ")";
        std::cout << "\n";
        if (kept.empty()) break;
        for (const auto& nd : kept) {
            if (nd.one_done == 4 && nd.br_done == 9 && nd.has_orbit && nd.h == 461 && nd.nb == 426 && nd.E == 0) {
                std::mt19937 r(1);
                Sextic F = nd.rr->random_nullvec(r);
                for (int i = 0; i < 462; ++i) if (F[i]) { int iv = INV13[F[i]]; for (int j = i; j < 462; ++j) F[j] = F[j] * iv % 13; break; }
                write_witness(out, nd, F, seed, elapsed());
                std::cout << "{\"ok\":true,\"h_Z\":461,\"nb_rk\":426,\"e_proj\":0,\"orbits\":" << nd.orbs.size() << ",\"out\":\"" << out << "\"}\n";
                return 0;
            }
        }
        // Keep the best partial configuration for inspection.
        {
            const Node& bst = kept[0];
            std::mt19937 r(1);
            Sextic F = bst.rr->random_nullvec(r);
            write_witness(out + ".partial.json", bst, F, seed, elapsed());
        }
        beam = std::move(kept);
        if (level > 20) break;
    }
    std::cout << "{\"ok\":false,\"reason\":\"beam exhausted\",\"seconds\":" << elapsed() << "}\n";
    return 1;
}
