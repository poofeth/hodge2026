// build426r.cpp  (Wave 2i Thread 5i)
// Deterministic builder for a smooth sextic fourfold X = V(F) over F_13 containing 14 split (1,1,2)
// quadric surfaces (all F_13-rational) with 22 shared lines and 71 transversal incidence points, so that
//   h_Z = 461 (F is the unique sextic through Z),  nb = 426,  E = h_Z - 35 - nb = 0.
//
// Why the Wave 2h schedule stalls. With independent incidences a new surface with l lines to earlier
// surfaces and p points costs 6 l + p of its 17 parameters, so E changes by 17 - 6 l - p. The Wave 2h start
// (three free surfaces, six points) has E = 10, and later bridges can only lower E by hitting more points
// than they have parameters for, which over F_13 preferentially lands on excess components.
// Quadric trap: while (I_Z)_2 != 0, a bridge through 3 points lies on every quadric of (I_Z)_2, and then
// meets every other surface automatically, which creates dependent incidences. So (I_Z)_2 must die first.
// Early phase used here (E = 1 at (I_Z)_2 = 0, the minimum for an incremental construction with l <= 2):
//   S1 free; S2 shares a ruling of S1; S3, S4 are open bridges Lambda = span(l_1, l_2) with rulings of S1, S2;
//   S5 = span(l_1', l_2') closes S3 through the line m35 = Lambda5 cap Lambda3 (S3 and S5 both contain m35);
//   S6 = span of rulings of two closed surfaces closes S4 through m46 = Lambda6 cap Lambda4.
//   Bookkeeping: n = 6, L = 11, P = 0, h = 217, nb = 181, E = 1, and 9 n - 3 L = 21 quadric conditions.
// Later phase: 3 two-line bridges with 5 points and 5 one-line attachments with 11 points (each exactly
// determined: quadric coefficients absorb points linearly, line or P^3 positions absorb the rest), plus one
// extra point somewhere, which must lower E from 1 to 0. Every move is accepted only if the exact recomputed
// values satisfy dh = 49 - 7 l - p, dnb = 32 - l and dE = 17 - 6 l - p (independence of every incidence).
// Points on a line m_c = Lambda cap Lambda_c come as two F_13 points (two 1-row bundles) or an F_{13^2}
// conjugate pair (one 2-row bundle: the new quadric restricted to m_c is proportional to S_c restricted to m_c).
// Usage: build426r --seed S [--threads T] [--beam B] [--eval-cap K] [--out W.json] [--early-only]



#include "cfg426.hpp"

using namespace h41;
using namespace cfg;

// Early phase (schedule F, L1, B12, P23:1, P14:2; measured with explore_early.cpp):
//   S1 free; S2 contains a family-0 ruling of S1 (random P^3 and quadric); S3 = bridge(S1, S2) with a random
//   quadric; S4 = bridge(S2, S3) through 1 point of S1; S5 = bridge(S1, S4) through 1 point of S2 and 1 of S3.
//   Then (I_Z)_2 = 0, h = 193, nb = 153, E = 5, L = 7, P = 3. Rule behind the quadric count: a quadric Q in
//   (I_Z)_2 restricts to every Lambda_i as a_i q_i; a non-adjacent pair with at most one common point forces
//   a_i = a_j = 0, while adjacent pairs impose nothing. While (I_Z)_2 != 0 a bridge carries at most 2
//   independent points (trap lemma), so each such step costs E >= 3; E = 5 is the floor found for (I_Z)_2 = 0.
static bool g_diag = false;
static int pick_ruling(const SInfo& si, std::mt19937& rng) {
    std::vector<int> c;
    for (int p = 0; p < 14; ++p) if (ruling_ok(si, p)) c.push_back(p);
    return c.empty() ? -1 : c[rng() % c.size()];
}
static bool add_oneline_random(Node& nd, int a, std::mt19937& rng) {
    std::vector<int> allowed = {2, 3, 5, 6, 7, 8, 9};
    for (int g = 0; g < 200; ++g) {
        int pa = pick_ruling(nd.s[a], rng);
        if (pa < 0) return false;
        IV A0, A1; ruling0(nd.s[a].S, pa, A0, A1);
        IV y0(6), y1(6);
        for (int k = 0; k < 6; ++k) { y0[k] = static_cast<int>(rng() % 13); y1[k] = static_cast<int>(rng() % 13); }
        std::vector<IV> W = {A0, A1, y0, y1};
        LamInfo li = lambda_info(nd, W, {a}, allowed, {{A0, A1}});
        if (!li.ok) continue;
        IV coef(7);
        for (auto& x : coef) x = static_cast<int>(rng() % 13);
        bool hit = false;
        for (const auto& bd : li.bundles) { bool okb = true; for (int r = 0; r < bd.sz; ++r) if (!row_zero(bd.rows[r], coef)) okb = false; if (okb) hit = true; }
        for (const auto& tr : li.tangent_rows) if (row_zero(tr, coef)) hit = true;
        if (hit) continue;
        QuadSurf S = surface_from_quadric(W, allowed, coef);
        if (!S.valid) continue;
        SInfo si; si.S = S; si.used = {0};
        nd.s[a].used.insert(pa);
        nd.s.push_back(si);
        return true;
    }
    return false;
}
// Bridge through rulings of S_a and S_b with exactly one designed point on each surface listed in targets.
static bool add_bridge_points(Node& nd, int a, int b, const std::vector<int>& targets, std::mt19937& rng) {
    std::vector<int> allowed = {2, 3, 5, 6};
    int k = static_cast<int>(targets.size());
    for (int g = 0; g < 2000; ++g) {
        int pa = pick_ruling(nd.s[a], rng), pb = pick_ruling(nd.s[b], rng);
        if (pa < 0 || pb < 0) return false;
        IV A0, A1, B0, B1; ruling0(nd.s[a].S, pa, A0, A1); ruling0(nd.s[b].S, pb, B0, B1);
        std::vector<IV> W = {A0, A1, B0, B1};
        LamInfo li = lambda_info(nd, W, {a, b}, allowed, {{A0, A1}, {B0, B1}});
        if (!li.ok) continue;
        std::vector<int> pick;
        bool okp = true;
        for (int t : targets) {
            std::vector<int> c;
            for (size_t i = 0; i < li.bundles.size(); ++i) if (li.bundles[i].sz == 1 && li.bundles[i].c == t) c.push_back(static_cast<int>(i));
            if (c.empty()) { okp = false; break; }
            pick.push_back(c[rng() % c.size()]);
        }
        if (!okp) continue;
        std::vector<IV> A;
        for (int i : pick) A.push_back(li.bundles[i].rows[0]);
        auto ker = A.empty() ? std::vector<IV>{{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}} : nullspace13(A, 4);
        if (static_cast<int>(ker.size()) != 4 - k) continue;
        IV coef(4, 0);
        for (auto& v : ker) { int c = static_cast<int>(rng() % 13); for (int j = 0; j < 4; ++j) coef[j] = md(coef[j] + c * v[j]); }
        int hits = 0; bool tang = false;
        std::vector<Bundle> hb;
        for (const auto& bd : li.bundles) {
            bool okb = true;
            for (int r = 0; r < bd.sz; ++r) if (!row_zero(bd.rows[r], coef)) okb = false;
            if (okb) { hits += bd.sz; hb.push_back(bd); }
        }
        for (const auto& tr : li.tangent_rows) if (row_zero(tr, coef)) tang = true;
        if (hits != k || tang) continue;
        QuadSurf S = surface_from_quadric(W, allowed, coef);
        if (!S.valid) continue;
        SInfo si; si.S = S; si.used = {0, 13};
        for (const auto& bd : hb) { si.pts.push_back(bd.X); nd.s[bd.c].pts.push_back(bd.X); }
        nd.s[a].used.insert(pa); nd.s[b].used.insert(pb);
        nd.s.push_back(si);
        nd.P += k;
        return true;
    }
    return false;
}
static bool early_phase(uint64_t seed, Node& out, int& tries_used) {
    std::mt19937 rng(static_cast<uint32_t>(mix64(seed)));
    for (int attempt = 0; attempt < 60; ++attempt) {
        tries_used = attempt + 1;
        Node nd;
        SInfo s1; s1.S = random_rational_surface(rng);
        nd.s.push_back(s1);
        if (!add_oneline_random(nd, 0, rng)) continue;                 // S2
        if (!add_bridge_points(nd, 0, 1, {}, rng)) continue;           // S3
        if (!add_bridge_points(nd, 1, 2, {0}, rng)) continue;          // S4: 1 point on S1
        if (!add_bridge_points(nd, 0, 3, {1, 2}, rng)) continue;       // S5: points on S2, S3
        std::vector<QuadSurf> orbs;
        for (const auto& x : nd.s) orbs.push_back(x.S);
        if (ideal_dim(orbs, 2) != 0) continue;
        Eval ev = evaluate_all(orbs, mix64(seed ^ (0x5151ULL + attempt)));
        if (!ev.ok) continue;
        nd.rr = ev.rr; nd.h = ev.h; nd.nb = ev.nb; nd.E = ev.E; nd.L = 7;
        nd.log.push_back("early F,L1,B12,P23:1,P14:2 attempt=" + std::to_string(attempt) + " h=" + std::to_string(ev.h) +
                         " nb=" + std::to_string(ev.nb) + " E=" + std::to_string(ev.E) + " I2=0 I3=" + std::to_string(ideal_dim(orbs, 3)));
        if (ev.h != 193 || ev.nb != 153 || ev.E != 5) continue;
        out = nd;
        return true;
    }
    return false;
}

// ---------------------------------------------------------------------------------------------
// Later phase moves.
// ---------------------------------------------------------------------------------------------
struct Move {
    int type = 0;            // 2: bridge, 1: one-line attachment
    int a = -1, b = -1, pa = -1, pb = -1;
    QuadSurf S;
    int hits = 0;
    std::vector<Bundle> hit_bundles;
    uint64_t key = 0;
};
static void collect_hits(const LamInfo& li, const IV& coef, std::vector<Bundle>& out) {
    for (const auto& bd : li.bundles) {
        bool okb = true;
        for (int r = 0; r < bd.sz; ++r) if (!row_zero(bd.rows[r], coef)) { okb = false; break; }
        if (okb) out.push_back(bd);
    }
}
static std::vector<Move> bridge_moves(const Node& nd, int kmin, int kmax) {
    struct Job { int a, b; };
    std::vector<Job> jobs;
    for (size_t a = 0; a < nd.s.size(); ++a) for (size_t b = a + 1; b < nd.s.size(); ++b) jobs.push_back({static_cast<int>(a), static_cast<int>(b)});
    std::vector<std::vector<Move>> out(jobs.size());
    std::vector<int> allowed = {2, 3, 5, 6};
    parallel_for(jobs.size(), [&](size_t ji) {
        int a = jobs[ji].a, b = jobs[ji].b;
        for (int pa = 0; pa < 14; ++pa) {
            if (!ruling_ok(nd.s[a], pa)) continue;
            IV A0, A1; ruling0(nd.s[a].S, pa, A0, A1);
            for (int pb = 0; pb < 14; ++pb) {
                if (!ruling_ok(nd.s[b], pb)) continue;
                IV B0, B1; ruling0(nd.s[b].S, pb, B0, B1);
                std::vector<IV> W = {A0, A1, B0, B1};
                LamInfo li = lambda_info(nd, W, {a, b}, allowed, {{A0, A1}, {B0, B1}});
                if (!li.ok) continue;
                auto qs = quad_search(li, 4, kmin, 0, 1LL << 40);
                for (auto& q : qs) {
                    if (q.hits > kmax) continue;
                    QuadSurf Sn = surface_from_quadric(W, allowed, q.coef);
                    if (!Sn.valid) continue;
                    Move mv; mv.type = 2; mv.a = a; mv.b = b; mv.pa = pa; mv.pb = pb; mv.S = Sn; mv.hits = q.hits;
                    collect_hits(li, q.coef, mv.hit_bundles);
                    uint64_t k = (static_cast<uint64_t>(ji) << 40) ^ (static_cast<uint64_t>(pa) << 32) ^ (static_cast<uint64_t>(pb) << 24);
                    for (int x : q.coef) k = k * 13 + static_cast<uint64_t>(x);
                    mv.key = mix64(k);
                    out[ji].push_back(mv);
                }
            }
        }
    });
    std::vector<Move> all;
    for (auto& v : out) for (auto& m : v) all.push_back(m);
    std::stable_sort(all.begin(), all.end(), [](const Move& x, const Move& y) { return x.hits != y.hits ? x.hits > y.hits : x.key < y.key; });
    return all;
}
static std::atomic<long long> o_smp{0}, o_li{0}, o_rows{0}, o_q{0}, o_qmax{0}, o_valid{0};
static std::vector<Move> oneline_moves(const Node& nd, int kmin, int kmax, int samples, uint64_t seed, long long subset_cap) {
    // rational points of the existing surfaces (off shared lines and incidence points)
    std::vector<std::vector<IV>> RP(nd.s.size());
    for (size_t i = 0; i < nd.s.size(); ++i) {
        for (int x = 0; x < 14; ++x) for (int y = 0; y < 14; ++y) {
            FP3 s, t, u, v; p1_grid(x, 14, s, t); p1_grid(y, 14, u, v);
            IV X = toI(surf_point(nd.s[i].S, s, t, u, v));
            bool bad = false;
            for (size_t j = 0; j < nd.s.size() && !bad; ++j) if (j != i && on_surf(nd.s[j].S, X)) bad = true;
            if (!bad) RP[i].push_back(X);
        }
    }
    struct Job { int a, pa; };
    std::vector<Job> jobs;
    for (size_t a = 0; a < nd.s.size(); ++a) for (int pa = 0; pa < 14; ++pa) if (ruling_ok(nd.s[a], pa)) jobs.push_back({static_cast<int>(a), pa});
    std::vector<std::vector<Move>> out(jobs.size());
    std::vector<int> allowed = {2, 3, 5, 6, 7, 8, 9};   // all but z0^2, z0z1, z1^2
    int per_job = std::max(1, samples / std::max<int>(1, static_cast<int>(jobs.size())));
    parallel_for(jobs.size(), [&](size_t ji) {
        int a = jobs[ji].a, pa = jobs[ji].pa;
        std::mt19937_64 rng(mix64(seed ^ (ji * 0x9E37ULL + 17)));
        IV A0, A1; ruling0(nd.s[a].S, pa, A0, A1);
        std::vector<int> others;
        for (size_t c = 0; c < nd.s.size(); ++c) if (static_cast<int>(c) != a) others.push_back(static_cast<int>(c));
        for (int smp = 0; smp < per_job; ++smp) {
            int b = others[rng() % others.size()], c = others[rng() % others.size()];
            if (b == c || RP[b].empty() || RP[c].empty()) { --smp; continue; }
            o_smp++;
            IV X = RP[b][rng() % RP[b].size()], Y = RP[c][rng() % RP[c].size()];
            std::vector<IV> W = {A0, A1, X, Y};
            LamInfo li = lambda_info(nd, W, {a}, allowed, {{A0, A1}});
            if (!li.ok) continue;
            o_li++;
            int rows = 0;
            for (const auto& bd : li.bundles) rows += bd.sz;
            if (rows < kmin) continue;
            o_rows++;
            // Force the designed points X and Y, then enumerate 4-row subsets of the other bundles.
            int ix = -1, iy = -1;
            IV Xn = normalize(X), Yn = normalize(Y);
            for (size_t i = 0; i < li.bundles.size(); ++i) {
                if (li.bundles[i].sz != 1) continue;
                IV Bn = normalize(li.bundles[i].X);
                if (Bn == Xn) ix = static_cast<int>(i);
                if (Bn == Yn) iy = static_cast<int>(i);
            }
            if (ix < 0 || iy < 0) continue;
            auto K = nullspace13({li.bundles[ix].rows[0], li.bundles[iy].rows[0]}, 7);   // 5 x 7
            if (K.size() != 5) continue;
            LamInfo lp;   // bundles projected to the 5-dim space of quadrics through X, Y
            std::vector<int> map_idx;
            for (size_t i = 0; i < li.bundles.size(); ++i) {
                if (static_cast<int>(i) == ix || static_cast<int>(i) == iy) continue;
                Bundle b2 = li.bundles[i];
                for (int r = 0; r < b2.sz; ++r) {
                    IV pr(5);
                    for (int t = 0; t < 5; ++t) { int acc = 0; for (int k = 0; k < 7; ++k) acc += li.bundles[i].rows[r][k] * K[t][k]; pr[t] = md(acc); }
                    b2.rows[r] = pr;
                }
                lp.bundles.push_back(b2);
                map_idx.push_back(static_cast<int>(i));
            }
            for (const auto& tr : li.tangent_rows) {
                IV pr(5);
                for (int t = 0; t < 5; ++t) { int acc = 0; for (int k = 0; k < 7; ++k) acc += tr[k] * K[t][k]; pr[t] = md(acc); }
                lp.tangent_rows.push_back(pr);
            }
            auto qs5 = quad_search(lp, 5, kmin - 2, rng(), subset_cap);
            std::vector<QCand> qs;
            for (auto& q5 : qs5) {
                IV c7(7, 0);
                for (int t = 0; t < 5; ++t) for (int k = 0; k < 7; ++k) c7[k] = md(c7[k] + q5.coef[t] * K[t][k]);
                QCand q; q.coef = normalize(c7); q.hits = q5.hits + 2; qs.push_back(q);
            }
            for (auto& q : qs) {
                o_q++;
                if (q.hits > kmax) continue;
                o_qmax++;
                QuadSurf Sn = surface_from_quadric(W, allowed, q.coef);
                if (!Sn.valid) continue;
                o_valid++;
                Move mv; mv.type = 1; mv.a = a; mv.pa = pa; mv.S = Sn; mv.hits = q.hits;
                collect_hits(li, q.coef, mv.hit_bundles);
                uint64_t k = (static_cast<uint64_t>(ji) << 40) ^ (static_cast<uint64_t>(smp) << 20);
                for (int x : q.coef) k = k * 13 + static_cast<uint64_t>(x);
                mv.key = mix64(k);
                out[ji].push_back(mv);
            }
        }
    });
    std::vector<Move> all;
    std::set<SurfKey> seen;
    for (auto& v : out) for (auto& m : v) if (seen.insert(surf_key(m.S)).second) all.push_back(m);
    std::stable_sort(all.begin(), all.end(), [](const Move& x, const Move& y) { return x.hits != y.hits ? x.hits > y.hits : x.key < y.key; });
    return all;
}

static Node apply_move(const Node& nd, const Move& mv, const Eval& ev) {
    Node nn = nd;
    SInfo si; si.S = mv.S;
    si.used.insert(0);
    nn.s[mv.a].used.insert(mv.pa);
    if (mv.type == 2) { si.used.insert(13); nn.s[mv.b].used.insert(mv.pb); }
    for (const auto& bd : mv.hit_bundles) if (bd.sz == 1) { si.pts.push_back(bd.X); nn.s[bd.c].pts.push_back(bd.X); }
    nn.s.push_back(si);
    nn.rr = ev.rr; nn.h = ev.h; nn.nb = ev.nb; nn.E = ev.E;
    nn.L += mv.type;
    nn.P += mv.hits;
    nn.log.push_back(std::string(mv.type == 2 ? "bridge" : "oneline") + " a=" + std::to_string(mv.a) + (mv.type == 2 ? " b=" + std::to_string(mv.b) : "") +
                     " hits=" + std::to_string(mv.hits) + " h=" + std::to_string(ev.h) + " nb=" + std::to_string(ev.nb) + " E=" + std::to_string(ev.E));
    return nn;
}


// Beam checkpoints: plain text, one node per block (surfaces by their 4 x 6 F_13 vertices, used rulings,
// incidence points, counters and log). Loading recomputes (h, nb, E) exactly.
static void save_beam(const std::string& path, const std::vector<Node>& beam) {
    std::ofstream f(path);
    f << beam.size() << "\n";
    for (const auto& nd : beam) {
        f << nd.s.size() << " " << nd.L << " " << nd.P << " " << nd.h << " " << nd.nb << " " << nd.E << "\n";
        for (const auto& si : nd.s) {
            for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) f << si.S.V[r][c].c0 << " ";
            f << si.used.size();
            for (int u : si.used) f << " " << u;
            f << " " << si.pts.size();
            for (const auto& p : si.pts) for (int k = 0; k < 6; ++k) f << " " << p[k];
            f << "\n";
        }
        f << nd.log.size() << "\n";
        for (const auto& l : nd.log) f << l << "\n";
    }
}
static std::vector<Node> load_beam(const std::string& path, uint64_t seed) {
    std::ifstream f(path);
    size_t nb; f >> nb;
    std::vector<Node> beam;
    for (size_t i = 0; i < nb; ++i) {
        Node nd; size_t ns; int h0, nb0, E0;
        f >> ns >> nd.L >> nd.P >> h0 >> nb0 >> E0;
        for (size_t j = 0; j < ns; ++j) {
            std::array<Vec6, 4> V{};
            for (int r = 0; r < 4; ++r) for (int c = 0; c < 6; ++c) { int x; f >> x; V[r][c] = FP3::k(x); }
            SInfo si; si.S = make_quadsurf(V, 1);
            size_t nu; f >> nu;
            for (size_t k = 0; k < nu; ++k) { int u; f >> u; si.used.insert(u); }
            size_t np; f >> np;
            for (size_t k = 0; k < np; ++k) { IV p(6); for (int t = 0; t < 6; ++t) f >> p[t]; si.pts.push_back(p); }
            nd.s.push_back(si);
        }
        size_t nl; f >> nl; std::string line; std::getline(f, line);
        for (size_t k = 0; k < nl; ++k) { std::getline(f, line); nd.log.push_back(line); }
        std::vector<QuadSurf> orbs;
        for (const auto& si : nd.s) orbs.push_back(si.S);
        Eval ev = evaluate_all(orbs, mix64(seed ^ (i * 977 + 5)));
        if (!ev.ok || ev.h != h0 || ev.nb < nb0) {
            std::cout << "[resume] node " << i << " failed recheck: ok=" << ev.ok << " h=" << ev.h << "/" << h0 << " nb=" << ev.nb << "/" << nb0
                      << " E=" << ev.E << "/" << E0 << " surfaces=" << nd.s.size() << "\n";
            continue;
        }
        nd.rr = ev.rr; nd.h = ev.h; nd.nb = ev.nb; nd.E = ev.E;
        beam.push_back(nd);
    }
    return beam;
}

static void write_witness(const std::string& path, const Node& nd, const Sextic& F, uint64_t seed, double secs) {
    std::ofstream f(path);
    f << "{\n  \"builder\": \"src/build426r.cpp\",\n  \"seed\": " << seed << ",\n  \"build_seconds\": " << secs << ",\n";
    f << "  \"prime\": 13,\n  \"field_extension\": \"F_13[t]/(t^3 - 2)\",\n";
    f << "  \"orbit_count\": " << nd.s.size() << ",\n  \"f13_orbit_count\": " << nd.s.size() << ",\n  \"fp3_orbit_count\": 0,\n";
    f << "  \"geometric_surface_count\": " << nd.s.size() << ",\n  \"shared_lines\": " << nd.L << ",\n  \"incidence_points\": " << nd.P << ",\n";
    f << "  \"h_Z\": " << nd.h << ",\n  \"nb_rk\": " << nd.nb << ",\n  \"e_proj\": " << nd.E << ",\n";
    f << "  \"F_coeffs\": [";
    for (int i = 0; i < 462; ++i) f << F[i] << (i < 461 ? "," : "");
    f << "],\n  \"orbit_sizes\": [";
    for (size_t i = 0; i < nd.s.size(); ++i) f << 1 << (i + 1 < nd.s.size() ? "," : "");
    f << "],\n  \"orbits_V\": [\n";
    for (size_t i = 0; i < nd.s.size(); ++i) {
        f << "    [";
        for (int r = 0; r < 4; ++r) {
            f << "[";
            for (int c = 0; c < 6; ++c) { auto v = nd.s[i].S.V[r][c]; f << "[" << v.c0 << "," << v.c1 << "," << v.c2 << "]" << (c < 5 ? "," : ""); }
            f << "]" << (r < 3 ? "," : "");
        }
        f << "]" << (i + 1 < nd.s.size() ? ",\n" : "\n");
    }
    f << "  ],\n  \"build_log\": [\n";
    for (size_t i = 0; i < nd.log.size(); ++i) f << "    \"" << nd.log[i] << "\"" << (i + 1 < nd.log.size() ? ",\n" : "\n");
    f << "  ]\n}\n";
}

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    uint64_t seed = 1;
    std::string out = "witness_rigid426_p13.json";
    int beam_w = 6, eval_cap = 60, starts = 4, samples = 6000;
    long long subset_cap = 20000;
    bool early_only = false;
    std::string resume, ckpt_prefix;
    g_threads = default_threads();
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nxt = [&]() { return std::string(argv[++i]); };
        if (a == "--seed") seed = std::stoull(nxt());
        else if (a == "--out") out = nxt();
        else if (a == "--threads") g_threads = std::stoi(nxt());
        else if (a == "--beam") beam_w = std::stoi(nxt());
        else if (a == "--eval-cap") eval_cap = std::stoi(nxt());
        else if (a == "--starts") starts = std::stoi(nxt());
        else if (a == "--samples") samples = std::stoi(nxt());
        else if (a == "--subset-cap") subset_cap = std::stoll(nxt());
        else if (a == "--early-only") early_only = true;
        else if (a == "--resume") resume = nxt();
        else if (a == "--checkpoint") ckpt_prefix = nxt();
        else if (a == "--diag") g_diag = true;
    }
    auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    std::vector<Node> beam;
    for (int st = 0; st < (resume.empty() ? starts : 0); ++st) {
        Node nd; int tu = 0;
        if (early_phase(mix64(seed * 1000003ULL + st * 7), nd, tu)) {
            std::cout << "[early] start " << st << ": " << nd.log.back() << " L=" << nd.L << " P=" << nd.P << " (tries " << tu << ")\n";
            beam.push_back(nd);
        } else {
            std::cout << "[early] start " << st << ": failed after " << tu << " tries\n";
        }
    }
    std::cout << "[early] kept " << beam.size() << " starts with (h, nb, E) = (193, 153, 5) (" << elapsed() << " s)\n";
    if (!resume.empty()) { beam = load_beam(resume, seed); std::cout << "[resume] loaded " << beam.size() << " nodes from " << resume << "\n"; }
    if (early_only || beam.empty()) return beam.empty() ? 1 : 0;

    std::vector<Node> finals;
    for (int level = 1; level <= 12 && !beam.empty(); ++level) {
        struct Cand { int node; Move mv; };
        std::vector<Cand> cands;
        for (size_t ni = 0; ni < beam.size(); ++ni) {
            const Node& nd = beam[ni];
            int Rn = 14 - static_cast<int>(nd.s.size()), RL = 22 - nd.L;
            // remaining schedule: x bridges, y one-line attachments
            int x = RL - Rn, y = 2 * Rn - RL;
            std::vector<Move> mv;
            if (x > 0) {
                auto bm = bridge_moves(nd, 5, 5 + nd.E);
                mv.insert(mv.end(), bm.begin(), bm.end());
            }
            if (y > 0 && nd.s.size() >= 7) {
                auto om = oneline_moves(nd, 11, 11 + nd.E, samples, mix64(seed ^ (level * 7919 + ni)), subset_cap);
                mv.insert(mv.end(), om.begin(), om.end());
            }
            // prefer extra hits, then key; cap per node
            std::stable_sort(mv.begin(), mv.end(), [](const Move& p, const Move& q) {
                int ep = p.hits - (p.type == 2 ? 5 : 11), eq = q.hits - (q.type == 2 ? 5 : 11);
                return ep != eq ? ep > eq : p.key < q.key;
            });
            int take = std::min<int>(eval_cap, static_cast<int>(mv.size()));
            for (int i = 0; i < take; ++i) cands.push_back({static_cast<int>(ni), mv[i]});
            std::cout << "  [gen L" << level << " node " << ni << "] bridges/oneline candidates=" << mv.size() << " (x=" << x << ", y=" << y << ")"
                      << " oneline: samples=" << o_smp << " li_ok=" << o_li << " rows_ok=" << o_rows << " quadrics>=kmin=" << o_q << " <=kmax=" << o_qmax << " valid=" << o_valid << "\n";
            o_smp = o_li = o_rows = o_q = o_qmax = o_valid = 0;
        }
        std::vector<Eval> evs(cands.size());
        parallel_for(cands.size(), [&](size_t i) {
            const Node& nd0 = beam[cands[i].node];
            int target = nd0.nb + 32 - cands[i].mv.type;
            evs[i] = evaluate(nd0, cands[i].mv.S, mix64(seed ^ (0xABCDEFULL * (i + 1)) ^ (static_cast<uint64_t>(level) << 20)), target, 10);
        });
        std::vector<Node> next;
        std::map<std::string, int> stats;
        std::map<std::string, int> diag;
        for (size_t i = 0; i < cands.size(); ++i) {
            const auto& ev = evs[i];
            const Node& nd = beam[cands[i].node];
            const Move& mv = cands[i].mv;
            int l = mv.type, p = mv.hits;
            std::string tag = std::string(l == 2 ? "B" : "O") + std::to_string(p);
            if (!ev.ok) { stats[tag + ":bad"]++; continue; }
            int dh = ev.h - nd.h, dnb = ev.nb - nd.nb, dE = ev.E - nd.E;
            bool indep = (dh == 49 - 7 * l - p) && (dnb == 32 - l) && (dE == 17 - 6 * l - p);
            stats[tag + (indep ? ":ok" : ":dep(dh" + std::to_string(dh) + ",dnb" + std::to_string(dnb) + ")")]++;
            if (g_diag) {
                // signature: per hit surface, number of rational points and conjugate pairs; adjacency to sources
                std::map<int, std::pair<int, int>> per;
                for (const auto& bd : mv.hit_bundles) { if (bd.sz == 1) per[bd.c].first++; else per[bd.c].second++; }
                int n11 = 0, n2r = 0, nconj = 0;
                for (auto& kv : per) { if (kv.second.second) nconj++; else if (kv.second.first == 2) n2r++; else n11++; }
                // local quadric trap: the sub-configuration of the line sources and the hit surfaces
                std::vector<QuadSurf> sub;
                sub.push_back(nd.s[mv.a].S);
                if (mv.type == 2) sub.push_back(nd.s[mv.b].S);
                for (auto& kv : per) sub.push_back(nd.s[kv.first].S);
                int i2a = ideal_dim(sub, 2);
                sub.push_back(mv.S);
                int i2b = ideal_dim(sub, 2);
                std::string trap = (i2a > 0 && i2a == i2b) ? "trapped" : (i2a > 0 ? "I2sub>0" : "I2sub=0");
                std::string sig = std::string(l == 2 ? "B" : "O") + std::to_string(p) + " " + trap + " single=" + std::to_string(n11) + " ratpair=" + std::to_string(n2r) +
                                  " conj=" + std::to_string(nconj) + " dnb_def=" + std::to_string((32 - l) - dnb);
                diag[sig]++;
            }
            if (!indep || ev.E < 0) continue;
            Node nn = apply_move(nd, mv, ev);
            if (static_cast<int>(nn.s.size()) == 14) {
                if (nn.h == 461 && nn.L == 22) finals.push_back(nn);
                continue;
            }
            next.push_back(std::move(nn));
        }
        {
            std::map<int, int> okE;
            for (const auto& nn : next) okE[nn.E]++;
            std::cout << "[level " << level << "] next-by-E:";
            for (auto& kv : okE) std::cout << " E" << kv.first << "x" << kv.second;
            std::cout << "\n";
        }
        std::cout << "[level " << level << " (" << elapsed() << " s)] evaluated=" << cands.size() << " stats:";
        for (auto& kv : stats) std::cout << " " << kv.first << "x" << kv.second;
        std::cout << " next=" << next.size() << " finals=" << finals.size() << "\n";
        if (g_diag) for (auto& kv : diag) std::cout << "    diag " << kv.first << " x" << kv.second << "\n";
        // beam selection: lowest E first, diversity by parent
        std::stable_sort(next.begin(), next.end(), [](const Node& a, const Node& b) { return a.E < b.E; });
        std::vector<Node> kept;
        std::map<std::string, int> per_parent;
        std::set<SurfKey> seen_last;
        for (auto& nd : next) {
            if (!seen_last.insert(surf_key(nd.s.back().S)).second) continue;
            std::string parent = nd.log.size() >= 2 ? nd.log[nd.log.size() - 2] : "root";
            if (per_parent[parent]++ >= std::max(2, beam_w / 2)) continue;
            kept.push_back(nd);
            if (static_cast<int>(kept.size()) >= beam_w) break;
        }
        for (const auto& nd : kept) std::cout << "   keep n=" << nd.s.size() << " L=" << nd.L << " P=" << nd.P << " h=" << nd.h << " nb=" << nd.nb << " E=" << nd.E << "\n";
        beam = std::move(kept);
        if (!ckpt_prefix.empty() && !beam.empty()) save_beam(ckpt_prefix + "_n" + std::to_string(beam[0].s.size()) + ".txt", beam);
    }
    std::cout << "[final] " << finals.size() << " configurations with n=14, L=22, h=461\n";
    std::stable_sort(finals.begin(), finals.end(), [](const Node& a, const Node& b) { return a.nb > b.nb; });
    std::vector<Sextic> FF(finals.size());
    std::vector<int> stage(finals.size(), 0);   // 0 skipped, 1 rational singular point, 2 singular, 3 smooth
    for (size_t i = 0; i < finals.size(); ++i) {
        std::mt19937 r(1);
        Sextic F = finals[i].rr->random_nullvec(r);
        for (int k = 0; k < 462; ++k) if (F[k]) { int iv = INV13[F[k]]; for (int j = k; j < 462; ++j) F[j] = F[j] * iv % 13; break; }
        FF[i] = F;
    }
    std::vector<size_t> cand;
    for (size_t i = 0; i < finals.size(); ++i) if (finals[i].E == 0 && finals[i].nb == 426) cand.push_back(i);
    parallel_for(cand.size(), [&](size_t j) { size_t i = cand[j]; stage[i] = no_rational_singular_point(FF[i]) ? 2 : 1; });
    std::vector<size_t> cand2;
    for (size_t i : cand) if (stage[i] == 2) cand2.push_back(i);
    if (cand2.size() > 24) cand2.resize(24);
    std::cout << "[final] E=0 nb=426: " << cand.size() << ", without rational singular point: " << cand2.size() << " (" << elapsed() << " s)\n";
    parallel_for(cand2.size(), [&](size_t j) { size_t i = cand2[j]; JacobianRing JR; if (JR.build(FF[i])) stage[i] = 3; });
    for (size_t i = 0; i < finals.size(); ++i) {
        std::cout << "  [final " << i << "] nb=" << finals[i].nb << " E=" << finals[i].E << " P=" << finals[i].P << " stage=" << stage[i] << "\n";
    }
    for (size_t i = 0; i < finals.size(); ++i) if (stage[i] == 3) {
        write_witness(out, finals[i], FF[i], seed, elapsed());
        // also keep every other smooth final
        int extra = 0;
        for (size_t j = i + 1; j < finals.size(); ++j) if (stage[j] == 3) write_witness(out + ".alt" + std::to_string(++extra) + ".json", finals[j], FF[j], seed, elapsed());
        std::cout << "{\"ok\":true,\"h_Z\":" << finals[i].h << ",\"nb_rk\":" << finals[i].nb << ",\"e_proj\":" << finals[i].E << ",\"out\":\"" << out << "\",\"smooth_finals\":" << (1 + extra) << "}\n";
        return 0;
    }
    std::cout << "{\"ok\":false,\"finals\":" << finals.size() << "}\n";
    return 1;
}
