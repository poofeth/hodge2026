// explore_early.cpp  (Wave 2i Thread 5i)
// Measures dim (I_Z)_2, dim (I_Z)_3, h_Z, nb and E = h_Z - 35 - nb along small construction schedules of
// F_13-rational split quadric surfaces, to locate hidden degeneracies (quadric traps) before a search.
// Schedule tokens (surfaces are numbered 1, 2, ... in order of creation):
//   F        free random surface
//   La       one-line attachment: random P^3 through an unused family-0 ruling of S_a, random quadric
//   Bab      bridge through unused rulings of S_a and S_b with a random quadric
//   Oab      open bridge (quadric deferred)
//   Cabj     bridge through rulings of S_a, S_b closing the open surface S_j along Lambda cap Lambda_j
// Usage: explore_early --schedule "F,L1,B12,B13" [--trials N] [--seed S]
#include "cfg426.hpp"

using namespace h41;
using namespace cfg;

struct Slot { bool open = false; QuadSurf S; std::vector<IV> W; std::set<int> used; };

static std::vector<std::string> split(const std::string& s, char c) {
    std::vector<std::string> out; std::string cur;
    for (char ch : s) { if (ch == c) { out.push_back(cur); cur.clear(); } else cur += ch; }
    if (!cur.empty()) out.push_back(cur);
    return out;
}
static bool meets_all_in_lines(const std::vector<Slot>& sl, const std::vector<IV>& W) {
    for (const auto& s : sl) if (!lambda_meets_in_line(s.S, W)) return false;
    return true;
}
static int pick_ruling(const Slot& s, std::mt19937& rng) {
    std::vector<int> c;
    for (int p = 0; p < 14; ++p) if (!s.used.count(p)) c.push_back(p);
    if (c.empty()) return -1;
    return c[rng() % c.size()];
}

int main(int argc, char** argv) {
    std::string sched = "F,L1,B12,B13";
    int trials = 5;
    uint64_t seed = 7;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nxt = [&]() { return std::string(argv[++i]); };
        if (a == "--schedule") sched = nxt();
        else if (a == "--trials") trials = std::stoi(nxt());
        else if (a == "--seed") seed = std::stoull(nxt());
    }
    auto toks = split(sched, ',');
    std::map<std::string, int> summary;
    for (int tr = 0; tr < trials; ++tr) {
        std::mt19937 rng(static_cast<uint32_t>(mix64(seed * 7919 + tr)));
        bool okall = false;
        for (int attempt = 0; attempt < 200 && !okall; ++attempt) {
            std::vector<Slot> sl;
            bool fail = false;
            std::string trace;
            for (const auto& t : toks) {
                char op = t[0];
                if (op == 'F') {
                    bool got = false;
                    for (int g = 0; g < 50 && !got; ++g) {
                        QuadSurf S = random_rational_surface(rng);
                        std::vector<IV> W(4);
                        for (int r = 0; r < 4; ++r) W[r] = toI(S.V[r]);
                        if (!meets_all_in_lines(sl, W)) continue;
                        Slot s; s.S = S; s.W = W; sl.push_back(s); got = true;
                    }
                    if (!got) { fail = true; break; }
                } else if (op == 'L') {
                    int a = t[1] - '1';
                    int pa = pick_ruling(sl[a], rng);
                    IV A0, A1; ruling0(sl[a].S, pa, A0, A1);
                    bool got = false;
                    for (int g = 0; g < 100 && !got; ++g) {
                        IV y0(6), y1(6);
                        for (int k = 0; k < 6; ++k) { y0[k] = rng() % 13; y1[k] = rng() % 13; }
                        std::vector<IV> W = {A0, A1, y0, y1};
                        std::vector<std::vector<int>> M(W.begin(), W.end());
                        if (rank13(M) != 4 || !meets_all_in_lines(sl, W)) continue;
                        std::vector<int> allowed = {2, 3, 5, 6, 7, 8, 9};
                        IV coef(7);
                        for (auto& x : coef) x = rng() % 13;
                        QuadSurf S = surface_from_quadric(W, allowed, coef);
                        if (!S.valid) continue;
                        Slot s; s.S = S; s.W = W; s.used = {0}; sl.push_back(s); sl[a].used.insert(pa); got = true;
                    }
                    if (!got) { fail = true; break; }
                } else if (op == 'P') {
                    // Pab:k  bridge through rulings of S_a, S_b with exactly k designed points on distinct surfaces
                    int a = t[1] - '1', b = t[2] - '1';
                    int k = t[4] - '0';
                    bool got = false;
                    std::vector<QuadSurf> cur;
                    for (const auto& s : sl) cur.push_back(s.S);
                    Node nd; for (const auto& s : sl) { SInfo si; si.S = s.S; si.used = s.used; nd.s.push_back(si); }
                    for (int g = 0; g < 400 && !got; ++g) {
                        int pa = pick_ruling(sl[a], rng), pb = pick_ruling(sl[b], rng);
                        IV A0, A1, B0, B1; ruling0(sl[a].S, pa, A0, A1); ruling0(sl[b].S, pb, B0, B1);
                        std::vector<IV> W = {A0, A1, B0, B1};
                        std::vector<int> allowed = {2, 3, 5, 6};
                        LamInfo li = lambda_info(nd, W, {a, b}, allowed, {{A0, A1}, {B0, B1}});
                        if (!li.ok) continue;
                        std::vector<int> ones;
                        for (size_t i = 0; i < li.bundles.size(); ++i) if (li.bundles[i].sz == 1) ones.push_back(static_cast<int>(i));
                        std::shuffle(ones.begin(), ones.end(), rng);
                        std::vector<int> pickb; std::set<int> surfs;
                        for (int i : ones) if (!surfs.count(li.bundles[i].c) && static_cast<int>(pickb.size()) < k) { pickb.push_back(i); surfs.insert(li.bundles[i].c); }
                        if (static_cast<int>(pickb.size()) < k) continue;
                        std::vector<IV> A;
                        for (int i : pickb) A.push_back(li.bundles[i].rows[0]);
                        auto ker = A.empty() ? std::vector<IV>{{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}} : nullspace13(A, 4);
                        if (static_cast<int>(ker.size()) != 4 - k) continue;
                        IV coef(4, 0);
                        for (auto& v : ker) { int c = rng() % 13; for (int j = 0; j < 4; ++j) coef[j] = md(coef[j] + c * v[j]); }
                        int hits = 0; bool tang = false;
                        for (const auto& bd : li.bundles) { bool okb = true; for (int r = 0; r < bd.sz; ++r) if (!row_zero(bd.rows[r], coef)) okb = false; if (okb) hits += bd.sz; }
                        for (const auto& tr : li.tangent_rows) if (row_zero(tr, coef)) tang = true;
                        if (hits != k || tang) continue;
                        QuadSurf S = surface_from_quadric(W, allowed, coef);
                        if (!S.valid) continue;
                        Slot s2; s2.S = S; s2.W = W; s2.used = {0, 13}; sl.push_back(s2);
                        sl[a].used.insert(pa); sl[b].used.insert(pb);
                        got = true;
                    }
                    if (!got) { fail = true; break; }
                } else if (op == 'B' || op == 'O' || op == 'C') {
                    int a = t[1] - '1', b = t[2] - '1';
                    int j = (op == 'C') ? t[3] - '1' : -1;
                    bool got = false;
                    for (int g = 0; g < 200 && !got; ++g) {
                        int pa = pick_ruling(sl[a], rng), pb = pick_ruling(sl[b], rng);
                        if (pa < 0 || pb < 0) break;
                        IV A0, A1, B0, B1; ruling0(sl[a].S, pa, A0, A1); ruling0(sl[b].S, pb, B0, B1);
                        std::vector<IV> W = {A0, A1, B0, B1};
                        std::vector<std::vector<int>> M(W.begin(), W.end());
                        if (rank13(M) != 4 || !meets_all_in_lines(sl, W)) continue;
                        std::array<Vec6, 4> Wx; for (int r = 0; r < 4; ++r) Wx[r] = toV(W[r]);
                        if (op == 'B') {
                            std::array<FP3, 4> m; for (auto& x : m) x = FP3::k(rng() % 13);
                            QuadSurf S = quad_from_two_lines(Wx, m, 1);
                            if (!S.valid) continue;
                            Slot s; s.S = S; s.W = W; s.used = {0, 13}; sl.push_back(s);
                        } else if (op == 'O') {
                            Slot s; s.open = true; s.S = make_quadsurf(Wx, 1); s.W = W; s.used = {0, 13}; sl.push_back(s);
                        } else {
                            if (!sl[j].open) { fail = true; break; }
                            auto m = line_of_intersection(sl[j].S, W);
                            if (m.empty()) continue;
                            if (!lines_skew(W[0], W[1], m[0], m[1]) || !lines_skew(W[2], W[3], m[0], m[1])) continue;
                            if (!lines_skew(sl[j].W[0], sl[j].W[1], m[0], m[1]) || !lines_skew(sl[j].W[2], sl[j].W[3], m[0], m[1])) continue;
                            QuadSurf Sj = close_with_line(sl[j].W, m[0], m[1]);
                            QuadSurf Sn = close_with_line(W, m[0], m[1]);
                            if (!Sj.valid || !Sn.valid) continue;
                            int pj = find_pid(Sj, m[0], m[1]), pn = find_pid(Sn, m[0], m[1]);
                            if (pj < 0 || pn < 0) continue;
                            sl[j].S = Sj; sl[j].open = false; sl[j].used.insert(pj);
                            Slot s; s.S = Sn; s.W = W; s.used = {0, 13, pn}; sl.push_back(s);
                        }
                        sl[a].used.insert(pa); sl[b].used.insert(pb);
                        got = true;
                    }
                    if (!got) { fail = true; break; }
                }
                bool anyopen = false;
                for (const auto& s : sl) if (s.open) anyopen = true;
                if (!anyopen) {
                    std::vector<QuadSurf> orbs;
                    for (const auto& s : sl) orbs.push_back(s.S);
                    int i2 = ideal_dim(orbs, 2), i3 = ideal_dim(orbs, 3);
                    Eval ev = evaluate_all(orbs, mix64(seed ^ (tr * 131 + attempt)));
                    trace += " " + t + "[I2=" + std::to_string(i2) + " I3=" + std::to_string(i3) + " h=" + std::to_string(ev.h) + " nb=" + std::to_string(ev.nb) +
                             " E=" + std::to_string(ev.E) + (ev.ok ? "" : " bad") + "]";
                } else {
                    trace += " " + t + "[open]";
                }
            }
            if (fail) continue;
            okall = true;
            std::cout << "trial " << tr << ":" << trace << "\n";
            summary[trace.substr(trace.rfind('['))]++;
        }
        if (!okall) std::cout << "trial " << tr << ": failed to realize schedule\n";
    }
    for (auto& kv : summary) std::cout << "  final " << kv.first << " x" << kv.second << "\n";
    return 0;
}
