// gd_mult2_r32.cpp : complete enumeration of the type configurations (with multiplicities) of reduced
// G_D-equivariant matrix factorisations of the Dwork sextic of rank 32 that contain a row type of multiplicity 2.
// (Wave 3d, Task 1(b).)  Column-side multiplicity-2 types are covered by transposition (the dual configuration).
//
// STRUCTURE (Theorem 1 of REPORT_W3B at r = 32, n_0 = 2; proof in REPORT_W3D.md, Section 2).  Let R_0 be a row
// type of multiplicity 2 and K its power column types with multiplicities m_K.  Restricting to k[x_u] the
// factorisation becomes a graded factorisation of x_u^6, a sum of rank-one pieces (x^e, x^(6-e)) with e in [1,5]
// after a graded base change, which gives a bijection between the row generators and the column generators of
// every u-class with position differences in [1,5].  Hence every copy of R_0 has a u-column generator for each
// symbol u, so sum_K m_K >= 12; every column generator of type K needs, for each symbol v != sym(K), a v-row
// generator of type K + f e_v (a "server" of the slot (K, v)), distinct generators for distinct column
// generators; a row type serves at most two slot types and exactly two iff it is the 2-cycle partner
// P(K, K') = K + (6 - d(K')) e_sym(K') (slot lemma).  Counting: 5 sum_K m_K <= 2 (32 - 2) = 60, so
// sum_K m_K = 12 (exactly two column generators per symbol: one type of multiplicity 2 (case A) or two types
// of multiplicity 1 with different degrees (case B)), every one of the 30 other row generators is a partner,
// and for each pair of symbols {u, v} the partner multiplicities mu_ij of P(K_u^i, K_v^j) have the margins
// m(K_u^i), m(K_v^j): case A/A: one partner type of multiplicity 2; A/B: two types of multiplicity 1; B/B: a
// matching, two choices.  The partners' other four symbols are served by 20 NEW column generators (a partner's
// w-column, w outside its pair, is never a root column: type mismatch), each with exactly one partner row per
// symbol (120 = 20 x 6 incidences, tight), and a new column generator of type K'' serving the incidence (P, w)
// has type K'' = P - e e_w with e in [1,5].
// The search: root data (15 descriptors per symbol, sorted under S_6: 38760 representatives), all B/B
// matchings, then an exact-cover DFS: the first open incidence (P, w) is served by a new column generator of
// one of the five types P - e e_w, whose other five incidences are chosen among the open incidences (P', w')
// with P' - K'' = e' e_{w'}; every complete assignment is a rank-32 generator-level configuration and is
// printed as a type multiset.  Duplicates (different matchings, same multiset) are removed by the Python driver
// (canonical forms).  Fault options for the verifier: --fault=1 uses the wrong partner formula K + (5 - d') e_v
// instead of K + (6 - d') e_v (the partner asymmetry check is skipped), --fault=2 forbids new column types of
// degree 3 (candidates P - e e_w with e != 3 only).  --dump=k prints the root data and partner types of root
// datum k (matching bits 0) for the Python cross-check, without searching.
//
// Build: g++ -O2 -std=c++20 -pthread src/gd_mult2_r32.cpp -o bin/gd_mult2_r32
// Usage: gd_mult2_r32 THREADS [--fault=k] [--seed-lo=a --seed-hi=b] [--maxnodes=N] [--only-all-A=1]

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

static const int NV = 6;

struct Ty {
    int b;
    uint64_t rho;
    bool operator==(const Ty& o) const { return b == o.b && rho == o.rho; }
    uint64_t key() const { return ((uint64_t)(uint32_t)(b + 1000000) << 40) | rho; }
};
static const uint64_t ONES = 0x0101010101ULL;
static const uint64_t SIXES = 0x0606060606ULL;
static uint64_t PAT[6][NV];
static inline uint64_t red6(uint64_t s) {
    uint64_t m = (s + 0x7A7A7A7A7AULL) & 0x8080808080ULL;
    return s - (m >> 7) * 6;
}
static inline int digit(uint64_t rho, int u) { return (int)((rho >> (8 * (5 - u))) & 0xFF); }
static inline Ty addE(Ty t, int u, int d) {
    t.b += d;
    int dm = d % 6;
    if (dm < 0) dm += 6;
    if (dm == 0) return t;
    if (u >= 1) {
        int sh = 8 * (5 - u);
        int x = digit(t.rho, u) + dm;
        if (x >= 6) x -= 6;
        t.rho = (t.rho & ~(0xFFULL << sh)) | ((uint64_t)x << sh);
    } else {
        t.rho = red6(t.rho + SIXES - (uint64_t)dm * ONES);
    }
    return t;
}
static inline int symRK(const Ty& R, const Ty& K) {
    int e = R.b - K.b;
    if (e < 1 || e > 5) return -1;
    uint64_t s = red6(R.rho + SIXES - K.rho);
    for (int u = 0; u < NV; ++u)
        if (s == PAT[e][u]) return u;
    return -1;
}
static void initPat() {
    for (int e = 1; e <= 5; ++e) {
        PAT[e][0] = (uint64_t)(6 - e) * ONES;
        for (int u = 1; u < NV; ++u) PAT[e][u] = (uint64_t)e << (8 * (5 - u));
    }
}
static std::string tyStr(const Ty& t) {
    std::ostringstream o;
    o << t.b << " 0";
    for (int u = 1; u < NV; ++u) o << ' ' << digit(t.rho, u);
    return o.str();
}

// descriptors: 0..4 = case A degree d = i + 1 (multiplicity 2); 5..14 = case B (d, d') with d < d'
struct Desc { int n; int d[2]; int m[2]; };
static std::vector<Desc> DESCS;
static void initDescs() {
    for (int d = 1; d <= 5; ++d) DESCS.push_back({1, {d, 0}, {2, 0}});
    for (int d = 1; d <= 5; ++d)
        for (int d2 = d + 1; d2 <= 5; ++d2) DESCS.push_back({2, {d, d2}, {1, 1}});
}

struct Partner { Ty t; int mult; int u, v; };

struct Search {
    int fault = 0;
    uint64_t maxnodes = 0;
    // root data
    Ty R0;
    std::vector<Ty> rootCols;          // with repetition = multiplicity
    std::vector<Partner> partners;
    std::unordered_map<uint64_t, int> pidx;
    int r[64][NV];                      // open incidences per partner type and symbol
    std::vector<Ty> newCols;
    uint64_t nodes = 0;
    bool hitLimit = false;
    std::vector<std::string> found;

    bool freeSym(int p, int w) const { return w != partners[p].u && w != partners[p].v; }

    void record() {
        // rows: R0 x2 + partners with multiplicities; cols: root columns + new columns (repetition = multiplicity)
        std::vector<std::pair<uint64_t, std::string>> rs, cs;
        rs.push_back({R0.key(), "R 2 " + tyStr(R0)});
        for (const Partner& P : partners) rs.push_back({P.t.key(), "R " + std::to_string(P.mult) + " " + tyStr(P.t)});
        std::vector<Ty> cols = rootCols;
        cols.insert(cols.end(), newCols.begin(), newCols.end());
        std::sort(cols.begin(), cols.end(), [](const Ty& a, const Ty& b) { return a.key() < b.key(); });
        for (size_t i = 0; i < cols.size();) {
            size_t j = i;
            while (j < cols.size() && cols[j] == cols[i]) ++j;
            cs.push_back({cols[i].key(), "C " + std::to_string(j - i) + " " + tyStr(cols[i])});
            i = j;
        }
        std::sort(rs.begin(), rs.end());
        std::ostringstream o;
        o << "CFG";
        for (auto& x : rs) o << ' ' << x.second;
        for (auto& x : cs) o << ' ' << x.second;
        found.push_back(o.str());
    }

    // options for symbol w2 of a new column K2: open incidences (p, w2) with partners[p] - K2 = e e_w2
    int options(const Ty& K2, int w2, int* outP) const {
        int n = 0;
        for (int e = 1; e <= 5; ++e) {
            Ty P = addE(K2, w2, e);
            auto it = pidx.find(P.key());
            if (it == pidx.end()) continue;
            int p = it->second;
            if (!freeSym(p, w2) || r[p][w2] <= 0) continue;
            outP[n++] = p;
        }
        return n;
    }

    // choose servers for the symbols of K2 other than w0 (symbols in increasing order, skipping w0)
    void chooseSymbols(const Ty& K2, int w0, int w2) {
        if (hitLimit) return;
        while (w2 < NV && w2 == w0) ++w2;
        if (w2 >= NV) {
            newCols.push_back(K2);
            solve();
            newCols.pop_back();
            return;
        }
        int opts[5];
        int n = options(K2, w2, opts);
        for (int k = 0; k < n; ++k) {
            --r[opts[k]][w2];
            chooseSymbols(K2, w0, w2 + 1);
            ++r[opts[k]][w2];
        }
    }

    void solve() {
        if (hitLimit) return;
        ++nodes;
        if (maxnodes && nodes > maxnodes) { hitLimit = true; return; }
        int p0 = -1, w0 = -1;
        for (int p = 0; p < (int)partners.size() && p0 < 0; ++p)
            for (int w = 0; w < NV; ++w)
                if (r[p][w] > 0) { p0 = p; w0 = w; break; }
        if (p0 < 0) {
            if ((int)newCols.size() == 20) record();
            return;
        }
        if ((int)newCols.size() >= 20) return;
        // quick feasibility: every symbol of every partner with open incidences must keep an option later; here
        // we only check the chosen incidence's column candidates
        const Ty P0 = partners[p0].t;
        for (int e = 1; e <= 5; ++e) {
            if (fault == 2 && e == 3) continue;
            Ty K2 = addE(P0, w0, -e);
            // all six symbols must have an option (the symbol w0 is served by (p0, w0) itself)
            bool ok = true;
            int tmp[5];
            for (int w = 0; w < NV && ok; ++w) {
                if (w == w0) continue;
                if (options(K2, w, tmp) == 0) ok = false;
            }
            if (!ok) continue;
            --r[p0][w0];
            chooseSymbols(K2, w0, 0);
            ++r[p0][w0];
        }
    }

    // seed: descriptor per symbol and matching bits for the B/B pairs; returns false if the seed is dead
    bool setup(const int desc[NV], unsigned mbits) {
        rootCols.clear();
        partners.clear();
        pidx.clear();
        newCols.clear();
        nodes = 0;
        hitLimit = false;
        R0.b = 0;
        R0.rho = 0;
        Ty K[NV][2];
        int deg[NV][2], mult[NV][2], cnt[NV];
        for (int u = 0; u < NV; ++u) {
            const Desc& D = DESCS[desc[u]];
            cnt[u] = D.n;
            for (int i = 0; i < D.n; ++i) {
                deg[u][i] = D.d[i];
                mult[u][i] = D.m[i];
                K[u][i] = addE(R0, u, -D.d[i]);
                for (int c = 0; c < D.m[i]; ++c) rootCols.push_back(K[u][i]);
            }
        }
        int bpair = 0;
        bool collision = false;
        for (int u = 0; u < NV; ++u)
            for (int v = u + 1; v < NV; ++v) {
                auto addP = [&](int i, int j, int m) {
                    Partner P;
                    P.t = addE(K[u][i], v, fault == 1 ? 5 - deg[v][j] : 6 - deg[v][j]);
                    Ty chk = addE(K[v][j], u, 6 - deg[u][i]);
                    if (fault != 1 && !(chk == P.t)) { std::fprintf(stderr, "FATAL partner asymmetry\n"); std::exit(3); }
                    P.mult = m; P.u = u; P.v = v;
                    if (pidx.count(P.t.key())) {
                        if (fault == 1) { collision = true; return; }      // planted fault: the wrong formula can collide
                        std::fprintf(stderr, "FATAL partner type collision\n"); std::exit(3);
                    }
                    pidx[P.t.key()] = (int)partners.size();
                    partners.push_back(P);
                };
                if (cnt[u] == 1 && cnt[v] == 1) addP(0, 0, 2);
                else if (cnt[u] == 1) { addP(0, 0, 1); addP(0, 1, 1); }
                else if (cnt[v] == 1) { addP(0, 0, 1); addP(1, 0, 1); }
                else {
                    int m = (mbits >> bpair) & 1;
                    ++bpair;
                    addP(0, m, 1);
                    addP(1, 1 - m, 1);
                }
            }
        if (collision) return false;
        if (partners.size() > 60) { std::fprintf(stderr, "FATAL too many partner types\n"); std::exit(3); }
        int tot = 0;
        for (int p = 0; p < (int)partners.size(); ++p)
            for (int w = 0; w < NV; ++w) {
                r[p][w] = freeSym(p, w) ? partners[p].mult : 0;
                tot += r[p][w];
            }
        if (tot != 120) { std::fprintf(stderr, "FATAL incidence count %d\n", tot); std::exit(3); }
        // viability pre-check: every incidence (P, w) has a candidate column type with an option for every symbol
        int tmp[5];
        for (int p = 0; p < (int)partners.size(); ++p)
            for (int w = 0; w < NV; ++w) {
                if (r[p][w] <= 0) continue;
                bool any = false;
                for (int e = 1; e <= 5 && !any; ++e) {
                    if (fault == 2 && e == 3) continue;
                    Ty K2 = addE(partners[p].t, w, -e);
                    bool ok = true;
                    for (int w2 = 0; w2 < NV && ok; ++w2)
                        if (options(K2, w2, tmp) == 0) ok = false;
                    if (ok) any = true;
                }
                if (!any) return false;
            }
        return true;
    }
};

static std::string argOpt(int argc, char** argv, const std::string& name, const std::string& def) {
    std::string pre = "--" + name + "=";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a.rfind(pre, 0) == 0) return a.substr(pre.size());
    }
    return def;
}

int main(int argc, char** argv) {
    initPat();
    initDescs();
    if (argc < 2) {
        std::fprintf(stderr, "usage: gd_mult2_r32 THREADS [--fault=k] [--seed-lo=a --seed-hi=b] [--maxnodes=N] [--only-all-A=1]\n");
        return 2;
    }
    int threads = std::atoi(argv[1]);
    int fault = std::atoi(argOpt(argc, argv, "fault", "0").c_str());
    uint64_t maxnodes = std::strtoull(argOpt(argc, argv, "maxnodes", "0").c_str(), nullptr, 10);
    int onlyA = std::atoi(argOpt(argc, argv, "only-all-A", "0").c_str());
    // root data: sorted 6-tuples of descriptor indices (combinations with replacement of 15 descriptors)
    std::vector<std::array<int, NV>> roots;
    {
        std::array<int, NV> d;
        for (int i = 0; i < NV; ++i) d[i] = 0;
        while (true) {
            bool ok = true;
            if (onlyA) for (int i = 0; i < NV; ++i) if (d[i] >= 5) ok = false;
            if (ok) roots.push_back(d);
            int i = NV - 1;
            while (i >= 0 && d[i] == (int)DESCS.size() - 1) --i;
            if (i < 0) break;
            int x = d[i] + 1;
            for (int k = i; k < NV; ++k) d[k] = x;
        }
    }
    int dump = std::atoi(argOpt(argc, argv, "dump", "-1").c_str());
    if (dump >= 0 && dump < (int)roots.size()) {
        Search S;
        int desc[NV];
        for (int u = 0; u < NV; ++u) desc[u] = roots[dump][u];
        std::printf("ROOT");
        for (int u = 0; u < NV; ++u) {
            const Desc& D = DESCS[desc[u]];
            std::printf(" | sym %d", u);
            for (int i = 0; i < D.n; ++i) std::printf(" (%d x%d)", D.d[i], D.m[i]);
        }
        std::printf("\n");
        bool viable = S.setup(desc, 0);
        for (const Partner& P : S.partners) std::printf("PARTNER %d %d mult %d type %s\n", P.u, P.v, P.mult, tyStr(P.t).c_str());
        for (const Ty& K : S.rootCols) std::printf("ROOTCOL %s\n", tyStr(K).c_str());
        std::printf("VIABLE %d\n", viable ? 1 : 0);
        return 0;
    }
    size_t lo = std::strtoull(argOpt(argc, argv, "seed-lo", "0").c_str(), nullptr, 10);
    size_t hi = std::strtoull(argOpt(argc, argv, "seed-hi", std::to_string(roots.size())).c_str(), nullptr, 10);
    hi = std::min(hi, roots.size());
    std::atomic<size_t> next{lo};
    std::mutex mu;
    std::set<std::string> allFound;
    uint64_t totSeeds = 0, totMatch = 0, totViable = 0, totNodes = 0, totLimit = 0, totFoundRaw = 0;
    auto t0 = std::chrono::steady_clock::now();
    auto worker = [&]() {
        Search S;
        S.fault = fault;
        S.maxnodes = maxnodes;
        uint64_t seeds = 0, matchings = 0, viable = 0, nodesL = 0, limit = 0, foundRaw = 0;
        std::vector<std::string> loc;
        while (true) {
            size_t k = next.fetch_add(1);
            if (k >= hi) break;
            const auto& d = roots[k];
            int desc[NV];
            int nb = 0;
            for (int u = 0; u < NV; ++u) { desc[u] = d[u]; if (DESCS[d[u]].n == 2) ++nb; }
            int nbb = nb * (nb - 1) / 2;
            ++seeds;
            for (unsigned mbits = 0; mbits < (1u << nbb); ++mbits) {
                ++matchings;
                if (!S.setup(desc, mbits)) continue;
                ++viable;
                S.found.clear();
                S.solve();
                nodesL += S.nodes;
                if (S.hitLimit) ++limit;
                foundRaw += S.found.size();
                for (auto& s : S.found) loc.push_back(s);
                if (loc.size() > 256) {
                    std::lock_guard<std::mutex> g(mu);
                    for (auto& s : loc) allFound.insert(s);
                    loc.clear();
                }
            }
        }
        std::lock_guard<std::mutex> g(mu);
        for (auto& s : loc) allFound.insert(s);
        totSeeds += seeds; totMatch += matchings; totViable += viable; totNodes += nodesL; totLimit += limit; totFoundRaw += foundRaw;
    };
    std::vector<std::thread> pool;
    for (int t = 0; t < std::max(1, threads); ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();
    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    for (auto& s : allFound) std::printf("%s\n", s.c_str());
    std::printf("SUMMARY fault=%d only_all_A=%d roots=%zu seed_lo=%zu seed_hi=%zu root_data=%llu seeds_with_matchings=%llu viable=%llu nodes=%llu limit_hits=%llu found_raw=%llu unique_raw=%zu threads=%d wall_s=%.2f\n",
                fault, onlyA, roots.size(), lo, hi, (unsigned long long)totSeeds, (unsigned long long)totMatch, (unsigned long long)totViable,
                (unsigned long long)totNodes, (unsigned long long)totLimit, (unsigned long long)totFoundRaw, allFound.size(), threads, wall);
    return 0;
}
