// gd_enum_lv.cpp : GENERATED from src/gd_enum_w3e.cpp by tools/gd_make_enum_lv.py (Wave 3f).  Additions, all off
// by default (with the defaults the search is node for node the search of src/gd_enum_w3e.cpp):
//
// LEVEL RULE [13] (--levels=1 / LEVELS 1).  For two symbols z != w put lev(T) = rho_w(T) - rho_z(T) in Z/6.  A
// power cell of a symbol outside {z, w} keeps lev, a cell of symbol z or w changes it by a nonzero amount.  Hence
// (Theorem 18 of Wave 3f) in every complete repeat-free configuration the generators of one level form a complete
// repeat-free configuration in the other NS - 2 symbols (NS - 1 symbols if z is not an active symbol), the level
// ranks r_lam add up to the rank r, and 2 r_lam <= r.  The rank of a nonempty configuration in k symbols lies in
// the set T_k: T_1 = {1, 2, ..}, T_2 = {2, 3, ..}, T_3 = {4, 6, 7, ..}, T_4 = {8, 12, 14, 15 (only if --t415=1),
// 16, ..}; the gaps 5 in T_3 and 9, 10, 11, 13 in T_4 follow from Theorem 18 itself, and rank 15 in four symbols
// is excluded by the complete four-symbol enumeration of Wave 3f when --t415=0 is given.  A partial state with
// m_lam = max(#rows, #columns) of level lam extends to a configuration of rank <= RMAX only if there are parts
// p_lam in T_k (p_lam = 0 allowed for the empty levels), p_lam >= m_lam, with sum p_lam <= RMAX and
// 2 max p_lam <= sum p_lam.  The rule tests this for every pair {z, w} with w active and prunes otherwise.
//
// LEVEL LOCK (LOCK z w l in state mode and in seed files).  No generator of level l for the pair (z, w) may be
// added.  This is a valid restriction exactly when the seed is known to be a whole level of the configurations
// one is looking for (for instance a connected four-symbol configuration of rank < 16 in the symbols other than
// z, w: a level of rank < 16 is connected, because every four-symbol configuration has rank >= 8).
//
// MODE lvseeds:  gd_enum_lv lvseeds FILE THREADS [--ss=] [--branch=] [--levels=] [--t415=] [--maxnodes=] [--nsym=]
// FILE holds blocks   SEED id RMAX r [LOCK z w l] / R b r0..r5 / C b r0..r5 / F b r0..r5 / END ; every block
// is completed by the full-rules search, output  SEEDRESULT id=.. rmax=.. nodes=.. found=.. capped=.. valid=..
// followed by one line  SEEDCFG id CFG ...  per completion.
//
// ORIGINAL HEADER:
// gd_enum_w3e.cpp : GENERATED from src/gd_enum_ss.cpp by scratch/gd_make_enum_w3e.py (Wave 3e).  Additions: --nsym=n
// (configurations in the first n symbols, BASE = 1 + n (n - 1) / 2 instead of 16) and --maxnodes=N (node cap per case;
// capped searches are reported as capped and are not complete).  With the defaults the search is node for node the
// search of src/gd_enum_ss.cpp.  ORIGINAL HEADER:
// gd_enum_ss.cpp : complete enumeration of repeat-free, multiplicity-free type configurations of reduced
// G_D-equivariant matrix factorisations of the Dwork sextic, rank <= RMAX, WITH the single-sharer
// monomial-cancellation rule (Wave 3d, Task 1(a)).  Derived from src/gd_enum_rf.cpp of Wave 3c (sha256
// eb498ced9f54a19cd119034d1d96131d869d35ccab5f58d44ac2c3c6481adac1); with --ss=0 the search is node for node the
// Wave 3c second organisation (the same counts must come out), with --ss=1 (default) rules [8], [9] below are added.
//
// SINGLE-SHARER RULE (proof).  Let rows R_0, R_1 share exactly one column K, with R_0 - K = d e_u and
// R_1 - K = f e_v (u != v).  Write d_v for the degree of the v-column of R_0 and f_u for the degree of the u-column
// of R_1, s = d_v + f, t = f_u + d.  (s = 6 or t = 6 would make R_1 the 2-cycle partner of R_0, which shares two
// columns; so s, t are in {2..5, 7..10} once those two columns are known.)  The power coefficients are nonzero
// (the diagonal x_v^6 equation of a repeat-free row has exactly one term), so the entry (A B)_{R_0 R_1} contains
// the monomial x_u^d x_v^(6 - f) through K with a nonzero coefficient, and it must be cancelled through another
// column K'' whose cell (R_0, K'') has an A-monomial x_u^a x_v^b and whose cell (R_1, K'') has a B-monomial
// x_u^(d - a) x_v^(6 - f - b): K'' = R_0 - a e_u - b e_v with 0 <= a <= d, 0 <= b <= 6 - f, and (a, b) is not a
// corner of that rectangle ((0,0): A of degree 0; (d, 6-f): B of degree 0; (d, 0): K itself; (0, 6-f): the
// v-column of R_0 of degree 6 - f, which is absent since f != 6 - d_v).  The boundary candidates that can be
// present are the v-column of R_0 (a = 0, b = d_v, needs d_v <= 5 - f, i.e. s <= 5) and the u-column of R_1
// (b = 6 - f, a = d + f_u - 6 >= 1, i.e. t >= 7); the other boundary points are power columns of R_0 or R_1 of a
// degree they do not have (repeat-free).  The entry (A B)_{R_1 R_0} gives the mirror statement with the roles of
// (u, d, R_0) and (v, f, R_1) exchanged, i.e. with s and t exchanged.  Hence: if s >= 7 and t <= 5 the
// configuration contains an INTERIOR column R_0 - a e_u - b e_v, 1 <= a <= d - 1, 1 <= b <= 5 - f; if s <= 5 and
// t >= 7 it contains R_1 - a e_v - b e_u, 1 <= a <= f - 1, 1 <= b <= 5 - d; an empty candidate set is a
// contradiction.  Jacobian components (degree 1 or 5 cells) do not interfere: their extra monomial P_w involves all
// six variables.  Columns sharing exactly one row: the transposed statement, via (B A)_{K_1 K_2}: with
// R - K_1 = d e_u, R - K_2 = f e_v, e_v the A-degree of the v-row of K_1, e_u the A-degree of the u-row of K_2,
// sigma = e_v + f, tau = e_u + d: if sigma <= 5 and tau >= 7 the configuration contains a row K_2 + a e_u + b e_v,
// 1 <= a <= 5 - d, 1 <= b <= f - 1; if sigma >= 7 and tau <= 5 it contains K_1 + a e_v + b e_u, 1 <= a <= 5 - f,
// 1 <= b <= d - 1.  (This is the row rule applied to the dual configuration, degrees d -> 6 - d.)
// In the search an unsatisfied demand is a deficit-like object: its feasible candidates (exactness, coverage,
// not forbidden) are branched on like the candidates of a missing symbol (any completion contains one of them),
// a demand without feasible candidate prunes (rule 8 for rows, 9 for columns), and pairwise type-disjoint open
// demands give a lower bound on the number of new columns/rows in the counting rule (rule 10).
// Extra planted faults: --fault=6 swaps the two interior rectangles (wrong rule, visible on mixed pairs);
// --fault=7 demands the interior rectangle of the first case for EVERY definite single-sharer pair (too strict,
// visible on configurations with single-sharers whose s and t lie on the same side of 6).
//
// ORIGINAL HEADER OF gd_enum_rf.cpp FOLLOWS.
//
// TYPES.  Gamma = Z^6 / L_0, L_0 = { l : sum l = 0, all l_a congruent mod 6 }.  An element is stored as
// (b, rho) with b = degree and rho = character in (Z/6)^6 / <(1,...,1)>, normalised by rho_0 = 0.  The five
// digits rho_1..rho_5 are packed one per byte (rho_1 most significant), so that the 64 bit key
// ((b + OFFSET) << 40) | rho sorts exactly like the Python tuple (b, (0, rho_1, ..., rho_5)) of lib/gdtypes.py.
// A POWER CELL of symbol u and degree e in [1,5] between a row R and a column K means R - K = e e_u in Gamma.
//
// CONFIGURATIONS.  By the slot-count theorem (W3B) every rank <= 31 is multiplicity-free, and by the repeat
// lemma of Wave 3c (gd_no_repeat_r21_lemma.py) every rank <= 21 is repeat-free.  So a type configuration of
// rank r <= 21 is a pair (Rows, Cols) of r-subsets of Gamma such that every row has exactly one power column
// for each of the six symbols and every column has exactly one power row for each symbol.  Consequences used
// as pruning rules (each one is a NECESSARY condition for a partial state to extend to such a configuration of
// rank <= RMAX; proofs are given next to the code):
//   [E]  exactness: no row sees a symbol twice, no column sees a symbol twice (definition of repeat-free);
//   [S]  size: #rows <= RMAX, #cols <= RMAX;
//   [C]  coverage: a type with m missing symbols needs m further types of the other side (two symbols of one
//        type are never served by the same partner type, because a pair (row, column) is one cell);
//   [B]  budget: for a row R write s_2, s_1, s_0 for the number of other rows sharing 2, 1, 0 power columns
//        with R.  Every slot (K, v) (K a power column of R, v not the symbol of R at K) is served exactly
//        once, a row serves at most two slots of R and exactly two iff it is the 2-cycle partner (slot lemma),
//        hence 2 s_2 + s_1 = 30 and r = 1 + s_2 + s_1 + s_0 = 16 + D + s_0 with D = 15 - s_2 the number of
//        ABSENT partners.  Dually for columns.
//
// TWO SEARCH ORGANISATIONS (they must return the same configurations; the driver compares them):
//   mode "seeds", rules "w3b":  a faithful C++ mirror of the Wave 3b row-first enumeration
//        (gd_enum_rowfirst.py + RFEnumerator of gd_enum_repeatfree.py): root row R_0 = 0 with sorted degree
//        vector d, columns K_u = R_0 - d_u e_u, set M of absent partners (|M| <= RMAX - 16), for every absent
//        pair the two single-sharers K_u + f e_v (f != 6 - d_v) and K_v + f' e_u (f' != 6 - d_u); every seed is
//        completed by the first-deficit DFS with exactly the Wave 3b rules.  Seed and node counts are
//        reproducible against the Wave 3b receipts (50610 / 50696 at RMAX 17, 5695410 / 5697173 at RMAX 18).
//   mode "msets", rules "full": the root row, its columns and the PRESENT partners are placed, the partner
//        types of the pairs in M are forbidden, and the single-sharers are left open.  The DFS uses [E], [S],
//        [C], the budget rule [B] for every row and every column (with the definitely-absent partner count
//        D_known and, for complete types, the stranger count), a look-ahead on forced strangers, and branches
//        on the deficit with the fewest feasible candidates.
// Extra modes for validation: "seedlist" (explicit W3B seeds, per-seed node counts for the Python reference),
// "state" (explicit partial states: evaluation of all derived quantities, and completion runs for the Koszul
// positive control and the planted faults), "symtest" (Gamma arithmetic against lib/gdtypes.py).
// --orbits=1 (seeds and msets): for every degree vector d only one representative M of each orbit of
//   Stab(d) < S_6 on the sets of absent pairs is processed (M numerically minimal among its images).  A
//   permutation sigma with d_sigma(u) = d_u acts on Gamma by permuting coordinates, fixes R_0, maps K_u to
//   K_sigma(u), partners to partners and single-sharers to single-sharers, hence maps the completions of
//   the seeds of (d, M) bijectively to the completions of the seeds of (d, sigma M): nothing is lost up to
//   the S_6 symmetry that the canonical form removes anyway.  The weighted totals wcases / wseeds (orbit
//   sizes) must reproduce the unreduced totals (checked by the driver).
// --fault=k plants a deliberately WRONG rule (negative controls of the verifier):
//   1: budget RMAX-17 instead of RMAX-16;  2: coverage filter too strict by one;
//   3: present partners counted as absent (full rules);  4: strangers counted for incomplete types (full rules);
//   5: a single-sharer counted as a definitely absent partner twice (full rules, visible only in EVAL).
//
// Build: g++ -O2 -std=c++20 -pthread src/gd_enum_ss.cpp -o bin/gd_enum_ss

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <mutex>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static const int NV = 6;
static const int MAXN = 64;
static int NS = 6;                 // number of active symbols (--nsym)
static int BASE = 16;              // 1 + NS (NS - 1) / 2: minimal rank of a repeat-free configuration
static int NPAIRS = 15;            // NS (NS - 1) / 2
static uint64_t MAXNODES = 0;      // node cap per case (0: none)
static std::atomic<uint64_t> CAPPED_CASES{0};

struct Ty {
    int b;
    uint64_t rho;
    bool operator==(const Ty& o) const { return b == o.b && rho == o.rho; }
    uint64_t key() const { return ((uint64_t)(uint32_t)(b + 1000000) << 40) | rho; }
};

static const uint64_t ONES = 0x0101010101ULL;
static const uint64_t SIXES = 0x0606060606ULL;
static uint64_t PAT[6][NV];   // PAT[e][u] = packed character of e * e_u

static inline uint64_t red6(uint64_t s) {                 // every byte in [0, 11] -> byte mod 6
    uint64_t m = (s + 0x7A7A7A7A7AULL) & 0x8080808080ULL;  // byte >= 6  <=>  byte + 122 >= 128
    return s - (m >> 7) * 6;
}
static inline int digit(uint64_t rho, int u) { return (int)((rho >> (8 * (5 - u))) & 0xFF); }

// ---- Wave 3f: levels ------------------------------------------------------------------------------------------
static int LEVELS = 0;             // 1: level rule [13] on
static int T4_15 = 1;              // 1: rank 15 is allowed as the rank of a four-symbol level (conservative default)
static int LVFAULT = 0;            // planted faults of the level rule (negative controls): 1: four-symbol levels of
                                   // rank 8 declared impossible; 2: strict doubling bound 2 r_lam < r
static inline int levelOf(const Ty& t, int z, int w) {
    int x = digit(t.rho, w) - digit(t.rho, z);
    return x < 0 ? x + 6 : x;
}
// smallest element of T_k that is >= m (m >= 1); k = number of symbols of the level configurations
static inline int minPart(int k, int m) {
    if (k <= 1) return m;
    if (k == 2) return m < 2 ? 2 : m;
    if (k == 3) return m <= 4 ? 4 : (m <= 6 ? 6 : m);
    if (k == 4) {
        if (m <= 8) return LVFAULT == 1 ? 12 : 8;
        if (m <= 12) return 12;
        if (m <= 14) return 14;
        if (m == 15) return T4_15 ? 15 : 16;
        return m;
    }
    // k >= 5: T_5 inside {16, 24, 28, 30, 31, 32, ..}
    if (m <= 16) return 16;
    if (m <= 24) return 24;
    if (m <= 28) return 28;
    if (m <= 30) return 30;
    return m;
}
static inline bool isPart(int k, int p) { return p >= 1 && minPart(k, p) == p; }
// exists parts p_i >= a_i (i < q, the nonempty levels), p_i in T_k, and further parts in T_k for at most 6 - q
// empty levels, with total <= RMAX and 2 * max <= total ?
static bool levelFeasibleRec(int k, int RMAX, const int* a, int q, int i, int nfree, int sum, int mx) {
    if (sum > RMAX) return false;
    if (i == q) {
        if (LVFAULT == 2 ? 2 * mx < sum : 2 * mx <= sum) return true;
        if (nfree == 0) return false;
        // add one more level with a part p in T_k (ascending; larger parts only help the doubling bound up to mx)
        for (int p = minPart(k, 1); sum + p <= RMAX; ++p) {
            if (!isPart(k, p)) continue;
            if (levelFeasibleRec(k, RMAX, a, q, i, nfree - 1, sum + p, p > mx ? p : mx)) return true;
        }
        return false;
    }
    for (int p = a[i]; sum + p <= RMAX && 2 * p <= RMAX; ++p) {
        if (!isPart(k, p)) continue;
        if (levelFeasibleRec(k, RMAX, a, q, i + 1, nfree, sum + p, p > mx ? p : mx)) return true;
    }
    return false;
}
static bool levelFeasible(int k, int RMAX, int* a, int q) {
    // a[0..q) = minimal admissible parts of the nonempty levels; memoised on the sorted tuple
    std::sort(a, a + q);
    uint64_t key = (uint64_t)k | ((uint64_t)RMAX << 4) | ((uint64_t)T4_15 << 12) | ((uint64_t)LVFAULT << 13);
    for (int i = 0; i < q; ++i) key = key * 131 + (uint64_t)a[i] + 1;
    key = key * 131 + (uint64_t)q;
    static thread_local std::vector<std::pair<uint64_t, bool>> cache;
    for (const auto& pr : cache)
        if (pr.first == key) return pr.second;
    bool ok = levelFeasibleRec(k, RMAX, a, q, 0, 6 - q, 0, 0);
    if (cache.size() < 4096) cache.push_back({key, ok});
    return ok;
}
static inline Ty addE(Ty t, int u, int d) {               // t + d e_u in Gamma (d any integer)
    t.b += d;
    int dm = d % 6;
    if (dm < 0) dm += 6;
    if (dm == 0) return t;
    if (u >= 1) {
        int sh = 8 * (5 - u);
        int x = digit(t.rho, u) + dm;
        if (x >= 6) x -= 6;
        t.rho = (t.rho & ~(0xFFULL << sh)) | ((uint64_t)x << sh);
    } else {                                              // +d at coordinate 0 == -d at all others (mod <1>)
        t.rho = red6(t.rho + SIXES - (uint64_t)dm * ONES);
    }
    return t;
}
static inline int symRK(const Ty& R, const Ty& K) {       // symbol of the power cell (R, K), or -1
    int e = R.b - K.b;
    if (e < 1 || e > 5) return -1;
    uint64_t s = red6(R.rho + SIXES - K.rho);
    for (int u = 0; u < NS; ++u)
        if (s == PAT[e][u]) return u;
    return -1;
}
static void initPat() {
    for (int e = 1; e <= 5; ++e) {
        PAT[e][0] = (uint64_t)(6 - e) * ONES;
        for (int u = 1; u < NV; ++u) PAT[e][u] = (uint64_t)e << (8 * (5 - u));
    }
}
static Ty makeTy(int b, const int r[NV]) {
    Ty t;
    t.b = b;
    t.rho = 0;
    for (int u = 1; u < NV; ++u) {
        int x = ((r[u] - r[0]) % 6 + 6) % 6;
        t.rho |= (uint64_t)x << (8 * (5 - u));
    }
    return t;
}
static std::string tyStr(const Ty& t) {
    std::ostringstream o;
    o << t.b << " 0";
    for (int u = 1; u < NV; ++u) o << ' ' << digit(t.rho, u);
    return o.str();
}
[[noreturn]] static void fatal(const std::string& msg) {
    std::fprintf(stderr, "FATAL: %s\n", msg.c_str());
    std::fflush(stderr);
    std::exit(3);
}

enum Rules { W3B = 0, FULL = 1 };

struct Engine {
    int RMAX = 16;
    int fault = 0;
    int ss = 1;                              // single-sharer rule on/off
    int branch = 0;                          // 0: fewest candidates (Wave 3c), 1: first deficit, 2: most candidates
    int S = 0, T = 0;
    Ty rows[MAXN], cols[MAXN];
    int8_t rowCol[MAXN][NV], colRow[MAXN][NV];
    int8_t rowMiss[MAXN], colMiss[MAXN];
    uint64_t rowMask[MAXN], colMask[MAXN];   // bitmask of linked columns / rows
    uint64_t nodes = 0;
    bool capped = false;                     // the node cap was hit (search incomplete)
    uint64_t branchDem = 0;                  // nodes branched on a demand
    std::vector<Ty> forbiddenRows;           // types that may never become rows (absent partners of the root)
    std::vector<std::string> found;
    uint64_t pruneCount[16] = {0};

    void reset() {
        S = T = 0;
        nodes = 0;
        capped = false;
        forbiddenRows.clear();
    }

    // ---- Wave 3f: level lock and level rule ----
    int lockZ = -1, lockW = -1, lockL = 0;
    bool lockedLevel(const Ty& t) const { return lockZ >= 0 && levelOf(t, lockZ, lockW) == lockL; }
    // rule [13]: see the header.  Pairs {z, w}: both active (z < w), or z the first inactive symbol and w active.
    bool levelRuleOk() const {
        int zi = NS < NV ? NS : -1;
        for (int w = 0; w < NS; ++w)
            for (int z = -1; z < w; ++z) {
                int zz = z;
                if (z == -1) { if (zi < 0) continue; zz = zi; }
                int k = (z == -1) ? NS - 1 : NS - 2;
                if (k < 1) continue;
                int cr[6] = {0, 0, 0, 0, 0, 0}, cc[6] = {0, 0, 0, 0, 0, 0};
                for (int i = 0; i < S; ++i) ++cr[levelOf(rows[i], zz, w)];
                for (int j = 0; j < T; ++j) ++cc[levelOf(cols[j], zz, w)];
                int a[6], q = 0;
                for (int l = 0; l < 6; ++l) {
                    int m = cr[l] > cc[l] ? cr[l] : cc[l];
                    if (m) a[q++] = minPart(k, m);
                }
                if (!levelFeasible(k, RMAX, a, q)) return false;
            }
        return true;
    }
    bool isForbiddenRow(const Ty& t) const {
        for (const Ty& f : forbiddenRows)
            if (f == t) return true;
        return false;
    }
    int findRow(const Ty& t) const {
        for (int i = 0; i < S; ++i)
            if (rows[i] == t) return i;
        return -1;
    }
    int findCol(const Ty& t) const {
        for (int j = 0; j < T; ++j)
            if (cols[j] == t) return j;
        return -1;
    }
    // [E] adjacency of a candidate row with the current columns.  Returns the number of symbols seen, or -1
    // if the candidate would see a symbol twice or would give an existing column a second row of one symbol.
    int adjRow(const Ty& R, int8_t adj[NV]) const {
        for (int u = 0; u < NV; ++u) adj[u] = -1;
        int seen = 0;
        for (int j = 0; j < T; ++j) {
            int u = symRK(R, cols[j]);
            if (u < 0) continue;
            if (adj[u] != -1 || colRow[j][u] != -1) return -1;
            adj[u] = (int8_t)j;
            ++seen;
        }
        return seen;
    }
    int adjCol(const Ty& K, int8_t adj[NV]) const {
        for (int u = 0; u < NV; ++u) adj[u] = -1;
        int seen = 0;
        for (int i = 0; i < S; ++i) {
            int u = symRK(rows[i], K);
            if (u < 0) continue;
            if (adj[u] != -1 || rowCol[i][u] != -1) return -1;
            adj[u] = (int8_t)i;
            ++seen;
        }
        return seen;
    }
    void pushRow(const Ty& R, const int8_t adj[NV]) {
        if (S >= MAXN) fatal("row capacity exceeded");
        rows[S] = R;
        rowMask[S] = 0;
        int seen = 0;
        for (int u = 0; u < NS; ++u) {
            int j = adj[u];
            rowCol[S][u] = (int8_t)j;
            if (j >= 0) {
                colRow[j][u] = (int8_t)S;
                --colMiss[j];
                colMask[j] |= 1ULL << S;
                rowMask[S] |= 1ULL << j;
                ++seen;
            }
        }
        rowMiss[S] = (int8_t)(NS - seen);
        ++S;
    }
    void popRow() {
        --S;
        for (int u = 0; u < NS; ++u) {
            int j = rowCol[S][u];
            if (j >= 0) {
                colRow[j][u] = -1;
                ++colMiss[j];
                colMask[j] &= ~(1ULL << S);
            }
        }
    }
    void pushCol(const Ty& K, const int8_t adj[NV]) {
        if (T >= MAXN) fatal("column capacity exceeded");
        cols[T] = K;
        colMask[T] = 0;
        int seen = 0;
        for (int u = 0; u < NS; ++u) {
            int i = adj[u];
            colRow[T][u] = (int8_t)i;
            if (i >= 0) {
                rowCol[i][u] = (int8_t)T;
                --rowMiss[i];
                rowMask[i] |= 1ULL << T;
                colMask[T] |= 1ULL << i;
                ++seen;
            }
        }
        colMiss[T] = (int8_t)(NS - seen);
        ++T;
    }
    void popCol() {
        --T;
        for (int u = 0; u < NS; ++u) {
            int i = colRow[T][u];
            if (i >= 0) {
                rowCol[i][u] = -1;
                ++rowMiss[i];
                rowMask[i] &= ~(1ULL << T);
            }
        }
    }
    // returns false on an exactness conflict or a duplicate type
    bool tryAddRow(const Ty& R) {
        if (findRow(R) >= 0) return false;
        int8_t adj[NV];
        if (adjRow(R, adj) < 0) return false;
        pushRow(R, adj);
        return true;
    }
    bool tryAddCol(const Ty& K) {
        if (findCol(K) >= 0) return false;
        int8_t adj[NV];
        if (adjCol(K, adj) < 0) return false;
        pushCol(K, adj);
        return true;
    }
    void record() {
        std::vector<uint64_t> rk, ck;
        std::vector<int> ri(S), ci(T);
        for (int i = 0; i < S; ++i) ri[i] = i;
        for (int j = 0; j < T; ++j) ci[j] = j;
        std::sort(ri.begin(), ri.end(), [&](int a, int c) { return rows[a].key() < rows[c].key(); });
        std::sort(ci.begin(), ci.end(), [&](int a, int c) { return cols[a].key() < cols[c].key(); });
        std::ostringstream o;
        o << "CFG " << S;
        for (int i : ri) o << " R " << tyStr(rows[i]);
        for (int j : ci) o << " C " << tyStr(cols[j]);
        found.push_back(o.str());
    }

    // ------------------------------------------------------------------------------------------------
    // Wave 3b rules (faithful mirror of RFEnumerator.dfs).  The root row is rows[0].
    // ------------------------------------------------------------------------------------------------
    void dfsW3B() {
        if (MAXNODES && nodes >= MAXNODES) { capped = true; return; }
        ++nodes;
        if (S > RMAX || T > RMAX) return;
        // pairwise shares <= 2 (automatic by the slot lemma; kept because the Wave 3b code has it)
        for (int i = 0; i < S; ++i)
            for (int k = i + 1; k < S; ++k)
                if (__builtin_popcountll(rowMask[i] & rowMask[k]) > 2) return;
        for (int i = 0; i < T; ++i)
            for (int k = i + 1; k < T; ++k)
                if (__builtin_popcountll(colMask[i] & colMask[k]) > 2) return;
        // root accounting: r >= 16 + s_1 / 2 + s_0
        int s1 = 0, s0 = 0;
        for (int i = 1; i < S; ++i) {
            int c = __builtin_popcountll(rowMask[i] & rowMask[0]);
            if (c == 1) ++s1;
            else if (c == 0) ++s0;
        }
        int bud = 2 * (RMAX - BASE - (fault == 1 ? 1 : 0));
        if (s1 > bud || 2 * s0 + s1 > bud) return;
        int needRows = 0, needCols = 0;
        for (int j = 0; j < T; ++j) needRows = std::max(needRows, (int)colMiss[j]);
        for (int i = 0; i < S; ++i) needCols = std::max(needCols, (int)rowMiss[i]);
        if (S + needRows > RMAX || T + needCols > RMAX) return;
        // first deficit: columns in sorted order, then rows in sorted order
        int bj = -1;
        for (int j = 0; j < T; ++j)
            if (colMiss[j] > 0 && (bj < 0 || cols[j].key() < cols[bj].key())) bj = j;
        if (bj >= 0) {
            int u = 0;
            while (colRow[bj][u] != -1) ++u;
            const Ty K = cols[bj];
            for (int f = 1; f <= 5; ++f) {
                Ty R = addE(K, u, f);
                if (findRow(R) >= 0) continue;
                int8_t adj[NV];
                int seen = adjRow(R, adj);
                if (seen < 0) continue;
                if (seen < NS - (RMAX - T) + (fault == 2 ? 1 : 0)) continue;   // [C]
                pushRow(R, adj);
                dfsW3B();
                popRow();
            }
            return;
        }
        int bi = -1;
        for (int i = 0; i < S; ++i)
            if (rowMiss[i] > 0 && (bi < 0 || rows[i].key() < rows[bi].key())) bi = i;
        if (bi >= 0) {
            int u = 0;
            while (rowCol[bi][u] != -1) ++u;
            const Ty R = rows[bi];
            for (int d = 1; d <= 5; ++d) {
                Ty K = addE(R, u, -d);
                if (findCol(K) >= 0) continue;
                int8_t adj[NV];
                int seen = adjCol(K, adj);
                if (seen < 0) continue;
                if (seen < NS - (RMAX - S) + (fault == 2 ? 1 : 0)) continue;   // [C]
                pushCol(K, adj);
                dfsW3B();
                popCol();
            }
            return;
        }
        if (S == T) record();
    }

    // ------------------------------------------------------------------------------------------------
    // Full rules.
    // ------------------------------------------------------------------------------------------------
    // D_known(row i): number of pairs {u, v} of known power columns K_u, K_v of row i whose 2-cycle partner
    // P = K_u + (6 - d_v) e_v = K_v + (6 - d_u) e_u is DEFINITELY absent from every completion: the v-row of
    // K_u (or the u-row of K_v) exists and is a different type (columns are repeat-free, so the v-row of K_u
    // is unique and P, if present, would be that row), or P is a forbidden type.
    int dKnownRow(int i) const {
        int cnt = 0;
        for (int u = 0; u < NS; ++u) {
            int ju = rowCol[i][u];
            if (ju < 0) continue;
            for (int v = u + 1; v < NS; ++v) {
                int jv = rowCol[i][v];
                if (jv < 0) continue;
                int dv = rows[i].b - cols[jv].b;
                Ty P = addE(cols[ju], v, 6 - dv);
                bool absent = false;
                int a = colRow[ju][v];
                if (a >= 0 && !(rows[a] == P)) absent = true;
                int c = colRow[jv][u];
                if (c >= 0 && !(rows[c] == P)) absent = true;
                if (fault == 3 && a >= 0 && rows[a] == P) absent = true;
                if (!absent && isForbiddenRow(P)) absent = true;
                if (absent) {
                    ++cnt;
                    if (fault == 5 && a >= 0 && c >= 0) ++cnt;
                }
            }
        }
        return cnt;
    }
    int dKnownCol(int j) const {
        int cnt = 0;
        for (int v = 0; v < NS; ++v) {
            int iv = colRow[j][v];
            if (iv < 0) continue;
            for (int w = v + 1; w < NS; ++w) {
                int iw = colRow[j][w];
                if (iw < 0) continue;
                int fw = rows[iw].b - cols[j].b;
                Ty Q = addE(rows[iv], w, -(6 - fw));          // the w-column of R_v of degree 6 - f_w
                bool absent = false;
                int a = rowCol[iv][w];
                if (a >= 0 && !(cols[a] == Q)) absent = true;
                int c = rowCol[iw][v];
                if (c >= 0 && !(cols[c] == Q)) absent = true;
                if (fault == 3 && a >= 0 && cols[a] == Q) absent = true;
                if (absent) ++cnt;
            }
        }
        return cnt;
    }
    int strangersRow(int i) const {
        int c = 0;
        for (int k = 0; k < S; ++k)
            if (k != i && (rowMask[k] & rowMask[i]) == 0) ++c;
        return c;
    }
    int strangersCol(int j) const {
        int c = 0;
        for (int k = 0; k < T; ++k)
            if (k != j && (colMask[k] & colMask[j]) == 0) ++c;
        return c;
    }
    struct Cand {
        Ty t;
        int8_t adj[NV];
        uint64_t mask;
    };
    struct Deficit {
        bool isCol;      // true: column idx misses symbol sym (needs a new ROW)
        int idx, sym;
        int nc;
        Cand c[16];
    };
    // single-sharer demand: needsRow = true means a ROW type of the candidate list must be present in every
    // completion (column pair), false means a COLUMN type (row pair).  gi, gk: the two generators of the pair.
    struct Demand {
        bool needsRow;
        int gi, gk;
        int ncand;          // raw candidate types (before feasibility)
        Ty raw[16];
        int nc;             // feasible candidates
        Cand c[16];
    };
    // Row pair (i, k) sharing exactly one column: fills the demand (raw types) and returns 1 if the pair demands
    // an interior column, 0 if no demand arises (not decidable yet, or s and t on the same side of 6).
    int rowPairDemand(int i, int k, Demand& D) const {
        uint64_t sh = rowMask[i] & rowMask[k];
        if (__builtin_popcountll(sh) != 1) return 0;
        int j = __builtin_ctzll(sh);
        int u = -1, v = -1;
        for (int w = 0; w < NS; ++w) {
            if (rowCol[i][w] == j) u = w;
            if (rowCol[k][w] == j) v = w;
        }
        if (u < 0 || v < 0 || u == v) fatal("single-sharer bookkeeping (rows)");
        int d = rows[i].b - cols[j].b, f = rows[k].b - cols[j].b;
        int jv = rowCol[i][v], ju = rowCol[k][u];
        if (jv < 0 || ju < 0) return 0;
        int dv = rows[i].b - cols[jv].b, fu = rows[k].b - cols[ju].b;
        int s = dv + f, t = fu + d;
        if (s == 6 || t == 6) fatal("single-sharer pair with s or t equal to 6: slot lemma violated");
        int mode = 0;                       // 1: first case (interior near R_0), 2: second case (near R_1)
        if (s >= 7 && t <= 5) mode = 1;
        else if (s <= 5 && t >= 7) mode = 2;
        if (fault == 7) mode = 1;           // planted fault: too strict
        if (fault == 6 && mode) mode = 3 - mode;   // planted fault: wrong rectangle
        if (!mode) return 0;
        D.needsRow = false;
        D.gi = i; D.gk = k; D.ncand = 0;
        if (mode == 1) {
            for (int a = 1; a <= d - 1; ++a)
                for (int b = 1; b <= 5 - f; ++b) D.raw[D.ncand++] = addE(addE(rows[i], u, -a), v, -b);
        } else {
            for (int a = 1; a <= f - 1; ++a)
                for (int b = 1; b <= 5 - d; ++b) D.raw[D.ncand++] = addE(addE(rows[k], v, -a), u, -b);
        }
        return 1;
    }
    int colPairDemand(int j, int l, Demand& D) const {
        uint64_t sh = colMask[j] & colMask[l];
        if (__builtin_popcountll(sh) != 1) return 0;
        int i = __builtin_ctzll(sh);
        int u = -1, v = -1;
        for (int w = 0; w < NS; ++w) {
            if (colRow[j][w] == i) u = w;
            if (colRow[l][w] == i) v = w;
        }
        if (u < 0 || v < 0 || u == v) fatal("single-sharer bookkeeping (columns)");
        int d = rows[i].b - cols[j].b, f = rows[i].b - cols[l].b;       // R - K_1 = d e_u, R - K_2 = f e_v
        int iv = colRow[j][v], iu = colRow[l][u];
        if (iv < 0 || iu < 0) return 0;
        int ev = rows[iv].b - cols[j].b, eu = rows[iu].b - cols[l].b;
        int sg = ev + f, ta = eu + d;
        if (sg == 6 || ta == 6) fatal("single-sharer column pair with sigma or tau equal to 6: slot lemma violated");
        int mode = 0;
        if (sg <= 5 && ta >= 7) mode = 1;
        else if (sg >= 7 && ta <= 5) mode = 2;
        if (fault == 7) mode = 1;
        if (fault == 6 && mode) mode = 3 - mode;
        if (!mode) return 0;
        D.needsRow = true;
        D.gi = j; D.gk = l; D.ncand = 0;
        if (mode == 1) {
            for (int a = 1; a <= 5 - d; ++a)
                for (int b = 1; b <= f - 1; ++b) D.raw[D.ncand++] = addE(addE(cols[l], u, a), v, b);
        } else {
            for (int a = 1; a <= 5 - f; ++a)
                for (int b = 1; b <= d - 1; ++b) D.raw[D.ncand++] = addE(addE(cols[j], v, a), u, b);
        }
        return 1;
    }
    // all open demands of the state (satisfied demands are dropped); returns false (and sets *rule) if an open
    // demand has no feasible candidate.  Candidate feasibility: not present (a present candidate satisfies the
    // demand), not forbidden (rows), exactness against the current state, coverage within RMAX.
    bool collectDemands(std::vector<Demand>& dems, int* rule) const {
        dems.clear();
        if (!ss) return true;
        Demand D;
        for (int i = 0; i < S; ++i)
            for (int k = i + 1; k < S; ++k) {
                if (!rowPairDemand(i, k, D)) continue;
                bool sat = false;
                for (int c = 0; c < D.ncand && !sat; ++c)
                    if (findCol(D.raw[c]) >= 0) sat = true;
                if (sat) continue;
                D.nc = 0;
                if (T + 1 <= RMAX)
                    for (int c = 0; c < D.ncand; ++c) {
                        if (lockedLevel(D.raw[c])) continue;
                        Cand& cd = D.c[D.nc];
                        int seen = adjCol(D.raw[c], cd.adj);
                        if (seen < 0) continue;
                        if (S + (NS - seen) > RMAX - (fault == 2 ? 1 : 0)) continue;
                        cd.t = D.raw[c];
                        cd.mask = 0;
                        for (int w = 0; w < NS; ++w) if (cd.adj[w] >= 0) cd.mask |= 1ULL << cd.adj[w];
                        ++D.nc;
                    }
                if (D.nc == 0) { *rule = 8; return false; }
                dems.push_back(D);
            }
        for (int j = 0; j < T; ++j)
            for (int l = j + 1; l < T; ++l) {
                if (!colPairDemand(j, l, D)) continue;
                bool sat = false;
                for (int c = 0; c < D.ncand && !sat; ++c)
                    if (findRow(D.raw[c]) >= 0) sat = true;
                if (sat) continue;
                D.nc = 0;
                if (S + 1 <= RMAX)
                    for (int c = 0; c < D.ncand; ++c) {
                        if (isForbiddenRow(D.raw[c])) continue;
                        if (lockedLevel(D.raw[c])) continue;
                        Cand& cd = D.c[D.nc];
                        int seen = adjRow(D.raw[c], cd.adj);
                        if (seen < 0) continue;
                        if (T + (NS - seen) > RMAX - (fault == 2 ? 1 : 0)) continue;
                        cd.t = D.raw[c];
                        cd.mask = 0;
                        for (int w = 0; w < NS; ++w) if (cd.adj[w] >= 0) cd.mask |= 1ULL << cd.adj[w];
                        ++D.nc;
                    }
                if (D.nc == 0) { *rule = 9; return false; }
                dems.push_back(D);
            }
        return true;
    }
    // greedy number of pairwise type-disjoint open demands of one kind: a lower bound for the number of new
    // generators of that kind in any completion (every demand needs one of its candidates)
    static int disjointDemands(const std::vector<Demand>& dems, bool needsRow) {
        std::vector<Ty> used;
        int n = 0;
        for (const Demand& D : dems) {
            if (D.needsRow != needsRow) continue;
            bool clash = false;
            for (int c = 0; c < D.nc && !clash; ++c)
                for (const Ty& t : used)
                    if (t == D.c[c].t) { clash = true; break; }
            if (clash) continue;
            for (int c = 0; c < D.nc; ++c) used.push_back(D.c[c].t);
            ++n;
        }
        return n;
    }
    // Node evaluation for the full rules.  Returns 0 if the node survives, otherwise the number of the rule
    // that prunes it.  Fills the deficit list (with feasible candidates) when it survives rules 1..4.
    int evalFull(std::vector<Deficit>& defs, std::vector<Demand>& dems, int* rowD = nullptr, int* rowS0 = nullptr, int* colD = nullptr, int* colS0 = nullptr) {
        defs.clear();
        dems.clear();
        if (S > RMAX || T > RMAX) return 1;                                   // [S]
        int budget = RMAX - BASE - (fault == 1 ? 1 : 0);
        int lb = std::max(S, T);
        int beta_row[MAXN], beta_col[MAXN];
        int verdict = 0;
        for (int i = 0; i < S; ++i) {
            int Dk = dKnownRow(i);
            int s0 = (rowMiss[i] == 0 || fault == 4) ? strangersRow(i) : 0;
            if (rowD) rowD[i] = Dk;
            if (rowS0) rowS0[i] = (rowMiss[i] == 0) ? strangersRow(i) : -1;
            // [B] r = 16 + D + s_0 >= 16 + D_known + (strangers already present, final once the row is complete)
            if (Dk + s0 > budget && !verdict) verdict = 2;
            beta_row[i] = (rowMiss[i] == 0) ? budget - Dk - s0 : -1;
            lb = std::max(lb, BASE + Dk + s0);
        }
        for (int j = 0; j < T; ++j) {
            int Dk = dKnownCol(j);
            int s0 = (colMiss[j] == 0 || fault == 4) ? strangersCol(j) : 0;
            if (colD) colD[j] = Dk;
            if (colS0) colS0[j] = (colMiss[j] == 0) ? strangersCol(j) : -1;
            if (Dk + s0 > budget && !verdict) verdict = 3;
            beta_col[j] = (colMiss[j] == 0) ? budget - Dk - s0 : -1;
            lb = std::max(lb, BASE + Dk + s0);
        }
        if (verdict) return verdict;
        if (LEVELS && !levelRuleOk()) return 13;                                // [13] level rule (Wave 3f)
        // [8], [9] single-sharer demands (see the header); an open demand without feasible candidate prunes
        int drule = 0;
        if (!collectDemands(dems, &drule)) return drule;
        int needC = disjointDemands(dems, false), needR = disjointDemands(dems, true);
        // [C] counting.  In a completion of rank r the n_r = r - S new rows carry exactly 6 cells each; the
        // cells between new rows and existing columns are exactly the missing symbols of the existing columns
        // (sumCol), so sumCol <= 6 n_r, the number of cells between new rows and new columns is
        // 6 n_r - sumCol = 6 n_c - sumRow and is at most n_r n_c; a type with m missing symbols needs m new
        // types of the other side.
        int sumCol = 0, sumRow = 0, maxCol = 0, maxRow = 0;
        for (int j = 0; j < T; ++j) { sumCol += colMiss[j]; maxCol = std::max(maxCol, (int)colMiss[j]); }
        for (int i = 0; i < S; ++i) { sumRow += rowMiss[i]; maxRow = std::max(maxRow, (int)rowMiss[i]); }
        bool okr = false, okr0 = false;
        for (int r = lb; r <= RMAX && !okr; ++r) {
            int nr = r - S, nc = r - T;
            if (maxCol <= nr && maxRow <= nc && sumCol <= NS * nr && sumRow <= NS * nc && NS * nr - sumCol <= nr * nc) {
                okr0 = true;
                if (needR <= nr && needC <= nc) okr = true;                    // [10] demand hitting-set bound
            }
        }
        if (!okr) return okr0 ? 10 : 4;
        // deficits with their feasible candidates
        for (int j = 0; j < T; ++j) {
            if (colMiss[j] == 0) continue;
            for (int v = 0; v < NS; ++v) {
                if (colRow[j][v] != -1) continue;
                Deficit D;
                D.isCol = true; D.idx = j; D.sym = v; D.nc = 0;
                if (S + 1 <= RMAX) {
                    for (int f = 1; f <= 5; ++f) {
                        Ty R = addE(cols[j], v, f);
                        if (findRow(R) >= 0) continue;            // cannot happen (it would already be linked)
                        if (isForbiddenRow(R)) continue;
                        if (lockedLevel(R)) continue;
                        Cand& c = D.c[D.nc];
                        int seen = adjRow(R, c.adj);
                        if (seen < 0) continue;                                           // [E]
                        if (T + (NS - seen) > RMAX - (fault == 2 ? 1 : 0)) continue;       // [C]
                        c.t = R;
                        c.mask = 0;
                        for (int u = 0; u < NS; ++u) if (c.adj[u] >= 0) c.mask |= 1ULL << c.adj[u];
                        ++D.nc;
                    }
                }
                if (D.nc == 0) return 5;
                defs.push_back(D);
            }
        }
        for (int i = 0; i < S; ++i) {
            if (rowMiss[i] == 0) continue;
            for (int u = 0; u < NS; ++u) {
                if (rowCol[i][u] != -1) continue;
                Deficit D;
                D.isCol = false; D.idx = i; D.sym = u; D.nc = 0;
                if (T + 1 <= RMAX) {
                    for (int d = 1; d <= 5; ++d) {
                        Ty K = addE(rows[i], u, -d);
                        if (findCol(K) >= 0) continue;
                        if (lockedLevel(K)) continue;
                        Cand& c = D.c[D.nc];
                        int seen = adjCol(K, c.adj);
                        if (seen < 0) continue;
                        if (S + (NS - seen) > RMAX - (fault == 2 ? 1 : 0)) continue;
                        c.t = K;
                        c.mask = 0;
                        for (int w = 0; w < NS; ++w) if (c.adj[w] >= 0) c.mask |= 1ULL << c.adj[w];
                        ++D.nc;
                    }
                }
                if (D.nc == 0) return 5;
                defs.push_back(D);
            }
        }
        // look-ahead on forced strangers.  Let R be a COMPLETE row (all six columns present; the number of
        // columns a further row shares with R is then final when that row is added) and K a column not linked
        // to R.  The rows serving two different missing symbols of K are different rows, and each of them is
        // one of the feasible candidates of its deficit.  If for nf missing symbols of K every feasible
        // candidate shares no column with R, every completion contains nf further strangers of R, hence
        // r >= 16 + D_known(R) + strangers(R) + nf.  Dually for complete columns.
        for (int i = 0; i < S; ++i) {
            if (rowMiss[i] != 0) continue;
            int cur = -1, nf = 0;
            for (const Deficit& D : defs) {
                if (!D.isCol) continue;
                if (D.idx != cur) { cur = D.idx; nf = 0; }
                bool allStr = true;
                for (int k = 0; k < D.nc; ++k)
                    if (D.c[k].mask & rowMask[i]) { allStr = false; break; }
                if (allStr && ++nf > beta_row[i]) return 6;
            }
        }
        for (int j = 0; j < T; ++j) {
            if (colMiss[j] != 0) continue;
            int cur = -1, nf = 0;
            for (const Deficit& D : defs) {
                if (D.isCol) continue;
                if (D.idx != cur) { cur = D.idx; nf = 0; }
                bool allStr = true;
                for (int k = 0; k < D.nc; ++k)
                    if (D.c[k].mask & colMask[j]) { allStr = false; break; }
                if (allStr && ++nf > beta_col[j]) return 7;
            }
        }
        return 0;
    }
    void dfsFull() {
        if (MAXNODES && nodes >= MAXNODES) { capped = true; return; }
        ++nodes;
        std::vector<Deficit> defs;
        std::vector<Demand> dems;
        int v = evalFull(defs, dems);
        if (v) { ++pruneCount[v]; return; }
        if (defs.empty() && dems.empty()) {
            if (S == T) record();
            return;
        }
        // branch on the deficit or open demand with the fewest feasible candidates (both give a complete
        // branching: the server of a slot, or the cancelling generator of a single-sharer pair, is present in
        // every completion and is one of the feasible candidates)
        int best = -1, bestDem = -1, bestN = 1 << 30;
        if (branch == 1) {                    // first deficit (columns in index order, then rows), demands last
            if (!defs.empty()) best = 0;
            else bestDem = 0;
        } else if (branch == 2) {             // most candidates (a deliberately different, wider tree)
            bestN = -1;
            for (int k = 0; k < (int)defs.size(); ++k)
                if (defs[k].nc > bestN) { bestN = defs[k].nc; best = k; }
            for (int k = 0; k < (int)dems.size(); ++k)
                if (dems[k].nc > bestN) { bestN = dems[k].nc; bestDem = k; best = -1; }
        } else {
            for (int k = 0; k < (int)defs.size(); ++k)
                if (defs[k].nc < bestN) { bestN = defs[k].nc; best = k; }
            for (int k = 0; k < (int)dems.size(); ++k)
                if (dems[k].nc < bestN) { bestN = dems[k].nc; bestDem = k; best = -1; }
        }
        if (best >= 0) {
            const Deficit D = defs[best];
            for (int k = 0; k < D.nc; ++k) {
                if (D.isCol) {
                    pushRow(D.c[k].t, D.c[k].adj);
                    dfsFull();
                    popRow();
                } else {
                    pushCol(D.c[k].t, D.c[k].adj);
                    dfsFull();
                    popCol();
                }
            }
        } else {
            ++branchDem;
            const Demand D = dems[bestDem];
            for (int k = 0; k < D.nc; ++k) {
                if (D.needsRow) {
                    pushRow(D.c[k].t, D.c[k].adj);
                    dfsFull();
                    popRow();
                } else {
                    pushCol(D.c[k].t, D.c[k].adj);
                    dfsFull();
                    popCol();
                }
            }
        }
    }
    void run(Rules rules) {
        if (rules == W3B) dfsW3B();
        else dfsFull();
    }
};

// ----------------------------------------------------------------------------------------------------
// root seeds
// ----------------------------------------------------------------------------------------------------
static int PAIRS[15][2];
static int PAIRIDX[NV][NV];
static void initPairs() {
    int k = 0;
    for (int u = 0; u < NS; ++u)
        for (int v = u + 1; v < NS; ++v) { PAIRS[k][0] = u; PAIRS[k][1] = v; PAIRIDX[u][v] = PAIRIDX[v][u] = k; ++k; }
}
static std::vector<std::vector<int>> allDegreeVectors() {   // itertools.combinations_with_replacement(range(1,6), 6)
    std::vector<std::vector<int>> out;
    std::vector<int> d(NS, 1);
    while (true) {
        out.push_back(d);
        int i = NS - 1;
        while (i >= 0 && d[i] == 5) --i;
        if (i < 0) break;
        int x = d[i] + 1;
        for (int k = i; k < NS; ++k) d[k] = x;
    }
    return out;
}
struct Stats {
    uint64_t seeds = 0, nodes = 0, cases = 0, found = 0, wcases = 0, wseeds = 0;
};
// orbit representatives of the masks of popcount in [mmin, mmax] under Stab(d): (mask, orbit size)
static std::vector<std::pair<unsigned, unsigned>> orbitReps(const std::vector<int>& d, int mmin, int mmax) {
    std::vector<std::vector<int>> G;
    std::vector<int> perm;
    for (int u = 0; u < NS; ++u) perm.push_back(u);
    do {
        bool ok = true;
        for (int u = 0; u < NS; ++u)
            if (d[perm[u]] != d[u]) ok = false;
        if (ok) G.push_back(perm);
    } while (std::next_permutation(perm.begin(), perm.end()));
    // image of every pair index under every group element
    std::vector<std::vector<int>> img(G.size(), std::vector<int>(15));
    for (size_t g = 0; g < G.size(); ++g)
        for (int p = 0; p < NPAIRS; ++p) img[g][p] = PAIRIDX[G[g][PAIRS[p][0]]][G[g][PAIRS[p][1]]];
    std::vector<std::pair<unsigned, unsigned>> out;
    for (unsigned M = 0; M < (1u << NPAIRS); ++M) {
        int pc = __builtin_popcount(M);
        if (pc < mmin || pc > mmax) continue;
        bool minimal = true;
        std::vector<unsigned> images;
        for (size_t g = 0; g < G.size() && minimal; ++g) {
            unsigned im = 0;
            for (int p = 0; p < NPAIRS; ++p)
                if (M >> p & 1) im |= 1u << img[g][p];
            if (im < M) minimal = false;
            images.push_back(im);
        }
        if (!minimal) continue;
        std::sort(images.begin(), images.end());
        unsigned sz = (unsigned)(std::unique(images.begin(), images.end()) - images.begin());
        out.push_back({M, sz});
    }
    return out;
}

// Places R_0 = 0, its six columns K_u = R_0 - d_u e_u and the partners of the pairs NOT in the mask M.
static void placeRoot(Engine& E, const int d[NV], unsigned Mmask, Ty K[NV]) {
    E.reset();
    Ty R0;
    R0.b = 0;
    R0.rho = 0;
    if (!E.tryAddRow(R0)) fatal("root row");
    for (int u = 0; u < NS; ++u) {
        K[u] = addE(R0, u, -d[u]);
        if (!E.tryAddCol(K[u])) fatal("root column conflict");
    }
    for (int p = 0; p < NPAIRS; ++p) {
        if (Mmask >> p & 1) continue;
        int u = PAIRS[p][0], v = PAIRS[p][1];
        Ty P = addE(K[u], v, 6 - d[v]);
        if (!E.tryAddRow(P)) fatal("partner conflict at the root: contradiction with the slot lemma");
    }
}
// Wave 3b seeds: all choices of the single-sharer degrees for the slots of M.
static void seedsRec(Engine& E, Rules rules, const int d[NV], const Ty K[NV], const std::vector<std::pair<int, int>>& slots, size_t k, Stats& st) {
    if (k == slots.size()) {
        ++st.seeds;
        uint64_t n0 = E.nodes;
        size_t f0 = E.found.size();
        E.run(rules);
        st.nodes += E.nodes - n0;
        st.found += E.found.size() - f0;
        return;
    }
    int u = slots[k].first, v = slots[k].second;
    for (int f = 1; f <= 5; ++f) {
        if (f == 6 - d[v]) continue;
        Ty R = addE(K[u], v, f);
        if (E.findRow(R) >= 0) fatal("duplicate seed row: contradiction with the slot lemma");
        int8_t adj[NV];
        if (E.adjRow(R, adj) < 0) fatal("seed conflict: contradiction with the slot lemma");
        E.pushRow(R, adj);
        seedsRec(E, rules, d, K, slots, k + 1, st);
        E.popRow();
    }
}
static void runSeedCase(Engine& E, Rules rules, const int d[NV], unsigned Mmask, Stats& st) {
    Ty K[NV];
    placeRoot(E, d, Mmask, K);
    std::vector<std::pair<int, int>> slots;
    for (int p = 0; p < NPAIRS; ++p)
        if (Mmask >> p & 1) {
            slots.push_back({PAIRS[p][0], PAIRS[p][1]});
            slots.push_back({PAIRS[p][1], PAIRS[p][0]});
        }
    ++st.cases;
    seedsRec(E, rules, d, K, slots, 0, st);
}
static void runMsetCase(Engine& E, const int d[NV], unsigned Mmask, Stats& st) {
    Ty K[NV];
    placeRoot(E, d, Mmask, K);
    for (int p = 0; p < NPAIRS; ++p)
        if (Mmask >> p & 1) {
            int u = PAIRS[p][0], v = PAIRS[p][1];
            E.forbiddenRows.push_back(addE(K[u], v, 6 - d[v]));
        }
    ++st.cases;
    ++st.seeds;
    size_t f0 = E.found.size();
    E.dfsFull();
    if (E.capped) CAPPED_CASES.fetch_add(1);
    st.nodes += E.nodes;
    st.found += E.found.size() - f0;
}

static std::string argOpt(int argc, char** argv, const std::string& name, const std::string& def) {
    std::string pre = "--" + name + "=";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a.rfind(pre, 0) == 0) return a.substr(pre.size());
    }
    return def;
}

static int modeEnumerate(int argc, char** argv, bool msets) {
    int RMAX = std::atoi(argv[2]);
    int threads = std::atoi(argv[3]);
    MAXNODES = std::strtoull(argOpt(argc, argv, "maxnodes", "0").c_str(), nullptr, 10);
    Rules rules = argOpt(argc, argv, "rules", msets ? "full" : "w3b") == "full" ? FULL : W3B;
    if (msets && rules != FULL) fatal("msets needs the full rules");
    int fault = std::atoi(argOpt(argc, argv, "fault", "0").c_str());
    int ss = std::atoi(argOpt(argc, argv, "ss", "1").c_str());
    int branch = std::atoi(argOpt(argc, argv, "branch", "0").c_str());
    int progress = std::atoi(argOpt(argc, argv, "progress", "0").c_str());
    int dlo = std::atoi(argOpt(argc, argv, "dlo", "0").c_str());
    int dhi = std::atoi(argOpt(argc, argv, "dhi", "210").c_str());
    int mmin = std::atoi(argOpt(argc, argv, "mmin", "0").c_str());
    int mmax = std::atoi(argOpt(argc, argv, "mmax", std::to_string(RMAX - BASE).c_str()).c_str());
    mmax = std::min(mmax, std::min(RMAX - BASE, NPAIRS));
    auto ds = allDegreeVectors();
    dhi = std::min(dhi, (int)ds.size());
    int orbits = std::atoi(argOpt(argc, argv, "orbits", "0").c_str());
    struct Task { int di; unsigned M; unsigned w; };
    std::vector<Task> tasks;
    if (!orbits) {
        std::vector<unsigned> masks;
        for (unsigned M = 0; M < (1u << NPAIRS); ++M) {
            int pc = __builtin_popcount(M);
            if (pc >= mmin && pc <= mmax) masks.push_back(M);
        }
        for (unsigned M : masks)
            for (int di = dlo; di < dhi; ++di) tasks.push_back({di, M, 1u});
    } else {
        for (int di = dlo; di < dhi; ++di)
            for (auto& pr : orbitReps(ds[di], mmin, mmax)) tasks.push_back({di, pr.first, pr.second});
    }
    // heavy cases (many absent pairs) first, so that the thread pool balances well
    std::stable_sort(tasks.begin(), tasks.end(), [](const Task& a, const Task& c) { return __builtin_popcount(a.M) > __builtin_popcount(c.M); });
    std::vector<Stats> perD(ds.size());
    std::vector<uint64_t> perM(17, 0), perMnodes(17, 0), perMcases(17, 0), perMw(17, 0), perMws(17, 0);
    std::set<std::string> allFound;
    uint64_t pruneTot[16] = {0};
    uint64_t branchDemTot = 0;
    std::mutex mu;
    std::atomic<size_t> next{0};
    std::atomic<size_t> done{0};
    std::atomic<uint64_t> nodesSoFar{0};
    auto t0 = std::chrono::steady_clock::now();
    auto worker = [&]() {
        Engine E;
        E.RMAX = RMAX;
        E.fault = fault;
        E.ss = ss;
        E.branch = branch;
        std::vector<Stats> loc(ds.size());
        std::vector<uint64_t> locM(17, 0), locMn(17, 0), locMc(17, 0), locMw(17, 0), locMws(17, 0);
        while (true) {
            size_t k = next.fetch_add(1);
            if (k >= tasks.size()) break;
            const Task& tk = tasks[k];
            int d[NV] = {1, 1, 1, 1, 1, 1};
            for (int u = 0; u < NS; ++u) d[u] = ds[tk.di][u];
            Stats st;
            if (msets) runMsetCase(E, d, tk.M, st);
            else runSeedCase(E, rules, d, tk.M, st);
            nodesSoFar.fetch_add(st.nodes);
            size_t dn = done.fetch_add(1) + 1;
            if (progress && dn % (size_t)progress == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                std::fprintf(stderr, "PROGRESS tasks=%zu/%zu nodes=%llu wall_s=%.1f\n", dn, tasks.size(), (unsigned long long)nodesSoFar.load(), el);
                std::fflush(stderr);
            }
            loc[tk.di].seeds += st.seeds;
            loc[tk.di].nodes += st.nodes;
            loc[tk.di].cases += st.cases;
            loc[tk.di].found += st.found;
            loc[tk.di].wcases += (uint64_t)tk.w * st.cases;
            loc[tk.di].wseeds += (uint64_t)tk.w * st.seeds;
            int pc = __builtin_popcount(tk.M);
            locM[pc] += st.seeds;
            locMn[pc] += st.nodes;
            locMc[pc] += st.cases;
            locMw[pc] += (uint64_t)tk.w * st.cases;
            locMws[pc] += (uint64_t)tk.w * st.seeds;
            if (E.found.size() > 64) {
                std::lock_guard<std::mutex> g(mu);
                for (auto& s : E.found) allFound.insert(s);
                E.found.clear();
            }
        }
        std::lock_guard<std::mutex> g(mu);
        for (auto& s : E.found) allFound.insert(s);
        for (size_t i = 0; i < ds.size(); ++i) {
            perD[i].seeds += loc[i].seeds;
            perD[i].nodes += loc[i].nodes;
            perD[i].cases += loc[i].cases;
            perD[i].found += loc[i].found;
            perD[i].wcases += loc[i].wcases;
            perD[i].wseeds += loc[i].wseeds;
        }
        for (int m = 0; m < 17; ++m) { perM[m] += locM[m]; perMnodes[m] += locMn[m]; perMcases[m] += locMc[m]; perMw[m] += locMw[m]; perMws[m] += locMws[m]; }
        for (int r = 0; r < 16; ++r) pruneTot[r] += E.pruneCount[r];
        branchDemTot += E.branchDem;
    };
    std::vector<std::thread> pool;
    for (int t = 0; t < std::max(1, threads); ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();
    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    Stats tot;
    for (int di = dlo; di < dhi; ++di) {
        const Stats& s = perD[di];
        std::printf("D %d %d %d %d %d %d %d cases=%llu seeds=%llu nodes=%llu found=%llu\n", di, ds[di][0], ds[di][1], NS > 2 ? ds[di][2] : 0, NS > 3 ? ds[di][3] : 0,
                    NS > 4 ? ds[di][4] : 0, NS > 5 ? ds[di][5] : 0, (unsigned long long)s.cases, (unsigned long long)s.seeds, (unsigned long long)s.nodes,
                    (unsigned long long)s.found);
        tot.seeds += s.seeds;
        tot.nodes += s.nodes;
        tot.cases += s.cases;
        tot.found += s.found;
        tot.wcases += s.wcases;
        tot.wseeds += s.wseeds;
    }
    for (int m = 0; m < 17; ++m)
        if (perMcases[m])
            std::printf("M %d cases=%llu seeds=%llu nodes=%llu wcases=%llu wseeds=%llu\n", m, (unsigned long long)perMcases[m], (unsigned long long)perM[m],
                        (unsigned long long)perMnodes[m], (unsigned long long)perMw[m], (unsigned long long)perMws[m]);
    for (auto& s : allFound) std::printf("%s\n", s.c_str());
    if (rules == FULL) {
        std::printf("PRUNE");
        for (int r = 1; r <= 13; ++r) std::printf(" rule%d=%llu", r, (unsigned long long)pruneTot[r]);
        std::printf(" demand_branches=%llu\n", (unsigned long long)branchDemTot);
    }
    std::printf("LEVELRULE levels=%d t415=%d lvfault=%d\n", LEVELS, T4_15, LVFAULT);
    std::printf("SUMMARY mode=%s rules=%s rmax=%d nsym=%d maxnodes=%llu capped_cases=%llu fault=%d ss=%d branch=%d orbits=%d dlo=%d dhi=%d mmin=%d mmax=%d cases=%llu seeds=%llu nodes=%llu wcases=%llu wseeds=%llu found_raw=%llu unique_raw=%zu threads=%d wall_s=%.2f\n",
                msets ? "msets" : "seeds", rules == FULL ? "full" : "w3b", RMAX, NS, (unsigned long long)MAXNODES, (unsigned long long)CAPPED_CASES.load(), fault, ss, branch, orbits, dlo, dhi, mmin, mmax, (unsigned long long)tot.cases,
                (unsigned long long)tot.seeds, (unsigned long long)tot.nodes, (unsigned long long)tot.wcases, (unsigned long long)tot.wseeds,
                (unsigned long long)tot.found, allFound.size(), threads, wall);
    return 0;
}

// explicit Wave 3b seeds, one per line: d0..d5 m u1 v1 .. um vm f1 .. f2m
static int modeSeedList(int argc, char** argv) {
    int RMAX = std::atoi(argv[2]);
    Rules rules = std::string(argv[3]) == "full" ? FULL : W3B;
    int fault = std::atoi(argOpt(argc, argv, "fault", "0").c_str());
    Engine E;
    E.RMAX = RMAX;
    E.fault = fault;
    E.ss = std::atoi(argOpt(argc, argv, "ss", "1").c_str());
    std::string line;
    long lineno = 0;
    while (std::getline(std::cin, line)) {
        if (line.empty()) continue;
        std::istringstream in(line);
        int d[NV] = {1, 1, 1, 1, 1, 1}, m;
        for (int u = 0; u < NS; ++u) in >> d[u];
        in >> m;
        std::vector<std::pair<int, int>> M(m);
        unsigned mask = 0;
        for (int k = 0; k < m; ++k) {
            in >> M[k].first >> M[k].second;
            for (int p = 0; p < NPAIRS; ++p)
                if (PAIRS[p][0] == M[k].first && PAIRS[p][1] == M[k].second) mask |= 1u << p;
        }
        std::vector<int> fs(2 * m);
        for (int k = 0; k < 2 * m; ++k) in >> fs[k];
        if (!in) fatal("bad seed line");
        Ty K[NV];
        placeRoot(E, d, mask, K);
        bool ok = true;
        for (int k = 0; k < m && ok; ++k) {
            int u = M[k].first, v = M[k].second;
            if (!E.tryAddRow(addE(K[u], v, fs[2 * k]))) ok = false;
            if (ok && !E.tryAddRow(addE(K[v], u, fs[2 * k + 1]))) ok = false;
        }
        E.found.clear();
        E.nodes = 0;
        if (ok) E.run(rules);
        else E.nodes = 1;
        std::printf("SEED %ld nodes=%llu found=%zu valid=%d\n", lineno, (unsigned long long)E.nodes, E.found.size(), ok ? 1 : 0);
        for (auto& s : E.found) std::printf("SEEDCFG %ld %s\n", lineno, s.c_str());
        ++lineno;
    }
    return 0;
}

// explicit states.  Commands: RMAX n | RULES w3b|full | FAULT k | SS k | RESET | R b r0..r5 | C b r0..r5 | F b r0..r5 | EVAL | GO
static int modeState(int, char**) {
    Engine E;
    Rules rules = FULL;
    bool valid = true;
    std::string line;
    while (std::getline(std::cin, line)) {
        if (line.empty()) continue;
        std::istringstream in(line);
        std::string cmd;
        in >> cmd;
        if (cmd == "RMAX") { in >> E.RMAX; }
        else if (cmd == "RULES") { std::string r; in >> r; rules = (r == "full") ? FULL : W3B; }
        else if (cmd == "FAULT") { in >> E.fault; }
        else if (cmd == "SS") { in >> E.ss; }
        else if (cmd == "BRANCH") { in >> E.branch; }
        else if (cmd == "MAXNODES") { in >> MAXNODES; }
        else if (cmd == "LEVELS") { in >> LEVELS; }
        else if (cmd == "T415") { in >> T4_15; }
        else if (cmd == "LVFAULT") { in >> LVFAULT; }
        else if (cmd == "LOCK") { in >> E.lockZ >> E.lockW >> E.lockL; }
        else if (cmd == "NSYM") { in >> NS; if (NS < 2 || NS > 6) fatal("NSYM out of range"); BASE = 1 + NS * (NS - 1) / 2; NPAIRS = NS * (NS - 1) / 2; initPairs(); }
        else if (cmd == "RESET") { E.reset(); E.found.clear(); valid = true; E.lockZ = E.lockW = -1; E.lockL = 0; }
        else if (cmd == "R" || cmd == "C" || cmd == "F") {
            int b, r[NV];
            in >> b;
            for (int u = 0; u < NV; ++u) in >> r[u];
            Ty t = makeTy(b, r);
            if (cmd == "R") { if (!E.tryAddRow(t)) valid = false; }
            else if (cmd == "C") { if (!E.tryAddCol(t)) valid = false; }
            else E.forbiddenRows.push_back(t);
        } else if (cmd == "EVAL") {
            if (!valid) { std::printf("EVAL invalid\n"); continue; }
            std::vector<Engine::Deficit> defs;
            std::vector<Engine::Demand> dems;
            int rowD[MAXN], rowS0[MAXN], colD[MAXN], colS0[MAXN];
            int v = E.evalFull(defs, dems, rowD, rowS0, colD, colS0);
            std::printf("EVAL verdict=%d S=%d T=%d\n", v, E.S, E.T);
            for (int i = 0; i < E.S; ++i) {
                std::printf("ROW %s miss=%d D=%d s0=%d cols", tyStr(E.rows[i]).c_str(), E.rowMiss[i], v == 1 ? -1 : rowD[i], v == 1 ? -1 : rowS0[i]);
                for (int u = 0; u < NS; ++u) std::printf(" %d", (int)E.rowCol[i][u]);
                std::printf("\n");
            }
            for (int j = 0; j < E.T; ++j) {
                std::printf("COL %s miss=%d D=%d s0=%d rows", tyStr(E.cols[j]).c_str(), E.colMiss[j], v == 1 ? -1 : colD[j], v == 1 ? -1 : colS0[j]);
                for (int u = 0; u < NS; ++u) std::printf(" %d", (int)E.colRow[j][u]);
                std::printf("\n");
            }
            if (v == 0 || v == 6 || v == 7 || v == 10)
                for (const auto& D : defs) {
                    std::printf("DEF %s %d %d nc=%d", D.isCol ? "col" : "row", D.idx, D.sym, D.nc);
                    for (int k = 0; k < D.nc; ++k) std::printf(" | %s", tyStr(D.c[k].t).c_str());
                    std::printf("\n");
                }
            // open demands (all of them, also when the verdict is a prune by rule 4..10); raw and feasible lists
            if (v != 1 && v != 2 && v != 3) {
                std::vector<Engine::Demand> all;
                int dr = 0;
                if (E.collectDemands(all, &dr)) {
                    for (const auto& D : all) {
                        std::printf("DEM %s %d %d nraw=%d nc=%d", D.needsRow ? "row" : "col", D.gi, D.gk, D.ncand, D.nc);
                        for (int k = 0; k < D.ncand; ++k) std::printf(" | %s", tyStr(D.raw[k]).c_str());
                        std::printf(" ||");
                        for (int k = 0; k < D.nc; ++k) std::printf(" | %s", tyStr(D.c[k].t).c_str());
                        std::printf("\n");
                    }
                } else std::printf("DEMFAIL rule=%d\n", dr);
                // raw single-sharer census (independent of satisfaction): every pair with a decided demand
                Engine::Demand D;
                for (int i = 0; i < E.S; ++i)
                    for (int k = i + 1; k < E.S; ++k)
                        if (E.rowPairDemand(i, k, D)) {
                            std::printf("SSROW %d %d nraw=%d", i, k, D.ncand);
                            for (int c = 0; c < D.ncand; ++c) std::printf(" | %s", tyStr(D.raw[c]).c_str());
                            std::printf("\n");
                        }
                for (int j = 0; j < E.T; ++j)
                    for (int l = j + 1; l < E.T; ++l)
                        if (E.colPairDemand(j, l, D)) {
                            std::printf("SSCOL %d %d nraw=%d", j, l, D.ncand);
                            for (int c = 0; c < D.ncand; ++c) std::printf(" | %s", tyStr(D.raw[c]).c_str());
                            std::printf("\n");
                        }
            }
            std::printf("ENDEVAL\n");
        } else if (cmd == "GO") {
            E.found.clear();
            E.nodes = 0;
            E.capped = false;
            for (int r = 0; r < 16; ++r) E.pruneCount[r] = 0;
            E.branchDem = 0;
            if (valid) E.run(rules);
            else E.nodes = 1;
            std::set<std::string> uniq(E.found.begin(), E.found.end());
            std::printf("RESULT nodes=%llu found=%zu unique=%zu valid=%d capped=%d demand_branches=%llu prune8=%llu prune9=%llu prune10=%llu\n", (unsigned long long)E.nodes, E.found.size(), uniq.size(), valid ? 1 : 0, E.capped ? 1 : 0,
                        (unsigned long long)E.branchDem, (unsigned long long)E.pruneCount[8], (unsigned long long)E.pruneCount[9], (unsigned long long)E.pruneCount[10]);
            for (auto& s : uniq) std::printf("%s\n", s.c_str());
            std::printf("ENDRESULT\n");
        } else fatal("unknown command " + cmd);
    }
    return 0;
}

// lines: bR r0..r5 bK k0..k5  ->  symbol of the power cell, and R - 2 e_3, K + 4 e_0 as an arithmetic probe
static int modeSymTest() {
    std::string line;
    while (std::getline(std::cin, line)) {
        if (line.empty()) continue;
        std::istringstream in(line);
        int b, r[NV], c, k[NV];
        in >> b;
        for (int u = 0; u < NV; ++u) in >> r[u];
        in >> c;
        for (int u = 0; u < NV; ++u) in >> k[u];
        Ty R = makeTy(b, r), K = makeTy(c, k);
        std::printf("%d | %s | %s\n", symRK(R, K), tyStr(addE(R, 3, -2)).c_str(), tyStr(addE(K, 0, 4)).c_str());
    }
    return 0;
}


// ---- Wave 3f: many seed states from a file, thread pool ---------------------------------------------------
static int modeLvSeeds(int argc, char** argv) {
    if (argc < 4) fatal("usage: gd_enum_lv lvseeds FILE THREADS [options]");
    std::string path = argv[2];
    int threads = std::atoi(argv[3]);
    MAXNODES = std::strtoull(argOpt(argc, argv, "maxnodes", "0").c_str(), nullptr, 10);
    int ss = std::atoi(argOpt(argc, argv, "ss", "1").c_str());
    int branch = std::atoi(argOpt(argc, argv, "branch", "2").c_str());
    int fault = std::atoi(argOpt(argc, argv, "fault", "0").c_str());
    struct Seed { std::string id; int rmax = 16; int lz = -1, lw = -1, ll = 0; std::vector<Ty> R, C, F; };
    std::vector<Seed> seeds;
    {
        FILE* f = std::fopen(path.c_str(), "r");
        if (!f) fatal("cannot open seed file");
        char buf[4096];
        Seed cur;
        bool open = false;
        while (std::fgets(buf, sizeof buf, f)) {
            std::istringstream in(buf);
            std::string cmd;
            if (!(in >> cmd)) continue;
            if (cmd == "SEED") {
                cur = Seed();
                open = true;
                std::string tok;
                in >> cur.id;
                while (in >> tok) {
                    if (tok == "RMAX") in >> cur.rmax;
                    else if (tok == "LOCK") in >> cur.lz >> cur.lw >> cur.ll;
                    else fatal("bad SEED line");
                }
            } else if (cmd == "R" || cmd == "C" || cmd == "F") {
                if (!open) fatal("type line outside a SEED block");
                int b, r[NV];
                in >> b;
                for (int u = 0; u < NV; ++u) in >> r[u];
                Ty t = makeTy(b, r);
                (cmd == "R" ? cur.R : cmd == "C" ? cur.C : cur.F).push_back(t);
            } else if (cmd == "END") {
                if (!open) fatal("END outside a SEED block");
                seeds.push_back(cur);
                open = false;
            } else fatal("unknown line in seed file: " + cmd);
        }
        std::fclose(f);
    }
    std::mutex mu;
    std::atomic<size_t> next{0};
    uint64_t totNodes = 0, totFound = 0, totCapped = 0, totInvalid = 0;
    uint64_t pruneTot[16] = {0};
    auto t0 = std::chrono::steady_clock::now();
    auto worker = [&]() {
        while (true) {
            size_t k = next.fetch_add(1);
            if (k >= seeds.size()) break;
            const Seed& sd = seeds[k];
            Engine E;
            E.RMAX = sd.rmax;
            E.fault = fault;
            E.ss = ss;
            E.branch = branch;
            E.lockZ = sd.lz; E.lockW = sd.lw; E.lockL = sd.ll;
            bool valid = true;
            for (const Ty& t : sd.R) if (!E.tryAddRow(t)) valid = false;
            for (const Ty& t : sd.C) if (!E.tryAddCol(t)) valid = false;
            for (const Ty& t : sd.F) E.forbiddenRows.push_back(t);
            auto s0 = std::chrono::steady_clock::now();
            if (valid) E.dfsFull();
            double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - s0).count();
            std::set<std::string> uniq(E.found.begin(), E.found.end());
            std::lock_guard<std::mutex> g(mu);
            std::printf("SEEDRESULT id=%s rmax=%d lock=%d,%d,%d nodes=%llu found=%zu capped=%d valid=%d wall_s=%.2f\n", sd.id.c_str(), sd.rmax, sd.lz, sd.lw, sd.ll,
                        (unsigned long long)E.nodes, uniq.size(), E.capped ? 1 : 0, valid ? 1 : 0, el);
            for (auto& s : uniq) std::printf("SEEDCFG %s %s\n", sd.id.c_str(), s.c_str());
            std::fflush(stdout);
            totNodes += E.nodes;
            totFound += uniq.size();
            totCapped += E.capped ? 1 : 0;
            totInvalid += valid ? 0 : 1;
            for (int r = 0; r < 16; ++r) pruneTot[r] += E.pruneCount[r];
        }
    };
    std::vector<std::thread> pool;
    for (int t = 0; t < std::max(1, threads); ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();
    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("PRUNE");
    for (int r = 1; r <= 13; ++r) std::printf(" rule%d=%llu", r, (unsigned long long)pruneTot[r]);
    std::printf("\n");
    std::printf("SUMMARY mode=lvseeds nsym=%d seeds=%zu nodes=%llu found=%llu capped=%llu invalid=%llu ss=%d branch=%d levels=%d t415=%d maxnodes=%llu fault=%d threads=%d wall_s=%.2f\n",
                NS, seeds.size(), (unsigned long long)totNodes, (unsigned long long)totFound, (unsigned long long)totCapped, (unsigned long long)totInvalid, ss, branch, LEVELS, T4_15,
                (unsigned long long)MAXNODES, fault, threads, wall);
    return 0;
}

int main(int argc, char** argv) {
    initPat();
    NS = std::atoi(argOpt(argc, argv, "nsym", "6").c_str());
    if (NS < 2 || NS > 6) fatal("--nsym out of range");
    LEVELS = std::atoi(argOpt(argc, argv, "levels", "0").c_str());
    T4_15 = std::atoi(argOpt(argc, argv, "t415", "1").c_str());
    LVFAULT = std::atoi(argOpt(argc, argv, "lvfault", "0").c_str());
    BASE = 1 + NS * (NS - 1) / 2;
    NPAIRS = NS * (NS - 1) / 2;
    initPairs();
    if (argc < 2) {
        std::fprintf(stderr, "usage: gd_enum_w3e seeds|msets RMAX THREADS [--nsym=n] [--maxnodes=N] [--rules=] [--fault=] [--ss=0|1] [--branch=0|1|2] [--progress=N] [--orbits=1] [--dlo= --dhi=] [--mmin= --mmax=]\n"
                             "       gd_enum_ss seedlist RMAX w3b|full [--fault=] [--ss=] < seeds\n       gd_enum_ss state < commands\n       gd_enum_ss symtest < pairs\n");
        return 2;
    }
    std::string mode = argv[1];
    if (mode == "seeds" && argc >= 4) return modeEnumerate(argc, argv, false);
    if (mode == "msets" && argc >= 4) return modeEnumerate(argc, argv, true);
    if (mode == "seedlist" && argc >= 4) return modeSeedList(argc, argv);
    if (mode == "state") return modeState(argc, argv);
    if (mode == "lvseeds") { BASE = 1 + NS * (NS - 1) / 2; NPAIRS = NS * (NS - 1) / 2; initPairs(); return modeLvSeeds(argc, argv); }
    if (mode == "symtest") return modeSymTest();
    std::fprintf(stderr, "bad arguments\n");
    return 2;
}
