// gd_enum_rf.cpp : complete enumeration of repeat-free, multiplicity-free type configurations of reduced
// G_D-equivariant matrix factorisations of the Dwork sextic, rank <= RMAX.  (Wave 3c, Task 1(b).)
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
// Build: g++ -O2 -std=c++20 -pthread src/gd_enum_rf.cpp -o bin/gd_enum_rf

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
static const int MAXN = 48;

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
    int S = 0, T = 0;
    Ty rows[MAXN], cols[MAXN];
    int8_t rowCol[MAXN][NV], colRow[MAXN][NV];
    int8_t rowMiss[MAXN], colMiss[MAXN];
    uint64_t rowMask[MAXN], colMask[MAXN];   // bitmask of linked columns / rows
    uint64_t nodes = 0;
    std::vector<Ty> forbiddenRows;           // types that may never become rows (absent partners of the root)
    std::vector<std::string> found;
    uint64_t pruneCount[16] = {0};

    void reset() {
        S = T = 0;
        nodes = 0;
        forbiddenRows.clear();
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
        for (int u = 0; u < NV; ++u) {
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
        rowMiss[S] = (int8_t)(NV - seen);
        ++S;
    }
    void popRow() {
        --S;
        for (int u = 0; u < NV; ++u) {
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
        for (int u = 0; u < NV; ++u) {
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
        colMiss[T] = (int8_t)(NV - seen);
        ++T;
    }
    void popCol() {
        --T;
        for (int u = 0; u < NV; ++u) {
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
        int bud = 2 * (RMAX - 16 - (fault == 1 ? 1 : 0));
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
                if (seen < 6 - (RMAX - T) + (fault == 2 ? 1 : 0)) continue;   // [C]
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
                if (seen < 6 - (RMAX - S) + (fault == 2 ? 1 : 0)) continue;   // [C]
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
        for (int u = 0; u < NV; ++u) {
            int ju = rowCol[i][u];
            if (ju < 0) continue;
            for (int v = u + 1; v < NV; ++v) {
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
        for (int v = 0; v < NV; ++v) {
            int iv = colRow[j][v];
            if (iv < 0) continue;
            for (int w = v + 1; w < NV; ++w) {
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
        Cand c[5];
    };
    // Node evaluation for the full rules.  Returns 0 if the node survives, otherwise the number of the rule
    // that prunes it.  Fills the deficit list (with feasible candidates) when it survives rules 1..4.
    int evalFull(std::vector<Deficit>& defs, int* rowD = nullptr, int* rowS0 = nullptr, int* colD = nullptr, int* colS0 = nullptr) {
        defs.clear();
        if (S > RMAX || T > RMAX) return 1;                                   // [S]
        int budget = RMAX - 16 - (fault == 1 ? 1 : 0);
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
            lb = std::max(lb, 16 + Dk + s0);
        }
        for (int j = 0; j < T; ++j) {
            int Dk = dKnownCol(j);
            int s0 = (colMiss[j] == 0 || fault == 4) ? strangersCol(j) : 0;
            if (colD) colD[j] = Dk;
            if (colS0) colS0[j] = (colMiss[j] == 0) ? strangersCol(j) : -1;
            if (Dk + s0 > budget && !verdict) verdict = 3;
            beta_col[j] = (colMiss[j] == 0) ? budget - Dk - s0 : -1;
            lb = std::max(lb, 16 + Dk + s0);
        }
        if (verdict) return verdict;
        // [C] counting.  In a completion of rank r the n_r = r - S new rows carry exactly 6 cells each; the
        // cells between new rows and existing columns are exactly the missing symbols of the existing columns
        // (sumCol), so sumCol <= 6 n_r, the number of cells between new rows and new columns is
        // 6 n_r - sumCol = 6 n_c - sumRow and is at most n_r n_c; a type with m missing symbols needs m new
        // types of the other side.
        int sumCol = 0, sumRow = 0, maxCol = 0, maxRow = 0;
        for (int j = 0; j < T; ++j) { sumCol += colMiss[j]; maxCol = std::max(maxCol, (int)colMiss[j]); }
        for (int i = 0; i < S; ++i) { sumRow += rowMiss[i]; maxRow = std::max(maxRow, (int)rowMiss[i]); }
        bool okr = false;
        for (int r = lb; r <= RMAX && !okr; ++r) {
            int nr = r - S, nc = r - T;
            if (maxCol <= nr && maxRow <= nc && sumCol <= 6 * nr && sumRow <= 6 * nc && 6 * nr - sumCol <= nr * nc) okr = true;
        }
        if (!okr) return 4;
        // deficits with their feasible candidates
        for (int j = 0; j < T; ++j) {
            if (colMiss[j] == 0) continue;
            for (int v = 0; v < NV; ++v) {
                if (colRow[j][v] != -1) continue;
                Deficit D;
                D.isCol = true; D.idx = j; D.sym = v; D.nc = 0;
                if (S + 1 <= RMAX) {
                    for (int f = 1; f <= 5; ++f) {
                        Ty R = addE(cols[j], v, f);
                        if (findRow(R) >= 0) continue;            // cannot happen (it would already be linked)
                        if (isForbiddenRow(R)) continue;
                        Cand& c = D.c[D.nc];
                        int seen = adjRow(R, c.adj);
                        if (seen < 0) continue;                                           // [E]
                        if (T + (6 - seen) > RMAX - (fault == 2 ? 1 : 0)) continue;       // [C]
                        c.t = R;
                        c.mask = 0;
                        for (int u = 0; u < NV; ++u) if (c.adj[u] >= 0) c.mask |= 1ULL << c.adj[u];
                        ++D.nc;
                    }
                }
                if (D.nc == 0) return 5;
                defs.push_back(D);
            }
        }
        for (int i = 0; i < S; ++i) {
            if (rowMiss[i] == 0) continue;
            for (int u = 0; u < NV; ++u) {
                if (rowCol[i][u] != -1) continue;
                Deficit D;
                D.isCol = false; D.idx = i; D.sym = u; D.nc = 0;
                if (T + 1 <= RMAX) {
                    for (int d = 1; d <= 5; ++d) {
                        Ty K = addE(rows[i], u, -d);
                        if (findCol(K) >= 0) continue;
                        Cand& c = D.c[D.nc];
                        int seen = adjCol(K, c.adj);
                        if (seen < 0) continue;
                        if (S + (6 - seen) > RMAX - (fault == 2 ? 1 : 0)) continue;
                        c.t = K;
                        c.mask = 0;
                        for (int w = 0; w < NV; ++w) if (c.adj[w] >= 0) c.mask |= 1ULL << c.adj[w];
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
        ++nodes;
        std::vector<Deficit> defs;
        int v = evalFull(defs);
        if (v) { ++pruneCount[v]; return; }
        if (defs.empty()) {
            if (S == T) record();
            return;
        }
        // branch on the deficit with the fewest feasible candidates (any deficit gives a complete branching:
        // the server of the slot in a completion is one of the five candidates, and it is feasible)
        int best = 0;
        for (int k = 1; k < (int)defs.size(); ++k)
            if (defs[k].nc < defs[best].nc) best = k;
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
    for (int u = 0; u < NV; ++u)
        for (int v = u + 1; v < NV; ++v) { PAIRS[k][0] = u; PAIRS[k][1] = v; PAIRIDX[u][v] = PAIRIDX[v][u] = k; ++k; }
}
static std::vector<std::vector<int>> allDegreeVectors() {   // itertools.combinations_with_replacement(range(1,6), 6)
    std::vector<std::vector<int>> out;
    std::vector<int> d(NV, 1);
    while (true) {
        out.push_back(d);
        int i = NV - 1;
        while (i >= 0 && d[i] == 5) --i;
        if (i < 0) break;
        int x = d[i] + 1;
        for (int k = i; k < NV; ++k) d[k] = x;
    }
    return out;
}
struct Stats {
    uint64_t seeds = 0, nodes = 0, cases = 0, found = 0, wcases = 0, wseeds = 0;
};
// orbit representatives of the masks of popcount in [mmin, mmax] under Stab(d): (mask, orbit size)
static std::vector<std::pair<unsigned, unsigned>> orbitReps(const std::vector<int>& d, int mmin, int mmax) {
    std::vector<std::vector<int>> G;
    std::vector<int> perm = {0, 1, 2, 3, 4, 5};
    do {
        bool ok = true;
        for (int u = 0; u < NV; ++u)
            if (d[perm[u]] != d[u]) ok = false;
        if (ok) G.push_back(perm);
    } while (std::next_permutation(perm.begin(), perm.end()));
    // image of every pair index under every group element
    std::vector<std::vector<int>> img(G.size(), std::vector<int>(15));
    for (size_t g = 0; g < G.size(); ++g)
        for (int p = 0; p < 15; ++p) img[g][p] = PAIRIDX[G[g][PAIRS[p][0]]][G[g][PAIRS[p][1]]];
    std::vector<std::pair<unsigned, unsigned>> out;
    for (unsigned M = 0; M < (1u << 15); ++M) {
        int pc = __builtin_popcount(M);
        if (pc < mmin || pc > mmax) continue;
        bool minimal = true;
        std::vector<unsigned> images;
        for (size_t g = 0; g < G.size() && minimal; ++g) {
            unsigned im = 0;
            for (int p = 0; p < 15; ++p)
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
    for (int u = 0; u < NV; ++u) {
        K[u] = addE(R0, u, -d[u]);
        if (!E.tryAddCol(K[u])) fatal("root column conflict");
    }
    for (int p = 0; p < 15; ++p) {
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
    for (int p = 0; p < 15; ++p)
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
    for (int p = 0; p < 15; ++p)
        if (Mmask >> p & 1) {
            int u = PAIRS[p][0], v = PAIRS[p][1];
            E.forbiddenRows.push_back(addE(K[u], v, 6 - d[v]));
        }
    ++st.cases;
    ++st.seeds;
    size_t f0 = E.found.size();
    E.dfsFull();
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
    Rules rules = argOpt(argc, argv, "rules", msets ? "full" : "w3b") == "full" ? FULL : W3B;
    if (msets && rules != FULL) fatal("msets needs the full rules");
    int fault = std::atoi(argOpt(argc, argv, "fault", "0").c_str());
    int dlo = std::atoi(argOpt(argc, argv, "dlo", "0").c_str());
    int dhi = std::atoi(argOpt(argc, argv, "dhi", "210").c_str());
    int mmin = std::atoi(argOpt(argc, argv, "mmin", "0").c_str());
    int mmax = std::atoi(argOpt(argc, argv, "mmax", std::to_string(RMAX - 16).c_str()).c_str());
    mmax = std::min(mmax, RMAX - 16);
    auto ds = allDegreeVectors();
    dhi = std::min(dhi, (int)ds.size());
    int orbits = std::atoi(argOpt(argc, argv, "orbits", "0").c_str());
    struct Task { int di; unsigned M; unsigned w; };
    std::vector<Task> tasks;
    if (!orbits) {
        std::vector<unsigned> masks;
        for (unsigned M = 0; M < (1u << 15); ++M) {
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
    std::mutex mu;
    std::atomic<size_t> next{0};
    auto t0 = std::chrono::steady_clock::now();
    auto worker = [&]() {
        Engine E;
        E.RMAX = RMAX;
        E.fault = fault;
        std::vector<Stats> loc(ds.size());
        std::vector<uint64_t> locM(17, 0), locMn(17, 0), locMc(17, 0), locMw(17, 0), locMws(17, 0);
        while (true) {
            size_t k = next.fetch_add(1);
            if (k >= tasks.size()) break;
            const Task& tk = tasks[k];
            int d[NV];
            for (int u = 0; u < NV; ++u) d[u] = ds[tk.di][u];
            Stats st;
            if (msets) runMsetCase(E, d, tk.M, st);
            else runSeedCase(E, rules, d, tk.M, st);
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
    };
    std::vector<std::thread> pool;
    for (int t = 0; t < std::max(1, threads); ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();
    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    Stats tot;
    for (int di = dlo; di < dhi; ++di) {
        const Stats& s = perD[di];
        std::printf("D %d %d %d %d %d %d %d cases=%llu seeds=%llu nodes=%llu found=%llu\n", di, ds[di][0], ds[di][1], ds[di][2], ds[di][3],
                    ds[di][4], ds[di][5], (unsigned long long)s.cases, (unsigned long long)s.seeds, (unsigned long long)s.nodes,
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
        for (int r = 1; r <= 7; ++r) std::printf(" rule%d=%llu", r, (unsigned long long)pruneTot[r]);
        std::printf("\n");
    }
    std::printf("SUMMARY mode=%s rules=%s rmax=%d fault=%d orbits=%d dlo=%d dhi=%d mmin=%d mmax=%d cases=%llu seeds=%llu nodes=%llu wcases=%llu wseeds=%llu found_raw=%llu unique_raw=%zu threads=%d wall_s=%.2f\n",
                msets ? "msets" : "seeds", rules == FULL ? "full" : "w3b", RMAX, fault, orbits, dlo, dhi, mmin, mmax, (unsigned long long)tot.cases,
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
    std::string line;
    long lineno = 0;
    while (std::getline(std::cin, line)) {
        if (line.empty()) continue;
        std::istringstream in(line);
        int d[NV], m;
        for (int u = 0; u < NV; ++u) in >> d[u];
        in >> m;
        std::vector<std::pair<int, int>> M(m);
        unsigned mask = 0;
        for (int k = 0; k < m; ++k) {
            in >> M[k].first >> M[k].second;
            for (int p = 0; p < 15; ++p)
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

// explicit states.  Commands: RMAX n | RULES w3b|full | FAULT k | RESET | R b r0..r5 | C b r0..r5 | F b r0..r5 | EVAL | GO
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
        else if (cmd == "RESET") { E.reset(); E.found.clear(); valid = true; }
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
            int rowD[MAXN], rowS0[MAXN], colD[MAXN], colS0[MAXN];
            int v = E.evalFull(defs, rowD, rowS0, colD, colS0);
            std::printf("EVAL verdict=%d S=%d T=%d\n", v, E.S, E.T);
            for (int i = 0; i < E.S; ++i) {
                std::printf("ROW %s miss=%d D=%d s0=%d cols", tyStr(E.rows[i]).c_str(), E.rowMiss[i], v == 1 ? -1 : rowD[i], v == 1 ? -1 : rowS0[i]);
                for (int u = 0; u < NV; ++u) std::printf(" %d", (int)E.rowCol[i][u]);
                std::printf("\n");
            }
            for (int j = 0; j < E.T; ++j) {
                std::printf("COL %s miss=%d D=%d s0=%d rows", tyStr(E.cols[j]).c_str(), E.colMiss[j], v == 1 ? -1 : colD[j], v == 1 ? -1 : colS0[j]);
                for (int u = 0; u < NV; ++u) std::printf(" %d", (int)E.colRow[j][u]);
                std::printf("\n");
            }
            if (v == 0 || v == 6 || v == 7)
                for (const auto& D : defs) {
                    std::printf("DEF %s %d %d nc=%d", D.isCol ? "col" : "row", D.idx, D.sym, D.nc);
                    for (int k = 0; k < D.nc; ++k) std::printf(" | %s", tyStr(D.c[k].t).c_str());
                    std::printf("\n");
                }
            std::printf("ENDEVAL\n");
        } else if (cmd == "GO") {
            E.found.clear();
            E.nodes = 0;
            for (int r = 0; r < 16; ++r) E.pruneCount[r] = 0;
            if (valid) E.run(rules);
            else E.nodes = 1;
            std::set<std::string> uniq(E.found.begin(), E.found.end());
            std::printf("RESULT nodes=%llu found=%zu unique=%zu valid=%d\n", (unsigned long long)E.nodes, E.found.size(), uniq.size(), valid ? 1 : 0);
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

int main(int argc, char** argv) {
    initPat();
    initPairs();
    if (argc < 2) {
        std::fprintf(stderr, "usage: gd_enum_rf seeds|msets RMAX THREADS [--rules=] [--fault=] [--orbits=1] [--dlo= --dhi=] [--mmin= --mmax=]\n"
                             "       gd_enum_rf seedlist RMAX w3b|full [--fault=] < seeds\n       gd_enum_rf state < commands\n       gd_enum_rf symtest < pairs\n");
        return 2;
    }
    std::string mode = argv[1];
    if (mode == "seeds" && argc >= 4) return modeEnumerate(argc, argv, false);
    if (mode == "msets" && argc >= 4) return modeEnumerate(argc, argv, true);
    if (mode == "seedlist" && argc >= 4) return modeSeedList(argc, argv);
    if (mode == "state") return modeState(argc, argv);
    if (mode == "symtest") return modeSymTest();
    std::fprintf(stderr, "bad arguments\n");
    return 2;
}
