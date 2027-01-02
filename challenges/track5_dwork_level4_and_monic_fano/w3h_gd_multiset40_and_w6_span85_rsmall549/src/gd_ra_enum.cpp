// gd_ra_enum.cpp : generic completion search for REPEAT-ALLOWING type configurations (Wave 3g, Task 1a).
//
// TYPES.  Gamma = Z^6 / L_0, an element is (b, rho), b the degree, rho the character normalised by rho_0 = 0
// (lib/gdtypes.py).  A power cell of symbol u and degree d in [1,5] between a row R and a column K: R - K = d e_u.
// The u-line of T is T + Z e_u; the degree is a coordinate on it.
//
// RA-CONFIGURATIONS.  A pair of finite sets (rows, columns) such that on every line of every active symbol the rows
// r_1 < .. < r_k and the columns c_1 < .. < c_k are equal in number and 1 <= r_i - c_i <= 5 (the axis condition
// (N1) of lib/gdrep.py: the restriction of a reduced graded factorisation to a coordinate axis is a sum of rank-one
// factorisations (x^e, x^(6-e))).  Multiplicity-free here: the sets have no repeated type.  No assumption on
// repeats: a row may have several power columns of one symbol.
//
// SEARCH.  A state is a pair of sets with two sets of forbidden types (rows, columns).  At a node:
//   [S]  #rows <= RMAX, #columns <= RMAX;
//   [L]  level rule for RA-configurations (Theorem 28 of Wave 3g = Theorem 18 of Wave 3f, whose proof does not use
//        repeat-freeness): for every pair {z, w}, w active, the numbers m_lam = max(#rows, #columns of level lam),
//        lev = rho_w - rho_z, must be dominated by parts p_lam of the a priori rank set S_k (k = number of active
//        symbols other than z, w), with sum <= RMAX and 2 max <= sum;   (--levels=0 switches it off)
//   [N]  nested level rule (--nested=1, default; six active symbols only).  For a set Z of j = 3, 4, 5 symbols the
//        generators with the same differences (rho_x - rho_y), x, y in Z, form a CLASS; a power cell of a symbol
//        outside Z keeps the class, so (Theorem 28 applied j - 1 times) every class is an RA-configuration in the
//        6 - j symbols outside Z, and its rank lies in the a priori rank set S_(6-j).  Hence
//        sum over the classes of minpart_(6-j)(max(#rows, #columns of the class)) <= RMAX;
//   [H]  Hall test on every line: the rows of the line must be matchable injectively into the present columns
//        (greedy matching of the sorted rows to the smallest free column in [r-5, r-1]), and the columns into the
//        present rows.  If the greedy matching of the rows fails at the row r_j, let r_i be the first row of the
//        block of consecutively matched rows ending at r_j (the maximal run of rows such that all columns in
//        [r_i - 5, r_j - 1] are used by the rows r_i .. r_(j-1)); the rows r_i .. r_j have fewer present columns
//        in the union [r_i - 5, r_j - 1] of their windows than they are, so EVERY completion contains a new column
//        at one of the free positions of that interval.  These positions (minus the forbidden ones) are the
//        candidates of the violation; no candidate: prune.  Symmetrically for columns (windows [c+1, c+5]).
//   The node branches on the violation with the fewest candidates; in the branch of the j-th candidate the first
//   j-1 candidates are forbidden (so every completion is reached exactly once).  A state without violation is an
//   RA-configuration (injective matchings both ways give a perfect matching); it is reported and not extended
//   (a proper superset has larger rank).
//   LOCK z w l : no generator of level l of the pair (z, w) may be added (seeded mode, as in Wave 3f).
//
// INPUT (file): blocks
//   SEED id RMAX r NSYM n [LEVELS 0|1] [LOCK z w l]
//   R b r0 r1 r2 r3 r4 r5          (row)          C b r0 .. r5   (column)
//   XR b r0 .. r5 (forbidden row)  XC b r0 .. r5  (forbidden column)
//   END
// OUTPUT: RESULT id=.. rmax=.. nodes=.. found=.. capped=..   and one line  SEEDCFG id CFG r R .. C ..  per solution.
// Usage: gd_ra_enum FILE THREADS [--levels=0|1] [--nested=0|1] [--maxnodes=N] [--fault=K]
//   --fault=1: only the lowest free position of a row violation is tried (wrong rule: loses completions);
//   --fault=2: doubling bound strict (2 max < sum);
//   --fault=4: the nested rule uses the rank set of one symbol too many (wrong rule).
//
// Build: g++ -O2 -std=c++17 -pthread src/gd_ra_enum.cpp -o .build_cache/gd_ra_enum

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static const int NV = 6;
static const int M = 7776;
static const int OFF = 96;
static const int NB = 192;
static int TAB[NV][6][M];
static int RHO[M][NV];
static int FAULT = 0;
static uint64_t MAXNODES = 0;
static int GLEVELS = 1;
static int GNESTED = 1;

static int code_of(const int *rho) {
    int c = 0;
    for (int i = 1; i < NV; i++) c = c * 6 + (((rho[i] - rho[0]) % 6) + 6) % 6;
    return c;
}
static void init_tables() {
    for (int c = 0; c < M; c++) {
        int x = c;
        RHO[c][0] = 0;
        for (int i = NV - 1; i >= 1; i--) { RHO[c][i] = x % 6; x /= 6; }
    }
    for (int c = 0; c < M; c++)
        for (int u = 0; u < NV; u++)
            for (int k = 0; k < 6; k++) {
                int r[NV];
                for (int i = 0; i < NV; i++) r[i] = RHO[c][i];
                r[u] += k;
                TAB[u][k][c] = code_of(r);
            }
}
static inline int tadd(int t, int u, int d) {
    int c = t % M;
    return t - c + d * M + TAB[u][((d % 6) + 6) % 6][c];
}
static inline int tdeg(int t) { return t / M - OFF; }
static inline int tlev(int t, int z, int w) { int c = t % M; return ((RHO[c][w] - RHO[c][z]) % 6 + 6) % 6; }
static int make_type(int b, const int *rho) { return (b + OFF) * M + code_of(rho); }

// a priori rank sets S_k up to 64
static bool INS[8][65];
static void init_ranksets() {
    memset(INS, 0, sizeof(INS));
    for (int r = 1; r <= 64; r++) INS[1][r] = true;
    for (int n = 2; n <= 5; n++)
        for (int r = 1; r <= 64; r++) {
            // r = sum of 2..6 parts from S_(n-1), each <= r/2 : DFS
            bool ok = false;
            std::vector<int> parts;
            for (int p = 1; 2 * p <= r; p++) if (INS[n - 1][p]) parts.push_back(p);
            // subset-sum with at most 6 parts (repetition allowed), at least 2 parts
            std::vector<std::vector<char>> reach(7, std::vector<char>(r + 1, 0));
            reach[0][0] = 1;
            for (int cnt = 1; cnt <= 6; cnt++)
                for (int tot = 0; tot <= r; tot++)
                    if (reach[cnt - 1][tot])
                        for (int p : parts) if (tot + p <= r) reach[cnt][tot + p] = 1;
            for (int cnt = 2; cnt <= 6; cnt++) if (reach[cnt][r]) ok = true;
            INS[n][r] = ok;
        }
}
static int minpart(int k, int m) {
    if (k <= 0) return m;      // no symbols left: generators alone (does not occur for NS >= 2 with both active when NS = 2: k = 0)
    for (int p = m; p <= 64; p++) if (INS[k > 5 ? 5 : k][p]) return p;
    return 1000;
}
// exists parts p_i >= ms[i] in S_k, further levels allowed up to 6 in total, sum <= rmax, 2 max <= sum (strict if fault 2)
static bool level_feasible(int k, int rmax, std::vector<int> ms) {
    std::sort(ms.begin(), ms.end(), std::greater<int>());
    int n = (int)ms.size();
    if (n == 0) return true;
    if (k <= 0) {
        // levels are single generators classes without active symbol: any positive sizes; only the doubling bound
        int tot = 0, mx = 0;
        for (int m : ms) { tot += m; mx = std::max(mx, m); }
        if (tot > rmax) return false;
        // raise other levels / add levels freely up to rmax
        int room = rmax - tot;
        return 2 * mx <= tot + room - 0 && (n >= 2 || true) && (2 * mx <= rmax);
    }
    int kk = k > 5 ? 5 : k;
    // minimal parts
    std::vector<int> p(n);
    int tot = 0;
    for (int i = 0; i < n; i++) { p[i] = minpart(kk, ms[i]); tot += p[i]; }
    if (tot > rmax) return false;
    // brute force over raising parts: small search
    std::vector<int> allowed;
    for (int q = 1; q <= rmax; q++) if (INS[kk][q]) allowed.push_back(q);
    // recursion over the n given levels, then up to 6 - n extra levels
    struct Rec {
        const std::vector<int> &ms, &allowed; int rmax, n;
        bool strict;
        bool extra(int left, int tot, int mx, size_t start) {
            if (strict ? (2 * mx < tot) : (2 * mx <= tot)) return true;
            if (left == 0) return false;
            for (size_t i = start; i < allowed.size(); i++) {
                int q = allowed[i];
                if (tot + q > rmax) break;
                if (extra(left - 1, tot + q, std::max(mx, q), i)) return true;
            }
            return false;
        }
        bool go(int i, int tot, int mx) {
            if (tot > rmax) return false;
            if (i == n) return extra(6 - n, tot, mx, 0);
            for (int q : allowed) {
                if (q < ms[i]) continue;
                if (tot + q > rmax) break;
                if (go(i + 1, tot + q, std::max(mx, q))) return true;
            }
            return false;
        }
    } R{ms, allowed, rmax, n, FAULT == 2};
    return R.go(0, 0, 0);
}

struct Seed {
    std::string id;
    int rmax = 32, ns = 6, levels = -1;
    int lockz = -1, lockw = -1, lockl = -1;
    std::vector<int> rows, cols, xr, xc;
};

struct Searcher {
    int rmax, ns, levels;
    int lockz, lockw, lockl;
    std::vector<uint8_t> isR, isC, fR, fC;
    std::vector<int> rows, cols;
    uint64_t nodes = 0;
    bool capped = false;
    std::vector<std::string> out;
    std::map<std::pair<int, std::vector<int>>, bool> memo;

    Searcher() : isR(NB * M, 0), isC(NB * M, 0), fR(NB * M, 0), fC(NB * M, 0) {}

    // nested level rule [N]
    bool nested_ok() {
        if (ns != NV) return true;
        int Z[5];
        for (int mask = 0; mask < 64; mask++) {
            int j = __builtin_popcount(mask);
            if (j < 3 || j > 5) continue;
            int n = 0;
            for (int x = 0; x < NV; x++) if (mask >> x & 1) Z[n++] = x;
            int k = NV - j;
            if (FAULT == 4) k = k + 1;                  // planted fault: rank set of one symbol too many
            // class keys
            int keys[128], cnt = 0;
            int kr[64], kc[64];
            int nr = 0, nc = 0;
            for (int t : rows) { int c = t % M, key = 0; for (int i = 1; i < j; i++) key = key * 6 + ((RHO[c][Z[i]] - RHO[c][Z[0]]) % 6 + 6) % 6; kr[nr++] = key; }
            for (int t : cols) { int c = t % M, key = 0; for (int i = 1; i < j; i++) key = key * 6 + ((RHO[c][Z[i]] - RHO[c][Z[0]]) % 6 + 6) % 6; kc[nc++] = key; }
            std::sort(kr, kr + nr);
            std::sort(kc, kc + nc);
            int a = 0, b = 0, total = 0;
            (void)keys; (void)cnt;
            while (a < nr || b < nc) {
                int key;
                if (b >= nc || (a < nr && kr[a] <= kc[b])) key = kr[a]; else key = kc[b];
                int ra = 0, cb = 0;
                while (a < nr && kr[a] == key) { a++; ra++; }
                while (b < nc && kc[b] == key) { b++; cb++; }
                total += minpart(k, std::max(ra, cb));
                if (total > rmax) return false;
            }
        }
        return true;
    }

    bool levels_ok() {
        for (int w = 0; w < ns; w++)
            for (int z = 0; z < NV; z++) {
                if (z == w) continue;
                if (z < ns && z > w) continue;            // unordered active pairs once
                if (z >= ns && z != ns) continue;         // one inactive symbol is enough (all give the same function)
                int k = (z < ns) ? ns - 2 : ns - 1;
                if (k < 1) continue;
                int cr[6] = {0}, cc[6] = {0};
                for (int t : rows) cr[tlev(t, z, w)]++;
                for (int t : cols) cc[tlev(t, z, w)]++;
                std::vector<int> ms;
                for (int l = 0; l < 6; l++) { int m = std::max(cr[l], cc[l]); if (m) ms.push_back(m); }
                std::sort(ms.begin(), ms.end(), std::greater<int>());
                auto key = std::make_pair(k, ms);
                auto it = memo.find(key);
                bool ok;
                if (it == memo.end()) { ok = level_feasible(k, rmax, ms); memo[key] = ok; } else ok = it->second;
                if (!ok) return false;
            }
        return true;
    }

    // a violation: kind 0 = need a new column, 1 = need a new row; candidates (types)
    struct Viol { int kind; std::vector<int> cand; };

    // examine the u-line through t; returns false if a violation without candidates (prune); appends violations
    bool check_line(int t, int u, std::vector<Viol> &viols) {
        int base = tadd(t, u, -tdeg(t));            // element of degree 0 of the line
        // collect positions
        int rp[64], cp[64], nr = 0, nc = 0;
        for (int x : rows) if (tadd(x, u, -tdeg(x)) == base) rp[nr++] = tdeg(x);
        for (int x : cols) if (tadd(x, u, -tdeg(x)) == base) cp[nc++] = tdeg(x);
        std::sort(rp, rp + nr);
        std::sort(cp, cp + nc);
        // rows into columns: greedy
        {
            bool used[64] = {false};
            int blockstart = 0;      // index of the first row of the current block
            for (int j = 0; j < nr; j++) {
                int r = rp[j];
                int pick = -1;
                for (int i = 0; i < nc; i++) if (!used[i] && cp[i] >= r - 5 && cp[i] <= r - 1) { pick = i; break; }
                if (pick >= 0) {
                    used[pick] = true;
                    // a free column left behind (below r - 5 or unused inside earlier windows) does not matter; the
                    // block restarts when no column usable by later rows was left unused ... keep the simple safe block:
                    continue;
                }
                // failure at row j: find the block r_i .. r_j : smallest i such that every column in
                // [r_i - 5, r_j - 1] is used and rows i..j-1 are exactly their users.  Safe choice: grow the interval
                // downwards until it is closed: start with lo = r_j - 5; any used column in [lo, r_j - 1] belongs to a
                // row r_i >= cp+1; include the windows of all rows matched to columns in the interval.
                int lo = r - 5, hi = r - 1;
                bool changed = true;
                std::vector<int> inrows;
                inrows.push_back(j);
                std::vector<char> rin(nr, 0);
                rin[j] = 1;
                // we need the matching partner of each used column: recompute greedy with recording
                int partner[64];
                for (int i = 0; i < nc; i++) partner[i] = -1;
                {
                    bool used2[64] = {false};
                    for (int jj = 0; jj < j; jj++) {
                        int rr = rp[jj];
                        for (int i = 0; i < nc; i++) if (!used2[i] && cp[i] >= rr - 5 && cp[i] <= rr - 1) { used2[i] = true; partner[i] = jj; break; }
                    }
                }
                while (changed) {
                    changed = false;
                    for (int i = 0; i < nc; i++) {
                        if (cp[i] >= lo && cp[i] <= hi && partner[i] >= 0 && !rin[partner[i]]) {
                            rin[partner[i]] = 1;
                            int rr = rp[partner[i]];
                            if (rr - 5 < lo) { lo = rr - 5; }
                            if (rr - 1 > hi) { hi = rr - 1; }
                            changed = true;
                        }
                    }
                }
                // the rows in rin have all their windows inside [lo, hi], and every present column of [lo, hi] is
                // matched to one of them except none is free (a free column in the window of row j would have been
                // picked; a free column in the window of another row of the set could be exchanged: handle by adding
                // all free positions of [lo, hi] as candidates, which is always a valid (superset) branching set)
                Viol v;
                v.kind = 0;
                for (int pos = lo; pos <= hi; pos++) {
                    int c = tadd(base, u, pos);
                    if (isC[c] || fC[c]) continue;
                    if (lockz >= 0 && tlev(c, lockz, lockw) == lockl) continue;
                    v.cand.push_back(c);
                    if (FAULT == 1) break;                   // planted fault: only the lowest free position is tried
                }
                if ((int)cols.size() >= rmax) v.cand.clear();
                if (v.cand.empty()) return false;
                viols.push_back(v);
                break;      // one violation per line and direction is enough
            }
            (void)blockstart;
        }
        // columns into rows: greedy from the top (largest column first takes the largest free row in [c+1, c+5])
        {
            bool used[64] = {false};
            for (int j = nc - 1; j >= 0; j--) {
                int c0 = cp[j];
                int pick = -1;
                for (int i = nr - 1; i >= 0; i--) if (!used[i] && rp[i] >= c0 + 1 && rp[i] <= c0 + 5) { pick = i; break; }
                if (pick >= 0) { used[pick] = true; continue; }
                int partner[64];
                for (int i = 0; i < nr; i++) partner[i] = -1;
                {
                    bool used2[64] = {false};
                    for (int jj = nc - 1; jj > j; jj--) {
                        int cc0 = cp[jj];
                        for (int i = nr - 1; i >= 0; i--) if (!used2[i] && rp[i] >= cc0 + 1 && rp[i] <= cc0 + 5) { used2[i] = true; partner[i] = jj; break; }
                    }
                }
                int lo = c0 + 1, hi = c0 + 5;
                std::vector<char> cin(nc, 0);
                cin[j] = 1;
                bool changed = true;
                while (changed) {
                    changed = false;
                    for (int i = 0; i < nr; i++) {
                        if (rp[i] >= lo && rp[i] <= hi && partner[i] >= 0 && !cin[partner[i]]) {
                            cin[partner[i]] = 1;
                            int cc0 = cp[partner[i]];
                            if (cc0 + 1 < lo) lo = cc0 + 1;
                            if (cc0 + 5 > hi) hi = cc0 + 5;
                            changed = true;
                        }
                    }
                }
                Viol v;
                v.kind = 1;
                for (int pos = lo; pos <= hi; pos++) {
                    int r = tadd(base, u, pos);
                    if (isR[r] || fR[r]) continue;
                    if (lockz >= 0 && tlev(r, lockz, lockw) == lockl) continue;
                    v.cand.push_back(r);
                }
                if ((int)rows.size() >= rmax) v.cand.clear();
                if (v.cand.empty()) return false;
                viols.push_back(v);
                break;
            }
        }
        return true;
    }

    void report() {
        std::ostringstream os;
        std::vector<int> r = rows, c = cols;
        std::sort(r.begin(), r.end());
        std::sort(c.begin(), c.end());
        os << "CFG " << r.size();
        for (int t : r) { os << " R " << tdeg(t); for (int i = 0; i < NV; i++) os << " " << RHO[t % M][i]; }
        for (int t : c) { os << " C " << tdeg(t); for (int i = 0; i < NV; i++) os << " " << RHO[t % M][i]; }
        out.push_back(os.str());
    }

    void dfs() {
        nodes++;
        if (MAXNODES && nodes > MAXNODES) { capped = true; return; }
        if ((int)rows.size() > rmax || (int)cols.size() > rmax) return;
        if (levels && !levels_ok()) return;
        if (levels && GNESTED && !nested_ok()) return;
        std::vector<Viol> viols;
        // every line through every generator (lines are visited several times; cheap)
        std::vector<std::pair<int, int>> seen;
        auto visit = [&](int t) -> bool {
            for (int u = 0; u < ns; u++) {
                int base = tadd(t, u, -tdeg(t));
                bool dup = false;
                for (auto &pr : seen) if (pr.first == u && pr.second == base) { dup = true; break; }
                if (dup) continue;
                seen.push_back({u, base});
                if (!check_line(t, u, viols)) return false;
            }
            return true;
        };
        for (int t : rows) if (!visit(t)) return;
        for (int t : cols) if (!visit(t)) return;
        if (viols.empty()) {
            if (rows.size() == cols.size()) report();
            return;
        }
        size_t best = 0;
        for (size_t i = 1; i < viols.size(); i++) if (viols[i].cand.size() < viols[best].cand.size()) best = i;
        Viol v = viols[best];
        std::vector<int> forbidden_here;
        for (int c : v.cand) {
            if (v.kind == 0) {
                isC[c] = 1; cols.push_back(c);
                dfs();
                cols.pop_back(); isC[c] = 0;
                fC[c] = 1;
            } else {
                isR[c] = 1; rows.push_back(c);
                dfs();
                rows.pop_back(); isR[c] = 0;
                fR[c] = 1;
            }
            forbidden_here.push_back(c);
            if (capped) break;
        }
        for (int c : forbidden_here) { if (v.kind == 0) fC[c] = 0; else fR[c] = 0; }
    }

    void run(const Seed &s) {
        rmax = s.rmax; ns = s.ns; levels = (s.levels >= 0 ? s.levels : GLEVELS);
        lockz = s.lockz; lockw = s.lockw; lockl = s.lockl;
        rows = s.rows; cols = s.cols;
        for (int t : rows) isR[t] = 1;
        for (int t : cols) isC[t] = 1;
        for (int t : s.xr) fR[t] = 1;
        for (int t : s.xc) fC[t] = 1;
        nodes = 0; capped = false; out.clear(); memo.clear();
        dfs();
        for (int t : s.rows) isR[t] = 0;
        for (int t : s.cols) isC[t] = 0;
        for (int t : s.xr) fR[t] = 0;
        for (int t : s.xc) fC[t] = 0;
    }
};

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: gd_ra_enum FILE THREADS [--levels=0|1] [--maxnodes=N] [--fault=K]\n"); return 2; }
    init_tables();
    init_ranksets();
    int threads = atoi(argv[2]);
    for (int i = 3; i < argc; i++) {
        std::string a = argv[i];
        if (a.rfind("--levels=", 0) == 0) GLEVELS = atoi(a.c_str() + 9);
        else if (a.rfind("--maxnodes=", 0) == 0) MAXNODES = strtoull(a.c_str() + 11, nullptr, 10);
        else if (a.rfind("--nested=", 0) == 0) GNESTED = atoi(a.c_str() + 9);
        else if (a.rfind("--fault=", 0) == 0) FAULT = atoi(a.c_str() + 8);
    }
    if (std::string(argv[1]) == "ranksets") {
        for (int n = 1; n <= 5; n++) { printf("S_%d:", n); for (int r = 1; r <= 40; r++) if (INS[n][r]) printf(" %d", r); printf("\n"); }
        return 0;
    }
    std::ifstream in(argv[1]);
    if (!in) { fprintf(stderr, "cannot open %s\n", argv[1]); return 2; }
    std::vector<Seed> seeds;
    std::string line;
    Seed cur;
    bool open = false;
    while (std::getline(in, line)) {
        std::istringstream is(line);
        std::string tok;
        if (!(is >> tok)) continue;
        if (tok == "SEED") {
            cur = Seed();
            is >> cur.id;
            std::string k;
            while (is >> k) {
                if (k == "RMAX") is >> cur.rmax;
                else if (k == "NSYM") is >> cur.ns;
                else if (k == "LEVELS") is >> cur.levels;
                else if (k == "LOCK") is >> cur.lockz >> cur.lockw >> cur.lockl;
            }
            open = true;
        } else if (tok == "END") {
            if (open) seeds.push_back(cur);
            open = false;
        } else if (tok == "R" || tok == "C" || tok == "XR" || tok == "XC") {
            int b, rho[NV];
            is >> b;
            for (int i = 0; i < NV; i++) is >> rho[i];
            int t = make_type(b, rho);
            if (tok == "R") cur.rows.push_back(t);
            else if (tok == "C") cur.cols.push_back(t);
            else if (tok == "XR") cur.xr.push_back(t);
            else cur.xc.push_back(t);
        }
    }
    std::atomic<size_t> next(0);
    std::mutex mu;
    uint64_t total_nodes = 0, total_found = 0, total_capped = 0;
    auto worker = [&]() {
        Searcher S;
        while (true) {
            size_t i = next.fetch_add(1);
            if (i >= seeds.size()) break;
            S.run(seeds[i]);
            std::lock_guard<std::mutex> lk(mu);
            printf("RESULT id=%s rmax=%d nsym=%d nodes=%llu found=%zu capped=%d\n", seeds[i].id.c_str(), seeds[i].rmax, seeds[i].ns,
                   (unsigned long long)S.nodes, S.out.size(), S.capped ? 1 : 0);
            for (auto &c : S.out) printf("SEEDCFG %s %s\n", seeds[i].id.c_str(), c.c_str());
            fflush(stdout);
            total_nodes += S.nodes; total_found += S.out.size(); total_capped += S.capped ? 1 : 0;
        }
    };
    std::vector<std::thread> th;
    for (int i = 0; i < std::max(1, threads); i++) th.emplace_back(worker);
    for (auto &t : th) t.join();
    printf("SUMMARY seeds=%zu nodes=%llu found=%llu capped=%llu levels=%d nested=%d fault=%d\n", seeds.size(), (unsigned long long)total_nodes,
           (unsigned long long)total_found, (unsigned long long)total_capped, GLEVELS, GNESTED, FAULT);
    return 0;
}
