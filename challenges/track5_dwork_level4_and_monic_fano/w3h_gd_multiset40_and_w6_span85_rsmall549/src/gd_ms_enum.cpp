// gd_ms_enum.cpp : generic completion search for repeat-allowing type configurations with MULTIPLICITIES
// (Wave 3h, Task 1).  Extends src/gd_ra_enum.cpp (Wave 3g) from sets to multisets of types.
//
// TYPES.  Gamma = Z^6 / L_0, an element is (b, rho), b the degree, rho the character normalised by rho_0 = 0
// (lib/gdtypes.py).  A power cell of symbol u and degree d in [1,5] between a row R and a column K: R - K = d e_u.
// The u-line of T is T + Z e_u; the degree is a coordinate on it.
//
// MULTISET RA-CONFIGURATIONS.  A pair of finite multisets (rows, columns), every type with multiplicity at most
// MAXMULT (option --maxmult, default 2; --maxmult=1 is the set case of Wave 3g and reproduces gd_ra_enum exactly),
// such that on every line of every active symbol the rows r_1 <= .. <= r_k and the columns c_1 <= .. <= c_k, listed
// WITH multiplicity, are equal in number and 1 <= r_i - c_i <= 5 (axis condition (N1) of lib/gdrep.py, which holds
// for multisets: the restriction of a reduced graded factorisation to a coordinate axis is a direct sum of rank-one
// factorisations (x^e, x^(6-e)), and graded base changes keep the multisets of generator degrees).
//
// SEARCH.  A state is a pair of multisets (counts per type) with two sets of FROZEN types (rows, columns: no further
// copy may be added).  At a node:
//   [S]  #rows <= RMAX, #columns <= RMAX (with multiplicity);
//   [L]  level rule (Theorem 28 of Wave 3g, valid with multiplicities): for every pair {z, w}, w active, the numbers
//        m_lam = max(#rows, #columns of level lam), lev = rho_w - rho_z, must be dominated by parts p_lam of the a
//        priori rank set S_k (k = number of active symbols other than z, w), sum <= RMAX, 2 max <= sum;
//   [N]  nested level rule (six active symbols): for every set Z of j = 3, 4, 5 symbols the generators with the same
//        differences rho_x - rho_y (x, y in Z) form a class which is an RA-configuration in the 6 - j symbols outside
//        Z; sum over the classes of minpart_(6-j)(max(#rows, #columns)) <= RMAX;
//   [D]  (--dbl=1, default) floors of Corollary 28b of Wave 3g: an RA-configuration in k <= 5 symbols that contains a
//        type of multiplicity two, or a repeat INSIDE its symbols (a row with two power columns of one of its
//        symbols, counted with multiplicity, or dually), has rank >= 2^k.  Applied to every level of [L] (k = 4 when
//        six symbols are active) and to every class of [N] (k = 6 - j): the part of such a level or class is at
//        least 2^k.  Repeats and multiplicities only grow along the search, so the floor is valid for every
//        completion of the state;
//   [R]  (--norepeat=1) in-class mode: a row with two power columns of one symbol (with multiplicity), or a column
//        with two power rows, is pruned; with --maxmult=1 the reported configurations are exactly the complete,
//        repeat-free, multiplicity-free configurations ("in class");
//   [G2] (--gbound=2, default) slot bound: every unmatched column copy needs a new row on its line; a new row type R
//        serves the unmatched columns K with R - K = f e_v (f in [1,5]), at most one per symbol; with m the largest
//        number of symbols in which an admissible new row type serves an unmatched column, at least
//        ceil(#unmatched column copies / m) new rows are needed (and dually); #rows + that > RMAX prunes;
//   [G]  (--gbound=1) global deficiency bound: on every line the greedy matching is a maximum matching; a new
//        row lies on exactly one u-line for each symbol u and raises the matching size of that line by at most one,
//        so the completion needs at least max_u (sum over the u-lines of #columns - #matched) further rows, and
//        dually; #rows + that number > RMAX prunes (fault 16: the bound is made one too strong);
//   [H]  Hall test on every line, with multiplicity: the rows of the line must be matchable injectively into the
//        present column copies (greedy matching of the sorted rows to the smallest free copy in [r-5, r-1]) and the
//        columns into the present row copies.  If the matching of the rows fails at r_j, the block of rows whose
//        windows are exhausted gives an interval [lo, hi] of positions such that EVERY completion contains a new
//        column copy at one of these positions; the candidates are the positions with count < MAXMULT that are not
//        frozen.  No candidate: prune.  Dually for columns.
//   The node branches on the violation with the fewest candidates; in the branch of the j-th candidate the first
//   j-1 candidates are frozen (so every completion is reached exactly once).  A state without violation is a
//   multiset RA-configuration; it is reported and not extended (a proper superset has larger rank; supersets are
//   reached from superset seeds, gd_ms_seeds.py).
//   LOCK z w l : no generator of level l of the pair (z, w) may be added (seeded mode).
//
// INPUT (file): blocks
//   SEED id RMAX r NSYM n [LEVELS 0|1] [LOCK z w l]
//   R b r0 r1 r2 r3 r4 r5          (row; a repeated line = multiplicity)      C b r0 .. r5   (column)
//   XR b r0 .. r5 (frozen row type)  XC b r0 .. r5 (frozen column type)
//   END
// OUTPUT: RESULT id=.. rmax=.. nodes=.. found=.. capped=..   and one line  SEEDCFG id CFG r R .. C ..  per solution
// (a type of multiplicity two is printed twice).
// Usage: gd_ms_enum FILE THREADS [--maxmult=K] [--norepeat=0|1] [--dbl=0|1] [--levels=0|1] [--nested=0|1]
//                   [--maxnodes=N] [--fault=K] [--expand=D]
//   --expand=D: instead of searching below branching depth D, print every open state at depth D as a SEED block
//   (rows and columns with multiplicity, frozen types as XR/XC lines); together with the SEEDCFG lines printed above
//   depth D this is an exact split of the search (for load balancing of heavy seeds).
//   --fault=1: only the lowest free position of a row violation is tried (wrong rule: loses completions);
//   --fault=2: doubling bound strict (2 max < sum);
//   --fault=4: the nested rule uses the rank set of one symbol too many (wrong rule);
//   --fault=8: the floors of [D] are 2^(k+1) instead of 2^k (too strong: loses the doubled biplane);
//   --fault=16: the deficiency bound [G] prunes one unit too early (too strong).
//
// Build: g++ -std=c++20 -O3 -pthread src/gd_ms_enum.cpp -o .build_cache/gd_ms_enum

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
static int MAXMULT = 2;
static int NOREPEAT = 0;
static int DBL = 1;
static int EXPAND = -1;
static int GBOUND = 2;            // --gbound=1: global deficiency bound [G]            // --expand=D: emit the open states at branching depth D as seeds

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
            bool ok = false;
            std::vector<int> parts;
            for (int p = 1; 2 * p <= r; p++) if (INS[n - 1][p]) parts.push_back(p);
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
    if (k <= 0) return m;
    for (int p = m; p <= 64; p++) if (INS[k > 5 ? 5 : k][p]) return p;
    return 1000;
}
static int floor_pow(int k) {            // the floor 2^k of Corollary 28b (fault 8: one power too many)
    int e = k + (FAULT == 8 ? 1 : 0);
    return 1 << e;
}
// exists parts p_i >= qs[i] in S_k (qs = lower bounds), further levels allowed up to 6 in total, sum <= rmax,
// 2 max <= sum (strict if fault 2)
static bool level_feasible(int k, int rmax, std::vector<int> qs) {
    std::sort(qs.begin(), qs.end(), std::greater<int>());
    int n = (int)qs.size();
    if (n == 0) return true;
    if (k <= 0) {
        int tot = 0, mx = 0;
        for (int m : qs) { tot += m; mx = std::max(mx, m); }
        if (tot > rmax) return false;
        return 2 * mx <= rmax;
    }
    int kk = k > 5 ? 5 : k;
    int tot = 0;
    for (int i = 0; i < n; i++) tot += minpart(kk, qs[i]);
    if (tot > rmax) return false;
    std::vector<int> allowed;
    for (int q = 1; q <= rmax; q++) if (INS[kk][q]) allowed.push_back(q);
    struct Rec {
        const std::vector<int> &qs, &allowed; int rmax, n;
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
                if (q < qs[i]) continue;
                if (tot + q > rmax) break;
                if (go(i + 1, tot + q, std::max(mx, q))) return true;
            }
            return false;
        }
    } R{qs, allowed, rmax, n, FAULT == 2};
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
    std::vector<uint8_t> cntR, cntC, fR, fC;
    std::vector<int> rows, cols;          // one entry per copy
    uint64_t nodes = 0;
    bool capped = false;
    std::vector<std::string> out;
    std::map<std::pair<int, std::vector<int>>, bool> memo;
    // per-node repeat masks: bit a set iff the generator has >= 2 power partners (with multiplicity) in symbol a
    std::vector<int> repR, repC;
    int depth = 0;
    std::vector<int> frozenR, frozenC;
    std::string seed_id;
    int nsub = 0;

    Searcher() : cntR(NB * M, 0), cntC(NB * M, 0), fR(NB * M, 0), fC(NB * M, 0) {}

    // sum of multiplicities of the power columns of the row t in symbol u (and dually)
    inline int row_partners(int t, int u) {
        int s = 0;
        for (int d = 1; d <= 5; d++) s += cntC[tadd(t, u, -d)];
        return s;
    }
    inline int col_partners(int t, int u) {
        int s = 0;
        for (int d = 1; d <= 5; d++) s += cntR[tadd(t, u, d)];
        return s;
    }
    void compute_repeats() {
        repR.assign(rows.size(), 0);
        repC.assign(cols.size(), 0);
        for (size_t i = 0; i < rows.size(); i++)
            for (int u = 0; u < ns; u++) if (row_partners(rows[i], u) >= 2) repR[i] |= 1 << u;
        for (size_t i = 0; i < cols.size(); i++)
            for (int u = 0; u < ns; u++) if (col_partners(cols[i], u) >= 2) repC[i] |= 1 << u;
    }
    bool has_repeat() {
        for (int m : repR) if (m) return true;
        for (int m : repC) if (m) return true;
        return false;
    }

    // nested level rule [N] with the floors [D]
    bool nested_ok() {
        if (ns != NV) return true;
        int Z[5];
        for (int mask = 0; mask < 64; mask++) {
            int j = __builtin_popcount(mask);
            if (j < 3 || j > 5) continue;
            int n = 0;
            for (int x = 0; x < NV; x++) if (mask >> x & 1) Z[n++] = x;
            int k = NV - j;
            if (FAULT == 4) k = k + 1;
            int outside = (~mask) & 63;
            // class keys with (count, flags): flag = double type or internal repeat
            struct E { int key, r, c; bool fl; };
            std::vector<E> kr, kc;
            kr.reserve(rows.size()); kc.reserve(cols.size());
            for (size_t i = 0; i < rows.size(); i++) {
                int t = rows[i], c = t % M, key = 0;
                for (int q = 1; q < j; q++) key = key * 6 + ((RHO[c][Z[q]] - RHO[c][Z[0]]) % 6 + 6) % 6;
                bool fl = DBL && (cntR[t] >= 2 || (repR[i] & outside));
                kr.push_back({key, 1, 0, fl});
            }
            for (size_t i = 0; i < cols.size(); i++) {
                int t = cols[i], c = t % M, key = 0;
                for (int q = 1; q < j; q++) key = key * 6 + ((RHO[c][Z[q]] - RHO[c][Z[0]]) % 6 + 6) % 6;
                bool fl = DBL && (cntC[t] >= 2 || (repC[i] & outside));
                kc.push_back({key, 0, 1, fl});
            }
            auto cmp = [](const E &a, const E &b) { return a.key < b.key; };
            std::sort(kr.begin(), kr.end(), cmp);
            std::sort(kc.begin(), kc.end(), cmp);
            size_t a = 0, b = 0;
            int total = 0;
            while (a < kr.size() || b < kc.size()) {
                int key;
                if (b >= kc.size() || (a < kr.size() && kr[a].key <= kc[b].key)) key = kr[a].key; else key = kc[b].key;
                int ra = 0, cb = 0;
                bool fl = false;
                while (a < kr.size() && kr[a].key == key) { ra++; fl = fl || kr[a].fl; a++; }
                while (b < kc.size() && kc[b].key == key) { cb++; fl = fl || kc[b].fl; b++; }
                int need = std::max(ra, cb);
                if (fl) need = std::max(need, floor_pow(k));
                total += minpart(k, need);
                if (total > rmax) return false;
            }
        }
        return true;
    }

    bool levels_ok() {
        for (int w = 0; w < ns; w++)
            for (int z = 0; z < NV; z++) {
                if (z == w) continue;
                if (z < ns && z > w) continue;
                if (z >= ns && z != ns) continue;
                int k = (z < ns) ? ns - 2 : ns - 1;
                if (k < 1) continue;
                int cr[6] = {0}, cc[6] = {0};
                bool fl[6] = {false, false, false, false, false, false};
                int pairmask = (1 << w) | (z < ns ? (1 << z) : 0);
                for (size_t i = 0; i < rows.size(); i++) {
                    int t = rows[i], l = tlev(t, z, w);
                    cr[l]++;
                    if (DBL && (cntR[t] >= 2 || (repR[i] & ~pairmask & ((1 << ns) - 1)))) fl[l] = true;
                }
                for (size_t i = 0; i < cols.size(); i++) {
                    int t = cols[i], l = tlev(t, z, w);
                    cc[l]++;
                    if (DBL && (cntC[t] >= 2 || (repC[i] & ~pairmask & ((1 << ns) - 1)))) fl[l] = true;
                }
                std::vector<int> qs;
                for (int l = 0; l < 6; l++) {
                    int m = std::max(cr[l], cc[l]);
                    if (!m) continue;
                    if (fl[l]) m = std::max(m, floor_pow(k));
                    qs.push_back(m);
                }
                std::sort(qs.begin(), qs.end(), std::greater<int>());
                auto key = std::make_pair(k, qs);
                auto it = memo.find(key);
                bool ok;
                if (it == memo.end()) { ok = level_feasible(k, rmax, qs); memo[key] = ok; } else ok = it->second;
                if (!ok) return false;
            }
        return true;
    }

    struct Viol { int kind; std::vector<int> cand; };

    int defR[NV], defC[NV];              // per symbol: rows (columns) of its lines left unmatched by the greedy matchings
    std::vector<std::pair<int, int>> openC, openR;   // (type, symbol) of the unmatched column / row copies per line

    // positions on the u-line through t, with multiplicity
    bool check_line(int t, int u, std::vector<Viol> &viols) {
        int base = tadd(t, u, -tdeg(t));
        int rp[128], cp[128], nr = 0, nc = 0;
        for (int x : rows) if (tadd(x, u, -tdeg(x)) == base) rp[nr++] = tdeg(x);
        for (int x : cols) if (tadd(x, u, -tdeg(x)) == base) cp[nc++] = tdeg(x);
        std::sort(rp, rp + nr);
        std::sort(cp, cp + nc);
        {
            // [G] the size of a maximum matching on an interval line is given by the greedy matching; every new row
            // lies on exactly one u-line and raises the matching size of that line by at most one, so at least
            // (#columns - #matched) new rows are needed for the symbol u, and dually
            bool used[128] = {false};
            bool rused[128] = {false};
            int matched = 0;
            for (int j = 0; j < nr; j++) {
                int r = rp[j];
                for (int i = 0; i < nc; i++) if (!used[i] && cp[i] >= r - 5 && cp[i] <= r - 1) { used[i] = true; rused[j] = true; matched++; break; }
            }
            defR[u] += nr - matched;
            defC[u] += nc - matched;
            if (GBOUND >= 2) {
                for (int i = 0; i < nc; i++) if (!used[i]) openC.push_back({tadd(base, u, cp[i]), u});
                for (int j = 0; j < nr; j++) if (!rused[j]) openR.push_back({tadd(base, u, rp[j]), u});
            }
        }
        // rows into column copies: greedy
        {
            bool used[128] = {false};
            for (int j = 0; j < nr; j++) {
                int r = rp[j];
                int pick = -1;
                for (int i = 0; i < nc; i++) if (!used[i] && cp[i] >= r - 5 && cp[i] <= r - 1) { pick = i; break; }
                if (pick >= 0) { used[pick] = true; continue; }
                int lo = r - 5, hi = r - 1;
                std::vector<char> rin(nr, 0);
                rin[j] = 1;
                int partner[128];
                for (int i = 0; i < nc; i++) partner[i] = -1;
                {
                    bool used2[128] = {false};
                    for (int jj = 0; jj < j; jj++) {
                        int rr = rp[jj];
                        for (int i = 0; i < nc; i++) if (!used2[i] && cp[i] >= rr - 5 && cp[i] <= rr - 1) { used2[i] = true; partner[i] = jj; break; }
                    }
                }
                bool changed = true;
                while (changed) {
                    changed = false;
                    for (int i = 0; i < nc; i++) {
                        if (cp[i] >= lo && cp[i] <= hi && partner[i] >= 0 && !rin[partner[i]]) {
                            rin[partner[i]] = 1;
                            int rr = rp[partner[i]];
                            if (rr - 5 < lo) lo = rr - 5;
                            if (rr - 1 > hi) hi = rr - 1;
                            changed = true;
                        }
                    }
                }
                Viol v;
                v.kind = 0;
                for (int pos = lo; pos <= hi; pos++) {
                    int c = tadd(base, u, pos);
                    if (cntC[c] >= MAXMULT || fC[c]) continue;
                    if (lockz >= 0 && tlev(c, lockz, lockw) == lockl) continue;
                    v.cand.push_back(c);
                    if (FAULT == 1) break;
                }
                if ((int)cols.size() >= rmax) v.cand.clear();
                if (v.cand.empty()) return false;
                viols.push_back(v);
                break;
            }
        }
        // column copies into rows: greedy from the top
        {
            bool used[128] = {false};
            for (int j = nc - 1; j >= 0; j--) {
                int c0 = cp[j];
                int pick = -1;
                for (int i = nr - 1; i >= 0; i--) if (!used[i] && rp[i] >= c0 + 1 && rp[i] <= c0 + 5) { pick = i; break; }
                if (pick >= 0) { used[pick] = true; continue; }
                int partner[128];
                for (int i = 0; i < nr; i++) partner[i] = -1;
                {
                    bool used2[128] = {false};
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
                    if (cntR[r] >= MAXMULT || fR[r]) continue;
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

    void emit_seed() {
        std::ostringstream os;
        os << "SEED " << seed_id << "_s" << (nsub++) << " RMAX " << rmax << " NSYM " << ns;
        if (lockz >= 0) os << " LOCK " << lockz << " " << lockw << " " << lockl;
        os << "\n";
        auto line = [&](const char *tag, int t) { os << tag << " " << tdeg(t); for (int i = 0; i < NV; i++) os << " " << RHO[t % M][i]; os << "\n"; };
        for (int t : rows) line("R", t);
        for (int t : cols) line("C", t);
        for (int t : frozenR) if (fR[t]) line("XR", t);
        for (int t : frozenC) if (fC[t]) line("XC", t);
        os << "END";
        out.push_back(os.str());
    }

    void dfs() {
        nodes++;
        if (MAXNODES && nodes > MAXNODES) { capped = true; return; }
        if ((int)rows.size() > rmax || (int)cols.size() > rmax) return;
        if (DBL || NOREPEAT) compute_repeats();
        if (NOREPEAT && has_repeat()) return;
        if (levels && !levels_ok()) return;
        if (levels && GNESTED && !nested_ok()) return;
        std::vector<Viol> viols;
        std::vector<std::pair<int, int>> seen;
        for (int u = 0; u < NV; u++) { defR[u] = 0; defC[u] = 0; }
        openC.clear(); openR.clear();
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
        if (GBOUND) {
            int needR = 0, needC = 0;
            for (int u = 0; u < ns; u++) { needR = std::max(needR, defC[u]); needC = std::max(needC, defR[u]); }
            if (GBOUND >= 2) {
                // [G2] slot bound: a new row copy R serves the open column copies K with R - K = f e_v, at most one per
                // symbol (they lie on its v-line); so every completion needs at least ceil(#open columns / m) new
                // rows, m the largest number of symbols in which one admissible new row type serves an open column
                int m = 1;
                if (!openC.empty()) {
                    std::map<int, int> serve;
                    for (auto &kv : openC) {
                        for (int f = 1; f <= 5; f++) {
                            int R = tadd(kv.first, kv.second, f);
                            if (cntR[R] >= MAXMULT || fR[R]) continue;
                            if (lockz >= 0 && tlev(R, lockz, lockw) == lockl) continue;
                            serve[R] |= 1 << kv.second;
                        }
                    }
                    for (auto &kv : serve) m = std::max(m, __builtin_popcount(kv.second));
                    needR = std::max(needR, ((int)openC.size() + m - 1) / m);
                }
                int m2 = 1;
                if (!openR.empty()) {
                    std::map<int, int> serve;
                    for (auto &kv : openR) {
                        for (int d = 1; d <= 5; d++) {
                            int K = tadd(kv.first, kv.second, -d);
                            if (cntC[K] >= MAXMULT || fC[K]) continue;
                            if (lockz >= 0 && tlev(K, lockz, lockw) == lockl) continue;
                            serve[K] |= 1 << kv.second;
                        }
                    }
                    for (auto &kv : serve) m2 = std::max(m2, __builtin_popcount(kv.second));
                    needC = std::max(needC, ((int)openR.size() + m2 - 1) / m2);
                }
            }
            if ((int)rows.size() + needR > rmax || (int)cols.size() + needC > rmax) return;
            if (FAULT == 16 && ((int)rows.size() + needR >= rmax || (int)cols.size() + needC >= rmax)) return;   // planted fault: bound one too strong
        }
        if (viols.empty()) {
            if (rows.size() == cols.size()) report();
            return;
        }
        if (EXPAND >= 0 && depth >= EXPAND) { emit_seed(); return; }
        size_t best = 0;
        for (size_t i = 1; i < viols.size(); i++) if (viols[i].cand.size() < viols[best].cand.size()) best = i;
        Viol v = viols[best];
        std::vector<int> frozen_here;
        depth++;
        for (int c : v.cand) {
            if (v.kind == 0) {
                cntC[c]++; cols.push_back(c);
                dfs();
                cols.pop_back(); cntC[c]--;
                fC[c] = 1; frozenC.push_back(c);
            } else {
                cntR[c]++; rows.push_back(c);
                dfs();
                rows.pop_back(); cntR[c]--;
                fR[c] = 1; frozenR.push_back(c);
            }
            frozen_here.push_back(c);
            if (capped) break;
        }
        depth--;
        for (auto it = frozen_here.rbegin(); it != frozen_here.rend(); ++it) {
            int c = *it;
            if (v.kind == 0) { fC[c] = 0; frozenC.pop_back(); } else { fR[c] = 0; frozenR.pop_back(); }
        }
    }

    void run(const Seed &s) {
        rmax = s.rmax; ns = s.ns; levels = (s.levels >= 0 ? s.levels : GLEVELS);
        lockz = s.lockz; lockw = s.lockw; lockl = s.lockl;
        rows = s.rows; cols = s.cols;
        for (int t : rows) cntR[t]++;
        for (int t : cols) cntC[t]++;
        for (int t : s.xr) fR[t] = 1;
        for (int t : s.xc) fC[t] = 1;
        nodes = 0; capped = false; out.clear(); memo.clear();
        depth = 0; frozenR.clear(); frozenC.clear(); seed_id = s.id; nsub = 0;
        for (int t : s.xr) frozenR.push_back(t);
        for (int t : s.xc) frozenC.push_back(t);
        bool ok = true;
        for (int t : rows) if (cntR[t] > MAXMULT) ok = false;
        for (int t : cols) if (cntC[t] > MAXMULT) ok = false;
        if (ok) dfs();
        for (int t : s.rows) cntR[t]--;
        for (int t : s.cols) cntC[t]--;
        for (int t : s.xr) fR[t] = 0;
        for (int t : s.xc) fC[t] = 0;
    }
};

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: gd_ms_enum FILE THREADS [--maxmult=K] [--norepeat=0|1] [--dbl=0|1] [--levels=0|1] [--nested=0|1] [--maxnodes=N] [--fault=K]\n"); return 2; }
    init_tables();
    init_ranksets();
    int threads = atoi(argv[2]);
    for (int i = 3; i < argc; i++) {
        std::string a = argv[i];
        if (a.rfind("--levels=", 0) == 0) GLEVELS = atoi(a.c_str() + 9);
        else if (a.rfind("--maxnodes=", 0) == 0) MAXNODES = strtoull(a.c_str() + 11, nullptr, 10);
        else if (a.rfind("--nested=", 0) == 0) GNESTED = atoi(a.c_str() + 9);
        else if (a.rfind("--fault=", 0) == 0) FAULT = atoi(a.c_str() + 8);
        else if (a.rfind("--maxmult=", 0) == 0) MAXMULT = atoi(a.c_str() + 10);
        else if (a.rfind("--norepeat=", 0) == 0) NOREPEAT = atoi(a.c_str() + 11);
        else if (a.rfind("--dbl=", 0) == 0) DBL = atoi(a.c_str() + 6);
        else if (a.rfind("--expand=", 0) == 0) EXPAND = atoi(a.c_str() + 9);
        else if (a.rfind("--gbound=", 0) == 0) GBOUND = atoi(a.c_str() + 9);
    }
    if (std::string(argv[1]) == "ranksets") {
        for (int n = 1; n <= 5; n++) { printf("S_%d:", n); for (int r = 1; r <= 64; r++) if (INS[n][r]) printf(" %d", r); printf("\n"); }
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
            for (auto &c : S.out) {
                if (c.rfind("SEED ", 0) == 0) printf("%s\n", c.c_str());
                else printf("SEEDCFG %s %s\n", seeds[i].id.c_str(), c.c_str());
            }
            fflush(stdout);
            total_nodes += S.nodes; total_found += S.out.size(); total_capped += S.capped ? 1 : 0;
        }
    };
    std::vector<std::thread> th;
    for (int i = 0; i < std::max(1, threads); i++) th.emplace_back(worker);
    for (auto &t : th) t.join();
    printf("SUMMARY seeds=%zu nodes=%llu found=%llu capped=%llu levels=%d nested=%d fault=%d maxmult=%d norepeat=%d dbl=%d gbound=%d\n", seeds.size(),
           (unsigned long long)total_nodes, (unsigned long long)total_found, (unsigned long long)total_capped, GLEVELS, GNESTED, FAULT, MAXMULT, NOREPEAT, DBL, GBOUND);
    return 0;
}
