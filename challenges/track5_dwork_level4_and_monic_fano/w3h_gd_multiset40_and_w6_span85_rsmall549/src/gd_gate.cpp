// gd_gate.cpp : the type-level integer psi-grading gate (Theorem 5 of REPORT_W3C.md) for type configurations of
// graded G_D-equivariant matrix factorisations of the Dwork sextic F_psi = sum x_v^6 - 6 psi x_0 ... x_5.
// Wave 3e, Task 1.  An independent C++ statement of lib/gdsolve.py (System, psi_grading, verify_grading).
//
// INPUT (stdin): one configuration per line, in the CFG format of the enumerators,
//     CFG <rank> R b r0 r1 r2 r3 r4 r5 ... C b k0 k1 k2 k3 k4 k5 ...       (any text before "CFG" is kept as the id)
// Row type (b, rho), column type (a, kappa), characters in (Z/6)^6 modulo (1,...,1).  The cell (i, j) carries
//     A_ij : monomials of degree e = b_i - a_j in the isotypic component rho_i - kappa_j   (if e >= 1),
//     B_ji : monomials of degree 6 - e in the inverse component                           (if 6 - e >= 1),
// one coefficient variable per monomial (ALL cells allowed by the types: power, Jacobian, prodx and one-sided
// cells).  The coefficient equations of A B = B A = F_psi I are indexed by (AB, i, k, M) and (BA, j, l, M); the
// diagonal equations at M = x_v^6 have right hand side 1, the diagonal equations at M = x_0...x_5 have right hand
// side -6 psi, all others 0.
//
// GATE.  A psi-grading is an assignment of integers nu(var), N(eq) with nu(x) + nu(y) = N(eq) for every product x y
// occurring in eq, N = 0 on the diagonal x_v^6 equations and N = s (the scale, s >= 1) on the diagonal prod x
// equations.  If it exists, every factorisation on these types lies in an algebraic psi-family (var -> t^nu var
// maps a solution at psi to a solution at t^s psi) and has lam_psi = 0.
//
// METHOD.  Every term is (A-variable) x (B-variable).  With mu = nu on A-variables and mu = -nu on B-variables the
// constraints are differences  mu_a - mu_b = N(eq).
//   phase 1 (exact, integers): weighted union-find on the two-variable constraints (x_v^6 diagonal: mu_a = mu_b;
//           prod x diagonal: mu_a - mu_b = N_P), then closure under the four-variable constraints
//           mu_a - mu_b = mu_a0 - mu_b0 of the other equations whenever they collapse to two classes;
//   phase 2 (modulo a prime): sparse elimination of the remaining rows over the class representatives and N_P;
//           N_P forced to zero  <=>  a row reduces to c N_P, c != 0;
//   phase 3 (exact): the solution with N_P = 1 is reconstructed over Q entry by entry (rational reconstruction),
//           scaled to integers, and VERIFIED term by term in integers on every equation.  Only this verification
//           certifies the verdict "gradable"; a failed reconstruction is reported as such, never as a verdict.
// Verdicts: incomplete (a diagonal x_v^6 equation without term), no_P_term (a diagonal prod x equation without
// term), gradable (certificate verified exactly), NOT_GRADABLE (exact if found by phase 1, otherwise modulo the two
// primes used: to be confirmed by the exact rational gate of lib/gdsolve.py), unresolved.
//
// OUTPUT: one JSON object per input line (same order).  Options:
//   --threads=N     worker threads (default 1)
//   --dump          include the certificate: "nu": [[side, i, j, e0..e5, value], ...] (nonzero values; side 0 = A
//                   with (row i, col j), side 1 = B with (col i, row j), as in gdsolve.System.vars)
//   --stats-only    only the census and the system sizes (no solving)
//   --fault=1       planted fault: the certificate is corrupted before the exact verification (must be rejected)
//   --fault=2       planted fault: the prod x diagonal constraints are dropped in phase 1 and 2 (a wrong gate that
//                   calls everything gradable; the exact verification must reject its certificate when it matters)
// Build: g++ -O2 -std=c++20 -pthread src/gd_gate.cpp -o .build_cache/gd_gate

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <map>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static const int NV = 6;
typedef std::array<int8_t, NV> Chr;

struct Ty {
    int b;
    Chr rho;
};
static Chr canon(const int v[NV]) {
    Chr c;
    for (int u = 0; u < NV; ++u) c[u] = (int8_t)((((v[u] - v[0]) % 6) + 6) % 6);
    return c;
}
static Chr csub(const Chr& a, const Chr& b) {
    int v[NV];
    for (int u = 0; u < NV; ++u) v[u] = a[u] - b[u];
    return canon(v);
}
static Chr cneg(const Chr& a) {
    int v[NV];
    for (int u = 0; u < NV; ++u) v[u] = -a[u];
    return canon(v);
}
static inline uint64_t packMon(const int e[NV]) {
    uint64_t m = 0;
    for (int u = 0; u < NV; ++u) m |= (uint64_t)e[u] << (8 * u);
    return m;
}
static inline int monExp(uint64_t m, int u) { return (int)((m >> (8 * u)) & 0xFF); }

// monomials of degree d whose exponent vector is congruent to chi modulo 6 and modulo (1,...,1)
static void monsOf(int d, const Chr& chi, std::vector<uint64_t>& out) {
    out.clear();
    if (d < 1) return;
    if (d > 200) {
        std::fprintf(stderr, "FATAL: entry degree %d too large\n", d);
        std::exit(3);
    }
    for (int c = 0; c < 6; ++c) {
        int r[NV], s = 0;
        for (int u = 0; u < NV; ++u) {
            r[u] = (chi[u] + c) % 6;
            s += r[u];
        }
        if (s > d || (d - s) % 6) continue;
        int k = (d - s) / 6;
        // compositions of k into NV parts
        std::vector<std::array<int, NV>> comps;
        std::array<int, NV> cur{};
        struct Rec {
            static void go(int pos, int rem, std::array<int, NV>& cur, std::vector<std::array<int, NV>>& comps) {
                if (pos == NV - 1) {
                    cur[pos] = rem;
                    comps.push_back(cur);
                    return;
                }
                for (int x = rem; x >= 0; --x) {
                    cur[pos] = x;
                    go(pos + 1, rem - x, cur, comps);
                }
            }
        };
        Rec::go(0, k, cur, comps);
        for (auto& cp : comps) {
            int e[NV];
            for (int u = 0; u < NV; ++u) e[u] = r[u] + 6 * cp[u];
            out.push_back(packMon(e));
        }
    }
    std::sort(out.begin(), out.end());
}

static uint64_t SIXTH[NV];
static uint64_t PROD;

struct Var {
    uint8_t side;   // 0: A (i = row, j = col), 1: B (i = col, j = row)
    uint8_t i, j;
    uint64_t mon;
};
struct Term {
    uint64_t M;
    int va, vb;
};

static const uint32_t P1 = 2147483647u;   // 2^31 - 1
static const uint32_t P2 = 2147483629u;   // 2^31 - 19
static uint32_t powmod(uint32_t a, uint32_t e, uint32_t p) {
    uint64_t r = 1, x = a % p;
    while (e) {
        if (e & 1) r = r * x % p;
        x = x * x % p;
        e >>= 1;
    }
    return (uint32_t)r;
}
static bool isPrime32(uint32_t n) {
    if (n < 2) return false;
    for (uint32_t q : {2u, 3u, 5u, 7u, 11u, 13u, 17u, 19u, 23u, 29u, 31u, 37u}) {
        if (n % q == 0) return n == q;
    }
    uint32_t d = n - 1;
    int s = 0;
    while ((d & 1) == 0) { d >>= 1; ++s; }
    for (uint32_t a : {2u, 7u, 61u}) {       // deterministic for n < 4759123141
        uint64_t x = powmod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; ++r) {
            x = x * x % n;
            if (x == n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}

struct Options {
    int threads = 1;
    bool dump = false;
    bool statsOnly = false;
    int fault = 0;
};

struct Result {
    std::string json;
};

struct Gate {
    int r = 0;
    std::vector<Ty> rows, cols;
    std::vector<Var> vars;
    std::vector<int> Aoff, Acnt, Boff, Bcnt;   // [i * r + j] for A (row i, col j); [j * r + i] for B (col j, row i)
    // census
    long nPower = 0, nJac = 0, nProdx = 0, nOneSidedA = 0, nOneSidedB = 0, nDupTypes = 0;
    bool completeRepeatFree = true;
    // system sizes
    long nEqs = 0, nTerms = 0, nConstraints = 0, unsatOne = 0, unsatPsi = 0;

    void buildVars() {
        Aoff.assign(r * r, 0); Acnt.assign(r * r, 0); Boff.assign(r * r, 0); Bcnt.assign(r * r, 0);
        std::vector<uint64_t> ms;
        std::vector<std::array<int, NV>> rowSym(r), colSym(r);
        for (int i = 0; i < r; ++i) for (int u = 0; u < NV; ++u) { rowSym[i][u] = 0; colSym[i][u] = 0; }
        for (int i = 0; i < r; ++i)
            for (int j = 0; j < r; ++j) {
                int e = rows[i].b - cols[j].b;
                Chr chi = csub(rows[i].rho, cols[j].rho);
                int na = 0, nb = 0;
                if (e >= 1) {
                    monsOf(e, chi, ms);
                    Aoff[i * r + j] = (int)vars.size();
                    na = (int)ms.size();
                    Acnt[i * r + j] = na;
                    for (uint64_t m : ms) vars.push_back({0, (uint8_t)i, (uint8_t)j, m});
                }
                if (6 - e >= 1) {
                    monsOf(6 - e, cneg(chi), ms);
                    Boff[j * r + i] = (int)vars.size();
                    nb = (int)ms.size();
                    Bcnt[j * r + i] = nb;
                    for (uint64_t m : ms) vars.push_back({1, (uint8_t)j, (uint8_t)i, m});
                }
                if (na && nb) {
                    bool power = false;
                    if (e >= 1 && e <= 5) {
                        for (int u = 0; u < NV; ++u) {
                            int v[NV] = {0, 0, 0, 0, 0, 0};
                            v[u] = e;
                            if (canon(v) == chi) {
                                power = true;
                                ++rowSym[i][u];
                                ++colSym[j][u];
                            }
                        }
                    }
                    if (power) {
                        ++nPower;
                        if (e == 1 || e == 5) ++nJac;
                    } else ++nProdx;
                } else if (na) ++nOneSidedA;
                else if (nb) ++nOneSidedB;
            }
        for (int i = 0; i < r; ++i)
            for (int u = 0; u < NV; ++u)
                if (rowSym[i][u] != 1 || colSym[i][u] != 1) completeRepeatFree = false;
        for (int i = 0; i < r; ++i)
            for (int k = i + 1; k < r; ++k) {
                if (rows[i].b == rows[k].b && rows[i].rho == rows[k].rho) ++nDupTypes;
                if (cols[i].b == cols[k].b && cols[i].rho == cols[k].rho) ++nDupTypes;
            }
    }

    // equations, built once: terms of equation k are terms[eqStart[k] .. eqStart[k + 1]), kind 0 none, 1 one
    // (x_v^6 diagonal), 2 psi (prod x diagonal); diagonal targets without any term are only counted
    std::vector<Term> terms;
    std::vector<size_t> eqStart;
    std::vector<uint8_t> eqKind;
    std::vector<std::array<int, 3>> eqWhere;   // (tag, p, q): tag 0 = AB (rows p, q), 1 = BA (columns p, q)
    void buildEquations() {
        std::vector<Term> buf;
        for (int tag = 0; tag < 2; ++tag)
            for (int p = 0; p < r; ++p)
                for (int q = 0; q < r; ++q) {
                    buf.clear();
                    for (int m = 0; m < r; ++m) {
                        int a0, an, b0, bn;
                        if (tag == 0) {          // (A B)_{p q} = sum_m A_{p m} B_{m q}
                            a0 = Aoff[p * r + m]; an = Acnt[p * r + m];
                            b0 = Boff[m * r + q]; bn = Bcnt[m * r + q];
                        } else {                 // (B A)_{p q} = sum_m B_{p m} A_{m q}   (p, q columns, m a row)
                            b0 = Boff[p * r + m]; bn = Bcnt[p * r + m];
                            a0 = Aoff[m * r + q]; an = Acnt[m * r + q];
                        }
                        if (!an || !bn) continue;
                        for (int x = 0; x < an; ++x)
                            for (int y = 0; y < bn; ++y) buf.push_back({vars[a0 + x].mon + vars[b0 + y].mon, a0 + x, b0 + y});
                    }
                    std::stable_sort(buf.begin(), buf.end(), [](const Term& s, const Term& t) { return s.M < t.M; });
                    bool seen[NV + 1] = {false, false, false, false, false, false, false};
                    size_t s = 0;
                    while (s < buf.size()) {
                        size_t t = s;
                        while (t < buf.size() && buf[t].M == buf[s].M) ++t;
                        int kind = 0;
                        if (p == q) {
                            for (int v = 0; v < NV; ++v)
                                if (buf[s].M == SIXTH[v]) { kind = 1; seen[v] = true; }
                            if (buf[s].M == PROD) { kind = 2; seen[NV] = true; }
                        }
                        eqStart.push_back(terms.size());
                        eqKind.push_back((uint8_t)kind);
                        eqWhere.push_back({tag, p, q});
                        for (size_t k = s; k < t; ++k) terms.push_back(buf[k]);
                        ++nEqs;
                        nTerms += (long)(t - s);
                        nConstraints += (kind == 0) ? (long)(t - s) - 1 : (long)(t - s);
                        s = t;
                    }
                    if (p == q) {
                        for (int v = 0; v < NV; ++v)
                            if (!seen[v]) { ++nEqs; ++unsatOne; }
                        if (!seen[NV]) { ++nEqs; ++unsatPsi; }
                    }
                }
        eqStart.push_back(terms.size());
    }
    template <class F>
    void forEachEquation(F&& f) const {
        for (size_t k = 0; k + 1 < eqStart.size(); ++k) f((int)eqKind[k], &terms[eqStart[k]], eqStart[k + 1] - eqStart[k]);
    }
};

// weighted union-find: mu_x = mu_parent(x) + off(x) * N_P
struct WUF {
    std::vector<int> par;
    std::vector<long long> off;
    void init(int n) {
        par.resize(n);
        off.assign(n, 0);
        for (int i = 0; i < n; ++i) par[i] = i;
    }
    int find(int x, long long& o) {
        // iterative with path compression
        int root = x;
        long long acc = 0;
        while (par[root] != root) { acc += off[root]; root = par[root]; }
        // compress
        int cur = x;
        long long rem = acc;
        while (par[cur] != root && cur != root) {
            int nx = par[cur];
            long long oc = off[cur];
            par[cur] = root;
            off[cur] = rem;
            rem -= oc;
            cur = nx;
        }
        o = acc;
        return root;
    }
    // mu_a - mu_b = w N_P.  Returns 0 if merged, 1 if consistent, -1 if contradiction (then *defect = nonzero multiple)
    int unite(int a, int b, long long w, long long* defect) {
        long long oa, ob;
        int ra = find(a, oa), rb = find(b, ob);
        if (ra == rb) {
            if (oa - ob == w) return 1;
            if (defect) *defect = oa - ob - w;
            return -1;
        }
        par[ra] = rb;
        off[ra] = w - oa + ob;
        return 0;
    }
};

typedef std::vector<std::pair<int, uint32_t>> SRow;   // sorted by column, coefficients in [1, p)

static bool ratrec(uint32_t a, uint32_t p, long long& num, long long& den) {
    // rational reconstruction: a = num / den mod p with |num|, den <= 30000
    const long long B = 30000;           // 2 B^2 < p: the reconstruction is unique
    long long r0 = p, r1 = a, s0 = 0, s1 = 1;
    while (r1 > B) {
        long long q = r0 / r1;
        long long r2 = r0 - q * r1;
        long long s2 = s0 - q * s1;
        r0 = r1; r1 = r2; s0 = s1; s1 = s2;
    }
    if (s1 == 0 || std::llabs(s1) > B) return false;
    if (s1 < 0) { s1 = -s1; r1 = -r1; }
    num = r1;
    den = s1;
    return true;
}
static long long gcdll(long long a, long long b) {
    a = std::llabs(a); b = std::llabs(b);
    while (b) { long long t = a % b; a = b; b = t; }
    return a;
}

struct SolveOut {
    int status = 0;             // 0 gradable candidate, 1 NOT gradable (exact, union-find), 2 NOT gradable (mod p), 3 reconstruction failed
    long long defect = 0;       // phase-1 contradiction: defect * N_P = 0
    int nClasses = 0, nRowsElim = 0, rankElim = 0, ufRounds = 0;
    long nQuadLeft = 0;
    std::vector<long long> nu;  // integer grading (scaled)
    long long scale = 0;
};

// solve the nu-system modulo p; on success fills mu (per variable, as residues for N_P = 1)
static int solveModP(const Gate& G, int fault, uint32_t p, std::vector<uint32_t>& muRes, SolveOut& so) {
    int n = (int)G.vars.size();
    WUF uf;
    uf.init(n);
    std::vector<std::array<int, 4>> quads;
    bool contradiction = false;
    long long defect = 0;
    G.forEachEquation(
        [&](int kind, const Term* t, size_t cnt) {
            if (kind == 1) {
                for (size_t k = 0; k < cnt; ++k)
                    if (uf.unite(t[k].va, t[k].vb, 0, &defect) < 0) contradiction = true;
            } else if (kind == 2) {
                if (fault == 2) return;
                for (size_t k = 0; k < cnt; ++k)
                    if (uf.unite(t[k].va, t[k].vb, 1, &defect) < 0) contradiction = true;
            } else {
                for (size_t k = 1; k < cnt; ++k) quads.push_back({t[k].va, t[k].vb, t[0].va, t[0].vb});
            }
        });
    if (contradiction) { so.status = 1; so.defect = defect; return 1; }
    // closure: quads that collapse to two classes
    bool progress = true;
    int rounds = 0;
    std::vector<char> done(quads.size(), 0);
    while (progress) {
        progress = false;
        ++rounds;
        for (size_t qi = 0; qi < quads.size(); ++qi) {
            if (done[qi]) continue;
            const auto& q = quads[qi];
            long long o[4];
            int rp[4];
            for (int k = 0; k < 4; ++k) rp[k] = uf.find(q[k], o[k]);
            // mu_a - mu_b - mu_a0 + mu_b0 = 0
            static const int sg[4] = {1, -1, -1, 1};
            long long c = 0;
            int reps[4], coef[4], nr = 0;
            for (int k = 0; k < 4; ++k) {
                c += sg[k] * o[k];
                int f = -1;
                for (int x = 0; x < nr; ++x) if (reps[x] == rp[k]) f = x;
                if (f < 0) { reps[nr] = rp[k]; coef[nr] = sg[k]; ++nr; }
                else coef[f] += sg[k];
            }
            int live = 0, x1 = -1, x2 = -1;
            for (int x = 0; x < nr; ++x)
                if (coef[x] != 0) { ++live; if (x1 < 0) x1 = x; else x2 = x; }
            if (live == 0) {
                if (c != 0) { so.status = 1; so.defect = c; return 1; }
                done[qi] = 1;
            } else if (live == 2 && coef[x1] == 1 && coef[x2] == -1) {
                // mu_x1 - mu_x2 + c N = 0
                if (uf.unite(reps[x1], reps[x2], -c, &defect) < 0) { so.status = 1; so.defect = defect; return 1; }
                done[qi] = 1;
                progress = true;
            } else if (live == 2 && coef[x1] == -1 && coef[x2] == 1) {
                if (uf.unite(reps[x2], reps[x1], -c, &defect) < 0) { so.status = 1; so.defect = defect; return 1; }
                done[qi] = 1;
                progress = true;
            }
        }
    }
    so.ufRounds = rounds;
    // class indices
    std::vector<int> cls(n, -1);
    int nc = 0;
    std::vector<long long> offv(n);
    std::vector<int> repOf(n);
    for (int x = 0; x < n; ++x) {
        long long o;
        int rt = uf.find(x, o);
        repOf[x] = rt;
        offv[x] = o;
        if (cls[rt] < 0) cls[rt] = nc++;
    }
    so.nClasses = nc;
    // elimination over unknowns 0..nc-1 (classes) and nc (N_P)
    std::vector<SRow> piv(nc + 1);
    std::vector<char> hasPiv(nc + 1, 0);
    auto addmod = [p](uint32_t a, uint32_t b) { uint32_t s = a + b; return s >= p ? s - p : s; };
    long left = 0;
    int rank = 0, nrows = 0;
    std::vector<std::pair<int, long long>> tmp;
    SRow row, nxt;
    for (size_t qi = 0; qi < quads.size(); ++qi) {
        if (done[qi]) continue;
        ++left;
        const auto& q = quads[qi];
        static const int sg[4] = {1, -1, -1, 1};
        tmp.clear();
        long long c = 0;
        for (int k = 0; k < 4; ++k) {
            c += sg[k] * offv[q[k]];
            int col = cls[repOf[q[k]]];
            bool f = false;
            for (auto& pr : tmp) if (pr.first == col) { pr.second += sg[k]; f = true; }
            if (!f) tmp.push_back({col, sg[k]});
        }
        if (c != 0) tmp.push_back({nc, c});
        row.clear();
        for (auto& pr : tmp) {
            long long v = pr.second % (long long)p;
            if (v < 0) v += p;
            if (v) row.push_back({pr.first, (uint32_t)v});
        }
        if (row.empty()) continue;
        std::sort(row.begin(), row.end());
        ++nrows;
        // reduce
        while (!row.empty()) {
            int lead = row[0].first;
            if (!hasPiv[lead]) break;
            const SRow& pr = piv[lead];       // normalised: pr[0].second == 1
            uint32_t f = row[0].second;       // row -= f * pr
            nxt.clear();
            size_t a = 1, b = 1;
            uint64_t nf = p - f;
            while (a < row.size() || b < pr.size()) {
                if (b >= pr.size() || (a < row.size() && row[a].first < pr[b].first)) { nxt.push_back(row[a]); ++a; }
                else if (a >= row.size() || pr[b].first < row[a].first) {
                    uint32_t v = (uint32_t)(nf * pr[b].second % p);
                    if (v) nxt.push_back({pr[b].first, v});
                    ++b;
                } else {
                    uint32_t v = addmod(row[a].second, (uint32_t)(nf * pr[b].second % p));
                    if (v) nxt.push_back({row[a].first, v});
                    ++a; ++b;
                }
            }
            row.swap(nxt);
        }
        if (row.empty()) continue;
        int lead = row[0].first;
        if (lead == nc) { so.status = 2; so.nQuadLeft = left; so.nRowsElim = nrows; return 2; }   // c N_P = 0, c != 0
        uint32_t inv = powmod(row[0].second, p - 2, p);
        for (auto& e : row) e.second = (uint32_t)((uint64_t)e.second * inv % p);
        piv[lead] = row;
        hasPiv[lead] = 1;
        ++rank;
    }
    so.nQuadLeft = left;
    so.nRowsElim = nrows;
    so.rankElim = rank;
    // back substitution with N_P = 1, free classes = 0
    std::vector<uint32_t> val(nc + 1, 0);
    val[nc] = 1;
    for (int c = nc - 1; c >= 0; --c) {
        if (!hasPiv[c]) continue;
        const SRow& pr = piv[c];
        uint64_t s = 0;
        for (size_t k = 1; k < pr.size(); ++k) s = (s + (uint64_t)pr[k].second * val[pr[k].first]) % p;
        val[c] = (uint32_t)((p - s) % p);
    }
    muRes.assign(n, 0);
    for (int x = 0; x < n; ++x) {
        long long o = offv[x] % (long long)p;
        if (o < 0) o += p;
        muRes[x] = addmod(val[cls[repOf[x]]], (uint32_t)o);
    }
    return 0;
}

static uint64_t fnv(uint64_t h, uint64_t x) {
    for (int k = 0; k < 8; ++k) {
        h ^= (x >> (8 * k)) & 0xFF;
        h *= 1099511628211ULL;
    }
    return h;
}

static std::string processLine(const std::string& line, const Options& opt) {
    size_t pos = line.find("CFG ");
    std::ostringstream js;
    if (pos == std::string::npos) return "";
    std::string id = line.substr(0, pos);
    while (!id.empty() && (id.back() == ' ' || id.back() == '\t')) id.pop_back();
    std::istringstream in(line.substr(pos + 4));
    Gate G;
    in >> G.r;
    if (G.r < 1 || G.r > 250) return "{\"id\":\"" + id + "\",\"error\":\"bad rank\"}";
    std::string tok;
    while (in >> tok) {
        int b, v[NV];
        in >> b;
        for (int u = 0; u < NV; ++u) in >> v[u];
        Ty t;
        t.b = b;
        t.rho = canon(v);
        if (tok == "R") G.rows.push_back(t);
        else if (tok == "C") G.cols.push_back(t);
        else return "{\"id\":\"" + id + "\",\"error\":\"bad token\"}";
    }
    if ((int)G.rows.size() != G.r || (int)G.cols.size() != G.r) return "{\"id\":\"" + id + "\",\"error\":\"row or column count differs from the rank\"}";
    G.buildVars();
    G.buildEquations();
    js << "{\"id\":\"" << id << "\",\"rank\":" << G.r << ",\"n_vars\":" << G.vars.size() << ",\"n_eqs\":" << G.nEqs << ",\"n_terms\":" << G.nTerms
       << ",\"n_constraints\":" << G.nConstraints << ",\"n_power\":" << G.nPower << ",\"n_jacobian\":" << G.nJac << ",\"n_prodx\":" << G.nProdx
       << ",\"n_onesided_A\":" << G.nOneSidedA << ",\"n_onesided_B\":" << G.nOneSidedB << ",\"duplicate_types\":" << G.nDupTypes
       << ",\"complete_repeat_free\":" << (G.completeRepeatFree ? "true" : "false") << ",\"unsat_one\":" << G.unsatOne << ",\"unsat_psi\":" << G.unsatPsi;
    if (opt.statsOnly) { js << "}"; return js.str(); }
    if (G.unsatOne) { js << ",\"verdict\":\"incomplete\"}"; return js.str(); }
    if (G.unsatPsi) { js << ",\"verdict\":\"no_P_term\"}"; return js.str(); }
    SolveOut so1, so2;
    std::vector<uint32_t> mu1, mu2;
    int st1 = solveModP(G, opt.fault, P1, mu1, so1);
    js << ",\"n_classes\":" << so1.nClasses << ",\"uf_rounds\":" << so1.ufRounds << ",\"rows_eliminated\":" << so1.nRowsElim << ",\"rank_eliminated\":" << so1.rankElim;
    if (st1 == 1) {
        js << ",\"verdict\":\"NOT_GRADABLE\",\"exact\":true,\"method\":\"union_find\",\"defect\":" << so1.defect << "}";
        return js.str();
    }
    if (st1 == 2) {
        int st2 = solveModP(G, opt.fault, P2, mu2, so2);
        if (st2 == 2 || st2 == 1) js << ",\"verdict\":\"NOT_GRADABLE\",\"exact\":false,\"method\":\"elimination_mod_two_primes\"}";
        else js << ",\"verdict\":\"unresolved\",\"note\":\"the two primes disagree\"}";
        return js.str();
    }
    // reconstruct
    int n = (int)G.vars.size();
    std::vector<long long> num(n), den(n);
    long long scale = 1;
    bool ok = true;
    for (int x = 0; x < n && ok; ++x) {
        if (!ratrec(mu1[x], P1, num[x], den[x])) { ok = false; break; }
        scale = scale / gcdll(scale, den[x]) * den[x];
        if (scale > 1000000) ok = false;
    }
    if (!ok) {
        // try the second prime before giving up
        int st2 = solveModP(G, opt.fault, P2, mu2, so2);
        ok = (st2 == 0);
        scale = 1;
        for (int x = 0; x < n && ok; ++x) {
            if (!ratrec(mu2[x], P2, num[x], den[x])) { ok = false; break; }
            scale = scale / gcdll(scale, den[x]) * den[x];
            if (scale > 1000000) ok = false;
        }
        if (!ok) { js << ",\"verdict\":\"unresolved\",\"note\":\"rational reconstruction failed\"}"; return js.str(); }
    }
    std::vector<long long> nu(n);
    long long lo = 0, hi = 0;
    for (int x = 0; x < n; ++x) {
        long long mu = num[x] * (scale / den[x]);
        nu[x] = (G.vars[x].side == 0) ? mu : -mu;
        lo = std::min(lo, nu[x]);
        hi = std::max(hi, nu[x]);
    }
    if (opt.fault == 1) {                 // planted fault: corrupt the coefficient of one power cell
        int target = -1;
        G.forEachEquation([&](int kind, const Term* t, size_t) {
            if (kind == 1 && target < 0) target = t[0].va;
        });
        if (target >= 0) nu[target] += 1;
    }
    // exact verification
    long viol = 0;
    G.forEachEquation(
        [&](int kind, const Term* t, size_t cnt) {
            long long s0 = nu[t[0].va] + nu[t[0].vb];
            bool bad = false;
            for (size_t k = 1; k < cnt; ++k)
                if (nu[t[k].va] + nu[t[k].vb] != s0) bad = true;
            if (kind == 1 && s0 != 0) bad = true;
            if (kind == 2 && s0 != scale) bad = true;
            if (bad) ++viol;
        });
    uint64_t h = 1469598103934665603ULL;
    long nz = 0;
    for (int x = 0; x < n; ++x) {
        if (nu[x] == 0) continue;
        ++nz;
        h = fnv(h, ((uint64_t)G.vars[x].side << 16) | ((uint64_t)G.vars[x].i << 8) | G.vars[x].j);
        h = fnv(h, G.vars[x].mon);
        h = fnv(h, (uint64_t)nu[x]);
    }
    js << ",\"verdict\":\"" << (viol == 0 ? "gradable" : "unresolved") << "\",\"scale\":" << scale << ",\"nu_min\":" << lo << ",\"nu_max\":" << hi
       << ",\"nu_nonzero\":" << nz << ",\"verify_violations\":" << viol << ",\"nu_fnv\":\"" << std::hex << h << std::dec << "\"";
    if (opt.dump) {
        js << ",\"nu\":[";
        bool first = true;
        for (int x = 0; x < n; ++x) {
            if (nu[x] == 0) continue;
            if (!first) js << ",";
            first = false;
            js << "[" << (int)G.vars[x].side << "," << (int)G.vars[x].i << "," << (int)G.vars[x].j;
            for (int u = 0; u < NV; ++u) js << "," << monExp(G.vars[x].mon, u);
            js << "," << nu[x] << "]";
        }
        js << "]";
    }
    js << "}";
    return js.str();
}

int main(int argc, char** argv) {
    Options opt;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a.rfind("--threads=", 0) == 0) opt.threads = std::max(1, std::atoi(a.c_str() + 10));
        else if (a == "--dump") opt.dump = true;
        else if (a == "--stats-only") opt.statsOnly = true;
        else if (a.rfind("--fault=", 0) == 0) opt.fault = std::atoi(a.c_str() + 8);
        else {
            std::fprintf(stderr, "usage: gd_gate [--threads=N] [--dump] [--stats-only] [--fault=k] < configurations\n");
            return 2;
        }
    }
    if (!isPrime32(P1) || !isPrime32(P2)) {
        std::fprintf(stderr, "FATAL: modulus not prime\n");
        return 3;
    }
    for (int v = 0; v < NV; ++v) {
        int e[NV] = {0, 0, 0, 0, 0, 0};
        e[v] = 6;
        SIXTH[v] = packMon(e);
    }
    {
        int e[NV] = {1, 1, 1, 1, 1, 1};
        PROD = packMon(e);
    }
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(std::cin, line))
        if (line.find("CFG ") != std::string::npos) lines.push_back(line);
    std::vector<std::string> out(lines.size());
    std::atomic<size_t> next{0};
    auto worker = [&]() {
        while (true) {
            size_t k = next.fetch_add(1);
            if (k >= lines.size()) break;
            out[k] = processLine(lines[k], opt);
        }
    };
    std::vector<std::thread> pool;
    for (int t = 0; t < opt.threads; ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();
    for (auto& s : out) std::printf("%s\n", s.c_str());
    return 0;
}
