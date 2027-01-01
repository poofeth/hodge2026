// w6_conic_macaulay.cpp : degree-bounded Macaulay linear algebra over F_p (p < 256) for weighted-homogeneous ideals
// (Wave 3e, Task 2(B): the incidence systems of weighted conics on W_{n+1} in P(1^n, 2)).
//
// INPUT (text file):  p <prime> / nvars <n> / weights w_1 .. w_n / then any number of
//      poly <nterms>   followed by nterms lines  "<coeff> e_1 .. e_n"      (a weighted-homogeneous generator)
//      mono e_1 .. e_n                                                        (a monomial generator)
//   and a final line "end".
//
// MODE nf (default).  For D = 0, 1, .., maxdeg the quotient (R / I)_D is computed with a monomial basis S_D (the
// standard monomials of the term order: weighted degree, then reverse lexicographic with the LAST variable smallest)
// and the normal forms NF(x_i s) of all products of a variable with a standard monomial.  Correctness (proved in
// logs/notes_task2b_conics.md, Section 3): with C_D = { x_i s : s in S_{D - w_i} } one has
//      (R / I)_D = span(C_D) / J_D,
// where J_D is spanned by the generators of degree D (rewritten through the normal forms of lower degree) and by
// the commutation relations  x_i NF(x_j t) - x_j NF(x_i t),  t in S_{D - w_i - w_j},  i < j.  The implementation
// uses the triangular structure of a term order: a candidate all of whose divisors m / x_k are standard is
// "tentative"; a candidate with a non-standard divisor is rewritten through it (in increasing term order); the
// remaining relations (other non-standard routes of the monomials x_i x_j t, and the generators) are reduced to
// vectors on the tentative monomials and Gauss-eliminated with the LARGEST monomial as pivot.  The pivots are the
// new leading monomials of degree D.  The Hilbert function is |S_D|.  Nothing about the ideal is assumed.
//
// MODE plain.  The full Macaulay matrix of degree D (all monomial multiples of all generators, all monomials of
// degree D), dense rank; an independent method for small sizes (cross-check of mode nf and planted faults).
//
// ANALYSES (mode nf, after the degree loop):
//   --chain=D0:K[:seed]   rank of the composite of K multiplications by a fixed generic linear form in the weight-1
//                         variables, (R/I)_{D0} -> (R/I)_{D0+K}, after every step.  In the stable range of a
//                         one-dimensional quotient the limit is the length of the part of the scheme on which the
//                         form does not vanish (for the conic systems: the genuine conics).
//   --pchain=D0:EXP[:seed] the same through the periodicity S_{D0+2} = L S_{D0} of the stable range: ranks of Op^(2^i),
//                         Op = (generic linear form)^2 / L on (R/I)_{D0}, up to the exponent EXP (large quotients; parallel).
//   --charpoly=D0[:seed]  characteristic polynomial of  v -> v . M_f . M_L^{-1}  on (R/I)_{D0}, f = (generic linear
//                         form in the weight-1 variables)^2, L = the last variable (weight 2): multiplicity of the
//                         root 0 and squarefreeness of the cofactor (distinct reduced points off {f = 0}).
// Output: lines "DEG d ...", optional "CHAIN {...}", "CHARPOLY {...}", and a final "RESULT {...}" (JSON).
//
// Build: c++ -O2 -std=c++20 -pthread src/w6_conic_macaulay.cpp -o .build_cache/w6_conic_macaulay

#include <algorithm>
#include <atomic>
#include <chrono>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

static int P = 251;
static int NV = 0;
static int W[16];
static int INVTAB[256];

[[noreturn]] static void fatal(const std::string& msg) {
    std::fprintf(stderr, "FATAL: %s\n", msg.c_str());
    std::fflush(stderr);
    std::exit(3);
}
static int powmod(int a, int e) {
    long long r = 1, b = ((a % P) + P) % P;
    while (e) {
        if (e & 1) r = r * b % P;
        b = b * b % P;
        e >>= 1;
    }
    return (int)r;
}

struct Mon {
    uint64_t lo = 0, hi = 0;     // 8 bits per exponent; variables 0..7 in lo, 8..15 in hi
    inline int get(int i) const { return i < 8 ? (int)((lo >> (8 * i)) & 0xFF) : (int)((hi >> (8 * (i - 8))) & 0xFF); }
    inline void inc(int i) { if (i < 8) lo += 1ULL << (8 * i); else hi += 1ULL << (8 * (i - 8)); }
    inline void dec(int i) { if (i < 8) lo -= 1ULL << (8 * i); else hi -= 1ULL << (8 * (i - 8)); }
    bool operator==(const Mon& o) const { return lo == o.lo && hi == o.hi; }
};
struct MonHash {
    size_t operator()(const Mon& m) const {
        uint64_t x = m.lo * 0x9E3779B97F4A7C15ULL ^ (m.hi + 0x632BE59BD9B4E019ULL) * 0xC2B2AE3D27D4EB4FULL;
        x ^= x >> 29;
        x *= 0xBF58476D1CE4E5B9ULL;
        x ^= x >> 32;
        return (size_t)x;
    }
};
// term order inside one weighted degree: reverse lexicographic, the last variable is the smallest
// (a < b iff at the last variable where they differ a has the LARGER exponent)
static inline bool monLess(const Mon& a, const Mon& b) { return a.hi != b.hi ? a.hi > b.hi : a.lo > b.lo; }
static int monDeg(const Mon& m) {
    int d = 0;
    for (int i = 0; i < NV; ++i) d += W[i] * m.get(i);
    return d;
}
typedef std::unordered_map<Mon, int, MonHash> MonMap;

struct Poly {
    std::vector<Mon> m;
    std::vector<int> c;
    int deg = 0;
    bool mono = false;
};

struct DegTab {
    std::vector<Mon> S;                              // standard monomials, ascending
    MonMap sidx;                                     // standard monomial -> index
    MonMap nidx;                                     // stored non-standard monomial -> row
    std::vector<std::unique_ptr<uint8_t[]>> rows;    // normal forms (length |S|)
    bool done = false;
};

struct Ref {            // normal form reference: standard (idx >= 0) or dense vector
    int idx = -1;
    const uint8_t* vec = nullptr;
};

static inline void axpy(uint32_t* acc, const uint8_t* v, uint32_t c, size_t n) {
    for (size_t k = 0; k < n; ++k) acc[k] += c * (uint32_t)v[k];
}
static inline void reduceAcc(uint32_t* acc, size_t n) {
    for (size_t k = 0; k < n; ++k) acc[k] %= (uint32_t)P;
}

struct Engine {
    std::vector<Poly> gens;
    std::vector<std::unique_ptr<DegTab>> tab;
    int threads = 1;
    int maxdeg = 0;
    bool verbose = true;
    std::vector<long long> hf, newlead, tentn, candn, loldn, routesn;
    uint64_t memo_count = 0;

    DegTab& T(int d) { return *tab[d]; }
    bool isStd(int d, const Mon& m) { return tab[d]->sidx.find(m) != tab[d]->sidx.end(); }

    // general normal form of a monomial of degree d (tables of degrees <= d complete); memoised
    Ref nf(int d, const Mon& m) {
        DegTab& t = *tab[d];
        auto it = t.sidx.find(m);
        if (it != t.sidx.end()) return Ref{it->second, nullptr};
        auto jt = t.nidx.find(m);
        if (jt != t.nidx.end()) return Ref{-1, t.rows[jt->second].get()};
        // not stored: rewrite through the first variable dividing m
        int k = -1;
        for (int i = 0; i < NV; ++i)
            if (m.get(i)) { k = i; break; }
        if (k < 0) fatal("nf: the monomial 1 is not standard (unit ideal)");
        Mon q = m;
        q.dec(k);
        Ref u = nf(d - W[k], q);
        size_t n = t.S.size();
        std::vector<uint32_t> acc(n, 0);
        DegTab& lo = *tab[d - W[k]];
        auto addProd = [&](const Mon& s, uint32_t c) {            // acc += c * NF(x_k s), s standard of degree d - w_k
            Mon ms = s;
            ms.inc(k);
            auto a = t.sidx.find(ms);
            if (a != t.sidx.end()) { acc[a->second] += c; return; }
            auto b = t.nidx.find(ms);
            if (b == t.nidx.end()) fatal("nf: a candidate monomial has no stored normal form");
            axpy(acc.data(), t.rows[b->second].get(), c, n);
        };
        if (u.idx >= 0) addProd(lo.S[u.idx], 1);
        else {
            size_t cnt = 0;
            for (size_t s = 0; s < lo.S.size(); ++s) {
                uint32_t c = u.vec[s];
                if (!c) continue;
                addProd(lo.S[s], c);
                if (++cnt % 60000 == 0) reduceAcc(acc.data(), n);
            }
        }
        reduceAcc(acc.data(), n);
        std::unique_ptr<uint8_t[]> row(new uint8_t[n ? n : 1]);
        for (size_t x = 0; x < n; ++x) row[x] = (uint8_t)acc[x];
        t.nidx.emplace(m, (int)t.rows.size());
        t.rows.push_back(std::move(row));
        ++memo_count;
        return Ref{-1, t.rows.back().get()};
    }

    void step(int D) {
        auto t0 = std::chrono::steady_clock::now();
        DegTab& t = *tab[D];
        if (D == 0) {
            bool unit = false;
            for (auto& g : gens)
                if (g.deg == 0) unit = true;
            if (!unit) {
                Mon one;
                t.S.push_back(one);
                t.sidx.emplace(one, 0);
            }
            t.done = true;
            hf[D] = (long long)t.S.size();
            if (verbose) std::printf("DEG 0 cand=1 tent=1 lold=0 routes=0 newlead=%d hf=%lld time=0.00\n", unit ? 1 : 0, hf[D]);
            return;
        }
        // 1. candidates x_i s
        std::vector<Mon> cand;
        MonMap cidx;
        for (int i = 0; i < NV; ++i) {
            int d1 = D - W[i];
            if (d1 < 0) continue;
            for (const Mon& s : tab[d1]->S) {
                Mon m = s;
                m.inc(i);
                if (cidx.emplace(m, (int)cand.size()).second) cand.push_back(m);
            }
        }
        size_t nc = cand.size();
        // monomial generators of this degree: dead monomials (normal form 0)
        MonMap deadgen;
        for (auto& g : gens)
            if (g.mono && g.deg == D) deadgen.emplace(g.m[0], 1);
        // 2. classify: cls = 0 tentative, 1 old non-standard (route[c] = first variable with non-standard divisor), 2 dead
        std::vector<int8_t> cls(nc, 0), route(nc, -1);
        for (size_t c = 0; c < nc; ++c) {
            const Mon& m = cand[c];
            for (int k = 0; k < NV; ++k) {
                if (!m.get(k)) continue;
                Mon q = m;
                q.dec(k);
                if (!isStd(D - W[k], q)) { cls[c] = 1; route[c] = (int8_t)k; break; }
            }
            if (cls[c] == 0 && deadgen.find(m) != deadgen.end()) cls[c] = 2;
        }
        // 3. tentative monomials, ascending
        std::vector<int> tentList, loldList;
        for (size_t c = 0; c < nc; ++c) {
            if (cls[c] == 0) tentList.push_back((int)c);
            else if (cls[c] == 1) loldList.push_back((int)c);
        }
        std::sort(tentList.begin(), tentList.end(), [&](int a, int b) { return monLess(cand[a], cand[b]); });
        std::sort(loldList.begin(), loldList.end(), [&](int a, int b) { return monLess(cand[a], cand[b]); });
        size_t nT = tentList.size(), nL = loldList.size();
        std::vector<int> code(nc, INT_MIN);          // >= 0: tentative index; -(l+1): old non-standard row l; INT_MIN: dead
        for (size_t x = 0; x < nT; ++x) code[tentList[x]] = (int)x;
        for (size_t x = 0; x < nL; ++x) code[loldList[x]] = -((int)x + 1);
        // multiplication codes: mul[i][s] = code of x_i s for s in S_{D - w_i}
        std::vector<std::vector<int>> mul(NV);
        for (int i = 0; i < NV; ++i) {
            int d1 = D - W[i];
            if (d1 < 0) continue;
            auto& S1 = tab[d1]->S;
            mul[i].resize(S1.size());
            for (size_t s = 0; s < S1.size(); ++s) {
                Mon m = S1[s];
                m.inc(i);
                mul[i][s] = code[cidx.find(m)->second];
            }
        }
        // 4. old non-standard candidates, ascending: x_k NF(m / x_k) on the tentative monomials
        std::vector<std::unique_ptr<uint8_t[]>> lrow(nL);
        // acc += x_k * (normal form u of degree D - w_k), in tentative coordinates
        auto mulInto = [&](uint32_t* acc, int k, const Ref& u) {
            const std::vector<int>& mk = mul[k];
            if (u.idx >= 0) {
                int cd = mk[u.idx];
                if (cd >= 0) acc[cd] += 1;
                else if (cd != INT_MIN) axpy(acc, lrow[-cd - 1].get(), 1, nT);
                return;
            }
            size_t n1 = mk.size(), cnt = 0;
            for (size_t s = 0; s < n1; ++s) {
                uint32_t c = u.vec[s];
                if (!c) continue;
                int cd = mk[s];
                if (cd >= 0) acc[cd] += c;
                else if (cd != INT_MIN) {
                    axpy(acc, lrow[-cd - 1].get(), c, nT);
                    if (++cnt % 60000 == 0) reduceAcc(acc, nT);
                }
            }
        };
        {
            std::vector<uint32_t> acc(nT ? nT : 1);
            for (size_t x = 0; x < nL; ++x) {
                int c = loldList[x];
                int k = route[c];
                Mon q = cand[c];
                q.dec(k);
                Ref u = nf(D - W[k], q);
                if (u.idx >= 0) fatal("step 4: the route divisor is standard");
                std::fill(acc.begin(), acc.end(), 0u);
                mulInto(acc.data(), k, u);
                reduceAcc(acc.data(), nT);
                lrow[x].reset(new uint8_t[nT ? nT : 1]);
                for (size_t y = 0; y < nT; ++y) lrow[x][y] = (uint8_t)acc[y];
            }
        }
        // tentative-coordinate vector of an arbitrary monomial of degree D (cached for non-candidates)
        MonMap extraIdx;
        std::vector<std::unique_ptr<uint8_t[]>> extraRow;
        std::vector<int8_t> extraRoute;
        auto tentVec = [&](const Mon& m, int& unitIdx, bool& dead, int* baseRoute) -> const uint8_t* {
            unitIdx = -1;
            dead = false;
            auto it = cidx.find(m);
            if (it != cidx.end()) {
                int cd = code[it->second];
                if (baseRoute) *baseRoute = route[it->second];
                if (cd >= 0) { unitIdx = cd; return nullptr; }
                if (cd == INT_MIN) { dead = true; return nullptr; }
                return lrow[-cd - 1].get();
            }
            auto jt = extraIdx.find(m);
            if (jt != extraIdx.end()) {
                if (baseRoute) *baseRoute = extraRoute[jt->second];
                return extraRow[jt->second].get();
            }
            int k = -1;
            for (int i = 0; i < NV; ++i)
                if (m.get(i)) { k = i; break; }
            Mon q = m;
            q.dec(k);
            Ref u = nf(D - W[k], q);
            std::vector<uint32_t> acc(nT ? nT : 1, 0u);
            mulInto(acc.data(), k, u);
            reduceAcc(acc.data(), nT);
            std::unique_ptr<uint8_t[]> row(new uint8_t[nT ? nT : 1]);
            for (size_t y = 0; y < nT; ++y) row[y] = (uint8_t)acc[y];
            extraIdx.emplace(m, (int)extraRow.size());
            extraRow.push_back(std::move(row));
            extraRoute.push_back((int8_t)k);
            if (baseRoute) *baseRoute = k;
            return extraRow.back().get();
        };
        // 5. relations on the tentative monomials; echelon basis with the largest monomial as pivot
        std::vector<int> pivRow(nT, -1);
        std::vector<std::unique_ptr<uint8_t[]>> basis;
        std::vector<int> basisPiv;
        auto insertRel = [&](std::vector<uint32_t>& v) {         // v: entries below 2^16 on entry (lazy reduction inside)
            size_t cnt = 0;
            for (long long k = (long long)nT - 1; k >= 0; --k) {
                uint32_t x = v[k] % (uint32_t)P;
                v[k] = x;
                if (!x) continue;
                int r = pivRow[k];
                if (r < 0) {
                    uint32_t inv = (uint32_t)INVTAB[x];
                    std::unique_ptr<uint8_t[]> row(new uint8_t[nT]);
                    for (long long y = 0; y <= k; ++y) row[y] = (uint8_t)(((v[y] % (uint32_t)P) * inv) % (uint32_t)P);
                    for (size_t y = (size_t)k + 1; y < nT; ++y) row[y] = 0;
                    pivRow[k] = (int)basis.size();
                    basis.push_back(std::move(row));
                    basisPiv.push_back((int)k);
                    return true;
                }
                axpy(v.data(), basis[r].get(), (uint32_t)P - x, (size_t)k + 1);
                if (++cnt % 60000 == 0) reduceAcc(v.data(), (size_t)k + 1);
            }
            return false;
        };
        std::vector<uint32_t> work(nT ? nT : 1);
        // 5a. generators of degree D
        for (auto& g : gens) {
            if (g.deg != D) continue;
            if (g.mono) {
                auto it = cidx.find(g.m[0]);
                if (it != cidx.end() && cls[it->second] != 1) continue;      // dead tentative monomial, or not tentative-class 1
                int ui;
                bool dd;
                const uint8_t* v = tentVec(g.m[0], ui, dd, nullptr);
                if (dd) continue;
                std::fill(work.begin(), work.end(), 0u);
                if (ui >= 0) work[ui] = 1;
                else for (size_t y = 0; y < nT; ++y) work[y] = v[y];
                insertRel(work);
                continue;
            }
            std::vector<uint32_t> acc(nT ? nT : 1, 0u);
            size_t cnt = 0;
            for (size_t x = 0; x < g.m.size(); ++x) {
                int ui;
                bool dd;
                const uint8_t* v = tentVec(g.m[x], ui, dd, nullptr);
                if (dd) continue;
                uint32_t c = (uint32_t)g.c[x];
                if (ui >= 0) acc[ui] += c;
                else {
                    axpy(acc.data(), v, c, nT);
                    if (++cnt % 60000 == 0) reduceAcc(acc.data(), nT);
                }
            }
            reduceAcc(acc.data(), nT);
            for (size_t y = 0; y < nT; ++y) work[y] = acc[y];
            insertRel(work);
        }
        // 5b. the monomials x_i x_j t (t standard, i < j): every non-standard route other than the base route
        struct Task { Mon m; int k; Ref u; const uint8_t* base; int baseUnit; bool baseDead; };
        std::vector<Task> tasks;
        {
            MonMap seen;
            for (int i = 0; i < NV; ++i)
                for (int j = i + 1; j < NV; ++j) {
                    int d2 = D - W[i] - W[j];
                    if (d2 < 0) continue;
                    for (const Mon& s : tab[d2]->S) {
                        Mon m = s;
                        m.inc(i);
                        m.inc(j);
                        if (!seen.emplace(m, 1).second) continue;
                        // routes
                        int nonstd[16], nn = 0;
                        for (int k = 0; k < NV; ++k) {
                            if (!m.get(k)) continue;
                            Mon q = m;
                            q.dec(k);
                            if (!isStd(D - W[k], q)) nonstd[nn++] = k;
                        }
                        if (nn == 0) continue;                        // tentative (or dead) monomial: no relation
                        int ui, br = -1;
                        bool dd;
                        const uint8_t* base = tentVec(m, ui, dd, &br);
                        if (br < 0) fatal("step 5b: no base route");
                        for (int x = 0; x < nn; ++x) {
                            int k = nonstd[x];
                            if (k == br) continue;
                            Mon q = m;
                            q.dec(k);
                            Ref u = nf(D - W[k], q);
                            if (u.idx >= 0) fatal("step 5b: non-standard divisor reported standard");
                            tasks.push_back(Task{m, k, u, base, ui, dd});
                        }
                    }
                }
        }
        size_t nTasks = tasks.size();
        if (nTasks && nT) {
            const size_t BATCH = 512;
            std::vector<std::vector<uint8_t>> buf(BATCH, std::vector<uint8_t>(nT));
            std::vector<char> nonzero(BATCH);
            for (size_t b0 = 0; b0 < nTasks; b0 += BATCH) {
                size_t b1 = std::min(nTasks, b0 + BATCH);
                std::atomic<size_t> next{b0};
                auto worker = [&]() {
                    std::vector<uint32_t> acc(nT);
                    while (true) {
                        size_t x = next.fetch_add(1);
                        if (x >= b1) break;
                        const Task& tk = tasks[x];
                        std::fill(acc.begin(), acc.end(), 0u);
                        mulInto(acc.data(), tk.k, tk.u);
                        reduceAcc(acc.data(), nT);
                        bool nz = false;
                        uint8_t* out = buf[x - b0].data();
                        if (tk.base) {
                            for (size_t y = 0; y < nT; ++y) {
                                uint32_t v = (acc[y] + (uint32_t)P - tk.base[y]) % (uint32_t)P;
                                out[y] = (uint8_t)v;
                                nz |= v != 0;
                            }
                        } else {
                            if (tk.baseUnit >= 0) acc[tk.baseUnit] = (acc[tk.baseUnit] + (uint32_t)P - 1) % (uint32_t)P;
                            for (size_t y = 0; y < nT; ++y) {
                                out[y] = (uint8_t)acc[y];
                                nz |= acc[y] != 0;
                            }
                        }
                        nonzero[x - b0] = nz;
                    }
                };
                int nth = (int)std::min<size_t>((size_t)threads, b1 - b0);
                if (nth <= 1) worker();
                else {
                    std::vector<std::thread> pool;
                    for (int q = 0; q < nth; ++q) pool.emplace_back(worker);
                    for (auto& th : pool) th.join();
                }
                for (size_t x = b0; x < b1; ++x) {
                    if (!nonzero[x - b0]) continue;
                    const uint8_t* src = buf[x - b0].data();
                    for (size_t y = 0; y < nT; ++y) work[y] = src[y];
                    insertRel(work);
                }
            }
        }
        // 6. reduced echelon form (ascending pivots), new leading monomials, standard monomials
        size_t nB = basis.size();
        std::vector<int> order(nB);
        for (size_t x = 0; x < nB; ++x) order[x] = (int)x;
        std::sort(order.begin(), order.end(), [&](int a, int b) { return basisPiv[a] < basisPiv[b]; });
        for (size_t oi = 0; oi < nB; ++oi) {
            int r = order[oi];
            uint8_t* row = basis[r].get();
            int pk = basisPiv[r];
            std::vector<uint32_t> acc(pk + 1);
            for (int y = 0; y <= pk; ++y) acc[y] = row[y];
            bool changed = false;
            for (size_t oj = 0; oj < oi; ++oj) {
                int r2 = order[oj];
                int p2 = basisPiv[r2];
                uint32_t c = row[p2];
                if (!c) continue;
                axpy(acc.data(), basis[r2].get(), (uint32_t)P - c, (size_t)p2 + 1);
                changed = true;
                if ((oj & 0x3FF) == 0x3FF) reduceAcc(acc.data(), (size_t)pk + 1);
            }
            if (changed) {
                reduceAcc(acc.data(), (size_t)pk + 1);
                for (int y = 0; y <= pk; ++y) row[y] = (uint8_t)acc[y];
            }
        }
        std::vector<int> newIdx(nT, -1);
        for (size_t x = 0; x < nT; ++x) {
            if (pivRow[x] >= 0) continue;
            newIdx[x] = (int)t.S.size();
            t.S.push_back(cand[tentList[x]]);
        }
        size_t nS = t.S.size();
        for (size_t x = 0; x < nS; ++x) t.sidx.emplace(t.S[x], (int)x);
        // 7. final normal forms on S_D
        std::vector<int> pivCols;
        for (size_t x = 0; x < nT; ++x)
            if (pivRow[x] >= 0) pivCols.push_back((int)x);
        // new leading monomials: NF = - (row restricted to S_D)
        std::vector<const uint8_t*> leadNF(nT, nullptr);
        for (int x : pivCols) {
            const uint8_t* row = basis[pivRow[x]].get();
            std::unique_ptr<uint8_t[]> nfrow(new uint8_t[nS ? nS : 1]);
            for (size_t y = 0; y < nS; ++y) nfrow[y] = 0;
            for (int y = 0; y < x; ++y)
                if (newIdx[y] >= 0 && row[y]) nfrow[newIdx[y]] = (uint8_t)((P - row[y]) % P);
            leadNF[x] = nfrow.get();
            t.nidx.emplace(cand[tentList[x]], (int)t.rows.size());
            t.rows.push_back(std::move(nfrow));
        }
        auto convert = [&](const uint8_t* v) {
            std::unique_ptr<uint8_t[]> out(new uint8_t[nS ? nS : 1]);
            if (pivCols.empty()) {
                for (size_t y = 0; y < nT; ++y) out[newIdx[y]] = v[y];
                return out;
            }
            std::vector<uint32_t> acc(nS ? nS : 1, 0u);
            for (size_t y = 0; y < nT; ++y)
                if (newIdx[y] >= 0) acc[newIdx[y]] = v[y];
            size_t cnt = 0;
            for (int x : pivCols) {
                uint32_t c = v[x];
                if (!c) continue;
                axpy(acc.data(), leadNF[x], c, nS);
                if (++cnt % 60000 == 0) reduceAcc(acc.data(), nS);
            }
            reduceAcc(acc.data(), nS);
            for (size_t y = 0; y < nS; ++y) out[y] = (uint8_t)acc[y];
            return out;
        };
        for (size_t x = 0; x < nL; ++x) {
            t.nidx.emplace(cand[loldList[x]], (int)t.rows.size());
            t.rows.push_back(convert(lrow[x].get()));
            lrow[x].reset();
        }
        for (auto& kv : extraIdx) {
            t.nidx.emplace(kv.first, (int)t.rows.size());
            t.rows.push_back(convert(extraRow[kv.second].get()));
        }
        // dead monomials (monomial generators of this degree that were tentative): normal form 0
        for (size_t c = 0; c < nc; ++c) {
            if (cls[c] != 2) continue;
            std::unique_ptr<uint8_t[]> z(new uint8_t[nS ? nS : 1]);
            for (size_t y = 0; y < nS; ++y) z[y] = 0;
            t.nidx.emplace(cand[c], (int)t.rows.size());
            t.rows.push_back(std::move(z));
        }
        t.done = true;
        hf[D] = (long long)nS;
        newlead[D] = (long long)pivCols.size();
        tentn[D] = (long long)nT;
        candn[D] = (long long)nc;
        loldn[D] = (long long)nL;
        routesn[D] = (long long)nTasks;
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (verbose) {
            std::printf("DEG %d cand=%zu tent=%zu lold=%zu routes=%zu newlead=%zu hf=%zu time=%.2f\n", D, nc, nT, nL, nTasks, pivCols.size(), nS, el);
            std::fflush(stdout);
        }
    }

    void run() {
        tab.clear();
        for (int d = 0; d <= maxdeg; ++d) tab.emplace_back(new DegTab());
        hf.assign(maxdeg + 1, 0);
        newlead.assign(maxdeg + 1, 0);
        tentn.assign(maxdeg + 1, 0);
        candn.assign(maxdeg + 1, 0);
        loldn.assign(maxdeg + 1, 0);
        routesn.assign(maxdeg + 1, 0);
        for (int d = 0; d <= maxdeg; ++d) step(d);
    }

    // dense matrix of the multiplication by sum_i mu_i x_i (variables of weight wt) from degree d to d + wt
    std::vector<std::vector<uint8_t>> mulMatrix(int d, const std::vector<int>& mu, int wt) {
        DegTab& a = *tab[d];
        DegTab& b = *tab[d + wt];
        size_t n0 = a.S.size(), n1 = b.S.size();
        std::vector<std::vector<uint8_t>> M(n0, std::vector<uint8_t>(n1, 0));
        std::vector<uint32_t> acc(n1 ? n1 : 1);
        for (size_t s = 0; s < n0; ++s) {
            std::fill(acc.begin(), acc.end(), 0u);
            for (int i = 0; i < NV; ++i) {
                if (W[i] != wt || !mu[i]) continue;
                Mon m = a.S[s];
                m.inc(i);
                Ref r = nf(d + wt, m);
                if (r.idx >= 0) acc[r.idx] += (uint32_t)mu[i];
                else axpy(acc.data(), r.vec, (uint32_t)mu[i], n1);
            }
            for (size_t y = 0; y < n1; ++y) M[s][y] = (uint8_t)(acc[y] % (uint32_t)P);
        }
        return M;
    }
};

// ------------------------------------------------------------------------------------------------------------
// dense linear algebra mod P
// ------------------------------------------------------------------------------------------------------------
typedef std::vector<std::vector<uint8_t>> Mat;
static Mat matMul(const Mat& A, const Mat& B) {
    size_t n = A.size(), m = B.size(), k = m ? B[0].size() : 0;
    Mat C(n, std::vector<uint8_t>(k, 0));
    std::vector<uint32_t> acc(k ? k : 1);
    for (size_t i = 0; i < n; ++i) {
        std::fill(acc.begin(), acc.end(), 0u);
        size_t cnt = 0;
        for (size_t j = 0; j < m; ++j) {
            uint32_t c = A[i][j];
            if (!c) continue;
            axpy(acc.data(), B[j].data(), c, k);
            if (++cnt % 60000 == 0) reduceAcc(acc.data(), k);
        }
        for (size_t y = 0; y < k; ++y) C[i][y] = (uint8_t)(acc[y] % (uint32_t)P);
    }
    return C;
}
static size_t matRank(Mat A) {
    size_t n = A.size(), m = n ? A[0].size() : 0, r = 0;
    for (size_t c = 0; c < m && r < n; ++c) {
        size_t piv = n;
        for (size_t i = r; i < n; ++i)
            if (A[i][c]) { piv = i; break; }
        if (piv == n) continue;
        std::swap(A[r], A[piv]);
        int inv = INVTAB[A[r][c]];
        for (size_t y = c; y < m; ++y) A[r][y] = (uint8_t)((A[r][y] * inv) % P);
        for (size_t i = r + 1; i < n; ++i) {
            int f = A[i][c];
            if (!f) continue;
            int g = P - f;
            for (size_t y = c; y < m; ++y) A[i][y] = (uint8_t)((A[i][y] + g * A[r][y]) % P);
        }
        ++r;
    }
    return r;
}
// parallel versions for the large stable quotients (rows are independent in the product; in the rank every pivot
// step updates the rows below the pivot in parallel; lazy reduction in 32-bit accumulators)
static Mat matMulPar(const Mat& A, const Mat& B, int threads) {
    size_t n = A.size(), m = B.size(), k = m ? B[0].size() : 0;
    Mat C(n, std::vector<uint8_t>(k, 0));
    std::atomic<size_t> next{0};
    auto worker = [&]() {
        std::vector<uint32_t> acc(k ? k : 1);
        while (true) {
            size_t i = next.fetch_add(1);
            if (i >= n) break;
            std::fill(acc.begin(), acc.end(), 0u);
            size_t cnt = 0;
            for (size_t j = 0; j < m; ++j) {
                uint32_t c = A[i][j];
                if (!c) continue;
                axpy(acc.data(), B[j].data(), c, k);
                if (++cnt % 60000 == 0) reduceAcc(acc.data(), k);
            }
            for (size_t y = 0; y < k; ++y) C[i][y] = (uint8_t)(acc[y] % (uint32_t)P);
        }
    };
    std::vector<std::thread> pool;
    for (int t = 0; t < std::max(1, threads); ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();
    return C;
}
static size_t matRankPar(const Mat& A0, int threads) {
    size_t n = A0.size(), m = n ? A0[0].size() : 0, r = 0;
    std::vector<std::vector<uint32_t>> A(n, std::vector<uint32_t>(m));
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < m; ++j) A[i][j] = A0[i][j];
    std::vector<uint32_t> cnt(n, 0);                 // number of unreduced updates of each row
    std::vector<uint8_t> prow(m);
    for (size_t c = 0; c < m && r < n; ++c) {
        size_t piv = n;
        for (size_t i = r; i < n; ++i)
            if (A[i][c] % (uint32_t)P) { piv = i; break; }
        if (piv == n) continue;
        std::swap(A[r], A[piv]);
        std::swap(cnt[r], cnt[piv]);
        uint32_t inv = (uint32_t)INVTAB[A[r][c] % (uint32_t)P];
        for (size_t y = c; y < m; ++y) prow[y] = (uint8_t)(((A[r][y] % (uint32_t)P) * inv) % (uint32_t)P);
        std::atomic<size_t> next{r + 1};
        auto worker = [&]() {
            while (true) {
                size_t i0 = next.fetch_add(64);
                if (i0 >= n) break;
                size_t i1 = std::min(n, i0 + 64);
                for (size_t i = i0; i < i1; ++i) {
                    uint32_t f = A[i][c] % (uint32_t)P;
                    if (!f) continue;
                    axpy(A[i].data() + c, prow.data() + c, (uint32_t)P - f, m - c);
                    if (++cnt[i] % 60000 == 0) reduceAcc(A[i].data() + c, m - c);
                }
            }
        };
        size_t rows = n - r - 1;
        int nth = (rows * (m - c) < (size_t)1 << 18) ? 1 : std::max(1, threads);
        if (nth <= 1) worker();
        else {
            std::vector<std::thread> pool;
            for (int t = 0; t < nth; ++t) pool.emplace_back(worker);
            for (auto& th : pool) th.join();
        }
        ++r;
    }
    return r;
}
static bool matInverse(const Mat& A, Mat& inv) {
    size_t n = A.size();
    std::vector<std::vector<int>> M(n, std::vector<int>(2 * n, 0));
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) M[i][j] = A[i][j];
        M[i][n + i] = 1;
    }
    for (size_t c = 0; c < n; ++c) {
        size_t piv = n;
        for (size_t i = c; i < n; ++i)
            if (M[i][c]) { piv = i; break; }
        if (piv == n) return false;
        std::swap(M[c], M[piv]);
        int iv = INVTAB[M[c][c]];
        for (size_t y = 0; y < 2 * n; ++y) M[c][y] = M[c][y] * iv % P;
        for (size_t i = 0; i < n; ++i) {
            if (i == c || !M[i][c]) continue;
            int g = P - M[i][c];
            for (size_t y = 0; y < 2 * n; ++y) M[i][y] = (M[i][y] + g * M[c][y]) % P;
        }
    }
    inv.assign(n, std::vector<uint8_t>(n, 0));
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) inv[i][j] = (uint8_t)M[i][n + j];
    return true;
}
// characteristic polynomial det(x I - A), coefficients low to high (Hessenberg reduction)
static std::vector<int> charPoly(const Mat& A0) {
    size_t n = A0.size();
    std::vector<std::vector<int>> A(n, std::vector<int>(n));
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) A[i][j] = A0[i][j];
    for (size_t k = 0; k + 2 < n; ++k) {
        size_t piv = n;
        for (size_t i = k + 1; i < n; ++i)
            if (A[i][k]) { piv = i; break; }
        if (piv == n) continue;
        if (piv != k + 1) {
            std::swap(A[k + 1], A[piv]);
            for (size_t i = 0; i < n; ++i) std::swap(A[i][k + 1], A[i][piv]);
        }
        int inv = INVTAB[A[k + 1][k]];
        for (size_t j = k + 2; j < n; ++j) {
            int f = A[j][k] * inv % P;
            if (!f) continue;
            int g = P - f;
            for (size_t y = 0; y < n; ++y) A[j][y] = (A[j][y] + g * A[k + 1][y]) % P;
            for (size_t i = 0; i < n; ++i) A[i][k + 1] = (A[i][k + 1] + f * A[i][j]) % P;
        }
    }
    std::vector<std::vector<int>> polys(n + 1);
    polys[0] = {1};
    for (size_t m = 1; m <= n; ++m) {
        std::vector<int> nw(m + 1, 0);
        const std::vector<int>& prev = polys[m - 1];
        int amm = A[m - 1][m - 1];
        for (size_t i = 0; i < prev.size(); ++i) {
            nw[i + 1] = (nw[i + 1] + prev[i]) % P;
            nw[i] = (nw[i] + (P - amm) * prev[i]) % P;
        }
        int prod = 1;
        for (size_t i = m - 1; i >= 1; --i) {
            prod = prod * A[i][i - 1] % P;
            int coef = A[i - 1][m - 1] * prod % P;
            if (coef) {
                const std::vector<int>& q = polys[i - 1];
                for (size_t x = 0; x < q.size(); ++x) nw[x] = (nw[x] + (P - coef) * q[x]) % P;
            }
        }
        polys[m] = nw;
    }
    return polys[n];
}
static void ptrim(std::vector<int>& a) {
    while (!a.empty() && a.back() == 0) a.pop_back();
}
static std::vector<int> pmodp(std::vector<int> a, const std::vector<int>& b) {
    ptrim(a);
    int inv = INVTAB[b.back()];
    while (a.size() >= b.size()) {
        int f = a.back() * inv % P;
        size_t s = a.size() - b.size();
        for (size_t i = 0; i < b.size(); ++i) a[s + i] = (a[s + i] + (P - f) * b[i]) % P;
        ptrim(a);
    }
    return a;
}
static std::vector<int> pgcd(std::vector<int> a, std::vector<int> b) {
    ptrim(a);
    ptrim(b);
    while (!b.empty()) {
        std::vector<int> r = pmodp(a, b);
        a = b;
        b = r;
    }
    return a;
}

// ------------------------------------------------------------------------------------------------------------
// plain Macaulay matrices
// ------------------------------------------------------------------------------------------------------------
static void enumMons(int var, int rem, Mon& cur, std::vector<Mon>& out) {
    if (var == NV) {
        if (rem == 0) out.push_back(cur);
        return;
    }
    for (int e = 0; e * W[var] <= rem; ++e) {
        enumMons(var + 1, rem - e * W[var], cur, out);
        cur.inc(var);
    }
    for (int e = 0; e * W[var] <= rem; ++e) cur.dec(var);
}
static long long plainHF(const std::vector<Poly>& gens, int D, long long limit, long long& nmon, long long& nrows) {
    std::vector<std::vector<Mon>> mons(D + 1);
    for (int d = 0; d <= D; ++d) {
        Mon cur;
        enumMons(0, d, cur, mons[d]);
    }
    size_t n = mons[D].size();
    nmon = (long long)n;
    if ((long long)n > limit) return -1;
    MonMap idx;
    for (size_t x = 0; x < n; ++x) idx.emplace(mons[D][x], (int)x);
    std::vector<std::vector<uint8_t>> piv;       // pivot rows (normalised), by pivot column
    std::vector<int> pivOf(n, -1);
    std::vector<int> row(n);
    long long rank = 0;
    nrows = 0;
    for (const Poly& g : gens) {
        if (g.deg > D) continue;
        for (const Mon& mm : mons[D - g.deg]) {
            ++nrows;
            std::fill(row.begin(), row.end(), 0);
            for (size_t x = 0; x < g.m.size(); ++x) {
                Mon q;
                q.lo = g.m[x].lo + mm.lo;
                q.hi = g.m[x].hi + mm.hi;
                row[idx.find(q)->second] = g.c[x];
            }
            for (size_t c = 0; c < n; ++c) {
                if (!row[c]) continue;
                int r = pivOf[c];
                if (r < 0) {
                    int inv = INVTAB[row[c]];
                    std::vector<uint8_t> pr(n, 0);
                    for (size_t y = c; y < n; ++y) pr[y] = (uint8_t)(row[y] * inv % P);
                    pivOf[c] = (int)piv.size();
                    piv.push_back(std::move(pr));
                    ++rank;
                    break;
                }
                int f = P - row[c];
                const uint8_t* pr = piv[r].data();
                for (size_t y = c; y < n; ++y) row[y] = (row[y] + f * pr[y]) % P;
            }
            if (rank == (long long)n) return 0;
        }
    }
    return (long long)n - rank;
}

// ------------------------------------------------------------------------------------------------------------
static std::string argOpt(int argc, char** argv, const std::string& name, const std::string& def) {
    std::string pre = "--" + name + "=";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a.rfind(pre, 0) == 0) return a.substr(pre.size());
    }
    return def;
}
static std::vector<long long> splitInts(const std::string& s) {
    std::vector<long long> out;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ':')) out.push_back(std::atoll(tok.c_str()));
    return out;
}
static std::string jsonList(const std::vector<long long>& v) {
    std::ostringstream o;
    o << "[";
    for (size_t i = 0; i < v.size(); ++i) o << (i ? "," : "") << v[i];
    o << "]";
    return o.str();
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: w6_conic_macaulay SYSTEM --maxdeg=D [--mode=nf|plain] [--threads=T] [--chain=D0:K[:seed]] [--pchain=D0:EXP[:seed]] [--charpoly=D0[:seed]] [--plainlimit=N] [--quiet=1]\n");
        return 2;
    }
    std::ifstream in(argv[1]);
    if (!in) fatal("cannot open the system file");
    std::vector<Poly> gens;
    std::string tok;
    while (in >> tok) {
        if (tok == "p") in >> P;
        else if (tok == "nvars") { in >> NV; if (NV < 1 || NV > 16) fatal("nvars out of range"); }
        else if (tok == "weights") { for (int i = 0; i < NV; ++i) in >> W[i]; }
        else if (tok == "poly") {
            int nt;
            in >> nt;
            Poly g;
            for (int x = 0; x < nt; ++x) {
                int c;
                in >> c;
                Mon m;
                for (int i = 0; i < NV; ++i) { int e; in >> e; for (int y = 0; y < e; ++y) m.inc(i); }
                c = ((c % P) + P) % P;
                if (c) { g.m.push_back(m); g.c.push_back(c); }
            }
            if (g.m.empty()) continue;                       // the zero polynomial
            g.deg = monDeg(g.m[0]);
            for (auto& m : g.m) if (monDeg(m) != g.deg) fatal("a generator is not weighted homogeneous");
            gens.push_back(g);
        } else if (tok == "mono") {
            Poly g;
            Mon m;
            for (int i = 0; i < NV; ++i) { int e; in >> e; for (int y = 0; y < e; ++y) m.inc(i); }
            g.m.push_back(m);
            g.c.push_back(1);
            g.deg = monDeg(m);
            g.mono = true;
            gens.push_back(g);
        } else if (tok == "end") break;
        else fatal("unknown token " + tok);
    }
    if (P < 2 || P > 251) fatal("the prime must be below 256");
    for (int a = 1; a < P; ++a) INVTAB[a] = powmod(a, P - 2);
    int maxdeg = std::atoi(argOpt(argc, argv, "maxdeg", "10").c_str());
    std::string mode = argOpt(argc, argv, "mode", "nf");
    int threads = std::max(1, std::atoi(argOpt(argc, argv, "threads", "1").c_str()));
    bool quiet = argOpt(argc, argv, "quiet", "0") == "1";
    auto t0 = std::chrono::steady_clock::now();
    std::vector<long long> hf;
    if (mode == "plain") {
        long long limit = std::atoll(argOpt(argc, argv, "plainlimit", "20000").c_str());
        int reached = -1;
        for (int d = 0; d <= maxdeg; ++d) {
            long long nmon = 0, nrows = 0;
            long long h = plainHF(gens, d, limit, nmon, nrows);
            if (h < 0) break;
            hf.push_back(h);
            reached = d;
            if (!quiet) { std::printf("DEG %d mon=%lld rows=%lld hf=%lld\n", d, nmon, nrows, h); std::fflush(stdout); }
        }
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("RESULT {\"mode\":\"plain\",\"p\":%d,\"nvars\":%d,\"maxdeg\":%d,\"reached\":%d,\"hf\":%s,\"wall_s\":%.2f}\n", P, NV, maxdeg, reached, jsonList(hf).c_str(), el);
        return 0;
    }
    Engine E;
    E.gens = gens;
    E.threads = threads;
    E.maxdeg = maxdeg;
    E.verbose = !quiet;
    E.run();
    hf = E.hf;
    // analyses
    std::string chain = argOpt(argc, argv, "chain", "");
    if (!chain.empty()) {
        auto v = splitInts(chain);
        int D0 = (int)v[0], K = (int)v[1];
        unsigned seed = v.size() > 2 ? (unsigned)v[2] : 12345u;
        if (D0 + K > maxdeg) fatal("chain exceeds maxdeg");
        std::vector<int> mu(NV, 0);
        uint64_t st = seed * 6364136223846793005ULL + 1442695040888963407ULL;
        for (int i = 0; i < NV; ++i) {
            st = st * 6364136223846793005ULL + 1442695040888963407ULL;
            mu[i] = (W[i] == 1) ? 1 + (int)((st >> 33) % (uint64_t)(P - 1)) : 0;
        }
        std::vector<long long> ranks;
        Mat X;
        for (int k = 0; k < K; ++k) {
            Mat M = E.mulMatrix(D0 + k, mu, 1);
            X = (k == 0) ? M : matMul(X, M);
            ranks.push_back((long long)matRank(X));
        }
        std::printf("CHAIN {\"D0\":%d,\"K\":%d,\"dim_start\":%lld,\"dim_end\":%lld,\"ranks\":%s}\n", D0, K, E.hf[D0], E.hf[D0 + K], jsonList(ranks).c_str());
    }
    std::string pch = argOpt(argc, argv, "pchain", "");
    if (!pch.empty()) {
        // periodic chain: in the stable range S_{D0+2} = L S_{D0} (L the last variable), so the square of the
        // multiplication by a generic linear form f in the weight-1 variables is an endomorphism Op of (R/I)_{D0};
        // the ranks of Op, Op^2, Op^4, .. decrease to the length of the part of the scheme where f != 0.
        auto v = splitInts(pch);
        int D0 = (int)v[0], E2 = (int)v[1];
        unsigned seed = v.size() > 2 ? (unsigned)v[2] : 12345u;
        if (D0 + 2 > maxdeg) fatal("pchain exceeds maxdeg");
        std::vector<int> mu(NV, 0);
        uint64_t st = seed * 6364136223846793005ULL + 1442695040888963407ULL;
        for (int i = 0; i < NV; ++i) {
            st = st * 6364136223846793005ULL + 1442695040888963407ULL;
            mu[i] = (W[i] == 1) ? 1 + (int)((st >> 33) % (uint64_t)(P - 1)) : 0;
        }
        DegTab& ta = *E.tab[D0];
        DegTab& tc = *E.tab[D0 + 2];
        size_t n0 = ta.S.size();
        if (tc.S.size() != n0) fatal("pchain: the Hilbert function is not 2-periodic at D0");
        std::vector<int> perm(n0);
        for (size_t j = 0; j < n0; ++j) {
            Mon m = tc.S[j];
            if (!m.get(NV - 1)) fatal("pchain: a standard monomial of degree D0 + 2 is not divisible by the last variable");
            m.dec(NV - 1);
            auto it = ta.sidx.find(m);
            if (it == ta.sidx.end()) fatal("pchain: S_{D0+2} is not L S_{D0}");
            perm[j] = it->second;
        }
        Mat A1 = E.mulMatrix(D0, mu, 1), A2 = E.mulMatrix(D0 + 1, mu, 1);
        Mat Bm = matMulPar(A1, A2, threads);
        Mat Op(n0, std::vector<uint8_t>(n0, 0));
        for (size_t i = 0; i < n0; ++i)
            for (size_t j = 0; j < n0; ++j) Op[i][perm[j]] = Bm[i][j];
        std::vector<long long> exps, ranks;
        long long e = 1;
        while (true) {
            ranks.push_back((long long)matRankPar(Op, threads));
            exps.push_back(e);
            std::fprintf(stderr, "pchain: exponent %lld rank %lld\n", e, ranks.back());
            if (e >= E2) break;
            Op = matMulPar(Op, Op, threads);
            e *= 2;
        }
        std::printf("PCHAIN {\"D0\":%d,\"dim\":%zu,\"dim_next\":%lld,\"exponents\":%s,\"ranks\":%s}\n", D0, n0, E.hf[D0 + 1], jsonList(exps).c_str(), jsonList(ranks).c_str());
        std::fflush(stdout);
    }
    std::string cp = argOpt(argc, argv, "charpoly", "");
    if (!cp.empty()) {
        auto v = splitInts(cp);
        int D0 = (int)v[0];
        unsigned seed = v.size() > 1 ? (unsigned)v[1] : 777u;
        if (D0 + 2 > maxdeg) fatal("charpoly exceeds maxdeg");
        std::vector<int> mu(NV, 0), ml(NV, 0);
        uint64_t st = seed * 6364136223846793005ULL + 1442695040888963407ULL;
        for (int i = 0; i < NV; ++i) {
            st = st * 6364136223846793005ULL + 1442695040888963407ULL;
            mu[i] = (W[i] == 1) ? 1 + (int)((st >> 33) % (uint64_t)(P - 1)) : 0;
        }
        ml[NV - 1] = 1;
        if (W[NV - 1] != 2) fatal("charpoly needs a last variable of weight 2");
        Mat A1 = E.mulMatrix(D0, mu, 1), A2 = E.mulMatrix(D0 + 1, mu, 1), ML = E.mulMatrix(D0, ml, 2);
        Mat Mf = matMul(A1, A2), inv;
        bool okinv = ML.size() == (ML.empty() ? 0 : ML[0].size()) && matInverse(ML, inv);
        if (!okinv) std::printf("CHARPOLY {\"D0\":%d,\"invertible\":false}\n", D0);
        else {
            Mat Op = matMul(Mf, inv);
            std::vector<int> chi = charPoly(Op);
            size_t val = 0;
            while (val < chi.size() && chi[val] == 0) ++val;
            std::vector<int> g(chi.begin() + (long)val, chi.end());
            std::vector<int> dg;
            for (size_t i = 1; i < g.size(); ++i) dg.push_back((int)((long long)(i % P) * g[i] % P));
            ptrim(dg);
            long long gdeg = (long long)g.size() - 1;
            long long gcdDeg = dg.empty() ? gdeg : (long long)pgcd(g, dg).size() - 1;
            std::printf("CHARPOLY {\"D0\":%d,\"invertible\":true,\"dim\":%zu,\"x_valuation\":%zu,\"cofactor_degree\":%lld,\"gcd_with_derivative_degree\":%lld,\"cofactor_squarefree\":%s}\n",
                        D0, Op.size(), val, gdeg, gcdDeg, gcdDeg == 0 ? "true" : "false");
        }
    }
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    long long tot = 0;
    for (long long h : hf) tot += h;
    std::printf("RESULT {\"mode\":\"nf\",\"p\":%d,\"nvars\":%d,\"maxdeg\":%d,\"hf\":%s,\"newlead\":%s,\"sum_hf\":%lld,\"memo\":%llu,\"threads\":%d,\"wall_s\":%.2f}\n", P, NV, maxdeg,
                jsonList(hf).c_str(), jsonList(E.newlead).c_str(), tot, (unsigned long long)E.memo_count, threads, el);
    return 0;
}
