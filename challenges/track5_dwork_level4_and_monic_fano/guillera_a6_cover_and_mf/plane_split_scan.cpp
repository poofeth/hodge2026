// plane_split_scan.cpp
// Exhaustive mod-p search for surfaces B in the chart {e_1 = 1} of P(1,2,3,4,5) over which the discriminant
// double cover  u^2 = Disc_T( T^6 - T^5 + e2 T^4 - e3 T^3 + e4 T^2 - e5 T + kappa )  splits, i.e. Disc restricted
// to B(F_p) takes nonzero values in a single coset c F_p^{*2} (c = 1: "Q" type, c = non-residue: "N" type).
//
// Modes (each is the complete list of weighted-homogeneous graph surfaces of the given shape, coefficients in F_p):
//   planes : every affine 2-plane of F_p^4 = {(e2,e3,e4,e5)}   (Grassmannian cell enumeration, base point in the
//            complement of the pivot coordinates).  Count = (p^2+1)(p^2+p+1) p^2.
//   g23    : e4 = a0 + a1 e2 + a2 e3 + a3 e2^2,  e5 = b0 + b1 e2 + b2 e3 + b3 e2^2 + b4 e2 e3,  (a3,b3,b4) != 0
//            (weights: e4 <- e1^4, e1^2 e2, e1 e3, e2^2 ; e5 <- e1^5, e1^3 e2, e1^2 e3, e1 e2^2, e2 e3).
//   g24    : e3 = a0 + a1 e2,  e5 = b0 + b1 e2 + b2 e4 + b3 e2^2,  b3 != 0   (free e2, e4).
//   g25    : e3 = a0 + a1 e2,  e4 = b0 + b1 e2 + b2 e2^2,  b2 != 0          (free e2, e5).
// The linear members of g23/g24/g25 are affine planes and are excluded there to avoid double counting.
//
// Early termination: points of B(F_p) are visited in a fixed pseudo-random order and the plane is discarded as
// soon as two nonzero discriminant values in different cosets have been seen.  Survivors are re-evaluated on all
// p^2 points.  Output (stdout, one line per kappa and one line per surviving surface):
//   K <kappa> <mode> total=<n> Q=<q> N=<nq> zero=<z> lowsupport=<l>
//   S <kappa> <mode> <type Q|N|Z> nz=<#nonzero> z=<#zero> <surface parameters...>
// A selftest mode prints Disc values to be compared with an exact implementation.
//
// Build: g++ -std=c++17 -O3 -march=native -fopenmp plane_split_scan.cpp -o plane_split_scan
// Usage: ./plane_split_scan <p> <mode> <kappa list, comma separated or 'all'> [threads] [maxprint]
//        ./plane_split_scan <p> selftest
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

static int P;
static std::vector<int> INV;      // inverse table
static std::vector<char> ISSQ;    // 1 if nonzero square, 0 if nonzero non-square (index 0 unused)
static int SQUARE_MODE = 0;       // 0: real discriminant; 1: planted Disc^2 (all Q); 2: planted nonres*Disc^2 (all N)
static int NONRES = 0;

static inline int md(long long a) { a %= P; if (a < 0) a += P; return (int)a; }
static inline int mul(int a, int b) { return (int)(((long long)a * b) % P); }

// resultant of a (deg m) and b (deg n) over F_p, coefficients low to high; returns res(a,b)
static int resultant(std::vector<int> a, std::vector<int> b) {
    // normalize degrees
    auto deg = [](const std::vector<int>& v) { int d = (int)v.size() - 1; while (d >= 0 && v[d] == 0) d--; return d; };
    int da = deg(a), db = deg(b);
    if (da < 0 || db < 0) return 0;
    int sign = 1;
    int acc = 1;
    // iterative Euclid: res(a,b) with da >= db assumed after possible swap
    if (da < db) { std::swap(a, b); std::swap(da, db); if ((da & 1) && (db & 1)) sign = -sign; }
    while (true) {
        if (db == 0) { // res(a, const) = b0^da
            int c = b[0], r = 1;
            for (int i = 0; i < da; i++) r = mul(r, c);
            return md((long long)sign * mul(acc, r));
        }
        // r = a mod b
        std::vector<int> r(a.begin(), a.begin() + da + 1);
        int lb = b[db], ilb = INV[lb];
        for (int k = da; k >= db; k--) {
            int c = mul(r[k], ilb);
            if (c == 0) continue;
            for (int i = 0; i <= db; i++) r[k - db + i] = md(r[k - db + i] - (long long)c * b[i]);
        }
        int dr = db - 1; while (dr >= 0 && r[dr] == 0) dr--;
        if (dr < 0) return 0;
        // res(a,b) = (-1)^{da db} lc(b)^{da - dr} res(b, r)
        if ((da & 1) && (db & 1)) sign = -sign;
        int pw = 1; for (int i = 0; i < da - dr; i++) pw = mul(pw, lb);
        acc = mul(acc, pw);
        a.assign(b.begin(), b.begin() + db + 1); da = db;
        b.assign(r.begin(), r.begin() + dr + 1); db = dr;
    }
}

// discriminant of monic sextic T^6 - T^5 + e2 T^4 - e3 T^3 + e4 T^2 - e5 T + kappa : Disc = -Res(f, f') (n = 6)
static inline int disc6(int e2, int e3, int e4, int e5, int kappa) {
    std::vector<int> f = {kappa, md(-e5), e4, md(-e3), e2, md(-1), 1};
    std::vector<int> fp = {md(-e5), md(2LL * e4), md(-3LL * e3), md(4LL * e2), md(-5), 6 % P};
    int r = resultant(f, fp);
    return md(-r);
}

struct Stat { long long total = 0, Q = 0, N = 0, Z = 0, low = 0; };

// classify a surface given a point generator; returns type 'Q','N','Z','M' (mixed) and fills nz, z
template <class PointFn>
static char classify(PointFn pt, const std::vector<int>& order, int kappa, int& nz, int& z, int quick_limit) {
    bool sq = false, nsq = false;
    nz = 0; z = 0;
    int n = (int)order.size();
    int lim = quick_limit > 0 ? std::min(quick_limit, n) : n;
    for (int idx = 0; idx < lim; idx++) {
        int s = order[idx] / P, t = order[idx] % P;
        int e[4];
        pt(s, t, e);
        int d = disc6(e[0], e[1], e[2], e[3], kappa);
        if (SQUARE_MODE == 1) d = mul(d, d); else if (SQUARE_MODE == 2) d = mul(NONRES, mul(d, d));
        if (d == 0) { z++; continue; }
        nz++;
        if (ISSQ[d]) sq = true; else nsq = true;
        if (sq && nsq) return 'M';
    }
    if (nz == 0) return 'Z';
    return sq ? 'Q' : 'N';
}

int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s p mode kappas [threads] [maxprint]\n", argv[0]); return 2; }
    P = atoi(argv[1]);
    std::string mode = argv[2];
    if (mode.size() > 3 && mode.substr(mode.size()-3) == "_sq") { SQUARE_MODE = 1; mode = mode.substr(0, mode.size()-3); }
    if (mode.size() > 4 && mode.substr(mode.size()-4) == "_nsq") { SQUARE_MODE = 2; mode = mode.substr(0, mode.size()-4); }
    INV.assign(P, 0); ISSQ.assign(P, 0);
    for (int a = 1; a < P; a++) for (int b = 1; b < P; b++) if (mul(a, b) == 1) INV[a] = b;
    for (int a = 1; a < P; a++) ISSQ[mul(a, a)] = 1;
    for (int a = 1; a < P; a++) if (!ISSQ[a]) { NONRES = a; break; }
    if (mode == "selftest") {
        // print discriminants for a deterministic set of inputs: e2,e3,e4,e5,kappa = (i, 2i+1, 3i+2, 5i+3, 7i+1) mod p
        for (int i = 0; i < 40; i++) {
            int e2 = md(i), e3 = md(2 * i + 1), e4 = md(3 * i + 2), e5 = md(5 * i + 3), k = md(7 * i + 1);
            printf("D %d %d %d %d %d %d\n", e2, e3, e4, e5, k, disc6(e2, e3, e4, e5, k));
        }
        return 0;
    }
    std::vector<int> kappas;
    if (std::string(argv[3]) == "all") { for (int k = 1; k < P; k++) kappas.push_back(k); }
    else { char* s = strdup(argv[3]); for (char* tok = strtok(s, ","); tok; tok = strtok(nullptr, ",")) kappas.push_back(md(atoi(tok))); }
    int threads = argc > 4 ? atoi(argv[4]) : 1;
    int maxprint = argc > 5 ? atoi(argv[5]) : 400;
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    // fixed pseudo-random visiting order of the p^2 points (s,t)
    std::vector<int> order(P * P);
    for (int i = 0; i < P * P; i++) order[i] = i;
    { uint64_t x = 0x9E3779B97F4A7C15ULL; for (int i = P * P - 1; i > 0; i--) { x ^= x << 13; x ^= x >> 7; x ^= x << 17; std::swap(order[i], order[x % (i + 1)]); } }
    int quick = std::min(P * P, 40);

    for (int kappa : kappas) {
        Stat st; std::vector<std::string> hits;
        if (mode == "planes") {
            // enumerate direction subspaces by pivot pair (i<j) and RREF free entries, base point in non-pivot coords
            const int pivpairs[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
            for (int pp = 0; pp < 6; pp++) {
                int i = pivpairs[pp][0], j = pivpairs[pp][1];
                std::vector<int> free1, free2, nonpiv;
                for (int c = 0; c < 4; c++) if (c != i && c != j) { nonpiv.push_back(c); if (c > i) free1.push_back(c); if (c > j) free2.push_back(c); }
                int nf = (int)free1.size() + (int)free2.size();
                long long ncells = 1; for (int q = 0; q < nf; q++) ncells *= P;
                long long nbase = (long long)P * P;
                long long ntot = ncells * nbase;
                #pragma omp parallel
                {
                    Stat loc; std::vector<std::string> lhits;
                    #pragma omp for schedule(dynamic, 64)
                    for (long long idx = 0; idx < ntot; idx++) {
                        long long c = idx / nbase, bidx = idx % nbase;
                        int v1[4] = {0,0,0,0}, v2[4] = {0,0,0,0}, p0[4] = {0,0,0,0};
                        v1[i] = 1; v2[j] = 1;
                        long long cc = c;
                        for (int q : free1) { v1[q] = cc % P; cc /= P; }
                        for (int q : free2) { v2[q] = cc % P; cc /= P; }
                        p0[nonpiv[0]] = bidx % P; p0[nonpiv[1]] = bidx / P;
                        auto pt = [&](int s, int t, int* e) { for (int q = 0; q < 4; q++) e[q] = md(p0[q] + (long long)s * v1[q] + (long long)t * v2[q]); };
                        int nz, z;
                        char ty = classify(pt, order, kappa, nz, z, quick);
                        loc.total++;
                        if (ty == 'M') continue;
                        ty = classify(pt, order, kappa, nz, z, 0); // full evaluation
                        if (ty == 'M') continue;
                        if (ty == 'Z') loc.Z++; else if (nz < P) { loc.low++; } else if (ty == 'Q') loc.Q++; else loc.N++;
                        if (ty != 'Z' && nz >= P) {
                            char buf[256];
                            snprintf(buf, sizeof buf, "S %d planes %c nz=%d z=%d p0=%d,%d,%d,%d v1=%d,%d,%d,%d v2=%d,%d,%d,%d", kappa, ty, nz, z,
                                     p0[0], p0[1], p0[2], p0[3], v1[0], v1[1], v1[2], v1[3], v2[0], v2[1], v2[2], v2[3]);
                            lhits.push_back(buf);
                        }
                    }
                    #pragma omp critical
                    { st.total += loc.total; st.Q += loc.Q; st.N += loc.N; st.Z += loc.Z; st.low += loc.low; for (auto& h : lhits) hits.push_back(h); }
                }
            }
        } else if (mode == "g23" || mode == "g24" || mode == "g25") {
            int npar = mode == "g23" ? 9 : (mode == "g24" ? 6 : 5);
            long long ntot = 1; for (int q = 0; q < npar; q++) ntot *= P;
            #pragma omp parallel
            {
                Stat loc; std::vector<std::string> lhits;
                #pragma omp for schedule(dynamic, 256)
                for (long long idx = 0; idx < ntot; idx++) {
                    int a[9]; long long cc = idx; for (int q = 0; q < npar; q++) { a[q] = cc % P; cc /= P; }
                    bool nonlinear;
                    if (mode == "g23") nonlinear = (a[3] != 0 || a[7] != 0 || a[8] != 0);
                    else if (mode == "g24") nonlinear = (a[5] != 0);
                    else nonlinear = (a[4] != 0);
                    if (!nonlinear) continue;
                    auto pt = [&](int s, int t, int* e) {
                        if (mode == "g23") { // free e2 = s, e3 = t
                            e[0] = s; e[1] = t;
                            e[2] = md(a[0] + (long long)a[1] * s + (long long)a[2] * t + (long long)a[3] * s * s);
                            e[3] = md(a[4] + (long long)a[5] * s + (long long)a[6] * t + (long long)a[7] * s * s + (long long)a[8] * s * t);
                        } else if (mode == "g24") { // free e2 = s, e4 = t ; params a0,a1 | b0,b1,b2,b3
                            e[0] = s; e[2] = t;
                            e[1] = md(a[0] + (long long)a[1] * s);
                            e[3] = md(a[2] + (long long)a[3] * s + (long long)a[4] * t + (long long)a[5] * s * s);
                        } else { // g25: free e2 = s, e5 = t ; params a0,a1 | b0,b1,b2
                            e[0] = s; e[3] = t;
                            e[1] = md(a[0] + (long long)a[1] * s);
                            e[2] = md(a[2] + (long long)a[3] * s + (long long)a[4] * s * s);
                        }
                    };
                    int nz, z;
                    char ty = classify(pt, order, kappa, nz, z, quick);
                    loc.total++;
                    if (ty == 'M') continue;
                    ty = classify(pt, order, kappa, nz, z, 0);
                    if (ty == 'M') continue;
                    if (ty == 'Z') loc.Z++; else if (nz < P) loc.low++; else if (ty == 'Q') loc.Q++; else loc.N++;
                    if (ty != 'Z' && nz >= P) {
                        char buf[256]; int n = snprintf(buf, sizeof buf, "S %d %s %c nz=%d z=%d params=", kappa, mode.c_str(), ty, nz, z);
                        for (int q = 0; q < npar; q++) n += snprintf(buf + n, sizeof buf - n, "%d%s", a[q], q + 1 < npar ? "," : "");
                        lhits.push_back(buf);
                    }
                }
                #pragma omp critical
                { st.total += loc.total; st.Q += loc.Q; st.N += loc.N; st.Z += loc.Z; st.low += loc.low; for (auto& h : lhits) hits.push_back(h); }
            }
        } else { fprintf(stderr, "unknown mode\n"); return 2; }
        printf("K %d %s total=%lld Q=%lld N=%lld zero=%lld lowsupport=%lld\n", kappa, mode.c_str(), st.total, st.Q, st.N, st.Z, st.low);
        std::sort(hits.begin(), hits.end());
        int printed = 0;
        for (auto& h : hits) { if (printed++ >= maxprint) { printf("S %d %s ... %zu more\n", kappa, mode.c_str(), hits.size() - maxprint); break; } printf("%s\n", h.c_str()); }
        fflush(stdout);
    }
    return 0;
}
