// t2_indep.cpp
// Independent membership checker for the Task 2 packages. It shares no code with them: the target
// sextic is rebuilt from the definition
//      F = sum_{j=0}^{5} x_j^6 - 10 x_0 x_1 x_2 x_3 x_4 x_5
// by substituting x_j = (1/5) sum_k zeta^{jk} u_k for j < 5, with an explicit fifth root of unity in
// F_p (so p = 1 mod 5), cross-checked at random points against the original x coordinates, and the
// membership F in (G_1, ..., G_m) is then decided by exact linear algebra in S_6 over F_p.
//
// The generators are supplied as monomials in the variable order (x5, u0, u1, u2, u3, u4), which
// makes the check independent of any coefficient convention used elsewhere:
//
//   t2_indep --p 41 --gen "1*100000 + 24*010000" --gen "3*020000 + 1*001001 + 1*000110" ...
//
// Each term is "coefficient*e0e1e2e3e4e5" with the six exponents as single digits. Options:
//   --p P, --gen SPEC (repeatable), --lambda-family L  (the built-in (1,2,3) family of task2_123),
//   --json PATH.
#include "ff13.hpp"

#include <cstring>
#include <iostream>
#include <sstream>

using h41::Mon;
using h41::mon_index;
using h41::mons;

static long long P;
static long long md(long long a) { a %= P; return a < 0 ? a + P : a; }
static long long mmul(long long a, long long b) { return md(a * b); }
static long long mpow(long long a, long long e) { long long r = 1; a = md(a); while (e > 0) { if (e & 1) r = mmul(r, a); a = mmul(a, a); e >>= 1; } return r; }
static long long minv(long long a) { return mpow(a, P - 2); }

struct Poly {
    int d = 0;
    std::vector<long long> c;
    Poly() = default;
    explicit Poly(int deg) : d(deg), c(mons()[deg].size(), 0) {}
};

static Poly pmul(const Poly& A, const Poly& B) {
    Poly R(A.d + B.d);
    const auto& MA = mons()[A.d];
    const auto& MB = mons()[B.d];
    for (size_t i = 0; i < A.c.size(); ++i) {
        if (!A.c[i]) continue;
        for (size_t j = 0; j < B.c.size(); ++j) {
            if (!B.c[j]) continue;
            int id = mon_index(h41::mon_mul(MA[i], MB[j]));
            R.c[id] = md(R.c[id] + A.c[i] * B.c[j]);
        }
    }
    return R;
}

// Parse "1*100000 + 24*010000" into a polynomial.
static Poly parse_gen(const std::string& spec) {
    std::vector<std::pair<long long, Mon>> terms;
    std::string s = spec;
    for (char& ch : s) if (ch == '+') ch = ' ';
    std::istringstream is(s);
    std::string tok;
    int deg = -1;
    while (is >> tok) {
        size_t star = tok.find('*');
        if (star == std::string::npos) throw std::runtime_error("term without '*': " + tok);
        long long coef = std::stoll(tok.substr(0, star));
        std::string ex = tok.substr(star + 1);
        if (ex.size() != 6) throw std::runtime_error("exponent block must have six digits: " + ex);
        Mon m{};
        int d = 0;
        for (int k = 0; k < 6; ++k) { m[k] = ex[k] - '0'; d += m[k]; }
        if (deg < 0) deg = d;
        if (deg != d) throw std::runtime_error("inhomogeneous generator");
        terms.push_back({md(coef), m});
    }
    Poly Pp(deg);
    for (auto& [c, m] : terms) Pp.c[mon_index(m)] = md(Pp.c[mon_index(m)] + c);
    return Pp;
}

int main(int argc, char** argv) {
    long long p = 41, lamfam = -1;
    std::vector<std::string> gens;
    std::string jsonout;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--p") && i + 1 < argc) p = std::stoll(argv[++i]);
        else if (!std::strcmp(argv[i], "--gen") && i + 1 < argc) gens.push_back(argv[++i]);
        else if (!std::strcmp(argv[i], "--lambda-family") && i + 1 < argc) lamfam = std::stoll(argv[++i]);
        else if (!std::strcmp(argv[i], "--json") && i + 1 < argc) jsonout = argv[++i];
    }
    P = p;
    if (P % 5 != 1) { std::printf("p must be 1 mod 5 so that F_p contains a fifth root of unity\n"); return 2; }

    // a primitive fifth root of unity
    long long zeta = 0;
    for (long long g = 2; g < P; ++g) {
        long long z = mpow(g, (P - 1) / 5);
        if (z != 1) { zeta = z; break; }
    }
    if (!zeta) { std::printf("no fifth root of unity found\n"); return 2; }

    // x_j as linear forms in (x5, u0, u1, u2, u3, u4); index 0 is x5 and 1 + k is u_k
    std::vector<Poly> X(6, Poly(1));
    long long inv5 = minv(5);
    for (int j = 0; j < 5; ++j)
        for (int k = 0; k < 5; ++k) {
            Mon m{}; m[1 + k] = 1;
            X[j].c[mon_index(m)] = mmul(inv5, mpow(zeta, static_cast<long long>(j) * k));
        }
    { Mon m{}; m[0] = 1; X[5].c[mon_index(m)] = 1; }

    // F = sum x_j^6 - 10 prod x_j
    Poly F(6);
    for (int j = 0; j < 6; ++j) {
        Poly t = X[j];
        for (int e = 1; e < 6; ++e) t = pmul(t, X[j]);
        for (size_t i = 0; i < F.c.size(); ++i) F.c[i] = md(F.c[i] + t.c[i]);
    }
    {
        Poly pr = X[0];
        for (int j = 1; j < 6; ++j) pr = pmul(pr, X[j]);
        for (size_t i = 0; i < F.c.size(); ++i) F.c[i] = md(F.c[i] - 10 * pr.c[i]);
    }
    // cross-check at random points: evaluate F in the u coordinates and compare with the x form
    uint64_t st = 0x9E3779B97F4A7C15ULL ^ static_cast<uint64_t>(p);
    auto rnd = [&]() { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return static_cast<long long>(st % static_cast<uint64_t>(P)); };
    int xchecks = 0;
    for (int t = 0; t < 20; ++t) {
        long long v[6];
        for (int k = 0; k < 6; ++k) v[k] = rnd();
        // F at v through the coefficient list
        long long acc = 0;
        const auto& M6 = mons()[6];
        for (size_t i = 0; i < F.c.size(); ++i) {
            if (!F.c[i]) continue;
            long long pr = F.c[i];
            for (int k = 0; k < 6; ++k) for (int e = 0; e < M6[i][k]; ++e) pr = mmul(pr, v[k]);
            acc = md(acc + pr);
        }
        // F at v through the definition
        long long xs[6];
        for (int j = 0; j < 5; ++j) {
            long long s = 0;
            for (int k = 0; k < 5; ++k) s = md(s + mmul(mpow(zeta, static_cast<long long>(j) * k), v[1 + k]));
            xs[j] = mmul(inv5, s);
        }
        xs[5] = v[0];
        long long acc2 = 0, prod = 1;
        for (int j = 0; j < 6; ++j) { acc2 = md(acc2 + mpow(xs[j], 6)); prod = mmul(prod, xs[j]); }
        acc2 = md(acc2 - 10 * prod);
        if (acc == acc2) ++xchecks;
    }
    std::printf("p = %lld, zeta = %lld, Fourier cross-check %d of 20\n", p, zeta, xchecks);

    if (lamfam >= 0) {
        // The (1,2,3) family of task2_123 in the variable order (x5, u0, u1, u2, u3, u4).
        long long a = lamfam;
        char buf[256];
        std::snprintf(buf, sizeof buf, "1*100000 + %lld*010000", md(a));
        gens.assign(1, buf);
        std::printf("built-in family: L = x5 + %lld u0, and the supplied Q and C must be given with --gen\n", md(a));
    }
    if (gens.empty()) { std::printf("no generators given\n"); return 2; }

    std::vector<Poly> G;
    for (auto& g : gens) G.push_back(parse_gen(g));
    for (size_t i = 0; i < G.size(); ++i) std::printf("generator %zu has degree %d and %zu terms\n", i, G[i].d,
        [&]{ size_t n = 0; for (auto c : G[i].c) if (c) ++n; return n; }());

    // Membership: F = sum_i A_i G_i with deg A_i = 6 - deg G_i. Solve over F_p.
    std::vector<std::vector<long long>> cols;
    for (auto& g : G) {
        int da = 6 - g.d;
        if (da < 0) { std::printf("a generator has degree above 6\n"); return 2; }
        const auto& Ma = mons()[da];
        const auto& Mg = mons()[g.d];
        for (size_t mi = 0; mi < Ma.size(); ++mi) {
            std::vector<long long> col(462, 0);
            for (size_t gi = 0; gi < g.c.size(); ++gi) {
                if (!g.c[gi]) continue;
                int id = mon_index(h41::mon_mul(Ma[mi], Mg[gi]));
                col[id] = md(col[id] + g.c[gi]);
            }
            cols.push_back(std::move(col));
        }
    }
    // Gaussian elimination on [cols | F]
    int ncol = static_cast<int>(cols.size());
    std::vector<std::vector<long long>> A(462, std::vector<long long>(ncol + 1, 0));
    for (int r = 0; r < 462; ++r) {
        for (int c = 0; c < ncol; ++c) A[r][c] = cols[c][r];
        A[r][ncol] = F.c[r];
    }
    int rk = 0;
    std::vector<int> pivcol;
    for (int c = 0; c < ncol && rk < 462; ++c) {
        int pr = -1;
        for (int r = rk; r < 462; ++r) if (A[r][c]) { pr = r; break; }
        if (pr < 0) continue;
        std::swap(A[rk], A[pr]);
        long long iv = minv(A[rk][c]);
        for (int j = c; j <= ncol; ++j) A[rk][j] = mmul(A[rk][j], iv);
        for (int r = 0; r < 462; ++r) if (r != rk && A[r][c]) {
            long long f = A[r][c];
            for (int j = c; j <= ncol; ++j) A[r][j] = md(A[r][j] - f * A[rk][j]);
        }
        pivcol.push_back(c);
        ++rk;
    }
    bool member = true;
    for (int r = rk; r < 462; ++r) if (A[r][ncol]) { member = false; break; }
    std::printf("columns %d, rank %d, F in the ideal: %s\n", ncol, rk, member ? "YES" : "NO");
    if (!jsonout.empty()) {
        FILE* f = std::fopen(jsonout.c_str(), "w");
        std::fprintf(f, "{\"p\": %lld, \"zeta\": %lld, \"fourier_cross_checks\": %d, \"columns\": %d, \"rank\": %d, "
                        "\"member\": %s, \"generator_degrees\": [", p, zeta, xchecks, ncol, rk, member ? "true" : "false");
        for (size_t i = 0; i < G.size(); ++i) std::fprintf(f, "%s%d", i ? "," : "", G[i].d);
        std::fprintf(f, "]}\n");
        std::fclose(f);
    }
    return member ? 0 : 1;
}
