// ff13.hpp
// Shared arithmetic for the Wave 2h Thread 5h H4.1 package.
//   F_13
//   F_{13^2} = F_13[u]/(u^2 - 2)   (2 is a non-square mod 13)
//   F_{13^3} = F_13[t]/(t^3 - 2)   (2 is a non-cube mod 13; Frobenius t -> 3t, t^2 -> 9t^2)
// Monomials in 6 variables are enumerated in descending lexicographic order, the same order the
// Wave 2g seed sources use, so coefficient vectors are interchangeable with seed JSON files.
// Portable C++20: no platform intrinsics.
#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace h41 {

constexpr int P = 13;
constexpr int INV13[13] = {0, 1, 7, 9, 10, 8, 11, 2, 5, 3, 4, 6, 12};

inline int md(int a) { a %= P; return a < 0 ? a + P : a; }
inline int md64(long long a) { a %= P; return static_cast<int>(a < 0 ? a + P : a); }

// ----------------------------------------------------------------------------------------------
// F_{13^3}
// ----------------------------------------------------------------------------------------------
struct FP3 {
    int c0 = 0, c1 = 0, c2 = 0;
    constexpr bool operator==(const FP3& o) const { return c0 == o.c0 && c1 == o.c1 && c2 == o.c2; }
    constexpr bool operator!=(const FP3& o) const { return !(*this == o); }
    constexpr bool operator<(const FP3& o) const {
        if (c0 != o.c0) return c0 < o.c0;
        if (c1 != o.c1) return c1 < o.c1;
        return c2 < o.c2;
    }
    constexpr bool is_zero() const { return c0 == 0 && c1 == 0 && c2 == 0; }
    constexpr bool is_f13() const { return c1 == 0 && c2 == 0; }
    constexpr int id() const { return c0 + 13 * c1 + 169 * c2; }
    static constexpr FP3 from_id(int v) { return {v % 13, (v / 13) % 13, v / 169}; }
    static constexpr FP3 k(int a) { return {((a % 13) + 13) % 13, 0, 0}; }
};

inline FP3 add(FP3 a, FP3 b) {
    int r0 = a.c0 + b.c0; if (r0 >= 13) r0 -= 13;
    int r1 = a.c1 + b.c1; if (r1 >= 13) r1 -= 13;
    int r2 = a.c2 + b.c2; if (r2 >= 13) r2 -= 13;
    return {r0, r1, r2};
}
inline FP3 sub(FP3 a, FP3 b) {
    int r0 = a.c0 - b.c0; if (r0 < 0) r0 += 13;
    int r1 = a.c1 - b.c1; if (r1 < 0) r1 += 13;
    int r2 = a.c2 - b.c2; if (r2 < 0) r2 += 13;
    return {r0, r1, r2};
}
inline FP3 neg(FP3 a) { return {a.c0 ? 13 - a.c0 : 0, a.c1 ? 13 - a.c1 : 0, a.c2 ? 13 - a.c2 : 0}; }
inline FP3 mul(FP3 a, FP3 b) {
    return {(a.c0 * b.c0 + 2 * (a.c1 * b.c2 + a.c2 * b.c1)) % 13,
            (a.c0 * b.c1 + a.c1 * b.c0 + 2 * a.c2 * b.c2) % 13,
            (a.c0 * b.c2 + a.c1 * b.c1 + a.c2 * b.c0) % 13};
}
inline FP3 scale(FP3 a, int s) { s = md(s); return {(a.c0 * s) % 13, (a.c1 * s) % 13, (a.c2 * s) % 13}; }
// Frobenius x -> x^{13^k}.
inline FP3 frob(FP3 a, int k = 1) {
    k = ((k % 3) + 3) % 3;
    if (k == 0) return a;
    if (k == 1) return {a.c0, (3 * a.c1) % 13, (9 * a.c2) % 13};
    return {a.c0, (9 * a.c1) % 13, (3 * a.c2) % 13};
}

struct FP3Tables {
    std::array<FP3, 2197> inv{};
    std::array<int, 2197> sqrt_of{};   // -1 if not a square
    FP3Tables() {
        sqrt_of.fill(-1);
        for (int v = 0; v < 2197; ++v) {
            FP3 x = FP3::from_id(v);
            FP3 s = mul(x, x);
            if (sqrt_of[s.id()] < 0) sqrt_of[s.id()] = v;
            if (v > 0) {
                FP3 r{1, 0, 0}, b = x;
                int e = 2195;
                while (e > 0) { if (e & 1) r = mul(r, b); b = mul(b, b); e >>= 1; }
                inv[v] = r;
            }
        }
    }
};
inline const FP3Tables& fp3_tables() { static const FP3Tables T; return T; }
inline FP3 inv(FP3 a) {
    if (a.is_zero()) throw std::runtime_error("FP3 inverse of zero");
    return fp3_tables().inv[a.id()];
}
inline int fp3_sqrt_id(FP3 a) { return fp3_tables().sqrt_of[a.id()]; }

// ----------------------------------------------------------------------------------------------
// F_{13^2}
// ----------------------------------------------------------------------------------------------
struct FP2 {
    int c0 = 0, c1 = 0;
    constexpr bool operator==(const FP2& o) const { return c0 == o.c0 && c1 == o.c1; }
    constexpr bool operator<(const FP2& o) const { return c0 != o.c0 ? c0 < o.c0 : c1 < o.c1; }
    constexpr bool is_zero() const { return c0 == 0 && c1 == 0; }
    constexpr int id() const { return c0 + 13 * c1; }
    static constexpr FP2 from_id(int v) { return {v % 13, v / 13}; }
};
inline FP2 add2(FP2 a, FP2 b) { return {(a.c0 + b.c0) % 13, (a.c1 + b.c1) % 13}; }
inline FP2 sub2(FP2 a, FP2 b) { return {(a.c0 - b.c0 + 13) % 13, (a.c1 - b.c1 + 13) % 13}; }
inline FP2 neg2(FP2 a) { return {a.c0 ? 13 - a.c0 : 0, a.c1 ? 13 - a.c1 : 0}; }
inline FP2 mul2(FP2 a, FP2 b) { return {(a.c0 * b.c0 + 2 * a.c1 * b.c1) % 13, (a.c0 * b.c1 + a.c1 * b.c0) % 13}; }
inline FP2 scale2(FP2 a, int s) { s = md(s); return {(a.c0 * s) % 13, (a.c1 * s) % 13}; }
struct FP2Tables {
    std::array<FP2, 169> inv{};
    std::array<int, 169> sqrt_of{};
    FP2Tables() {
        sqrt_of.fill(-1);
        for (int v = 0; v < 169; ++v) {
            FP2 x = FP2::from_id(v);
            FP2 s = mul2(x, x);
            if (sqrt_of[s.id()] < 0) sqrt_of[s.id()] = v;
            if (v > 0) {
                FP2 r{1, 0}, b = x;
                int e = 167;
                while (e > 0) { if (e & 1) r = mul2(r, b); b = mul2(b, b); e >>= 1; }
                inv[v] = r;
            }
        }
    }
};
inline const FP2Tables& fp2_tables() { static const FP2Tables T; return T; }
inline FP2 inv2(FP2 a) {
    if (a.is_zero()) throw std::runtime_error("FP2 inverse of zero");
    return fp2_tables().inv[a.id()];
}

// ----------------------------------------------------------------------------------------------
// Monomials in 6 variables, descending lex order within each degree.
// ----------------------------------------------------------------------------------------------
using Mon = std::array<int, 6>;

inline long long binom(int n, int k) {
    if (k < 0 || n < 0 || k > n) return 0;
    long long r = 1;
    for (int i = 1; i <= k; ++i) r = r * (n - k + i) / i;
    return r;
}
// Number of monomials of degree d in n variables.
inline long long nmon(int n, int d) { return d < 0 ? 0 : binom(d + n - 1, n - 1); }

inline void gen_rec(int idx, int rem, Mon& cur, std::vector<Mon>& out) {
    if (idx == 5) { cur[5] = rem; out.push_back(cur); return; }
    for (int v = rem; v >= 0; --v) { cur[idx] = v; gen_rec(idx + 1, rem - v, cur, out); }
}
inline std::vector<Mon> monomials(int d) {
    std::vector<Mon> out;
    out.reserve(static_cast<size_t>(nmon(6, d)));
    Mon cur{};
    gen_rec(0, d, cur, out);
    return out;
}
inline int mdeg(const Mon& m) { return m[0] + m[1] + m[2] + m[3] + m[4] + m[5]; }
// Index of m inside monomials(deg(m)) (descending lex).
inline int mon_index(const Mon& m) {
    int d = mdeg(m);
    long long idx = 0;
    int rem = d;
    for (int v = 0; v < 5; ++v) {
        int nv = 5 - v;  // variables after position v
        for (int e = rem; e > m[v]; --e) idx += nmon(nv, rem - e);
        rem -= m[v];
    }
    return static_cast<int>(idx);
}
inline Mon mon_mul(const Mon& a, const Mon& b) {
    Mon r{};
    for (int i = 0; i < 6; ++i) r[i] = a[i] + b[i];
    return r;
}

// Cache of monomial lists per degree.
struct MonTable {
    std::vector<std::vector<Mon>> by_deg;
    explicit MonTable(int maxd = 26) {
        by_deg.resize(maxd + 1);
        for (int d = 0; d <= maxd; ++d) by_deg[d] = monomials(d);
    }
    const std::vector<Mon>& operator[](int d) const { return by_deg.at(d); }
};
inline const MonTable& mons() { static const MonTable T(26); return T; }

// ----------------------------------------------------------------------------------------------
// Small dense helpers over F_13.
// ----------------------------------------------------------------------------------------------
// Rank of a dense matrix over F_13 (rows copied).
inline int rank13(std::vector<std::vector<int>> A) {
    int nr = static_cast<int>(A.size());
    if (nr == 0) return 0;
    int nc = static_cast<int>(A[0].size());
    int rk = 0;
    for (int c = 0; c < nc && rk < nr; ++c) {
        int piv = -1;
        for (int r = rk; r < nr; ++r) if (md(A[r][c])) { piv = r; break; }
        if (piv < 0) continue;
        std::swap(A[rk], A[piv]);
        int iv = INV13[md(A[rk][c])];
        for (int j = c; j < nc; ++j) A[rk][j] = md(A[rk][j] * iv);
        for (int r = 0; r < nr; ++r) if (r != rk) {
            int f = md(A[r][c]);
            if (!f) continue;
            for (int j = c; j < nc; ++j) A[r][j] = md(A[r][j] - f * A[rk][j]);
        }
        ++rk;
    }
    return rk;
}

// Incremental row-echelon basis over F_13 with dense rows (used for spans of size <= a few thousand).
struct Echelon13 {
    int ncols = 0;
    std::vector<std::vector<uint8_t>> rows;   // rows[c] valid iff has[c]; normalized, zero left of c
    std::vector<uint8_t> has;
    std::vector<int> pivs;
    explicit Echelon13(int n = 0) : ncols(n), rows(n), has(n, 0) {}
    int rank() const { return static_cast<int>(pivs.size()); }
    // Reduce v in place; returns true and stores it if independent.
    bool insert(std::vector<int> v) {
        for (int c = 0; c < ncols; ++c) {
            int x = md(v[c]);
            if (!x) continue;
            if (!has[c]) {
                int iv = INV13[x];
                rows[c].assign(ncols, 0);
                for (int j = c; j < ncols; ++j) rows[c][j] = static_cast<uint8_t>(md(v[j] * iv));
                has[c] = 1;
                pivs.push_back(c);
                return true;
            }
            int m = 13 - x;
            const uint8_t* pr = rows[c].data();
            for (int j = c; j < ncols; ++j) if (pr[j]) v[j] += m * pr[j];
            // keep entries bounded: |v| grows by <= 144 per pivot; reduce periodically
            if ((c & 63) == 63) for (int j = c + 1; j < ncols; ++j) v[j] = md(v[j]);
        }
        return false;
    }
};

// ----------------------------------------------------------------------------------------------
// Sextic forms over F_13, stored as 462 coefficients in monomials(6) order.
// ----------------------------------------------------------------------------------------------
using Sextic = std::array<int, 462>;

struct Term { Mon m; int c; };
inline std::vector<Term> sextic_terms(const Sextic& F) {
    std::vector<Term> t;
    const auto& M6 = mons()[6];
    for (int i = 0; i < 462; ++i) if (md(F[i])) t.push_back({M6[i], md(F[i])});
    return t;
}

inline FP3 eval_terms3(const std::vector<Term>& terms, const std::array<FP3, 6>& x) {
    FP3 pw[6][7];
    for (int k = 0; k < 6; ++k) {
        pw[k][0] = {1, 0, 0};
        for (int e = 1; e <= 6; ++e) pw[k][e] = mul(pw[k][e - 1], x[k]);
    }
    int s0 = 0, s1 = 0, s2 = 0;
    for (const auto& t : terms) {
        FP3 pr = pw[0][t.m[0]];
        for (int k = 1; k < 6; ++k) if (t.m[k]) pr = mul(pr, pw[k][t.m[k]]);
        s0 += t.c * pr.c0; s1 += t.c * pr.c1; s2 += t.c * pr.c2;
    }
    return {s0 % 13, s1 % 13, s2 % 13};
}
inline int eval_terms13(const std::vector<Term>& terms, const std::array<int, 6>& x) {
    int pw[6][7];
    for (int k = 0; k < 6; ++k) {
        pw[k][0] = 1;
        for (int e = 1; e <= 6; ++e) pw[k][e] = (pw[k][e - 1] * x[k]) % 13;
    }
    int s = 0;
    for (const auto& t : terms) {
        int pr = pw[0][t.m[0]];
        for (int k = 1; k < 6; ++k) if (t.m[k]) pr = (pr * pw[k][t.m[k]]) % 13;
        s += t.c * pr;
    }
    return s % 13;
}

// ----------------------------------------------------------------------------------------------
// Minimal JSON helpers (the package only reads JSON files it writes itself).
// ----------------------------------------------------------------------------------------------
inline std::string slurp(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open " + path);
    std::stringstream ss; ss << f.rdbuf();
    return ss.str();
}
// Extract all integers inside the JSON value that follows "key": (array or nested arrays).
inline std::vector<long long> json_int_array(const std::string& s, const std::string& key) {
    size_t pos = s.find("\"" + key + "\"");
    if (pos == std::string::npos) throw std::runtime_error("missing key " + key);
    pos = s.find(':', pos);
    size_t lb = s.find('[', pos);
    int depth = 0; size_t rb = lb;
    for (; rb < s.size(); ++rb) {
        if (s[rb] == '[') ++depth;
        else if (s[rb] == ']') { if (--depth == 0) break; }
    }
    std::vector<long long> out;
    long long cur = 0; bool in = false, negv = false;
    for (size_t i = lb; i <= rb; ++i) {
        char ch = s[i];
        if (ch == '-' ) { negv = true; continue; }
        if (ch >= '0' && ch <= '9') { cur = cur * 10 + (ch - '0'); in = true; }
        else { if (in) out.push_back(negv ? -cur : cur); cur = 0; in = false; negv = false; }
    }
    return out;
}
inline long long json_int(const std::string& s, const std::string& key) {
    size_t pos = s.find("\"" + key + "\"");
    if (pos == std::string::npos) throw std::runtime_error("missing key " + key);
    pos = s.find(':', pos) + 1;
    while (pos < s.size() && (s[pos] == ' ' || s[pos] == '\n')) ++pos;
    return std::stoll(s.substr(pos));
}

inline int default_threads() {
    unsigned h = std::thread::hardware_concurrency();
    return static_cast<int>(h ? h : 4);
}

}  // namespace h41
