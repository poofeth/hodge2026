// zlift.hpp
// Arithmetic over Z / 13^K for the Wave 2j Thread 5j characteristic-zero lift package.
//   - ZM scalars with unsigned __int128 products (K <= 16, 13^16 < 2^60).
//   - Z2 = ZM[u]/(u^2 - 2), the unramified quadratic extension (2 is a non-square mod 13).
//   - forward-mode jets (value plus sparse gradient) used to assemble exact Jacobians.
//   - dense elimination over Z/13^K with unit pivots, and rank / pivot selection over F_13.
// Portable C++20, no platform intrinsics.
#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

namespace zl {

using u64 = uint64_t;

// Products of two residues modulo 13^K with K <= 16 need 120 bits. Where the compiler offers the
// 128-bit integer extension (GCC and Clang on every 64-bit target) it is used; otherwise the
// portable shift-and-add fallback keeps the package compiling on a strict ISO C++20 toolchain.
#if defined(__SIZEOF_INT128__)
using u128 = unsigned __int128;
inline u64 mulmod(u64 a, u64 b, u64 m) { return static_cast<u64>((u128)a * b % m); }
#else
inline u64 mulmod(u64 a, u64 b, u64 m) {
    u64 r = 0;
    a %= m;
    while (b) {
        if (b & 1) { r += a; if (r >= m) r -= m; }
        a <<= 1; if (a >= m) a -= m;
        b >>= 1;
    }
    return r;
}
#endif

constexpr int PR = 13;
constexpr int INVP[13] = {0, 1, 7, 9, 10, 8, 11, 2, 5, 3, 4, 6, 12};

// Global modulus 13^K. Set once at start of a run with set_precision(K).
inline u64 g_mod = 13;
inline int g_K = 1;

inline u64 pow13(int k) {
    u64 r = 1;
    for (int i = 0; i < k; ++i) r *= 13;
    return r;
}
inline void set_precision(int K) {
    if (K < 1 || K > 16) throw std::runtime_error("precision K out of range 1..16");
    g_K = K;
    g_mod = pow13(K);
}

inline u64 zadd(u64 a, u64 b) { u64 s = a + b; return s >= g_mod ? s - g_mod : s; }
inline u64 zsub(u64 a, u64 b) { return a >= b ? a - b : a + g_mod - b; }
inline u64 zneg(u64 a) { return a ? g_mod - a : 0; }
inline u64 zmul(u64 a, u64 b) { return mulmod(a, b, g_mod); }
inline u64 zfrom(long long a) { long long m = static_cast<long long>(g_mod); a %= m; if (a < 0) a += m; return static_cast<u64>(a); }
inline bool is_unit(u64 a) { return (a % 13) != 0; }
// 13-adic valuation, capped at g_K.
inline int zval(u64 a) { if (!a) return g_K; int v = 0; while (a % 13 == 0) { a /= 13; ++v; } return v; }
// Inverse of a unit by Newton doubling from the F_13 inverse.
inline u64 zinv(u64 a) {
    if (!is_unit(a)) throw std::runtime_error("zinv of a non-unit");
    u64 x = static_cast<u64>(INVP[a % 13]) % g_mod;
    for (int i = 0; i < 5; ++i) x = zmul(x, zsub(zfrom(2), zmul(a, x)));   // precision doubles each step
    return x;
}

// ------------------------------------------------------------------------------------------
// Z2 = ZM[u] / (u^2 - 2)
// ------------------------------------------------------------------------------------------
struct Z2 {
    u64 a = 0, b = 0;   // a + b u
    Z2() = default;
    Z2(u64 x) : a(x), b(0) {}
    Z2(u64 x, u64 y) : a(x), b(y) {}
    bool is_zero() const { return a == 0 && b == 0; }
};
inline Z2 z2add(Z2 x, Z2 y) { return {zadd(x.a, y.a), zadd(x.b, y.b)}; }
inline Z2 z2sub(Z2 x, Z2 y) { return {zsub(x.a, y.a), zsub(x.b, y.b)}; }
inline Z2 z2neg(Z2 x) { return {zneg(x.a), zneg(x.b)}; }
inline Z2 z2mul(Z2 x, Z2 y) {
    return {zadd(zmul(x.a, y.a), zmul(zfrom(2), zmul(x.b, y.b))), zadd(zmul(x.a, y.b), zmul(x.b, y.a))};
}
inline Z2 z2scal(Z2 x, u64 s) { return {zmul(x.a, s), zmul(x.b, s)}; }
// Frobenius u -> -u (the nontrivial automorphism of the unramified quadratic extension).
inline Z2 z2conj(Z2 x) { return {x.a, zneg(x.b)}; }

// ------------------------------------------------------------------------------------------
// Forward-mode jet over Z2: value plus a sparse gradient indexed by integer variable id.
// Gradients stay short (at most a few hundred entries), so a sorted vector is fast enough.
// ------------------------------------------------------------------------------------------
struct Jet {
    Z2 v{};
    std::vector<std::pair<int, Z2>> g;   // sorted by variable id, no zero entries
    Jet() = default;
    explicit Jet(Z2 val) : v(val) {}
    Jet(Z2 val, int var) : v(val) { g.push_back({var, Z2(1)}); }
};

inline void grad_axpy(std::vector<std::pair<int, Z2>>& dst, const std::vector<std::pair<int, Z2>>& src, Z2 s) {
    if (src.empty() || s.is_zero()) return;
    std::vector<std::pair<int, Z2>> out;
    out.reserve(dst.size() + src.size());
    size_t i = 0, j = 0;
    while (i < dst.size() || j < src.size()) {
        if (j >= src.size() || (i < dst.size() && dst[i].first < src[j].first)) { out.push_back(dst[i]); ++i; }
        else if (i >= dst.size() || src[j].first < dst[i].first) { Z2 t = z2mul(src[j].second, s); if (!t.is_zero()) out.push_back({src[j].first, t}); ++j; }
        else { Z2 t = z2add(dst[i].second, z2mul(src[j].second, s)); if (!t.is_zero()) out.push_back({dst[i].first, t}); ++i; ++j; }
    }
    dst.swap(out);
}
inline Jet jadd(const Jet& x, const Jet& y) {
    Jet r; r.v = z2add(x.v, y.v); r.g = x.g; grad_axpy(r.g, y.g, Z2(1)); return r;
}
inline Jet jsub(const Jet& x, const Jet& y) {
    Jet r; r.v = z2sub(x.v, y.v); r.g = x.g; grad_axpy(r.g, y.g, z2neg(Z2(1))); return r;
}
inline Jet jmul(const Jet& x, const Jet& y) {
    Jet r; r.v = z2mul(x.v, y.v);
    r.g = x.g;
    for (auto& e : r.g) e.second = z2mul(e.second, y.v);
    grad_axpy(r.g, y.g, x.v);
    return r;
}
inline Jet jscal(const Jet& x, Z2 s) {
    Jet r; r.v = z2mul(x.v, s); r.g = x.g;
    for (auto& e : r.g) e.second = z2mul(e.second, s);
    return r;
}

// 3x3 and 2x2 determinants of jets.
inline Jet det3(const Jet m[3][3]) {
    Jet t1 = jmul(m[0][0], jsub(jmul(m[1][1], m[2][2]), jmul(m[1][2], m[2][1])));
    Jet t2 = jmul(m[0][1], jsub(jmul(m[1][0], m[2][2]), jmul(m[1][2], m[2][0])));
    Jet t3 = jmul(m[0][2], jsub(jmul(m[1][0], m[2][1]), jmul(m[1][1], m[2][0])));
    return jadd(jsub(t1, t2), t3);
}
inline Jet det2(const Jet& a, const Jet& b, const Jet& c, const Jet& d) { return jsub(jmul(a, d), jmul(b, c)); }

// ------------------------------------------------------------------------------------------
// Sparse row over the variable space, values in ZM (after Weil restriction of Z2 rows).
// ------------------------------------------------------------------------------------------
struct SRow {
    std::vector<std::pair<int, u64>> e;   // sorted by column
    u64 rhs = 0;                          // value of the equation at the current point
};

// ------------------------------------------------------------------------------------------
// Dense elimination over F_13 with row and column pivot records.
// ------------------------------------------------------------------------------------------
struct F13Elim {
    int nr = 0, nc = 0;
    std::vector<std::vector<uint8_t>> A;
    std::vector<int> piv_row, piv_col;   // parallel lists, one per pivot
    F13Elim(int rows, int cols) : nr(rows), nc(cols), A(rows, std::vector<uint8_t>(cols, 0)) {}
    void set(int r, int c, u64 v) { A[r][c] = static_cast<uint8_t>(v % 13); }
    // Forward Gaussian elimination scanning columns in the given order; records the pivot rows and
    // pivot columns. Rows above the current pivot are left alone, which is enough for the rank, for
    // the pivot pattern and for selecting a unit minor, and keeps the cost near n^3 / 3.
    int eliminate(const std::vector<int>* col_order = nullptr) {
        std::vector<int> order;
        if (col_order) order = *col_order; else { order.resize(nc); for (int i = 0; i < nc; ++i) order[i] = i; }
        int rk = 0;
        std::vector<int> rowperm(nr);
        for (int i = 0; i < nr; ++i) rowperm[i] = i;
        for (int oc = 0; oc < static_cast<int>(order.size()) && rk < nr; ++oc) {
            int c = order[oc];
            int pr = -1;
            for (int r = rk; r < nr; ++r) if (A[rowperm[r]][c]) { pr = r; break; }
            if (pr < 0) continue;
            std::swap(rowperm[rk], rowperm[pr]);
            int pivrow = rowperm[rk];
            int iv = INVP[A[pivrow][c]];
            for (int j = 0; j < nc; ++j) if (A[pivrow][j]) A[pivrow][j] = static_cast<uint8_t>(A[pivrow][j] * iv % 13);
            const uint8_t* pv = A[pivrow].data();
            for (int r = rk + 1; r < nr; ++r) {
                int rr = rowperm[r];
                if (!A[rr][c]) continue;
                int f = 13 - A[rr][c];
                uint8_t* row = A[rr].data();
                for (int j = 0; j < nc; ++j) if (pv[j]) row[j] = static_cast<uint8_t>((row[j] + f * pv[j]) % 13);
            }
            piv_row.push_back(pivrow);
            piv_col.push_back(c);
            ++rk;
        }
        return rk;
    }
    int rank() const { return static_cast<int>(piv_col.size()); }
};

// Rank over F_13 of a list of sparse rows on ncols columns (incremental echelon, dense rows).
struct SpanF13 {
    int nc;
    std::vector<std::vector<uint8_t>> row;
    std::vector<uint8_t> has;
    int rk = 0;
    explicit SpanF13(int ncols) : nc(ncols), row(ncols), has(ncols, 0) {}
    bool insert(std::vector<int> v) {
        for (int c = 0; c < nc; ++c) {
            int x = ((v[c] % 13) + 13) % 13;
            if (!x) continue;
            if (!has[c]) {
                int iv = INVP[x];
                row[c].assign(nc, 0);
                for (int j = c; j < nc; ++j) row[c][j] = static_cast<uint8_t>((((v[j] % 13) + 13) % 13) * iv % 13);
                has[c] = 1; ++rk; return true;
            }
            int m = 13 - x;
            const uint8_t* pr = row[c].data();
            v[c] = 0;
            for (int j = c + 1; j < nc; ++j) if (pr[j]) v[j] = (v[j] + m * pr[j]) % 13;
        }
        return false;
    }
    bool insert_sparse(const std::vector<std::pair<int, u64>>& e) {
        std::vector<int> v(nc, 0);
        for (auto& [c, val] : e) v[c] = static_cast<int>(val % 13);
        return insert(std::move(v));
    }
};

// ------------------------------------------------------------------------------------------
// Dense LU over Z/13^K with unit pivots (square systems only).
// ------------------------------------------------------------------------------------------
struct LUZ {
    int n = 0;
    std::vector<u64> a;            // row-major n x n
    std::vector<int> perm;
    bool ok = false;
    LUZ() = default;
    explicit LUZ(int nn) : n(nn), a(static_cast<size_t>(nn) * nn, 0), perm(nn) {}
    u64& at(int i, int j) { return a[static_cast<size_t>(i) * n + j]; }
    u64 at(int i, int j) const { return a[static_cast<size_t>(i) * n + j]; }
    bool factor() {
        for (int i = 0; i < n; ++i) perm[i] = i;
        for (int c = 0; c < n; ++c) {
            int pr = -1;
            for (int r = c; r < n; ++r) if (is_unit(at(r, c))) { pr = r; break; }
            if (pr < 0) { ok = false; return false; }
            if (pr != c) {
                for (int j = 0; j < n; ++j) std::swap(at(c, j), at(pr, j));
                std::swap(perm[c], perm[pr]);
            }
            u64 iv = zinv(at(c, c));
            for (int r = c + 1; r < n; ++r) {
                u64 f = at(r, c);
                if (!f) continue;
                f = zmul(f, iv);
                at(r, c) = f;
                for (int j = c + 1; j < n; ++j) if (at(c, j)) at(r, j) = zsub(at(r, j), zmul(f, at(c, j)));
            }
        }
        ok = true;
        return true;
    }
    // Solve A x = b in place (b permuted internally).
    std::vector<u64> solve(const std::vector<u64>& b) const {
        std::vector<u64> y(n);
        for (int i = 0; i < n; ++i) y[i] = b[perm[i]];
        for (int i = 1; i < n; ++i) { u64 s = y[i]; for (int j = 0; j < i; ++j) if (at(i, j)) s = zsub(s, zmul(at(i, j), y[j])); y[i] = s; }
        for (int i = n - 1; i >= 0; --i) {
            u64 s = y[i];
            for (int j = i + 1; j < n; ++j) if (at(i, j)) s = zsub(s, zmul(at(i, j), y[j]));
            y[i] = zmul(s, zinv(at(i, i)));
        }
        return y;
    }
};

}  // namespace zl
