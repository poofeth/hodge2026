// zp.hpp
// Arithmetic over Z / 13^K for K a multiple of 8 up to 256, written in limbs of base B = 13^8.
// Wave 2q change: MAXL raised from 8 to 32 so that K = 256 fits, Newton inverse sized from K.
//
// Representation. An element is an array of NL = K/8 limbs in base B = 13^8 = 815730721 < 2^30.
// Because the modulus is exactly B^NL, reduction after a product is a truncation of the convolution,
// so no division by the modulus ever happens. Limb products are below 2^60, and every partial sum is
// normalised to a single limb plus a carry below 2^31 before the next product is added, so plain
// uint64_t arithmetic is exact for any number of limbs and the header needs no 128-bit extension.
// That also makes the file portable ISO C++20.
//
// Everything here is exact. Inverses exist only for units (limb 0 not divisible by 13) and are built
// by Newton doubling from the table of inverses modulo 13.
#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

namespace zp {

using u64 = uint64_t;
using u32 = uint32_t;

constexpr int MAXL = 32;                     // up to 13^256
constexpr u64 LB = 815730721ULL;             // 13^8
constexpr int INV13[13] = {0, 1, 7, 9, 10, 8, 11, 2, 5, 3, 4, 6, 12};

// Number of active limbs. Set once per run by set_K.
inline int g_nl = 1;
inline int g_K = 8;

struct Z {
    u64 a[MAXL];
    Z() { for (int i = 0; i < MAXL; ++i) a[i] = 0; }
};

inline void set_K(int K) {
    if (K % 8 != 0 || K < 8 || K > 8 * MAXL) throw std::runtime_error("K must be a multiple of 8 up to 256");
    g_K = K;
    g_nl = K / 8;
}

inline bool is_zero(const Z& x) { for (int i = 0; i < g_nl; ++i) if (x.a[i]) return false; return true; }
inline bool eq(const Z& x, const Z& y) { for (int i = 0; i < g_nl; ++i) if (x.a[i] != y.a[i]) return false; return true; }

inline Z add(const Z& x, const Z& y) {
    Z r; u64 c = 0;
    for (int i = 0; i < g_nl; ++i) { u64 s = x.a[i] + y.a[i] + c; if (s >= LB) { s -= LB; c = 1; } else c = 0; r.a[i] = s; }
    return r;
}
inline Z sub(const Z& x, const Z& y) {
    Z r; u64 b = 0;
    for (int i = 0; i < g_nl; ++i) {
        u64 s = x.a[i], t = y.a[i] + b;
        if (s >= t) { r.a[i] = s - t; b = 0; } else { r.a[i] = s + LB - t; b = 1; }
    }
    return r;
}
inline Z neg(const Z& x) { Z z; return sub(z, x); }

// Truncated convolution modulo B^NL.
inline Z mul(const Z& x, const Z& y) {
    u64 acc[MAXL + 1];
    for (int i = 0; i <= MAXL; ++i) acc[i] = 0;
    const int n = g_nl;
    for (int i = 0; i < n; ++i) {
        const u64 xi = x.a[i];
        if (!xi) continue;
        u64 carry = 0;
        for (int j = 0; i + j < n; ++j) {
            u64 cur = acc[i + j] + xi * y.a[j] + carry;
            acc[i + j] = cur % LB;
            carry = cur / LB;
        }
        // carry out of the top limb is discarded: that is the reduction modulo B^NL
    }
    Z r;
    for (int i = 0; i < n; ++i) r.a[i] = acc[i];
    return r;
}
inline void mul_acc(Z& dst, const Z& x, const Z& y) { dst = add(dst, mul(x, y)); }

inline Z from_i64(long long v) {
    Z r;
    bool negv = v < 0;
    unsigned long long u = negv ? static_cast<unsigned long long>(-(v + 1)) + 1ULL : static_cast<unsigned long long>(v);
    for (int i = 0; i < g_nl && u; ++i) { r.a[i] = u % LB; u /= LB; }
    return negv ? neg(r) : r;
}
// Build from base-B limbs given low to high (as produced by to_limbs); extra limbs are dropped.
inline Z from_limbs(const std::vector<unsigned long long>& L) {
    Z r;
    for (int i = 0; i < g_nl && i < static_cast<int>(L.size()); ++i) r.a[i] = L[i] % LB;
    return r;
}
inline std::vector<unsigned long long> to_limbs(const Z& x) {
    std::vector<unsigned long long> L(g_nl);
    for (int i = 0; i < g_nl; ++i) L[i] = x.a[i];
    return L;
}

inline int mod13(const Z& x) { return static_cast<int>(x.a[0] % 13); }
inline bool is_unit(const Z& x) { return mod13(x) != 0; }

// Exact division by 13 when 13 divides x; also used to peel 13-adic digits.
inline Z div13(const Z& x) {
    Z r; u64 rem = 0;
    for (int i = g_nl - 1; i >= 0; --i) {
        u64 cur = rem * LB + x.a[i];
        r.a[i] = cur / 13;
        rem = cur % 13;
    }
    return r;   // rem is dropped; callers only use this on multiples of 13
}
// 13-adic valuation, capped at K.
inline int val13(const Z& x) {
    if (is_zero(x)) return g_K;
    Z t = x; int v = 0;
    while (t.a[0] % 13 == 0) { bool z = true; for (int i = 0; i < g_nl; ++i) if (t.a[i]) { z = false; break; } if (z) return g_K; t = div13(t); ++v; if (v >= g_K) return g_K; }
    return v;
}
inline Z mul13(const Z& x) { return add(add(x, x), mul(from_i64(11), x)); }
inline Z pow13(int e) {
    Z r = from_i64(1), t = from_i64(13);
    while (e > 0) { if (e & 1) r = mul(r, t); t = mul(t, t); e >>= 1; }
    return r;
}

inline Z inv(const Z& x) {
    if (!is_unit(x)) throw std::runtime_error("zp::inv of a non-unit");
    Z y = from_i64(INV13[mod13(x)]);
    Z two = from_i64(2);
    // Newton doubling: y <- y (2 - x y), each step doubling the number of correct 13-adic digits.
    int steps = 0;
    for (int digits = 1; digits < g_K; digits *= 2) ++steps;
    for (int i = 0; i < steps; ++i) y = mul(y, sub(two, mul(x, y)));
    return y;
}

// ------------------------------------------------------------------------------------------
// Dense linear algebra over Z / 13^K with unit pivots. A pivot is accepted only when its
// reduction modulo 13 is nonzero, so every elimination step is exact over the ring.
// ------------------------------------------------------------------------------------------

// Row reduce in place, returning the pivot column of each pivot row in piv_col and the pivot row of
// each pivot column in col_piv (-1 when the column is free). The reduction is full (reduced echelon).
struct Echelon {
    std::vector<int> piv_col;     // per pivot row
    std::vector<int> col_piv;     // per column, -1 if free
    int rank = 0;
};
// npiv < 0 means every column may carry a pivot; otherwise only columns below npiv may, while all
// ncols columns are still updated, which is what an augmented system needs.
inline Echelon rref(std::vector<std::vector<Z>>& A, int ncols, int npiv = -1) {
    Echelon E;
    int nr = static_cast<int>(A.size());
    if (npiv < 0) npiv = ncols;
    E.col_piv.assign(ncols, -1);
    int r = 0;
    for (int c = 0; c < npiv && r < nr; ++c) {
        int piv = -1;
        for (int i = r; i < nr; ++i) if (is_unit(A[i][c])) { piv = i; break; }
        if (piv < 0) continue;
        std::swap(A[r], A[piv]);
        Z iv = inv(A[r][c]);
        // Every column is updated, not only those at or after c: a free column to the left of c can
        // still carry a nonzero entry in the pivot row, and skipping it leaves the echelon form wrong.
        for (int j = 0; j < ncols; ++j) A[r][j] = mul(A[r][j], iv);
        for (int i = 0; i < nr; ++i) if (i != r && !is_zero(A[i][c])) {
            Z f = A[i][c];
            for (int j = 0; j < ncols; ++j) A[i][j] = sub(A[i][j], mul(f, A[r][j]));
        }
        E.piv_col.push_back(c);
        E.col_piv[c] = r;
        ++r;
    }
    E.rank = r;
    return E;
}

// Rank over F_13 of a matrix given modulo 13 (entries already reduced to 0..12).
inline int rank13(std::vector<std::vector<int>> A, int ncols) {
    int nr = static_cast<int>(A.size());
    int r = 0;
    for (int c = 0; c < ncols && r < nr; ++c) {
        int piv = -1;
        for (int i = r; i < nr; ++i) if (A[i][c] % 13) { piv = i; break; }
        if (piv < 0) continue;
        std::swap(A[r], A[piv]);
        int iv = INV13[A[r][c] % 13];
        for (int j = c; j < ncols; ++j) A[r][j] = (A[r][j] * iv) % 13;
        for (int i = 0; i < nr; ++i) if (i != r && A[i][c] % 13) {
            int f = A[i][c] % 13;
            for (int j = c; j < ncols; ++j) A[i][j] = (A[i][j] + (13 - f) * A[r][j]) % 13;
        }
        ++r;
    }
    return r;
}

// Solve A x = b over Z / 13^K when A has full column rank with unit pivots. Returns false if the
// system is inconsistent at any non-pivot row, which is the Hensel solvability test.
inline bool solve_full_col_rank(const std::vector<std::vector<Z>>& A0, const std::vector<Z>& b0,
                                int ncols, std::vector<Z>& x, bool check_all_rows = true) {
    int nr = static_cast<int>(A0.size());
    std::vector<std::vector<Z>> M(nr, std::vector<Z>(ncols + 1));
    for (int i = 0; i < nr; ++i) { for (int j = 0; j < ncols; ++j) M[i][j] = A0[i][j]; M[i][ncols] = b0[i]; }
    Echelon E = rref(M, ncols + 1, ncols);
    if (E.rank != ncols) return false;
    x.assign(ncols, Z());
    for (int r = 0; r < E.rank; ++r) x[E.piv_col[r]] = M[r][ncols];
    if (check_all_rows) {
        for (int i = E.rank; i < nr; ++i) if (!is_zero(M[i][ncols])) return false;
    }
    return true;
}

}   // namespace zp
