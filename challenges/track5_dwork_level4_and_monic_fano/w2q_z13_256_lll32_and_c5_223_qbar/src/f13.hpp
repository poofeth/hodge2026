// f13.hpp
// Small exact layer over F_13 used by the blind recovery stage: monomials in six and in five and four
// variables, dense forms, row reduction, and canonical keys for lines and 3-planes.
#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <vector>

namespace f13 {

constexpr int P = 13;
constexpr int INV[13] = {0, 1, 7, 9, 10, 8, 11, 2, 5, 3, 4, 6, 12};
inline int md(int a) { a %= P; return a < 0 ? a + P : a; }

// ---- monomials in n variables -------------------------------------------------------------
inline long long binom(int n, int k) { if (k < 0 || n < 0 || k > n) return 0; long long r = 1; for (int i = 1; i <= k; ++i) r = r * (n - k + i) / i; return r; }
inline long long nmonv(int n, int d) { return d < 0 ? 0 : binom(d + n - 1, n - 1); }

template <int N>
struct MonsN {
    std::vector<std::vector<std::array<int, N>>> by_deg;
    explicit MonsN(int maxd) {
        by_deg.resize(maxd + 1);
        for (int d = 0; d <= maxd; ++d) gen(d);
    }
    void gen(int d) {
        std::array<int, N> cur{};
        rec(0, d, cur, by_deg[d]);
    }
    void rec(int idx, int rem, std::array<int, N>& cur, std::vector<std::array<int, N>>& out) {
        if (idx == N - 1) { cur[N - 1] = rem; out.push_back(cur); return; }
        for (int v = rem; v >= 0; --v) { cur[idx] = v; rec(idx + 1, rem - v, cur, out); }
    }
    static int index(const std::array<int, N>& m) {
        int d = 0; for (int i = 0; i < N; ++i) d += m[i];
        long long idx = 0; int rem = d;
        for (int v = 0; v < N - 1; ++v) {
            int nv = N - 1 - v;
            for (int e = rem; e > m[v]; --e) idx += nmonv(nv, rem - e);
            rem -= m[v];
        }
        return static_cast<int>(idx);
    }
    const std::vector<std::array<int, N>>& operator[](int d) const { return by_deg[d]; }
};

inline const MonsN<6>& M6() { static const MonsN<6> T(13); return T; }
inline const MonsN<5>& M5() { static const MonsN<5> T(7); return T; }
inline const MonsN<4>& M4() { static const MonsN<4> T(7); return T; }

using Mon6 = std::array<int, 6>;

// ---- dense linear algebra ------------------------------------------------------------------
// Reduced row echelon in place; returns the pivot columns.
inline std::vector<int> rref(std::vector<std::vector<int>>& A, int nc) {
    std::vector<int> piv;
    int nr = static_cast<int>(A.size()), r = 0;
    for (int c = 0; c < nc && r < nr; ++c) {
        int p = -1;
        for (int i = r; i < nr; ++i) if (md(A[i][c])) { p = i; break; }
        if (p < 0) continue;
        std::swap(A[r], A[p]);
        int iv = INV[md(A[r][c])];
        for (int j = 0; j < nc; ++j) A[r][j] = md(A[r][j] * iv);
        for (int i = 0; i < nr; ++i) if (i != r && md(A[i][c])) {
            int f = md(A[i][c]);
            for (int j = 0; j < nc; ++j) A[i][j] = md(A[i][j] - f * A[r][j]);
        }
        piv.push_back(c);
        ++r;
    }
    A.resize(nr);
    return piv;
}
inline int rank_of(std::vector<std::vector<int>> A, int nc) { return static_cast<int>(rref(A, nc).size()); }

// Canonical key of the row span of a k x 6 matrix.
inline std::string span_key(std::vector<std::vector<int>> A) {
    auto piv = rref(A, 6);
    std::string s;
    s.reserve(8 + piv.size() * 7);
    s += static_cast<char>('0' + piv.size());
    for (size_t r = 0; r < piv.size(); ++r) for (int c = 0; c < 6; ++c) s += static_cast<char>('a' + md(A[r][c]));
    return s;
}
inline std::vector<std::vector<int>> span_basis(std::vector<std::vector<int>> A) {
    auto piv = rref(A, 6);
    A.resize(piv.size());
    return A;
}

}   // namespace f13
