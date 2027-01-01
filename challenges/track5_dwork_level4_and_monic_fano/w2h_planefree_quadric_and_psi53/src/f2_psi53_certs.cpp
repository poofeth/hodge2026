// f2_psi53_certs.cpp
//
// Exhaustive finite-field certificates at the Dwork sextic fiber F_psi with 6*psi = 10 (psi = 5/3),
// written in the C_5 Fourier coordinates (x5, u0, u1, u2, u3, u4) (exponent order in Mon6):
//   F = x5^6 + 5^-5 * sum_{wt(c) = 0} multinom(6; c) u^c - (6 psi) 5^-5 * x5 * det Circ(u0..u4),
// where wt(u^c) = c1 + 2 c2 + 3 c3 + 4 c4 mod 5.
//
// Part L: C_5-character partition span test. For each partition (r0, r1, r2) with
//         r0 + 2 r1 + 2 r2 = 6, compute the span of the allowed cubic products and test
//         whether F lies in it (the only correct linear exclusion criterion).
// Part A: C_5-character (2,1,1) decompositions F = W0*WT0 + A*B + C*D over F_61, with
//         W0, WT0 of weight 0, A, B, C, D of weights 1, 4, 2, 3, in the normalized chart of the
//         seed solver: W0 restricted to the fixed line u1 = .. = u4 = 0 is a monic cubic factor
//         of F restricted to that line, the u3^2 block of A equals the u1^5 block W of F, and the
//         u1^3 coefficient of D equals 1.
// Part B: sign-twisted D_5 39-parameter 6x6 quadric Pfaffian ansatz Pf_6(K) = F over F_331.
//
// Port of w2g_seed/f2_exhaustive_certs.cpp (same search, same normalizations). Changes:
//   * results do not depend on the thread count (per-task buffers merged in task order,
//     no early exit, solution lists sorted canonically);
//   * every reported full solution is re-verified by direct polynomial multiplication;
//   * the hard-coded factorizations, the non-square, and every modular inverse are checked;
//   * the solver's structural preconditions are checked and reported (out of scope -> flagged);
//   * randomized and degenerate planted controls with exact planted-point recovery checks.
//
// Build: c++ -std=c++20 -O3 -pthread f2_psi53_certs.cpp -o f2_psi53_certs

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <mutex>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

using Mon6 = std::array<int, 6>;
using Poly6 = std::map<Mon6, int>;

// ---------------------------------------------------------------------------------------------
// Basic arithmetic, monomials, threading
// ---------------------------------------------------------------------------------------------
static int g_threads = 1;

inline int mulp(int a, int b, int p) { return static_cast<int>((1LL * a * b) % p); }
inline int modp(long long a, int p) { long long r = a % p; return static_cast<int>(r < 0 ? r + p : r); }

int mod_pow(long long a, long long e, int p) {
    long long r = 1;
    a = ((a % p) + p) % p;
    while (e > 0) {
        if (e & 1) r = (r * a) % p;
        a = (a * a) % p;
        e >>= 1;
    }
    return static_cast<int>(r);
}

std::vector<int> inv_table(int p) {
    std::vector<int> inv(p, 0);
    for (int i = 1; i < p; ++i) inv[i] = mod_pow(i, p - 2, p);
    return inv;
}

[[noreturn]] void die(const std::string& msg) {
    std::cerr << "FATAL: " << msg << "\n";
    std::exit(3);
}

// Checked inverse: the seed code silently used inv[0] = 0 in a few places.
inline int cinv(const std::vector<int>& inv, int a, const char* where) {
    if (a == 0) die(std::string("inverse of zero in ") + where);
    return inv[a];
}

void gen_mon6_rec(int idx, int rem, Mon6& cur, std::vector<Mon6>& out) {
    if (idx == 5) { cur[5] = rem; out.push_back(cur); return; }
    for (int v = rem; v >= 0; --v) { cur[idx] = v; gen_mon6_rec(idx + 1, rem - v, cur, out); }
}

// Same order as the seed: descending lex in (x5, u0, u1, u2, u3, u4).
std::vector<Mon6> gen_mon6(int deg) {
    std::vector<Mon6> out;
    Mon6 cur{};
    gen_mon6_rec(0, deg, cur, out);
    return out;
}

int wt_u(const Mon6& m) { return (m[2] + 2 * m[3] + 3 * m[4] + 4 * m[5]) % 5; }

// sigma: u_k -> u_{2k} (u1 -> u2 -> u4 -> u3 -> u1) on exponent vectors.
Mon6 sigma_mon(const Mon6& m) { return {m[0], m[1], m[4], m[2], m[5], m[3]}; }

Mon6 mon_mul(const Mon6& a, const Mon6& b) {
    Mon6 r{};
    for (int k = 0; k < 6; ++k) r[k] = a[k] + b[k];
    return r;
}

int getc(const Poly6& F, const Mon6& m) {
    auto it = F.find(m);
    return (it == F.end()) ? 0 : it->second;
}

void poly_clean(Poly6& P, int p) {
    for (auto it = P.begin(); it != P.end();) {
        it->second = modp(it->second, p);
        if (it->second == 0) it = P.erase(it); else ++it;
    }
}

Poly6 poly_mul(const Poly6& A, const Poly6& B, int p) {
    Poly6 R;
    for (const auto& [ma, va] : A) if (va)
        for (const auto& [mb, vb] : B) if (vb) {
            Mon6 m = mon_mul(ma, mb);
            R[m] = static_cast<int>((R[m] + 1LL * va * vb) % p);
        }
    poly_clean(R, p);
    return R;
}

void poly_add_into(Poly6& dst, const Poly6& src, int p) {
    for (const auto& [m, v] : src) dst[m] = static_cast<int>((dst[m] + 1LL * v) % p);
    poly_clean(dst, p);
}

Poly6 poly_sigma(const Poly6& P) {
    Poly6 R;
    for (const auto& [m, v] : P) R[sigma_mon(m)] = v;
    return R;
}

// Dynamic-schedule parallel loop; fn(task_index, thread_id). Results must be written into
// per-task slots by the caller so that merged output is independent of scheduling.
template <class Fn>
void parallel_for(size_t n, Fn&& fn) {
    int nt = std::max(1, g_threads);
    if (nt == 1 || n <= 1) {
        for (size_t i = 0; i < n; ++i) fn(i, 0);
        return;
    }
    std::atomic<size_t> next{0};
    auto worker = [&](int tid) {
        for (;;) {
            size_t i = next.fetch_add(1, std::memory_order_relaxed);
            if (i >= n) break;
            fn(i, tid);
        }
    };
    std::vector<std::thread> pool;
    int use = static_cast<int>(std::min<size_t>(static_cast<size_t>(nt), n));
    for (int t = 0; t < use; ++t) pool.emplace_back(worker, t);
    for (auto& th : pool) th.join();
}

double now_sec() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

int dense_rank_mod_p(std::vector<std::vector<int>> mat, int ncols, int p) {
    int nrows = static_cast<int>(mat.size());
    int rk = 0;
    for (int c = 0; c < ncols && rk < nrows; ++c) {
        int piv = -1;
        for (int r = rk; r < nrows; ++r) if (mat[r][c] % p != 0) { piv = r; break; }
        if (piv == -1) continue;
        std::swap(mat[rk], mat[piv]);
        int iv = mod_pow(mat[rk][c], p - 2, p);
        for (int j = c; j < ncols; ++j) mat[rk][j] = static_cast<int>((1LL * mat[rk][j] * iv) % p);
        for (int r = 0; r < nrows; ++r) if (r != rk && mat[r][c]) {
            int f = mat[r][c];
            for (int j = c; j < ncols; ++j) mat[r][j] = modp(mat[r][j] - 1LL * f * mat[rk][j], p);
        }
        ++rk;
    }
    return rk;
}

// ---------------------------------------------------------------------------------------------
// The target F_psi in Fourier coordinates
// ---------------------------------------------------------------------------------------------
// Integer model G = 5^5 * F = 5^5 x5^6 + sum_{wt 0} multinom u^c - (6 psi) x5 det Circ(u).
std::map<Mon6, long long> build_G_integer(int six_psi) {
    int fact[7] = {1, 1, 2, 6, 24, 120, 720};
    std::map<Mon6, long long> G;
    G[{6, 0, 0, 0, 0, 0}] = 3125;
    std::function<void(int, int, std::array<int, 5>&)> rec5 = [&](int idx, int rem, std::array<int, 5>& c5) {
        if (idx == 4) {
            c5[4] = rem;
            if ((c5[1] + 2 * c5[2] + 3 * c5[3] + 4 * c5[4]) % 5 == 0) {
                long long mult = 720 / (fact[c5[0]] * fact[c5[1]] * fact[c5[2]] * fact[c5[3]] * fact[c5[4]]);
                Mon6 m = {0, c5[0], c5[1], c5[2], c5[3], c5[4]};
                G[m] += mult;
            }
            return;
        }
        for (int v = rem; v >= 0; --v) { c5[idx] = v; rec5(idx + 1, rem - v, c5); }
    };
    std::array<int, 5> c5{};
    rec5(0, 6, c5);
    if (six_psi != 0) {
        std::array<int, 5> perm = {0, 1, 2, 3, 4};
        do {
            int inv_cnt = 0;
            for (int a = 0; a < 5; ++a)
                for (int b = a + 1; b < 5; ++b)
                    if (perm[a] > perm[b]) ++inv_cnt;
            long long sgn = (inv_cnt & 1) ? -1 : 1;
            Mon6 m = {1, 0, 0, 0, 0, 0};
            for (int r = 0; r < 5; ++r) m[1 + ((perm[r] - r + 5) % 5)] += 1;
            G[m] += -1LL * six_psi * sgn;
        } while (std::next_permutation(perm.begin(), perm.end()));
    }
    for (auto it = G.begin(); it != G.end();) {
        if (it->second == 0) it = G.erase(it); else ++it;
    }
    return G;
}

// F mod p (same convention as the seed: coefficients of G times 5^-5).
Poly6 build_F_psi_fourier(int p, int six_psi) {
    int inv3125 = mod_pow(mod_pow(5, p - 2, p), 5, p);
    auto G = build_G_integer(six_psi);
    Poly6 F;
    for (const auto& [m, v] : G) F[m] = modp(static_cast<long long>(modp(v, p)) * inv3125, p);
    poly_clean(F, p);
    return F;
}

// ---------------------------------------------------------------------------------------------
// JSON helper
// ---------------------------------------------------------------------------------------------
struct Json {
    std::ostringstream os;
    bool first = true;
    std::vector<bool> stack_first;
    void raw(const std::string& s) { os << s; }
};

std::string jarr(const std::vector<int>& v) {
    std::ostringstream o;
    o << "[";
    for (size_t i = 0; i < v.size(); ++i) o << (i ? "," : "") << v[i];
    o << "]";
    return o.str();
}
template <size_t N>
std::string jarr(const std::array<int, N>& v) {
    return jarr(std::vector<int>(v.begin(), v.end()));
}
std::string jmon(const Mon6& m) { return jarr(m); }
std::string jb(bool b) { return b ? "true" : "false"; }

// ---------------------------------------------------------------------------------------------
// Part L: partition span test
// ---------------------------------------------------------------------------------------------
struct PartitionRow {
    int r0, r1, r2;
    int span_rank;          // rank of the allowed product span (seed number)
    int span_plus_F_rank;   // rank after appending F mod 61
    int F_support_outside;  // number of F-support monomials outside the span (mod 61)
    int F_support_outside_Q;// same over Q (integer model G)
    std::vector<Mon6> witnesses;  // up to 4 outside monomials
};

std::vector<PartitionRow> run_partition_span_test(int p) {
    auto M3 = gen_mon6(3), M6 = gen_mon6(6);
    std::vector<Mon6> B3[5], B6_0;
    std::map<Mon6, int> idx6_0;
    for (const auto& m : M3) B3[wt_u(m)].push_back(m);
    for (const auto& m : M6) if (wt_u(m) == 0) { idx6_0[m] = static_cast<int>(B6_0.size()); B6_0.push_back(m); }
    Poly6 F = build_F_psi_fourier(p, 10);
    auto G = build_G_integer(10);

    auto product_rows = [&](int k1, int k2) {
        std::vector<std::vector<int>> rows;
        for (size_t i = 0; i < B3[k1].size(); ++i)
            for (size_t j = (k1 == k2 ? i : 0); j < B3[k2].size(); ++j) {
                std::vector<int> r(94, 0);
                r[idx6_0.at(mon_mul(B3[k1][i], B3[k2][j]))] = 1;
                rows.push_back(r);
            }
        return rows;
    };
    auto r00 = product_rows(0, 0), r14 = product_rows(1, 4), r23 = product_rows(2, 3);
    std::vector<int> Fvec(94, 0);
    for (int i = 0; i < 94; ++i) Fvec[i] = getc(F, B6_0[i]);

    std::vector<PartitionRow> out;
    for (int r0 = 0; r0 <= 6; ++r0)
        for (int r1 = 0; 2 * r1 <= 6 - r0; ++r1) {
            int r2 = 6 - r0 - 2 * r1;
            if (r2 % 2 != 0) continue;
            r2 /= 2;
            std::vector<std::vector<int>> rows;
            if (r0 > 0) rows.insert(rows.end(), r00.begin(), r00.end());
            if (r1 > 0) rows.insert(rows.end(), r14.begin(), r14.end());
            if (r2 > 0) rows.insert(rows.end(), r23.begin(), r23.end());
            PartitionRow pr{};
            pr.r0 = r0; pr.r1 = r1; pr.r2 = r2;
            pr.span_rank = dense_rank_mod_p(rows, 94, p);
            auto rowsF = rows;
            rowsF.push_back(Fvec);
            pr.span_plus_F_rank = dense_rank_mod_p(rowsF, 94, p);
            // Supports: the span is spanned by the reachable monomials themselves.
            std::vector<bool> reach(94, false);
            for (const auto& r : rows)
                for (int c = 0; c < 94; ++c) if (r[c]) reach[c] = true;
            int outside = 0, outsideQ = 0;
            for (int c = 0; c < 94; ++c) {
                if (reach[c]) continue;
                if (Fvec[c] != 0) {
                    ++outside;
                    if (pr.witnesses.size() < 4) pr.witnesses.push_back(B6_0[c]);
                }
                auto it = G.find(B6_0[c]);
                if (it != G.end() && it->second != 0) ++outsideQ;
            }
            pr.F_support_outside = outside;
            pr.F_support_outside_Q = outsideQ;
            out.push_back(pr);
        }
    return out;
}

// ---------------------------------------------------------------------------------------------
// Part A: C_5-character (2,1,1) solver
// ---------------------------------------------------------------------------------------------
struct C5Basis {
    std::vector<Mon6> B3[5];
    std::vector<Mon6> B6_0;
    std::map<Mon6, int> idx6_0;
    std::map<Mon6, int> idx3[5];
    C5Basis() {
        auto M3 = gen_mon6(3), M6 = gen_mon6(6);
        for (const auto& m : M3) B3[wt_u(m)].push_back(m);
        for (int w = 0; w < 5; ++w)
            for (int i = 0; i < static_cast<int>(B3[w].size()); ++i) idx3[w][B3[w][i]] = i;
        for (const auto& m : M6) if (wt_u(m) == 0) {
            idx6_0[m] = static_cast<int>(B6_0.size());
            B6_0.push_back(m);
        }
    }
};

struct SliceSurv {
    int ci;
    std::array<int, 4> C1, C2;
    std::array<int, 2> M1, M2;
    std::array<int, 3> qU, qV;
    int u_mix, v_mix;
    int other_cube;
};

struct C5Sol {
    int ci;
    std::array<int, 12> W0, WT0;
    std::array<int, 11> A, B, C, D;
    bool operator<(const C5Sol& o) const {
        return std::tie(ci, W0, WT0, A, B, C, D) < std::tie(o.ci, o.W0, o.WT0, o.A, o.B, o.C, o.D);
    }
    bool operator==(const C5Sol& o) const {
        return std::tie(ci, W0, WT0, A, B, C, D) == std::tie(o.ci, o.W0, o.WT0, o.A, o.B, o.C, o.D);
    }
};

using CubicPairs = std::vector<std::pair<std::array<int, 4>, std::array<int, 4>>>;

// Monic cubic factor pairs of F restricted to the fixed line u1 = .. = u4 = 0, in the solver's
// normalization (u0 rescaled by 5). Cheap: p^3 trial divisions.
CubicPairs compute_cubic_pairs(int p, const Poly6& F_map) {
    const int inv5 = mod_pow(5, p - 2, p);
    int Pz[7]{};
    for (int k = 0; k <= 6; ++k) Pz[k] = static_cast<int>((1LL * getc(F_map, {k, 6 - k, 0, 0, 0, 0}) * mod_pow(5, 6 - k, p)) % p);
    CubicPairs out;
    for (int a2 = 0; a2 < p; ++a2)
        for (int a1 = 0; a1 < p; ++a1)
            for (int a0 = 0; a0 < p; ++a0) {
                int r[7] = {Pz[0], Pz[1], Pz[2], Pz[3], Pz[4], Pz[5], Pz[6]};
                int q[4]{};
                for (int sh = 3; sh >= 0; --sh) {
                    int f = r[sh + 3]; q[sh] = f; r[sh + 3] = 0;
                    r[sh + 2] = modp(r[sh + 2] - 1LL * f * a2, p);
                    r[sh + 1] = modp(r[sh + 1] - 1LL * f * a1, p);
                    r[sh] = modp(r[sh] - 1LL * f * a0, p);
                }
                if (r[0] == 0 && r[1] == 0 && r[2] == 0) {
                    std::array<int, 4> C1z = {a0, a1, a2, 1}, C2z = {q[0], q[1], q[2], 1};
                    std::array<int, 4> C1{}, C2{};
                    for (int k = 0; k <= 3; ++k) {
                        int sc = mod_pow(inv5, 3 - k, p);
                        C1[k] = static_cast<int>((1LL * C1z[k] * sc) % p);
                        C2[k] = static_cast<int>((1LL * C2z[k] * sc) % p);
                    }
                    out.push_back({C1, C2});
                }
            }
    return out;
}

struct C5Result {
    int p = 0;
    bool preconditions_ok = true;
    std::string precondition_note;
    int cubic_pairs = 0;
    std::vector<std::pair<std::array<int, 4>, std::array<int, 4>>> pairs;
    size_t slice_survivors = 0;
    size_t qU_zero_survivors = 0;
    size_t raw_hits = 0;             // full-solution hits before deduplication
    std::vector<C5Sol> sols;         // deduplicated, sorted
    bool all_sols_reverified = true;
    bool target_found = false;       // only meaningful in targeted mode
    bool early_exit = false;         // true if a targeted scan stopped before exhausting
    double elapsed_sec = 0.0;
};

// Rebuild F from a decomposition (independent check of any reported solution).
Poly6 c5_decomp_to_poly(const C5Basis& Bs, const C5Sol& s, int p) {
    Poly6 W0, WT0, A, B, C, D;
    for (int i = 0; i < 12; ++i) { if (s.W0[i]) W0[Bs.B3[0][i]] = s.W0[i]; if (s.WT0[i]) WT0[Bs.B3[0][i]] = s.WT0[i]; }
    for (int i = 0; i < 11; ++i) {
        if (s.A[i]) A[Bs.B3[1][i]] = s.A[i];
        if (s.B[i]) B[Bs.B3[4][i]] = s.B[i];
        if (s.C[i]) C[Bs.B3[2][i]] = s.C[i];
        if (s.D[i]) D[Bs.B3[3][i]] = s.D[i];
    }
    Poly6 R = poly_mul(W0, WT0, p);
    poly_add_into(R, poly_mul(A, B, p), p);
    poly_add_into(R, poly_mul(C, D, p), p);
    return R;
}

// Scan modes.
//  * target == nullptr and restrict_ci < 0: exhaustive scan. Every reported count is independent
//    of the thread count (per-task buffers merged in task index order).
//  * restrict_ci >= 0: the scan is confined to that cubic-pair index and, when restrict_qA >= 0,
//    to that single qA cell. Still exhaustive inside the restriction and fully deterministic.
//    Used for planted-control recovery, where an unrestricted enumeration of every solution of a
//    planted instance is combinatorially far more expensive than the Guillera scan.
//  * sol_cap > 0: stop once that many solutions have been emitted; the verdict "at least sol_cap
//    solutions exist" is thread-count independent, the exact counts become partial.
struct C5Scan {
    const C5Sol* target = nullptr;
    int restrict_ci = -1;
    int restrict_qA = -1;
    bool use_restrict_qU = false;
    std::array<int, 3> restrict_qU{};
    bool use_restrict_qV = false;
    std::array<int, 3> restrict_qV{};
    size_t sol_cap = 0;
};

C5Result solve_c5_211_exhaustive(int p, const Poly6& F_map, const C5Scan& scan = C5Scan{}) {
    double t0 = now_sec();
    C5Result res{};
    res.p = p;
    const C5Sol* target = scan.target;
    std::atomic<bool> hit_target{false};
    std::atomic<size_t> emitted{0};
    const std::vector<int> inv = inv_table(p);
    C5Basis Bs;
    auto getF = [&](const Mon6& m) -> int { return getc(F_map, m); };

    // Structural preconditions used by the seed cascade.
    {
        std::ostringstream note;
        // sigma-invariance of F (the cascade reuses the u1-u4 slice survivors for the u2-u3 slice
        // and equates the coefficients of sigma-related monomials).
        Poly6 Fs = poly_sigma(F_map);
        Poly6 Fc = F_map;
        poly_clean(Fs, p); poly_clean(Fc, p);
        if (Fs != Fc) { res.preconditions_ok = false; note << "F is not sigma-invariant; "; }
        for (const auto& [m, v] : F_map)
            if (v && wt_u(m) != 0) { res.preconditions_ok = false; note << "F has non-invariant monomials; "; break; }
        if (getF({6, 0, 0, 0, 0, 0}) != 1) { res.preconditions_ok = false; note << "[x5^6]F != 1; "; }
        if (getF({0, 1, 5, 0, 0, 0}) == 0) { res.preconditions_ok = false; note << "w_lin0 == 0; "; }
        res.precondition_note = note.str();
        if (!res.preconditions_ok) { res.elapsed_sec = now_sec() - t0; return res; }
    }

    // 1. Fixed-line sextic P(z) = F(x5 = z, u0 = 5, u1..u4 = 0) and its monic cubic factors.
    CubicPairs cubic_pairs = compute_cubic_pairs(p, F_map);
    res.cubic_pairs = static_cast<int>(cubic_pairs.size());
    res.pairs = cubic_pairs;

    const int RHS1[5] = {getF({0, 4, 1, 0, 0, 1}), getF({1, 3, 1, 0, 0, 1}), getF({2, 2, 1, 0, 0, 1}),
                         getF({3, 1, 1, 0, 0, 1}), getF({4, 0, 1, 0, 0, 1})};
    const int RHS2[3] = {getF({0, 2, 2, 0, 0, 2}), getF({1, 1, 2, 0, 0, 2}), getF({2, 0, 2, 0, 0, 2})};
    const int w_lin0 = getF({0, 1, 5, 0, 0, 0});
    const int w_lin1 = getF({1, 0, 5, 0, 0, 0});
    const int Wsq[3] = {static_cast<int>((1LL * w_lin0 * w_lin0) % p), static_cast<int>((2LL * w_lin0 * w_lin1) % p),
                        static_cast<int>((1LL * w_lin1 * w_lin1) % p)};
    const int rhs_33 = getF({0, 0, 3, 0, 0, 3});

    std::vector<std::array<int, 3>> proj_qU;
    if (scan.use_restrict_qU) {
        proj_qU.push_back(scan.restrict_qU);
    } else {
        proj_qU.push_back({1, 0, 0});
        for (int a0 = 0; a0 < p; ++a0) proj_qU.push_back({a0, 1, 0});
        for (int a1 = 0; a1 < p; ++a1) for (int a0 = 0; a0 < p; ++a0) proj_qU.push_back({a0, a1, 1});
        proj_qU.push_back({0, 0, 0});
    }

    const int R_tr[3] = {getF({0, 2, 3, 1, 0, 0}), getF({1, 1, 3, 1, 0, 0}), getF({2, 0, 3, 1, 0, 0})};
    const int rhs_4101 = getF({0, 0, 4, 1, 0, 1});
    const int F_e8[4] = {getF({0, 3, 2, 0, 1, 0}), getF({1, 2, 2, 0, 1, 0}), getF({2, 1, 2, 0, 1, 0}), getF({3, 0, 2, 0, 1, 0})};
    const int F_e9[4] = {getF({0, 3, 1, 2, 0, 0}), getF({1, 2, 1, 2, 0, 0}), getF({2, 1, 1, 2, 0, 0}), getF({3, 0, 1, 2, 0, 0})};

    // Product index tables and F on the 94 invariant sextic monomials.
    int mul00[12][12], mul14[11][11], mul23[11][11];
    for (int i = 0; i < 12; ++i)
        for (int j = 0; j < 12; ++j) mul00[i][j] = Bs.idx6_0.at(mon_mul(Bs.B3[0][i], Bs.B3[0][j]));
    for (int i = 0; i < 11; ++i)
        for (int j = 0; j < 11; ++j) {
            mul14[i][j] = Bs.idx6_0.at(mon_mul(Bs.B3[1][i], Bs.B3[4][j]));
            mul23[i][j] = Bs.idx6_0.at(mon_mul(Bs.B3[2][i], Bs.B3[3][j]));
        }
    std::vector<int> F_vec94(94, 0);
    for (int i = 0; i < 94; ++i) F_vec94[i] = getF(Bs.B6_0[i]);

    const int iw0 = cinv(inv, w_lin0, "w_lin0");
    auto evalW = [&](int q_k0, int q_k1, int q_k2) -> int {
        long long v = 1LL * Wsq[0] * q_k2 - 1LL * w_lin0 * w_lin1 % p * q_k1 + 1LL * Wsq[2] * q_k0;
        return modp(v, p);
    };
    const int rhsW = evalW(R_tr[0], R_tr[1], R_tr[2]);

    std::vector<C5Sol> all_sols;
    size_t raw_hits = 0;

    for (size_t ci = 0; ci < cubic_pairs.size(); ++ci) {
        if (scan.restrict_ci >= 0 && static_cast<int>(ci) != scan.restrict_ci) continue;
        if (hit_target.load(std::memory_order_relaxed)) { res.early_exit = true; break; }
        if (scan.sol_cap && emitted.load(std::memory_order_relaxed) >= scan.sol_cap) { res.early_exit = true; break; }
        const auto C1 = cubic_pairs[ci].first;
        const auto C2 = cubic_pairs[ci].second;
        int aug[5][9]{};
        for (int k = 0; k <= 3; ++k) {
            aug[k][0] = (aug[k][0] + C1[k]) % p;
            aug[k + 1][1] = (aug[k + 1][1] + C1[k]) % p;
            aug[k][2] = (aug[k][2] + C2[k]) % p;
            aug[k + 1][3] = (aug[k + 1][3] + C2[k]) % p;
        }
        for (int r = 0; r < 5; ++r) aug[r][4 + r] = 1;
        int rk = 0;
        for (int c = 0; c < 4; ++c) {
            int piv = -1;
            for (int r = rk; r < 5; ++r) if (aug[r][c]) { piv = r; break; }
            if (piv == -1) continue;
            std::swap(aug[rk], aug[piv]);
            int iv = inv[aug[rk][c]];
            for (int j = c; j < 9; ++j) aug[rk][j] = static_cast<int>((1LL * aug[rk][j] * iv) % p);
            for (int r = 0; r < 5; ++r) if (r != rk && aug[r][c]) {
                int f = aug[r][c];
                for (int j = c; j < 9; ++j) aug[r][j] = modp(aug[r][j] - 1LL * f * aug[rk][j], p);
            }
            ++rk;
        }
        if (rk < 4) {
            // C1 and C2 share a factor: the seed skipped such pairs. Flag as out of scope.
            res.preconditions_ok = false;
            res.precondition_note += "cubic pair with common factor skipped; ";
            continue;
        }
        int nu[5], T[4][5];
        for (int j = 0; j < 5; ++j) {
            nu[j] = aug[4][4 + j];
            for (int r = 0; r < 4; ++r) T[r][j] = aug[r][4 + j];
        }
        int nu_rhs = 0;
        for (int j = 0; j < 5; ++j) nu_rhs = static_cast<int>((nu_rhs + 1LL * nu[j] * RHS1[j]) % p);

        // Slice u2 = u3 = 0: enumerate survivors per projective qU class (task = qU index).
        std::vector<std::vector<SliceSurv>> per_task(proj_qU.size());
        parallel_for(proj_qU.size(), [&](size_t qi, int) {
            auto& out = per_task[qi];
            const auto qU = proj_qU[qi];
            const bool qU_zero = (qU[0] == 0 && qU[1] == 0 && qU[2] == 0);
            int cB[3]{};
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) cB[j] = static_cast<int>((cB[j] + 1LL * nu[i + j] * qU[i]) % p);
            int piv_cb = (cB[2] != 0) ? 2 : ((cB[1] != 0) ? 1 : ((cB[0] != 0) ? 0 : -1));
            if (piv_cb == -1 && nu_rhs != 0) return;
            int o1 = (piv_cb == 0) ? 1 : 0, o2 = (piv_cb == 2) ? 1 : 2;
            if (piv_cb == -1) { o1 = 0; o2 = 1; }
            int lim_p = (piv_cb == -1) ? p : 1;
            // A fixed qV makes the enumeration a single point (planted-control recovery).
            const int n_o1 = scan.use_restrict_qV ? 1 : p;
            const int n_o2 = scan.use_restrict_qV ? 1 : p;
            if (scan.use_restrict_qV) lim_p = 1;
            for (int v_o1 = 0; v_o1 < n_o1; ++v_o1)
                for (int v_o2 = 0; v_o2 < n_o2; ++v_o2)
                    for (int v_free = 0; v_free < lim_p; ++v_free) {
                        std::array<int, 3> qV{};
                        if (scan.use_restrict_qV) {
                            qV = scan.restrict_qV;
                            // The fixed qV must still satisfy the slice constraint nu . RHS1.
                            int chk = 0;
                            for (int i = 0; i < 3; ++i) chk = modp(chk + 1LL * cB[i] * qV[i], p);
                            if (chk != nu_rhs) continue;
                        } else if (piv_cb == -1) {
                            qV = {v_o1, v_o2, v_free};
                        } else {
                            qV[o1] = v_o1; qV[o2] = v_o2;
                            int rem_cb = modp(nu_rhs - 1LL * cB[o1] * v_o1 - 1LL * cB[o2] * v_o2, p);
                            qV[piv_cb] = static_cast<int>((1LL * rem_cb * inv[cB[piv_cb]]) % p);
                        }
                        int diff1[5];
                        for (int j = 0; j < 5; ++j) diff1[j] = RHS1[j];
                        for (int i = 0; i < 3; ++i)
                            for (int j = 0; j < 3; ++j) diff1[i + j] = modp(diff1[i + j] - 1LL * qU[i] * qV[j], p);
                        long long a20 = 0, a21 = 0, a10 = 0, a11 = 0;
                        for (int j = 0; j < 5; ++j) {
                            a20 += 1LL * T[0][j] * diff1[j];
                            a21 += 1LL * T[1][j] * diff1[j];
                            a10 += 1LL * T[2][j] * diff1[j];
                            a11 += 1LL * T[3][j] * diff1[j];
                        }
                        int M20 = modp(a20, p), M21 = modp(a21, p), M10 = modp(a10, p), M11 = modp(a11, p);
                        int rem2[3] = {modp(RHS2[0] - 1LL * M10 * M20, p), modp(RHS2[1] - 1LL * M10 * M21 - 1LL * M11 * M20, p),
                                       modp(RHS2[2] - 1LL * M11 * M21, p)};
                        int qV_w = 0, qU_w = 0, rem_w = 0;
                        if (w_lin1 != 0) {
                            int rt = static_cast<int>((1LL * (p - w_lin0) * inv[w_lin1]) % p);
                            int rt2 = static_cast<int>((1LL * rt * rt) % p);
                            qV_w = modp(qV[0] + 1LL * qV[1] * rt + 1LL * qV[2] * rt2, p);
                            qU_w = modp(qU[0] + 1LL * qU[1] * rt + 1LL * qU[2] * rt2, p);
                            rem_w = modp(rem2[0] + 1LL * rem2[1] * rt + 1LL * rem2[2] * rt2, p);
                        } else {
                            qV_w = qV[2]; qU_w = qU[2]; rem_w = rem2[2];
                        }
                        int um_end = qU_zero ? 2 : p;
                        for (int um = 0; um < um_end; ++um) {
                            int rhs_vm = modp(rem_w - 1LL * um * qV_w, p);
                            auto try_vm = [&](int vm) {
                                int c10 = modp(rhs_33 - 1LL * um * vm, p);
                                if (!c10) return;
                                int ic10 = inv[c10];
                                if (modp(1LL * um * qV[0] + 1LL * vm * qU[0] + 1LL * ic10 * Wsq[0], p) == rem2[0] &&
                                    modp(1LL * um * qV[1] + 1LL * vm * qU[1] + 1LL * ic10 * Wsq[1], p) == rem2[1] &&
                                    modp(1LL * um * qV[2] + 1LL * vm * qU[2] + 1LL * ic10 * Wsq[2], p) == rem2[2]) {
                                    out.push_back({static_cast<int>(ci), C1, C2, {M10, M11}, {M20, M21}, qU, qV, um, vm, c10});
                                }
                            };
                            if (qU_w != 0) {
                                try_vm(static_cast<int>((1LL * rhs_vm * inv[qU_w]) % p));
                            } else if (rhs_vm == 0) {
                                int vm_end = (qU_zero && um == 0) ? 2 : p;
                                for (int vm = 0; vm < vm_end; ++vm) try_vm(vm);
                            }
                        }
                    }
        });
        std::vector<SliceSurv> survs;
        for (auto& v : per_task) survs.insert(survs.end(), v.begin(), v.end());
        res.slice_survivors += survs.size();
        for (const auto& s : survs) if (s.qU[0] == 0 && s.qU[1] == 0 && s.qU[2] == 0) ++res.qU_zero_survivors;
        if (survs.empty()) continue;

        // Annihilator L_ann of span(C1, C2) in binary cubics and the solve map S_inv.
        int caug[4][6]{};
        for (int k = 0; k < 4; ++k) { caug[k][0] = C2[k]; caug[k][1] = C1[k]; caug[k][2 + k] = 1; }
        int crk = 0;
        for (int c = 0; c < 2; ++c) {
            int piv = -1;
            for (int r = crk; r < 4; ++r) if (caug[r][c]) { piv = r; break; }
            if (piv == -1) continue;
            std::swap(caug[crk], caug[piv]);
            int iv = inv[caug[crk][c]];
            for (int j = c; j < 6; ++j) caug[crk][j] = static_cast<int>((1LL * caug[crk][j] * iv) % p);
            for (int r = 0; r < 4; ++r) if (r != crk && caug[r][c]) {
                int f = caug[r][c];
                for (int j = c; j < 6; ++j) caug[r][j] = modp(caug[r][j] - 1LL * f * caug[crk][j], p);
            }
            ++crk;
        }
        if (crk != 2) die("C1, C2 linearly dependent in the W-solve");
        int L_ann[2][4], S_inv[2][4];
        for (int j = 0; j < 4; ++j) {
            S_inv[0][j] = caug[0][2 + j]; S_inv[1][j] = caug[1][2 + j];
            L_ann[0][j] = caug[2][2 + j]; L_ann[1][j] = caug[3][2 + j];
        }

        // Index all rescaled survivor states by the scaled qU.
        const int p3 = p * p * p;
        struct UnprojFull {
            uint32_t surv_idx;
            int o_cube, io_cube;
            int V0, V1, V4, V8, U7;
            int L3, L6, il6;
            int qVW, iqVW;
        };
        std::vector<std::vector<UnprojFull>> by_q(p3);
        for (uint32_t si = 0; si < survs.size(); ++si) {
            const auto& sv = survs[si];
            bool u_all_zero = (sv.qU[0] == 0 && sv.qU[1] == 0 && sv.qU[2] == 0 && sv.u_mix == 0);
            int oc = sv.other_cube, ioc = cinv(inv, oc, "other_cube");
            int L3 = static_cast<int>((1LL * w_lin1 * ioc) % p);
            int L6 = static_cast<int>((1LL * w_lin0 * ioc) % p);
            int il6 = cinv(inv, L6, "L6");
            for (int al = 1; al < p; ++al) {
                int ial = inv[al];
                int q0 = static_cast<int>((1LL * al * sv.qU[0]) % p);
                int q1 = static_cast<int>((1LL * al * sv.qU[1]) % p);
                int q2 = static_cast<int>((1LL * al * sv.qU[2]) % p);
                int V4 = static_cast<int>((1LL * ial * sv.qV[0]) % p);
                int V1 = static_cast<int>((1LL * ial * sv.qV[1]) % p);
                int V0 = static_cast<int>((1LL * ial * sv.qV[2]) % p);
                int V8 = static_cast<int>((1LL * ial * sv.v_mix) % p);
                int U7 = static_cast<int>((1LL * al * sv.u_mix) % p);
                int qVW = evalW(V4, V1, V0);
                by_q[q0 + p * q1 + p * p * q2].push_back({si, oc, ioc, V0, V1, V4, V8, U7, L3, L6, il6, qVW, qVW ? inv[qVW] : 0});
                if (u_all_zero && sv.qV[0] == 0 && sv.qV[1] == 0 && sv.qV[2] == 0 && sv.v_mix == 0) break;
            }
        }
        std::vector<int> active_qA;
        for (int qid = 0; qid < p3; ++qid) if (!by_q[qid].empty()) active_qA.push_back(qid);
        std::stable_sort(active_qA.begin(), active_qA.end(), [&](int a, int b) { return by_q[a].size() > by_q[b].size(); });
        if (scan.restrict_qA >= 0) {
            std::vector<int> keep;
            for (int q : active_qA) if (q == scan.restrict_qA) keep.push_back(q);
            active_qA.swap(keep);
        }

        struct R23Pre {
            uint32_t surv_idx;
            int a9, ia9, C0, C1, C4, C9, D10, B3, B6, ib6, B7, D2, D5, qCW, iqCW;
        };

        std::vector<std::vector<C5Sol>> task_sols(active_qA.size());
        std::vector<size_t> task_hits(active_qA.size(), 0);
        parallel_for(active_qA.size(), [&](size_t ai, int) {
            if (hit_target.load(std::memory_order_relaxed)) return;
            if (scan.sol_cap && emitted.load(std::memory_order_relaxed) >= scan.sol_cap) return;
            auto& outs = task_sols[ai];
            size_t hits = 0;
            int qA_id = active_qA[ai];
            int qA[3] = {qA_id % p, (qA_id / p) % p, qA_id / (p * p)};
            int qAW = evalW(qA[0], qA[1], qA[2]);
            int iqAW = qAW ? inv[qAW] : 0;
            const auto& base14 = by_q[qA_id];

            int dR0 = modp(R_tr[0] - qA[0], p);
            int dR1 = modp(R_tr[1] - qA[1], p);
            int dR2 = modp(R_tr[2] - qA[2], p);
            int b5_c = static_cast<int>((1LL * iw0 * dR0) % p);
            int b2_c = static_cast<int>((1LL * iw0 * modp(dR1 - 1LL * w_lin1 * b5_c, p)) % p);

            std::vector<R23Pre> vr23;
            for (int c8 = 0; c8 < p; ++c8) {
                int b5_d0 = modp(-(1LL * iw0 * c8), p);
                int b2_d1 = b5_d0;
                int b2_d0 = modp(-(1LL * iw0 * ((1LL * w_lin1 * b5_d0) % p)), p);

                int M[3][4]{};
                M[0][0] = static_cast<int>((1LL * w_lin1 * b2_d0) % p);
                M[0][1] = static_cast<int>((1LL * w_lin1 * b2_d1) % p);
                M[0][2] = c8;
                M[0][3] = modp(dR2 - 1LL * w_lin1 * b2_c, p);

                int Pc[4], Pd[4][3]{};
                Pc[0] = static_cast<int>((1LL * qA[0] * b5_c) % p);
                Pd[0][0] = modp(1LL * qA[0] * b5_d0 + w_lin0, p);
                Pc[1] = modp(1LL * qA[0] * b2_c + 1LL * qA[1] * b5_c, p);
                Pd[1][0] = modp(1LL * qA[0] * b2_d0 + 1LL * qA[1] * b5_d0 + w_lin1, p);
                Pd[1][1] = modp(1LL * qA[0] * b2_d1 + w_lin0, p);
                Pc[2] = modp(1LL * qA[1] * b2_c + 1LL * qA[2] * b5_c, p);
                Pd[2][0] = modp(1LL * qA[1] * b2_d0 + 1LL * qA[2] * b5_d0, p);
                Pd[2][1] = modp(1LL * qA[1] * b2_d1 + w_lin1, p);
                Pd[2][2] = w_lin0;
                Pc[3] = static_cast<int>((1LL * qA[2] * b2_c) % p);
                Pd[3][0] = static_cast<int>((1LL * qA[2] * b2_d0) % p);
                Pd[3][1] = static_cast<int>((1LL * qA[2] * b2_d1) % p);
                Pd[3][2] = w_lin1;

                for (int a = 0; a < 2; ++a) {
                    long long rhs_a = 0;
                    for (int k = 0; k < 4; ++k) {
                        rhs_a += 1LL * L_ann[a][k] * modp(F_e8[k] - Pc[k], p);
                        for (int j = 0; j < 3; ++j) M[1 + a][j] = modp(M[1 + a][j] + 1LL * L_ann[a][k] * Pd[k][j], p);
                    }
                    M[1 + a][3] = modp(rhs_a, p);
                }

                int mrk = 0, pivs[3] = {-1, -1, -1};
                bool is_piv[3]{};
                for (int c = 0; c < 3 && mrk < 3; ++c) {
                    int piv = -1;
                    for (int r = mrk; r < 3; ++r) if (M[r][c]) { piv = r; break; }
                    if (piv == -1) continue;
                    std::swap(M[mrk], M[piv]);
                    int iv = inv[M[mrk][c]];
                    for (int j = c; j < 4; ++j) M[mrk][j] = static_cast<int>((1LL * M[mrk][j] * iv) % p);
                    for (int r = 0; r < 3; ++r) if (r != mrk && M[r][c]) {
                        int f = M[r][c];
                        for (int j = c; j < 4; ++j) M[r][j] = modp(M[r][j] - 1LL * f * M[mrk][j], p);
                    }
                    pivs[mrk] = c; is_piv[c] = true; ++mrk;
                }
                bool bad = false;
                for (int r = mrk; r < 3; ++r) if (M[r][3] != 0) bad = true;
                if (bad) continue;
                int frees[3], nfrees = 0;
                for (int c = 0; c < 3; ++c) if (!is_piv[c]) frees[nfrees++] = c;
                int nsol = 1;
                for (int f = 0; f < nfrees; ++f) nsol *= p;

                for (int si_sol = 0; si_sol < nsol; ++si_sol) {
                    int qD[3]{};
                    int tmp = si_sol;
                    for (int fi = 0; fi < nfrees; ++fi) { qD[frees[fi]] = tmp % p; tmp /= p; }
                    for (int r = 0; r < mrk; ++r) {
                        long long val = M[r][3];
                        for (int fi = 0; fi < nfrees; ++fi) { int fc = frees[fi]; val -= 1LL * M[r][fc] * qD[fc]; }
                        qD[pivs[r]] = modp(val, p);
                    }
                    int qD_id = qD[0] + p * qD[1] + p * p * qD[2];
                    if (by_q[qD_id].empty()) continue;

                    int B5_val = modp(b5_c + 1LL * b5_d0 * qD[0], p);
                    int B2_val = modp(b2_c + 1LL * b2_d0 * qD[0] + 1LL * b2_d1 * qD[1], p);

                    vr23.clear();
                    for (const auto& r23 : by_q[qD_id]) {
                        int need_B7 = modp(rhsW - r23.qVW, p);
                        if (qAW == 0 && need_B7 != 0) continue;
                        int b7_lo = (qAW != 0) ? static_cast<int>((1LL * need_B7 * iqAW) % p) : 0;
                        int b7_hi = (qAW != 0) ? b7_lo : (p - 1);
                        for (int b7 = b7_lo; b7 <= b7_hi; ++b7) {
                            int D5 = static_cast<int>((1LL * iw0 * modp(R_tr[0] - 1LL * qA[0] * b7 - r23.V4, p)) % p);
                            int D2 = static_cast<int>((1LL * iw0 * modp(R_tr[1] - 1LL * qA[1] * b7 - r23.V1 - 1LL * w_lin1 * D5, p)) % p);
                            if (modp(1LL * qA[2] * b7 + r23.V0 + 1LL * w_lin1 * D2, p) != R_tr[2]) continue;
                            int rhs_e9[4] = {
                                modp(F_e9[0] - 1LL * qA[0] * r23.L6 - 1LL * r23.V4 * D5, p),
                                modp(F_e9[1] - 1LL * qA[0] * r23.L3 - 1LL * qA[1] * r23.L6 - 1LL * r23.V4 * D2 - 1LL * r23.V1 * D5, p),
                                modp(F_e9[2] - 1LL * qA[1] * r23.L3 - 1LL * qA[2] * r23.L6 - 1LL * r23.V1 * D2 - 1LL * r23.V0 * D5, p),
                                modp(F_e9[3] - 1LL * qA[2] * r23.L3 - 1LL * r23.V0 * D2, p)};
                            long long dot0 = 0, dot1 = 0;
                            for (int k = 0; k < 4; ++k) {
                                dot0 += 1LL * L_ann[0][k] * rhs_e9[k];
                                dot1 += 1LL * L_ann[1][k] * rhs_e9[k];
                            }
                            if ((dot0 % p) != 0 || (dot1 % p) != 0) continue;
                            vr23.push_back({r23.surv_idx, r23.o_cube, r23.io_cube, r23.V0, r23.V1, r23.V4, r23.V8, r23.U7,
                                            r23.L3, r23.L6, r23.il6, b7, D2, D5, r23.qVW, r23.iqVW});
                        }
                    }
                    if (vr23.empty()) continue;
                    int qDW = evalW(qD[0], qD[1], qD[2]);

                    for (const auto& b14 : base14) {
                        int need_A10 = modp(rhsW - 1LL * b14.o_cube * qDW, p);
                        if (b14.qVW == 0 && need_A10 != 0) continue;
                        int a10_lo = (b14.qVW != 0) ? static_cast<int>((1LL * need_A10 * b14.iqVW) % p) : 0;
                        int a10_hi = (b14.qVW != 0) ? a10_lo : (p - 1);
                        const auto& s14 = survs[b14.surv_idx];
                        int c10 = b14.o_cube, ic10 = b14.io_cube;
                        for (int a10 = a10_lo; a10 <= a10_hi; ++a10) {
                            int C6 = static_cast<int>((1LL * b14.il6 * modp(R_tr[0] - 1LL * a10 * b14.V4 - 1LL * c10 * qD[0], p)) % p);
                            int C3 = static_cast<int>((1LL * b14.il6 * modp(R_tr[1] - 1LL * a10 * b14.V1 - 1LL * c10 * qD[1] - 1LL * b14.L3 * C6, p)) % p);
                            if (modp(1LL * a10 * b14.V0 + 1LL * C3 * b14.L3 + 1LL * c10 * qD[2], p) != R_tr[2]) continue;
                            for (const auto& vp23 : vr23) {
                                const auto& s23 = survs[vp23.surv_idx];
                                int a9 = vp23.a9, ia9 = vp23.ia9;
                                int need_D9 = modp(rhsW - 1LL * a9 * b14.qVW, p);
                                if (vp23.qCW == 0 && need_D9 != 0) continue;
                                int d9_lo = (vp23.qCW != 0) ? static_cast<int>((1LL * need_D9 * vp23.iqCW) % p) : 0;
                                int d9_hi = (vp23.qCW != 0) ? d9_lo : (p - 1);

                                int A[11]{}, B[11]{}, C[11]{}, D[11]{};
                                A[4] = qA[0]; A[1] = qA[1]; A[0] = qA[2]; A[7] = b14.U7; A[10] = a10;
                                A[3] = w_lin1; A[6] = w_lin0; A[9] = a9;
                                B[4] = b14.V4; B[1] = b14.V1; B[0] = b14.V0; B[8] = b14.V8;
                                B[10] = 1; B[3] = vp23.B3; B[6] = vp23.B6; B[2] = B2_val; B[5] = B5_val; B[7] = vp23.B7;
                                C[2] = w_lin1; C[5] = w_lin0; C[10] = c10; C[3] = C3; C[6] = C6; C[8] = c8;
                                C[4] = vp23.C4; C[1] = vp23.C1; C[0] = vp23.C0; C[9] = vp23.C9;
                                D[7] = 1; D[3] = b14.L3; D[6] = b14.L6;
                                D[4] = qD[0]; D[1] = qD[1]; D[0] = qD[2]; D[10] = vp23.D10; D[2] = vp23.D2; D[5] = vp23.D5;

                                for (int d9 = d9_lo; d9 <= d9_hi; ++d9) {
                                    D[9] = d9;
                                    int ib6 = vp23.ib6;
                                    A[5] = static_cast<int>((1LL * ib6 * modp(R_tr[0] - 1LL * a9 * B[4] - 1LL * C[4] * d9, p)) % p);
                                    A[2] = static_cast<int>((1LL * ib6 * modp(R_tr[1] - 1LL * a9 * B[1] - 1LL * C[1] * d9 - 1LL * B[3] * A[5], p)) % p);
                                    if (modp(1LL * A[2] * B[3] + 1LL * a9 * B[0] + 1LL * C[0] * d9, p) != R_tr[2]) continue;

                                    C[7] = modp(rhs_4101 - 1LL * A[7] * B[7], p);
                                    A[8] = modp(rhs_4101 - 1LL * C[8] * D[10], p);
                                    D[8] = static_cast<int>((1LL * ic10 * modp(rhs_4101 - 1LL * A[10] * B[8], p)) % p);
                                    B[9] = static_cast<int>((1LL * ia9 * modp(rhs_4101 - 1LL * C[9] * D[9], p)) % p);

                                    int rem94[94];
                                    for (int m = 0; m < 94; ++m) rem94[m] = F_vec94[m];
                                    for (int i = 0; i < 11; ++i)
                                        for (int j = 0; j < 11; ++j) {
                                            if (A[i] && B[j]) rem94[mul14[i][j]] = modp(rem94[mul14[i][j]] - 1LL * A[i] * B[j], p);
                                            if (C[i] && D[j]) rem94[mul23[i][j]] = modp(rem94[mul23[i][j]] - 1LL * C[i] * D[j], p);
                                        }
                                    int W0[12]{}, WT0[12]{};
                                    W0[0] = C1[3]; W0[1] = C1[2]; W0[2] = C1[1]; W0[5] = C1[0];
                                    WT0[0] = C2[3]; WT0[1] = C2[2]; WT0[2] = C2[1]; WT0[5] = C2[0];
                                    W0[3] = s14.M1[1]; W0[6] = s14.M1[0];
                                    WT0[3] = s14.M2[1]; WT0[6] = s14.M2[0];
                                    W0[4] = s23.M1[1]; W0[7] = s23.M1[0];
                                    WT0[4] = s23.M2[1]; WT0[7] = s23.M2[0];
                                    const int c_idx4[4] = {5, 2, 1, 0};
                                    bool ok_w = true;
                                    for (int r = 8; r <= 11 && ok_w; ++r) {
                                        int rhs4[4];
                                        for (int k = 0; k < 4; ++k) rhs4[k] = rem94[mul00[c_idx4[k]][r]];
                                        for (int a = 0; a < 2; ++a) {
                                            long long dot = 0;
                                            for (int k = 0; k < 4; ++k) dot += 1LL * L_ann[a][k] * rhs4[k];
                                            if (dot % p != 0) { ok_w = false; break; }
                                        }
                                        if (!ok_w) break;
                                        long long wr = 0, wtr = 0;
                                        for (int k = 0; k < 4; ++k) { wr += 1LL * S_inv[0][k] * rhs4[k]; wtr += 1LL * S_inv[1][k] * rhs4[k]; }
                                        W0[r] = modp(wr, p);
                                        WT0[r] = modp(wtr, p);
                                    }
                                    if (!ok_w) continue;
                                    for (int i = 0; i < 12; ++i)
                                        for (int j = 0; j < 12; ++j)
                                            if (W0[i] && WT0[j]) rem94[mul00[i][j]] = modp(rem94[mul00[i][j]] - 1LL * W0[i] * WT0[j], p);
                                    bool all94 = true;
                                    for (int m = 0; m < 94; ++m) if (rem94[m] != 0) { all94 = false; break; }
                                    if (!all94) continue;
                                    ++hits;
                                    C5Sol s{};
                                    s.ci = static_cast<int>(ci);
                                    for (int i = 0; i < 12; ++i) { s.W0[i] = W0[i]; s.WT0[i] = WT0[i]; }
                                    for (int i = 0; i < 11; ++i) { s.A[i] = A[i]; s.B[i] = B[i]; s.C[i] = C[i]; s.D[i] = D[i]; }
                                    outs.push_back(s);
                                    emitted.fetch_add(1, std::memory_order_relaxed);
                                    if (target && s == *target) {
                                        hit_target.store(true, std::memory_order_relaxed);
                                        task_hits[ai] = hits;
                                        return;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            task_hits[ai] = hits;
        });
        for (size_t ai = 0; ai < active_qA.size(); ++ai) {
            raw_hits += task_hits[ai];
            all_sols.insert(all_sols.end(), task_sols[ai].begin(), task_sols[ai].end());
        }
    }
    std::sort(all_sols.begin(), all_sols.end());
    all_sols.erase(std::unique(all_sols.begin(), all_sols.end()), all_sols.end());
    res.raw_hits = raw_hits;
    res.sols = all_sols;
    res.target_found = target && std::binary_search(all_sols.begin(), all_sols.end(), *target);
    if (target && !res.target_found) res.early_exit = false;  // a miss means the scan ran to the end
    // Independent re-verification of every reported solution by polynomial multiplication.
    Poly6 Fc = F_map;
    poly_clean(Fc, p);
    for (const auto& s : res.sols) {
        Poly6 R = c5_decomp_to_poly(Bs, s, p);
        if (R != Fc) res.all_sols_reverified = false;
    }
    res.elapsed_sec = now_sec() - t0;
    return res;
}

// Planted (2,1,1) decompositions: W0, WT0 sigma-invariant of weight 0, A of weight 1 random,
// C = sigma(A), B = sigma^2(A), D = sigma^3(A). Then F = W0 WT0 + A B + C D is sigma-invariant.
struct C5Planted {
    std::string name;
    Poly6 W0, WT0, A, B, C, D;
    Poly6 F;
};

Poly6 c5_planted_F(const C5Planted& P, int p) {
    Poly6 R = poly_mul(P.W0, P.WT0, p);
    poly_add_into(R, poly_mul(P.A, P.B, p), p);
    poly_add_into(R, poly_mul(P.C, P.D, p), p);
    return R;
}

// Move a decomposition into the solver chart. Returns false if a normalization is impossible.
bool c5_normalize(const C5Basis& Bs, const C5Planted& P, const CubicPairs& pairs, int p, C5Sol& out) {
    const std::vector<int> inv = inv_table(p);
    int w0 = getc(P.F, {0, 1, 5, 0, 0, 0}), w1 = getc(P.F, {1, 0, 5, 0, 0, 0});
    int lead = getc(P.W0, {3, 0, 0, 0, 0, 0});
    if (!lead) return false;
    int lam = inv[lead];
    int aU0 = getc(P.A, {0, 1, 0, 0, 2, 0}), aX5 = getc(P.A, {1, 0, 0, 0, 2, 0});
    if (!aU0) return false;
    int mu = mulp(w0, inv[aU0], p);
    if (mulp(mu, aX5, p) != w1) return false;
    int d13 = getc(P.D, {0, 0, 3, 0, 0, 0});
    if (!d13) return false;
    int nu = d13;
    int ilam = inv[lam], imu = inv[mu], inu = inv[nu];
    C5Sol s{};
    for (int i = 0; i < 12; ++i) {
        s.W0[i] = mulp(lam, getc(P.W0, Bs.B3[0][i]), p);
        s.WT0[i] = mulp(ilam, getc(P.WT0, Bs.B3[0][i]), p);
    }
    for (int i = 0; i < 11; ++i) {
        s.A[i] = mulp(mu, getc(P.A, Bs.B3[1][i]), p);
        s.B[i] = mulp(imu, getc(P.B, Bs.B3[4][i]), p);
        s.C[i] = mulp(nu, getc(P.C, Bs.B3[2][i]), p);
        s.D[i] = mulp(inu, getc(P.D, Bs.B3[3][i]), p);
    }
    // Cubic pair index: W0 on the fixed line equals C1 of pair ci.
    s.ci = -1;
    for (size_t ci = 0; ci < pairs.size(); ++ci) {
        const auto& C1 = pairs[ci].first;
        if (s.W0[0] == C1[3] && s.W0[1] == C1[2] && s.W0[2] == C1[1] && s.W0[5] == C1[0]) { s.ci = static_cast<int>(ci); break; }
    }
    out = s;
    return s.ci >= 0;
}

// Seed planted control, reproduced exactly (the seed calls it "fermat_pos_ctrl").
C5Planted c5_seed_planted(int p, const Poly6& F53) {
    C5Basis Bs;
    int inv5 = mod_pow(5, p - 2, p);
    std::array<int, 4> C1{}, C2{};
    for (int a2 = 0; a2 < p; ++a2)
        for (int a1 = 0; a1 < p; ++a1)
            for (int a0 = 0; a0 < p; ++a0) {
                int r[7] = {5, p - 10, 0, 0, 0, 0, 1}, q[4]{};
                for (int sh = 3; sh >= 0; --sh) {
                    int f = r[sh + 3]; q[sh] = f;
                    r[sh + 2] = modp(r[sh + 2] - 1LL * f * a2, p);
                    r[sh + 1] = modp(r[sh + 1] - 1LL * f * a1, p);
                    r[sh] = modp(r[sh] - 1LL * f * a0, p);
                }
                if (!r[0] && !r[1] && !r[2]) {
                    for (int k = 0; k <= 3; ++k) {
                        int sc = mod_pow(inv5, 3 - k, p);
                        C1[k] = static_cast<int>((1LL * ((k == 0) ? a0 : (k == 1) ? a1 : (k == 2) ? a2 : 1) * sc) % p);
                        C2[k] = static_cast<int>((1LL * q[k] * sc) % p);
                    }
                    goto found;
                }
            }
found:
    C5Planted P;
    P.name = "seed_planted_211";
    P.W0[{3, 0, 0, 0, 0, 0}] = C1[3]; P.W0[{2, 1, 0, 0, 0, 0}] = C1[2]; P.W0[{1, 2, 0, 0, 0, 0}] = C1[1]; P.W0[{0, 3, 0, 0, 0, 0}] = C1[0];
    P.WT0[{3, 0, 0, 0, 0, 0}] = C2[3]; P.WT0[{2, 1, 0, 0, 0, 0}] = C2[2]; P.WT0[{1, 2, 0, 0, 0, 0}] = C2[1]; P.WT0[{0, 3, 0, 0, 0, 0}] = C2[0];
    P.W0[{1, 0, 1, 0, 0, 1}] = 7; P.W0[{1, 0, 0, 1, 1, 0}] = 7;
    P.W0[{0, 1, 1, 0, 0, 1}] = 13; P.W0[{0, 1, 0, 1, 1, 0}] = 13;
    P.WT0[{1, 0, 1, 0, 0, 1}] = 19; P.WT0[{1, 0, 0, 1, 1, 0}] = 19;
    P.WT0[{0, 1, 1, 0, 0, 1}] = 23; P.WT0[{0, 1, 0, 1, 1, 0}] = 23;
    for (Mon6 m : {Mon6{0, 0, 2, 0, 1, 0}, Mon6{0, 0, 1, 2, 0, 0}, Mon6{0, 0, 0, 1, 0, 2}, Mon6{0, 0, 0, 0, 2, 1}}) {
        P.W0[m] = 5; P.WT0[m] = 11;
    }
    int wl0 = getc(F53, {0, 1, 5, 0, 0, 0}), wl1 = getc(F53, {1, 0, 5, 0, 0, 0});
    int vals11[11] = {3, 8, 9, wl1, 14, 17, wl0, 6, 12, 15, 1};
    for (int i = 0; i < 11; ++i) P.A[Bs.B3[1][i]] = vals11[i];
    for (const auto& [m, v] : P.A) {
        Mon6 m1 = sigma_mon(m), m2 = sigma_mon(m1), m3 = sigma_mon(m2);
        P.C[m1] = v; P.B[m2] = v; P.D[m3] = v;
    }
    for (Poly6* X : {&P.W0, &P.WT0, &P.A, &P.B, &P.C, &P.D}) poly_clean(*X, p);
    P.F = c5_planted_F(P, p);
    return P;
}

enum class C5Degen { None, QUZero, UmZero, QUAndUmZero, MZero };

C5Planted c5_random_planted(int p, const Poly6& F53, std::mt19937_64& rng, C5Degen dg, const std::string& name) {
    C5Basis Bs;
    auto rnd = [&](int lo) { return static_cast<int>(lo + rng() % static_cast<uint64_t>(p - lo)); };
    // Reuse the Guillera fixed-line cubic pair so the fixed-line factorization is the Guillera one.
    C5Planted seed = c5_seed_planted(p, F53);
    C5Planted P;
    P.name = name;
    for (const Mon6& m : {Mon6{3, 0, 0, 0, 0, 0}, Mon6{2, 1, 0, 0, 0, 0}, Mon6{1, 2, 0, 0, 0, 0}, Mon6{0, 3, 0, 0, 0, 0}}) {
        P.W0[m] = getc(seed.W0, m);
        P.WT0[m] = getc(seed.WT0, m);
    }
    int al = rnd(0), be = rnd(0), ga = rnd(0), alt = rnd(0), bet = rnd(0), gat = rnd(0);
    if (dg == C5Degen::MZero) { al = be = 0; }
    P.W0[{1, 0, 1, 0, 0, 1}] = al; P.W0[{1, 0, 0, 1, 1, 0}] = al;
    P.W0[{0, 1, 1, 0, 0, 1}] = be; P.W0[{0, 1, 0, 1, 1, 0}] = be;
    P.WT0[{1, 0, 1, 0, 0, 1}] = alt; P.WT0[{1, 0, 0, 1, 1, 0}] = alt;
    P.WT0[{0, 1, 1, 0, 0, 1}] = bet; P.WT0[{0, 1, 0, 1, 1, 0}] = bet;
    for (Mon6 m : {Mon6{0, 0, 2, 0, 1, 0}, Mon6{0, 0, 1, 2, 0, 0}, Mon6{0, 0, 0, 1, 0, 2}, Mon6{0, 0, 0, 0, 2, 1}}) {
        P.W0[m] = ga; P.WT0[m] = gat;
    }
    // A in weight 1: nonzero u0 u3^2 coefficient (w_lin0 != 0) and u2^3 coefficient (d = 1 after scaling).
    for (int i = 0; i < 11; ++i) P.A[Bs.B3[1][i]] = rnd(0);
    P.A[{0, 1, 0, 0, 2, 0}] = rnd(1);
    P.A[{1, 0, 0, 0, 2, 0}] = rnd(1);
    P.A[{0, 0, 0, 3, 0, 0}] = rnd(1);
    if (dg == C5Degen::QUZero || dg == C5Degen::QUAndUmZero) {
        P.A[{2, 0, 1, 0, 0, 0}] = 0; P.A[{1, 1, 1, 0, 0, 0}] = 0; P.A[{0, 2, 1, 0, 0, 0}] = 0;
    }
    if (dg == C5Degen::UmZero || dg == C5Degen::QUAndUmZero) P.A[{0, 0, 2, 0, 0, 1}] = 0;
    for (const auto& [m, v] : P.A) {
        Mon6 m1 = sigma_mon(m), m2 = sigma_mon(m1), m3 = sigma_mon(m2);
        P.C[m1] = v; P.B[m2] = v; P.D[m3] = v;
    }
    for (Poly6* X : {&P.W0, &P.WT0, &P.A, &P.B, &P.C, &P.D}) poly_clean(*X, p);
    P.F = c5_planted_F(P, p);
    return P;
}

// ---------------------------------------------------------------------------------------------
// Part B: sign-twisted D_5 Pf_6 ansatz
// ---------------------------------------------------------------------------------------------
struct D5SliceSol {
    int perm_id;
    int k0, k1, k2;
    std::array<int, 3> q0, q1, q2;
    int d01, d23, d45, c04, c14, c24;
    std::array<int, 2> La, Lb, Le;
    auto key() const { return std::tie(perm_id, k0, k1, k2, q0, q1, q2, d01, d23, d45, c04, c14, c24, La, Lb, Le); }
    bool operator<(const D5SliceSol& o) const { return key() < o.key(); }
    bool operator==(const D5SliceSol& o) const { return key() == o.key(); }
};

struct D5SliceResult {
    int quad_factor_triples = 0;
    int gauge_classes_tested = 0;
    size_t slice_survivors = 0;
    std::vector<D5SliceSol> sols;
};

struct D5FullParams {
    std::array<int, 3> q0{}, q1{}, q2{};
    int d01 = 0, d23 = 0, d45 = 0, e01 = 0, e23 = 0, e45 = 0;
    std::array<int, 2> La{}, Lb{}, Le{}, Ma{}, Mb{}, Me{};  // [0] = u0 coefficient, [1] = x5 coefficient
    int c04 = 0, c14 = 0, c24 = 0, a33 = 0, b33 = 0, g25 = 0;
    int a24 = 0, b24 = 0, f04 = 0, f14 = 0, f24 = 0, h25 = 0;
    auto key() const {
        return std::tie(q0, q1, q2, d01, d23, d45, e01, e23, e45, La, Lb, Le, Ma, Mb, Me, c04, c14, c24, a33, b33, g25, a24, b24,
                        f04, f14, f24, h25);
    }
    bool operator<(const D5FullParams& o) const { return key() < o.key(); }
    bool operator==(const D5FullParams& o) const { return key() == o.key(); }
    std::vector<int> flat() const {
        std::vector<int> v;
        for (int x : q0) v.push_back(x);
        for (int x : q1) v.push_back(x);
        for (int x : q2) v.push_back(x);
        for (int x : {d01, d23, d45, e01, e23, e45}) v.push_back(x);
        for (const auto* L : {&La, &Lb, &Le, &Ma, &Mb, &Me}) { v.push_back((*L)[0]); v.push_back((*L)[1]); }
        for (int x : {c04, c14, c24, a33, b33, g25, a24, b24, f04, f14, f24, h25}) v.push_back(x);
        return v;
    }
};

// L^2 == R (mod Q) for binary linear L = l0 u0 + l1 x5, R given by its reduction (R0 u0^2 + R1 x5 u0).
void solve_sq_mod_quad(int p, const std::vector<int>& inv, const std::vector<int>& sqrt_tab, const std::array<int, 3>& Q, int R0,
                       int R1, std::vector<std::array<int, 2>>& out_L) {
    out_L.clear();
    int iq2 = cinv(inv, Q[2], "solve_sq_mod_quad Q2");
    int nq0 = modp(-(1LL * Q[0] * iq2), p);
    int nq1 = modp(-(1LL * Q[1] * iq2), p);
    if (R1 == 0 && sqrt_tab[R0] >= 0) {
        int s = sqrt_tab[R0];
        out_L.push_back({s, 0});
        if (s != 0) out_L.push_back({p - s, 0});
    }
    int A = modp(1LL * nq1 * nq1 + 4LL * nq0, p);
    int B = modp(-(2LL * R1 * nq1 + 4LL * R0), p);
    int C = static_cast<int>((1LL * R1 * R1) % p);
    auto try_Y = [&](int Y) {
        if (Y == 0 || sqrt_tab[Y] < 0) return;
        int s = sqrt_tab[Y];
        for (int l1 : {s, (p - s) % p}) {
            int l0 = static_cast<int>((1LL * modp(R1 - 1LL * nq1 * Y, p) * inv[(2 * l1) % p]) % p);
            if (modp(1LL * l0 * l0 + 1LL * nq0 * Y, p) == R0 && modp(2LL * l0 * l1 + 1LL * nq1 * Y, p) == R1) out_L.push_back({l0, l1});
        }
    };
    if (A == 0) {
        // Q has a repeated root. Not reached for the inputs here (checked by the caller).
        if (B != 0) try_Y(static_cast<int>((1LL * (p - C) * inv[B]) % p));
        else if (C == 0) die("solve_sq_mod_quad: degenerate A = B = C = 0 branch reached");
    } else {
        int disc = modp(1LL * B * B - 4LL * A * C, p);
        if (sqrt_tab[disc] >= 0) {
            int sd = sqrt_tab[disc], i2a = inv[(2 * A) % p];
            try_Y(static_cast<int>((1LL * modp(-B + sd, p) * i2a) % p));
            if (sd != 0) try_Y(static_cast<int>((1LL * modp(-B - sd, p) * i2a) % p));
        }
    }
}

std::array<int, 2> rem_deg4_mod_deg2(int p, const std::vector<int>& inv, const std::array<int, 5>& F, const std::array<int, 3>& Q) {
    int r[5] = {F[0], F[1], F[2], F[3], F[4]};
    int iq2 = cinv(inv, Q[2], "rem_deg4_mod_deg2");
    for (int sh = 2; sh >= 0; --sh) {
        if (!r[sh + 2]) continue;
        int fac = static_cast<int>((1LL * r[sh + 2] * iq2) % p);
        r[sh + 2] = 0;
        r[sh + 1] = modp(r[sh + 1] - 1LL * fac * Q[1], p);
        r[sh] = modp(r[sh] - 1LL * fac * Q[0], p);
    }
    return {r[0], r[1]};
}

std::array<int, 2> mul_mod_deg2(int p, const std::vector<int>& inv, const std::array<int, 2>& A, const std::array<int, 2>& B,
                                const std::array<int, 3>& Q) {
    std::array<int, 5> prod = {mulp(A[0], B[0], p), modp(1LL * A[0] * B[1] + 1LL * A[1] * B[0], p), mulp(A[1], B[1], p), 0, 0};
    return rem_deg4_mod_deg2(p, inv, prod, Q);
}

std::array<int, 2> inv_mod_deg2(int p, const std::vector<int>& inv, const std::array<int, 2>& A, const std::array<int, 3>& Q) {
    int iq2 = cinv(inv, Q[2], "inv_mod_deg2 Q2");
    int m00 = A[0], m10 = A[1];
    int m01 = modp(-(1LL * A[1] * Q[0] % p * iq2), p);
    int m11 = modp(A[0] - 1LL * A[1] * Q[1] % p * iq2, p);
    int det = modp(1LL * m00 * m11 - 1LL * m01 * m10, p);
    int idet = cinv(inv, det, "inv_mod_deg2 (gcd(A,Q) != 1)");
    return {static_cast<int>((1LL * m11 * idet) % p), static_cast<int>((1LL * (p - m10) * idet) % p)};
}

struct D5SliceInput {
    std::array<int, 2> W_lin;   // [u1^5] block: W[0] u0 + W[1] x5
    std::array<int, 5> RHS14;   // [u1 u4] block (k = x5 degree 0..4)
    std::array<int, 3> RHS22;   // [u1^2 u4^2] block
    int RHS33;                  // [u1^3 u4^3]
};

D5SliceResult solve_signtwisted_d5_slice(int p, const std::vector<std::array<std::array<int, 3>, 3>>& ordered_q_triples,
                                         const D5SliceInput& in, int non_sq) {
    D5SliceResult res{};
    res.quad_factor_triples = static_cast<int>(ordered_q_triples.size());
    const std::vector<int> inv = inv_table(p);
    std::vector<int> sqrt_tab(p, -1);
    for (int i = 0; i < p; ++i) sqrt_tab[(1LL * i * i) % p] = i;
    const std::array<int, 2> kap_vals = {1, non_sq};
    const auto& W_lin = in.W_lin;
    const auto& RHS14 = in.RHS14;
    const auto& RHS22 = in.RHS22;
    const int RHS33 = in.RHS33;

    std::vector<D5SliceSol> all;
    size_t tot = 0;
    for (size_t pid = 0; pid < ordered_q_triples.size(); ++pid) {
        const auto& q_base = ordered_q_triples[pid];
        for (int k1 : kap_vals)
            for (int k2 : kap_vals) {
                ++res.gauge_classes_tested;
                int k0 = cinv(inv, mulp(k1, k2, p), "k1*k2");
                std::array<int, 3> q0{}, q1{}, q2{};
                for (int i = 0; i < 3; ++i) {
                    q0[i] = mulp(k0, q_base[0][i], p);
                    q1[i] = mulp(k1, q_base[1][i], p);
                    q2[i] = mulp(k2, q_base[2][i], p);
                }
                auto rhs14_m2 = rem_deg4_mod_deg2(p, inv, RHS14, q2);
                auto q0_m2 = rem_deg4_mod_deg2(p, inv, {q0[0], q0[1], q0[2], 0, 0}, q2);
                auto q1_m2 = rem_deg4_mod_deg2(p, inv, {q1[0], q1[1], q1[2], 0, 0}, q2);
                auto iq0_m2 = inv_mod_deg2(p, inv, q0_m2, q2);
                auto target_m2_base = mul_mod_deg2(p, inv, rhs14_m2, iq0_m2, q2);
                struct D45Le { int d45; std::array<int, 2> Le; };
                std::vector<D45Le> d45_list;
                std::vector<std::array<int, 2>> tmp_L;
                for (int d45 = 0; d45 < p; ++d45) {
                    int R0 = modp(1LL * q1_m2[0] * d45 - target_m2_base[0], p);
                    int R1 = modp(1LL * q1_m2[1] * d45 - target_m2_base[1], p);
                    solve_sq_mod_quad(p, inv, sqrt_tab, q2, R0, R1, tmp_L);
                    for (const auto& Le : tmp_L) d45_list.push_back({d45, Le});
                }
                if (d45_list.empty()) continue;
                auto rhs14_m0 = rem_deg4_mod_deg2(p, inv, RHS14, q0);
                auto q1_m0 = rem_deg4_mod_deg2(p, inv, {q1[0], q1[1], q1[2], 0, 0}, q0);
                auto q2_m0 = rem_deg4_mod_deg2(p, inv, {q2[0], q2[1], q2[2], 0, 0}, q0);
                std::array<int, 2> neg2_q2_m0 = {mulp(p - 2, q2_m0[0], p), mulp(p - 2, q2_m0[1], p)};
                auto ineg2_q2_m0 = inv_mod_deg2(p, inv, neg2_q2_m0, q0);
                int iq02_lead = cinv(inv, mulp(q0[2], q2[2], p), "q0[2]*q2[2]");
                auto q1q2_m0 = mul_mod_deg2(p, inv, q1_m0, q2_m0, q0);

                std::vector<std::vector<D5SliceSol>> per_d01(p);
                parallel_for(static_cast<size_t>(p), [&](size_t d01s, int) {
                    const int d01 = static_cast<int>(d01s);
                    auto& outv = per_d01[d01s];
                    std::array<int, 2> num = {modp(rhs14_m0[0] - 1LL * d01 * q1q2_m0[0], p), modp(rhs14_m0[1] - 1LL * d01 * q1q2_m0[1], p)};
                    auto Pab = mul_mod_deg2(p, inv, num, ineg2_q2_m0, q0);
                    for (int mu = 0; mu < p; ++mu) {
                        std::array<int, 3> Qab = {modp(Pab[0] + 1LL * mu * q0[0], p), modp(Pab[1] + 1LL * mu * q0[1], p), mulp(mu, q0[2], p)};
                        std::vector<std::pair<std::array<int, 2>, std::array<int, 2>>> fac_pairs;
                        if (Qab[0] == 0 && Qab[1] == 0 && Qab[2] == 0) {
                            fac_pairs.push_back({{0, 0}, W_lin});
                            fac_pairs.push_back({W_lin, {0, 0}});
                        } else if (Qab[2] == 0) {
                            std::array<int, 2> f1 = {1, 0}, f2 = {Qab[0], Qab[1]};
                            fac_pairs.push_back({f1, f2});
                            if (Qab[1] != 0) fac_pairs.push_back({f2, f1});
                        } else {
                            int disc = modp(1LL * Qab[1] * Qab[1] - 4LL * Qab[0] * Qab[2], p);
                            if (sqrt_tab[disc] < 0) continue;
                            int sd = sqrt_tab[disc], i2q = inv[(2 * Qab[2]) % p];
                            int r1 = static_cast<int>((1LL * modp(-Qab[1] + sd, p) * i2q) % p);
                            int r2 = static_cast<int>((1LL * modp(-Qab[1] - sd, p) * i2q) % p);
                            std::array<int, 2> f1 = {(p - r1) % p, 1};
                            std::array<int, 2> f2 = {mulp(Qab[2], p - r2, p), Qab[2]};
                            fac_pairs.push_back({f1, f2});
                            if (sd != 0) fac_pairs.push_back({f2, f1});
                        }
                        int lead_14_part = modp(1LL * q1[2] * q2[2] % p * d01 - 2LL * q2[2] * Qab[2], p);
                        for (const auto& [La_t, Lb_t] : fac_pairs) {
                            int det_ab = modp(1LL * Lb_t[0] * La_t[1] - 1LL * Lb_t[1] * La_t[0], p);
                            bool zero_case = (La_t[0] == 0 && La_t[1] == 0) || (Lb_t[0] == 0 && Lb_t[1] == 0);
                            bool dep_case = (!zero_case && det_ab == 0);
                            int alpha = 0, beta = 0;
                            if (!zero_case && !dep_case) {
                                int idet = inv[det_ab];
                                alpha = static_cast<int>((1LL * modp(1LL * W_lin[0] * La_t[1] - 1LL * W_lin[1] * La_t[0], p) * idet) % p);
                                beta = static_cast<int>((1LL * modp(1LL * Lb_t[1] * W_lin[0] - 1LL * Lb_t[0] * W_lin[1], p) * idet) % p);
                            } else if (dep_case) {
                                if (modp(1LL * W_lin[0] * La_t[1] - 1LL * W_lin[1] * La_t[0], p) != 0) continue;
                            }
                            for (const auto& dl : d45_list) {
                                int d45 = dl.d45;
                                const auto& Le = dl.Le;
                                int rem_lead = modp(RHS14[4] - lead_14_part - 1LL * q0[2] * q1[2] % p * d45 + 1LL * q0[2] * Le[1] % p * Le[1], p);
                                int d23 = static_cast<int>((1LL * rem_lead * iq02_lead) % p);
                                bool ok14 = true;
                                for (int k = 0; k <= 4; ++k) {
                                    long long acc = 0;
                                    for (int i = std::max(0, k - 2); i <= std::min(2, k); ++i) {
                                        int j = k - i;
                                        acc += 1LL * q1[i] * q2[j] % p * d01;
                                        acc += 1LL * q0[i] * q2[j] % p * d23;
                                        acc += 1LL * q0[i] * q1[j] % p * d45;
                                        acc -= 2LL * q2[i] * Qab[j];
                                        int Le2_j = (j == 0) ? mulp(Le[0], Le[0], p) : ((j == 1) ? modp(2LL * Le[0] * Le[1], p) : mulp(Le[1], Le[1], p));
                                        acc -= 1LL * q0[i] * Le2_j;
                                    }
                                    if (modp(acc, p) != RHS14[k]) { ok14 = false; break; }
                                }
                                if (!ok14) continue;

                                auto check_full_22_33 = [&](int c04, int c14, int c24, const std::array<int, 2>& La, const std::array<int, 2>& Lb) {
                                    if (modp(1LL * c24 * modp(1LL * c04 * Lb[0] - 1LL * c14 * La[0], p), p) != W_lin[0]) return;
                                    if (modp(1LL * c24 * modp(1LL * c04 * Lb[1] - 1LL * c14 * La[1], p), p) != W_lin[1]) return;
                                    int lhs33 = modp(1LL * d01 * modp(1LL * d23 * d45 + 1LL * c24 * c24, p) - 2LL * c04 * c14 % p * d23, p);
                                    if (lhs33 != RHS33) return;
                                    std::array<int, 2> comb = {modp(1LL * c14 * La[0] + 1LL * c04 * Lb[0], p), modp(1LL * c14 * La[1] + 1LL * c04 * Lb[1], p)};
                                    for (int k = 0; k <= 2; ++k) {
                                        int Le2_k = (k == 0) ? mulp(Le[0], Le[0], p) : ((k == 1) ? modp(2LL * Le[0] * Le[1], p) : mulp(Le[1], Le[1], p));
                                        int Le_comb_k = (k == 0) ? mulp(Le[0], comb[0], p)
                                                                 : ((k == 1) ? modp(1LL * Le[0] * comb[1] + 1LL * Le[1] * comb[0], p) : mulp(Le[1], comb[1], p));
                                        long long v = 1LL * q0[k] * modp(1LL * d23 * d45 + 1LL * c24 * c24, p) +
                                                      1LL * d01 * modp(1LL * q1[k] * d45 + 1LL * q2[k] * d23 - Le2_k, p) - 2LL * d45 * Qab[k] + 2LL * Le_comb_k -
                                                      2LL * c04 * c14 % p * q1[k];
                                        if (modp(v, p) != RHS22[k]) return;
                                    }
                                    outv.push_back({static_cast<int>(pid), k0, k1, k2, q0, q1, q2, d01, d23, d45, c04, c14, c24, La, Lb, Le});
                                };

                                if (!zero_case && !dep_case) {
                                    int Aq = d01;
                                    int Bq = modp(1LL * d01 * d23 % p * d45 - RHS33, p);
                                    int Cq = modp(-(2LL * alpha * beta % p * d23), p);
                                    auto try_c24_sq = [&](int Y) {
                                        if (Y == 0 || sqrt_tab[Y] < 0) return;
                                        int s = sqrt_tab[Y];
                                        for (int c24 : {s, (p - s) % p}) {
                                            int ic24 = inv[c24];
                                            if (beta != 0) {
                                                int lam = mulp(beta, ic24, p), ilam = inv[lam];
                                                int c04 = mulp(mulp(alpha, beta, p), inv[Y], p);
                                                std::array<int, 2> La = {mulp(lam, La_t[0], p), mulp(lam, La_t[1], p)};
                                                std::array<int, 2> Lb = {mulp(ilam, Lb_t[0], p), mulp(ilam, Lb_t[1], p)};
                                                check_full_22_33(c04, 1, c24, La, Lb);
                                            } else if (alpha != 0) {
                                                int ilam = mulp(alpha, ic24, p), lam = inv[ilam];
                                                std::array<int, 2> La = {mulp(lam, La_t[0], p), mulp(lam, La_t[1], p)};
                                                std::array<int, 2> Lb = {mulp(ilam, Lb_t[0], p), mulp(ilam, Lb_t[1], p)};
                                                check_full_22_33(1, 0, c24, La, Lb);
                                            }
                                        }
                                    };
                                    if (Aq == 0) {
                                        if (Bq != 0) try_c24_sq(mulp(p - Cq, inv[Bq], p));
                                    } else {
                                        int disc = modp(1LL * Bq * Bq - 4LL * Aq * Cq, p);
                                        if (sqrt_tab[disc] >= 0) {
                                            int sd = sqrt_tab[disc], i2a = inv[(2 * Aq) % p];
                                            try_c24_sq(mulp(modp(-Bq + sd, p), i2a, p));
                                            if (sd != 0) try_c24_sq(mulp(modp(-Bq - sd, p), i2a, p));
                                        }
                                    }
                                } else if (zero_case) {
                                    if (La_t[0] == 0 && La_t[1] == 0) {
                                        for (int c24 = 1; c24 < p; ++c24) {
                                            for (int c14 : {0, 1}) {
                                                if (c14 == 0) {
                                                    int ic24 = inv[c24];
                                                    std::array<int, 2> Lb = {mulp(W_lin[0], ic24, p), mulp(W_lin[1], ic24, p)};
                                                    check_full_22_33(1, 0, c24, {0, 0}, Lb);
                                                } else if (d23 != 0) {
                                                    int rhs_c = modp(1LL * d01 * modp(1LL * d23 * d45 + 1LL * c24 * c24, p) - RHS33, p);
                                                    int c04 = mulp(rhs_c, inv[(2 * d23) % p], p);
                                                    if (c04 != 0) {
                                                        int sc = inv[mulp(c24, c04, p)];
                                                        check_full_22_33(c04, 1, c24, {0, 0}, {mulp(W_lin[0], sc, p), mulp(W_lin[1], sc, p)});
                                                    }
                                                } else {
                                                    for (int c04 = 1; c04 < p; ++c04) {
                                                        int sc = inv[mulp(c24, c04, p)];
                                                        check_full_22_33(c04, 1, c24, {0, 0}, {mulp(W_lin[0], sc, p), mulp(W_lin[1], sc, p)});
                                                    }
                                                }
                                            }
                                        }
                                    } else {
                                        for (int c24 = 1; c24 < p; ++c24) {
                                            int nsc = (p - inv[c24]) % p;
                                            std::array<int, 2> La = {mulp(W_lin[0], nsc, p), mulp(W_lin[1], nsc, p)};
                                            if (d23 != 0) {
                                                int rhs_c = modp(1LL * d01 * modp(1LL * d23 * d45 + 1LL * c24 * c24, p) - RHS33, p);
                                                int c04 = mulp(rhs_c, inv[(2 * d23) % p], p);
                                                check_full_22_33(c04, 1, c24, La, {0, 0});
                                            } else {
                                                for (int c04 = 0; c04 < p; ++c04) check_full_22_33(c04, 1, c24, La, {0, 0});
                                            }
                                        }
                                    }
                                } else {
                                    for (int c24 = 1; c24 < p; ++c24) {
                                        for (int lam = 1; lam < p; ++lam) {
                                            int ilam = inv[lam];
                                            std::array<int, 2> La = {mulp(lam, La_t[0], p), mulp(lam, La_t[1], p)};
                                            std::array<int, 2> Lb = {mulp(ilam, Lb_t[0], p), mulp(ilam, Lb_t[1], p)};
                                            int piv_w = Lb[0] ? 0 : 1;
                                            int num_c = modp(1LL * W_lin[piv_w] * inv[c24] + La[piv_w], p);
                                            int c04 = mulp(num_c, inv[Lb[piv_w]], p);
                                            check_full_22_33(c04, 1, c24, La, Lb);
                                        }
                                        int pw = Lb_t[0] ? 0 : 1;
                                        int ilam = mulp(W_lin[pw], inv[mulp(c24, Lb_t[pw], p)], p);
                                        if (ilam != 0) {
                                            int lam = inv[ilam];
                                            check_full_22_33(1, 0, c24, {mulp(lam, La_t[0], p), mulp(lam, La_t[1], p)},
                                                             {mulp(ilam, Lb_t[0], p), mulp(ilam, Lb_t[1], p)});
                                        }
                                    }
                                }
                            }
                        }
                    }
                });
                for (auto& v : per_d01) {
                    tot += v.size();
                    all.insert(all.end(), v.begin(), v.end());
                }
            }
    }
    res.slice_survivors = tot;
    std::sort(all.begin(), all.end());
    res.sols = all;
    return res;
}

Poly6 eval_signtwisted_d5_pf6(int p, const D5FullParams& P) {
    Poly6 K[6][6];
    auto add_term = [&](int a, int b, const Mon6& m, int v) {
        v = modp(v, p);
        if (!v) return;
        K[a][b][m] = static_cast<int>((K[a][b][m] + 1LL * v) % p);
    };
    for (int k = 0; k <= 2; ++k) {
        add_term(0, 1, {k, 2 - k, 0, 0, 0, 0}, P.q0[k]);
        add_term(2, 3, {k, 2 - k, 0, 0, 0, 0}, P.q1[k]);
        add_term(4, 5, {k, 2 - k, 0, 0, 0, 0}, P.q2[k]);
    }
    add_term(0, 1, {0, 0, 1, 0, 0, 1}, P.d01); add_term(0, 1, {0, 0, 0, 1, 1, 0}, P.e01);
    add_term(2, 3, {0, 0, 1, 0, 0, 1}, P.d23); add_term(2, 3, {0, 0, 0, 1, 1, 0}, P.e23);
    add_term(4, 5, {0, 0, 1, 0, 0, 1}, P.d45); add_term(4, 5, {0, 0, 0, 1, 1, 0}, P.e45);
    add_term(0, 2, {0, 1, 1, 0, 0, 0}, P.La[0]); add_term(0, 2, {1, 0, 1, 0, 0, 0}, P.La[1]);
    add_term(0, 2, {0, 0, 0, 0, 2, 0}, P.a33); add_term(0, 2, {0, 0, 0, 1, 0, 1}, P.a24);
    add_term(0, 3, {0, 1, 0, 0, 0, 1}, -P.La[0]); add_term(0, 3, {1, 0, 0, 0, 0, 1}, -P.La[1]);
    add_term(0, 3, {0, 0, 0, 2, 0, 0}, -P.a33); add_term(0, 3, {0, 0, 1, 0, 1, 0}, -P.a24);
    add_term(1, 2, {0, 1, 1, 0, 0, 0}, P.Lb[0]); add_term(1, 2, {1, 0, 1, 0, 0, 0}, P.Lb[1]);
    add_term(1, 2, {0, 0, 0, 0, 2, 0}, P.b33); add_term(1, 2, {0, 0, 0, 1, 0, 1}, P.b24);
    add_term(1, 3, {0, 1, 0, 0, 0, 1}, P.Lb[0]); add_term(1, 3, {1, 0, 0, 0, 0, 1}, P.Lb[1]);
    add_term(1, 3, {0, 0, 0, 2, 0, 0}, P.b33); add_term(1, 3, {0, 0, 1, 0, 1, 0}, P.b24);
    add_term(0, 4, {0, 1, 0, 1, 0, 0}, P.Ma[0]); add_term(0, 4, {1, 0, 0, 1, 0, 0}, P.Ma[1]);
    add_term(0, 4, {0, 0, 2, 0, 0, 0}, P.c04); add_term(0, 4, {0, 0, 0, 0, 1, 1}, P.f04);
    add_term(0, 5, {0, 1, 0, 0, 1, 0}, -P.Ma[0]); add_term(0, 5, {1, 0, 0, 0, 1, 0}, -P.Ma[1]);
    add_term(0, 5, {0, 0, 0, 0, 0, 2}, -P.c04); add_term(0, 5, {0, 0, 1, 1, 0, 0}, -P.f04);
    add_term(1, 4, {0, 1, 0, 1, 0, 0}, P.Mb[0]); add_term(1, 4, {1, 0, 0, 1, 0, 0}, P.Mb[1]);
    add_term(1, 4, {0, 0, 2, 0, 0, 0}, P.c14); add_term(1, 4, {0, 0, 0, 0, 1, 1}, P.f14);
    add_term(1, 5, {0, 1, 0, 0, 1, 0}, P.Mb[0]); add_term(1, 5, {1, 0, 0, 0, 1, 0}, P.Mb[1]);
    add_term(1, 5, {0, 0, 0, 0, 0, 2}, P.c14); add_term(1, 5, {0, 0, 1, 1, 0, 0}, P.f14);
    add_term(2, 4, {0, 1, 0, 0, 1, 0}, P.Me[0]); add_term(2, 4, {1, 0, 0, 0, 1, 0}, P.Me[1]);
    add_term(2, 4, {0, 0, 0, 0, 0, 2}, P.c24); add_term(2, 4, {0, 0, 1, 1, 0, 0}, P.f24);
    add_term(3, 5, {0, 1, 0, 1, 0, 0}, -P.Me[0]); add_term(3, 5, {1, 0, 0, 1, 0, 0}, -P.Me[1]);
    add_term(3, 5, {0, 0, 2, 0, 0, 0}, -P.c24); add_term(3, 5, {0, 0, 0, 0, 1, 1}, -P.f24);
    add_term(2, 5, {0, 1, 0, 0, 0, 1}, P.Le[0]); add_term(2, 5, {1, 0, 0, 0, 0, 1}, P.Le[1]);
    add_term(2, 5, {0, 0, 0, 2, 0, 0}, P.g25); add_term(2, 5, {0, 0, 1, 0, 1, 0}, P.h25);
    add_term(3, 4, {0, 1, 1, 0, 0, 0}, -P.Le[0]); add_term(3, 4, {1, 0, 1, 0, 0, 0}, -P.Le[1]);
    add_term(3, 4, {0, 0, 0, 0, 2, 0}, -P.g25); add_term(3, 4, {0, 0, 0, 1, 0, 1}, -P.h25);

    struct Term15 { int sgn; int a, b, c, d, e, f; };
    const Term15 T15[15] = {
        {+1, 0, 1, 2, 3, 4, 5}, {-1, 0, 1, 2, 4, 3, 5}, {+1, 0, 1, 2, 5, 3, 4}, {-1, 0, 2, 1, 3, 4, 5}, {+1, 0, 2, 1, 4, 3, 5},
        {-1, 0, 2, 1, 5, 3, 4}, {+1, 0, 3, 1, 2, 4, 5}, {-1, 0, 3, 1, 4, 2, 5}, {+1, 0, 3, 1, 5, 2, 4}, {-1, 0, 4, 1, 2, 3, 5},
        {+1, 0, 4, 1, 3, 2, 5}, {-1, 0, 4, 1, 5, 2, 3}, {+1, 0, 5, 1, 2, 3, 4}, {-1, 0, 5, 1, 3, 2, 4}, {+1, 0, 5, 1, 4, 2, 3}};
    Poly6 Pf;
    for (const auto& t : T15) {
        auto bc = poly_mul(K[t.c][t.d], K[t.e][t.f], p);
        auto abc = poly_mul(K[t.a][t.b], bc, p);
        for (const auto& [m, v] : abc) {
            int sv = (t.sgn > 0) ? v : (p - v) % p;
            Pf[m] = static_cast<int>((Pf[m] + 1LL * sv) % p);
        }
    }
    poly_clean(Pf, p);
    return Pf;
}

D5SliceInput d5_input_14(const Poly6& F) {
    auto g = [&](const Mon6& m) { return getc(F, m); };
    D5SliceInput in{};
    in.W_lin = {g({0, 1, 5, 0, 0, 0}), g({1, 0, 5, 0, 0, 0})};
    in.RHS14 = {g({0, 4, 1, 0, 0, 1}), g({1, 3, 1, 0, 0, 1}), g({2, 2, 1, 0, 0, 1}), g({3, 1, 1, 0, 0, 1}), g({4, 0, 1, 0, 0, 1})};
    in.RHS22 = {g({0, 2, 2, 0, 0, 2}), g({1, 1, 2, 0, 0, 2}), g({2, 0, 2, 0, 0, 2})};
    in.RHS33 = g({0, 0, 3, 0, 0, 3});
    return in;
}

// u2-u3 slice read through U1 = u3, U4 = u2.
D5SliceInput d5_input_23(const Poly6& F) {
    auto g = [&](const Mon6& m) { return getc(F, m); };
    D5SliceInput in{};
    in.W_lin = {g({0, 1, 0, 0, 5, 0}), g({1, 0, 0, 0, 5, 0})};
    in.RHS14 = {g({0, 4, 0, 1, 1, 0}), g({1, 3, 0, 1, 1, 0}), g({2, 2, 0, 1, 1, 0}), g({3, 1, 0, 1, 1, 0}), g({4, 0, 0, 1, 1, 0})};
    in.RHS22 = {g({0, 2, 0, 2, 2, 0}), g({1, 1, 0, 2, 2, 0}), g({2, 0, 0, 2, 2, 0})};
    in.RHS33 = g({0, 0, 0, 3, 3, 0});
    return in;
}

struct D5ExtendResult {
    size_t raw_hits = 0;                 // count with the seed's multiplicity convention
    std::vector<D5FullParams> distinct;  // deduplicated full solutions
    size_t res23_survivors = 0;
    size_t pairs_tested = 0;
};

D5ExtendResult extend_signtwisted_d5_to_full_39param(int p, const std::vector<std::array<std::array<int, 3>, 3>>& ordered_q_triples,
                                                     const Poly6& F_target, const D5SliceResult& res14, int non_sq) {
    D5ExtendResult out{};
    if (res14.sols.empty()) return out;
    auto getF = [&](const Mon6& m) -> int { return getc(F_target, m); };
    const std::vector<int> inv = inv_table(p);
    std::vector<std::array<std::array<int, 3>, 3>> swapped_triples;
    for (const auto& qt : ordered_q_triples) swapped_triples.push_back({qt[0], qt[2], qt[1]});
    auto res23 = solve_signtwisted_d5_slice(p, swapped_triples, d5_input_23(F_target), non_sq);
    out.res23_survivors = res23.slice_survivors;
    if (res23.sols.empty()) return out;

    const Mon6 lin8[8] = {{0, 3, 2, 0, 1, 0}, {1, 2, 2, 0, 1, 0}, {2, 1, 2, 0, 1, 0}, {3, 0, 2, 0, 1, 0},
                          {0, 3, 1, 2, 0, 0}, {1, 2, 1, 2, 0, 0}, {2, 1, 1, 2, 0, 0}, {3, 0, 1, 2, 0, 0}};
    Poly6 Ft = F_target;
    poly_clean(Ft, p);
    std::vector<D5FullParams> found;
    for (const auto& s14 : res14.sols) {
        int want_k1 = (p - s14.k2) % p;
        int want_k2 = s14.k1;
        for (const auto& s23 : res23.sols) {
            if (s23.perm_id != s14.perm_id) continue;
            if (s23.k1 != want_k1 || s23.k2 != want_k2) continue;
            ++out.pairs_tested;
            for (int sg2 : {1, p - 1})
                for (int sg4 : {1, p - 1})
                    for (int lam = 1; lam < p; ++lam) {
                        int ilam = inv[lam];
                        D5FullParams P{};
                        P.q0 = s14.q0; P.q1 = s14.q1; P.q2 = s14.q2;
                        P.d01 = s14.d01; P.d23 = s14.d23; P.d45 = s14.d45;
                        P.La = s14.La; P.Lb = s14.Lb; P.Le = s14.Le;
                        P.c04 = s14.c04; P.c14 = s14.c14; P.c24 = s14.c24;
                        P.e01 = (p - s23.d01) % p;
                        P.e45 = (p - s23.d23) % p;
                        P.e23 = s23.d45;
                        int s4_lam = mulp(sg4, lam, p), s4_ilam = mulp(sg4, ilam, p);
                        int s2_lam = mulp(sg2, lam, p), s2_ilam = mulp(sg2, ilam, p);
                        int s24 = mulp(sg2, sg4, p);
                        P.Ma = {mulp(s4_lam, s23.La[0], p), mulp(s4_lam, s23.La[1], p)};
                        P.Mb = {mulp(s4_ilam, s23.Lb[0], p), mulp(s4_ilam, s23.Lb[1], p)};
                        P.a33 = (p - mulp(s2_lam, s23.c04, p)) % p;
                        P.b33 = mulp(s2_ilam, s23.c14, p);
                        P.g25 = (p - mulp(s24, s23.c24, p)) % p;
                        P.Me = {mulp(s24, s23.Le[0], p), mulp(s24, s23.Le[1], p)};

                        auto mul_q2_l1 = [&](const std::array<int, 3>& Q, const std::array<int, 2>& L, int k) -> int {
                            long long v = 0;
                            if (k >= 0 && k <= 2) v += 1LL * Q[k] * L[0];
                            if (k - 1 >= 0 && k - 1 <= 2) v += 1LL * Q[k - 1] * L[1];
                            return modp(v, p);
                        };
                        auto mul_l1_l1 = [&](const std::array<int, 2>& A, const std::array<int, 2>& B) -> std::array<int, 3> {
                            return {mulp(A[0], B[0], p), modp(1LL * A[0] * B[1] + 1LL * A[1] * B[0], p), mulp(A[1], B[1], p)};
                        };
                        auto LaMb = mul_l1_l1(P.La, P.Mb);
                        auto MaLb = mul_l1_l1(P.Ma, P.Lb);
                        std::array<int, 3> sum_LM{}, diff_LM{};
                        for (int i = 0; i < 3; ++i) { sum_LM[i] = (LaMb[i] + MaLb[i]) % p; diff_LM[i] = (MaLb[i] - LaMb[i] + p) % p; }

                        int M1[4][4]{};
                        for (int k = 0; k < 4; ++k) {
                            M1[k][0] = (p - mul_q2_l1(P.q2, P.Lb, k)) % p;
                            M1[k][1] = (p - mul_q2_l1(P.q2, P.La, k)) % p;
                            M1[k][2] = (p - mul_q2_l1(P.q0, P.Le, k)) % p;
                            long long c0 = 1LL * P.c24 * mul_q2_l1(P.q0, P.Me, k) - 1LL * P.c04 * mul_q2_l1(P.q1, P.Mb, k) -
                                           1LL * P.c14 * mul_q2_l1(P.q1, P.Ma, k) + 1LL * mul_q2_l1(sum_LM, P.Le, k);
                            M1[k][3] = modp(getF(lin8[k]) - c0, p);
                        }
                        int rk1 = 0, piv1[3] = {-1, -1, -1};
                        bool ip1[3]{};
                        for (int c = 0; c < 3 && rk1 < 4; ++c) {
                            int pv = -1;
                            for (int r = rk1; r < 4; ++r) if (M1[r][c]) { pv = r; break; }
                            if (pv < 0) continue;
                            std::swap(M1[rk1], M1[pv]);
                            int iv = inv[M1[rk1][c]];
                            for (int j = c; j < 4; ++j) M1[rk1][j] = mulp(M1[rk1][j], iv, p);
                            for (int r = 0; r < 4; ++r) if (r != rk1 && M1[r][c]) {
                                int f = M1[r][c];
                                for (int j = c; j < 4; ++j) M1[r][j] = modp(M1[r][j] - 1LL * f * M1[rk1][j], p);
                            }
                            piv1[rk1++] = c; ip1[c] = true;
                        }
                        bool bad1 = false;
                        for (int r = rk1; r < 4; ++r) if (M1[r][3] != 0) bad1 = true;
                        if (bad1) continue;

                        int M2s[4][4]{};
                        for (int k = 0; k < 4; ++k) {
                            M2s[k][0] = (p - mul_q2_l1(P.q1, P.Mb, k)) % p;
                            M2s[k][1] = (p - mul_q2_l1(P.q1, P.Ma, k)) % p;
                            M2s[k][2] = mul_q2_l1(P.q0, P.Me, k);
                            long long c0 = -1LL * P.g25 * mul_q2_l1(P.q0, P.Le, k) - 1LL * P.b33 * mul_q2_l1(P.q2, P.La, k) -
                                           1LL * P.a33 * mul_q2_l1(P.q2, P.Lb, k) + 1LL * mul_q2_l1(diff_LM, P.Me, k);
                            M2s[k][3] = modp(getF(lin8[4 + k]) - c0, p);
                        }
                        int rk2 = 0, piv2[3] = {-1, -1, -1};
                        bool ip2[3]{};
                        for (int c = 0; c < 3 && rk2 < 4; ++c) {
                            int pv = -1;
                            for (int r = rk2; r < 4; ++r) if (M2s[r][c]) { pv = r; break; }
                            if (pv < 0) continue;
                            std::swap(M2s[rk2], M2s[pv]);
                            int iv = inv[M2s[rk2][c]];
                            for (int j = c; j < 4; ++j) M2s[rk2][j] = mulp(M2s[rk2][j], iv, p);
                            for (int r = 0; r < 4; ++r) if (r != rk2 && M2s[r][c]) {
                                int f = M2s[r][c];
                                for (int j = c; j < 4; ++j) M2s[r][j] = modp(M2s[r][j] - 1LL * f * M2s[rk2][j], p);
                            }
                            piv2[rk2++] = c; ip2[c] = true;
                        }
                        bool bad2 = false;
                        for (int r = rk2; r < 4; ++r) if (M2s[r][3] != 0) bad2 = true;
                        if (bad2) continue;

                        int fr1[3], nf1 = 0, fr2[3], nf2 = 0;
                        for (int c = 0; c < 3; ++c) { if (!ip1[c]) fr1[nf1++] = c; if (!ip2[c]) fr2[nf2++] = c; }
                        int ns1 = 1;
                        for (int i = 0; i < nf1; ++i) ns1 *= p;
                        int ns2 = 1;
                        for (int i = 0; i < nf2; ++i) ns2 *= p;
                        for (int i1 = 0; i1 < ns1; ++i1) {
                            int x1[3]{};
                            int t1 = i1;
                            for (int f = 0; f < nf1; ++f) { x1[fr1[f]] = t1 % p; t1 /= p; }
                            for (int r = 0; r < rk1; ++r) {
                                long long v = M1[r][3];
                                for (int f = 0; f < nf1; ++f) v -= 1LL * M1[r][fr1[f]] * x1[fr1[f]];
                                x1[piv1[r]] = modp(v, p);
                            }
                            P.a24 = x1[0]; P.b24 = x1[1]; P.h25 = x1[2];
                            for (int i2 = 0; i2 < ns2; ++i2) {
                                int x2[3]{};
                                int t2 = i2;
                                for (int f = 0; f < nf2; ++f) { x2[fr2[f]] = t2 % p; t2 /= p; }
                                for (int r = 0; r < rk2; ++r) {
                                    long long v = M2s[r][3];
                                    for (int f = 0; f < nf2; ++f) v -= 1LL * M2s[r][fr2[f]] * x2[fr2[f]];
                                    x2[piv2[r]] = modp(v, p);
                                }
                                P.f04 = x2[0]; P.f14 = x2[1]; P.f24 = x2[2];
                                if (eval_signtwisted_d5_pf6(p, P) == Ft) {
                                    ++out.raw_hits;
                                    found.push_back(P);
                                }
                            }
                        }
                    }
        }
    }
    std::sort(found.begin(), found.end());
    found.erase(std::unique(found.begin(), found.end()), found.end());
    out.distinct = found;
    return out;
}

struct D5Setup {
    int p = 331;
    int non_sq = 0;
    bool factorization_ok = false;
    std::vector<int> roots_z;                           // roots of z^6 - 10 z + 5 in F_p
    std::array<std::array<int, 3>, 3> qz{};             // binary quadratic factors in (u0^2, x5 u0, x5^2)
    std::vector<std::array<std::array<int, 3>, 3>> perms;
    Poly6 F53;
};

D5Setup d5_setup() {
    D5Setup S;
    const int p = S.p;
    // Smallest quadratic non-residue, checked by Euler's criterion (the seed assumed -1).
    for (int a = 2; a < p; ++a) if (mod_pow(a, (p - 1) / 2, p) == p - 1) { S.non_sq = a; break; }
    bool minus1_nonsq = (mod_pow(p - 1, (p - 1) / 2, p) == p - 1);
    if (!minus1_nonsq) die("-1 is a square mod 331; the seed gauge classes would be wrong");
    S.non_sq = p - 1;  // keep the seed representative, verified above
    int inv5 = mod_pow(5, p - 2, p), inv25 = mulp(inv5, inv5, p);
    S.qz = {{{mulp(118, inv25, p), mulp(89, inv5, p), 1}, {mulp(14, inv25, p), mulp(83, inv5, p), 1}, {mulp(219, inv25, p), mulp(159, inv5, p), 1}}};
    S.F53 = build_F_psi_fourier(p, 10);
    // Verify: product of the three binary quadratics equals F restricted to the fixed line.
    Poly6 prod;
    prod[{0, 0, 0, 0, 0, 0}] = 1;
    for (int i = 0; i < 3; ++i) {
        Poly6 q;
        for (int k = 0; k <= 2; ++k) if (S.qz[i][k]) q[{k, 2 - k, 0, 0, 0, 0}] = S.qz[i][k];
        prod = poly_mul(prod, q, p);
    }
    Poly6 line;
    for (const auto& [m, v] : S.F53) if (m[2] == 0 && m[3] == 0 && m[4] == 0 && m[5] == 0) line[m] = v;
    bool prod_ok = (prod == line);
    // Verify the factorization type (1,1,2,2): z^6 - 10 z + 5 has exactly the roots 61, 181 and the
    // two other quadratic factors have non-square discriminants.
    for (int z = 0; z < p; ++z) {
        long long v = (mod_pow(z, 6, p) - 10LL * z + 5) % p;
        if (modp(v, p) == 0) S.roots_z.push_back(z);
    }
    auto disc_nonsq = [&](int b, int c) { int d = modp(1LL * b * b - 4LL * c, p); return d != 0 && mod_pow(d, (p - 1) / 2, p) == p - 1; };
    bool roots_ok = (S.roots_z == std::vector<int>{61, 181});
    bool q1_irr = disc_nonsq(83, 14), q2_irr = disc_nonsq(159, 219);
    bool split_ok = modp(1LL * 61 * 181, p) == 118 && modp(-(61LL + 181), p) == 89;
    S.factorization_ok = prod_ok && roots_ok && q1_irr && q2_irr && split_ok;
    std::array<int, 3> pidx = {0, 1, 2};
    do { S.perms.push_back({S.qz[pidx[0]], S.qz[pidx[1]], S.qz[pidx[2]]}); } while (std::next_permutation(pidx.begin(), pidx.end()));
    return S;
}

struct D5RunResult {
    std::string name;
    D5SliceResult slice;
    D5ExtendResult ext;
    double elapsed_sec = 0.0;
    bool planted_recovered = false;
    bool has_planted = false;
    bool all_distinct_reverified = true;
    bool tau_invariant_target = true;
};

D5RunResult d5_run(const std::string& name, const Poly6& F_target, const std::vector<std::array<std::array<int, 3>, 3>>& perms, int non_sq,
                   const D5FullParams* planted) {
    const int p = 331;
    D5RunResult R;
    R.name = name;
    double t0 = now_sec();
    // tau-invariance of the target (u1 <-> u4, u2 <-> u3), which the slice solver assumes.
    {
        Poly6 Ft;
        for (const auto& [m, v] : F_target) Ft[{m[0], m[1], m[5], m[4], m[3], m[2]}] = v;
        Poly6 Fc = F_target;
        poly_clean(Ft, p); poly_clean(Fc, p);
        R.tau_invariant_target = (Ft == Fc);
    }
    R.slice = solve_signtwisted_d5_slice(p, perms, d5_input_14(F_target), non_sq);
    R.ext = extend_signtwisted_d5_to_full_39param(p, perms, F_target, R.slice, non_sq);
    Poly6 Fc = F_target;
    poly_clean(Fc, p);
    for (const auto& P : R.ext.distinct)
        if (eval_signtwisted_d5_pf6(p, P) != Fc) R.all_distinct_reverified = false;
    if (planted) {
        R.has_planted = true;
        R.planted_recovered = std::binary_search(R.ext.distinct.begin(), R.ext.distinct.end(), *planted);
    }
    R.elapsed_sec = now_sec() - t0;
    return R;
}

enum class D5Degen { None, LaZero, LbZero, LaParLb, C14Zero, D23Zero };

D5FullParams d5_random_planted(const D5Setup& S, std::mt19937_64& rng, int perm_id, int k1, int k2, D5Degen dg) {
    const int p = S.p;
    auto rnd = [&](int lo) { return static_cast<int>(lo + rng() % static_cast<uint64_t>(p - lo)); };
    const std::vector<int> inv = inv_table(p);
    D5FullParams P{};
    int k0 = inv[mulp(k1, k2, p)];
    const auto& qt = S.perms[perm_id];
    for (int i = 0; i < 3; ++i) {
        P.q0[i] = mulp(k0, qt[0][i], p);
        P.q1[i] = mulp(k1, qt[1][i], p);
        P.q2[i] = mulp(k2, qt[2][i], p);
    }
    P.d01 = rnd(1); P.d23 = rnd(1); P.d45 = rnd(1);
    P.e01 = rnd(1); P.e23 = rnd(1); P.e45 = rnd(1);
    P.La = {rnd(1), rnd(1)}; P.Lb = {rnd(1), rnd(1)}; P.Le = {rnd(1), rnd(1)};
    P.Ma = {rnd(1), rnd(1)}; P.Mb = {rnd(1), rnd(1)}; P.Me = {rnd(1), rnd(1)};
    P.c04 = rnd(1); P.c14 = 1; P.c24 = rnd(1);
    P.a33 = rnd(1); P.b33 = rnd(1); P.g25 = rnd(1);
    P.a24 = rnd(0); P.b24 = rnd(0); P.f04 = rnd(0); P.f14 = rnd(0); P.f24 = rnd(0); P.h25 = rnd(0);
    switch (dg) {
        case D5Degen::LaZero: P.La = {0, 0}; break;
        case D5Degen::LbZero: P.Lb = {0, 0}; break;
        case D5Degen::LaParLb: { int t = rnd(1); P.Lb = {mulp(t, P.La[0], p), mulp(t, P.La[1], p)}; break; }
        case D5Degen::C14Zero: P.c14 = 0; P.c04 = 1; break;
        case D5Degen::D23Zero: P.d23 = 0; break;
        default: break;
    }
    return P;
}

// ---------------------------------------------------------------------------------------------
// Main
// ---------------------------------------------------------------------------------------------
std::string c5_result_json(const C5Result& r) {
    std::ostringstream o;
    o << "{\"p\":" << r.p << ",\"preconditions_ok\":" << jb(r.preconditions_ok) << ",\"precondition_note\":\"" << r.precondition_note
      << "\",\"cubic_pairs\":" << r.cubic_pairs << ",\"slice_survivors\":" << r.slice_survivors
      << ",\"slice_survivors_qU_zero\":" << r.qU_zero_survivors << ",\"raw_full_hits\":" << r.raw_hits
      << ",\"distinct_full_solutions\":" << r.sols.size() << ",\"all_solutions_reverified\":" << jb(r.all_sols_reverified)
      << ",\"target_found\":" << jb(r.target_found) << ",\"early_exit_partial_counts\":" << jb(r.early_exit)
      << ",\"elapsed_sec\":" << r.elapsed_sec << "}";
    return o.str();
}

std::string d5_result_json(const D5RunResult& r) {
    std::ostringstream o;
    o << "{\"name\":\"" << r.name << "\",\"tau_invariant_target\":" << jb(r.tau_invariant_target)
      << ",\"quad_factor_permutations\":" << r.slice.quad_factor_triples << ",\"perm_kappa_cases\":" << r.slice.gauge_classes_tested
      << ",\"slice14_survivors\":" << r.slice.slice_survivors << ",\"slice23_survivors\":" << r.ext.res23_survivors
      << ",\"slice_pairs_tested\":" << r.ext.pairs_tested << ",\"raw_full_hits\":" << r.ext.raw_hits
      << ",\"distinct_full_solutions\":" << r.ext.distinct.size() << ",\"all_solutions_reverified\":" << jb(r.all_distinct_reverified);
    if (r.has_planted) o << ",\"planted_recovered\":" << jb(r.planted_recovered);
    o << ",\"elapsed_sec\":" << r.elapsed_sec << "}";
    return o.str();
}

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    std::string out_path = "f2_psi53_certs.json";
    int controls = 3;
    uint64_t seed = 20270101;
    bool quick = false;
    bool deep_controls = false;
    bool qu_zero_controls = false;
    bool run_L = true, run_A = true, run_B = true;
    g_threads = static_cast<int>(std::max(1u, std::thread::hardware_concurrency()));
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string { if (i + 1 >= argc) die("missing value for " + a); return std::string(argv[++i]); };
        if (a == "--threads") g_threads = std::max(1, std::atoi(next().c_str()));
        else if (a == "--out") out_path = next();
        else if (a == "--controls") controls = std::max(0, std::atoi(next().c_str()));
        else if (a == "--seed") seed = std::strtoull(next().c_str(), nullptr, 10);
        else if (a == "--quick") quick = true;
        else if (a == "--deep-controls") deep_controls = true;
        else if (a == "--qu-zero-controls") qu_zero_controls = true;
        else if (a == "--parts") {
            std::string s = next();
            run_L = s.find('L') != std::string::npos;
            run_A = s.find('A') != std::string::npos;
            run_B = s.find('B') != std::string::npos;
        } else if (a == "--help" || a == "-h") {
            std::cout << "Usage: f2_psi53_certs [--threads N] [--out PATH] [--controls K] [--seed S] [--quick] [--deep-controls] [--qu-zero-controls] [--parts LAB]\n";
            return 0;
        } else die("unknown argument " + a);
    }
    double t_all = now_sec();
    std::mt19937_64 rng(seed);
    bool pass = true;
    std::vector<std::string> fails;
    auto require = [&](bool cond, const std::string& what) {
        if (!cond) { pass = false; fails.push_back(what); std::cout << "[FAIL] " << what << "\n"; }
    };

    std::ostringstream J;
    J << "{\n  \"program\": \"f2_psi53_certs\",\n  \"threads\": " << g_threads << ",\n  \"seed\": " << seed << ",\n  \"controls\": " << controls
      << ",\n  \"quick\": " << jb(quick) << ",\n";

    // ---------------- Part L ----------------
    if (run_L) {
        auto rows = run_partition_span_test(61);
        J << "  \"partition_span_test_mod61\": [\n";
        int excluded = 0;
        for (size_t i = 0; i < rows.size(); ++i) {
            const auto& r = rows[i];
            bool excl = (r.span_plus_F_rank > r.span_rank);
            if (excl) ++excluded;
            J << "    {\"partition\":[" << r.r0 << "," << r.r1 << "," << r.r2 << "],\"span_rank\":" << r.span_rank
              << ",\"span_plus_F_rank\":" << r.span_plus_F_rank << ",\"F_support_outside_span_mod61\":" << r.F_support_outside
              << ",\"F_support_outside_span_over_Q\":" << r.F_support_outside_Q << ",\"excluded_by_span\":" << jb(excl) << ",\"outside_examples\":[";
            for (size_t w = 0; w < r.witnesses.size(); ++w) J << (w ? "," : "") << jmon(r.witnesses[w]);
            J << "]}" << (i + 1 < rows.size() ? ",\n" : "\n");
            std::cout << "[L] partition (" << r.r0 << "," << r.r1 << "," << r.r2 << ") span_rank=" << r.span_rank << " span+F=" << r.span_plus_F_rank
                      << " F_outside(mod61)=" << r.F_support_outside << " F_outside(Q)=" << r.F_support_outside_Q << (excl ? " EXCLUDED" : " not excluded") << "\n";
        }
        J << "  ],\n  \"partitions_excluded_by_span\": " << excluded << ",\n";
    }

    // ---------------- Part A ----------------
    if (run_A) {
        const int p = 61;
        Poly6 F53 = build_F_psi_fourier(p, 10);
        C5Basis Bs;
        J << "  \"c5_211_p61\": {\n";
        // Guillera fiber.
        C5Result g{};
        if (!quick) {
            g = solve_c5_211_exhaustive(p, F53);
            std::cout << "[A] Guillera psi=5/3 p=61: " << c5_result_json(g) << "\n";
            require(g.preconditions_ok, "A: Guillera preconditions");
            require(g.cubic_pairs == 2, "A: Guillera cubic pair count == 2");
            require(g.sols.empty(), "A: Guillera full solutions == 0");
            J << "    \"guillera_5_3\": " << c5_result_json(g) << ",\n";
        }
        // Controls.
        std::vector<std::pair<C5Planted, bool>> ctrls;  // (planted, expect_in_scope)
        ctrls.push_back({c5_seed_planted(p, F53), true});
        for (int k = 0; k < controls; ++k) ctrls.push_back({c5_random_planted(p, F53, rng, C5Degen::None, "random_planted_" + std::to_string(k)), true});
        ctrls.push_back({c5_random_planted(p, F53, rng, C5Degen::UmZero, "degenerate_um_zero"), true});
        ctrls.push_back({c5_random_planted(p, F53, rng, C5Degen::MZero, "degenerate_M_zero"), true});
        // The qU == 0 stratum makes three of the cascade's scalar divisions degenerate into full
        // ranges over (b7, a10, d9), so one cell costs O(p^5) instead of O(p^2). The seed skipped
        // this stratum in its positive control. Only attempted under --deep-controls.
        if (qu_zero_controls) {
            ctrls.push_back({c5_random_planted(p, F53, rng, C5Degen::QUZero, "degenerate_qU_zero"), true});
            ctrls.push_back({c5_random_planted(p, F53, rng, C5Degen::QUAndUmZero, "degenerate_qU_and_um_zero"), true});
        }
        J << "    \"controls\": [\n";
        for (size_t ci = 0; ci < ctrls.size(); ++ci) {
            const auto& P = ctrls[ci].first;
            // The planted point has to be expressed in the solver chart before the targeted scan.
            CubicPairs pr = compute_cubic_pairs(p, P.F);
            C5Sol norm{};
            bool norm_ok = c5_normalize(Bs, P, pr, p, norm);
            auto cell_of = [&](const C5Sol& s) { return s.A[4] + p * s.A[1] + p * p * s.A[0]; };
            // Projective qU representative of the planted point, in the proj_qU normal form.
            const std::vector<int> invp = inv_table(p);
            auto qU_of = [&](const C5Sol& s) -> std::array<int, 3> {
                int v0 = s.A[4], v1 = s.A[1], v2 = s.A[0];
                if (v2) { int iv = invp[v2]; return {mulp(v0, iv, p), mulp(v1, iv, p), 1}; }
                if (v1) { int iv = invp[v1]; return {mulp(v0, iv, p), 1, 0}; }
                if (v0) return {1, 0, 0};
                return {0, 0, 0};
            };
            // Scaling al with al * qU_rep == qA, and the matching qV = al * (B4, B1, B0).
            auto qV_of = [&](const C5Sol& s, const std::array<int, 3>& qUrep) -> std::array<int, 3> {
                int al = 1;
                int qA[3] = {s.A[4], s.A[1], s.A[0]};
                for (int i = 0; i < 3; ++i) if (qUrep[i]) { al = mulp(qA[i], invp[qUrep[i]], p); break; }
                if (al == 0) al = 1;
                return {mulp(al, s.B[4], p), mulp(al, s.B[1], p), mulp(al, s.B[0], p)};
            };
            C5Scan sc;
            sc.target = norm_ok ? &norm : nullptr;
            sc.restrict_ci = norm_ok ? norm.ci : -1;
            sc.restrict_qA = norm_ok ? cell_of(norm) : -1;
            sc.use_restrict_qU = norm_ok;
            if (norm_ok) sc.restrict_qU = qU_of(norm);
            sc.use_restrict_qV = norm_ok;
            if (norm_ok) sc.restrict_qV = qV_of(norm, sc.restrict_qU);
            C5Result r = solve_c5_211_exhaustive(p, P.F, sc);
            bool recovered = norm_ok && r.target_found;
            // The swapped decomposition (WT0, W0, ...) must also be a solution of the same instance.
            C5Planted Ps = P;
            std::swap(Ps.W0, Ps.WT0);
            C5Sol norm_sw{};
            bool sw_ok = c5_normalize(Bs, Ps, pr, p, norm_sw);
            C5Scan sc_sw;
            sc_sw.target = &norm_sw;
            sc_sw.restrict_ci = sw_ok ? norm_sw.ci : -1;
            sc_sw.restrict_qA = sw_ok ? cell_of(norm_sw) : -1;
            sc_sw.use_restrict_qU = sw_ok;
            if (sw_ok) sc_sw.restrict_qU = qU_of(norm_sw);
            sc_sw.use_restrict_qV = sw_ok;
            if (sw_ok) sc_sw.restrict_qV = qV_of(norm_sw, sc_sw.restrict_qU);
            C5Result r_sw = sw_ok ? solve_c5_211_exhaustive(p, P.F, sc_sw) : r;
            bool recovered_sw = sw_ok && r_sw.target_found;
            // Capped unrestricted scan (deep mode only): the unrestricted cascade on a planted
            // instance is far more expensive than the Guillera scan, so it is opt in.
            bool any_found = true;
            double cap_sec = 0.0;
            if (deep_controls) {
                C5Scan sc_cap;
                sc_cap.sol_cap = 1;
                C5Result r_cap = solve_c5_211_exhaustive(p, P.F, sc_cap);
                any_found = !r_cap.sols.empty();
                cap_sec = r_cap.elapsed_sec;
            }
            std::cout << "[A] control " << P.name << ": cell_scan=" << c5_result_json(r) << " planted_recovered=" << recovered
                      << " swapped_recovered=" << recovered_sw << " any_solution_found=" << any_found << "\n";
            require(r.preconditions_ok, "A: control " + P.name + " preconditions");
            require(norm_ok, "A: control " + P.name + " planted point normalizable into the solver chart");
            require(recovered, "A: control " + P.name + " planted point recovered");
            require(recovered_sw, "A: control " + P.name + " swapped planted point recovered");
            if (deep_controls) require(any_found, "A: control " + P.name + " unrestricted scan reports at least one solution");
            require(r.all_sols_reverified && r_sw.all_sols_reverified, "A: control " + P.name + " solutions re-verified");
            J << "      {\"name\":\"" << P.name << "\",\"cell_restricted_scan\":" << c5_result_json(r) << ",\"planted_normalizable\":" << jb(norm_ok)
              << ",\"planted_recovered\":" << jb(recovered) << ",\"swapped_planted_recovered\":" << jb(recovered_sw)
              << ",\"deep_unrestricted_capped_scan\":" << jb(deep_controls) << ",\"unrestricted_capped_scan_found_solution\":" << jb(any_found)
              << ",\"unrestricted_capped_scan_sec\":" << cap_sec << "}" << (ci + 1 < ctrls.size() ? ",\n" : "\n");
        }
        J << "    ]\n  },\n";
    }

    // ---------------- Part B ----------------
    if (run_B) {
        D5Setup S = d5_setup();
        const int p = S.p;
        require(S.factorization_ok, "B: fixed-line factorization of z^6 - 10 z + 5 mod 331 verified");
        J << "  \"signtwisted_d5_pf6_p331\": {\n    \"factorization_verified\": " << jb(S.factorization_ok) << ",\n    \"roots_z\": " << jarr(S.roots_z)
          << ",\n    \"non_square_used\": " << S.non_sq << ",\n";
        std::cout << "[B] factorization verified=" << S.factorization_ok << " roots=" << jarr(S.roots_z) << "\n";

        // Seed planted control, seed-comparable (identity permutation only).
        D5FullParams Pp{};
        {
            int k1 = p - 1, k2 = 1, k0 = p - 1;
            for (int i = 0; i < 3; ++i) {
                Pp.q0[i] = mulp(k0, S.qz[0][i], p);
                Pp.q1[i] = mulp(k1, S.qz[1][i], p);
                Pp.q2[i] = mulp(k2, S.qz[2][i], p);
            }
            Pp.d01 = 17; Pp.d23 = 43; Pp.d45 = 91;
            Pp.e01 = 27; Pp.e23 = 59; Pp.e45 = 83;
            Pp.La = {11, 7}; Pp.Lb = {23, 19}; Pp.Le = {31, 13};
            Pp.Ma = {37, 5}; Pp.Mb = {41, 2}; Pp.Me = {47, 3};
            Pp.c04 = 29; Pp.c14 = 1; Pp.c24 = 53;
            Pp.a33 = 61; Pp.b33 = 67; Pp.g25 = 71;
            Pp.a24 = 73; Pp.b24 = 79; Pp.f04 = 89; Pp.f14 = 97; Pp.f24 = 101; Pp.h25 = 103;
        }
        Poly6 F_plant = eval_signtwisted_d5_pf6(p, Pp);
        std::vector<std::array<std::array<int, 3>, 3>> one_perm = {S.perms[0]};
        auto seed_ctrl = d5_run("seed_planted_identity_perm", F_plant, one_perm, S.non_sq, &Pp);
        std::cout << "[B] " << d5_result_json(seed_ctrl) << "\n";
        require(seed_ctrl.planted_recovered, "B: seed planted recovered (identity perm)");
        require(seed_ctrl.all_distinct_reverified, "B: seed planted solutions re-verified");
        J << "    \"seed_planted_identity_perm\": " << d5_result_json(seed_ctrl) << ",\n";
        // Print the distinct solutions of the seed control for the orbit analysis.
        J << "    \"seed_planted_distinct_solutions\": [\n";
        for (size_t i = 0; i < seed_ctrl.ext.distinct.size(); ++i)
            J << "      " << jarr(seed_ctrl.ext.distinct[i].flat()) << (i + 1 < seed_ctrl.ext.distinct.size() ? ",\n" : "\n");
        J << "    ],\n    \"seed_planted_params\": " << jarr(Pp.flat()) << ",\n";

        if (!quick) {
            auto seed_all = d5_run("seed_planted_all_perms", F_plant, S.perms, S.non_sq, &Pp);
            std::cout << "[B] " << d5_result_json(seed_all) << "\n";
            require(seed_all.planted_recovered, "B: seed planted recovered (all perms)");
            J << "    \"seed_planted_all_perms\": " << d5_result_json(seed_all) << ",\n";

            auto gres = d5_run("guillera_5_3", S.F53, S.perms, S.non_sq, nullptr);
            std::cout << "[B] " << d5_result_json(gres) << "\n";
            require(gres.tau_invariant_target, "B: Guillera target tau-invariant");
            require(gres.slice.quad_factor_triples == 6 && gres.slice.gauge_classes_tested == 24, "B: Guillera 6 perms x 4 classes");
            require(gres.ext.distinct.empty() && gres.ext.raw_hits == 0, "B: Guillera full 39-param solutions == 0");
            J << "    \"guillera_5_3\": " << d5_result_json(gres) << ",\n";
            J << "    \"guillera_slice14_solutions\": [\n";
            for (size_t i = 0; i < gres.slice.sols.size(); ++i) {
                const auto& s = gres.slice.sols[i];
                J << "      {\"perm_id\":" << s.perm_id << ",\"k\":[" << s.k0 << "," << s.k1 << "," << s.k2 << "],\"d01\":" << s.d01 << ",\"d23\":" << s.d23
                  << ",\"d45\":" << s.d45 << ",\"c04\":" << s.c04 << ",\"c14\":" << s.c14 << ",\"c24\":" << s.c24 << ",\"La\":" << jarr(s.La)
                  << ",\"Lb\":" << jarr(s.Lb) << ",\"Le\":" << jarr(s.Le) << "}" << (i + 1 < gres.slice.sols.size() ? ",\n" : "\n");
            }
            J << "    ],\n";
        }

        // Random and degenerate planted controls, run blind over all perms and gauge classes.
        std::vector<std::pair<std::string, D5Degen>> specs;
        for (int k = 0; k < controls; ++k) specs.push_back({"random_planted_" + std::to_string(k), D5Degen::None});
        if (!quick) {
            specs.push_back({"degenerate_La_zero", D5Degen::LaZero});
            specs.push_back({"degenerate_Lb_zero", D5Degen::LbZero});
            specs.push_back({"degenerate_La_parallel_Lb", D5Degen::LaParLb});
            specs.push_back({"degenerate_c14_zero", D5Degen::C14Zero});
            specs.push_back({"degenerate_d23_zero", D5Degen::D23Zero});
        }
        J << "    \"controls\": [\n";
        for (size_t i = 0; i < specs.size(); ++i) {
            int perm_id = static_cast<int>(rng() % 6);
            int k1 = (rng() & 1) ? 1 : p - 1;
            int k2 = (rng() & 1) ? 1 : p - 1;
            D5FullParams P = d5_random_planted(S, rng, perm_id, k1, k2, specs[i].second);
            Poly6 Fp = eval_signtwisted_d5_pf6(p, P);
            auto perms_used = quick ? std::vector<std::array<std::array<int, 3>, 3>>{S.perms[perm_id]} : S.perms;
            auto r = d5_run(specs[i].first, Fp, perms_used, S.non_sq, &P);
            std::cout << "[B] control perm=" << perm_id << " k1=" << k1 << " k2=" << k2 << " " << d5_result_json(r) << "\n";
            require(r.planted_recovered, "B: control " + specs[i].first + " planted recovered");
            require(r.all_distinct_reverified, "B: control " + specs[i].first + " solutions re-verified");
            J << "      {\"name\":\"" << specs[i].first << "\",\"perm_id\":" << perm_id << ",\"k1\":" << k1 << ",\"k2\":" << k2
              << ",\"params\":" << jarr(P.flat()) << ",\"result\":" << d5_result_json(r) << "}" << (i + 1 < specs.size() ? ",\n" : "\n");
        }
        J << "    ]\n  },\n";
    }

    double total = now_sec() - t_all;
    J << "  \"total_elapsed_sec\": " << total << ",\n  \"pass\": " << jb(pass) << ",\n  \"failures\": [";
    for (size_t i = 0; i < fails.size(); ++i) J << (i ? "," : "") << "\"" << fails[i] << "\"";
    J << "]\n}\n";
    {
        std::ofstream fo(out_path);
        fo << J.str();
    }
    std::cout << "{\"program\":\"f2_psi53_certs\",\"pass\":" << jb(pass) << ",\"threads\":" << g_threads << ",\"total_elapsed_sec\":" << total
              << ",\"failures\":" << fails.size() << ",\"out\":\"" << out_path << "\"}\n";
    return pass ? 0 : 1;
}
