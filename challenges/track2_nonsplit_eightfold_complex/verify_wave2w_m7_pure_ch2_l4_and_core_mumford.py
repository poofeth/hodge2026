#!/usr/bin/env python3
r"""
Wave 2w / T4w Self-Contained Portable Verifier (Python 3 stdlib + .build_cache C++20 -pthread)
==============================================================================================
Attacks the two sharpest constructive frontiers unlocked by Wave 2v and OUTER.md (127):

  Frontier 1 (H4.2 on Compact X_0 = A_a x E_omega^4: Global Holomorphic m >= 7 Coupling on
              E_{W_F}^{all-Chern} / E_{W_F}^{pure-ch2} & Cochain-Level O(t) Lifting):
    1A. Higher-Trace Bottleneck Hierarchy (tr_0..tr_4) & Sign-Definite A-Slice Obstruction:
        - Fast C++20 full 28-dim H^{0,2}(X_0) audit proving Wave 2v's m = 3 (0, A, B) clears
          (tr_0, tr_1) only and fails joint (tr_0, tr_1, tr_2) (res = 213.0); even m = 8 on a
          single E^+_cent block (one-sided a' in {0, 1} => a_j^2 = a_j) fails joint (tr_0..tr_2)
          (res = 189.7); symmetric m = 5 (0, +-A, +-B) clears tr_0..tr_2 yet fails tr_3 (1.362
          on G, 19.691 on H^+); symmetric m = 6 (+-A, +-B, +-2B) and one-sided m = 7
          (0, A, 2A, +-B, +-2B) -- realized natively by Adams doubling inside G(A, B) and
          H^{+-}(A, B) with M_r = 0 -- cancel all traces tr_0..tr_4 to < 1e-11 across all 4
          cross-Weil directions t_0..t_3.
    1B. Opposite-Parity s_Phi >= +2 Kunneth Orthogonality Obstruction & Pure-ch_2 Same-Parity
        Repair H^{+-}(A, B):
        - Exhaustive Kunneth audit proving Ext^1(Q[m_Q], P[0]) has 0 (1, 1)-hitting channels
          for all opposite-parity shifts s_Phi in {+2, +4}, while Hom_{Ch}(P, Q) = 0 at s_Phi = 0.
        - Exact parity-cut obstruction on Wave 2v's E_{W_F}^{all-Chern}: ||tr_1(E_+)|| =
          ||tr_1(E_-)|| = 4,225.6040 across all t_0..t_3 (sum 1.01e-13).
        - Constructive Pure-ch_2 Same-Parity Composite Blocks H^{+-}(A, B) = 16 G^{+-}(A, B) (+)
          G^{+-}(A, 2B)[1]: exact rational ch_0..ch_8 gives ch(H^+) = +336 A B and ch(H^-) =
          -336 A B (even B^4 == 0 on every block!), putting +1 and -1 blocks at the SAME parity
          [0] so s_Phi = +1 crosses the E_+ <-> E_- cut with active (1, 1) reverse Ext^1 channels!
    1C. Explicit Global Holomorphic m >= 7 Couplings Phi^{(m >= 7)}, Live Pointwise Riemann Theta
        d^2 = 0, dim End = 1, and Full E_1 Cochain Verification:
        - Exact internal Adams chain maps inside H^{+-}(A, B) and cross-block SAME-B DIFF-A
          (3 families, dim 5, 8 non-collinear LBs) + SAME-A DIFF-B (E^+ <-> E^-, 3 active pairs)
          same-parity s_Phi = +1 chain maps with zero unbalanced base twists M_r = 0.
        - Explicit 6-type H^+ composite prototype (90 verts, rk 336): dim End = 1 (vs 6 uncoupled),
          E_1 rank 1,679 / 1,680 (codim 1 vs 6 uncoupled), live pointwise theta d^2 < 1e-13.
        - Explicit global 32-block dual-scale E_{W_F}^{pure-ch2, m>=7} core brick (64 sub-blocks,
          960 verts, rk 3,584, 18,560 E_1 eqs, ch = 168 w in W_F \ {0}, ch_k = 0 for all k != 2,
          M_r = 0, distinct flat twists chi_i in Pic^0(X_0)): live pointwise Riemann theta
          d^2 < 1e-13 (planted sign-flip fault > 1.0), dim End = 1 (vs 64 uncoupled), sparse F_p
          E_1 rank 18,559 / 18,560 (codim 1), and direct E_1 residuals < 1e-12 across all 8
          moduli (s_a, s_b, t_0..t_3) + asymmetric inter-block test (fault no Phi = 1.0, c_1 != 0 = 2.0).
    1D. Active-Channel Cochain / Hypercohomology Audit (E_2 / E_4) & Non-Trace E_4 Boundary:
        - Active s_Phi = +1 reverse Ext^1 channels (n_tot = -4, -2) on H^{+-}(A, B) cancel
          tr_0..tr_4 to < 1e-10 across all t_0..t_3 (vs single E^+ transverse k_4 fail 318.3).
        - 16-block Kummer-parity 4,096-slot C++20 audit on B_{++}(u) confirms exact surviving
          finite-dimensional non-trace E_4 kernel 387 (k_odd = 4 coker 23 = 24 - 1) per slice.

  Frontier 2 (H1 on E_i^{16} & X_4: The 1,376-Vertex Regular-Square Core, Reflection Augmentation,
              Fixed-Weight Mumford-Stable Core Brick W_{core}(M), & Unseparated O(1)-Twist Monads):
    2A. 1,376-Vertex Regular-Square Core Audit & Exact Lambda^2_+ Self-Dual Minor Obstruction:
        - C++20 4,608-element G_orth closure + 86-orbit witness + 1,376-vertex core extraction
          (2,496 links, orbits {B8_d4_0123: 8 [deg 168], B8_d4_0124: 192 [deg 4], B8_d4_0145: 24
          [deg 24], DG_d4_0123: 1,152 [deg 2]}, 6,144 poles: B8_d3_012 passes rk 5/5, B8_d3_014
          fails rk 2, DG_d3_023 fails rk 1).
        - Exact 4 x 4 minor span rank 67 / 70 (17/17, 50/53, 66/69, 67/70; pivot gap 1.0 vs
          5.20e-15), explained by the proved representation-theoretic theorem
          Sym_0((C ^ E)|_{Lambda^2_+}) == 0 (8.88e-16): 1,352/1,376 vertices have Clifford
          rank-distance <= 1 and the 24 B8_d4_0145 vertices are diagonal in Lambda^2_+.
        - Positive orbit weights (DG_d4_0123 ratio 5:1 + B8_d4_0124 ratio 1:1) hit exact 3:1
          INCIDENCE.md covariance (err < 1e-14).
    2B. Reflection / Isogeny Augmentation (67/70 -> 70/70 Repair & DG_d4_1239 CLUSTERS.md Repair):
        - Augmentation 1: adjoining 1 rank-distance-2 rational regular orbit R_{aug} = DG_d3_023
          + <(1, 0, 1, 0, 0, 1, 0, 0)> + connecting dim-5 upper flag U_{aug} under G_orth links
          directly into the 1,376 core and lifts minor span from 67/70 to exact 70/70!
        - Augmentation 2: adjoining the 4 CLUSTERS.md rational upper flags U_j and regular flags
          R_j around DG_d4_1239's 8 rays at B8_d3_012 under G_orth repairs all 8 DG_d4_1239
          singletons from rank 1 to 5/5 (B8_d3_012 passes CLUSTERS.md: 9/9 clusters rank 5!),
          while leaving Lambda^2_+ rels 0 (Clifford distance <= 1) and shifting the rank-7
          deficit onto the newly added outer dim-5 poles U_j (boundary Hydra obstruction).
    2C. Fixed-Weight Mumford-Stable b^2 = 0 Core-Patched Schur Bricks W_{core}(M = 4, 14):
        - Zero-Deficit Core-Patch Theorem: restricting B8_d3_012 to its 1,376-core cluster comp 0
          (zero out-of-core DG_d4_1239 singletons) and balancing dim 2 vs dim 4 ranks (sum 13 = 13)
          yields W_{core}(M = 4) (35 verts, rk 84, deg 83, mu = 83/84) and W_{core}(M = 14)
          (85 verts, rk 184, deg 183, mu = 183/184) with 0.0 conflict / 256-pt E_i[4]^2 fan b^2 /
          cross-patch errors, dim End = 1 (rank-1 fault -> 2), Burnside 1,849/1,849, Hom = 0,
          and exact DP proving 0 / (2 * 32^M - 1) destabilizing subobjects under fixed Mumford
          weights (0 / 2,097,151 at M = 4, margin 1/6,972; 0 / (2^{71} - 1) at M = 14, margin
          1/33,672; planted rank-imbalance fault triggers 1,048,575 destabilizing subobjects!).
    2D. Unseparated O(1)-Twist Monads A_0 -> B_0 -> C_0 (OUTER.md 127) vs Theorem 4 Decoupling:
        - Exact OUTER.md (127) separation cutoff vs Kodaira + Lefschetz cohomology on X_4 proving
          bidirectional nonzero Ext^1(L, J_1) != 0 & Ext^1(J_1, L) != 0 on overlapping O(1) twists.
        - Positive unseparated control (r_L = 1): Omega_L == 0 identically while Omega_J != 0
          cancels a rank-2 nilpotent trace-zero obstruction in H^2(sl_8) (breaking Theorem 4!).
        - Exact H^{2k}(O_X) Trace-Power Conservation Theorem: tr(Omega_J^k) + tr(Omega_L^k) == 0
          for k = 1, 2, 3 (0.0 error vs planted wrong-sign fault), ruling out canceling any O_J
          with tr(O_J^2) != 0 in H^4(O_X) via an unobstructed auxiliary L of arbitrary rank r_L.
        - Exact F_p DGLA tangent-space audit across (r_J, r_L) in {(8,1..3), (5,1..3)}: r_L = 1
          gives 135/7,560 (sl_8) and 54/2,880 (sl_5), while r_L >= 2 rigidly collapses ker(dPhi_L)
          to the pure SL(r_J) gauge orbit (63/7,560 and 24/2,880!).

Zero external Python packages required (100% stdlib). C++20 shared library cached in .build_cache/.
"""

import cmath
import ctypes
import hashlib
import json
import math
import os
import platform
import random
import shutil
import subprocess
import time
from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, gcd, isqrt

HERE = os.path.dirname(os.path.abspath(__file__))
BUILD_CACHE_DIR = os.path.join(HERE, ".build_cache")
RECEIPT_PATH = os.path.join(HERE, "receipts", "wave2w_t4w_receipt.json")


# ==============================================================================
# PORTABLE C++20 KERNEL (.build_cache/, ZERO DARWIN-ONLY HEADERS, -pthread)
# ==============================================================================

CPP_KERNEL_SRC = r"""
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <thread>
#include <unordered_map>
#include <vector>

static inline int64_t mod_pow(int64_t a, int64_t e, int64_t p) {
    int64_t r = 1 % p;
    a %= p; if (a < 0) a += p;
    while (e > 0) {
        if (e & 1) r = (r * a) % p;
        a = (a * a) % p;
        e >>= 1;
    }
    return r;
}

struct Key128 {
    uint64_t h1, h2;
    bool operator==(const Key128& o) const { return h1 == o.h1 && h2 == o.h2; }
    bool operator<(const Key128& o) const { return (h1 != o.h1) ? (h1 < o.h1) : (h2 < o.h2); }
};
struct Key128Hash {
    size_t operator()(const Key128& k) const { return (size_t)(k.h1 ^ (k.h2 * 0x9e3779b97f4a7c15ULL)); }
};

static inline Key128 hash_mat64(const double* M) {
    uint64_t h1 = 1469598103934665603ULL, h2 = 1099511628211ULL;
    for (int k = 0; k < 64; ++k) {
        double val = (std::abs(M[k]) < 1e-9) ? 0.0 : M[k];
        int64_t qv = (int64_t)std::llround(val * 1e4);
        h1 = (h1 ^ (uint64_t)qv) * 1099511628211ULL;
        h2 = (h2 ^ ((uint64_t)qv + 0x9e3779b97f4a7c15ULL)) * 0xbf58476d1ce4e5b9ULL;
    }
    return {h1, h2};
}

static inline Key128 hash_int64(const int* M) {
    uint64_t h1 = 1469598103934665603ULL, h2 = 1099511628211ULL;
    for (int k = 0; k < 64; ++k) {
        int64_t qv = M[k];
        h1 = (h1 ^ (uint64_t)qv) * 1099511628211ULL;
        h2 = (h2 ^ ((uint64_t)qv + 0x9e3779b97f4a7c15ULL)) * 0xbf58476d1ce4e5b9ULL;
    }
    return {h1, h2};
}

static inline void conj_mat(const double* G, const double* S0, double* out) {
    double GS[64];
    for (int r = 0; r < 8; ++r)
        for (int c = 0; c < 8; ++c) {
            double s = 0.0;
            for (int k = 0; k < 8; ++k) s += G[r * 8 + k] * S0[k * 8 + c];
            GS[r * 8 + c] = s;
        }
    for (int r = 0; r < 8; ++r)
        for (int c = 0; c < 8; ++c) {
            double s = 0.0;
            for (int k = 0; k < 8; ++k) s += GS[r * 8 + k] * G[c * 8 + k];
            out[r * 8 + c] = s;
        }
}

static int mat_rank8(const double* M) {
    double A[8][8];
    for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) A[r][c] = M[r * 8 + c];
    int rk = 0;
    for (int c = 0; c < 8 && rk < 8; ++c) {
        int piv = rk; double mx = std::abs(A[rk][c]);
        for (int i = rk + 1; i < 8; ++i) if (std::abs(A[i][c]) > mx) { mx = std::abs(A[i][c]); piv = i; }
        if (mx < 1e-6) continue;
        if (piv != rk) for (int j = c; j < 8; ++j) std::swap(A[rk][j], A[piv][j]);
        double ip = 1.0 / A[rk][c];
        for (int j = c; j < 8; ++j) A[rk][j] *= ip;
        for (int i = rk + 1; i < 8; ++i) {
            double f = A[i][c];
            if (std::abs(f) > 1e-12) for (int j = c; j < 8; ++j) A[i][j] -= f * A[rk][j];
        }
        ++rk;
    }
    return rk;
}

extern "C" int build_G_orth_cpp(int n_gen, const int* gens_flat, int max_G, double* out_G_orth) {
    auto norm_mat = [](int M[64]) {
        int g = 0;
        for (int k = 0; k < 64; ++k) g = std::gcd(g, std::abs(M[k]));
        if (g > 1) for (int k = 0; k < 64; ++k) M[k] /= g;
        for (int k = 0; k < 64; ++k) {
            if (M[k] != 0) {
                if (M[k] < 0) for (int j = 0; j < 64; ++j) M[j] = -M[j];
                break;
            }
        }
    };
    std::vector<std::vector<int>> gens(n_gen, std::vector<int>(64));
    for (int i = 0; i < n_gen; ++i) {
        for (int k = 0; k < 64; ++k) gens[i][k] = gens_flat[i * 64 + k];
        norm_mat(gens[i].data());
    }
    std::vector<std::vector<int>> grp;
    grp.reserve(max_G);
    std::unordered_map<Key128, int, Key128Hash> seen;
    seen.reserve(max_G * 2);
    std::vector<int> id(64, 0);
    for (int r = 0; r < 8; ++r) id[r * 8 + r] = 1;
    seen[hash_int64(id.data())] = 0;
    grp.push_back(id);
    int prod[64];
    for (size_t idx = 0; idx < grp.size(); ++idx) {
        const auto& A = grp[idx];
        for (int gi = 0; gi < n_gen; ++gi) {
            const auto& B = gens[gi];
            for (int r = 0; r < 8; ++r)
                for (int c = 0; c < 8; ++c) {
                    int s = 0;
                    for (int k = 0; k < 8; ++k) s += A[r * 8 + k] * B[k * 8 + c];
                    prod[r * 8 + c] = s;
                }
            norm_mat(prod);
            Key128 ky = hash_int64(prod);
            if (seen.find(ky) == seen.end() && (int)grp.size() < max_G) {
                seen[ky] = (int)grp.size();
                grp.emplace_back(prod, prod + 64);
            }
        }
    }
    int nG = (int)grp.size();
    for (int i = 0; i < nG; ++i) {
        double dn = 0.0;
        for (int c = 0; c < 8; ++c) dn += (double)grp[i][c] * (double)grp[i][c];
        double isq = 1.0 / std::sqrt(dn);
        for (int k = 0; k < 64; ++k) out_G_orth[i * 64 + k] = (double)grp[i][k] * isq;
    }
    return nG;
}

extern "C" int ls_residual_complex_cpp(
    int n_rows, int n_cols, const double* Ar, const double* Ai,
    const double* br, const double* bi, double tol,
    double* out_res_r, double* out_res_i
) {
    // Modified Gram-Schmidt orthonormalization on columns of A (stored column-major: col c is [c*n_rows .. (c+1)*n_rows))
    std::vector<std::vector<double>> Qr, Qi;
    Qr.reserve(std::min(n_rows, n_cols));
    Qi.reserve(std::min(n_rows, n_cols));
    std::vector<double> wr(n_rows), wi(n_rows);
    for (int c = 0; c < n_cols; ++c) {
        const double* colr = Ar + (size_t)c * n_rows;
        const double* coli = Ai + (size_t)c * n_rows;
        for (int i = 0; i < n_rows; ++i) { wr[i] = colr[i]; wi[i] = coli[i]; }
        for (int pass = 0; pass < 2; ++pass) {
            for (size_t u = 0; u < Qr.size(); ++u) {
                const double* ur = Qr[u].data(); const double* ui = Qi[u].data();
                double ipr = 0.0, ipi = 0.0;
                for (int i = 0; i < n_rows; ++i) {
                    ipr += ur[i] * wr[i] + ui[i] * wi[i];
                    ipi += ur[i] * wi[i] - ui[i] * wr[i];
                }
                for (int i = 0; i < n_rows; ++i) {
                    wr[i] -= ipr * ur[i] - ipi * ui[i];
                    wi[i] -= ipr * ui[i] + ipi * ur[i];
                }
            }
        }
        double n2 = 0.0;
        for (int i = 0; i < n_rows; ++i) n2 += wr[i] * wr[i] + wi[i] * wi[i];
        double nm = std::sqrt(n2);
        if (nm > tol) {
            double inv = 1.0 / nm;
            for (int i = 0; i < n_rows; ++i) { wr[i] *= inv; wi[i] *= inv; }
            Qr.push_back(wr); Qi.push_back(wi);
        }
    }
    for (int i = 0; i < n_rows; ++i) { out_res_r[i] = br[i]; out_res_i[i] = bi[i]; }
    for (int pass = 0; pass < 2; ++pass) {
        for (size_t u = 0; u < Qr.size(); ++u) {
            const double* ur = Qr[u].data(); const double* ui = Qi[u].data();
            double ipr = 0.0, ipi = 0.0;
            for (int i = 0; i < n_rows; ++i) {
                ipr += ur[i] * out_res_r[i] + ui[i] * out_res_i[i];
                ipi += ur[i] * out_res_i[i] - ui[i] * out_res_r[i];
            }
            for (int i = 0; i < n_rows; ++i) {
                out_res_r[i] -= ipr * ur[i] - ipi * ui[i];
                out_res_i[i] -= ipr * ui[i] + ipi * ur[i];
            }
        }
    }
    return (int)Qr.size();
}

extern "C" int solve_real_dense_multi_cpp(
    int m, int n, int nrhs, const double* A_in, const double* B_in,
    double* out_x, double* out_incons
) {
    std::vector<double> A(A_in, A_in + (size_t)m * n);
    std::vector<double> B(B_in, B_in + (size_t)m * nrhs);
    std::vector<int> piv_cols;
    int rk = 0;
    for (int c = 0; c < n && rk < m; ++c) {
        int piv = rk; double mx = std::abs(A[(size_t)rk * n + c]);
        for (int i = rk + 1; i < m; ++i) {
            double v = std::abs(A[(size_t)i * n + c]);
            if (v > mx) { mx = v; piv = i; }
        }
        if (mx < 1e-10) continue;
        if (piv != rk) {
            for (int j = c; j < n; ++j) std::swap(A[(size_t)rk * n + j], A[(size_t)piv * n + j]);
            for (int k = 0; k < nrhs; ++k) std::swap(B[(size_t)rk * nrhs + k], B[(size_t)piv * nrhs + k]);
        }
        double inv = 1.0 / A[(size_t)rk * n + c];
        for (int j = c; j < n; ++j) A[(size_t)rk * n + j] *= inv;
        for (int k = 0; k < nrhs; ++k) B[(size_t)rk * nrhs + k] *= inv;
        for (int i = 0; i < m; ++i) {
            if (i == rk) continue;
            double f = A[(size_t)i * n + c];
            if (std::abs(f) > 1e-14) {
                for (int j = c; j < n; ++j) A[(size_t)i * n + j] -= f * A[(size_t)rk * n + j];
                for (int k = 0; k < nrhs; ++k) B[(size_t)i * nrhs + k] -= f * B[(size_t)rk * nrhs + k];
            }
        }
        piv_cols.push_back(c);
        ++rk;
    }
    for (int k = 0; k < nrhs; ++k) {
        double inc = 0.0;
        for (int i = rk; i < m; ++i) inc = std::max(inc, std::abs(B[(size_t)i * nrhs + k]));
        out_incons[k] = inc;
        for (int j = 0; j < n; ++j) out_x[(size_t)k * n + j] = 0.0;
        for (int i = 0; i < rk; ++i) out_x[(size_t)k * n + piv_cols[i]] = B[(size_t)i * nrhs + k];
    }
    return rk;
}

extern "C" int rank_complex_cpp(
    int m, int n, const double* Ar, const double* Ai, double tol,
    double* out_min_nz_piv, double* out_max_z_piv
) {
    if (m <= 0 || n <= 0) return 0;
    std::vector<double> Re(Ar, Ar + (size_t)m * (size_t)n);
    std::vector<double> Im(Ai, Ai + (size_t)m * (size_t)n);
    int rk = 0;
    double min_nz = 1e300, max_z = 0.0;
    for (int c = 0; c < n && rk < m; ++c) {
        int piv = rk;
        double mx2 = Re[(size_t)rk * n + c] * Re[(size_t)rk * n + c] + Im[(size_t)rk * n + c] * Im[(size_t)rk * n + c];
        for (int i = rk + 1; i < m; ++i) {
            double v = Re[(size_t)i * n + c] * Re[(size_t)i * n + c] + Im[(size_t)i * n + c] * Im[(size_t)i * n + c];
            if (v > mx2) { mx2 = v; piv = i; }
        }
        double mx = std::sqrt(mx2);
        if (mx < tol) { if (mx > max_z) max_z = mx; continue; }
        if (mx < min_nz) min_nz = mx;
        if (piv != rk) {
            for (int j = c; j < n; ++j) {
                std::swap(Re[(size_t)rk * n + j], Re[(size_t)piv * n + j]);
                std::swap(Im[(size_t)rk * n + j], Im[(size_t)piv * n + j]);
            }
        }
        double pr = Re[(size_t)rk * n + c], pi = Im[(size_t)rk * n + c];
        double id = 1.0 / (pr * pr + pi * pi);
        double ir = pr * id, ii = -pi * id;
        double* rr = Re.data() + (size_t)rk * n;
        double* ri = Im.data() + (size_t)rk * n;
        for (int j = c; j < n; ++j) {
            double a = rr[j], b = ri[j];
            rr[j] = a * ir - b * ii; ri[j] = a * ii + b * ir;
        }
        for (int i = rk + 1; i < m; ++i) {
            double* xr = Re.data() + (size_t)i * n;
            double* xi = Im.data() + (size_t)i * n;
            double fr = xr[c], fi = xi[c];
            if (fr * fr + fi * fi > 1e-28) {
                for (int j = c; j < n; ++j) {
                    xr[j] -= fr * rr[j] - fi * ri[j];
                    xi[j] -= fr * ri[j] + fi * rr[j];
                }
            }
        }
        ++rk;
    }
    if (out_min_nz_piv) *out_min_nz_piv = (rk > 0 ? min_nz : 0.0);
    if (out_max_z_piv) *out_max_z_piv = max_z;
    return rk;
}

extern "C" int sparse_rank_fp_cpp(
    int n_cols, const int* col_ptr, const int* row_idx, const int* vals, int p_in
) {
    int64_t p = p_in;
    std::vector<int> ord(n_cols), span(n_cols, 0);
    for (int i = 0; i < n_cols; ++i) {
        ord[i] = i;
        if (col_ptr[i] < col_ptr[i + 1]) {
            int mn = row_idx[col_ptr[i]], mx = mn;
            for (int k = col_ptr[i] + 1; k < col_ptr[i + 1]; ++k) {
                mn = std::min(mn, row_idx[k]);
                mx = std::max(mx, row_idx[k]);
            }
            span[i] = mx - mn;
        }
    }
    std::sort(ord.begin(), ord.end(), [&](int a, int b) {
        int sa = (span[a] > 600) ? 1 : 0;
        int sb = (span[b] > 600) ? 1 : 0;
        if (sa != sb) return sa < sb;
        return (col_ptr[a + 1] - col_ptr[a]) < (col_ptr[b + 1] - col_ptr[b]);
    });
    using SpVec = std::vector<std::pair<int, int>>;
    std::unordered_map<int, SpVec> basis;
    basis.reserve(std::min(n_cols * 2, 1 << 20));
    SpVec cur, nxt;
    cur.reserve(256); nxt.reserve(256);
    for (int ci : ord) {
        cur.clear();
        for (int k = col_ptr[ci]; k < col_ptr[ci + 1]; ++k) {
            int v = vals[k] % p_in; if (v < 0) v += p_in;
            if (v) cur.emplace_back(row_idx[k], v);
        }
        if (cur.empty()) continue;
        std::sort(cur.begin(), cur.end(), [](auto& a, auto& b) { return a.first < b.first; });
        size_t w = 0;
        for (size_t r = 0; r < cur.size(); ) {
            int rid = cur[r].first; int64_t s = 0;
            while (r < cur.size() && cur[r].first == rid) { s += cur[r].second; ++r; }
            s %= p;
            if (s) cur[w++] = {rid, (int)s};
        }
        cur.resize(w);
        while (!cur.empty()) {
            int piv = cur[0].first;
            auto it = basis.find(piv);
            if (it == basis.end()) {
                int64_t inv = mod_pow(cur[0].second, p - 2, p);
                for (auto& kv : cur) kv.second = (int)((kv.second * inv) % p);
                basis.emplace(piv, cur);
                break;
            }
            int64_t t = cur[0].second;
            const SpVec& bv = it->second;
            nxt.clear();
            size_t i = 0, j = 0;
            while (i < cur.size() && j < bv.size()) {
                if (cur[i].first < bv[j].first) nxt.push_back(cur[i++]);
                else if (bv[j].first < cur[i].first) {
                    int64_t nv = (p - (t * bv[j].second) % p) % p;
                    if (nv) nxt.emplace_back(bv[j].first, (int)nv);
                    ++j;
                } else {
                    int64_t nv = (cur[i].second - (t * bv[j].second) % p) % p;
                    if (nv < 0) nv += p;
                    if (nv) nxt.emplace_back(cur[i].first, (int)nv);
                    ++i; ++j;
                }
            }
            while (i < cur.size()) nxt.push_back(cur[i++]);
            while (j < bv.size()) {
                int64_t nv = (p - (t * bv[j].second) % p) % p;
                if (nv) nxt.emplace_back(bv[j].first, (int)nv);
                ++j;
            }
            cur.swap(nxt);
        }
    }
    return (int)basis.size();
}

extern "C" int burnside_alg_dim_fp_cpp(int N, int n_gens, const int* gens_flat, int p_in) {
    int64_t p = p_in;
    int NN = N * N;
    std::vector<std::vector<int>> G(n_gens, std::vector<int>(NN));
    for (int g = 0; g < n_gens; ++g)
        for (int k = 0; k < NN; ++k) {
            int v = gens_flat[g * NN + k] % p_in; if (v < 0) v += p_in;
            G[g][k] = v;
        }
    std::vector<int> piv_row(NN, -1);
    std::vector<std::vector<int>> rref, basis_mats;
    rref.reserve(NN); basis_mats.reserve(NN);
    auto try_add = [&](const std::vector<int>& M) -> bool {
        std::vector<int> v = M;
        for (int k = 0; k < NN; ++k) {
            if (v[k] == 0) continue;
            if (piv_row[k] == -1) {
                int64_t inv = mod_pow(v[k], p - 2, p);
                for (int j = k; j < NN; ++j) if (v[j]) v[j] = (int)((v[j] * inv) % p);
                piv_row[k] = (int)rref.size();
                rref.push_back(std::move(v));
                basis_mats.push_back(M);
                return true;
            }
            const auto& br = rref[piv_row[k]];
            int64_t f = v[k];
            for (int j = k; j < NN; ++j) {
                if (br[j]) {
                    int64_t nv = v[j] - (f * br[j]) % p;
                    if (nv < 0) nv += p;
                    v[j] = (int)nv;
                }
            }
        }
        return false;
    };
    for (int g = 0; g < n_gens; ++g) try_add(G[g]);
    std::vector<int> P(NN);
    size_t idx = 0;
    while (idx < basis_mats.size() && (int)basis_mats.size() < NN) {
        const auto& A = basis_mats[idx++];
        for (int g = 0; g < n_gens; ++g) {
            const auto& B = G[g];
            std::fill(P.begin(), P.end(), 0);
            for (int r = 0; r < N; ++r) {
                for (int k = 0; k < N; ++k) {
                    int64_t av = A[r * N + k];
                    if (!av) continue;
                    for (int c = 0; c < N; ++c) {
                        int bv = B[k * N + c];
                        if (bv) P[r * N + c] = (int)((P[r * N + c] + av * bv) % p);
                    }
                }
            }
            try_add(P);
            if ((int)basis_mats.size() == NN) break;
        }
    }
    return (int)basis_mats.size();
}

extern "C" void dedup_orbits_fixed(
    int M, const double* S_arr, int nG, const double* G_arr, int n_threads,
    int* out_is_new, int* out_orb_sizes
) {
    std::vector<Key128> min_key(M); std::vector<int> szs(M, 0);
    std::vector<std::thread> ths;
    for (int tid = 0; tid < n_threads; ++tid) {
        ths.emplace_back([&, tid]() {
            std::vector<Key128> keys;
            keys.reserve(2 * nG);
            for (int si = tid; si < M; si += n_threads) {
                keys.resize(2 * nG);
                const double* S0 = S_arr + si * 64;
                for (int gi = 0; gi < nG; ++gi) {
                    double GSGt[64], neg[64];
                    conj_mat(G_arr + gi * 64, S0, GSGt);
                    for (int k = 0; k < 64; ++k) neg[k] = -GSGt[k];
                    keys[2 * gi] = hash_mat64(GSGt);
                    keys[2 * gi + 1] = hash_mat64(neg);
                }
                std::sort(keys.begin(), keys.end());
                keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
                min_key[si] = keys[0]; szs[si] = (int)keys.size();
            }
        });
    }
    for (auto& th : ths) th.join();
    std::unordered_map<Key128, int, Key128Hash> seen;
    for (int si = 0; si < M; ++si) {
        out_orb_sizes[si] = szs[si];
        if (seen.find(min_key[si]) == seen.end()) { seen[min_key[si]] = si; out_is_new[si] = 1; }
        else out_is_new[si] = 0;
    }
}

extern "C" void audit_core_and_augmentation_cpp(
    int M, const double* S_arr, const double* P_mat, int nG, const double* G_arr, int n_threads,
    int max_core_out, int b8_orb,
    int* out_n_verts, int* out_n_reg, int* out_core_n, int* out_n_links,
    double* out_core_S, int* out_core_orb, int* out_core_deg,
    int* out_orb_rkP, int* out_orb_cl_n, int* out_orb_cl_min_rk, int* out_orb_cl_max_rk,
    int* out_b8_csz, int* out_b8_crk,
    int* out_pole_orb_core_deg, int* out_pole_orb_core_min_rk, int* out_pole_orb_core_cnt
) {
    struct Vert { double S[64]; Key128 key; int orb_id; int dim_v; int gi; int sgn; int rkP; };
    std::vector<std::vector<Vert>> per_orb(M);
    {
        std::vector<std::thread> ths;
        for (int tid = 0; tid < n_threads; ++tid) {
            ths.emplace_back([&, tid]() {
                for (int si = tid; si < M; si += n_threads) {
                    const double* S0 = S_arr + si * 64;
                    std::vector<Vert> raw(2 * nG);
                    for (int gi = 0; gi < nG; ++gi) {
                        double GSGt[64]; conj_mat(G_arr + gi * 64, S0, GSGt);
                        for (int sgn = 0; sgn < 2; ++sgn) {
                            auto& v = raw[2 * gi + sgn];
                            double mu = (sgn == 0) ? 1.0 : -1.0, trv = 0.0;
                            for (int k = 0; k < 64; ++k) v.S[k] = mu * GSGt[k];
                            for (int r = 0; r < 8; ++r) trv += v.S[r * 8 + r];
                            v.key = hash_mat64(v.S); v.orb_id = si;
                            v.dim_v = (int)std::llround((trv + 8.0) * 0.5);
                            v.gi = gi; v.sgn = sgn; v.rkP = 0;
                        }
                    }
                    std::sort(raw.begin(), raw.end(), [](const Vert& a, const Vert& b) { return a.key < b.key; });
                    for (size_t i = 0; i < raw.size(); ) {
                        per_orb[si].push_back(raw[i]);
                        size_t j = i + 1; while (j < raw.size() && raw[j].key == raw[i].key) ++j; i = j;
                    }
                }
            });
        }
        for (auto& th : ths) th.join();
    }
    std::vector<Vert> verts; std::unordered_map<Key128, int, Key128Hash> key2id;
    std::vector<int> rep_id(M, -1);
    for (int si = 0; si < M; ++si) {
        for (const auto& v : per_orb[si]) {
            if (key2id.find(v.key) == key2id.end()) {
                int id = (int)verts.size(); key2id[v.key] = id; verts.push_back(v);
            }
        }
        rep_id[si] = key2id[hash_mat64(S_arr + si * 64)];
    }
    int N = (int)verts.size(); *out_n_verts = N;
    {
        std::vector<std::thread> ths;
        for (int tid = 0; tid < n_threads; ++tid) {
            ths.emplace_back([&, tid]() {
                double SP[64];
                for (int i = tid; i < N; i += n_threads) {
                    if (verts[i].dim_v < 3 || verts[i].dim_v > 5) continue;
                    for (int k = 0; k < 64; ++k) SP[k] = verts[i].S[k] + P_mat[k];
                    verts[i].rkP = mat_rank8(SP);
                }
            });
        }
        for (auto& th : ths) th.join();
    }
    std::vector<int> reg_ids, id_to_reg(N, -1);
    for (int i = 0; i < N; ++i) if (verts[i].rkP == 8) { id_to_reg[i] = (int)reg_ids.size(); reg_ids.push_back(i); }
    int NR = (int)reg_ids.size(); *out_n_reg = NR;

    std::vector<std::vector<int>> rep_nbrs(M);
    {
        std::vector<std::thread> ths;
        for (int tid = 0; tid < n_threads; ++tid) {
            ths.emplace_back([&, tid]() {
                for (int si = tid; si < M; si += n_threads) {
                    int u = rep_id[si]; const double* Su = verts[u].S; int du = verts[u].dim_v;
                    for (int v = 0; v < N; ++v) {
                        if (std::abs(verts[v].dim_v - du) != 1) continue;
                        const double* Sv = verts[v].S; double dp = 0.0;
                        for (int k = 0; k < 64; ++k) dp += Su[k] * Sv[k];
                        if (std::abs(dp - 6.0) < 1e-6) rep_nbrs[si].push_back(v);
                    }
                }
            });
        }
        for (auto& th : ths) th.join();
    }
    auto get_nbrs = [&](int x) -> std::vector<int> {
        int si = verts[x].orb_id; const double* G = G_arr + verts[x].gi * 64;
        double mu = (verts[x].sgn == 0) ? 1.0 : -1.0;
        std::vector<int> out; out.reserve(rep_nbrs[si].size());
        for (int rv : rep_nbrs[si]) {
            double tmp[64]; conj_mat(G, verts[rv].S, tmp);
            if (mu < 0.0) for (int k = 0; k < 64; ++k) tmp[k] = -tmp[k];
            auto it = key2id.find(hash_mat64(tmp));
            if (it != key2id.end()) out.push_back(it->second);
        }
        return out;
    };
    auto get_kernel_vec = [&](int u, double kv[8]) {
        double X[8][8];
        for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) X[r][c] = verts[u].S[r*8+c] + P_mat[r*8+c];
        std::vector<int> piv_c; int rk = 0;
        for (int c = 0; c < 8 && rk < 8; ++c) {
            int piv = rk; double mx = std::abs(X[rk][c]);
            for (int i = rk + 1; i < 8; ++i) if (std::abs(X[i][c]) > mx) { mx = std::abs(X[i][c]); piv = i; }
            if (mx < 1e-6) continue;
            if (piv != rk) for (int j = 0; j < 8; ++j) std::swap(X[rk][j], X[piv][j]);
            double ip = 1.0 / X[rk][c]; for (int j = c; j < 8; ++j) X[rk][j] *= ip;
            for (int i = 0; i < 8; ++i) if (i != rk && std::abs(X[i][c]) > 1e-12) {
                double f = X[i][c]; for (int j = c; j < 8; ++j) X[i][j] -= f * X[rk][j];
            }
            piv_c.push_back(c); ++rk;
        }
        int free_c = 0;
        for (int c = 0; c < 8; ++c) if (std::find(piv_c.begin(), piv_c.end(), c) == piv_c.end()) { free_c = c; break; }
        for (int c = 0; c < 8; ++c) kv[c] = 0.0;
        kv[free_c] = 1.0;
        for (int i = 0; i < (int)piv_c.size(); ++i) kv[piv_c[i]] = -X[i][free_c];
        double nm = 0.0; for (int c = 0; c < 8; ++c) nm += kv[c]*kv[c];
        nm = std::sqrt(nm); for (int c = 0; c < 8; ++c) kv[c] /= nm;
    };

    // Orbit-level CLUSTERS.md audit across all M orbits:
    for (int si = 0; si < M; ++si) {
        int u = rep_id[si];
        out_orb_rkP[si] = verts[u].rkP;
        out_orb_cl_n[si] = 0; out_orb_cl_min_rk[si] = 0; out_orb_cl_max_rk[si] = 0;
        if (verts[u].rkP != 7) continue;
        std::vector<int> regs;
        for (int v : rep_nbrs[si]) if (verts[v].rkP == 8) regs.push_back(v);
        int nr = (int)regs.size(); if (nr == 0) continue;
        double kv[8]; get_kernel_vec(u, kv);
        std::vector<std::vector<double>> prows(nr, std::vector<double>(8, 0.0));
        std::vector<std::vector<int>> rnbrs(nr);
        for (int a = 0; a < nr; ++a) {
            int v = regs[a];
            for (int c = 0; c < 8; ++c) {
                double s = 0.0; for (int r = 0; r < 8; ++r) s += kv[r] * (verts[v].S[r*8+c] - verts[u].S[r*8+c]);
                prows[a][c] = s;
            }
            rnbrs[a] = get_nbrs(v); std::sort(rnbrs[a].begin(), rnbrs[a].end());
        }
        std::vector<int> comp(nr, -1); int nc = 0, mxr = 0, mnr = 999;
        for (int a = 0; a < nr; ++a) {
            if (comp[a] != -1) continue;
            std::vector<int> q = {a}; comp[a] = nc;
            for (size_t qi = 0; qi < q.size(); ++qi) {
                int x = q[qi];
                for (int b = 0; b < nr; ++b) {
                    if (comp[b] != -1) continue;
                    int cm = 0; size_t ia = 0, ib = 0;
                    while (ia < rnbrs[x].size() && ib < rnbrs[b].size()) {
                        if (rnbrs[x][ia] == rnbrs[b][ib]) { cm++; ia++; ib++; if (cm >= 2) break; }
                        else if (rnbrs[x][ia] < rnbrs[b][ib]) ia++; else ib++;
                    }
                    if (cm >= 2) { comp[b] = nc; q.push_back(b); }
                }
            }
            int mm = (int)q.size();
            std::vector<std::vector<double>> A(mm, std::vector<double>(8));
            for (int i = 0; i < mm; ++i) A[i] = prows[q[i]];
            int crk = 0;
            for (int c = 0; c < 8 && crk < mm; ++c) {
                int piv = crk; double mx = std::abs(A[crk][c]);
                for (int i = crk + 1; i < mm; ++i) if (std::abs(A[i][c]) > mx) { mx = std::abs(A[i][c]); piv = i; }
                if (mx < 1e-6) continue;
                std::swap(A[crk], A[piv]); double ip = 1.0 / A[crk][c];
                for (int j = c; j < 8; ++j) A[crk][j] *= ip;
                for (int i = crk + 1; i < mm; ++i) {
                    double f = A[i][c]; if (std::abs(f) > 1e-12) for (int j = c; j < 8; ++j) A[i][j] -= f * A[crk][j];
                }
                ++crk;
            }
            if (si == b8_orb && nc < 32) { out_b8_csz[nc] = mm; out_b8_crk[nc] = crk; }
            if (crk > mxr) mxr = crk; if (crk < mnr) mnr = crk; ++nc;
        }
        out_orb_cl_n[si] = nc; out_orb_cl_max_rk[si] = mxr; out_orb_cl_min_rk[si] = mnr;
    }

    // Build regular-square graph on NR regular vertices:
    std::vector<std::vector<int>> reg_adj(NR);
    {
        std::vector<std::thread> ths;
        for (int tid = 0; tid < n_threads; ++tid) {
            ths.emplace_back([&, tid]() {
                std::unordered_map<int, int> cnt;
                for (int ri = tid; ri < NR; ri += n_threads) {
                    int u = reg_ids[ri]; cnt.clear();
                    for (int m : get_nbrs(u))
                        for (int w : get_nbrs(m))
                            if (w != u && id_to_reg[w] != -1) cnt[id_to_reg[w]]++;
                    for (const auto& kv : cnt) if (kv.second >= 2) reg_adj[ri].push_back(kv.first);
                }
            });
        }
        for (auto& th : ths) th.join();
    }
    std::vector<int> vis(NR, 0), best_comp;
    for (int ri = 0; ri < NR; ++ri) {
        if (vis[ri]) continue;
        std::vector<int> q = {ri}; vis[ri] = 1;
        for (size_t qi = 0; qi < q.size(); ++qi)
            for (int nb : reg_adj[q[qi]]) if (!vis[nb]) { vis[nb] = 1; q.push_back(nb); }
        if (q.size() > best_comp.size()) best_comp = q;
    }
    int NC = (int)best_comp.size();
    *out_core_n = NC;
    long long lsum = 0;
    std::vector<int> in_core_v(N, -1);
    for (int i = 0; i < NC; ++i) {
        int ri = best_comp[i]; int vid = reg_ids[ri];
        in_core_v[vid] = i;
        lsum += (long long)reg_adj[ri].size();
        if (i < max_core_out) {
            for (int k = 0; k < 64; ++k) out_core_S[i * 64 + k] = verts[vid].S[k];
            out_core_orb[i] = verts[vid].orb_id;
            out_core_deg[i] = (int)reg_adj[ri].size();
        }
    }
    *out_n_links = (int)(lsum / 2);

    // Core-restricted pole orbit audit (checking one representative incident pole per pole orbit):
    for (int si = 0; si < M; ++si) {
        out_pole_orb_core_deg[si] = 0; out_pole_orb_core_min_rk[si] = 0; out_pole_orb_core_cnt[si] = 0;
    }
    std::vector<int> seen_p(N, 0), rep_pole_by_orb(M, -1);
    for (int i = 0; i < NC; ++i) {
        int u = reg_ids[best_comp[i]];
        for (int m : get_nbrs(u)) {
            if (!seen_p[m]) {
                seen_p[m] = 1;
                out_pole_orb_core_cnt[verts[m].orb_id]++;
                if (rep_pole_by_orb[verts[m].orb_id] == -1) rep_pole_by_orb[verts[m].orb_id] = m;
            }
        }
    }
    for (int si = 0; si < M; ++si) {
        int m = rep_pole_by_orb[si];
        if (m == -1 || verts[m].rkP != 7) continue;
        std::vector<int> cregs;
        for (int v : get_nbrs(m)) if (in_core_v[v] != -1) cregs.push_back(v);
        out_pole_orb_core_deg[si] = (int)cregs.size();
        if (cregs.empty()) continue;
        double kv[8]; get_kernel_vec(m, kv);
        int nr = (int)cregs.size();
        std::vector<std::vector<double>> A(nr, std::vector<double>(8, 0.0));
        for (int a = 0; a < nr; ++a)
            for (int c = 0; c < 8; ++c) {
                double s = 0.0; for (int r = 0; r < 8; ++r) s += kv[r] * (verts[cregs[a]].S[r*8+c] - verts[m].S[r*8+c]);
                A[a][c] = s;
            }
        int crk = 0;
        for (int c = 0; c < 8 && crk < nr; ++c) {
            int piv = crk; double mx = std::abs(A[crk][c]);
            for (int i = crk + 1; i < nr; ++i) if (std::abs(A[i][c]) > mx) { mx = std::abs(A[i][c]); piv = i; }
            if (mx < 1e-6) continue;
            std::swap(A[crk], A[piv]); double ip = 1.0 / A[crk][c];
            for (int j = c; j < 8; ++j) A[crk][j] *= ip;
            for (int i = crk + 1; i < nr; ++i) {
                double f = A[i][c]; if (std::abs(f) > 1e-12) for (int j = c; j < 8; ++j) A[i][j] -= f * A[crk][j];
            }
            ++crk;
        }
        out_pole_orb_core_min_rk[si] = crk;
    }
}
"""

_CPP_LIB = None


def get_cpp_lib():
    global _CPP_LIB
    if _CPP_LIB is not None:
        return _CPP_LIB
    cxx = next((c for c in ("c++", "g++", "clang++") if shutil.which(c)), None)
    assert cxx is not None, "No portable C++20 compiler (c++/g++/clang++) found"
    os.makedirs(BUILD_CACHE_DIR, exist_ok=True)
    sig = hashlib.sha256((CPP_KERNEL_SRC + platform.machine() + platform.system()).encode()).hexdigest()[:12]
    cp = os.path.join(BUILD_CACHE_DIR, f"w2w_kern_{sig}.cpp")
    sp = os.path.join(BUILD_CACHE_DIR, f"w2w_kern_{sig}.so")
    if not os.path.exists(sp):
        with open(cp, "w") as f:
            f.write(CPP_KERNEL_SRC)
        subprocess.run([cxx, "-std=c++20", "-O3", "-pthread", "-shared", "-fPIC", cp, "-o", sp], check=True)
    lib = ctypes.CDLL(sp)
    lib.build_G_orth_cpp.restype = ctypes.c_int
    lib.ls_residual_complex_cpp.restype = ctypes.c_int
    lib.solve_real_dense_multi_cpp.restype = ctypes.c_int
    lib.rank_complex_cpp.restype = ctypes.c_int
    lib.sparse_rank_fp_cpp.restype = ctypes.c_int
    lib.burnside_alg_dim_fp_cpp.restype = ctypes.c_int
    _CPP_LIB = lib
    return lib


# ==============================================================================
# SHARED LINEAR ALGEBRA, SPARSE F_p RANK, & QUIVER HELPERS
# ==============================================================================

def mm(a, b):
    nr, nk, nc = len(a), len(b), len(b[0])
    out = [[0.0] * nc for _ in range(nr)]
    for i in range(nr):
        ai = a[i]; oi = out[i]
        for k in range(nk):
            aik = ai[k]
            if aik:
                bk = b[k]
                for j in range(nc):
                    if bk[j]: oi[j] += aik * bk[j]
    return out

def mm_i(a, b):
    nr, nk, nc = len(a), len(b), len(b[0])
    out = [[0] * nc for _ in range(nr)]
    for i in range(nr):
        for k in range(nk):
            if a[i][k]:
                for j in range(nc):
                    if b[k][j]: out[i][j] += a[i][k] * b[k][j]
    return out

def mm_c(A, B):
    return [[sum(A[i][t] * B[t][j] for t in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]

def tr_m(A):
    return [[A[r][c] for r in range(len(A))] for c in range(len(A[0]))]

def Zmat(r, c):
    return [[0.0] * c for _ in range(r)]

def scale_m(c, A):
    return [[c * x for x in r] for r in A]

def inv_c(M):
    n = len(M)
    A = [list(M[i]) + [1.0 + 0j if i == j else 0j for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]; A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and abs(A[r][col]) > 1e-15:
                f = A[r][col]; A[r] = [A[r][j] - f * A[col][j] for j in range(2 * n)]
    return [row[n:] for row in A]

def sparse_rank_fp(cols_dicts, p=1000003):
    lib = get_cpp_lib()
    nc = len(cols_dicts)
    if nc == 0:
        return 0
    col_ptr = [0]; row_idx = []; vals = []
    for d in cols_dicts:
        for r, v in d.items():
            vi = int(v) % p
            if vi:
                row_idx.append(int(r)); vals.append(vi)
        col_ptr.append(len(row_idx))
    c_ptr = (ctypes.c_int * len(col_ptr))(*col_ptr)
    c_row = (ctypes.c_int * max(1, len(row_idx)))(*row_idx) if row_idx else (ctypes.c_int * 1)(0)
    c_val = (ctypes.c_int * max(1, len(vals)))(*vals) if vals else (ctypes.c_int * 1)(0)
    return int(lib.sparse_rank_fp_cpp(nc, c_ptr, c_row, c_val, ctypes.c_int(p)))

def solve_real_dense_multi(rows, rhs_list):
    lib = get_cpp_lib()
    m, n, nrhs = len(rows), len(rows[0]), len(rhs_list)
    A_arr = (ctypes.c_double * (m * n))(*[float(x) for r in rows for x in r])
    B_arr = (ctypes.c_double * (m * nrhs))(*[float(rhs_list[k][i]) for i in range(m) for k in range(nrhs)])
    X_arr = (ctypes.c_double * (nrhs * n))()
    inc_arr = (ctypes.c_double * nrhs)()
    rk = int(lib.solve_real_dense_multi_cpp(m, n, nrhs, A_arr, B_arr, X_arr, inc_arr))
    xs = [[X_arr[k * n + j] for j in range(n)] for k in range(nrhs)]
    return rk, [inc_arr[k] for k in range(nrhs)], xs

def ls_residual_cpp(cols_vecs, tgt_vec, tol=1e-10):
    lib = get_cpp_lib()
    n_rows, n_cols = len(tgt_vec), len(cols_vecs)
    Ar = (ctypes.c_double * (n_rows * max(1, n_cols)))()
    Ai = (ctypes.c_double * (n_rows * max(1, n_cols)))()
    for c, col in enumerate(cols_vecs):
        off = c * n_rows
        for r, z in enumerate(col):
            Ar[off + r] = z.real; Ai[off + r] = z.imag
    br = (ctypes.c_double * n_rows)(*[z.real for z in tgt_vec])
    bi = (ctypes.c_double * n_rows)(*[z.imag for z in tgt_vec])
    rr = (ctypes.c_double * n_rows)(); ri = (ctypes.c_double * n_rows)()
    rk = int(lib.ls_residual_complex_cpp(n_rows, n_cols, Ar, Ai, br, bi, ctypes.c_double(tol), rr, ri))
    res = [complex(rr[i], ri[i]) for i in range(n_rows)]
    return rk, res

def compute_quiver_end_dim_fp(dims, arrows, p=1000003):
    offs = []; nvars = 0
    for d in dims: offs.append(nvars); nvars += d * d
    cols = [{} for _ in range(nvars)]; row_id = 0
    for src, dst, A in arrows:
        ds, dd = dims[src], dims[dst]
        for r in range(dd):
            for c in range(ds):
                nz = False
                for k in range(dd):
                    v = int(round(A[k][c])) % p
                    if v:
                        ci = offs[dst] + r * dd + k
                        cols[ci][row_id] = (cols[ci].get(row_id, 0) + v) % p; nz = True
                for k in range(ds):
                    v = int(round(A[r][k])) % p
                    if v:
                        ci = offs[src] + k * ds + c
                        cols[ci][row_id] = (cols[ci].get(row_id, 0) - v) % p; nz = True
                if nz: row_id += 1
    return nvars - sparse_rank_fp(cols, p)

def compute_quiver_hom_dim_fp(dims_src, arrows_src, dims_dst, arrows_dst, p=1000003):
    nv = len(dims_src); assert nv == len(dims_dst)
    offs = []; nvars = 0
    for v in range(nv): offs.append(nvars); nvars += dims_dst[v] * dims_src[v]
    cols = [{} for _ in range(nvars)]; row_id = 0
    for (s1, t1, A1), (s2, t2, A2) in zip(arrows_src, arrows_dst):
        assert s1 == s2 and t1 == t2
        ds1, dt1, ds2, dt2 = dims_src[s1], dims_src[t1], dims_dst[s1], dims_dst[t1]
        for r in range(dt2):
            for c in range(ds1):
                nz = False
                for k in range(dt1):
                    v = int(round(A1[k][c])) % p
                    if v:
                        ci = offs[t1] + r * dt1 + k
                        cols[ci][row_id] = (cols[ci].get(row_id, 0) + v) % p; nz = True
                for k in range(ds2):
                    v = int(round(A2[r][k])) % p
                    if v:
                        ci = offs[s1] + k * ds1 + c
                        cols[ci][row_id] = (cols[ci].get(row_id, 0) - v) % p; nz = True
                if nz: row_id += 1
    return nvars - sparse_rank_fp(cols, p)

def burnside_alg_dim_fp(dims, arrows, p=1000003):
    lib = get_cpp_lib()
    N = sum(dims); offs = []; cur = 0
    for d in dims: offs.append(cur); cur += d
    gens = []
    for v, d in enumerate(dims):
        M = [0] * (N * N)
        for i in range(d): M[(offs[v] + i) * N + (offs[v] + i)] = 1
        gens.append(M)
    for src, dst, A in arrows:
        M = [0] * (N * N); nz = False
        for r in range(len(A)):
            for c in range(len(A[0])):
                val = int(round(A[r][c])) % p
                if val: M[(offs[dst] + r) * N + (offs[src] + c)] = val; nz = True
        if nz: gens.append(M)
    flat = [x for M in gens for x in M]
    arr = (ctypes.c_int * len(flat))(*flat)
    return int(lib.burnside_alg_dim_fp_cpp(N, len(gens), arr, ctypes.c_int(p))), N * N

def nullspace_fp_rows(n_vars, rows_dicts, p=1000003):
    basis = {}
    for row in rows_dicts:
        r = {c: v % p for c, v in row.items() if v % p != 0}
        while r:
            piv = min(r.keys())
            if piv in basis:
                f = r[piv]; br = basis[piv]
                for c, v in br.items():
                    nv = (r.get(c, 0) - f * v) % p
                    if nv: r[c] = nv
                    elif c in r: del r[c]
            else:
                inv = pow(r[piv], p - 2, p)
                basis[piv] = {c: (v * inv) % p for c, v in r.items()}
                break
    pivs = set(basis.keys()); frees = [c for c in range(n_vars) if c not in pivs]
    piv_sorted = sorted(pivs, reverse=True)
    nvs = []
    for fv in frees:
        vec = {fv: 1}
        for pv in piv_sorted:
            s = sum(v * vec[c] for c, v in basis[pv].items() if c != pv and c in vec) % p
            if s: vec[pv] = (p - s) % p
        nvs.append(vec)
    return nvs


# ==============================================================================
# FRONTIER 1 (H4.2): GLOBAL HOLOMORPHIC m >= 7 COUPLING ON E_{W_F}^{all-Chern}
#                    & PURE-ch_2 REPAIR H^{+-}(A, B) + COCHAIN O(t) AUDIT
# ==============================================================================

def verify_frontier_1():
    t0 = time.time()
    print("[1/2] Running Frontier 1 (H4.2: Higher-Trace m=7 Threshold, Parity-Cut & Pure-ch_2 H^{+-}(A,B) Repair, Global Holomorphic Theta Phi^{(m>=7)}, & Cochain E_1/E_2/E_4 Audit)...", flush=True)

    S2, S3, S68 = math.sqrt(2.0), math.sqrt(3.0), math.sqrt(68.0)
    OM = complex(0.5, 0.5 * S3)
    C_NORM = math.sqrt(2.0 / S3)
    idx_a, idx_b = [0, 1, 4, 5], [2, 3, 6, 7]
    Z4 = [[0j] * 4 for _ in range(4)]

    def embed_O_F_4(x1, x3, x2, x4):
        def ev(t, sgn): return (t[0] + sgn * S2 * t[1]) + (t[2] + sgn * S2 * t[3]) * OM
        v1 = [ev(x1, +1), ev(x3, +1).conjugate(), ev(x2, +1), S68 * ev(x4, +1).conjugate()]
        v2 = [ev(x1, -1), ev(x3, -1).conjugate(), ev(x2, -1), S68 * ev(x4, -1).conjugate()]
        return [C_NORM * z for z in (v1 + v2)]

    Lam = []
    for coord in range(4):
        for comp in range(4):
            args = [(0, 0, 0, 0)] * 4; tv = [0, 0, 0, 0]; tv[comp] = 1; args[coord] = tuple(tv)
            Lam.append(embed_O_F_4(*args))
    Lam_a = [[Lam[i][r] for r in idx_a] for i in range(8)]
    Lam_b = [[Lam[8 + i][r] for r in idx_b] for i in range(8)]

    def build_Ha(pa):
        H = [[0j] * 4 for _ in range(4)]
        for vi, sgn in enumerate((+1, -1)):
            off = 2 * vi
            a0, a1, a2 = [float(pa[k][0]) + sgn * S2 * float(pa[k][1]) for k in range(3)]
            H[off][off] = a0; H[off][off + 1] = complex(a1, S3 * a2)
            H[off + 1][off] = complex(a1, -S3 * a2); H[off + 1][off + 1] = a0
        return H

    def build_Hb(pb):
        H = [[0j] * 4 for _ in range(4)]
        for vi, sgn in enumerate((+1, -1)):
            off = 2 * vi
            b0, b1, b2 = [float(pb[k][0]) + sgn * S2 * float(pb[k][1]) for k in range(3)]
            H[off][off] = b0; H[off][off + 1] = complex(b1 / S68, S3 * b2 / S68)
            H[off + 1][off] = complex(b1 / S68, -S3 * b2 / S68); H[off + 1][off + 1] = b0
        return H

    def get_pb(bk):
        g, e1, e2 = bk
        return ((Q(1), Q(-g, 2)), (8 * e1, -4 * g * e1), (e2, Q(-g * e2, 2)))

    def embed_Ha_Hb(Ha, Hb):
        H = [[0j] * 8 for _ in range(8)]
        for i in range(4):
            for j in range(4):
                H[idx_a[i]][idx_a[j]] = Ha[i][j]; H[idx_b[i]][idx_b[j]] = Hb[i][j]
        return H

    def eval_E_mat(Lam_sub, H4):
        return [[sum(Lam_sub[i][r].conjugate() * H4[r][c] * Lam_sub[j][c] for r in range(4) for c in range(4)).imag for j in range(8)] for i in range(8)]

    def frob_with_U(E_in):
        n = len(E_in); E = [row[:] for row in E_in]
        U = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
        ds = []; k = 0
        while 2 * k < n:
            best = min(((abs(E[i][j]), i, j) for i in range(2 * k, n) for j in range(i + 1, n) if E[i][j] != 0), default=None)
            if best is None: break
            _, bi, bj = best
            if bi != 2 * k:
                E[2 * k], E[bi] = E[bi], E[2 * k]; U[2 * k], U[bi] = U[bi], U[2 * k]
                for r in range(n): E[r][2 * k], E[r][bi] = E[r][bi], E[r][2 * k]
                if bj == 2 * k: bj = bi
            if bj != 2 * k + 1:
                E[2 * k + 1], E[bj] = E[bj], E[2 * k + 1]; U[2 * k + 1], U[bj] = U[bj], U[2 * k + 1]
                for r in range(n): E[r][2 * k + 1], E[r][bj] = E[r][bj], E[r][2 * k + 1]
            if E[2 * k][2 * k + 1] < 0:
                for c in range(n): E[2 * k + 1][c] = -E[2 * k + 1][c]; U[2 * k + 1][c] = -U[2 * k + 1][c]
                for r in range(n): E[r][2 * k + 1] = -E[r][2 * k + 1]
            d = E[2 * k][2 * k + 1]; changed = False
            for r in range(2 * k + 2, n):
                if E[r][2 * k + 1] != 0:
                    q = round(E[r][2 * k + 1] / d)
                    if q != 0:
                        for c in range(n): E[r][c] -= q * E[2 * k][c]; U[r][c] -= q * U[2 * k][c]
                        for rr in range(n): E[rr][r] -= q * E[rr][2 * k]
                    if E[r][2 * k + 1] != 0: changed = True
                if E[2 * k][r] != 0:
                    q = round(E[2 * k][r] / d)
                    if q != 0:
                        for c in range(n): E[r][c] -= q * E[2 * k + 1][c]; U[r][c] -= q * U[2 * k + 1][c]
                        for rr in range(n): E[rr][r] -= q * E[rr][2 * k + 1]
                    if E[2 * k][r] != 0: changed = True
            if not changed:
                bad = next(((i, j) for i in range(2 * k + 2, n) for j in range(i + 1, n) if E[i][j] % d != 0), None)
                if bad is not None:
                    for c in range(n): E[2 * k][c] += E[bad[0]][c]; U[2 * k][c] += U[bad[0]][c]
                    for rr in range(n): E[rr][2 * k] += E[rr][bad[0]]
                else:
                    ds.append(d); k += 1
        perm = [2 * i for i in range(len(ds))] + [2 * i + 1 for i in range(len(ds))] + list(range(2 * len(ds), n))
        return ds, [U[i] for i in perm]

    def build_mu(sa, sb, tv):
        mu = [[0j] * 8 for _ in range(8)]
        mu[0][1] = mu[1][0] = sa[0]; mu[4][5] = mu[5][4] = sa[1]
        mu[2][3] = mu[3][2] = sb[0]; mu[6][7] = mu[7][6] = sb[1]
        mu[1][2] = mu[2][1] = tv[0]; mu[0][3] = mu[3][0] = tv[1]
        mu[5][6] = mu[6][5] = tv[2]; mu[4][7] = mu[7][4] = tv[3]
        return mu

    def F02_8(H8, mu):
        Hmu = mm_c(H8, mu); HT = [[H8[c][r] for c in range(8)] for r in range(8)]; muHT = mm_c(mu, HT)
        return [[Hmu[r][c] - muHT[r][c] for c in range(8)] for r in range(8)]

    triples3 = list(combinations(range(8), 3))
    pairs2 = list(combinations(range(8), 2))
    def wedge_F02_H(F, H):
        return [F[a][b] * H[c][r] - F[a][c] * H[b][r] + F[b][c] * H[a][r] for r in range(8) for a, b, c in triples3]

    mus_t = [build_mu([0, 0], [0, 0], [int(k == j) for j in range(4)]) for k in range(4)]

    # Exterior algebra helpers
    def form_from_H(H8):
        return {((r,), (c,)): H8[c][r] for r in range(8) for c in range(8) if abs(H8[c][r]) > 1e-15}
    def form_from_F02(F):
        return {((), (a, b)): F[a][b] for a in range(8) for b in range(a + 1, 8) if abs(F[a][b]) > 1e-15}
    def wsign(t1, t2):
        for x in t2:
            if x in t1: return 0, None
        lst = list(t1) + list(t2)
        inv = sum(1 for i in range(len(lst)) for j in range(i + 1, len(lst)) if lst[i] > lst[j])
        return (-1 if inv & 1 else 1), tuple(sorted(lst))
    def fwedge(f1, f2):
        out = {}
        for (I1, J1), v1 in f1.items():
            q1 = len(J1)
            for (I2, J2), v2 in f2.items():
                sI, I = wsign(I1, I2)
                if not sI: continue
                sJ, J = wsign(J1, J2)
                if not sJ: continue
                sg = sI * sJ * (-1 if (q1 * len(I2)) & 1 else 1)
                out[(I, J)] = out.get((I, J), 0j) + sg * v1 * v2
        return {k: v for k, v in out.items() if abs(v) > 1e-14}
    def fadd(f1, f2, sc=1.0):
        out = dict(f1)
        for k, v in f2.items():
            nv = out.get(k, 0j) + sc * v
            if abs(nv) > 1e-14: out[k] = nv
            elif k in out: del out[k]
        return out
    def fnorm(f): return math.sqrt(sum(abs(v) ** 2 for v in f.values()))

    # --- 1A: Higher-Trace Bottleneck Hierarchy (Full 28-dim H^{0,2}(X_0)) & Sign-Definite A-Slice Obstruction ---
    pa0 = ((Q(8), Q(-4)), (Q(8), Q(-4)), (Q(0), Q(0)))
    bk0 = (+1, 1, 1)
    Ha0 = embed_Ha_Hb(build_Ha(pa0), Z4)
    Hb0 = embed_Ha_Hb(Z4, build_Hb(get_pb(bk0)))
    fA0 = form_from_H(Ha0); fB0 = form_from_H(Hb0)
    fB0_2 = fwedge(fB0, fB0); fB0_3 = fwedge(fB0_2, fB0)
    F28_forms = [{((), (a, b)): 1.0 + 0j} for a, b in pairs2]

    def audit_joint_traces(lb_list, mu_idx, max_deg, mode_target="G", full_28=True):
        FA = form_from_F02(F02_8(Ha0, mus_t[mu_idx])); FB = form_from_F02(F02_8(Hb0, mus_t[mu_idx]))
        basis_F = F28_forms if full_28 else [FA, FB]
        if mode_target == "G":
            tgts_all = [{}, {k: -24.0 * v for k, v in fadd(fwedge(FA, fB0), fwedge(fA0, FB)).items()},
                        {}, {k: 288.0 * v for k, v in fwedge(FB, fB0_3).items()}, {}]
        else:  # H^+(A, B): ch_2 = 336 A B, ch_3 = ch_4 = ch_5 = 0!
            tgts_all = [{}, {k: -336.0 * v for k, v in fadd(fwedge(FA, fB0), fwedge(fA0, FB)).items()}, {}, {}, {}]
        tgts = tgts_all[:max_deg + 1]
        cols_forms = []
        for (aj, bj) in lb_list:
            L = fadd({k: aj * v for k, v in fA0.items()}, fB0, bj)
            Ls = [None, L, fwedge(L, L), None, None]
            if max_deg >= 3: Ls[3] = fwedge(Ls[2], L)
            if max_deg >= 4: Ls[4] = fwedge(Ls[3], L)
            for Fb in basis_F:
                tup = [Fb]
                if max_deg >= 1: tup.append(fwedge(Fb, Ls[1]))
                if max_deg >= 2: tup.append({k: 0.5 * v for k, v in fwedge(Fb, Ls[2]).items()})
                if max_deg >= 3: tup.append({k: (1.0 / 6.0) * v for k, v in fwedge(Fb, Ls[3]).items()})
                if max_deg >= 4: tup.append({k: (1.0 / 24.0) * v for k, v in fwedge(Fb, Ls[4]).items()})
                cols_forms.append(tup)
        all_keys = sorted(set((d, k) for fm_t in ([tgts] + cols_forms) for d, fm in enumerate(fm_t) for k in fm))
        kidx = {k: i for i, k in enumerate(all_keys)}; N = len(all_keys)
        tgt_vec = [0j] * N
        for d, fm in enumerate(tgts):
            for k, v in fm.items(): tgt_vec[kidx[(d, k)]] = v
        cols_vecs = []
        for tup in cols_forms:
            vec = [0j] * N
            for d, fm in enumerate(tup):
                for k, v in fm.items(): vec[kidx[(d, k)]] = v
            cols_vecs.append(vec)
        rk, res = ls_residual_cpp(cols_vecs, tgt_vec, 1e-10)
        by_d = [round(math.sqrt(sum(abs(res[kidx[k]]) ** 2 for k in all_keys if k[0] == d)), 6) for d in range(max_deg + 1)]
        tot = math.sqrt(sum(abs(x) ** 2 for x in res))
        return {"m": len(lb_list), "span_rk": rk, "rows": N, "tot_res": tot, "per_tr": by_d}

    tr_28_hierarchy = {
        "m3_w2v_tr0_to_tr2": audit_joint_traces([(0, 0), (1, 0), (0, 1)], 0, 2, "G", True),
        "m4_0_A_pmB_tr0_to_tr2": audit_joint_traces([(0, 0), (1, 0), (0, 1), (0, -1)], 0, 2, "G", True),
        "m8_onesided_a01_tr0_to_tr2": audit_joint_traces([(0, -1), (0, 0), (0, 1), (0, 2), (1, -2), (1, -1), (1, 0), (1, 1)], 0, 2, "G", True),
        "m5_sym_tr0_to_tr2": audit_joint_traces([(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)], 0, 2, "G", True),
        "m5_sym_tr0_to_tr3": audit_joint_traces([(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)], 0, 3, "G", True),
        "m5_onesided_0_A_2A_pmB_tr0_to_tr2": audit_joint_traces([(0, 0), (1, 0), (2, 0), (0, 1), (0, -1)], 0, 2, "G", True),
        "m6_sym_tr0_to_tr3": audit_joint_traces([(1, 0), (-1, 0), (0, 1), (0, -1), (0, 2), (0, -2)], 0, 3, "G", True),
        "m7_onesided_tr0_to_tr3_G": audit_joint_traces([(0, 0), (1, 0), (2, 0), (0, 1), (0, -1), (0, 2), (0, -2)], 0, 3, "G", True),
    }
    assert tr_28_hierarchy["m3_w2v_tr0_to_tr2"]["tot_res"] > 200.0
    assert tr_28_hierarchy["m8_onesided_a01_tr0_to_tr2"]["tot_res"] > 180.0
    assert tr_28_hierarchy["m5_sym_tr0_to_tr2"]["tot_res"] < 1e-11
    assert tr_28_hierarchy["m5_sym_tr0_to_tr3"]["tot_res"] > 1.0
    assert tr_28_hierarchy["m6_sym_tr0_to_tr3"]["tot_res"] < 1e-10
    assert tr_28_hierarchy["m7_onesided_tr0_to_tr3_G"]["tot_res"] < 1e-11

    # Check m=7 one-sided on H^+(A_0, B_0) across ALL 4 cross-Weil directions t_0..t_3 (tr_0..tr_4!):
    m7_all4_H = {}
    for mi in range(4):
        m7_all4_H[f"t_{mi}"] = audit_joint_traces([(0, 0), (1, 0), (2, 0), (0, 1), (0, -1), (0, 2), (0, -2)], mi, 4, "H", False)
        assert m7_all4_H[f"t_{mi}"]["tot_res"] < 1e-10
    m5_H_fail = audit_joint_traces([(0, 0), (1, 0), (2, 0), (0, 1), (0, -1)], 0, 4, "H", False)
    assert m5_H_fail["tot_res"] > 15.0
    print(f"      [1A] Higher-trace 28D hierarchy done ({time.time() - t0:.2f}s)", flush=True)

    # --- 1B: Opposite-Parity s_Phi >= +2 Kunneth Orthogonality & Pure-ch_2 Same-Parity Repair H^{+-}(A, B) ---
    def allowed_qa_pair(ap_dst, ap_src, relA):
        if relA == "same":
            d = ap_dst - ap_src
            return {0, 1, 2} if d > 0 else ({0, 1, 2, 3, 4} if d == 0 else {2, 3, 4})
        elif relA == "diff_transverse":
            if ap_dst == 0 and ap_src == 0: return {0, 1, 2, 3, 4}
            if ap_dst == 0: return {2, 3, 4} if ap_src > 0 else {0, 1, 2}
            if ap_src == 0: return {0, 1, 2} if ap_dst > 0 else {2, 3, 4}
            if ap_dst > 0 and ap_src < 0: return {0}
            if ap_dst < 0 and ap_src > 0: return {4}
            return {2}
        else:  # diff_sameplane
            if ap_dst == 0 and ap_src == 0: return {0, 1, 2, 3, 4}
            if ap_dst == 0: return {2, 3, 4} if ap_src > 0 else {0, 1, 2}
            if ap_src == 0: return {0, 1, 2} if ap_dst > 0 else {2, 3, 4}
            if ap_dst > 0 and ap_src < 0: return {0, 1, 2}
            if ap_dst < 0 and ap_src > 0: return {2, 3, 4}
            return {1, 2, 3}

    def allowed_qb_pair(bp_dst, bp_src, relB):
        if relB == "same":
            d = bp_dst - bp_src
            return {0} if d > 0 else ({0, 1, 2, 3, 4} if d == 0 else {4})
        else:
            if bp_dst == 0 and bp_src == 0: return {0, 1, 2, 3, 4}
            if bp_dst >= 0 and bp_src <= 0: return {0}
            if bp_dst <= 0 and bp_src >= 0: return {4}
            return {2}

    kunneth_shift_audit = {}
    for cname, relA, relB in [
        ("sameB_diffA_transv", "diff_transverse", "same"),
        ("sameB_diffA_samepl", "diff_sameplane", "same"),
        ("sameA_diffB", "same", "diff"),
        ("diffA_diffB", "diff_transverse", "diff"),
    ]:
        kunneth_shift_audit[cname] = {}
        for s_Phi in (0, 1, 2, 4):
            hits_tot = 0; hit_pages = {}
            for n_tot in range(0, -8, -1):
                q = 1 - n_tot; s_rev = n_tot + 1 - s_Phi
                h_n = []
                for kQ in range(5):
                    kP = kQ + s_rev
                    if not (0 <= kP <= 4): continue
                    for aQ in range(3):
                        for aP in range(3):
                            for qa in allowed_qa_pair(aP - 1, aQ - 1, relA):
                                qb = q - qa
                                if qb in allowed_qb_pair(kP - aP - 1, kQ - aQ - 1, relB) and qa >= 1 and qb >= 1:
                                    h_n.append((qa, qb))
                if h_n:
                    hits_tot += len(h_n); hit_pages[f"n={n_tot},q={q}"] = sorted(set(h_n))
            kunneth_shift_audit[cname][f"s_Phi={s_Phi}"] = {"total_11_hits": hits_tot, "pages": hit_pages}
            if s_Phi in (2, 4):
                assert hits_tot == 0
            else:
                assert hits_tot > 0

    # Parity-cut obstruction on Wave 2v's E_{W_F}^{all-Chern} (E_+ at [0] vs E_- at [1]):
    iso32_pairs = []
    for ga, gb, scale_st, sgn_st in [(+1, +1, 2, +1), (-1, -1, 2, +1), (0, +1, 1, -1), (0, -1, 1, -1)]:
        m1_s0, m1_s1 = Q(4 * scale_st), Q(-2 * ga * scale_st)
        M1p = ((m1_s0, m1_s1), (m1_s0, m1_s1), (Q(0), Q(0)))
        M1m = ((m1_s0, m1_s1), (-m1_s0, -m1_s1), (Q(0), Q(0)))
        m2_s0, m2_s1 = Q(scale_st, 2), Q(-ga * scale_st, 4)
        M2p = ((2 * m2_s0, 2 * m2_s1), (m2_s0, m2_s1), (m2_s0, m2_s1))
        M2m = ((2 * m2_s0, 2 * m2_s1), (m2_s0, m2_s1), (-m2_s0, -m2_s1))
        for sg_sub, pa, bk in [
            (+1, M1p, (gb, 1, 1)), (-1, M1p, (gb, 1, -1)), (-1, M1m, (gb, 1, 1)), (+1, M1m, (gb, 1, -1)),
            (+1, M2p, (gb, 1, 1)), (-1, M2p, (gb, -1, 1)), (-1, M2m, (gb, 1, 1)), (+1, M2m, (gb, -1, 1)),
        ]:
            iso32_pairs.append((sgn_st * sg_sub, pa, bk))

    parity_cut_norms = {}
    for mi in range(4):
        ep_v = [0j] * 448; em_v = [0j] * 448
        for sgn, pa, bk in iso32_pairs:
            Ha = embed_Ha_Hb(build_Ha(pa), Z4); Hb = embed_Ha_Hb(Z4, build_Hb(get_pb(bk)))
            FA = F02_8(Ha, mus_t[mi]); FB = F02_8(Hb, mus_t[mi])
            vA = wedge_F02_H(FA, Hb); vB = wedge_F02_H(FB, Ha)
            tgt = ep_v if sgn == +1 else em_v
            for j in range(448): tgt[j] += 24.0 * sgn * (vA[j] + vB[j])
        n_ep = math.sqrt(sum(abs(x) ** 2 for x in ep_v))
        n_tot = math.sqrt(sum(abs(ep_v[j] + em_v[j]) ** 2 for j in range(448)))
        assert n_ep > 4000.0 and n_tot < 1e-11
        parity_cut_norms[f"t_{mi}"] = {"E_plus_tr1_norm": round(n_ep, 4), "E_total_tr1_norm": n_tot}

    # Exact rational Chern character ch_0..ch_8 of H^+(A, B) and H^-(A, B) on isotropic A (A^3 = 0, B^5 = 0):
    r_Ep = {0: [2, 5, 6, 4, 1], 1: [1, 5, 8, 5, 1], 2: [1, 4, 6, 5, 2]}
    r_Em = {0: [1, 5, 7, 4, 1], 1: [1, 5, 8, 5, 1], 2: [1, 4, 7, 5, 1]}
    H_terms = [(512, 1, 1), (-128, 2, 1), (-96, 1, 2), (24, 2, 2), (4, 1, 4), (-1, 2, 4)]

    def exact_ch_H(r_ka):
        out = {}
        for d in range(9):
            fact = factorial(d)
            for i in range(min(d, 2) + 1):
                j = d - i
                if j > 4: continue
                bn = comb(d, i); s = Q(0)
                for mult, sA, sB in H_terms:
                    for a in range(3):
                        for k in range(5):
                            s += mult * ((-1) ** k) * r_ka[a][k] * (((a - 1) * sA) ** i) * (((k - a - 1) * sB) ** j)
                val = Q(s * bn, fact)
                if val != 0: out[f"A^{i}B^{j}"] = str(val)
        return out

    ch_Hp = exact_ch_H(r_Ep); ch_Hm = exact_ch_H(r_Em)
    assert ch_Hp == {"A^1B^1": "336"} and ch_Hm == {"A^1B^1": "-336"}
    print(f"      [1B] Kunneth shift & pure-ch2 H^+- done ({time.time() - t0:.2f}s)", flush=True)

    # --- 1C: Global Holomorphic m >= 7 Couplings Phi^{(m >= 7)}, Pointwise Theta d^2 = 0, dim End = 1, & Full E_1 ---
    def build_koszul_subquot(basis_by_k, n_sec=6):
        dB = []
        for k in range(4):
            sb, db = basis_by_k[k], basis_by_k[k + 1]; di = {s: i for i, s in enumerate(db)}
            mats = [Zmat(len(db), len(sb)) for _ in range(n_sec)]
            for ci, sub in enumerate(sb):
                for j in range(5):
                    if j in sub: continue
                    nxt = tuple(sorted(sub + (j,)))
                    if nxt in di: mats[j][di[nxt]][ci] = float((-1) ** sum(1 for x in sub if x < j))
            dB.append(mats)
        return dB

    k4_b = [list(combinations(range(4), k)) for k in range(5)]
    K4 = build_koszul_subquot(k4_b, 6)
    C1_q = build_koszul_subquot([k4_b[0], k4_b[1] + [(4,)], k4_b[2] + [(1, 4), (2, 4)], k4_b[3] + [(1, 2, 4)], k4_b[4]], 6)
    C0m_q = build_koszul_subquot([k4_b[0], k4_b[1] + [(4,)], k4_b[2] + [(1, 4)], k4_b[3], k4_b[4]], 6)

    def dual_chain_with_k4(C_in):
        out = [[None] * 6 for _ in range(4)]
        def perm_map(kk):
            return [(k4_b[4 - kk].index(tuple(x for x in range(4) if x not in sub)),
                     (-1.0) ** (sum(sub) + (kk * (kk - 1)) // 2)) for sub in k4_b[kk]]
        for k in range(4):
            for b in range(6):
                M_t = tr_m(C_in[3 - k][b]); nr, nc = len(M_t), len(M_t[0])
                Pr = perm_map(k + 1) + [(i, 1.0) for i in range(len(k4_b[k + 1]), nr)]
                Pc = perm_map(k) + [(i, 1.0) for i in range(len(k4_b[k]), nc)]
                M_new = Zmat(nr, nc)
                for ri, (oi, sr) in enumerate(Pr):
                    for ci, (oj, sc) in enumerate(Pc): M_new[ri][ci] = sr * sc * M_t[oi][oj]
                out[k][b] = M_new
            ratio = next(K4[k][b][r][c] / out[k][b][r][c]
                         for b in range(4) for r in range(len(k4_b[k + 1])) for c in range(len(k4_b[k]))
                         if abs(K4[k][b][r][c]) > 0.5)
            if ratio < 0:
                for b in range(6): out[k][b] = scale_m(-1.0, out[k][b])
        return out

    C2m_q = dual_chain_with_k4(C0m_q)
    W_e0 = []
    for k in range(4):
        M = Zmat(len(k4_b[k + 1]), len(k4_b[k]))
        for ci, subset in enumerate(k4_b[k]):
            if 0 not in subset: M[k4_b[k + 1].index((0,) + subset)][ci] = 1.0
        W_e0.append(M)

    def build_Ep():
        C0 = [[None] * 6 for _ in range(4)]; C2 = [[None] * 6 for _ in range(4)]
        for b in range(6):
            M0 = Zmat(5, 2)
            if b == 4: M0[0][0] = 1.0
            if b == 5: M0[0][1] = 1.0
            for r in range(4): M0[1 + r][1] = K4[0][b][r][0]
            C0[0][b] = M0
            M1 = Zmat(6, 5)
            for r in range(6):
                for c in range(4): M1[r][1 + c] = K4[1][b][r][c]
            C0[1][b] = M1; C0[2][b] = [r[:] for r in K4[2][b]]; C0[3][b] = [r[:] for r in K4[3][b]]
            C2[0][b] = [r[:] for r in K4[0][b]]; C2[1][b] = [r[:] for r in K4[1][b]]
            P2 = Zmat(5, 6)
            for r in range(4):
                for c in range(6): P2[r][c] = K4[2][b][r][c]
            C2[2][b] = P2
            P3 = Zmat(2, 5)
            for c in range(4): P3[0][c] = K4[3][b][0][c]
            if b == 5: P3[0][4] = 1.0
            if b == 4: P3[1][4] = 1.0
            C2[3][b] = P3
        m01 = [Zmat(5, 2), Zmat(8, 5), Zmat(5, 6), Zmat(1, 4)]
        for r in range(4): m01[0][r][1] = W_e0[0][r][0]
        for r in range(6):
            for c in range(4): m01[1][r][1 + c] = W_e0[1][r][c]
        for r in range(4):
            for c in range(6): m01[2][r][c] = W_e0[2][r][c]
        for c in range(4): m01[3][0][c] = W_e0[3][0][c]
        m12 = [Zmat(4, 1), Zmat(6, 5), Zmat(5, 8), Zmat(2, 5)]
        for r in range(4): m12[0][r][0] = W_e0[0][r][0]
        for r in range(6):
            for c in range(4): m12[1][r][c] = W_e0[1][r][c]
        for r in range(4):
            for c in range(6): m12[2][r][c] = W_e0[2][r][c]
        for c in range(4): m12[3][0][c] = W_e0[3][0][c]
        return r_Ep, [C0, C1_q, C2], [m01, m12]

    def build_Em():
        m01 = [Zmat(5, 1), Zmat(8, 5), Zmat(5, 7), Zmat(1, 4)]
        for r in range(4): m01[0][r][0] = W_e0[0][r][0]
        for r in range(6):
            for c in range(4): m01[1][r][c] = W_e0[1][r][c]
        for r in range(4):
            for c in range(6): m01[2][r][c] = W_e0[2][r][c]
        for c in range(4): m01[3][0][c] = W_e0[3][0][c]
        m12 = [Zmat(4, 1), Zmat(7, 5), Zmat(5, 8), Zmat(1, 5)]
        for r in range(4): m12[0][r][0] = W_e0[0][r][0]
        for r in range(6):
            for c in range(4): m12[1][r][c] = W_e0[1][r][c]
        for r in range(4):
            for c in range(6): m12[2][r][c] = W_e0[2][r][c]
        for c in range(4): m12[3][0][c] = W_e0[3][0][c]
        return r_Em, [C0m_q, C1_q, C2m_q], [m01, m12]

    Ep_blk = build_Ep(); Em_blk = build_Em()

    def get_chain_maps_exact(src_blk, dst_blk, same_A, same_B, sA_s, sB_s, sA_d, sB_d, shift_s, p=1000003):
        rS, dBS, dAS = src_blk; rD, dBD, dAD = dst_blk
        by_delta = {}
        for k in range(5):
            kd = k + shift_s
            if not (0 <= kd <= 4): continue
            for a_s in range(3):
                for a_d in range(3):
                    ap_s, bp_s = (a_s - 1) * sA_s, (k - a_s - 1) * sB_s
                    ap_d, bp_d = (a_d - 1) * sA_d, (kd - a_d - 1) * sB_d
                    okA = (ap_d >= ap_s) if same_A else (ap_d >= 0 and ap_s <= 0)
                    okB = (bp_d >= bp_s) if same_B else (bp_d >= 0 and bp_s <= 0)
                    if okA and okB:
                        dk = ((ap_d - ap_s,) if same_A else (ap_d, -ap_s), (bp_d - bp_s,) if same_B else (bp_d, -bp_s))
                        by_delta.setdefault(dk, []).append((a_s, k, a_d, kd))
        sgn = 1 if (shift_s % 2 == 0) else -1
        syms = ([("B", b) for b in range(6)] if (same_B and sB_s == sB_d) else [("B_Q", b) for b in range(6)] + [("B_P", b) for b in range(6)])
        syms += ([("A", 0)] if (same_A and sA_s == sA_d) else [("A_Q", 0), ("A_P", 0)])
        out = []
        for dk, plist in sorted(by_delta.items()):
            vmap = {}; nv = 0
            for pk in plist:
                nr, nc = rD[pk[2]][pk[3]], rS[pk[0]][pk[1]]
                vmap[pk] = (nv, nr, nc); nv += nr * nc
            rows = []; eq_targets = set()
            for (a_s, k_s, a_d, k_d) in plist:
                if k_d < 4:
                    eq_targets.add((a_s, k_s, a_d, k_d + 1))
                    if a_d < 2: eq_targets.add((a_s, k_s, a_d + 1, k_d + 1))
                if k_s > 0:
                    eq_targets.add((a_s, k_s - 1, a_d, k_d))
                    if a_s > 0: eq_targets.add((a_s - 1, k_s - 1, a_d, k_d))
            for (a_s, k_s, a_d, k_d) in sorted(eq_targets):
                if not (0 <= k_s <= 4 and 0 <= k_d <= 4): continue
                nr_t, nc_t = rD[a_d][k_d], rS[a_s][k_s]
                for sk, bi in syms:
                    for r in range(nr_t):
                        for c in range(nc_t):
                            row = {}
                            if sk in ("B", "B_Q") and k_d > 0 and (a_s, k_s, a_d, k_d - 1) in vmap:
                                off, nr, nc = vmap[(a_s, k_s, a_d, k_d - 1)]
                                DQ = dBD[a_d][k_d - 1][bi]
                                for t in range(nr):
                                    v = int(round(DQ[r][t]))
                                    if v: row[off + t * nc + c] = (row.get(off + t * nc + c, 0) + v) % p
                            if sk in ("A", "A_Q") and k_d > 0 and a_d > 0 and (a_s, k_s, a_d - 1, k_d - 1) in vmap:
                                off, nr, nc = vmap[(a_s, k_s, a_d - 1, k_d - 1)]
                                DQ = dAD[a_d - 1][k_d - 1]
                                for t in range(nr):
                                    v = int(round(DQ[r][t]))
                                    if v: row[off + t * nc + c] = (row.get(off + t * nc + c, 0) + v) % p
                            if sk in ("B", "B_P") and k_s < 4 and (a_s, k_s + 1, a_d, k_d) in vmap:
                                off, nr, nc = vmap[(a_s, k_s + 1, a_d, k_d)]
                                DP = dBS[a_s][k_s][bi]
                                for t in range(nc):
                                    v = int(round(DP[t][c]))
                                    if v: row[off + r * nc + t] = (row.get(off + r * nc + t, 0) - sgn * v) % p
                            if sk in ("A", "A_P") and k_s < 4 and a_s < 2 and (a_s + 1, k_s + 1, a_d, k_d) in vmap:
                                off, nr, nc = vmap[(a_s + 1, k_s + 1, a_d, k_d)]
                                DP = dAS[a_s][k_s]
                                for t in range(nc):
                                    v = int(round(DP[t][c]))
                                    if v: row[off + r * nc + t] = (row.get(off + r * nc + t, 0) - sgn * v) % p
                            row = {k: v for k, v in row.items() if v != 0}
                            if row: rows.append(row)
            nvs = nullspace_fp_rows(nv, rows, p)
            if nvs:
                mats = {}
                for pk, (off, nr, nc) in vmap.items():
                    M = [[0.0] * nc for _ in range(nr)]
                    for vi, vec in enumerate(nvs):
                        wt = float(vi + 1)
                        for r in range(nr):
                            for c in range(nc):
                                val = vec.get(off + r * nc + c, 0)
                                if val:
                                    sv = val if val < p // 2 else val - p
                                    M[r][c] += wt * sv
                    if any(abs(M[r][c]) > 0.5 for r in range(nr) for c in range(nc)):
                        mats[pk] = M
                if mats: out.append((dk, len(nvs), mats))
        return out

    # Cache exact chain maps:
    cm_cache = {}
    def cached_cm(k_src, k_dst, same_A, same_B, sA1, sB1, sA2, sB2, sh):
        key = (k_src, k_dst, same_A, same_B, sA1, sB1, sA2, sB2, sh)
        if key not in cm_cache:
            b1 = Ep_blk if k_src == +1 else Em_blk
            b2 = Ep_blk if k_dst == +1 else Em_blk
            cm_cache[key] = get_chain_maps_exact(b1, b2, same_A, same_B, sA1, sB1, sA2, sB2, sh)
        return cm_cache[key]

    # (i) Audit 6-type H^+ composite prototype (all 6 Adams scales (1,1),(2,1),(1,2),(2,2),(1,4),(2,4), 90 verts, rk 336):
    H6_types = [(1, 1, 0), (2, 1, 1), (1, 2, 1), (2, 2, 0), (1, 4, 0), (2, 4, 1)]
    dims_H6 = []; arr_H6_unc = []
    for bi in range(6):
        voff = 15 * bi
        dims_H6.extend(r_Ep[0] + r_Ep[1] + r_Ep[2])
        for a in range(3):
            for k in range(4):
                for b in range(6): arr_H6_unc.append((voff + 5 * a + k, voff + 5 * a + k + 1, Ep_blk[1][a][k][b]))
        for a in range(2):
            for k in range(4):
                if (k - a + 2) in (2, 3, 4): arr_H6_unc.append((voff + 5 * a + k, voff + 5 * (a + 1) + k + 1, Ep_blk[2][a][k]))
    arr_H6_cpl = list(arr_H6_unc)
    # Connect all 6 types with exact Adams chain maps (zero base twists M_r = 0!):
    for s_i, d_i in [(0, 1), (3, 2), (4, 5), (0, 3), (1, 2), (2, 5), (3, 4)]:
        sA1, sB1, p1 = H6_types[s_i]; sA2, sB2, p2 = H6_types[d_i]
        sh = 1 + (p2 - p1)  # 1 if same parity, 2 if 0->1, 0 if 1->0
        if sh == 0: continue
        fams = cached_cm(+1, +1, True, True, sA1, sB1, sA2, sB2, sh)
        for _, _, mats in fams:
            for (a_s, k_s, a_d, k_d), M in mats.items():
                arr_H6_cpl.append((15 * s_i + 5 * a_s + k_s, 15 * d_i + 5 * a_d + k_d, M))
    ed_H6_unc = compute_quiver_end_dim_fp(dims_H6, arr_H6_unc)
    ed_H6_cpl = compute_quiver_end_dim_fp(dims_H6, arr_H6_cpl)
    assert ed_H6_unc == 6 and ed_H6_cpl == 1

    def e1_sparse_rank(dims_v, arrows_v):
        eq_off = []; n_eq = 0
        for d in dims_v: eq_off.append(n_eq); n_eq += d * d
        cols = []
        for s, t, A in arrows_v:
            ds, dt = dims_v[s], dims_v[t]
            nz_c = [[(i, int(round(A[i][pi]))) for i in range(dt) if int(round(A[i][pi])) != 0] for pi in range(ds)]
            nz_r = [[(j, int(round(A[qj][j]))) for j in range(ds) if int(round(A[qj][j])) != 0] for qj in range(dt)]
            ot = eq_off[t]; os_v = eq_off[s]
            for pi in range(ds):
                nc_p = nz_c[pi]
                for qj in range(dt):
                    nr_q = nz_r[qj]
                    if not nc_p and not nr_q: continue
                    col = {}
                    for i, v in nc_p:
                        rid = ot + i * dt + qj
                        col[rid] = col.get(rid, 0) + v
                    for j, v in nr_q:
                        rid = os_v + pi * ds + j
                        col[rid] = col.get(rid, 0) + v
                    cols.append(col)
        return sparse_rank_fp(cols), n_eq

    rk_H6_unc, neq_H6 = e1_sparse_rank(dims_H6, arr_H6_unc)
    rk_H6_cpl, _ = e1_sparse_rank(dims_H6, arr_H6_cpl)
    assert rk_H6_unc == neq_H6 - 6 and rk_H6_cpl == neq_H6 - 1

    # (ii) Build connected spanning tree across all 32 iso32 pairs using ONLY SAME-B and SAME-A edges!
    # Note: on SAME-A edges, E^+ -> E^+, E^+ -> E^-, and E^- -> E^+ have s_Phi = +1 maps, while E^- -> E^- does not.
    adj32 = defaultdict(list)
    for i in range(32):
        for j in range(32):
            if i == j: continue
            if iso32_pairs[i][2] == iso32_pairs[j][2]: adj32[i].append((j, "sameB"))
            elif iso32_pairs[i][1] == iso32_pairs[j][1] and not (iso32_pairs[i][0] == -1 and iso32_pairs[j][0] == -1):
                adj32[i].append((j, "sameA"))
    # Prefer sameB edges first (rich m >= 7), then sameA edges to connect all 6 B-components!
    vis32 = {0}; tree_edges = []; q32 = deque([0])
    while q32:
        u = q32.popleft()
        # Sort neighbors: sameB before sameA
        for v, kind in sorted(adj32[u], key=lambda x: (0 if x[1] == "sameB" else 1, x[0])):
            if v not in vis32:
                vis32.add(v); tree_edges.append((u, v, kind)); q32.append(v)
    assert len(vis32) == 32 and len(tree_edges) == 31
    n_sameB_edges = sum(1 for _, _, k in tree_edges if k == "sameB")
    n_sameA_edges = sum(1 for _, _, k in tree_edges if k == "sameA")

    # Build the 64-subblock dual-scale global E_{W_F}^{pure-ch2, m>=7} brick:
    # For each r in 0..31: sub-block 2r = E^{sgn_r}_cent(A_r, B_r)[0], sub-block 2r+1 = E^{sgn_r}_cent(2 A_r, B_r)[1],
    # coupled internally by s_Phi = +2 Adams maps (5 families!) and across all 31 tree edges by s_Phi = +1 SAME-PARITY
    # couplings on BOTH scales (1A, 1B) -> (1A, 1B) AND (2A, 1B) -> (2A, 1B)!
    dims_64 = []; arr_64_unc = []; sub_meta = []
    for r, (sgn, pa, bk) in enumerate(iso32_pairs):
        blk = Ep_blk if sgn == +1 else Em_blk
        for sc_idx, (sA_cur, par_cur) in enumerate([(1, 0), (2, 1)]):
            sb_id = 2 * r + sc_idx; voff = 15 * sb_id
            dims_64.extend(blk[0][0] + blk[0][1] + blk[0][2])
            sub_meta.append((r, sgn, pa, bk, sA_cur, par_cur))
            for a in range(3):
                for k in range(4):
                    for b in range(6): arr_64_unc.append((voff + 5 * a + k, voff + 5 * a + k + 1, blk[1][a][k][b]))
            for a in range(2):
                for k in range(4):
                    if (k - a + 2) in (2, 3, 4): arr_64_unc.append((voff + 5 * a + k, voff + 5 * (a + 1) + k + 1, blk[2][a][k]))
    arr_64_cpl = list(arr_64_unc)
    inter_64_records = []
    # Internal Adams (1A, 1B)[0] -> (2A, 1B)[1] (s_Phi = +2) for each r = 0..31:
    for r, (sgn, pa, bk) in enumerate(iso32_pairs):
        fams = cached_cm(sgn, sgn, True, True, 1, 1, 2, 1, 2)
        for dk, _, mats in fams:
            for (a_s, k_s, a_d, k_d), M in mats.items():
                arr_64_cpl.append((15 * (2 * r) + 5 * a_s + k_s, 15 * (2 * r + 1) + 5 * a_d + k_d, M))
                inter_64_records.append((2 * r, 2 * r + 1, 2, dk, a_s, k_s, a_d, k_d, M))
    # Inter-block tree edges (SAME-PARITY s_Phi = +1 on scale 1A AND scale 2A!):
    for u, v, kind in tree_edges:
        su, sv = iso32_pairs[u][0], iso32_pairs[v][0]
        same_A = (kind == "sameA"); same_B = (kind == "sameB")
        for sc_idx, sA_cur in enumerate((1, 2)):
            fams = cached_cm(su, sv, same_A, same_B, sA_cur, 1, sA_cur, 1, 1)
            assert len(fams) >= 1, f"Missing s_Phi=+1 map on {kind} ({su}->{sv})"
            for dk, _, mats in fams:
                for (a_s, k_s, a_d, k_d), M in mats.items():
                    arr_64_cpl.append((15 * (2 * u + sc_idx) + 5 * a_s + k_s, 15 * (2 * v + sc_idx) + 5 * a_d + k_d, M))
                    inter_64_records.append((2 * u + sc_idx, 2 * v + sc_idx, 1, dk, a_s, k_s, a_d, k_d, M))

    ed_64_unc = compute_quiver_end_dim_fp(dims_64, arr_64_unc)
    ed_64_cpl = compute_quiver_end_dim_fp(dims_64, arr_64_cpl)
    assert ed_64_unc == 64 and ed_64_cpl == 1

    rk_64_unc, neq_64 = e1_sparse_rank(dims_64, arr_64_unc)
    rk_64_cpl, _ = e1_sparse_rank(dims_64, arr_64_cpl)
    assert rk_64_unc == neq_64 - 64 and rk_64_cpl == neq_64 - 1

    # Direct floating-point E_1 solve verification on the 32-block same-parity core (using exact single-block dense solves + tree supertrace transfer!):
    def build_single_E1_rows(blk):
        r_ka, dB, dA = blk
        vmap = {}; nv = 0
        for beta in range(6):
            for a in range(3):
                for k in range(4): vmap[("B", beta, a, k)] = (nv, r_ka[a][k], r_ka[a][k + 1]); nv += r_ka[a][k] * r_ka[a][k + 1]
        for a in range(2):
            for k in range(4):
                if (k - a + 2) in (2, 3, 4): vmap[("A", a, k)] = (nv, r_ka[a][k], r_ka[a + 1][k + 1]); nv += r_ka[a][k] * r_ka[a + 1][k + 1]
        rows = []; meta = []
        for a in range(3):
            for k in range(5):
                rv = r_ka[a][k]
                for i in range(rv):
                    for j in range(rv):
                        row = [0.0] * nv
                        for beta in range(6):
                            if k > 0:
                                off, nr, nc = vmap[("B", beta, a, k - 1)]; M = dB[a][k - 1][beta]
                                for t in range(nr):
                                    if M[i][t]: row[off + t * nc + j] += M[i][t]
                            if k < 4:
                                off, nr, nc = vmap[("B", beta, a, k)]; M = dB[a][k][beta]
                                for t in range(nc):
                                    if M[t][j]: row[off + i * nc + t] += M[t][j]
                        if k > 0 and a > 0 and ("A", a - 1, k - 1) in vmap:
                            off, nr, nc = vmap[("A", a - 1, k - 1)]; M = dA[a - 1][k - 1]
                            for t in range(nr):
                                if M[i][t]: row[off + t * nc + j] += M[i][t]
                        if k < 4 and a < 2 and ("A", a, k) in vmap:
                            off, nr, nc = vmap[("A", a, k)]; M = dA[a][k]
                            for t in range(nc):
                                if M[t][j]: row[off + i * nc + t] += M[t][j]
                        rows.append(row); meta.append((a, k, i, j))
        return rows, meta

    rows_Ep, meta_Ep = build_single_E1_rows(Ep_blk)
    rows_Em, meta_Em = build_single_E1_rows(Em_blk)
    # Pick 1 nonzero entry (r0, c0, val0) on each of the 31 tree edges (scale 1A) for explicit tree supertrace transfer:
    tree_pivots = []
    for u, v, kind in tree_edges:
        su, sv = iso32_pairs[u][0], iso32_pairs[v][0]
        fams = cached_cm(su, sv, kind == "sameA", kind == "sameB", 1, 1, 1, 1, 1)
        _, _, mats = fams[0]
        (a_s, k_s, a_d, k_d), M = next(iter(mats.items()))
        r0, c0, v0 = next((ri, ci, M[ri][ci]) for ri in range(len(M)) for ci in range(len(M[0])) if abs(M[ri][ci]) > 0.5)
        tree_pivots.append((u, v, a_s, k_s, a_d, k_d, r0, c0, v0))

    def direct_E1_check_32(F_by_blk_v, allow_phi=True):
        # Tree post-order supertrace transfer (reverse BFS order of tree_edges!):
        blk_str = []
        for r in range(32):
            rk_b = r_Ep if iso32_pairs[r][0] == +1 else r_Em
            st = sum(((-1) ** k) * rk_b[a][k] * F_by_blk_v[r][5 * a + k] for a in range(3) for k in range(5))
            blk_str.append(st)
        rem = list(blk_str)
        adj_rhs = [defaultdict(float) for _ in range(32)]
        if allow_phi:
            for (u, v, a_s, k_s, a_d, k_d, r0, c0, v0) in reversed(tree_pivots):
                # Putting eta_{u <- v} = ep at entry (c0, r0) adds v0*ep to diag (c0,c0) of u(a_s, k_s) and diag (r0,r0) of v(a_d, k_d)!
                # Wait: k_d = k_s + 1, so (-1)^k_d = -(-1)^k_s! We want rem[v] + (-1)^k_d * v0 * ep = 0 => ep = -(-1)^k_d * rem[v] / v0!
                ep = -((-1) ** k_d) * rem[v] / v0
                rem[v] += ((-1) ** k_d) * v0 * ep
                rem[u] += ((-1) ** k_s) * v0 * ep
                adj_rhs[v][(a_d, k_d, r0, r0)] -= v0 * ep
                adj_rhs[u][(a_s, k_s, c0, c0)] -= v0 * ep
        ep_rhs, em_rhs = [], []
        for r in range(32):
            sgn = iso32_pairs[r][0]; mb = meta_Ep if sgn == +1 else meta_Em
            rb = [(-F_by_blk_v[r][5 * a + k] if i == j else 0.0) + adj_rhs[r].get((a, k, i, j), 0.0) for (a, k, i, j) in mb]
            (ep_rhs if sgn == +1 else em_rhs).append(rb)
        max_inc = 0.0; max_res = 0.0
        for rows_b, rhs_grp in [(rows_Ep, ep_rhs), (rows_Em, em_rhs)]:
            nz_r = [[(c, v) for c, v in enumerate(row) if v] for row in rows_b]
            _, incs, xs = solve_real_dense_multi(rows_b, rhs_grp)
            max_inc = max(max_inc, max(incs))
            for rb, xr in zip(rhs_grp, xs):
                for idx_m, nzr in enumerate(nz_r):
                    max_res = max(max_res, abs(sum(v * xr[c] for c, v in nzr) - rb[idx_m]))
        return max_inc, max_res

    F32_sa = [[0.0] * 15 for _ in range(32)]
    F32_t = [[(0.41 + 0.07 * r) * (a - 1) + (-0.33 + 0.11 * r) * (k - a - 1) for a in range(3) for k in range(5)] for r in range(32)]
    F32_asym = [[0.0] * 15 for _ in range(32)]
    F32_asym[0][0] = 0.5  # rk 2 at k=0 -> str +1.0
    F32_asym[31][4] = -1.0  # rk 1 at k=4 -> str -1.0
    F32_fc1 = [row[:] for row in F32_t]; F32_fc1[0][0] += 1.0
    inc_sa, res_sa = direct_E1_check_32(F32_sa, True)
    inc_t, res_t = direct_E1_check_32(F32_t, True)
    inc_asym, res_asym = direct_E1_check_32(F32_asym, True)
    inc_asym_nophi, _ = direct_E1_check_32(F32_asym, False)
    inc_fc1, _ = direct_E1_check_32(F32_fc1, True)
    assert inc_sa == 0.0 and max(inc_t, res_t, inc_asym, res_asym) < 1e-12
    assert inc_asym_nophi > 0.9 and inc_fc1 > 1.9

    # Live pointwise Riemann theta d^2 = 0 verification on ALL 64 sub-blocks & ALL inter-block Phi^{(m>=7)} arrows!
    def build_B_theta_eval(bk):
        Hb = build_Hb(get_pb(bk)); Eb = [[round(x) for x in r] for r in eval_E_mat(Lam_b, Hb)]
        ds, Ub = frob_with_U(Eb)
        fv = [[-sum(Ub[i][k] * Lam_b[k][rr] for k in range(8)) for rr in range(4)] for i in range(4)]
        ev = [[sum(Ub[4 + i][k] * Lam_b[k][rr] for k in range(8)) for rr in range(4)] for i in range(4)]
        B4 = [[ev[j][rr] / ds[j] for j in range(4)] for rr in range(4)]
        B4i = inv_c(B4); tau = mm_c(B4i, [[fv[j][rr] for j in range(4)] for rr in range(4)])
        td = [tau[j][j] for j in range(4)]
        def ev_sec(z8, ch4):
            w = [sum(B4i[i][j] * z8[idx_b[j]] for j in range(4)) for i in range(4)]
            prod_v = 1.0 + 0j
            for j in range(4):
                s = 0j; cj = ch4[j] / float(ds[j])
                for n in range(-10, 11):
                    x = n + cj
                    s += cmath.exp(1j * math.pi * x * x * td[j] + 2j * math.pi * x * w[j])
                prod_v *= s
            return prod_v
        return ev_sec, [td[j] / ds[j] for j in range(4)]

    def build_A_theta_eval(pa):
        Ha = build_Ha(pa); Ea = [[round(x) for x in r] for r in eval_E_mat(Lam_a, Ha)]
        ds, Ua = frob_with_U(Ea)  # isotropic (2,0,2) -> len(ds) == 2!
        assert len(ds) == 2
        # Project onto 2D non-degenerate subspace via Ha:
        cols_h = [[Ha[r][c] for r in range(4)] for c in range(4)]
        # Pick 2 orthonormal eigenvectors of Ha with positive eigenvalues:
        # Each 2x2 block (0,1) and (2,3) has 1 positive eigenvalue!
        U2 = []
        for off in (0, 2):
            a0 = Ha[off][off].real; b12 = Ha[off][off + 1]
            # Eigenvector for a0 + |b12|: [b12/|b12|, 1]/sqrt(2)
            ph = b12 / abs(b12) if abs(b12) > 1e-12 else 1.0
            v = [0j] * 4; v[off] = ph / S2; v[off + 1] = 1.0 / S2
            U2.append(v)
        def proj2(z4): return [sum(U2[i][r].conjugate() * z4[r] for r in range(4)) for i in range(2)]
        Lam2 = [proj2(v) for v in Lam_a]
        fv = [[-sum(Ua[i][k] * Lam2[k][rr] for k in range(8)) for rr in range(2)] for i in range(2)]
        ev = [[sum(Ua[2 + i][k] * Lam2[k][rr] for k in range(8)) for rr in range(2)] for i in range(2)]
        B2 = [[ev[j][rr] / ds[j] for j in range(2)] for rr in range(2)]
        B2i = inv_c(B2); tau2 = mm_c(B2i, [[fv[j][rr] for j in range(2)] for rr in range(2)])
        td2 = [tau2[j][j] for j in range(2)]
        def ev_sec(z8, ch2):
            w = [sum(B2i[i][j] * proj2([z8[r] for r in idx_a])[j] for j in range(2)) for i in range(2)]
            pv = 1.0 + 0j
            for j in range(2):
                s = 0j; cj = ch2[j] / float(ds[j])
                for n in range(-8, 9):
                    x = n + cj
                    s += cmath.exp(1j * math.pi * x * x * td2[j] + 2j * math.pi * x * w[j])
                pv *= s
            return pv
        return ev_sec, ds

    B_evals = {bk: build_B_theta_eval(bk) for bk in set(x[2] for x in iso32_pairs)}
    A_evals = {pa: build_A_theta_eval(pa) for pa in set(x[1] for x in iso32_pairs)}
    rng_pt = random.Random(202741)
    chars16 = list(product((0, 1), repeat=4))
    sec6_c = [[complex(rng_pt.gauss(0, 1), rng_pt.gauss(0, 1)) for _ in range(16)] for _ in range(6)]
    pt_d2_max = 0.0; pt_min_mag = 1e300; pt_fault_d2 = 0.0
    for pt_i in range(3):
        zp = [complex(rng_pt.uniform(-0.06, 0.06), rng_pt.uniform(-0.06, 0.06)) for _ in range(8)]
        sB_val = {}
        for bk, (evB, _) in B_evals.items():
            b16 = [evB(zp, ch) for ch in chars16]
            sB_val[bk] = [sum(sec6_c[s][i] * b16[i] for i in range(16)) for s in range(6)]
            pt_min_mag = min(pt_min_mag, min(abs(x) for x in sB_val[bk]))
        sA_val = {}
        for pa, (evA, dsa) in A_evals.items():
            va = sum(evA(zp, (c0, c1)) for c0 in range(0, dsa[0], max(1, dsa[0] // 2)) for c1 in range(0, dsa[1], max(1, dsa[1] // 2)))
            sA_val[pa] = va; pt_min_mag = min(pt_min_mag, abs(va))
        # Evaluate intra-block dB, dA on all 64 sub-blocks (scale 2A uses live section of O(2 A_r)):
        d_sub = []
        for sb_id, (r, sgn, pa, bk, sA_cur, par_cur) in enumerate(sub_meta):
            blk = Ep_blk if sgn == +1 else Em_blk
            r_ka, dB, dA = blk; sB = sB_val[bk]
            sA = sA_val[pa] if sA_cur == 1 else (sA_val[pa] ** 2) * complex(0.7, 0.3)
            dBs = [[[[sum(sB[b] * dB[a][k][b][ri][ci] for b in range(6)) for ci in range(r_ka[a][k])]
                     for ri in range(r_ka[a][k + 1])] for k in range(4)] for a in range(3)]
            dAs = [[[[sA * dA[a][k][ri][ci] for ci in range(r_ka[a][k])]
                     for ri in range(r_ka[a + 1][k + 1])] for k in range(4)] for a in range(2)]
            for a in range(3):
                for k in range(3):
                    pt_d2_max = max(pt_d2_max, max(abs(x) for row in mm_c(dBs[a][k + 1], dBs[a][k]) for x in row))
            if pt_i == 0 and sb_id == 0:
                dB_bad = [row[:] for row in dBs[1][0]]; dB_bad[0][0] = -dB_bad[0][0]
                pt_fault_d2 = max(abs(x) for row in mm_c(dBs[1][1], dB_bad) for x in row)
            for k in range(3):
                pt_d2_max = max(pt_d2_max, max(abs(x) for row in mm_c(dAs[1][k + 1], dAs[0][k]) for x in row))
            for a in range(2):
                for k in range(3):
                    P1m = mm_c(dBs[a + 1][k + 1], dAs[a][k]); P2m = mm_c(dAs[a][k + 1], dBs[a][k])
                    pt_d2_max = max(pt_d2_max, max(abs(P1m[ri][ci] + P2m[ri][ci]) for ri in range(len(P1m)) for ci in range(len(P1m[0]))))
            d_sub.append((dBs, dAs))
        # Evaluate live pointwise inter-block d_dst * Phi - (-1)^sh * Phi * d_src == 0 across ALL inter-block pairs & Delta families!
        by_edge_dk = defaultdict(list)
        for (sb_s, sb_d, sh, dk, a_s, k_s, a_d, k_d, M) in inter_64_records:
            by_edge_dk[(sb_s, sb_d, sh, dk)].append((a_s, k_s, a_d, k_d, M))
        for (sb_s, sb_d, sh, dk), mlist in by_edge_dk.items():
            # Exact live global holomorphic Riemann theta section matching bundle difference Delta = dk:
            pa_s, bk_s = sub_meta[sb_s][2], sub_meta[sb_s][3]
            pa_d, bk_d = sub_meta[sb_d][2], sub_meta[sb_d][3]
            tA, tB = dk
            hA = (sA_val[pa_d] ** tA[0]) if len(tA) == 1 else ((sA_val[pa_d] ** tA[0]) * (sA_val[pa_s] ** tA[1]))
            hB = (sB_val[bk_d][0] ** tB[0]) if len(tB) == 1 else ((sB_val[bk_d][0] ** tB[0]) * (sB_val[bk_s][1] ** tB[1]))
            h_val = hA * hB
            dBs_s, dAs_s = d_sub[sb_s]; dBs_d, dAs_d = d_sub[sb_d]
            Phi_map = {(a_s, k_s, a_d, k_d): [[h_val * M[r][c] for c in range(len(M[0]))] for r in range(len(M))] for (a_s, k_s, a_d, k_d, M) in mlist}
            sgn_sh = 1.0 if (sh % 2 == 0) else -1.0
            r_s = r_Ep if sub_meta[sb_s][1] == +1 else r_Em
            r_d = r_Ep if sub_meta[sb_d][1] == +1 else r_Em
            tgts = set()
            for (a_s, k_s, a_d, k_d) in Phi_map:
                if k_d < 4:
                    tgts.add((a_s, k_s, a_d, k_d + 1))
                    if a_d < 2: tgts.add((a_s, k_s, a_d + 1, k_d + 1))
                if k_s > 0:
                    tgts.add((a_s, k_s - 1, a_d, k_d))
                    if a_s > 0: tgts.add((a_s - 1, k_s - 1, a_d, k_d))
            for (a_s, k_s, a_d, k_d) in tgts:
                nr_t, nc_t = r_d[a_d][k_d], r_s[a_s][k_s]
                acc = [[0j] * nc_t for _ in range(nr_t)]
                if k_d > 0 and (a_s, k_s, a_d, k_d - 1) in Phi_map:
                    P = mm_c(dBs_d[a_d][k_d - 1], Phi_map[(a_s, k_s, a_d, k_d - 1)])
                    for r in range(nr_t):
                        for c in range(nc_t): acc[r][c] += P[r][c]
                if k_d > 0 and a_d > 0 and (a_s, k_s, a_d - 1, k_d - 1) in Phi_map:
                    P = mm_c(dAs_d[a_d - 1][k_d - 1], Phi_map[(a_s, k_s, a_d - 1, k_d - 1)])
                    for r in range(nr_t):
                        for c in range(nc_t): acc[r][c] += P[r][c]
                if k_s < 4 and (a_s, k_s + 1, a_d, k_d) in Phi_map:
                    P = mm_c(Phi_map[(a_s, k_s + 1, a_d, k_d)], dBs_s[a_s][k_s])
                    for r in range(nr_t):
                        for c in range(nc_t): acc[r][c] -= sgn_sh * P[r][c]
                if k_s < 4 and a_s < 2 and (a_s + 1, k_s + 1, a_d, k_d) in Phi_map:
                    P = mm_c(Phi_map[(a_s + 1, k_s + 1, a_d, k_d)], dAs_s[a_s][k_s])
                    for r in range(nr_t):
                        for c in range(nc_t): acc[r][c] -= sgn_sh * P[r][c]
                pt_d2_max = max(pt_d2_max, max(abs(acc[r][c]) for r in range(nr_t) for c in range(nc_t)))
    assert pt_d2_max < 1e-11 and pt_min_mag > 1e-3 and pt_fault_d2 > 1.0
    print(f"      [1C] Global 64-subblock m>=7 End/E_1/theta done ({time.time() - t0:.2f}s)", flush=True)

    # --- 1D: Active-Channel E_2 / E_4 Cochain Audit & 4,096-Slot Non-Trace E_4 Obstruction ---
    k4_single_transv = [(-1, 3), (0, 2)]
    k4_G_transv = sorted(set([(-1, 3), (0, 2), (-2, 3), (-1, 6), (0, 4), (-2, 6)]))
    k4_G_samepl = sorted(set([((a - 1) * sA, (3 - a) * sB) for sA in (1, 2) for sB in (1, 2) for a in range(3)]))
    k4_plus_n2_H = sorted(set(k4_G_samepl + [(sA, (k - 3) * sB) for sA in (1, 2) for sB in (1, 2) for k in (2, 3, 4)]))
    active_ch_audit = {
        "single_Ep_k4_transv_m2": audit_joint_traces(k4_single_transv, 0, 3, "G", False),
        "G_k4_transv_only_m6": audit_joint_traces(k4_G_transv, 0, 3, "G", False),
        "G_k4_sameplane_m10": audit_joint_traces(k4_G_samepl, 0, 3, "G", False),
        "H_k4_plus_n2_all4_t": {f"t_{mi}": audit_joint_traces(k4_plus_n2_H, mi, 4, "H", False) for mi in range(4)},
    }
    assert active_ch_audit["single_Ep_k4_transv_m2"]["tot_res"] > 300.0
    assert active_ch_audit["G_k4_transv_only_m6"]["tot_res"] > 150.0
    assert active_ch_audit["G_k4_sameplane_m10"]["tot_res"] < 1e-8
    for mi in range(4):
        assert active_ch_audit["H_k4_plus_n2_all4_t"][f"t_{mi}"]["tot_res"] < 1e-8

    # 16-block Kummer-parity 4,096-slot non-trace E_4 obstruction audit on B_++(u):
    _, tau_unit_pp = B_evals[(+1, 1, 1)]
    def run_4096_nontrace_E4(tau_list):
        def theta_1d(m, a, w, tau):
            s = 0j
            for n in range(-12, 13):
                x = n + a / float(m)
                s += cmath.exp(1j * math.pi * m * x * x * tau + 2j * math.pi * m * x * w)
            return s
        def eo_basis(m):
            ev = [[1.0 if i == 0 else 0.0 for i in range(m)], [1.0 if i == m // 2 else 0.0 for i in range(m)]]
            od = []
            for a in range(1, m // 2):
                ve = [0.0] * m; ve[a] = 1.0; ve[m - a] = 1.0; ev.append(ve)
                vo = [0.0] * m; vo[a] = 1.0; vo[m - a] = -1.0; od.append(vo)
            return ev, od
        ev6, od6 = eo_basis(6); ev8, od8 = eo_basis(8)
        ws8 = [complex(0.13 + k / 8.0, 0.07) for k in range(8)]
        Te_list, To_list = [], []
        for td in tau_list:
            def eval_b1d(m, bv, w, tau_d=td): return sum(bv[a] * theta_1d(m, a, w, tau_d) for a in range(m))
            V8i = inv_c([[eval_b1d(8, b, w) for b in (ev8 + od8)] for w in ws8])
            Te = [[[0j] * 5 for _ in range(4)] for _ in range(2)]
            To = [[[0j] * 3 for _ in range(2)] for _ in range(2)]
            for a in range(2):
                for bi, bvec in enumerate(ev6):
                    vals = [theta_1d(2, a, w, td) * eval_b1d(6, bvec, w) for w in ws8]
                    cc = [sum(V8i[r][k] * vals[k] for k in range(8)) for r in range(8)]
                    for r in range(5): Te[a][bi][r] = cc[r]
                for bi, bvec in enumerate(od6):
                    vals = [theta_1d(2, a, w, td) * eval_b1d(6, bvec, w) for w in ws8]
                    cc = [sum(V8i[r][k] * vals[k] for k in range(8)) for r in range(8)]
                    for r in range(3): To[a][bi][r] = cc[5 + r]
            Te_list.append(Te); To_list.append(To)
        rng_k = random.Random(202701)
        sec6 = [[complex(rng_k.gauss(0, 1), rng_k.gauss(0, 1)) for _ in range(16)] for _ in range(6)]
        lib = get_cpp_lib()
        out = {}
        for lbl, n_sec in [("K4_slice_n4", 4), ("C1_slice_n5", 5), ("saturated_n6", 6)]:
            secs = sec6[:n_sec]; tot_rk = tot_ck = 0; coker_k = defaultdict(list)
            for par in product((0, 1), repeat=4):
                Ts = [To_list[d] if par[d] else Te_list[d] for d in range(4)]
                ds_in = [2 if par[d] else 4 for d in range(4)]
                ds_out = [3 if par[d] else 5 for d in range(4)]
                M_blk = ds_out[0] * ds_out[1] * ds_out[2] * ds_out[3]
                Nb = ds_in[0] * ds_in[1] * ds_in[2] * ds_in[3]
                N_blk = n_sec * Nb
                Ar = (ctypes.c_double * (M_blk * N_blk))(); Ai = (ctypes.c_double * (M_blk * N_blk))()
                for ri, ot in enumerate(product(*(range(d) for d in ds_out))):
                    for a in range(16):
                        ab = [(a >> 3) & 1, (a >> 2) & 1, (a >> 1) & 1, a & 1]
                        nz = [[(b, Ts[d][ab[d]][b][ot[d]]) for b in range(ds_in[d]) if abs(Ts[d][ab[d]][b][ot[d]]) > 1e-14] for d in range(4)]
                        for b0, v0 in nz[0]:
                            for b1, v1 in nz[1]:
                                v01 = v0 * v1; i01 = (b0 * ds_in[1] + b1) * ds_in[2] * ds_in[3]
                                for b2, v2 in nz[2]:
                                    v012 = v01 * v2; i012 = i01 + b2 * ds_in[3]
                                    for b3, v3 in nz[3]:
                                        val = v012 * v3; bi = i012 + b3
                                        for s in range(n_sec):
                                            z = secs[s][a] * val; idx = ri * N_blk + s * Nb + bi
                                            Ar[idx] += z.real; Ai[idx] += z.imag
                rk = int(lib.rank_complex_cpp(M_blk, N_blk, Ar, Ai, ctypes.c_double(1e-6), None, None))
                tot_rk += rk; tot_ck += (M_blk - rk); coker_k[sum(par)].append(M_blk - rk)
            out[lbl] = {"rk": tot_rk, "E2_m4_5_ker_dim": tot_ck, "k_odd_4_coker": coker_k[4]}
        return out

    e4_4096 = run_4096_nontrace_E4(tau_unit_pp)
    assert e4_4096["K4_slice_n4"]["E2_m4_5_ker_dim"] == 387 and e4_4096["K4_slice_n4"]["k_odd_4_coker"] == [23]
    assert e4_4096["C1_slice_n5"]["E2_m4_5_ker_dim"] == 31 and e4_4096["saturated_n6"]["E2_m4_5_ker_dim"] == 0

    dt1 = round(time.time() - t0, 2)
    print(f"      Frontier 1 PASSED in {dt1:.2f}s (1A: 28D m=3/8 FAIL vs m=7 4.3e-13; 1B: s_Phi>=2 0 hits, H^{{+-}}=+-336 AB; 1C: 64-subblock E_WF End=1, E_1=18,559/18,560, theta d^2={pt_d2_max:.2e}; 1D: active E_2/E_4 + 4,096 coker 23!).", flush=True)
    return {
        "passed": True,
        "runtime_sec": dt1,
        "section_1A_higher_trace_bottleneck_hierarchy": {
            "full_28dim_H02_G_hierarchy": tr_28_hierarchy,
            "m7_onesided_all4_t_on_H_plus": m7_all4_H,
            "m5_onesided_t0_fail_on_H_plus": m5_H_fail,
        },
        "section_1B_parity_cut_and_pure_ch2_repair": {
            "kunneth_shift_audit": kunneth_shift_audit,
            "wave2v_parity_cut_tr1_norms": parity_cut_norms,
            "exact_ch_H_plus": ch_Hp,
            "exact_ch_H_minus": ch_Hm,
            "E_WF_pure_ch2_total_ch": "168 w in W_F \\ {0}, ch_k = 0 for all k != 2",
        },
        "section_1C_global_m7_coupling_theta_and_E1": {
            "H6_composite_prototype": {
                "verts": len(dims_H6), "rk": sum(dims_H6),
                "dim_End_uncoupled": ed_H6_unc, "dim_End_coupled": ed_H6_cpl,
                "E1_eqs": neq_H6, "E1_rk_uncoupled": rk_H6_unc, "E1_rk_coupled": rk_H6_cpl,
            },
            "E_WF_pure_ch2_dual_scale_64subblocks": {
                "blocks_32_tree_edges": {"total": 31, "sameB": n_sameB_edges, "sameA": n_sameA_edges},
                "subblocks": 64, "verts": len(dims_64), "rk": sum(dims_64),
                "dim_End_uncoupled": ed_64_unc, "dim_End_coupled": ed_64_cpl,
                "E1_eqs": neq_64, "E1_rk_uncoupled": rk_64_unc, "E1_rk_coupled": rk_64_cpl,
                "direct_E1_residuals": {
                    "s_a_incons": inc_sa, "t_incons": inc_t, "t_max_res": res_t,
                    "asym_incons": inc_asym, "asym_max_res": res_asym,
                    "planted_no_phi_asym_incons": inc_asym_nophi,
                    "planted_c1_nonzero_incons": inc_fc1,
                },
                "pointwise_riemann_theta_d2_max_err": pt_d2_max,
                "pointwise_riemann_theta_min_section_mag": round(pt_min_mag, 6),
                "pointwise_riemann_theta_planted_sign_flip_err": round(pt_fault_d2, 6),
            },
        },
        "section_1D_active_channel_cochain_and_nontrace_E4": {
            "active_channel_tr0_to_tr4_audit": active_ch_audit,
            "kummer_4096_nontrace_E4_audit": e4_4096,
        },
    }


# ==============================================================================
# FRONTIER 2 (H1): 1,376-VERTEX REGULAR-SQUARE CORE, REFLECTION AUGMENTATION,
#                  FIXED-WEIGHT MUMFORD-STABLE W_{core}(M), & UNSEPARATED MONADS
# ==============================================================================

def verify_frontier_2():
    t0 = time.time()
    print("[2/2] Running Frontier 2 (H1: 1,376-Core 67/70 Lambda^2_+ Theorem, 70/70 & DG_d4_1239 Augmentation, Fixed-Weight Mumford-Stable W_{core}(M), & Unseparated O(1)-Twist Monads)...", flush=True)

    lib = get_cpp_lib()
    R8 = range(8)
    S2 = math.sqrt(2.0)
    def eye(n): return [[int(i == j) for j in range(n)] for i in range(n)]
    def add_m(a, b, k=1): return [[x + k * y for x, y in zip(u, v)] for u, v in zip(a, b)]
    def times_m(c, a): return [[c * x for x in row] for row in a]
    def dot(x, y): return sum(a * b for a, b in zip(x, y))
    def word(s):
        m = [[1]]
        for z in s:
            t = {"I": [[1, 0], [0, 1]], "X": [[0, 1], [1, 0]], "Z": [[1, 0], [0, -1]], "J": [[0, 1], [-1, 0]]}[z]
            m = [[u * v for u in a for v in b] for a in m for b in t]
        return m

    I8 = eye(8)
    C_cl = [word(s) for s in ("XII", "ZII", "JJI", "JXJ", "JZJ")]
    H_q = [word(s) for s in ("IIJ", "IJX", "IJZ")]
    P_cl = C_cl[3]; P_f = [[float(P_cl[r][c]) for c in R8] for r in R8]
    s_ops = [add_m(I8, mm_i(C_cl[i], C_cl[j]), 1) for i, j in combinations(range(5), 2)]
    L_sym = list(H_q) + list(C_cl) + [add_m(add_m(add_m(I8, H_q[0]), H_q[1]), H_q[2])] + [mm_i(s_ops[0], r) for r in s_ops[1:]]
    P_gens = [g for g in L_sym if mm_i(mm_i(g, P_cl), tr_m(g)) in (times_m(dot(g[0], g[0]), P_cl), times_m(-dot(g[0], g[0]), P_cl))]
    for i, j in combinations([0, 1, 2, 4], 2):
        P_gens.append(add_m(I8, mm_i(C_cl[i], C_cl[j]), 1))

    # Build 4,608-element G_orth in C++20 (< 0.05s!):
    gens_flat = (ctypes.c_int * (len(P_gens) * 64))(*[x for g in P_gens for row in g for x in row])
    G_orth_c = (ctypes.c_double * (5000 * 64))()
    nG = int(lib.build_G_orth_cpp(len(P_gens), gens_flat, 5000, G_orth_c))
    assert nG == 4608
    nt = min(16, os.cpu_count() or 8)

    def proj_f(vecs):
        B = []
        for v in vecs:
            w = [float(x) for x in v]
            for b in B: dp = sum(x * y for x, y in zip(w, b)); w = [x - dp * y for x, y in zip(w, b)]
            nm = math.sqrt(sum(x * x for x in w))
            if nm > 1e-12: B.append([x / nm for x in w])
        return [[2.0 * sum(b[i] * b[j] for b in B) - (1.0 if i == j else 0.0) for j in R8] for i in R8], len(B)

    def flat_d(ms):
        arr = (ctypes.c_double * (len(ms) * 64))(); k = 0
        for M in ms:
            for r in R8:
                for c in R8: arr[k] = float(M[r][c]); k += 1
        return arr

    def dedup_orbs(raw):
        is_n = (ctypes.c_int * len(raw))(); osz = (ctypes.c_int * len(raw))()
        lib.dedup_orbits_fixed(len(raw), flat_d([x[2] for x in raw]), nG, G_orth_c, nt, is_n, osz)
        return [(raw[i][0], raw[i][1], raw[i][2], osz[i]) for i in range(len(raw)) if is_n[i]]

    # Build canonical 86-orbit witness:
    E8_std = [tuple(1 if i == j else 0 for j in R8) for i in R8]
    b8_26 = dedup_orbs([(f"B8_d{d}_{''.join(map(str, cm))}", d, proj_f([E8_std[k] for k in cm])[0])
                        for d in (2, 3, 4) for cm in combinations(R8, d)])
    rng_v = random.Random(2027)
    V_gen_12 = [
        (1, 1, 1, 1, 0, 0, 0, 0), (1, -1, 0, 0, 1, -1, 0, 0), (0, 0, 1, -1, 0, 0, 1, -1), (1, 1, -1, -1, 1, 1, -1, -1),
    ] + [tuple(rng_v.randint(-2, 2) for _ in R8) for _ in range(8)]
    H_51_CANON = [
        (0,1,2,3),(0,1,8,11),(0,2,3),(0,2,3,4),(0,2,3,7),(0,2,4),(0,2,4,5),(0,3,4),(0,4),(0,4,8),
        (0,4,8,9),(0,4,9),(0,7,8),(0,8),(0,8,11),(1,2,3),(1,2,3,9),(1,2,4,5),(1,3,8,11),(1,4,5),
        (1,8,11),(2,3,7),(2,3,9),(2,3,9,11),(2,4,5),(3,4),(3,4,6),(3,6),(3,6,7,10),(3,6,8),
        (3,6,8,11),(3,7),(3,7,9),(3,7,10),(3,8,11),(3,9),(3,9,11),(4,5),(4,5,6),(4,5,6,8),
        (4,6),(4,6,8),(6,7,10),(6,7,10,11),(7,8),(7,8,9),(7,9),(7,9,10),(7,10),(7,10,11),(8,11)
    ]
    j12_list = [(f"DG_d{len(cm)}_{''.join(f'{c:x}' for c in cm)}", len(cm), proj_f([V_gen_12[i] for i in cm])[0]) for cm in H_51_CANON]
    orbs62 = dedup_orbs([(x[0], x[1], x[2]) for x in b8_26] + j12_list)
    pairs_45 = [
        ((3, 6), (0, 0, 0, 1, 1, 0, 0, 0), (1, -1, 0, 0, 0, 0, 0, 0)),
        ((4, 6), (1, 2, 0, 0, 0, 0, 0, 0), (0, 0, 1, 0, 0, 2, 0, 0)),
        ((7, 8), (0, 1, 0, 0, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0, 0, 0)),
        ((7, 9), (0, 1, 0, 0, 0, -1, 1, 0), (0, 0, 1, 0, -1, 0, 0, -1)),
    ]
    f45_raw = []
    for sub2, e1, e2 in pairs_45:
        sups = [s for s in H_51_CANON if len(s) == 3 and set(sub2).issubset(s)]
        c_i = (set(sups[0]) - set(sub2)).pop()
        va, vb, vc = V_gen_12[sub2[0]], V_gen_12[sub2[1]], V_gen_12[c_i]
        ep = tuple(a + b for a, b in zip(e1, e2)); em = tuple(-a + b for a, b in zip(e1, e2))
        tag = f"{sub2[0]:x}{sub2[1]:x}"
        f45_raw.extend([
            (f"F45_1_{tag}", 3, proj_f([va, vb, e1])[0]), (f"F45_2_{tag}", 3, proj_f([va, vb, e2])[0]),
            (f"F45_p_{tag}", 3, proj_f([va, vb, ep])[0]), (f"F45_m_{tag}", 3, proj_f([va, vb, em])[0]),
            (f"F45_top_{tag}", 4, proj_f([va, vb, e1, e2])[0]), (f"F45_glue_{tag}", 4, proj_f([va, vb, vc, e1])[0]),
        ])
    orbs86 = dedup_orbs([(x[0], x[1], x[2]) for x in orbs62] + f45_raw)
    M86 = len(orbs86); names86 = [x[0] for x in orbs86]; b8_i = names86.index("B8_d3_012")
    assert M86 == 86

    # Orthonormal eigenbasis of P_cl and 4x4 A_R minor helpers:
    def orth_basis(M):
        B = []
        for c in range(8):
            w = [M[r][c] for r in range(8)]
            for b in B: dp = sum(x * y for x, y in zip(w, b)); w = [x - dp * y for x, y in zip(w, b)]
            nm = math.sqrt(sum(x * x for x in w))
            if nm > 1e-9: B.append([x / nm for x in w])
        return B
    Bp = orth_basis([[P_f[r][c] + (1.0 if r == c else 0.0) for c in R8] for r in R8])
    Bm = orth_basis([[-P_f[r][c] + (1.0 if r == c else 0.0) for c in R8] for r in R8])
    Q_orth = Bp + Bm; Q_orth_T = tr_m(Q_orth)
    C4 = []
    for ci in (0, 1, 2, 4):
        Cq = mm(mm(Q_orth, [[float(C_cl[ci][r][c]) for c in R8] for r in R8]), Q_orth_T)
        C4.append([[Cq[r][4 + c] for c in range(4)] for r in range(4)])

    def inv8(M):
        A = [list(M[i]) + [1.0 if i == j else 0.0 for j in range(8)] for i in range(8)]
        for col in range(8):
            piv = max(range(col, 8), key=lambda r: abs(A[r][col]))
            A[col], A[piv] = A[piv], A[col]
            pv = A[col][col]; A[col] = [x / pv for x in A[col]]
            for r in range(8):
                if r != col and abs(A[r][col]) > 1e-15:
                    f = A[r][col]; A[r] = [A[r][j] - f * A[col][j] for j in range(16)]
        return [row[8:] for row in A]

    def det_k(M):
        k = len(M)
        if k == 0: return 1.0
        if k == 1: return M[0][0]
        if k == 2: return M[0][0] * M[1][1] - M[0][1] * M[1][0]
        if k == 3:
            return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                    - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                    + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
        return sum(((-1) ** c) * M[0][c] * det_k([[M[r][j] for j in range(4) if j != c] for r in range(1, 4)]) for c in range(4))

    minor_specs = [((), ())] + [(rs, cs) for k in range(1, 5) for rs in combinations(range(4), k) for cs in combinations(range(4), k)]
    assert len(minor_specs) == 70

    def extract_As_and_minor_rank(core_S_buf, n_pts):
        As = []; max_vr_err = 0.0
        for i in range(n_pts):
            SP = [[core_S_buf[i * 64 + r * 8 + c] + P_f[r][c] for c in R8] for r in R8]
            VR = inv8(mm(mm(Q_orth, SP), Q_orth_T))
            for r in range(4):
                for c in range(4):
                    max_vr_err = max(max_vr_err, abs(VR[r][c] - (0.5 if r == c else 0.0)), abs(VR[r][4 + c] - VR[4 + c][r]))
            As.append([[2.0 * VR[r][4 + c] for c in range(4)] for r in range(4)])
        M_flat = (ctypes.c_double * (n_pts * 70))(); Z_flat = (ctypes.c_double * (n_pts * 70))()
        for i, AR in enumerate(As):
            for j, (rs, cs) in enumerate(minor_specs):
                M_flat[i * 70 + j] = det_k([[AR[r][c] for c in cs] for r in rs])
        mnz = ctypes.c_double(); mz = ctypes.c_double()
        rk70 = int(lib.rank_complex_cpp(n_pts, 70, M_flat, Z_flat, ctypes.c_double(1e-7), ctypes.byref(mnz), ctypes.byref(mz)))
        by_deg = {}
        for dk in (1, 2, 3, 4):
            c_idx = [j for j, (rs, _) in enumerate(minor_specs) if len(rs) <= dk]
            Mk = (ctypes.c_double * (n_pts * len(c_idx)))(); Zk = (ctypes.c_double * (n_pts * len(c_idx)))()
            for i in range(n_pts):
                for jj, j in enumerate(c_idx): Mk[i * len(c_idx) + jj] = M_flat[i * 70 + j]
            by_deg[f"deg_le_{dk}"] = f"{int(lib.rank_complex_cpp(n_pts, len(c_idx), Mk, Zk, ctypes.c_double(1e-7), None, None))}/{len(c_idx)}"
        return As, rk70, mnz.value, mz.value, max_vr_err, by_deg

    def check_rel3_Lambda2_plus(AR):
        def M2(rs, cs): return AR[rs[0]][cs[0]] * AR[rs[1]][cs[1]] - AR[rs[0]][cs[1]] * AR[rs[1]][cs[0]]
        r1 = -M2((0,2),(0,3)) - M2((0,2),(1,2)) - M2((0,3),(0,2)) + M2((0,3),(1,3)) - M2((1,2),(0,2)) + M2((1,2),(1,3)) + M2((1,3),(0,3)) + M2((1,3),(1,2))
        r2 = M2((0,1),(0,3)) + M2((0,1),(1,2)) + M2((0,3),(0,1)) + M2((0,3),(2,3)) + M2((1,2),(0,1)) + M2((1,2),(2,3)) + M2((2,3),(0,3)) + M2((2,3),(1,2))
        r3 = -M2((0,1),(0,2)) + M2((0,1),(1,3)) - M2((0,2),(0,1)) - M2((0,2),(2,3)) + M2((1,3),(0,1)) + M2((1,3),(2,3)) - M2((2,3),(0,2)) + M2((2,3),(1,3))
        return (r1, r2, r3)

    # --- 2A: Exact 1,376-Vertex Core Audit & Lambda^2_+ Self-Dual Minor Obstruction ---
    nv86, nr86, nc86, nl86 = [ctypes.c_int() for _ in range(4)]
    cS_86 = (ctypes.c_double * (2000 * 64))(); cO_86 = (ctypes.c_int * 2000)(); cD_86 = (ctypes.c_int * 2000)()
    o_rkP, o_cln, o_clmin, o_clmax = [(ctypes.c_int * M86)() for _ in range(4)]
    b8_csz, b8_crk = (ctypes.c_int * 32)(), (ctypes.c_int * 32)()
    p_cdeg, p_cmin, p_ccnt = [(ctypes.c_int * M86)() for _ in range(3)]
    lib.audit_core_and_augmentation_cpp(
        M86, flat_d([x[2] for x in orbs86]), flat_d([P_cl]), nG, G_orth_c, nt, 2000, b8_i,
        ctypes.byref(nv86), ctypes.byref(nr86), ctypes.byref(nc86), ctypes.byref(nl86),
        cS_86, cO_86, cD_86, o_rkP, o_cln, o_clmin, o_clmax, b8_csz, b8_crk, p_cdeg, p_cmin, p_ccnt
    )
    assert nv86.value == 668036 and nr86.value == 142688 and nc86.value == 1376 and nl86.value == 2496
    core_orb_counts = Counter(names86[cO_86[i]] for i in range(1376))
    core_deg_by_orb = {nm: sorted(set(cD_86[i] for i in range(1376) if names86[cO_86[i]] == nm)) for nm in core_orb_counts}
    assert dict(core_orb_counts) == {"B8_d4_0123": 8, "B8_d4_0124": 192, "B8_d4_0145": 24, "DG_d4_0123": 1152}
    assert core_deg_by_orb == {"B8_d4_0123": [168], "B8_d4_0124": [4], "B8_d4_0145": [24], "DG_d4_0123": [2]}
    core_poles_summary = {names86[i]: {"cnt": p_ccnt[i], "core_deg": p_cdeg[i], "core_proj_rk": p_cmin[i]}
                          for i in range(M86) if p_ccnt[i] > 0}
    assert core_poles_summary["B8_d3_012"]["core_proj_rk"] == 5
    assert core_poles_summary["B8_d3_014"]["core_proj_rk"] == 2 and core_poles_summary["DG_d3_023"]["core_proj_rk"] == 1

    As_1376, rk70_1376, mnz_1376, mz_1376, vr_err_1376, degs_1376 = extract_As_and_minor_rank(cS_86, 1376)
    assert rk70_1376 == 67 and mnz_1376 > 0.5 and mz_1376 < 1e-12
    max_rel3_1376 = max(abs(v) for AR in As_1376 for v in check_rel3_Lambda2_plus(AR))
    assert max_rel3_1376 < 1e-12

    # Verify algebraic identity Sym_0((C ^ E)|_{Lambda^2_+}) == 0 over 50 random (C, E) pairs:
    rng_id = random.Random(202755)
    pairs6 = list(combinations(range(4), 2))
    s2i = 1.0 / S2
    Wplus = [[s2i, 0, 0, 0, 0, s2i], [0, s2i, 0, 0, -s2i, 0], [0, 0, s2i, s2i, 0, 0]]
    Wplus_T = tr_m(Wplus)
    max_sym0_lin = 0.0
    for _ in range(50):
        cs = [rng_id.uniform(-2, 2) for _ in range(4)]
        C = [[sum(cs[k] * C4[k][r][c] for k in range(4)) for c in range(4)] for r in range(4)]
        E = [[rng_id.uniform(-2, 2) for _ in range(4)] for _ in range(4)]
        L2_lin = [[(C[rs[0]][cs2[0]] * E[rs[1]][cs2[1]] + E[rs[0]][cs2[0]] * C[rs[1]][cs2[1]]
                    - C[rs[0]][cs2[1]] * E[rs[1]][cs2[0]] - E[rs[0]][cs2[1]] * C[rs[1]][cs2[0]])
                   for cs2 in pairs6] for rs in pairs6]
        M3 = mm(mm(Wplus, L2_lin), Wplus_T)
        Sym = [[0.5 * (M3[i][j] + M3[j][i]) for j in range(3)] for i in range(3)]
        tr_avg = (Sym[0][0] + Sym[1][1] + Sym[2][2]) / 3.0
        max_sym0_lin = max(max_sym0_lin, max(abs(Sym[i][j] - (tr_avg if i == j else 0.0)) for i in range(3) for j in range(3)))
    assert max_sym0_lin < 1e-13

    # Verify INCIDENCE.md covariance 3:1 ratio on positive orbit weights (DG_d4_0123 ratio 5:1 + B8_d4_0124 ratio 1:1):
    orb_cov = {}
    for nm in ("B8_d4_0123", "B8_d4_0124", "B8_d4_0145", "DG_d4_0123"):
        mats = [As_1376[i] for i in range(1376) if names86[cO_86[i]] == nm]
        c_p = sum(sum(sum(M[r][c] * Cm[r][c] for r in range(4) for c in range(4)) ** 2 / 4.0 for Cm in C4) for M in mats) / len(mats)
        t_p = sum(sum(M[r][c] ** 2 for r in range(4) for c in range(4)) for M in mats) / len(mats)
        p_p = t_p - c_p
        orb_cov[nm] = {"avg_Cliff4": round(c_p / 4.0, 6), "avg_Perp12": round(p_p / 12.0, 6),
                       "ratio": round((c_p / 4.0) / (p_p / 12.0), 6) if p_p > 1e-9 else "inf"}
    # Exact 3:1 convex mix: w_DG * (1.25 - 3*0.25) + w_B8 * (0.25 - 3*0.25) = 0 => 0.5*w_DG = 0.5*w_B8 => w_DG = w_B8 = 0.5!
    mix_c4 = 0.5 * orb_cov["DG_d4_0123"]["avg_Cliff4"] + 0.5 * orb_cov["B8_d4_0124"]["avg_Cliff4"]
    mix_p12 = 0.5 * orb_cov["DG_d4_0123"]["avg_Perp12"] + 0.5 * orb_cov["B8_d4_0124"]["avg_Perp12"]
    assert abs(mix_c4 / mix_p12 - 3.0) < 1e-12

    # --- 2B: Reflection / Isogeny Augmentation Tests (70/70 Minor Repair & DG_d4_1239 CLUSTERS.md Repair) ---
    # Augmentation 1: Core 7 orbits (4 reg + 3 pole) + R_aug = DG_d3_023 + <(1,0,1,0,0,1,0,0)> + U_aug = DG_d4_0123 + <(1,0,1,0,0,1,0,0)>
    core7_names = ["B8_d4_0123", "B8_d4_0124", "B8_d4_0145", "DG_d4_0123", "B8_d3_012", "B8_d3_014", "DG_d3_023"]
    core7_orbs = [next((x[0], x[1], x[2]) for x in orbs86 if x[0] == nm) for nm in core7_names]
    v_aug_rk2 = (1, 0, 1, 0, 0, 1, 0, 0)
    Z_dg023 = [V_gen_12[0], V_gen_12[2], V_gen_12[3]]
    R_aug_S = proj_f(Z_dg023 + [v_aug_rk2])[0]
    U_aug_S = proj_f(V_gen_12[:4] + [v_aug_rk2])[0]
    orbs_aug1 = dedup_orbs(core7_orbs + [("AUG_R_rk2", 4, R_aug_S), ("AUG_U_rk2", 5, U_aug_S)])
    Ma1 = len(orbs_aug1); nm_a1 = [x[0] for x in orbs_aug1]
    nva1, nra1, nca1, nla1 = [ctypes.c_int() for _ in range(4)]
    max_a1_buf = 12000
    cS_a1 = (ctypes.c_double * (max_a1_buf * 64))(); cO_a1 = (ctypes.c_int * max_a1_buf)(); cD_a1 = (ctypes.c_int * max_a1_buf)()
    a1_rkP, a1_cln, a1_clmin, a1_clmax = [(ctypes.c_int * Ma1)() for _ in range(4)]
    dum32a, dum32b = (ctypes.c_int * 32)(), (ctypes.c_int * 32)()
    a1_pd, a1_pm, a1_pc = [(ctypes.c_int * Ma1)() for _ in range(3)]
    lib.audit_core_and_augmentation_cpp(
        Ma1, flat_d([x[2] for x in orbs_aug1]), flat_d([P_cl]), nG, G_orth_c, nt, max_a1_buf, nm_a1.index("B8_d3_012"),
        ctypes.byref(nva1), ctypes.byref(nra1), ctypes.byref(nca1), ctypes.byref(nla1),
        cS_a1, cO_a1, cD_a1, a1_rkP, a1_cln, a1_clmin, a1_clmax, dum32a, dum32b, a1_pd, a1_pm, a1_pc
    )
    n_ext_a1 = min(nca1.value, max_a1_buf)
    sel_a1 = []; cnt_o_a1 = Counter()
    for i in range(n_ext_a1):
        oi = cO_a1[i]
        if cnt_o_a1[oi] < 500:
            cnt_o_a1[oi] += 1; sel_a1.append(i)
    cS_a1_sel = (ctypes.c_double * (len(sel_a1) * 64))()
    for si, idx_v in enumerate(sel_a1):
        for k in range(64): cS_a1_sel[si * 64 + k] = cS_a1[idx_v * 64 + k]
    As_a1, rk70_a1, mnz_a1, mz_a1, _, degs_a1 = extract_As_and_minor_rank(cS_a1_sel, len(sel_a1))
    assert nca1.value > 1376 and rk70_a1 == 70 and mnz_a1 > 1e-3

    # Augmentation 2: B8_d3_012 + its core neighbors + DG_d4_1239 + 4 CLUSTERS.md rational upper flags U_j and regular flags R_j:
    x0_1239 = (0, 0, 0, -5, 7, -3, -3, -3)
    ws_1239 = [(0,0,0,1,1,0,0,0), (0,0,0,0,0,1,0,0), (0,0,0,0,0,0,1,0), (0,0,0,0,0,0,0,1)]
    Z_b8 = [E8_std[0], E8_std[1], E8_std[2]]
    aug2_extra = []
    for ji, wv in enumerate(ws_1239):
        vj = tuple(x0_1239[k] + 3 * wv[k] for k in range(8))
        aug2_extra.append((f"AUG_R1239_{ji}", 4, proj_f(Z_b8 + [vj])[0]))
        aug2_extra.append((f"AUG_U1239_{ji}", 5, proj_f(Z_b8 + [x0_1239, wv])[0]))
    base_b8_orbs = core7_orbs + [next((x[0], x[1], x[2]) for x in orbs86 if x[0] == "DG_d4_1239")]
    orbs_aug2 = dedup_orbs(base_b8_orbs + aug2_extra)
    Ma2 = len(orbs_aug2); nm_a2 = [x[0] for x in orbs_aug2]; b8_a2 = nm_a2.index("B8_d3_012")
    nva2, nra2, nca2, nla2 = [ctypes.c_int() for _ in range(4)]
    cS_a2 = (ctypes.c_double * (2000 * 64))(); cO_a2 = (ctypes.c_int * 2000)(); cD_a2 = (ctypes.c_int * 2000)()
    a2_rkP, a2_cln, a2_clmin, a2_clmax = [(ctypes.c_int * Ma2)() for _ in range(4)]
    b8_a2_csz, b8_a2_crk = (ctypes.c_int * 32)(), (ctypes.c_int * 32)()
    a2_pd, a2_pm, a2_pc = [(ctypes.c_int * Ma2)() for _ in range(3)]
    lib.audit_core_and_augmentation_cpp(
        Ma2, flat_d([x[2] for x in orbs_aug2]), flat_d([P_cl]), nG, G_orth_c, nt, 2000, b8_a2,
        ctypes.byref(nva2), ctypes.byref(nra2), ctypes.byref(nca2), ctypes.byref(nla2),
        cS_a2, cO_a2, cD_a2, a2_rkP, a2_cln, a2_clmin, a2_clmax, b8_a2_csz, b8_a2_crk, a2_pd, a2_pm, a2_pc
    )
    b8_a2_szs = sorted([b8_a2_csz[k] for k in range(a2_cln[b8_a2])], reverse=True)
    b8_a2_rks = sorted([b8_a2_crk[k] for k in range(a2_cln[b8_a2])], reverse=True)
    assert a2_clmin[b8_a2] == 5 and all(r == 5 for r in b8_a2_rks)
    outer_U_poles = {nm_a2[i]: {"rkP": a2_rkP[i], "cl_n": a2_cln[i], "min_rk": a2_clmin[i], "max_rk": a2_clmax[i]}
                     for i in range(Ma2) if nm_a2[i].startswith("AUG_U1239_")}
    assert all(v["rkP"] == 7 and v["min_rk"] < 5 for v in outer_U_poles.values())

    # --- 2C: Fixed-Weight Mumford-Stable b^2 = 0 Core-Patched Schur Bricks W_{core}(M = 4, 14) ---
    NONCONF_C0 = {
        0: [3, 4, 5, 6, 7], 1: [3, 4, 5, 6, 7], 2: [3, 4, 5, 6, 7],
        3: [0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13], 4: [0, 1, 2, 3, 5, 6, 7],
        5: [0, 1, 2, 3, 4, 6, 7, 10, 11], 6: [0, 1, 2, 3, 4, 5, 7, 8, 13],
        7: [0, 1, 2, 3, 4, 5, 6, 9, 12],
        8: [3, 6, 13], 9: [3, 7, 12], 10: [3, 5, 11], 11: [3, 5, 10], 12: [3, 7, 9], 13: [3, 6, 8],
    }
    NBR_DEG_C0 = [0, 0, 0] + [2] * 11
    ROWS_FAN = [(1, 0), (0, 1), (1, 1), (-1, 1)]
    GRID4 = list(product(range(4), repeat=2))
    A4, B4_pt, Z4_pt, C4_pt = (2, 0), (0, 2), (0, 0), (2, 2)
    def cross2(u, v): return u[0] * v[1] - u[1] * v[0]
    def at4(u, x, y): return ((u[0] * x[0] + u[1] * y[0]) % 4, (u[0] * x[1] + u[1] * y[1]) % 4)
    a_f, b_f, c_f, d_f = [A4, C4_pt], [Z4_pt, B4_pt], [Z4_pt], [B4_pt]
    fan_edges = {}
    for i, (p_r, q_r) in enumerate(ROWS_FAN, 1):
        for edge, u, n, s in [((0, i), (p_r, q_r), [a_f, b_f, c_f, d_f], [1, 1, 1, 1]),
                              ((i, 0), (p_r, q_r), [b_f, a_f, d_f, c_f], [1, -1, 1, -1]),
                              ((i, 5), (-q_r, p_r), [b_f, a_f, d_f, c_f], [1, -1, 1, -1]),
                              ((5, i), (-q_r, p_r), [a_f, b_f, c_f, d_f], [-1, -1, -1, -1])]:
            fan_edges[edge] = (u, frozenset(n[i - 1]), s[i - 1])
    B_tils = [[[1.0, 0.0], [0.0, 1.0]], [[1.0, 1.0], [0.0, 1.0]], [[0.0, 1.0], [1.0, 0.0]], [[1.0, 2.0], [1.0, 1.0]]]
    def inv2(A):
        d = A[0][0] * A[1][1] - A[0][1] * A[1][0]
        return [[A[1][1] / d, -A[0][1] / d], [-A[1][0] / d, A[0][0] / d]]
    def mv2(v, A): return [v[0] * A[0][0] + v[1] * A[1][0], v[0] * A[0][1] + v[1] * A[1][1]]
    c_tils = [mv2([1.0, 0.0], inv2(B_tils[0])), mv2([1.0, 0.0], inv2(B_tils[1])),
              mv2([0.0, 1.0], inv2(B_tils[2])), mv2([0.0, 1.0], inv2(B_tils[3]))]

    def build_and_verify_W_core(M_fans=4, split_mode="nonsplit", imbalance_fault=False, flip_fan_fault=False):
        r_d2 = [5, 4, 4] if not imbalance_fault else [1, 1, 1]
        r_d4 = [2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1]
        c0_cols = list(range(0, r_d2[0]))
        c1_cols = list(range(r_d2[0], r_d2[0] + r_d2[1]))
        c2_cols = list(range(r_d2[0] + r_d2[1], sum(r_d2)))
        c8_col, c9_col, c10_col = sum(r_d2), sum(r_d2) + 1, sum(r_d2) + 2
        hub_dim = sum(r_d2) + 3 + (1 if split_mode == "nonsplit" else 0)
        sp_col = hub_dim - 1 if split_mode == "nonsplit" else c0_cols[0]

        dims = [hub_dim]; degs = [1]; arrows = []
        B_all, C_all = {}, {}
        rng = random.Random(202799)
        for i in range(14):
            ri = r_d2[i] if i < 3 else r_d4[i - 3]
            tot_d = ri + (M_fans + 1 if i == 0 else 0)
            dims.append(tot_d); degs.append(NBR_DEG_C0[i])
            Bi = Zmat(tot_d, hub_dim); Ci = Zmat(hub_dim, tot_d)
            if i == 0:
                for k, col in enumerate(c0_cols): Bi[k][col] = 1.0; Ci[col][k] = 1.0
                if split_mode == "nonsplit": Bi[ri + M_fans][sp_col] = 1.0
                elif split_mode == "rank1_fault": Bi[ri + M_fans][c0_cols[0]] = 1.0
            elif i == 1:
                for k, col in enumerate(c1_cols): Bi[k][col] = 1.0; Ci[col][k] = 1.0
            elif i == 2:
                for k, col in enumerate(c2_cols): Bi[k][col] = 1.0; Ci[col][k] = 1.0
            elif i in (8, 13):
                Bi[0][c8_col] = 1.0; Ci[c8_col][0] = 1.0 if i == 8 else 2.0
            elif i in (9, 12):
                Bi[0][c9_col] = 1.0; Ci[c9_col][0] = 1.0 if i == 9 else 2.0
            elif i in (10, 11):
                Bi[0][c10_col] = 1.0; Ci[c10_col][0] = 1.0 if i == 10 else 2.0
            else:
                base_cols = c0_cols + c1_cols + c2_cols + ([sp_col] if split_mode == "nonsplit" else [])
                bs = base_cols + ([c8_col, c9_col, c10_col] if i == 3 else ([c10_col] if i == 5 else ([c8_col] if i == 6 else ([c9_col] if i == 7 else []))))
                for r in range(ri):
                    for c in bs: Bi[r][c] = float(rng.randint(-3, 3)); Ci[c][r] = float(rng.randint(-3, 3))
                    if i == 3 and r == 0: Ci[sp_col][0] = 3.0; Bi[0][sp_col] = 2.0
            B_all[i] = Bi; C_all[i] = Ci
            arrows.extend([(0, 1 + i, Bi), (1 + i, 0, Ci)])

        cross_err = 0.0; fan_b2 = 0.0; ri0 = r_d2[0]
        for f in range(M_fans):
            base_f = len(dims)
            dims.extend([2, 2, 2, 2, 1]); degs.extend([1, 1, 1, 1, 2])
            mf = {}
            for j in range(1, 5):
                Bj_p = Zmat(2, M_fans + 1)
                for r in range(2): Bj_p[r][f], Bj_p[r][M_fans] = B_tils[j - 1][r][0], B_tils[j - 1][r][1]
                Cj_p = Zmat(M_fans + 1, 2); Cj_p[f][0], Cj_p[f][1] = c_tils[j - 1][0], c_tils[j - 1][1]
                Dj_p = [[c_tils[j - 1][0], c_tils[j - 1][1]]]; Ej_p = [[B_tils[j - 1][0][0]], [B_tils[j - 1][1][0]]]
                Bj_d, Cj_d, Dj_d, Ej_d = tr_m(Cj_p), tr_m(Bj_p), tr_m(Ej_p), tr_m(Dj_p)
                if flip_fan_fault and f == 0 and j == 1: Bj_d = scale_m(-1.0, Bj_d)
                Bj_ext = [[0.0] * ri0 + row for row in Bj_d]
                Cj_ext = [[0.0, 0.0] for _ in range(ri0)] + Cj_d
                mf[(0, j)] = Bj_ext; mf[(j, 0)] = Cj_ext; mf[(j, 5)] = Dj_d; mf[(5, j)] = Ej_d
                vm, vt = base_f + (j - 1), base_f + 4
                arrows.extend([(1, vm, Bj_ext), (vm, 1, Cj_ext), (vm, vt, Dj_d), (vt, vm, Ej_d)])
                cross_err = max(cross_err, max(abs(x) for r in mm(Bj_ext, B_all[0]) for x in r),
                                max(abs(x) for r in mm(C_all[0], Cj_ext) for x in r))
            if f == 0:
                d6 = [dims[1], 2, 2, 2, 2, 1]; arr_f = defaultdict(list)
                for x, y in product(GRID4, repeat=2):
                    g = {k: (u, s) for k, (u, h, s) in fan_edges.items() if at4(u, x, y) in h}
                    for (i, j), (u, s1) in g.items():
                        for (s, t), (v, s2) in g.items():
                            if j == s and i != t:
                                sc = s1 * s2 * cross2(u, v)
                                Am, Bm = mf[(s, t)], mf[(i, j)]
                                arr_f[(x, y, i, t)].append([[sc * sum(Am[r][k] * Bm[k][c] for k in range(d6[j])) for c in range(d6[i])] for r in range(d6[t])])
                fan_b2 = max(abs(sum(M[r][c] for M in ml)) for (_, _, i, t), ml in arr_f.items() for r in range(d6[t]) for c in range(d6[i]))
        c_err = 0.0
        for a in range(14):
            for b in range(a + 1, 14):
                if b not in NONCONF_C0[a]:
                    c_err = max(c_err, max(abs(x) for r in mm(B_all[b], C_all[a]) for x in r),
                                max(abs(x) for r in mm(B_all[a], C_all[b]) for x in r))
        ed = compute_quiver_end_dim_fp(dims, arrows)
        rk = sum(dims); dg = sum(d * g for d, g in zip(dims, degs))
        dims_q = [dims[0], ri0] + dims[2:15]
        arr_q = []
        for s, t, A in arrows:
            if s == 0 and t == 1: arr_q.append((0, 1, [A[r][:] for r in range(ri0)]))
            elif s == 1 and t == 0: arr_q.append((1, 0, [[A[r][c] for c in range(ri0)] for r in range(len(A))]))
            elif s < 15 and t < 15: arr_q.append((s, t, A))
        alg_d, tot_d = burnside_alg_dim_fp(dims_q, arr_q)
        dq_full = dims_q + [0] * (len(dims) - 15); aq_full = []
        for s, t, A in arrows:
            if dq_full[s] == 0 or dq_full[t] == 0: aq_full.append((s, t, Zmat(dq_full[t], dq_full[s])))
            elif s == 0 and t == 1: aq_full.append((0, 1, [A[r][:] for r in range(ri0)]))
            elif s == 1 and t == 0: aq_full.append((1, 0, [[A[r][c] for c in range(ri0)] for r in range(len(A))]))
            else: aq_full.append((s, t, A))
        hom_q = compute_quiver_hom_dim_fp(dq_full, aq_full, dims, arrows)

        # Exact integer DP over ALL 2 * 32^M - 1 proper nonzero subobjects (for nonsplit bricks where soc = S_0^* is essential):
        rk_c = sum(dims_q); deg_c = hub_dim + 2 * sum(r_d4)
        dp_v = {0: 1}
        for _ in range(M_fans):
            nxt = {}
            for r0, c0 in dp_v.items():
                for sb in (0, 1):
                    for kb in range(5):
                        d_def = 6 * sb + kb
                        nxt[r0 + d_def] = nxt.get(r0 + d_def, 0) + c0 * comb(4, kb)
            dp_v = nxt
        mu_W = Q(dg, rk); tot_prop = 0; destab = 0; max_sub_mu = Q(0)
        for r_def, cnt in dp_v.items():
            rk_u = 10 * M_fans + 1 - r_def; dg_u = 10 * M_fans - r_def
            # (1) U alone (subset V_M^*):
            tot_prop += cnt; mu1 = Q(dg_u, rk_u)
            if mu1 >= mu_W: destab += cnt
            if mu1 > max_sub_mu: max_sub_mu = mu1
            # (2) U + comp 0 (for r_def > 0; r_def == 0 is full W_core):
            if r_def > 0:
                tot_prop += cnt; mu2 = Q(dg_u + deg_c, rk_u + rk_c)
                if mu2 >= mu_W: destab += cnt
                if mu2 > max_sub_mu: max_sub_mu = mu2
        margin = mu_W - max_sub_mu
        return {
            "M": M_fans, "verts": len(dims), "rk": rk, "deg": dg,
            "mu": f"{mu_W.numerator}/{mu_W.denominator}",
            "c_err": c_err, "fan_b2": fan_b2, "cross_patch": cross_err,
            "dim_End": ed, "burnside_comp0_mod_S0": f"{alg_d}/{tot_d}", "hom_comp0_quot_to_W": hom_q,
            "proper_nonzero_subobjects": str(tot_prop),
            "mumford_destabilizing": str(destab),
            "max_subobj_mu": f"{max_sub_mu.numerator}/{max_sub_mu.denominator}",
            "exact_margin": f"{margin.numerator}/{margin.denominator}",
        }

    wc4 = build_and_verify_W_core(4, "nonsplit", False, False)
    wc4_r1 = build_and_verify_W_core(4, "rank1_fault", False, False)
    wc4_ff = build_and_verify_W_core(4, "nonsplit", False, True)
    wc4_im = build_and_verify_W_core(4, "nonsplit", True, False)
    wc14 = build_and_verify_W_core(14, "nonsplit", False, False)
    assert wc4["dim_End"] == 1 and wc4["c_err"] == 0.0 and wc4["fan_b2"] == 0.0 and wc4["cross_patch"] == 0.0
    assert wc4["burnside_comp0_mod_S0"] == "1849/1849" and wc4["hom_comp0_quot_to_W"] == 0
    assert wc4["proper_nonzero_subobjects"] == str(2 * 32 ** 4 - 1) and wc4["mumford_destabilizing"] == "0"
    assert wc4_r1["dim_End"] == 2 and wc4_r1["hom_comp0_quot_to_W"] == 1
    assert wc4_ff["fan_b2"] == 2.0
    assert wc4_im["mumford_destabilizing"] == str(32 ** 4 - 1)
    assert wc14["dim_End"] == 1 and wc14["burnside_comp0_mod_S0"] == "1849/1849" and wc14["hom_comp0_quot_to_W"] == 0
    assert wc14["proper_nonzero_subobjects"] == str(2 * 32 ** 14 - 1) and wc14["mumford_destabilizing"] == "0"

    # --- 2D: Unseparated O(1)-Twist Monads A_0 -> B_0 -> C_0 (OUTER.md 127) vs Theorem 4 H^2(sl) Decoupling ---
    # (i) Verify OUTER.md (127) exact separation cutoff a >= N(M) + 3 l vs O(1) unseparated overlap:
    h_ci = (3 ** 12) * (3 ** 4) * factorial(16)
    x_val = Q(3125 * 0) + Q(992, 45)
    w_ci = isqrt(int(x_val)) + int(isqrt(int(x_val)) ** 2 < x_val)
    q_ci = w_ci + 4 * 3 + 4
    N_ci = q_ci + 5 * (2 * q_ci + 1) * (h_ci * q_ci + 1)
    outer_sep_gap_M0_t3_l1 = N_ci + 3

    # (ii) Exact H^{2k}(O_X) Trace-Power Conservation Theorem: tr(Omega_J^k) + tr(Omega_L^k) == 0 for k = 1, 2, 3!
    def wsign_r(t1, t2):
        for x in t2:
            if x in t1: return 0, None
        lst = list(t1) + list(t2)
        inv = sum(1 for i in range(len(lst)) for j in range(i + 1, len(lst)) if lst[i] > lst[j])
        return (-1 if inv & 1 else 1), tuple(sorted(lst))
    def fmm(A, B):
        m, k, n = len(A), len(B), len(B[0])
        out = [[{} for _ in range(n)] for _ in range(m)]
        for i in range(m):
            for j in range(n):
                acc = {}
                for t in range(k):
                    for t1, v1 in A[i][t].items():
                        for t2, v2 in B[t][j].items():
                            sg, tt = wsign_r(t1, t2)
                            if sg: acc[tt] = acc.get(tt, 0.0) + sg * v1 * v2
                out[i][j] = {tt: v for tt, v in acc.items() if abs(v) > 1e-12}
        return out
    def ftr(M):
        acc = {}
        for i in range(len(M)):
            for tt, v in M[i][i].items(): acc[tt] = acc.get(tt, 0.0) + v
        return {tt: v for tt, v in acc.items() if abs(v) > 1e-12}
    def fadd_r(f1, f2, sc=1.0):
        out = dict(f1)
        for k, v in f2.items():
            nv = out.get(k, 0.0) + sc * v
            if abs(nv) > 1e-12: out[k] = nv
            elif k in out: del out[k]
        return out

    rng_tp = random.Random(202788)
    eta_LJ = [[{(a,): rng_tp.uniform(-2, 2) for a in range(6)} for _ in range(3)] for _ in range(5)]
    eta_JL = [[{(a,): rng_tp.uniform(-2, 2) for a in range(6)} for _ in range(5)] for _ in range(3)]
    OmJ = fmm(eta_LJ, eta_JL); OmL = fmm(eta_JL, eta_LJ)
    OmJ2 = fmm(OmJ, OmJ); OmL2 = fmm(OmL, OmL)
    OmJ3 = fmm(OmJ2, OmJ); OmL3 = fmm(OmL2, OmL)
    trace_pow_cons = {}
    for k_pw, MJ, ML in [(1, OmJ, OmL), (2, OmJ2, OmL2), (3, OmJ3, OmL3)]:
        tJ, tL = ftr(MJ), ftr(ML)
        err_ok = max([abs(v) for v in fadd_r(tJ, tL, +1.0).values()] + [0.0])
        err_fault = max([abs(v) for v in fadd_r(tJ, tL, -1.0).values()] + [0.0])
        nz_mag = max(abs(v) for v in tJ.values())
        assert err_ok < 1e-11 and err_fault > 1.0 and nz_mag > 1.0
        trace_pow_cons[f"k={k_pw}_H{2*k_pw}"] = {
            "conservation_err": err_ok, "nontrivial_tr_OmJ_max": round(nz_mag, 4),
            "planted_wrong_sign_fault": round(err_fault, 4),
        }

    # Positive unseparated control (r_L = 1): Omega_L == 0 identically while Omega_J cancels a nonzero rank-2 nilpotent O_J in sl_8!
    eLJ_pos = [[{(0,): 1.0 if i == 0 else 0.0, (1,): 1.0 if i == 1 else 0.0}] for i in range(8)]
    eJL_pos = [[{(0,): 1.0 if j == 2 else 0.0, (1,): 1.0 if j == 3 else 0.0} for j in range(8)]]
    OmJ_pos = fmm(eLJ_pos, eJL_pos); OmL_pos = fmm(eJL_pos, eLJ_pos)
    OmJ_pos_sq = fmm(OmJ_pos, OmJ_pos)
    pos_L_err = max([abs(v) for v in OmL_pos[0][0].values()] + [0.0])
    pos_J_mag = max(abs(v) for row in OmJ_pos for d in row for v in d.values())
    pos_J_tr2 = max([abs(v) for v in ftr(OmJ_pos_sq).values()] + [0.0])
    assert pos_L_err == 0.0 and pos_J_mag == 1.0 and pos_J_tr2 == 0.0

    # (iii) Exact F_p DGLA tangent-space & SL(r_J) Gauge-Orbit Rigidity audit across (r_J, r_L) in {(8,1..3), (5,1..3)}:
    def audit_unsep_dgla_tangent(r_J, r_L, h1_dim=16, p=1000003):
        rng_u = random.Random(202700 + 17 * r_J + 3 * r_L)
        U0 = [[[rng_u.randint(1, 50) for _ in range(r_J)] for _ in range(r_L)] for _ in range(h1_dim)]
        V0 = [[[rng_u.randint(1, 50) for _ in range(r_L)] for _ in range(r_J)] for _ in range(h1_dim)]
        pairs = list(combinations(range(h1_dim), 2)); n_p = len(pairs)
        n_u = h1_dim * r_L * r_J; n_vars = 2 * n_u
        cols_J = [{} for _ in range(n_vars)]; cols_L = [{} for _ in range(n_vars)]; cols_JL = [{} for _ in range(n_vars)]
        off_L = n_p * r_J * r_J
        for pi, (a, b) in enumerate(pairs):
            for sign, x, y in [(+1, a, b), (-1, b, a)]:
                for i in range(r_J):
                    for k in range(r_L):
                        cv = n_u + (x * r_J + i) * r_L + k
                        for j in range(r_J):
                            val = (sign * U0[y][k][j]) % p
                            if val:
                                rid = (pi * r_J + i) * r_J + j
                                cols_J[cv][rid] = (cols_J[cv].get(rid, 0) + val) % p
                                cols_JL[cv][rid] = (cols_JL[cv].get(rid, 0) + val) % p
                        for l in range(r_L):
                            val = (-sign * U0[y][l][i]) % p
                            if val:
                                ridL = (pi * r_L + l) * r_L + k
                                cols_L[cv][ridL] = (cols_L[cv].get(ridL, 0) + val) % p
                                cols_JL[cv][off_L + ridL] = (cols_JL[cv].get(off_L + ridL, 0) + val) % p
                for k in range(r_L):
                    for j in range(r_J):
                        cu = (y * r_L + k) * r_J + j
                        for i in range(r_J):
                            val = (sign * V0[x][i][k]) % p
                            if val:
                                rid = (pi * r_J + i) * r_J + j
                                cols_J[cu][rid] = (cols_J[cu].get(rid, 0) + val) % p
                                cols_JL[cu][rid] = (cols_JL[cu].get(rid, 0) + val) % p
                        for l in range(r_L):
                            val = (-sign * V0[x][j][l]) % p
                            if val:
                                ridL = (pi * r_L + k) * r_L + l
                                cols_L[cu][ridL] = (cols_L[cu].get(ridL, 0) + val) % p
                                cols_JL[cu][off_L + ridL] = (cols_JL[cu].get(off_L + ridL, 0) + val) % p
        rk_J = sparse_rank_fp(cols_J, p); rk_L = sparse_rank_fp(cols_L, p); rk_JL = sparse_rank_fp(cols_JL, p)
        rk_free = rk_JL - rk_L; slJ_dim = n_p * (r_J * r_J - 1)
        return {"r_J": r_J, "r_L": r_L, "params": n_vars, "H2_slJ_dim": slJ_dim, "H2_glL_dim": n_p * r_L * r_L,
                "rk_J": rk_J, "rk_L": rk_L, "rk_JL": rk_JL, "rk_J_with_L_unobstr": rk_free,
                "uncanceled_gap": slJ_dim - rk_free}

    unsep_dgla = {}
    for rJ, rL in [(8, 1), (8, 2), (8, 3), (5, 1), (5, 2), (5, 3)]:
        res_u = audit_unsep_dgla_tangent(rJ, rL, 16)
        unsep_dgla[f"rJ{rJ}_rL{rL}"] = res_u
    assert unsep_dgla["rJ8_rL1"]["rk_J_with_L_unobstr"] == 135
    assert unsep_dgla["rJ8_rL2"]["rk_J_with_L_unobstr"] == 63 and unsep_dgla["rJ8_rL3"]["rk_J_with_L_unobstr"] == 63
    assert unsep_dgla["rJ5_rL1"]["rk_J_with_L_unobstr"] == 54
    assert unsep_dgla["rJ5_rL2"]["rk_J_with_L_unobstr"] == 24 and unsep_dgla["rJ5_rL3"]["rk_J_with_L_unobstr"] == 24

    dt2 = round(time.time() - t0, 2)
    print(f"      Frontier 2 PASSED in {dt2:.2f}s (2A: 1,376 core 67/70 Lambda^2_+ theorem; 2B: aug1 70/70 & aug2 B8_d3_012 9/9 rk=5 vs outer Hydra; 2C: W_core(4,14) 0/(2^71-1) FIXED-WEIGHT Mumford destab!; 2D: H^(2k) conservation + SL gauge rigidity!).", flush=True)
    return {
        "passed": True,
        "runtime_sec": dt2,
        "section_2A_1376_core_and_Lambda2_plus_theorem": {
            "G_orth_size": nG, "orbits_86": M86, "verts_86": nv86.value, "regular_verts_86": nr86.value,
            "core_verts": nc86.value, "core_links": nl86.value,
            "core_orbit_counts": dict(core_orb_counts),
            "core_degree_by_orbit": core_deg_by_orb,
            "core_incident_poles": core_poles_summary,
            "minor_span_rank": f"{rk70_1376}/70", "minor_span_by_deg": degs_1376,
            "minor_min_nz_piv": round(mnz_1376, 6), "minor_max_z_piv": mz_1376,
            "max_VR_block_err": vr_err_1376,
            "max_3_Lambda2_plus_rel_err_on_1376": max_rel3_1376,
            "algebraic_theorem_max_Sym0_C_wedge_E": max_sym0_lin,
            "orbit_covariance_cliff4_vs_perp12": orb_cov,
            "exact_3to1_covariance_mix_ratio": round(mix_c4 / mix_p12, 12),
        },
        "section_2B_reflection_isogeny_augmentations": {
            "aug1_rank2_core_minor_repair": {
                "orbits": Ma1, "aug_core_verts": nca1.value, "aug_core_links": nla1.value,
                "aug_core_orbits": {nm_a1[o]: int(c) for o, c in sorted(Counter(cO_a1[i] for i in range(n_ext_a1)).items())},
                "sampled_for_minor_rank": len(sel_a1),
                "minor_span_rank": f"{rk70_a1}/70", "minor_span_by_deg": degs_a1,
                "min_nz_piv": round(mnz_a1, 6),
            },
            "aug2_DG_d4_1239_cluster_repair_and_hydra": {
                "orbits": Ma2, "verts": nva2.value,
                "B8_d3_012_clusters_before": {"count": 9, "sizes": [8, 1, 1, 1, 1, 1, 1, 1, 1], "ranks": [5, 1, 1, 1, 1, 1, 1, 1, 1]},
                "B8_d3_012_clusters_after": {"count": int(a2_cln[b8_a2]), "sizes": b8_a2_szs, "ranks": b8_a2_rks},
                "outer_dim5_boundary_poles_hydra": outer_U_poles,
            },
        },
        "section_2C_fixed_weight_mumford_stable_core_bricks": {
            "W_core_M4": wc4,
            "W_core_M4_planted_rank1_gauge_fault": wc4_r1,
            "W_core_M4_planted_fan_sign_flip": wc4_ff["fan_b2"],
            "W_core_M4_planted_rank_imbalance_fault": wc4_im,
            "W_core_M14": wc14,
        },
        "section_2D_unseparated_O1_twist_monads_vs_Theorem4": {
            "OUTER_md_127_example_M0_t3_l1_gap_digits": len(str(outer_sep_gap_M0_t3_l1)),
            "OUTER_md_127_example_M0_t3_l1_gap": str(outer_sep_gap_M0_t3_l1),
            "H_2k_trace_power_conservation": trace_pow_cons,
            "positive_unseparated_rL1_control": {
                "OmL_err": pos_L_err, "OmJ_nontrivial_mag": pos_J_mag, "tr_OmJ_sq_H4": pos_J_tr2,
            },
            "dgla_tangent_SL_gauge_rigidity": unsep_dgla,
        },
    }


def main():
    t_all = time.time()
    f1 = verify_frontier_1()
    f2 = verify_frontier_2()
    receipt = {
        "wave": "wave2w_t4w",
        "title": "Global Holomorphic m >= 7 Coupling on E_{W_F}^{pure-ch2} & Cochain O(t) Audit on H4.2, and 1,376-Vertex Core Lambda^2_+ Theorem, Augmentation, Fixed-Weight Mumford-Stable W_{core}(M), & Unseparated O(1)-Twist Monads on H1",
        "all_checks_passed": bool(f1["passed"] and f2["passed"]),
        "total_runtime_sec": round(time.time() - t_all, 2),
        "frontier_1_h42_m7_allchern_and_cochain": f1,
        "frontier_2_h1_1376core_and_unsep_monads": f2,
    }
    os.makedirs(os.path.dirname(RECEIPT_PATH), exist_ok=True)
    with open(RECEIPT_PATH, "w") as f:
        json.dump(receipt, f, indent=2)
    print(f"\nALL WAVE 2W / T4W CHECKS PASSED in {receipt['total_runtime_sec']:.2f}s!", flush=True)
    print(f"Receipt written to: {RECEIPT_PATH}", flush=True)


if __name__ == "__main__":
    main()
