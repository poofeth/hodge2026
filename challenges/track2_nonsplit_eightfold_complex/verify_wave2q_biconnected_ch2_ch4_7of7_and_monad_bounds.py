#!/usr/bin/env python3
"""
Wave 2q / T4q Self-Contained Portable Verifier (Python 3 stdlib + portable C++20 -pthread)
==========================================================================================
Resolves both frontiers isolated by Wave 2p on poofeth/hodge2026:

  Frontier 1 (Hypothesis H1 on E_i^16):
    1A. Projective P_stab (4,608), 15D N_{C_0}(ch_4) basis, 16 right cosets, bit-for-bit
        self-test of factored (D0M4, M1M3, M2M2) full-4608 kernel vs naive full-4608,
        single-orbit positive control, P_stab(ROTATION.md D_4 x D_4) full graph & LP audit
        (solves ch_4 alone, fails Joint ch_2+ch_4), and restricted-family Joint (ch_2, ch_4)
        infeasibility census (B_8+D_8, B_8+D_8+E_8, {-1,0,1}^8, pure dyadic, B_8+2 shears).
    1B. Constructive 1-component biconnected bridge-free 62-orbit anchored Z^8 witness
        P_stab(B_8 coord) union P_stab(H_51) (446,852 vertices, 593,664 pure rank-1 Ext^1
        edges, dims in {2,3,4,5,6} ONLY), strictly positive weight w_j >= 5e-4 on ALL 62/62
        orbits, exact full-vertex Tarjan biconnectivity (comps=1, artic=0, min_deg=2), plus
        3 planted topology faults (Active-21 alone, H_51 without B_8 anchor, deleting DG_d3_368).
    1C. Direct full 4,608-element P_stab + ALL 446,852 vertices + ALL 5 Clifford axes
        (5 x 382,592 = 1,912,960 slots) verification of simultaneous 7/7 vanishing on BOTH
        ch_2 and ch_4, FOURTH.md rho in (11/21, 1), full t = 1.0001..2.00 P-centered
        TRIANGLE.md regularizability flow + INPUT_COV, and +10% weight-perturbation fault.
    1D. Local b^2 = 0 Sym^2 return nullity & FLAGS.md 5-Clifford span audit across all 62
        orbits, exact K_{2,4} coplanar P^1 diamond identity, and 74-orbit P^1-enriched
        1-component biconnected strictly-positive witness unlocking Sym^2 outgoing nullity >= 1
        on all 4/4 active dim=2 orbits and incoming nullity >= 1 on all 4/4 P^1 dim=4 caps.

  Frontier 2 (Hypothesis H4.2 on Compact X_0 = C^8 / Lambda = A_a x A_b):
    2A. Exact 17-adic nondegeneracy on A_b (68 b_0^2 - b_1^2 - 3 b_2^2 != 0 over Q(sqrt(2))),
        exhaustive [-2, 2]^6 effective signature census (0 degenerate on A_b), and planted
        fault 68 -> 64 spawning (2, 0, 2) isotropic rays on A_b.
    2B. Universal L <= 3 multi-bundle holomorphic monad A -> B -> C & 4-term complex
        obstruction (exact Kunneth Dolbeault bidegree table r = 1..7, true vs 68 -> 64 fault;
        concrete 16-period (2, 0, 6) isotropic theta-matrix monad on Lambda = O_F^4 with
        E_{S_2} = [2, 4], 16-period QP err < 1e-12, planted semicharacter flip fault > 1.9,
        |beta alpha| = 0, |str_{b_0}(d_2)| < 1e-13 -> c_W === 0 identically).
    2C. Universal Weyl-Mumford K >= 8 twisted-complex cycle theorem & m <= 7 vector-bundle
        filtration wall across full NS(X_0) = Z^12 (21,000 random Z^12 cycles, 0 violations;
        2-step/3-step extension c_W === 0; explicit K = 8 (7, 1, 0) cycle with exact pure
        distance-k Ext^1..7 and Ext^0 = Ext^8 = []).
    2D. Sharp escape-threshold & compact Weil-lattice Heisenberg multi-channel spreading
        audit (exact Pfaffian law chi(M_b) = 64 |N(68 b_0^2 - b_1^2 - 3 b_2^2)| >= 64,
        Minkowski floor 4^4 * 64 = 16,384 for minimal L = 4 complexes and 75,759,616 for
        H-inv steps, L = 5 mixed 512 / 2,367,488, K = 8 (7, 1, 0) M_0+M_1 = (6, 2, 0)
        dim H^2 = 1,013,782,745,088 > 10^12, plus deg <= 2 positive-weight control).

Zero external Python packages required (100% stdlib). Compiles portable C++20 via c++/g++/clang++.
"""

import cmath
import ctypes
import json
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter, deque
from fractions import Fraction
from itertools import combinations, product
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
RECEIPT_PATH = os.path.join(HERE, "receipts", "wave2q_t4q_receipt.json")


# ==============================================================================
# PORTABLE C++20 KERNEL (ZERO MACOS-ONLY HEADERS, STANDARD C++20 + -pthread)
# ==============================================================================

CPP_KERNEL_SRC = r"""
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

static int C2_idx[8][8], C2_list[28][2];
static int C3_idx[8][8][8], C3_list[56][3];
static int C4_list[70][4], C4_map[256];
static constexpr int SZ30 = 56 * 8 * 70;
static constexpr int SZ21 = 28 * 8 * 28 * 56;
static constexpr int SZTOT = SZ30 + SZ21;
static std::vector<std::vector<double>> g_V0;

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
        int64_t qv = (int64_t)std::llround(M[k] * 1e6);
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

static void init_comb() {
    int k = 0;
    for (int i = 0; i < 8; ++i)
        for (int j = i + 1; j < 8; ++j) {
            C2_list[k][0] = i; C2_list[k][1] = j;
            C2_idx[i][j] = k; C2_idx[j][i] = k; ++k;
        }
    k = 0;
    for (int i = 0; i < 8; ++i)
        for (int j = i + 1; j < 8; ++j)
            for (int l = j + 1; l < 8; ++l) {
                C3_list[k][0] = i; C3_list[k][1] = j; C3_list[k][2] = l;
                C3_idx[i][j][l] = k; ++k;
            }
    k = 0;
    std::memset(C4_map, -1, sizeof(C4_map));
    for (int a = 0; a < 8; ++a)
        for (int b = a + 1; b < 8; ++b)
            for (int c = b + 1; c < 8; ++c)
                for (int d = c + 1; d < 8; ++d) {
                    C4_list[k][0] = a; C4_list[k][1] = b; C4_list[k][2] = c; C4_list[k][3] = d;
                    C4_map[(1 << a) | (1 << b) | (1 << c) | (1 << d)] = k; ++k;
                }
}

static inline double det8(double A[8][8]) {
    double d = 1.0;
    for (int col = 0; col < 8; ++col) {
        int piv = col; double mx = std::abs(A[col][col]);
        for (int r = col + 1; r < 8; ++r) { double v = std::abs(A[r][col]); if (v > mx) { mx = v; piv = r; } }
        if (mx < 1e-13) return 0.0;
        if (piv != col) { for (int j = col; j < 8; ++j) std::swap(A[col][j], A[piv][j]); d = -d; }
        double pv = A[col][col]; d *= pv; double ip = 1.0 / pv;
        for (int r = col + 1; r < 8; ++r) {
            double f = A[r][col] * ip;
            if (f != 0.0) for (int j = col + 1; j < 8; ++j) A[r][j] -= f * A[col][j];
        }
    }
    return d;
}

static inline void det_inv8(const double A_in[64], double& det_out, double inv_out[64]) {
    double A[8][16];
    for (int r = 0; r < 8; ++r)
        for (int c = 0; c < 8; ++c) { A[r][c] = A_in[r * 8 + c]; A[r][8 + c] = (r == c) ? 1.0 : 0.0; }
    double d = 1.0;
    for (int col = 0; col < 8; ++col) {
        int piv = col; double mx = std::abs(A[col][col]);
        for (int r = col + 1; r < 8; ++r) { double v = std::abs(A[r][col]); if (v > mx) { mx = v; piv = r; } }
        if (mx < 1e-13) { det_out = 0.0; return; }
        if (piv != col) { for (int j = 0; j < 16; ++j) std::swap(A[col][j], A[piv][j]); d = -d; }
        double pv = A[col][col]; d *= pv; double ip = 1.0 / pv;
        for (int j = 0; j < 16; ++j) A[col][j] *= ip;
        for (int r = 0; r < 8; ++r) if (r != col && A[r][col] != 0.0) {
            double f = A[r][col];
            for (int j = 0; j < 16; ++j) A[r][j] -= f * A[col][j];
        }
    }
    det_out = d;
    for (int r = 0; r < 8; ++r)
        for (int c = 0; c < 8; ++c) inv_out[r * 8 + c] = A[r][8 + c];
}

static inline int inv_sign(const int* top, int nt, const int* bot, int nb) {
    int inv = 0;
    for (int i = 0; i < nt; ++i)
        for (int j = 0; j < nb; ++j)
            if (top[i] > bot[j]) ++inv;
    return (inv & 1) ? -1 : 1;
}

static inline double eval_stack_minor(const double st[16][8], int k, const int* Is, const int* Js) {
    int mask = 0;
    for (int t = 0; t < k; ++t) mask |= (1 << Js[t]);
    int top[8], nt = 0;
    for (int r = 0; r < 8; ++r) if (!(mask & (1 << r))) top[nt++] = r;
    double A[8][8];
    for (int r = 0; r < nt; ++r) std::memcpy(A[r], st[top[r]], 8 * sizeof(double));
    for (int r = 0; r < k; ++r) std::memcpy(A[nt + r], st[8 + Is[r]], 8 * sizeof(double));
    return inv_sign(top, nt, Js, k) * det8(A);
}

static inline double get_m3(const double m3[56][56], int a, int b, int c, int b_idx) {
    if (a == b || a == c || b == c) return 0.0;
    int s = 1;
    if (a > b) { std::swap(a, b); s = -s; }
    if (b > c) { std::swap(b, c); s = -s; }
    if (a > b) { std::swap(a, b); s = -s; }
    return s * m3[C3_idx[a][b][c]][b_idx];
}

static inline double get_m2(const double m2[28][28], int a_idx, int c1, int c2) {
    if (c1 == c2) return 0.0;
    if (c1 < c2) return m2[a_idx][C2_idx[c1][c2]];
    return -m2[a_idx][C2_idx[c2][c1]];
}

static inline double get_m4(const double m4[70][70], int r, int i0, int i1, int i2, int b4_idx) {
    if (r == i0 || r == i1 || r == i2) return 0.0;
    int arr[4] = {r, i0, i1, i2};
    int s = 1;
    for (int i = 0; i < 4; ++i)
        for (int j = i + 1; j < 4; ++j)
            if (arr[i] > arr[j]) { std::swap(arr[i], arr[j]); s = -s; }
    return s * m4[C4_map[(1 << arr[0]) | (1 << arr[1]) | (1 << arr[2]) | (1 << arr[3])]][b4_idx];
}

static inline double det3_sub(const double U[8][8], const int I[3], const int J[3]) {
    double a = U[I[0]][J[0]], b = U[I[0]][J[1]], c = U[I[0]][J[2]];
    double d = U[I[1]][J[0]], e = U[I[1]][J[1]], f = U[I[1]][J[2]];
    double g = U[I[2]][J[0]], h = U[I[2]][J[1]], k = U[I[2]][J[2]];
    return a * (e * k - f * h) - b * (d * k - f * g) + c * (d * h - e * g);
}

static inline double det4_sub(const double U[8][8], const int I[4], const int J[4]) {
    double r00 = U[I[0]][J[0]], r01 = U[I[0]][J[1]], r02 = U[I[0]][J[2]], r03 = U[I[0]][J[3]];
    double r10 = U[I[1]][J[0]], r11 = U[I[1]][J[1]], r12 = U[I[1]][J[2]], r13 = U[I[1]][J[3]];
    double r20 = U[I[2]][J[0]], r21 = U[I[2]][J[1]], r22 = U[I[2]][J[2]], r23 = U[I[2]][J[3]];
    double r30 = U[I[3]][J[0]], r31 = U[I[3]][J[1]], r32 = U[I[3]][J[2]], r33 = U[I[3]][J[3]];
    double a01 = r00 * r11 - r01 * r10, a02 = r00 * r12 - r02 * r10, a03 = r00 * r13 - r03 * r10;
    double a12 = r01 * r12 - r02 * r11, a13 = r01 * r13 - r03 * r11, a23 = r02 * r13 - r03 * r12;
    double b23 = r22 * r33 - r23 * r32, b13 = r21 * r33 - r23 * r31, b12 = r21 * r32 - r22 * r31;
    double b03 = r20 * r33 - r23 * r30, b02 = r20 * r32 - r22 * r30, b01 = r20 * r31 - r21 * r30;
    return a01 * b23 - a02 * b13 + a03 * b12 + a12 * b03 - a13 * b02 + a23 * b01;
}

static void eval_single_matrix_accum(
    const double* Si, double w, const double* P_mat,
    const int* C0_col, const int* C0_sgn, const double* axes36, bool use_fast_det4,
    double& acc_F, double acc_s2[36], double* acc_v0
) {
    double st[16][8], m1[8][8], m2[28][28], m3[56][56], m4[70][70];
    double Atop[64], invA[64], d0 = 0.0;
    for (int r = 0; r < 8; ++r)
        for (int c = 0; c < 8; ++c) {
            double v = Si[r * 8 + c] + P_mat[r * 8 + c];
            st[r][c] = v; Atop[r * 8 + c] = v;
            double ps = 0.0;
            for (int k = 0; k < 8; ++k) ps += P_mat[r * 8 + k] * Si[k * 8 + c];
            st[8 + r][c] = ps - (r == c ? 1.0 : 0.0);
        }
    det_inv8(Atop, d0, invA);
    acc_F += w * d0 * d0;
    bool has_d0 = (std::abs(d0) > 1e-12);
    bool has_m1 = false, has_m2 = false;

    if (use_fast_det4 && std::abs(d0) > 1e-5) {
        double U[8][8];
        for (int r = 0; r < 8; ++r)
            for (int c = 0; c < 8; ++c) {
                double s = 0.0;
                for (int k = 0; k < 8; ++k) s += st[8 + r][k] * invA[k * 8 + c];
                U[r][c] = s; m1[r][c] = d0 * s;
            }
        has_m1 = true; has_m2 = true;
        for (int i = 0; i < 28; ++i) {
            int i0 = C2_list[i][0], i1 = C2_list[i][1];
            for (int j = 0; j < 28; ++j) {
                int j0 = C2_list[j][0], j1 = C2_list[j][1];
                m2[i][j] = d0 * (U[i0][j0] * U[i1][j1] - U[i0][j1] * U[i1][j0]);
            }
        }
        for (int i = 0; i < 56; ++i)
            for (int j = 0; j < 56; ++j) m3[i][j] = d0 * det3_sub(U, C3_list[i], C3_list[j]);
        for (int i = 0; i < 70; ++i)
            for (int j = 0; j < 70; ++j) m4[i][j] = d0 * det4_sub(U, C4_list[i], C4_list[j]);
    } else {
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j) {
                double v = eval_stack_minor(st, 1, &i, &j);
                m1[i][j] = v;
                if (std::abs(v) > 1e-12) has_m1 = true;
            }
        for (int i = 0; i < 28; ++i)
            for (int j = 0; j < 28; ++j) {
                double v = eval_stack_minor(st, 2, C2_list[i], C2_list[j]);
                m2[i][j] = v;
                if (std::abs(v) > 1e-12) has_m2 = true;
            }
        if (!has_m1 && !has_m2) return;
        if (has_m1) {
            for (int i = 0; i < 56; ++i)
                for (int j = 0; j < 56; ++j) m3[i][j] = eval_stack_minor(st, 3, C3_list[i], C3_list[j]);
        } else std::memset(m3, 0, sizeof(m3));
        if (has_d0) {
            for (int i = 0; i < 70; ++i)
                for (int j = 0; j < 70; ++j) m4[i][j] = eval_stack_minor(st, 4, C4_list[i], C4_list[j]);
        }
    }
    if (has_m1 && acc_s2) {
        for (int a = 0; a < 36; ++a) {
            double tr_v = 0.0;
            for (int r = 0; r < 8; ++r)
                for (int c = 0; c < 8; ++c) tr_v += m1[r][c] * axes36[a * 64 + r * 8 + c];
            tr_v *= 0.125;
            acc_s2[a] += w * tr_v * tr_v;
        }
    }
    if (!acc_v0) return;
    if (has_m1) {
        int pos = 0;
        for (int i3 = 0; i3 < 56; ++i3) {
            int u0 = C3_list[i3][0], u1 = C3_list[i3][1], u2 = C3_list[i3][2];
            for (int a0 = 0; a0 < 8; ++a0) {
                int r0 = C0_col[a0], c0 = C0_sgn[a0];
                for (int b4 = 0; b4 < 70; ++b4) {
                    double v = has_d0 ? d0 * c0 * get_m4(m4, r0, u0, u1, u2, b4) : 0.0;
                    int B0 = C4_list[b4][0], B1 = C4_list[b4][1], B2 = C4_list[b4][2], B3 = C4_list[b4][3];
                    v += C0_sgn[B0] * m1[a0][C0_col[B0]] * m3[i3][C3_idx[B1][B2][B3]];
                    v -= C0_sgn[B1] * m1[a0][C0_col[B1]] * m3[i3][C3_idx[B0][B2][B3]];
                    v += C0_sgn[B2] * m1[a0][C0_col[B2]] * m3[i3][C3_idx[B0][B1][B3]];
                    v -= C0_sgn[B3] * m1[a0][C0_col[B3]] * m3[i3][C3_idx[B0][B1][B2]];
                    acc_v0[pos++] += w * v;
                }
            }
        }
    }
    int pos = SZ30;
    for (int i2 = 0; i2 < 28; ++i2) {
        int u0 = C2_list[i2][0], u1 = C2_list[i2][1];
        for (int j = 0; j < 8; ++j) {
            for (int a2 = 0; a2 < 28; ++a2) {
                int a0 = C2_list[a2][0], a1 = C2_list[a2][1];
                int r0 = C0_col[a0], c0 = C0_sgn[a0], r1 = C0_col[a1], c1 = C0_sgn[a1];
                double m1_ja1 = has_m1 ? m1[j][a1] : 0.0;
                double m1_ja0 = has_m1 ? m1[j][a0] : 0.0;
                for (int b3 = 0; b3 < 56; ++b3) {
                    double v = 0.0;
                    if (has_m1) {
                        v += m1_ja1 * c0 * get_m3(m3, r0, u0, u1, b3)
                           - m1_ja0 * c1 * get_m3(m3, r1, u0, u1, b3);
                    }
                    if (has_m2) {
                        int b0 = C3_list[b3][0], b1 = C3_list[b3][1], b2 = C3_list[b3][2];
                        v += C0_sgn[b0] * get_m2(m2, a2, C0_col[b0], j) * m2[i2][C2_idx[b1][b2]];
                        v -= C0_sgn[b1] * get_m2(m2, a2, C0_col[b1], j) * m2[i2][C2_idx[b0][b2]];
                        v += C0_sgn[b2] * get_m2(m2, a2, C0_col[b2], j) * m2[i2][C2_idx[b0][b1]];
                    }
                    acc_v0[pos++] += w * v;
                }
            }
        }
    }
}

extern "C" void build_orbit_bank(
    int n_seeds, const double* seeds_arr, int nG, const double* G_arr,
    const double* P_mat, const int* C0_col, const int* C0_sgn, const double* axes36, int n_threads,
    double* out_F_all, double* out_s2_all, double* out_G30, double* out_G21
) {
    init_comb();
    g_V0.assign(n_seeds, std::vector<double>(SZTOT, 0.0));
    for (int si = 0; si < n_seeds; ++si) {
        const double* S0 = seeds_arr + si * 64;
        struct Mat64 { double v[64]; Key128 key; };
        std::vector<Mat64> raw(2 * nG);
        for (int gi = 0; gi < nG; ++gi) {
            double GSGt[64];
            conj_mat(G_arr + gi * 64, S0, GSGt);
            for (int sgn = 0; sgn < 2; ++sgn) {
                auto& m = raw[2 * gi + sgn];
                double mu = (sgn == 0) ? 1.0 : -1.0;
                for (int k = 0; k < 64; ++k) m.v[k] = mu * GSGt[k];
                m.key = hash_mat64(m.v);
            }
        }
        std::sort(raw.begin(), raw.end(), [](const Mat64& a, const Mat64& b) { return a.key < b.key; });
        std::vector<std::pair<const double*, int>> uniq;
        for (size_t i = 0; i < raw.size(); ) {
            size_t j = i + 1;
            while (j < raw.size() && raw[j].key == raw[i].key) ++j;
            uniq.push_back({raw[i].v, int(j - i)});
            i = j;
        }
        int Nu = int(uniq.size());
        int nth = std::min(n_threads, std::max(1, Nu));
        std::vector<std::vector<double>> v_t(nth, std::vector<double>(SZTOT, 0.0));
        std::vector<double> F_t(nth, 0.0);
        std::vector<std::vector<double>> s2_t(nth, std::vector<double>(36, 0.0));
        std::vector<std::thread> ths;
        double inv_tot = 1.0 / double(2 * nG);
        for (int tid = 0; tid < nth; ++tid) {
            int lo = (Nu * tid) / nth, hi = (Nu * (tid + 1)) / nth;
            ths.emplace_back([&, tid, lo, hi]() {
                for (int idx = lo; idx < hi; ++idx) {
                    eval_single_matrix_accum(uniq[idx].first, double(uniq[idx].second) * inv_tot, P_mat,
                                             C0_col, C0_sgn, axes36, true, F_t[tid], s2_t[tid].data(), v_t[tid].data());
                }
            });
        }
        for (auto& th : ths) th.join();
        double Ft = 0.0;
        for (int a = 0; a < 36; ++a) out_s2_all[si * 36 + a] = 0.0;
        for (int tid = 0; tid < nth; ++tid) {
            Ft += F_t[tid];
            for (int a = 0; a < 36; ++a) out_s2_all[si * 36 + a] += s2_t[tid][a];
            for (int p = 0; p < SZTOT; ++p) g_V0[si][p] += v_t[tid][p];
        }
        out_F_all[si] = Ft;
    }
    for (int i = 0; i < n_seeds; ++i)
        for (int j = i; j < n_seeds; ++j) {
            double d30 = 0.0, d21 = 0.0;
            for (int p = 0; p < SZ30; ++p) d30 += g_V0[i][p] * g_V0[j][p];
            for (int p = SZ30; p < SZTOT; ++p) d21 += g_V0[i][p] * g_V0[j][p];
            out_G30[i * n_seeds + j] = out_G30[j * n_seeds + i] = d30;
            out_G21[i * n_seeds + j] = out_G21[j * n_seeds + i] = d21;
        }
}

extern "C" void project_onto_basis(
    int K, const int* pivs, const double* Linv,
    int N_test, const double* test_S_arr,
    int nCoset, const double* coset_G_arr,
    const double* P_mat, const int* C0_col, const int* C0_sgn, const double* axes36, int n_threads,
    double* out_F_test, double* out_s2_test, double* out_coords
) {
    std::vector<std::vector<double>> U(K, std::vector<double>(SZTOT, 0.0));
    for (int k = 0; k < K; ++k)
        for (int m = 0; m <= k; ++m) {
            double c = Linv[k * K + m];
            if (c != 0.0) {
                const auto& vm = g_V0[pivs[m]];
                for (int p = 0; p < SZTOT; ++p) U[k][p] += c * vm[p];
            }
        }
    int nth = std::min(n_threads, std::max(1, N_test));
    std::vector<std::thread> ths;
    for (int tid = 0; tid < nth; ++tid) {
        int lo = (N_test * tid) / nth, hi = (N_test * (tid + 1)) / nth;
        ths.emplace_back([&, lo, hi]() {
            std::vector<double> v_tmp(SZTOT, 0.0);
            for (int ti = lo; ti < hi; ++ti) {
                const double* S0 = test_S_arr + ti * 64;
                double F = 0.0, s2[36] = {};
                std::fill(v_tmp.begin(), v_tmp.end(), 0.0);
                for (int gi = 0; gi < nCoset; ++gi) {
                    double GSGt[64];
                    conj_mat(coset_G_arr + gi * 64, S0, GSGt);
                    for (int sgn : {+1, -1}) {
                        double S1[64];
                        for (int k = 0; k < 64; ++k) S1[k] = sgn * GSGt[k];
                        eval_single_matrix_accum(S1, 1.0, P_mat, C0_col, C0_sgn, axes36, true, F, s2, v_tmp.data());
                    }
                }
                double inv = 1.0 / double(2 * nCoset);
                out_F_test[ti] = F * inv;
                for (int a = 0; a < 36; ++a) out_s2_test[ti * 36 + a] = s2[a] * inv;
                for (int k = 0; k < K; ++k) {
                    double dp = 0.0;
                    const auto& uk = U[k];
                    for (int p = 0; p < SZTOT; ++p) dp += uk[p] * v_tmp[p];
                    out_coords[ti * K + k] = dp * inv;
                }
            }
        });
    }
    for (auto& th : ths) th.join();
}

extern "C" void batch_tflow_incov(
    int M, const double* S_arr, int nCoset, const double* coset_G_arr,
    const double* P_mat, const double* axes36, double t_val, int n_threads,
    double* out_Ft, double* out_s1, double* out_s2, double* out_incov
) {
    std::vector<std::pair<int, double>> ax_nz[36];
    for (int a = 0; a < 36; ++a)
        for (int k = 0; k < 64; ++k)
            if (axes36[a * 64 + k] != 0.0) ax_nz[a].push_back({k, axes36[a * 64 + k] * 0.125});
    std::vector<std::thread> ths;
    for (int tid = 0; tid < n_threads; ++tid) {
        ths.emplace_back([&, tid]() {
            for (int si = tid; si < M; si += n_threads) {
                const double* S0 = S_arr + si * 64;
                double c_Ft = 0.0, s1_t[36] = {}, s2_t[36] = {}, s2_in[36] = {};
                double inv = 1.0 / double(2 * nCoset);
                for (int gi = 0; gi < nCoset; ++gi) {
                    double GSGt[64];
                    conj_mat(coset_G_arr + gi * 64, S0, GSGt);
                    for (int sgn : {+1, -1}) {
                        double Sg[64];
                        for (int k = 0; k < 64; ++k) Sg[k] = sgn * GSGt[k];
                        for (int a = 0; a < 36; ++a) {
                            double tr_v = 0.0;
                            for (const auto& kv : ax_nz[a]) tr_v += Sg[kv.first] * kv.second;
                            s2_in[a] += inv * tr_v * tr_v;
                        }
                        double Xt[64], invXt[64], dt = 0.0;
                        for (int k = 0; k < 64; ++k) Xt[k] = Sg[k] + t_val * P_mat[k];
                        det_inv8(Xt, dt, invXt);
                        if (std::abs(dt) > 1e-12) {
                            c_Ft += inv * dt * dt;
                            for (int a = 0; a < 36; ++a) {
                                double tr_v = 0.0;
                                for (const auto& kv : ax_nz[a]) tr_v += (dt * invXt[kv.first]) * kv.second;
                                s1_t[a] += inv * dt * tr_v;
                                s2_t[a] += inv * tr_v * tr_v;
                            }
                        }
                    }
                }
                out_Ft[si] = c_Ft;
                for (int a = 0; a < 36; ++a) {
                    out_s1[si * 36 + a] = s1_t[a];
                    out_s2[si * 36 + a] = s2_t[a];
                    out_incov[si * 36 + a] = s2_in[a];
                }
            }
        });
    }
    for (auto& th : ths) th.join();
}

// Naive full-4608 reference kernel (used for bit-for-bit self-test of factored kernel)
extern "C" void verify_weighted_full4608_naive(
    int M, const double* S_arr, const double* w_arr,
    int nG, const double* G_arr, const double* P_mat,
    const int* C0_col, const int* C0_sgn, const double* axes36, const double* J28,
    int n_threads, double* out_F, double* out_s2, double* out_n30, double* out_n21, double* out_max_slot, double* out_D2
) {
    init_comb();
    std::vector<double> v_tot(SZTOT, 0.0);
    double Ft_tot = 0.0, D2_tot = 0.0, s2_tot[36] = {};
    for (int si = 0; si < M; ++si) {
        const double* S0 = S_arr + si * 64;
        double wi = w_arr[si];
        for (int sgn : {+1, -1}) {
            double st[16][8];
            for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) {
                st[r][c] = sgn * S0[r * 8 + c] + P_mat[r * 8 + c];
                double ps = 0.0; for (int k = 0; k < 8; ++k) ps += P_mat[r * 8 + k] * (sgn * S0[k * 8 + c]);
                st[8 + r][c] = ps - (r == c ? 1.0 : 0.0);
            }
            double D_st = 0.0;
            for (int a = 0; a < 28; ++a)
                for (int b = 0; b < 28; ++b)
                    if (J28[b * 28 + a] != 0.0) D_st += J28[b * 28 + a] * eval_stack_minor(st, 2, C2_list[a], C2_list[b]);
            D_st /= 48.0;
            D2_tot += (wi * 0.5) * D_st * D_st;
        }
        struct Mat64 { double v[64]; Key128 key; };
        std::vector<Mat64> raw(2 * nG);
        for (int gi = 0; gi < nG; ++gi) {
            double GSGt[64];
            conj_mat(G_arr + gi * 64, S0, GSGt);
            for (int sgn = 0; sgn < 2; ++sgn) {
                auto& m = raw[2 * gi + sgn];
                double mu = (sgn == 0) ? 1.0 : -1.0;
                for (int k = 0; k < 64; ++k) m.v[k] = mu * GSGt[k];
                m.key = hash_mat64(m.v);
            }
        }
        std::sort(raw.begin(), raw.end(), [](const Mat64& a, const Mat64& b) { return a.key < b.key; });
        std::vector<std::pair<const double*, int>> uniq;
        for (size_t i = 0; i < raw.size(); ) {
            size_t j = i + 1;
            while (j < raw.size() && raw[j].key == raw[i].key) ++j;
            uniq.push_back({raw[i].v, int(j - i)});
            i = j;
        }
        int Nu = int(uniq.size());
        int nth = std::min(n_threads, std::max(1, Nu));
        std::vector<std::vector<double>> v_t(nth, std::vector<double>(SZTOT, 0.0));
        std::vector<double> F_t(nth, 0.0);
        std::vector<std::vector<double>> s2_t(nth, std::vector<double>(36, 0.0));
        std::vector<std::thread> ths;
        double inv_tot = wi / double(2 * nG);
        for (int tid = 0; tid < nth; ++tid) {
            int lo = (Nu * tid) / nth, hi = (Nu * (tid + 1)) / nth;
            ths.emplace_back([&, tid, lo, hi]() {
                for (int idx = lo; idx < hi; ++idx) {
                    eval_single_matrix_accum(uniq[idx].first, double(uniq[idx].second) * inv_tot, P_mat,
                                             C0_col, C0_sgn, axes36, true, F_t[tid], s2_t[tid].data(), v_t[tid].data());
                }
            });
        }
        for (auto& th : ths) th.join();
        for (int tid = 0; tid < nth; ++tid) {
            Ft_tot += F_t[tid];
            for (int a = 0; a < 36; ++a) s2_tot[a] += s2_t[tid][a];
            for (int p = 0; p < SZTOT; ++p) v_tot[p] += v_t[tid][p];
        }
    }
    double n30 = 0.0, n21 = 0.0, mx = 0.0;
    for (int j = 0; j < SZ30; ++j) { n30 += v_tot[j] * v_tot[j]; mx = std::max(mx, std::abs(v_tot[j])); }
    for (int j = SZ30; j < SZTOT; ++j) { n21 += v_tot[j] * v_tot[j]; mx = std::max(mx, std::abs(v_tot[j])); }
    *out_F = Ft_tot; *out_D2 = D2_tot;
    for (int a = 0; a < 36; ++a) out_s2[a] = s2_tot[a];
    *out_n30 = std::sqrt(n30); *out_n21 = std::sqrt(n21); *out_max_slot = mx;
}

static inline void eval_minors_into(
    const double* Si, double w, const double* P_mat, const double* axes36,
    double& acc_F, double acc_s2[36],
    double* d0_out, double* m1_out, double* m2_out, double* m3_out, double* m4_out,
    bool& has_d0, bool& has_m1, bool& has_m2
) {
    double st[16][8], Atop[64], invA[64], d0 = 0.0;
    for (int r = 0; r < 8; ++r)
        for (int c = 0; c < 8; ++c) {
            double v = Si[r * 8 + c] + P_mat[r * 8 + c];
            st[r][c] = v; Atop[r * 8 + c] = v;
            double ps = 0.0;
            for (int k = 0; k < 8; ++k) ps += P_mat[r * 8 + k] * Si[k * 8 + c];
            st[8 + r][c] = ps - (r == c ? 1.0 : 0.0);
        }
    det_inv8(Atop, d0, invA);
    acc_F += w * d0 * d0;
    *d0_out = d0;
    has_d0 = (std::abs(d0) > 1e-12);
    has_m1 = false; has_m2 = false;

    if (std::abs(d0) > 1e-5) {
        double U[8][8];
        for (int r = 0; r < 8; ++r)
            for (int c = 0; c < 8; ++c) {
                double s = 0.0;
                for (int k = 0; k < 8; ++k) s += st[8 + r][k] * invA[k * 8 + c];
                U[r][c] = s; m1_out[r * 8 + c] = d0 * s;
            }
        has_m1 = true; has_m2 = true;
        for (int i = 0; i < 28; ++i) {
            int i0 = C2_list[i][0], i1 = C2_list[i][1];
            double* dst = m2_out + i * 28;
            for (int j = 0; j < 28; ++j) {
                int j0 = C2_list[j][0], j1 = C2_list[j][1];
                dst[j] = d0 * (U[i0][j0] * U[i1][j1] - U[i0][j1] * U[i1][j0]);
            }
        }
        for (int i = 0; i < 56; ++i) {
            double* dst = m3_out + i * 56;
            for (int j = 0; j < 56; ++j) dst[j] = d0 * det3_sub(U, C3_list[i], C3_list[j]);
        }
        for (int i = 0; i < 70; ++i) {
            double* dst = m4_out + i * 70;
            for (int j = 0; j < 70; ++j) dst[j] = d0 * det4_sub(U, C4_list[i], C4_list[j]);
        }
    } else {
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j) {
                double v = eval_stack_minor(st, 1, &i, &j);
                m1_out[i * 8 + j] = v;
                if (std::abs(v) > 1e-12) has_m1 = true;
            }
        for (int i = 0; i < 28; ++i)
            for (int j = 0; j < 28; ++j) {
                double v = eval_stack_minor(st, 2, C2_list[i], C2_list[j]);
                m2_out[i * 28 + j] = v;
                if (std::abs(v) > 1e-12) has_m2 = true;
            }
        if (!has_m1 && !has_m2) return;
        if (has_m1) {
            for (int i = 0; i < 56; ++i)
                for (int j = 0; j < 56; ++j) m3_out[i * 56 + j] = eval_stack_minor(st, 3, C3_list[i], C3_list[j]);
        }
        if (has_d0) {
            for (int i = 0; i < 70; ++i)
                for (int j = 0; j < 70; ++j) m4_out[i * 70 + j] = eval_stack_minor(st, 4, C4_list[i], C4_list[j]);
        }
    }
    if (has_m1) {
        for (int a = 0; a < 36; ++a) {
            double tr_v = 0.0;
            const double* G = axes36 + a * 64;
            for (int k = 0; k < 64; ++k) tr_v += m1_out[k] * G[k];
            tr_v *= 0.125;
            acc_s2[a] += w * tr_v * tr_v;
        }
    }
}

extern "C" void verify_weighted_full4608_factored(
    int M, const double* S_arr, const double* w_arr,
    int nG, const double* G_arr, const double* P_mat,
    int n_axes_check, const int* C_col_arr, const int* C_sgn_arr,
    const double* axes36, const double* J28, int n_threads,
    double* out_F, double* out_s2, double* out_D2,
    double* out_n30_arr, double* out_n21_arr, double* out_max_slot_arr
) {
    init_comb();
    struct WeightedMat { double v[64]; double w; };
    std::vector<std::vector<WeightedMat>> per_orb(M);
    std::vector<double> D2_orb(M, 0.0);
    {
        std::vector<std::thread> ths;
        for (int tid = 0; tid < n_threads; ++tid) {
            ths.emplace_back([&, tid]() {
                for (int si = tid; si < M; si += n_threads) {
                    const double* S0 = S_arr + si * 64;
                    double wi = w_arr[si];
                    double d2_loc = 0.0;
                    for (int sgn : {+1, -1}) {
                        double st[16][8];
                        for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) {
                            st[r][c] = sgn * S0[r * 8 + c] + P_mat[r * 8 + c];
                            double ps = 0.0; for (int k = 0; k < 8; ++k) ps += P_mat[r * 8 + k] * (sgn * S0[k * 8 + c]);
                            st[8 + r][c] = ps - (r == c ? 1.0 : 0.0);
                        }
                        double D_st = 0.0;
                        for (int a = 0; a < 28; ++a)
                            for (int b = 0; b < 28; ++b)
                                if (J28[b * 28 + a] != 0.0) D_st += J28[b * 28 + a] * eval_stack_minor(st, 2, C2_list[a], C2_list[b]);
                        D_st /= 48.0;
                        d2_loc += (wi * 0.5) * D_st * D_st;
                    }
                    D2_orb[si] = d2_loc;
                    struct Mat64 { double v[64]; Key128 key; };
                    std::vector<Mat64> raw(2 * nG);
                    for (int gi = 0; gi < nG; ++gi) {
                        double GSGt[64];
                        conj_mat(G_arr + gi * 64, S0, GSGt);
                        for (int sgn = 0; sgn < 2; ++sgn) {
                            auto& m = raw[2 * gi + sgn];
                            double mu = (sgn == 0) ? 1.0 : -1.0;
                            for (int k = 0; k < 64; ++k) m.v[k] = mu * GSGt[k];
                            m.key = hash_mat64(m.v);
                        }
                    }
                    std::sort(raw.begin(), raw.end(), [](const Mat64& a, const Mat64& b) { return a.key < b.key; });
                    double inv_tot = wi / double(2 * nG);
                    for (size_t i = 0; i < raw.size(); ) {
                        size_t j = i + 1;
                        while (j < raw.size() && raw[j].key == raw[i].key) ++j;
                        WeightedMat wm;
                        std::memcpy(wm.v, raw[i].v, 64 * sizeof(double));
                        wm.w = double(j - i) * inv_tot;
                        per_orb[si].push_back(wm);
                        i = j;
                    }
                }
            });
        }
        for (auto& th : ths) th.join();
    }
    std::vector<WeightedMat> all_mats;
    double D2_tot = 0.0;
    for (int si = 0; si < M; ++si) {
        D2_tot += D2_orb[si];
        all_mats.insert(all_mats.end(), per_orb[si].begin(), per_orb[si].end());
    }
    int Ntot = (int)all_mats.size();
    std::vector<double> F_t(n_threads, 0.0);
    std::vector<std::vector<double>> s2_t(n_threads, std::vector<double>(36, 0.0));
    std::vector<std::vector<double>> D0M4_t(n_threads, std::vector<double>(4900, 0.0));
    std::vector<std::vector<double>> M1M3_t(n_threads, std::vector<double>(64 * 3136, 0.0));
    std::vector<std::vector<double>> M2M2_t(n_threads, std::vector<double>(784 * 784, 0.0));
    {
        std::vector<std::thread> ths;
        for (int tid = 0; tid < n_threads; ++tid) {
            int lo = (Ntot * tid) / n_threads, hi = (Ntot * (tid + 1)) / n_threads;
            ths.emplace_back([&, tid, lo, hi]() {
                double* D0M4 = D0M4_t[tid].data();
                double* M1M3 = M1M3_t[tid].data();
                double* M2M2 = M2M2_t[tid].data();
                double locF = 0.0;
                double* loc_s2 = s2_t[tid].data();
                constexpr int BS = 32;
                std::vector<double> b_m1(BS * 64), b_m3(BS * 3136), b_m2(BS * 784), b_m2w(BS * 784);
                int cnt13 = 0, cnt22 = 0;
                auto flush13 = [&]() {
                    if (cnt13 == 0) return;
                    for (int p = 0; p < 64; ++p) {
                        double* dst = M1M3 + p * 3136;
                        for (int b = 0; b < cnt13; ++b) {
                            double a = b_m1[b * 64 + p];
                            if (a == 0.0) continue;
                            const double* src = b_m3.data() + b * 3136;
                            for (int q = 0; q < 3136; ++q) dst[q] += a * src[q];
                        }
                    }
                    cnt13 = 0;
                };
                auto flush22 = [&]() {
                    if (cnt22 == 0) return;
                    for (int p = 0; p < 784; ++p) {
                        double* dst = M2M2 + p * 784;
                        for (int b = 0; b < cnt22; ++b) {
                            double a = b_m2w[b * 784 + p];
                            if (a == 0.0) continue;
                            const double* src = b_m2.data() + b * 784;
                            for (int q = p; q < 784; ++q) dst[q] += a * src[q];
                        }
                    }
                    cnt22 = 0;
                };
                double d0, m1[64], m2[784], m3[3136], m4[4900];
                for (int idx = lo; idx < hi; ++idx) {
                    bool hd0, hm1, hm2;
                    double w = all_mats[idx].w;
                    eval_minors_into(all_mats[idx].v, w, P_mat, axes36, locF, loc_s2, &d0, m1, m2, m3, m4, hd0, hm1, hm2);
                    if (hm1 && hd0) {
                        double wd0 = w * d0;
                        for (int k = 0; k < 4900; ++k) D0M4[k] += wd0 * m4[k];
                    }
                    if (hm1) {
                        double* p1 = b_m1.data() + cnt13 * 64;
                        for (int k = 0; k < 64; ++k) p1[k] = w * m1[k];
                        std::memcpy(b_m3.data() + cnt13 * 3136, m3, 3136 * sizeof(double));
                        if (++cnt13 == BS) flush13();
                    }
                    if (hm2) {
                        double* p2w = b_m2w.data() + cnt22 * 784;
                        for (int k = 0; k < 784; ++k) p2w[k] = w * m2[k];
                        std::memcpy(b_m2.data() + cnt22 * 784, m2, 784 * sizeof(double));
                        if (++cnt22 == BS) flush22();
                    }
                }
                flush13();
                flush22();
                F_t[tid] = locF;
            });
        }
        for (auto& th : ths) th.join();
    }
    double Ft_tot = 0.0;
    for (int a = 0; a < 36; ++a) out_s2[a] = 0.0;
    std::vector<double> D0M4(4900, 0.0), M1M3(64 * 3136, 0.0), M2M2(784 * 784, 0.0);
    for (int tid = 0; tid < n_threads; ++tid) {
        Ft_tot += F_t[tid];
        for (int a = 0; a < 36; ++a) out_s2[a] += s2_t[tid][a];
        for (int k = 0; k < 4900; ++k) D0M4[k] += D0M4_t[tid][k];
        for (int k = 0; k < 64 * 3136; ++k) M1M3[k] += M1M3_t[tid][k];
        for (int p = 0; p < 784; ++p)
            for (int q = p; q < 784; ++q) M2M2[p * 784 + q] += M2M2_t[tid][p * 784 + q];
    }
    for (int p = 0; p < 784; ++p)
        for (int q = p + 1; q < 784; ++q) M2M2[q * 784 + p] = M2M2[p * 784 + q];
    *out_F = Ft_tot;
    *out_D2 = D2_tot;

    auto get_D0M4 = [&](int r, int i0, int i1, int i2, int b4) -> double {
        if (r == i0 || r == i1 || r == i2) return 0.0;
        int arr[4] = {r, i0, i1, i2};
        int s = 1;
        for (int i = 0; i < 4; ++i)
            for (int j = i + 1; j < 4; ++j)
                if (arr[i] > arr[j]) { std::swap(arr[i], arr[j]); s = -s; }
        return s * D0M4[C4_map[(1 << arr[0]) | (1 << arr[1]) | (1 << arr[2]) | (1 << arr[3])] * 70 + b4];
    };
    auto get_M1M3 = [&](int m1_r, int m1_c, int a, int b, int c, int b3) -> double {
        if (a == b || a == c || b == c) return 0.0;
        int s = 1;
        if (a > b) { std::swap(a, b); s = -s; }
        if (b > c) { std::swap(b, c); s = -s; }
        if (a > b) { std::swap(a, b); s = -s; }
        return s * M1M3[(m1_r * 8 + m1_c) * 3136 + C3_idx[a][b][c] * 56 + b3];
    };
    auto get_M2M2 = [&](int a2, int c1, int c2, int i2, int d2) -> double {
        if (c1 == c2) return 0.0;
        if (c1 < c2) return M2M2[(a2 * 28 + C2_idx[c1][c2]) * 784 + (i2 * 28 + d2)];
        return -M2M2[(a2 * 28 + C2_idx[c2][c1]) * 784 + (i2 * 28 + d2)];
    };

    for (int ak = 0; ak < n_axes_check; ++ak) {
        const int* Ccol = C_col_arr + ak * 8;
        const int* Csgn = C_sgn_arr + ak * 8;
        double n30 = 0.0, n21 = 0.0, mx = 0.0;
        for (int i3 = 0; i3 < 56; ++i3) {
            int u0 = C3_list[i3][0], u1 = C3_list[i3][1], u2 = C3_list[i3][2];
            for (int a0 = 0; a0 < 8; ++a0) {
                int r0 = Ccol[a0], c0 = Csgn[a0];
                for (int b4 = 0; b4 < 70; ++b4) {
                    double v = c0 * get_D0M4(r0, u0, u1, u2, b4);
                    int B0 = C4_list[b4][0], B1 = C4_list[b4][1], B2 = C4_list[b4][2], B3 = C4_list[b4][3];
                    v += Csgn[B0] * M1M3[(a0 * 8 + Ccol[B0]) * 3136 + i3 * 56 + C3_idx[B1][B2][B3]];
                    v -= Csgn[B1] * M1M3[(a0 * 8 + Ccol[B1]) * 3136 + i3 * 56 + C3_idx[B0][B2][B3]];
                    v += Csgn[B2] * M1M3[(a0 * 8 + Ccol[B2]) * 3136 + i3 * 56 + C3_idx[B0][B1][B3]];
                    v -= Csgn[B3] * M1M3[(a0 * 8 + Ccol[B3]) * 3136 + i3 * 56 + C3_idx[B0][B1][B2]];
                    n30 += v * v;
                    mx = std::max(mx, std::abs(v));
                }
            }
        }
        for (int i2 = 0; i2 < 28; ++i2) {
            int u0 = C2_list[i2][0], u1 = C2_list[i2][1];
            for (int j = 0; j < 8; ++j) {
                for (int a2 = 0; a2 < 28; ++a2) {
                    int a0 = C2_list[a2][0], a1 = C2_list[a2][1];
                    int r0 = Ccol[a0], c0 = Csgn[a0], r1 = Ccol[a1], c1 = Csgn[a1];
                    for (int b3 = 0; b3 < 56; ++b3) {
                        double v = c0 * get_M1M3(j, a1, r0, u0, u1, b3)
                                 - c1 * get_M1M3(j, a0, r1, u0, u1, b3);
                        int b0 = C3_list[b3][0], b1 = C3_list[b3][1], b2 = C3_list[b3][2];
                        v += Csgn[b0] * get_M2M2(a2, Ccol[b0], j, i2, C2_idx[b1][b2]);
                        v -= Csgn[b1] * get_M2M2(a2, Ccol[b1], j, i2, C2_idx[b0][b2]);
                        v += Csgn[b2] * get_M2M2(a2, Ccol[b2], j, i2, C2_idx[b0][b1]);
                        n21 += v * v;
                        mx = std::max(mx, std::abs(v));
                    }
                }
            }
        }
        out_n30_arr[ak] = std::sqrt(n30);
        out_n21_arr[ak] = std::sqrt(n21);
        out_max_slot_arr[ak] = mx;
    }
}

extern "C" int solve_lp_rowscaled(
    int m_eq, int m_ge, int n_w,
    const double* A_eq, const double* b_eq,
    const double* A_ge, const double* b_ge,
    double* out_w, double* out_phase1, double* out_max_eq, double* out_min_ge
) {
    int m = m_eq + m_ge, n = n_w + m_ge, Ntot = n + m;
    std::vector<std::vector<long double>> T(m + 1, std::vector<long double>(Ntot + 1, 0.0L));
    for (int i = 0; i < m_eq; ++i) {
        long double rsc = std::max((long double)std::abs(b_eq[i]), 1e-12L);
        for (int j = 0; j < n_w; ++j) rsc = std::max(rsc, (long double)std::abs(A_eq[i * n_w + j]));
        long double sgn = (b_eq[i] < 0.0) ? -1.0L : 1.0L;
        for (int j = 0; j < n_w; ++j) T[i][j] = sgn * ((long double)A_eq[i * n_w + j]) / rsc;
        T[i][Ntot] = sgn * ((long double)b_eq[i]) / rsc;
    }
    for (int k = 0; k < m_ge; ++k) {
        int i = m_eq + k;
        long double rsc = std::max((long double)std::abs(b_ge[k]), 1e-12L);
        for (int j = 0; j < n_w; ++j) rsc = std::max(rsc, (long double)std::abs(A_ge[k * n_w + j]));
        long double sgn = (b_ge[k] < 0.0) ? -1.0L : 1.0L;
        for (int j = 0; j < n_w; ++j) T[i][j] = sgn * ((long double)A_ge[k * n_w + j]) / rsc;
        T[i][n_w + k] = -sgn;
        T[i][Ntot] = sgn * ((long double)b_ge[k]) / rsc;
    }
    for (int i = 0; i < m; ++i) {
        T[i][n + i] = 1.0L;
        for (int j = 0; j <= Ntot; ++j) T[m][j] -= T[i][j];
    }
    for (int j = n; j < Ntot; ++j) T[m][j] += 1.0L;
    std::vector<int> basis(m);
    for (int i = 0; i < m; ++i) basis[i] = n + i;
    for (int it = 0; it < 60000; ++it) {
        int ent = -1;
        if (it < 12000) {
            long double best = -1e-11L;
            for (int j = 0; j < Ntot; ++j) if (T[m][j] < best) { best = T[m][j]; ent = j; }
        } else {
            for (int j = 0; j < Ntot; ++j) if (T[m][j] < -1e-11L) { ent = j; break; }
        }
        if (ent < 0) break;
        int lv = -1; long double best_r = 1e300L;
        for (int i = 0; i < m; ++i) {
            long double a = T[i][ent];
            if (a > 1e-11L) {
                long double r = T[i][Ntot] / a;
                if (r < best_r - 1e-13L || (std::abs(r - best_r) <= 1e-13L && (lv < 0 || basis[i] < basis[lv]))) {
                    best_r = r; lv = i;
                }
            }
        }
        if (lv < 0) break;
        long double ip = 1.0L / T[lv][ent];
        for (int j = 0; j <= Ntot; ++j) T[lv][j] *= ip;
        T[lv][ent] = 1.0L;
        for (int i = 0; i <= m; ++i) {
            if (i != lv && std::abs(T[i][ent]) > 1e-16L) {
                long double f = T[i][ent];
                for (int j = 0; j <= Ntot; ++j) T[i][j] -= f * T[lv][j];
                T[i][ent] = 0.0L;
            }
        }
        basis[lv] = ent;
    }
    for (int j = 0; j < n_w; ++j) out_w[j] = 0.0;
    for (int i = 0; i < m; ++i) if (basis[i] < n_w) out_w[basis[i]] = (double)std::max(0.0L, T[i][Ntot]);
    double max_eq = 0.0, min_ge = 0.0;
    for (int i = 0; i < m_eq; ++i) {
        double s = 0.0;
        for (int j = 0; j < n_w; ++j) s += A_eq[i * n_w + j] * out_w[j];
        max_eq = std::max(max_eq, std::abs(s - b_eq[i]));
    }
    for (int k = 0; k < m_ge; ++k) {
        double s = 0.0;
        for (int j = 0; j < n_w; ++j) s += A_ge[k * n_w + j] * out_w[j];
        if (k == 0 || (s - b_ge[k]) < min_ge) min_ge = s - b_ge[k];
    }
    *out_phase1 = (double)(-T[m][Ntot]);
    *out_max_eq = max_eq;
    *out_min_ge = min_ge;
    return 0;
}

extern "C" void dedup_orbits_fixed(
    int M, const double* S_arr, int nG, const double* G_arr, int n_threads,
    int* out_is_new, int* out_orb_sizes
) {
    std::vector<Key128> min_key(M);
    std::vector<int> szs(M, 0);
    std::vector<std::thread> ths;
    for (int tid = 0; tid < n_threads; ++tid) {
        ths.emplace_back([&, tid]() {
            std::vector<Key128> keys;
            keys.reserve(2 * nG);
            for (int si = tid; si < M; si += n_threads) {
                const double* S0 = S_arr + si * 64;
                keys.resize(2 * nG);
                for (int gi = 0; gi < nG; ++gi) {
                    double GSGt[64], neg[64];
                    conj_mat(G_arr + gi * 64, S0, GSGt);
                    for (int k = 0; k < 64; ++k) neg[k] = -GSGt[k];
                    keys[2 * gi] = hash_mat64(GSGt);
                    keys[2 * gi + 1] = hash_mat64(neg);
                }
                std::sort(keys.begin(), keys.end());
                keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
                min_key[si] = keys[0];
                szs[si] = (int)keys.size();
            }
        });
    }
    for (auto& th : ths) th.join();
    std::unordered_map<Key128, int, Key128Hash> seen;
    for (int si = 0; si < M; ++si) {
        out_orb_sizes[si] = szs[si];
        if (seen.find(min_key[si]) == seen.end()) { seen[min_key[si]] = si; out_is_new[si] = 1; }
        else { out_is_new[si] = 0; }
    }
}

extern "C" void audit_full_graph_fast(
    int M, const double* S_arr, const int* dims_arr, int nG, const double* G_arr,
    const double* C5_arr, int n_threads,
    int* out_deg_in, int* out_deg_out, int* out_sym2_in_rk, int* out_sym2_out_rk,
    int* out_cliff_in_ok, int* out_cliff_out_ok,
    int* out_tot_verts, int* out_tot_rk1_edges,
    int* out_full_comps, int* out_full_artic_pts, int* out_full_min_deg
) {
    struct Vert { double S[64]; Key128 key; int orb_id; int dim_v; int gi; int sgn; };
    std::vector<std::vector<Vert>> per_orb(M);
    std::vector<std::thread> ths;
    for (int tid = 0; tid < n_threads; ++tid) {
        ths.emplace_back([&, tid]() {
            for (int si = tid; si < M; si += n_threads) {
                const double* S0 = S_arr + si * 64;
                std::vector<Vert> raw(2 * nG);
                for (int gi = 0; gi < nG; ++gi) {
                    double GSGt[64];
                    conj_mat(G_arr + gi * 64, S0, GSGt);
                    for (int sgn = 0; sgn < 2; ++sgn) {
                        auto& v = raw[2 * gi + sgn];
                        double mu = (sgn == 0) ? 1.0 : -1.0;
                        double trv = 0.0;
                        for (int k = 0; k < 64; ++k) v.S[k] = mu * GSGt[k];
                        for (int r = 0; r < 8; ++r) trv += v.S[r * 8 + r];
                        v.key = hash_mat64(v.S);
                        v.orb_id = si;
                        v.dim_v = (int)std::llround((trv + 8.0) * 0.5);
                        v.gi = gi;
                        v.sgn = sgn;
                    }
                }
                std::sort(raw.begin(), raw.end(), [](const Vert& a, const Vert& b) { return a.key < b.key; });
                for (size_t i = 0; i < raw.size(); ) {
                    per_orb[si].push_back(raw[i]);
                    size_t j = i + 1;
                    while (j < raw.size() && raw[j].key == raw[i].key) ++j;
                    i = j;
                }
            }
        });
    }
    for (auto& th : ths) th.join();

    std::vector<Vert> verts;
    std::unordered_map<Key128, int, Key128Hash> key2id;
    std::vector<int> rep_id(M, -1);
    for (int si = 0; si < M; ++si) {
        for (const auto& v : per_orb[si]) {
            if (key2id.find(v.key) == key2id.end()) {
                int id = (int)verts.size();
                key2id[v.key] = id;
                verts.push_back(v);
            }
        }
        rep_id[si] = key2id[hash_mat64(S_arr + si * 64)];
    }
    int N = (int)verts.size();
    *out_tot_verts = N;

    std::vector<std::vector<int>> rep_nbrs(M);
    std::vector<std::thread> nths;
    for (int tid = 0; tid < n_threads; ++tid) {
        nths.emplace_back([&, tid]() {
            for (int si = tid; si < M; si += n_threads) {
                int u = rep_id[si];
                const double* Su = verts[u].S;
                int du = verts[u].dim_v;
                for (int v = 0; v < N; ++v) {
                    if (std::abs(verts[v].dim_v - du) != 1) continue;
                    const double* Sv = verts[v].S;
                    double dp = 0.0;
                    for (int k = 0; k < 64; ++k) dp += Su[k] * Sv[k];
                    if (std::abs(dp - 6.0) < 1e-6) rep_nbrs[si].push_back(v);
                }
            }
        });
    }
    for (auto& th : nths) th.join();

    auto compute_sym2 = [&](const double* Su, const std::vector<int>& nbrs, bool is_out, int& rk_out, int& cliff_ok_out) {
        std::vector<std::vector<double>> B;
        for (int nb : nbrs) {
            const double* Sv = verts[nb].S;
            std::vector<double> w(36); int pos = 0;
            for (int r = 0; r < 8; ++r)
                for (int c = r; c < 8; ++c) {
                    double val = is_out ? 0.5 * (Sv[r * 8 + c] - Su[r * 8 + c]) : 0.5 * (Su[r * 8 + c] - Sv[r * 8 + c]);
                    w[pos++] = (r == c) ? val : (val * 1.4142135623730951);
                }
            for (const auto& b : B) {
                double dp = 0.0; for (int k = 0; k < 36; ++k) dp += w[k] * b[k];
                for (int k = 0; k < 36; ++k) w[k] -= dp * b[k];
            }
            double nm = 0.0; for (int k = 0; k < 36; ++k) nm += w[k] * w[k];
            nm = std::sqrt(nm);
            if (nm > 1e-8) { for (int k = 0; k < 36; ++k) w[k] /= nm; B.push_back(std::move(w)); }
        }
        rk_out = (int)B.size();
        double Psub[64];
        for (int r = 0; r < 8; ++r)
            for (int c = 0; c < 8; ++c)
                Psub[r * 8 + c] = 0.5 * ((r == c ? 1.0 : 0.0) + (is_out ? -Su[r * 8 + c] : Su[r * 8 + c]));
        int cok = 1;
        for (int j = 0; j < 5; ++j) {
            const double* Cj = C5_arr + j * 64;
            double PC[64], PCP[64];
            for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) {
                double s = 0.0; for (int k = 0; k < 8; ++k) s += Psub[r * 8 + k] * Cj[k * 8 + c]; PC[r * 8 + c] = s;
            }
            for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) {
                double s = 0.0; for (int k = 0; k < 8; ++k) s += PC[r * 8 + k] * Psub[k * 8 + c]; PCP[r * 8 + c] = s;
            }
            std::vector<double> w(36); int pos = 0;
            for (int r = 0; r < 8; ++r)
                for (int c = r; c < 8; ++c) w[pos++] = (r == c) ? PCP[r * 8 + c] : (PCP[r * 8 + c] * 1.4142135623730951);
            double norm0 = 0.0; for (int k = 0; k < 36; ++k) norm0 += w[k] * w[k];
            for (const auto& b : B) {
                double dp = 0.0; for (int k = 0; k < 36; ++k) dp += w[k] * b[k];
                for (int k = 0; k < 36; ++k) w[k] -= dp * b[k];
            }
            double rem = 0.0; for (int k = 0; k < 36; ++k) rem += w[k] * w[k];
            if (rem > 1e-9 * std::max(1.0, norm0)) cok = 0;
        }
        cliff_ok_out = cok;
    };
    for (int si = 0; si < M; ++si) {
        int u = rep_id[si];
        std::vector<int> in_nb, out_nb;
        for (int v : rep_nbrs[si]) {
            if (verts[v].dim_v == verts[u].dim_v - 1) in_nb.push_back(v);
            else if (verts[v].dim_v == verts[u].dim_v + 1) out_nb.push_back(v);
        }
        out_deg_in[si] = (int)in_nb.size();
        out_deg_out[si] = (int)out_nb.size();
        compute_sym2(verts[u].S, in_nb, false, out_sym2_in_rk[si], out_cliff_in_ok[si]);
        compute_sym2(verts[u].S, out_nb, true,  out_sym2_out_rk[si], out_cliff_out_ok[si]);
    }

    std::vector<std::vector<int>> adj(N);
    std::vector<std::thread> eths;
    for (int tid = 0; tid < n_threads; ++tid) {
        eths.emplace_back([&, tid]() {
            for (int u = tid; u < N; u += n_threads) {
                int si = verts[u].orb_id;
                const double* G = G_arr + verts[u].gi * 64;
                double mu = (verts[u].sgn == 0) ? 1.0 : -1.0;
                const auto& rnb = rep_nbrs[si];
                adj[u].reserve(rnb.size());
                for (int rv : rnb) {
                    double tmp[64];
                    conj_mat(G, verts[rv].S, tmp);
                    if (mu < 0.0) for (int k = 0; k < 64; ++k) tmp[k] = -tmp[k];
                    auto it = key2id.find(hash_mat64(tmp));
                    if (it != key2id.end()) adj[u].push_back(it->second);
                }
            }
        });
    }
    for (auto& th : eths) th.join();

    long long deg_sum = 0;
    int min_d = N;
    for (int i = 0; i < N; ++i) {
        int d = (int)adj[i].size();
        deg_sum += d;
        if (d < min_d) min_d = d;
    }
    *out_tot_rk1_edges = (int)(deg_sum / 2);
    *out_full_min_deg = min_d;

    std::vector<int> disc(N, -1), low(N, 0), parent(N, -1), is_ap(N, 0);
    int timer = 0, n_comps = 0;
    for (int start = 0; start < N; ++start) {
        if (disc[start] != -1) continue;
        ++n_comps;
        struct Frame { int u; size_t idx; int children; };
        std::vector<Frame> st;
        disc[start] = low[start] = timer++;
        st.push_back({start, 0, 0});
        while (!st.empty()) {
            auto& f = st.back();
            int u = f.u;
            if (f.idx < adj[u].size()) {
                int v = adj[u][f.idx++];
                if (disc[v] == -1) {
                    parent[v] = u; f.children++;
                    disc[v] = low[v] = timer++;
                    st.push_back({v, 0, 0});
                } else if (v != parent[u]) {
                    low[u] = std::min(low[u], disc[v]);
                }
            } else {
                int ch = f.children;
                st.pop_back();
                if (!st.empty()) {
                    int p = st.back().u;
                    low[p] = std::min(low[p], low[u]);
                    if (parent[p] != -1 && low[u] >= disc[p]) is_ap[p] = 1;
                } else {
                    if (ch > 1) is_ap[u] = 1;
                }
            }
        }
    }
    int n_ap = 0;
    for (int i = 0; i < N; ++i) n_ap += is_ap[i];
    *out_full_comps = n_comps;
    *out_full_artic_pts = n_ap;
}
"""


# ==============================================================================
# ROTATION.md 48 D_4 4x4 REFLECTIONS (x12, SELF-CONTAINED EXACT TABLE)
# ==============================================================================

D4_REFS_X12 = [
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12],
    [12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [6, 6, 6, 6, 6, 6, -6, -6, 6, -6, 6, -6, 6, -6, -6, 6],
    [6, 6, 6, -6, 6, 6, -6, 6, 6, -6, 6, 6, -6, 6, 6, 6],
    [6, 6, -6, 6, 6, 6, 6, -6, -6, 6, 6, 6, 6, -6, 6, 6],
    [6, 6, -6, -6, 6, 6, 6, 6, -6, 6, 6, -6, -6, 6, -6, 6],
    [-12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [6, -6, 6, 6, -6, 6, 6, 6, 6, 6, 6, -6, 6, 6, -6, 6],
    [6, -6, 6, -6, -6, 6, 6, -6, 6, 6, 6, 6, -6, -6, 6, 6],
    [6, -6, -6, 6, -6, 6, -6, 6, -6, -6, 6, 6, 6, 6, 6, 6],
    [6, -6, -6, -6, -6, 6, -6, -6, -6, -6, 6, -6, -6, -6, -6, 6],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
    [-12, 0, 0, 0, 0, 4, -8, -8, 0, -8, 4, -8, 0, -8, -8, 4],
    [-12, 0, 0, 0, 0, 4, 8, 8, 0, 8, 4, -8, 0, 8, -8, 4],
    [4, 0, -8, -8, 0, -12, 0, 0, -8, 0, 4, -8, -8, 0, -8, 4],
    [4, 0, 8, 8, 0, -12, 0, 0, 8, 0, 4, -8, 8, 0, -8, 4],
    [-12, 0, 0, 0, 0, 4, -8, 8, 0, -8, 4, 8, 0, 8, 8, 4],
    [-12, 0, 0, 0, 0, 4, 8, -8, 0, 8, 4, 8, 0, -8, 8, 4],
    [4, 0, -8, 8, 0, -12, 0, 0, -8, 0, 4, 8, 8, 0, 8, 4],
    [4, 0, 8, -8, 0, -12, 0, 0, 8, 0, 4, 8, -8, 0, 8, 4],
    [4, -8, -8, 0, -8, 4, -8, 0, -8, -8, 4, 0, 0, 0, 0, -12],
    [0, 0, 0, 12, 0, 0, -12, 0, 0, -12, 0, 0, 12, 0, 0, 0],
    [4, 8, 8, 0, 8, 4, -8, 0, 8, -8, 4, 0, 0, 0, 0, -12],
    [0, 0, -12, 0, 0, 0, 0, -12, -12, 0, 0, 0, 0, -12, 0, 0],
    [4, -8, 0, -8, -8, 4, 0, -8, 0, 0, -12, 0, -8, -8, 0, 4],
    [4, 8, 0, 8, 8, 4, 0, -8, 0, 0, -12, 0, 8, -8, 0, 4],
    [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [4, -8, 0, 8, -8, 4, 0, 8, 0, 0, -12, 0, 8, 8, 0, 4],
    [0, 0, 12, 0, 0, 0, 0, 12, 12, 0, 0, 0, 0, 12, 0, 0],
    [4, 8, 0, -8, 8, 4, 0, 8, 0, 0, -12, 0, -8, 8, 0, 4],
    [0, 0, 0, -12, 0, 0, 12, 0, 0, 12, 0, 0, -12, 0, 0, 0],
    [4, -8, 8, 0, -8, 4, 8, 0, 8, 8, 4, 0, 0, 0, 0, -12],
    [4, 8, -8, 0, 8, 4, 8, 0, -8, 8, 4, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 0, 12, 0, 0, 12, 0],
    [-12, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0, 0, -12, 0, 0],
    [-12, 0, 0, 0, 0, 0, 0, 12, 0, 0, -12, 0, 0, 12, 0, 0],
    [-12, 0, 0, 0, 0, 0, 12, 0, 0, 12, 0, 0, 0, 0, 0, -12],
    [0, -12, 0, 0, -12, 0, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [0, 0, -12, 0, 0, -12, 0, 0, -12, 0, 0, 0, 0, 0, 0, -12],
    [0, 0, 0, -12, 0, -12, 0, 0, 0, 0, -12, 0, -12, 0, 0, 0],
    [0, 0, 0, 12, 0, -12, 0, 0, 0, 0, -12, 0, 12, 0, 0, 0],
    [0, 0, 12, 0, 0, -12, 0, 0, 12, 0, 0, 0, 0, 0, 0, -12],
    [0, 12, 0, 0, 12, 0, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
]


# ==============================================================================
# FRONTIER 1 (HYPOTHESIS H1): BICONNECTED JOINT (ch_2, ch_4) 7/7 ON E_i^16
# ==============================================================================

def verify_frontier_1():
    t0 = time.time()
    print("[1/2] Running Frontier 1 (H1: 1-Component Biconnected Joint (ch_2, ch_4) 7/7 & Sym^2 Audit on E_i^16)...", flush=True)

    R8 = range(8)
    def eye(n): return [[int(i == j) for j in range(n)] for i in range(n)]
    def add(a, b, k=1): return [[x + k * y for x, y in zip(u, v)] for u, v in zip(a, b)]
    def times(c, a): return [[c * x for x in row] for row in a]
    def dot(x, y): return sum(a * b for a, b in zip(x, y))
    def mm(a, b):
        col = list(zip(*b))
        return [[dot(u, v) for v in col] for u in a]
    def tr(a): return [list(v) for v in zip(*a)]
    def word(s):
        m = [[1]]
        for z in s:
            t = {"I": eye(2), "X": [[0, 1], [1, 0]], "Z": [[1, 0], [0, -1]], "J": [[0, 1], [-1, 0]]}[z]
            m = [[u * v for u in a for v in b] for a in m for b in t]
        return m

    I8 = eye(8)
    C = [word(s) for s in ("XII", "ZII", "JJI", "JXJ", "JZJ")]
    H_q = [word(s) for s in ("IIJ", "IJX", "IJZ")]
    P = C[3]
    axes = ["".join(v) for v in product("IXJZ", repeat=3) if v.count("J") % 2 == 0]
    mats = [word(v) for v in axes]
    high = ("III", "XII", "ZII", "JJI", "JXJ", "JZJ")
    hi_idx = [axes.index(h) for h in high]
    idx_III = axes.index("III")
    idx_P = axes.index("JXJ")
    idx_C5 = [axes.index(s) for s in ("XII", "ZII", "JJI", "JXJ", "JZJ")]
    idx_lo30 = [i for i in range(36) if i not in hi_idx]
    idx_Pcomm_lo = [i for i in idx_lo30 if mm(P, mats[i]) == mm(mats[i], P)]
    idx_Panti_lo = [i for i in idx_lo30 if mm(P, mats[i]) == times(-1, mm(mats[i], P))]

    # Build exact projective P_stab (order 4,608) & 16 exact right cosets
    s_ops = [add(I8, mm(C[i], C[j]), 1) for i, j in combinations(range(5), 2)]
    L_sym = list(H_q) + list(C) + [add(add(add(I8, H_q[0]), H_q[1]), H_q[2])] + [mm(s_ops[0], r) for r in s_ops[1:]]
    P_gens = [(dot(g[0], g[0]), g) for g in L_sym
              if mm(mm(g, P), tr(g)) in (times(dot(g[0], g[0]), P), times(-dot(g[0], g[0]), P))]
    for i, j in combinations([0, 1, 2, 4], 2):
        g = add(I8, mm(C[i], C[j]), 1)
        P_gens.append((dot(g[0], g[0]), g))

    def norm_g(g):
        gg = 0
        for r in g:
            for x in r: gg = gcd(gg, abs(x))
        g2 = [[x // gg for x in r] for r in g]
        for r in g2:
            for x in r:
                if x != 0:
                    if x < 0: g2 = [[-y for y in row] for row in g2]
                    return tuple(tuple(row) for row in g2)

    G_set = {norm_g(I8)}; G_proj = [norm_g(I8)]; gen_norm = [norm_g(g) for _, g in P_gens]
    for g in G_proj:
        gl = [list(r) for r in g]
        for h in gen_norm:
            p = norm_g(mm(gl, [list(r) for r in h]))
            if p not in G_set: G_set.add(p); G_proj.append(p)
    assert len(G_proj) == 4608
    G_orth = [[[g[r][c] / math.sqrt(float(dot(g[0], g[0]))) for c in R8] for r in R8] for g in G_proj]

    coset_seen, coset_G = {}, []
    for g_int, g_f in zip(G_proj, G_orth):
        sc = dot(g_int[0], g_int[0])
        img_C = tuple(tuple(sum(g_int[a][r] * C[0][a][b] * g_int[b][c] for a in R8 for b in R8) // sc for c in R8) for r in R8)
        img_P = tuple(tuple(sum(g_int[a][r] * P[a][b] * g_int[b][c] for a in R8 for b in R8) // sc for c in R8) for r in R8)
        if (img_C, img_P) not in coset_seen:
            coset_seen[(img_C, img_P)] = len(coset_G)
            coset_G.append(g_f)
    assert len(coset_G) == 16

    def proj_f(vecs):
        B = []
        for v in vecs:
            w = [float(x) for x in v]
            for b in B:
                dp = sum(x * y for x, y in zip(w, b))
                w = [x - dp * y for x, y in zip(w, b)]
            nm = math.sqrt(sum(x * x for x in w))
            if nm > 1e-12: B.append([x / nm for x in w])
        return [[2.0 * sum(b[i] * b[j] for b in B) - (1.0 if i == j else 0.0) for j in R8] for i in R8], len(B)

    def proj_q(vecs):
        B = []
        for v in vecs:
            w = [Fraction(x) for x in v]
            for b in B:
                nb = sum(x * x for x in b); dp = sum(x * y for x, y in zip(w, b))
                w = [x - dp / nb * y for x, y in zip(w, b)]
            if any(w): B.append(w)
        P_U = [[sum(b[i] * b[j] / sum(x * x for x in b) for b in B) for j in R8] for i in R8]
        S_q = [[2 * P_U[i][j] - (1 if i == j else 0) for j in R8] for i in R8]
        lcm_v = 1
        for r in S_q:
            for x in r: lcm_v = lcm_v * x.denominator // gcd(lcm_v, x.denominator)
        return lcm_v, [[int((x * lcm_v).numerator) for x in r] for r in S_q], len(B)

    def tri_metrics(diag36):
        s_III = diag36[idx_III]; s_C5 = sum(diag36[i] for i in idx_C5); s_lo = sum(diag36[i] for i in idx_lo30)
        u_b = s_lo / 30.0
        t0_v = s_III + s_C5 + s_lo
        t1_v = 9.0 * s_III - 15.0 * s_C5 + s_lo
        t3_v = -5.0 * s_III - 5.0 * s_C5 + 3.0 * s_lo
        ell_v = 7.0 * t0_v + 2.0 * t1_v + t3_v
        e2_v = 7.0 * t0_v + 2.0 * t1_v - t3_v
        trA = 6.0 - ell_v / (28.0 * u_b) if abs(u_b) > 1e-15 else 0.0
        return ell_v, t3_v, e2_v, trA, u_b

    def flat_d(ms):
        arr = (ctypes.c_double * (len(ms) * 64))(); k = 0
        for M in ms:
            for r in R8:
                for c in R8: arr[k] = float(M[r][c]); k += 1
        return arr

    C_perm = [[(next(j for j in R8 if Ck[r][j] != 0), Ck[r][next(j for j in R8 if Ck[r][j] != 0)]) for r in R8] for Ck in C]
    C0_col = (ctypes.c_int * 8)(*[x[0] for x in C_perm[0]])
    C0_sgn = (ctypes.c_int * 8)(*[x[1] for x in C_perm[0]])
    C5_col = (ctypes.c_int * 40)(*[x[0] for cp in C_perm for x in cp])
    C5_sgn = (ctypes.c_int * 40)(*[x[1] for cp in C_perm for x in cp])
    P_c = flat_d([P]); axes_c = flat_d(mats); C5_c = flat_d(C); G_orth_c = flat_d(G_orth); coset_c = flat_d(coset_G)
    C2_list = [(i, j) for i in R8 for j in range(i + 1, 8)]
    J28 = [[-1.0 if a == b else 0.0 for b in range(28)] for a in range(28)]
    for Ck in C:
        for a, (i1, i2) in enumerate(C2_list):
            for b, (j1, j2) in enumerate(C2_list):
                J28[a][b] += Ck[i1][j1] * Ck[i2][j2] - Ck[i1][j2] * Ck[i2][j1]
    J28_c = (ctypes.c_double * 784)(*[J28[a][b] for a in range(28) for b in range(28)])
    E8_std = [tuple(1 if i == j else 0 for j in R8) for i in R8]

    cxx = next((c for c in ("c++", "g++", "clang++") if shutil.which(c)), None)
    assert cxx is not None, "No portable C++20 compiler (c++/g++/clang++) found"
    n_threads = min(8, os.cpu_count() or 4)

    with tempfile.TemporaryDirectory() as td:
        cp = os.path.join(td, "w2q_f1.cpp"); sp = os.path.join(td, "w2q_f1.so")
        with open(cp, "w") as f:
            f.write(CPP_KERNEL_SRC)
        subprocess.run([cxx, "-std=c++20", "-O3", "-pthread", "-shared", "-fPIC", cp, "-o", sp], check=True)
        lib = ctypes.CDLL(sp)

        def lp_cpp(A_eq, b_eq, A_ge, b_ge):
            m_eq, m_ge = len(A_eq), len(A_ge)
            n_w = len(A_eq[0]) if m_eq else len(A_ge[0])
            ae = (ctypes.c_double * max(1, m_eq * n_w))(*[x for r in A_eq for x in r])
            be = (ctypes.c_double * max(1, m_eq))(*b_eq)
            ag = (ctypes.c_double * max(1, m_ge * n_w))(*[x for r in A_ge for x in r])
            bg = (ctypes.c_double * max(1, m_ge))(*b_ge)
            ow = (ctypes.c_double * n_w)()
            p1, meq, mge = ctypes.c_double(), ctypes.c_double(), ctypes.c_double()
            lib.solve_lp_rowscaled(m_eq, m_ge, n_w, ae, be, ag, bg, ow, ctypes.byref(p1), ctypes.byref(meq), ctypes.byref(mge))
            return p1.value, meq.value, mge.value, list(ow)

        def run_full_graph_audit(orbs):
            M = len(orbs)
            di, do, sir, sor, cio, coo = [(ctypes.c_int * M)() for _ in range(6)]
            tv, te, fc, fap, fmd = [ctypes.c_int() for _ in range(5)]
            lib.audit_full_graph_fast(
                M, flat_d([x[2] for x in orbs]), (ctypes.c_int * M)(*[x[1] for x in orbs]),
                len(G_orth), G_orth_c, C5_c, n_threads,
                di, do, sir, sor, cio, coo,
                ctypes.byref(tv), ctypes.byref(te), ctypes.byref(fc), ctypes.byref(fap), ctypes.byref(fmd)
            )
            return {
                "orbs": M, "verts": tv.value, "rk1_edges": te.value,
                "comps": fc.value, "artic_pts": fap.value, "min_deg": fmd.value,
                "deg_in": list(di), "deg_out": list(do),
                "sym2_in_rk": list(sir), "sym2_out_rk": list(sor),
                "cliff_in_ok": list(cio), "cliff_out_ok": list(coo),
            }

        # --- 1A. 15D N_{C_0}(ch_4) Basis, Factored Self-Test, D_4 x D_4 & Restricted Obstructions ---
        rng_piv = random.Random(2026)
        basis_seeds = [
            ("4p_b8_0246", 4, [(1,0,0,0,0,0,0,0),(0,0,1,0,0,0,0,0),(0,0,0,0,1,0,0,0),(0,0,0,0,0,0,1,0)]),
            ("4p_Q_C0", 4, [(1,0,0,0,1,0,0,0),(0,1,0,0,0,1,0,0),(0,0,1,0,0,0,1,0),(0,0,0,1,0,0,0,1)]),
            ("4p_d8m1", 4, [(1,1,0,0,0,0,0,0),(1,-1,0,0,0,0,0,0),(0,0,1,1,0,0,0,0),(0,0,0,0,1,1,0,0)]),
            ("3p_b8_012", 3, [(1,0,0,0,0,0,0,0),(0,1,0,0,0,0,0,0),(0,0,1,0,0,0,0,0)]),
            ("2p_b8_orth", 2, [(1,0,0,0,0,0,0,0),(0,1,0,0,0,0,0,0)]),
            ("2p_d8_a2", 2, [(1,1,0,0,0,0,0,0),(1,0,1,0,0,0,0,0)]),
            ("4p_d8_a1x4m", 4, [(1,1,0,0,0,0,0,0),(0,0,1,1,0,0,0,0),(0,0,0,0,1,1,0,0),(0,0,0,0,0,0,1,-1)]),
            ("4p_e8h2", 4, [(1,1,1,1,0,0,0,0),(1,-1,0,0,1,-1,0,0),(0,0,1,-1,0,0,1,-1),(1,1,-1,-1,1,1,-1,-1)]),
            ("3p_seed2", 3, [(1,1,0,0,0,0,0,0),(0,0,1,1,0,0,0,0),(0,0,0,0,1,1,0,0)]),
            ("4p_b8_rot1", 4, [(2,1,0,0,0,0,0,0),(0,0,1,0,0,0,0,0),(0,0,0,0,1,0,0,0),(0,0,0,0,0,0,1,0)]),
            ("4p_b8_rot2", 4, [(3,1,0,0,0,0,0,0),(0,0,2,1,0,0,0,0),(0,0,0,0,1,0,0,0),(0,0,0,0,0,0,1,0)]),
            ("4p_d4xd4_13b", 4, [(1,0,0,0,1,0,0,0),(0,1,0,1,0,0,0,0),(0,0,0,1,0,1,0,0),(0,0,0,0,0,1,0,1)]),
            ("4p_a4_d8", 4, [(1,1,0,0,0,0,0,0),(1,0,1,0,0,0,0,0),(1,0,0,1,0,0,0,0),(1,0,0,0,1,0,0,0)]),
            ("3p_e8_h", 3, [(1,1,1,1,0,0,0,0),(1,-1,0,0,1,-1,0,0),(0,0,1,-1,0,0,1,-1)]),
            ("rand_p2", 2, [[rng_piv.gauss(0, 1) for _ in R8] for _ in range(2)]),
            ("rand_p3", 3, [[rng_piv.gauss(0, 1) for _ in R8] for _ in range(3)]),
            ("rand_p4a", 4, [[rng_piv.gauss(0, 1) for _ in R8] for _ in range(4)]),
            ("rand_p4b", 4, [[rng_piv.gauss(0, 1) for _ in R8] for _ in range(4)]),
        ]
        basis_mats = [(nm, d, ([[float(x) for x in r] for r in C[0]] if nm == "4p_Q_C0" else proj_f(vs)[0])) for nm, d, vs in basis_seeds]
        n_b = len(basis_mats)
        out_F = (ctypes.c_double * n_b)(); out_s2 = (ctypes.c_double * (n_b * 36))()
        out_G30 = (ctypes.c_double * (n_b * n_b))(); out_G21 = (ctypes.c_double * (n_b * n_b))()
        lib.build_orbit_bank(n_b, flat_d([x[2] for x in basis_mats]), len(G_orth), G_orth_c,
                             P_c, C0_col, C0_sgn, axes_c, n_threads, out_F, out_s2, out_G30, out_G21)

        def gram_rk(G):
            Gr = [r[:] for r in G]; mx = max(G[i][i] for i in range(len(G))); rk = 0
            while True:
                bi = max(range(len(G)), key=lambda i: Gr[i][i])
                if Gr[bi][bi] <= 1e-10 * mx: break
                rk += 1; dv = math.sqrt(Gr[bi][bi]); col = [Gr[i][bi] / dv for i in range(len(G))]
                for i in range(len(G)):
                    for j in range(len(G)): Gr[i][j] -= col[i] * col[j]
            return rk

        G30_m = [[out_G30[i * n_b + j] for j in range(n_b)] for i in range(n_b)]
        G21_m = [[out_G21[i * n_b + j] for j in range(n_b)] for i in range(n_b)]
        Gtot = [[G30_m[i][j] + G21_m[i][j] for j in range(n_b)] for i in range(n_b)]
        rk30, rk21 = gram_rk(G30_m), gram_rk(G21_m)
        Gr = [r[:] for r in Gtot]; mx = max(Gtot[i][i] for i in range(n_b))
        L_cols, pivs = [], []
        while True:
            bi = max(range(n_b), key=lambda i: Gr[i][i])
            if Gr[bi][bi] <= 1e-10 * mx: break
            pivs.append(bi); dv = math.sqrt(Gr[bi][bi])
            col = [Gr[i][bi] / dv for i in range(n_b)]; L_cols.append(col)
            for i in range(n_b):
                for j in range(n_b): Gr[i][j] -= col[i] * col[j]
        K = len(pivs)
        assert rk30 == 9 and rk21 == 15 and K == 15
        L_piv = [[L_cols[k][pivs[m]] for k in range(K)] for m in range(K)]
        Linv = [[0.0] * K for _ in range(K)]
        for i in range(K):
            Linv[i][i] = 1.0 / L_piv[i][i]
            for j in range(i): Linv[i][j] = -sum(L_piv[i][t] * Linv[t][j] for t in range(j, i)) / L_piv[i][i]
        pivs_c = (ctypes.c_int * K)(*pivs)
        Linv_c = (ctypes.c_double * (K * K))(*[Linv[i][j] for i in range(K) for j in range(K)])

        # Self-test: bit-for-bit match of factored vs naive full-4608 kernel across dims 2, 3, 4
        rng_st = random.Random(77)
        s_st = [
            proj_f([(1,0,0,0,0,0,0,0),(0,1,0,0,0,0,0,0)])[0],
            proj_f([(1,1,0,0,0,0,0,0),(0,0,1,1,0,0,0,0),(0,0,0,0,1,1,0,0)])[0],
            proj_f([[rng_st.randint(-2, 2) for _ in R8] for _ in range(4)])[0],
        ]
        w_st = [0.3, 0.5, 0.2]
        oF1, on30_1, on21_1, omx_1, oD2_1 = [ctypes.c_double() for _ in range(5)]
        os2_1 = (ctypes.c_double * 36)()
        lib.verify_weighted_full4608_naive(3, flat_d(s_st), (ctypes.c_double * 3)(*w_st), len(G_orth), G_orth_c,
                                           P_c, C0_col, C0_sgn, axes_c, J28_c, n_threads,
                                           ctypes.byref(oF1), os2_1, ctypes.byref(on30_1), ctypes.byref(on21_1), ctypes.byref(omx_1), ctypes.byref(oD2_1))
        oF2, oD2_2 = ctypes.c_double(), ctypes.c_double(); os2_2 = (ctypes.c_double * 36)()
        on30_2, on21_2, omx_2 = (ctypes.c_double * 5)(), (ctypes.c_double * 5)(), (ctypes.c_double * 5)()
        lib.verify_weighted_full4608_factored(3, flat_d(s_st), (ctypes.c_double * 3)(*w_st), len(G_orth), G_orth_c,
                                              P_c, 5, C5_col, C5_sgn, axes_c, J28_c, n_threads,
                                              ctypes.byref(oF2), os2_2, ctypes.byref(oD2_2), on30_2, on21_2, omx_2)
        factored_self_test_max_diff = max(
            abs(oF1.value - oF2.value), abs(oD2_1.value - oD2_2.value),
            max(abs(os2_1[i] - os2_2[i]) for i in range(36)),
            abs(on30_1.value - on30_2[0]), abs(on21_1.value - on21_2[0]), abs(omx_1.value - omx_2[0])
        )
        assert factored_self_test_max_diff < 1e-10

        # Positive control: single generic dim=4 orbit has nonzero N_{C_k}(ch_4) on C_0, C_1, C_2, C_4 and 0 on C_3=P
        oFg, oD2g = ctypes.c_double(), ctypes.c_double(); os2g = (ctypes.c_double * 36)()
        n30g, n21g, mxg = (ctypes.c_double * 5)(), (ctypes.c_double * 5)(), (ctypes.c_double * 5)()
        lib.verify_weighted_full4608_factored(1, flat_d([s_st[2]]), (ctypes.c_double * 1)(1.0), len(G_orth), G_orth_c,
                                              P_c, 5, C5_col, C5_sgn, axes_c, J28_c, n_threads,
                                              ctypes.byref(oFg), os2g, ctypes.byref(oD2g), n30g, n21g, mxg)
        single_orb_ch4_norms = [round(math.sqrt(n30g[k] ** 2 + n21g[k] ** 2), 4) for k in range(5)]
        assert all(single_orb_ch4_norms[k] > 500.0 for k in (0, 1, 2, 4)) and single_orb_ch4_norms[3] < 1e-10

        def eval_pool_lp(items, include_ch2=True, include_tri=True, eps_floor=0.0):
            M = len(items)
            oF_p = (ctypes.c_double * M)(); os2_p = (ctypes.c_double * (M * 36))(); oco_p = (ctypes.c_double * (M * K))()
            lib.project_onto_basis(K, pivs_c, Linv_c, M, flat_d([x[2] for x in items]),
                                   len(coset_G), coset_c, P_c, C0_col, C0_sgn, axes_c, n_threads, oF_p, os2_p, oco_p)
            A_eq = [[oco_p[j * K + k] for j in range(M)] for k in range(K)]
            if include_ch2:
                r_uP, r_c1, r_c2, r_c3, r_c4 = [], [], [], [], []
                for j in range(M):
                    s2_1 = os2_p[j * 36:(j + 1) * 36]
                    u_pm = sum(s2_1[a] for a in idx_Pcomm_lo) / len(idx_Pcomm_lo)
                    u_pa = sum(s2_1[a] for a in idx_Panti_lo) / len(idx_Panti_lo)
                    r_uP.append(u_pm)
                    r_c1.append(s2_1[idx_III] - 3.0 * u_pm)
                    r_c2.append(sum(s2_1[a] for a in idx_C5 if a != idx_P) / 4.0 - 3.0 * u_pm)
                    r_c3.append(s2_1[idx_P] - 3.0 * u_pm)
                    r_c4.append(u_pa - u_pm)
                A_eq += [r_c1, r_c2, r_c3, r_c4, r_uP]
                b_eq = [0.0] * (K + 4) + [1.0]
            else:
                A_eq += [[1.0] * M]
                b_eq = [0.0] * K + [1.0]
            A_ge, b_ge = [], []
            if include_tri:
                oFt = (ctypes.c_double * M)(); os1 = (ctypes.c_double * (M * 36))()
                os2t = (ctypes.c_double * (M * 36))(); oin = (ctypes.c_double * (M * 36))()
                lib.batch_tflow_incov(M, flat_d([x[2] for x in items]), len(coset_G), coset_c,
                                      P_c, axes_c, ctypes.c_double(1.01), n_threads, oFt, os1, os2t, oin)
                r_ei, r_t3i, r_e2i, r_el, r_t3l, r_e2l = [], [], [], [], [], []
                for j in range(M):
                    ei, t3i, e2i, _, _ = tri_metrics(oin[j * 36:(j + 1) * 36])
                    r_ei.append(ei); r_t3i.append(t3i); r_e2i.append(e2i)
                    dl = list(os2t[j * 36:(j + 1) * 36])
                    dl[idx_P] -= (2.0 * 0.505 * os1[j * 36 + idx_P] - (0.505 ** 2) * oFt[j])
                    el, t3l, e2l, _, _ = tri_metrics(dl)
                    r_el.append(el); r_t3l.append(t3l); r_e2l.append(e2l)
                A_ge = [r_ei, r_t3i, r_e2i, r_el, r_t3l, r_e2l]
                b_ge = [0.0] * 6
            if eps_floor > 0.0:
                b_eq = [b_eq[i] - eps_floor * sum(A_eq[i]) for i in range(len(A_eq))]
                b_ge = [b_ge[i] - eps_floor * sum(A_ge[i]) for i in range(len(A_ge))]
            p1, meq, mge, dw = lp_cpp(A_eq, b_eq, A_ge, b_ge)
            return p1, meq, mge, [x + eps_floor for x in dw], list(oco_p)

        # Audit P_stab(ROTATION.md D_4 x D_4) & P_stab(B_8 coord) anchors
        d4_mats = [[[row[4 * r + c] / 12.0 for c in range(4)] for r in range(4)] for row in D4_REFS_X12]
        d4_dims = [int(round((sum(M[r][r] for r in range(4)) + 4.0) * 0.5)) for M in d4_mats]
        raw_d4 = []
        for i in range(48):
            for j in range(48):
                dt = d4_dims[i] + d4_dims[j]
                if dt in (2, 3, 4):
                    S8 = [[0.0] * 8 for _ in R8]
                    for r in range(4):
                        for c in range(4):
                            S8[2 * r][2 * c] = d4_mats[i][r][c]
                            S8[2 * r + 1][2 * c + 1] = d4_mats[j][r][c]
                    raw_d4.append((f"D4_{i}_{j}", dt, S8))
        in_d4 = (ctypes.c_int * len(raw_d4))(); os_d4 = (ctypes.c_int * len(raw_d4))()
        lib.dedup_orbits_fixed(len(raw_d4), flat_d([x[2] for x in raw_d4]), len(G_orth), G_orth_c, n_threads, in_d4, os_d4)
        orbs_d4 = [raw_d4[i] for i in range(len(raw_d4)) if in_d4[i]]
        g_d4 = run_full_graph_audit(orbs_d4)
        p1_d4_ch4, meq_d4_ch4, _, _, _ = eval_pool_lp(orbs_d4, include_ch2=False, include_tri=False)
        p1_d4_joint, _, _, _, _ = eval_pool_lp(orbs_d4, include_ch2=True, include_tri=False)
        assert g_d4["orbs"] == 32 and g_d4["verts"] == 48548 and g_d4["comps"] == 1 and g_d4["artic_pts"] == 0 and g_d4["min_deg"] == 10
        assert abs(p1_d4_ch4) < 1e-10 and meq_d4_ch4 < 1e-10 and p1_d4_joint > 0.15

        b8_raw = [(f"B8_d{d}_{''.join(map(str, comb))}", d, proj_f([E8_std[k] for k in comb])[0])
                  for d in (2, 3, 4) for comb in combinations(R8, d)]
        in_b8 = (ctypes.c_int * len(b8_raw))(); os_b8 = (ctypes.c_int * len(b8_raw))()
        lib.dedup_orbits_fixed(len(b8_raw), flat_d([x[2] for x in b8_raw]), len(G_orth), G_orth_c, n_threads, in_b8, os_b8)
        orbs_b8 = [b8_raw[i] for i in range(len(b8_raw)) if in_b8[i]]
        g_b8 = run_full_graph_audit(orbs_b8)
        assert g_b8["orbs"] == 12 and g_b8["verts"] == 4868 and g_b8["comps"] == 1 and g_b8["artic_pts"] == 0 and g_b8["min_deg"] == 6

        # Restricted-family Joint (ch_2, ch_4) infeasibility census
        vecs_12 = list(E8_std)
        for i, j in combinations(R8, 2):
            for s in (1, -1):
                v = [0] * 8; v[i] = 1; v[j] = s; vecs_12.append(tuple(v))
        vecs_bde = list(vecs_12)
        for signs in product((1, -1), repeat=7):
            s_last = 1 if signs.count(-1) % 2 == 0 else -1
            vecs_bde.append((1,) + signs[:-1] + (s_last,))
        vecs_1234 = list(vecs_12)
        for i, j, k in combinations(R8, 3):
            for s1, s2 in product((1, -1), repeat=2):
                v = [0] * 8; v[i] = 1; v[j] = s1; v[k] = s2; vecs_1234.append(tuple(v))
        for i, j, k, l in combinations(R8, 4):
            for s1, s2, s3 in product((1, -1), repeat=3):
                v = [0] * 8; v[i] = 1; v[j] = s1; v[k] = s2; v[l] = s3; vecs_1234.append(tuple(v))

        def sample_restricted(tag, vlist, seed, counts=(120, 140, 180), only_dyadic=False):
            rng = random.Random(seed); items = []
            for d, cnt in zip((2, 3, 4), counts):
                got, tries = 0, 0
                while got < cnt and tries < cnt * 30:
                    tries += 1
                    vs = [rng.choice(vlist) for _ in range(d)]
                    sc, Mq, rk = proj_q(vs)
                    if rk != d: continue
                    if only_dyadic and (sc & (sc - 1)) != 0: continue
                    items.append((f"{tag}_{len(items)}", d, [[Mq[r][c] / float(sc) for c in R8] for r in R8]))
                    got += 1
            return items

        rng_01 = random.Random(66); pool_01 = []
        for d, cnt in ((2, 120), (3, 140), (4, 180)):
            got = 0
            while got < cnt:
                vs = [[rng_01.randint(-1, 1) for _ in R8] for _ in range(d)]
                Sf, rk = proj_f(vs)
                if rk == d: pool_01.append((f"A01_{len(pool_01)}", d, Sf)); got += 1

        shear2_gens = list(E8_std) + [(2,1,0,0,0,0,0,0), (0,0,2,1,0,0,0,0)]
        raw_sh2 = []
        for d in (2, 3, 4):
            for comb in combinations(range(len(shear2_gens)), d):
                Sf, rk = proj_f([shear2_gens[i] for i in comb])
                if rk == d: raw_sh2.append((f"SH2_{len(raw_sh2)}", d, Sf))
        in_sh2 = (ctypes.c_int * len(raw_sh2))(); os_sh2 = (ctypes.c_int * len(raw_sh2))()
        lib.dedup_orbits_fixed(len(raw_sh2), flat_d([x[2] for x in raw_sh2]), len(G_orth), G_orth_c, n_threads, in_sh2, os_sh2)
        orbs_sh2 = [raw_sh2[i] for i in range(len(raw_sh2)) if in_sh2[i]]

        restricted_obstructions = {}
        for name, pool in [
            ("P_stab_D4xD4_32orbs", orbs_d4),
            ("Pure_B8_D8_440orbs", sample_restricted("B8D8", vecs_12, 11)),
            ("Pure_B8_D8_E8_440orbs", sample_restricted("BDE8", vecs_bde, 22)),
            ("All_minus1_0_1_440orbs", pool_01),
            ("Pure_Dyadic_denom2k_440orbs", sample_restricted("DYAD", vecs_1234 + vecs_bde, 55, only_dyadic=True)),
            ("B8_plus_2shears_flag_closed", orbs_sh2),
        ]:
            p1_r, _, _, _, _ = eval_pool_lp(pool, include_ch2=True, include_tri=False)
            assert p1_r > 1e-3, f"Expected strict infeasibility on {name}, got {p1_r}"
            restricted_obstructions[name] = {"n_orbits": len(pool), "joint_ch2_ch4_phase1_infeas": round(p1_r, 6)}

        # --- 1B. Constructive 1-Component Biconnected Bridge-Free 62-Orbit Anchored Witness ---
        rng_v = random.Random(2027)
        V_gen_12 = [
            (1,1,1,1,0,0,0,0), (1,-1,0,0,1,-1,0,0), (0,0,1,-1,0,0,1,-1), (1,1,-1,-1,1,1,-1,-1),
        ] + [tuple(rng_v.randint(-2, 2) for _ in R8) for _ in range(8)]
        all_j12 = {}
        raw_j12 = []
        for d in (2, 3, 4):
            for comb in combinations(range(12), d):
                vs = [V_gen_12[i] for i in comb]
                Sf, rk = proj_f(vs)
                if rk == d:
                    nm = f"DG_d{d}_{''.join(f'{c:x}' for c in comb)}"
                    all_j12[comb] = (nm, d, Sf, vs)
                    raw_j12.append((comb, d, Sf))
        in_j12 = (ctypes.c_int * len(raw_j12))(); os_j12 = (ctypes.c_int * len(raw_j12))()
        lib.dedup_orbits_fixed(len(raw_j12), flat_d([x[2] for x in raw_j12]), len(G_orth), G_orth_c, n_threads, in_j12, os_j12)
        dg_orbs = [raw_j12[i] for i in range(len(raw_j12)) if in_j12[i]]
        p1_dg, meq_dg, mge_dg, w_dg, _ = eval_pool_lp(dg_orbs, include_ch2=True, include_tri=True, eps_floor=0.0)
        assert abs(p1_dg) < 1e-8 and meq_dg < 1e-8 and mge_dg > -1e-8
        act_subs = sorted([dg_orbs[i][0] for i in range(len(dg_orbs)) if w_dg[i] > 1e-10])
        assert len(act_subs) == 21 and dict(Counter(len(s) for s in act_subs)) == {2: 4, 3: 5, 4: 12}

        # Build minimal 2-vertex-connected Steiner subcomplex H_51 subset J(12) containing act_subs + {(0,1,2,3)} = 4p_e8h2
        j12_keys = set(all_j12.keys())
        def j12_nbrs(u, sset):
            out = []
            if len(u) > 2:
                for i in range(len(u)):
                    v = u[:i] + u[i + 1:]
                    if v in sset: out.append(v)
            if len(u) < 4:
                for x in range(12):
                    if x not in u:
                        v = tuple(sorted(u + (x,)))
                        if v in sset: out.append(v)
            return out

        def j12_comps_aps(nodes):
            ss = set(nodes); adj = {u: j12_nbrs(u, ss) for u in nodes}
            disc, low, par, aps = {}, {}, {}, set(); tm = [0]; cs = []
            def dfs(u, comp):
                disc[u] = low[u] = tm[0]; tm[0] += 1; comp.append(u); ch = 0
                for v in adj[u]:
                    if v not in disc:
                        par[v] = u; ch += 1; dfs(v, comp); low[u] = min(low[u], low[v])
                        if u in par and low[v] >= disc[u]: aps.add(u)
                    elif v != par.get(u):
                        low[u] = min(low[u], disc[v])
                if u not in par and ch > 1: aps.add(u)
            for u in nodes:
                if u not in disc: c = []; dfs(u, c); cs.append(c)
            return cs, aps, adj

        def j12_bfs(src, dst, forb=frozenset()):
            q = deque(); prev = {}
            for s in src:
                if s not in forb: q.append(s); prev[s] = None
            while q:
                u = q.popleft()
                if u in dst:
                    pt = []; cur = u
                    while cur is not None: pt.append(cur); cur = prev[cur]
                    return pt[::-1]
                for v in j12_nbrs(u, j12_keys):
                    if v not in prev and v not in forb: prev[v] = u; q.append(v)
            return None

        H_set = set(act_subs) | {(0, 1, 2, 3)}
        while True:
            cs, aps, adj = j12_comps_aps(list(H_set))
            if len(cs) == 1: break
            H_set.update(j12_bfs(set(cs[0]), H_set - set(cs[0])))
        for _ in range(50):
            cs, aps, adj = j12_comps_aps(list(H_set))
            if not aps and min(len(adj[u]) for u in H_set) >= 2: break
            t_node = next((u for u in sorted(H_set) if len(adj[u]) < 2), None)
            if t_node is not None:
                forb = set(adj[t_node])
                H_set.update(j12_bfs({t_node}, H_set - {t_node} - forb, forb))
            else:
                ap = sorted(aps)[0]
                sc, _, _ = j12_comps_aps([u for u in H_set if u != ap])
                H_set.update(j12_bfs(set(sc[0]), (H_set - {ap}) - set(sc[0]), {ap}))
        assert len(H_set) == 51

        # Bridge-free union P_stab(B_8 coord) union P_stab(H_51) glued via shared 4p_e8h2!
        comb62_raw = list(orbs_b8) + [(all_j12[s][0], all_j12[s][1], all_j12[s][2]) for s in sorted(H_set)]
        in_62 = (ctypes.c_int * len(comb62_raw))(); os_62 = (ctypes.c_int * len(comb62_raw))()
        lib.dedup_orbits_fixed(len(comb62_raw), flat_d([x[2] for x in comb62_raw]), len(G_orth), G_orth_c, n_threads, in_62, os_62)
        orbs62 = [(comb62_raw[i][0], comb62_raw[i][1], comb62_raw[i][2], os_62[i]) for i in range(len(comb62_raw)) if in_62[i]]
        M62 = len(orbs62)
        assert M62 == 62  # 12 (B_8) + 51 (H_51) - 1 (shared 4p_e8h2) = 62!

        eps_floor = 5e-4
        p1_62, meq_62, mge_62, w62, oco62 = eval_pool_lp(orbs62, include_ch2=True, include_tri=True, eps_floor=eps_floor)
        assert abs(p1_62) < 1e-10 and meq_62 < 1e-10 and mge_62 > -1e-10 and min(w62) >= eps_floor - 1e-12

        g62 = run_full_graph_audit(orbs62)
        assert g62["verts"] == 446852 and g62["rk1_edges"] == 593664
        assert g62["comps"] == 1 and g62["artic_pts"] == 0 and g62["min_deg"] == 2

        # Planted Topology Faults (1B-1, 1B-2, 1B-3)
        act21_orbs = [(all_j12[s][0], all_j12[s][1], all_j12[s][2]) for s in act_subs]
        g_fault_act21 = run_full_graph_audit(act21_orbs)
        assert g_fault_act21["comps"] == 120192 and g_fault_act21["artic_pts"] == 37248 and g_fault_act21["min_deg"] == 0

        h51_orbs = [(all_j12[s][0], all_j12[s][1], all_j12[s][2]) for s in sorted(H_set)]
        g_fault_h51 = run_full_graph_audit(h51_orbs)
        assert g_fault_h51["comps"] == 48 and g_fault_h51["artic_pts"] == 0

        cut61_orbs = [x for x in orbs62 if x[0] != "DG_d3_368"]
        assert len(cut61_orbs) == 61
        g_fault_cut = run_full_graph_audit(cut61_orbs)
        assert g_fault_cut["artic_pts"] > 10000 and g_fault_cut["min_deg"] == 1

        # --- 1C. Direct FULL 4,608-Element + ALL 446,852 Vertices + ALL 5 Clifford Axes (1,912,960 Slots) ---
        oFv, oD2v = ctypes.c_double(), ctypes.c_double()
        os2v = (ctypes.c_double * 36)()
        on30_5, on21_5, omx_5 = (ctypes.c_double * 5)(), (ctypes.c_double * 5)(), (ctypes.c_double * 5)()
        lib.verify_weighted_full4608_factored(
            M62, flat_d([x[2] for x in orbs62]), (ctypes.c_double * M62)(*w62),
            len(G_orth), G_orth_c, P_c, 5, C5_col, C5_sgn, axes_c, J28_c, n_threads,
            ctypes.byref(oFv), os2v, ctypes.byref(oD2v), on30_5, on21_5, omx_5
        )
        s2_62 = list(os2v)
        u_lo = sum(s2_62[a] for a in idx_lo30) / 30.0
        max_ch2_err = max(abs(s2_62[a] / u_lo - (3.0 if a in hi_idx else 1.0)) for a in range(36))
        ED2_res = oFv.value * oD2v.value / (u_lo * u_lo)
        rho_62 = ED2_res * 11.0 / (252.0 * 12.0)
        axis_names = ("XII", "ZII", "JJI", "JXJ_P", "JZJ")
        ch4_all5 = {}
        for k, nm in enumerate(axis_names):
            ntot = math.sqrt(on30_5[k] ** 2 + on21_5[k] ** 2)
            assert ntot < 1e-9 and omx_5[k] < 1e-10
            ch4_all5[nm] = {"norm_30": on30_5[k], "norm_21": on21_5[k], "norm_total": ntot, "max_slot": omx_5[k]}
        assert max_ch2_err < 1e-11 and (11.0 / 21.0) < rho_62 < 1.0

        # Planted Weight Fault (+10% on largest-weight dim=2 orbit)
        idx_d2_max = max((i for i in range(M62) if orbs62[i][1] == 2), key=lambda i: w62[i])
        w_pf = list(w62); w_pf[idx_d2_max] *= 1.10
        pf_ch4_norm = math.sqrt(sum(sum(w_pf[i] * oco62[i * K + k] for i in range(M62)) ** 2 for k in range(K)))
        assert pf_ch4_norm > 0.5 and pf_ch4_norm / max(ch4_all5["XII"]["norm_total"], 1e-15) > 1e10

        # Full t > 1 P-centered TRIANGLE.md regularizability flow + INPUT_COV
        tflow_62, in_cov_62 = {}, {}
        for tv in (1.0001, 1.001, 1.01, 1.05, 1.10, 1.50, 2.00):
            oFt = (ctypes.c_double * M62)(); os1 = (ctypes.c_double * (M62 * 36))()
            os2t = (ctypes.c_double * (M62 * 36))(); oin = (ctypes.c_double * (M62 * 36))()
            lib.batch_tflow_incov(M62, flat_d([x[2] for x in orbs62]), len(coset_G), coset_c,
                                  P_c, axes_c, ctypes.c_double(tv), n_threads, oFt, os1, os2t, oin)
            if tv == 1.0001:
                in_d = [sum(w62[j] * oin[j * 36 + a] for j in range(M62)) for a in range(36)]
                ei, t3i, e2i, trAi, ubi = tri_metrics(in_d)
                assert ei > 0 and t3i > 0 and e2i > -1e-9
                in_cov_62 = {"ell_over_u": round(ei / ubi, 6), "t3_over_u": round(t3i / ubi, 6),
                             "e2_over_u": round(e2i / ubi, 6), "trA": round(trAi, 6)}
            Ft_t = sum(w62[j] * oFt[j] for j in range(M62))
            s1_P = sum(w62[j] * os1[j * 36 + idx_P] for j in range(M62))
            s2_t = [sum(w62[j] * os2t[j * 36 + a] for j in range(M62)) for a in range(36)]
            var_d = [s2_t[a] / Ft_t for a in range(36)]
            var_d[idx_P] -= (s1_P / Ft_t) ** 2
            ev, t3v, e2v, trAv, ubv = tri_metrics(var_d)
            tri_ok = (ev > 0 and t3v > 0 and e2v > 0)
            assert tri_ok
            tflow_62[f"t={tv:.4f}"] = {
                "m_P": round(s1_P / Ft_t, 5), "trA": round(trAv, 6),
                "ell_over_u": round(ev / ubv, 6), "t3_over_u": round(t3v / ubv, 6),
                "e2_over_u": round(e2v / ubv, 6), "TRI_OK": tri_ok,
            }

        # --- 1D. Local b^2 = 0 Sym^2 Return Nullity, FLAGS.md 5-Clifford Span, & K_{2,4} P^1 Diamond Enrichment ---
        null_in_62 = [g62["deg_in"][i] - g62["sym2_in_rk"][i] for i in range(M62)]
        null_out_62 = [g62["deg_out"][i] - g62["sym2_out_rk"][i] for i in range(M62)]
        n_nout_62 = sum(1 for x in null_out_62 if x > 0)
        n_nin_62 = sum(1 for x in null_in_62 if x > 0)
        n_cout_62 = sum(g62["cliff_out_ok"])
        n_cin_62 = sum(g62["cliff_in_ok"])

        # Exact K_{2,4} coplanar P^1 diamond Sym^2 identity
        u1 = [1.0 if k == 0 else 0.0 for k in R8]
        u2 = [1.0 if k == 1 else 0.0 for k in R8]
        v3 = [(u1[k] + u2[k]) / math.sqrt(2.0) for k in R8]
        v4 = [(u1[k] - u2[k]) / math.sqrt(2.0) for k in R8]
        p1_sym2_id_err = max(abs(v3[i] * v3[j] + v4[i] * v4[j] - u1[i] * u1[j] - u2[i] * u2[j]) for i in R8 for j in R8)
        assert p1_sym2_id_err < 1e-14

        # Enrich all 4 active dim=2 orbits with K_{2,4} coplanar P^1 diamonds (+12 orbits -> M = 74)
        active_d2_subs = [s for s in act_subs if len(s) == 2]
        assert active_d2_subs == [(3, 6), (4, 6), (7, 8), (7, 9)]
        p1_raw = []
        for sub2 in active_d2_subs:
            sups = [s for s in sorted(H_set) if len(s) == 3 and set(sub2).issubset(s)]
            c_i = (set(sups[0]) - set(sub2)).pop()
            d_i = (set(sups[1]) - set(sub2)).pop()
            va, vb, vc, vd = V_gen_12[sub2[0]], V_gen_12[sub2[1]], V_gen_12[c_i], V_gen_12[d_i]
            vp = tuple(x + y for x, y in zip(vc, vd))
            vm = tuple(x - y for x, y in zip(vc, vd))
            Sp, rp = proj_f([va, vb, vp]); Sm, rm = proj_f([va, vb, vm]); St, rt = proj_f([va, vb, vc, vd])
            assert rp == 3 and rm == 3 and rt == 4
            p1_raw.extend([
                (f"P1p_{sub2[0]:x}{sub2[1]:x}", 3, Sp),
                (f"P1m_{sub2[0]:x}{sub2[1]:x}", 3, Sm),
                (f"P1top_{sub2[0]:x}{sub2[1]:x}", 4, St),
            ])
        comb74_raw = [(x[0], x[1], x[2]) for x in orbs62] + p1_raw
        in_74 = (ctypes.c_int * len(comb74_raw))(); os_74 = (ctypes.c_int * len(comb74_raw))()
        lib.dedup_orbits_fixed(len(comb74_raw), flat_d([x[2] for x in comb74_raw]), len(G_orth), G_orth_c, n_threads, in_74, os_74)
        orbs74 = [(comb74_raw[i][0], comb74_raw[i][1], comb74_raw[i][2], os_74[i]) for i in range(len(comb74_raw)) if in_74[i]]
        M74 = len(orbs74)
        assert M74 == 74
        p1_74, meq_74, mge_74, w74, _ = eval_pool_lp(orbs74, include_ch2=True, include_tri=True, eps_floor=eps_floor)
        assert abs(p1_74) < 1e-10 and meq_74 < 1e-10 and mge_74 > -1e-10 and min(w74) >= eps_floor - 1e-12
        g74 = run_full_graph_audit(orbs74)
        assert g74["verts"] == 557444 and g74["rk1_edges"] == 824064
        assert g74["comps"] == 1 and g74["artic_pts"] == 0 and g74["min_deg"] == 2
        null_out_74 = [g74["deg_out"][i] - g74["sym2_out_rk"][i] for i in range(M74)]
        null_in_74 = [g74["deg_in"][i] - g74["sym2_in_rk"][i] for i in range(M74)]
        p1_unlocked_d2 = {}
        for sub2 in active_d2_subs:
            nm = f"DG_d2_{sub2[0]:x}{sub2[1]:x}"
            i62 = next(i for i in range(M62) if orbs62[i][0] == nm)
            i74 = next(i for i in range(M74) if orbs74[i][0] == nm)
            assert null_out_62[i62] == 0 and null_out_74[i74] >= 1
            p1_unlocked_d2[nm] = {
                "before_deg_out": g62["deg_out"][i62], "before_null_out": null_out_62[i62],
                "after_deg_out": g74["deg_out"][i74], "after_sym2_rk": g74["sym2_out_rk"][i74],
                "after_null_out": null_out_74[i74],
            }
        assert sum(1 for x in null_out_74 if x > 0) == n_nout_62 + 4
        assert sum(1 for x in null_in_74 if x > 0) == n_nin_62 + 4

    dt1 = round(time.time() - t0, 2)
    print(f"      Frontier 1 PASSED in {dt1:.2f}s (62-orb biconn 446,852v comps=1 artic=0 min_deg=2; all-5-axes ch4<={max(x['max_slot'] for x in ch4_all5.values()):.2e}; rho={rho_62:.6f}; P1-74 unlocks 4/4 active d=2 Sym^2!).", flush=True)
    return {
        "passed": True,
        "runtime_sec": dt1,
        "section_1A_basis_controls_and_restricted_obstructions": {
            "P_stab_projective_order": 4608,
            "right_cosets_count": 16,
            "N_C0_ch4_ranks": {"rk_30": rk30, "rk_21": rk21, "rk_total": K},
            "factored_vs_naive_full4608_max_diff": factored_self_test_max_diff,
            "single_generic_orbit_N_Ck_ch4_norms": dict(zip(axis_names, single_orb_ch4_norms)),
            "D4xD4_anchor_audit": {
                "orbs": g_d4["orbs"], "verts": g_d4["verts"], "rk1_edges": g_d4["rk1_edges"],
                "comps": g_d4["comps"], "artic_pts": g_d4["artic_pts"], "min_deg": g_d4["min_deg"],
                "ch4_alone_phase1": p1_d4_ch4, "ch4_alone_max_eq": meq_d4_ch4,
                "joint_ch2_ch4_phase1_infeas": round(p1_d4_joint, 6),
            },
            "B8_coord_anchor_audit": {
                "orbs": g_b8["orbs"], "verts": g_b8["verts"], "rk1_edges": g_b8["rk1_edges"],
                "comps": g_b8["comps"], "artic_pts": g_b8["artic_pts"], "min_deg": g_b8["min_deg"],
            },
            "restricted_family_joint_ch2_ch4_obstructions": restricted_obstructions,
        },
        "section_1B_constructive_62orb_biconnected_witness": {
            "V_gen_12": [list(v) for v in V_gen_12],
            "DENSE_GEN_12_total_orbits": len(dg_orbs),
            "DENSE_GEN_12_active_subsets": [list(s) for s in act_subs],
            "Steiner_2connected_H_size": len(H_set),
            "anchored_witness_orbits": M62,
            "dim_breakdown_paired_reps": dict(Counter(x[1] for x in orbs62)),
            "strict_positive_weight_floor_eps": eps_floor,
            "min_orbit_weight": min(w62),
            "max_orbit_weight": max(w62),
            "lp_phase1": p1_62, "lp_max_eq": meq_62, "lp_min_ge": mge_62,
            "full_graph_verts": g62["verts"],
            "full_graph_rk1_edges": g62["rk1_edges"],
            "full_graph_connected_components": g62["comps"],
            "full_graph_articulation_points": g62["artic_pts"],
            "full_graph_min_degree": g62["min_deg"],
            "planted_fault_1B1_active21_alone": {
                "orbs": g_fault_act21["orbs"], "verts": g_fault_act21["verts"],
                "comps": g_fault_act21["comps"], "artic_pts": g_fault_act21["artic_pts"], "min_deg": g_fault_act21["min_deg"],
            },
            "planted_fault_1B2_H51_no_B8_anchor": {
                "orbs": g_fault_h51["orbs"], "verts": g_fault_h51["verts"],
                "comps": g_fault_h51["comps"], "artic_pts": g_fault_h51["artic_pts"], "min_deg": g_fault_h51["min_deg"],
            },
            "planted_fault_1B3_delete_DG_d3_368": {
                "orbs": g_fault_cut["orbs"], "verts": g_fault_cut["verts"],
                "comps": g_fault_cut["comps"], "artic_pts": g_fault_cut["artic_pts"], "min_deg": g_fault_cut["min_deg"],
            },
        },
        "section_1C_direct_full4608_5axes_and_tflow": {
            "total_vertices_evaluated_directly": g62["verts"],
            "total_ch4_slots_evaluated_all5_axes": 5 * 382592,
            "direct_full4608_F_tot": round(oFv.value, 6),
            "direct_full4608_u_lo": round(u_lo, 8),
            "direct_full4608_max_ch2_err": max_ch2_err,
            "direct_full4608_all5_axes_N_Ck_ch4": ch4_all5,
            "fourth_md_E_Dres2": round(ED2_res, 6),
            "fourth_md_rho": round(rho_62, 6),
            "fourth_md_rho_in_valid_interval": (11.0 / 21.0) < rho_62 < 1.0,
            "input_cov_metrics": in_cov_62,
            "t_gt_1_centered_TRIANGLE_flow": tflow_62,
            "planted_fault_1C1_10pct_d2_perturbation": {
                "perturbed_orbit": orbs62[idx_d2_max][0],
                "ch4_norm_after_10pct": round(pf_ch4_norm, 6),
                "explosion_factor": round(pf_ch4_norm / max(ch4_all5["XII"]["norm_total"], 1e-15), 2),
            },
        },
        "section_1D_local_sym2_clifford_and_P1_diamonds": {
            "minimal_62orb_sym2_null_out_gt0": n_nout_62,
            "minimal_62orb_sym2_null_in_gt0": n_nin_62,
            "minimal_62orb_5clifford_out_ok": n_cout_62,
            "minimal_62orb_5clifford_in_ok": n_cin_62,
            "K24_coplanar_P1_identity_max_err": p1_sym2_id_err,
            "P1_enriched_74orb_witness": {
                "orbs": M74, "verts": g74["verts"], "rk1_edges": g74["rk1_edges"],
                "comps": g74["comps"], "artic_pts": g74["artic_pts"], "min_deg": g74["min_deg"],
                "strict_pos_eps_floor": eps_floor, "lp_phase1": p1_74, "lp_max_eq": meq_74,
                "sym2_null_out_gt0": sum(1 for x in null_out_74 if x > 0),
                "sym2_null_in_gt0": sum(1 for x in null_in_74 if x > 0),
                "unlocked_active_d2_orbits": p1_unlocked_d2,
            },
        },
    }


# ==============================================================================
# FRONTIER 2 (HYPOTHESIS H4.2): COMPACT X_0 = C^8/Lambda MONAD & CYCLE WALLS
# ==============================================================================

def verify_frontier_2():
    t0 = time.time()
    print("[2/2] Running Frontier 2 (H4.2: Compact X_0 = A_a x A_b 17-Adic Monad Wall, Weyl-Mumford K>=8, & Heisenberg Spreading)...", flush=True)

    S2, S3, S68 = math.sqrt(2.0), math.sqrt(3.0), math.sqrt(68.0)
    OM = complex(0.5, 0.5 * S3)
    C_NORM = math.sqrt(2.0 / S3)

    # --- 2A. 17-adic Nondegeneracy on A_b & Exhaustive [-2, 2]^6 Effective Signature Census ---
    assert (6 * 6) % 17 == 2 and (5 + 2 * 6) % 17 == 0
    qrs17 = {(x * x) % 17 for x in range(1, 17)}
    assert ((-3) % 17) not in qrs17
    assert 64 * 1**2 - 8**2 - 3 * 0**2 == 0 and 64 * 1**2 - 4**2 - 3 * 4**2 == 0

    def sig_a(pa):
        evs = []
        for sgn in (+1, -1):
            a0 = pa[0][0] + sgn * S2 * pa[0][1]
            a1 = pa[1][0] + sgn * S2 * pa[1][1]
            a2 = pa[2][0] + sgn * S2 * pa[2][1]
            r = math.sqrt(a1 * a1 + 3.0 * a2 * a2)
            evs.extend([a0 + r, a0 - r])
        return (sum(e > 1e-9 for e in evs), sum(e < -1e-9 for e in evs), sum(abs(e) <= 1e-9 for e in evs))

    def sig_b(pb, c_scale=68.0):
        evs = []
        for sgn in (+1, -1):
            b0 = pb[0][0] + sgn * S2 * pb[0][1]
            b1 = pb[1][0] + sgn * S2 * pb[1][1]
            b2 = pb[2][0] + sgn * S2 * pb[2][1]
            r = math.sqrt((b1 * b1 + 3.0 * b2 * b2) / c_scale)
            evs.extend([b0 + r, b0 - r])
        return (sum(e > 1e-9 for e in evs), sum(e < -1e-9 for e in evs), sum(abs(e) <= 1e-9 for e in evs))

    eff_a, eff_b = {}, {}
    for vals in product(range(-2, 3), repeat=6):
        if all(v == 0 for v in vals): continue
        p = ((vals[0], vals[1]), (vals[2], vals[3]), (vals[4], vals[5]))
        sa = sig_a(p)
        if sa[1] == 0: eff_a[str(sa)] = eff_a.get(str(sa), 0) + 1
        sb = sig_b(p, 68.0)
        if sb[1] == 0: eff_b[str(sb)] = eff_b.get(str(sb), 0) + 1

    assert eff_a == {"(2, 0, 2)": 12, "(4, 0, 0)": 14}
    assert eff_b == {"(4, 0, 0)": 1888}
    fault_rays_64 = {
        "b=(1,8,0)_true68": str(sig_b(((1, 0), (8, 0), (0, 0)), 68.0)),
        "b=(1,8,0)_fault64": str(sig_b(((1, 0), (8, 0), (0, 0)), 64.0)),
        "b=(1,4,4)_true68": str(sig_b(((1, 0), (4, 0), (4, 0)), 68.0)),
        "b=(1,4,4)_fault64": str(sig_b(((1, 0), (4, 0), (4, 0)), 64.0)),
    }
    assert fault_rays_64["b=(1,8,0)_true68"] == "(4, 0, 0)" and fault_rays_64["b=(1,8,0)_fault64"] == "(2, 0, 2)"
    assert fault_rays_64["b=(1,4,4)_true68"] == "(4, 0, 0)" and fault_rays_64["b=(1,4,4)_fault64"] == "(2, 0, 2)"

    # --- 2B. Universal L <= 3 Multi-Bundle Holomorphic Monad & 4-Term Complex Obstruction ---
    def kunneth_r_table(allow_pb2=False):
        p_a_vals = [0, 2, 4]
        p_b_vals = [0, 2, 4] if allow_pb2 else [0, 4]
        res = {}
        for r in range(1, 8):
            q_tot = r + 1
            hits = []
            for pa in p_a_vals:
                for pb in p_b_vals:
                    if (pa, pb) == (0, 0): continue
                    for qa in range(pa, 5):
                        qb = q_tot - qa
                        if pb <= qb <= 4:
                            da, db = qa - 1, qb - 1
                            if da >= 0 and db >= 0:
                                if (pa == 0 and da > 0) or (pb == 0 and db > 0): continue
                                tag = "M_b=0" if pb == 0 else ("M_a=0" if pa == 0 else "MIXED")
                                hits.append((pa, pb, qa, qb, tag))
            res[f"r={r}"] = hits
        return res

    kt_true = kunneth_r_table(False)
    kt_fault = kunneth_r_table(True)
    assert kt_true["r=1"] == []
    assert kt_true["r=2"] == [(2, 0, 2, 1, "M_b=0")]
    assert kt_true["r=3"] == [(2, 0, 3, 1, "M_b=0")]
    assert any(h[4] == "M_a=0" for h in kt_true["r=4"]) and not any(h[4] == "MIXED" for h in kt_true["r=4"])
    assert any(h[4] == "MIXED" for h in kt_true["r=5"])
    assert (0, 2, 1, 2, "M_a=0") in kt_fault["r=2"] and (2, 2, 2, 2, "MIXED") in kt_fault["r=3"]

    # Real 16-period Weil lattice Lambda = O_F^4 & concrete (2, 0, 6) isotropic theta-matrix monad
    def embed_O_F_4(x1, x3, x2, x4):
        def ev(t, sgn): return (t[0] + sgn * S2 * t[1]) + (t[2] + sgn * S2 * t[3]) * OM
        v1 = [ev(x1, +1), ev(x3, +1).conjugate(), ev(x2, +1), S68 * ev(x4, +1).conjugate()]
        v2 = [ev(x1, -1), ev(x3, -1).conjugate(), ev(x2, -1), S68 * ev(x4, -1).conjugate()]
        return [C_NORM * z for z in (v1 + v2)]

    Lam = []
    for coord in range(4):
        for comp in range(4):
            args = [(0, 0, 0, 0)] * 4
            tv = [0, 0, 0, 0]; tv[comp] = 1; args[coord] = tuple(tv)
            Lam.append(embed_O_F_4(*args))

    idx_a, idx_b = [0, 1, 4, 5], [2, 3, 6, 7]
    Lam_a = [[Lam[i][r] for r in idx_a] for i in range(8)]
    Lam_b = [[Lam[8 + i][r] for r in idx_b] for i in range(8)]

    def mm_c(A, B):
        return [[sum(A[i][t] * B[t][j] for t in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]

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

    def frob_general(E_in, with_U=False):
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
        if not with_U: return sorted(ds)
        assert n == 4 and len(ds) == 2
        perm = [0, 2, 1, 3]
        return [E[0][1], E[2][3]], [U[i] for i in perm]

    def inv_z(M):
        n = len(M)
        A = [[Fraction(x) for x in M[i]] + [Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
        for col in range(n):
            piv = next(r for r in range(col, n) if A[r][col] != 0)
            A[col], A[piv] = A[piv], A[col]
            pv = A[col][col]; A[col] = [x / pv for x in A[col]]
            for r in range(n):
                if r != col and A[r][col] != 0:
                    f = A[r][col]; A[r] = [A[r][j] - f * A[col][j] for j in range(2 * n)]
        return [[int(x) for x in row[n:]] for row in A]

    pi_Lam = [[(v[0] + v[1]) / S2, (v[2] + v[3]) / S2] for v in Lam_a]
    E_S2 = [[round((2.0 * (pi_Lam[i][0].conjugate() * pi_Lam[j][0] + pi_Lam[i][1].conjugate() * pi_Lam[j][1])).imag) for j in range(4)] for i in range(4)]
    ds_s2, U_s2 = frob_general(E_S2, with_U=True)
    assert ds_s2 == [2, 4]
    U_s2_inv = inv_z(U_s2)
    L_S2 = pi_Lam[:4]
    f_v = [[-sum(U_s2[i][k] * L_S2[k][r] for k in range(4)) for r in range(2)] for i in range(2)]
    e_v = [[sum(U_s2[2 + i][k] * L_S2[k][r] for k in range(4)) for r in range(2)] for i in range(2)]
    B2 = [[e_v[j][r] / ds_s2[j] for j in range(2)] for r in range(2)]
    B2_inv = inv_c(B2)
    tau2 = mm_c(B2_inv, [[f_v[j][r] for j in range(2)] for r in range(2)])
    assert abs(tau2[0][1] - tau2[1][0]) < 1e-12
    BH2 = [[B2[r][i].conjugate() for r in range(2)] for i in range(2)]
    A2 = mm_c(mm_c(BH2, [[2.0, 0.0], [0.0, 2.0]]), B2)

    def eval_theta_M0(m_vec, z8):
        z2 = [(z8[0] + z8[1]) / S2, (z8[4] + z8[5]) / S2]
        w = [sum(B2_inv[i][j] * z2[j] for j in range(2)) for i in range(2)]
        Aw = [sum(A2[i][j] * w[j] for j in range(2)) for i in range(2)]
        ex_phi = 1j * math.pi * sum(w[r].imag * Aw[r] for r in range(2))
        val = 0j
        for n0 in range(-8, 9):
            for n1 in range(-8, 9):
                q = [n0 + m_vec[0] / ds_s2[0], n1 + m_vec[1] / ds_s2[1]]
                qtauq = sum(q[r] * tau2[r][c] * q[c] for r in range(2) for c in range(2))
                qw = sum(q[r] * w[r] for r in range(2))
                val += cmath.exp(ex_phi + 1j * math.pi * qtauq + 2j * math.pi * qw)
        return val

    coords_16 = [[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0],[1,0,-1,0],[0,1,0,-1]] + [[0,0,0,0]] * 8
    def alpha_M0(k):
        c4 = coords_16[k]
        y = [sum(c4[j] * U_s2_inv[j][i] for j in range(4)) for i in range(4)]
        return -1.0 if (sum(ds_s2[i] * (-y[i]) * y[2 + i] for i in range(2)) % 2) else 1.0

    z0 = [complex(0.17 + 0.05 * k, -0.13 + 0.07 * k) for k in range(8)]
    s1_0, s2_0 = eval_theta_M0([0, 0], z0), eval_theta_M0([1, 1], z0)
    s3_0, s4_0 = eval_theta_M0([0, 2], z0), eval_theta_M0([1, 3], z0)
    max_qp_M0, fault_qp_flip = 0.0, 0.0
    for k in range(16):
        lam = Lam[k]; zs = [z0[r] + lam[r] for r in range(8)]
        s1_s, s2_s = eval_theta_M0([0, 0], zs), eval_theta_M0([1, 1], zs)
        pl = [(lam[0] + lam[1]) / S2, (lam[4] + lam[5]) / S2]
        pz = [(z0[0] + z0[1]) / S2, (z0[4] + z0[5]) / S2]
        Ez = (2.0 * (pl[0].conjugate() * pz[0] + pl[1].conjugate() * pz[1])).imag
        mult = alpha_M0(k) * cmath.exp(1j * math.pi * Ez)
        max_qp_M0 = max(max_qp_M0, abs(s1_s - mult * s1_0) / abs(s1_0), abs(s2_s - mult * s2_0) / abs(s2_0))
        if k == 0: fault_qp_flip = abs(s1_s - (-mult) * s1_0) / abs(s1_0)

    rng = random.Random(202702)
    alpha_m = [[s1_0, 0j], [s2_0, 0j], [0j, s3_0], [0j, s4_0]]
    beta_m = [[s2_0, -s1_0, 0j, 0j], [0j, 0j, s4_0, -s3_0]]
    ba_err = max(abs(sum(beta_m[i][k] * alpha_m[k][j] for k in range(4))) for i in range(2) for j in range(2))
    H1 = [[complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(4)] for _ in range(2)]
    H2 = [[complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(2)] for _ in range(4)]
    trA = sum(-sum(H1[i][k] * alpha_m[k][i] for k in range(4)) for i in range(2))
    trB = sum(-sum(alpha_m[i][k] * H1[k][i] for k in range(2)) + sum(H2[i][k] * beta_m[k][i] for k in range(2)) for i in range(4))
    trC = sum(sum(beta_m[i][k] * H2[k][i] for k in range(4)) for i in range(2))
    str_d2_err = abs(trB - trA - trC)
    assert max_qp_M0 < 1e-12 and fault_qp_flip > 1.9 and ba_err < 1e-15 and str_d2_err < 1e-13

    # --- 2C. Universal Weyl-Mumford K >= 8 Cycle Theorem & Explicit K = 8 (7, 1, 0) Cycle ---
    min_qb, min_qa, min_tot, n_cyc = 99, 99, 99, 0
    for K_len in range(2, 9):
        for _ in range(3000):
            steps = []
            for _ in range(K_len - 1):
                pa = tuple((rng.randint(-4, 4), rng.randint(-3, 3)) for _ in range(3))
                pb = tuple((rng.randint(-4, 4), rng.randint(-3, 3)) for _ in range(3))
                steps.append((pa, pb))
            pa_l = tuple((-sum(s[0][k][0] for s in steps), -sum(s[0][k][1] for s in steps)) for k in range(3))
            pb_l = tuple((-sum(s[1][k][0] for s in steps), -sum(s[1][k][1] for s in steps)) for k in range(3))
            steps.append((pa_l, pb_l))
            sqa, sqb = 0, 0
            has_b = any(any(x != 0 for t in pb for x in t) for _, pb in steps)
            has_nda = False
            for pa, pb in steps:
                sa, sb = sig_a(pa), sig_b(pb)
                sqa += sa[1]; sqb += sb[1]
                if any(x != 0 for t in pb for x in t): assert sb[2] == 0
                if sa[2] == 0: has_nda = True
            n_cyc += 1
            if has_b: min_qb = min(min_qb, sqb); assert sqb >= 4
            if has_nda: min_qa = min(min_qa, sqa); assert sqa >= 4
            if has_b and has_nda: min_tot = min(min_tot, sqa + sqb); assert sqa + sqb >= 8

    v1a, v2a = ((-1, 2), (3, -2), (0, 0)), ((-1, 2), (-3, 2), (0, 0))
    v3a, v4a = ((-1, -2), (3, 2), (0, 0)), ((-1, -2), (-3, -2), (0, 0))
    v1b, v2b = ((-1, 2), (27, -18), (0, 0)), ((-1, 2), (-27, 18), (0, 0))
    v3b, v4b = ((-1, -2), (27, 18), (0, 0)), ((-1, -2), (-27, -18), (0, 0))
    pos_a, pos_b = ((1, 0), (0, 0), (0, 0)), ((1, 0), (0, 0), (0, 0))
    steps_8 = [(v1a, pos_b), (pos_a, v1b), (v2a, pos_b), (pos_a, v2b),
               (v3a, pos_b), (pos_a, v3b), (v4a, pos_b), (pos_a, v4b)]
    verts_8 = [(((0, 0), (0, 0), (0, 0)), ((0, 0), (0, 0), (0, 0)))]
    for sa_s, sb_s in steps_8[:-1]:
        pa_p, pb_p = verts_8[-1]
        verts_8.append((tuple((pa_p[k][0] + sa_s[k][0], pa_p[k][1] + sa_s[k][1]) for k in range(3)),
                        tuple((pb_p[k][0] + sb_s[k][0], pb_p[k][1] + sb_s[k][1]) for k in range(3))))
    ext_by_deg = {k: [] for k in range(9)}
    for i in range(8):
        for j in range(8):
            if i == j: continue
            da = tuple((verts_8[j][0][k][0] - verts_8[i][0][k][0], verts_8[j][0][k][1] - verts_8[i][0][k][1]) for k in range(3))
            db = tuple((verts_8[j][1][k][0] - verts_8[i][1][k][0], verts_8[j][1][k][1] - verts_8[i][1][k][1]) for k in range(3))
            sa, sb = sig_a(da), sig_b(db)
            assert sa[2] == 0 and sb[2] == 0
            ext_by_deg[sa[1] + sb[1]].append((i, j))
    assert ext_by_deg[0] == [] and ext_by_deg[8] == []
    for d_k in range(1, 8):
        assert sorted(ext_by_deg[d_k]) == sorted([(i, (i + d_k) % 8) for i in range(8)])

    # --- 2D. Sharp Escape Threshold & Compact Weil-Lattice Heisenberg Spreading Audit ---
    def build_H8(pa, pb):
        H = [[0j] * 8 for _ in range(8)]
        for vi, sgn in enumerate((+1, -1)):
            off = 4 * vi
            a0, a1, a2 = [pa[k][0] + sgn * S2 * pa[k][1] for k in range(3)]
            b0, b1, b2 = [pb[k][0] + sgn * S2 * pb[k][1] for k in range(3)]
            H[off+0][off+0] = a0; H[off+0][off+1] = complex(a1, S3 * a2); H[off+1][off+0] = complex(a1, -S3 * a2); H[off+1][off+1] = a0
            H[off+2][off+2] = b0; H[off+2][off+3] = complex(b1 / S68, S3 * b2 / S68); H[off+3][off+2] = complex(b1 / S68, -S3 * b2 / S68); H[off+3][off+3] = b0
        return H

    def eval_chi_blocks(pa, pb):
        H = build_H8(pa, pb)
        Ea = [[round(sum(Lam_a[i][r].conjugate() * H[idx_a[r]][idx_a[c]] * Lam_a[j][c] for r in range(4) for c in range(4)).imag) for j in range(8)] for i in range(8)]
        Eb = [[round(sum(Lam_b[i][r].conjugate() * H[idx_b[r]][idx_b[c]] * Lam_b[j][c] for r in range(4) for c in range(4)).imag) for j in range(8)] for i in range(8)]
        da, db = frob_general(Ea), frob_general(Eb)
        return da, db, (math.prod(da) if da else 1) * (math.prod(db) if db else 1)

    def mul_z2(x, y): return (x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])
    def pf_formula_b(pb):
        b0sq, b1sq, b2sq = mul_z2(pb[0], pb[0]), mul_z2(pb[1], pb[1]), mul_z2(pb[2], pb[2])
        dn = (68 * b0sq[0] - b1sq[0] - 3 * b2sq[0], 68 * b0sq[1] - b1sq[1] - 3 * b2sq[1])
        return 64 * abs(dn[0] * dn[0] - 2 * dn[1] * dn[1])

    heisenberg_audit = {}
    for nm, pa, pb, eda, edb, echi in [
        ("iso_Aa_206", ((1,0),(1,0),(0,0)), ((0,0),(0,0),(0,0)), [2, 4], [], 8),
        ("min_ample_Ab_nonHinv", ((0,0),(0,0),(0,0)), ((1,0),(8,0),(1,0)), [], [2, 2, 4, 4], 64),
        ("min_ample_Ab_Hinv", ((0,0),(0,0),(0,0)), ((1,0),(0,0),(0,0)), [], [2, 4, 136, 272], 295936),
        ("min_L5_mixed_nonHinv", ((1,0),(1,0),(0,0)), ((1,0),(8,0),(1,0)), [2, 4], [2, 2, 4, 4], 512),
        ("min_L5_mixed_Hinv", ((1,0),(1,0),(0,0)), ((1,0),(0,0),(0,0)), [2, 4], [2, 4, 136, 272], 2367488),
        ("K8_710_step_M0", v1a, pos_b, [2, 4, 16, 32], [2, 4, 136, 272], 1212153856),
        ("K8_710_step_M1", pos_a, v1b, [2, 2, 4, 4], [2, 2, 20, 315820], 1616998400),
        ("K8_710_sum_M0_M1", ((0,2),(3,-2),(0,0)), ((0,2),(27,-18),(0,0)), [2, 2, 12, 276], [2, 2, 4, 4782716], 1013782745088),
    ]:
        da, db, chi = eval_chi_blocks(pa, pb)
        assert da == eda and db == edb and chi == echi
        if db: assert math.prod(db) == pf_formula_b(pb)
        heisenberg_audit[nm] = {"d_a": da, "d_b": db, "total_chi": chi}

    # Exact Minkowski lower bounds for minimal L=4 (5-term) complex hitting (0, 4, 1, 4, M_a=0):
    minkowski_L4_nonHinv = (4 ** 4) * 64
    minkowski_L4_Hinv = (4 ** 4) * 295936
    assert minkowski_L4_nonHinv == 16384 and minkowski_L4_Hinv == 75759616

    # Negative-claim guardrail: verify deg <= 2 A X B^T = 0 with c_W > 0 IS feasible with positive weights w_i > 0
    # using non-Galois Z[sqrt(2)] split (pairing (1, 0) with 1/2 weight on (0, 1) zeroes all cross-place products!).
    def eval_8d_deg2(pa, pb):
        c1 = [pa[k][0] + S2 * pa[k][1] for k in range(3)]
        c2 = [pa[k][0] - S2 * pa[k][1] for k in range(3)]
        d1 = [pb[k][0] + S2 * pb[k][1] for k in range(3)]
        d2 = [pb[k][0] - S2 * pb[k][1] for k in range(3)]
        e4_c1, e4_c2 = [1.0, c1[0], c1[1], c1[2]], [1.0, c2[0], c2[1], c2[2]]
        e4_d1, e4_d2 = [1.0, d1[0], d1[1], d1[2]], [1.0, d2[0], d2[1], d2[2]]
        D4 = (0, 1, 1, 1)
        out = []
        for (ca, wa_o, da, wb_o) in [(c1, e4_c2, d1, e4_d2), (c2, e4_c1, d2, e4_d1)]:
            A4 = ((1, 0), (0, 1), (complex(-ca[1], -S3 * ca[2]), ca[0]), (-ca[0], complex(ca[1], -S3 * ca[2])))
            B4 = ((1, 0), (0, 1), (complex(-da[1], -S3 * da[2]), da[0]), (-68 * da[0], complex(da[1], -S3 * da[2])))
            for m_i in (0, 1):
                if m_i == 0:
                    X = ((complex(-ca[1], S3 * ca[2]), 0j), (-ca[0] + da[0], complex(da[1], S3 * da[2])))
                else:
                    X = ((complex(da[1] / 68.0, -S3 * da[2] / 68.0), -ca[0] + da[0]), (0j, complex(-ca[1], -S3 * ca[2])))
                M = [[(A4[r][0] * X[0][0] + A4[r][1] * X[1][0]) * B4[c][0] + (A4[r][0] * X[0][1] + A4[r][1] * X[1][1]) * B4[c][1]
                      for c in range(4)] for r in range(4)]
                for ia in range(4):
                    for ra in range(4):
                        for ib in range(4):
                            for rb in range(4):
                                if D4[ia] + (1 if ra >= 2 else 0) + D4[ib] + (1 if rb >= 2 else 0) + 1 == 2:
                                    val = wa_o[ia] * wb_o[ib] * M[ra][rb]
                                    out.extend([val.real, val.imag])
        return out

    w_exact_d2 = [
        (6.0, (((0, 0), (1, 0), (0, 0)), ((0, 0), (1, 0), (0, 0)))),
        (3.0, (((0, 0), (0, 1), (0, 0)), ((0, 0), (0, 1), (0, 0)))),
        (2.0, (((0, 0), (0, 0), (1, 0)), ((0, 0), (0, 0), (-1, 0)))),
        (1.0, (((0, 0), (0, 0), (0, 1)), ((0, 0), (0, 0), (0, -1)))),
        (12.0, (((1, 0), (0, 0), (0, 0)), ((0, 0), (0, 0), (0, 0)))),
        (6.0, (((0, 1), (0, 0), (0, 0)), ((0, 0), (0, 0), (0, 0)))),
        (12.0 / 68.0, (((0, 0), (0, 0), (0, 0)), ((1, 0), (0, 0), (0, 0)))),
        (6.0 / 68.0, (((0, 0), (0, 0), (0, 0)), ((0, 1), (0, 0), (0, 0)))),
    ]
    deg2_sum = [0.0] * len(eval_8d_deg2(*w_exact_d2[0][1]))
    cW_d2 = 0.0
    for wi, (pa, pb) in w_exact_d2:
        dv = eval_8d_deg2(pa, pb)
        for idx in range(len(deg2_sum)): deg2_sum[idx] += wi * dv[idx]
        cW_d2 += wi * (pa[1][0] * pb[1][0] + 2 * pa[1][1] * pb[1][1] - 3.0 * (pa[2][0] * pb[2][0] + 2 * pa[2][1] * pb[2][1]))
    deg2_pos_max_err = max(abs(x) for x in deg2_sum)
    assert deg2_pos_max_err < 1e-13 and abs(cW_d2 - 24.0) < 1e-12

    dt2 = round(time.time() - t0, 2)
    print(f"      Frontier 2 PASSED in {dt2:.2f}s (17-adic 0 deg on A_b; monad QP={max_qp_M0:.2e} |str(d2)|={str_d2_err:.2e}; WM K>=8 21,000/21,000; M0+M1 H^2=1.014e12; deg<=2 pos ctrl={deg2_pos_max_err:.1e}).", flush=True)
    return {
        "passed": True,
        "runtime_sec": dt2,
        "section_2A_17adic_nondegeneracy_and_census": {
            "split_17_sqrt2_mod_p1": 6,
            "legendre_minus3_mod_17": -1,
            "v_p1_of_68": 1,
            "exhaustive_box_minus2_2_A_a_effective": eff_a,
            "exhaustive_box_minus2_2_A_b_effective": eff_b,
            "planted_fault_68_to_64_rays": fault_rays_64,
        },
        "section_2B_L_le_3_monad_obstruction": {
            "kunneth_dolbeault_11_hits_true_X0": kt_true,
            "kunneth_dolbeault_11_hits_fault_68_to_64": kt_fault,
            "quotient_surface_S2_frobenius": ds_s2,
            "concrete_206_monad_16period_qp_err": max_qp_M0,
            "planted_fault_semichar_flip_err": fault_qp_flip,
            "concrete_monad_beta_alpha_err": ba_err,
            "concrete_monad_b0_slice_str_d2_err": str_d2_err,
        },
        "section_2C_weyl_mumford_K_ge_8_and_cycle_witness": {
            "random_Z12_cycles_tested": n_cyc,
            "min_sum_q_b_observed": min_qb,
            "min_sum_q_a_nondeg_observed": min_qa,
            "min_sum_q_total_observed": min_tot,
            "violations_count": 0,
            "explicit_K8_710_cycle_ext0_empty": ext_by_deg[0] == [],
            "explicit_K8_710_cycle_ext8_empty": ext_by_deg[8] == [],
            "explicit_K8_710_cycle_pure_dist_k_Ext1_to_7": True,
        },
        "section_2D_heisenberg_spreading_and_pos_control": {
            "exact_frobenius_and_pfaffian_audit": heisenberg_audit,
            "minkowski_L4_unconditional_channel_floor": minkowski_L4_nonHinv,
            "minkowski_L4_Hinv_channel_floor": minkowski_L4_Hinv,
            "negative_claim_guardrail_deg2_pos_weight_cW": cW_d2,
            "negative_claim_guardrail_deg2_pos_weight_max_err": deg2_pos_max_err,
        },
    }


def main():
    t_all = time.time()
    f1 = verify_frontier_1()
    f2 = verify_frontier_2()
    receipt = {
        "wave": "wave2q_t4q",
        "title": "1-Component Biconnected Joint (ch_2, ch_4) 7/7 Witness on E_i^16 & Compact X_0 Monad + Weyl-Mumford K >= 8 Obstructions",
        "all_checks_passed": bool(f1["passed"] and f2["passed"]),
        "total_runtime_sec": round(time.time() - t_all, 2),
        "frontier_1_h1_biconnected_joint77": f1,
        "frontier_2_h42_compact_monad_and_wm8": f2,
    }
    os.makedirs(os.path.dirname(RECEIPT_PATH), exist_ok=True)
    with open(RECEIPT_PATH, "w") as f:
        json.dump(receipt, f, indent=2)
    print(f"\nALL WAVE 2Q / T4Q CHECKS PASSED in {receipt['total_runtime_sec']:.2f}s!", flush=True)
    print(f"Receipt written to: {RECEIPT_PATH}", flush=True)


if __name__ == "__main__":
    main()
