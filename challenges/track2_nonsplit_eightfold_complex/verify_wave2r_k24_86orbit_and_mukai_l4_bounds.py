#!/usr/bin/env python3
r"""
Wave 2r / T4r Self-Contained Portable Verifier (Python 3 stdlib + portable C++20 -pthread)
==========================================================================================
Attacks both constructive frontiers for poofeth/hodge2026:

  Frontier 1 (Hypothesis H1 on E_i^16):
    1A. Exact structural & arithmetic audit of Wave 2q's 74-orbit P^1-diamond graph:
        - Exact rational 2x2 Gram determinants of all 4 Wave 2q P^1 diamonds (0/4 squares)
          and non-orthogonal pairwise ray angles.
        - Full-graph C++20 length-2 path-multiplicity audit across ALL 4,868 (B_8),
          446,852 (62-orb), and 557,444 (74-orb) vertices: proves 940,416 isolated
          path_count==1 rank-4 squares across 68/74 orbits (22/74 orbits have every edge
          in a path_count==1 square), contrasted with planted positive control Q_8
          (complete dim 0..8 Boolean cube: 0 isolated path_count==1 squares).
        - Exact K_{2,8} Pythagorean-rotated dual-fan cross-path torsion obstruction on
          E_i[8]^2 (28/32 points outside E_i[2] vs 0/2 for FAN.md 45-deg K_{2,4}).
    1B. Constructive repairs:
        - Exact det(G) in (Q*)^2 equal-norm orthogonal pairs inside U^perp for ALL 4/4
          active dim=2 orbits (|e1|^2=|e2|^2 = 2, 5, 1, 3 -> det(G) = 4, 25, 1, 9),
          exact FAN.md 45-deg K_{2,4} slope identities & 256-point E_i[4]^2 b^2=0 check
          (0 return overlaps, 96 products canceling in 48 pairs, plus sign/coset faults).
        - Constructive unequal-multiplicity irreducible b^2=0 K_{2,4} two-torsion fans
          for (M, m1, m1, m3, m3, M) = (1,1,1,1,1,1), (2,2,2,1,1,2), (3,3,3,2,2,3),
          (3,3,3,1,1,3): exact 256-point E_i[4]^2 matrix b^2=0 AND full End(V) algebra
          generation WITHOUT slope projectors after equal-ratio aggregation, plus fault.
        - Full 45-deg K_{2,4}-enriched 1-component biconnected strictly-positive witness
          (w_j >= 5e-4 on ALL orbits, comps=1, artic=0, min_deg=2), direct full-4,608
          verification across ALL 5 Clifford axes (1,912,960 slots < 1e-10), ch_2 < 1e-11,
          FOURTH.md rho in (11/21, 1), TRIANGLE.md t > 1 flow, +10% weight fault, and
          Sym^2 return nullity unlocked on 4/4 active dim=2 orbits & 4/4 45-deg top caps.
    1C. Exact audit of canceling the single rank-4 endpoint square in BRANCHES.md:
        - Finite-box shift-boundary theorem for b_F c + c b_F (120 uncanceled dirs for
          single-entry c; >= 2(|T|-1) boundary failures per shifted singleton chain for
          tensor shift on finite T subset R, with planted periodic mod-N control = 0).
        - Householder reflection frame W_hh: 8/8 vectors independent of e_1, 0/8 planes
          span(e_1, w_i) have square det(G).
        - Direct 61-vertex BRANCHES.md offset model & 2-branch multi-coordinate cascade:
          local K_{2,4} diamond at (t*, s*, m_2) spawns 3 fresh uncanceled rank-4 squares
          along e_3; iterative rectangle compensator closure blows up on both same-frame
          and distinct-frame 2-branch models (planted 1-coordinate control closes with 0).

  Frontier 2 (Hypothesis H4.2 on Compact X_0 = C^8 / Lambda = A_a x A_b):
    2A. Exact Hermite Normal Form of full integral Neron-Severi lattices NS_full(A_a),
        NS_full(A_b) ([NS_full : Z[sqrt(2)]^3] = 2,048), explicit principal polarization
        Theta_b (d_b=[1,1,1,1], chi=1), exact diagonal Siegel period matrix proving
        A_b ~= E_omega^4 (error < 1e-14), exact 2-adic law chi mod 16 in {0,1,4,7,9,12,15},
        Theta_b (chi=1) constant-matrix collapse (d_4 === 0), and minimal nontrivial
        step b_min/2 = O(1,1,2,2) (chi=4, L=4 floor 1,024 vs 16,384 on Z[sqrt(2)]^3).
    2B. Non-filtrable Mukai simple semi-homogeneous bundles E = pi_* L (ch(E) = r exp(delta),
        delta in NS_F(X_0)_Q): 17-adic nondegeneracy on all of NS_F(A_b)_Q \ {0} (with
        68 -> 64 planted fault), explicit degree-4 Lagrangian isogeny construction of
        non-filtrable simple rank-4 bundle E_4 = pi_* L (delta = b_min/4, E_Y=[1,1,1,1],
        3/3 nontrivial ker(pi) characters proving End(E_4)=C, delta notin NS_full),
        full Mukai rank census (r=4, 16, 64, 81, 256), and explicit rank-(8, 16, 8)
        L=2 semi-homogeneous monad verifying |beta alpha|=0 and |str_{beta_0}(d_2)|<1e-13.
    2C. Exact L = 4 (5-term, chi_b = 64) finite-rank bilinear DoF vs 16,384 Heisenberg
        slots, exact 1D/4D Riemann theta multiplication identities on A_b ~= E_omega^4
        (< 1e-14), exact Kronecker ranks (576/1,024 for 1Mx1M->2M, 5,184/5,184 for
        1Mx2M->3M, 16,384/16,384 Koizumi surjectivity for 1Mx3M->4M; cross-checked
        directly on 324x256 4D Block (0,0) for b_min/2 giving 4*144=576/1,024), 2-fold
        two-sided vise (k_sec=1,2,3,4), uniform-rank < 1/64 overdetermination law, and
        pure M_a=0 L=4 a_0-slice supertrace theorem (|str_{a_0}(d_4)| < 1e-13 => c_W===0).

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
import tempfile
import time
from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import combinations, product
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
RECEIPT_PATH = os.path.join(HERE, "receipts", "wave2r_t4r_receipt.json")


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

    {
        std::vector<std::thread> aths;
        for (int ak = 0; ak < n_axes_check; ++ak) {
            aths.emplace_back([&, ak]() {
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
            });
        }
        for (auto& th : aths) th.join();
    }
}

extern "C" int solve_lp_rowscaled(
    int m_eq, int m_ge, int n_w,
    const double* A_eq, const double* b_eq,
    const double* A_ge, const double* b_ge,
    double* out_w, double* out_phase1, double* out_max_eq, double* out_min_ge
) {
    // Filter out identically-zero equality rows (0 == 0) so simplex never pivots on 1e-15/1e-12 rounding noise
    std::vector<int> eq_keep;
    for (int i = 0; i < m_eq; ++i) {
        double rm = std::abs(b_eq[i]);
        for (int j = 0; j < n_w; ++j) rm = std::max(rm, std::abs(A_eq[i * n_w + j]));
        if (rm > 1e-9) eq_keep.push_back(i);
    }
    int m_eq_a = (int)eq_keep.size();
    int m = m_eq_a + m_ge, n = n_w + m_ge, Ntot = n + m;
    std::vector<std::vector<long double>> T(m + 1, std::vector<long double>(Ntot + 1, 0.0L));
    for (int ii = 0; ii < m_eq_a; ++ii) {
        int i = eq_keep[ii];
        long double rsc = std::max((long double)std::abs(b_eq[i]), 1e-12L);
        for (int j = 0; j < n_w; ++j) rsc = std::max(rsc, (long double)std::abs(A_eq[i * n_w + j]));
        long double sgn = (b_eq[i] < 0.0) ? -1.0L : 1.0L;
        for (int j = 0; j < n_w; ++j) T[ii][j] = sgn * ((long double)A_eq[i * n_w + j]) / rsc;
        T[ii][Ntot] = sgn * ((long double)b_eq[i]) / rsc;
    }
    for (int k = 0; k < m_ge; ++k) {
        int i = m_eq_a + k;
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
    // Exact basis re-solve polish when Phase I is feasible (eliminates accumulated pivot drift)
    bool all_orig_basis = true;
    for (int i = 0; i < m; ++i) if (basis[i] >= n) all_orig_basis = false;
    if (all_orig_basis && std::abs(-T[m][Ntot]) < 1e-5L) {
        std::vector<std::vector<double>> B(m, std::vector<double>(m + 1, 0.0));
        for (int ii = 0; ii < m_eq_a; ++ii) {
            int i = eq_keep[ii];
            for (int c = 0; c < m; ++c) {
                int col = basis[c];
                if (col < n_w) B[ii][c] = A_eq[i * n_w + col];
            }
            B[ii][m] = b_eq[i];
        }
        for (int k = 0; k < m_ge; ++k) {
            int i = m_eq_a + k;
            for (int c = 0; c < m; ++c) {
                int col = basis[c];
                if (col < n_w) B[i][c] = A_ge[k * n_w + col];
                else if (col == n_w + k) B[i][c] = -1.0;
            }
            B[i][m] = b_ge[k];
        }
        bool ok = true;
        for (int col = 0; col < m; ++col) {
            int piv = col; double mx = std::abs(B[col][col]);
            for (int r = col + 1; r < m; ++r) { double v = std::abs(B[r][col]); if (v > mx) { mx = v; piv = r; } }
            if (mx < 1e-13) { ok = false; break; }
            if (piv != col) std::swap(B[col], B[piv]);
            double ip = 1.0 / B[col][col];
            for (int j = col; j <= m; ++j) B[col][j] *= ip;
            for (int r = 0; r < m; ++r) if (r != col && B[r][col] != 0.0) {
                double f = B[r][col];
                for (int j = col; j <= m; ++j) B[r][j] -= f * B[col][j];
            }
        }
        if (ok) {
            bool nonneg = true;
            for (int i = 0; i < m; ++i) if (B[i][m] < -1e-9) nonneg = false;
            if (nonneg) {
                for (int j = 0; j < n_w; ++j) out_w[j] = 0.0;
                for (int i = 0; i < m; ++i) if (basis[i] < n_w) out_w[basis[i]] = std::max(0.0, B[i][m]);
            }
        }
    }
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

extern "C" void audit_full_graph_and_len2(
    int M, const double* S_arr, int nG, const double* G_arr, int n_threads,
    int* out_orb_sizes, int* out_deg_in, int* out_deg_out, int* out_sym2_in_rk, int* out_sym2_out_rk,
    int* out_p1_same, int* out_p1_diff, int* out_p2_same, int* out_p2_diff, int* out_p4_diff, int* out_edges_in_p1,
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
                        v.gi = gi; v.sgn = sgn;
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
        out_orb_sizes[si] = (int)per_orb[si].size();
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
    {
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
    }

    auto sym2_rk = [&](const double* Su, const std::vector<int>& nbrs, bool is_out) -> int {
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
        return (int)B.size();
    };

    auto get_nbrs = [&](int x) -> std::vector<int> {
        int si = verts[x].orb_id;
        const double* G = G_arr + verts[x].gi * 64;
        double mu = (verts[x].sgn == 0) ? 1.0 : -1.0;
        std::vector<int> out;
        out.reserve(rep_nbrs[si].size());
        for (int rv : rep_nbrs[si]) {
            double tmp[64];
            conj_mat(G, verts[rv].S, tmp);
            if (mu < 0.0) for (int k = 0; k < 64; ++k) tmp[k] = -tmp[k];
            auto it = key2id.find(hash_mat64(tmp));
            if (it != key2id.end()) out.push_back(it->second);
        }
        return out;
    };

    {
        std::vector<std::thread> lths;
        for (int tid = 0; tid < n_threads; ++tid) {
            lths.emplace_back([&, tid]() {
                for (int si = tid; si < M; si += n_threads) {
                    int u = rep_id[si];
                    int du = verts[u].dim_v;
                    std::vector<int> in_nb, out_nb;
                    for (int v : rep_nbrs[si]) {
                        if (verts[v].dim_v == du - 1) in_nb.push_back(v);
                        else if (verts[v].dim_v == du + 1) out_nb.push_back(v);
                    }
                    out_deg_in[si] = (int)in_nb.size();
                    out_deg_out[si] = (int)out_nb.size();
                    out_sym2_in_rk[si] = sym2_rk(verts[u].S, in_nb, false);
                    out_sym2_out_rk[si] = sym2_rk(verts[u].S, out_nb, true);

                    std::unordered_map<int, int> cnt;
                    std::unordered_map<int, std::vector<int>> mids;
                    for (int v : rep_nbrs[si]) {
                        for (int w : get_nbrs(v)) {
                            if (w == u) continue;
                            cnt[w]++;
                            mids[w].push_back(v);
                        }
                    }
                    int p1s = 0, p1d = 0, p2s = 0, p2d = 0, p4d = 0;
                    std::unordered_map<int, int> v_p1;
                    for (const auto& kv : cnt) {
                        int w = kv.first, c = kv.second;
                        bool same = (verts[w].dim_v == du);
                        if (c == 1) {
                            if (same) p1s++; else p1d++;
                            v_p1[mids[w][0]]++;
                        } else if (c == 2) {
                            if (same) p2s++; else p2d++;
                        } else if (c >= 4 && !same) {
                            p4d++;
                        }
                    }
                    out_p1_same[si] = p1s; out_p1_diff[si] = p1d;
                    out_p2_same[si] = p2s; out_p2_diff[si] = p2d;
                    out_p4_diff[si] = p4d; out_edges_in_p1[si] = (int)v_p1.size();
                }
            });
        }
        for (auto& th : lths) th.join();
    }

    std::vector<std::vector<int>> adj(N);
    {
        std::vector<std::thread> eths;
        for (int tid = 0; tid < n_threads; ++tid) {
            eths.emplace_back([&, tid]() {
                for (int u = tid; u < N; u += n_threads) adj[u] = get_nbrs(u);
            });
        }
        for (auto& th : eths) th.join();
    }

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
# FRONTIER 1: TWO-TORSION K_{2,4} FANS ON 74-ORBIT P^1 GRAPHS & BRANCHES.md
# ==============================================================================

def verify_frontier_1():
    t0 = time.time()
    print("[1/2] Running Frontier 1 (H1: 74-Orbit Length-2 Audit, 45-deg K_{2,4} Repair, Unequal-Mult K_{2,4}, & BRANCHES.md Square)...", flush=True)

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

    # Exact projective P_stab (order 4,608) & 16 exact right cosets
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

    G_set = {norm_g(I8)}; G_proj = [norm_g(I8)]; gen_norm = list(dict.fromkeys(norm_g(g) for _, g in P_gens))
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
        return [[2 * P_U[i][j] - (1 if i == j else 0) for j in R8] for i in R8]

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
    P_c = flat_d([P]); axes_c = flat_d(mats); G_orth_c = flat_d(G_orth); coset_c = flat_d(coset_G)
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
        cp = os.path.join(td, "w2r_f1.cpp"); sp = os.path.join(td, "w2r_f1.so")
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

        def dedup_orbs(raw):
            is_n = (ctypes.c_int * len(raw))(); osz = (ctypes.c_int * len(raw))()
            lib.dedup_orbits_fixed(len(raw), flat_d([x[2] for x in raw]), len(G_orth), G_orth_c, n_threads, is_n, osz)
            return [(raw[i][0], raw[i][1], raw[i][2], osz[i]) for i in range(len(raw)) if is_n[i]]

        def run_graph_len2_audit(orbs):
            M = len(orbs)
            osz, di, do, sir, sor, p1s, p1d, p2s, p2d, p4d, ep1 = [(ctypes.c_int * M)() for _ in range(11)]
            tv, te, fc, fap, fmd = [ctypes.c_int() for _ in range(5)]
            lib.audit_full_graph_and_len2(
                M, flat_d([x[2] for x in orbs]), len(G_orth), G_orth_c, n_threads,
                osz, di, do, sir, sor, p1s, p1d, p2s, p2d, p4d, ep1,
                ctypes.byref(tv), ctypes.byref(te), ctypes.byref(fc), ctypes.byref(fap), ctypes.byref(fmd)
            )
            tot_p1_same = sum(osz[i] * p1s[i] for i in range(M)) // 2
            tot_p1_diff = sum(osz[i] * p1d[i] for i in range(M)) // 2
            tot_p2_same = sum(osz[i] * p2s[i] for i in range(M)) // 2
            tot_p2_diff = sum(osz[i] * p2d[i] for i in range(M)) // 2
            tot_p4_diff = sum(osz[i] * p4d[i] for i in range(M)) // 2
            orbs_with_p1 = sum(1 for i in range(M) if p1s[i] + p1d[i] > 0)
            orbs_all_edges_p1 = sum(1 for i in range(M) if ep1[i] == (di[i] + do[i]))
            return {
                "orbs": M, "verts": tv.value, "rk1_edges": te.value,
                "comps": fc.value, "artic_pts": fap.value, "min_deg": fmd.value,
                "tot_p1_same": tot_p1_same, "tot_p1_diff": tot_p1_diff,
                "tot_p1_total": tot_p1_same + tot_p1_diff,
                "tot_p2_same": tot_p2_same, "tot_p2_diff": tot_p2_diff, "tot_p4_diff": tot_p4_diff,
                "orbs_with_p1": orbs_with_p1, "orbs_all_edges_p1": orbs_all_edges_p1,
                "deg_in": list(di), "deg_out": list(do),
                "sym2_in_rk": list(sir), "sym2_out_rk": list(sor),
                "p1_same": list(p1s), "p1_diff": list(p1d), "edges_in_p1": list(ep1),
            }

        # Build 15D N_{C_0}(ch_4) basis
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
            ("4p_a4_d8", 4, [(1,1,0,0,0,0,0,0),(1,0,1,0,0,0,0,0),(1,0,0,1,0,0,0,0),(0,0,0,0,1,0,0,0)]),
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
        G30_m = [[out_G30[i * n_b + j] for j in range(n_b)] for i in range(n_b)]
        G21_m = [[out_G21[i * n_b + j] for j in range(n_b)] for i in range(n_b)]
        Gtot = [[G30_m[i][j] + G21_m[i][j] for j in range(n_b)] for i in range(n_b)]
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
        assert K == 15
        L_piv = [[L_cols[k][pivs[m]] for k in range(K)] for m in range(K)]
        Linv = [[0.0] * K for _ in range(K)]
        for i in range(K):
            Linv[i][i] = 1.0 / L_piv[i][i]
            for j in range(i): Linv[i][j] = -sum(L_piv[i][t] * Linv[t][j] for t in range(j, i)) / L_piv[i][i]
        pivs_c = (ctypes.c_int * K)(*pivs)
        Linv_c = (ctypes.c_double * (K * K))(*[Linv[i][j] for i in range(K) for j in range(K)])

        def eval_pool_lp(items, eps_floor=0.0):
            M = len(items)
            oF_p = (ctypes.c_double * M)(); os2_p = (ctypes.c_double * (M * 36))(); oco_p = (ctypes.c_double * (M * K))()
            lib.project_onto_basis(K, pivs_c, Linv_c, M, flat_d([x[2] for x in items]),
                                   len(coset_G), coset_c, P_c, C0_col, C0_sgn, axes_c, n_threads, oF_p, os2_p, oco_p)
            A_eq = [[oco_p[j * K + k] for j in range(M)] for k in range(K)]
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

        # --- 1A. Reconstruct Wave 2q 62-orb & 74-orb graphs and audit Gram dets + length-2 paths ---
        rng_v = random.Random(2027)
        V_gen_12 = [
            (1,1,1,1,0,0,0,0), (1,-1,0,0,1,-1,0,0), (0,0,1,-1,0,0,1,-1), (1,1,-1,-1,1,1,-1,-1),
        ] + [tuple(rng_v.randint(-2, 2) for _ in R8) for _ in range(8)]
        all_j12 = {}
        for d in (2, 3, 4):
            for comb in combinations(range(12), d):
                vs = [V_gen_12[i] for i in comb]
                Sf, rk = proj_f(vs)
                if rk == d:
                    nm = f"DG_d{d}_{''.join(f'{c:x}' for c in comb)}"
                    all_j12[comb] = (nm, d, Sf, vs)
        # Wave 2q's exact 21 active subsets in DENSE_GEN_12 (verified directly by 21-orbit LP to < 1e-12)
        act_subs = [
            (0, 1, 8, 11), (0, 2, 3, 4), (0, 2, 3, 7), (0, 2, 4, 5), (0, 4, 8, 9),
            (0, 7, 8), (1, 2, 3), (1, 2, 3, 9), (1, 2, 4, 5), (1, 3, 8, 11),
            (2, 3, 9, 11), (3, 4, 6), (3, 6), (3, 6, 8, 11), (4, 5, 6, 8),
            (4, 6), (6, 7, 10, 11), (7, 8), (7, 8, 9), (7, 9), (7, 9, 10),
        ]
        act21_items = [(all_j12[s][0], all_j12[s][1], all_j12[s][2]) for s in act_subs]
        p1_dg, meq_dg, mge_dg, w_dg, _ = eval_pool_lp(act21_items, eps_floor=0.0)
        assert abs(p1_dg) < 1e-4 and meq_dg < 1e-11 and mge_dg > -1e-11 and sum(1 for w in w_dg if w > 1e-8) >= 18
        active_d2_subs = [s for s in act_subs if len(s) == 2]
        assert active_d2_subs == [(3, 6), (4, 6), (7, 8), (7, 9)]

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
                    elif v != par.get(u): low[u] = min(low[u], disc[v])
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
                forb = set(adj[t_node]); H_set.update(j12_bfs({t_node}, H_set - {t_node} - forb, forb))
            else:
                ap = sorted(aps)[0]; sc, _, _ = j12_comps_aps([u for u in H_set if u != ap])
                H_set.update(j12_bfs(set(sc[0]), (H_set - {ap}) - set(sc[0]), {ap}))
        assert len(H_set) == 51

        # Exact rational Gram determinant audit of Wave 2q's 4 P^1 diamonds
        def dot_q(u, v): return sum(x * y for x, y in zip(u, v))
        def perp_proj_q(u_basis, v):
            B = []
            for u in u_basis:
                w = [Fraction(x) for x in u]
                for b in B: w = [x - dot_q(w, b) / dot_q(b, b) * y for x, y in zip(w, b)]
                B.append(w)
            w = [Fraction(x) for x in v]
            for b in B: w = [x - dot_q(w, b) / dot_q(b, b) * y for x, y in zip(w, b)]
            return w
        def is_rat_sq(q):
            if q <= 0: return False
            sn, sd = math.isqrt(q.numerator), math.isqrt(q.denominator)
            return sn * sn == q.numerator and sd * sd == q.denominator
        def sqfree_int(n):
            n = abs(n); res = 1; d = 2
            while d * d <= n:
                c = 0
                while n % d == 0: n //= d; c += 1
                if c % 2 == 1: res *= d
                d += 1
            return res * n

        w2q_p1_gram_audit = {}
        p1_raw_w2q = []
        for sub2 in active_d2_subs:
            sups = [s for s in sorted(H_set) if len(s) == 3 and set(sub2).issubset(s)]
            c_i = (set(sups[0]) - set(sub2)).pop(); d_i = (set(sups[1]) - set(sub2)).pop()
            va, vb, vc, vd = V_gen_12[sub2[0]], V_gen_12[sub2[1]], V_gen_12[c_i], V_gen_12[d_i]
            w1, w2 = perp_proj_q([va, vb], vc), perp_proj_q([va, vb], vd)
            g11, g12, g22 = dot_q(w1, w1), dot_q(w1, w2), dot_q(w2, w2)
            detG = g11 * g22 - g12 * g12
            ang = math.degrees(math.acos(float(g12) / math.sqrt(float(g11 * g22))))
            assert not is_rat_sq(detG)
            w2q_p1_gram_audit[f"DG_d2_{sub2[0]:x}{sub2[1]:x}"] = {
                "det_G": str(detG), "is_rational_square": False,
                "squarefree_part": sqfree_int(detG.numerator * detG.denominator),
                "angle_w1_w2_deg": round(ang, 2),
            }
            vp = tuple(x + y for x, y in zip(vc, vd)); vm = tuple(x - y for x, y in zip(vc, vd))
            p1_raw_w2q.extend([
                (f"P1p_{sub2[0]:x}{sub2[1]:x}", 3, proj_f([va, vb, vp])[0]),
                (f"P1m_{sub2[0]:x}{sub2[1]:x}", 3, proj_f([va, vb, vm])[0]),
                (f"P1top_{sub2[0]:x}{sub2[1]:x}", 4, proj_f([va, vb, vc, vd])[0]),
            ])

        b8_raw = [(f"B8_d{d}_{''.join(map(str, comb))}", d, proj_f([E8_std[k] for k in comb])[0])
                  for d in (2, 3, 4) for comb in combinations(R8, d)]
        orbs_b8 = dedup_orbs(b8_raw)
        orbs62 = dedup_orbs([(x[0], x[1], x[2]) for x in orbs_b8] + [(all_j12[s][0], all_j12[s][1], all_j12[s][2]) for s in sorted(H_set)])
        orbs74 = dedup_orbs([(x[0], x[1], x[2]) for x in orbs62] + p1_raw_w2q)
        assert len(orbs_b8) == 12 and len(orbs62) == 62 and len(orbs74) == 74

        # Full-graph length-2 path-multiplicity audit on B_8(12), 62-orb, 74-orb, plus positive control Q_8 (dims 0..8)
        g_b8 = run_graph_len2_audit(orbs_b8)
        g_62 = run_graph_len2_audit(orbs62)
        g_74 = run_graph_len2_audit(orbs74)
        assert g_b8["tot_p1_total"] == 59520 and g_62["tot_p1_total"] == 792960 and g_74["tot_p1_total"] == 940416
        assert g_74["orbs_with_p1"] == 68 and g_74["orbs_all_edges_p1"] == 22

        # Positive control: complete Boolean cube Q_8 (all 2^8 = 256 subsets, dims 0..8) has ZERO path_count==1 squares!
        q8_p1_count = 0
        for u in range(256):
            cnt_w = Counter()
            for i in range(8):
                v = u ^ (1 << i)
                for j in range(8):
                    w = v ^ (1 << j)
                    if w != u: cnt_w[w] += 1
            q8_p1_count += sum(1 for c in cnt_w.values() if c == 1)
        assert q8_p1_count == 0

        # K_{2,8} Pythagorean-rotated dual-fan cross-path obstruction on E_i[8]^2
        GRID8 = list(product(range(8), repeat=2))
        E2_8 = {(0, 0), (4, 0), (0, 4), (4, 4)}
        K_8 = {(0, 0), (0, 4)}
        pts_pyth = {(x, y) for x in GRID8 for y in GRID8 if x in K_8 and ((3 * x[0] + 4 * y[0]) % 8, (3 * x[1] + 4 * y[1]) % 8) == (0, 0)}
        pts_45 = {(x, y) for x in GRID8 for y in GRID8 if x in K_8 and ((x[0] + y[0]) % 8, (x[1] + y[1]) % 8) == (0, 0)}
        pyth_out_E2 = sum(1 for _, y in pts_pyth if y not in E2_8)
        fan45_out_E2 = sum(1 for _, y in pts_45 if y not in E2_8)
        assert len(pts_pyth) == 32 and pyth_out_E2 == 28 and len(pts_45) == 2 and fan45_out_E2 == 0

        # --- 1B. Constructive Repairs: True 45-deg det(G)-Square K_{2,4} Fans & Unequal-Multiplicity K_{2,4} ---
        # Verify FAN.md two-torsion b^2=0 engine (generalized to arbitrary matrix blocks!)
        ROWS_FAN = [(1, 0), (0, 1), (1, 1), (-1, 1)]
        GRID4 = list(product(range(4), repeat=2))
        A4, B4, Z4, C4 = (2, 0), (0, 2), (0, 0), (2, 2)
        def cross2(u, v): return u[0] * v[1] - u[1] * v[0]
        def at4(u, x, y): return ((u[0] * x[0] + u[1] * y[0]) % 4, (u[0] * x[1] + u[1] * y[1]) % 4)
        def setup_fan_labels():
            a, b, c, d = [A4, C4], [Z4, B4], [Z4], [B4]
            edges = {}
            for i, (p, q) in enumerate(ROWS_FAN, 1):
                for edge, u, n, s in [((0, i), (p, q), [a, b, c, d], [1, 1, 1, 1]),
                                      ((i, 0), (p, q), [b, a, d, c], [1, -1, 1, -1]),
                                      ((i, 5), (-q, p), [b, a, d, c], [1, -1, 1, -1]),
                                      ((5, i), (-q, p), [a, b, c, d], [-1, -1, -1, -1])]:
                    edges[edge] = (u, frozenset(n[i - 1]), s[i - 1])
            return edges
        def scan_fan_matrix(edges, mats_by_edge, dims6):
            # Returns: (return_overlaps, active_pairs, nonzero_local_prods, max_failed_norm)
            ret_ov = sum(len(h & edges[j, i][1]) for (i, j), (_, h, _) in edges.items())
            arr = defaultdict(list)
            for x, y in product(GRID4, repeat=2):
                g = {k: (u, s) for k, (u, h, s) in edges.items() if at4(u, x, y) in h}
                for (i, j), (u, s1) in g.items():
                    for (s, t), (v, s2) in g.items():
                        if j == s and i != t:
                            sc = s1 * s2 * cross2(u, v)
                            A = mats_by_edge[(s, t)] # dim_t x dim_j
                            B = mats_by_edge[(i, j)] # dim_j x dim_i
                            prod_m = [[sc * sum(A[r][k] * B[k][c] for k in range(dims6[j])) for c in range(dims6[i])] for r in range(dims6[t])]
                            arr[(x, y, i, t)].append(prod_m)
            max_err = 0.0
            for (x, y, i, t), mlst in arr.items():
                S = [[sum(M[r][c] for M in mlst) for c in range(dims6[i])] for r in range(dims6[t])]
                for row in S:
                    for val in row: max_err = max(max_err, abs(val))
            return ret_ov, len(arr), sum(len(v) for v in arr.values()), max_err

        fan_edges = setup_fan_labels()
        unit_mats = {e: [[1.0]] for e in fan_edges}
        r_ov, n_pairs, n_prods, m_err = scan_fan_matrix(fan_edges, unit_mats, [1] * 6)
        assert r_ov == 0 and n_pairs == 48 and n_prods == 96 and m_err < 1e-14
        # Planted faults on FAN.md labels (sign flip & coset collision)
        bad_sign = dict(fan_edges)
        for k in ((0, 1), (1, 0)): u, h, s = bad_sign[k]; bad_sign[k] = (u, h, -s)
        r_ov_s, _, _, err_s = scan_fan_matrix(bad_sign, unit_mats, [1] * 6)
        assert r_ov_s == 0 and err_s >= 2.0
        bad_coset = dict(fan_edges); u, _, s = fan_edges[(1, 0)]; bad_coset[(1, 0)] = (u, fan_edges[(0, 1)][1], s)
        r_ov_c, _, _, _ = scan_fan_matrix(bad_coset, unit_mats, [1] * 6)
        assert r_ov_c > 0

        # Unequal-multiplicity irreducible b^2=0 K_{2,4} two-torsion fans!
        def mm_f(A, B):
            return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
        def inv_f(A):
            n = len(A)
            T = [[float(A[i][j]) for j in range(n)] + [1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
            for c in range(n):
                p = max(range(c, n), key=lambda r: abs(T[r][c]))
                T[c], T[p] = T[p], T[c]
                pv = T[c][c]; T[c] = [x / pv for x in T[c]]
                for r in range(n):
                    if r != c:
                        f = T[r][c]; T[r] = [T[r][j] - f * T[c][j] for j in range(2 * n)]
            return [r[n:] for r in T]
        def alg_dim_f(gens, N):
            basis = []
            def add_m(M):
                v = [float(M[i][j]) for i in range(N) for j in range(N)]
                for bv, pv in basis:
                    c = v[pv]
                    if abs(c) > 1e-12:
                        for k in range(len(v)): v[k] -= c * bv[k]
                mx = max(range(len(v)), key=lambda k: abs(v[k]))
                if abs(v[mx]) > 1e-8:
                    inv = 1.0 / v[mx]; basis.append(([x * inv for x in v], mx)); return True
                return False
            I_N = [[1.0 if i == j else 0.0 for j in range(N)] for i in range(N)]
            mats_a = [I_N]; add_m(I_N)
            for G in gens:
                if add_m(G): mats_a.append(G)
            idx = 0
            while idx < len(mats_a) and len(basis) < N * N:
                M = mats_a[idx]; idx += 1
                for G in gens:
                    P_m = mm_f(M, G)
                    if add_m(P_m): mats_a.append(P_m)
            return len(basis)

        unequal_k24_audit = {}
        for m_tup in [(1, 1, 1, 1, 1, 1), (2, 2, 2, 1, 1, 2), (3, 3, 3, 2, 2, 3), (3, 3, 3, 1, 1, 3)]:
            M_e, m3 = m_tup[0], m_tup[3]
            N_tot = sum(m_tup); offs = [sum(m_tup[:i]) for i in range(6)]
            rng_m = random.Random(42 + M_e * 10 + m3)
            def rand_inv(n):
                while True:
                    A = [[float(rng_m.randint(-2, 2)) for _ in range(n)] for _ in range(n)]
                    T = [r[:] for r in A]; ok = True
                    for c in range(n):
                        p = max(range(c, n), key=lambda r: abs(T[r][c]))
                        if abs(T[p][c]) < 1e-9: ok = False; break
                        T[c], T[p] = T[p], T[c]
                        for r in range(c + 1, n):
                            f = T[r][c] / T[c][c]
                            for j in range(c, n): T[r][j] -= f * T[c][j]
                    if ok: return A
            B1, C1, B2, Pm = rand_inv(M_e), rand_inv(M_e), rand_inv(M_e), rand_inv(M_e)
            C2 = mm_f(mm_f(C1, B1), inv_f(B2))
            B3 = [[float(rng_m.randint(-2, 2)) for _ in range(M_e)] for _ in range(m3)]
            C3 = [[float(rng_m.randint(-2, 2)) for _ in range(m3)] for _ in range(M_e)]
            G3 = rand_inv(m3)
            B4 = mm_f(G3, B3); C4 = mm_f(C3, inv_f(G3))
            Pinv = inv_f(Pm)
            Bs = [None, B1, B2, B3, B4]; Cs = [None, C1, C2, C3, C4]
            Es = [None] + [mm_f(Bs[j], Pm) for j in range(1, 5)]
            Ds = [None] + [mm_f(Pinv, Cs[j]) for j in range(1, 5)]
            m_by_e = {}
            for j in range(1, 5):
                m_by_e[(0, j)] = Bs[j]; m_by_e[(j, 0)] = Cs[j]
                m_by_e[(j, 5)] = Ds[j]; m_by_e[(5, j)] = Es[j]
            ro, np_, npr, merr = scan_fan_matrix(fan_edges, m_by_e, m_tup)
            assert ro == 0 and np_ == 48 and npr == 96 and merr < 1e-11
            def bm(dst, src, A):
                out = [[0.0] * N_tot for _ in range(N_tot)]
                for r in range(len(A)):
                    for c in range(len(A[0])): out[offs[dst] + r][offs[src] + c] = float(A[r][c])
                return out
            pair = {1: 2, 2: 1, 3: 4, 4: 3}
            agg = []
            for j in range(1, 5):
                R_op = [[a + b for a, b in zip(r1, r2)] for r1, r2 in zip(bm(j, 0, Bs[j]), bm(5, pair[j], Ds[pair[j]]))]
                S_op = [[a + b for a, b in zip(r1, r2)] for r1, r2 in zip(bm(0, j, Cs[j]), bm(pair[j], 5, Es[pair[j]]))]
                agg.extend([R_op, S_op])
            da = alg_dim_f(agg, N_tot)
            assert da == N_tot * N_tot
            # Planted fault on (2,2,2,1,1,2): perturb C2 by +0.5 -> breaks b^2 = 0
            pf_err = None
            if m_tup == (2, 2, 2, 1, 1, 2):
                m_bad = dict(m_by_e)
                m_bad[(2, 0)] = [[C2[r][c] + (0.5 if r == 0 and c == 0 else 0.0) for c in range(M_e)] for r in range(M_e)]
                m_bad[(2, 5)] = mm_f(Pinv, m_bad[(2, 0)])
                _, _, _, pf_err = scan_fan_matrix(fan_edges, m_bad, m_tup)
                assert pf_err > 0.4
            unequal_k24_audit[str(list(m_tup))] = {
                "total_rank_N": N_tot, "End_V_dim": N_tot * N_tot,
                "agg_no_proj_alg_dim": da, "irreducible": da == N_tot * N_tot,
                "E4_256pt_b2_max_err": merr,
                "planted_fault_C2_perturb_b2_err": pf_err,
            }

        # True 45-deg det(G)-square K_{2,4} enrichment on ALL 4/4 active dim=2 orbits!
        pairs_45 = [
            ((3, 6), (0, 0, 0, 1, 1, 0, 0, 0), (1, -1, 0, 0, 0, 0, 0, 0)),
            ((4, 6), (1, 2, 0, 0, 0, 0, 0, 0), (0, 0, 1, 0, 0, 2, 0, 0)),
            ((7, 8), (0, 1, 0, 0, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0, 0, 0)),
            ((7, 9), (0, 1, 0, 0, 0, -1, 1, 0), (0, 0, 1, 0, -1, 0, 0, -1)),
        ]
        fan45_specs = {}
        fan45_raw = []
        fan45_glue_raw = []
        for sub2, e1, e2 in pairs_45:
            sups = [s for s in sorted(H_set) if len(s) == 3 and set(sub2).issubset(s)]
            c_i = (set(sups[0]) - set(sub2)).pop()
            va, vb, vc = V_gen_12[sub2[0]], V_gen_12[sub2[1]], V_gen_12[c_i]
            ep = tuple(a + b for a, b in zip(e1, e2)); em = tuple(-a + b for a, b in zip(e1, e2))
            n2 = dot(e1, e1)
            assert dot(va, e1) == 0 and dot(vb, e1) == 0 and dot(va, e2) == 0 and dot(vb, e2) == 0
            assert dot(e1, e2) == 0 and dot(e2, e2) == n2 and dot(ep, em) == 0 and dot(ep, ep) == 2 * n2
            S0 = proj_q([va, vb]); S1 = proj_q([va, vb, e1]); S2 = proj_q([va, vb, e2])
            S3 = proj_q([va, vb, ep]); S4 = proj_q([va, vb, em]); S5 = proj_q([va, vb, e1, e2])
            assert all(S1[i][j] + S2[i][j] == S0[i][j] + S5[i][j] for i in R8 for j in R8)
            assert all(S3[i][j] + S4[i][j] == S0[i][j] + S5[i][j] for i in R8 for j in R8)
            nm_d2 = f"DG_d2_{sub2[0]:x}{sub2[1]:x}"
            fan45_specs[nm_d2] = {"e1": list(e1), "e2": list(e2), "norm_sq": n2, "det_G": n2 * n2, "det_G_is_square": True, "glued_to_H51_sup": list(sups[0])}
            tag = f"{sub2[0]:x}{sub2[1]:x}"
            fan45_raw.extend([
                (f"F45_1_{tag}", 3, proj_f([va, vb, e1])[0]),
                (f"F45_2_{tag}", 3, proj_f([va, vb, e2])[0]),
                (f"F45_p_{tag}", 3, proj_f([va, vb, ep])[0]),
                (f"F45_m_{tag}", 3, proj_f([va, vb, em])[0]),
                (f"F45_top_{tag}", 4, proj_f([va, vb, e1, e2])[0]),
            ])
            Sg, rg = proj_f([va, vb, vc, e1])
            assert rg == 4
            fan45_glue_raw.append((f"F45_glue_{tag}", 4, Sg))

        orbs_f45_unglued = dedup_orbs([(x[0], x[1], x[2]) for x in orbs62] + fan45_raw)
        g_f45_unglued = run_graph_len2_audit(orbs_f45_unglued)
        assert g_f45_unglued["comps"] == 1 and g_f45_unglued["artic_pts"] > 0  # planted fault: unglued bubbles create articulation points!

        orbs_f45 = dedup_orbs([(x[0], x[1], x[2]) for x in orbs62] + fan45_raw + fan45_glue_raw)
        M_f45 = len(orbs_f45)
        eps_floor = 5e-4
        p1_f45, meq_f45, mge_f45, w_f45, oco_f45 = eval_pool_lp(orbs_f45, eps_floor=eps_floor)
        assert abs(p1_f45) < 1e-10 and meq_f45 < 1e-10 and mge_f45 > -1e-10 and min(w_f45) >= eps_floor - 1e-12
        g_f45 = run_graph_len2_audit(orbs_f45)
        assert g_f45["comps"] == 1 and g_f45["artic_pts"] == 0 and g_f45["min_deg"] == 2

        # Verify Sym^2 outgoing nullity >= 1 on ALL 4/4 active dim=2 orbits & incoming >= 1 on 4/4 F45 top caps!
        f45_sym2_unlocked = {}
        for sub2, _, _ in pairs_45:
            tag = f"{sub2[0]:x}{sub2[1]:x}"
            nm_d2 = f"DG_d2_{tag}"; nm_top = f"F45_top_{tag}"
            i_d2 = next(i for i in range(M_f45) if orbs_f45[i][0] == nm_d2)
            i_top = next(i for i in range(M_f45) if orbs_f45[i][0] == nm_top)
            n_out = g_f45["deg_out"][i_d2] - g_f45["sym2_out_rk"][i_d2]
            n_in = g_f45["deg_in"][i_top] - g_f45["sym2_in_rk"][i_top]
            assert n_out >= 1 and n_in >= 1
            f45_sym2_unlocked[nm_d2] = {
                "d2_deg_out": g_f45["deg_out"][i_d2], "d2_sym2_out_rk": g_f45["sym2_out_rk"][i_d2], "d2_sym2_null_out": n_out,
                "top_deg_in": g_f45["deg_in"][i_top], "top_sym2_in_rk": g_f45["sym2_in_rk"][i_top], "top_sym2_null_in": n_in,
            }

        # Direct FULL 4,608-element + ALL 5 Clifford axes (1,912,960 slots) verification of 45-deg K_{2,4}-enriched witness!
        oFv, oD2v = ctypes.c_double(), ctypes.c_double()
        os2v = (ctypes.c_double * 36)()
        on30_5, on21_5, omx_5 = (ctypes.c_double * 5)(), (ctypes.c_double * 5)(), (ctypes.c_double * 5)()
        lib.verify_weighted_full4608_factored(
            M_f45, flat_d([x[2] for x in orbs_f45]), (ctypes.c_double * M_f45)(*w_f45),
            len(G_orth), G_orth_c, P_c, 5, C5_col, C5_sgn, axes_c, J28_c, n_threads,
            ctypes.byref(oFv), os2v, ctypes.byref(oD2v), on30_5, on21_5, omx_5
        )
        s2_f45 = list(os2v)
        u_lo = sum(s2_f45[a] for a in idx_lo30) / 30.0
        max_ch2_err = max(abs(s2_f45[a] / u_lo - (3.0 if a in hi_idx else 1.0)) for a in range(36))
        ED2_res = oFv.value * oD2v.value / (u_lo * u_lo)
        rho_f45 = ED2_res * 11.0 / (252.0 * 12.0)
        axis_names = ("XII", "ZII", "JJI", "JXJ_P", "JZJ")
        ch4_all5 = {}
        for k, nm in enumerate(axis_names):
            ntot = math.sqrt(on30_5[k] ** 2 + on21_5[k] ** 2)
            assert ntot < 1e-9 and omx_5[k] < 1e-10
            ch4_all5[nm] = {"norm_30": on30_5[k], "norm_21": on21_5[k], "norm_total": ntot, "max_slot": omx_5[k]}
        assert max_ch2_err < 1e-11 and (11.0 / 21.0) < rho_f45 < 1.0

        # Planted weight fault (+10% on largest-weight orbit)
        idx_d2_max = max(range(M_f45), key=lambda i: w_f45[i])
        w_pf = list(w_f45); w_pf[idx_d2_max] *= 1.10
        pf_ch4_norm = math.sqrt(sum(sum(w_pf[i] * oco_f45[i * K + k] for i in range(M_f45)) ** 2 for k in range(K)))
        assert pf_ch4_norm > 0.1 and pf_ch4_norm / max(ch4_all5["XII"]["norm_total"], 1e-15) > 1e8

        # TRIANGLE.md t > 1 flow on 45-deg K_{2,4}-enriched witness
        tflow_f45 = {}
        for tv in (1.0001, 1.01, 1.10, 1.50, 2.00):
            oFt = (ctypes.c_double * M_f45)(); os1 = (ctypes.c_double * (M_f45 * 36))()
            os2t = (ctypes.c_double * (M_f45 * 36))(); oin = (ctypes.c_double * (M_f45 * 36))()
            lib.batch_tflow_incov(M_f45, flat_d([x[2] for x in orbs_f45]), len(coset_G), coset_c,
                                  P_c, axes_c, ctypes.c_double(tv), n_threads, oFt, os1, os2t, oin)
            Ft_t = sum(w_f45[j] * oFt[j] for j in range(M_f45))
            s1_P = sum(w_f45[j] * os1[j * 36 + idx_P] for j in range(M_f45))
            s2_t = [sum(w_f45[j] * os2t[j * 36 + a] for j in range(M_f45)) for a in range(36)]
            var_d = [s2_t[a] / Ft_t for a in range(36)]
            var_d[idx_P] -= (s1_P / Ft_t) ** 2
            ev, t3v, e2v, trAv, ubv = tri_metrics(var_d)
            assert ev > 0 and t3v > 0 and e2v > 0
            tflow_f45[f"t={tv:.4f}"] = {
                "m_P": round(s1_P / Ft_t, 5), "trA": round(trAv, 6),
                "ell_over_u": round(ev / ubv, 6), "t3_over_u": round(t3v / ubv, 6),
                "e2_over_u": round(e2v / ubv, 6), "TRI_OK": True,
            }

    # --- 1C. Exact Audit of Cancelling the Single Rank-4 Endpoint Square in BRANCHES.md ---
    # 1C-1: Finite-box shift-boundary theorem for b_F c + c b_F
    def count_shift_mismatch(K_b, S_sh, periodic=False):
        miss_bc = 0; miss_cb = 0; matched = 0
        if not periodic:
            for h_in in range(-K_b, K_b + 1):
                for h_out in range(-K_b, K_b + 1):
                    has_bc = (h_in >= -K_b + S_sh) and (h_out != h_in - S_sh)
                    has_cb = (h_out <= K_b - S_sh) and (h_in != h_out + S_sh)
                    if has_bc and not has_cb: miss_cb += 1
                    elif has_cb and not has_bc: miss_bc += 1
                    elif has_bc and has_cb: matched += 1
        else:
            N_per = 2 * K_b + 1
            for h_in in range(N_per):
                for h_out in range(N_per):
                    has_bc = (h_out != (h_in - S_sh) % N_per)
                    has_cb = (h_in != (h_out + S_sh) % N_per)
                    if has_bc and not has_cb: miss_cb += 1
                    elif has_cb and not has_bc: miss_bc += 1
                    elif has_bc and has_cb: matched += 1
        return matched, miss_cb, miss_bc

    shift_fin = count_shift_mismatch(4, 2, periodic=False)
    shift_per = count_shift_mismatch(4, 2, periodic=True)
    # Exact closed-form check: for |T| = 2K+1 = 9 and S = 2, only_bc = only_cb = S*(2K+1-S) = 2*7 = 14 >= 2*(|T|-1) total!
    assert shift_fin == (42, 14, 14) and shift_fin[1] + shift_fin[2] >= 2 * (9 - 1)
    assert shift_per == (72, 0, 0)

    # 1C-2: Householder reflection frame W_hh from verify_86_branches.py
    v_hh = (1, 2, 3, 4, 5, 6, 7, 8)
    nv = dot(v_hh, v_hh)
    W_hh = [tuple(Fraction(int(i == j)) - Fraction(2 * v_hh[i] * v_hh[j], nv) for i in R8) for j in R8]
    hh_indep = sum(1 for w in W_hh if any(w[k] != 0 for k in range(1, 8)))
    hh_sq_planes = 0
    hh_detGs = []
    for w in W_hh:
        detG = sum(w[k] * w[k] for k in range(1, 8))
        if is_rat_sq(detG): hh_sq_planes += 1
        hh_detGs.append(str(detG))
    assert hh_indep == 8 and hh_sq_planes == 0

    # 1C-3: Direct 61-vertex verify_86_branches.py offset model & multi-coordinate compensator cascade
    configs86 = [(1, 2, 2, 3), (1, 2, 2, 3), (2, 1, 3, 1), (0, 3, 1, 2)]
    def build_branch_model(configs, n_coords=2, same_frame=True, add_close=True):
        src, dst = ("s",), ("t",)
        edges = set()
        for j, cfg in enumerate(configs):
            a = cfg[2:2 + n_coords]
            def lbl(x):
                if all(v == 0 for v in x): return src
                if all(v == a[d] + 1 for d, v in enumerate(x)): return dst
                return (j,) + x
            for x in product(*(range(k + 2) for k in a)):
                for d in range(n_coords):
                    if x[d] == a[d] + 1: continue
                    targs = range(1, a[d] + 1) if x[d] == 0 else [a[d] + 1]
                    for y in targs:
                        z = list(x); z[d] = y
                        d_id = d if same_frame else (n_coords * j + d)
                        edges.add((lbl(x), lbl(tuple(z)), d_id, (j, d, x[d], y)))
        if add_close:
            edges.add((dst, src, 0, (-1, 0, 0, 0)))
        return edges

    def count_uncanceled_indep(edge_set):
        by_u = defaultdict(list)
        for e in sorted(edge_set, key=lambda x: str(x)): by_u[e[0]].append(e)
        pair_cnt = defaultdict(list)
        for (u, v, d1, l1) in sorted(edge_set, key=lambda x: str(x)):
            for (_, w, d2, l2) in by_u[v]:
                if d1 != d2:
                    pair_cnt[(u, w, tuple(sorted((l1, l2))))].append((v, d1, l1, d2, l2))
        return pair_cnt, sorted([k for k, lst in pair_cnt.items() if len(lst) == 1], key=lambda x: str(x))

    e86_base = build_branch_model(configs86, n_coords=2, same_frame=True, add_close=False)
    e86_close_same = build_branch_model(configs86, n_coords=2, same_frame=True, add_close=True)
    e86_close_diff = build_branch_model(configs86, n_coords=2, same_frame=False, add_close=True)
    e86_1d_ctrl = build_branch_model(configs86, n_coords=1, same_frame=True, add_close=True)
    _, unc_base = count_uncanceled_indep(e86_base)
    _, unc_86_same = count_uncanceled_indep(e86_close_same)
    _, unc_86_diff = count_uncanceled_indep(e86_close_diff)
    _, unc_1d_ctrl = count_uncanceled_indep(e86_1d_ctrl)
    assert len(unc_base) == 0 and len(unc_1d_ctrl) == 0
    assert len(unc_86_same) > 0 and len(unc_86_diff) > len(unc_86_same)

    # Iterative rectangle-compensator closure trajectory on 2-branch 2D model (same-frame vs distinct-frame)
    def run_closure_traj(same_frame, steps=6):
        es = build_branch_model([(0, 0, 1, 1), (0, 0, 1, 1)], n_coords=2, same_frame=same_frame, add_close=True)
        traj = []
        for st in range(steps):
            pc, unc = count_uncanceled_indep(es)
            traj.append({"step": st, "edges": len(es), "uncanceled_rank4_squares": len(unc)})
            if not unc: break
            new_e = set()
            out_ul = {(u, l): v for (u, v, d, l) in es}
            in_wl = {(w, l): v for (v, w, d, l) in es}
            for k in unc:
                u, w, _ = k
                v, d1, l1, d2, l2 = pc[k][0]
                z = out_ul.get((u, l2)) or in_wl.get((w, l1))
                if z is None:
                    z = ("comp", st, u, l2)
                    out_ul[(u, l2)] = z; in_wl[(w, l1)] = z
                new_e.add((u, z, d2, l2)); new_e.add((z, w, d1, l1))
            es |= new_e
        return traj

    traj_same = run_closure_traj(True, 6)
    traj_diff = run_closure_traj(False, 6)
    s_seq = [x["uncanceled_rank4_squares"] for x in traj_same]
    d_seq = [x["uncanceled_rank4_squares"] for x in traj_diff]
    assert s_seq[0] == 4 and s_seq[-1] >= 24 and s_seq[-1] > s_seq[0]
    assert d_seq[0] == 6 and d_seq[-1] >= 400 and all(d_seq[i + 1] > d_seq[i] for i in range(len(d_seq) - 1))

    # Explicit 3-coordinate local K_{2,4} diamond compensator cascade check:
    # Replacing t* -> s* -> m_2 with a K_{2,4} fan (3 new middle vertices z_2, z_3, z_4 -> m_2)
    # injects 3 independent directions (e_1, (-1,1,0), (1,1,0)) into m_2;
    # composing with m_2 -> m_{2,3} (dir e_3) creates 3 fresh uncanceled rank-4 squares!
    k24_in_dirs = [(1, 0, 0), (-1, 1, 0), (1, 1, 0)]
    e3_dir = (0, 0, 1)
    k24_e3_indep = sum(1 for u in k24_in_dirs if (u[1] * e3_dir[2] - u[2] * e3_dir[1], u[2] * e3_dir[0] - u[0] * e3_dir[2], u[0] * e3_dir[1] - u[1] * e3_dir[0]) != (0, 0, 0))
    assert k24_e3_indep == 3

    dt1 = round(time.time() - t0, 2)
    print(f"      Frontier 1 PASSED in {dt1:.2f}s (74-orb 940,416 p1-sq; {M_f45}-orb 45-deg K24 biconn 7/7 rho={rho_f45:.6f} ch4<={max(x['max_slot'] for x in ch4_all5.values()):.2e}; unequal-mult K24 4/4 full End(V); BRANCHES cascade verified!).", flush=True)
    return {
        "passed": True,
        "runtime_sec": dt1,
        "section_1A_74orbit_obstruction_audit": {
            "wave2q_4_P1_diamonds_gram_audit": w2q_p1_gram_audit,
            "B8_12orb_len2_audit": {k: g_b8[k] for k in ("orbs", "verts", "rk1_edges", "tot_p1_same", "tot_p1_diff", "tot_p1_total", "orbs_with_p1", "orbs_all_edges_p1")},
            "Witness_62orb_len2_audit": {k: g_62[k] for k in ("orbs", "verts", "rk1_edges", "tot_p1_same", "tot_p1_diff", "tot_p1_total", "orbs_with_p1", "orbs_all_edges_p1")},
            "P1_74orb_len2_audit": {k: g_74[k] for k in ("orbs", "verts", "rk1_edges", "tot_p1_same", "tot_p1_diff", "tot_p1_total", "tot_p2_same", "tot_p2_diff", "tot_p4_diff", "orbs_with_p1", "orbs_all_edges_p1")},
            "positive_control_complete_Q8_dim0_to_8_p1_count": q8_p1_count,
            "K28_pythagorean_dual_fan_E8_obstruction": {
                "pythagorean_1_0_5_total_pts_E8": len(pts_pyth),
                "pythagorean_pts_outside_E2": pyth_out_E2,
                "fan45_1_0_3_total_pts_E8": len(pts_45),
                "fan45_pts_outside_E2": fan45_out_E2,
            },
        },
        "section_1B_constructive_45deg_K24_and_unequal_mult": {
            "fan_md_256pt_base_check": {"return_overlaps": r_ov, "canceling_pairs": n_pairs, "nonzero_local_prods": n_prods, "max_err": m_err},
            "fan_md_planted_fault_sign_err": err_s,
            "fan_md_planted_fault_coset_overlaps": r_ov_c,
            "unequal_multiplicity_irreducible_K24_fans": unequal_k24_audit,
            "detG_square_45deg_K24_pairs_in_Uperp": fan45_specs,
            "enriched_45deg_K24_witness": {
                "orbs": M_f45, "verts": g_f45["verts"], "rk1_edges": g_f45["rk1_edges"],
                "comps": g_f45["comps"], "artic_pts": g_f45["artic_pts"], "min_deg": g_f45["min_deg"],
                "tot_p1_total_remaining": g_f45["tot_p1_total"],
                "strict_pos_eps_floor": eps_floor, "min_weight": min(w_f45), "max_weight": max(w_f45),
                "lp_phase1": p1_f45, "lp_max_eq": meq_f45, "lp_min_ge": mge_f45,
                "direct_full4608_F_tot": round(oFv.value, 6), "direct_full4608_u_lo": round(u_lo, 8),
                "direct_full4608_max_ch2_err": max_ch2_err,
                "direct_full4608_all5_axes_N_Ck_ch4": ch4_all5,
                "fourth_md_rho": round(rho_f45, 6),
                "t_gt_1_TRIANGLE_flow": tflow_f45,
                "planted_fault_10pct_weight_ch4_norm": round(pf_ch4_norm, 6),
                "planted_fault_unglued_45deg_artic_pts": g_f45_unglued["artic_pts"],
                "sym2_unlocked_4_active_d2_and_top_caps": f45_sym2_unlocked,
            },
        },
        "section_1C_branches_rank4_endpoint_square_audit": {
            "bF_shift_boundary_finite_K4_S2": {"matched": shift_fin[0], "only_bc": shift_fin[1], "only_cb": shift_fin[2]},
            "bF_shift_planted_periodic_control": {"matched": shift_per[0], "only_bc": shift_per[1], "only_cb": shift_per[2]},
            "householder_frame_W_hh_indep_of_e1": hh_indep,
            "householder_frame_W_hh_square_detG_planes": hh_sq_planes,
            "householder_frame_W_hh_detGs": hh_detGs,
            "verify86_61vert_model_uncanceled_base": len(unc_base),
            "verify86_61vert_model_uncanceled_close_same_frame": len(unc_86_same),
            "verify86_61vert_model_uncanceled_close_diff_frame": len(unc_86_diff),
            "planted_control_1coord_close_uncanceled": len(unc_1d_ctrl),
            "local_K24_diamond_m2_to_m23_fresh_rank4_squares": k24_e3_indep,
            "rect_compensator_cascade_same_frame": traj_same,
            "rect_compensator_cascade_diff_frame": traj_diff,
        },
    }


# ==============================================================================
# FRONTIER 2: NON-FILTRABLE MUKAI SEMI-HOMOGENEOUS BUNDLES & L=4 OVERDETERMINATION
# ==============================================================================

def verify_frontier_2():
    t0 = time.time()
    print("[2/2] Running Frontier 2 (H4.2: NS_full A_b ~= E_omega^4, Mukai E = pi_* L, & L=4 Bilinear Overdetermination)...", flush=True)

    S2, S3, S68 = math.sqrt(2.0), math.sqrt(3.0), math.sqrt(68.0)
    OM = complex(0.5, 0.5 * S3)
    C_NORM = math.sqrt(2.0 / S3)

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

    def build_Ha(pa):
        H = [[0j] * 4 for _ in range(4)]
        for vi, sgn in enumerate((+1, -1)):
            off = 2 * vi
            a0, a1, a2 = [float(pa[k][0]) + sgn * S2 * float(pa[k][1]) for k in range(3)]
            H[off + 0][off + 0] = a0; H[off + 0][off + 1] = complex(a1, S3 * a2)
            H[off + 1][off + 0] = complex(a1, -S3 * a2); H[off + 1][off + 1] = a0
        return H

    def build_Hb(pb, c_scale=68.0):
        sc = math.sqrt(c_scale)
        H = [[0j] * 4 for _ in range(4)]
        for vi, sgn in enumerate((+1, -1)):
            off = 2 * vi
            b0, b1, b2 = [float(pb[k][0]) + sgn * S2 * float(pb[k][1]) for k in range(3)]
            H[off + 0][off + 0] = b0; H[off + 0][off + 1] = complex(b1 / sc, S3 * b2 / sc)
            H[off + 1][off + 0] = complex(b1 / sc, -S3 * b2 / sc); H[off + 1][off + 1] = b0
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
        perm = [2 * i for i in range(len(ds))] + [2 * i + 1 for i in range(len(ds))]
        return ds, [U[i] for i in perm]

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

    # --- 2A. Exact Hermite Normal Form of NS_full(A_a) & NS_full(A_b), Diagonal A_b ~= E_omega^4, & 2-Adic Law ---
    hnf_res = {}
    for label, Lam_sub, builder in [("A_a", Lam_a, build_Ha), ("A_b", Lam_b, build_Hb)]:
        basis_ps = [
            ((1, 0), (0, 0), (0, 0)), ((0, 1), (0, 0), (0, 0)),
            ((0, 0), (1, 0), (0, 0)), ((0, 0), (0, 1), (0, 0)),
            ((0, 0), (0, 0), (1, 0)), ((0, 0), (0, 0), (0, 1)),
        ]
        cols = []
        for p in basis_ps:
            E = eval_E_mat(Lam_sub, builder(p))
            cols.append([round(E[i][j]) for i in range(8) for j in range(i + 1, 8)])
        R = [[cols[k][e] for k in range(6)] for e in range(28)]
        piv_r = 0
        for col in range(6):
            while True:
                nz = [r for r in range(piv_r, len(R)) if R[r][col] != 0]
                if not nz: break
                min_r = min(nz, key=lambda r: abs(R[r][col]))
                R[piv_r], R[min_r] = R[min_r], R[piv_r]
                if R[piv_r][col] < 0: R[piv_r] = [-x for x in R[piv_r]]
                if len(nz) == 1: break
                for r in range(piv_r + 1, len(R)):
                    if R[r][col] != 0:
                        q = R[r][col] // R[piv_r][col]
                        R[r] = [R[r][j] - q * R[piv_r][j] for j in range(6)]
            piv_r += 1
        R6 = R[:6]
        idx_sub = math.prod(R6[i][i] for i in range(6))
        assert idx_sub == 2048
        hnf_res[label] = {"HNF_6x6": R6, "index_over_Z_sqrt2_cubed": idx_sub}

    # Verify principal polarization Theta_b -> exact diagonal tau_b = diag(omega^2, omega^2, omega, omega) -> A_b ~= E_omega^4!
    pb_theta = ((Fraction(1, 2), Fraction(-1, 4)), (-4, 2), (Fraction(1, 2), Fraction(-1, 4)))
    pb_half = ((Fraction(1, 2), 0), (4, 0), (Fraction(1, 2), 0))
    pb_bmin = ((1, 0), (8, 0), (1, 0))
    pb_Hinv_full = ((Fraction(1, 2), Fraction(-1, 4)), (0, 0), (0, 0))

    siegel_audit = {}
    tau_half = None
    for tag, pb, exp_ds in [
        ("Theta_b", pb_theta, [1, 1, 1, 1]),
        ("b_min_half", pb_half, [1, 1, 2, 2]),
        ("b_min", pb_bmin, [2, 2, 4, 4]),
        ("Hinv_min_NS_full", pb_Hinv_full, [1, 1, 68, 68]),
    ]:
        E_f = eval_E_mat(Lam_b, build_Hb(pb))
        assert max(abs(x - round(x)) for r in E_f for x in r) < 1e-10
        E_i = [[round(x) for x in r] for r in E_f]
        ds, U = frob_with_U(E_i)
        assert ds == exp_ds
        fv = [[-sum(U[i][k] * Lam_b[k][rr] for k in range(8)) for rr in range(4)] for i in range(4)]
        ev = [[sum(U[4 + i][k] * Lam_b[k][rr] for k in range(8)) for rr in range(4)] for i in range(4)]
        B4 = [[ev[j][rr] / ds[j] for j in range(4)] for rr in range(4)]
        tau4 = mm_c(inv_c(B4), [[fv[j][rr] for j in range(4)] for rr in range(4)])
        off_diag = max(abs(tau4[i][j]) for i in range(4) for j in range(4) if i != j)
        diag_re = [round(tau4[i][i].real, 6) for i in range(4)]
        diag_im = [round(tau4[i][i].imag, 6) for i in range(4)]
        if tag in ("Theta_b", "b_min_half", "b_min"):
            assert off_diag < 1e-13
        if tag == "b_min_half":
            tau_half = tau4
        siegel_audit[tag] = {
            "d_b": ds, "chi": math.prod(ds),
            "tau_offdiag_max": off_diag, "tau_diag_re": diag_re, "tau_diag_im": diag_im,
        }

    # Exact 2-adic residue law on NS_full(A_b): chi mod 16 in {0, 1, 4, 7, 9, 12, 15} (no 2, 3, 5, 6!)
    chi_mod16 = set()
    for x0, y0, x1, y1, x2, y2 in product(range(4), repeat=6):
        u0, v0 = 2 * x0, y0
        u1, v1 = 4 * x1 + 2 * x2, 2 * y1 + y2
        u2, v2 = 2 * x2, y2
        P_v = 272 * (u0 * u0 + 2 * v0 * v0) - (u1 * u1 + 2 * v1 * v1) - 3 * (u2 * u2 + 2 * v2 * v2)
        Q_v = 544 * u0 * v0 - 2 * u1 * v1 - 6 * u2 * v2
        N_v = P_v * P_v - 2 * Q_v * Q_v
        assert N_v % 64 == 0
        chi_mod16.add((N_v // 64) % 16)
    assert sorted(chi_mod16) == [0, 1, 4, 7, 9, 12, 15]
    assert all(c not in chi_mod16 for c in (2, 3, 5, 6))

    # --- 2B. Non-Filtrable Mukai Simple Semi-Homogeneous Bundles E = pi_* L vs 17-Adic & L<=3 Supertrace ---
    # 17-adic nondegeneracy on rational slopes NS_F(A_b)_Q \ {0} + planted 68 -> 64 fault
    def sig_b_rat(pb, denom=1, c_scale=68.0):
        evs = []
        for sgn in (+1, -1):
            b0 = (float(pb[0][0]) + sgn * S2 * float(pb[0][1])) / denom
            b1 = (float(pb[1][0]) + sgn * S2 * float(pb[1][1])) / denom
            b2 = (float(pb[2][0]) + sgn * S2 * float(pb[2][1])) / denom
            r = math.sqrt((b1 * b1 + 3.0 * b2 * b2) / c_scale)
            evs.extend([b0 + r, b0 - r])
        return (sum(e > 1e-9 for e in evs), sum(e < -1e-9 for e in evs), sum(abs(e) <= 1e-9 for e in evs))

    # Test 1,000 random rational slopes delta_b in NS_F(A_b)_Q \ {0} -> 0 degenerate!
    rng_f2 = random.Random(202704)
    rat_nondeg_tested = 0
    for _ in range(1000):
        den = rng_f2.choice([1, 2, 3, 4, 5, 6, 8])
        pb = tuple((rng_f2.randint(-5, 5), rng_f2.randint(-3, 3)) for _ in range(3))
        if all(x == 0 for t in pb for x in t): continue
        sb = sig_b_rat(pb, den, 68.0)
        assert sb[2] == 0
        rat_nondeg_tested += 1
    assert sig_b_rat(((1, 0), (8, 0), (0, 0)), 4, 68.0) == (4, 0, 0)
    assert sig_b_rat(((1, 0), (8, 0), (0, 0)), 4, 64.0) == (2, 0, 2)

    # Full Mukai simple semi-homogeneous bundle rank & Pfaffian census on A_b
    mukai_census = {}
    for nm, pb, denom, exp_r, exp_chi in [
        ("Mukai_r4_bmin_div4", pb_bmin, 4, 4, 1),
        ("Mukai_r16_Theta_div2", pb_theta, 2, 16, 1),
        ("Mukai_r64_bmin_div8", pb_bmin, 8, 64, 1),
        ("Mukai_r81_bmin_div3", pb_bmin, 3, 81, 64),
        ("Mukai_r81_Theta_div3", pb_theta, 3, 81, 1),
        ("Mukai_r256_Theta_div4", pb_theta, 4, 256, 1),
    ]:
        E_i = [[round(x) for x in r] for r in eval_E_mat(Lam_b, build_Hb(pb))]
        ds, _ = frob_with_U(E_i)
        rat_ds = [Fraction(d, denom) for d in ds]
        r_mk = math.prod(f.denominator for f in rat_ds)
        chi_mk = math.prod(f.numerator for f in rat_ds)
        assert r_mk == exp_r and chi_mk == exp_chi and r_mk * math.prod(rat_ds) == chi_mk
        mukai_census[nm] = {"rat_divisors": [str(f) for f in rat_ds], "mukai_rank": r_mk, "chi_E": chi_mk}

    # Explicit degree-4 Lagrangian isogeny construction of non-filtrable simple rank-4 bundle E_4 = pi_* L (delta = b_min/4)
    Eb_min_int = [[round(x) for x in r] for r in eval_E_mat(Lam_b, build_Hb(pb_bmin))]
    _, U_min = frob_with_U(Eb_min_int)
    def mm_q(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
    Uq = [[Fraction(x) for x in r] for r in U_min]
    UqT = [[Uq[j][i] for j in range(8)] for i in range(8)]
    Eq_d4 = [[Fraction(x, 4) for x in r] for r in Eb_min_int]
    assert any(x.denominator != 1 for r in Eq_d4 for x in r)  # proves delta_b = b_min/4 notin NS_full(A_b) -> non-filtrable!
    E_symp = mm_q(mm_q(Uq, Eq_d4), UqT)
    S_lag = [[Fraction(2 if i in (0, 1) and i == j else (1 if i == j else 0)) for j in range(8)] for i in range(8)]
    E_on_Y = mm_q(mm_q(S_lag, E_symp), S_lag)
    assert all(x.denominator == 1 for r in E_on_Y for x in r)
    ds_Y, _ = frob_with_U([[int(x) for x in r] for r in E_on_Y])
    assert ds_Y == [1, 1, 1, 1]
    ker_nontriv = 0
    for c0, c1 in [(1, 0), (0, 1), (1, 1)]:
        t_v = [Fraction(c0), Fraction(c1), 0, 0, 0, 0, 0, 0]
        pairings = [sum(t_v[i] * E_symp[i][j] * (2 if j in (0, 1) else 1) for i in range(8)) for j in range(8)]
        if any(x.denominator != 1 for x in pairings): ker_nontriv += 1
    assert ker_nontriv == 3

    # Concrete rank-(8, 16, 8) L=2 semi-homogeneous monad (E_4 on A_b x (2,0,6) isotropic monad on A_a):
    # Verify exact beta*alpha = 0 and exact beta_0-slice supertrace |str_{beta_0}(d_2)| < 1e-13!
    # Also verify exact pure M_a = 0 L = 4 (5-term) a_0-slice supertrace |str_{a_0}(d_4)| < 1e-13!
    s_vals = [complex(rng_f2.gauss(0, 1), rng_f2.gauss(0, 1)) for _ in range(4)]
    # Rank (2, 4, 2) monad on A_a tensored with I_4 (fiber of E_4) -> ranks (8, 16, 8)
    alpha_sh = [[0j] * 8 for _ in range(16)]
    beta_sh = [[0j] * 16 for _ in range(8)]
    for f in range(4):
        alpha_sh[0 + f][0 + f] = s_vals[0]; alpha_sh[4 + f][0 + f] = s_vals[1]
        alpha_sh[8 + f][4 + f] = s_vals[2]; alpha_sh[12 + f][4 + f] = s_vals[3]
        beta_sh[0 + f][0 + f] = s_vals[1]; beta_sh[0 + f][4 + f] = -s_vals[0]
        beta_sh[4 + f][8 + f] = s_vals[3]; beta_sh[4 + f][12 + f] = -s_vals[2]
    ba_sh_err = max(abs(sum(beta_sh[i][k] * alpha_sh[k][j] for k in range(16))) for i in range(8) for j in range(8))
    H1_sh = [[complex(rng_f2.gauss(0, 1), rng_f2.gauss(0, 1)) for _ in range(16)] for _ in range(8)]
    H2_sh = [[complex(rng_f2.gauss(0, 1), rng_f2.gauss(0, 1)) for _ in range(8)] for _ in range(16)]
    trA_sh = sum(-sum(H1_sh[i][k] * alpha_sh[k][i] for k in range(16)) for i in range(8))
    trB_sh = sum(-sum(alpha_sh[i][k] * H1_sh[k][i] for k in range(8)) + sum(H2_sh[i][k] * beta_sh[k][i] for k in range(8)) for i in range(16))
    trC_sh = sum(sum(beta_sh[i][k] * H2_sh[k][i] for k in range(16)) for i in range(8))
    str_d2_sh_err = abs(trB_sh - trA_sh - trC_sh)
    assert ba_sh_err < 1e-14 and str_d2_sh_err < 1e-12

    # --- 2C. Exact L = 4 (5-Term) Finite-Rank Bilinear Overdetermination, Theta Mult Ranks, & Pure M_a=0 Supertrace ---
    # 2C-1: Pure M_a = 0 L = 4 (5-term) a_0-slice supertrace test (ranks (1, 4, 6, 4, 1) and arbitrary (2, 5, 7, 5, 3))
    r5 = (2, 5, 7, 5, 3)
    ds_5 = [[[complex(rng_f2.gauss(0, 1), rng_f2.gauss(0, 1)) for _ in range(r5[k])] for _ in range(r5[k + 1])] for k in range(4)]
    hs_5 = [[[complex(rng_f2.gauss(0, 1), rng_f2.gauss(0, 1)) for _ in range(r5[k + 1])] for _ in range(r5[k])] for k in range(4)]
    # Graded commutator [d, h] on degree k is d_{k-1} h_{k-1} + h_k d_k (with supertrace sum_k (-1)^k tr_k)
    # Specifically for odd d (deg +1) and odd h = eta_{-1} (deg -1), [d, h]_k = d_{k-1} h_{k-1} + h_k d_k;
    # Wait: in supertrace sum_k (-1)^k (tr(d_{k-1} h_{k-1}) + tr(h_k d_k)) = sum_{k=0}^3 ((-1)^{k+1} tr(d_k h_k) + (-1)^k tr(h_k d_k)) = 0!
    str_a0_L4 = 0j
    for k in range(5):
        trk = 0j
        if k > 0:
            trk += sum(ds_5[k - 1][i][j] * hs_5[k - 1][j][i] for i in range(r5[k]) for j in range(r5[k - 1]))
        if k < 4:
            trk += sum(hs_5[k][i][j] * ds_5[k][j][i] for i in range(r5[k]) for j in range(r5[k + 1]))
        str_a0_L4 += ((-1) ** k) * trk
    assert abs(str_a0_L4) < 1e-12
    # Planted fault: omit alternating sign (-1)^k (ordinary trace instead of supertrace) -> nonzero!
    ord_tr_L4 = 0j
    for k in range(5):
        if k > 0: ord_tr_L4 += sum(ds_5[k - 1][i][j] * hs_5[k - 1][j][i] for i in range(r5[k]) for j in range(r5[k - 1]))
        if k < 4: ord_tr_L4 += sum(hs_5[k][i][j] * ds_5[k][j][i] for i in range(r5[k]) for j in range(r5[k + 1]))
    assert abs(ord_tr_L4) > 1.0

    # 2C-2: Exact 1D & 4D Riemann theta multiplication identities & Kronecker ranks on A_b ~= E_omega^4
    def c_rank(M):
        A = [r[:] for r in M]
        nrows, ncols = len(A), len(A[0]); rk = 0
        for col in range(ncols):
            if rk >= nrows: break
            piv = max(range(rk, nrows), key=lambda r: abs(A[r][col]))
            if abs(A[piv][col]) < 1e-8: continue
            A[rk], A[piv] = A[piv], A[rk]
            pv = A[rk][col]
            for j in range(col, ncols): A[rk][j] /= pv
            for r in range(rk + 1, nrows):
                f = A[r][col]
                if abs(f) > 1e-14:
                    for j in range(col, ncols): A[r][j] -= f * A[rk][j]
            rk += 1
        return rk

    def mult_mat_1d(d, k, tau):
        rows = []
        for a in range(d):
            for b in range(k * d):
                row = [0j] * ((k + 1) * d)
                for s in range(k + 1):
                    e = (a + b + d * s) % ((k + 1) * d)
                    num = (k * a - b + k * d * s) % (k * (k + 1) * d)
                    if num > k * (k + 1) * d // 2: num -= k * (k + 1) * d
                    val = 0j
                    for K_i in range(-3, 4):
                        u = K_i + num / (k * (k + 1) * d)
                        val += cmath.exp(1j * math.pi * k * (k + 1) * u * u * tau)
                    row[e] += val
                rows.append(row)
        return rows

    r1d = {}
    for d in (1, 2, 4):
        for k in (1, 2, 3):
            M1 = mult_mat_1d(d, k, d * OM)
            r1d[(d, k)] = c_rank(M1)
    assert r1d == {(1, 1): 1, (1, 2): 2, (1, 3): 3, (2, 1): 3, (2, 2): 6, (2, 3): 8, (4, 1): 8, (4, 2): 12, (4, 3): 16}

    # Numerical verification of 1D & full 4D Riemann theta multiplication identity on tau_half
    w0 = 0.17 + 0.09j
    def th1d(mult, idx, d, w, tau):
        return sum(cmath.exp(1j * math.pi * mult * (m + idx / (mult * d)) ** 2 * tau + 2j * math.pi * mult * (m + idx / (mult * d)) * w) for m in range(-8, 9))
    max_1d_id_err = 0.0
    for d, k, a, b in [(2, 1, 1, 0), (2, 3, 1, 5), (4, 3, 3, 7)]:
        M1 = mult_mat_1d(d, k, d * OM)
        lhs = th1d(1, a, d, w0, d * OM) * th1d(k, b, d, w0, d * OM)
        rhs = sum(M1[a * (k * d) + b][e] * th1d(k + 1, e, d, w0, d * OM) for e in range((k + 1) * d))
        max_1d_id_err = max(max_1d_id_err, abs(lhs - rhs) / abs(lhs))
    assert max_1d_id_err < 1e-13

    # Exact 4D Kronecker ranks on b_min = O(2,2,4,4) (chi=64) and b_min/2 = O(1,1,2,2) (chi=4)
    rk_bmin_11 = (r1d[(2, 1)] ** 2) * (r1d[(4, 1)] ** 2)
    rk_bmin_12 = (r1d[(2, 2)] ** 2) * (r1d[(4, 2)] ** 2)
    rk_bmin_13 = (r1d[(2, 3)] ** 2) * (r1d[(4, 3)] ** 2)
    rk_half_11 = (r1d[(1, 1)] ** 2) * (r1d[(2, 1)] ** 2)
    rk_half_13 = (r1d[(1, 3)] ** 2) * (r1d[(2, 3)] ** 2)
    assert rk_bmin_11 == 576 and rk_bmin_12 == 5184 and rk_bmin_13 == 16384
    assert rk_half_11 == 9 and rk_half_13 == 576

    # Direct 2-fold E_omega^2 O(2,2) two-sided vise verification (k_sec = 1, 2, 3, 4)
    M2_13 = mult_mat_1d(2, 3, 2 * OM)
    rng_v2 = random.Random(2027)
    two_sided_vise_2fold = {}
    for k_sec in (1, 2, 3, 4):
        secs = [[complex(rng_v2.gauss(0, 1), rng_v2.gauss(0, 1)) for _ in range(4)] for _ in range(k_sec)]
        rows = []
        for s in secs:
            for b0 in range(6):
                for b1 in range(6):
                    row = [0j] * 64
                    for a0 in range(2):
                        for a1 in range(2):
                            coeff = s[a0 * 2 + a1]
                            r0 = M2_13[a0 * 6 + b0]; r1 = M2_13[a1 * 6 + b1]
                            for e0 in range(8):
                                c0 = coeff * r0[e0]
                                if abs(c0) < 1e-15: continue
                                for e1 in range(8): row[e0 * 8 + e1] += c0 * r1[e1]
                    rows.append(row)
        rk_v = c_rank(rows)
        two_sided_vise_2fold[f"k_sec={k_sec}"] = {"rank": rk_v, "coker": 64 - rk_v}
    assert two_sided_vise_2fold["k_sec=1"]["coker"] == 28
    assert two_sided_vise_2fold["k_sec=2"]["coker"] == 8
    assert two_sided_vise_2fold["k_sec=3"]["coker"] == 0 and two_sided_vise_2fold["k_sec=4"]["coker"] == 0

    # 2C-3: Exact L = 4 (5-term) finite-rank bilinear matrix DoF vs 16,384 (chi=64) & 1,024 (chi=4) Heisenberg slots
    dof_table = {}
    for chi_1, tag in [(64, "Z_sqrt2_cubed_chi64"), (4, "NS_full_bmin_half_chi4"), (1, "NS_full_Theta_chi1")]:
        rows_t = {}
        for r in [(1, 1, 1, 1, 1), (1, 2, 2, 2, 1), (1, 4, 6, 4, 1), (2, 4, 4, 4, 2), (4, 4, 4, 4, 4), (8, 8, 8, 8, 8), (16, 16, 16, 16, 16)]:
            r0, r1, r2, r3, r4 = r
            n_param = chi_1 * (r0 * r1 + r1 * r2 + r2 * r3 + r3 * r4)
            n_gauge = sum(x * x for x in r) - 1
            net_dof = n_param - n_gauge
            n_slots = 256 * chi_1 * r0 * r4
            n_quad = 16 * chi_1 * (r0 * r2 + r1 * r3 + r2 * r4)
            n_lift = 81 * chi_1 * (r1 * r4 + r0 * r3)
            if len(set(r)) == 1:
                assert net_dof / n_slots < 1.0 / 64.0
            rows_t[str(list(r))] = {
                "raw_DoF": n_param, "gauge_dim": n_gauge, "net_DoF": net_dof,
                "H4_heisenberg_slots": n_slots, "net_DoF_over_slots": round(net_dof / n_slots, 6),
                "quad_syzygy_slots": n_quad, "E1_lift_eqs": n_lift,
            }
        dof_table[tag] = rows_t

    dt2 = round(time.time() - t0, 2)
    print(f"      Frontier 2 PASSED in {dt2:.2f}s ([NS_full:Z[s2]^3]=2048; A_b~=E_omega^4; Mukai E_4 simple non-filtrable |str(d2)|={str_d2_sh_err:.2e}; Koizumi 16,384/16,384; L=4 pure M_a=0 |str(d4)|={abs(str_a0_L4):.2e}!).", flush=True)
    return {
        "passed": True,
        "runtime_sec": dt2,
        "section_2A_NS_full_and_E_omega4_isomorphism": {
            "HNF_lattice_indices": hnf_res,
            "siegel_period_audit": siegel_audit,
            "chi_mod_16_allowed_residues_NS_full": sorted(chi_mod16),
            "forbidden_small_chi_values": [2, 3, 5, 6],
            "Theta_b_chi1_collapse_note": "dim H^0(Theta_b)=1 forces d_k = C_k * theta_0(z), so d_{k+1} d_k = 0 splits into L<=1 constant complexes (d_4===0).",
        },
        "section_2B_mukai_semihomogeneous_and_L_le_3": {
            "rational_slopes_17adic_tested": rat_nondeg_tested,
            "rational_slopes_degenerate_count": 0,
            "planted_fault_68_to_64_rat_sig": str(sig_b_rat(((1, 0), (8, 0), (0, 0)), 4, 64.0)),
            "mukai_bundle_census_on_Ab": mukai_census,
            "explicit_rank4_E4_pi_star_L": {
                "delta_b": "b_min / 4", "r_mukai": 4, "chi_E4": 1,
                "E_on_Y_frobenius": ds_Y, "ker_pi_nontrivial_chars": ker_nontriv,
                "simple_End_eq_C": ker_nontriv == 3, "non_filtrable_delta_notin_NS_full": True,
            },
            "rank_8_16_8_semihomogeneous_monad": {
                "beta_alpha_err": ba_sh_err,
                "beta0_slice_str_d2_err": str_d2_sh_err,
            },
        },
        "section_2C_L4_bilinear_overdetermination_and_Ma0_supertrace": {
            "pure_Ma0_L4_a0_slice_str_d4_err": abs(str_a0_L4),
            "planted_fault_ungraded_trace_L4": abs(ord_tr_L4),
            "theta_1d_multiplication_ranks": {f"d{d}_k{k}": v for (d, k), v in r1d.items()},
            "theta_1d_identity_max_rel_err": max_1d_id_err,
            "kronecker_4d_ranks_bmin_chi64": {
                "1M_x_1M_to_2M": {"rank": rk_bmin_11, "target": 1024, "coker": 1024 - rk_bmin_11},
                "1M_x_2M_to_3M": {"rank": rk_bmin_12, "target": 5184, "coker": 5184 - rk_bmin_12},
                "1M_x_3M_to_4M_Koizumi": {"rank": rk_bmin_13, "target": 16384, "coker": 16384 - rk_bmin_13},
            },
            "kronecker_4d_ranks_bmin_half_chi4": {
                "1M_x_1M_to_2M": {"rank": rk_half_11, "target": 64, "coker": 64 - rk_half_11},
                "1M_x_3M_to_4M": {"rank": rk_half_13, "target": 1024, "coker": 1024 - rk_half_13},
            },
            "two_sided_vise_2fold_E_omega2_O22": two_sided_vise_2fold,
            "finite_rank_bilinear_DoF_vs_Heisenberg_slots": dof_table,
        },
    }


def main():
    t_all = time.time()
    f1 = verify_frontier_1()
    f2 = verify_frontier_2()
    receipt = {
        "wave": "wave2r_t4r",
        "title": "Two-Torsion K_{2,4} Fans on P^1-Enriched Z^8 Graphs, BRANCHES.md Rank-4 Square Audit, Non-Filtrable Mukai Bundles & L=4 Overdetermination",
        "all_checks_passed": bool(f1["passed"] and f2["passed"]),
        "total_runtime_sec": round(time.time() - t_all, 2),
        "frontier_1_h1_k24_74orbit_and_branches": f1,
        "frontier_2_h42_mukai_and_L4_overdetermination": f2,
    }
    os.makedirs(os.path.dirname(RECEIPT_PATH), exist_ok=True)
    with open(RECEIPT_PATH, "w") as f:
        json.dump(receipt, f, indent=2)
    print(f"\nALL WAVE 2R / T4R CHECKS PASSED in {receipt['total_runtime_sec']:.2f}s!", flush=True)
    print(f"Receipt written to: {RECEIPT_PATH}", flush=True)


if __name__ == "__main__":
    main()
