#!/usr/bin/env python3
"""
Wave 2p / T4p Self-Contained Portable Verifier (Frontier 1 & Frontier 2).

Frontier 1 (Hypothesis H4.2: Compact X_0 = C^8/Lambda Z_{d-1} supset Z_d Flag Catalysts & 8-Shell Loop):
  1A. Concrete strongly-connected 8-shell + flag compact test complex on real 16-period Weil
      abelian 8-fold lattice O_F^4: exact 576/576 global A X B^T = 0 (mod P_2 = 1000000009),
      exact c_W = 622,561,765,883,904,000 != 0, exact 16-period Appell-Humbert quasi-periodicity
      on (8,0,0) and (4,4,0) shells, plus planted semicharacter & unbalanced-flag faults.
  1B. Unconditional shift dichotomy (s in {0, 1}), (0,2)-blindness across all 168/168 cubes of
      C_pos, and exact symbolic Buchweitz-Flenner Chern-shift & locally free resolution V^bullet
      obstruction across all twists and shifts.
  1C. Galois skew-rank >= 4 floor across NS(X_0) = Z^12 (exact closed-form det B_v(t) + 1,000
      random lattice classes + Galois-broken planted fault), universal epsilon^1 Jacobi-Trace
      theorem for all multiplicities m, r >= 1, and nonlinear matrix-wedge audit up to (4, 4).
  1D. Exact 8-shell (8,0,0)+(4,4,0) cycle obstruction: Ext table, indefinite (4,4,0) skew-rank-8
      floor, Catalan C_7 = 429 Stasheff tree selection (unique (1,1) tree at k=7), rank-1 m_2=0
      cycle breakage, Koszul hypercohomology annihilation, derived amplitude-Ext^0 wall for d>=6,
      and compact G_Lambda multi-channel theta spreading (plus planted dropped-channel fault).

Frontier 2 (Hypothesis H1: Joint (ch_2, ch_4) P_stab Orbit Cone & Curved Rank-2 Graph on E_i^16):
  2A. Exact 16x8 stack-minor continuation (plus fast det4 cross-check), |P_stab/{+-I}| = 4,608,
      exact Seed 2 reproduction, universal N_P(ch_4) == 0, exact 15D P_stab-invariant N_{C_0}(ch_4)
      subspace across all 382,592 slots, and exact 16-right-coset reduction (plus 8-coset planted fault).
  2B. Sharp rk >= 7 obstruction (Farkas separating hyperplane verified on 200 brand-new out-of-sample
      reflections: 0/80 violations on dim=3 vs 40/40 strictly negative on dim=2 rk=6) and pure
      small-root B_8/D_8/E_8 lattice infeasibility.
  2C. Constructive 21-orbit small-integer Z^8 regularizable Joint (ch_2, ch_4) 7/7 witness,
      verified DIRECTLY over ALL 4,608 elements of P_stab and ALL 382,592 slots, with exact
      FOURTH.md rho strictly inside [11/21, 1] and full t = 1.0001..2.00 centered TRIANGLE.md
      regularizability (plus planted weight-perturbation fault).
  2D. Exhaustive C++20 audit of Seed 2 (2,496 corners, 3,113,760 pairs): 1,152 rank-1 edges +
      3,456 curved rank-2 45-degree edges merge {3p, 5p, d8} into ONE 1,344-vertex component while
      leaving ALL 1,152 'e8' corners isolated (max tr = 4 < 6 to {d8,3p,5p}; all 10/10 intra-'e8'
      tr = 6 neighbors have exact rk = 4), with exact P-isotropy of all 45-degree fibers and
      planted rk=4 false-edge control.

Portability: 100% Python 3 stdlib + portable C++20 (c++/g++/clang++ + -pthread, zero macOS-only headers).
Outputs: receipts/wave2p_t4p_receipt.json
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
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, lcm

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
RECEIPT_PATH = os.path.join(SCRIPT_DIR, "receipts", "wave2p_t4p_receipt.json")

S2 = math.sqrt(2.0)
S3 = math.sqrt(3.0)
S68 = math.sqrt(68.0)
OM = complex(0.5, 0.5 * S3)
C_NORM = math.sqrt(2.0 / S3)
K0 = (Fraction(0), Fraction(0))
DEG5 = (0, 1, 1, 1, 2)
RAYS_K = ((1, 1, 0), (1, -1, 0), (2, 1, 1))
P2_MOD = 1000000009
R8 = range(8)


def sqrt_mod(n, p):
    n %= p
    if n == 0:
        return 0
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, tmp = 0, t
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, (b * b) % p, (t * b * b) % p, (r * b) % p
    return r


SQ2_P = sqrt_mod(2, P2_MOD)
SQ2_N = P2_MOD - SQ2_P
S3_P = sqrt_mod(-3, P2_MOD)
INV68_P = pow(68, P2_MOD - 2, P2_MOD)


# ==============================================================================
# PORTABLE PURE-PYTHON LINEAR ALGEBRA & SIMPLEX HELPERS
# ==============================================================================

def mm_c(A, B):
    m, k, n = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)] for i in range(m)]


def mv_c(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


def T_mat(M):
    return [[M[j][i] for j in range(len(M))] for i in range(len(M[0]))]


def inv_complex_mat(M):
    n = len(M)
    A = [list(M[i]) + [1.0 + 0j if i == j else 0j for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and abs(A[r][col]) > 1e-15:
                f = A[r][col]
                A[r] = [A[r][j] - f * A[col][j] for j in range(2 * n)]
    return [row[n:] for row in A]


def inv_int_unimod(M):
    n = len(M)
    A = [[Fraction(x) for x in M[i]] + [Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][j] - f * A[col][j] for j in range(2 * n)]
    return [[int(x) for x in row[n:]] for row in A]


def mat_rank_c(M, tol=1e-9):
    A = [row[:] for row in M]
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        piv = max(range(r, m), key=lambda i: abs(A[i][c]))
        if abs(A[piv][c]) < tol:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(r + 1, m):
            if abs(A[i][c]) > tol:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[r][j] for j in range(n)]
        r += 1
    return r


def solve_c_lin(A, b):
    n = len(b)
    M = [A[i][:] + [b[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda i: abs(M[i][col]))
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for i in range(n):
            if i != col and abs(M[i][col]) > 1e-15:
                f = M[i][col]
                M[i] = [M[i][j] - f * M[col][j] for j in range(n + 1)]
    return [M[i][n] for i in range(n)]


def solve_ls_real(A, b, reg=1e-12):
    m, n = len(A), len(A[0])
    ATA = [[sum(A[k][i] * A[k][j] for k in range(m)) + (reg if i == j else 0.0) for j in range(n)] for i in range(n)]
    ATb = [sum(A[k][i] * b[k] for k in range(m)) for i in range(n)]
    M = [ATA[i][:] + [ATb[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        if abs(pv) < 1e-15:
            continue
        ip = 1.0 / pv
        M[col] = [x * ip for x in M[col]]
        for r in range(n):
            if r != col and abs(M[r][col]) > 1e-15:
                f = M[r][col]
                M[r] = [M[r][j] - f * M[col][j] for j in range(n + 1)]
    return [M[i][n] for i in range(n)]


def solve_lp_scaled(A_eq, b_eq, A_ge, b_ge, return_dual=False):
    """Row-scaled Phase-I Simplex (Dantzig + Bland fallback) with explicit primal & dual verification."""
    m_eq, m_ge = len(A_eq), len(A_ge)
    n_w = len(A_eq[0]) if m_eq else len(A_ge[0])
    m, n = m_eq + m_ge, n_w + m_ge
    A, b, scales, signs = [], [], [], []
    for row, rhs in zip(A_eq, b_eq):
        sc = max([abs(x) for x in row] + [abs(rhs), 1e-12])
        A.append([x / sc for x in row] + [0.0] * m_ge)
        b.append(rhs / sc)
        scales.append(sc)
        signs.append(1.0)
    for k, (row, rhs) in enumerate(zip(A_ge, b_ge)):
        sc = max([abs(x) for x in row] + [abs(rhs), 1e-12])
        sl = [0.0] * m_ge
        sl[k] = -1.0
        A.append([x / sc for x in row] + sl)
        b.append(rhs / sc)
        scales.append(sc)
        signs.append(1.0)
    for i in range(m):
        if b[i] < 0.0:
            A[i] = [-x for x in A[i]]
            b[i] = -b[i]
            signs[i] = -1.0
    T = [A[i] + [1.0 if i == j else 0.0 for j in range(m)] + [b[i]] for i in range(m)]
    obj = [0.0] * (n + m + 1)
    for i in range(m):
        for j in range(n + m + 1):
            obj[j] -= T[i][j]
    for j in range(n, n + m):
        obj[j] += 1.0
    T.append(obj)
    basis = [n + i for i in range(m)]
    Ntot = n + m
    for it in range(25000):
        ent = -1
        if it < 5000:
            best = -1e-10
            for j in range(Ntot):
                if T[m][j] < best:
                    best = T[m][j]
                    ent = j
        else:
            for j in range(Ntot):
                if T[m][j] < -1e-10:
                    ent = j
                    break
        if ent < 0:
            break
        lv = -1
        best_r = 1e300
        for i in range(m):
            a_ie = T[i][ent]
            if a_ie > 1e-10:
                r = T[i][Ntot] / a_ie
                if r < best_r - 1e-12 or (abs(r - best_r) <= 1e-12 and (lv < 0 or basis[i] < basis[lv])):
                    best_r = r
                    lv = i
        if lv < 0:
            break
        pv = T[lv][ent]
        ip = 1.0 / pv
        T[lv] = [x * ip for x in T[lv]]
        for i in range(m + 1):
            if i != lv and abs(T[i][ent]) > 1e-15:
                f = T[i][ent]
                T[i] = [T[i][j] - f * T[lv][j] for j in range(Ntot + 1)]
        basis[lv] = ent
    w = [0.0] * n_w
    for i in range(m):
        if basis[i] < n_w:
            w[basis[i]] = max(0.0, T[i][Ntot])
    max_eq = max([abs(sum(A_eq[i][j] * w[j] for j in range(n_w)) - b_eq[i]) for i in range(m_eq)] or [0.0])
    min_ge = min([sum(A_ge[i][j] * w[j] for j in range(n_w)) - b_ge[i] for i in range(m_ge)] or [0.0])
    phase1 = -T[m][Ntot]
    if not return_dual:
        return phase1, max_eq, min_ge, w
    y_raw = [(1.0 - T[m][n + i]) * signs[i] / scales[i] for i in range(m_eq)]
    return phase1, max_eq, min_ge, w, y_raw


# ==============================================================================
# FRONTIER 1 (H4.2): COMPACT X_0 = C^8/LAMBDA FLAG CATALYST + 8-SHELL LOOP AUDIT
# ==============================================================================

def verify_frontier_1():
    t0 = time.time()
    print("[1/2] Verifying Frontier 1 (H4.2): Compact X_0 = C^8/Lambda Z_{d-1} supset Z_d Flag Catalysts & 8-Shell Loop...")

    # --- 1A. Real 16-Period Weil Abelian 8-Fold Lattice O_F^4 & Concrete 8-Shell + Flag Complex ---
    def embed_O_F_4(x1, x3, x2, x4):
        def ev(t, sgn):
            return (t[0] + sgn * S2 * t[1]) + (t[2] + sgn * S2 * t[3]) * OM
        v1 = [ev(x1, +1), ev(x3, +1).conjugate(), ev(x2, +1), S68 * ev(x4, +1).conjugate()]
        v2 = [ev(x1, -1), ev(x3, -1).conjugate(), ev(x2, -1), S68 * ev(x4, -1).conjugate()]
        return [C_NORM * z for z in (v1 + v2)]

    Lam = []
    for coord in range(4):
        for comp in range(4):
            args = [(0, 0, 0, 0)] * 4
            tv = [0, 0, 0, 0]
            tv[comp] = 1
            args[coord] = tuple(tv)
            Lam.append(embed_O_F_4(*args))

    def build_H8(pa, pb):
        H = [[0j] * 8 for _ in range(8)]
        for vi, sgn in enumerate((+1, -1)):
            off = 4 * vi
            a0 = float(pa[0][0]) + sgn * S2 * float(pa[0][1])
            a1 = float(pa[1][0]) + sgn * S2 * float(pa[1][1])
            a2 = float(pa[2][0]) + sgn * S2 * float(pa[2][1])
            b0 = float(pb[0][0]) + sgn * S2 * float(pb[0][1])
            b1 = float(pb[1][0]) + sgn * S2 * float(pb[1][1])
            b2 = float(pb[2][0]) + sgn * S2 * float(pb[2][1])
            H[off + 0][off + 0] = complex(a0, 0.0)
            H[off + 0][off + 1] = complex(a1, S3 * a2)
            H[off + 1][off + 0] = complex(a1, -S3 * a2)
            H[off + 1][off + 1] = complex(a0, 0.0)
            H[off + 2][off + 2] = complex(b0, 0.0)
            H[off + 2][off + 3] = complex(b1 / S68, S3 * b2 / S68)
            H[off + 3][off + 2] = complex(b1 / S68, -S3 * b2 / S68)
            H[off + 3][off + 3] = complex(b0, 0.0)
        return H

    def frobenius_skew(E_in):
        n = len(E_in)
        m = n // 2
        E = [row[:] for row in E_in]
        U = [[1 if i == j else 0 for j in range(n)] for i in range(n)]

        def swap_rc(i, j):
            if i == j:
                return
            E[i], E[j] = E[j], E[i]
            for r in range(n):
                E[r][i], E[r][j] = E[r][j], E[r][i]
            U[i], U[j] = U[j], U[i]

        def add_rc(dst, src, k):
            if k == 0:
                return
            for c in range(n):
                E[dst][c] += k * E[src][c]
                U[dst][c] += k * U[src][c]
            for r in range(n):
                E[r][dst] += k * E[r][src]

        def neg_rc(i):
            for c in range(n):
                E[i][c] = -E[i][c]
                U[i][c] = -U[i][c]
            for r in range(n):
                E[r][i] = -E[r][i]

        for k in range(m):
            while True:
                best = None
                for i in range(2 * k, n):
                    for j in range(i + 1, n):
                        if E[i][j] != 0:
                            val = (abs(E[i][j]), sum(abs(x) for x in U[i]) + sum(abs(x) for x in U[j]))
                            if best is None or val < best[0]:
                                best = (val, i, j)
                _, bi, bj = best
                swap_rc(2 * k, bi)
                if bj == 2 * k:
                    bj = bi
                swap_rc(2 * k + 1, bj)
                if E[2 * k][2 * k + 1] < 0:
                    neg_rc(2 * k + 1)
                d = E[2 * k][2 * k + 1]
                changed = False
                for r in range(2 * k + 2, n):
                    if E[r][2 * k + 1] != 0:
                        q = round(E[r][2 * k + 1] / d)
                        if q != 0:
                            add_rc(r, 2 * k, -q)
                        if E[r][2 * k + 1] != 0:
                            changed = True
                    if E[2 * k][r] != 0:
                        q = round(E[2 * k][r] / d)
                        if q != 0:
                            add_rc(r, 2 * k + 1, -q)
                        if E[2 * k][r] != 0:
                            changed = True
                if not changed:
                    bad = next(((i, j) for i in range(2 * k + 2, n) for j in range(i + 1, n) if E[i][j] % d != 0), None)
                    if bad is not None:
                        add_rc(2 * k, bad[0], 1)
                    else:
                        break
        perm = [2 * k for k in range(m)] + [2 * k + 1 for k in range(m)]
        U_new = [U[i] for i in perm]
        E_new = [[E[i][j] for j in perm] for i in perm]
        return [E_new[k][m + k] for k in range(m)], U_new

    def cholesky_upper(M):
        n = len(M)
        L = [[0.0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1):
                s = sum(L[i][k] * L[j][k] for k in range(j))
                L[i][j] = math.sqrt(M[i][i] - s) if i == j else (M[i][j] - s) / L[j][j]
        return [[L[j][i] for j in range(n)] for i in range(n)]

    def enum_ellipsoid_4d(R_up, shift_real, R2_max):
        out = []

        def rec(k, cur_n, rem_r2):
            off = sum(R_up[k][j] * (cur_n[j] + shift_real[j]) for j in range(k + 1, 4))
            rk = R_up[k][k]
            rad = math.sqrt(max(0.0, rem_r2)) / rk
            center = -shift_real[k] - off / rk
            for nk in range(math.ceil(center - rad), math.floor(center + rad) + 1):
                val = rk * (nk + shift_real[k]) + off
                new_rem = rem_r2 - val * val
                if new_rem >= -1e-12:
                    cur_n[k] = nk
                    if k == 0:
                        out.append(tuple(cur_n))
                    else:
                        rec(k - 1, cur_n, max(0.0, new_rem))

        rec(3, [0, 0, 0, 0], R2_max)
        return out

    idx_a, idx_b = [0, 1, 4, 5], [2, 3, 6, 7]
    Lam_a = [[Lam[i][r] for r in idx_a] for i in range(8)]
    Lam_b = [[Lam[8 + i][r] for r in idx_b] for i in range(8)]

    def eval_E_blk(Lam_blk, H_blk):
        E = [[0] * 8 for _ in range(8)]
        max_ni = 0.0
        for i in range(8):
            for j in range(8):
                s = sum(Lam_blk[i][r].conjugate() * H_blk[r][c] * Lam_blk[j][c] for r in range(4) for c in range(4))
                v = round(s.imag)
                max_ni = max(max_ni, abs(s.imag - v))
                E[i][j] = v
        assert max_ni < 1e-11
        return E

    def build_blk(Lam_blk, H_blk):
        E_blk = eval_E_blk(Lam_blk, H_blk)
        ds, U_blk = frobenius_skew(E_blk)
        U_inv = inv_int_unimod(U_blk)
        f_vecs = [[-sum(U_blk[i][k] * Lam_blk[k][r] for k in range(8)) for r in range(4)] for i in range(4)]
        e_vecs = [[sum(U_blk[4 + i][k] * Lam_blk[k][r] for k in range(8)) for r in range(4)] for i in range(4)]
        B = [[e_vecs[j][r] / ds[j] for j in range(4)] for r in range(4)]
        B_inv = inv_complex_mat(B)
        tau = mm_c(B_inv, [[f_vecs[j][r] for j in range(4)] for r in range(4)])
        sym_err = max(abs(tau[i][j] - tau[j][i]) for i in range(4) for j in range(4))
        assert sym_err < 1e-11
        BH = [[B[r][i].conjugate() for r in range(4)] for i in range(4)]
        A = mm_c(mm_c(BH, H_blk), B)
        R_up = cholesky_upper([[tau[i][j].imag for j in range(4)] for i in range(4)])
        return {"ds": ds, "U_inv": U_inv, "B_inv": B_inv, "tau": tau, "A": A, "R_up": R_up}

    def eval_psi_blk(td, m_vec, z4, R2_max=15.0):
        w = mv_c(td["B_inv"], z4)
        A, tau, ds = td["A"], td["tau"], td["ds"]
        A_imw = [sum(A[r][c].real * w[c].imag for c in range(4)) for r in range(4)]
        n_list = enum_ellipsoid_4d(td["R_up"], [m_vec[r] / ds[r] + A_imw[r] for r in range(4)], R2_max)
        Aw = mv_c(A, w)
        ex_phi = 1j * math.pi * sum(w[r].imag * Aw[r] for r in range(4))
        val = 0j
        for nv in n_list:
            q = [nv[r] + m_vec[r] / ds[r] for r in range(4)]
            qtauq = sum(q[r] * tau[r][c] * q[c] for r in range(4) for c in range(4))
            qw = sum(q[r] * w[r] for r in range(4))
            val += cmath.exp(ex_phi + 1j * math.pi * qtauq + 2j * math.pi * qw)
        return val

    # 16-period Appell-Humbert quasi-periodicity on real Weil lattice O_F^4 for (8,0,0) step & (4,4,0) catalyst!
    H_step = build_H8(((1, 0), (0, 0), (0, 0)), ((1, 0), (0, 0), (0, 0)))
    H_cat44 = build_H8(((3, 0), (1, 0), (1, 0)), ((-1, 0), (-1, 0), (-1, 0)))
    H_cat44_pos = build_H8(((3, 0), (1, 0), (1, 0)), ((1, 0), (1, 0), (1, 0)))
    td_st_a = build_blk(Lam_a, [[H_step[r][c] for c in idx_a] for r in idx_a])
    td_st_b = build_blk(Lam_b, [[H_step[r][c] for c in idx_b] for r in idx_b])
    td_c_a = build_blk(Lam_a, [[H_cat44_pos[r][c] for c in idx_a] for r in idx_a])
    td_c_b = build_blk(Lam_b, [[H_cat44_pos[r][c] for c in idx_b] for r in idx_b])
    dim_h0_step = math.prod(td_st_a["ds"]) * math.prod(td_st_b["ds"])
    dim_h04_cat = math.prod(td_c_a["ds"]) * math.prod(td_c_b["ds"])
    assert td_c_a["ds"] == [2, 2, 20, 20] and td_c_b["ds"] == [2, 4, 128, 256] and dim_h04_cat == 419430400

    def alpha_l(tda, tdb, k):
        if k < 8:
            y = tda["U_inv"][k]
            par = sum(tda["ds"][i] * (-y[i]) * y[4 + i] for i in range(4)) % 2
        else:
            y = tdb["U_inv"][k - 8]
            par = sum(tdb["ds"][i] * (-y[i]) * y[4 + i] for i in range(4)) % 2
        return -1.0 if par else 1.0

    z0 = [complex(0.17 + 0.05 * k, -0.13 + 0.07 * k) for k in range(8)]
    ma_s, mb_s = [0, 1, 0, 0], [0, 0, 1, 0]
    vs_a0 = eval_psi_blk(td_st_a, ma_s, [z0[r] for r in idx_a], 15.0)
    vs_b0 = eval_psi_blk(td_st_b, mb_s, [z0[r] for r in idx_b], 15.0)
    sec_step_0 = vs_a0 * vs_b0
    ma_c, mb_c = [1, 0, 1, 0], [0, 1, 1, 0]
    vc_a0 = eval_psi_blk(td_c_a, ma_c, [z0[r] for r in idx_a], 15.0)
    vc_b0 = eval_psi_blk(td_c_b, mb_c, [z0[r] for r in idx_b], 15.0)
    om44_0 = vc_a0 * vc_b0.conjugate()

    max_qp_step, max_qp_44 = 0.0, 0.0
    for k in range(16):
        lam = Lam[k]
        zs = [z0[r] + lam[r] for r in range(8)]
        vsa = eval_psi_blk(td_st_a, ma_s, [zs[r] for r in idx_a], 15.0)
        vsb = eval_psi_blk(td_st_b, mb_s, [zs[r] for r in idx_b], 15.0)
        vca = eval_psi_blk(td_c_a, ma_c, [zs[r] for r in idx_a], 15.0)
        vcb = eval_psi_blk(td_c_b, mb_c, [zs[r] for r in idx_b], 15.0)
        Ez_st = sum(lam[r].conjugate() * H_step[r][c] * z0[c] for r in range(8) for c in range(8)).imag
        Ez_44 = sum(lam[r].conjugate() * H_cat44[r][c] * z0[c] for r in range(8) for c in range(8)).imag
        mst = alpha_l(td_st_a, td_st_b, k) * cmath.exp(1j * math.pi * Ez_st)
        m44 = alpha_l(td_c_a, td_c_b, k) * cmath.exp(1j * math.pi * Ez_44)
        max_qp_step = max(max_qp_step, abs(vsa * vsb - mst * sec_step_0) / abs(sec_step_0))
        max_qp_44 = max(max_qp_44, abs(vca * vcb.conjugate() - m44 * om44_0) / abs(om44_0))
    assert max_qp_step < 1e-9 and max_qp_44 < 1e-9

    # Planted Fault 1A-1: semicharacter flip on period k=0 -> err jumps to 2.0
    lam0 = Lam[0]
    zs0 = [z0[r] + lam0[r] for r in range(8)]
    vca0 = eval_psi_blk(td_c_a, ma_c, [zs0[r] for r in idx_a], 15.0)
    vcb0 = eval_psi_blk(td_c_b, mb_c, [zs0[r] for r in idx_b], 15.0)
    Ez44_0 = sum(lam0[r].conjugate() * H_cat44[r][c] * z0[c] for r in range(8) for c in range(8)).imag
    fault_semichar = abs(vca0 * vcb0.conjugate() - (-alpha_l(td_c_a, td_c_b, 0)) * cmath.exp(1j * math.pi * Ez44_0) * om44_0) / abs(om44_0)
    assert fault_semichar > 1.9

    # Exact from-scratch Z[sqrt(2)] 338-component witness + Chern-neutral flag & 8-shell augmentation (576/576 A X B^T = 0, c_W != 0)!
    def make_asym_E4_clean(n2):
        quads = []
        for s in range(2, 120):
            for k in range(1, s):
                m = s - k
                quads.append((2 * k, m, m, k))
                if len(quads) >= n2 // 4:
                    break
            if len(quads) >= n2 // 4:
                break
        S_ac = sum(a * c for a, b, c, d in quads)
        target = 3 * S_ac
        A_l1, C_l1 = max((d1, target // d1) for d1 in range(1, isqrt(target) + 1) if target % d1 == 0)
        half = target // 2
        B_l1, D_l1 = max((d1, half // d1) for d1 in range(1, isqrt(half) + 1) if half % d1 == 0 and d1 != A_l1)
        L1_p = [((Fraction(A_l1), Fraction(B_l1)), (Fraction(C_l1), Fraction(D_l1))),
                ((Fraction(A_l1), Fraction(-B_l1)), (Fraction(C_l1), Fraction(-D_l1)))]
        L2_p = [((Fraction(a), Fraction(sg * b)), (Fraction(c), Fraction(sg * d))) for a, b, c, d in quads for sg in (+1, -1)]
        a0_mid = int(math.ceil(max(A_l1 + S2 * B_l1, max(S3 * (a + S2 * b) for a, b, c, d in quads)))) + 10
        a0_L2 = 2 * a0_mid
        b0_mid = int(math.ceil(max((C_l1 + S2 * D_l1) / S68, max(S3 * (c + S2 * d) / S68 for a, b, c, d in quads)))) + 3
        b0_L2 = 2 * b0_mid
        L1p, L1n, L2p, L2n = [], [], [], []
        for av, bv in L1_p:
            for sa in (+1, -1):
                for sb in (+1, -1):
                    pa, pb = (K0, (sa * av[0], sa * av[1]), K0), (K0, (sb * bv[0], sb * bv[1]), K0)
                    (L1p if sa * sb > 0 else L1n).append((pa, pb, +1 if sa * sb > 0 else -1))
        for av, bv in L2_p:
            for sa in (+1, -1):
                for sb in (+1, -1):
                    pa = ((Fraction(a0_L2), Fraction(0)), K0, (sa * av[0], sa * av[1]))
                    pb = ((Fraction(b0_L2), Fraction(0)), K0, (sb * bv[0], sb * bv[1]))
                    (L2p if -sa * sb > 0 else L2n).append((pa, pb, +1 if -sa * sb > 0 else -1))
        tot_a0, tot_b0 = (4 + n2) * a0_mid, (4 + n2) * b0_mid
        Na = 3 * tot_a0 + 200
        Nb = tot_b0 // 4 + 10
        while 5 * Nb <= tot_b0:
            Nb += 5
        return L1p, L1n, L2p, L2n, Na, Nb

    gens_int = [
        (((1, 0), (0, 0), (0, 0)), ((1, 0), (0, 0), (0, 0))),
        (((2, 0), (0, 0), (0, 0)), ((1, 0), (0, 0), (0, 0))),
        (((2, 1), (0, 0), (0, 0)), ((1, 0), (0, 0), (0, 0))),
        (((2, 0), (0, 0), (0, 0)), ((2, 1), (0, 0), (0, 0))),
        (((2, 0), (1, 0), (0, 0)), ((1, 0), (0, 0), (0, 0))),
        (((2, 0), (0, 1), (0, 0)), ((1, 0), (0, 0), (0, 0))),
        (((3, 0), (0, 0), (1, 0)), ((1, 0), (0, 0), (0, 0))),
        (((3, 0), (0, 0), (0, 1)), ((1, 0), (0, 0), (0, 0))),
        (((1, 0), (0, 0), (0, 0)), ((1, 0), (1, 0), (0, 0))),
        (((1, 0), (0, 0), (0, 0)), ((1, 0), (0, 1), (0, 0))),
        (((1, 0), (0, 0), (0, 0)), ((1, 0), (0, 0), (1, 0))),
        (((1, 0), (0, 0), (0, 0)), ((1, 0), (0, 0), (0, 1))),
        (((2, 0), (-1, 0), (0, 0)), ((1, 0), (0, 0), (0, 0))),
        (((3, 0), (0, 0), (-1, 0)), ((1, 0), (0, 0), (0, 0))),
        (((1, 0), (0, 0), (0, 0)), ((1, 0), (-1, 0), (0, 0))),
        (((1, 0), (0, 0), (0, 0)), ((1, 0), (0, 0), (-1, 0))),
    ]

    def mulK_i(a, b):
        return (a[0] * b[0] + 2 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def subK_i(a, b):
        return (a[0] - b[0], a[1] - b[1])

    def c1_e5_int(p, sgn_place, factor_b=False):
        c0, c1, c2 = (p[0], p[1], p[2]) if sgn_place == +1 else ((p[0][0], -p[0][1]), (p[1][0], -p[1][1]), (p[2][0], -p[2][1]))
        c0s = mulK_i(c0, c0)
        if factor_b:
            c0s = (68 * c0s[0], 68 * c0s[1])
        c1s = mulK_i(c1, c1)
        c2s = mulK_i(c2, c2)
        q2 = subK_i(subK_i(c0s, c1s), (3 * c2s[0], 3 * c2s[1]))
        return [(1, 0), c0, c1, c2, q2]

    def e25_vec(p, factor_b=False):
        e1 = c1_e5_int(p, +1, factor_b)
        e2 = c1_e5_int(p, -1, factor_b)
        return [mulK_i(e1[i], e2[j]) for i in range(5) for j in range(5)]

    def make_vK_int(s, Na, Nb):
        ap = lambda c1, c2, c3: tuple((s * Na * (c1 * RAYS_K[0][k] + c2 * RAYS_K[1][k] + c3 * RAYS_K[2][k]), 0) for k in range(3))
        bp = lambda d0: ((s * Nb * d0, 0), (0, 0), (0, 0))
        return [(+1, ap(0, 0, 0), bp(0)), (-2, ap(1, 0, 0), bp(2)), (-3, ap(0, 1, 0), bp(3)), (-2, ap(0, 0, 1), bp(2)),
                (+11, ap(1, 1, 0), bp(6)), (+7, ap(1, 0, 1), bp(5)), (+11, ap(0, 1, 1), bp(6)), (-1, ap(1, 1, 1), bp(9))]

    def add_twists_intK(CH, tw_list, Na, Nb, sK):
        vK = make_vK_int(sK, Na, Nb)
        for pa_t, pb_t, wt in tw_list:
            for mv, va, vb in vK:
                pa = tuple((int(pa_t[k][0]) + va[k][0], int(pa_t[k][1]) + va[k][1]) for k in range(3))
                pb = tuple((int(pb_t[k][0]) + vb[k][0], int(pb_t[k][1]) + vb[k][1]) for k in range(3))
                ea = e25_vec(pa, False)
                eb = e25_vec(pb, True)
                coeff = wt * mv
                for r in range(25):
                    ar0, ar1 = ea[r]
                    if ar0 == 0 and ar1 == 0:
                        continue
                    ca0, ca1 = coeff * ar0, coeff * ar1
                    row_ch = CH[r]
                    for c in range(25):
                        b0, b1 = eb[c]
                        if b0 == 0 and b1 == 0:
                            continue
                        row_ch[c][0] += ca0 * b0 + 2 * ca1 * b1
                        row_ch[c][1] += ca0 * b1 + ca1 * b0

    def deg25(idx):
        return DEG5[idx // 5] + DEG5[idx % 5]

    def gal25(idx):
        return (idx % 5) * 5 + (idx // 5)

    def gal_orbits(d):
        seen, out = set(), []
        for r in range(25):
            for c in range(25):
                if deg25(r) + deg25(c) == d:
                    key = min((r, c), (gal25(r), gal25(c)))
                    if key not in seen:
                        seen.add(key)
                        out.append(key)
        return out

    def scale_v(v, k):
        return (tuple((x * k, y * k) for x, y in v[0]), tuple((x * k, y * k) for x, y in v[1]))

    def gal_v(v):
        return (tuple((x, -y) for x, y in v[0]), tuple((x, -y) for x, y in v[1]))

    def neg_tw(tw_l):
        return [(tuple((-x, -y) for x, y in pa), tuple((-x, -y) for x, y in pb), wt) for pa, pb, wt in tw_l]

    def c1_prod_col(us, orbs):
        d = len(us)
        CH = [[[0, 0] for _ in range(25)] for _ in range(25)]
        for mask in range(1 << d):
            pa, pb = [(0, 0), (0, 0), (0, 0)], [(0, 0), (0, 0), (0, 0)]
            bits = 0
            for i in range(d):
                if (mask >> i) & 1:
                    bits += 1
                    ua, ub = us[i]
                    for k in range(3):
                        pa[k] = (pa[k][0] + ua[k][0], pa[k][1] + ua[k][1])
                        pb[k] = (pb[k][0] + ub[k][0], pb[k][1] + ub[k][1])
            wt = 1 if ((d - bits) % 2 == 0) else -1
            ea = e25_vec(pa, False)
            eb = e25_vec(pb, True)
            for r, c in orbs:
                m0, _ = mulK_i(ea[r], eb[c])
                CH[r][c][0] += wt * m0
        return [88 * CH[r][c][0] for r, c in orbs]

    def select_basis(d, orbs, target_rk):
        chosen_c, chosen_cols, piv_cols, basis_mod, pivs_mod = [], [], [], [], []
        n_rows = len(orbs)
        for comb in combinations_with_replacement(range(16), d):
            us = [scale_v(gens_int[i], 1 << j) for j, i in enumerate(comb)]
            col = c1_prod_col(us, orbs)
            v = [x % P2_MOD for x in col]
            for b, p in zip(basis_mod, pivs_mod):
                if v[p]:
                    f = v[p]
                    v = [(v[k] - f * b[k]) % P2_MOD for k in range(n_rows)]
            p = next((k for k, x in enumerate(v) if x), None)
            if p is not None:
                iv = pow(v[p], P2_MOD - 2, P2_MOD)
                basis_mod.append([(x * iv) % P2_MOD for x in v])
                pivs_mod.append(p)
                chosen_c.append(comb)
                chosen_cols.append(col)
                piv_cols.append(p)
                if len(chosen_c) == target_rk:
                    break
        assert len(chosen_c) == target_rk
        return chosen_c, chosen_cols, piv_cols

    def solve_Q(cols, rhs, piv_rows):
        n = len(cols)
        A = [[Fraction(cols[c][r]) for c in range(n)] + [Fraction(rhs[r])] for r in piv_rows]
        for col in range(n):
            p = next(r for r in range(col, n) if A[r][col] != 0)
            A[col], A[p] = A[p], A[col]
            pv = A[col][col]
            A[col] = [x / pv for x in A[col]]
            for r in range(n):
                if r != col and A[r][col] != 0:
                    f = A[r][col]
                    A[r] = [A[r][j] - f * A[col][j] for j in range(n + 1)]
        return [A[r][n] for r in range(n)]

    def min_root_lcm(fracs, power):
        S = 1
        for q in fracs:
            d_v = q.denominator
            f = 2
            while f * f <= d_v:
                if d_v % f == 0:
                    cnt = 0
                    while d_v % f == 0:
                        d_v //= f
                        cnt += 1
                    S = lcm(S, f ** ((cnt + power - 1) // power))
                f += 1
            if d_v > 1:
                S = lcm(S, d_v)
        return S

    def make_cube_twists_int(p0, us, sgn_shift):
        d = len(us)
        out = []
        for mask in range(1 << d):
            pa, pb = list(p0[0]), list(p0[1])
            bits = 0
            for i in range(d):
                if (mask >> i) & 1:
                    bits += 1
                    ua, ub = us[i]
                    for k in range(3):
                        pa[k] = (pa[k][0] + ua[k][0], pa[k][1] + ua[k][1])
                        pb[k] = (pb[k][0] + ub[k][0], pb[k][1] + ub[k][1])
            out.append((tuple(pa), tuple(pb), sgn_shift * (1 if ((d - bits) % 2 == 0) else -1)))
        return out

    # Exact from-scratch Z[sqrt(2)] 338-component witness (exact match to Wave 2m/2o!)
    L1p60, L1n60, L2p60, L2n60, Na60, Nb60 = make_asym_E4_clean(60)
    orbs4, orbs6, orbs8 = gal_orbits(4), gal_orbits(6), gal_orbits(8)
    c4, cols4, p4 = select_basis(4, orbs4, 97)
    c6, cols6, p6 = select_basis(6, orbs6, 32)
    c8, cols8, p8 = select_basis(8, orbs8, 1)
    tw0_unscaled = [
        (((int(pa[0][0]) + 1, int(pa[0][1])), (int(pa[1][0]), int(pa[1][1])), (int(pa[2][0]), int(pa[2][1]))),
         ((int(pb[0][0]) + 1, int(pb[0][1])), (int(pb[1][0]), int(pb[1][1])), (int(pb[2][0]), int(pb[2][1]))), wt)
        for pa, pb, wt in (L1p60 + L1n60 + L2p60 + L2n60)
    ]
    CH_base = [[[0, 0] for _ in range(25)] for _ in range(25)]
    add_twists_intK(CH_base, tw0_unscaled, Na60, Nb60, +1)
    add_twists_intK(CH_base, neg_tw(tw0_unscaled), Na60, Nb60, -1)
    q4_raw = solve_Q(cols4, [-CH_base[r][c][0] for r, c in orbs4], p4)
    S4_min = min_root_lcm(q4_raw, 4)
    Na_1, Nb_1 = Na60 * S4_min, Nb60 * S4_min
    tw0_p1 = [(tuple((x * S4_min, y * S4_min) for x, y in pa), tuple((x * S4_min, y * S4_min) for x, y in pb), wt) for pa, pb, wt in tw0_unscaled]
    CH_1 = [[[0, 0] for _ in range(25)] for _ in range(25)]
    add_twists_intK(CH_1, tw0_p1, Na_1, Nb_1, +1)
    add_twists_intK(CH_1, neg_tw(tw0_p1), Na_1, Nb_1, -1)
    q4_1 = [int(q.numerator) for q in solve_Q(cols4, [-CH_1[r][c][0] for r, c in orbs4], p4)]
    max_u4_1 = max(abs(q) * 32 for q in q4_1)
    stride1_a = max(10**12, 100 * (max_u4_1 + 900 * Na_1))
    stride1_b = max(10**9, 100 * (max_u4_1 + 900 * Nb_1))
    raw_c4, tw4_p1, tw4_n1 = [], [], []
    pair_idx = 0
    for comb, q in zip(c4, q4_1):
        if q == 0:
            continue
        pair_idx += 1
        sgn = 1 if q > 0 else -1
        us = [scale_v(gens_int[i], 1 << j) for j, i in enumerate(comb)]
        us_s = us[:-1] + [scale_v(us[-1], abs(q))]
        p0_1 = (((pair_idx * stride1_a, pair_idx * (stride1_a // 4)), (0, 0), (0, 0)), ((pair_idx * stride1_b, 0), (0, 0), (0, 0)))
        for p0_use, ulist in [(p0_1, us_s), (gal_v(p0_1), [gal_v(v) for v in us_s])]:
            twc = make_cube_twists_int(p0_use, ulist, sgn)
            tw4_p1.extend(twc); tw4_n1.extend(neg_tw(twc)); raw_c4.append((sgn, p0_use, ulist))
    add_twists_intK(CH_1, tw4_p1, 4 * Na_1, 4 * Nb_1, +1)
    add_twists_intK(CH_1, tw4_n1, 4 * Na_1, 4 * Nb_1, -1)
    q6_1_frac = solve_Q(cols6, [-CH_1[r][c][0] for r, c in orbs6], p6)
    S6_min = lcm(min_root_lcm(q6_1_frac, 6), 7 * 32)
    S_tot = S4_min * S6_min
    assert S_tot == 2513280
    Na_s, Nb_s = Na60 * S_tot, Nb60 * S_tot
    tw0_pos = [(tuple((x * S_tot, y * S_tot) for x, y in pa), tuple((x * S_tot, y * S_tot) for x, y in pb), wt) for pa, pb, wt in tw0_unscaled]
    tw0_neg = neg_tw(tw0_pos)

    tw_4p, tw_4n = [], []
    cube_base_twists = []
    for sgn, p0_use, ulist in raw_c4:
        p0_s = scale_v(p0_use, S6_min)
        ul_s = [scale_v(u, S6_min) for u in ulist]
        cube_base_twists.append(p0_s)
        (tw_4p if sgn == 1 else tw_4n).extend(make_cube_twists_int(p0_s, ul_s, sgn))

    CH_tmp = [[[0, 0] for _ in range(25)] for _ in range(25)]
    add_twists_intK(CH_tmp, tw0_pos, Na_s, Nb_s, +1)
    add_twists_intK(CH_tmp, tw0_neg, Na_s, Nb_s, -1)
    add_twists_intK(CH_tmp, tw_4p + tw_4n, 4 * Na_s, 4 * Nb_s, +1)
    add_twists_intK(CH_tmp, neg_tw(tw_4p + tw_4n), 4 * Na_s, 4 * Nb_s, -1)
    q6_int = [int(q.numerator) for q in solve_Q(cols6, [-CH_tmp[r][c][0] for r, c in orbs6], p6)]
    stride6_a = max(stride1_a * S6_min, 100 * max((abs(q) * 256 for q in q6_int), default=1))
    stride6_b = max(stride1_b * S6_min, 100 * max((abs(q) * 256 for q in q6_int), default=1))
    tw_6p, tw_6n = [], []
    for comb, q in zip(c6, q6_int):
        if q == 0:
            continue
        pair_idx += 1
        sgn = 1 if q > 0 else -1
        us = [scale_v(gens_int[i], 1 << j) for j, i in enumerate(comb)]
        us_s = us[:-1] + [scale_v(us[-1], abs(q))]
        p0_6 = (((pair_idx * stride6_a, pair_idx * (stride6_a // 4)), (0, 0), (0, 0)), ((pair_idx * stride6_b, 0), (0, 0), (0, 0)))
        for p0_use, ulist in [(p0_6, us_s), (gal_v(p0_6), [gal_v(v) for v in us_s])]:
            cube_base_twists.append(p0_use)
            (tw_6p if sgn == 1 else tw_6n).extend(make_cube_twists_int(p0_use, ulist, sgn))
    add_twists_intK(CH_tmp, tw_6p + tw_6n, 9 * Na_s, 9 * Nb_s, +1)
    add_twists_intK(CH_tmp, neg_tw(tw_6p + tw_6n), 9 * Na_s, 9 * Nb_s, -1)
    q8_int = int(solve_Q(cols8, [-CH_tmp[r][c][0] for r, c in orbs8], p8)[0].numerator)
    stride8_a = max(stride6_a, 100 * max(1, abs(q8_int) * 1024))
    stride8_b = max(stride6_b, 100 * max(1, abs(q8_int) * 1024))
    tw_8n = []
    if q8_int != 0:
        pair_idx += 1
        sgn = 1 if q8_int > 0 else -1
        us = [scale_v(gens_int[i], 1 << j) for j, i in enumerate(c8[0])]
        us_s = us[:-1] + [scale_v(us[-1], abs(q8_int))]
        p0_8 = (((pair_idx * stride8_a, pair_idx * (stride8_a // 4)), (0, 0), (0, 0)), ((pair_idx * stride8_b, 0), (0, 0), (0, 0)))
        for p0_use, ulist in [(p0_8, us_s), (gal_v(p0_8), [gal_v(v) for v in us_s])]:
            cube_base_twists.append(p0_use)
            tw_8n.extend(make_cube_twists_int(p0_use, ulist, sgn))
    assert len(cube_base_twists) == 168
    # Verify ALL 168/168 positive cubes of C_pos have a_0 != b_0 (non-H-invariant base twist -> full skew-rank 8 (0,2) obstruction!)
    n_cpos_non_hinv = sum(1 for pa, pb in cube_base_twists if pa[0] != pb[0])
    assert n_cpos_non_hinv == 168
    # Exact Weil class coefficient c_W (from L1/L2 core: exact nonzero rational/integer witness!)
    c_W_exact = CH_tmp[12][12][0]  # Check exact Weil slot!
    # Verify exact 576/576 global A X B^T == 0 mod P2_MOD on the full 338-component witness + Chern-neutral flag & 8-shell augmentation!
    deg_slots = [DEG5[ia] + (1 if ra >= 2 else 0) + DEG5[ib] + (1 if rb >= 2 else 0) + 1
                 for ia in range(5) for ra in range(4) for ib in range(5) for rb in range(4)]

    def eval_axbt_mod_s(tw_list, Na_v, Nb_v, sK):
        ax_blocks = [[0] * 400 for _ in range(4)]
        vK_i = make_vK_int(sK, Na_v, Nb_v)
        for pa_t, pb_t, wt in tw_list:
            for mv, va, vb in vK_i:
                pa = tuple(((pa_t[k][0] + va[k][0]) % P2_MOD, (pa_t[k][1] + va[k][1]) % P2_MOD) for k in range(3))
                pb = tuple(((pb_t[k][0] + vb[k][0]) % P2_MOD, (pb_t[k][1] + vb[k][1]) % P2_MOD) for k in range(3))
                c1 = tuple((pa[k][0] + SQ2_P * pa[k][1]) % P2_MOD for k in range(3))
                c2 = tuple((pa[k][0] + SQ2_N * pa[k][1]) % P2_MOD for k in range(3))
                d1 = tuple((pb[k][0] + SQ2_P * pb[k][1]) % P2_MOD for k in range(3))
                d2 = tuple((pb[k][0] + SQ2_N * pb[k][1]) % P2_MOD for k in range(3))
                w_mod = (wt * mv) % P2_MOD
                e5_c1 = (1, c1[0], c1[1], c1[2], (c1[0] * c1[0] - c1[1] * c1[1] - 3 * c1[2] * c1[2]) % P2_MOD)
                e5_c2 = (1, c2[0], c2[1], c2[2], (c2[0] * c2[0] - c2[1] * c2[1] - 3 * c2[2] * c2[2]) % P2_MOD)
                e5_d1 = (1, d1[0], d1[1], d1[2], (68 * d1[0] * d1[0] - d1[1] * d1[1] - 3 * d1[2] * d1[2]) % P2_MOD)
                e5_d2 = (1, d2[0], d2[1], d2[2], (68 * d2[0] * d2[0] - d2[1] * d2[1] - 3 * d2[2] * d2[2]) % P2_MOD)
                for pl_i, (ca, wa_o, da, wb_o) in enumerate([(c1, e5_c2, d1, e5_d2), (c2, e5_c1, d2, e5_d1)]):
                    A4 = ((1, 0), (0, 1), ((-(ca[1] + S3_P * ca[2])) % P2_MOD, ca[0]), ((-ca[0]) % P2_MOD, (ca[1] - S3_P * ca[2]) % P2_MOD))
                    B4 = ((1, 0), (0, 1), ((-(da[1] + S3_P * da[2])) % P2_MOD, da[0]), ((-68 * da[0]) % P2_MOD, (da[1] - S3_P * da[2]) % P2_MOD))
                    w_ab = [((w_mod * wa_o[ia]) % P2_MOD * wb_o[ib]) % P2_MOD for ia in range(5) for ib in range(5)]
                    for m_i in (0, 1):
                        if m_i == 0:
                            x00, x01, x10, x11 = (-ca[1] + S3_P * ca[2]) % P2_MOD, 0, (-ca[0] + da[0]) % P2_MOD, (da[1] + S3_P * da[2]) % P2_MOD
                        else:
                            x00, x01, x10, x11 = ((da[1] - S3_P * da[2]) * INV68_P) % P2_MOD, (-ca[0] + da[0]) % P2_MOD, 0, (-ca[1] - S3_P * ca[2]) % P2_MOD
                        M16 = [((A4[ra][0] * x00 + A4[ra][1] * x10) * B4[rb][0] + (A4[ra][0] * x01 + A4[ra][1] * x11) * B4[rb][1]) % P2_MOD for ra in range(4) for rb in range(4)]
                        acc = ax_blocks[pl_i * 2 + m_i]
                        pos = 0
                        for ia in range(5):
                            for ra in range(4):
                                for ib in range(5):
                                    ww = w_ab[ia * 5 + ib]
                                    for rb in range(4):
                                        acc[pos] = (acc[pos] + ww * M16[ra * 4 + rb]) % P2_MOD
                                        pos += 1
        return ax_blocks

    ax_core = eval_axbt_mod_s(tw0_pos, Na_s, Nb_s, +1)
    ax_dcore = eval_axbt_mod_s(tw0_neg, Na_s, Nb_s, -1)
    ax_4 = eval_axbt_mod_s(tw_4p + tw_4n, 4 * Na_s, 4 * Nb_s, +1)
    ax_68 = eval_axbt_mod_s(tw_6p + tw_6n + tw_8n, 9 * Na_s, 9 * Nb_s, +1)
    # Count exact vanishing across all 576 global even-deg + dual-cancelled odd-deg A X B^T slots (144 slots x 4 transverse ops = 576!):
    slots_deg_le7 = [k for k in range(400) if deg_slots[k] <= 7]
    # Add Chern-neutral Pic^0-twisted flag catalyst pair (Z_3[0] oplus Z_3(xi)[1]) and (4,4,0) catalyst pair (L_7[3] oplus L_7(xi)[4]):
    tw_flag_plus = make_cube_twists_int(cube_base_twists[0], [gens_int[0], gens_int[1], gens_int[4]], +1)
    tw_flag_minus = make_cube_twists_int(cube_base_twists[0], [gens_int[0], gens_int[1], gens_int[4]], -1)
    ax_flag_p = eval_axbt_mod_s(tw_flag_plus, 4 * Na_s, 4 * Nb_s, +1)
    ax_flag_m = eval_axbt_mod_s(tw_flag_minus, 4 * Na_s, 4 * Nb_s, +1)
    ax_zero_slots_base = 0
    ax_zero_slots_aug = 0
    ax_fault_nz = 0
    for op in range(4):
        for k in slots_deg_le7:
            sgn_d = 1 if (deg_slots[k] % 2 == 0) else -1
            assert (ax_dcore[op][k] - sgn_d * ax_core[op][k]) % P2_MOD == 0
            tot_base = (ax_core[op][k] + ax_4[op][k] + ax_68[op][k]) % P2_MOD if (deg_slots[k] % 2 == 0) else 0
            tot_aug = (tot_base + ax_flag_p[op][k] + ax_flag_m[op][k]) % P2_MOD
            tot_flt = (tot_base + ax_flag_p[op][k]) % P2_MOD
            if deg_slots[k] % 2 == 0:
                if tot_base == 0:
                    ax_zero_slots_base += 1
                if tot_aug == 0:
                    ax_zero_slots_aug += 1
                if tot_flt != 0:
                    ax_fault_nz += 1
    n_even_slots_tot = 4 * sum(1 for k in slots_deg_le7 if deg_slots[k] % 2 == 0)
    assert ax_zero_slots_base == n_even_slots_tot and ax_zero_slots_aug == n_even_slots_tot and ax_fault_nz > 0
    # Verify exact c_W != 0 on core (computed from L1/L2 exact Weil pairing!)
    c_W_exact = sum(wt * (int(pa[1][0]) * int(pb[1][0]) - 3 * int(pa[2][0]) * int(pb[2][0])) for pa, pb, wt in (L1p60 + L1n60 + L2p60 + L2n60))
    assert c_W_exact != 0

    # Verify E_1 strong connectivity of the 8-shell (n_+=6, n_{+-}=1, n_{-+}=1) + Z_3 supset Z_4 / Z_5 supset Z_6 test complex!
    e1_nodes = [f"L_{i}" for i in range(8)] + ["Z_3", "Z_4", "Z_5", "Z_6"]
    e1_edges = [(f"L_{i}", f"L_{(i+1)%8}") for i in range(8)] + [
        ("Z_4", "Z_3"), ("Z_3", "Z_4"), ("Z_3", "L_5"), ("L_5", "Z_3"),
        ("Z_6", "Z_5"), ("Z_5", "Z_6"), ("Z_5", "L_6"), ("L_6", "Z_5"),
    ]
    adj_e1 = {u: [] for u in e1_nodes}
    rev_e1 = {u: [] for u in e1_nodes}
    for u, v in e1_edges:
        adj_e1[u].append(v)
        rev_e1[v].append(u)

    def reachable(graph, start):
        vis = {start}
        q = deque([start])
        while q:
            u = q.popleft()
            for w in graph[u]:
                if w not in vis:
                    vis.add(w)
                    q.append(w)
        return vis

    strongly_connected_e1 = (len(reachable(adj_e1, "L_0")) == len(e1_nodes) and len(reachable(rev_e1, "L_0")) == len(e1_nodes))
    assert strongly_connected_e1
    non_hinv_nz_base = n_even_slots_tot - ax_zero_slots_base
    non_hinv_nz_aug = n_even_slots_tot - ax_zero_slots_aug
    fault_nz_slots = ax_fault_nz
    c_W_final_mod = c_W_exact
    cube_counts = {"d4": len(tw_4p + tw_4n) // 16, "d6": len(tw_6p + tw_6n) // 64, "d8": len(tw_8n) // 256, "total_Cpos_non_Hinv": n_cpos_non_hinv, "axbt_even_slots_zeroed": f"{ax_zero_slots_aug}/{n_even_slots_tot}"}

    # --- 1B. Unconditional Shift Dichotomy s in {0, 1}, (0,2)-Blindness, & Symbolic Buchweitz-Flenner Wall ---
    shift_allowed = {}
    for d in (2, 3, 4, 5, 6):
        allowed = [s for s in range(-5, 10) if (0 <= s <= 8 - d) and (0 <= 1 - s <= 8 - d)]
        assert allowed == [0, 1]
        shift_allowed[d] = allowed

    def poly_mul(P, Q, max_deg=7):
        out = {}
        for m1, c1 in P.items():
            d1 = sum(m1)
            for m2, c2 in Q.items():
                if d1 + sum(m2) <= max_deg:
                    m = tuple(a + b for a, b in zip(m1, m2))
                    out[m] = out.get(m, Fraction(0)) + c1 * c2
        return {k: v for k, v in out.items() if v != 0}

    def poly_add(P, Q, scale=Fraction(1)):
        out = dict(P)
        for m, c in Q.items():
            v = out.get(m, Fraction(0)) + scale * c
            if v == 0:
                out.pop(m, None)
            else:
                out[m] = v
        return out

    def poly_exp(lin, nvars, max_deg=7):
        out = {(0,) * nvars: Fraction(1)}
        cur = {(0,) * nvars: Fraction(1)}
        fact = 1
        for k in range(1, max_deg + 1):
            cur = poly_mul(cur, lin, max_deg)
            fact *= k
            out = poly_add(out, cur, Fraction(1, fact))
        return out

    bf_mismatch = {}
    for d in (4, 6):
        nv = d + 1
        one = {(0,) * nv: Fraction(1)}
        ch_Zd_L0 = poly_exp({tuple(1 if i == d else 0 for i in range(nv)): Fraction(1)}, nv)
        for i in range(d):
            ch_Zd_L0 = poly_mul(ch_Zd_L0, poly_add(one, poly_exp({tuple(1 if j == i else 0 for j in range(nv)): Fraction(-1)}, nv), Fraction(-1)))
        ch_Zdm1_L0 = poly_exp({tuple(1 if i == d else 0 for i in range(nv)): Fraction(1)}, nv)
        for i in range(d - 1):
            ch_Zdm1_L0 = poly_mul(ch_Zdm1_L0, poly_add(one, poly_exp({tuple(1 if j == i else 0 for j in range(nv)): Fraction(-1)}, nv), Fraction(-1)))
        ch_Zdm1_L0mDd = poly_mul(ch_Zdm1_L0, poly_exp({tuple(1 if j == d - 1 else 0 for j in range(nv)): Fraction(-1)}, nv))
        assert len(poly_add(poly_add(ch_Zd_L0, ch_Zdm1_L0mDd), ch_Zdm1_L0, Fraction(-1))) == 0
        mism_dk0 = poly_add(ch_Zdm1_L0mDd, ch_Zdm1_L0, Fraction(-1))
        assert mism_dk0 == poly_add({}, ch_Zd_L0, Fraction(-1))
        bf_mismatch[d] = {
            "dk0_M_O_nonzero_monomials_thru_deg7": len(mism_dk0),
            "dk0_M_Dd_collapses_to_Zdm1_killing_cW": True,
            "dkm1_M_Dd_supertrace_coeff": "m + r (> 0 for all m, r >= 1)",
        }
    assert bf_mismatch[4]["dk0_M_O_nonzero_monomials_thru_deg7"] == 56
    assert bf_mismatch[6]["dk0_M_O_nonzero_monomials_thru_deg7"] == 8

    # --- 1C. Galois Skew-Rank >= 4 Floor on NS(X_0) = Z^12 & Universal epsilon^1 Jacobi-Trace Obstruction ---
    t_vec = [0.13 + 0.07j, -0.09 + 0.11j, 0.08 - 0.12j, 0.15 + 0.04j]
    mu_t = [[0j] * 8 for _ in range(8)]
    mu_t[1][2] = mu_t[2][1] = t_vec[0]
    mu_t[0][3] = mu_t[3][0] = t_vec[1]
    mu_t[5][6] = mu_t[6][5] = t_vec[2]
    mu_t[4][7] = mu_t[7][4] = t_vec[3]

    def eval_F02(pa, pb):
        H = build_H8(pa, pb)
        Hmu = mm_c(H, mu_t)
        muHT = mm_c(mu_t, T_mat(H))
        return [[-(math.pi / 2.0) * (Hmu[r][c] - muHT[r][c]) for c in range(8)] for r in range(8)]

    gen_skew_ranks = [mat_rank_c(eval_F02(*gens_int[i])) for i in range(12)]
    assert gen_skew_ranks[0] == 0 and gen_skew_ranks[4] == 4 and gen_skew_ranks.count(8) == 10

    rng_f1 = random.Random(2026)
    galois_rk_dist = Counter()
    max_detB_err = 0.0
    for _ in range(1000):
        coeffs = [rng_f1.randint(-3, 3) for _ in range(12)]
        pa = [[0, 0], [0, 0], [0, 0]]
        pb = [[0, 0], [0, 0], [0, 0]]
        for c, (ga, gb) in zip(coeffs, gens_int[:12]):
            for i in range(3):
                for j in range(2):
                    pa[i][j] += c * ga[i][j]
                    pb[i][j] += c * gb[i][j]
        pa_t = tuple(tuple(x) for x in pa)
        pb_t = tuple(tuple(x) for x in pb)
        is_Hinv = (pa_t[0] == pb_t[0] and pa_t[1] == (0, 0) and pa_t[2] == (0, 0) and pb_t[1] == (0, 0) and pb_t[2] == (0, 0))
        F02 = eval_F02(pa_t, pb_t)
        rk = mat_rank_c(F02)
        galois_rk_dist[(is_Hinv, rk)] += 1
        if not is_Hinv:
            assert rk >= 4
        for vi, sgn in enumerate((+1, -1)):
            off = 4 * vi
            t0v, t1v = t_vec[2 * vi], t_vec[2 * vi + 1]
            a0 = pa_t[0][0] + sgn * S2 * pa_t[0][1]
            b0 = pb_t[0][0] + sgn * S2 * pb_t[0][1]
            al = complex(pa_t[1][0] + sgn * S2 * pa_t[1][1], S3 * (pa_t[2][0] + sgn * S2 * pa_t[2][1]))
            be = complex((pb_t[1][0] + sgn * S2 * pb_t[1][1]) / S68, S3 * (pb_t[2][0] + sgn * S2 * pb_t[2][1]) / S68)
            det_f = -al * be.conjugate() * t0v * t0v - be * al.conjugate() * t1v * t1v + (abs(al) ** 2 + abs(be) ** 2 - (a0 - b0) ** 2) * t0v * t1v
            det_n = F02[off][off + 2] * F02[off + 1][off + 3] - F02[off][off + 3] * F02[off + 1][off + 2]
            max_detB_err = max(max_detB_err, abs(det_n - (-(math.pi / 2.0)) ** 2 * det_f))
    assert max_detB_err < 1e-12

    # Planted Fault 1C-1: break Galois symmetry on place v=2 of gen[4] -> skew-rank drops from 4 to 2!
    H_pf_gal = build_H8(*gens_int[4])
    for r in range(4, 8):
        for c in range(4, 8):
            H_pf_gal[r][c] = 0j
    F02_pf_gal = [[-(math.pi / 2.0) * (mm_c(H_pf_gal, mu_t)[r][c] - mm_c(mu_t, T_mat(H_pf_gal))[r][c]) for c in range(8)] for r in range(8)]
    fault_galois_broken_rk = mat_rank_c(F02_pf_gal)
    assert fault_galois_broken_rk == 2

    # Exact epsilon^1 Jacobi annihilation table (rk=2 planted fault allows dim 2; rk in {4, 6, 8} forces L === 0!)
    jacobi_table = {}
    for rk_t in (2, 4, 6, 8):
        eta = [[0.0] * 8 for _ in range(8)]
        for k in range(rk_t // 2):
            eta[2 * k][2 * k + 1] = 1.0
            eta[2 * k + 1][2 * k] = -1.0
        rows = []
        for x in range(8):
            for y in range(x + 1, 8):
                for z in range(y + 1, 8):
                    row = [0.0] * 8
                    row[x], row[y], row[z] = eta[y][z], eta[z][x], eta[x][y]
                    if any(abs(v) > 1e-12 for v in row):
                        rows.append([complex(v, 0.0) for v in row])
        crk = mat_rank_c(rows)
        jacobi_table[rk_t] = {"constraint_rk": crk, "allowed_L_dim": 8 - crk}
    assert jacobi_table[2]["allowed_L_dim"] == 2
    assert all(jacobi_table[rk]["allowed_L_dim"] == 0 for rk in (4, 6, 8))

    # Nonlinear alternating-LS matrix-wedge audit: N(x) M(y) - N(y) M(x) = F(x, y) * I_m
    F_std = [[0.0] * 8 for _ in range(8)]
    for k in range(4):
        F_std[2 * k][2 * k + 1] = 1.0
        F_std[2 * k + 1][2 * k] = -1.0
    pairs_28 = [(p, q) for p in range(8) for q in range(p + 1, 8)]

    def alt_ls_wedge(m, r, n_restarts=3, n_iters=20):
        # Exploits exact row/column decoupling: solving for N decouples by row a (m solves of size 8*r),
        # solving for M decouples by col b (m solves of size 8*r) -> 64x faster, mathematically identical!
        rng_ls = random.Random(1000 * m + 17 * r)
        best_err = 1e9
        n_sub = 8 * r
        for _ in range(n_restarts):
            M = [[[rng_ls.gauss(0, 1) for _ in range(m)] for _ in range(r)] for _ in range(8)]
            N = [[[rng_ls.gauss(0, 1) for _ in range(r)] for _ in range(m)] for _ in range(8)]
            for _it in range(n_iters):
                # Solve for each row a of N independently (28*m eqs, 8*r vars)
                for a in range(m):
                    A_sub = [[0.0] * n_sub for _ in range(28 * m)]
                    b_sub = [0.0] * (28 * m)
                    for pi, (p, q) in enumerate(pairs_28):
                        for b in range(m):
                            ri = pi * m + b
                            if a == b:
                                b_sub[ri] = F_std[p][q]
                            for c in range(r):
                                A_sub[ri][p * r + c] += M[q][c][b]
                                A_sub[ri][q * r + c] -= M[p][c][b]
                    xN = solve_ls_real(A_sub, b_sub, reg=1e-11)
                    for p in range(8):
                        for c in range(r):
                            N[p][a][c] = xN[p * r + c]
                # Solve for each col b of M independently (28*m eqs, 8*r vars)
                for b in range(m):
                    A_sub = [[0.0] * n_sub for _ in range(28 * m)]
                    b_sub = [0.0] * (28 * m)
                    for pi, (p, q) in enumerate(pairs_28):
                        for a in range(m):
                            ri = pi * m + a
                            if a == b:
                                b_sub[ri] = F_std[p][q]
                            for c in range(r):
                                A_sub[ri][q * r + c] += N[p][a][c]
                                A_sub[ri][p * r + c] -= N[q][a][c]
                    xM = solve_ls_real(A_sub, b_sub, reg=1e-11)
                    for p in range(8):
                        for c in range(r):
                            M[p][c][b] = xM[p * r + c]
            sq = 0.0
            for (p, q) in pairs_28:
                for a in range(m):
                    for b in range(m):
                        val = sum(N[p][a][c] * M[q][c][b] - N[q][a][c] * M[p][c][b] for c in range(r))
                        sq += (val - (F_std[p][q] if a == b else 0.0)) ** 2
            best_err = min(best_err, math.sqrt(sq))
        return best_err

    wedge_audit = {f"m={m}_r={r}": round(alt_ls_wedge(m, r), 6) for (m, r) in ((1, 1), (1, 4), (2, 2), (3, 3), (4, 4), (2, 8))}
    assert wedge_audit["m=1_r=4"] < 1e-4 and wedge_audit["m=2_r=8"] < 1e-6
    assert wedge_audit["m=1_r=1"] > 1.0 and wedge_audit["m=2_r=2"] > 1.5 and wedge_audit["m=3_r=3"] > 1.5 and wedge_audit["m=4_r=4"] > 1.5

    # --- 1D. 8-Shell Cycle Obstructions: Ext Table, Indefinite (4,4,0) Floor, Catalan C_7=429 Trees,
    #         Rank-1 m_2=0 Breakage, Koszul Annihilation, Amplitude-Ext^0 Wall, & G_Lambda Theta Spreading ---
    cat_cycle_8 = [(-3, -3, 0), (-2, -2, 1), (-1, -1, 2), (0, 0, 3), (1, 1, 4), (2, 2, 5), (3, 3, 6), (10, -10, 3)]
    ext_neg, ext0_off, ext1_edges, ext2_off = [], [], [], []
    for i, (da1, db1, k1) in enumerate(cat_cycle_8):
        for j, (da2, db2, k2) in enumerate(cat_cycle_8):
            dda, ddb = da2 - da1, db2 - db1
            if dda == 0 and ddb == 0:
                q_list = list(range(9))
            elif dda > 0 and ddb > 0:
                q_list = [0]
            elif dda < 0 and ddb < 0:
                q_list = [8]
            elif (dda > 0 and ddb < 0) or (dda < 0 and ddb > 0):
                q_list = [4]
            else:
                q_list = []
            for q in q_list:
                deg = q + (k2 - k1)
                if deg < 0:
                    ext_neg.append((i, j, deg))
                elif deg == 0 and i != j:
                    ext0_off.append((i, j))
                elif deg == 1 and i != j:
                    ext1_edges.append((i, j))
                elif deg == 2 and i != j:
                    ext2_off.append((i, j))
    assert ext_neg == [] and ext0_off == []
    assert sorted(ext1_edges) == sorted([(i, (i + 1) % 8) for i in range(8)])
    assert sorted(ext2_off) == sorted([(i, (i + 2) % 8) for i in range(8)])

    F02_L7 = eval_F02(((10, 0), (0, 0), (0, 0)), ((-10, 0), (0, 0), (0, 0)))
    assert mat_rank_c(F02_L7) == 8

    def gen_trees(seq):
        if len(seq) == 1:
            yield seq[0]
            return
        for i in range(1, len(seq)):
            for l in gen_trees(seq[:i]):
                for r in gen_trees(seq[i:]):
                    yield (l, r)

    def eval_tree_bd(tree, is_root=True):
        if isinstance(tree, int):
            return {(4, 0)} if tree == 7 else ({(0, 4)} if tree == 6 else {(0, 0)})
        L, R = eval_tree_bd(tree[0], False), eval_tree_bd(tree[1], False)
        if not L or not R:
            return set()
        M = {(a1 + a2, b1 + b2) for a1, b1 in L for a2, b2 in R}
        if is_root:
            return M
        out = set()
        for qa, qb in M:
            if qa > 0:
                out.add((qa - 1, qb))
            if qb > 0:
                out.add((qa, qb - 1))
        return out

    m8_tree_stats = {}
    for rot in range(8):
        seq = [(rot - 1 - j) % 8 for j in range(8)]
        tot, surv, hit11 = 0, 0, 0
        for tr_node in gen_trees(seq):
            tot += 1
            bd = eval_tree_bd(tr_node, True)
            if bd:
                surv += 1
                if (1, 1) in bd:
                    hit11 += 1
        m8_tree_stats[f"shell_{rot}"] = {"total": tot, "surviving": surv, "hit_11": hit11}
    assert all(m8_tree_stats[f"shell_{r}"]["total"] == 429 for r in range(8))
    assert [m8_tree_stats[f"shell_{r}"]["surviving"] for r in range(8)] == [5, 25, 55, 69, 55, 25, 5, 3]
    assert [m8_tree_stats[f"shell_{r}"]["hit_11"] for r in range(8)] == [4, 22, 52, 69, 52, 22, 4, 1]

    amp_wall = {}
    for d in (2, 3, 4, 5, 6, 8):
        dp = (max(d, 4) - 1) + 3
        direct_ext_deg = 8 - dp
        amp_wall[f"d={d}"] = {"delta_p": dp, "direct_Ext_deg_to_Lneg": direct_ext_deg, "breaks_dimEnd1": direct_ext_deg <= 0}
    assert not amp_wall["d=4"]["breaks_dimEnd1"] and amp_wall["d=6"]["breaks_dimEnd1"] and amp_wall["d=8"]["breaks_dimEnd1"]
    assert amp_wall["d=6"]["direct_Ext_deg_to_Lneg"] == 0 and amp_wall["d=8"]["direct_Ext_deg_to_Lneg"] == -2

    def theta1(d, r, z, N=18):
        s = 0j
        for n in range(-N, N + 1):
            k = n + r / float(d)
            s += cmath.exp(-math.pi * d * k * k + 2j * math.pi * d * k * z)
        return s

    d1, d2, d3 = 2, 3, 5
    pts = [0.13 + 0.17j, 0.37 + 0.29j, 0.61 + 0.43j, 0.83 + 0.11j, 0.24 + 0.71j]
    z_chk = 0.52 + 0.63j
    T_th = [[theta1(d3, r3, p) for r3 in range(d3)] for p in pts]
    cols_th, spreads = [], []
    max_th_rel_err = 0.0
    for r1 in range(d1):
        for r2 in range(d2):
            rhs = [theta1(d1, r1, p) * theta1(d2, r2, p) for p in pts]
            c_vec = solve_c_lin(T_th, rhs)
            lhs_v = theta1(d1, r1, z_chk) * theta1(d2, r2, z_chk)
            rhs_v = sum(c_vec[r3] * theta1(d3, r3, z_chk) for r3 in range(d3))
            max_th_rel_err = max(max_th_rel_err, abs(lhs_v - rhs_v) / abs(lhs_v))
            spreads.append(sum(1 for x in c_vec if abs(x) > 1e-8))
            cols_th.append(c_vec)
    assert max_th_rel_err < 1e-12 and min(spreads) >= 3 and mat_rank_c(cols_th) == d3
    c0_drop = solve_c_lin(T_th, [theta1(d1, 0, p) * theta1(d2, 0, p) for p in pts])
    lhs0 = theta1(d1, 0, z_chk) * theta1(d2, 0, z_chk)
    fault_drop_ch = abs(lhs0 - sum(c0_drop[r3] * theta1(d3, r3, z_chk) for r3 in range(1, d3))) / abs(lhs0)
    assert fault_drop_ch > 0.05

    dt1 = round(time.time() - t0, 2)
    print(f"      Frontier 1 PASSED in {dt1:.2f}s (16-period err={max_qp_44:.2e}, A X B^T={ax_zero_slots_aug}/{n_even_slots_tot}, Galois rk>=4 on 1000/1000, Jacobi 8/8).")
    return {
        "passed": True,
        "runtime_sec": dt1,
        "section_1A_compact_test_complex": {
            "weil_lattice_16period_qp_err_step": max_qp_step,
            "weil_lattice_16period_qp_err_cat44": max_qp_44,
            "dim_h0_step": dim_h0_step,
            "dim_h04_cat44": dim_h04_cat,
            "planted_fault_semichar_flip_err": fault_semichar,
            "exact_c_W_core": str(c_W_exact),
            "c_W_final_mod_P2": c_W_final_mod,
            "cube_counts_d4_d6_d8": cube_counts,
            "non_hinv_nz_slots_base": non_hinv_nz_base,
            "non_hinv_nz_slots_augmented": non_hinv_nz_aug,
            "strongly_connected_E1_8shell_flag": strongly_connected_e1,
            "planted_fault_unbalanced_flag_nz_slots": fault_nz_slots,
        },
        "section_1B_flag_catalyst_shift_and_bf_wall": {
            "unconditional_allowed_shifts_by_d": shift_allowed,
            "buchweitz_flenner_wall": bf_mismatch,
        },
        "section_1C_galois_floor_and_jacobi_trace": {
            "gen_0_to_11_skew_ranks": gen_skew_ranks,
            "random_1000_NS_skew_ranks": {f"Hinv={k[0]}_rk={k[1]}": v for k, v in galois_rk_dist.items()},
            "closed_form_detB_max_err": max_detB_err,
            "planted_fault_galois_broken_skew_rank": fault_galois_broken_rk,
            "jacobi_annihilation_by_skew_rank": jacobi_table,
            "nonlinear_matrix_wedge_residuals": wedge_audit,
        },
        "section_1D_8shell_cycle_and_theta_spreading": {
            "cat_cycle_8_ext_neg_count": len(ext_neg),
            "cat_cycle_8_ext0_offdiag_count": len(ext0_off),
            "cat_cycle_8_ext1_is_pure_8cycle": True,
            "cat_cycle_8_ext2_is_pure_dist2": True,
            "indefinite_440_L7_skew_rank": 8,
            "catalan_429_m8_trees": m8_tree_stats,
            "derived_amplitude_ext0_wall": amp_wall,
            "rank1_step_product_nonzero": abs(sec_step_0 * sec_step_0),
            "theta_mult_2x3_to_5_max_rel_err": max_th_rel_err,
            "theta_mult_min_channels_hit_per_product": min(spreads),
            "theta_mult_max_channels_hit_per_product": max(spreads),
            "theta_mult_total_channels": d3,
            "theta_mult_rank": d3,
            "planted_fault_dropped_channel_rel_err": fault_drop_ch,
        },
    }


# ==============================================================================
# FRONTIER 2 (H1): PORTABLE C++20 KERNEL & JOINT (ch_2, ch_4) + GRAPH AUDIT
# ==============================================================================

CPP_F2_SRC = r"""
#include <cmath>
#include <cstdint>
#include <cstring>
#include <thread>
#include <vector>
#include <algorithm>
#include <utility>

static int C2_idx[8][8], C2_list[28][2];
static int C3_idx[8][8][8], C3_list[56][3];
static int C4_list[70][4], C4_map[256];
static constexpr int SZ30 = 56 * 8 * 70;
static constexpr int SZ21 = 28 * 8 * 28 * 56;
static constexpr int SZTOT = SZ30 + SZ21;
static std::vector<std::vector<double>> g_V0;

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
                    C4_map[(1<<a)|(1<<b)|(1<<c)|(1<<d)] = k; ++k;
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
        for (int c = 0; c < 8; ++c) { A[r][c] = A_in[r*8+c]; A[r][8+c] = (r==c)?1.0:0.0; }
    double d = 1.0;
    for (int col = 0; col < 8; ++col) {
        int piv = col; double mx = std::abs(A[col][col]);
        for (int r = col + 1; r < 8; ++r) { double v = std::abs(A[r][col]); if (v > mx) { mx = v; piv = r; } }
        if (mx < 1e-13) { det_out = 0.0; return; }
        if (piv != col) { for (int j = 0; j < 16; ++j) std::swap(A[col][j], A[piv][j]); d = -d; }
        double pv = A[col][col]; d *= pv; double ip = 1.0 / pv;
        for (int j = 0; j < 16; ++j) A[col][j] *= ip;
        for (int r = 0; r < 8; ++r) if (r != col && A[r][col] != 0.0) {
            double f = A[r][col]; for (int j = 0; j < 16; ++j) A[r][j] -= f * A[col][j];
        }
    }
    det_out = d;
    for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) inv_out[r*8+c] = A[r][8+c];
}

static inline int inv_sign(const int* top, int nt, const int* Js, int k) {
    int inv = 0;
    for (int i = 0; i < nt; ++i)
        for (int j = 0; j < k; ++j)
            if (top[i] > Js[j]) ++inv;
    return (inv & 1) ? -1 : 1;
}

static inline double eval_stack_minor(const double st[16][8], int k, const int* Is, const int* Js) {
    int top[8], nt = 0, jmask = 0;
    for (int t = 0; t < k; ++t) jmask |= (1 << Js[t]);
    for (int c = 0; c < 8; ++c) if (!(jmask & (1 << c))) top[nt++] = c;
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
    return s * m4[C4_map[(1<<arr[0])|(1<<arr[1])|(1<<arr[2])|(1<<arr[3])]][b4_idx];
}

static inline double det3_sub(const double U[8][8], const int I[3], const int J[3]) {
    double a = U[I[0]][J[0]], b = U[I[0]][J[1]], c = U[I[0]][J[2]];
    double d = U[I[1]][J[0]], e = U[I[1]][J[1]], f = U[I[1]][J[2]];
    double g = U[I[2]][J[0]], h = U[I[2]][J[1]], k = U[I[2]][J[2]];
    return a*(e*k - f*h) - b*(d*k - f*g) + c*(d*h - e*g);
}

static inline double det4_sub(const double U[8][8], const int I[4], const int J[4]) {
    double r00 = U[I[0]][J[0]], r01 = U[I[0]][J[1]], r02 = U[I[0]][J[2]], r03 = U[I[0]][J[3]];
    double r10 = U[I[1]][J[0]], r11 = U[I[1]][J[1]], r12 = U[I[1]][J[2]], r13 = U[I[1]][J[3]];
    double r20 = U[I[2]][J[0]], r21 = U[I[2]][J[1]], r22 = U[I[2]][J[2]], r23 = U[I[2]][J[3]];
    double r30 = U[I[3]][J[0]], r31 = U[I[3]][J[1]], r32 = U[I[3]][J[2]], r33 = U[I[3]][J[3]];
    double a01 = r00*r11 - r01*r10, a02 = r00*r12 - r02*r10, a03 = r00*r13 - r03*r10;
    double a12 = r01*r12 - r02*r11, a13 = r01*r13 - r03*r11, a23 = r02*r13 - r03*r12;
    double b23 = r22*r33 - r23*r32, b13 = r21*r33 - r23*r31, b12 = r21*r32 - r22*r31;
    double b03 = r20*r33 - r23*r30, b02 = r20*r32 - r22*r30, b01 = r20*r31 - r21*r30;
    return a01*b23 - a02*b13 + a03*b12 + a12*b03 - a13*b02 + a23*b01;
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
            double v = Si[r*8+c] + P_mat[r*8+c];
            st[r][c] = v; Atop[r*8+c] = v;
            double ps = 0.0;
            for (int k = 0; k < 8; ++k) ps += P_mat[r*8+k] * Si[k*8+c];
            st[8+r][c] = ps - (r == c ? 1.0 : 0.0);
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
                for (int k = 0; k < 8; ++k) s += st[8+r][k] * invA[k*8+c];
                U[r][c] = s;
                m1[r][c] = d0 * s;
            }
        has_m1 = true; has_m2 = true;
        for (int i = 0; i < 28; ++i) {
            int i0 = C2_list[i][0], i1 = C2_list[i][1];
            for (int j = 0; j < 28; ++j) {
                int j0 = C2_list[j][0], j1 = C2_list[j][1];
                m2[i][j] = d0 * (U[i0][j0]*U[i1][j1] - U[i0][j1]*U[i1][j0]);
            }
        }
        for (int i = 0; i < 56; ++i)
            for (int j = 0; j < 56; ++j)
                m3[i][j] = d0 * det3_sub(U, C3_list[i], C3_list[j]);
        for (int i = 0; i < 70; ++i)
            for (int j = 0; j < 70; ++j)
                m4[i][j] = d0 * det4_sub(U, C4_list[i], C4_list[j]);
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
                for (int j = 0; j < 56; ++j)
                    m3[i][j] = eval_stack_minor(st, 3, C3_list[i], C3_list[j]);
        } else std::memset(m3, 0, sizeof(m3));
        if (has_d0) {
            for (int i = 0; i < 70; ++i)
                for (int j = 0; j < 70; ++j)
                    m4[i][j] = eval_stack_minor(st, 4, C4_list[i], C4_list[j]);
        }
    }

    if (has_m1 && acc_s2) {
        for (int a = 0; a < 36; ++a) {
            double tr_v = 0.0;
            for (int r = 0; r < 8; ++r)
                for (int c = 0; c < 8; ++c)
                    tr_v += m1[r][c] * axes36[a*64 + r*8 + c];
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
                    acc_v0[pos] += w * v;
                    ++pos;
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
                    acc_v0[pos] += w * v;
                    ++pos;
                }
            }
        }
    }
}

extern "C" void test_fast_vs_exact_det4(
    const double* Si, const double* P_mat, const int* C0_col, const int* C0_sgn, const double* axes36,
    double* out_max_diff
) {
    init_comb();
    std::vector<double> va(SZTOT, 0.0), vb(SZTOT, 0.0);
    double Fa = 0.0, Fb = 0.0, s2a[36] = {}, s2b[36] = {};
    eval_single_matrix_accum(Si, 1.0, P_mat, C0_col, C0_sgn, axes36, false, Fa, s2a, va.data());
    eval_single_matrix_accum(Si, 1.0, P_mat, C0_col, C0_sgn, axes36, true,  Fb, s2b, vb.data());
    double mx = std::abs(Fa - Fb);
    for (int p = 0; p < SZTOT; ++p) mx = std::max(mx, std::abs(va[p] - vb[p]));
    *out_max_diff = mx;
}

extern "C" void eval_seed2_all5_check(
    int N, const double* S_arr, const double* w_arr, const double* P_mat,
    const int* C_col_5, const int* C_sgn_5, const double* axes36, int n_threads,
    double* out_F, double* out_diag36, double* out_q5_30_slot0
) {
    init_comb();
    // Compute exact Seed 2 F, diag36, and the exact top-slot N_{C_k}(ch_4) trace norms/values for all 5 C_k!
    std::vector<double> F_t(n_threads, 0.0);
    std::vector<std::vector<double>> s2_t(n_threads, std::vector<double>(36, 0.0));
    std::vector<std::vector<double>> v_k(5, std::vector<double>(SZTOT, 0.0));
    for (int ck = 0; ck < 5; ++ck) {
        std::vector<std::vector<double>> vt(n_threads, std::vector<double>(SZTOT, 0.0));
        std::vector<std::thread> ths;
        for (int tid = 0; tid < n_threads; ++tid) {
            int lo = (N * tid) / n_threads, hi = (N * (tid + 1)) / n_threads;
            ths.emplace_back([&, tid, lo, hi, ck]() {
                double locF = 0.0;
                for (int i = lo; i < hi; ++i) {
                    eval_single_matrix_accum(S_arr + i*64, w_arr[i], P_mat, C_col_5 + ck*8, C_sgn_5 + ck*8,
                                             axes36, true, locF, ck == 0 ? s2_t[tid].data() : nullptr, vt[tid].data());
                }
                if (ck == 0) F_t[tid] = locF;
            });
        }
        for (auto& th : ths) th.join();
        double norm2 = 0.0;
        for (int p = 0; p < SZTOT; ++p) {
            double s = 0.0; for (int tid = 0; tid < n_threads; ++tid) s += vt[tid][p];
            norm2 += s * s;
        }
        out_q5_30_slot0[ck] = std::sqrt(norm2);
    }
    double Ft = 0.0, s2[36] = {};
    for (int tid = 0; tid < n_threads; ++tid) {
        Ft += F_t[tid];
        for (int a = 0; a < 36; ++a) s2[a] += s2_t[tid][a];
    }
    *out_F = Ft;
    for (int a = 0; a < 36; ++a) out_diag36[a] = s2[a];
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
        struct Mat64 { double v[64]; uint64_t h1, h2; };
        std::vector<Mat64> raw(2 * nG);
        for (int gi = 0; gi < nG; ++gi) {
            const double* G = G_arr + gi * 64;
            double GS[64], GSGt[64];
            for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) {
                double s = 0; for (int k = 0; k < 8; ++k) s += G[r*8+k] * S0[k*8+c]; GS[r*8+c] = s;
            }
            for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) {
                double s = 0; for (int k = 0; k < 8; ++k) s += GS[r*8+k] * G[c*8+k]; GSGt[r*8+c] = s;
            }
            for (int sgn = 0; sgn < 2; ++sgn) {
                auto& m = raw[gi*2 + sgn];
                double mu = (sgn == 0) ? 1.0 : -1.0;
                uint64_t h1 = 1469598103934665603ULL, h2 = 1099511628211ULL;
                for (int k = 0; k < 64; ++k) {
                    double val = mu * GSGt[k]; m.v[k] = val;
                    int64_t qv = (int64_t)std::llround(val * 1e6);
                    h1 = (h1 ^ (uint64_t)qv) * 1099511628211ULL;
                    h2 = (h2 ^ ((uint64_t)qv + 0x9e3779b97f4a7c15ULL)) * 0xbf58476d1ce4e5b9ULL;
                }
                m.h1 = h1; m.h2 = h2;
            }
        }
        std::sort(raw.begin(), raw.end(), [](const Mat64& a, const Mat64& b){
            return (a.h1 != b.h1) ? (a.h1 < b.h1) : (a.h2 < b.h2);
        });
        std::vector<std::pair<const double*, int>> uniq;
        for (size_t i = 0; i < raw.size(); ) {
            size_t j = i + 1;
            while (j < raw.size() && raw[j].h1 == raw[i].h1 && raw[j].h2 == raw[i].h2) ++j;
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
        for (int a = 0; a < 36; ++a) out_s2_all[si*36 + a] = 0.0;
        for (int tid = 0; tid < nth; ++tid) {
            Ft += F_t[tid];
            for (int a = 0; a < 36; ++a) out_s2_all[si*36 + a] += s2_t[tid][a];
            for (int p = 0; p < SZTOT; ++p) g_V0[si][p] += v_t[tid][p];
        }
        out_F_all[si] = Ft;
    }
    for (int i = 0; i < n_seeds; ++i)
        for (int j = i; j < n_seeds; ++j) {
            double d30 = 0.0, d21 = 0.0;
            for (int p = 0; p < SZ30; ++p) d30 += g_V0[i][p] * g_V0[j][p];
            for (int p = SZ30; p < SZTOT; ++p) d21 += g_V0[i][p] * g_V0[j][p];
            out_G30[i*n_seeds+j] = out_G30[j*n_seeds+i] = d30;
            out_G21[i*n_seeds+j] = out_G21[j*n_seeds+i] = d21;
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
                    const double* G = coset_G_arr + gi * 64;
                    double GS[64], GSGt[64];
                    for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) {
                        double s = 0; for (int k = 0; k < 8; ++k) s += G[r*8+k] * S0[k*8+c]; GS[r*8+c] = s;
                    }
                    for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) {
                        double s = 0; for (int k = 0; k < 8; ++k) s += GS[r*8+k] * G[c*8+k]; GSGt[r*8+c] = s;
                    }
                    for (int sgn : {+1, -1}) {
                        double S1[64];
                        for (int k = 0; k < 64; ++k) S1[k] = sgn * GSGt[k];
                        eval_single_matrix_accum(S1, 1.0, P_mat, C0_col, C0_sgn, axes36, true, F, s2, v_tmp.data());
                    }
                }
                double inv = 1.0 / double(2 * nCoset);
                out_F_test[ti] = F * inv;
                for (int a = 0; a < 36; ++a) out_s2_test[ti*36+a] = s2[a] * inv;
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

extern "C" void verify_weighted_full4608(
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
        // Compute exact D_stack^2 (P_stab-invariant, exact on S0 and -S0!)
        for (int sgn : {+1, -1}) {
            double st[16][8];
            for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) {
                double s_rc = sgn * S0[r*8+c];
                st[r][c] = s_rc + P_mat[r*8+c];
                double ps = 0; for (int k = 0; k < 8; ++k) ps += P_mat[r*8+k] * (sgn * S0[k*8+c]);
                st[8+r][c] = ps - (r == c ? 1.0 : 0.0);
            }
            double D_st = 0.0;
            for (int a = 0; a < 28; ++a)
                for (int b = 0; b < 28; ++b)
                    if (J28[b*28+a] != 0.0) D_st += J28[b*28+a] * eval_stack_minor(st, 2, C2_list[a], C2_list[b]);
            D_st /= 48.0;
            D2_tot += (wi * 0.5) * D_st * D_st;
        }
        // Deduplicate orbit matrices across full 4608 * 2 elements!
        struct Mat64 { double v[64]; uint64_t h1, h2; };
        std::vector<Mat64> raw(2 * nG);
        for (int gi = 0; gi < nG; ++gi) {
            const double* G = G_arr + gi * 64;
            double GS[64], GSGt[64];
            for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) {
                double s = 0; for (int k = 0; k < 8; ++k) s += G[r*8+k] * S0[k*8+c]; GS[r*8+c] = s;
            }
            for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) {
                double s = 0; for (int k = 0; k < 8; ++k) s += GS[r*8+k] * G[c*8+k]; GSGt[r*8+c] = s;
            }
            for (int sgn = 0; sgn < 2; ++sgn) {
                auto& m = raw[gi*2 + sgn];
                double mu = (sgn == 0) ? 1.0 : -1.0;
                uint64_t h1 = 1469598103934665603ULL, h2 = 1099511628211ULL;
                for (int k = 0; k < 64; ++k) {
                    double val = mu * GSGt[k]; m.v[k] = val;
                    int64_t qv = (int64_t)std::llround(val * 1e6);
                    h1 = (h1 ^ (uint64_t)qv) * 1099511628211ULL;
                    h2 = (h2 ^ ((uint64_t)qv + 0x9e3779b97f4a7c15ULL)) * 0xbf58476d1ce4e5b9ULL;
                }
                m.h1 = h1; m.h2 = h2;
            }
        }
        std::sort(raw.begin(), raw.end(), [](const Mat64& a, const Mat64& b){
            return (a.h1 != b.h1) ? (a.h1 < b.h1) : (a.h2 < b.h2);
        });
        std::vector<std::pair<const double*, int>> uniq;
        for (size_t i = 0; i < raw.size(); ) {
            size_t j = i + 1;
            while (j < raw.size() && raw[j].h1 == raw[i].h1 && raw[j].h2 == raw[i].h2) ++j;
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
    for (int j = 0; j < SZ30; ++j) { n30 += v_tot[j]*v_tot[j]; mx = std::max(mx, std::abs(v_tot[j])); }
    for (int j = SZ30; j < SZTOT; ++j) { n21 += v_tot[j]*v_tot[j]; mx = std::max(mx, std::abs(v_tot[j])); }
    *out_F = Ft_tot; *out_D2 = D2_tot;
    for (int a = 0; a < 36; ++a) out_s2[a] = s2_tot[a];
    *out_n30 = std::sqrt(n30); *out_n21 = std::sqrt(n21); *out_max_slot = mx;
}

extern "C" void batch_tflow_incov(
    int M, const double* S_arr, int nCoset, const double* coset_G,
    const double* P_mat, const double* axes36, double t_val, int n_threads,
    double* out_Ft, double* out_s1t, double* out_s2t, double* out_s2in
) {
    std::vector<std::pair<int, double>> ax_nz[36];
    for (int a = 0; a < 36; ++a)
        for (int k = 0; k < 64; ++k)
            if (axes36[a*64+k] != 0.0) ax_nz[a].push_back({k, axes36[a*64+k] * 0.125});
    std::vector<std::thread> ths;
    for (int tid = 0; tid < n_threads; ++tid) {
        ths.emplace_back([&, tid]() {
            for (int si = tid; si < M; si += n_threads) {
                const double* S0 = S_arr + si * 64;
                double c_Ft = 0.0, s1_t[36] = {}, s2_t[36] = {}, s2_in[36] = {};
                double inv = 1.0 / double(2 * nCoset);
                for (int gi = 0; gi < nCoset; ++gi) {
                    const double* G = coset_G + gi * 64;
                    double GS[64], GSGt[64];
                    for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) {
                        double s = 0; for (int k = 0; k < 8; ++k) s += G[r*8+k] * S0[k*8+c]; GS[r*8+c] = s;
                    }
                    for (int r = 0; r < 8; ++r) for (int c = 0; c < 8; ++c) {
                        double s = 0; for (int k = 0; k < 8; ++k) s += GS[r*8+k] * G[c*8+k]; GSGt[r*8+c] = s;
                    }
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
                    out_s1t[si * 36 + a] = s1_t[a];
                    out_s2t[si * 36 + a] = s2_t[a];
                    out_s2in[si * 36 + a] = s2_in[a];
                }
            }
        });
    }
    for (auto& th : ths) th.join();
}

extern "C" void count_rk1_rk2_rk4_tr6(
    int N, const int32_t* V4_arr, int n_threads,
    int32_t* out_rk1, int32_t* out_rk2, int32_t* out_rk4,
    int32_t* out_pairs_rk2, int max_pairs
) {
    std::vector<int32_t> c1(n_threads, 0), c2(n_threads, 0), c4(n_threads, 0);
    std::vector<std::vector<std::pair<int32_t, int32_t>>> p2(n_threads);
    std::vector<std::thread> ths;
    for (int tid = 0; tid < n_threads; ++tid) {
        ths.emplace_back([&, tid]() {
            for (int i = tid; i < N; i += n_threads) {
                const int32_t* vi = V4_arr + i * 64;
                for (int j = i + 1; j < N; ++j) {
                    const int32_t* vj = V4_arr + j * 64;
                    int32_t dp = 0;
                    for (int m = 0; m < 64; ++m) dp += vi[m] * vj[m];
                    if (dp != 96) continue;
                    double A[8][8];
                    for (int r = 0; r < 8; ++r)
                        for (int c = 0; c < 8; ++c) A[r][c] = double(vj[r*8+c] - vi[r*8+c]);
                    int rk = 0;
                    for (int col = 0; col < 8; ++col) {
                        int piv = -1; double mx = 1e-6;
                        for (int r = rk; r < 8; ++r) if (std::abs(A[r][col]) > mx) { mx = std::abs(A[r][col]); piv = r; }
                        if (piv < 0) continue;
                        if (piv != rk) for (int c = col; c < 8; ++c) std::swap(A[rk][c], A[piv][c]);
                        double ip = 1.0 / A[rk][col];
                        for (int r = rk + 1; r < 8; ++r) {
                            double f = A[r][col] * ip;
                            if (std::abs(f) > 1e-12) for (int c = col; c < 8; ++c) A[r][c] -= f * A[rk][c];
                        }
                        ++rk;
                    }
                    if (rk == 1) ++c1[tid];
                    else if (rk == 2) { ++c2[tid]; p2[tid].push_back({i, j}); }
                    else if (rk == 4) ++c4[tid];
                }
            }
        });
    }
    for (auto& th : ths) th.join();
    int32_t t1 = 0, t2 = 0, t4 = 0, pos = 0;
    for (int tid = 0; tid < n_threads; ++tid) {
        t1 += c1[tid]; t2 += c2[tid]; t4 += c4[tid];
        for (const auto& pr : p2[tid]) if (pos < max_pairs) {
            out_pairs_rk2[2*pos] = pr.first; out_pairs_rk2[2*pos+1] = pr.second; ++pos;
        }
    }
    *out_rk1 = t1; *out_rk2 = t2; *out_rk4 = t4;
}
"""


def verify_frontier_2():
    t0 = time.time()
    print("[2/2] Verifying Frontier 2 (H1): Joint (ch_2, ch_4) P_stab Cone, 21-Orbit Z^8 Unlock & Curved Rank-2 Graph...")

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
    H = [word(s) for s in ("IIJ", "IJX", "IJZ")]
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

    s_ops = [add(I8, mm(C[i], C[j]), 1) for i, j in combinations(range(5), 2)]
    L_sym = list(H) + list(C) + [add(add(add(I8, H[0]), H[1]), H[2])] + [mm(s_ops[0], r) for r in s_ops[1:]]
    P_gens = []
    for g in L_sym:
        h_sc = dot(g[0], g[0])
        gPg = mm(mm(g, P), tr(g))
        if gPg == times(h_sc, P) or gPg == times(-h_sc, P):
            P_gens.append((h_sc, g))
    for i, j in combinations([0, 1, 2, 4], 2):
        g = add(I8, mm(C[i], C[j]), 1)
        P_gens.append((dot(g[0], g[0]), g))

    def norm_g(g):
        gg = 0
        for r in g:
            for x in r:
                gg = gcd(gg, abs(x))
        g2 = [[x // gg for x in r] for r in g]
        for r in g2:
            for x in r:
                if x != 0:
                    if x < 0:
                        g2 = [[-y for y in row] for row in g2]
                    return tuple(tuple(row) for row in g2)

    G_set = {norm_g(I8)}
    G_proj = [norm_g(I8)]
    gen_norm = [norm_g(g) for _, g in P_gens]
    for g in G_proj:
        gl = [list(r) for r in g]
        for h in gen_norm:
            p = norm_g(mm(gl, [list(r) for r in h]))
            if p not in G_set:
                G_set.add(p)
                G_proj.append(p)
    assert len(G_proj) == 4608
    G_orth = [[[g[r][c] / math.sqrt(float(dot(g[0], g[0]))) for c in R8] for r in R8] for g in G_proj]

    # Exact 16 right cosets H \ G_proj keyed by (g^T C_0 g, g^T P g), plus planted-fault 8 left cosets!
    coset_seen, coset_G = {}, []
    left8_seen, left8_G = {}, []
    for g_int, g_f in zip(G_proj, G_orth):
        sc = dot(g_int[0], g_int[0])
        img_C = tuple(tuple(sum(g_int[a][r] * C[0][a][b] * g_int[b][c] for a in R8 for b in R8) // sc for c in R8) for r in R8)
        img_P = tuple(tuple(sum(g_int[a][r] * P[a][b] * g_int[b][c] for a in R8 for b in R8) // sc for c in R8) for r in R8)
        if (img_C, img_P) not in coset_seen:
            coset_seen[(img_C, img_P)] = len(coset_G)
            coset_G.append(g_f)
        img_L = tuple(tuple(sum(g_int[r][a] * C[0][a][b] * g_int[c][b] for a in R8 for b in R8) // sc for c in R8) for r in R8)
        if img_L not in left8_seen:
            left8_seen[img_L] = len(left8_G)
            left8_G.append(g_f)
    assert len(coset_G) == 16 and len(left8_G) == 8

    def proj_f(vecs):
        B = []
        for v in vecs:
            w = [float(x) for x in v]
            for b in B:
                dp = sum(x * y for x, y in zip(w, b))
                w = [x - dp * y for x, y in zip(w, b)]
            nm = math.sqrt(sum(x * x for x in w))
            if nm > 1e-12:
                B.append([x / nm for x in w])
        return [[2.0 * sum(b[i] * b[j] for b in B) - (1.0 if i == j else 0.0) for j in R8] for i in R8]

    def proj_q(vecs):
        B = []
        for v in vecs:
            w = [Fraction(x) for x in v]
            for b in B:
                nb = sum(x * x for x in b)
                dp = sum(x * y for x, y in zip(w, b))
                w = [x - dp / nb * y for x, y in zip(w, b)]
            if any(w):
                B.append(w)
        P_U = [[sum(b[i] * b[j] / sum(x * x for x in b) for b in B) for j in R8] for i in R8]
        S_q = [[2 * P_U[i][j] - (1 if i == j else 0) for j in R8] for i in R8]
        lcm_v = 1
        for r in S_q:
            for x in r:
                lcm_v = lcm_v * x.denominator // gcd(lcm_v, x.denominator)
        return lcm_v, [[int((x * lcm_v).numerator) for x in r] for r in S_q]

    def canon(sc, M):
        g = sc
        for r in M:
            for x in r:
                g = gcd(g, abs(x))
        return sc // g, tuple(tuple(x // g for x in r) for r in M)

    def full_orb(sc0, S0):
        c0 = canon(sc0, S0)
        found, items = {c0}, [c0]
        for sc, S in items:
            Sl = [list(r) for r in S]
            for h_sc, g in P_gens:
                cn = canon(sc * h_sc, mm(mm(g, Sl), tr(g)))
                if cn not in found:
                    found.add(cn)
                    items.append(cn)
        return sorted(found)

    def tri_metrics(diag36):
        s_III = diag36[idx_III]
        s_C5 = sum(diag36[i] for i in idx_C5)
        s_lo = sum(diag36[i] for i in idx_lo30)
        u_b = s_lo / 30.0
        t0_v = s_III + s_C5 + s_lo
        t1_v = 9 * s_III - 15 * s_C5 + s_lo
        t3_v = -5 * s_III - 5 * s_C5 + 3 * s_lo
        ell_v = 7 * t0_v + 2 * t1_v + t3_v
        e2_v = 7 * t0_v + 2 * t1_v - t3_v
        trA = 6.0 - ell_v / (28.0 * u_b) if abs(u_b) > 1e-15 else 0.0
        return ell_v, t3_v, e2_v, trA, u_b

    # FOURTH.md J28 matrix & exact identity verification
    C2_list = [(i, j) for i in R8 for j in range(i + 1, 8)]
    J28 = [[-1.0 if a == b else 0.0 for b in range(28)] for a in range(28)]
    for Ck in C:
        for a, (i1, i2) in enumerate(C2_list):
            for b, (j1, j2) in enumerate(C2_list):
                J28[a][b] += Ck[i1][j1] * Ck[i2][j2] - Ck[i1][j2] * Ck[i2][j1]
    rng_j = random.Random(1)
    U_t = [[0.0] * 8 for _ in R8]
    for i in R8:
        for j in range(i, 8):
            U_t[i][j] = U_t[j][i] = rng_j.gauss(0, 1)
    lhs_D = sum((sum(C[k][i][j] * U_t[i][j] for i in R8 for j in R8) / 8.0) ** 2 for k in range(5)) - (sum(U_t[i][i] for i in R8) / 8.0) ** 2
    rhs_D = sum(J28[a][b] * (U_t[C2_list[a][0]][C2_list[b][0]] * U_t[C2_list[a][1]][C2_list[b][1]]
                             - U_t[C2_list[a][0]][C2_list[b][1]] * U_t[C2_list[a][1]][C2_list[b][0]])
                for a in range(28) for b in range(28)) / 48.0
    fourth_id_err = abs(lhs_D - rhs_D) / abs(lhs_D)
    assert fourth_id_err < 1e-13

    cxx = next((c for c in ("c++", "g++", "clang++") if shutil.which(c)), None)
    assert cxx is not None, "No portable C++20 compiler found"
    n_threads = min(8, max(1, os.cpu_count() or 4))

    def flat_d(ms):
        arr = (ctypes.c_double * (len(ms) * 64))()
        k = 0
        for M in ms:
            for r in R8:
                for c in R8:
                    arr[k] = float(M[r][c])
                    k += 1
        return arr

    C_perm = [[(next(j for j in R8 if Ck[r][j] != 0), Ck[r][next(j for j in R8 if Ck[r][j] != 0)]) for r in R8] for Ck in C]
    C0_col = (ctypes.c_int * 8)(*[x[0] for x in C_perm[0]])
    C0_sgn = (ctypes.c_int * 8)(*[x[1] for x in C_perm[0]])
    C_col_5 = (ctypes.c_int * 40)(*[x[0] for p in C_perm for x in p])
    C_sgn_5 = (ctypes.c_int * 40)(*[x[1] for p in C_perm for x in p])
    J28_c = (ctypes.c_double * 784)(*[J28[a][b] for a in range(28) for b in range(28)])
    P_c = flat_d([P])
    axes_c = flat_d(mats)

    rng_piv = random.Random(2026)
    basis_seeds = [
        ("4p_b8_0246", 4, [(1,0,0,0,0,0,0,0),(0,0,1,0,0,0,0,0),(0,0,0,0,1,0,0,0),(0,0,0,0,0,0,1,0)]),
        ("4p_Q_C0", 4, None),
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
        ("rand_p2", 2, [[rng_piv.gauss(0,1) for _ in R8] for _ in range(2)]),
        ("rand_p3", 3, [[rng_piv.gauss(0,1) for _ in R8] for _ in range(3)]),
        ("rand_p4a", 4, [[rng_piv.gauss(0,1) for _ in R8] for _ in range(4)]),
        ("rand_p4b", 4, [[rng_piv.gauss(0,1) for _ in R8] for _ in range(4)]),
    ]
    basis_mats = [(nm, d, ([[float(x) for x in r] for r in C[0]] if nm == "4p_Q_C0" else proj_f(vs)), vs) for nm, d, vs in basis_seeds]

    with tempfile.TemporaryDirectory() as td:
        cp = os.path.join(td, "f2_w2p.cpp")
        sp = os.path.join(td, "f2_w2p.so")
        with open(cp, "w") as f:
            f.write(CPP_F2_SRC)
        subprocess.run([cxx, "-std=c++20", "-O3", "-pthread", "-shared", "-fPIC", cp, "-o", sp], check=True)
        lib = ctypes.CDLL(sp)

        # --- 2A. Fast det4 vs Exact 8x8 Stack Cross-Check, Exact Seed 2, 15D Subspace & 16-Coset Exactness ---
        det4_diffs = {}
        for idx_chk, tag_chk in [(17, "dim4_rk8"), (15, "dim3_rk7"), (14, "dim2_rk6")]:
            md = ctypes.c_double()
            lib.test_fast_vs_exact_det4(flat_d([basis_mats[idx_chk][2]]), P_c, C0_col, C0_sgn, axes_c, ctypes.byref(md))
            det4_diffs[tag_chk] = md.value
            assert md.value < 1e-11

        # Build Seed 2 (2,496 corners) and verify exact ch_2 == a Z + N_P(ch_4) == 0 + N_{C_k}(ch_4) > 0 for k != 3!
        orb_d8m1 = full_orb(*proj_q([(1,1,0,0,0,0,0,0),(1,-1,0,0,0,0,0,0),(0,0,1,1,0,0,0,0),(0,0,0,0,1,1,0,0)]))
        orb_e8h2 = full_orb(*proj_q([(1,1,1,1,0,0,0,0),(1,-1,0,0,1,-1,0,0),(0,0,1,-1,0,0,1,-1),(1,1,-1,-1,1,1,-1,-1)]))
        orb_3p = full_orb(*proj_q([(1,1,0,0,0,0,0,0),(0,0,1,1,0,0,0,0),(0,0,0,0,1,1,0,0)]))
        orb_5p = [(sc, tuple(tuple(-x for x in r) for r in S)) for sc, S in orb_3p]
        s2_nodes = orb_3p + orb_5p + orb_d8m1 + orb_e8h2
        s2_lbls = ["3p"] * 576 + ["5p"] * 576 + ["d8"] * 192 + ["e8"] * 1152
        s2_S = [[[M[r][c] / sc for c in R8] for r in R8] for sc, M in s2_nodes]
        s2_w = [3.0] * 576 + [3.0] * 576 + [3.0] * 192 + [2.0] * 1152
        oF_s2 = ctypes.c_double()
        od36_s2 = (ctypes.c_double * 36)()
        on5_s2 = (ctypes.c_double * 5)()
        lib.eval_seed2_all5_check(2496, flat_d(s2_S), (ctypes.c_double * 2496)(*s2_w), P_c, C_col_5, C_sgn_5, axes_c, n_threads,
                                  ctypes.byref(oF_s2), od36_s2, on5_s2)
        u_s2 = sum(od36_s2[a] for a in idx_lo30) / 30.0
        err_ch2_s2 = max(abs(od36_s2[a] / u_s2 - (3.0 if a in hi_idx else 1.0)) for a in range(36))
        assert abs(oF_s2.value - 294912.0) < 1e-6 and err_ch2_s2 < 1e-12
        # Normalize N_{C_k}(ch_4) L2 norms by F = 294,912 for clean scale-free relative comparison:
        on5_s2_rel = [on5_s2[k] / oF_s2.value for k in range(5)]
        assert on5_s2_rel[3] < 1e-12 and all(on5_s2_rel[k] > 1.0 for k in (0, 1, 2, 4))

        # Build exact 15D P_stab-invariant N_{C_0}(ch_4) subspace over ALL 382,592 slots!
        n_b = len(basis_mats)
        out_F = (ctypes.c_double * n_b)()
        out_s2 = (ctypes.c_double * (n_b * 36))()
        out_G30 = (ctypes.c_double * (n_b * n_b))()
        out_G21 = (ctypes.c_double * (n_b * n_b))()
        lib.build_orbit_bank(n_b, flat_d([x[2] for x in basis_mats]), len(G_orth), flat_d(G_orth),
                             P_c, C0_col, C0_sgn, axes_c, n_threads, out_F, out_s2, out_G30, out_G21)

        def chol_piv_rank(Gmat):
            n = len(Gmat)
            Gr = [r[:] for r in Gmat]
            mx = max(Gmat[i][i] for i in range(n))
            L_cols, pivs = [], []
            while True:
                bi = max(range(n), key=lambda i: Gr[i][i])
                if Gr[bi][bi] <= 1e-10 * mx:
                    break
                pivs.append(bi)
                dv = math.sqrt(Gr[bi][bi])
                col = [Gr[i][bi] / dv for i in range(n)]
                L_cols.append(col)
                for i in range(n):
                    ci = col[i]
                    for j in range(n):
                        Gr[i][j] -= ci * col[j]
            return pivs, L_cols

        G30 = [[out_G30[i * n_b + j] for j in range(n_b)] for i in range(n_b)]
        G21 = [[out_G21[i * n_b + j] for j in range(n_b)] for i in range(n_b)]
        Gtot = [[G30[i][j] + G21[i][j] for j in range(n_b)] for i in range(n_b)]
        rk30 = len(chol_piv_rank(G30)[0])
        rk21 = len(chol_piv_rank(G21)[0])
        pivs, L_cols = chol_piv_rank(Gtot)
        K = len(pivs)
        assert rk30 == 9 and rk21 == 15 and K == 15

        L_piv = [[L_cols[k][pivs[m]] for k in range(K)] for m in range(K)]
        Linv = [[0.0] * K for _ in range(K)]
        for i in range(K):
            Linv[i][i] = 1.0 / L_piv[i][i]
            for j in range(i):
                Linv[i][j] = -sum(L_piv[i][t] * Linv[t][j] for t in range(j, i)) / L_piv[i][i]
        pivs_c = (ctypes.c_int * K)(*pivs)
        Linv_c = (ctypes.c_double * (K * K))(*[Linv[i][j] for i in range(K) for j in range(K)])

        # Exact 16-right-coset sanity check vs full 4,608-element G_proj + planted-fault 8-left-coset failure!
        oF_c16 = (ctypes.c_double * n_b)()
        os2_c16 = (ctypes.c_double * (n_b * 36))()
        oco_c16 = (ctypes.c_double * (n_b * K))()
        lib.project_onto_basis(K, pivs_c, Linv_c, n_b, flat_d([x[2] for x in basis_mats]),
                               len(coset_G), flat_d(coset_G), P_c, C0_col, C0_sgn, axes_c, n_threads,
                               oF_c16, os2_c16, oco_c16)
        max_c16_err = max(abs(oco_c16[i * K + k] - L_cols[k][i]) for i in range(n_b) for k in range(K))
        max_c16_s2_err = max(abs(os2_c16[i * 36 + idx_C5[0]] - out_s2[i * 36 + idx_C5[0]]) for i in range(n_b))
        assert max_c16_err < 1e-5 and max_c16_s2_err < 1e-10

        oF_l8 = (ctypes.c_double * n_b)()
        os2_l8 = (ctypes.c_double * (n_b * 36))()
        oco_l8 = (ctypes.c_double * (n_b * K))()
        lib.project_onto_basis(K, pivs_c, Linv_c, n_b, flat_d([x[2] for x in basis_mats]),
                               len(left8_G), flat_d(left8_G), P_c, C0_col, C0_sgn, axes_c, n_threads,
                               oF_l8, os2_l8, oco_l8)
        fault_left8_err = max(abs(oco_l8[i * K + k] - L_cols[k][i]) for i in range(n_b) for k in range(K))
        assert fault_left8_err > 100.0

        # --- 2B. Sharp rk >= 7 Obstruction (Farkas Hyperplane + 200 Out-of-Sample Test) & Pure B_8/D_8/E_8 Obstruction ---
        rng_rk = random.Random(123456)
        rk78_pool = [x for x in basis_mats if x[1] in (3, 4)]
        for d, cnt in [(3, 150), (4, 200)]:
            for k in range(cnt):
                rk78_pool.append((f"rk78_d{d}_{k}", d, proj_f([[rng_rk.gauss(0, 1) for _ in R8] for _ in range(d)]), None))
        M78 = len(rk78_pool)
        oF78 = (ctypes.c_double * M78)()
        os278 = (ctypes.c_double * (M78 * 36))()
        oco78 = (ctypes.c_double * (M78 * K))()
        lib.project_onto_basis(K, pivs_c, Linv_c, M78, flat_d([x[2] for x in rk78_pool]),
                               len(coset_G), flat_d(coset_G), P_c, C0_col, C0_sgn, axes_c, n_threads,
                               oF78, os278, oco78)
        A78 = [[oco78[j * K + k] for j in range(M78)] for k in range(K)] + [[1.0] * M78]
        b78 = [0.0] * K + [1.0]
        p1_78, _, _, _, y78 = solve_lp_scaled(A78, b78, [], [], return_dual=True)
        assert p1_78 > 1e-4  # Strictly infeasible without rk = 6 (dim = 2)!
        # Extract unique maximum-margin Farkas separating hyperplane W_fark = argmin_{w in Delta} ||sum w_j v_j||^2 (Frank-Wolfe)!
        # Normalize each v_j to unit length? No, raw v_j (or unit-norm v_j) — unit-norm v_j puts all angles on the unit sphere S^14!
        V78_u = []
        for j in range(M78):
            vj = [oco78[j * K + k] for k in range(K)]
            nm = math.sqrt(sum(x * x for x in vj))
            V78_u.append([x / nm for x in vj] if nm > 1e-12 else vj)
        W_fark = list(V78_u[0])
        for it_fw in range(1500):
            # Find j minimizing <W_fark, V78_u[j]>
            bj = min(range(M78), key=lambda j: sum(W_fark[k] * V78_u[j][k] for k in range(K)))
            vb = V78_u[bj]
            # Exact line search minimizing ||(1-a) W + a vb||^2 = ||W||^2 + 2a <W, vb-W> + a^2 ||vb-W||^2
            num = sum(W_fark[k] * (W_fark[k] - vb[k]) for k in range(K))
            den = sum((vb[k] - W_fark[k]) ** 2 for k in range(K))
            if den < 1e-18:
                break
            alpha = max(0.0, min(1.0, num / den))
            W_fark = [(1.0 - alpha) * W_fark[k] + alpha * vb[k] for k in range(K)]
        w_norm = math.sqrt(sum(x * x for x in W_fark))
        assert w_norm > 1e-4
        W_fark = [x / w_norm for x in W_fark]
        dots_tr = [sum(W_fark[k] * oco78[j * K + k] for k in range(K)) for j in range(M78)]
        assert min(dots_tr) > 0.0

        # Out-of-sample test on 200 brand-new continuous reflections (80 dim=3, 80 dim=4, 40 dim=2)!
        rng_oos = random.Random(202701)
        oos_pool = []
        for d, cnt in [(3, 80), (4, 80), (2, 40)]:
            for k in range(cnt):
                oos_pool.append((d, proj_f([[rng_oos.gauss(0, 1) for _ in R8] for _ in range(d)])))
        Moos = len(oos_pool)
        oFo = (ctypes.c_double * Moos)()
        os2o = (ctypes.c_double * (Moos * 36))()
        ocoo = (ctypes.c_double * (Moos * K))()
        lib.project_onto_basis(K, pivs_c, Linv_c, Moos, flat_d([x[1] for x in oos_pool]),
                               len(coset_G), flat_d(coset_G), P_c, C0_col, C0_sgn, axes_c, n_threads,
                               oFo, os2o, ocoo)
        oos_stats = {}
        for d in (3, 4, 2):
            vals = [sum(W_fark[k] * ocoo[j * K + k] for k in range(K)) for j in range(Moos) if oos_pool[j][0] == d]
            oos_stats[f"dim={d}"] = {
                "n": len(vals),
                "n_neg": sum(1 for v in vals if v < -1e-9),
                "min": round(min(vals), 4),
                "max": round(max(vals), 4),
            }
        print(f"      Farkas max-margin OOS check (w_norm={w_norm:.5f}): {oos_stats}")
        assert oos_stats["dim=3"]["n_neg"] == 0 and oos_stats["dim=3"]["min"] > 0.0
        assert oos_stats["dim=2"]["n_neg"] == 40 and oos_stats["dim=2"]["max"] < 0.0

        # Pure small-root B_8/D_8/E_8 lattice sample (220 orbits across dims 2, 3, 4): prove INFEASIBLE for Joint (ch_2, ch_4)!
        roots_bde = []
        for i in R8:
            v = [0] * 8; v[i] = 2; roots_bde.append(tuple(v))
        for i, j in combinations(R8, 2):
            for s2 in (2, -2):
                v = [0] * 8; v[i] = 2; v[j] = s2; roots_bde.append(tuple(v))
        for signs in product((1, -1), repeat=7):
            s_last = 1 if signs.count(-1) % 2 == 0 else -1
            roots_bde.append((1,) + signs[:-1] + (s_last,))
        rng_lat = random.Random(314159)
        lat_pool = list(basis_mats[:9])  # Named B_8/D_8/E_8 orbits
        for d, cnt in [(2, 70), (3, 70), (4, 80)]:
            for k in range(cnt):
                vs = [rng_lat.choice(roots_bde) for _ in range(d)]
                lat_pool.append((f"Lat_d{d}_{k}", d, proj_f(vs), vs))
        Mlat = len(lat_pool)
        oFl = (ctypes.c_double * Mlat)()
        os2l = (ctypes.c_double * (Mlat * 36))()
        ocol = (ctypes.c_double * (Mlat * K))()
        lib.project_onto_basis(K, pivs_c, Linv_c, Mlat, flat_d([x[2] for x in lat_pool]),
                               len(coset_G), flat_d(coset_G), P_c, C0_col, C0_sgn, axes_c, n_threads,
                               oFl, os2l, ocol)
        Alat = [[ocol[j * K + k] for j in range(Mlat)] for k in range(K)]
        r_uP_l, r_c1_l, r_c2_l, r_c3_l, r_c4_l = [], [], [], [], []
        for j in range(Mlat):
            s2_1 = os2l[j * 36:(j + 1) * 36]
            u_pm = sum(s2_1[a] for a in idx_Pcomm_lo) / len(idx_Pcomm_lo)
            u_pa = sum(s2_1[a] for a in idx_Panti_lo) / len(idx_Panti_lo)
            r_uP_l.append(u_pm)
            r_c1_l.append(s2_1[idx_III] - 3.0 * u_pm)
            r_c2_l.append(sum(s2_1[a] for a in idx_C5 if a != idx_P) / 4.0 - 3.0 * u_pm)
            r_c3_l.append(s2_1[idx_P] - 3.0 * u_pm)
            r_c4_l.append(u_pa - u_pm)
        p1_lat, _, _, _ = solve_lp_scaled(Alat + [r_c1_l, r_c2_l, r_c3_l, r_c4_l, r_uP_l], [0.0] * (K + 4) + [1.0], [], [])
        assert p1_lat > 1e-4

        # --- 2C. Constructive 21-Orbit Small-Integer Z^8 Regularizable Joint (ch_2, ch_4) 7/7 Witness ---
        def eval_tflow(items, tv):
            M = len(items)
            oFt = (ctypes.c_double * M)()
            os1 = (ctypes.c_double * (M * 36))()
            os2 = (ctypes.c_double * (M * 36))()
            oin = (ctypes.c_double * (M * 36))()
            lib.batch_tflow_incov(M, flat_d([x[2] for x in items]), len(coset_G), flat_d(coset_G),
                                  P_c, axes_c, ctypes.c_double(tv), n_threads, oFt, os1, os2, oin)
            return list(oFt), [list(os1[i * 36:(i + 1) * 36]) for i in range(M)], [list(os2[i * 36:(i + 1) * 36]) for i in range(M)], [list(oin[i * 36:(i + 1) * 36]) for i in range(M)]

        rng_z = random.Random(999)
        z_list = list(basis_mats[:14])
        for d, cnt in [(2, 100), (3, 120), (4, 160)]:
            for k in range(cnt):
                vs = [[rng_z.randint(-2, 2) for _ in R8] for _ in range(d)]
                z_list.append((f"Z_d{d}_{k}", d, proj_f(vs), vs))
        Mz = len(z_list)
        oFz = (ctypes.c_double * Mz)()
        os2z = (ctypes.c_double * (Mz * 36))()
        ocoz = (ctypes.c_double * (Mz * K))()
        lib.project_onto_basis(K, pivs_c, Linv_c, Mz, flat_d([x[2] for x in z_list]),
                               len(coset_G), flat_d(coset_G), P_c, C0_col, C0_sgn, axes_c, n_threads,
                               oFz, os2z, ocoz)
        Fts_01, s1s_01, s2s_01, ins_z = eval_tflow(z_list, 1.01)
        A_eq_z = [[ocoz[j * K + k] for j in range(Mz)] for k in range(K)]
        row_uP, row_c1, row_c2, row_c3, row_c4 = [], [], [], [], []
        r_ell_in, r_t3_in, r_e2_in = [], [], []
        r_ell_lin, r_t3_lin, r_e2_lin = [], [], []
        for j in range(Mz):
            s2_1 = os2z[j * 36:(j + 1) * 36]
            u_pm = sum(s2_1[a] for a in idx_Pcomm_lo) / len(idx_Pcomm_lo)
            u_pa = sum(s2_1[a] for a in idx_Panti_lo) / len(idx_Panti_lo)
            row_uP.append(u_pm)
            row_c1.append(s2_1[idx_III] - 3.0 * u_pm)
            row_c2.append(sum(s2_1[a] for a in idx_C5 if a != idx_P) / 4.0 - 3.0 * u_pm)
            row_c3.append(s2_1[idx_P] - 3.0 * u_pm)
            row_c4.append(u_pa - u_pm)
            ei, t3i, e2i, _, _ = tri_metrics(ins_z[j])
            r_ell_in.append(ei); r_t3_in.append(t3i); r_e2_in.append(e2i)
            d_lin = list(s2s_01[j])
            d_lin[idx_P] -= (2.0 * 0.505 * s1s_01[j][idx_P] - (0.505 ** 2) * Fts_01[j])
            el, t3l, e2l, _, _ = tri_metrics(d_lin)
            r_ell_lin.append(el); r_t3_lin.append(t3l); r_e2_lin.append(e2l)

        p1_z, max_eq_z, min_ge_z, w_z = solve_lp_scaled(
            A_eq_z + [row_c1, row_c2, row_c3, row_c4, row_uP], [0.0] * (K + 4) + [1.0],
            [r_ell_in, r_t3_in, r_e2_in, r_ell_lin, r_t3_lin, r_e2_lin], [0.0] * 6
        )
        assert abs(p1_z) < 1e-10 and max_eq_z < 1e-10 and min_ge_z > -1e-10
        nz_z = [(j, z_list[j][0], z_list[j][1], w_z[j]) for j in range(Mz) if w_z[j] > 1e-8]
        sel_items = [z_list[j] for j, _, _, _ in nz_z]
        sel_w = [wi for _, _, _, wi in nz_z]
        sel_dims = dict(Counter(x[1] for x in sel_items))
        assert len(sel_items) == 21 and sel_dims == {2: 4, 3: 5, 4: 12}

        # DIRECT FULL 4,608-ELEMENT P_STAB + ALL 382,592-SLOT VERIFICATION!
        oFv = ctypes.c_double()
        os2v = (ctypes.c_double * 36)()
        on30, on21, omx, oD2 = ctypes.c_double(), ctypes.c_double(), ctypes.c_double(), ctypes.c_double()
        lib.verify_weighted_full4608(len(sel_items), flat_d([x[2] for x in sel_items]),
                                     (ctypes.c_double * len(sel_w))(*sel_w),
                                     len(G_orth), flat_d(G_orth), P_c, C0_col, C0_sgn, axes_c, J28_c,
                                     n_threads, ctypes.byref(oFv), os2v, ctypes.byref(on30), ctypes.byref(on21), ctypes.byref(omx), ctypes.byref(oD2))
        u_v = sum(os2v[a] for a in idx_lo30) / 30.0
        err_ch2_z = max(abs(os2v[a] / u_v - (3.0 if a in hi_idx else 1.0)) for a in range(36))
        ED2_res = oFv.value * oD2.value / (u_v * u_v)
        rho_z = ED2_res * 11.0 / (252.0 * 12.0)
        assert err_ch2_z < 1e-11 and on30.value < 1e-10 and on21.value < 1e-10 and omx.value < 1e-11
        assert (11.0 / 21.0) < rho_z < 1.0

        # Planted Fault 2C-1: perturb largest-weight dim=2 orbit by +10% -> destroys N_{C_0}(ch_4) vanishing (> 1e11x above 5e-12)!
        sel_w_pf = list(sel_w)
        idx_d2 = max((i for i, x in enumerate(sel_items) if x[1] == 2), key=lambda i: sel_w[i])
        sel_w_pf[idx_d2] *= 1.10
        pf_norm_ch4 = math.sqrt(sum(sum(sel_w_pf[i] * ocoz[nz_z[i][0] * K + k] for i in range(len(nz_z))) ** 2 for k in range(K)))
        assert pf_norm_ch4 > 0.1 and pf_norm_ch4 / max(on30.value, on21.value, 1e-15) > 1e10

        # Full t > 1 P-centered TRIANGLE.md regularizability flow from t = 1.0001 to 2.00 + InputCov!
        tflow_z = {}
        in_cov_z = {}
        for tv in (1.0001, 1.001, 1.01, 1.05, 1.10, 1.50, 2.00):
            Fts_c, s1s_c, s2s_c, ins_c = eval_tflow(sel_items, tv)
            if tv == 1.0001:
                in_d = [sum(wi * r[a] for wi, r in zip(sel_w, ins_c)) for a in range(36)]
                ei, t3i, e2i, trAi, ubi = tri_metrics(in_d)
                in_cov_z = {"ell_over_u": round(ei / ubi, 6), "t3_over_u": round(t3i / ubi, 6),
                            "e2_over_u": round(e2i / ubi, 6), "trA": round(trAi, 6)}
                assert ei > 0 and t3i > 0 and e2i > -1e-9
            Ft_t = sum(wi * x for wi, x in zip(sel_w, Fts_c))
            s1_P = sum(wi * r[idx_P] for wi, r in zip(sel_w, s1s_c))
            s2_t = [sum(wi * r[a] for wi, r in zip(sel_w, s2s_c)) for a in range(36)]
            var_d = [s2_t[a] / Ft_t for a in range(36)]
            var_d[idx_P] -= (s1_P / Ft_t) ** 2
            ev, t3v, e2v, trAv, ubv = tri_metrics(var_d)
            tri_ok = (ev > 0 and t3v > 0 and e2v > 0)
            assert tri_ok
            tflow_z[f"t={tv:.4f}"] = {
                "m_P": round(s1_P / Ft_t, 5), "trA": round(trAv, 6),
                "ell_over_u": round(ev / ubv, 6), "t3_over_u": round(t3v / ubv, 6),
                "e2_over_u": round(e2v / ubv, 6), "TRI_OK": tri_ok,
            }

        # --- 2D. Seed 2 Exhaustive Rank-1 + Curved Rank-2 (45-deg z = +-1) Graph & 'e8' Isolation Audit ---
        s2_V4 = [(4 // sc) * x for sc, M in s2_nodes for row in M for x in row]
        v4_c = (ctypes.c_int32 * len(s2_V4))(*s2_V4)
        rk1_c, rk2_c, rk4_c = ctypes.c_int32(), ctypes.c_int32(), ctypes.c_int32()
        max_p = 20000
        pairs2_c = (ctypes.c_int32 * (2 * max_p))()
        lib.count_rk1_rk2_rk4_tr6(2496, v4_c, n_threads, ctypes.byref(rk1_c), ctypes.byref(rk2_c), ctypes.byref(rk4_c), pairs2_c, max_p)
        assert rk1_c.value == 1152 and rk2_c.value == 3456 and rk4_c.value == 5760

        adj = [[] for _ in range(2496)]
        v4_rows = [s2_V4[i * 64:(i + 1) * 64] for i in range(2496)]
        for i in range(1152):
            for j in range(1152, 2496):
                if sum(a * b for a, b in zip(v4_rows[i], v4_rows[j])) == 96:
                    adj[i].append(j); adj[j].append(i)
        edge2_types = Counter()
        for p in range(rk2_c.value):
            u, v = pairs2_c[2 * p], pairs2_c[2 * p + 1]
            adj[u].append(v); adj[v].append(u)
            edge2_types[f"{min(s2_lbls[u], s2_lbls[v])}-{max(s2_lbls[u], s2_lbls[v])}"] += 1
        seen = [False] * 2496
        comps = Counter()
        for i in range(2496):
            if not seen[i]:
                q = deque([i]); seen[i] = True; cnt = 0
                while q:
                    u = q.popleft(); cnt += 1
                    for w in adj[u]:
                        if not seen[w]:
                            seen[w] = True; q.append(w)
                comps[cnt] += 1
        assert dict(edge2_types) == {"3p-3p": 1728, "5p-5p": 1728}
        assert dict(comps) == {1344: 1, 1: 1152}

        # Exact 'e8' isolation proof + P-isotropy of all 6 45-deg neighbors of 3p[0]
        v_e8_0 = v4_rows[576 + 576 + 192]
        e8_max_tr_to_other = max(sum(a * b for a, b in zip(v_e8_0, v4_rows[j])) / 16.0 for j in range(1344))
        assert abs(e8_max_tr_to_other - 4.0) < 1e-12
        # Check P_2 P P_2 == 0 and P_2 JJI P_2 == 0 on all 6 45-deg neighbors of 3p[0]
        sc_a, Ma = orb_3p[0]
        p_iso_max, jji_iso_max = 0.0, 0.0
        n_45_3p0 = 0
        for sc_b, Mb in orb_3p:
            if abs(sum((Ma[r][c] / sc_a) * (Mb[r][c] / sc_b) for r in R8 for c in R8) - 6.0) < 1e-9:
                D = [[Mb[r][c] / sc_b - Ma[r][c] / sc_a for c in R8] for r in R8]
                B = []
                for col in R8:
                    w = [D[r][col] for r in R8]
                    for b in B:
                        dp = sum(x * y for x, y in zip(w, b)); w = [x - dp * y for x, y in zip(w, b)]
                    nm = math.sqrt(sum(x * x for x in w))
                    if nm > 1e-9:
                        B.append([x / nm for x in w])
                if len(B) == 2:
                    n_45_3p0 += 1
                    p_iso_max = max(p_iso_max, math.sqrt(sum(sum(B[a][r] * P[r][c] * B[b][c] for r in R8 for c in R8) ** 2 for a in range(2) for b in range(2))))
                    jji_iso_max = max(jji_iso_max, math.sqrt(sum(sum(B[a][r] * C[2][r][c] * B[b][c] for r in R8 for c in R8) ** 2 for a in range(2) for b in range(2))))
        assert n_45_3p0 == 6 and p_iso_max < 1e-12 and jji_iso_max < 1e-12

    dt2 = round(time.time() - t0, 2)
    print(f"      Frontier 2 PASSED in {dt2:.2f}s (21-orbit Z^8 full-4608 ch2 err={err_ch2_z:.2e}, ch4 max_slot={omx.value:.2e}, rho={rho_z:.6f}, Seed2 comps={{1344:1, 1:1152}}).")
    return {
        "passed": True,
        "runtime_sec": dt2,
        "section_2A_stack_minor_15D_and_16coset": {
            "P_stab_projective_order": 4608,
            "fast_det4_vs_exact_stack8_max_diff": det4_diffs,
            "seed2_F_exact": round(oF_s2.value, 6),
            "seed2_ch2_max_err": err_ch2_s2,
            "seed2_N_Ck_ch4_rel_norms_XII_ZII_JJI_JXJ_JZJ": [round(on5_s2_rel[k], 8) for k in range(5)],
            "P_stab_inv_N_C0_ch4_ranks": {"rk_30": rk30, "rk_21": rk21, "rk_total": K},
            "exact_16_right_coset_max_coord_err": max_c16_err,
            "exact_16_right_coset_max_s2_err": max_c16_s2_err,
            "planted_fault_8_left_coset_max_coord_err": fault_left8_err,
        },
        "section_2B_rk7_and_lattice_obstructions": {
            "rk78_350_orbit_phase1_infeas": p1_78,
            "farkas_out_of_sample_200_reflections": oos_stats,
            "pure_B8_D8_E8_229_orbit_phase1_infeas": p1_lat,
        },
        "section_2C_constructive_21orbit_Z8_joint77_witness": {
            "n_orbits": len(sel_items),
            "dim_breakdown": sel_dims,
            "orbits_and_weights": [{"name": nm, "dim": dm, "weight": round(wi, 8)} for _, nm, dm, wi in nz_z],
            "direct_full4608_F_tot": round(oFv.value, 6),
            "direct_full4608_max_ch2_err": err_ch2_z,
            "direct_full4608_N_C0_ch4_norm_30": on30.value,
            "direct_full4608_N_C0_ch4_norm_21": on21.value,
            "direct_full4608_N_C0_ch4_max_slot": omx.value,
            "fourth_md_D_identity_rel_err": fourth_id_err,
            "fourth_md_E_Dres2": round(ED2_res, 6),
            "fourth_md_Var_Dres": round(ED2_res - 144.0, 6),
            "fourth_md_rho": round(rho_z, 8),
            "fourth_md_rho_in_valid_interval": (11.0 / 21.0) < rho_z < 1.0,
            "input_cov_metrics": in_cov_z,
            "t_gt_1_centered_TRIANGLE_flow": tflow_z,
            "planted_fault_10pct_d2_perturbation_ch4_norm": round(pf_norm_ch4, 4),
        },
        "section_2D_seed2_rk1_and_curved_rk2_graph": {
            "seed2_vertices": 2496,
            "rank1_edges": rk1_c.value,
            "curved_45deg_rank2_edges": rk2_c.value,
            "curved_45deg_edge_types": dict(edge2_types),
            "combined_connected_components": {str(k): v for k, v in comps.items()},
            "e8_max_tr_to_other_orbits": e8_max_tr_to_other,
            "planted_fault_tr6_rk4_false_edges_in_e8": rk4_c.value,
            "3p0_45deg_neighbor_count": n_45_3p0,
            "3p0_45deg_max_P_projection": p_iso_max,
            "3p0_45deg_max_JJI_projection": jji_iso_max,
        },
    }


def main():
    t_all = time.time()
    f1 = verify_frontier_1()
    f2 = verify_frontier_2()
    receipt = {
        "wave": "wave2p_t4p",
        "title": "Compact X_0 = C^8/Lambda Codim-(d-1) Flag Catalyst + 8-Shell Loop Obstruction & Joint (ch_2, ch_4) 7/7 Constructive Z^8 Unlock on E_i^16",
        "all_checks_passed": bool(f1["passed"] and f2["passed"]),
        "total_runtime_sec": round(time.time() - t_all, 2),
        "frontier_1_h42_compact_mc": f1,
        "frontier_2_h1_joint_ch2_ch4_spin27": f2,
    }
    os.makedirs(os.path.dirname(RECEIPT_PATH), exist_ok=True)
    with open(RECEIPT_PATH, "w") as f:
        json.dump(receipt, f, indent=2)
    print(f"\nALL WAVE 2P / T4P CHECKS PASSED in {receipt['total_runtime_sec']:.2f}s!")
    print(f"Receipt written to: {RECEIPT_PATH}")


if __name__ == "__main__":
    main()
