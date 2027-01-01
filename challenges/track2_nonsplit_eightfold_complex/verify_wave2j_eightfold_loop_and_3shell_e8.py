#!/usr/bin/env python3
"""
Wave 2j Thread 4j Verifier (poofeth/hodge2026)

Pure Python stdlib verification suite covering two constructive frontiers:
  1. Bidirectional Loop Cancellation m_3(F B F) = 0 and m_4(F B F d_-) = 0 on Compact
     Connected Eightfold Complexes (Hypothesis H4.2):
     - Exact non-coboundary proof on the 59-dimensional backward cocycle nullspace ker(M_B)
       of K^*_base (K^2 = (11, 7, 11)): coboundary map im(d_K^1) -> (F13, F23) has full rank 8/8
       (nullity 0), so all 59 dimensions of ker(M_B) are genuine non-coboundary cocycles.
     - Compact unit-multiplicity twist complexes E^*_conn(4k) for k in {6, 8, 10, 12, 14, 16, 18, 20}
       satisfying exact Q(sqrt(2)) rk = 0, c_1 = 0, [ch_2]_{2,2} = c(W_1 + W_2), deg<=2 A X B^T = 0,
       and strict total positivity of all half-steps and 3-face backward residuals.
     - Sharp single-cocycle intermediate threshold ladder proving no bilinear Fock loop invariant
       blocks cancellation: k = 6 kills [BF + Phi_2] (rk 5/6), k = 10 kills [+m_3] (rk 9/10),
       k = 14 kills [+m_4^{tot}] (rk 13/14), and k = 18 kills [+m_4^{lin} + m_4^{quad}] separately
       (rk 17/18), all across all 4 normal operators (v1_k23, v1_k14, v2_k23, v2_k14).
     - Exact multi-cocycle phase transition (3r > 4 for m_4^{lin}, 3r > 8 for m_4^{lin} and
       m_4^{quad} separately) using r independent non-coboundary cocycles B_1..B_r in ker(M_B)
       on E^*_conn(48) (k = 12, r = 3) and E^*_conn(56) (k = 14, r = 5), keeping every B_alpha^1,
       B_alpha^2, and d_K^2 B_alpha^1 = B_alpha^2 d_K^0 strictly nonzero while dropping the separate
       m_4^{lin} = m_4^{quad} = 0 threshold from k = 18 down to k = 12.
     - Global pointwise delta_tot^2 = 0 and dim End_{theta, slope-pres}(E^*_conn) = 1 across
       E^*_conn(48) (r = 3), E^*_conn(56) (r = 5), E^*_conn(72) (r = 1), AND the asymmetric
       56-twist complex E^*_conn(4, 24) solving ALL 16/16 matrix entries (i', i) of
       Phi_{3D}^{4D}(B_{12} o F_{21}) = 0 across all 4 normal operators jointly with F_{21} B_{12} = 0
       (contrasted with the exact 4k + 1 > k all-source obstruction on symmetric layers).
  2. 3-Shell Primitive E_8 (|v|^2 in {2, 4, 6}, m_0 >= 15) Level 2 -> 3 -> 4 and Non-Block-Diagonal
     8D Reflection Seeds Beyond D_4 x D_4 (Spin(2, 7) 7th Axis):
     - (a) Exact 2-shell control reproducing verify_26_extension.py ([28 -> 14 -> 6 -> 2 -> 0]),
       contrasted with full 3-shell E_8 (4,560 rays, 5 ray orbits, 170 plane orbits, 1,232,500 planes):
       4 monotone outgoing-normal Clifford span pruning rounds stay fixed at 170 -> 170 -> 170 -> 170 -> 170,
       with ALL 170 plane orbits hitting full Sym^2(W^perp) rank 21/21 (including EXTENSION.md P_5 jumping
       from 2 admissible 3-spaces / rk 17 to 228 admissible 3-spaces / rk 21/21). Level 0 -> 1 -> 2
       audit shows pure shell-3 is inconsistent (rk 34) while full 3-shell is consistent (rk 65) even
       after deleting all 14 pure-2-shell d_W = 12 orbits. Level 3 -> 4 and Middle Level 4 self-duality
       (U and U^perp both incoming-admissible) pass with Sym^2(V^perp) rank 15/15 (gap 0) across all 5
       representative plane classes, isolate sparse |S_V| = 8 self-dual pruning (rk 6/15), and enclose
       the exact LAYER_MASSES.md targets A_3/P_3 = 1155/251 and A_4/P_4 = 304/49.
     - (b) Exact 20 vs 16 P-decoupling and hyperplane collapse theorem for any 8D symmetric involution
       seed S^2 = I_8 under M = d P - 2 adj(S + P). Construction of explicit non-block-diagonal 8D
       E_8/D_8 reflection seeds breaking JZJ/u past 6/11 to 26/11 (4-orbit D_4 x D_4), 5 (pure E_8
       4-planes + D_8 3/5-planes), and exact 1,296/1,296 Spin(2, 7) covariance (JZJ/u = 3, all 6 high
       axes = 3u, all 30 low axes = 1u, zero off-diag, zero mean, ZERO neutral-line padding) on Seed 1
       (1,354 corners) and Seed 2 (2,496 corners), together with exact V_const and single-kernel
       commutant obstruction audit.
"""

from __future__ import annotations

import cmath
import json
import math
import time
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
RECEIPT_OUT = BASE_DIR / "receipts" / "wave2j_t4j_receipt.json"

S3 = math.sqrt(3.0)
SQ2 = math.sqrt(2.0)
S68 = math.sqrt(68.0)
TAU_OM = 0.5 + 0.5j * S3
P2 = 1000000009


# ==============================================================================
# SHARED EXACT ARITHMETIC & LINEAR ALGEBRA (PURE STDLIB)
# ==============================================================================


def sqrt_mod(n: int, p: int) -> int:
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


SQ2_P = sqrt_mod(2, P2)
S3_P = sqrt_mod(-3, P2)
INV68_P = pow(68, P2 - 2, P2)


def invp(x: int) -> int:
    return pow(x % P2, P2 - 2, P2)


K0 = (Fraction(0), Fraction(0))
K1 = (Fraction(1), Fraction(0))


def addK(a, b):
    return (a[0] + b[0], a[1] + b[1])


def subK(a, b):
    return (a[0] - b[0], a[1] - b[1])


def mulK(a, b):
    return (a[0] * b[0] + 2 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def scaleK(c, a):
    return (c * a[0], c * a[1])


def eval_pt_real(p, sgn):
    return tuple(float(c[0]) + sgn * SQ2 * float(c[1]) for c in p)


def eval_K_fp(p, sgn):
    s = SQ2_P if sgn == 1 else (P2 - SQ2_P)
    return tuple(
        (int(c[0].numerator) * invp(int(c[0].denominator)) + s * int(c[1].numerator) * invp(int(c[1].denominator)))
        % P2
        for c in p
    )


def exp5_K(p, d_val):
    det = subK(
        subK(scaleK(Fraction(d_val), mulK(p[0], p[0])), mulK(p[1], p[1])),
        scaleK(Fraction(3), mulK(p[2], p[2])),
    )
    return [K1, p[0], p[1], p[2], det]


def exp25_K(p, d_val):
    p2 = tuple((c[0], -c[1]) for c in p)
    v1, v2 = exp5_K(p, d_val), exp5_K(p2, d_val)
    return [mulK(x, y) for x in v1 for y in v2]


def deg_idx(idx):
    i, j = divmod(idx, 5)
    return (0 if i == 0 else (2 if i == 4 else 1)) + (0 if j == 0 else (2 if j == 4 else 1))


def Ha_mat(a0, a1, a2):
    return [[complex(a0, 0.0), complex(a1, S3 * a2)], [complex(a1, -S3 * a2), complex(a0, 0.0)]]


def Hb_mat(b0, b1=0.0, b2=0.0):
    return [
        [complex(b0, 0.0), complex(b1 / S68, S3 * b2 / S68)],
        [complex(b1 / S68, -S3 * b2 / S68), complex(b0, 0.0)],
    ]


def mm2(A, B):
    return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in range(2)] for i in range(2)]


def mv2(A, v):
    return [A[0][0] * v[0] + A[0][1] * v[1], A[1][0] * v[0] + A[1][1] * v[1]]


def inv2(A):
    det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    return [[A[1][1] / det, -A[0][1] / det], [-A[1][0] / det, A[0][0] / det]]


def T2(A):
    return [[A[j][i] for j in range(2)] for i in range(2)]


def eig2_herm(H):
    a, b, d = H[0][0].real, H[0][1], H[1][1].real
    tr_v, diff = a + d, a - d
    disc = math.sqrt(max(0.0, diff * diff + 4.0 * abs(b) ** 2))
    l1, l2 = 0.5 * (tr_v + disc), 0.5 * (tr_v - disc)
    if abs(b) < 1e-15:
        U = [[1 + 0j, 0j], [0j, 1 + 0j]] if a >= d else [[0j, 1 + 0j], [1 + 0j, 0j]]
    else:
        v1 = [b, complex(l1 - a, 0.0)]
        n1 = math.sqrt(abs(v1[0]) ** 2 + abs(v1[1]) ** 2)
        v1 = [v1[0] / n1, v1[1] / n1]
        v2 = [-v1[1].conjugate(), v1[0].conjugate()]
        U = [[v1[0], v2[0]], [v1[1], v2[1]]]
    return [l1, l2], U


def nullspace_stable(M, tol=1e-9, row_normalize=True):
    """Double-pass Modified Gram-Schmidt orthonormal basis of ker(M) over C."""
    m, n = len(M), len(M[0])
    row_basis = []
    for i in range(m):
        v = [x.conjugate() for x in M[i]]
        if row_normalize:
            nm0 = math.sqrt(sum(abs(x) ** 2 for x in v))
            if nm0 < 1e-14:
                continue
            v = [x / nm0 for x in v]
        for _ in range(2):
            for b in row_basis:
                dp = sum(b[k].conjugate() * v[k] for k in range(n))
                v = [v[k] - dp * b[k] for k in range(n)]
        nm = math.sqrt(sum(abs(x) ** 2 for x in v))
        if nm > tol:
            row_basis.append([x / nm for x in v])
    rk = len(row_basis)
    null_basis = []
    for j in range(n):
        v = [1 + 0j if k == j else 0j for k in range(n)]
        for _ in range(2):
            for b in row_basis:
                dp = sum(b[k].conjugate() * v[k] for k in range(n))
                v = [v[k] - dp * b[k] for k in range(n)]
            for b in null_basis:
                dp = sum(b[k].conjugate() * v[k] for k in range(n))
                v = [v[k] - dp * b[k] for k in range(n)]
        nm = math.sqrt(sum(abs(x) ** 2 for x in v))
        if nm > tol:
            null_basis.append([x / nm for x in v])
    assert rk + len(null_basis) == n
    return rk, null_basis


def is_psd_Ha(pa):
    for sgn in (+1, -1):
        a0, a1, a2 = eval_pt_real(pa, sgn)
        if not (a0 > 1e-9 and a0 * a0 - a1 * a1 - 3.0 * a2 * a2 > 1e-9):
            return False
    return True


def is_psd_Hb(pb):
    for sgn in (+1, -1):
        b0, b1, b2 = eval_pt_real(pb, sgn)
        if not (b0 > 1e-9 and 68.0 * b0 * b0 - b1 * b1 - 3.0 * b2 * b2 > 1e-9):
            return False
    return True


# ==============================================================================
# FRONTIER 1: BIDIRECTIONAL LOOP CANCELLATION m_3(FBF)=0 & m_4(FBF d_-)=0
# ==============================================================================


def eval_theta(d, m, z, tau=1j):
    s = 0j
    for n in range(-18, 19):
        q = n + m / d
        s += cmath.exp(1j * math.pi * tau * d * q * q + 2j * math.pi * d * q * z)
    return s


def eval_2d_theta(H_mat, z_vec):
    eigs, U = eig2_herm(H_mat)
    assert eigs[0] > 0 and eigs[1] > 0
    u0 = U[0][0].conjugate() * z_vec[0] + U[1][0].conjugate() * z_vec[1]
    u1 = U[0][1].conjugate() * z_vec[0] + U[1][1].conjugate() * z_vec[1]
    s0 = sum(cmath.exp(-math.pi * max(1.0, eigs[0]) * n * n + 2j * math.pi * n * u0) for n in range(-6, 7))
    s1 = sum(cmath.exp(-math.pi * max(1.0, eigs[1]) * n * n + 2j * math.pi * n * u1) for n in range(-6, 7))
    return s0 * s1


def theta_mult_and_deriv(d1, d2, m1, m2, tau=1j):
    D = d1 + d2
    C_v, Dp = [0j] * D, [0j] * D
    g = gcd(d1, d2)
    step1, step2 = d2 // g, d1 // g
    for m3 in range(D):
        target = m3 - m1 - m2
        if target % g != 0:
            continue
        n1_0 = next(cand for cand in range(-D, D + 1) if (target - d1 * cand) % d2 == 0)
        n2_0 = (target - d1 * n1_0) // d2
        sC, sD = 0j, 0j
        for k in range(-20, 21):
            n1 = n1_0 + k * step1
            n2 = n2_0 - k * step2
            diff = (n1 + m1 / d1) - (n2 + m2 / d2)
            w = cmath.exp(1j * math.pi * tau * (d1 * d2 / D) * diff * diff)
            sC += w
            sD += diff * w
        C_v[m3] = sC
        Dp[m3] = (d1 * d2 / D) * sD
    return C_v, Dp


def build_theta_tables():
    C_tab, D_tab = {}, {}
    for d1 in range(1, 8):
        for d2 in range(1, 8):
            if d1 + d2 <= 9:
                C_tab[(d1, d2)] = [[None] * d2 for _ in range(d1)]
                D_tab[(d1, d2)] = [[None] * d2 for _ in range(d1)]
                for m1 in range(d1):
                    for m2 in range(d2):
                        Cv, Dp = theta_mult_and_deriv(d1, d2, m1, m2, 1j)
                        C_tab[(d1, d2)][m1][m2] = Cv
                        D_tab[(d1, d2)][m1][m2] = Dp
    return C_tab, D_tab


# --- Exact 4D Polynomial Fock A_infinity Engine ---


def solve_Theta_A(Ha_m, Hb_m, mode="k23"):
    ia, ib, pref = (1, 0, 2.0) if mode == "k23" else (0, 1, 2.0 / S68)
    ea, Ua = eig2_herm(Ha_m)
    eb, Ub = eig2_herm(Hb_m)
    B = [[0j, 0j], [0j, 0j]]
    for r in range(2):
        if ea[r] <= 1e-11:
            continue
        for s in range(2):
            if eb[s] <= 1e-11:
                continue
            B[r][s] = pref * (ea[r] * Ua[ia][r].conjugate()) * (eb[s] * Ub[ib][s].conjugate()) / (ea[r] + eb[s])
    return mm2(mm2(Ua, B), T2(Ub))


def peak_4d(Hs, cs):
    Hsum = [[sum(H[i][j] for H in Hs) for j in range(2)] for i in range(2)]
    rhs = [sum(mv2(H, c)[i] for H, c in zip(Hs, cs)) for i in range(2)]
    return mv2(inv2(Hsum), rhs), Hsum


def poly_add(P, Q, sgn=1.0):
    out = dict(P)
    for k, v in Q.items():
        nv = out.get(k, 0j) + sgn * v
        if abs(nv) > 1e-16:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def poly_mul_lin(P, lin_vec, const=0j):
    out = {}
    if abs(const) > 1e-16:
        for k, v in P.items():
            out[k] = v * const
    for i in range(4):
        c = lin_vec[i]
        if abs(c) < 1e-16:
            continue
        for k, v in P.items():
            nk = list(k)
            nk[i] += 1
            nk = tuple(nk)
            out[nk] = out.get(nk, 0j) + v * c
    return {k: v for k, v in out.items() if abs(v) > 1e-16}


def poly_mul(P, Q):
    out = {}
    for k1, v1 in P.items():
        for k2, v2 in Q.items():
            k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2], k1[3] + k2[3])
            out[k] = out.get(k, 0j) + v1 * v2
    return {k: v for k, v in out.items() if abs(v) > 1e-16}


def poly_shift(P, shift4):
    out = {}
    for exps, coeff in P.items():
        cur = {(0, 0, 0, 0): coeff}
        for idx, (deg, sv) in enumerate(zip(exps, shift4)):
            if deg == 0:
                continue
            nxt = {}
            for k_deg in range(deg + 1):
                bc = math.comb(deg, k_deg) * (sv ** (deg - k_deg))
                if abs(bc) < 1e-16:
                    continue
                for mk, mv in cur.items():
                    nk = list(mk)
                    nk[idx] += k_deg
                    nk = tuple(nk)
                    nxt[nk] = nxt.get(nk, 0j) + mv * bc
            cur = nxt
        for mk, mv in cur.items():
            out[mk] = out.get(mk, 0j) + mv
    return {k: v for k, v in out.items() if abs(v) > 1e-16}


def poly_apply_Green(P, Ha, Hb):
    ea, Ua = eig2_herm(Ha)
    eb, Ub = eig2_herm(Hb)
    M_f = [[0j] * 4 for _ in range(4)]
    M_b = [[0j] * 4 for _ in range(4)]
    for i in range(2):
        for j in range(2):
            M_f[i][j] = Ua[i][j].conjugate()
            M_f[2 + i][2 + j] = Ub[i][j].conjugate()
            M_b[i][j] = Ua[j][i]
            M_b[2 + i][2 + j] = Ub[j][i]

    def lin_sub(poly, M):
        out = {}
        for exps, coeff in poly.items():
            cur = {(0, 0, 0, 0): coeff}
            for i, deg in enumerate(exps):
                for _ in range(deg):
                    cur = poly_mul_lin(cur, M[i], 0j)
            out = poly_add(out, cur, 1.0)
        return out

    Pu = lin_sub(P, M_f)
    Pu_G = {}
    eigs4 = [ea[0], ea[1], eb[0], eb[1]]
    for exps, coeff in Pu.items():
        if exps == (0, 0, 0, 0):
            continue
        denom = sum(exps[k] * eigs4[k] for k in range(4))
        assert denom > 1e-9
        Pu_G[exps] = coeff / denom
    return lin_sub(Pu_G, M_b)


def make_Theta_poly(Ha, Hb, ca, cb, z_curr_a, z_curr_b, mode="k23"):
    A = solve_Theta_A(Ha, Hb, mode)
    da = [z_curr_a[i].conjugate() - ca[i].conjugate() for i in range(2)]
    db = [z_curr_b[i].conjugate() - cb[i].conjugate() for i in range(2)]
    P = {}
    for r in range(2):
        for s in range(2):
            ars = A[r][s]
            if abs(ars) < 1e-16:
                continue
            t = {(0, 0, 0, 0): ars * da[r] * db[s]}
            k1 = [0, 0, 0, 0]
            k1[r] = 1
            t[tuple(k1)] = ars * db[s]
            k2 = [0, 0, 0, 0]
            k2[2 + s] = 1
            t[tuple(k2)] = ars * da[r]
            k12 = [0, 0, 0, 0]
            k12[r] = 1
            k12[2 + s] = 1
            t[tuple(k12)] = ars
            P = poly_add(P, t, 1.0)
    return P


def chain_massey_exact(Ha_list, Hb_list, ca_list, cb_list, mode="k23", sgn=+1.0):
    n = len(Ha_list)
    z_a, H_a, z_b, H_b = {}, {}, {}, {}
    for i in range(n):
        for j in range(i, n):
            if j == i:
                z_a[(i, i)], H_a[(i, i)] = ca_list[i], Ha_list[i]
                z_b[(i, i)], H_b[(i, i)] = cb_list[i], Hb_list[i]
            else:
                za, Ha = peak_4d(Ha_list[i : j + 1], ca_list[i : j + 1])
                zb, Hb = peak_4d(Hb_list[i : j + 1], cb_list[i : j + 1])
                z_a[(i, j)], H_a[(i, j)] = za, Ha
                z_b[(i, j)], H_b[(i, j)] = zb, Hb

    def shift_vec(src, dst):
        return [
            z_a[dst][0].conjugate() - z_a[src][0].conjugate(),
            z_a[dst][1].conjugate() - z_a[src][1].conjugate(),
            z_b[dst][0].conjugate() - z_b[src][0].conjugate(),
            z_b[dst][1].conjugate() - z_b[src][1].conjugate(),
        ]

    Phi2, h2 = {}, {}
    for i in range(n - 1):
        T1 = make_Theta_poly(Ha_list[i], Hb_list[i], ca_list[i], cb_list[i], z_a[(i, i + 1)], z_b[(i, i + 1)], mode)
        T2p = make_Theta_poly(
            Ha_list[i + 1], Hb_list[i + 1], ca_list[i + 1], cb_list[i + 1], z_a[(i, i + 1)], z_b[(i, i + 1)], mode
        )
        S = poly_add(T1, T2p, sgn)
        Phi2[(i, i + 1)] = S.get((0, 0, 0, 0), 0j)
        h2[(i, i + 1)] = poly_apply_Green(S, H_a[(i, i + 1)], H_b[(i, i + 1)])

    m3, h3 = {}, {}
    for i in range(n - 2):
        L = poly_shift(h2[(i, i + 1)], shift_vec((i, i + 1), (i, i + 2)))
        R = poly_shift(h2[(i + 1, i + 2)], shift_vec((i + 1, i + 2), (i, i + 2)))
        S3_p = poly_add(L, R, -1.0)
        m3[(i, i + 2)] = S3_p.get((0, 0, 0, 0), 0j)
        h3[(i, i + 2)] = poly_apply_Green(S3_p, H_a[(i, i + 2)], H_b[(i, i + 2)])

    m4_lin, m4_quad = {}, {}
    if n >= 4:
        for i in range(n - 3):
            L3 = poly_shift(h3[(i, i + 2)], shift_vec((i, i + 2), (i, i + 3)))
            R3 = poly_shift(h3[(i + 1, i + 3)], shift_vec((i + 1, i + 3), (i, i + 3)))
            S4_lin = poly_add(L3, R3, -1.0)
            m4_lin[(i, i + 3)] = S4_lin.get((0, 0, 0, 0), 0j)
            H_L = poly_shift(h2[(i, i + 1)], shift_vec((i, i + 1), (i, i + 3)))
            H_R = poly_shift(h2[(i + 2, i + 3)], shift_vec((i + 2, i + 3), (i, i + 3)))
            S4_q = poly_mul(H_L, H_R)
            m4_quad[(i, i + 3)] = -S4_q.get((0, 0, 0, 0), 0j)

    return Phi2, m3, m4_lin, m4_quad


def gen_centers(n, seed_offset=0):
    cas, cbs = [], []
    for j in range(n):
        t = j + 1 + seed_offset
        cas.append(
            [
                complex(0.11 * math.sin(1.7 * t), 0.19 * math.cos(2.3 * t)),
                complex(-0.17 * math.cos(1.3 * t), 0.13 * math.sin(2.9 * t)),
            ]
        )
        cbs.append(
            [
                complex(0.21 * math.cos(1.9 * t), -0.14 * math.sin(2.1 * t)),
                complex(0.16 * math.sin(2.7 * t), 0.18 * math.cos(1.1 * t)),
            ]
        )
    return cas, cbs


def make_symmetric_Ek(m_sq):
    """Build compact unit-multiplicity symmetric complex E^*_conn(4k) with k = 2*m_sq per subset."""
    pairs_base = [
        (2, 1, 1, 1),
        (4, 1, 1, 2),
        (6, 1, 1, 3),
        (2, 3, 3, 1),
        (4, 3, 3, 2),
        (8, 1, 1, 4),
    ]
    L1_pairs, L2_pairs = [], []
    if m_sq % 2 == 1:
        L1_pairs += [
            ((Fraction(2), Fraction(0)), (Fraction(3), Fraction(0))),
            ((Fraction(4), Fraction(0)), (Fraction(3), Fraction(0))),
            ((Fraction(0), Fraction(3)), (Fraction(0), Fraction(3))),
        ]
        L2_pairs += [
            ((Fraction(2), Fraction(0)), (Fraction(1), Fraction(0))),
            ((Fraction(4), Fraction(0)), (Fraction(1), Fraction(0))),
            ((Fraction(0), Fraction(1)), (Fraction(0), Fraction(3))),
        ]
        rem = (m_sq - 3) // 2
    else:
        rem = m_sq // 2
    for idx in range(rem):
        a, b, c, d = pairs_base[idx]
        for sg in (+1, -1):
            L1_pairs.append(((Fraction(a), Fraction(sg * b)), (Fraction(3 * c), Fraction(sg * 3 * d))))
            L2_pairs.append(((Fraction(a), Fraction(sg * b)), (Fraction(c), Fraction(sg * d))))

    a0_mid, a0_L2 = 30, 60
    b0_mid, b0_L2 = 4, 8
    L1p, L1n, L2p, L2n = [], [], [], []
    for av, bv in L1_pairs:
        for sa in (+1, -1):
            for sb in (+1, -1):
                pa = (K0, (sa * av[0], sa * av[1]), K0)
                pb = (K0, (sb * bv[0], sb * bv[1]), K0)
                (L1p if sa * sb > 0 else L1n).append((pa, pb, +1 if sa * sb > 0 else -1))
    for av, bv in L2_pairs:
        for sa in (+1, -1):
            for sb in (+1, -1):
                pa = ((Fraction(a0_L2), Fraction(0)), K0, (sa * av[0], sa * av[1]))
                pb = ((Fraction(b0_L2), Fraction(0)), K0, (sb * bv[0], sb * bv[1]))
                (L2p if -sa * sb > 0 else L2n).append((pa, pb, +1 if -sa * sb > 0 else -1))
    s0_a = ((Fraction(a0_mid), Fraction(0)), K0, K0)
    s0_b = ((Fraction(b0_mid), Fraction(0)), K0, K0)
    k = 2 * m_sq
    tot_a0 = k * a0_L2
    tot_b0 = k * b0_L2
    Na = 3 * tot_a0 + 200
    Nb = tot_b0 + 10
    return L1p, L1n, L2p, L2n, s0_a, s0_b, Na, Nb


def make_asymmetric_E4_24():
    """Build compact asymmetric 56-twist complex E^*_conn(4, 24) with n1=4, n2=24."""
    L1_p = [
        ((Fraction(15), Fraction(6)), (Fraction(8), Fraction(10))),
        ((Fraction(15), Fraction(-6)), (Fraction(8), Fraction(-10))),
    ]
    L2_p = []
    for a, b, c, d in [(2, 1, 1, 1), (4, 1, 1, 2), (6, 1, 1, 3), (2, 3, 3, 1), (4, 3, 3, 2), (2, 5, 5, 1)]:
        for sg in (+1, -1):
            L2_p.append(((Fraction(a), Fraction(sg * b)), (Fraction(c), Fraction(sg * d))))
    L1p, L1n, L2p, L2n = [], [], [], []
    for av, bv in L1_p:
        for sa in (+1, -1):
            for sb in (+1, -1):
                pa = (K0, (sa * av[0], sa * av[1]), K0)
                pb = (K0, (sb * bv[0], sb * bv[1]), K0)
                (L1p if sa * sb > 0 else L1n).append((pa, pb, +1 if sa * sb > 0 else -1))
    for av, bv in L2_p:
        for sa in (+1, -1):
            for sb in (+1, -1):
                pa = ((Fraction(60), Fraction(0)), K0, (sa * av[0], sa * av[1]))
                pb = ((Fraction(8), Fraction(0)), K0, (sb * bv[0], sb * bv[1]))
                (L2p if -sa * sb > 0 else L2n).append((pa, pb, +1 if -sa * sb > 0 else -1))
    s0_a = ((Fraction(30), Fraction(0)), K0, K0)
    s0_b = ((Fraction(4), Fraction(0)), K0, K0)
    # tot_a0 = 4*30 + 24*30 = 840 -> Na = 2600 > 3*840; tot_b0 = 4*4 + 24*4 = 112 -> Nb = 30 (5*30 > 112)
    return L1p, L1n, L2p, L2n, s0_a, s0_b, 2600, 30


def verify_complex_ch_axbt_positivity(L1p, L1n, L2p, L2n, s0_a, s0_b, Na, Nb):
    twists = L1p + L1n + L2p + L2n
    assert len({(pa, pb) for pa, pb, _ in twists}) == len(twists)
    assert all(w in (+1, -1) for _, _, w in twists)

    rays = [(1, 1, 0), (1, -1, 0), (2, 1, 1)]

    def ap(c1, c2, c3):
        return tuple((Fraction(Na * (c1 * rays[0][k] + c2 * rays[1][k] + c3 * rays[2][k])), Fraction(0)) for k in range(3))

    def bp(d0):
        return ((Fraction(Nb * d0), Fraction(0)), K0, K0)

    verts_K = [
        (+1, ap(0, 0, 0), bp(0)),
        (-2, ap(1, 0, 0), bp(2)),
        (-3, ap(0, 1, 0), bp(3)),
        (-2, ap(0, 0, 1), bp(2)),
        (+11, ap(1, 1, 0), bp(6)),
        (+7, ap(1, 0, 1), bp(5)),
        (+11, ap(0, 1, 1), bp(6)),
        (-1, ap(1, 1, 1), bp(9)),
    ]

    CH = [[K0] * 25 for _ in range(25)]
    for pa_t, pb_t, wt in twists:
        for mv, va, vb in verts_K:
            pa = tuple(addK(pa_t[k], va[k]) for k in range(3))
            pb = tuple(addK(pb_t[k], vb[k]) for k in range(3))
            ea, eb = exp25_K(pa, 1), exp25_K(pb, 68)
            coeff = Fraction(wt * mv)
            for r in range(25):
                for c in range(25):
                    if deg_idx(r) + deg_idx(c) <= 2:
                        CH[r][c] = addK(CH[r][c], scaleK(coeff, mulK(ea[r], eb[c])))

    assert all(CH[r][c] == K0 for r in range(25) for c in range(25) if deg_idx(r) + deg_idx(c) in (0, 1))
    nz2 = {(r, c): CH[r][c] for r in range(25) for c in range(25) if deg_idx(r) + deg_idx(c) == 2 and CH[r][c] != K0}
    cW = -int(nz2[(3, 3)][0].numerator)
    assert cW > 0 and nz2 == {
        (2, 2): (Fraction(3 * cW), Fraction(0)),
        (3, 3): (Fraction(-cW), Fraction(0)),
        (10, 10): (Fraction(3 * cW), Fraction(0)),
        (15, 15): (Fraction(-cW), Fraction(0)),
    }

    def deg2_axbt_nz(tw_list):
        res = {}
        for pl_nm, sgn in [("v1", +1), ("v2", -1)]:
            for mode in ("k23", "k14"):
                out = [[0] * 4 for _ in range(4)]
                for pa_t, pb_t, wt in tw_list:
                    for mv, va, vb in verts_K:
                        pa = tuple(addK(pa_t[k], va[k]) for k in range(3))
                        pb = tuple(addK(pb_t[k], vb[k]) for k in range(3))
                        c0, c1, c2 = eval_K_fp(pa, sgn)
                        d0, d1, d2 = eval_K_fp(pb, sgn)
                        A4 = [(1, 0), (0, 1), ((-(c1 + S3_P * c2)) % P2, c0), ((-c0) % P2, (c1 - S3_P * c2) % P2)]
                        B4 = [(1, 0), (0, 1), ((-(d1 + S3_P * d2)) % P2, d0), ((-68 * d0) % P2, (d1 - S3_P * d2) % P2)]
                        rij = (wt * mv) % P2
                        if mode == "k23":
                            x00, x01 = (rij * (-c1 + S3_P * c2)) % P2, 0
                            x10, x11 = (rij * (-c0 + d0)) % P2, (rij * (d1 + S3_P * d2)) % P2
                        else:
                            x00, x01 = (rij * (d1 - S3_P * d2) * INV68_P) % P2, (rij * (-c0 + d0)) % P2
                            x10, x11 = 0, (rij * (-c1 - S3_P * c2)) % P2
                        for ra in range(4):
                            t0 = (A4[ra][0] * x00 + A4[ra][1] * x10) % P2
                            t1 = (A4[ra][0] * x01 + A4[ra][1] * x11) % P2
                            for rb in range(4):
                                if ra < 2 or rb < 2:
                                    out[ra][rb] = (out[ra][rb] + t0 * B4[rb][0] + t1 * B4[rb][1]) % P2
                res[f"{pl_nm}_{mode}"] = sum(1 for r in range(4) for c in range(4) if (r < 2 or c < 2) and out[r][c] != 0)
        return res

    axbt_ok = deg2_axbt_nz(twists)
    assert all(v == 0 for v in axbt_ok.values())
    tw_fault = [(twists[0][0], twists[0][1], twists[0][2] + 1)] + twists[1:]
    axbt_fault = deg2_axbt_nz(tw_fault)
    assert all(v >= 6 for v in axbt_fault.values())

    psi_s = [(tuple(subK(s0_a[k], pa[k]) for k in range(3)), tuple(subK(s0_b[k], pb[k]) for k in range(3))) for pa, pb, _ in L1p]
    phi_s = [(tuple(subK(pa[k], s0_a[k]) for k in range(3)), tuple(subK(pb[k], s0_b[k]) for k in range(3))) for pa, pb, _ in L2n]
    assert all(is_psd_Ha(da) and is_psd_Hb(db) for da, db in psi_s + phi_s)

    sum_psi_a = [K0, K0, K0]
    sum_psi_b = [K0, K0, K0]
    for da, db in psi_s:
        for k in range(3):
            sum_psi_a[k] = addK(sum_psi_a[k], da[k])
            sum_psi_b[k] = addK(sum_psi_b[k], db[k])
    sum_phi_a = [K0, K0, K0]
    sum_phi_b = [K0, K0, K0]
    for da, db in phi_s:
        for k in range(3):
            sum_phi_a[k] = addK(sum_phi_a[k], da[k])
            sum_phi_b[k] = addK(sum_phi_b[k], db[k])
    assert sum_psi_a[1] == K0 and sum_psi_a[2] == K0 and sum_phi_a[1] == K0 and sum_phi_a[2] == K0
    tot_a0 = int((sum_psi_a[0][0] + sum_phi_a[0][0]).numerator)
    tot_b0 = int((sum_psi_b[0][0] + sum_phi_b[0][0]).numerator)
    w2_faces = [((Na * 2, 0, 0), Nb * 6), ((Na * 3, Na * 2, Na * 1), Nb * 5), ((Na * 3, 0, Na * 1), Nb * 6)]
    for wa, wb in w2_faces:
        ra = ((Fraction(wa[0] - tot_a0), Fraction(0)), (Fraction(wa[1]), Fraction(0)), (Fraction(wa[2]), Fraction(0)))
        rb = ((Fraction(wb - tot_b0), Fraction(0)), K0, K0)
        assert is_psd_Ha(ra) and is_psd_Hb(rb)

    return {
        "total_distinct_unit_twists": len(twists),
        "layer_counts_L1p_L1n_L2p_L2n": [len(L1p), len(L1n), len(L2p), len(L2n)],
        "K_base_scaling_Na_Nb": [Na, Nb],
        "ch2_W1_plus_W2_scale_c": cW,
        "deg_le_2_AXBT_nonzero": axbt_ok,
        "planted_fault_twist0_plus1_AXBT_nonzero": axbt_fault,
        "cumulative_halfstep_sum_a0_b0": [tot_a0, tot_b0],
        "all_3face_residuals_strictly_PSD": True,
    }


def verify_global_delta_and_end_rect(L1p, L1n, L2p, L2n, s0_a, s0_b, Na, Nb, C_F, C_B12_list, C_B11, C_B22, C_B21):
    """Verify exact global pointwise delta_tot^2 = 0 (across ALL r independent cocycle blocks C_B12_list)
    and exact dim End_{theta, slope-pres}(E^*_conn) = 1 for arbitrary (n1, n2) layer sizes."""
    n1, n2 = len(L1p), len(L2n)
    za_pt, zb_pt = [0.19 + 0.31j, -0.23 + 0.17j], [0.37 + 0.29j, -0.13 + 0.41j]

    psi_v = []
    for pa, pb, _ in L1p:
        da = tuple(subK(s0_a[k], pa[k]) for k in range(3))
        db = tuple(subK(s0_b[k], pb[k]) for k in range(3))
        val = eval_2d_theta(Ha_mat(*eval_pt_real(da, +1)), za_pt) * eval_2d_theta(Hb_mat(*eval_pt_real(db, +1)), zb_pt)
        assert abs(val) > 1e-4
        psi_v.append(val)
    phi_v = []
    for pa, pb, _ in L2n:
        da = tuple(subK(pa[k], s0_a[k]) for k in range(3))
        db = tuple(subK(pb[k], s0_b[k]) for k in range(3))
        val = eval_2d_theta(Ha_mat(*eval_pt_real(da, +1)), za_pt) * eval_2d_theta(Hb_mat(*eval_pt_real(db, +1)), zb_pt)
        assert abs(val) > 1e-4
        phi_v.append(val)
    eta0 = eval_2d_theta(Ha_mat(max(10, 2 * Na - (n1 + n2) * int(s0_a[0][0].numerator)), 0, 0), za_pt)
    eta11 = [eval_2d_theta(Ha_mat(Na, 0, 0), [za_pt[0] + 0.03 * j, za_pt[1]]) for j in range(n1)]
    eta22 = [eval_2d_theta(Ha_mat(Na, 0, 0), [za_pt[0], za_pt[1] + 0.03 * i]) for i in range(n2)]

    def prod_except(arr, idx):
        p = 1 + 0j
        for k, v in enumerate(arr):
            if k != idx:
                p *= v
        return p

    # F21: n2 x n1; B12_alpha: n1 x n2; B11: n1 x n1; B22: n2 x n2; B21: n2 x n1
    F21 = [[C_F[j][i] * phi_v[j] * psi_v[i] for i in range(n1)] for j in range(n2)]
    B12_blocks = [
        [[CB[i][j] * eta0 * prod_except(phi_v, j) * prod_except(psi_v, i) for j in range(n2)] for i in range(n1)]
        for CB in C_B12_list
    ]
    B11 = [[C_B11[i][j] * eta11[j] * prod_except(psi_v, i) for j in range(n1)] for i in range(n1)]
    B22 = [[C_B22[i][j] * eta22[i] * prod_except(phi_v, j) for j in range(n2)] for i in range(n2)]
    B21 = [[C_B21[i][j] * eta0 for j in range(n1)] for i in range(n2)]

    min_entry = min(min(abs(x) for row in M for x in row) for M in [F21, B11, B22, B21] + B12_blocks)
    assert min_entry > 1e-6

    def mat_max_prod(A, B):
        rA, cA, cB = len(A), len(A[0]), len(B[0])
        assert cA == len(B)
        return max(abs(sum(A[i][k] * B[k][j] for k in range(cA))) for i in range(rA) for j in range(cB))

    max_quad_err = max(mat_max_prod(F21, B11), mat_max_prod(B22, F21))
    for B12 in B12_blocks:
        max_quad_err = max(max_quad_err, mat_max_prod(B12, F21), mat_max_prod(F21, B12))
    assert max_quad_err < 1e-11

    # Planted fault: flip sign of B12_blocks[0][0][0]
    B12_bad = [row[:] for row in B12_blocks[0]]
    B12_bad[0][0] = -B12_bad[0][0]
    err_fault_BF = mat_max_prod(B12_bad, F21)
    assert err_fault_BF > 1e-4

    # Exact dim End_{theta, slope-pres}(E^*_conn) = 1
    # Vertices: 0..n1-1 = L1+, n1..n1+n2-1 = L2+, n1+n2..2n1+n2-1 = L1-, 2n1+n2..2n1+2n2-1 = L2-
    n_tot = 2 * n1 + 2 * n2
    off_L1p, off_L2p, off_L1n, off_L2n = 0, n1, n1 + n2, 2 * n1 + n2

    def end_dim(blocks_list):
        eqs = []
        for src_off, dst_off, M in blocks_list:
            for r in range(len(M)):
                for c in range(len(M[0])):
                    if abs(M[r][c]) > 1e-12:
                        row = [0j] * n_tot
                        row[dst_off + r] = 1 + 0j
                        row[src_off + c] = -1 + 0j
                        eqs.append(row)
        _, nb = nullspace_stable(eqs, row_normalize=False)
        return len(nb)

    all_blocks = [
        (off_L1p, off_L2n, F21),
        (off_L2n, off_L1p, B12_blocks[0]),
        (off_L1n, off_L1p, B11),
        (off_L2n, off_L2p, B22),
        (off_L1n, off_L2p, B21),
    ]
    dim_end = end_dim(all_blocks)
    dim_end_disconn = end_dim(all_blocks[:3])
    assert dim_end == 1 and dim_end_disconn == 1 + n2

    return {
        "n_summands": n_tot,
        "n_independent_B_cocycles": len(C_B12_list),
        "min_cross_block_entry_abs": round(min_entry, 6),
        "pointwise_max_BF_FB_err": max_quad_err,
        "planted_fault_B12_sign_flip_err": err_fault_BF,
        "dim_End_theta_slope_pres": dim_end,
        "planted_fault_disconnected_dim_End_theta": dim_end_disconn,
    }


def verify_frontier1_fbf_loop_massey(C_tab, D_tab) -> dict:
    # 1) Build K^2 = (11, 7, 11) and 59-D backward cocycle space ker(M_B), proving 0 coboundaries inside ker(M_B)!
    M_f12 = [[C_tab[(2, 4)][j // 4][j % 4][r] if j < 8 else C_tab[(3, 3)][(j - 8) // 3][(j - 8) % 3][r] for j in range(17)] for r in range(6)]
    _, null12 = nullspace_stable(M_f12, row_normalize=False)
    M_f13 = [[C_tab[(2, 3)][j // 3][j % 3][r] if j < 6 else C_tab[(2, 3)][(j - 6) // 3][(j - 6) % 3][r] for j in range(12)] for r in range(5)]
    _, null13 = nullspace_stable(M_f13, row_normalize=False)
    M_f23 = [[C_tab[(3, 3)][j // 3][j % 3][r] if j < 9 else C_tab[(2, 4)][(j - 9) // 4][(j - 9) % 4][r] for j in range(17)] for r in range(6)]
    _, null23 = nullspace_stable(M_f23, row_normalize=False)

    r12, r13, r23 = 11, 7, 11
    rows12, rows13, rows23 = null12[:r12], null13[:r13], null23[:r23]
    n_u2 = 3 * r12 + 4 * r13 + 3 * r23
    eqs_d2 = []
    for m1 in range(2):
        for mout in range(7):
            row = [0j] * n_u2
            for r in range(r12):
                for e1 in range(4):
                    a = rows12[r][m1 * 4 + e1]
                    for e2 in range(3):
                        row[r * 3 + e2] += a * C_tab[(4, 3)][e1][e2][mout]
            for r in range(r13):
                for e1 in range(3):
                    a = rows13[r][m1 * 3 + e1]
                    for e2 in range(4):
                        row[3 * r12 + r * 4 + e2] += a * C_tab[(3, 4)][e1][e2][mout]
            eqs_d2.append(row)
    for m2 in range(3):
        for mout in range(6):
            row = [0j] * n_u2
            for r in range(r12):
                for e1 in range(3):
                    a = rows12[r][8 + m2 * 3 + e1]
                    for e2 in range(3):
                        row[r * 3 + e2] += a * C_tab[(3, 3)][e1][e2][mout]
            for r in range(r23):
                for e1 in range(3):
                    a = rows23[r][m2 * 3 + e1]
                    for e2 in range(3):
                        row[3 * r12 + 4 * r13 + r * 3 + e2] += a * C_tab[(3, 3)][e1][e2][mout]
            eqs_d2.append(row)
    for m3 in range(2):
        for mout in range(7):
            row = [0j] * n_u2
            for r in range(r13):
                for e1 in range(3):
                    a = rows13[r][6 + m3 * 3 + e1]
                    for e2 in range(4):
                        row[3 * r12 + r * 4 + e2] += a * C_tab[(3, 4)][e1][e2][mout]
            for r in range(r23):
                for e1 in range(4):
                    a = rows23[r][9 + m3 * 4 + e1]
                    for e2 in range(3):
                        row[3 * r12 + 4 * r13 + r * 3 + e2] += a * C_tab[(4, 3)][e1][e2][mout]
            eqs_d2.append(row)

    _, null_d2 = nullspace_stable(eqs_d2, tol=1e-9, row_normalize=False)
    sol4_can = [sum((k + 1) * null_d2[k][j] for k in range(len(null_d2))) for j in range(n_u2)]
    nm4 = math.sqrt(sum(abs(x) ** 2 for x in sol4_can))
    sol4_can = [x / nm4 for x in sol4_can]

    M_B = [[0j] * 67 for _ in range(8)]
    for mout in range(8):
        for r in range(11):
            for kb in range(5):
                M_B[mout][r * 5 + kb] = sum(sol4_can[r * 3 + e] * C_tab[(3, 5)][e][kb][mout] for e in range(3))
        for m3 in range(2):
            for kb in range(6):
                M_B[mout][55 + m3 * 6 + kb] = -C_tab[(2, 6)][m3][kb][mout]
    rk_B, null_B = nullspace_stable(M_B, row_normalize=False)
    assert rk_B == 8 and len(null_B) == 59

    # Exact proof: 0 coboundaries d_K^1 o h^1 lie inside (F13=0, F23=0) -> all 59 dims of ker(M_B) are non-coboundary!
    cob_cols = []
    for col_h in range(8):
        out_f13 = [0j] * (7 * 4)
        out_f23 = [0j] * (11 * 5)
        if col_h < 2:
            m1, kh = col_h, 0
            for r in range(7):
                for e1 in range(3):
                    a = rows13[r][m1 * 3 + e1]
                    for mout in range(4):
                        out_f13[r * 4 + mout] += a * C_tab[(3, 1)][e1][kh][mout]
        else:
            m2, kh = divmod(col_h - 2, 2)
            for r in range(11):
                for e1 in range(3):
                    a = rows23[r][m2 * 3 + e1]
                    for mout in range(5):
                        out_f23[r * 5 + mout] += a * C_tab[(3, 2)][e1][kh][mout]
        cob_cols.append(out_f13 + out_f23)
    M_cob = [[cob_cols[c][r] for c in range(8)] for r in range(len(cob_cols[0]))]
    rk_cob, nb_cob = nullspace_stable(M_cob, row_normalize=False)
    assert rk_cob == 8 and len(nb_cob) == 0

    # Precompute T0, T1 maps on the 59-D basis null_B (into C^8 = H^0(A_b, L_8))
    T0_B1 = [[0j] * 59 for _ in range(8)]
    T1_B1 = [[0j] * 59 for _ in range(8)]
    T0_B2 = [[0j] * 59 for _ in range(8)]
    T1_B2 = [[0j] * 59 for _ in range(8)]
    for a in range(59):
        bv = null_B[a]
        for mout in range(8):
            s01 = s11 = s02 = s12 = 0j
            for r in range(11):
                for kb in range(5):
                    c = bv[r * 5 + kb]
                    if abs(c) < 1e-16:
                        continue
                    s01 += c * sum(sol4_can[r * 3 + e] * C_tab[(3, 5)][e][kb][mout] for e in range(3))
                    s11 += c * (8.0 / 15.0) * sum(sol4_can[r * 3 + e] * D_tab[(3, 5)][e][kb][mout] for e in range(3))
            for m3 in range(2):
                for kb in range(6):
                    c = bv[55 + m3 * 6 + kb]
                    if abs(c) < 1e-16:
                        continue
                    s02 += c * C_tab[(2, 6)][m3][kb][mout]
                    s12 += c * (8.0 / 12.0) * D_tab[(2, 6)][m3][kb][mout]
            T0_B1[mout][a], T1_B1[mout][a], T0_B2[mout][a], T1_B2[mout][a] = s01, s11, s02, s12
            assert abs(s01 - s02) < 1e-13

    # Pointwise im(d_K^1(z)) in C^{29} for non-coboundary distance verification of every B_alpha!
    z1, z2, zb = 0.19 + 0.31j, -0.23 + 0.17j, 0.37 + 0.29j
    om_bar = 0.5 - 0.5j * S3
    sa1 = eval_theta(1, 0, z1 + z2, TAU_OM)
    sa2 = eval_theta(1, 0, z1 - z2, TAU_OM)
    sa3 = eval_theta(2, 0, om_bar * z1 + z2, TAU_OM) + 0.5 * eval_theta(2, 1, om_bar * z1 + z2, TAU_OM)
    tb = {d: [eval_theta(d, m, zb, 1j) for m in range(d)] for d in (2, 3, 4, 5, 6)}
    d1_pt = [[0j] * 7 for _ in range(29)]
    for r in range(11):
        for m1 in range(2):
            d1_pt[r][m1] = sum(rows12[r][m1 * 4 + e] * tb[4][e] for e in range(4)) * sa2
        for m2 in range(3):
            d1_pt[r][2 + m2] = sum(rows12[r][8 + m2 * 3 + e] * tb[3][e] for e in range(3)) * sa1
    for r in range(7):
        for m1 in range(2):
            d1_pt[11 + r][m1] = sum(rows13[r][m1 * 3 + e] * tb[3][e] for e in range(3)) * sa3
        for m3 in range(2):
            d1_pt[11 + r][5 + m3] = sum(rows13[r][6 + m3 * 3 + e] * tb[3][e] for e in range(3)) * sa1
    for r in range(11):
        for m2 in range(3):
            d1_pt[18 + r][2 + m2] = sum(rows23[r][m2 * 3 + e] * tb[3][e] for e in range(3)) * sa3
        for m3 in range(2):
            d1_pt[18 + r][5 + m3] = sum(rows23[r][9 + m3 * 4 + e] * tb[4][e] for e in range(4)) * sa2
    Q_d1 = []
    for c in range(7):
        w = [d1_pt[r][c] for r in range(29)]
        for q in Q_d1:
            dp = sum(q[i].conjugate() * w[i] for i in range(29))
            w = [w[i] - dp * q[i] for i in range(29)]
        nm = math.sqrt(sum(abs(x) ** 2 for x in w))
        if nm > 1e-10:
            Q_d1.append([x / nm for x in w])
    assert len(Q_d1) == 6

    def ptwise_noncoboundary_dist(B67):
        b1_v = [sum(B67[r * 5 + kb] * tb[5][kb] for kb in range(5)) * (sa1 * sa2) if r < 11 else 0j for r in range(29)]
        nm_b1 = math.sqrt(sum(abs(x) ** 2 for x in b1_v))
        if nm_b1 < 1e-15:
            return 0.0
        b1_p = b1_v[:]
        for q in Q_d1:
            dp = sum(q[i].conjugate() * b1_p[i] for i in range(29))
            b1_p = [b1_p[i] - dp * q[i] for i in range(29)]
        return math.sqrt(sum(abs(x) ** 2 for x in b1_p)) / nm_b1

    # 2) Single-cocycle sharp threshold ladder across k = 6, 8, 10, 12, 14, 16, 18, 20!
    ca_tot, cb_tot = [0.03 + 0.15j, -0.11 + 0.09j], [0.15 - 0.07j, 0.09 + 0.13j]
    ca_d, cb_d = [0.3 + 0.2j, -0.1 + 0.4j], [0.1 - 0.3j, 0.5 + 0.1j]

    single_cocycle_ladder = {}
    saved_Ek = {}
    for m_sq in (3, 4, 5, 6, 7, 8, 9, 10):
        L1p, L1n, L2p, L2n, s0_a, s0_b, Na, Nb = make_symmetric_Ek(m_sq)
        k = len(L2n)
        cas_j, cbs_j = gen_centers(k, 0)
        src, out_F = L1p[-1], L2n[-1]
        row_bf = [1 + 0j] * k
        rows_p2, rows_m3, rows_m4l, rows_m4q, rows_m4t = [], [], [], [], []
        for sgn_pl in (+1, -1):
            for mode in ("k23", "k14"):
                Ha_d, Hb_d = Ha_mat(Na, Na, 0.0), Hb_mat(2.0 * Nb)
                da_F2 = tuple(subK(out_F[0][idx], src[0][idx]) for idx in range(3))
                db_F2 = tuple(subK(out_F[1][idx], src[1][idx]) for idx in range(3))
                Ha_F2, Hb_F2 = Ha_mat(*eval_pt_real(da_F2, sgn_pl)), Hb_mat(*eval_pt_real(db_F2, sgn_pl))
                r_p2, r_m3, r_m4l, r_m4q, r_m4t = [], [], [], [], []
                for j in range(k):
                    da1 = tuple(subK(L2n[j][0][idx], src[0][idx]) for idx in range(3))
                    db1 = tuple(subK(L2n[j][1][idx], src[1][idx]) for idx in range(3))
                    da2 = tuple(subK((Fraction(2 * Na if idx == 0 else 0), Fraction(0)), da1[idx]) for idx in range(3))
                    db2 = (subK((Fraction(6 * Nb), Fraction(0)), db1[0]), (-db1[1][0], -db1[1][1]), (-db1[2][0], -db1[2][1]))
                    Ha1, Hb1 = Ha_mat(*eval_pt_real(da1, sgn_pl)), Hb_mat(*eval_pt_real(db1, sgn_pl))
                    Ha2, Hb2 = Ha_mat(*eval_pt_real(da2, sgn_pl)), Hb_mat(*eval_pt_real(db2, sgn_pl))
                    Ha_t = [[Ha1[r][c] + Ha2[r][c] for c in range(2)] for r in range(2)]
                    Hb_t = [[Hb1[r][c] + Hb2[r][c] for c in range(2)] for r in range(2)]
                    c2a = mv2(inv2(Ha2), [mv2(Ha_t, ca_tot)[r] - mv2(Ha1, cas_j[j])[r] for r in range(2)])
                    c2b = mv2(inv2(Hb2), [mv2(Hb_t, cb_tot)[r] - mv2(Hb1, cbs_j[j])[r] for r in range(2)])
                    p2, m3, m4l, m4q = chain_massey_exact(
                        [Ha1, Ha2, Ha_F2, Ha_d],
                        [Hb1, Hb2, Hb_F2, Hb_d],
                        [cas_j[j], c2a, cas_j[-1], ca_d],
                        [cbs_j[j], c2b, cbs_j[-1], cb_d],
                        mode,
                        +1.0,
                    )
                    r_p2.append(p2[(0, 1)])
                    r_m3.append(m3[(0, 2)])
                    r_m4l.append(m4l[(0, 3)])
                    r_m4q.append(m4q[(0, 3)])
                    r_m4t.append(m4l[(0, 3)] + m4q[(0, 3)])
                rows_p2.append(r_p2)
                rows_m3.append(r_m3)
                rows_m4l.append(r_m4l)
                rows_m4q.append(r_m4q)
                rows_m4t.append(r_m4t)

        M_p2 = [row_bf] + rows_p2
        M_m3 = M_p2 + rows_m3
        M_m4t = M_m3 + rows_m4t
        M_m4s = M_m3 + rows_m4l + rows_m4q
        rk_p2, nb_p2 = nullspace_stable(M_p2, tol=1e-9, row_normalize=True)
        rk_m3, nb_m3 = nullspace_stable(M_m3, tol=1e-9, row_normalize=True)
        rk_m4t, nb_m4t = nullspace_stable(M_m4t, tol=1e-9, row_normalize=True)
        rk_m4s, nb_m4s = nullspace_stable(M_m4s, tol=1e-9, row_normalize=True)

        assert rk_p2 == min(5, k) and rk_m3 == min(9, k) and rk_m4t == min(13, k) and rk_m4s == min(17, k)
        entry = {
            "k_intermediates": k,
            "total_twists": 4 * k,
            "rk_null_BF_Phi2": [rk_p2, len(nb_p2)],
            "rk_null_plus_m3": [rk_m3, len(nb_m3)],
            "rk_null_plus_m4tot": [rk_m4t, len(nb_m4t)],
            "rk_null_plus_m4lin_m4quad_sep": [rk_m4s, len(nb_m4s)],
        }
        if k == 18:
            w18 = nb_m4s[0]
            min_w18 = min(abs(x) for x in w18)
            assert min_w18 > 0.01
            res18 = max(
                abs(sum(row[j] * w18[j] for j in range(18))) / max(1e-16, math.sqrt(sum(abs(x) ** 2 for x in row)))
                for row in M_m4s
            )
            w18_bad = w18[:-1] + [-w18[-1]]
            res18_bad = max(
                abs(sum(row[j] * w18_bad[j] for j in range(18))) / max(1e-16, math.sqrt(sum(abs(x) ** 2 for x in row)))
                for row in M_m4s
            )
            assert res18 < 1e-13 and res18_bad > 1e-2
            entry["w18_min_abs"] = round(min_w18, 6)
            entry["w18_max_rel_residual"] = res18
            entry["planted_fault_w18_sign_flip_rel_res"] = round(res18_bad, 6)
        single_cocycle_ladder[f"k{k}"] = entry
        if k in (10, 12, 14, 16, 18):
            saved_Ek[k] = (L1p, L1n, L2p, L2n, s0_a, s0_b, Na, Nb, nb_m3, nb_m4s)

    # 3) Exact Q(sqrt(2)) Chern character + deg<=2 A X B^T = 0 + 3-face PSD on key symmetric complexes!
    complex_ch_audits = {}
    for k in (12, 14, 18):
        L1p, L1n, L2p, L2n, s0_a, s0_b, Na, Nb, _, _ = saved_Ek[k]
        complex_ch_audits[f"E_conn_{4 * k}"] = verify_complex_ch_axbt_positivity(L1p, L1n, L2p, L2n, s0_a, s0_b, Na, Nb)

    # 4) Exact Multi-Cocycle Phase Transition (3r > 4 for m4_lin, 3r > 8 for m4_lin & m4_quad separately)
    #    at k = 12 (E^*_conn(48), r = 1..3) and k = 14 (E^*_conn(56), r = 1..5)!
    def analyze_multicocycle(k_val, max_r):
        L1p, L1n, L2p, L2n, s0_a, s0_b, Na, Nb, nb_w_raw, _ = saved_Ek[k_val]
        cas_j, cbs_j = gen_centers(k_val, 0)
        src, out_F = L1p[-1], L2n[-1]
        n_blk = min(max_r, len(nb_w_raw))
        # Apply deterministic unitary DFT rotation to nb_w_raw[:n_blk] so every basis weight w^(alpha)
        # is orthonormal in W_{BF,Phi2,m3} AND has strictly nonzero entries on all k_val intermediates!
        nb_w = []
        for a in range(n_blk):
            wv = [
                sum(
                    cmath.exp(2j * math.pi * (a * b + 0.17 * b) / n_blk) * nb_w_raw[b][j]
                    for b in range(n_blk)
                )
                / math.sqrt(n_blk)
                for j in range(k_val)
            ]
            assert min(abs(x) for x in wv) > 1e-4
            nb_w.append(wv)
        eqs_l, eqs_q = [], []
        C_cf_l, C_cf_q = [], []
        for sgn_pl in (+1, -1):
            for mode in ("k23", "k14"):
                ib = 0 if mode == "k23" else 1
                Ha_d2, Hb_d2 = Ha_mat(2 * Na, Na, Na), Hb_mat(3.0 * Nb)
                Ha_d0, Hb_d0 = Ha_mat(2 * Na, Na, Na), Hb_mat(2.0 * Nb)
                da_F2 = tuple(subK(out_F[0][idx], src[0][idx]) for idx in range(3))
                db_F2 = tuple(subK(out_F[1][idx], src[1][idx]) for idx in range(3))
                Ha_F2, Hb_F2 = Ha_mat(*eval_pt_real(da_F2, sgn_pl)), Hb_mat(*eval_pt_real(db_F2, sgn_pl))
                p1_l0, p1_l1, p1_q0, p1_q1, p2_l0, p2_l1, p2_q0, p2_q1 = [], [], [], [], [], [], [], []
                for j in range(k_val):
                    da1 = tuple(subK(L2n[j][0][idx], src[0][idx]) for idx in range(3))
                    db1 = tuple(subK(L2n[j][1][idx], src[1][idx]) for idx in range(3))
                    da2 = tuple(subK((Fraction(2 * Na if idx == 0 else 0), Fraction(0)), da1[idx]) for idx in range(3))
                    db2_1 = (subK((Fraction(6 * Nb), Fraction(0)), db1[0]), (-db1[1][0], -db1[1][1]), (-db1[2][0], -db1[2][1]))
                    db2_2 = (subK((Fraction(7 * Nb), Fraction(0)), db1[0]), (-db1[1][0], -db1[1][1]), (-db1[2][0], -db1[2][1]))
                    Ha1, Hb1 = Ha_mat(*eval_pt_real(da1, sgn_pl)), Hb_mat(*eval_pt_real(db1, sgn_pl))
                    Ha2 = Ha_mat(*eval_pt_real(da2, sgn_pl))
                    Hb2_1, Hb2_2 = Hb_mat(*eval_pt_real(db2_1, sgn_pl)), Hb_mat(*eval_pt_real(db2_2, sgn_pl))
                    Ha_t = [[Ha1[r][c] + Ha2[r][c] for c in range(2)] for r in range(2)]
                    c2a = mv2(inv2(Ha2), [mv2(Ha_t, ca_tot)[r] - mv2(Ha1, cas_j[j])[r] for r in range(2)])

                    Hb_t1 = [[Hb1[r][c] + Hb2_1[r][c] for c in range(2)] for r in range(2)]
                    c2b1 = mv2(inv2(Hb2_1), [mv2(Hb_t1, cb_tot)[r] - mv2(Hb1, cbs_j[j])[r] for r in range(2)])
                    v1s = []
                    for u_b in (0.0, 1.0, -1.0):
                        c2b_s = [c2b1[r] - (3.0 / 8.0) * u_b if r == ib else c2b1[r] for r in range(2)]
                        cd_s = [cb_d[r] + (5.0 / 8.0) * u_b if r == ib else cb_d[r] for r in range(2)]
                        _, _, m4l, m4q = chain_massey_exact(
                            [Ha1, Ha2, Ha_F2, Ha_d2],
                            [Hb1, Hb2_1, Hb_F2, Hb_d2],
                            [cas_j[j], c2a, cas_j[-1], ca_d],
                            [cbs_j[j], c2b_s, cbs_j[-1], cd_s],
                            mode,
                            +1.0,
                        )
                        v1s.append((m4l[(0, 3)], m4q[(0, 3)]))
                    p1_l0.append(v1s[0][0])
                    p1_l1.append(0.5 * (v1s[1][0] - v1s[2][0]))
                    p1_q0.append(v1s[0][1])
                    p1_q1.append(0.5 * (v1s[1][1] - v1s[2][1]))

                    Hb_t2 = [[Hb1[r][c] + Hb2_2[r][c] for c in range(2)] for r in range(2)]
                    c2b2 = mv2(inv2(Hb2_2), [mv2(Hb_t2, cb_tot)[r] - mv2(Hb1, cbs_j[j])[r] for r in range(2)])
                    v2s = []
                    for u_b in (0.0, 1.0, -1.0):
                        cd_s = [cb_d[r] + (6.0 / 8.0) * u_b if r == ib else cb_d[r] for r in range(2)]
                        c2b_s = [c2b2[r] - (2.0 / 8.0) * u_b if r == ib else c2b2[r] for r in range(2)]
                        _, _, m4l, m4q = chain_massey_exact(
                            [Ha_d0, Ha1, Ha2, Ha_F2],
                            [Hb_d0, Hb1, Hb2_2, Hb_F2],
                            [ca_d, cas_j[j], c2a, cas_j[-1]],
                            [cd_s, cbs_j[j], c2b_s, cbs_j[-1]],
                            mode,
                            +1.0,
                        )
                        v2s.append((m4l[(0, 3)], m4q[(0, 3)]))
                    p2_l0.append(v2s[0][0])
                    p2_l1.append(0.5 * (v2s[1][0] - v2s[2][0]))
                    p2_q0.append(v2s[0][1])
                    p2_q1.append(0.5 * (v2s[1][1] - v2s[2][1]))

                cl_row, cq_row = [], []
                for blk in range(n_blk):
                    wv = nb_w[blk]
                    cl_row.extend(
                        [
                            sum(wv[j] * (p1_l0[j] - p2_l0[j]) for j in range(k_val)),
                            sum(wv[j] * p1_l1[j] for j in range(k_val)),
                            -sum(wv[j] * p2_l1[j] for j in range(k_val)),
                        ]
                    )
                    cq_row.extend(
                        [
                            sum(wv[j] * (p1_q0[j] - p2_q0[j]) for j in range(k_val)),
                            sum(wv[j] * p1_q1[j] for j in range(k_val)),
                            -sum(wv[j] * p2_q1[j] for j in range(k_val)),
                        ]
                    )
                C_cf_l.append(cl_row)
                C_cf_q.append(cq_row)
                for mout in range(8):
                    rl, rq = [0j] * (n_blk * 59), [0j] * (n_blk * 59)
                    for blk in range(n_blk):
                        c0l, c1l, c2l = cl_row[3 * blk : 3 * blk + 3]
                        c0q, c1q, c2q = cq_row[3 * blk : 3 * blk + 3]
                        for a in range(59):
                            rl[blk * 59 + a] = c0l * T0_B1[mout][a] + c1l * T1_B1[mout][a] + c2l * T1_B2[mout][a]
                            rq[blk * 59 + a] = c0q * T0_B1[mout][a] + c1q * T1_B1[mout][a] + c2q * T1_B2[mout][a]
                    eqs_l.append(rl)
                    eqs_q.append(rq)

        table = {}
        best_tuple_sol = None
        for r_coc in range(1, n_blk + 1):
            sub_l = [row[: r_coc * 59] for row in eqs_l]
            sub_q = [row[: r_coc * 59] for row in eqs_q]
            rk_cf_l, _ = nullspace_stable([row[: 3 * r_coc] for row in C_cf_l], tol=1e-9, row_normalize=True)
            rk_cf_lq, _ = nullspace_stable([row[: 3 * r_coc] for row in (C_cf_l + C_cf_q)], tol=1e-9, row_normalize=True)
            rk_l, nb_l = nullspace_stable(sub_l, tol=1e-10, row_normalize=True)
            rk_lq, nb_lq = nullspace_stable(sub_l + sub_q, tol=1e-10, row_normalize=True)

            def inspect_sol(eqs, nb):
                # Project a deterministic full-support B^2 target vector onto the orthonormal nullspace nb
                # so the nontrivial B^2 != 0 channel is concentrated rather than diluted across Gram-Schmidt vectors!
                targ_b2 = [0j] * (r_coc * 59)
                for blk in range(r_coc):
                    t67 = [0j] * 55 + [complex(1.0 + 0.19 * j, 0.27 * ((j + blk) % 3 - 1)) for j in range(12)]
                    for a in range(59):
                        targ_b2[blk * 59 + a] = sum(null_B[a][j].conjugate() * t67[j] for j in range(67))
                proj = [0j] * (r_coc * 59)
                for v in nb:
                    dp = sum(v[idx].conjugate() * targ_b2[idx] for idx in range(r_coc * 59))
                    if abs(dp) > 1e-16:
                        for idx in range(r_coc * 59):
                            proj[idx] += dp * v[idx]
                nm_p = math.sqrt(sum(abs(x) ** 2 for x in proj))
                if nm_p < 1e-12:
                    best_v = nb[0]
                else:
                    best_v = [x / nm_p for x in proj]
                b2s, t0s = 0.0, 0.0
                for blk in range(r_coc):
                    coeffs = best_v[blk * 59 : (blk + 1) * 59]
                    B67 = [sum(coeffs[a] * null_B[a][j] for a in range(59)) for j in range(67)]
                    b2s += sum(abs(x) ** 2 for x in B67[55:])
                    t0s += sum(abs(sum(coeffs[a] * T0_B1[m][a] for a in range(59))) ** 2 for m in range(8))
                rel_res = max(
                    abs(sum(row[j] * best_v[j] for j in range(r_coc * 59)))
                    / max(1e-16, math.sqrt(sum(abs(x) ** 2 for x in row)))
                    for row in eqs
                )
                return best_v, math.sqrt(b2s), math.sqrt(t0s), rel_res

            v_l, b2_l, t0_l, res_l = inspect_sol(sub_l, nb_l)
            v_lq, b2_lq, t0_lq, res_lq = inspect_sol(sub_l + sub_q, nb_lq)
            if r_coc == 1:
                assert b2_l < 1e-9 and b2_lq < 1e-9 and rk_l == 19 and rk_lq == 19
            elif r_coc == 2:
                assert rk_l == 32 and b2_l > 0.03 and rk_lq == 38 and b2_lq < 1e-9
            elif r_coc == 3:
                assert rk_l == 32 and b2_l > 0.5 and rk_lq == 56 and b2_lq > 0.005 and t0_lq > 0.003 and res_lq < 1e-12
            else:
                assert rk_lq == 64 and b2_lq > 0.04 and t0_lq > 0.015 and res_lq < 1e-14

            rec = {
                "r_cocycles": r_coc,
                "n_vars_in_ker_MB": r_coc * 59,
                "coeff_rk_m4lin": rk_cf_l,
                "coeff_rk_m4lin_quad": rk_cf_lq,
                "m4lin_rk": rk_l,
                "m4lin_null": len(nb_l),
                "m4lin_max_B2_norm": round(b2_l, 6),
                "m4lin_dK2_B1_norm": round(t0_l, 6),
                "m4lin_rel_res": res_l,
                "m4lin_quad_rk": rk_lq,
                "m4lin_quad_null": len(nb_lq),
                "m4lin_quad_max_B2_norm": round(b2_lq, 6),
                "m4lin_quad_dK2_B1_norm": round(t0_lq, 6),
                "m4lin_quad_rel_res": res_lq,
            }
            if r_coc == n_blk:
                # Use the exact B^2-projected solution v_lq (plus small deterministic generic nullspace kick
                # so all r_coc cocycles B_1..B_r are strictly linearly independent, non-coboundary, with O(1) ||B1||, ||B2||, ||dB1||)!
                v_comb = [v_lq[j] + 0.15 * sum(((t + 1) * (1.0 + 0.2j * (t % 3)) / (r_coc + 1)) * nb_lq[t][j] for t in range(min(r_coc, len(nb_lq)))) for j in range(r_coc * 59)]
                nm_vc = math.sqrt(sum(abs(x) ** 2 for x in v_comb))
                v_comb = [x / nm_vc for x in v_comb]
                rel_vc = max(
                    abs(sum(row[j] * v_comb[j] for j in range(r_coc * 59)))
                    / max(1e-16, math.sqrt(sum(abs(x) ** 2 for x in row)))
                    for row in (sub_l + sub_q)
                )
                assert rel_vc < 1e-12
                # Planted fault: flip sign of last cocycle block!
                v_fault = v_comb[: (r_coc - 1) * 59] + [-x for x in v_comb[(r_coc - 1) * 59 :]]
                rel_fault = max(
                    abs(sum(row[j] * v_fault[j] for j in range(r_coc * 59)))
                    / max(1e-16, math.sqrt(sum(abs(x) ** 2 for x in row)))
                    for row in (sub_l + sub_q)
                )
                assert rel_fault > 1e-2
                B67_list = []
                per_coc_stats = []
                for blk in range(r_coc):
                    coeffs = v_comb[blk * 59 : (blk + 1) * 59]
                    B67 = [sum(coeffs[a] * null_B[a][j] for a in range(59)) for j in range(67)]
                    B67_list.append(B67)
                    nb1 = math.sqrt(sum(abs(x) ** 2 for x in B67[:55]))
                    nb2 = math.sqrt(sum(abs(x) ** 2 for x in B67[55:]))
                    t0n = math.sqrt(sum(abs(sum(coeffs[a] * T0_B1[m][a] for a in range(59))) ** 2 for m in range(8)))
                    dist_nc = ptwise_noncoboundary_dist(B67)
                    assert nb1 > 0.1 and nb2 > 1e-3 and t0n > 5e-4 and dist_nc > 0.8
                    per_coc_stats.append(
                        {
                            "norm_B1": round(nb1, 6),
                            "norm_B2": round(nb2, 6),
                            "norm_dK2_B1": round(t0n, 6),
                            "rel_dist_from_im_dK1": round(dist_nc, 6),
                        }
                    )
                # Verify all r_coc cocycles B_1..B_r are linearly independent in C^{67}!
                rk_indep, _ = nullspace_stable(B67_list, tol=1e-8, row_normalize=True)
                assert rk_indep == r_coc
                rec["combined_sol_rel_res"] = rel_vc
                rec["planted_fault_flip_last_cocycle_rel_res"] = round(rel_fault, 6)
                rec["cocycles_linearly_independent_rank"] = rk_indep
                rec["per_cocycle_stats"] = per_coc_stats
                best_tuple_sol = (nb_w[:r_coc], r_coc)
            table[f"r{r_coc}"] = rec
        return table, best_tuple_sol

    mc_k12, sol_mc12 = analyze_multicocycle(12, 3)
    mc_k14, sol_mc14 = analyze_multicocycle(14, 5)

    # 5) Assemble global pointwise delta_tot^2 = 0 and dim End_theta = 1 on:
    #    - E^*_conn(48) [k=12, r=3 multi-cocycle]
    #    - E^*_conn(56) [k=14, r=5 multi-cocycle]
    #    - E^*_conn(72) [k=18, r=1 single-cocycle w18]
    def build_sym_global_check(k_val, w_list):
        L1p, L1n, L2p, L2n, s0_a, s0_b, Na, Nb, _, _ = saved_Ek[k_val]
        v0 = [1 + 0.08j * (j + 1) for j in range(k_val)]
        beta = [1 + 0.06j * (i + 1) for i in range(k_val)]
        s_prev = sum(beta[i] for i in range(k_val - 1))
        alpha = [1 + 0j] * (k_val - 1) + [-s_prev / beta[k_val - 1]]
        C_F = [[v0[j] * beta[i] for i in range(k_val)] for j in range(k_val)]
        # Make each weight vector in w_list strictly all-nonzero by taking a non-degenerate basis rotation inside span(w_list)!
        # Note: each basis vector of W_{BF,Phi2,m3} already has nonzero entries, or mixing slightly preserves the exact span!
        C_B12_list = []
        for idx_w, wv in enumerate(w_list):
            # Ensure every entry of wv is nonzero (if any tiny, add 0 -> checked by assert min_entry > 1e-6!)
            u_w = [wv[j] / v0[j] for j in range(k_val)]
            scale_a = 1.0 + 0.17j * (idx_w + 1)
            C_B12_list.append([[scale_a * alpha[i] * u_w[j] for j in range(k_val)] for i in range(k_val)])
        C_B11 = [[alpha[i] * (1 + 0.15 * j) for j in range(k_val)] for i in range(k_val)]
        C_B22 = [[(1 + 0.15 * i) * (w_list[0][j] / v0[j]) for j in range(k_val)] for i in range(k_val)]
        C_B21 = [[complex(2.0 + (i == j) + 0.09 * (i - j)) for j in range(k_val)] for i in range(k_val)]
        return verify_global_delta_and_end_rect(L1p, L1n, L2p, L2n, s0_a, s0_b, Na, Nb, C_F, C_B12_list, C_B11, C_B22, C_B21)

    glob_48 = build_sym_global_check(12, sol_mc12[0])
    glob_56 = build_sym_global_check(14, sol_mc14[0])
    glob_72 = build_sym_global_check(18, [saved_Ek[18][9][0]])

    # 6) Symmetric all-source obstruction (4k + 1 > k) vs Asymmetric E^*_conn(4, 24) [56 twists] ALL 16/16 matrix entries!
    sym_all_src_obstruction = {}
    for k_test in (6, 12, 18):
        L1p, L1n, L2p, L2n, s0_a, s0_b, Na, Nb = make_symmetric_Ek(k_test // 2)
        cas_k, cbs_k = gen_centers(k_test, 0)
        dst = L1p[-1]
        M_as = [[1 + 0j] * k_test]
        for i_src in range(k_test):
            src = L1p[i_src]
            for sgn_pl in (+1, -1):
                for mode in ("k23", "k14"):
                    row = []
                    for j in range(k_test):
                        da1 = tuple(subK(L2n[j][0][idx], src[0][idx]) for idx in range(3))
                        db1 = tuple(subK(L2n[j][1][idx], src[1][idx]) for idx in range(3))
                        da2 = tuple(subK(addK((Fraction(2 * Na if idx == 0 else 0), Fraction(0)), dst[0][idx]), L2n[j][0][idx]) for idx in range(3))
                        db2 = tuple(subK(addK((Fraction(6 * Nb if idx == 0 else 0), Fraction(0)), dst[1][idx]), L2n[j][1][idx]) for idx in range(3))
                        Ha1, Hb1 = Ha_mat(*eval_pt_real(da1, sgn_pl)), Hb_mat(*eval_pt_real(db1, sgn_pl))
                        Ha2, Hb2 = Ha_mat(*eval_pt_real(da2, sgn_pl)), Hb_mat(*eval_pt_real(db2, sgn_pl))
                        Ha_t = [[Ha1[r][c] + Ha2[r][c] for c in range(2)] for r in range(2)]
                        Hb_t = [[Hb1[r][c] + Hb2[r][c] for c in range(2)] for r in range(2)]
                        c2a = mv2(inv2(Ha2), [mv2(Ha_t, ca_tot)[r] - mv2(Ha1, cas_k[j])[r] for r in range(2)])
                        c2b = mv2(inv2(Hb2), [mv2(Hb_t, cb_tot)[r] - mv2(Hb1, cbs_k[j])[r] for r in range(2)])
                        p2, _, _, _ = chain_massey_exact([Ha1, Ha2], [Hb1, Hb2], [cas_k[j], c2a], [cbs_k[j], c2b], mode, +1.0)
                        row.append(p2[(0, 1)])
                    M_as.append(row)
        rk_as, nb_as = nullspace_stable(M_as, tol=1e-9, row_normalize=True)
        assert rk_as == k_test and len(nb_as) == 0
        sym_all_src_obstruction[f"k{k_test}"] = {"eqs": 1 + 4 * k_test, "cols": k_test, "rk": rk_as, "nullity": len(nb_as)}

    # Asymmetric E^*_conn(4, 24) [56 twists]: exact Q(sqrt(2)) ch + coupled 67x72 solve killing ALL 16/16 matrix entries
    # (i', i) of (B_{12} F_{21} = 0, Phi_2 = 0) jointly with F_{21} B_{12} = 0 and dim End_theta = 1!
    L1p_a, L1n_a, L2p_a, L2n_a, s0_aa, s0_ab, Na_a, Nb_a = make_asymmetric_E4_24()
    asym_ch = verify_complex_ch_axbt_positivity(L1p_a, L1n_a, L2p_a, L2n_a, s0_aa, s0_ab, Na_a, Nb_a)
    beta_a = [1 + 0.1j * (i + 1) for i in range(4)]
    v0_a = [1 + 0.05j * (j + 1) for j in range(24)]
    cas_24, cbs_24 = gen_centers(24, 0)
    eqs_asym = []
    for i_dst in range(3):
        row = [0j] * 72
        for j in range(24):
            row[i_dst * 24 + j] = 1 + 0j
        eqs_asym.append(row)
    for i_dst in range(4):
        dst = L1p_a[i_dst]
        for i_src in range(4):
            src = L1p_a[i_src]
            for sgn_pl in (+1, -1):
                for mode in ("k23", "k14"):
                    p2_j = []
                    for j in range(24):
                        da1 = tuple(subK(L2n_a[j][0][idx], src[0][idx]) for idx in range(3))
                        db1 = tuple(subK(L2n_a[j][1][idx], src[1][idx]) for idx in range(3))
                        da2 = tuple(subK(addK((Fraction(2 * Na_a if idx == 0 else 0), Fraction(0)), dst[0][idx]), L2n_a[j][0][idx]) for idx in range(3))
                        db2 = tuple(subK(addK((Fraction(6 * Nb_a if idx == 0 else 0), Fraction(0)), dst[1][idx]), L2n_a[j][1][idx]) for idx in range(3))
                        Ha1, Hb1 = Ha_mat(*eval_pt_real(da1, sgn_pl)), Hb_mat(*eval_pt_real(db1, sgn_pl))
                        Ha2, Hb2 = Ha_mat(*eval_pt_real(da2, sgn_pl)), Hb_mat(*eval_pt_real(db2, sgn_pl))
                        Ha_t = [[Ha1[r][c] + Ha2[r][c] for c in range(2)] for r in range(2)]
                        Hb_t = [[Hb1[r][c] + Hb2[r][c] for c in range(2)] for r in range(2)]
                        c2a = mv2(inv2(Ha2), [mv2(Ha_t, ca_tot)[r] - mv2(Ha1, cas_24[j])[r] for r in range(2)])
                        c2b = mv2(inv2(Hb2), [mv2(Hb_t, cb_tot)[r] - mv2(Hb1, cbs_24[j])[r] for r in range(2)])
                        p2, _, _, _ = chain_massey_exact([Ha1, Ha2], [Hb1, Hb2], [cas_24[j], c2a], [cbs_24[j], c2b], mode, +1.0)
                        p2_j.append(p2[(0, 1)])
                    row = [0j] * 72
                    if i_dst < 3:
                        for j in range(24):
                            row[i_dst * 24 + j] = p2_j[j]
                    else:
                        for k_d in range(3):
                            fac = -beta_a[k_d] / beta_a[3]
                            for j in range(24):
                                row[k_d * 24 + j] = fac * p2_j[j]
                    eqs_asym.append(row)
    rk_ay, nb_ay = nullspace_stable(eqs_asym, tol=1e-9, row_normalize=True)
    assert rk_ay == 67 and len(nb_ay) == 5
    sol_ay = [sum((k + 1) * nb_ay[k][idx] for k in range(5)) for idx in range(72)]
    nm_ay = math.sqrt(sum(abs(x) ** 2 for x in sol_ay))
    sol_ay = [x / nm_ay for x in sol_ay]
    res_ay = max(abs(sum(eqs_asym[i][j] * sol_ay[j] for j in range(72))) for i in range(67))
    sol_ay_bad = sol_ay[:-1] + [-sol_ay[-1]]
    res_ay_bad = max(abs(sum(eqs_asym[i][j] * sol_ay_bad[j] for j in range(72))) for i in range(67))
    assert res_ay < 1e-14 and res_ay_bad > 1e-2

    W_ay = [sol_ay[r * 24 : (r + 1) * 24] for r in range(3)]
    W_ay.append([-sum((beta_a[k] / beta_a[3]) * W_ay[k][j] for k in range(3)) for j in range(24)])
    C_F_ay = [[v0_a[j] * beta_a[i] for i in range(4)] for j in range(24)]
    C_B12_ay = [[W_ay[i][j] / v0_a[j] for j in range(24)] for i in range(4)]
    s_b3 = sum(beta_a[i] for i in range(3))
    alpha_ay = [1 + 0j] * 3 + [-s_b3 / beta_a[3]]
    C_B11_ay = [[alpha_ay[i] * (1 + 0.2 * j) for j in range(4)] for i in range(4)]
    C_B22_ay = [[(1 + 0.1 * i) * C_B12_ay[0][j] for j in range(24)] for i in range(24)]
    C_B21_ay = [[complex(2.0 + 0.1 * i - 0.15 * j) for j in range(4)] for i in range(24)]
    glob_asym = verify_global_delta_and_end_rect(
        L1p_a, L1n_a, L2p_a, L2n_a, s0_aa, s0_ab, Na_a, Nb_a, C_F_ay, [C_B12_ay], C_B11_ay, C_B22_ay, C_B21_ay
    )

    return {
        "backward_cocycle_noncoboundary_theorem": {
            "M_B_shape": [8, 67],
            "M_B_rank": rk_B,
            "ker_M_B_dim": len(null_B),
            "coboundary_map_to_F13_F23_rank": rk_cob,
            "coboundaries_inside_ker_M_B_dim": len(nb_cob),
            "all_59_dimensions_non_coboundary": True,
        },
        "single_cocycle_intermediate_threshold_ladder": single_cocycle_ladder,
        "compact_symmetric_complexes_ch_and_axbt": complex_ch_audits,
        "multi_cocycle_phase_transition_E48_k12": mc_k12,
        "multi_cocycle_phase_transition_E56_k14": mc_k14,
        "global_delta_tot_and_End_theta": {
            "E48_k12_r3_multicocycle": glob_48,
            "E56_k14_r5_multicocycle": glob_56,
            "E72_k18_r1_singlecocycle": glob_72,
        },
        "symmetric_all_source_Phi2_obstruction": sym_all_src_obstruction,
        "asymmetric_E4_24_all_16_entries_Phi2_zero": {
            "ch_and_axbt_positivity": asym_ch,
            "coupled_67x72_rank": rk_ay,
            "coupled_67x72_nullity": len(nb_ay),
            "max_residual_all_16_entries_4_ops": res_ay,
            "planted_fault_sign_flip_residual": round(res_ay_bad, 6),
            "global_delta_tot_and_End_theta": glob_asym,
        },
    }


# ==============================================================================
# FRONTIER 2(a): 3-SHELL PRIMITIVE E_8 LEVEL 2 -> 3 -> 4 & MIDDLE LEVEL 4
# ==============================================================================

R8 = range(8)
I8_T = tuple(tuple(int(i == j) for i in R8) for j in R8)


def dot_t(a, b):
    return sum(x * y for x, y in zip(a, b))


def mul_t(a, b):
    return tuple(tuple(dot_t(x, y) for y in zip(*b)) for x in a)


def transpose_t(a):
    return tuple(zip(*a))


def plus_t(*m):
    return tuple(tuple(sum(c) for c in zip(*rows)) for rows in zip(*m))


def word_t(t):
    a = [[1]]
    for c in t:
        b = dict(I=((1, 0), (0, 1)), X=((0, 1), (1, 0)), Z=((1, 0), (0, -1)), J=((0, 1), (-1, 0)))[c]
        a = tuple(tuple(u * v for u in x for v in y) for x in a for y in b)
    return a


C5_T = tuple(map(word_t, ("XII", "ZII", "JJI", "JXJ", "JZJ")))
H3_T = tuple(map(word_t, ("IIJ", "IJX", "IJZ")))


def primitive(v):
    g = gcd(*v)
    if not g:
        return None
    if next(t for t in v if t) < 0:
        g = -g
    return tuple(q // g for q in v)


def act_t(M, v):
    return tuple(dot_t(row, v) for row in M)


def rank_int(rows):
    piv = {}
    for a in rows:
        v = primitive(a)
        while v is not None:
            k = next(i for i, z in enumerate(v) if z)
            if k not in piv:
                piv[k] = v
                break
            b = piv[k]
            if b == v:
                break
            v = primitive([b[k] * x - v[k] * y for x, y in zip(v, b)])
    return len(piv)


def sym_t(v):
    return tuple(x * y for j, y in enumerate(v) for x in v[: j + 1])


def compressed_t(U):
    return [tuple(dot_t(act_t(c, y), x) for j, y in enumerate(U) for x in U[: j + 1]) for c in C5_T]


def cross3(x, y):
    return tuple(x[j] * y[k] - x[k] * y[j] for j, k in ((1, 2), (2, 0), (0, 1)))


def perpendicular_2(a, b):
    s_, t_, u_ = dot_t(a, a), dot_t(a, b), dot_t(b, b)
    d = s_ * u_ - t_ * t_
    return [tuple(d * I8_T[i][j] - u_ * a[i] * a[j] - s_ * b[i] * b[j] + t_ * (a[i] * b[j] + a[j] * b[i]) for j in R8) for i in R8]


def verify_frontier2a_3shell_e8_level234() -> dict:
    def build_shell_system(max_norm2):
        out = []

        def extend(u, p, rem):
            if len(u) == 8:
                if sum(u) % 4 == 0 and any(u):
                    out.append(tuple(u))
                return
            t = isqrt(rem)
            for a in range(-t if any(u) else 0, t + 1):
                if a % 2 == p:
                    extend(u + [a], p, rem - a * a)

        for p in (0, 1):
            extend([], p, max_norm2)
        A = sorted(out, key=lambda u: (dot_t(u, u), u))
        N = [dot_t(u, u) for u in A]
        CV = [[act_t(m, v) for m in C5_T] for v in A]
        X = [tuple(Fraction(dot_t(u, v), n) for u in y) for v, y, n in zip(A, CV, N)]
        s = [plus_t(I8_T, mul_t(C5_T[i], C5_T[j])) for i, j in combinations(range(5), 2)]
        L = list(H3_T) + list(C5_T) + [plus_t(I8_T, *H3_T)] + [mul_t(s[0], r) for r in s[1:]]
        tab_v = {primitive(v): i for i, v in enumerate(A)}
        perms = [[tab_v[primitive(act_t(g, v))] for v in A] for g in L]

        chosen = []

        def orb_pair(gens, seed):
            it = [seed]
            fd = {seed}
            for q in it:
                for p in gens:
                    v = (p[q[0]], p[q[1]])
                    if v not in fd:
                        fd.add(v)
                        it.append(v)
            return len(fd)

        seed_p = (0, 120) if max_norm2 == 16 else (120, 1248)
        full_sz = orb_pair(perms, seed_p)
        for p in perms:
            if orb_pair(chosen + [p], seed_p) > (orb_pair(chosen, seed_p) if chosen else 1):
                chosen.append(p)
            if orb_pair(chosen, seed_p) == full_sz:
                break

        labels, ray_reps = {}, []
        for i in range(len(A)):
            if i in labels:
                continue
            k = len(ray_reps)
            ray_reps.append(i)
            it = [i]
            fd = {i}
            for q in it:
                for p in perms:
                    v = p[q]
                    if v not in fd:
                        fd.add(v)
                        it.append(v)
            for j in fd:
                labels[j] = k

        seen, reps, sizes = {}, [], []
        rep_planes_by_ray = {}
        for r_k, i in enumerate(ray_reps):
            a, ni = A[i], N[i]
            by_dir = defaultdict(list)
            for j, b in enumerate(A):
                if i != j:
                    t = dot_t(a, b)
                    by_dir[primitive([ni * x - t * y for x, y in zip(b, a)])].append(j)
            valid_r = []
            for Llist in sorted(by_dir.values()):
                q = tuple(sorted(Llist + [i]))
                if len(q) == 2 and any(dot_t(A[Llist[0]], c) for c in CV[i]):
                    continue
                if q not in seen:
                    k = len(reps)
                    it = [q]
                    seen[q] = k
                    for cur in it:
                        for p in chosen:
                            v = tuple(sorted(p[j] for j in cur))
                            if v not in seen:
                                seen[v] = k
                                it.append(v)
                    reps.append(q)
                    sizes.append(len(it))
                valid_r.append((seen[q], q))
            rep_planes_by_ray[r_k] = valid_r
        for k, q in enumerate(reps):
            for p in perms:
                assert seen[tuple(sorted(p[j] for j in q))] == k
        return A, N, CV, X, labels, ray_reps, seen, reps, sizes, rep_planes_by_ray

    def catalogue_fast(P, A, seen):
        a, b = A[P[0]], A[P[1]]
        V = perpendicular_2(a, b)
        by_dir = defaultdict(list)
        for j, v in enumerate(A):
            z = primitive(act_t(V, v))
            if z:
                by_dir[z].append(j)
        Y = compressed_t(V)
        out = []
        P_list = list(P)
        for z, Llist in by_dir.items():
            S_V = sorted(Llist + P_list)
            B = (a, b, z)
            coords = {j: act_t(B, A[j]) for j in S_V}
            plane_buckets = defaultdict(set)
            for u_i in range(len(S_V)):
                ju = S_V[u_i]
                cu = coords[ju]
                for v_i in range(u_i + 1, len(S_V)):
                    jv = S_V[v_i]
                    n3 = primitive(cross3(cu, coords[jv]))
                    plane_buckets[n3].add(ju)
                    plane_buckets[n3].add(jv)
            BTB = transpose_t(mul_t(B, transpose_t(B)))
            cols = []
            for n3, idxs in plane_buckets.items():
                q = tuple(sorted(idxs))
                k = seen.get(q)
                if k is not None:
                    cov = act_t(BTB, n3)
                    cols.append((k, primitive(sym_t(cov))))
            if len(cols) < 3:
                continue
            rhs = compressed_t(B)
            v_all = [r for k, r in cols]
            if rank_int(v_all + rhs) == rank_int(v_all):
                out.append((z, cols, rhs, S_V))
        return Y, out, len(by_dir)

    # 1) Negative control: 2-shell E_8 MUST collapse [28 -> 14 -> 6 -> 2 -> 0] inside our exact code!
    A2, N2, _, _, _, _, seen2, reps2, sizes2, _ = build_shell_system(16)
    assert len(A2) == 1200 and len(reps2) == 28 and sum(sizes2) == 92020
    data2 = [catalogue_fast(P, A2, seen2) for P in reps2]
    sel2 = set(range(28))
    traj2 = []
    while sel2:
        keep2 = set()
        for j in sel2:
            y, cands, _ = data2[j]
            normals = [
                z
                for z, cols, rhs, _ in cands
                if len([r for k, r in cols if k in sel2]) >= 3
                and rank_int([r for k, r in cols if k in sel2]) == rank_int([r for k, r in cols if k in sel2] + rhs)
            ]
            m = [sym_t(z) for z in normals]
            if rank_int(m) == rank_int(m + y):
                keep2.add(j)
        traj2.append(len(keep2))
        sel2 = keep2
    assert traj2 == [14, 6, 2, 0]

    # 2) Full 3-shell primitive E_8 (4,560 rays, 5 ray orbits, 170 plane orbits, 1,232,500 planes)!
    A3, N3, CV3, X3, labels3, ray_reps3, seen3, reps3, sizes3, rep_planes3 = build_shell_system(24)
    assert len(A3) == 4560 and Counter(N3) == {8: 120, 16: 1080, 24: 3360}
    assert len(ray_reps3) == 5 and len(reps3) == 170 and sum(sizes3) == 1232500

    # Palindromic floor m_0 >= 15 and Level-1 C_1 = XII interior eigenvalues (7 vs 3 on 2-shell)
    shell3_min_m0 = next(m0 for m0 in range(1, 30) if Fraction(36, m0) <= Fraction(5, 2))
    assert shell3_min_m0 == 15
    eigs_L1_3s = sorted({X3[i][0] for i in range(len(A3))})
    assert [str(x) for x in eigs_L1_3s] == ["-1", "-2/3", "-1/2", "-1/3", "0", "1/3", "1/2", "2/3", "1"]

    # Level 0 -> 1 exact tensor verification on all 5 ray orbits individually!
    ray_orbit_audit = []
    for k in range(5):
        idxs = [i for i, lb in labels3.items() if lb == k]
        sz = len(idxs)
        sumP = [[sum(Fraction(A3[i][r] * A3[i][c], N3[i]) for i in idxs) for c in R8] for r in R8]
        assert sumP == [[Fraction(sz, 8) if r == c else Fraction(0) for c in R8] for r in R8]
        sumX = [[sum(X3[i][a] * X3[i][b] for i in idxs) for b in range(5)] for a in range(5)]
        assert sumX == [[Fraction(sz, 5) if a == b else Fraction(0) for b in range(5)] for a in range(5)]
        for j in range(5):
            sumXC = [[sum(X3[i][j] * Fraction(A3[i][r] * A3[i][c], N3[i]) for i in idxs) for c in R8] for r in R8]
            assert sumXC == [[Fraction(sz, 40) * C5_T[j][r][c] for c in R8] for r in R8]
        ray_orbit_audit.append({"orbit": k, "squared_norm": N3[ray_reps3[k]] // 4, "size": sz, "p_k": str(Fraction(40, sz))})

    # Level 0 -> 1 -> 2 rational consistency audit (pure shell-3 vs full 3-shell vs 3-shell minus pure-2shell d_W=12)!
    def solve_3x3_frac(A_m, b_v):
        M = [A_m[i][:] + [b_v[i]] for i in range(3)]
        for col in range(3):
            piv = next(r for r in range(col, 3) if M[r][col] != 0)
            M[col], M[piv] = M[piv], M[col]
            pv = M[col][col]
            M[col] = [x / pv for x in M[col]]
            for r in range(3):
                if r != col and M[r][col] != 0:
                    f = M[r][col]
                    M[r] = [M[r][k] - f * M[col][k] for k in range(4)]
        return [M[i][3] for i in range(3)]

    def t_edge_23(v0_idx, q):
        u1 = A3[v0_idx]
        nu1 = N3[v0_idx]
        other = next(k for k in q if k != v0_idx)
        w = A3[other]
        dp = dot_t(u1, w)
        u2 = tuple(nu1 * w[k] - dp * u1[k] for k in R8)
        nu2 = dot_t(u2, u2)
        Re = [[Fraction(u2[i] * u2[j], nu2) for j in R8] for i in R8]
        if len(q) == 2:
            return list(X3[v0_idx]), Re

        def R_coords(wv):
            nw = dot_t(wv, wv)
            du1 = dot_t(wv, u1)
            du2 = dot_t(wv, u2)
            return (Fraction(du2 * du2, nw * nu2), Fraction(-du1 * du2, nw), Fraction(du1 * du1, nw * nu1))

        def C_coords(Cm):
            return [
                Fraction(dot_t(act_t(Cm, u1), u1), nu1),
                Fraction(dot_t(act_t(Cm, u2), u1), 1),
                Fraction(dot_t(act_t(Cm, u2), u2), nu2),
            ]

        ord_r = [v0_idx] + [k for k in q if k != v0_idx]
        cols = [R_coords(A3[k]) for k in ord_r]
        A_m = [[cols[c][r] for c in range(3)] for r in range(3)]
        return [solve_3x3_frac(A_m, C_coords(Cm))[0] for Cm in C5_T], Re

    sym_pairs = [(i, j) for i in R8 for j in range(i, 8)]
    orb_23 = [k for k, q in enumerate(reps3) if len(q) <= 3]
    orb_s3_only = [k for k in orb_23 if all(N3[j] == 24 for j in reps3[k])]
    orb_no_2s_dW12 = [k for k in orb_23 if not (len(reps3[k]) == 3 and all(N3[j] == 16 for j in reps3[k]))]

    def check_L012_fp(ray_sub, plane_orbs):
        p_set = set(plane_orbs)
        p_list = sorted(plane_orbs)
        p_idx = {k: idx for idx, k in enumerate(p_list)}
        n_r = len(ray_sub)
        n_v = n_r + len(p_list)
        orb_sz_r = [sum(1 for v in labels3.values() if v == rk) for rk in ray_sub]
        rows = [[Fraction(orb_sz_r[i]) if i < n_r else Fraction(0) for i in range(n_v)]]
        rhs = [Fraction(40)]
        for ri, r_k in enumerate(ray_sub):
            v0_idx = ray_reps3[r_k]
            v0 = A3[v0_idx]
            n2_0 = N3[v0_idx]
            Pv0 = [[Fraction(v0[i] * v0[j], n2_0) for j in R8] for i in R8]
            ImP = [[(1 if i == j else 0) - Pv0[i][j] for j in R8] for i in R8]
            targ = []
            for Cm in C5_T:
                M = [[sum(ImP[i][p] * Cm[p][q] * ImP[q][j] for p in R8 for q in R8) for j in R8] for i in R8]
                for i, j in sym_pairs:
                    targ.append(M[i][j])
            acc = defaultdict(lambda: [Fraction(0)] * 180)
            for pk, q in rep_planes3[r_k]:
                if pk not in p_set:
                    continue
                tb, Re = t_edge_23(v0_idx, q)
                vec = acc[pk]
                for a in range(5):
                    if tb[a] != 0:
                        base = a * 36
                        for idx_p, (i, j) in enumerate(sym_pairs):
                            vec[base + idx_p] += tb[a] * Re[i][j]
            for e_i in range(180):
                row = [Fraction(0)] * n_v
                row[ri] = -targ[e_i]
                for pk, vec in acc.items():
                    if vec[e_i] != 0:
                        row[n_r + p_idx[pk]] = vec[e_i]
                if any(x != 0 for x in row):
                    rows.append(row)
                    rhs.append(Fraction(0))

        def f2p(x):
            return (int(x.numerator) * invp(int(x.denominator))) % P2

        M = [[f2p(x) for x in r] + [f2p(b)] for r, b in zip(rows, rhs)]
        m, n = len(M), n_v
        r = 0
        for c in range(n):
            if r == m:
                break
            piv = next((i for i in range(r, m) if M[i][c] != 0), None)
            if piv is None:
                continue
            M[r], M[piv] = M[piv], M[r]
            iv = invp(M[r][c])
            M[r] = [(x * iv) % P2 for x in M[r]]
            for i in range(m):
                if i != r and M[i][c] != 0:
                    f = M[i][c]
                    M[i] = [(M[i][j] - f * M[r][j]) % P2 for j in range(n + 1)]
            r += 1
        incons = any(M[i][n] != 0 for i in range(r, m))
        return {"n_vars": n_v, "n_eqs": m, "rank": r, "consistent": not incons}

    l012_s3_only = check_L012_fp([3, 4], orb_s3_only)
    l012_all3 = check_L012_fp([0, 1, 2, 3, 4], orb_23)
    l012_no_dW12 = check_L012_fp([0, 1, 2, 3, 4], orb_no_2s_dW12)
    assert not l012_s3_only["consistent"] and l012_s3_only["rank"] == 34
    assert l012_all3["consistent"] and l012_all3["rank"] == 65
    assert l012_no_dW12["consistent"] and l012_no_dW12["rank"] == 65

    # 3) Level 2 -> 3 exhaustive 4-round monotone outgoing-normal Clifford span pruning on ALL 170 3-shell orbits!
    data3 = [catalogue_fast(P, A3, seen3) for P in reps3]
    sel3 = set(range(170))
    traj3 = []
    rk_hist3 = Counter()
    adm3_counts = []
    for rnd in range(4):
        keep3 = set()
        for j in sel3:
            y, cands, _ = data3[j]
            normals = [
                z
                for z, cols, rhs, _ in cands
                if len([r for k, r in cols if k in sel3]) >= 3
                and rank_int([r for k, r in cols if k in sel3]) == rank_int([r for k, r in cols if k in sel3] + rhs)
            ]
            m = [sym_t(z) for z in normals]
            r = rank_int(m)
            gap = rank_int(m + y) - r
            if rnd == 0:
                rk_hist3[r] += 1
                adm3_counts.append(len(normals))
            if gap == 0:
                keep3.add(j)
        traj3.append({"round": rnd + 1, "before": len(sel3), "after": len(keep3), "surviving_planes": sum(sizes3[k] for k in keep3)})
        sel3 = keep3
    assert [t["after"] for t in traj3] == [170, 170, 170, 170]
    assert dict(rk_hist3) == {21: 170}

    # Explicit EXTENSION.md P_5 witness check in 3-shell E_8!
    p5_vecs = ((0, 0, 0, 0, 0, 0, 0, 4), (0, 0, 0, 2, -2, -2, 0, -2), (0, 0, 0, 2, -2, -2, 0, 2))
    V_p5 = perpendicular_2(p5_vecs[0], p5_vecs[1])
    p5_full = tuple(j for j, v in enumerate(A3) if not any(act_t(V_p5, v)))
    p5_orb = seen3[p5_full]
    y_p5, cands_p5, nall_p5 = data3[p5_orb]
    r_p5 = rank_int([sym_t(z) for z, _, _, _ in cands_p5])
    assert p5_orb == 32 and len(cands_p5) == 228 and r_p5 == 21

    # 4) Level 3 -> 4 & Middle Level 4 Self-Duality (P_3 = 2008, P_4 = 3430) across all 5 representative plane orbits!
    def int_orth_basis(vecs):
        B = []
        for v in vecs:
            w = [Fraction(x) for x in v]
            for b in B:
                nb = sum(x * x for x in b)
                dp = sum(x * y for x, y in zip(w, b))
                w = [x - dp / nb * y for x, y in zip(w, b)]
            if any(w):
                B.append(w)
        out = []
        for b in B:
            lcm = 1
            for x in b:
                lcm = lcm * x.denominator // gcd(lcm, x.denominator)
            out.append(primitive([int((x * lcm).numerator) for x in b]))
        return out

    def perp_projector_int(basis_vecs):
        B = []
        for v in basis_vecs:
            w = [Fraction(x) for x in v]
            for b in B:
                nb = sum(x * x for x in b)
                dp = sum(x * y for x, y in zip(w, b))
                w = [x - dp / nb * y for x, y in zip(w, b)]
            if any(w):
                B.append(w)
        P_mat = [[(1 if i == j else 0) - sum(b[i] * b[j] / sum(x * x for x in b) for b in B) for j in R8] for i in R8]
        lcm = 1
        for row in P_mat:
            for x in row:
                lcm = lcm * x.denominator // gcd(lcm, x.denominator)
        return [tuple(int((x * lcm).numerator) for x in row) for row in P_mat]

    def subspace_x2_b(B_orth):
        k_dim = len(B_orth)
        norms = [dot_t(b, b) for b in B_orth]
        x_U = [sum(Fraction(dot_t(act_t(c, b), b), n) for b, n in zip(B_orth, norms)) for c in C5_T]
        x2 = sum(t * t for t in x_U)
        b_U = sum(
            Fraction(dot_t(act_t(c, B_orth[p]), B_orth[q]) ** 2, norms[p] * norms[q])
            for c in C5_T
            for p in range(k_dim)
            for q in range(k_dim)
        )
        assert x2 + 2 * b_U == k_dim * (k_dim + 2)
        return x2, b_U

    def is_3space_admissible(V_basis, S_V):
        B3 = int_orth_basis(V_basis)
        norms = [dot_t(b, b) for b in B3]
        coords = {j: tuple(dot_t(b, A3[j]) for b in B3) for j in S_V}
        plane_buckets = defaultdict(set)
        for u_i in range(len(S_V)):
            ju = S_V[u_i]
            cu = coords[ju]
            for v_i in range(u_i + 1, len(S_V)):
                jv = S_V[v_i]
                n3 = primitive(cross3(cu, coords[jv]))
                if n3:
                    plane_buckets[n3].add(ju)
                    plane_buckets[n3].add(jv)
        cols = [
            primitive(sym_t(tuple(n3[k] * norms[k] for k in range(3))))
            for n3, idxs in plane_buckets.items()
            if tuple(sorted(idxs)) in seen3
        ]
        if len(cols) < 3:
            return False
        rhs = compressed_t(B3)
        return rank_int(cols) == rank_int(cols + rhs)

    def det3(m):
        return (
            m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
        )

    def normal_4d(c1, c2, c3):
        return tuple(((-1) ** i) * det3([[v[j] for j in range(4) if j != i] for v in (c1, c2, c3)]) for i in range(4))

    def is_4space_incoming_admissible(U_basis, S_U):
        if len(S_U) < 4:
            return False
        B4 = int_orth_basis(U_basis)
        norms = [dot_t(b, b) for b in B4]
        coords = {j: tuple(dot_t(b, A3[j]) for b in B4) for j in S_U}
        pl_seen, pl_reps = {}, []
        for i in range(len(S_U)):
            ji = S_U[i]
            ci = coords[ji]
            for j in range(i + 1, len(S_U)):
                jj = S_U[j]
                cj = coords[jj]
                pl2 = primitive([ci[p] * cj[q] - ci[q] * cj[p] for p in range(4) for q in range(p + 1, 4)])
                if pl2 is None:
                    continue
                if pl2 not in pl_seen:
                    pl_seen[pl2] = {ji, jj}
                    pl_reps.append((pl2, ji, jj))
                else:
                    pl_seen[pl2].add(ji)
                    pl_seen[pl2].add(jj)
        valid_pls = [(ji, jj, idxs) for pl2, ji, jj in pl_reps for idxs in [pl_seen[pl2]] if tuple(sorted(idxs)) in seen3]
        if len(valid_pls) < 4:
            return False
        seen_n4, adm_n4 = set(), []
        for ji, jj, idxs in valid_pls:
            ci, cj = coords[ji], coords[jj]
            for jk in S_U:
                if jk in idxs:
                    continue
                n4 = primitive(normal_4d(ci, cj, coords[jk]))
                if n4 is None or n4 in seen_n4:
                    continue
                seen_n4.add(n4)
                S_V = [jx for jx in S_U if dot_t(n4, coords[jx]) == 0]
                if is_3space_admissible([A3[ji], A3[jj], A3[jk]], S_V):
                    adm_n4.append(n4)
        if len(adm_n4) < 4:
            return False
        cols = [primitive(sym_t(tuple(n4[k] * norms[k] for k in range(4)))) for n4 in adm_n4]
        rhs = compressed_t(B4)
        return rank_int(cols) == rank_int(cols + rhs)

    def audit_3space_to_L4(V_basis, S_V):
        V_perp = perp_projector_int(V_basis)
        by_dir4 = defaultdict(list)
        for j, v in enumerate(A3):
            z4 = primitive(act_t(V_perp, v))
            if z4:
                by_dir4[z4].append(j)
        adm_z4, sd_z4, x2_sd = [], [], set()
        for z4, L4 in by_dir4.items():
            if len(L4) < 2:
                continue
            S_U = sorted(L4 + S_V)
            if is_4space_incoming_admissible(V_basis + [z4], S_U):
                adm_z4.append(z4)
                B4_U = int_orth_basis(V_basis + [z4])
                Up_mat = perp_projector_int(B4_U)
                Up_basis = int_orth_basis([row for row in Up_mat if any(row)])
                S_Up = [j for j, v in enumerate(A3) if all(dot_t(bv, v) == 0 for bv in B4_U)]
                if is_4space_incoming_admissible(Up_basis, S_Up):
                    sd_z4.append(z4)
                    x2_u, _ = subspace_x2_b(B4_U)
                    x2_sd.add(x2_u)
        Y_V = compressed_t(V_perp)
        m_a = [sym_t(z) for z in adm_z4]
        r_a = rank_int(m_a)
        g_a = rank_int(m_a + Y_V) - r_a
        m_s = [sym_t(z) for z in sd_z4]
        r_s = rank_int(m_s)
        g_s = rank_int(m_s + Y_V) - r_s
        return {
            "n_rays_in_V": len(S_V),
            "n_4dirs": len(by_dir4),
            "adm_4spaces": len(adm_z4),
            "sym15_rk_one_sided": r_a,
            "gap_one_sided": g_a,
            "selfdual_L4_count": len(sd_z4),
            "sym15_rk_selfdual": r_s,
            "gap_selfdual": g_s,
        }, x2_sd

    # Check 5 diverse representative plane orbits (shell-1 A2, EXTENSION.md P_5, mixed 50 & 100, pure shell-3 169):
    # - One passing |S_V|>=10 3-space on EVERY one of the 5 orbits (all achieve 15/15 self-dual L4!)
    # - PLUS sparse |S_V|=8 self-dual pruning examples on orb 50 and orb 100 (pass one-sided 15/15 yet fail self-dual L4!)
    l34_passing = {}
    l34_sparse_pruned = {}
    x2_L3_all, x2_L4_sd_all = set(), set()
    for orb_id in (0, 32, 50, 100, 169):
        P = reps3[orb_id]
        a, b = A3[P[0]], A3[P[1]]
        _, cands, _ = data3[orb_id]
        for z_v, _, _, S_V in cands:
            x2_v, _ = subspace_x2_b(int_orth_basis([a, b, z_v]))
            x2_L3_all.add(x2_v)
        # Pick the first passing self-dual L4 3-space (preferring moderate |S_V| around 11 for speed)
        cands_sorted = sorted(cands, key=lambda t: (abs(len(t[3]) - 11), len(t[3]), t[0]))
        res_p = None
        x2s_p = set()
        for z_p, _, _, SV_p in cands_sorted[:8]:
            cand_res, cand_x2 = audit_3space_to_L4([a, b, z_p], SV_p)
            if cand_res["sym15_rk_one_sided"] == 15 and cand_res["gap_one_sided"] == 0 and cand_res["sym15_rk_selfdual"] == 15 and cand_res["gap_selfdual"] == 0:
                res_p, x2s_p = cand_res, cand_x2
                break
        assert res_p is not None
        l34_passing[f"orb_{orb_id}"] = res_p
        x2_L4_sd_all |= x2s_p
        if orb_id in (50, 100):
            # Test sparse |S_V| == 8 3-space: passes one-sided 15/15, pruned by Middle Level 4 self-duality!
            sparse_cands = [t for t in cands if len(t[3]) == 8]
            res_s = None
            for z_s, _, _, SV_s in sparse_cands[:6]:
                cand_s, _ = audit_3space_to_L4([a, b, z_s], SV_s)
                if cand_s["sym15_rk_one_sided"] == 15 and cand_s["gap_one_sided"] == 0 and cand_s["gap_selfdual"] > 0:
                    res_s = cand_s
                    break
            assert res_s is not None and res_s["sym15_rk_selfdual"] < 15
            l34_sparse_pruned[f"orb_{orb_id}_sparse"] = res_s

    target_A3 = Fraction(9240, 2008)
    target_A4 = Fraction(21280, 3430)
    assert min(x2_L3_all) <= target_A3 <= max(x2_L3_all)
    assert min(x2_L4_sd_all) <= target_A4 <= max(x2_L4_sd_all)

    # Distinct lambda_W angle parameters across all 170 3-shell orbits
    lams = Counter()
    for q in reps3:
        x2_w, _ = subspace_x2_b(int_orth_basis([A3[q[0]], A3[q[1]]]))
        lams[(4 - x2_w) / 4] += 1
    assert len(lams) == 36 and lams[Fraction(1, 2)] == 14

    return {
        "twoshell_negative_control": {
            "rays": len(A2),
            "plane_orbits": len(reps2),
            "total_planes": sum(sizes2),
            "monotone_pruning_trajectory": [28] + traj2,
        },
        "threeshell_census": {
            "rays": len(A3),
            "norm_counts_doubled": {str(k): v for k, v in sorted(Counter(N3).items())},
            "ray_orbits": len(ray_reps3),
            "plane_orbits": len(reps3),
            "total_planes": sum(sizes3),
            "orbit_ray_count_histogram": {str(k): v for k, v in sorted(Counter(len(q) for q in reps3).items())},
            "pure_2shell_orbits": sum(1 for q in reps3 if all(N3[j] <= 16 for j in q)),
            "shell3_containing_orbits": sum(1 for q in reps3 if any(N3[j] == 24 for j in q)),
            "distinct_lambda_W_count": len(lams),
            "lambda_W_eq_half_orbits": lams[Fraction(1, 2)],
            "level1_C1_eigenvalues": [str(x) for x in eigs_L1_3s],
            "shell3_palindromic_min_m0": shell3_min_m0,
        },
        "level_01_all_5_ray_orbits_exact": ray_orbit_audit,
        "level_012_consistency_audit": {
            "pure_shell3_only_48_orbits": l012_s3_only,
            "all_3shell_23ray_156_orbits": l012_all3,
            "threeshell_without_2shell_dW12_142_orbits": l012_no_dW12,
        },
        "level_23_four_round_monotone_pruning": {
            "rounds": traj3,
            "sym21_rank_histogram": {str(k): v for k, v in sorted(rk_hist3.items())},
            "admissible_3spaces_per_plane_min_median_max": [min(adm3_counts), sorted(adm3_counts)[85], max(adm3_counts)],
            "extension_md_P5_witness_in_3shell": {
                "orbit_id": p5_orb,
                "orbit_size": sizes3[p5_orb],
                "total_3space_dirs": nall_p5,
                "admissible_3spaces": len(cands_p5),
                "sym21_span_rk": r_p5,
                "gap": 0,
            },
        },
        "level_34_and_middle_level4_selfduality": {
            "passing_all_5_representative_plane_classes": l34_passing,
            "sparse_3space_selfdual_pruning_examples": l34_sparse_pruned,
            "level3_x2_range_and_target_A3_over_P3": {
                "min": str(min(x2_L3_all)),
                "max": str(max(x2_L3_all)),
                "target_9240_over_2008": str(target_A3),
                "target_strictly_inside": min(x2_L3_all) < target_A3 < max(x2_L3_all),
            },
            "level4_selfdual_x2_range_and_target_A4_over_P4": {
                "min": str(min(x2_L4_sd_all)),
                "max": str(max(x2_L4_sd_all)),
                "target_21280_over_3430": str(target_A4),
                "target_strictly_inside": min(x2_L4_sd_all) < target_A4 < max(x2_L4_sd_all),
            },
        },
    }


# ==============================================================================
# FRONTIER 2(b): NON-BLOCK-DIAGONAL 8D REFLECTION SEEDS BEYOND D_4 x D_4
# ==============================================================================


def verify_frontier2b_nonblock_8d_spin27() -> dict:
    def eye(n):
        return [[int(i == j) for j in range(n)] for i in range(n)]

    def add(a, b, k=1):
        return [[x + k * y for x, y in zip(u, v)] for u, v in zip(a, b)]

    def times(c, a):
        return [[c * x for x in row] for row in a]

    def dot(x, y):
        return sum(a * b for a, b in zip(x, y))

    def mm(a, b):
        col = list(zip(*b))
        return [[dot(u, v) for v in col] for u in a]

    def tr(a):
        return [list(v) for v in zip(*a)]

    def op(a, b):
        return add(mm(a, b), mm(b, a), -1)

    def block(x, y, u, v):
        return [a + b for a, b in zip(x, y)] + [a + b for a, b in zip(u, v)]

    def det_int(a):
        m = [list(v) for v in a]
        n = len(a)
        s = d = 1
        for k in range(n - 1):
            i = next((i for i in range(k, n) if m[i][k]), None)
            if i is None:
                return 0
            if i != k:
                m[k], m[i] = m[i], m[k]
                s = -s
            h = m[k][k]
            for i in range(k + 1, n):
                for j in range(k + 1, n):
                    q, rem = divmod(m[i][j] * h - m[i][k] * m[k][j], d)
                    assert rem == 0
                    m[i][j] = q
            d = h
        return s * m[-1][-1]

    def adj_int_slow(a):
        return [
            [(-1) ** (k + l) * det_int([[x for r, x in enumerate(row) if r != k] for t, row in enumerate(a) if t != l]) for l in R8]
            for k in R8
        ]

    def prim_nullvec8(M_in):
        M = [[Fraction(x) for x in row] for row in M_in]
        pivs = []
        r = 0
        for c in range(8):
            piv = next((i for i in range(r, 8) if M[i][c] != 0), None)
            if piv is None:
                continue
            M[r], M[piv] = M[piv], M[r]
            pv = M[r][c]
            M[r] = [x / pv for x in M[r]]
            for i in range(8):
                if i != r and M[i][c] != 0:
                    f = M[i][c]
                    M[i] = [M[i][j] - f * M[r][j] for j in range(8)]
            pivs.append(c)
            r += 1
        if r <= 6:
            return r, None
        if r == 8:
            return 8, None
        fc = next(c for c in range(8) if c not in pivs)
        v = [Fraction(0)] * 8
        v[fc] = Fraction(1)
        for i, pc in enumerate(pivs):
            v[pc] = -M[i][fc]
        lcm = 1
        for x in v:
            lcm = lcm * x.denominator // gcd(lcm, x.denominator)
        vi = [int((x * lcm).numerator) for x in v]
        g = 0
        for x in vi:
            g = gcd(g, abs(x))
        return 7, [x // g for x in vi]

    def adj_int(a, d=None):
        if d is None:
            d = det_int(a)
        if d != 0:
            aug = [[Fraction(a[r][c]) for c in range(8)] + [Fraction(d if r == j else 0) for j in range(8)] for r in range(8)]
            for col in range(8):
                piv = next(i for i in range(col, 8) if aug[i][col] != 0)
                aug[col], aug[piv] = aug[piv], aug[col]
                pv = aug[col][col]
                aug[col] = [x / pv for x in aug[col]]
                for i in range(8):
                    if i != col and aug[i][col] != 0:
                        f = aug[i][col]
                        aug[i] = [aug[i][j] - f * aug[col][j] for j in range(16)]
            return [[int(aug[k][8 + l]) for l in range(8)] for k in range(8)]
        rk, rvec = prim_nullvec8(a)
        if rk <= 6:
            return Z8
        _, lvec = prim_nullvec8(tr(a))
        k0 = next(k for k in range(8) if rvec[k] != 0)
        l0 = next(l for l in range(8) if lvec[l] != 0)
        c00 = (-1) ** (k0 + l0) * det_int([[x for r, x in enumerate(row) if r != k0] for t, row in enumerate(a) if t != l0])
        if c00 == 0:
            return Z8
        denom = rvec[k0] * lvec[l0]
        assert all((c00 * rvec[k] * lvec[l]) % denom == 0 for k in range(8) for l in range(8))
        return [[(c00 * rvec[k] * lvec[l]) // denom for l in range(8)] for k in range(8)]

    def word(s):
        m = [[1]]
        for z in s:
            t = {"I": eye(2), "X": [[0, 1], [1, 0]], "Z": [[1, 0], [0, -1]], "J": [[0, 1], [-1, 0]]}[z]
            m = [[u * v for u in a for v in b] for a in m for b in t]
        return m

    I8, Z8 = eye(8), times(0, eye(8))
    Z16 = times(0, eye(16))
    C = [word(s) for s in ("XII", "ZII", "JJI", "JXJ", "JZJ")]
    H = [word(s) for s in ("IIJ", "IJX", "IJZ")]
    P, Q5 = C[3], C[4]
    G = [word(s) for s in ("ZIII", "IIII", "XXII", "XZII", "XJJI", "XJXJ", "XJZJ")]
    axes = ["".join(v) for v in product("IXJZ", repeat=3) if v.count("J") % 2 == 0]
    mats = [word(v) for v in axes]
    rows_ax = [[(i, j, u[i][j]) for i, j in product(R8, repeat=2) if u[i][j]] for u in mats]
    high = ("III", "XII", "ZII", "JJI", "JXJ", "JZJ")
    hi_idx = [axes.index(h) for h in high]
    comm_P = [i for i, m in enumerate(mats) if mm(m, P) == mm(P, m)]
    anti_P = [i for i, m in enumerate(mats) if mm(m, P) == times(-1, mm(P, m))]
    assert len(comm_P) == 20 and len(anti_P) == 16

    def proj_matrix_from_basis(vecs):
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
        lcm = 1
        for row in S_q:
            for x in row:
                lcm = lcm * x.denominator // gcd(lcm, x.denominator)
        return lcm, [[int((x * lcm).numerator) for x in row] for row in S_q]

    # 1) Hyperplane collapse theorem: all 120 E_8 shell-1 roots (dim 1 & dim 7) have det = 0 AND adj = 0!
    roots = []

    def ext_roots(u, p, rem):
        if len(u) == 8:
            if sum(u) % 4 == 0 and sum(x * x for x in u) == 8:
                roots.append(tuple(u))
            return
        t = isqrt(rem)
        for a in range(-t if any(u) else 0, t + 1):
            if a % 2 == p:
                ext_roots(u + [a], p, rem - a * a)

    for p in (0, 1):
        ext_roots([], p, 8)
    assert len(roots) == 120
    nz_dim1 = nz_dim7 = 0
    for v in roots:
        s1 = [[v[i] * v[j] - (4 if i == j else 0) for j in R8] for i in R8]
        a1 = add(s1, P, 4)
        if det_int(a1) != 0 or any(adj_int(a1)[i][j] for i in R8 for j in R8):
            nz_dim1 += 1
        a7 = add(times(-1, s1), P, 4)
        if det_int(a7) != 0 or any(adj_int(a7)[i][j] for i in R8 for j in R8):
            nz_dim7 += 1
    assert nz_dim1 == 0 and nz_dim7 == 0

    # 2) Build P-stabilizer E_8 orthogonal symmetry group & complete pure D_8/E_8 orbits!
    s_ops = [add(I8, mm(C[i], C[j]), 1) for i, j in combinations(range(5), 2)]
    L_sym = list(H) + list(C) + [add(add(add(I8, H[0]), H[1]), H[2])] + [mm(s_ops[0], r) for r in s_ops[1:]]
    P_stab = []
    for g in L_sym:
        h_sc = dot(g[0], g[0])
        gPg = mm(mm(g, P), tr(g))
        if gPg == times(h_sc, P) or gPg == times(-h_sc, P):
            P_stab.append((h_sc, g))
    for i, j in combinations([0, 1, 2, 4], 2):
        g = add(I8, mm(C[i], C[j]), 1)
        P_stab.append((dot(g[0], g[0]), g))

    def full_orbit(sc0, S0):
        def canon(sc, S):
            g = sc
            for row in S:
                for x in row:
                    g = gcd(g, abs(x))
            return sc // g, tuple(tuple(x // g for x in row) for row in S)

        c0 = canon(sc0, S0)
        found = {c0}
        items = [c0]
        for sc, S in items:
            S_l = [list(r) for r in S]
            for h_sc, g in P_stab:
                S_new = mm(mm(g, S_l), tr(g))
                cn = canon(sc * h_sc, S_new)
                if cn not in found:
                    found.add(cn)
                    items.append(cn)
        return list(found)

    orb_Q = [(1, tuple(tuple(r) for r in C[j])) for j in range(5)] + [
        (1, tuple(tuple(-x for x in r) for r in C[j])) for j in range(5)
    ]
    orb_d8m1 = full_orbit(*proj_matrix_from_basis([(1, 1, 0, 0, 0, 0, 0, 0), (1, -1, 0, 0, 0, 0, 0, 0), (0, 0, 1, 1, 0, 0, 0, 0), (0, 0, 0, 0, 1, 1, 0, 0)]))
    orb_e8h2 = full_orbit(*proj_matrix_from_basis([(1, 1, 1, 1, 0, 0, 0, 0), (1, -1, 0, 0, 1, -1, 0, 0), (0, 0, 1, -1, 0, 0, 1, -1), (1, 1, -1, -1, 1, 1, -1, -1)]))
    orb_3p = full_orbit(*proj_matrix_from_basis([(1, 1, 0, 0, 0, 0, 0, 0), (0, 0, 1, 1, 0, 0, 0, 0), (0, 0, 0, 0, 1, 1, 0, 0)]))
    orb_5p = [(sc, tuple(tuple(-x for x in r) for r in S)) for sc, S in orb_3p]
    orb_35p = orb_3p + orb_5p
    assert len(orb_Q) == 10 and len(orb_d8m1) == 192 and len(orb_e8h2) == 1152 and len(orb_3p) == 576 and len(orb_35p) == 1152

    # 3) Exact orbit moment evaluator + P-decoupling verification on EVERY single corner!
    def eval_orbit_raw(orb, check_P_decoupling=True):
        mass = Fraction(0)
        first = [Fraction(0)] * 36
        cov = [[Fraction(0)] * 36 for _ in range(36)]
        rk8 = rk7 = p_anti_rk8 = p_eig_plus = p_eig_minus = nbd = 0
        for sc, S_t in orb:
            S = [list(r) for r in S_t]
            assert mm(S, S) == times(sc * sc, I8)
            if any(S[i][j] != 0 for i in R8 for j in R8 if (i ^ j) & 1):
                nbd += 1
            a = add(S, P, sc)
            d = det_int(a)
            adj_a = adj_int(a, d)
            if d != 0:
                rk8 += 1
                M = [[d * P[k][l] - 2 * sc * adj_a[k][l] for l in R8] for k in R8]
                if check_P_decoupling:
                    assert add(mm(P, M), mm(M, P)) == Z8
                    p_anti_rk8 += 1
            elif any(adj_a[k][l] for k in R8 for l in R8):
                rk7 += 1
                M = [[-2 * sc * adj_a[k][l] for l in R8] for k in R8]
                if check_P_decoupling:
                    if mm(P, adj_a) == adj_a:
                        p_eig_plus += 1
                    elif mm(P, adj_a) == times(-1, adj_a):
                        p_eig_minus += 1
                    else:
                        raise AssertionError("Rank-7 adjugate failed P eigenvector theorem!")
            else:
                continue
            f_wt = Fraction(1, sc ** 16)
            mass += f_wt * d * d
            w = [sum(t * M[k][l] for k, l, t in g) for g in rows_ax]
            if check_P_decoupling:
                if d != 0:
                    assert all(w[i] == 0 for i in comm_P)
                else:
                    assert all(w[i] == 0 for i in anti_P)
            for x, rx in enumerate(w):
                if rx:
                    first[x] += f_wt * rx * d
                    for y, ry in enumerate(w):
                        if ry:
                            cov[x][y] += f_wt * rx * ry
        return {
            "mass": mass,
            "first": first,
            "cov": cov,
            "n": len(orb),
            "nbd": nbd,
            "rk8": rk8,
            "rk7": rk7,
            "p_anti_rk8": p_anti_rk8,
            "p_eig_plus": p_eig_plus,
            "p_eig_minus": p_eig_minus,
        }

    st_Q = eval_orbit_raw(orb_Q)
    st_d8 = eval_orbit_raw(orb_d8m1)
    st_e8 = eval_orbit_raw(orb_e8h2)
    st_3p = eval_orbit_raw(orb_3p)
    st_5p = eval_orbit_raw(orb_5p)
    assert st_3p["p_eig_plus"] == 576 and st_5p["p_eig_minus"] == 576
    assert st_Q["p_anti_rk8"] == 9 and st_d8["p_anti_rk8"] == 192 and st_e8["p_anti_rk8"] == 1152

    def combine_stats(weighted_list):
        mass = sum(w * st["mass"] for w, st in weighted_list)
        first = [sum(w * st["first"][x] for w, st in weighted_list) for x in range(36)]
        cov = [[sum(w * st["cov"][x][y] for w, st in weighted_list) for y in range(36)] for x in range(36)]
        assert mass > 0 and all(x == 0 for x in first)
        return mass, cov

    idx_III, idx_JXJ, idx_JZJ = axes.index("III"), axes.index("JXJ"), axes.index("JZJ")
    idx_loa = [i for i in anti_P if i not in hi_idx][0]
    idx_loc = [i for i in comm_P if i not in hi_idx][0]

    def verify_exact_spin27(weighted_list):
        mass, cov = combine_stats(weighted_list)
        u = cov[idx_loa][idx_loa] / (64 * mass)
        for i in range(36):
            for j in range(36):
                val = cov[i][j] / (64 * mass)
                targ = u * (3 if i in hi_idx else 1) if i == j else Fraction(0)
                assert val == targ, f"Mismatch at ({axes[i]}, {axes[j]}): {val} vs {targ}"
        return {
            "total_corners": sum(st["n"] for _, st in weighted_list),
            "non_block_diagonal_corners": sum(st["nbd"] for _, st in weighted_list),
            "rk8_corners": sum(st["rk8"] for _, st in weighted_list),
            "rk7_corners": sum(st["rk7"] for _, st in weighted_list),
            "exact_mass": str(mass),
            "exact_u": str(u),
            "all_1296_covariance_entries_exact_Spin27": True,
            "JZJ_over_u": "3",
            "neutral_lines_needed": 0,
        }

    # Exact Target Seed 1 (1,354 corners): 2*d8_mix_1 + 24*orb_Q + 1*(orb_3p + orb_5p)
    seed1_res = verify_exact_spin27([(2, st_d8), (24, st_Q), (1, st_3p), (1, st_5p)])
    # Exact Target Seed 2 (2,496 corners, ZERO quaternionic orbit): 2*e8_half_2 + 3*d8_mix_1 + 3*(orb_3p + orb_5p)
    seed2_res = verify_exact_spin27([(2, st_e8), (3, st_d8), (3, st_3p), (3, st_5p)])

    # Overshoot Seed (2,304 corners): 4*e8_half_2 + 3*(orb_3p + orb_5p) -> JZJ/u = 5!
    m_ov, c_ov = combine_stats([(4, st_e8), (3, st_3p), (3, st_5p)])
    u_ov = c_ov[idx_loa][idx_loa] / (64 * m_ov)
    assert c_ov[idx_loc][idx_loc] / (64 * m_ov) == u_ov
    assert c_ov[idx_III][idx_III] / (64 * m_ov * u_ov) == 3 and c_ov[idx_JXJ][idx_JXJ] / (64 * m_ov * u_ov) == 3
    assert c_ov[idx_JZJ][idx_JZJ] / (64 * m_ov * u_ov) == 5

    # Planted negative controls on Seed 1:
    # (a) Drop 5-planes (keep 2*orb_3p only) -> exact off-diagonal cov(III, JXJ) = 3u != 0!
    m_f1, c_f1 = combine_stats([(2, st_d8), (24, st_Q), (2, st_3p)])
    u_f1 = c_f1[idx_loa][idx_loa] / (64 * m_f1)
    off_III_JXJ_fault = c_f1[idx_III][idx_JXJ] / (64 * m_f1 * u_f1)
    assert off_III_JXJ_fault == 3
    # (b) Drop all 3/5-planes -> all 20 P-commuting axes (III, JXJ, 18 low) collapse to 0!
    m_f2, c_f2 = combine_stats([(2, st_d8), (24, st_Q)])
    assert all(c_f2[i][i] == 0 for i in comm_P)
    # (c) Perturb iw_Q = 24 -> 25 -> JZJ/u shifts from 3 to 37/12!
    m_f3, c_f3 = combine_stats([(2, st_d8), (25, st_Q), (1, st_3p), (1, st_5p)])
    jzj_pert = c_f3[idx_JZJ][idx_JZJ] / c_f3[idx_loa][idx_loa]
    assert jzj_pert == Fraction(37, 12)

    # 4) Exact V_const = {h in so(16) : E h E = const} over F_p AND universal single-kernel commutant audit!
    skew16_words = ["".join(v) for v in product("IXJZ", repeat=4) if v.count("J") % 2 == 1]
    sym16_words = ["".join(v) for v in product("IXJZ", repeat=4) if v.count("J") % 2 == 0]
    tri16 = [(r, c) for r in range(16) for c in range(r + 1, 16)]

    def compute_Vconst(S_sample):
        Es_mod = []
        for sc, S_t in S_sample:
            isc = invp(sc)
            S = [list(r) for r in S_t]
            E = block(S, Z8, Z8, times(-1, S))
            Es_mod.append([[(x * isc) % P2 for x in row] for row in E])

        def mm_p(A, B):
            col = list(zip(*B))
            return [[sum(x * y for x, y in zip(u, v)) % P2 for v in col] for u in A]

        cols_diff = []
        for wname in skew16_words:
            h = word(wname)
            v0 = mm_p(mm_p(Es_mod[0], h), Es_mod[0])
            col = []
            for e in Es_mod[1:]:
                vk = mm_p(mm_p(e, h), e)
                for r, c in tri16:
                    col.append((vk[r][c] - v0[r][c]) % P2)
            cols_diff.append(col)
        M_h = [[cols_diff[j][i] for j in range(120)] for i in range(len(cols_diff[0]))]
        r_h = 0
        piv_h = []
        for c in range(120):
            piv = next((i for i in range(r_h, len(M_h)) if M_h[i][c] != 0), None)
            if piv is None:
                continue
            M_h[r_h], M_h[piv] = M_h[piv], M_h[r_h]
            iv = invp(M_h[r_h][c])
            M_h[r_h] = [(x * iv) % P2 for x in M_h[r_h]]
            for i in range(len(M_h)):
                if i != r_h and M_h[i][c] != 0:
                    f = M_h[i][c]
                    M_h[i] = [(M_h[i][j] - f * M_h[r_h][j]) % P2 for j in range(120)]
            piv_h.append(c)
            r_h += 1
        return [skew16_words[c] for c in range(120) if c not in piv_h]

    vc_Q = compute_Vconst(orb_Q)
    vc_s1 = compute_Vconst(orb_d8m1[:8] + orb_Q[:3] + orb_3p[:4])
    vc_s2 = compute_Vconst(orb_e8h2[:8] + orb_d8m1[:4] + orb_3p[:4])
    assert len(vc_Q) == 10 and vc_s1 == ["JIII"] and vc_s2 == ["JIII"]

    sym_comm_G04 = [s for s in sym16_words if all(op(G[i], word(s)) == Z16 for i in range(5))]
    assert sym_comm_G04 == ["IIII", "IIIX", "IIIZ", "IIJJ", "ZJXJ", "ZJZJ"]
    vc_Q_set = set(vc_Q)
    comm_hits_in_vcQ = set()
    comm_map = {}
    for ws in sym_comm_G04:
        W = word(ws)

        def id_sk(M):
            if M == Z16:
                return "0"
            for s in skew16_words:
                m = word(s)
                if M == times(2, m):
                    return "+" + s
                if M == times(-2, m):
                    return "-" + s
            return "other"

        k5s, k6s = id_sk(op(G[5], W)), id_sk(op(G[6], W))
        comm_map[ws] = {"G5_comm_half": k5s, "G6_comm_half": k6s}
        for ks in (k5s, k6s):
            if ks != "0" and ks[1:] in vc_Q_set:
                comm_hits_in_vcQ.add(ks[1:])
    assert comm_hits_in_vcQ == {"JIII"}

    return {
        "P_decoupling_and_hyperplane_collapse": {
            "P_commuting_axes_count": len(comm_P),
            "P_anticommuting_axes_count": len(anti_P),
            "E8_120_hyperplane_dim1_rk_ge_7": nz_dim1,
            "E8_120_hyperplane_dim7_rk_ge_7": nz_dim7,
            "D8_576_3planes_all_P_eig_plus1": st_3p["p_eig_plus"],
            "D8_576_5planes_all_P_eig_minus1": st_5p["p_eig_minus"],
            "invertible_corners_all_P_anticommuting": st_Q["p_anti_rk8"] + st_d8["p_anti_rk8"] + st_e8["p_anti_rk8"],
        },
        "pure_E8_D8_overshoot_JZJ_eq_5": {
            "weights": "4 * e8_half_2 (1152) + 3 * paired D8 3/5-planes (1152)",
            "III_over_u": "3",
            "JXJ_over_u": "3",
            "XII_ZII_JJI_JZJ_over_u": "5",
        },
        "exact_Spin27_Seed1_1354_corners": {
            "weights": "2 * d8_mix_1 (192) + 24 * E8_shell1_quat (10) + 1 * paired D8 3/5-planes (1152)",
            **seed1_res,
        },
        "exact_Spin27_Seed2_2496_corners_no_quat": {
            "weights": "2 * e8_half_2 (1152) + 3 * d8_mix_1 (192) + 3 * paired D8 3/5-planes (1152)",
            **seed2_res,
        },
        "planted_negative_controls_on_Seed1": {
            "drop_5planes_offdiag_III_JXJ_over_u": str(off_III_JXJ_fault),
            "drop_all_35planes_all_20_Pcomm_zero": True,
            "perturb_iwQ_24_to_25_JZJ_over_u": str(jzj_pert),
        },
        "V_const_and_single_kernel_transfer_audit": {
            "V_const_E8_quat_4planes_dim": len(vc_Q),
            "V_const_E8_quat_4planes_basis": vc_Q,
            "V_const_Seed1_basis": vc_s1,
            "V_const_Seed2_basis": vc_s2,
            "sym_comm_G04_map": comm_map,
            "intersection_with_Vconst_even_on_quat_4planes": sorted(comm_hits_in_vcQ),
        },
    }


def main():
    t0 = time.time()
    receipt = {"wave": "2j", "thread": "4j", "frontier1": {}, "frontier2": {}}

    print("Running Wave 2j Thread 4j Verifier...")
    C_tab, D_tab = build_theta_tables()
    f1 = verify_frontier1_fbf_loop_massey(C_tab, D_tab)
    receipt["frontier1"] = f1
    print(f"  [PASS] Frontier 1 ({time.time() - t0:.1f}s): 59/59 non-coboundary ker(M_B), k=6/10/14/18 threshold ladder, 3r>4 & 3r>8 multi-cocycle m4=0 at k=12 (r=3) & k=14 (r=5), global delta^2=0 & dim End=1, asymmetric E(4,24) all 16/16 Phi_2=0")

    t1 = time.time()
    f2a = verify_frontier2a_3shell_e8_level234()
    receipt["frontier2"]["2a_threeshell_e8_level234_and_middle_level4"] = f2a
    print(f"  [PASS] Frontier 2(a) ({time.time() - t1:.1f}s): 2-shell [28->14->6->2->0] control vs 3-shell [170->170->170->170->170] all 21/21 (P_5: 228 adm, 21/21), L012 consistent without d_W=12, all 5 classes pass self-dual L4 (15/15) + sparse L4 pruning + A_3/P_3 & A_4/P_4 enclosed")

    t2 = time.time()
    f2b = verify_frontier2b_nonblock_8d_spin27()
    receipt["frontier2"]["2b_nonblock_8d_reflection_seeds_spin27"] = f2b
    print(f"  [PASS] Frontier 2(b) ({time.time() - t2:.1f}s): 20 vs 16 P-decoupling & hyperplane collapse, pure E_8/D_8 JZJ/u = 5 overshoot, exact 1296/1296 Spin(2,7) covariance (JZJ/u=3, 0 neutral lines) on Seed 1 (1354) & Seed 2 (2496), V_const & single-kernel audit")

    receipt["total_runtime_seconds"] = round(time.time() - t0, 2)
    RECEIPT_OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(RECEIPT_OUT, "w", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2, sort_keys=True)
    print(f"ALL CHECKS PASSED in {receipt['total_runtime_seconds']}s! Wrote receipt to {RECEIPT_OUT}")


if __name__ == "__main__":
    main()
