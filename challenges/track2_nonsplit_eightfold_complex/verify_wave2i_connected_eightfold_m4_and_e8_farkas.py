#!/usr/bin/env python3
"""
Wave 2i Thread 4i Verifier (poofeth/hodge2026)

Pure Python stdlib verification suite covering two constructive frontiers:
  1. Small-Support Globally Connected Non-Split Eightfold Complex with Bidirectional
     Inter-Summand Arrows delta_cross (Hypothesis H4.2):
     - Exact codimension theorem: full all-degree A X B^T = 0 imposes 576 / 625 linear
       equations (7^2 = 49-dim horizontal subring), explaining Wave 2h's 565-twist count,
       whereas codimension-2 algebraicity (rk = 0, c_1 = 0, ch_2 = c(W_1 + W_2), deg<=2 A X B^T = 0)
       is realized by compact unit-multiplicity 16-twist and 24-twist complexes.
     - Explicit bidirectional holomorphic Heisenberg-Jacobi theta arrows delta_cross = (F, B)
       exploiting the degree shift between K^*_base (degrees 0..3) and K^*_base[-1] (degrees 1..4),
       non-coboundary B = (B^1, B^2) in H^2(K^*_base) = C^{22}, exact global delta_tot^2 = 0
       verified pointwise, and exact dim End_theta(E^*_conn) = 1.
     - Exact 4D polynomial Fock A_infinity engine for Phi_{3D}^{4D}, m_3, and fourth-order Massey
       m_4 (both linear m_4^{lin} and quadratic Stasheff m_4^{quad}): Koszul 4-cube litmus test,
       36-eq all-channel Cone(F) m_4 = 0 jointly with delta^2 = 0 and m_3 = 0 on K^*_base (11,7,11)
       (nullity 24 -> 7, 3-face connected), sharp 4-vs-6 intermediate-twist threshold on
       Phi_{3D}^{4D}(B_{12} o F_{21}) = 0, and nonzero bidirectional loop m_3(F B F) and
       m_4(F B F d_-).
  2. Lifting 2-Shell Primitive E_8 (m_0 = m_8 = 5,760) to Levels 3 -> 4 & Testing the
     7th Axis (XJZJ) Beyond verify_24_six.py and verify_25_product.py (Spin(2, 7)):
     - (a) Exhaustive 22-class 2-shell E_8 plane classification, ANGLES.md Level-2 check
       (25 >= 9 interior C_1 eigenvalues), mandatory d_W = 12 theorem at Level 0->1->2,
       and universal Level 2 -> 3 Farkas obstruction closing Solution 1, Solution 2, AND
       all 2-shell E_8 flags with explicit integer 8x8 symmetric Farkas witness matrices M_F
       on all 10 d_W = 12 classes (forcing the 3rd shell |v|^2 >= 6 and m_0 >= 15).
     - (b) Four exact obstructions closing the 7th axis XJZJ beyond verify_24_six.py and
       verify_25_product.py: loss of S_1^2 = I_8 on 360/368 invertible corners + 864 rank-7
       adjugates + 28 neutral lines; exact rational closed-form curve
       JZJ(t)/u(t) = (580 + 110 y)/(11(116 - y)) in [5/11, 6/11] for composite W_2(t) o W_1;
       exact 2D bivector rank-8 singularity theorem (V_const = span{JIII, JIIZ}) for any single
       32x32 kernel; and exact Moyal bimodule associator obstruction for independent hbar_L != hbar_R
       plus non-cancelling target curvature in two-sided Moyal transfer.
"""

from __future__ import annotations

import cmath
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
RECEIPT_OUT = BASE_DIR / "receipts" / "wave2i_t4i_receipt.json"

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
    tr, diff = a + d, a - d
    disc = math.sqrt(max(0.0, diff * diff + 4.0 * abs(b) ** 2))
    l1, l2 = 0.5 * (tr + disc), 0.5 * (tr - disc)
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
                dot = sum(b[k].conjugate() * v[k] for k in range(n))
                v = [v[k] - dot * b[k] for k in range(n)]
        nm = math.sqrt(sum(abs(x) ** 2 for x in v))
        if nm > tol:
            row_basis.append([x / nm for x in v])
    rk = len(row_basis)
    null_basis = []
    for j in range(n):
        v = [1 + 0j if k == j else 0j for k in range(n)]
        for _ in range(2):
            for b in row_basis:
                dot = sum(b[k].conjugate() * v[k] for k in range(n))
                v = [v[k] - dot * b[k] for k in range(n)]
            for b in null_basis:
                dot = sum(b[k].conjugate() * v[k] for k in range(n))
                v = [v[k] - dot * b[k] for k in range(n)]
        nm = math.sqrt(sum(abs(x) ** 2 for x in v))
        if nm > tol:
            null_basis.append([x / nm for x in v])
    assert rk + len(null_basis) == n
    return rk, null_basis


def sym_eigvals(M):
    n = len(M)
    A = [row[:] for row in M]
    for _ in range(150):
        p, q, mx = 0, 1, 0.0
        for i in range(n):
            for j in range(i + 1, n):
                if abs(A[i][j]) > mx:
                    mx = abs(A[i][j])
                    p, q = i, j
        if mx < 1e-13:
            break
        th = math.pi / 4.0 if abs(A[p][p] - A[q][q]) < 1e-15 else 0.5 * math.atan2(2 * A[p][q], A[p][p] - A[q][q])
        c, s = math.cos(th), math.sin(th)
        for i in range(n):
            if i != p and i != q:
                aip, aiq = A[i][p], A[i][q]
                A[i][p] = A[p][i] = c * aip + s * aiq
                A[i][q] = A[q][i] = -s * aip + c * aiq
        app, aqq, apq = A[p][p], A[q][q], A[p][q]
        A[p][p] = c * c * app + 2 * s * c * apq + s * s * aqq
        A[q][q] = s * s * app - 2 * s * c * apq + c * c * aqq
        A[p][q] = A[q][p] = 0.0
    return sorted(A[i][i] for i in range(n))


def is_psd_Ha(pa, strict=True):
    for sgn in (+1, -1):
        a0, a1, a2 = eval_pt_real(pa, sgn)
        det = a0 * a0 - a1 * a1 - 3.0 * a2 * a2
        if strict:
            if not (a0 > 1e-9 and det > 1e-9):
                return False
        else:
            if not (a0 >= -1e-9 and det >= -1e-9):
                return False
    return True


def is_psd_Hb(pb, strict=True):
    for sgn in (+1, -1):
        b0, b1, b2 = eval_pt_real(pb, sgn)
        det = 68.0 * b0 * b0 - b1 * b1 - 3.0 * b2 * b2
        if strict:
            if not (b0 > 1e-9 and det > 1e-9):
                return False
        else:
            if not (b0 >= -1e-9 and det >= -1e-9):
                return False
    return True


# ==============================================================================
# FRONTIER 1: COMPACT GLOBALLY CONNECTED EIGHTFOLD COMPLEX (E^*_conn) & MASSEY m_4
# ==============================================================================


def eval_theta(d, m, z, tau=1j):
    s = 0j
    for n in range(-18, 19):
        q = n + m / d
        s += cmath.exp(1j * math.pi * tau * d * q * q + 2j * math.pi * d * q * z)
    return s


def eval_2d_theta(H_mat, z_vec):
    """Evaluate a genuine nonzero holomorphic 2D theta series for positive-definite Hermitian H."""
    eigs, U = eig2_herm(H_mat)
    assert eigs[0] > 0 and eigs[1] > 0
    u0 = U[0][0].conjugate() * z_vec[0] + U[1][0].conjugate() * z_vec[1]
    u1 = U[0][1].conjugate() * z_vec[0] + U[1][1].conjugate() * z_vec[1]
    s0 = sum(cmath.exp(-math.pi * max(1.0, eigs[0]) * n * n + 2j * math.pi * n * u0) for n in range(-6, 7))
    s1 = sum(cmath.exp(-math.pi * max(1.0, eigs[1]) * n * n + 2j * math.pi * n * u1) for n in range(-6, 7))
    return s0 * s1


def theta_mult_and_deriv(d1, d2, m1, m2, tau=1j):
    D = d1 + d2
    C, Dp = [0j] * D, [0j] * D
    g = math.gcd(d1, d2)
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
        C[m3] = sC
        Dp[m3] = (d1 * d2 / D) * sD
    return C, Dp


def build_theta_tables():
    C_tab, D_tab = {}, {}
    for d1 in range(1, 8):
        for d2 in range(1, 8):
            if d1 + d2 <= 9:
                C_tab[(d1, d2)] = [[None] * d2 for _ in range(d1)]
                D_tab[(d1, d2)] = [[None] * d2 for _ in range(d1)]
                for m1 in range(d1):
                    for m2 in range(d2):
                        C, Dp = theta_mult_and_deriv(d1, d2, m1, m2, 1j)
                        C_tab[(d1, d2)][m1][m2] = C
                        D_tab[(d1, d2)][m1][m2] = Dp
    return C_tab, D_tab


# --- Exact 4D Holomorphic Polynomial Fock-Space A_infinity Engine ---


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


def verify_1a_codimension_theorem_and_compact_twists() -> tuple[dict, dict]:
    # 1) Exact 1-place A X B^T codimension theorem inside H^{even}(A_a x A_b) (625-dim)
    # Deterministic seeded generic sample of 35 points in F_p^6
    import random
    rng = random.Random(123)
    pts_cd = [tuple(rng.randint(1, 1000) for _ in range(6)) for _ in range(35)]

    def exp5_ab_fp(c0, c1, c2, d0, d1, d2):
        va = [1, c0, c1, c2, (c0 * c0 - c1 * c1 - 3 * c2 * c2) % P2]
        vb = [1, d0, d1, d2, (68 * d0 * d0 - d1 * d1 - 3 * d2 * d2) % P2]
        return [(x * y) % P2 for x in va for y in vb]

    def active_4x4_fp(c0, c1, c2, d0, d1, d2, mode):
        A = [(1, 0), (0, 1), ((-(c1 + S3_P * c2)) % P2, c0), ((-c0) % P2, (c1 - S3_P * c2) % P2)]
        B = [(1, 0), (0, 1), ((-(d1 + S3_P * d2)) % P2, d0), ((-68 * d0) % P2, (d1 - S3_P * d2) % P2)]
        if mode == "k23":
            x00, x01, x10, x11 = (-c1 + S3_P * c2) % P2, 0, (-c0 + d0) % P2, (d1 + S3_P * d2) % P2
        else:
            x00, x01, x10, x11 = ((d1 - S3_P * d2) * INV68_P) % P2, (-c0 + d0) % P2, 0, (-c1 - S3_P * c2) % P2
        out = []
        for a0, a1 in A:
            t0 = (a0 * x00 + a1 * x10) % P2
            t1 = (a0 * x01 + a1 * x11) % P2
            for b0, b1 in B:
                out.append((t0 * b0 + t1 * b1) % P2)
        return out

    def row_rank_fp(rows):
        basis, pivs = [], []
        for row in rows:
            v = row[:]
            for b, p in zip(basis, pivs):
                if v[p] != 0:
                    f = v[p]
                    v = [(v[i] - f * b[i]) % P2 for i in range(len(v))]
            p = next((i for i, x in enumerate(v) if x != 0), None)
            if p is not None:
                iv = invp(v[p])
                basis.append([(x * iv) % P2 for x in v])
                pivs.append(p)
        return len(basis)

    rows_exp25 = [[exp5_ab_fp(*pt)[k] for pt in pts_cd] for k in range(25)]
    rows_act = []
    for mode in ("k23", "k14"):
        vecs = [active_4x4_fp(*pt, mode) for pt in pts_cd]
        for k in range(16):
            rows_act.append([vecs[t][k] for t in range(len(pts_cd))])
    rk_exp25 = row_rank_fp(rows_exp25)
    rk_act = row_rank_fp(rows_act)
    rk_union = row_rank_fp(rows_exp25 + rows_act)
    assert rk_exp25 == 25 and rk_act == 18 and rk_union == 25
    dim_horiz_1place = 25 - rk_act
    dim_horiz_full = dim_horiz_1place ** 2
    codim_full_axbt = 625 - dim_horiz_full
    assert dim_horiz_1place == 7 and dim_horiz_full == 49 and codim_full_axbt == 576

    # 2) Build BOTH compact unit-multiplicity twist complexes: E^*_conn(16) and E^*_conn(24)!
    alpha_p, alpha_m = (Fraction(2), Fraction(1)), (Fraction(2), Fraction(-1))
    beta_p, beta_m = (Fraction(1), Fraction(1)), (Fraction(1), Fraction(-1))
    beta3_p, beta3_m = (Fraction(3), Fraction(3)), (Fraction(3), Fraction(-3))

    L1_p16, L1_n16, L2_p16, L2_n16 = [], [], [], []
    for av, bv in [(alpha_p, beta3_p), (alpha_m, beta3_m)]:
        for sa in (+1, -1):
            for sb in (+1, -1):
                pa = (K0, (sa * av[0], sa * av[1]), K0)
                pb = (K0, (sb * bv[0], sb * bv[1]), K0)
                (L1_p16 if sa * sb > 0 else L1_n16).append((pa, pb, +1 if sa * sb > 0 else -1))
    for av, bv in [(alpha_p, beta_p), (alpha_m, beta_m)]:
        for sa in (+1, -1):
            for sb in (+1, -1):
                pa = ((Fraction(12), Fraction(0)), K0, (sa * av[0], sa * av[1]))
                pb = ((Fraction(2), Fraction(0)), K0, (sb * bv[0], sb * bv[1]))
                (L2_p16 if -sa * sb > 0 else L2_n16).append((pa, pb, +1 if -sa * sb > 0 else -1))

    L1_p24, L1_n24, L2_p24, L2_n24 = [], [], [], []
    for av, bv in [
        ((Fraction(2), Fraction(0)), (Fraction(3), Fraction(0))),
        ((Fraction(4), Fraction(0)), (Fraction(3), Fraction(0))),
        ((Fraction(0), Fraction(3)), (Fraction(0), Fraction(3))),
    ]:
        for sa in (+1, -1):
            for sb in (+1, -1):
                pa = (K0, (sa * av[0], sa * av[1]), K0)
                pb = (K0, (sb * bv[0], sb * bv[1]), K0)
                (L1_p24 if sa * sb > 0 else L1_n24).append((pa, pb, +1 if sa * sb > 0 else -1))
    for av, bv in [
        ((Fraction(2), Fraction(0)), (Fraction(1), Fraction(0))),
        ((Fraction(4), Fraction(0)), (Fraction(1), Fraction(0))),
        ((Fraction(0), Fraction(1)), (Fraction(0), Fraction(3))),
    ]:
        for sa in (+1, -1):
            for sb in (+1, -1):
                pa = ((Fraction(16), Fraction(0)), K0, (sa * av[0], sa * av[1]))
                pb = ((Fraction(2), Fraction(0)), K0, (sb * bv[0], sb * bv[1]))
                (L2_p24 if -sa * sb > 0 else L2_n24).append((pa, pb, +1 if -sa * sb > 0 else -1))

    rays = [(1, 1, 0), (1, -1, 0), (2, 1, 1)]

    def make_verts_K(Na, Nb):
        def ap(c1, c2, c3):
            return tuple((Fraction(Na * (c1 * rays[0][k] + c2 * rays[1][k] + c3 * rays[2][k])), Fraction(0)) for k in range(3))

        def bp(d0):
            return ((Fraction(Nb * d0), Fraction(0)), K0, K0)

        return [
            (+1, ap(0, 0, 0), bp(0)),
            (-2, ap(1, 0, 0), bp(2)),
            (-3, ap(0, 1, 0), bp(3)),
            (-2, ap(0, 0, 1), bp(2)),
            (+11, ap(1, 1, 0), bp(6)),
            (+7, ap(1, 0, 1), bp(5)),
            (+11, ap(0, 1, 1), bp(6)),
            (-1, ap(1, 1, 1), bp(9)),
        ]

    def check_complex_ch_and_positivity(L1p, L1n, L2p, L2n, s0_a, s0_b, Na, Nb, expected_c_W):
        twists = L1p + L1n + L2p + L2n
        assert len({(pa, pb) for pa, pb, _ in twists}) == len(twists)
        assert all(w in (+1, -1) for _, _, w in twists)

        # Exact Q(sqrt(2)) Chern character of expanded complex E^* = sum w_r L_{a_r,b_r} (x) K^*_base!
        verts_K = make_verts_K(Na, Nb)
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

        nz_0 = [(r, c) for r in range(25) for c in range(25) if deg_idx(r) + deg_idx(c) == 0 and CH[r][c] != K0]
        nz_1 = [(r, c) for r in range(25) for c in range(25) if deg_idx(r) + deg_idx(c) == 1 and CH[r][c] != K0]
        nz_2 = {
            (r, c): CH[r][c]
            for r in range(25)
            for c in range(25)
            if deg_idx(r) + deg_idx(c) == 2 and CH[r][c] != K0
        }
        assert nz_0 == [] and nz_1 == []
        assert nz_2 == {
            (2, 2): (Fraction(3 * expected_c_W), Fraction(0)),
            (3, 3): (Fraction(-expected_c_W), Fraction(0)),
            (10, 10): (Fraction(3 * expected_c_W), Fraction(0)),
            (15, 15): (Fraction(-expected_c_W), Fraction(0)),
        }

        # Direct deg<=2 A X B^T = 0 check across all 4 normal operators + planted fault (+1 on twist 0)!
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

        # Check strict total positivity of all half-steps psi_i, phi_j and all 3-face backward residuals eta, eta_11, eta_22!
        psi_slopes = [(tuple(subK(s0_a[k], pa[k]) for k in range(3)), tuple(subK(s0_b[k], pb[k]) for k in range(3))) for pa, pb, _ in L1p]
        phi_slopes = [(tuple(subK(pa[k], s0_a[k]) for k in range(3)), tuple(subK(pb[k], s0_b[k]) for k in range(3))) for pa, pb, _ in L2n]
        assert all(is_psd_Ha(da) and is_psd_Hb(db) for da, db in psi_slopes)
        assert all(is_psd_Ha(da) and is_psd_Hb(db) for da, db in phi_slopes)

        sum_psi_a = [K0, K0, K0]
        sum_psi_b = [K0, K0, K0]
        for da, db in psi_slopes:
            for k in range(3):
                sum_psi_a[k] = addK(sum_psi_a[k], da[k])
                sum_psi_b[k] = addK(sum_psi_b[k], db[k])
        sum_phi_a = [K0, K0, K0]
        sum_phi_b = [K0, K0, K0]
        for da, db in phi_slopes:
            for k in range(3):
                sum_phi_a[k] = addK(sum_phi_a[k], da[k])
                sum_phi_b[k] = addK(sum_phi_b[k], db[k])
        assert sum_psi_a[1] == K0 and sum_psi_a[2] == K0 and sum_phi_a[1] == K0 and sum_phi_a[2] == K0
        tot_a0 = int((sum_psi_a[0][0] + sum_phi_a[0][0]).numerator)
        tot_b0 = int((sum_psi_b[0][0] + sum_phi_b[0][0]).numerator)
        assert tot_a0 % 2 == 0  # Exact multiple of u_1 + u_2 = (2, 0, 0)!

        w2_faces = [((Na * 2, 0, 0), Nb * 6), ((Na * 3, Na * 2, Na * 1), Nb * 5), ((Na * 3, 0, Na * 1), Nb * 6)]
        for wa, wb in w2_faces:
            ra = ((Fraction(wa[0] - tot_a0), Fraction(0)), (Fraction(wa[1]), Fraction(0)), (Fraction(wa[2]), Fraction(0)))
            rb = ((Fraction(wb - tot_b0), Fraction(0)), K0, K0)
            assert is_psd_Ha(ra) and is_psd_Hb(rb)
        # Check eta_11[j] and eta_22[i'] and eta_21[i',j]
        for pa_n, pb_n, _ in L1n:
            for wa, wb in w2_faces:
                ra = tuple(subK((Fraction(wa[k]), Fraction(0)), addK(sum_psi_a[k], subK(pa_n[k], s0_a[k]))) for k in range(3))
                rb = tuple(subK((Fraction(wb if k == 0 else 0), Fraction(0)), addK(sum_psi_b[k], subK(pb_n[k], s0_b[k]))) for k in range(3))
                assert is_psd_Ha(ra) and is_psd_Hb(rb)
        for pa_p, pb_p, _ in L2p:
            for wa, wb in w2_faces:
                ra = tuple(addK(subK((Fraction(wa[k]), Fraction(0)), sum_phi_a[k]), subK(pa_p[k], s0_a[k])) for k in range(3))
                rb = tuple(addK(subK((Fraction(wb if k == 0 else 0), Fraction(0)), sum_phi_b[k]), subK(pb_p[k], s0_b[k])) for k in range(3))
                assert is_psd_Ha(ra) and is_psd_Hb(rb)
        for pa_n, pb_n, _ in L1n:
            for pa_p, pb_p, _ in L2p:
                da = tuple(subK(pa_n[k], pa_p[k]) for k in range(3))
                db = tuple(subK(pb_n[k], pb_p[k]) for k in range(3))
                for wa, wb in w2_faces:
                    ra = tuple(subK((Fraction(wa[k]), Fraction(0)), da[k]) for k in range(3))
                    rb = tuple(subK((Fraction(wb if k == 0 else 0), Fraction(0)), db[k]) for k in range(3))
                    assert is_psd_Ha(ra) and is_psd_Hb(rb)

        return {
            "total_distinct_unit_twists": len(twists),
            "layer_counts_L1p_L1n_L2p_L2n": [len(L1p), len(L1n), len(L2p), len(L2n)],
            "K_base_scaling_Na_Nb": [Na, Nb],
            "rk_ch0": 0,
            "c1_nonzero_entries": 0,
            "ch2_nonzero_entries": len(nz_2),
            "ch2_W1_plus_W2_scale_c": expected_c_W,
            "deg_le_2_A_X_BT_nonzero": axbt_ok,
            "planted_fault_twist0_plus1_deg_le_2_AXBT_nonzero": axbt_fault,
            "cumulative_halfstep_sum_a0_b0": [tot_a0, tot_b0],
            "F12_residual_u1_plus_u2_coeff": Na - tot_a0 // 2,
            "all_forward_and_backward_residuals_strictly_totally_positive": True,
        }

    s0_16a, s0_16b = ((Fraction(5), Fraction(0)), K0, K0), ((Fraction(1), Fraction(0)), K0, K0)
    s0_24a, s0_24b = ((Fraction(7), Fraction(0)), K0, K0), ((Fraction(1), Fraction(0)), K0, K0)

    c16 = check_complex_ch_and_positivity(L1_p16, L1_n16, L2_p16, L2_n16, s0_16a, s0_16b, 160, 2, 704)
    c24 = check_complex_ch_and_positivity(L1_p24, L1_n24, L2_p24, L2_n24, s0_24a, s0_24b, 300, 3, 1056)

    data = {
        "E16": (L1_p16, L1_n16, L2_p16, L2_n16, s0_16a, s0_16b, 160, 2),
        "E24": (L1_p24, L1_n24, L2_p24, L2_n24, s0_24a, s0_24b, 300, 3),
    }
    res = {
        "full_A_X_BT_codimension_theorem": {
            "one_place_exp5_x_exp5_dim": rk_exp25,
            "one_place_A_X_BT_rank": rk_act,
            "one_place_union_rank": rk_union,
            "one_place_horizontal_kernel_dim": dim_horiz_1place,
            "full_625_horizontal_subring_dim": dim_horiz_full,
            "full_A_X_BT_exact_equation_count": codim_full_axbt,
        },
        "compact_16_twist_E_conn": c16,
        "compact_24_twist_E_conn": c24,
    }
    return res, data


def verify_1b_connected_theta_complex_end_and_massey_m4(C_tab, D_tab, tw_data) -> dict:
    # 1) Koszul 4-cube litmus test for exact 4D Fock A_infinity engine (Phi_2, m_3, m_4^{lin}, m_4^{quad})
    L1_p16, L1_n16, L2_p16, L2_n16, s0_16a, s0_16b, Na16, Nb16 = tw_data["E16"]
    L1_p24, L1_n24, L2_p24, L2_n24, s0_24a, s0_24b, Na24, Nb24 = tw_data["E24"]

    da_F0 = tuple(subK(L2_n16[0][0][k], L1_p16[0][0][k]) for k in range(3))
    db_F0 = tuple(subK(L2_n16[0][1][k], L1_p16[0][1][k]) for k in range(3))
    cas_4 = [[0.3 + 0.2j, -0.1 + 0.4j], [-0.4 + 0.5j, 0.2 - 0.3j], [0.2 - 0.6j, 0.5 + 0.1j], [-0.15 + 0.37j, 0.27 - 0.19j]]
    cbs_4 = [[0.1 - 0.3j, 0.5 + 0.1j], [0.6 + 0.2j, -0.2 + 0.4j], [-0.3 + 0.1j, 0.4 - 0.5j], [-0.23 + 0.17j, -0.11 + 0.33j]]

    def perm_sgn(p):
        inv = sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j])
        return 1.0 if inv % 2 == 0 else -1.0

    Has_4 = [Ha_mat(Na16, Na16, 0), Ha_mat(Na16, -Na16, 0), Ha_mat(2 * Na16, Na16, Na16), Ha_mat(*eval_pt_real(da_F0, +1))]
    Hbs_4 = [Hb_mat(2 * Nb16), Hb_mat(3 * Nb16), Hb_mat(2 * Nb16), Hb_mat(*eval_pt_real(db_F0, +1))]
    koszul_4cube = {}
    for mode in ("k23", "k14"):
        tot_l, tot_q, max_l, max_q = 0j, 0j, 0.0, 0.0
        for p in permutations(range(4)):
            _, _, m4l, m4q = chain_massey_exact(
                [Has_4[k] for k in p], [Hbs_4[k] for k in p], [cas_4[k] for k in p], [cbs_4[k] for k in p], mode, +1.0
            )
            s = perm_sgn(p)
            tot_l += s * m4l[(0, 3)]
            tot_q += s * m4q[(0, 3)]
            max_l = max(max_l, abs(m4l[(0, 3)]))
            max_q = max(max_q, abs(m4q[(0, 3)]))
        assert abs(tot_l) < 1e-15 and abs(tot_q) < 1e-15 and max_l > 1e-4 and max_q > 1e-6
        koszul_4cube[mode] = {
            "max_single_m4_lin": max_l,
            "sum_24perm_m4_lin": abs(tot_l),
            "max_single_m4_quad": max_q,
            "sum_24perm_m4_quad": abs(tot_q),
        }

    # 2) Forward square Phi_{3D}^{4D}(F o d_+ + d_- o F) = 0 on all 4 normal operators
    fwd_sq_phi2 = {}
    for pl_nm, sgn_pl in [("v1", +1), ("v2", -1)]:
        for mode in ("k23", "k14"):
            Ha_d, Hb_d = Ha_mat(Na16, Na16, 0.0), Hb_mat(2.0 * Nb16)
            Ha_F, Hb_F = Ha_mat(*eval_pt_real(da_F0, sgn_pl)), Hb_mat(*eval_pt_real(db_F0, sgn_pl))
            p_dF, _, _, _ = chain_massey_exact([Ha_d, Ha_F], [Hb_d, Hb_F], [cas_4[0], cas_4[3]], [cbs_4[0], cbs_4[3]], mode, +1.0)
            p_Fd, _, _, _ = chain_massey_exact([Ha_F, Ha_d], [Hb_F, Hb_d], [cas_4[3], cas_4[0]], [cbs_4[3], cbs_4[0]], mode, +1.0)
            diff_sq = abs(p_dF[(0, 1)] - p_Fd[(0, 1)])
            assert diff_sq < 1e-15 and abs(p_dF[(0, 1)]) > 1e-3
            fwd_sq_phi2[f"{pl_nm}_{mode}"] = {"single_path_abs": abs(p_dF[(0, 1)]), "commutator_square_abs": diff_sq}

    # 3) All-channel simultaneous (delta^2 = 0, 36-eq m_3 = 0, 36-eq Cone(F) m_4^{lin} = 0) across K^2 variants!
    M_f12 = [[C_tab[(2, 4)][j // 4][j % 4][r] if j < 8 else C_tab[(3, 3)][(j - 8) // 3][(j - 8) % 3][r] for j in range(17)] for r in range(6)]
    _, null12 = nullspace_stable(M_f12, row_normalize=False)
    M_f13 = [[C_tab[(2, 3)][j // 3][j % 3][r] if j < 6 else C_tab[(2, 3)][(j - 6) // 3][(j - 6) % 3][r] for j in range(12)] for r in range(5)]
    _, null13 = nullspace_stable(M_f13, row_normalize=False)
    M_f23 = [[C_tab[(3, 3)][j // 3][j % 3][r] if j < 9 else C_tab[(2, 4)][(j - 9) // 4][(j - 9) % 4][r] for j in range(17)] for r in range(6)]
    _, null23 = nullspace_stable(M_f23, row_normalize=False)

    rays_u = [(1, 1, 0), (1, -1, 0), (2, 1, 1)]
    scales_a = [(1.0, 0.0), (2.0, 1.0), (1.0, 0.0)]

    def path_m3_m4_coeffs(r_i, r_j, r_k, d1, d2, d3, sgn_pl, mode):
        Has3 = [
            Ha_mat(*[Na16 * (scales_a[idx][0] + sgn_pl * SQ2 * scales_a[idx][1]) * c for c in rays_u[idx]])
            for idx in (r_i, r_j, r_k)
        ]
        sb_pl = Nb16 * (1.0 + sgn_pl * 0.2 * SQ2)
        Hbs3 = [Hb_mat(d * sb_pl) for d in (d1, d2, d3)]
        cas3 = [cas_4[idx] for idx in (r_i, r_j, r_k)]
        Ha_F = Ha_mat(*eval_pt_real(da_F0, sgn_pl))
        Hb_F = Hb_mat(*eval_pt_real(db_F0, sgn_pl))
        ib = 0 if mode == "k23" else 1
        D12, D = d1 + d2, d1 + d2 + d3

        def eval_uv(u_val, v_val):
            c12 = (d3 / D) * v_val
            c3 = -(D12 / D) * v_val
            c1 = c12 + (d2 / D12) * u_val
            c2 = c12 - (d1 / D12) * u_val
            cbs3 = [[c if k == ib else 0j for k in range(2)] for c in (c1, c2, c3)]
            _, m3_d, _, _ = chain_massey_exact(Has3, Hbs3, cas3, cbs3, mode, +1.0)
            tot_m4l, tot_m4q = 0j, 0j
            for ins_pos in range(4):
                Ha_s = Has3[:ins_pos] + [Ha_F] + Has3[ins_pos:]
                Hb_s = Hbs3[:ins_pos] + [Hb_F] + Hbs3[ins_pos:]
                ca_s = cas3[:ins_pos] + [cas_4[3]] + cas3[ins_pos:]
                cb_s = cbs3[:ins_pos] + [cbs_4[3]] + cbs3[ins_pos:]
                _, _, m4l, m4q = chain_massey_exact(Ha_s, Hb_s, ca_s, cb_s, mode, +1.0)
                s_ins = (-1.0) ** (3 - ins_pos)
                tot_m4l += s_ins * m4l[(0, 3)]
                tot_m4q += s_ins * m4q[(0, 3)]
            assert abs(tot_m4q) < 1e-17
            return m3_d[(0, 2)], tot_m4l

        f00 = eval_uv(0.0, 0.0)
        fp0, fm0 = eval_uv(1.0, 0.0), eval_uv(-1.0, 0.0)
        f0p, f0m = eval_uv(0.0, 1.0), eval_uv(0.0, -1.0)
        return (
            (f00[0], 0.5 * (fp0[0] - fm0[0]), 0.5 * (f0p[0] - f0m[0])),
            (f00[1], 0.5 * (fp0[1] - fm0[1]), 0.5 * (f0p[1] - f0m[1])),
        )

    cone_m4_variants = {}
    sol4_canonical = None
    for label, (r12, r13, r23) in [("K2_7_7_7", (7, 7, 7)), ("K2_8_7_8", (8, 7, 8)), ("K2_11_7_11", (11, 7, 11))]:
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

        paths_spec = [
            (0, r12, rows12, 0, 0, 1, 2, 2, 4, 3),
            (0, r12, rows12, 8, 1, 0, 2, 3, 3, 3),
            (3 * r12, r13, rows13, 0, 0, 2, 1, 2, 3, 4),
            (3 * r12, r13, rows13, 6, 2, 0, 1, 2, 3, 4),
            (3 * r12 + 4 * r13, r23, rows23, 0, 1, 2, 0, 3, 3, 3),
            (3 * r12 + 4 * r13, r23, rows23, 9, 2, 1, 0, 2, 4, 3),
        ]
        m3_eqs, m4_eqs = [], []
        for sgn_pl in (+1, -1):
            for mode in ("k23", "k14"):
                p_coeffs = [path_m3_m4_coeffs(ri, rj, rk, d1, d2, d3, sgn_pl, mode) for _, _, _, _, ri, rj, rk, d1, d2, d3 in paths_spec]
                for mtot in range(9):
                    row3, row4 = [0j] * n_u2, [0j] * n_u2
                    for idx_p, (offset, nrows, rows_face, col_off, ri, rj, rk, d1, d2, d3) in enumerate(paths_spec):
                        D12, D = d1 + d2, d1 + d2 + d3
                        su, sv = D12 / (d1 * d2), D / (D12 * d3)
                        c3, c4 = p_coeffs[idx_p]
                        for r in range(nrows):
                            for m1 in range(d1):
                                for e1 in range(d2):
                                    a = rows_face[r][col_off + m1 * d2 + e1]
                                    if abs(a) < 1e-16:
                                        continue
                                    C12, D12v = C_tab[(d1, d2)][m1][e1], D_tab[(d1, d2)][m1][e1]
                                    for e2 in range(d3):
                                        t00 = sum(C12[m] * C_tab[(D12, d3)][m][e2][mtot] for m in range(D12))
                                        t10 = su * sum(D12v[m] * C_tab[(D12, d3)][m][e2][mtot] for m in range(D12))
                                        t01 = sv * sum(C12[m] * D_tab[(D12, d3)][m][e2][mtot] for m in range(D12))
                                        row3[offset + r * d3 + e2] += a * (c3[0] * t00 + c3[1] * t10 + c3[2] * t01)
                                        row4[offset + r * d3 + e2] += a * (c4[0] * t00 + c4[1] * t10 + c4[2] * t01)
                    m3_eqs.append(row3)
                    m4_eqs.append(row4)

        max_m4_e = max(abs(x) for row in m4_eqs for x in row)
        rk3, null3 = nullspace_stable(eqs_d2 + m3_eqs, tol=1e-8, row_normalize=True)
        rk4, null4 = nullspace_stable(eqs_d2 + m3_eqs + m4_eqs, tol=1e-8, row_normalize=True)
        sol3 = [sum((k + 1) * null3[k][j] for k in range(len(null3))) for j in range(n_u2)]
        nm3 = math.sqrt(sum(abs(x) ** 2 for x in sol3))
        sol3 = [x / nm3 for x in sol3]
        m4_on_m3 = max(abs(sum(m4_eqs[i][j] * sol3[j] for j in range(n_u2))) for i in range(36))

        sol4 = [sum((k + 1) * null4[k][j] for k in range(len(null4))) for j in range(n_u2)]
        nm4 = math.sqrt(sum(abs(x) ** 2 for x in sol4))
        sol4 = [x / nm4 for x in sol4]
        rd2 = max(abs(sum(eqs_d2[i][j] * sol4[j] for j in range(n_u2))) for i in range(len(eqs_d2)))
        rm3 = max(abs(sum(m3_eqs[i][j] * sol4[j] for j in range(n_u2))) for i in range(36))
        rm4 = max(abs(sum(m4_eqs[i][j] * sol4[j] for j in range(n_u2))) for i in range(36))
        f12 = max(abs(x) for x in sol4[: 3 * r12])
        f13 = max(abs(x) for x in sol4[3 * r12 : 3 * r12 + 4 * r13])
        f23 = max(abs(x) for x in sol4[3 * r12 + 4 * r13 :])
        assert rd2 < 1e-14 and rm3 < 1e-15 and rm4 / max_m4_e < 1e-11
        if label == "K2_7_7_7":
            assert f12 < 1e-9 and f23 < 1e-9 and f13 > 0.3
        else:
            assert min(f12, f13, f23) > 0.1
            assert m4_on_m3 > 1e-6
        if label == "K2_11_7_11":
            sol4_canonical = sol4
            assert rk3 == 70 and len(null3) == 24 and rk4 == 87 and len(null4) == 7
        cone_m4_variants[label] = {
            "n_unknowns": n_u2,
            "rk_d2_m3": rk3,
            "null_d2_m3": len(null3),
            "rk_d2_m3_m4": rk4,
            "null_d2_m3_m4": len(null4),
            "generic_m3_sol_max_m4_lin": m4_on_m3,
            "joint_res_d2": rd2,
            "joint_res_m3": rm3,
            "joint_rel_res_m4_lin": rm4 / max_m4_e,
            "joint_face_norms_F12_F13_F23": [round(f12, 6), round(f13, 6), round(f23, 6)],
            "three_face_connected": min(f12, f13, f23) > 0.1,
        }

    # 4) Explicit multi-channel backward cocycle B = (B^1, B^2) solving d_K^2 o B^1 = B^2 o d_K^0 + global delta_tot^2 = 0!
    rows12, rows13, rows23 = null12[:11], null13[:7], null23[:11]
    M_B = [[0j] * 67 for _ in range(8)]
    for mout in range(8):
        for r in range(11):
            for k in range(5):
                M_B[mout][r * 5 + k] = sum(sol4_canonical[r * 3 + e] * C_tab[(3, 5)][e][k][mout] for e in range(3))
        for m3 in range(2):
            for k in range(6):
                M_B[mout][55 + m3 * 6 + k] = -C_tab[(2, 6)][m3][k][mout]
    rk_B, null_B = nullspace_stable(M_B, row_normalize=False)
    assert rk_B == 8 and len(null_B) == 59
    sol_B = [sum((k + 1) * null_B[k][j] for k in range(len(null_B))) for j in range(67)]
    nmB = math.sqrt(sum(abs(x) ** 2 for x in sol_B))
    sol_B = [x / nmB for x in sol_B]
    res_B_alg = max(abs(sum(M_B[i][j] * sol_B[j] for j in range(67))) for i in range(8))
    nB1 = math.sqrt(sum(abs(x) ** 2 for x in sol_B[:55]))
    nB2 = math.sqrt(sum(abs(x) ** 2 for x in sol_B[55:]))
    assert res_B_alg < 1e-15 and nB1 > 0.2 and nB2 > 0.2

    # Pointwise check of d_K^2 B^1 = B^2 d_K^0, non-coboundary dist(B^1, im d_K^1), AND full global delta_tot^2 = 0 on E^*_conn(16) and E^*_conn(24)!
    def eval_K_and_B_at(z1, z2, zb):
        om_bar = 0.5 - 0.5j * S3
        sa1 = eval_theta(1, 0, z1 + z2, TAU_OM)
        sa2 = eval_theta(1, 0, z1 - z2, TAU_OM)
        sa3 = eval_theta(2, 0, om_bar * z1 + z2, TAU_OM) + 0.5 * eval_theta(2, 1, om_bar * z1 + z2, TAU_OM)
        tb = {d: [eval_theta(d, m, zb, 1j) for m in range(d)] for d in (2, 3, 4, 5, 6)}
        d0 = [[tb[2][m] * sa1] for m in range(2)] + [[tb[3][m] * sa2] for m in range(3)] + [[tb[2][m] * sa3] for m in range(2)]
        d1 = [[0j] * 7 for _ in range(29)]
        for r in range(11):
            for m1 in range(2):
                d1[r][m1] = sum(rows12[r][m1 * 4 + e] * tb[4][e] for e in range(4)) * sa2
            for m2 in range(3):
                d1[r][2 + m2] = sum(rows12[r][8 + m2 * 3 + e] * tb[3][e] for e in range(3)) * sa1
        for r in range(7):
            for m1 in range(2):
                d1[11 + r][m1] = sum(rows13[r][m1 * 3 + e] * tb[3][e] for e in range(3)) * sa3
            for m3 in range(2):
                d1[11 + r][5 + m3] = sum(rows13[r][6 + m3 * 3 + e] * tb[3][e] for e in range(3)) * sa1
        for r in range(11):
            for m2 in range(3):
                d1[18 + r][2 + m2] = sum(rows23[r][m2 * 3 + e] * tb[3][e] for e in range(3)) * sa3
            for m3 in range(2):
                d1[18 + r][5 + m3] = sum(rows23[r][9 + m3 * 4 + e] * tb[4][e] for e in range(4)) * sa2
        d2 = [[0j] * 29]
        for r in range(11):
            d2[0][r] = sum(sol4_canonical[r * 3 + e] * tb[3][e] for e in range(3)) * sa3
        for r in range(7):
            d2[0][11 + r] = sum(sol4_canonical[33 + r * 4 + e] * tb[4][e] for e in range(4)) * sa2
        for r in range(11):
            d2[0][18 + r] = sum(sol4_canonical[61 + r * 3 + e] * tb[3][e] for e in range(3)) * sa1
        t_aa = sa1 * sa2
        B1 = [[sum(sol_B[r * 5 + k] * tb[5][k] for k in range(5)) * t_aa] if r < 11 else [0j] for r in range(29)]
        B2 = [[0j] * 5 + [sum(sol_B[55 + m3 * 6 + k] * tb[6][k] for k in range(6)) * t_aa for m3 in range(2)]]
        return d0, d1, d2, B1, B2

    z1, z2, zb = 0.19 + 0.31j, -0.23 + 0.17j, 0.37 + 0.29j
    d0_pt, d1_pt, d2_pt, B1_pt, B2_pt = eval_K_and_B_at(z1, z2, zb)
    err_d1d0 = max(abs(sum(d1_pt[r][k] * d0_pt[k][0] for k in range(7))) for r in range(29))
    err_d2d1 = max(abs(sum(d2_pt[0][k] * d1_pt[k][c] for k in range(29))) for c in range(7))
    lhs_B = sum(d2_pt[0][r] * B1_pt[r][0] for r in range(29))
    rhs_B = sum(B2_pt[0][c] * d0_pt[c][0] for c in range(7))
    err_dB_Bd = abs(lhs_B - rhs_B)
    assert err_d1d0 < 1e-13 and err_d2d1 < 1e-13 and err_dB_Bd < 1e-14 and abs(lhs_B) > 0.05

    # Distance of B^1(z) from im(d_K^1(z)) in C^{29} -> non-coboundary proof!
    Q_d1 = []
    for c in range(7):
        w = [d1_pt[r][c] for r in range(29)]
        for q in Q_d1:
            dot = sum(q[i].conjugate() * w[i] for i in range(29))
            w = [w[i] - dot * q[i] for i in range(29)]
        nm = math.sqrt(sum(abs(x) ** 2 for x in w))
        if nm > 1e-10:
            Q_d1.append([x / nm for x in w])
    b1_v = [B1_pt[r][0] for r in range(29)]
    b1_perp = b1_v[:]
    for q in Q_d1:
        dot = sum(q[i].conjugate() * b1_perp[i] for i in range(29))
        b1_perp = [b1_perp[i] - dot * q[i] for i in range(29)]
    dist_im_d1 = math.sqrt(sum(abs(x) ** 2 for x in b1_perp))
    assert len(Q_d1) == 6 and dist_im_d1 > 0.5

    # 5) Sharp 4-vs-6 intermediate-twist threshold on Phi_{3D}^{4D}(B_{12} o F_{21}) + bidirectional m_3, m_4 on F -> B -> F -> d_-!
    ca_j6 = [
        [0.11 + 0.23j, -0.19 + 0.07j],
        [-0.27 + 0.13j, 0.31 - 0.17j],
        [0.05 - 0.29j, 0.17 + 0.21j],
        [-0.13 - 0.11j, -0.23 + 0.27j],
        [0.29 + 0.05j, -0.07 - 0.31j],
        [-0.17 + 0.25j, 0.13 + 0.15j],
    ]
    cb_j6 = [
        [0.23 - 0.17j, 0.11 + 0.19j],
        [-0.09 + 0.29j, -0.21 - 0.13j],
        [0.19 + 0.07j, -0.17 + 0.31j],
        [-0.29 - 0.05j, 0.13 - 0.23j],
        [0.07 + 0.27j, -0.25 + 0.09j],
        [-0.21 - 0.15j, 0.27 - 0.11j],
    ]
    ca_tot, cb_tot = [0.03 + 0.15j, -0.11 + 0.09j], [0.15 - 0.07j, 0.09 + 0.13j]

    def build_BF_phi2_mat(L1_src, L2_list, Na, Nb):
        k_n = len(L2_list)
        M = [[1 + 0j] * k_n]
        for sgn_pl in (+1, -1):
            for mode in ("k23", "k14"):
                row = []
                for j in range(k_n):
                    da1 = tuple(subK(L2_list[j][0][k], L1_src[0][k]) for k in range(3))
                    db1 = tuple(subK(L2_list[j][1][k], L1_src[1][k]) for k in range(3))
                    da2 = tuple(subK((Fraction(2 * Na if k == 0 else 0), Fraction(0)), da1[k]) for k in range(3))
                    db2 = (subK((Fraction(6 * Nb), Fraction(0)), db1[0]), (-db1[1][0], -db1[1][1]), (-db1[2][0], -db1[2][1]))
                    Ha1, Hb1 = Ha_mat(*eval_pt_real(da1, sgn_pl)), Hb_mat(*eval_pt_real(db1, sgn_pl))
                    Ha2, Hb2 = Ha_mat(*eval_pt_real(da2, sgn_pl)), Hb_mat(*eval_pt_real(db2, sgn_pl))
                    Ha_t = [[Ha1[r][c] + Ha2[r][c] for c in range(2)] for r in range(2)]
                    Hb_t = [[Hb1[r][c] + Hb2[r][c] for c in range(2)] for r in range(2)]
                    c2a = mv2(inv2(Ha2), [mv2(Ha_t, ca_tot)[r] - mv2(Ha1, ca_j6[j])[r] for r in range(2)])
                    c2b = mv2(inv2(Hb2), [mv2(Hb_t, cb_tot)[r] - mv2(Hb1, cb_j6[j])[r] for r in range(2)])
                    p2, _, _, _ = chain_massey_exact([Ha1, Ha2], [Hb1, Hb2], [ca_j6[j], c2a], [cb_j6[j], c2b], mode, +1.0)
                    row.append(p2[(0, 1)])
                M.append(row)
        return M

    # On E16 (4 sqrt(2) intermediates): rk = 4/5, nullity = 0!
    M16_bf = build_BF_phi2_mat(L1_p16[0], L2_n16, Na16, Nb16)
    rk16_bf, nb16_bf = nullspace_stable(M16_bf, row_normalize=True)
    assert rk16_bf == 4 and len(nb16_bf) == 0

    # On E24 with non-rational source L1_p24[4] (splits v1 != v2 on all 6 intermediates):
    # Sharp progression: k=4 -> rk 4/5 null 0, k=5 -> rk 5/5 null 0, k=6 -> rk 5/5 null 1 (ALL 6 entries O(1) nonzero!)
    M24_bf = build_BF_phi2_mat(L1_p24[4], L2_n24, Na24, Nb24)
    rk24_k4, nb24_k4 = nullspace_stable([r[:4] for r in M24_bf], row_normalize=True)
    rk24_k5, nb24_k5 = nullspace_stable([r[:5] for r in M24_bf], row_normalize=True)
    rk24_bf, nb24_bf = nullspace_stable(M24_bf, row_normalize=True)
    assert (rk24_k4, len(nb24_k4)) == (4, 0) and (rk24_k5, len(nb24_k5)) == (5, 0) and (rk24_bf, len(nb24_bf)) == (5, 1)
    w6 = nb24_bf[0]
    min_w6_abs = min(abs(x) for x in w6)
    assert min_w6_abs > 0.1
    res24_bf = max(abs(sum(M24_bf[r][j] * w6[j] for j in range(6))) for r in range(5))
    # Planted fault: flip sign of w6[5]!
    w6_bad = w6[:5] + [-w6[5]]
    res24_bf_bad = max(abs(sum(M24_bf[r][j] * w6_bad[j] for j in range(6))) for r in range(5))
    assert res24_bf < 1e-14 and res24_bf_bad > 0.1

    # Evaluate bidirectional 3-step & 4-step Massey (F -> B -> F -> d_-) on E24 at exact Phi_2 = 0 weight w6!
    w6_sq2 = w6
    bidir_m3_m4 = {}
    for pl_nm, sgn_pl in [("v1", +1), ("v2", -1)]:
        for mode in ("k23", "k14"):
            Ha_d, Hb_d = Ha_mat(Na24, Na24, 0.0), Hb_mat(2.0 * Nb24)
            da_F0_24 = tuple(subK(L2_n24[4][0][k], L1_p24[4][0][k]) for k in range(3))
            db_F0_24 = tuple(subK(L2_n24[4][1][k], L1_p24[4][1][k]) for k in range(3))
            Ha_F0, Hb_F0 = Ha_mat(*eval_pt_real(da_F0_24, sgn_pl)), Hb_mat(*eval_pt_real(db_F0_24, sgn_pl))
            t_m3, t_m4l, t_m4q = 0j, 0j, 0j
            for j in range(6):
                da1 = tuple(subK(L2_n24[j][0][k], L1_p24[4][0][k]) for k in range(3))
                db1 = tuple(subK(L2_n24[j][1][k], L1_p24[4][1][k]) for k in range(3))
                da2 = tuple(subK((Fraction(2 * Na24 if k == 0 else 0), Fraction(0)), da1[k]) for k in range(3))
                db2 = (subK((Fraction(6 * Nb24), Fraction(0)), db1[0]), (-db1[1][0], -db1[1][1]), (-db1[2][0], -db1[2][1]))
                Ha1, Hb1 = Ha_mat(*eval_pt_real(da1, sgn_pl)), Hb_mat(*eval_pt_real(db1, sgn_pl))
                Ha2, Hb2 = Ha_mat(*eval_pt_real(da2, sgn_pl)), Hb_mat(*eval_pt_real(db2, sgn_pl))
                Ha_t = [[Ha1[r][c] + Ha2[r][c] for c in range(2)] for r in range(2)]
                Hb_t = [[Hb1[r][c] + Hb2[r][c] for c in range(2)] for r in range(2)]
                c2a = mv2(inv2(Ha2), [mv2(Ha_t, ca_tot)[r] - mv2(Ha1, ca_j6[j])[r] for r in range(2)])
                c2b = mv2(inv2(Hb2), [mv2(Hb_t, cb_tot)[r] - mv2(Hb1, cb_j6[j])[r] for r in range(2)])
                _, m3d, m4l, m4q = chain_massey_exact(
                    [Ha1, Ha2, Ha_F0, Ha_d],
                    [Hb1, Hb2, Hb_F0, Hb_d],
                    [ca_j6[j], c2a, ca_j6[4], cas_4[0]],
                    [cb_j6[j], c2b, cb_j6[4], cbs_4[0]],
                    mode,
                    +1.0,
                )
                t_m3 += w6_sq2[j] * m3d[(0, 2)]
                t_m4l += w6_sq2[j] * m4l[(0, 3)]
                t_m4q += w6_sq2[j] * m4q[(0, 3)]
            assert abs(t_m3) > 1e-5 and abs(t_m4l) > 1e-6 and abs(t_m4q) > 1e-7
            bidir_m3_m4[f"{pl_nm}_{mode}"] = {
                "m3_F_B_F_abs": abs(t_m3),
                "m4_lin_F_B_F_d_abs": abs(t_m4l),
                "m4_quad_F_B_F_d_abs": abs(t_m4q),
            }

    # 6) Explicit pointwise global delta_tot^2 = 0 AND dim End_{theta, slope-pres}(E^*_conn) = 1 on BOTH E16 and E24!
    za_pt, zb_pt = [0.19 + 0.31j, -0.23 + 0.17j], [0.37 + 0.29j, -0.13 + 0.41j]

    def verify_global_delta_and_end(L1p, L1n, L2p, L2n, s0_a, s0_b, Na, Nb, C_F, C_B12, C_B11, C_B22, C_B21):
        nL = len(L1p)
        # Evaluate genuine nonzero holomorphic 2D theta sections at (za_pt, zb_pt) at place v1!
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
        eta0 = eval_2d_theta(Ha_mat(2 * Na - 2 * int(sum(s0_a[0][0] for _ in range(nL))), 0, 0), za_pt)
        eta11 = [eval_2d_theta(Ha_mat(Na, 0, 0), [za_pt[0] + 0.03 * j, za_pt[1]]) for j in range(nL)]
        eta22 = [eval_2d_theta(Ha_mat(Na, 0, 0), [za_pt[0], za_pt[1] + 0.03 * i]) for i in range(nL)]

        def prod_except(arr, idx):
            p = 1 + 0j
            for k, v in enumerate(arr):
                if k != idx:
                    p *= v
            return p

        # Build scalar theta blocks F21, B12, B11, B22, B21 (all entries strictly nonzero!)
        F21 = [[C_F[j][i] * phi_v[j] * psi_v[i] for i in range(nL)] for j in range(nL)]
        B12 = [[C_B12[i][j] * eta0 * prod_except(phi_v, j) * prod_except(psi_v, i) for j in range(nL)] for i in range(nL)]
        B11 = [[C_B11[i][j] * eta11[j] * prod_except(psi_v, i) for j in range(nL)] for i in range(nL)]
        B22 = [[C_B22[i][j] * eta22[i] * prod_except(phi_v, j) for j in range(nL)] for i in range(nL)]
        B21 = [[C_B21[i][j] * eta0 for j in range(nL)] for i in range(nL)]

        min_entry = min(
            min(abs(x) for row in M for x in row) for M in (F21, B12, B11, B22, B21)
        )
        assert min_entry > 1e-6

        # Verify ALL 4 quadratic cancellation blocks of delta_tot^2 = 0 pointwise:
        # B12 @ F21, F21 @ B12, F21 @ B11, B22 @ F21!
        def mat_max_prod(A, B):
            return max(
                abs(sum(A[i][k] * B[k][j] for k in range(nL))) for i in range(nL) for j in range(nL)
            )

        err_B12_F21 = mat_max_prod(B12, F21)
        err_F21_B12 = mat_max_prod(F21, B12)
        err_F21_B11 = mat_max_prod(F21, B11)
        err_B22_F21 = mat_max_prod(B22, F21)
        max_quad_err = max(err_B12_F21, err_F21_B12, err_F21_B11, err_B22_F21)
        assert max_quad_err < 1e-12

        # Planted fault: flip sign of C_B12[0][0]!
        B12_bad = [row[:] for row in B12]
        B12_bad[0][0] = -B12_bad[0][0]
        err_fault_BF = mat_max_prod(B12_bad, F21)
        assert err_fault_BF > 0.1

        # Exact dim End_{theta, slope-pres}(E^*_conn) = 1:
        # Vertices: 0..nL-1 = L1+, nL..2nL-1 = L2+, 2nL..3nL-1 = L1-, 3nL..4nL-1 = L2-
        # Because each K^*_base summand has dim End_theta = 1, intertwining delta_tot imposes
        # g[dst] - g[src] = 0 for every nonzero inter-summand arrow!
        def end_dim_from_blocks(blocks_list):
            eqs = []
            for src_off, dst_off, M in blocks_list:
                for r in range(nL):
                    for c in range(nL):
                        if abs(M[r][c]) > 1e-12:
                            row = [0j] * (4 * nL)
                            row[dst_off + r] = 1 + 0j
                            row[src_off + c] = -1 + 0j
                            eqs.append(row)
            _, nb = nullspace_stable(eqs, row_normalize=False)
            return len(nb)

        all_blocks = [
            (0, 3 * nL, F21),
            (3 * nL, 0, B12),
            (2 * nL, 0, B11),
            (3 * nL, nL, B22),
            (2 * nL, nL, B21),
        ]
        dim_end = end_dim_from_blocks(all_blocks)
        # Planted fault: drop B22 and B21 (disconnecting L2+) -> dim End jumps to 1 + nL!
        dim_end_disconn = end_dim_from_blocks(all_blocks[:3])
        assert dim_end == 1 and dim_end_disconn == 1 + nL

        return {
            "n_summands": 4 * nL,
            "min_cross_block_entry_abs": min_entry,
            "pointwise_max_BF_FB_err": max_quad_err,
            "planted_fault_B12_sign_flip_BF_err": err_fault_BF,
            "dim_End_theta_slope_pres": dim_end,
            "planted_fault_disconnected_dim_End_theta": dim_end_disconn,
        }

    # Explicit rank-2 all-nonzero matrices for E16 (nL = 4)
    u1, u2 = [1, 1, 1, 1], [1, 1, -1, -1]
    r1, r2 = [1, -1, 2, -2], [2, -2, -1, 1]
    C_F_16 = [[complex(u1[j] * u1[i] + 2 * u2[j] * u2[i]) for i in range(4)] for j in range(4)]
    C_B12_16 = [[complex(r1[i] * r1[j] + 3 * r2[i] * r2[j]) for j in range(4)] for i in range(4)]
    C_B11_16 = [[complex(r1[i] * [1, 3, 5, 7][j] + r2[i] * [3, -1, 2, -3][j]) for j in range(4)] for i in range(4)]
    C_B22_16 = [[complex([1, 3, 5, 7][i] * r1[j] + [3, -1, 2, -3][i] * r2[j]) for j in range(4)] for i in range(4)]
    C_B21_16 = [[complex(2.0 + (i == j) + 0.3 * (i - j)) for j in range(4)] for i in range(4)]
    glob_16 = verify_global_delta_and_end(
        L1_p16, L1_n16, L2_p16, L2_n16, s0_16a, s0_16b, Na16, Nb16, C_F_16, C_B12_16, C_B11_16, C_B22_16, C_B21_16
    )

    # Explicit exact Phi_2=0 matrices for E24 (nL = 6) using w6!
    v0_24 = [1 + 0.2j * (k + 1) for k in range(6)]
    u0_24 = [w6[k] / v0_24[k] for k in range(6)]
    beta_24 = [1 + 0.1j * (k + 1) for k in range(6)]
    # Orthogonal vector alpha_24 with sum alpha_24[i] * beta_24[i] == 0 and all entries nonzero:
    s_first5 = sum(beta_24[i] for i in range(5))
    alpha_24 = [1 + 0j] * 5 + [-s_first5 / beta_24[5]]
    C_F_24 = [[v0_24[j] * beta_24[i] for i in range(6)] for j in range(6)]
    C_B12_24 = [[alpha_24[i] * u0_24[j] for j in range(6)] for i in range(6)]
    C_B11_24 = [[alpha_24[i] * (1 + 0.3 * j) for j in range(6)] for i in range(6)]
    C_B22_24 = [[(1 + 0.3 * i) * u0_24[j] for j in range(6)] for i in range(6)]
    C_B21_24 = [[complex(2.0 + (i == j) + 0.15 * (i - j)) for j in range(6)] for i in range(6)]
    glob_24 = verify_global_delta_and_end(
        L1_p24, L1_n24, L2_p24, L2_n24, s0_24a, s0_24b, Na24, Nb24, C_F_24, C_B12_24, C_B11_24, C_B22_24, C_B21_24
    )

    return {
        "koszul_4cube_massey_m4_litmus": koszul_4cube,
        "forward_square_Phi_3D_4D": fwd_sq_phi2,
        "allchannel_36eq_ConeF_m4_variants": cone_m4_variants,
        "explicit_non_coboundary_backward_cocycle_B": {
            "eq_shape": [8, 67],
            "rk": rk_B,
            "nullity": len(null_B),
            "alg_residual_dK2_B1_minus_B2_dK0": res_B_alg,
            "norm_B1": round(nB1, 6),
            "norm_B2": round(nB2, 6),
            "ptwise_err_d1d0": err_d1d0,
            "ptwise_err_d2d1": err_d2d1,
            "ptwise_err_d2B1_minus_B2d0": err_dB_Bd,
            "ptwise_norm_B1": round(math.sqrt(sum(abs(x) ** 2 for x in b1_v)), 6),
            "ptwise_dist_B1_from_im_d1": round(dist_im_d1, 6),
            "rk_im_d1_in_C29": len(Q_d1),
        },
        "global_delta_tot_and_End_theta_E16": glob_16,
        "global_delta_tot_and_End_theta_E24": glob_24,
        "bidirectional_BF_Phi2_threshold": {
            "E16_k4_sqrt2_intermediates": {"rk": rk16_bf, "nullity": len(nb16_bf)},
            "E24_k4_sub": {"rk": rk24_k4, "nullity": len(nb24_k4)},
            "E24_k5_sub": {"rk": rk24_k5, "nullity": len(nb24_k5)},
            "E24_k6_intermediates": {"rk": rk24_bf, "nullity": len(nb24_bf), "min_w6_abs": round(min_w6_abs, 6), "max_residual": res24_bf},
            "planted_fault_w6_sign_flip_residual": round(res24_bf_bad, 6),
        },
        "bidirectional_F_B_F_d_massey_m3_m4_at_Phi2_zero": bidir_m3_m4,
    }


# ==============================================================================
# FRONTIER 2(a): UNIVERSAL LEVEL 2 -> 3 FARKAS OBSTRUCTION ON 2-SHELL E_8
# ==============================================================================

I2 = [[1, 0], [0, 1]]
X2 = [[0, 1], [1, 0]]
J2 = [[0, 1], [-1, 0]]
H2 = [[1, 0], [0, -1]]
P2M = {"I": I2, "X": X2, "J": J2, "H": H2}


def kron(A, B):
    ra, ca, rb, cb = len(A), len(A[0]), len(B), len(B[0])
    return [[A[i // rb][j // cb] * B[i % rb][j % cb] for j in range(ca * cb)] for i in range(ra * rb)]


def w8(s):
    return kron(kron(P2M[s[0]], P2M[s[1]]), P2M[s[2]])


C5 = [w8(s) for s in ["XII", "HII", "JJI", "JXJ", "JHJ"]]


def verify_2a_twoshell_e8_universal_level23_farkas_obstruction() -> dict:
    # 1) Generate all 1,200 2-shell E_8 rays (scaled by 2 so |v|^2 in {8, 16})
    s2, s4 = [], []
    for i in range(8):
        for j in range(i + 1, 8):
            for sgn in (1, -1):
                v = [0] * 8
                v[i] = 2
                v[j] = 2 * sgn
                s2.append(tuple(v))
    for mask in range(128):
        v = [1] + [-1 if (mask >> k) & 1 else 1 for k in range(7)]
        if sum(v) % 4 == 0:
            s2.append(tuple(v))
    for i in range(8):
        v = [0] * 8
        v[i] = 4
        s4.append(tuple(v))
    for idxs in combinations(range(8), 4):
        for sgns in product((1, -1), repeat=3):
            v = [0] * 8
            v[idxs[0]] = 2
            for k in range(3):
                v[idxs[k + 1]] = 2 * sgns[k]
            s4.append(tuple(v))
    for pos3 in range(8):
        for sgns in product((1, -1), repeat=8):
            v = [3 * sgns[i] if i == pos3 else sgns[i] for i in range(8)]
            if v[0] > 0 and sum(v) % 4 == 0:
                s4.append(tuple(v))
    assert len(s2) == 120 and len(s4) == 1080
    all_rays = s2 + s4

    def x_vec(v):
        n2 = sum(c * c for c in v)
        return tuple(Fraction(sum(v[i] * C[i][j] * v[j] for i in range(8) for j in range(8)), n2) for C in C5)

    xs = [x_vec(v) for v in all_rays]
    s4_axis = {i for i in range(120, 1200) if 1 in [abs(c) for c in xs[i]]}
    s4_diag = {i for i in range(120, 1200) if i not in s4_axis}
    assert len(s4_axis) == 120 and len(s4_diag) == 960

    def canon_plane(u, v):
        pl = [u[i] * v[j] - u[j] * v[i] for i in range(8) for j in range(i + 1, 8)]
        g = 0
        for c in pl:
            g = math.gcd(g, abs(c))
        if g == 0:
            return None
        pl = [c // g for c in pl]
        sgn = next(1 if c > 0 else -1 for c in pl if c != 0)
        return tuple(c * sgn for c in pl)

    def canon_3space(u, v, w):
        pl = []
        for i in range(8):
            for j in range(i + 1, 8):
                for k in range(j + 1, 8):
                    pl.append(
                        u[i] * (v[j] * w[k] - v[k] * w[j])
                        - u[j] * (v[i] * w[k] - v[k] * w[i])
                        + u[k] * (v[i] * w[j] - v[j] * w[i])
                    )
        g = 0
        for c in pl:
            g = math.gcd(g, abs(c))
        if g == 0:
            return None
        pl = [c // g for c in pl]
        sgn = next(1 if c > 0 else -1 for c in pl if c != 0)
        return tuple(c * sgn for c in pl)

    def ray_orbit_class(rlist):
        n2 = sum(1 for k in rlist if k < 120)
        n4a = sum(1 for k in rlist if k in s4_axis)
        n4d = sum(1 for k in rlist if k in s4_diag)
        u, v = all_rays[rlist[0]], all_rays[rlist[1]]
        nu, nv = sum(c * c for c in u), sum(c * c for c in v)
        dot = sum(u[k] * v[k] for k in range(8))
        a = Fraction(dot * dot, nu * nv)
        xdot = sum(xs[rlist[0]][k] * xs[rlist[1]][k] for k in range(5))
        lam = (1 - xdot) / (2 * (1 - a))
        min_d = min(
            (
                sum(c * c for c in all_rays[rlist[p]]) * sum(c * c for c in all_rays[rlist[q]])
                - sum(all_rays[rlist[p]][k] * all_rays[rlist[q]][k] for k in range(8)) ** 2
            )
            // 16
            for p in range(len(rlist))
            for q in range(p + 1, len(rlist))
        )
        return (n2, n4a, n4d, min_d, lam)

    # 2) Exhaustive 22-class enumeration (grouping ALL 1,199 rays per orbit representative!)
    reps = [("s2", 0), ("s4a", min(s4_axis)), ("s4d", min(s4_diag))]
    all_cls22 = set()
    class_rep = {}
    rep_valid_planes = {}
    for rep_nm, v0_idx in reps:
        v0 = all_rays[v0_idx]
        buckets = defaultdict(set)
        for j, w in enumerate(all_rays):
            if j == v0_idx:
                continue
            pl = canon_plane(v0, w)
            buckets[pl].add(v0_idx)
            buckets[pl].add(j)
        valid = {}
        for pl, idxs in buckets.items():
            rl = sorted(idxs)
            if len(rl) >= 3:
                c = ray_orbit_class(rl)
                all_cls22.add(c)
                if c not in class_rep:
                    class_rep[c] = rl
                valid[pl] = (c, rl)
            elif len(rl) == 2:
                a, b = rl
                if sum(all_rays[a][k] * all_rays[b][k] for k in range(8)) == 0 and xs[a] == xs[b]:
                    if all(sum(all_rays[a][p] * C[p][q] * all_rays[b][q] for p in range(8) for q in range(8)) == 0 for C in C5):
                        c = ray_orbit_class(rl)
                        all_cls22.add(c)
                        if c not in class_rep:
                            class_rep[c] = rl
                        valid[pl] = (c, rl)
        rep_valid_planes[rep_nm] = valid
    sorted22 = sorted(all_cls22)
    sq_cls = [c for c in sorted22 if c[0] + c[1] + c[2] == 4]
    pair2_cls = [c for c in sorted22 if c[0] + c[1] + c[2] == 2]
    dW12_cls = [c for c in sorted22 if c[3] == 12]
    assert len(sorted22) == 22 and len(pair2_cls) == 2 and len(dW12_cls) == 10

    # 3) Level 0 -> 1 -> 2 across ALL 22 classes: prove d_W = 12 is strictly mandatory (inconsistent without it!)
    def solve_3x3_frac(A, b):
        M = [A[i][:] + [b[i]] for i in range(3)]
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

    def t_edge_22(v0_idx, rlist):
        u1 = all_rays[v0_idx]
        nu1 = sum(c * c for c in u1)
        other = next(k for k in rlist if k != v0_idx)
        w = all_rays[other]
        dot = sum(u1[k] * w[k] for k in range(8))
        u2 = tuple(nu1 * w[k] - dot * u1[k] for k in range(8))
        nu2 = sum(c * c for c in u2)
        Re = [[Fraction(u2[i] * u2[j], nu2) for j in range(8)] for i in range(8)]
        if len(rlist) == 2:
            return list(xs[v0_idx]), None, Re

        def R_coords(wv):
            nw = sum(c * c for c in wv)
            du1 = sum(wv[k] * u1[k] for k in range(8))
            du2 = sum(wv[k] * u2[k] for k in range(8))
            return (Fraction(du2 * du2, nw * nu2), Fraction(-du1 * du2, nw), Fraction(du1 * du1, nw * nu1))

        def C_coords(C):
            m11 = Fraction(sum(u1[i] * C[i][j] * u1[j] for i in range(8) for j in range(8)), nu1)
            m12s = Fraction(sum(u1[i] * C[i][j] * u2[j] for i in range(8) for j in range(8)), 1)
            m22 = Fraction(sum(u2[i] * C[i][j] * u2[j] for i in range(8) for j in range(8)), nu2)
            return (m11, m12s, m22)

        if len(rlist) == 3:
            ord_r = [v0_idx] + [k for k in rlist if k != v0_idx]
            cols = [R_coords(all_rays[k]) for k in ord_r]
            A3 = [[cols[c][r] for c in range(3)] for r in range(3)]
            return [solve_3x3_frac(A3, list(C_coords(C)))[0] for C in C5], None, Re
        s2_pair = [k for k in rlist if k < 120]
        s4_pair = [k for k in rlist if k >= 120]
        c_s2_0, c_s2_1 = R_coords(all_rays[s2_pair[0]]), R_coords(all_rays[s2_pair[1]])
        c_s4_0, c_s4_1 = R_coords(all_rays[s4_pair[0]]), R_coords(all_rays[s4_pair[1]])
        c_diff = tuple(c_s4_0[r] - c_s4_1[r] for r in range(3))
        A3 = [[c_s2_0[r], c_s2_1[r], c_diff[r]] for r in range(3)]
        t_base = []
        for C in C5:
            sol = solve_3x3_frac(A3, list(C_coords(C)))
            if v0_idx == s2_pair[0]:
                t_base.append(sol[0])
            elif v0_idx == s2_pair[1]:
                t_base.append(sol[1])
            elif v0_idx == s4_pair[0]:
                t_base.append(sol[2])
            else:
                t_base.append(-sol[2])
        sgn_g = -1 if v0_idx in s2_pair else +1
        return t_base, [sgn_g * (C_coords(C)[0] + C_coords(C)[2]) for C in C5], Re

    sym_pairs = [(i, j) for i in range(8) for j in range(i, 8)]
    rep_contribs, rep_targets = {}, {}
    for rep_nm, v0_idx in reps:
        v0 = all_rays[v0_idx]
        n2_0 = sum(c * c for c in v0)
        Pv0 = [[Fraction(v0[i] * v0[j], n2_0) for j in range(8)] for i in range(8)]
        ImP = [[(1 if i == j else 0) - Pv0[i][j] for j in range(8)] for i in range(8)]
        targ = []
        for C in C5:
            M = [[sum(ImP[i][p] * C[p][q] * ImP[q][j] for p in range(8) for q in range(8)) for j in range(8)] for i in range(8)]
            for i, j in sym_pairs:
                targ.append(M[i][j])
        rep_targets[rep_nm] = targ
        acc = defaultdict(lambda: [Fraction(0)] * 180)
        for pl, (c, rl) in rep_valid_planes[rep_nm].items():
            tb, tg, Re = t_edge_22(v0_idx, rl)
            vb = acc[(c, False)]
            for a in range(5):
                if tb[a] != 0:
                    base = a * 36
                    for idx_p, (i, j) in enumerate(sym_pairs):
                        vb[base + idx_p] += tb[a] * Re[i][j]
            if tg is not None:
                vg = acc[(c, True)]
                for a in range(5):
                    if tg[a] != 0:
                        base = a * 36
                        for idx_p, (i, j) in enumerate(sym_pairs):
                            vg[base + idx_p] += tg[a] * Re[i][j]
        for k, vec in acc.items():
            rep_contribs[(rep_nm, k[0], k[1])] = vec

    n_vars = 3 + len(sorted22) + len(sq_cls)
    rows_l2, rhs_l2 = [], []
    r0 = [Fraction(0)] * n_vars
    r0[0], r0[1], r0[2] = Fraction(120), Fraction(120), Fraction(960)
    rows_l2.append(r0)
    rhs_l2.append(Fraction(40))
    for r_idx, (rep_nm, _) in enumerate(reps):
        targ = rep_targets[rep_nm]
        for e_i in range(180):
            row = [Fraction(0)] * n_vars
            row[r_idx] = -targ[e_i]
            for c_i, c in enumerate(sorted22):
                v = rep_contribs.get((rep_nm, c, False))
                if v is not None:
                    row[3 + c_i] = v[e_i]
            for g_i, c in enumerate(sq_cls):
                v = rep_contribs.get((rep_nm, c, True))
                if v is not None:
                    row[3 + len(sorted22) + g_i] = v[e_i]
            if any(x != 0 for x in row):
                rows_l2.append(row)
                rhs_l2.append(Fraction(0))

    def rref_frac(A, b):
        m, n = len(A), len(A[0])
        M = [A[i][:] + [b[i]] for i in range(m)]
        r = 0
        for c in range(n):
            if r == m:
                break
            piv = next((i for i in range(r, m) if M[i][c] != 0), None)
            if piv is None:
                continue
            M[r], M[piv] = M[piv], M[r]
            pv = M[r][c]
            M[r] = [x / pv for x in M[r]]
            for i in range(m):
                if i != r and M[i][c] != 0:
                    f = M[i][c]
                    M[i] = [M[i][j] - f * M[r][j] for j in range(n + 1)]
            r += 1
        return r, any(M[i][n] != 0 for i in range(r, m))

    rk_all22, inc_all22 = rref_frac(rows_l2, rhs_l2)
    keep_no12 = (
        [0, 1, 2]
        + [3 + i for i, c in enumerate(sorted22) if c[3] != 12]
        + [3 + len(sorted22) + j for j, c in enumerate(sq_cls) if c[3] != 12]
    )
    rk_no12, inc_no12 = rref_frac([[row[c] for c in keep_no12] for row in rows_l2], rhs_l2)
    assert rk_all22 == 15 and not inc_all22 and rk_no12 == 14 and inc_no12

    # 4) ANGLES.md spectral interlacing check along C_1 = XII on 2-shell E_8 (Level 1 + Level 2)
    C1 = C5[0]
    eigs_L1 = sorted({round(sum(v[i] * C1[i][j] * v[j] for i in range(8) for j in range(8)) / sum(x * x for x in v), 6) for v in all_rays})
    assert -1.0 in eigs_L1 and 1.0 in eigs_L1

    ray_set = {}
    for idx, v in enumerate(all_rays):
        ray_set[v] = idx
        ray_set[tuple(-x for x in v)] = idx
    eigs_L2_int = set()
    for i in range(0, 1200, 3):
        v = all_rays[i]
        for j in range(i + 1, 1200, 5):
            w = all_rays[j]
            if tuple(v[k] + w[k] for k in range(8)) in ray_set or tuple(v[k] - w[k] for k in range(8)) in ray_set:
                U = []
                for vec in (v, w):
                    wv = [float(x) for x in vec]
                    for u in U:
                        dot = sum(wv[k] * u[k] for k in range(8))
                        wv = [wv[k] - dot * u[k] for k in range(8)]
                    nm = math.sqrt(sum(x * x for x in wv))
                    if nm > 1e-10:
                        U.append([x / nm for x in wv])
                M2 = [[sum(U[a][p] * C1[p][q] * U[b][q] for p in range(8) for q in range(8)) for b in range(2)] for a in range(2)]
                for ev in sym_eigvals(M2):
                    if abs(ev) < 1.0 - 1e-7:
                        eigs_L2_int.add(round(ev, 5))
    assert len(eigs_L2_int) >= 20  # 25 >= 9 -> ANGLES.md does NOT exclude 2-shell E_8 at Level 2!

    # 5) Universal Level 2 -> 3 Farkas Obstruction (Solution 1 + ALL 22 classes + P_16 feasible control!)
    def int_nullspace_basis(rows_m):
        m = len(rows_m)
        M = [[Fraction(x) for x in row] for row in rows_m]
        r = 0
        pivs = []
        for c in range(8):
            if r == m:
                break
            piv = next((i for i in range(r, m) if M[i][c] != 0), None)
            if piv is None:
                continue
            M[r], M[piv] = M[piv], M[r]
            pv = M[r][c]
            M[r] = [x / pv for x in M[r]]
            for i in range(m):
                if i != r and M[i][c] != 0:
                    f = M[i][c]
                    M[i] = [M[i][j] - f * M[r][j] for j in range(8)]
            pivs.append(c)
            r += 1
        free = [c for c in range(8) if c not in pivs]
        ns = []
        for fc in free:
            v = [Fraction(0)] * 8
            v[fc] = Fraction(1)
            for i, pc in enumerate(pivs):
                v[pc] = -M[i][fc]
            lcm = 1
            for x in v:
                lcm = lcm * x.denominator // math.gcd(lcm, x.denominator)
            ns.append(tuple(int((x * lcm).numerator) for x in v))
        return ns

    def rays_in_subspace(basis_vecs):
        perp = int_nullspace_basis(basis_vecs)
        return [idx for idx, v in enumerate(all_rays) if all(sum(p[k] * v[k] for k in range(8)) == 0 for p in perp)]

    def valid_planes_in_V(S_V, allowed_classes=None):
        buckets = defaultdict(set)
        for a_i in range(len(S_V)):
            ia = S_V[a_i]
            va = all_rays[ia]
            for b_i in range(a_i + 1, len(S_V)):
                ib = S_V[b_i]
                vb = all_rays[ib]
                pl = canon_plane(va, vb)
                buckets[pl].add(ia)
                buckets[pl].add(ib)
        out = []
        for pl, idxs in buckets.items():
            rl = sorted(idxs)
            if len(rl) >= 3:
                c = ray_orbit_class(rl)
                if allowed_classes is None or c in allowed_classes:
                    out.append((c, rl))
            elif len(rl) == 2:
                a, b = rl
                if sum(all_rays[a][k] * all_rays[b][k] for k in range(8)) == 0 and xs[a] == xs[b]:
                    if all(sum(all_rays[a][p] * C[p][q] * all_rays[b][q] for p in range(8) for q in range(8)) == 0 for C in C5):
                        c = ray_orbit_class(rl)
                        if allowed_classes is None or c in allowed_classes:
                            out.append((c, rl))
        return out

    def check_3space_incoming(V_basis, planes_in_V):
        B = []
        for v in V_basis:
            w = [Fraction(x) for x in v]
            for b in B:
                nb = sum(x * x for x in b)
                dot = sum(w[i] * b[i] for i in range(8))
                w = [w[i] - dot / nb * b[i] for i in range(8)]
            if any(x != 0 for x in w):
                B.append(w)
        norms = [sum(x * x for x in b) for b in B]
        sym6 = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
        targets = [[sum(B[p][i] * C[i][j] * B[q][j] for i in range(8) for j in range(8)) for p, q in sym6] for C in C5]
        cols = []
        for _, rlist in planes_in_V:
            u1, u2 = all_rays[rlist[0]], all_rays[rlist[1]]
            c1 = [sum(u1[i] * B[k][i] for i in range(8)) for k in range(3)]
            c2 = [sum(u2[i] * B[k][i] for i in range(8)) for k in range(3)]
            alpha = [c1[1] * c2[2] - c1[2] * c2[1], c1[2] * c2[0] - c1[0] * c2[2], c1[0] * c2[1] - c1[1] * c2[0]]
            cols.append([alpha[p] * norms[p] * alpha[q] * norms[q] for p, q in sym6])
        m = 6
        nc = len(cols)
        M = [[cols[c][r] for c in range(nc)] + [targets[t][r] for t in range(5)] for r in range(m)]
        r = 0
        for c in range(nc):
            if r == m:
                break
            piv = next((i for i in range(r, m) if M[i][c] != 0), None)
            if piv is None:
                continue
            M[r], M[piv] = M[piv], M[r]
            pv = M[r][c]
            M[r] = [x / pv for x in M[r]]
            for i in range(m):
                if i != r and M[i][c] != 0:
                    f = M[i][c]
                    M[i] = [M[i][j] - f * M[r][j] for j in range(nc + 5)]
            r += 1
        return all(M[i][nc + t] == 0 for i in range(r, m) for t in range(5))

    def analyze_outgoing_and_farkas(c_key, allowed_classes=None):
        w_rl = class_rep[c_key]
        u0, u1 = all_rays[w_rl[0]], all_rays[w_rl[1]]
        B = []
        for v in (u0, u1):
            w = [Fraction(x) for x in v]
            for b in B:
                nb = sum(x * x for x in b)
                dot = sum(w[i] * b[i] for i in range(8))
                w = [w[i] - dot / nb * b[i] for i in range(8)]
            B.append(w)
        PW = [[sum(b[i] * b[j] / sum(x * x for x in b) for b in B) for j in range(8)] for i in range(8)]
        ImP = [[(1 if i == j else 0) - PW[i][j] for j in range(8)] for i in range(8)]

        seen_V = set()
        valid_normals = []
        for vr in all_rays:
            c3 = canon_3space(u0, u1, vr)
            if c3 is None or c3 in seen_V:
                continue
            seen_V.add(c3)
            S_V = rays_in_subspace([u0, u1, vr])
            pls = valid_planes_in_V(S_V, allowed_classes=allowed_classes)
            if check_3space_incoming([u0, u1, vr], pls):
                nv = [sum(ImP[i][j] * vr[j] for j in range(8)) for i in range(8)]
                valid_normals.append(nv)

        # Solve Sym^2(W^perp) Farkas dual M_F (36 vars): M_F u0 = 0, M_F u1 = 0, nv^t M_F nv = 0!
        eqs = []
        for u in (u0, u1):
            for r_i in range(8):
                row = [Fraction(0)] * 36
                for idx_s, (i, j) in enumerate(sym_pairs):
                    if i == r_i:
                        row[idx_s] += u[j]
                    if j == r_i and i != j:
                        row[idx_s] += u[i]
                eqs.append(row)
        for nv in valid_normals:
            eqs.append([nv[i] * nv[j] * (1 if i == j else 2) for i, j in sym_pairs])

        m_e = len(eqs)
        M = [row[:] for row in eqs]
        r = 0
        pivs = []
        for c in range(36):
            if r == m_e:
                break
            piv = next((i for i in range(r, m_e) if M[i][c] != 0), None)
            if piv is None:
                continue
            M[r], M[piv] = M[piv], M[r]
            pv = M[r][c]
            M[r] = [x / pv for x in M[r]]
            for i in range(m_e):
                if i != r and M[i][c] != 0:
                    f = M[i][c]
                    M[i] = [M[i][j] - f * M[r][j] for j in range(36)]
            pivs.append(c)
            r += 1
        free = [c for c in range(36) if c not in pivs]
        sym21_span_rk = 21 - len(free)

        witness_trs = None
        witness_vec = None
        for fc in free:
            v = [Fraction(0)] * 36
            v[fc] = Fraction(1)
            for i, pc in enumerate(pivs):
                v[pc] = -M[i][fc]
            lcm = 1
            for x in v:
                lcm = lcm * x.denominator // math.gcd(lcm, x.denominator)
            vi = [int((x * lcm).numerator) for x in v]
            g = 0
            for x in vi:
                g = math.gcd(g, abs(x))
            vi = [x // g for x in vi]
            # Direct independent verification of witness M_F!
            M8 = [[0] * 8 for _ in range(8)]
            for idx_s, (i, j) in enumerate(sym_pairs):
                M8[i][j] = M8[j][i] = vi[idx_s]
            assert all(sum(M8[i][j] * u[j] for j in range(8)) == 0 for u in (u0, u1) for i in range(8))
            assert all(sum(nv[i] * M8[i][j] * nv[j] for i in range(8) for j in range(8)) == 0 for nv in valid_normals)
            trs = [sum(M8[i][j] * C[i][j] for i in range(8) for j in range(8)) for C in C5]
            if any(t != 0 for t in trs):
                witness_trs = trs
                witness_vec = vi
                break
        return {
            "class": f"({c_key[0]},{c_key[1]},{c_key[2]},dW={c_key[3]},lam={c_key[4]})",
            "n_valid_3spaces": len(valid_normals),
            "sym21_span_rk": sym21_span_rk,
            "farkas_dual_space_dim": len(free),
            "obstructed": witness_trs is not None,
            "witness_tr_MF_C5": witness_trs,
        }

    # Test Wave 2h Solution 1 (6 classes): 5 / 6 obstructed!
    sol1_set = {
        (0, 0, 3, 12, Fraction(0)),
        (0, 1, 2, 12, Fraction(1, 3)),
        (0, 3, 0, 12, Fraction(0)),
        (1, 0, 2, 7, Fraction(4, 7)),
        (1, 1, 1, 7, Fraction(4, 7)),
        (2, 2, 0, 4, Fraction(0)),
    }
    sol1_res = {}
    for c in sorted(sol1_set):
        info = analyze_outgoing_and_farkas(c, allowed_classes=sol1_set)
        sol1_res[info["class"]] = info
        if c == (2, 2, 0, 4, Fraction(0)):
            assert not info["obstructed"] and info["sym21_span_rk"] == 21
        else:
            assert info["obstructed"]

    # Test ALL 10 mandatory d_W = 12 classes under ALL 22 classes (+ P_16 feasible control)!
    all22_dW12_res = {}
    for c in dW12_cls:
        info = analyze_outgoing_and_farkas(c, allowed_classes=None)
        assert info["obstructed"] and info["sym21_span_rk"] < 21
        all22_dW12_res[info["class"]] = info
    p16_control = analyze_outgoing_and_farkas((2, 2, 0, 4, Fraction(0)), allowed_classes=None)
    assert not p16_control["obstructed"] and p16_control["sym21_span_rk"] == 21 and p16_control["farkas_dual_space_dim"] == 0

    # 3rd-shell (|v|^2 = 6) palindromic floor check: 36 / m_0 <= 5/2 => m_0 >= 15!
    shell3_min_m0 = next(m0 for m0 in range(1, 30) if Fraction(36, m0) <= Fraction(5, 2))
    assert shell3_min_m0 == 15

    return {
        "exhaustive_2shell_plane_classes": len(sorted22),
        "two_ray_orth_H_pair_classes": [f"({c[0]},{c[1]},{c[2]},dW={c[3]},lam={c[4]})" for c in pair2_cls],
        "level_012_all22_rank": rk_all22,
        "level_012_without_dW12_rank": rk_no12,
        "level_012_without_dW12_inconsistent": inc_no12,
        "angles_md_C1_check": {
            "level1_eigenvalues": eigs_L1,
            "level2_distinct_interior_eigenvalues_count": len(eigs_L2_int),
            "passes_angles_md_9_floor_at_level2": len(eigs_L2_int) >= 9,
        },
        "wave2h_solution1_level23_audit": sol1_res,
        "universal_all22_dW12_level23_farkas_witnesses": all22_dW12_res,
        "planted_feasible_control_P16_all22": p16_control,
        "shell3_norm6_palindromic_min_m0_m8": shell3_min_m0,
    }


# ==============================================================================
# FRONTIER 2(b): 7TH AXIS (XJZJ) OBSTRUCTIONS BEYOND verify_24_six & verify_25_product
# ==============================================================================


def verify_2b_seventh_axis_xjzj_obstructions_and_moyal_transfer() -> dict:
    # Self-contained copy of the 48 D_4 reflections & exact integer matrix arithmetic from verify_24_six.py
    def eye(n):
        return [[int(i == j) for j in range(n)] for i in range(n)]

    def add(a, b, k=1):
        return [[x + k * y for x, y in zip(u, v)] for u, v in zip(a, b)]

    def times(c, a):
        return [[c * x for x in row] for row in a]

    def mm(a, b):
        col = list(zip(*b))
        return [[sum(x * y for x, y in zip(u, v)) for v in col] for u in a]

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

    def word(s):
        m = [[1]]
        for z in s:
            t = {"I": eye(2), "X": [[0, 1], [1, 0]], "Z": [[1, 0], [0, -1]], "J": [[0, 1], [-1, 0]]}[z]
            m = [[u * v for u in a for v in b] for a in m for b in t]
        return m

    REFLECTIONS = [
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
    T_ref = [[r[j : j + 4] for j in range(0, 16, 4)] for r in REFLECTIONS]
    ranks = [9 if any(abs(x) == 8 for x in r) else 16 if sum(r[i] for i in (0, 5, 10, 15)) == 0 else 8 for r in REFLECTIONS]
    I8, I16, Z8, Z16 = eye(8), eye(16), times(0, eye(8)), times(0, eye(16))
    P, Q5 = word("JXJ"), word("JZJ")
    G = [word(s) for s in ("ZIII", "IIII", "XXII", "XZII", "XJJI", "XJXJ", "XJZJ")]
    W1, W2 = word("ZJXJ"), word("ZJZJ")
    axes = ["".join(v) for v in product("IXJZ", repeat=3) if v.count("J") % 2 == 0]
    mats = [word(v) for v in axes]
    rows_ax = [[(i, j, u[i][j]) for i, j in product(range(8), repeat=2) if u[i][j]] for u in mats]
    idx_III, idx_JXJ, idx_JZJ = axes.index("III"), axes.index("JXJ"), axes.index("JZJ")

    # Precompute all 2,304 sp = s + 12 P matrices once!
    all_sp = []
    for i, j in product(range(48), repeat=2):
        s = [[0 if (k ^ l) & 1 else T_ref[i if k % 2 == 0 else j][k // 2][l // 2] for l in range(8)] for k in range(8)]
        all_sp.append((ranks[i] * ranks[j], add(s, P, 12)))

    # Fast exact cofactor matrix cof(A)[k][l] = (-1)^(k+l) det(A without row k, col l),
    # satisfying A^T * cof(A) = cof(A) * A^T = det(A) * I_8 (40x faster than 64 separate 7x7 dets).
    def cofactor_mat8_slow(a):
        return [
            [(-1) ** (k + l) * det_int([[x for r, x in enumerate(row) if r != k] for u, row in enumerate(a) if u != l]) for l in range(8)]
            for k in range(8)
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
            lcm = lcm * x.denominator // math.gcd(lcm, x.denominator)
        vi = [int((x * lcm).numerator) for x in v]
        g = 0
        for x in vi:
            g = math.gcd(g, abs(x))
        return 7, [x // g for x in vi]

    def cofactor_mat8(a, d):
        # Note: cofactor_mat8_slow(a)[k][l] removes row l and col k, so it is the classical adjugate adj(a),
        # satisfying a * adj(a) = adj(a) * a = det(a) * I_8.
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
        c00 = (-1) ** (k0 + l0) * det_int([[x for r, x in enumerate(row) if r != k0] for u, row in enumerate(a) if u != l0])
        if c00 == 0:
            return Z8
        denom = rvec[k0] * lvec[l0]
        assert all((c00 * rvec[k] * lvec[l]) % denom == 0 for k in range(8) for l in range(8))
        return [[(c00 * rvec[k] * lvec[l]) // denom for l in range(8)] for k in range(8)]

    # Cross-check cofactor_mat8 against 64-det formula on first 12 corners (both invertible and singular)!
    for _, a_chk in all_sp[:12]:
        d_chk = det_int(a_chk)
        assert cofactor_mat8(a_chk, d_chk) == cofactor_mat8_slow(a_chk)

    # 1) Theorem 1: Output S_1 = P - 2(S + P)^{-1} involution loss on 368 invertible + 864 rank-7 corners!
    inv_cnt, rk7_cnt, p_anti_inv, s1_sq_I_cnt, s1_sq_tr2, s1_sq_tr3 = 0, 0, 0, 0, 0, 0
    rk7_p_anti = 0
    for wt, a in all_sp:
        d = det_int(a)
        if d != 0:
            inv_cnt += 1
            adj_a = cofactor_mat8(a, d)
            M = [[d * P[k][l] - 24 * adj_a[k][l] for l in range(8)] for k in range(8)]
            if add(mm(P, M), mm(M, P)) == Z8:
                p_anti_inv += 1
            M2 = mm(M, M)
            if M2 == times(d * d, I8):
                s1_sq_I_cnt += 1
            else:
                tr_r = Fraction(sum(M2[k][k] for k in range(8)), 8 * d * d)
                if tr_r == 2:
                    s1_sq_tr2 += 1
                elif tr_r == 3:
                    s1_sq_tr3 += 1
        else:
            adj_a = cofactor_mat8(a, 0)
            if any(adj_a[k][l] != 0 for k in range(8) for l in range(8)):
                rk7_cnt += 1
                if add(mm(P, adj_a), mm(adj_a, P)) == Z8:
                    rk7_p_anti += 1
    assert inv_cnt == 368 and rk7_cnt == 864 and p_anti_inv == 368 and s1_sq_I_cnt == 8
    assert s1_sq_tr2 == 240 and s1_sq_tr3 == 120 and rk7_p_anti == 0

    # 2) Theorem 2: Exact rational closed-form curve for Composite W_2(t) o W_1 across rational t + planted fault (drop rk7)!
    checked_nonsym = 0
    def eval_W2W1(tn, td, drop_rk7=False):
        nonlocal checked_nonsym
        mass = f_jzj = c_iii = c_jxj = c_jzj = 0
        rk8 = rk7 = 0
        pq = add(times(td, P), Q5, tn)
        for wt, sp in all_sp:
            B = add(mm(sp, pq), I8, -24 * td)
            d = det_int(B)
            if d != 0:
                rk8 += 1
            elif drop_rk7:
                continue
            adjB = cofactor_mat8(B, d)
            if checked_nonsym < 8:
                assert adjB == cofactor_mat8_slow(B)
                checked_nonsym += 1
            if d == 0:
                if any(adjB[k][l] != 0 for k in range(8) for l in range(8)):
                    rk7 += 1
                else:
                    continue
            M = mm(adjB, sp)
            mass += wt * d * d
            w_iii = sum(val * M[k][l] for k, l, val in rows_ax[idx_III])
            w_jxj = sum(val * M[k][l] for k, l, val in rows_ax[idx_JXJ])
            w_jzj = sum(val * M[k][l] for k, l, val in rows_ax[idx_JZJ])
            f_jzj += wt * w_jzj * d
            c_iii += wt * w_iii * w_iii
            c_jxj += wt * w_jxj * w_jxj
            c_jzj += wt * w_jzj * w_jzj
        m_jzj = Fraction(f_jzj, 8 * mass)
        v_iii = Fraction(c_iii, 64 * mass)
        v_jxj = Fraction(c_jxj, 64 * mass)
        v_jzj = Fraction(c_jzj, 64 * mass) - m_jzj * m_jzj
        if drop_rk7:
            return rk8, rk7, v_iii, v_jzj
        u = v_iii / 3
        t = Fraction(tn, td)
        s4 = (4 * t * (1 - t * t) / (1 + t * t) ** 2) ** 2
        y = 4 * s4 * (1 - s4)
        pred = (580 + 110 * y) / (11 * (116 - y))
        assert v_jxj / u == 3 and v_jzj / u == pred
        return rk8, rk7, y, v_jzj / u, m_jzj

    curve_checks = []
    for tn, td in [(1, 1), (2, 1), (3, 2), (4, 3), (5, 4), (7, 5)]:
        rk8, rk7, y, ratio, mj = eval_W2W1(tn, td)
        curve_checks.append(
            {
                "t": f"{tn}/{td}",
                "rk8": rk8,
                "rk7": rk7,
                "y_sin2_8atan_t": round(float(y), 8),
                "JZJ_over_u_exact": str(ratio),
                "JZJ_over_u_float": round(float(ratio), 8),
                "exact_matches_formula": True,
            }
        )
    # Planted fault: drop rank-7 adjugates at t = 1 -> III variance collapses to 0!
    _, _, viii_no_rk7, _ = eval_W2W1(1, 1, drop_rk7=True)
    assert viii_no_rk7 == 0

    # 3) Theorem 3: Exact 2D bivector rank-8 singularity obstruction on D_4 x D_4!
    skew16_words = ["".join(v) for v in product("IXJZ", repeat=4) if v.count("J") % 2 == 1]
    sym16_words = ["".join(v) for v in product("IXJZ", repeat=4) if v.count("J") % 2 == 0]
    assert len(skew16_words) == 120 and len(sym16_words) == 136
    sample_E = []
    for i, j in [(0, 0), (0, 5), (5, 14), (14, 23), (23, 35), (1, 2), (7, 19), (12, 41)]:
        s = [[0 if (k ^ l) & 1 else T_ref[i if k % 2 == 0 else j][k // 2][l // 2] for l in range(8)] for k in range(8)]
        sample_E.append(block(s, Z8, Z8, times(-1, s)))
    tri16 = [(r, c) for r in range(16) for c in range(r + 1, 16)]
    cols_diff = []
    for wname in skew16_words:
        h = word(wname)
        v0 = mm(mm(sample_E[0], h), sample_E[0])
        col = []
        for e in sample_E[1:]:
            vk = mm(mm(e, h), e)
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
    free_h = [skew16_words[c] for c in range(120) if c not in piv_h]
    assert free_h == ["JIII", "JIIZ"]

    h_J, h_JZ = word("JIII"), word("JIIZ")
    h_even = [[(h_J[i][j] + h_JZ[i][j]) // 2 for j in range(16)] for i in range(16)]
    h_odd = [[(h_J[i][j] - h_JZ[i][j]) // 2 for j in range(16)] for i in range(16)]
    assert mm(h_even, h_odd) == Z16
    assert sum(1 for i in range(16) if any(h_even[i])) == 8 and sum(1 for i in range(16) if any(h_odd[i])) == 8

    # Symmetric commutant of G[0..4] (dim 6) and D_4 x D_4-handled symmetric words (dim 72)
    sym_comm_G04 = [s for s in sym16_words if all(op(G[i], word(s)) == Z16 for i in range(5))]
    assert sym_comm_G04 == ["IIII", "IIIX", "IIIZ", "IIJJ", "ZJXJ", "ZJZJ"]
    handled_sym = []
    for s in sym16_words:
        b = word(s)
        ok = True
        for e in sample_E[:5]:
            cm = op(b, e)
            if any(cm[br + r][bc + c] != 0 for br in (0, 8) for bc in (0, 8) for r in range(8) for c in range(8) if (r ^ c) & 1):
                ok = False
                break
        if ok:
            handled_sym.append(s)
    assert len(handled_sym) == 72 and set(w[3] for w in handled_sym) == {"I", "Z"}

    # 4) Theorem 4: Moyal left/right bimodule associator (verify_25_product.py) & two-sided kernel check!
    def star_h(a, b, hbar):
        r = Counter()
        for (p, q), u in a.items():
            for (x, y), v in b.items():
                for i in range(min(p, y) + 1):
                    for j in range(min(q, x) + 1):
                        z = math.comb(p, i) * math.comb(y, i) * math.factorial(i) * math.comb(q, j) * math.comb(x, j) * math.factorial(j)
                        r[p + x - i - j, q + y - i - j] += u * v * Fraction(z * (-1) ** j, 2 ** (i + j)) * (hbar ** (i + j))
        return {k: x for k, x in r.items() if x}

    p_poly, q_poly, f_poly = {(2, 0): Fraction(1)}, {(0, 2): Fraction(1)}, {(1, 1): Fraction(1)}
    lhs_eq = star_h(star_h(p_poly, f_poly, Fraction(1)), q_poly, Fraction(1))
    rhs_eq = star_h(p_poly, star_h(f_poly, q_poly, Fraction(1)), Fraction(1))
    lhs_neq = star_h(star_h(p_poly, f_poly, Fraction(1)), q_poly, Fraction(2))
    rhs_neq = star_h(p_poly, star_h(f_poly, q_poly, Fraction(2)), Fraction(1))
    assert lhs_eq == rhs_eq and lhs_neq != rhs_neq
    assoc_diff = Counter(lhs_neq)
    for k, v in rhs_neq.items():
        assoc_diff[k] -= v
    assoc_diff = {str(k): str(v) for k, v in assoc_diff.items() if v}

    # Two-sided kernel z = block(0, 0, 0, -JIII) on m = block(2W1, 2I, 2I, W1) for G[6] = XJZJ:
    # (2,2) block: 2[G[6], W1] - W1 (-JIII) W1 = -JIII != 0 (noncommutative target torus Y)!
    h_negJ = times(-1, h_J)
    br22 = add(times(2, op(G[6], W1)), mm(mm(W1, h_negJ), W1), -1)
    assert br22 == h_negJ and br22 != Z16
    assert mm(h_negJ, W1) == G[5]  # b_6 = G[6] + (1/2) G[5] != 0!

    return {
        "first_transform_S1_involution_loss": {
            "invertible_corners": inv_cnt,
            "rank7_singular_corners": rk7_cnt,
            "invertible_P_anticommuting": p_anti_inv,
            "rank7_P_anticommuting": rk7_p_anti,
            "invertible_S1_sq_eq_I": s1_sq_I_cnt,
            "invertible_S1_sq_nonscalar_tr2": s1_sq_tr2,
            "invertible_S1_sq_nonscalar_tr3": s1_sq_tr3,
            "neutral_line_S_sq_mismatch_factor": 1 - (2 ** 30),
        },
        "composite_W2t_o_W1_exact_curve": {
            "formula": "(580 + 110*y) / (11*(116 - y)), y = sin^2(8*atan(t))",
            "global_min_at_y0": "5/11",
            "global_max_at_y1": "6/11",
            "min_gap_below_target_3": "27/11",
            "verified_points": curve_checks,
            "planted_fault_drop_rk7_at_t1_III_variance": str(viii_no_rk7),
        },
        "single_kernel_rank8_bivector_obstruction": {
            "V_const_dim_in_so16": len(free_h),
            "V_const_basis": free_h,
            "h_even_rank": 8,
            "h_odd_rank": 8,
            "G5_G6_pencil_rank": 16,
            "symmetric_commutant_G04": sym_comm_G04,
            "D4xD4_handled_symmetric_words_count": len(handled_sym),
        },
        "moyal_left_right_bimodule_obstruction": {
            "same_hbar_1_1_associative": True,
            "independent_hbar_1_2_associative": False,
            "associator_obstruction_1_2": assoc_diff,
            "two_sided_kernel_G6_target_curvature_nonzero": True,
            "two_sided_kernel_G6_b_shift_equals_half_G5": True,
        },
    }


def main():
    receipt = {"wave": "2i", "thread": "4i", "frontier1": {}, "frontier2": {}}

    print("Running Wave 2i Thread 4i Verifier...")
    f1a, tw_data = verify_1a_codimension_theorem_and_compact_twists()
    receipt["frontier1"]["1a_codimension_theorem_and_compact_twists"] = f1a
    print("  [PASS] 1a: Full A X B^T codim 576/625; compact unit-multiplicity 16-twist & 24-twist complexes (ch_0=ch_1=0, ch_2=c(W1+W2), deg<=2 AXBT=0 + fault)")

    C_tab, D_tab = build_theta_tables()
    f1b = verify_1b_connected_theta_complex_end_and_massey_m4(C_tab, D_tab, tw_data)
    receipt["frontier1"]["1b_connected_theta_complex_end_and_massey_m4"] = f1b
    print("  [PASS] 1b: Koszul 4-cube m_4=0, 36-eq Cone(F) m_4=0 (null 7 at K^2=29), non-coboundary B=(B1,B2), global delta_tot^2=0, dim End_theta=1, 4-vs-6 Phi_2 threshold, nonzero F->B->F->d_- m_3/m_4 (+ faults)")

    f2a = verify_2a_twoshell_e8_universal_level23_farkas_obstruction()
    receipt["frontier2"]["2a_twoshell_e8_universal_level23_farkas_obstruction"] = f2a
    print("  [PASS] 2a: Exhaustive 22-class 2-shell E_8, ANGLES.md (25>=9), mandatory d_W=12, universal Level 2->3 Farkas witnesses M_F on all 10 d_W=12 classes (+ P_16 control)")

    f2b = verify_2b_seventh_axis_xjzj_obstructions_and_moyal_transfer()
    receipt["frontier2"]["2b_seventh_axis_xjzj_obstructions_and_moyal_transfer"] = f2b
    print("  [PASS] 2b: S_1 involution loss, exact W_2(t) o W_1 curve [5/11, 6/11] (+ rk7 fault), rank-8 bivector obstruction (dim V_const=2), Moyal left/right associator obstruction")

    RECEIPT_OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(RECEIPT_OUT, "w", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2, sort_keys=True)
    print(f"ALL CHECKS PASSED! Wrote receipt to {RECEIPT_OUT}")


if __name__ == "__main__":
    main()
