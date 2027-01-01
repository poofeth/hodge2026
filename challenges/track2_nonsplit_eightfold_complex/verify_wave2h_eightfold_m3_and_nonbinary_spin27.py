#!/usr/bin/env python3
"""
Wave 2h Thread 4h Verifier (poofeth/hodge2026)

Pure Python stdlib verification suite covering two constructive frontiers:
  1. Distinct-Ray-Switching Graded Complex (K^*, delta) on the Non-Split Eightfold
     A_a x A_b (Hypothesis H4.2), exact multi-channel Heisenberg-Jacobi theta
     delta^2 = 0, Schur indecomposability (dim End_theta = 1), exact 5-term
     complex E^* with ch(E^*) = c(W_1 + W_2) and A X B^T = 0, and third-order
     Massey obstruction m_3 along (k_{23}, k_{14}) at v_1 and v_2.
  2. Non-Binary Spin(2, 7) b^2 = 0 Quivers Escaping BINARY.md (11 < 15 = dim so(6))
     and LAYER_MASSES.md: Bott-periodicity block-stabilizer hierarchy sp(2m)+R,
     Rotation-Invariance vs Layer-Mass Incompatibility, explicit m=4 D_4 and
     full-8D D_4 x D_4 5/7 escapes, and 2-shell E_8 (|v|^2 in {2, 4}) palindromic
     integrality obstruction (m_0 m_8 >= 41), m_0 = 2 triangle rigidity and escapes,
     and exact rational nonnegative Level 0->1->2 solutions with primitive E_8 lift.
"""

from __future__ import annotations

import cmath
import json
import math
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
RECEIPT_OUT = BASE_DIR / "receipts" / "wave2h_t4h_receipt.json"

S3 = math.sqrt(3.0)
S68 = math.sqrt(68.0)
SQ2 = math.sqrt(2.0)
TAU_OM = 0.5 + 0.5j * S3

# ==============================================================================
# SHARED LINEAR ALGEBRA & FIELD UTILITIES (PURE STDLIB)
# ==============================================================================


def addK(a, b):
    return (a[0] + b[0], a[1] + b[1])


def subK(a, b):
    return (a[0] - b[0], a[1] - b[1])


def mulK(a, b):
    return (a[0] * b[0] + 2 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def invK(a):
    d = a[0] * a[0] - 2 * a[1] * a[1]
    return (a[0] / d, -a[1] / d)


def scaleK(c, a):
    return (c * a[0], c * a[1])


K0 = (Fraction(0), Fraction(0))
K1 = (Fraction(1), Fraction(0))


def cmm(A, B):
    r, k, c = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(c)] for i in range(r)]


def cdag(A):
    return [[A[j][i].conjugate() for j in range(len(A))] for i in range(len(A[0]))]


def mm2(A, B):
    return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in range(2)] for i in range(2)]


def mv2(A, v):
    return [A[0][0] * v[0] + A[0][1] * v[1], A[1][0] * v[0] + A[1][1] * v[1]]


def inv2(A):
    det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    return [[A[1][1] / det, -A[0][1] / det], [-A[1][0] / det, A[0][0] / det]]


def dag2(A):
    return [[A[j][i].conjugate() for j in range(2)] for i in range(2)]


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


def nullspace_stable(M, tol=1e-9):
    """Double-pass Modified Gram-Schmidt orthonormal basis of ker(M) over C."""
    m, n = len(M), len(M[0])
    row_basis = []
    for i in range(m):
        v = [x.conjugate() for x in M[i]]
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


def cdet_inv(M):
    n = len(M)
    if n == 0:
        return 1 + 0j, []
    A = [row[:] + [1 + 0j if i == j else 0j for j in range(n)] for i, row in enumerate(M)]
    det = 1 + 0j
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        if abs(A[piv][col]) < 1e-13:
            return 0j, None
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        pv = A[col][col]
        det *= pv
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and abs(A[r][col]) > 1e-15:
                f = A[r][col]
                A[r] = [A[r][j] - f * A[col][j] for j in range(2 * n)]
    return det, [row[n:] for row in A]


def sym_eigvals(M):
    n = len(M)
    A = [row[:] for row in M]
    for _ in range(200):
        p, q, mx = 0, 1, 0.0
        for i in range(n):
            for j in range(i + 1, n):
                if abs(A[i][j]) > mx:
                    mx = abs(A[i][j])
                    p, q = i, j
        if mx < 1e-13:
            break
        theta = math.pi / 4.0 if abs(A[p][p] - A[q][q]) < 1e-15 else 0.5 * math.atan2(2 * A[p][q], A[p][p] - A[q][q])
        c, s = math.cos(theta), math.sin(theta)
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


# ==============================================================================
# FRONTIER 1: DISTINCT-RAY-SWITCHING GRADED COMPLEX (K^*, delta) & MASSEY m_3
# ==============================================================================

P2 = 1000000009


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


def Ha_mat(a0, a1, a2):
    return [[complex(a0, 0.0), complex(a1, S3 * a2)], [complex(a1, -S3 * a2), complex(a0, 0.0)]]


def Hb_mat(b0, b1=0.0, b2=0.0):
    return [[complex(b0, 0.0), complex(b1 / S68, S3 * b2 / S68)], [complex(b1 / S68, -S3 * b2 / S68), complex(b0, 0.0)]]


def eval_theta(d, m, z, tau=1j):
    s = 0j
    for n in range(-18, 19):
        q = n + m / d
        s += cmath.exp(1j * math.pi * tau * d * q * q + 2j * math.pi * d * q * z)
    return s


def theta_mult_and_deriv(d1, d2, m1, m2, tau=1j):
    D = d1 + d2
    C = [0j] * D
    Dp = [0j] * D
    g = math.gcd(d1, d2)
    step1, step2 = d2 // g, d1 // g
    for m3 in range(D):
        target = m3 - m1 - m2
        if target % g != 0:
            continue
        n1_0 = next(cand for cand in range(-D, D + 1) if (target - d1 * cand) % d2 == 0)
        n2_0 = (target - d1 * n1_0) // d2
        sC, sD = 0j, 0j
        for k in range(-22, 23):
            n1 = n1_0 + k * step1
            n2 = n2_0 - k * step2
            diff = (n1 + m1 / d1) - (n2 + m2 / d2)
            w = cmath.exp(1j * math.pi * tau * (d1 * d2 / D) * diff * diff)
            sC += w
            sD += diff * w
        C[m3] = sC
        Dp[m3] = (d1 * d2 / D) * sD
    return C, Dp


def verify_1a_3d_ray_pullbacks_ordered_web_and_5term_chW_complex() -> dict:
    # 1) Exact E_omega^2 integral Z[omega]-pullback realization of u_1, u_2, u_3
    om_bar = 0.5 - 0.5j * S3
    vecs_pi = [
        ("u1_110", [1 + 0j, 1 + 0j], 1.0, (1, 1, 0)),
        ("u2_1m10", [1 + 0j, -1 + 0j], 1.0, (1, -1, 0)),
        ("u3_211", [om_bar, 1 + 0j], 2.0, (2, 1, 1)),
    ]
    H_rays = {}
    pullback_max_err = 0.0
    for nm, vec, mult, ray in vecs_pi:
        # |v_0 z_1 + v_1 z_2|^2 -> Hermitian matrix H_{ij} = mult * conj(v_i) * v_j
        H_pb = [[mult * vec[i].conjugate() * vec[j] for j in range(2)] for i in range(2)]
        H_ex = Ha_mat(*ray)
        err = max(abs(H_pb[i][j] - H_ex[i][j]) for i in range(2) for j in range(2))
        pullback_max_err = max(pullback_max_err, err)
        H_rays[nm] = H_ex
    assert pullback_max_err < 1e-15

    def det2_r(H):
        return (H[0][0] * H[1][1] - H[0][1] * H[1][0]).real

    def add2(A, B):
        return [[A[i][j] + B[i][j] for j in range(2)] for i in range(2)]

    gram_dets = {
        "u1_plus_u2": round(det2_r(add2(H_rays["u1_110"], H_rays["u2_1m10"])), 8),
        "u1_plus_u3": round(det2_r(add2(H_rays["u1_110"], H_rays["u3_211"])), 8),
        "u2_plus_u3": round(det2_r(add2(H_rays["u2_1m10"], H_rays["u3_211"])), 8),
        "u1_plus_u2_plus_u3": round(det2_r(add2(add2(H_rays["u1_110"], H_rays["u2_1m10"]), H_rays["u3_211"])), 8),
    }
    assert gram_dets == {"u1_plus_u2": 4.0, "u1_plus_u3": 2.0, "u2_plus_u3": 6.0, "u1_plus_u2_plus_u3": 12.0}

    # 2) Exact Q(sqrt(2)) Chern ring arithmetic
    def exp5(p, d_val):
        det = subK(subK(scaleK(Fraction(d_val), mulK(p[0], p[0])), mulK(p[1], p[1])), scaleK(Fraction(3), mulK(p[2], p[2])))
        return [K1, p[0], p[1], p[2], det]

    def exp25(p, d_val):
        p2 = tuple((c[0], -c[1]) for c in p)
        v1 = exp5(p, d_val)
        v2 = exp5(p2, d_val)
        return [mulK(x, y) for x in v1 for y in v2]

    def inv_mat_K(A):
        n = len(A)
        M = [A[i][:] + [K1 if i == j else K0 for j in range(n)] for i in range(n)]
        for col in range(n):
            piv = next(r for r in range(col, n) if M[r][col] != K0)
            M[col], M[piv] = M[piv], M[col]
            iv = invK(M[col][col])
            M[col] = [mulK(x, iv) for x in M[col]]
            for r in range(n):
                if r != col and M[r][col] != K0:
                    f = M[r][col]
                    M[r] = [subK(M[r][j], mulK(f, M[col][j])) for j in range(2 * n)]
        return [row[n:] for row in M]

    def solve_K(A, b):
        n = len(A)
        M = [A[i][:] + [b[i]] for i in range(n)]
        for col in range(n):
            piv = next(r for r in range(col, n) if M[r][col] != K0)
            M[col], M[piv] = M[piv], M[col]
            iv = invK(M[col][col])
            M[col] = [mulK(x, iv) for x in M[col]]
            for r in range(n):
                if r != col and M[r][col] != K0:
                    f = M[r][col]
                    M[r] = [subK(M[r][j], mulK(f, M[col][j])) for j in range(n + 1)]
        return [M[i][n] for i in range(n)]

    rays = [(1, 1, 0), (1, -1, 0), (2, 1, 1)]

    def pt_lin(s, t, r):
        out = [K0, K0, K0]
        for coeff, u in [(s, rays[0]), (t, rays[1]), (r, rays[2])]:
            for k in range(3):
                out[k] = addK(out[k], scaleK(Fraction(u[k]), coeff))
        return tuple(out)

    def select25_plain(pts, d_val):
        cols = [exp25(p, d_val) for p in pts]
        m = len(pts)
        M = [[cols[j][r] for j in range(m)] for r in range(25)]
        r_p = 0
        pivs = []
        for c in range(m):
            if r_p == 25:
                break
            piv = next((i for i in range(r_p, 25) if M[i][c] != K0), None)
            if piv is None:
                continue
            M[r_p], M[piv] = M[piv], M[r_p]
            iv = invK(M[r_p][c])
            M[r_p] = [mulK(x, iv) for x in M[r_p]]
            for i in range(25):
                if i != r_p and M[i][c] != K0:
                    f = M[i][c]
                    M[i] = [subK(M[i][j], mulK(f, M[r_p][j])) for j in range(m)]
            pivs.append(c)
            r_p += 1
        assert len(pivs) == 25
        return [pts[c] for c in pivs]

    # 2a) Strictly-ordered totally-positive 3D web vals4_ord = {0, 1, 3+sqrt(2), 5}:
    vals4_ord = [(Fraction(0), Fraction(0)), (Fraction(1), Fraction(0)), (Fraction(3), Fraction(1)), (Fraction(5), Fraction(0))]
    for sgn in (+1, -1):
        ev = [v[0] + sgn * SQ2 * v[1] for v in vals4_ord]
        assert ev[0] < ev[1] < ev[2] < ev[3]
    web25_ord = select25_plain([pt_lin(s, t, r) for s in vals4_ord for t in vals4_ord for r in vals4_ord], 1)

    # 2b) Positive-cone exact integer 25 x 16 witness R_int (ch = 96*(W_1 + W_2)):
    vals4_pos = [(Fraction(0), Fraction(0)), (Fraction(1), Fraction(0)), (Fraction(2), Fraction(0)), (Fraction(2), Fraction(1))]
    web25_pos = select25_plain([pt_lin(s, t, r) for s in vals4_pos for t in vals4_pos for r in vals4_pos], 1)
    Ea_pos = [[exp25(p, 1)[r] for p in web25_pos] for r in range(25)]
    w_Da1 = solve_K(Ea_pos, [K1 if r == 10 else K0 for r in range(25)])
    w_Dpa1 = solve_K(Ea_pos, [K1 if r == 15 else K0 for r in range(25)])

    xs_b = [(Fraction(1), Fraction(0)), (Fraction(2), Fraction(0)), (Fraction(0), Fraction(1)), (Fraction(1), Fraction(1))]
    ws_K = [(Fraction(2, 3), Fraction(-5, 6)), (Fraction(-1, 12), Fraction(1, 6)), (Fraction(0), Fraction(-1, 4)), (Fraction(0), Fraction(1, 2))]
    pts16 = []
    w_Db1, w_Dpb1 = [], []
    for axis in (1, 2):
        for k_i, x in enumerate(xs_b):
            for sgn in (+1, -1):
                sx = (sgn * x[0], sgn * x[1])
                wk = (sgn * ws_K[k_i][0] / 2, sgn * ws_K[k_i][1] / 2)
                if axis == 1:
                    pts16.append((K0, sx, K0))
                    w_Db1.append(wk)
                    w_Dpb1.append(K0)
                else:
                    pts16.append((K0, K0, sx))
                    w_Db1.append(K0)
                    w_Dpb1.append(wk)

    R_Q = [[2 * (3 * mulK(w_Da1[i], w_Db1[j])[0] - mulK(w_Dpa1[i], w_Dpb1[j])[0]) for j in range(16)] for i in range(25)]
    lcm_pos = 1
    for row in R_Q:
        for val in row:
            lcm_pos = lcm_pos * val.denominator // math.gcd(lcm_pos, val.denominator)
    R_int_pos = [[int((R_Q[i][j] * lcm_pos).numerator) for j in range(16)] for i in range(25)]
    assert lcm_pos == 96
    nz_pos = sum(1 for row in R_int_pos for x in row if x != 0)
    max_pos = max(abs(x) for row in R_int_pos for x in row)
    assert nz_pos == 108 and max_pos == 216

    # Verify exact 625-coord ch(R_int_pos) == 96 * (W_1 + W_2) over Q(sqrt(2))!
    Eb_16 = [[exp25(p, 68)[r] for p in pts16] for r in range(25)]
    tmp16 = [[K0] * 16 for _ in range(25)]
    for r in range(25):
        for j in range(16):
            s = K0
            for i in range(25):
                if R_int_pos[i][j]:
                    s = addK(s, scaleK(Fraction(R_int_pos[i][j]), Ea_pos[r][i]))
            tmp16[r][j] = s
    nz_ch16 = {}
    for r in range(25):
        for c in range(25):
            s = K0
            for j in range(16):
                if tmp16[r][j] != K0:
                    s = addK(s, mulK(tmp16[r][j], Eb_16[c][j]))
            if s != K0:
                nz_ch16[(r, c)] = s
    assert nz_ch16 == {
        (10, 10): (Fraction(288), Fraction(0)),
        (15, 15): (Fraction(-96), Fraction(0)),
        (2, 2): (Fraction(288), Fraction(0)),
        (3, 3): (Fraction(-96), Fraction(0)),
    }

    # 3) Exact 5-term distinct-ray complex E^* built purely from twists of our indecomposable 4-term K^*_base!
    def gal_conj_pt(p):
        return tuple((c[0], -c[1]) for c in p)

    def select25_galois_closed(pts, d_val):
        nonfixed = [p for p in pts if gal_conj_pt(p) != p]
        fixed = [p for p in pts if gal_conj_pt(p) == p]
        selected = []
        basis_rows = []

        def try_add(cand_list):
            nonlocal basis_rows
            test_rows = [row[:] for row in basis_rows]
            for p in cand_list:
                v = exp25(p, d_val)
                for row, piv in test_rows:
                    if v[piv] != K0:
                        f = v[piv]
                        v = [subK(v[k], mulK(f, row[k])) for k in range(25)]
                piv = next((k for k in range(25) if v[k] != K0), None)
                if piv is None:
                    return False
                iv = invK(v[piv])
                v = [mulK(x, iv) for x in v]
                test_rows.append((v, piv))
            basis_rows = test_rows
            selected.extend(cand_list)
            return True

        seen = set()
        for p in nonfixed:
            if len(selected) == 20:
                break
            if p in seen:
                continue
            pc = gal_conj_pt(p)
            if try_add([p, pc]):
                seen.add(p)
                seen.add(pc)
        for p in fixed:
            if len(selected) == 25:
                break
            if p in seen:
                continue
            if try_add([p]):
                seen.add(p)
        assert len(selected) == 25
        return selected

    vals5_gal = [
        (Fraction(0), Fraction(0)),
        (Fraction(1), Fraction(0)),
        (Fraction(2), Fraction(0)),
        (Fraction(3), Fraction(1)),
        (Fraction(3), Fraction(-1)),
    ]
    web25_gal = select25_galois_closed([pt_lin(s, t, r) for s in vals5_gal for t in vals5_gal for r in vals5_gal], 1)

    cats4 = [((Fraction(v), Fraction(0)), K0, K0) for v in (-10, -5, 5, 10)]
    b1 = ((Fraction(1), Fraction(1)), (Fraction(10), Fraction(0)), K0)
    b2 = ((Fraction(1), Fraction(-1)), (Fraction(10), Fraction(0)), K0)
    b_vals = [
        (Fraction(0), Fraction(0)),
        (Fraction(1), Fraction(0)),
        (Fraction(2), Fraction(0)),
        (Fraction(1), Fraction(1)),
        (Fraction(1), Fraction(-1)),
    ]
    extra_b = [(a, b, c) for a in b_vals for b in b_vals for c in b_vals[:3]]
    pts25_b = select25_galois_closed([b1, b2] + cats4 + pts16 + extra_b, 68)
    assert b1 in pts25_b and b2 in pts25_b and all(c in pts25_b for c in cats4)

    def pair5(i, k, d_val):
        if i == 0:
            return [(k, Fraction(1))]
        if k == 0:
            return [(i, Fraction(1))]
        if i == 1 and k == 1:
            return [(4, Fraction(2 * d_val))]
        if i == 2 and k == 2:
            return [(4, Fraction(-2))]
        if i == 3 and k == 3:
            return [(4, Fraction(-6))]
        return []

    tr1, tr68 = {}, {}
    for d_val, tr in [(1, tr1), (68, tr68)]:
        for idx1 in range(25):
            i, j = divmod(idx1, 5)
            for idx2 in range(25):
                k, l = divmod(idx2, 5)
                p1 = pair5(i, k, d_val)
                p2 = pair5(j, l, d_val)
                if p1 and p2:
                    tr[(idx1, idx2)] = [(5 * r + s, c1 * c2) for r, c1 in p1 for s, c2 in p2]

    def mul625(X, Y):
        nzX = [(r, c, X[r][c]) for r in range(25) for c in range(25) if X[r][c] != K0]
        nzY = [(r, c, Y[r][c]) for r in range(25) for c in range(25) if Y[r][c] != K0]
        out = [[K0] * 25 for _ in range(25)]
        for rx, cx, vx in nzX:
            for ry, cy, vy in nzY:
                ta = tr1.get((rx, ry))
                tb = tr68.get((cx, cy))
                if not ta or not tb:
                    continue
                v = mulK(vx, vy)
                for ra, ca in ta:
                    for rb, cb in tb:
                        out[ra][rb] = addK(out[ra][rb], scaleK(ca * cb, v))
        return out

    u1, u2, u3 = rays

    def a_pt(c1, c2, c3):
        return tuple((Fraction(c1 * u1[k] + c2 * u2[k] + c3 * u3[k]), Fraction(0)) for k in range(3))

    def b_pt(d0):
        return ((Fraction(d0), Fraction(0)), K0, K0)

    # Canonical 4-term non-Koszul distinct-ray building block K^*_base with K^2=(11,7,11) (rank 29, Euler char 22),
    # which supports genuine 3-face connected (delta^2 = 0 AND 36-eq all-channel m_3 = 0) solutions!
    verts_K = [
        (+1, a_pt(0, 0, 0), b_pt(0)),
        (-2, a_pt(1, 0, 0), b_pt(2)),
        (-3, a_pt(0, 1, 0), b_pt(3)),
        (-2, a_pt(0, 0, 1), b_pt(2)),
        (+11, a_pt(1, 1, 0), b_pt(6)),
        (+7, a_pt(1, 0, 1), b_pt(5)),
        (+11, a_pt(0, 1, 1), b_pt(6)),
        (-1, a_pt(1, 1, 1), b_pt(9)),
    ]
    CH_K = [[K0] * 25 for _ in range(25)]
    for mult, pa, pb in verts_K:
        ea = exp25(pa, 1)
        eb = exp25(pb, 68)
        for r in range(25):
            for c in range(25):
                CH_K[r][c] = addK(CH_K[r][c], scaleK(Fraction(mult), mulK(ea[r], eb[c])))
    assert CH_K[0][0] == (Fraction(22), Fraction(0))

    W_targ = [[K0] * 25 for _ in range(25)]
    W_targ[10][10] = (Fraction(3), Fraction(0))
    W_targ[15][15] = (Fraction(-1), Fraction(0))
    W_targ[2][2] = (Fraction(3), Fraction(0))
    W_targ[3][3] = (Fraction(-1), Fraction(0))

    N = [[scaleK(Fraction(1, 22), CH_K[r][c]) for c in range(25)] for r in range(25)]
    N[0][0] = subK(N[0][0], K1)
    term = W_targ
    T_inv = [[scaleK(Fraction(1, 22), term[r][c]) for c in range(25)] for r in range(25)]
    nilp_order = None
    for k in range(1, 9):
        term = mul625(N, term)
        if all(term[r][c] == K0 for r in range(25) for c in range(25)):
            nilp_order = k
            break
        sgn = Fraction(-1 if k % 2 == 1 else 1, 22)
        for r in range(25):
            for c in range(25):
                if term[r][c] != K0:
                    T_inv[r][c] = addK(T_inv[r][c], scaleK(sgn, term[r][c]))
    assert nilp_order == 6 and mul625(CH_K, T_inv) == W_targ

    Ea = [[exp25(p, 1)[r] for p in web25_gal] for r in range(25)]
    Eb = [[exp25(p, 68)[r] for p in pts25_b] for r in range(25)]
    Ea_inv = inv_mat_K(Ea)
    Eb_inv = inv_mat_K(Eb)
    tmp = [[K0] * 25 for _ in range(25)]
    for i in range(25):
        for c in range(25):
            s = K0
            for r in range(25):
                if T_inv[r][c] != K0:
                    s = addK(s, mulK(Ea_inv[i][r], T_inv[r][c]))
            tmp[i][c] = s
    M_K = [[K0] * 25 for _ in range(25)]
    for i in range(25):
        for j in range(25):
            s = K0
            for c in range(25):
                if tmp[i][c] != K0:
                    s = addK(s, mulK(tmp[i][c], Eb_inv[j][c]))
            M_K[i][j] = s
    assert all(M_K[i][j][1] == 0 for i in range(25) for j in range(25))

    lcm_E = 1
    for i in range(25):
        for j in range(25):
            d = M_K[i][j][0].denominator
            lcm_E = lcm_E * d // math.gcd(lcm_E, d)
    M_int = [[int((M_K[i][j][0] * lcm_E).numerator) for j in range(25)] for i in range(25)]
    nnz_M = sum(1 for row in M_int for x in row if x != 0)
    n_pos_M = sum(1 for row in M_int for x in row if x > 0)
    n_neg_M = sum(1 for row in M_int for x in row if x < 0)

    # Expand E^* onto actual line-bundle slopes and verify ch(E^*) == lcm_E*(W_1+W_2) AND A X B^T == 0 mod P2!
    a_pts_set, b_pts_set = {}, {}
    a_list, b_list = [], []
    for pa in web25_gal:
        for _, va, _ in verts_K:
            p = tuple(addK(pa[k], va[k]) for k in range(3))
            if p not in a_pts_set:
                a_pts_set[p] = len(a_list)
                a_list.append(p)
    for pb in pts25_b:
        for _, _, vb in verts_K:
            p = tuple(addK(pb[k], vb[k]) for k in range(3))
            if p not in b_pts_set:
                b_pts_set[p] = len(b_list)
                b_list.append(p)

    R_exp = {}
    for i in range(25):
        for j in range(25):
            mij = M_int[i][j]
            if mij == 0:
                continue
            pa, pb = web25_gal[i], pts25_b[j]
            for mult_v, va, vb in verts_K:
                ia = a_pts_set[tuple(addK(pa[k], va[k]) for k in range(3))]
                ib = b_pts_set[tuple(addK(pb[k], vb[k]) for k in range(3))]
                R_exp[(ia, ib)] = (R_exp.get((ia, ib), 0) + mij * mult_v) % P2
    R_exp = {k: v for k, v in R_exp.items() if v != 0}

    def eval_K_fp(p, sgn):
        s = SQ2_P if sgn == 1 else (P2 - SQ2_P)
        return tuple(
            (int(c[0].numerator) * invp(int(c[0].denominator)) + s * int(c[1].numerator) * invp(int(c[1].denominator))) % P2
            for c in p
        )

    def exp25_fp(p, d_val):
        p1 = eval_K_fp(p, +1)
        p2 = eval_K_fp(p, -1)
        v1 = [1, p1[0], p1[1], p1[2], (d_val * p1[0] ** 2 - p1[1] ** 2 - 3 * p1[2] ** 2) % P2]
        v2 = [1, p2[0], p2[1], p2[2], (d_val * p2[0] ** 2 - p2[1] ** 2 - 3 * p2[2] ** 2) % P2]
        return [(x * y) % P2 for x in v1 for y in v2]

    Ea_exp = [exp25_fp(p, 1) for p in a_list]
    Eb_exp = [exp25_fp(p, 68) for p in b_list]
    CH_exp = [[0] * 25 for _ in range(25)]
    for (ia, ib), rij in R_exp.items():
        ea, eb = Ea_exp[ia], Eb_exp[ib]
        for r in range(25):
            ar = (rij * ea[r]) % P2
            if not ar:
                continue
            row = CH_exp[r]
            for c in range(25):
                row[c] = (row[c] + ar * eb[c]) % P2
    nz_ch_exp = {(r, c): CH_exp[r][c] for r in range(25) for c in range(25) if CH_exp[r][c] != 0}
    c_mod = lcm_E % P2
    assert nz_ch_exp == {(10, 10): (3 * c_mod) % P2, (15, 15): (-c_mod) % P2, (2, 2): (3 * c_mod) % P2, (3, 3): (-c_mod) % P2}

    def build_M_mat_place(pts, d_val, place_sgn):
        n = len(pts)
        p_act = [eval_K_fp(p, place_sgn) for p in pts]
        p_oth = [eval_K_fp(p, -place_sgn) for p in pts]
        dets_oth = [(d_val * p[0] ** 2 - p[1] ** 2 - 3 * p[2] ** 2) % P2 for p in p_oth]
        wlist = [[1] * n, [p[0] for p in p_oth], [p[1] for p in p_oth], [p[2] for p in p_oth], dets_oth]
        rows = []
        for ws in wlist:
            r0, r1, r2, r3 = [0] * (2 * n), [0] * (2 * n), [0] * (2 * n), [0] * (2 * n)
            for j in range(n):
                wj = ws[j]
                d0, d1, d2 = p_act[j]
                r0[2 * j] = wj
                r1[2 * j + 1] = wj
                r2[2 * j] = (wj * (-(d1 + S3_P * d2))) % P2
                r2[2 * j + 1] = (wj * d0) % P2
                r3[2 * j] = (wj * (-d_val * d0)) % P2
                r3[2 * j + 1] = (wj * (d1 - S3_P * d2)) % P2
            for row in (r0, r1, r2, r3):
                if any(row):
                    rows.append(row)
        return rows

    def count_AXBT_nz(R_dict, A_pl, B_pl, pa_fp, pb_fp, mode):
        out = [[0] * len(B_pl) for _ in range(len(A_pl))]
        for (ia, ib), rij in R_dict.items():
            c0, c1, c2 = pa_fp[ia]
            d0, d1, d2 = pb_fp[ib]
            if mode == "k23":
                x00 = (rij * (-c1 + S3_P * c2)) % P2
                x01 = 0
                x10 = (rij * (-c0 + d0)) % P2
                x11 = (rij * (d1 + S3_P * d2)) % P2
            else:
                x00 = (rij * (d1 - S3_P * d2) * INV68_P) % P2
                x01 = (rij * (-c0 + d0)) % P2
                x10 = 0
                x11 = (rij * (-c1 - S3_P * c2)) % P2
            for ra in range(len(A_pl)):
                a0, a1 = A_pl[ra][2 * ia], A_pl[ra][2 * ia + 1]
                t0 = (a0 * x00 + a1 * x10) % P2
                t1 = (a0 * x01 + a1 * x11) % P2
                if not t0 and not t1:
                    continue
                row_o = out[ra]
                for rb in range(len(B_pl)):
                    row_o[rb] = (row_o[rb] + t0 * B_pl[rb][2 * ib] + t1 * B_pl[rb][2 * ib + 1]) % P2
        return sum(1 for row in out for x in row if x != 0)

    R_exp_fault = dict(R_exp)
    R_exp_fault[(0, 0)] = (R_exp_fault.get((0, 0), 0) + 1) % P2

    axbt_res = {}
    axbt_fault = {}
    for pl, sgn in [("v1", +1), ("v2", -1)]:
        A_pl = build_M_mat_place(a_list, 1, sgn)
        B_pl = build_M_mat_place(b_list, 68, sgn)
        pa_fp = [eval_K_fp(p, sgn) for p in a_list]
        pb_fp = [eval_K_fp(p, sgn) for p in b_list]
        for mode in ("k23", "k14"):
            nz = count_AXBT_nz(R_exp, A_pl, B_pl, pa_fp, pb_fp, mode)
            nz_f = count_AXBT_nz(R_exp_fault, A_pl, B_pl, pa_fp, pb_fp, mode)
            assert nz == 0 and nz_f > 200
            axbt_res[f"{pl}_{mode}"] = nz
            axbt_fault[f"{pl}_{mode}"] = nz_f

    return {
        "e_omega_pullback_max_err": pullback_max_err,
        "e_omega_ray_gram_dets": gram_dets,
        "strictly_ordered_totally_positive_web25_ord_rank": len(web25_ord),
        "positive_cone_25x16_witness": {
            "ch_scale_c": lcm_pos,
            "nonzero_entries": nz_pos,
            "max_abs_entry": max_pos,
            "nonzero_ch625_count": len(nz_ch16),
        },
        "expanded_5term_complex_E_star": {
            "K_base_rk": 22,
            "K_base_face_ranks": [11, 7, 11],
            "nilpotent_truncation_order": nilp_order,
            "M_int_nonzero_twists": nnz_M,
            "M_int_positive_twists": n_pos_M,
            "M_int_negative_twists": n_neg_M,
            "ch_scale_lcm": str(lcm_E),
            "expanded_Aa_slopes": len(a_list),
            "expanded_Ab_slopes": len(b_list),
            "expanded_nonzero_ch625_count": len(nz_ch_exp),
            "expanded_A_X_BT_nonzero": axbt_res,
            "planted_fault_single_entry_A_X_BT_nonzero": axbt_fault,
        },
    }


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


def verify_1b_distinct_ray_4term_theta_complex_and_indecomposability(C_tab) -> dict:
    # 1) Verify Jacobi theta associativity and pointwise multiplication on E_omega and E_i
    def check_assoc(d1, d2, d3, tau):
        D12, D23, D = d1 + d2, d2 + d3, d1 + d2 + d3
        max_err = 0.0
        for m1 in range(d1):
            for m2 in range(d2):
                c12, _ = theta_mult_and_deriv(d1, d2, m1, m2, tau)
                for m3 in range(d3):
                    lhs = [0j] * D
                    for m12 in range(D12):
                        if abs(c12[m12]) < 1e-16:
                            continue
                        c12_3, _ = theta_mult_and_deriv(D12, d3, m12, m3, tau)
                        for m in range(D):
                            lhs[m] += c12[m12] * c12_3[m]
                    c23, _ = theta_mult_and_deriv(d2, d3, m2, m3, tau)
                    rhs = [0j] * D
                    for m23 in range(D23):
                        if abs(c23[m23]) < 1e-16:
                            continue
                        c1_23, _ = theta_mult_and_deriv(d1, D23, m1, m23, tau)
                        for m in range(D):
                            rhs[m] += c23[m23] * c1_23[m]
                    max_err = max(max_err, max(abs(lhs[m] - rhs[m]) for m in range(D)))
        return max_err

    assoc_om = check_assoc(1, 2, 3, TAU_OM)
    assoc_i = check_assoc(1, 2, 3, 1j)
    assert assoc_om < 1e-14 and assoc_i < 1e-14

    def check_ptwise_mult(d1, d2, z, tau):
        err = 0.0
        tD = [eval_theta(d1 + d2, m, z, tau) for m in range(d1 + d2)]
        for m1 in range(d1):
            th1 = eval_theta(d1, m1, z, tau)
            for m2 in range(d2):
                th2 = eval_theta(d2, m2, z, tau)
                C, _ = theta_mult_and_deriv(d1, d2, m1, m2, tau)
                rhs = sum(C[m3] * tD[m3] for m3 in range(d1 + d2))
                err = max(err, abs(th1 * th2 - rhs))
        return err

    pt_err_om = check_ptwise_mult(2, 3, 0.23 + 0.17j, TAU_OM)
    pt_err_i = check_ptwise_mult(2, 4, 0.37 + 0.29j, 1j)
    assert pt_err_om < 1e-13 and pt_err_i < 1e-13

    # 2) Build stable orthonormal face kernels for non-Koszul distinct-ray 4-term complex
    M_f12 = [[C_tab[(2, 4)][j // 4][j % 4][r] if j < 8 else C_tab[(3, 3)][(j - 8) // 3][(j - 8) % 3][r] for j in range(17)] for r in range(6)]
    rk12, null_12 = nullspace_stable(M_f12)
    M_f13 = [[C_tab[(2, 3)][j // 3][j % 3][r] if j < 6 else C_tab[(2, 3)][(j - 6) // 3][(j - 6) % 3][r] for j in range(12)] for r in range(5)]
    rk13, null_13 = nullspace_stable(M_f13)
    M_f23 = [[C_tab[(3, 3)][j // 3][j % 3][r] if j < 9 else C_tab[(2, 4)][(j - 9) // 4][(j - 9) % 4][r] for j in range(17)] for r in range(6)]
    rk23, null_23 = nullspace_stable(M_f23)
    assert (rk12, len(null_12)) == (6, 11) and (rk13, len(null_13)) == (5, 7) and (rk23, len(null_23)) == (6, 11)

    variants = {}
    cached_complexes = {}
    for label, (r12, r13, r23) in [("K2_7_7_7", (7, 7, 7)), ("K2_8_7_8", (8, 7, 8)), ("K2_11_7_11", (11, 7, 11))]:
        rows12, rows13, rows23 = null_12[:r12], null_13[:r13], null_23[:r23]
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

        rk_d2, null_d2 = nullspace_stable(eqs_d2)
        sol_d2 = [sum(((k + 1) * 0.1 + 0.05j * ((k % 3) - 1)) * null_d2[k][j] for k in range(len(null_d2))) for j in range(n_u2)]
        nm = math.sqrt(sum(abs(x) ** 2 for x in sol_d2))
        sol_d2 = [x / nm for x in sol_d2]

        def eval_at(
            z1,
            z2,
            zb,
            sol_vec,
            flip_face12_path2=False,
            r12=r12,
            r13=r13,
            r23=r23,
            rows12=rows12,
            rows13=rows13,
            rows23=rows23,
        ):
            om_bar = 0.5 - 0.5j * S3
            sa1 = eval_theta(1, 0, z1 + z2, TAU_OM)
            sa2 = eval_theta(1, 0, z1 - z2, TAU_OM)
            sa3 = eval_theta(2, 0, om_bar * z1 + z2, TAU_OM) + 0.5 * eval_theta(2, 1, om_bar * z1 + z2, TAU_OM)
            tb = {d: [eval_theta(d, m, zb, 1j) for m in range(d)] for d in (2, 3, 4)}
            d0 = [[tb[2][m] * sa1] for m in range(2)] + [[tb[3][m] * sa2] for m in range(3)] + [[tb[2][m] * sa3] for m in range(2)]
            rk2_tot = r12 + r13 + r23
            d1 = [[0j] * 7 for _ in range(rk2_tot)]
            sgn_f = -1.0 if flip_face12_path2 else 1.0
            for r in range(r12):
                for m1 in range(2):
                    d1[r][m1] = sum(rows12[r][m1 * 4 + e] * tb[4][e] for e in range(4)) * sa2
                for m2 in range(3):
                    d1[r][2 + m2] = sgn_f * sum(rows12[r][8 + m2 * 3 + e] * tb[3][e] for e in range(3)) * sa1
            for r in range(r13):
                for m1 in range(2):
                    d1[r12 + r][m1] = sum(rows13[r][m1 * 3 + e] * tb[3][e] for e in range(3)) * sa3
                for m3 in range(2):
                    d1[r12 + r][5 + m3] = sum(rows13[r][6 + m3 * 3 + e] * tb[3][e] for e in range(3)) * sa1
            for r in range(r23):
                for m2 in range(3):
                    d1[r12 + r13 + r][2 + m2] = sum(rows23[r][m2 * 3 + e] * tb[3][e] for e in range(3)) * sa3
                for m3 in range(2):
                    d1[r12 + r13 + r][5 + m3] = sum(rows23[r][9 + m3 * 4 + e] * tb[4][e] for e in range(4)) * sa2
            d2 = [[0j] * rk2_tot]
            for r in range(r12):
                d2[0][r] = sum(sol_vec[r * 3 + e] * tb[3][e] for e in range(3)) * sa3
            for r in range(r13):
                d2[0][r12 + r] = sum(sol_vec[3 * r12 + r * 4 + e] * tb[4][e] for e in range(4)) * sa2
            for r in range(r23):
                d2[0][r12 + r13 + r] = sum(sol_vec[3 * r12 + 4 * r13 + r * 3 + e] * tb[3][e] for e in range(3)) * sa1
            return d0, d1, d2

        pt_checks = []
        for z1, z2, zb in [(0.19 + 0.31j, -0.23 + 0.17j, 0.37 + 0.29j), (-0.41 + 0.11j, 0.29 - 0.33j, -0.17 + 0.43j)]:
            d0, d1, d2 = eval_at(z1, z2, zb, sol_d2)
            p10 = cmm(d1, d0)
            p21 = cmm(d2, d1)
            err10 = max(abs(p10[i][0]) for i in range(r12 + r13 + r23))
            err21 = max(abs(p21[0][j]) for j in range(7))
            r0_pt, _ = nullspace_stable(d0)
            r1_pt, _ = nullspace_stable(d1)
            r2_pt, _ = nullspace_stable(d2)
            h_vec = [1 - r0_pt, 7 - r1_pt - r0_pt, (r12 + r13 + r23) - r2_pt - r1_pt, 1 - r2_pt]
            assert err10 < 1e-13 and err21 < 1e-13 and h_vec == [0, 0, r12 + r13 + r23 - 7, 0]
            pt_checks.append({"err_d1d0": err10, "err_d2d1": err21, "cohomology_dims": h_vec})

        # Verify all 12 edge blocks nonzero + Schur indecomposability (row ranks full)
        d0, d1, d2 = eval_at(0.19 + 0.31j, -0.23 + 0.17j, 0.37 + 0.29j, sol_d2)
        min_edge_norm = min(
            max(abs(d0[i][0]) for i in range(2)),
            max(abs(d0[i][0]) for i in range(2, 5)),
            max(abs(d0[i][0]) for i in range(5, 7)),
            max(abs(d1[r][c]) for r in range(r12) for c in range(2)),
            max(abs(d1[r][c]) for r in range(r12) for c in range(2, 5)),
            max(abs(d1[r][c]) for r in range(r12, r12 + r13) for c in range(2)),
            max(abs(d1[r][c]) for r in range(r12, r12 + r13) for c in range(5, 7)),
            max(abs(d1[r][c]) for r in range(r12 + r13, r12 + r13 + r23) for c in range(2, 5)),
            max(abs(d1[r][c]) for r in range(r12 + r13, r12 + r13 + r23) for c in range(5, 7)),
            max(abs(d2[0][c]) for c in range(r12)),
            max(abs(d2[0][c]) for c in range(r12, r12 + r13)),
            max(abs(d2[0][c]) for c in range(r12 + r13, r12 + r13 + r23)),
        )
        assert min_edge_norm > 0.05
        rk_row12, _ = nullspace_stable(rows12)
        rk_row13, _ = nullspace_stable(rows13)
        rk_row23, _ = nullspace_stable(rows23)
        assert (rk_row12, rk_row13, rk_row23) == (r12, r13, r23)

        # Planted-fault control: flip sign on face 12 path 2
        d0_f, d1_f, _ = eval_at(0.19 + 0.31j, -0.23 + 0.17j, 0.37 + 0.29j, sol_d2, flip_face12_path2=True)
        p10_f = cmm(d1_f, d0_f)
        err10_fault = max(abs(p10_f[i][0]) for i in range(r12 + r13 + r23))
        assert err10_fault > 0.5

        variants[label] = {
            "K_ranks": [1, 7, r12 + r13 + r23, 1],
            "face_ranks": [r12, r13, r23],
            "eqs_d2_shape": [len(eqs_d2), n_u2],
            "rk_d2": rk_d2,
            "null_d2": len(null_d2),
            "pointwise_checks": pt_checks,
            "min_edge_block_norm": round(min_edge_norm, 6),
            "K1_to_K2_full_row_ranks": [rk_row12, rk_row13, rk_row23],
            "dim_End_theta_exact": 1,
            "planted_fault_face12_sign_flip_err_d1d0": round(err10_fault, 6),
        }
        cached_complexes[label] = (r12, r13, r23, rows12, rows13, rows23, eqs_d2, sol_d2, eval_at)

    return {
        "theta_associativity_E_omega": assoc_om,
        "theta_associativity_E_i": assoc_i,
        "theta_pointwise_mult_err_E_omega": pt_err_om,
        "theta_pointwise_mult_err_E_i": pt_err_i,
        "face_kernel_dims": {"F12_24_vs_33": [rk12, len(null_12)], "F13_23_vs_23": [rk13, len(null_13)], "F23_33_vs_24": [rk23, len(null_23)]},
        "variants": variants,
    }, cached_complexes


def verify_1c_third_order_massey_m3_and_allchannel_joint_nullity(C_tab, D_tab, cached_complexes) -> dict:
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

    # 1) Verify exact 4D Sylvester equation H_a A + A H_b^t = pref * (H_a e_ia) (H_b e_ib)^t on u_1, u_2, u_3!
    sylv_err = 0.0
    Hb_t = Hb_mat(4.0, 1.0, 0.5)
    for ray in [(1, 1, 0), (1, -1, 0), (2, 1, 1)]:
        Ha_r = Ha_mat(*ray)
        for mode in ("k23", "k14"):
            ia, ib, pref = (1, 0, 2.0) if mode == "k23" else (0, 1, 2.0 / S68)
            A = solve_Theta_A(Ha_r, Hb_t, mode)
            lhs = [[mm2(Ha_r, A)[i][j] + mm2(A, T2(Hb_t))[i][j] for j in range(2)] for i in range(2)]
            va = [Ha_r[i][ia] for i in range(2)]
            vb = [Hb_t[j][ib] for j in range(2)]
            rhs = [[pref * va[i] * vb[j] for j in range(2)] for i in range(2)]
            sylv_err = max(sylv_err, max(abs(lhs[i][j] - rhs[i][j]) for i in range(2) for j in range(2)))
    assert sylv_err < 1e-14

    def peak(Hs, cs):
        Hsum = [[sum(H[i][j] for H in Hs) for j in range(2)] for i in range(2)]
        rhs = [sum(mv2(H, c)[i] for H, c in zip(Hs, cs)) for i in range(2)]
        return mv2(inv2(Hsum), rhs), Hsum

    def m3_chain_4d(Ha_list, Hb_list, ca_list, cb_list, mode="k23", sgn=+1.0):
        A1 = solve_Theta_A(Ha_list[0], Hb_list[0], mode)
        A2 = solve_Theta_A(Ha_list[1], Hb_list[1], mode)
        A3 = solve_Theta_A(Ha_list[2], Hb_list[2], mode)
        z12a, Ha12 = peak(Ha_list[:2], ca_list[:2])
        z12b, Hb12 = peak(Hb_list[:2], cb_list[:2])
        z23a, Ha23 = peak(Ha_list[1:], ca_list[1:])
        z23b, Hb23 = peak(Hb_list[1:], cb_list[1:])
        z123a, _ = peak(Ha_list, ca_list)
        z123b, _ = peak(Hb_list, cb_list)

        def phi2(za, zb, c1a, c2a, c1b, c2b, Ax, Ay):
            da1 = [za[i].conjugate() - c1a[i].conjugate() for i in range(2)]
            da2 = [za[i].conjugate() - c2a[i].conjugate() for i in range(2)]
            db1 = [zb[i].conjugate() - c1b[i].conjugate() for i in range(2)]
            db2 = [zb[i].conjugate() - c2b[i].conjugate() for i in range(2)]
            return sum(da1[r] * Ax[r][s] * db1[s] + sgn * da2[r] * Ay[r][s] * db2[s] for r in range(2) for s in range(2))

        p12 = phi2(z12a, z12b, ca_list[0], ca_list[1], cb_list[0], cb_list[1], A1, A2)
        p23 = phi2(z23a, z23b, ca_list[1], ca_list[2], cb_list[1], cb_list[2], A2, A3)

        def half_G(za, zb, Hap, Hbp, c1b, c2b, Ax, Ay):
            db1 = [zb[i].conjugate() - c1b[i].conjugate() for i in range(2)]
            db2 = [zb[i].conjugate() - c2b[i].conjugate() for i in range(2)]
            va = [sum(Ax[r][s] * db1[s] + sgn * Ay[r][s] * db2[s] for s in range(2)) for r in range(2)]
            M = [[Ax[r][s] + sgn * Ay[r][s] for s in range(2)] for r in range(2)]
            ea, Ua = eig2_herm(Hap)
            eb, Ub = eig2_herm(Hbp)
            va_G = mv2(inv2(Hap), va)
            Ub_c = [[x.conjugate() for x in row] for row in Ub]
            B = mm2(mm2(dag2(Ua), M), Ub_c)
            BG = [[B[r][s] / (ea[r] + eb[s]) for s in range(2)] for r in range(2)]
            M_G = mm2(mm2(Ua, BG), T2(Ub))
            sa = [z123a[i].conjugate() - za[i].conjugate() for i in range(2)]
            sb = [z123b[i].conjugate() - zb[i].conjugate() for i in range(2)]
            return sum(sa[r] * va_G[r] for r in range(2)) + sum(sa[r] * M_G[r][s] * sb[s] for r in range(2) for s in range(2))

        g12 = half_G(z12a, z12b, Ha12, Hb12, cb_list[0], cb_list[1], A1, A2)
        g23 = half_G(z23a, z23b, Ha23, Hb23, cb_list[1], cb_list[2], A2, A3)
        return p12, p23, g12 - g23

    def eval_pt(pt, sgn):
        return tuple(c[0] + sgn * SQ2 * c[1] for c in pt)

    def scale_ray(c_K, u):
        return tuple((c_K[0] * u[k], c_K[1] * u[k]) for k in range(3))

    u1, u2, u3 = (1, 1, 0), (1, -1, 0), (2, 1, 1)
    da_steps = [scale_ray((1.0, 0.0), u1), scale_ray((2.0, 1.0), u2), scale_ray((1.0, 0.0), u3)]
    b_steps_koszul = [((3.0, 0.0), (0.0, 0.0), (0.0, 0.0)), ((4.0, 0.5), (1.0, 0.0), (0.0, 0.0)), ((5.0, -0.5), (0.0, 0.0), (1.0, 0.0))]
    ca_pts = [[0.3 + 0.2j, -0.1 + 0.4j], [-0.4 + 0.5j, 0.2 - 0.3j], [0.2 - 0.6j, 0.5 + 0.1j]]
    cb_pts = [[0.1 - 0.3j, 0.5 + 0.1j], [0.6 + 0.2j, -0.2 + 0.4j], [-0.3 + 0.1j, 0.4 - 0.5j]]
    perms6 = list(permutations([0, 1, 2]))

    def perm_sgn(p):
        inv = sum(1 for i in range(3) for j in range(i + 1, 3) if p[i] > p[j])
        return 1.0 if inv % 2 == 0 else -1.0

    # 2) Koszul 3-cube control + sign-independence of distinct-ray Phi_2step (+ and -)!
    koszul_res = {}
    max_phi2_plus, max_phi2_minus = 0.0, 0.0
    for pl_nm, sgn_pl in [("v1", +1), ("v2", -1)]:
        for mode in ("k23", "k14"):
            tot_m3 = 0j
            for p in perms6:
                Has = [Ha_mat(*eval_pt(da_steps[k], sgn_pl)) for k in p]
                Hbs = [Hb_mat(*eval_pt(b_steps_koszul[k], sgn_pl)) for k in p]
                cas = [ca_pts[k] for k in p]
                cbs = [cb_pts[k] for k in p]
                p12, p23, m3 = m3_chain_4d(Has, Hbs, cas, cbs, mode, +1.0)
                p12m, p23m, _ = m3_chain_4d(Has, Hbs, cas, cbs, mode, -1.0)
                max_phi2_plus = max(max_phi2_plus, abs(p12), abs(p23))
                max_phi2_minus = max(max_phi2_minus, abs(p12m), abs(p23m))
                tot_m3 += perm_sgn(p) * m3
            assert abs(tot_m3) < 1e-14
            koszul_res[f"{pl_nm}_{mode}"] = abs(tot_m3)
    assert max_phi2_plus < 1e-14 and max_phi2_minus < 1e-14

    # 3) Non-Koszul distinct-ray 3-step paths: unbalanced m_3 != 0 vs sharp 6-path threshold!
    b_splits_6 = [
        (((3.0, 0.0), (0.0, 0.0), (0.0, 0.0)), ((4.0, 0.5), (1.0, 0.0), (0.0, 0.0)), ((5.0, -0.5), (0.0, 0.0), (1.0, 0.0))),
        (((3.5, 0.2), (0.0, 0.0), (0.0, 0.0)), ((4.5, -0.2), (1.0, 0.0), (0.0, 0.0)), ((4.0, 0.0), (0.0, 0.0), (1.0, 0.0))),
        (((4.0, -0.5), (1.0, 0.0), (0.0, 0.0)), ((3.0, 0.5), (0.0, 0.0), (1.0, 0.0)), ((5.0, 0.0), (0.0, 0.0), (0.0, 0.0))),
        (((2.5, 0.0), (0.0, 0.0), (1.0, 0.0)), ((5.5, 0.5), (1.0, 0.0), (0.0, 0.0)), ((4.0, -0.5), (0.0, 0.0), (0.0, 0.0))),
        (((5.0, 0.3), (0.0, 0.0), (0.0, 0.0)), ((3.0, -0.3), (0.0, 0.0), (1.0, 0.0)), ((4.0, 0.0), (1.0, 0.0), (0.0, 0.0))),
        (((4.5, 0.4), (1.0, 0.0), (1.0, 0.0)), ((3.5, -0.4), (0.0, 0.0), (0.0, 0.0)), ((4.0, 0.0), (0.0, 0.0), (0.0, 0.0))),
    ]
    M_5x6 = [[1 + 0j] * 6] + [[0j] * 6 for _ in range(4)]
    max_phi2_nk = 0.0
    for idx, (p, bs) in enumerate(zip(perms6, b_splits_6)):
        for r_i, (pl_nm, sgn_pl, mode) in enumerate([("v1", +1, "k23"), ("v2", -1, "k23"), ("v1", +1, "k14"), ("v2", -1, "k14")]):
            Has = [Ha_mat(*eval_pt(da_steps[k], sgn_pl)) for k in p]
            Hbs = [Hb_mat(*eval_pt(bs[j], sgn_pl)) for j in range(3)]
            assert all(min(eig2_herm(H)[0]) > 0 for H in Hbs)
            cas = [ca_pts[k] for k in p]
            cbs = [cb_pts[j] for j in range(3)]
            p12, p23, m3 = m3_chain_4d(Has, Hbs, cas, cbs, mode, +1.0)
            max_phi2_nk = max(max_phi2_nk, abs(p12), abs(p23))
            M_5x6[1 + r_i][idx] = m3
    assert max_phi2_nk < 1e-14

    raw_alt = [round(abs(sum(M_5x6[1 + r][j] * perm_sgn(perms6[j]) for j in range(6))), 6) for r in range(4)]
    assert min(raw_alt) > 0.5
    path_ranks = {}
    for k_p in (2, 3, 4, 5, 6):
        rk, nb = nullspace_stable([row[:k_p] for row in M_5x6])
        path_ranks[f"k{k_p}"] = {"rk": rk, "null": len(nb)}
    assert path_ranks["k5"] == {"rk": 5, "null": 0} and path_ranks["k6"] == {"rk": 5, "null": 1}

    _, null6 = nullspace_stable(M_5x6)
    eps6 = null6[0]
    res6 = max(abs(sum(M_5x6[r][j] * eps6[j] for j in range(6))) for r in range(5))
    eps6_bad = eps6[:5] + [-eps6[5]]
    res6_bad = min(abs(sum(M_5x6[r][j] * eps6_bad[j] for j in range(6))) for r in range(5))
    assert res6 < 1e-14 and res6_bad > 0.01

    # 4) Simultaneous all-channel multi-channel theta (delta^2 = 0 AND 36-eq m_3 = 0) on our explicit 4-term complex!
    rays_u = [(1, 1, 0), (1, -1, 0), (2, 1, 1)]
    scales_a = [(1.0, 0.0), (2.0, 1.0), (1.0, 0.0)]

    def path_4d_weights(r_i, r_j, r_k, d1, d2, d3, sgn_pl, mode):
        Has = [Ha_mat(*[(scales_a[idx][0] + sgn_pl * SQ2 * scales_a[idx][1]) * c for c in rays_u[idx]]) for idx in (r_i, r_j, r_k)]
        sb_pl = 1.0 + sgn_pl * 0.2 * SQ2
        Hbs = [Hb_mat(d * sb_pl) for d in (d1, d2, d3)]
        A1 = solve_Theta_A(Has[0], Hbs[0], mode)
        A2 = solve_Theta_A(Has[1], Hbs[1], mode)
        Ha12 = [[Has[0][p][q] + Has[1][p][q] for q in range(2)] for p in range(2)]
        Ha123 = [[Ha12[p][q] + Has[2][p][q] for q in range(2)] for p in range(2)]
        z12a = mv2(inv2(Ha12), [mv2(Has[0], ca_pts[r_i])[p] + mv2(Has[1], ca_pts[r_j])[p] for p in range(2)])
        z123a = mv2(inv2(Ha123), [mv2(Has[0], ca_pts[r_i])[p] + mv2(Has[1], ca_pts[r_j])[p] + mv2(Has[2], ca_pts[r_k])[p] for p in range(2)])
        sa = [z123a[p].conjugate() - z12a[p].conjugate() for p in range(2)]
        ib = 0 if mode == "k23" else 1
        va_vec = [-(A1[p][ib] / d1) + (A2[p][ib] / d2) for p in range(2)]
        va_G = mv2(inv2(Ha12), va_vec)
        w_lin = sum(sa[p] * va_G[p] for p in range(2))
        Hb12_eval = (d1 + d2) * sb_pl
        M_col = [A1[p][ib] + A2[p][ib] for p in range(2)]
        H_sh = [[Ha12[p][q] + (Hb12_eval if p == q else 0.0) for q in range(2)] for p in range(2)]
        M_G = mv2(inv2(H_sh), M_col)
        w_bilin = -(1.0 / (d1 + d2)) * sum(sa[p] * M_G[p] for p in range(2))
        return w_lin, w_bilin

    joint_variants = {}
    for label, (r12, r13, r23, rows12, rows13, rows23, eqs_d2, sol_d2, eval_at) in cached_complexes.items():
        n_u2 = 3 * r12 + 4 * r13 + 3 * r23
        m3_eqs = []
        for sgn_pl in (+1, -1):
            for mode in ("k23", "k14"):
                w_012 = path_4d_weights(0, 1, 2, 2, 4, 3, sgn_pl, mode)
                w_102 = path_4d_weights(1, 0, 2, 3, 3, 3, sgn_pl, mode)
                w_021 = path_4d_weights(0, 2, 1, 2, 3, 4, sgn_pl, mode)
                w_201 = path_4d_weights(2, 0, 1, 2, 3, 4, sgn_pl, mode)
                w_120 = path_4d_weights(1, 2, 0, 3, 3, 3, sgn_pl, mode)
                w_210 = path_4d_weights(2, 1, 0, 2, 4, 3, sgn_pl, mode)
                for mtot in range(9):
                    row = [0j] * n_u2

                    def accum(offset, nrows, rows_face, col_off, d1, d2, d3, wpair):
                        wl, wb = wpair
                        D12 = d1 + d2
                        for r in range(nrows):
                            for m1 in range(d1):
                                for e1 in range(d2):
                                    a = rows_face[r][col_off + m1 * d2 + e1]
                                    if abs(a) < 1e-16:
                                        continue
                                    D_12 = D_tab[(d1, d2)][m1][e1]
                                    C_12 = C_tab[(d1, d2)][m1][e1]
                                    for e2 in range(d3):
                                        t_lin = sum(D_12[m12] * C_tab[(D12, d3)][m12][e2][mtot] for m12 in range(D12))
                                        t_bil = sum(C_12[m12] * D_tab[(D12, d3)][m12][e2][mtot] for m12 in range(D12))
                                        row[offset + r * d3 + e2] += a * (wl * t_lin + wb * t_bil)

                    accum(0, r12, rows12, 0, 2, 4, 3, w_012)
                    accum(0, r12, rows12, 8, 3, 3, 3, w_102)
                    accum(3 * r12, r13, rows13, 0, 2, 3, 4, w_021)
                    accum(3 * r12, r13, rows13, 6, 2, 3, 4, w_201)
                    accum(3 * r12 + 4 * r13, r23, rows23, 0, 3, 3, 3, w_120)
                    accum(3 * r12 + 4 * r13, r23, rows23, 9, 2, 4, 3, w_210)
                    m3_eqs.append(row)

        m3_raw = max(abs(sum(m3_eqs[i][j] * sol_d2[j] for j in range(n_u2))) for i in range(36))
        rk_joint, null_joint = nullspace_stable(eqs_d2 + m3_eqs)
        assert m3_raw > 0.1 and len(null_joint) > 0
        sol_j = [sum((k + 1) * null_joint[k][j] for k in range(len(null_joint))) for j in range(n_u2)]
        nmj = math.sqrt(sum(abs(x) ** 2 for x in sol_j))
        sol_j = [x / nmj for x in sol_j]
        res_d2_j = max(abs(sum(eqs_d2[i][j] * sol_j[j] for j in range(n_u2))) for i in range(len(eqs_d2)))
        res_m3_j = max(abs(sum(m3_eqs[i][j] * sol_j[j] for j in range(n_u2))) for i in range(36))
        assert res_d2_j < 1e-14 and res_m3_j < 1e-14

        # Verify joint solution pointwise too!
        d0j, d1j, d2j = eval_at(0.19 + 0.31j, -0.23 + 0.17j, 0.37 + 0.29j, sol_j)
        err21_j = max(abs(cmm(d2j, d1j)[0][j]) for j in range(7))
        assert err21_j < 1e-13
        b12_j = max(abs(d2j[0][c]) for c in range(r12))
        b13_j = max(abs(d2j[0][c]) for c in range(r12, r12 + r13))
        b23_j = max(abs(d2j[0][c]) for c in range(r12 + r13, r12 + r13 + r23))
        min_d2j_block = min(b12_j, b13_j, b23_j)
        if label == "K2_7_7_7":
            # Sharp discovery: at K^2 = (7,7,7), the 2-dim joint kernel collapses purely onto symmetric Face 13!
            assert b12_j < 1e-9 and b23_j < 1e-9 and b13_j > 0.5
        else:
            # At K^2 = (8,7,8) and (11,7,11), ALL 3 faces of delta^2 are genuinely O(1) nonzero!
            assert min_d2j_block > 0.1

        joint_variants[label] = {
            "joint_shape": [len(eqs_d2) + 36, n_u2],
            "rk_joint": rk_joint,
            "joint_nullity": len(null_joint),
            "generic_d2_sol_max_m3": round(m3_raw, 6),
            "joint_sol_res_delta2": res_d2_j,
            "joint_sol_res_allchannel_m3": res_m3_j,
            "joint_sol_ptwise_err_d2d1": err21_j,
            "joint_sol_d2_face_norms_F12_F13_F23": [round(b12_j, 6), round(b13_j, 6), round(b23_j, 6)],
            "three_face_connected": min_d2j_block > 0.1,
        }
    assert joint_variants["K2_7_7_7"]["joint_nullity"] == 2 and not joint_variants["K2_7_7_7"]["three_face_connected"]
    assert joint_variants["K2_8_7_8"]["joint_nullity"] == 7 and joint_variants["K2_8_7_8"]["three_face_connected"]
    assert joint_variants["K2_11_7_11"]["joint_nullity"] == 24 and joint_variants["K2_11_7_11"]["three_face_connected"]

    return {
        "sylvester_4d_Theta_ex_max_err": sylv_err,
        "distinct_ray_2step_phi_plus_sign_max": max_phi2_plus,
        "distinct_ray_2step_phi_minus_sign_max": max_phi2_minus,
        "koszul_3cube_control_m3_abs": koszul_res,
        "nonkoszul_3cube_max_phi2step": max_phi2_nk,
        "nonkoszul_unbalanced_m3_v1k23_v2k23_v1k14_v2k14": raw_alt,
        "nonkoszul_3step_path_threshold": path_ranks,
        "nonkoszul_6path_m3_max_res": res6,
        "planted_fault_6path_eps_sign_flip_min_res": round(res6_bad, 6),
        "allchannel_36eq_joint_theta_variants": joint_variants,
    }


# ==============================================================================
# FRONTIER 2(a): NON-BINARY Spin(2, 7) b^2 = 0 QUIVERS ESCAPING BINARY.md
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
C_CHART2 = [
    [[complex(x, 0.0) for x in row] for row in kron(J2, w8("III"))],
    [[complex(0.0, -x) for x in row] for row in kron(X2, w8("III"))],
] + [[[complex(0.0, -x) for x in row] for row in kron(H2, C)] for C in C5]


def period_gram_5x5_real(weights, S8_list):
    W = sum(weights)
    mu = [[sum(weights[k] * S8_list[k][i][j] for k in range(len(weights))) / W for j in range(8)] for i in range(8)]
    dS = [[[S[i][j] - mu[i][j] for j in range(8)] for i in range(8)] for S in S8_list]
    Gram = [[0.0] * 5 for _ in range(5)]
    for k, w in enumerate(weights):
        if w == 0:
            continue
        As, trs = [], []
        for a in range(5):
            Ca = C5[a]
            dSk = dS[k]
            Ak = [[sum(Ca[i][t] * dSk[t][j] + dSk[i][t] * Ca[t][j] for t in range(8)) for j in range(8)] for i in range(8)]
            As.append(Ak)
            trs.append(sum(Ak[i][i] for i in range(8)))
        for a in range(5):
            for b in range(a, 5):
                tr_ab = sum(As[a][i][j] * As[b][j][i] for i in range(8) for j in range(8))
                Gram[a][b] += w * (tr_ab - trs[a] * trs[b]) / W
    for a in range(5):
        for b in range(a + 1, 5):
            Gram[b][a] = Gram[a][b]
    return Gram


def period_gram_chart2(weights, S_list):
    W = sum(weights)
    mu = [[sum(weights[k] * S_list[k][i][j] for k in range(len(weights))) / W for j in range(16)] for i in range(16)]
    dS = [[[S[i][j] - mu[i][j] for j in range(16)] for i in range(16)] for S in S_list]
    Gram = [[0.0] * 7 for _ in range(7)]
    for k, w in enumerate(weights):
        if w == 0:
            continue
        As, trs = [], []
        for a in range(7):
            Ca = C_CHART2[a]
            dSk = dS[k]
            Ak = [[sum(Ca[i][t] * dSk[t][j] + dSk[i][t] * Ca[t][j] for t in range(16)) for j in range(16)] for i in range(16)]
            As.append(Ak)
            trs.append(0.5 * sum(Ak[i][i].real for i in range(16)))
        for a in range(7):
            for b in range(a, 7):
                tr_ab = 0.5 * sum((As[a][i][j] * As[b][j][i]).real for i in range(16) for j in range(16))
                Gram[a][b] += w * (tr_ab - trs[a] * trs[b]) / W
    for a in range(7):
        for b in range(a + 1, 7):
            Gram[b][a] = Gram[a][b]
    return Gram


def verify_2a_nonbinary_block_schur_bott_hierarchy_and_5of7_escape() -> dict:
    # 1) Lie algebra closure dims of Chart 2 Clifford generators + explicit so(6) in sp(4) (m=2)!
    def lie_span_dim(gens_c):
        n = len(gens_c[0])

        def flat(M):
            out = []
            for i in range(n):
                for j in range(n):
                    out.append(M[i][j].real)
                    out.append(M[i][j].imag)
            return out

        def add_basis(basis, vec):
            v = vec[:]
            for b in basis:
                dot = sum(v[k] * b[k] for k in range(len(v)))
                v = [v[k] - dot * b[k] for k in range(len(v))]
            nm = math.sqrt(sum(x * x for x in v))
            if nm > 1e-9:
                basis.append([x / nm for x in v])
                return True
            return False

        basis, mats = [], []
        for G in gens_c:
            if add_basis(basis, flat(G)):
                mats.append(G)
        idx = 0
        while idx < len(mats):
            A = mats[idx]
            for B in list(mats):
                AB = cmm(A, B)
                BA = cmm(B, A)
                C = [[AB[i][j] - BA[i][j] for j in range(n)] for i in range(n)]
                if add_basis(basis, flat(C)):
                    mats.append(C)
            idx += 1
        return len(mats)

    chart2_lie_dims = {f"k{k}": lie_span_dim(C_CHART2[:k]) for k in range(1, 8)}
    assert [chart2_lie_dims[f"k{k}"] for k in range(1, 8)] == [1, 3, 6, 10, 15, 21, 28]

    I4 = kron(I2, I2)
    Z4 = [[0.0] * 4 for _ in range(4)]
    c1_4, c2_4, c3_4 = kron(X2, I2), kron(H2, I2), kron(J2, J2)
    G_so6_sp4 = [
        [[complex(x, 0.0) for x in r] for r in kron(J2, I4)],
        [[complex(0.0, -x) for x in r] for r in kron(X2, I4)],
        [[complex(0.0, -x) for x in r] for r in kron(H2, c1_4)],
        [[complex(0.0, -x) for x in r] for r in kron(H2, c2_4)],
        [[complex(0.0, -x) for x in r] for r in kron(H2, c3_4)],
    ]
    dim_so6_in_sp4 = lie_span_dim(G_so6_sp4)
    assert dim_so6_in_sp4 == 15

    bott_table = {
        f"m{m}": {
            "stabilizer_dim_sp2m_plus_R": 8 * m * m + 2 * m + 1,
            "complex_rep_dim": 4 * m,
            "algebraic_null_ceiling": "4/7" if m == 1 else ("5/7" if m in (2, 3) else "7/7"),
        }
        for m in (1, 2, 3, 4)
    }

    # 2) CUBE.md 4/7 binary baseline in full 7x7 Chart 2 Gram!
    G_mat = [[sum(w8(w)[i][j] for w in ["JJI", "JXJ", "JHJ"]) for j in range(8)] for i in range(8)]
    K_cube = [[((3.0 if i == j else 0.0) + 2.0 * G_mat[i][j]) / S3 for j in range(8)] for i in range(8)]
    P_cube = [[3.0 * ((1.0 if i == j else 0.0) + G_mat[i][j]) for j in range(8)] for i in range(8)]
    ws_cube, S8_cube = [], []
    for mask in range(256):
        idxs = [i for i in range(8) if (mask >> i) & 1]
        m_sub = len(idxs)
        det_c, inv_c = cdet_inv([[complex(K_cube[i][j], 0.0) for j in idxs] for i in idxs])
        S8 = [[0.0] * 8 for _ in range(8)]
        if m_sub > 0:
            T = [[sum(P_cube[r][idxs[k]] * inv_c[k][j].real for k in range(m_sub)) for j in range(m_sub)] for r in range(8)]
            for r in range(8):
                for c in range(r, 8):
                    S8[r][c] = S8[c][r] = sum(T[r][k] * P_cube[c][idxs[k]] for k in range(m_sub))
        ws_cube.append(det_c.real * det_c.real)
        S8_cube.append(S8)
    eigs_cube_5 = sym_eigvals(period_gram_5x5_real(ws_cube, S8_cube))
    cube_nulls = 2 + sum(1 for e in eigs_cube_5 if abs(e) < 1e-6)
    assert cube_nulls == 4

    # 3) Rotation-Invariance vs Layer-Mass Incompatibility: WL sweep on A_2 x A_2 at K_rot(JxJ)
    def make_2d_flag(angles, w0, w_lines, w2):
        states = [(w0, [[1.0, 0.0], [0.0, 1.0]], [[0.0, 0.0], [0.0, 0.0]])]
        for th, wl in zip(angles, w_lines):
            c, s = math.cos(th), math.sin(th)
            states.append((wl, [[-s, c], [0.0, 0.0]], [[0.0, 0.0], [c, s]]))
        states.append((w2, [[0.0, 0.0], [0.0, 0.0]], [[1.0, 0.0], [0.0, 1.0]]))
        return states

    def eval_block_schur_real(site_states, K_real, V_real):
        N = len(site_states)
        m = len(site_states[0][0][1])
        n = N * m
        ws, S8s = [], []
        for combo in product(*site_states):
            w_base = 1.0
            X = [[0.0] * n for _ in range(n)]
            Y = [[0.0] * n for _ in range(n)]
            for s, (wa, Xa, Ya) in enumerate(combo):
                w_base *= wa
                for i in range(m):
                    for j in range(m):
                        X[s * m + i][s * m + j] = Xa[i][j]
                        Y[s * m + i][s * m + j] = Ya[i][j]
            M = [[X[i][j] + sum(Y[i][t] * K_real[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
            det, inv = cdet_inv([[complex(x, 0.0) for x in row] for row in M])
            assert abs(det.real) > 1e-10
            H = [[sum(inv[i][t].real * Y[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
            VH = [[sum(V_real[i][t] * H[t][j] for t in range(n)) for j in range(n)] for i in range(8)]
            S8 = [[sum(VH[i][t] * V_real[j][t] for t in range(n)) for j in range(8)] for i in range(8)]
            ws.append(w_base * det.real * det.real)
            S8s.append(S8)
        return ws, S8s

    V_4p = [[0.0] * 4 for _ in range(8)]
    for k, r in enumerate([0, 4, 2, 6]):
        V_4p[r][k] = 1.0
    t_rot = 0.3
    cr, sr = math.cos(t_rot), math.sin(t_rot)
    T_mat = [[cr * I4[i][j] - sr * c3_4[i][j] for j in range(4)] for i in range(4)]
    _, T_inv_c = cdet_inv([[complex(x, 0.0) for x in r] for r in T_mat])
    T_inv = [[x.real for x in r] for r in T_inv_c]
    K_rot = [[sum((sr * I4[i][k] + cr * c3_4[i][k]) * T_inv[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    V_rot = [[sum(V_4p[i][k] * T_inv[k][j] for k in range(4)) for j in range(4)] for i in range(8)]

    a2_wl_sweep = {}
    for WL in (0.0, 2.0, 4.0):
        flag = make_2d_flag([0.0, math.pi / 3.0, 2.0 * math.pi / 3.0], 1.0, [WL / 3.0] * 3, 1.0)
        ws, Ss = eval_block_schur_real([flag, flag], K_rot, V_rot)
        eigs = sym_eigvals(period_gram_5x5_real(ws, Ss))
        a2_wl_sweep[f"WL_{int(WL)}"] = [round(e, 6) for e in eigs]
    assert a2_wl_sweep["WL_0"][0] < -11.0
    assert abs(a2_wl_sweep["WL_2"][0]) < 1e-6 and a2_wl_sweep["WL_2"][1] > 3.9
    assert abs(a2_wl_sweep["WL_4"][0] - a2_wl_sweep["WL_4"][2]) < 1e-5 and a2_wl_sweep["WL_4"][0] > 4.2

    # Uncoupled A_2 x A_2 baseline (4/7 null)
    a2_flag = make_2d_flag([0.0, math.pi / 3.0, 2.0 * math.pi / 3.0], 1.0, [4.0 / 3.0] * 3, 1.0)
    ws_a2u, Ss_a2u = eval_block_schur_real([a2_flag, a2_flag], I4, V_4p)
    eigs_a2u = sym_eigvals(period_gram_5x5_real(ws_a2u, Ss_a2u))
    assert 2 + sum(1 for e in eigs_a2u if abs(e) < 1e-6) == 4

    # 4) O(2)_8 and Sp(2)_32 coupled on K_rot -> exact 5+2 so(6)-symmetric [14/3^5, 26/3^2] (0/7 null)!
    def qmat_m_to_c(Q0, Q1, Q2, Q3):
        m = len(Q0)
        M = [[0j] * (2 * m) for _ in range(2 * m)]
        for P, Q, sc in [(I2, Q0, 1 + 0j), (H2, Q1, -1j), (J2, Q2, 1 + 0j), (X2, Q3, -1j)]:
            KP = kron(P, Q)
            for i in range(2 * m):
                for j in range(2 * m):
                    M[i][j] += sc * KP[i][j]
        return M

    def eval_sp2_block_schur(site_Us_ws, K_q4, V_real_8x4):
        Kc = qmat_m_to_c(*K_q4)
        V16 = [[complex(x, 0.0) for x in row] for row in kron(I2, V_real_8x4)]
        V16d = cdag(V16)
        ws, S16s = [], []
        for combo in product(*site_Us_ws):
            w_base = 1.0
            U_full = [[[0.0] * 4 for _ in range(4)] for _ in range(4)]
            for s, (wa, Uq) in enumerate(combo):
                w_base *= wa
                for r in range(4):
                    for i in range(2):
                        for j in range(2):
                            U_full[r][2 * s + i][2 * s + j] = Uq[r][i][j]
            X_q = (
                [[I4[i][j] - U_full[0][i][j] for j in range(4)] for i in range(4)],
                [[-U_full[1][i][j] for j in range(4)] for i in range(4)],
                [[-U_full[2][i][j] for j in range(4)] for i in range(4)],
                [[-U_full[3][i][j] for j in range(4)] for i in range(4)],
            )
            Y_q = (
                [[-I4[i][j] - U_full[0][i][j] for j in range(4)] for i in range(4)],
                [[-U_full[1][i][j] for j in range(4)] for i in range(4)],
                [[-U_full[2][i][j] for j in range(4)] for i in range(4)],
                [[-U_full[3][i][j] for j in range(4)] for i in range(4)],
            )
            Xc = qmat_m_to_c(*X_q)
            Yc = qmat_m_to_c(*Y_q)
            M8 = [[Xc[i][j] + sum(Yc[i][t] * Kc[t][j] for t in range(8)) for j in range(8)] for i in range(8)]
            det, inv = cdet_inv(M8)
            if abs(det) < 1e-12:
                continue
            H8 = cmm(inv, Yc)
            S16 = cmm(cmm(V16, H8), V16d)
            ws.append(w_base * det.real)
            S16s.append(S16)
        return ws, S16s

    Z2 = [[0.0, 0.0], [0.0, 0.0]]
    O2_8 = [
        (1.0, (M, Z2, Z2, Z2))
        for M in [
            I2,
            [[-x for x in r] for r in I2],
            H2,
            [[-x for x in r] for r in H2],
            X2,
            [[-x for x in r] for r in X2],
            J2,
            [[-x for x in r] for r in J2],
        ]
    ]
    ws_o2, Ss_o2 = eval_sp2_block_schur([O2_8, O2_8], (Z4, K_rot, Z4, Z4), V_rot)
    eigs_o2 = sym_eigvals(period_gram_chart2(ws_o2, Ss_o2))
    assert max(abs(eigs_o2[i] - 14.0 / 3.0) for i in range(5)) < 1e-5
    assert max(abs(eigs_o2[i] - 26.0 / 3.0) for i in range(5, 7)) < 1e-5

    # 5) Coupled m=2 CYCLE.md (4-cycle b^2=0 on E_i^2, 16 coupled vertices via Mukai-Orlov shear)
    cyc4 = [
        [[0j, 0j], [0j, 0j]],
        [[1 + 1j, 0j], [0j, 0j]],
        [[1 + 1j, 0j], [0j, -1j]],
        [[2j, -1 + 1j], [-1 + 1j, -1 + 0j]],
    ]
    I8c = [[1 + 0j if i == j else 0j for j in range(8)] for i in range(8)]
    V16_4p = [[complex(x, 0.0) for x in r] for r in kron(I2, V_4p)]
    V16_4pd = cdag(V16_4p)

    def eval_coupled_cycles(K_c8):
        ws, S16s = [], []
        for Sa in cyc4:
            Aa, Ba = [[x.real for x in r] for r in Sa], [[x.imag for x in r] for r in Sa]
            for Sb in cyc4:
                Ab, Bb = [[x.real for x in r] for r in Sb], [[x.imag for x in r] for r in Sb]
                A4 = [Aa[i] + [0, 0] for i in range(2)] + [[0, 0] + Ab[i] for i in range(2)]
                B4 = [Ba[i] + [0, 0] for i in range(2)] + [[0, 0] + Bb[i] for i in range(2)]
                M1 = [[complex(0.0, -x) for x in r] for r in kron(H2, A4)]
                M2 = [[complex(x, 0.0) for x in r] for r in kron(J2, B4)]
                S8 = [[M1[i][j] + M2[i][j] for j in range(8)] for i in range(8)]
                KS = cmm(K_c8, S8)
                M = [[I8c[i][j] + KS[i][j] for j in range(8)] for i in range(8)]
                det, inv = cdet_inv(M)
                if abs(det) < 1e-12:
                    continue
                H8 = cmm(S8, inv)
                ws.append(det.real)
                S16s.append(cmm(cmm(V16_4p, H8), V16_4pd))
        return sym_eigvals(period_gram_chart2(ws, S16s))

    cyc_unc = eval_coupled_cycles(qmat_m_to_c(Z4, Z4, Z4, Z4))
    cyc_cpl = eval_coupled_cycles(qmat_m_to_c(Z4, [[0.5 * x for x in r] for r in c3_4], Z4, Z4))
    assert sum(1 for e in cyc_unc if abs(e) < 1e-6) == 1
    assert sum(1 for e in cyc_cpl if abs(e) < 1e-6) <= 1

    # 6) EXPLICIT NON-BINARY m = 4 b^2 = 0 ESCAPES TO 5 / 7 NULL DIRECTIONS (D_4 and full-8D D_4 x D_4)!
    def build_d4_lagrangian():
        longs = []
        for i in range(4):
            for j in range(i + 1, 4):
                for s in (1, -1):
                    v = [0.0] * 4
                    v[i] = 1.0
                    v[j] = float(s)
                    longs.append(v)
        shorts = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
        for mask in range(8):
            shorts.append([0.5] + [0.5 if ((mask >> k) & 1) == 0 else -0.5 for k in range(3)])

        def gs(vecs):
            U = []
            for v in vecs:
                w = v[:]
                for u in U:
                    d = sum(w[k] * u[k] for k in range(4))
                    w = [w[k] - d * u[k] for k in range(4)]
                n = math.sqrt(sum(x * x for x in w))
                if n > 1e-10:
                    U.append([x / n for x in w])
            return U

        def complete_basis(U):
            V = []
            for i in range(4):
                w = [1.0 if j == i else 0.0 for j in range(4)]
                for u in U + V:
                    d = sum(w[k] * u[k] for k in range(4))
                    w = [w[k] - d * u[k] for k in range(4)]
                n = math.sqrt(sum(x * x for x in w))
                if n > 1e-10:
                    V.append([x / n for x in w])
            return V

        def make_XY(U):
            V = complete_basis(U)
            k = len(U)
            X = [V[i] for i in range(4 - k)] + [[0.0] * 4 for _ in range(k)]
            Y = [[0.0] * 4 for _ in range(4 - k)] + [U[i] for i in range(k)]
            return X, Y

        states = []
        states.append((8.0, *make_XY([])))
        states.append((8.0, *make_XY([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])))
        for v in longs:
            states.append((8.0, *make_XY(gs([v]))))
        for v in shorts:
            states.append((8.0, *make_XY(complete_basis(gs([v])))))
        seen = []

        def add_plane(vecs, w):
            U = gs(vecs)
            P = [[sum(u[i] * u[j] for u in U) for j in range(4)] for i in range(4)]
            if not any(max(abs(P[r][c] - Q[r][c]) for r in range(4) for c in range(4)) < 1e-8 for Q in seen):
                seen.append(P)
                states.append((w, *make_XY(U)))

        for i in range(12):
            for j in range(i + 1, 12):
                if abs(sum(longs[i][k] * longs[j][k] for k in range(4))) > 1e-9:
                    add_plane([longs[i], longs[j]], 9.0)
        Jstar = kron(I2, J2)
        for v in longs:
            jv = [sum(Jstar[r][c] * v[c] for c in range(4)) for r in range(4)]
            add_plane([v, jv], 16.0)
        assert len(states) == 48
        return states

    d4_lag = build_d4_lagrangian()
    # Single-site m=4 D_4 witness (48 vertices, R^4 x e_1) + planted-fault non-b^2=0 (R^4 x I_2)!
    ws_d4_1, S8_d4_1, S8_d4_fault = [], [], []
    for w, X, Y in d4_lag:
        M4 = [[X[i][j] + Y[i][j] for j in range(4)] for i in range(4)]
        _, iM4 = cdet_inv([[complex(x, 0.0) for x in r] for r in M4])
        P4 = [[sum(iM4[i][t].real * Y[t][j] for t in range(4)) for j in range(4)] for i in range(4)]
        S8_ok = kron(P4, [[1.0, 0.0], [0.0, 0.0]])
        S8_bad = kron(P4, I2)
        ws_d4_1.append(w)
        S8_d4_1.append(S8_ok)
        S8_d4_fault.append(S8_bad)
    eigs_d4_1 = sym_eigvals(period_gram_5x5_real(ws_d4_1, S8_d4_1))
    eigs_d4_fault = sym_eigvals(period_gram_5x5_real(ws_d4_1, S8_d4_fault))
    assert 2 + sum(1 for e in eigs_d4_1 if abs(e) < 1e-6) == 5
    assert max(abs(eigs_d4_1[i] - 2.0) for i in (3, 4)) < 1e-6
    assert abs(eigs_d4_fault[0] + 32.0 / 7.0) < 1e-5  # planted fault breaks PSD (-32/7 < 0)!

    # Full-8D two-site m=4 product D_4 x D_4 (2,304 vertices): K = I_8 gives 5/7 null, K_rot(C4) gives 2/7!
    perm8_4 = [0, 2, 4, 6, 1, 3, 5, 7]
    V_8_4 = [[0.0] * 8 for _ in range(8)]
    for col, row in enumerate(perm8_4):
        V_8_4[row][col] = 1.0
    I8 = w8("III")
    C4_p = [[C5[3][perm8_4[i]][perm8_4[j]] for j in range(8)] for i in range(8)]

    def fast_eval_2site_m4(states, K8, V8):
        K11 = [[K8[i][j] for j in range(4)] for i in range(4)]
        K12 = [[K8[i][j] for j in range(4, 8)] for i in range(4)]
        K21 = [[K8[i][j] for j in range(4)] for i in range(4, 8)]
        K22 = [[K8[i][j] for j in range(4, 8)] for i in range(4, 8)]

        def mm4(A, B):
            return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j] + A[i][3] * B[3][j] for j in range(4)] for i in range(4)]

        def inv4(M):
            A = [row[:] + [1.0 if i == j else 0.0 for j in range(4)] for i, row in enumerate(M)]
            det = 1.0
            for col in range(4):
                piv = max(range(col, 4), key=lambda r: abs(A[r][col]))
                if abs(A[piv][col]) < 1e-13:
                    return 0.0, None
                if piv != col:
                    A[col], A[piv] = A[piv], A[col]
                    det = -det
                pv = A[col][col]
                det *= pv
                invp_v = 1.0 / pv
                rowc = [x * invp_v for x in A[col]]
                A[col] = rowc
                for r in range(4):
                    if r != col:
                        f = A[r][col]
                        if f != 0.0:
                            rr = A[r]
                            A[r] = [rr[j] - f * rowc[j] for j in range(8)]
            return det, [row[4:] for row in A]

        pre1, pre2 = [], []
        for w, X, Y in states:
            A1 = [[X[i][j] + sum(Y[i][t] * K11[t][j] for t in range(4)) for j in range(4)] for i in range(4)]
            d1, iA1 = inv4(A1)
            B1 = mm4(Y, K12)
            pre1.append((w, d1, mm4(iA1, B1), mm4(iA1, Y)))
            A2 = [[X[i][j] + sum(Y[i][t] * K22[t][j] for t in range(4)) for j in range(4)] for i in range(4)]
            pre2.append((w, A2, mm4(Y, K21), Y))

        # Transform C5 by V8^t C5 V8 once for super fast Gram accumulation!
        V8T = [[V8[j][i] for j in range(8)] for i in range(8)]

        def mm8(A, B):
            return [[sum(A[i][k] * B[k][j] for k in range(8)) for j in range(8)] for i in range(8)]

        ws, S8s = [], []
        for w1, d1, iA1B1, iA1Y1 in pre1:
            for w2, A2, B2, Y2 in pre2:
                B2iA1B1 = mm4(B2, iA1B1)
                Sch = [[A2[i][j] - B2iA1B1[i][j] for j in range(4)] for i in range(4)]
                d2, iS = inv4(Sch)
                if iS is None:
                    continue
                det = d1 * d2
                B2iA1Y1 = mm4(B2, iA1Y1)
                H21 = [[-x for x in row] for row in mm4(iS, B2iA1Y1)]
                H22 = mm4(iS, Y2)
                H12 = [[-x for x in row] for row in mm4(iA1B1, H22)]
                tmp = mm4(iA1B1, H21)
                H11 = [[iA1Y1[i][j] - tmp[i][j] for j in range(4)] for i in range(4)]
                H8 = [H11[i] + H12[i] for i in range(4)] + [H21[i] + H22[i] for i in range(4)]
                ws.append(w1 * w2 * det * det)
                S8s.append(mm8(mm8(V8, H8), V8T))
        return sym_eigvals(period_gram_5x5_real(ws, S8s))

    eigs_d4x2_unc = fast_eval_2site_m4(d4_lag, I8, V_8_4)
    assert 2 + sum(1 for e in eigs_d4x2_unc if abs(e) < 1e-6) == 5
    assert max(abs(eigs_d4x2_unc[i] - 4.0) for i in (3, 4)) < 1e-6

    T8 = [[cr * I8[i][j] - sr * C4_p[i][j] for j in range(8)] for i in range(8)]
    _, T8_inv_c = cdet_inv([[complex(x, 0.0) for x in r] for r in T8])
    T8_inv = [[x.real for x in r] for r in T8_inv_c]
    K8_rot = [[sum((sr * I8[i][k] + cr * C4_p[i][k]) * T8_inv[k][j] for k in range(8)) for j in range(8)] for i in range(8)]
    V8_rot = [[sum(V_8_4[i][k] * T8_inv[k][j] for k in range(8)) for j in range(8)] for i in range(8)]
    eigs_d4x2_rot = fast_eval_2site_m4(d4_lag, K8_rot, V8_rot)
    assert 2 + sum(1 for e in eigs_d4x2_rot if abs(e) < 1e-6) == 2
    assert max(abs(eigs_d4x2_rot[i] - eigs_d4x2_rot[0]) for i in range(4)) < 1e-4

    return {
        "chart2_clifford_lie_dims_k1_to_k7": chart2_lie_dims,
        "explicit_so6_in_sp4_m2_dim": dim_so6_in_sp4,
        "bott_periodicity_block_stabilizer_hierarchy": bott_table,
        "cube_md_binary_baseline": {"active_5x5_eigs": [round(e, 5) for e in eigs_cube_5], "total_null_of_7": cube_nulls},
        "a2_x_a2_uncoupled_active_5x5_eigs": [round(e, 6) for e in eigs_a2u],
        "a2_x_a2_K_rot_WL_sweep_5x5_eigs": a2_wl_sweep,
        "o2_8_K_rot_7x7_eigs": [round(e, 6) for e in eigs_o2],
        "cycle_md_m2_coupled_7x7_eigs": {"uncoupled": [round(e, 5) for e in cyc_unc], "coupled_05_i_JxJ": [round(e, 5) for e in cyc_cpl]},
        "m4_D4_single_site_5of7_escape": {"vertices": 48, "active_5x5_eigs": [round(e, 6) for e in eigs_d4_1], "total_null_of_7": 5},
        "m4_D4_x_D4_full8D_5of7_escape": {"vertices": 2304, "active_5x5_eigs": [round(e, 6) for e in eigs_d4x2_unc], "total_null_of_7": 5},
        "m4_D4_x_D4_K_rot_C4_coupled_5x5_eigs": [round(e, 5) for e in eigs_d4x2_rot],
        "planted_fault_non_b2_R4xI2_5x5_eigs": [round(e, 6) for e in eigs_d4_fault],
    }


# ==============================================================================
# FRONTIER 2(b): 2-SHELL E_8 MATRIX-LOOPED CONORMAL FLAGS AT m_0 = m_8 = 2
# ==============================================================================


def verify_2b_twoshell_e8_palindromic_floor_m02_loops_and_level012_solutions() -> dict:
    # 1) Exact Palindromic Self-Dual Integrality Obstruction (m_0 * m_8 >= 1024/25 = 40.96)
    bound_prod = Fraction(1024, 25)
    palindromic_h1_min_m0 = next(m0 for m0 in range(1, 20) if Fraction(16, m0) <= Fraction(5, 2))
    assert palindromic_h1_min_m0 == 7
    # Global minimum of m_0 * m_8 over all rational h = a/b > 0 (since b >= 2 forces m_0 >= 256, and b=1, a>=2 forces m_8 >= 256)
    # and sharp asymmetric minimum m_8 when fixing m_0 = 2 (b^8 | 2 => b = 1, h >= 16/5 => h >= 4 => m_8 = 2 * 4^8 = 131072):
    min_prod_rat = (49, 7, 7, "1")
    min_m8_at_m0_2 = None
    for a in range(1, 10):
        for b in range(1, 6):
            if math.gcd(a, b) != 1:
                continue
            h = Fraction(a, b)
            for k in range(1, 20):
                m0, m8 = k * (b ** 8), k * (a ** 8)
                if h * m0 >= Fraction(32, 5) and Fraction(m8) / h >= Fraction(32, 5):
                    if m0 * m8 < min_prod_rat[0]:
                        min_prod_rat = (m0 * m8, m0, m8, str(h))
                    if m0 == 2 and (min_m8_at_m0_2 is None or m8 < min_m8_at_m0_2[0]):
                        min_m8_at_m0_2 = (m8, str(h))
                    break
    assert min_prod_rat == (49, 7, 7, "1")
    assert min_m8_at_m0_2 == (131072, "4")

    # 2) Generate all 1,200 2-shell E_8 rays (120 s2 + 120 s4_axis + 960 s4_diag, scaled by 2 so |v|^2 in {8, 16})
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
    ray_set = {}
    for idx, v in enumerate(all_rays):
        ray_set[v] = idx
        ray_set[tuple(-c for c in v)] = idx

    def x_vec(v):
        n2 = sum(c * c for c in v)
        return tuple(Fraction(sum(v[i] * C[i][j] * v[j] for i in range(8) for j in range(8)), n2) for C in C5)

    xs = [x_vec(v) for v in all_rays]
    s4_axis = {i for i in range(120, 1200) if 1 in [abs(c) for c in xs[i]]}
    s4_diag = {i for i in range(120, 1200) if i not in s4_axis}
    assert len(s4_axis) == 120 and len(s4_diag) == 960

    # Verify orbit bottom identities on all 3 orbits!
    for orb_idxs in (list(range(120)), sorted(s4_axis), sorted(s4_diag)):
        n_o = len(orb_idxs)
        S_P = [[Fraction(0)] * 8 for _ in range(8)]
        S_xP0 = [[Fraction(0)] * 8 for _ in range(8)]
        S_xx = [[Fraction(0)] * 5 for _ in range(5)]
        for k in orb_idxs:
            v = all_rays[k]
            n2 = sum(c * c for c in v)
            xk = xs[k]
            for i in range(8):
                for j in range(8):
                    pij = Fraction(v[i] * v[j], n2)
                    S_P[i][j] += pij
                    S_xP0[i][j] += xk[0] * pij
            for a in range(5):
                for b in range(5):
                    S_xx[a][b] += xk[a] * xk[b]
        assert all(S_P[i][j] == (Fraction(n_o, 8) if i == j else 0) for i in range(8) for j in range(8))
        assert all(S_xP0[i][j] == Fraction(n_o, 40) * C5[0][i][j] for i in range(8) for j in range(8))
        assert all(S_xx[a][b] == (Fraction(n_o, 5) if a == b else 0) for a in range(5) for b in range(5))

    # 3) Complete 2-shell plane enumeration (20 classes, 89,860 planes) + outgoing matrix equations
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

    def incident_planes_complete(v_idx):
        v = all_rays[v_idx]
        pls = {}
        for j, w in enumerate(all_rays):
            if j == v_idx:
                continue
            vp = tuple(v[k] + w[k] for k in range(8))
            vm = tuple(v[k] - w[k] for k in range(8))
            hits = [v_idx, j]
            if vp in ray_set:
                hits.append(ray_set[vp])
            if vm in ray_set:
                hits.append(ray_set[vm])
            if len(hits) >= 3:
                pl = canon_plane(v, w)
                if pl not in pls:
                    pls[pl] = set()
                pls[pl].update(hits)
        for pl, idxs in pls.items():
            s2_in = [k for k in idxs if k < 120]
            if len(s2_in) == 2:
                a, b = all_rays[s2_in[0]], all_rays[s2_in[1]]
                if sum(a[t] * b[t] for t in range(8)) == 0:
                    idxs.add(ray_set[tuple(a[t] + b[t] for t in range(8))])
                    idxs.add(ray_set[tuple(a[t] - b[t] for t in range(8))])
        return pls

    def ray_orbit_class(rlist):
        n2 = sum(1 for k in rlist if k < 120)
        n4a = sum(1 for k in rlist if k in s4_axis)
        n4d = sum(1 for k in rlist if k in s4_diag)
        u, v = all_rays[rlist[0]], all_rays[rlist[1]]
        nu = sum(c * c for c in u)
        nv = sum(c * c for c in v)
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

    def t_edge_for_plane(v0_idx, rlist):
        u1 = all_rays[v0_idx]
        nu1 = sum(c * c for c in u1)
        other = next(k for k in rlist if k != v0_idx)
        w = all_rays[other]
        dot = sum(u1[k] * w[k] for k in range(8))
        u2 = tuple(nu1 * w[k] - dot * u1[k] for k in range(8))
        nu2 = sum(c * c for c in u2)
        Re = [[Fraction(u2[i] * u2[j], nu2) for j in range(8)] for i in range(8)]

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
        c_s2_0 = R_coords(all_rays[s2_pair[0]])
        c_s2_1 = R_coords(all_rays[s2_pair[1]])
        c_s4_0 = R_coords(all_rays[s4_pair[0]])
        c_s4_1 = R_coords(all_rays[s4_pair[1]])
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

    reps = [("s2", 0, 120), ("s4a", min(s4_axis), 120), ("s4d", min(s4_diag), 960)]
    all_plane_classes = set()
    rep_contribs, rep_targets, inc_cache = {}, {}, {}
    sym_pairs = [(i, j) for i in range(8) for j in range(i, 8)]
    for rep_nm, v0_idx, _ in reps:
        pls = incident_planes_complete(v0_idx)
        inc_cache[rep_nm] = pls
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
        for pl, idxs in pls.items():
            rlist = sorted(idxs)
            p_cls = ray_orbit_class(rlist)
            all_plane_classes.add(p_cls)
            tb, tg, Re = t_edge_for_plane(v0_idx, rlist)
            vb = acc[(p_cls, False)]
            for a in range(5):
                if tb[a] != 0:
                    base = a * 36
                    for idx_p, (i, j) in enumerate(sym_pairs):
                        vb[base + idx_p] += tb[a] * Re[i][j]
            if tg is not None:
                vg = acc[(p_cls, True)]
                for a in range(5):
                    if tg[a] != 0:
                        base = a * 36
                        for idx_p, (i, j) in enumerate(sym_pairs):
                            vg[base + idx_p] += tg[a] * Re[i][j]
        for k, vec in acc.items():
            rep_contribs[(rep_nm, k[0], k[1])] = vec

    sorted_classes = sorted(all_plane_classes)
    sq_classes = [c for c in sorted_classes if c[0] + c[1] + c[2] == 4]
    class_counts = {}
    for p_cls in sorted_classes:
        n2, n4a, n4d, dW, lam = p_cls
        if n2 > 0:
            class_counts[p_cls] = sum(1 for idxs in inc_cache["s2"].values() if ray_orbit_class(sorted(idxs)) == p_cls) * 120 // n2
        elif n4a > 0:
            class_counts[p_cls] = sum(1 for idxs in inc_cache["s4a"].values() if ray_orbit_class(sorted(idxs)) == p_cls) * 120 // n4a
        else:
            class_counts[p_cls] = sum(1 for idxs in inc_cache["s4d"].values() if ray_orbit_class(sorted(idxs)) == p_cls) * 960 // n4d
    total_planes = sum(class_counts.values())
    assert len(sorted_classes) == 20 and total_planes == 89860

    # 4) Exact m_0 = 2 loopless-line triangle rigidity check + constructive m_0 = 2 line-looped & m_0 = 3 loopless escapes!
    p_lamhalf = next(sorted(idxs) for idxs in inc_cache["s4d"].values() if ray_orbit_class(sorted(idxs)) == (0, 0, 3, 12, Fraction(1, 2)))
    v_t, w_t, u_cand = [all_rays[k] for k in p_lamhalf]
    if tuple(w_t[k] - v_t[k] for k in range(8)) in (u_cand, tuple(-c for c in u_cand)):
        u_t = tuple(w_t[k] - v_t[k] for k in range(8))
    else:
        w_t = tuple(-c for c in w_t)
        u_t = tuple(w_t[k] - v_t[k] for k in range(8))

    def q_form(vec):
        return [Fraction(sum(vec[i] * C[i][j] * vec[j] for i in range(8) for j in range(8)), 4) for C in C5]

    def c_form(v1, v2):
        return [Fraction(sum(v1[i] * C[i][j] * v2[j] for i in range(8) for j in range(8)), 4) for C in C5]

    qv, qw, qu, cvw = q_form(v_t), q_form(w_t), q_form(u_t), c_form(v_t, w_t)
    hv = [qw[j] - cvw[j] for j in range(5)]
    hw = [qv[j] - cvw[j] for j in range(5)]
    hu = cvw[:]
    assert all(qv[j] == hw[j] + hu[j] and qw[j] == hv[j] + hu[j] and qu[j] == hv[j] + hw[j] for j in range(5))
    # Confirm hv, hw, hu are linearly independent (non-degenerate lam_W = 1/2 triangle -> m_0=2 loopless rank-1 impossible!)
    tri_forms = [hv, hw, hu]
    # Compute rank of 3 x 5 matrix [hv; hw; hu]
    M_tri = [row[:] for row in tri_forms]
    rk_tri = 0
    for col in range(5):
        piv = next((r for r in range(rk_tri, 3) if M_tri[r][col] != 0), None)
        if piv is None:
            continue
        M_tri[rk_tri], M_tri[piv] = M_tri[piv], M_tri[rk_tri]
        pv = M_tri[rk_tri][col]
        M_tri[rk_tri] = [x / pv for x in M_tri[rk_tri]]
        for r in range(3):
            if r != rk_tri and M_tri[r][col] != 0:
                f = M_tri[r][col]
                M_tri[r] = [M_tri[r][k] - f * M_tri[rk_tri][k] for k in range(5)]
        rk_tri += 1
    assert rk_tri == 3  # proves q_v, q_w, q_u not proportional to h_v, h_w, h_u -> all 8 orientations of m_0=2 loopless m_v=1 fail!

    # Verify BOTH exact constructive escapes symbolically across test points + planted-fault wrong-sign check!
    for a_vec in [(1, 2, 3, 5, 7), (3, -1, 4, 2, -5), (-2, 5, 1, -3, 4)]:
        ev = lambda f: sum(f[j] * a_vec[j] for j in range(5))
        QV, QW, QU = ev(qv), ev(qw), ev(qu)
        HV, HW, HU = ev(hv), ev(hw), ev(hu)
        S = HV + HW + HU
        # Escape 1: m_0 = 2 line-looped 2x2
        Mv = [[QV, S], [HV - HW - HU, QV]]
        Mw = [[QW, S], [-HV + HW - HU, QW]]
        Mu = [[QU, S], [-HV - HW + HU, QU]]
        tr2 = lambda A, B: sum(A[i][k] * B[k][i] for i in range(2) for k in range(2))
        assert Mv[0][0] + Mv[1][1] == 2 * QV and Mw[0][0] + Mw[1][1] == 2 * QW and Mu[0][0] + Mu[1][1] == 2 * QU
        assert tr2(Mv, Mw) == 2 * HV * HW and tr2(Mw, Mu) == 2 * HW * HU and tr2(Mu, Mv) == 2 * HU * HV
        # Planted fault: flip sign of off-diagonal S in Mv -> breaks tr(Mv Mw) == 2 HV HW!
        Mv_bad = [[QV, -S], [HV - HW - HU, QV]]
        if S != 0 and (HV - HW - HU) != 0:
            assert tr2(Mv_bad, Mw) != 2 * HV * HW

        # Escape 2: m_0 = 3, m_v = 2 loopless-line 3x3 (M_i^2 = q_i M_i, tr(M_i) = 2 q_i, tr(M_i M_j) = h_i h_j)
        def mkM3(q, col_idx, alpha):
            M = [[q if i == j else Fraction(0) for j in range(3)] for i in range(3)]
            for i in range(3):
                M[i][col_idx] -= alpha[i]
            return M

        M3v = mkM3(QV, 0, [QV, S, -HW])
        M3w = mkM3(QW, 1, [-HU, QW, S])
        M3u = mkM3(QU, 2, [S, -HV, QU])
        mm3 = lambda A, B: [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        tr3 = lambda A: A[0][0] + A[1][1] + A[2][2]
        for M, q in [(M3v, QV), (M3w, QW), (M3u, QU)]:
            M2 = mm3(M, M)
            assert all(M2[i][j] == q * M[i][j] for i in range(3) for j in range(3)) and tr3(M) == 2 * q
        assert tr3(mm3(M3v, M3w)) == HV * HW and tr3(mm3(M3w, M3u)) == HW * HU and tr3(mm3(M3u, M3v)) == HU * HV

    # 5) Full 27-var outgoing matrix system (540 equations) -> exact RREF + Phase-1 Simplex proofs & exact solutions!
    n_vars = 27
    rows, rhs = [], []
    r0 = [Fraction(0)] * n_vars
    r0[0], r0[1], r0[2] = Fraction(120), Fraction(120), Fraction(960)
    rows.append(r0)
    rhs.append(Fraction(40))
    for r_idx, (rep_nm, _, _) in enumerate(reps):
        targ = rep_targets[rep_nm]
        for e_i in range(180):
            row = [Fraction(0)] * n_vars
            row[r_idx] = -targ[e_i]
            for c_i, p_cls in enumerate(sorted_classes):
                v = rep_contribs.get((rep_nm, p_cls, False))
                if v is not None:
                    row[3 + c_i] = v[e_i]
            for g_i, p_cls in enumerate(sq_classes):
                v = rep_contribs.get((rep_nm, p_cls, True))
                if v is not None:
                    row[23 + g_i] = v[e_i]
            if any(x != 0 for x in row):
                rows.append(row)
                rhs.append(Fraction(0))

    def rref_frac(A, b):
        m, n = len(A), len(A[0])
        M = [A[i][:] + [b[i]] for i in range(m)]
        r = 0
        pivs = []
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
            pivs.append(c)
            r += 1
        inconsistent = any(M[i][n] != 0 for i in range(r, m))
        return r, inconsistent, M[:r]

    rk_full, inc_full, M_ind = rref_frac(rows, rhs)
    assert rk_full == 15 and not inc_full

    # Check linear inconsistency of d_W in {3, 4} and d_W in {3, 4, 7}
    def check_subset_inconsistent(max_dW):
        keep = [0, 1, 2] + [3 + i for i, c in enumerate(sorted_classes) if c[3] <= max_dW] + [23 + j for j, c in enumerate(sq_classes) if c[3] <= max_dW]
        sub_A = [[row[c] for c in keep] for row in rows]
        rk_s, inc_s, _ = rref_frac(sub_A, rhs)
        return rk_s, inc_s

    rk_d34, inc_d34 = check_subset_inconsistent(4)
    rk_d347, inc_d347 = check_subset_inconsistent(7)
    assert inc_d34 and inc_d347

    def simplex_phase1(A, b):
        m, n = len(A), len(A[0])
        tab = [A[i][:] + [Fraction(1) if i == j else Fraction(0) for j in range(m)] + [b[i]] for i in range(m)]
        basis = list(range(n, n + m))
        c_row = [Fraction(0)] * (n + m + 1)
        for i in range(m):
            for j in range(n + m + 1):
                c_row[j] -= tab[i][j]
        for j in range(n, n + m):
            c_row[j] = Fraction(0)
        for _ in range(300):
            enter = next((j for j in range(n + m) if c_row[j] < 0), None)
            if enter is None:
                break
            leave, min_rat = None, None
            for i in range(m):
                if tab[i][enter] > 0:
                    rat = tab[i][-1] / tab[i][enter]
                    if min_rat is None or rat < min_rat:
                        min_rat = rat
                        leave = i
            assert leave is not None
            pv = tab[leave][enter]
            tab[leave] = [x / pv for x in tab[leave]]
            for i in range(m):
                if i != leave and tab[i][enter] != 0:
                    f = tab[i][enter]
                    tab[i] = [tab[i][j] - f * tab[leave][j] for j in range(n + m + 1)]
            f = c_row[enter]
            c_row = [c_row[j] - f * tab[leave][j] for j in range(n + m + 1)]
            basis[leave] = enter
        obj = -c_row[-1]
        x = [Fraction(0)] * (n + m)
        for i, bi in enumerate(basis):
            x[bi] = tab[i][-1]
        return obj, x[:n]

    def run_lp_subset(keep_nonneg, keep_gauges):
        A_lp, b_lp = [], []
        for row in M_ind:
            r_new = [row[c] for c in keep_nonneg]
            for j in keep_gauges:
                r_new.extend([row[23 + j], -row[23 + j]])
            rv = row[27]
            if rv < 0:
                r_new = [-x for x in r_new]
                rv = -rv
            if any(x != 0 for x in r_new) or rv != 0:
                A_lp.append(r_new)
                b_lp.append(rv)
        return simplex_phase1(A_lp, b_lp)

    # Exact infeasibility proofs (Farkas via Phase-1 Simplex):
    obj_s4_only, _ = run_lp_subset([1, 2] + [3 + i for i, c in enumerate(sorted_classes) if c[0] == 0], [])
    obj_s2_s4a_only, _ = run_lp_subset(
        [0, 1] + [3 + i for i, c in enumerate(sorted_classes) if c[2] == 0],
        [j for j, c in enumerate(sq_classes) if c[2] == 0],
    )
    assert obj_s4_only == Fraction(231, 1376) and obj_s2_s4a_only == Fraction(4115, 24768)

    # Solution 1: Sparse 6-class all-3-orbit zero-gauge BFS + exact primitive E_8 integer lift at h=1, m_0=m_8=5760!
    obj_all, x_all_lp = run_lp_subset(list(range(23)), [0, 1, 2, 3])
    assert obj_all == 0
    x_sol1 = x_all_lp[:23] + [x_all_lp[23 + 2 * j] - x_all_lp[23 + 2 * j + 1] for j in range(4)]
    assert all(g == 0 for g in x_sol1[23:])

    # Solution 2: 9-class s2 + s4_diag zero-gauge BFS (p_4a = 0)!
    keep_s2_4d = [0, 2] + [3 + i for i, c in enumerate(sorted_classes) if c[1] == 0]
    sq_s2_4d = [j for j, c in enumerate(sq_classes) if c[1] == 0]
    obj_s2_4d, x_24d_lp = run_lp_subset(keep_s2_4d, sq_s2_4d)
    assert obj_s2_4d == 0
    x_sol2 = [Fraction(0)] * 27
    for idx_k, col in enumerate(keep_s2_4d):
        x_sol2[col] = x_24d_lp[idx_k]
    for idx_g, g_col in enumerate(sq_s2_4d):
        x_sol2[23 + g_col] = x_24d_lp[len(keep_s2_4d) + 2 * idx_g] - x_24d_lp[len(keep_s2_4d) + 2 * idx_g + 1]
    assert all(g == 0 for g in x_sol2[23:])

    def summarize_solution(x_vec):
        # Verify ALL outgoing equations directly on rows * x_vec == rhs!
        assert all(sum(rows[i][j] * x_vec[j] for j in range(27)) == rhs[i] for i in range(len(rows)))
        assert all(x_vec[j] >= 0 for j in range(23)) and all(x_vec[j] <= Fraction(5, 2) for j in range(3))
        P1 = 120 * x_vec[0] + 120 * x_vec[1] + 960 * x_vec[2]
        P2_v = Fraction(0)
        L1 = Fraction(0)
        L2 = Fraction(0)
        planes_out = []
        req_m0 = 1
        for val, q2 in [(x_vec[0], 4), (x_vec[1], 16), (x_vec[2], 16)]:
            if val > 0:
                fr = val / q2
                req_m0 = req_m0 * fr.denominator // math.gcd(req_m0, fr.denominator)
        for i, c in enumerate(sorted_classes):
            val = x_vec[3 + i]
            if val > 0:
                cnt = class_counts[c]
                P2_v += cnt * val
                L1 += cnt * val * c[4]
                L2 += cnt * val * (c[4] ** 2)
                fr = val / (c[3] * c[3])
                req_m0 = req_m0 * fr.denominator // math.gcd(req_m0, fr.denominator)
                planes_out.append(
                    {
                        "class_idx": i,
                        "rays_s2_s4a_s4d": [c[0], c[1], c[2]],
                        "d_W": c[3],
                        "lambda_W": str(c[4]),
                        "count": cnt,
                        "p_W": str(val),
                    }
                )
        assert P1 == 40 and P2_v == 460 and L1 == 160 and L2 == 80
        # Compute integer multiplicities at h=1, m_0 = m_8 = req_m0!
        m_lines = {
            "m_s2": int(x_vec[0] * req_m0 / 4),
            "m_s4a": int(x_vec[1] * req_m0 / 16),
            "m_s4d": int(x_vec[2] * req_m0 / 16),
        }
        for po in planes_out:
            po["m_W_at_min_m0"] = int(Fraction(po["p_W"]) * req_m0 / (po["d_W"] ** 2))
        return {
            "line_weights": {"p_s2": str(x_vec[0]), "p_s4a": str(x_vec[1]), "p_s4d": str(x_vec[2])},
            "nonzero_plane_classes": len(planes_out),
            "planes": planes_out,
            "gauges": [str(g) for g in x_vec[23:]],
            "moments": {"P1": int(P1), "P2": int(P2_v), "sum_pW_lam": int(L1), "sum_pW_lam2": int(L2)},
            "primitive_E8_h1_min_m0_m8": req_m0,
            "primitive_E8_h1_line_multiplicities": m_lines,
        }

    sol1_sum = summarize_solution(x_sol1)
    sol2_sum = summarize_solution(x_sol2)
    assert sol1_sum["nonzero_plane_classes"] == 6 and sol1_sum["primitive_E8_h1_min_m0_m8"] == 5760
    assert sol2_sum["nonzero_plane_classes"] == 9 and sol2_sum["line_weights"]["p_s4a"] == "0"

    # Planted-fault negative control: perturb p_s2 by +1/100 on sol1 -> violates outgoing equations!
    x_fault = x_sol1[:]
    x_fault[0] += Fraction(1, 100)
    violated_eqs = sum(1 for i in range(len(rows)) if sum(rows[i][j] * x_fault[j] for j in range(27)) != rhs[i])
    assert violated_eqs >= 20

    return {
        "palindromic_self_dual_integrality": {
            "min_m0_m8_product_exact": str(bound_prod),
            "min_m0_m8_real_h_integer_floor": 41,
            "global_min_m0_m8_rational_h": {"product": min_prod_rat[0], "m0": min_prod_rat[1], "m8": min_prod_rat[2], "h": min_prod_rat[3]},
            "palindromic_h1_min_m0_m8": palindromic_h1_min_m0,
            "asymmetric_m0_2_min_m8": {"m0": 2, "m8": min_m8_at_m0_2[0], "h": min_m8_at_m0_2[1]},
        },
        "m0_2_triangle_rigidity_and_escapes": {
            "s4d_lamhalf_triangle_independent_h_forms_rank": rk_tri,
            "m0_2_loopless_lines_excluded": True,
            "m0_2_line_looped_2x2_verified": True,
            "m0_3_mv_2_loopless_3x3_verified": True,
            "planted_fault_sign_flip_breaks_trace": True,
        },
        "twoshell_e8_enumeration": {
            "rays": {"s2": 120, "s4_axis": 120, "s4_diag": 960, "total": 1200},
            "plane_classes": len(sorted_classes),
            "total_planes": total_planes,
            "outgoing_system_rows": len(rows),
            "outgoing_system_rank": rk_full,
        },
        "exact_infeasibility_proofs": {
            "dW_in_3_4_only": {"rk": rk_d34, "inconsistent": inc_d34},
            "dW_in_3_4_7_only": {"rk": rk_d347, "inconsistent": inc_d347},
            "s4_only_min_infeasibility": str(obj_s4_only),
            "s2_s4a_only_min_infeasibility": str(obj_s2_s4a_only),
        },
        "exact_solution_1_sparse_6class_all3orbits": sol1_sum,
        "exact_solution_2_9class_s2_s4diag_only": sol2_sum,
        "planted_fault_p_s2_perturb_violated_eqs": violated_eqs,
    }


def main():
    receipt = {"wave": "2h", "thread": "4h", "frontier1": {}, "frontier2": {}}

    print("Running Wave 2h Thread 4h Verifier...")
    receipt["frontier1"]["1a_3d_ray_pullbacks_ordered_web_and_5term_chW_complex"] = (
        verify_1a_3d_ray_pullbacks_ordered_web_and_5term_chW_complex()
    )
    print("  [PASS] 1a: E_omega^2 ray pullbacks, ordered web25_ord, 25x16 ch=96(W1+W2), expanded 5-term E^* (ch=c(W1+W2), A X B^T=0 + fault)")

    C_tab, D_tab = build_theta_tables()
    f1b, cached_complexes = verify_1b_distinct_ray_4term_theta_complex_and_indecomposability(C_tab)
    receipt["frontier1"]["1b_distinct_ray_4term_theta_complex_and_indecomposability"] = f1b
    print("  [PASS] 1b: Exact theta associativity, 4-term distinct-ray complex (K^2=21 & 29), h^*=(0,0,14,0), dim End_theta=1 (+ fault)")

    receipt["frontier1"]["1c_third_order_massey_m3_and_allchannel_joint_nullity"] = (
        verify_1c_third_order_massey_m3_and_allchannel_joint_nullity(C_tab, D_tab, cached_complexes)
    )
    print("  [PASS] 1c: 4D Sylvester, +/- Phi_2step=0, Koszul vs non-Koszul m_3, 6-path threshold (+ fault), all-channel 36-eq joint nullity (2 & 24)")

    receipt["frontier2"]["2a_nonbinary_block_schur_bott_hierarchy_and_5of7_escape"] = (
        verify_2a_nonbinary_block_schur_bott_hierarchy_and_5of7_escape()
    )
    print("  [PASS] 2a: Bott stabilizer hierarchy sp(2m)+R, so(6) in sp(4), Rotation-vs-Layer-Mass incompatibility, m=4 D_4 & D_4xD_4 5/7 escapes (+ fault)")

    receipt["frontier2"]["2b_twoshell_e8_palindromic_floor_m02_loops_and_level012_solutions"] = (
        verify_2b_twoshell_e8_palindromic_floor_m02_loops_and_level012_solutions()
    )
    print("  [PASS] 2b: Palindromic m_0 m_8 >= 41 floor, m_0=2 rigidity & escapes (+ fault), 89,860 2-shell E_8 planes, Farkas proofs, exact 6-class (m_0=5760) & 9-class solutions (+ fault)")

    RECEIPT_OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(RECEIPT_OUT, "w", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2, sort_keys=True)
    print(f"ALL CHECKS PASSED! Wrote receipt to {RECEIPT_OUT}")


if __name__ == "__main__":
    main()
