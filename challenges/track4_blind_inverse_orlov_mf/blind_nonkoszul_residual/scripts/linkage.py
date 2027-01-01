#!/usr/bin/env python3
"""linkage.py: determinantal linkage data and the reduced rank-7 Eisenbud matrix factorization
for the non-Koszul residual surface R = V(w_0, w_1, w_2, D) on a sextic fourfold X = V(F) in P^5.

Given two disjoint Koszul complete-intersection surfaces Z_1 = V(u) and Z_2 = V(u') on X, the
ideal sum I_1 + I_2 is m-primary, so F factors bilinearly as F = u^T M u'. Setting N = M^T,
w = N u and D = det N gives the linkage V(w) = Z_1 union R with I_R = (w, D) and Betti numbers
[1, 4, 6, 3]. Along any form b the deformed sextic F + D b still contains R, and the length-3
resolution of S / I_R together with Eisenbud homotopies assembles a reduced rank-7 matrix
factorization A B = B A = (F + D b) I_7.

The resolution and homotopy logic follows the Wave 2 baseline script residual_mf.py; it is
reimplemented here so that this thread is self-contained.
"""
from __future__ import annotations

import numpy as np

from hlib import (check_mf, matmul_poly, monomials, padd, pclean, pdeg, pmul, pscale, rank_mod,
                  rref, vec_of)


# ---------------------------------------------------------------------------------------
# 3 x 3 determinant and adjugate over F_p for matrices of polynomials
# ---------------------------------------------------------------------------------------
def det3(N, p: int) -> dict:
    t: dict = {}
    for (i, j, k), s in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1),
                         ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)):
        t = padd(t, pmul(pmul(N[0][i], N[1][j], p), N[2][k], p), p, s % p)
    return t


def adj3(N, p: int):
    """adj(N) with adj(N) N = N adj(N) = det(N) I."""
    def minor(r, c):
        rs = [i for i in range(3) if i != r]
        cs = [j for j in range(3) if j != c]
        return padd(pmul(N[rs[0]][cs[0]], N[rs[1]][cs[1]], p),
                    pmul(N[rs[0]][cs[1]], N[rs[1]][cs[0]], p), p, p - 1)
    C = [[pscale(minor(i, j), 1 if (i + j) % 2 == 0 else p - 1, p) for j in range(3)] for i in range(3)]
    return [[C[j][i] for j in range(3)] for i in range(3)]


# ---------------------------------------------------------------------------------------
# graded linear solving of a map of free modules
# ---------------------------------------------------------------------------------------
def solve_map(Dm, y, c_deg, r_deg, T, p):
    """Solve sum_k Dm[m][k] x_k = y_m with x_k homogeneous of degree T - c_deg[k]."""
    cols, labels = [], []
    for k, cd in enumerate(c_deg):
        dx = T - cd
        if dx < 0:
            continue
        for mon in monomials(dx):
            vec = []
            for m, rd in enumerate(r_deg):
                dy = T - rd
                if dy < 0:
                    continue
                prod = pmul(Dm[m][k], {mon: 1}, p) if Dm[m][k] else {}
                vec.append(vec_of(prod, dy, p) if prod else np.zeros(len(monomials(dy)), dtype=np.int64))
            cols.append(np.concatenate(vec))
            labels.append((k, mon))
    rhs = []
    for m, rd in enumerate(r_deg):
        dy = T - rd
        if dy < 0:
            continue
        rhs.append(vec_of(y[m], dy, p) if y[m] else np.zeros(len(monomials(dy)), dtype=np.int64))
    b = np.concatenate(rhs)
    if not cols:
        assert not np.any(b % p), "no unknowns but nonzero right hand side"
        return [dict() for _ in c_deg]
    A = np.array(cols, dtype=np.int64).T
    aug = np.hstack([A, b.reshape(-1, 1)]) % p
    R, piv = rref(aug, p)
    n = A.shape[1]
    if n in piv:
        raise RuntimeError("graded map equation not solvable")
    x = np.zeros(n, dtype=np.int64)
    for i, c in enumerate(piv):
        x[c] = R[i, n]
    out = [dict() for _ in c_deg]
    for val, (k, mon) in zip(x, labels):
        if val % p:
            out[k][mon] = int(val) % p
    return out


def mat_sub_scalar_id(F, M, p):
    n = len(M)
    return [[padd(F if i == j else {}, M[i][j], p, p - 1) for j in range(n)] for i in range(n)]


# ---------------------------------------------------------------------------------------
# length-3 resolution of S / (w, D)
# ---------------------------------------------------------------------------------------
def build_resolution(u, w, D, adjN, p):
    """E_1 generators w_0, w_1, w_2, D; E_2 generators sigma_01, sigma_02, sigma_12, tau_0, tau_1, tau_2."""
    neg = lambda f: pscale(f, p - 1, p)
    d1 = [[w[0], w[1], w[2], D]]
    sig = [(0, 1), (0, 2), (1, 2)]
    d2 = [[{} for _ in range(6)] for _ in range(4)]
    for c, (j, k) in enumerate(sig):
        d2[j][c] = w[k]
        d2[k][c] = neg(w[j])
    for i in range(3):
        for j in range(3):
            d2[j][3 + i] = neg(adjN[i][j])
        d2[3][3 + i] = u[i]
    return d1, d2


def full_resolution(u, w, D, adjN, p):
    """Returns d1, d2, d3 and the generator degree lists g1, g2, g3."""
    du = [pdeg(f) for f in u]
    dw = [pdeg(f) for f in w]
    dD = pdeg(D)
    d1, d2 = build_resolution(u, w, D, adjN, p)
    g1 = dw + [dD]
    g2 = [dw[0] + dw[1], dw[0] + dw[2], dw[1] + dw[2]] + [du[i] + dD for i in range(3)]
    d3 = [[{} for _ in range(3)] for _ in range(6)]
    g3 = []
    for c, (a, b) in enumerate([(0, 1), (0, 2), (1, 2)]):
        col = [dict() for _ in range(6)]
        col[3 + b] = u[a]
        col[3 + a] = pscale(u[b], p - 1, p)
        img = [dict() for _ in range(4)]
        for m in range(4):
            for k in range(6):
                if d2[m][k] and col[k]:
                    img[m] = padd(img[m], pmul(d2[m][k], col[k], p), p)
        assert not pclean(img[3], p), "tau combination not a w-syzygy"
        T = du[a] + du[b] + dD
        sig_part = solve_map([[d2[m][k] for k in range(3)] for m in range(3)], img[:3], g2[:3], g1[:3], T, p)
        for k in range(3):
            col[k] = pscale(sig_part[k], p - 1, p) if sig_part[k] else {}
        for k in range(6):
            d3[k][c] = col[k]
        g3.append(T)
    Z12 = matmul_poly(d1, d2, p)
    assert all(not pclean(f, p) for f in Z12[0]), "d1 d2 != 0"
    Z23 = matmul_poly(d2, d3, p)
    assert all(not pclean(Z23[i][j], p) for i in range(4) for j in range(3)), "d2 d3 != 0"
    return d1, d2, d3, g1, g2, g3


# ---------------------------------------------------------------------------------------
# rank-7 Eisenbud matrix factorization of F_eps = F + D b
# ---------------------------------------------------------------------------------------
def eisenbud_mf(Fe, d1, d2, d3, g1, g2, g3, s0, p):
    """s0 is the 4 x 1 column with d1 . s0 = Fe (the multipliers of the generators)."""
    RHS = mat_sub_scalar_id(Fe, matmul_poly(s0, d1, p), p)
    s1 = [[{} for _ in range(4)] for _ in range(6)]
    for n in range(4):
        col = solve_map(d2, [RHS[m][n] for m in range(4)], g2, g1, g1[n] + 6, p)
        for k in range(6):
            s1[k][n] = col[k]
    RHS2 = mat_sub_scalar_id(Fe, matmul_poly(s1, d2, p), p)
    s1b = [[{} for _ in range(6)] for _ in range(3)]
    for n in range(6):
        col = solve_map(d3, [RHS2[m][n] for m in range(6)], g3, g2, g2[n] + 6, p)
        for k in range(3):
            s1b[k][n] = col[k]
    chk = matmul_poly(s1b, d3, p)
    last_ok = all(pclean(chk[i][j], p) == (pclean(Fe, p) if i == j else {}) for i in range(3) for j in range(3))
    t0 = matmul_poly(s1, s0, p)
    s2col = solve_map(d3, [pscale(t0[m][0], p - 1, p) if t0[m][0] else {} for m in range(6)], g3, g2, 12, p)
    s2 = [[s2col[k]] for k in range(3)]
    t1 = matmul_poly(s1b, s1, p)
    t2 = matmul_poly(s2, d1, p)
    s2_ok = all(not pclean(padd(t1[i][j], t2[i][j], p), p) for i in range(3) for j in range(4))
    Bm = [[{} for _ in range(7)] for _ in range(7)]
    Am = [[{} for _ in range(7)] for _ in range(7)]
    for m in range(4):
        Bm[m][0] = s0[m][0]
        for k in range(6):
            Bm[m][1 + k] = d2[m][k]
    for m in range(3):
        Bm[4 + m][0] = s2[m][0]
        for k in range(6):
            Bm[4 + m][1 + k] = s1b[m][k]
    for k in range(4):
        Am[0][k] = d1[0][k]
    for m in range(6):
        for k in range(4):
            Am[1 + m][k] = s1[m][k]
        for k in range(3):
            Am[1 + m][4 + k] = d3[m][k]
    return Am, Bm, last_ok, s2_ok


def mf_from_linkage(F1, u, w, D, b_form, up, p):
    """Full pipeline: resolution of S/(w, D) plus Eisenbud homotopies for F1 = w . up + D b."""
    N = None
    adjN = None
    # reconstruct N from w = N u (w_j = sum_i N_ji u_i) by graded linear solving
    N = solve_N(u, w, p)
    adjN = adj3(N, p)
    d1, d2, d3, g1, g2, g3 = full_resolution(u, w, D, adjN, p)
    s0 = [[up[0]], [up[1]], [up[2]], [b_form if b_form else {}]]
    A, B, last_ok, s2_ok = eisenbud_mf(F1, d1, d2, d3, g1, g2, g3, s0, p)
    return A, B, {"last_homotopy_identity": bool(last_ok), "s2_identity": bool(s2_ok),
                  "E_degrees": {"E1": g1, "E2": g2, "E3": g3}}


def solve_N(u, w, p):
    """Solve w_j = sum_i N_ji u_i for a 3 x 3 matrix of forms, requires w_j in (u)."""
    du = [pdeg(f) for f in u]
    N = [[{} for _ in range(3)] for _ in range(3)]
    for j in range(3):
        dj = pdeg(w[j])
        cols, labels = [], []
        for i in range(3):
            dn = dj - du[i]
            if dn < 0:
                continue
            for mon in monomials(dn):
                cols.append(vec_of(pmul(u[i], {mon: 1}, p), dj, p))
                labels.append((i, mon))
        A = np.array(cols, dtype=np.int64).T
        aug = np.hstack([A % p, vec_of(w[j], dj, p).reshape(-1, 1) % p])
        R, piv = rref(aug, p)
        n = A.shape[1]
        if n in piv:
            raise RuntimeError(f"w_{j} is not in the ideal (u)")
        x = np.zeros(n, dtype=np.int64)
        for r_, c in enumerate(piv):
            x[c] = R[r_, n]
        for val, (i, mon) in zip(x, labels):
            if val % p:
                N[j][i] = padd(N[j][i], {mon: int(val) % p}, p)
    return N


def betti_from_resolution(d1, d2, d3):
    return [1, len([f for f in d1[0]]), len(d2[0]), len(d3[0])]


def ideal_degree_dims(gens, dmax, p):
    from hlib import ideal_degree_part, row_space
    out = {}
    for d in range(1, dmax + 1):
        M = ideal_degree_part(gens, d, p)
        out[d] = int(row_space(M, p).shape[0]) if M.size else 0
    return out
