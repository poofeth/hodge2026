#!/usr/bin/env python3
"""resmf.py: rank-7 Eisenbud matrix factorization for the determinantal residual surface
R = V(w_0, w_1, w_2, D) on a sextic X = V(F) with F = w . g + D h.

The length-3 free resolution of S / (w, D) is
    0 -> S^3 --d3--> S^6 --d2--> S^4 --d1--> S -> S/(w, D) -> 0
with d1 = (w_0, w_1, w_2, D), the six second-column generators being three Koszul syzygies
sigma_jk among the w's and three non-Koszul syzygies tau_i coming from adj(N) w = D u.
Eisenbud homotopies for F then assemble an odd/even pair of 7 x 7 matrices with
A B = B A = F I_7.  Logic adapted from the verified Wave 2 residual_mf.py builder.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
from hlib import (check_mf, matmul_poly, monomials, padd, pclean, pdeg, pmul, pscale, rref, vec_of)  # noqa: E402


def det3(N, p):
    t = {}
    for (i, j, k), s in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1),
                         ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)):
        t = padd(t, pmul(pmul(N[0][i], N[1][j], p), N[2][k], p), p, s % p)
    return t


def adj3(N, p):
    """adj(N) with adj(N) N = det(N) I."""
    def minor(r, c):
        rs = [i for i in range(3) if i != r]
        cs = [j for j in range(3) if j != c]
        return padd(pmul(N[rs[0]][cs[0]], N[rs[1]][cs[1]], p),
                    pmul(N[rs[0]][cs[1]], N[rs[1]][cs[0]], p), p, p - 1)
    C = [[pscale(minor(i, j), 1 if (i + j) % 2 == 0 else p - 1, p) for j in range(3)] for i in range(3)]
    return [[C[j][i] for j in range(3)] for i in range(3)]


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
        raise RuntimeError("map equation not solvable")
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


def build_resolution(u, w, D, adjN, p):
    """d1 = (w_0, w_1, w_2, D); d2 columns: sigma_01, sigma_02, sigma_12, tau_0, tau_1, tau_2."""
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


def build_rank7_mf(u, up, M, F, p, g=None, h=None):
    """Returns (A, B, info).  u: 3 forms (Z_1); up: 3 forms (Z_2); M: 3x3 with F = u^T M u' + D h.
    w = M^T u, D = det(M^T).  If g, h are given, F = sum_j w_j g_j + D h is used directly."""
    N = [[M[j][i] for j in range(3)] for i in range(3)]          # N = M^T
    w = [dict() for _ in range(3)]
    for j in range(3):
        for i in range(3):
            w[j] = padd(w[j], pmul(M[i][j], u[i], p), p)
    D = det3(N, p)
    adjN = adj3(N, p)
    AN = matmul_poly(adjN, N, p)
    assert all(pclean(AN[i][j], p) == (pclean(D, p) if i == j else {}) for i in range(3) for j in range(3)), "adj(N) N != D I"
    dw = [pdeg(f) for f in w]
    dD = pdeg(D)
    d1, d2 = build_resolution(u, w, D, adjN, p)
    g1 = dw + [dD]
    du = [pdeg(f) for f in u]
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
        assert not pclean(img[3], p), "tau combination does not kill the D row"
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
    # s0 : F = d1 . s0
    if g is None or h is None:
        s0 = [[up[0]], [up[1]], [up[2]], [{}]]
    else:
        s0 = [[g[0]], [g[1]], [g[2]], [h]]
    chk = matmul_poly(d1, s0, p)
    assert pclean(chk[0][0], p) == pclean(F, p), "F is not d1 . s0"
    RHS = mat_sub_scalar_id(F, matmul_poly(s0, d1, p), p)
    s1 = [[{} for _ in range(4)] for _ in range(6)]
    for n_ in range(4):
        col = solve_map(d2, [RHS[m][n_] for m in range(4)], g2, g1, g1[n_] + 6, p)
        for k in range(6):
            s1[k][n_] = col[k]
    RHS2 = mat_sub_scalar_id(F, matmul_poly(s1, d2, p), p)
    s1b = [[{} for _ in range(6)] for _ in range(3)]
    for n_ in range(6):
        col = solve_map(d3, [RHS2[m][n_] for m in range(6)], g3, g2, g2[n_] + 6, p)
        for k in range(3):
            s1b[k][n_] = col[k]
    chk2 = matmul_poly(s1b, d3, p)
    last_ok = all(pclean(chk2[i][j], p) == (pclean(F, p) if i == j else {}) for i in range(3) for j in range(3))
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
    info = {"deg_w": dw, "deg_D": dD, "E_degrees": {"E1": g1, "E2": g2, "E3": g3},
            "last_homotopy_identity": bool(last_ok), "s2_identity": bool(s2_ok),
            "mf_ok": bool(check_mf(Am, Bm, F, p))}
    return Am, Bm, w, D, info
