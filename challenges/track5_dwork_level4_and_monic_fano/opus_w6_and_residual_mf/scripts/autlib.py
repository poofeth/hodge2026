#!/usr/bin/env python3
"""autlib.py: catalecticants and a GL_6-covariant endomorphism E_F of V for sextic forms over F_p.

B_F(a, b) = (a(d) b(d)) F for cubic differential operators a, b (middle catalecticant C_{3,3}).
rho(X) = natural gl_6 action on cubic polynomials a in x (vector field X = sum X_ij x_i d_j).
Theta_F(X, Y) = Tr( rho(X) B^{-1} rho(Y)^T B ),  (E_F)_{jk} = sum_i Theta_F(E_ij, E_ki).
E_F is homogeneous of degree 0 in F.  The verifier checks the covariance law numerically on random
g in GL_6(F_p); any projective automorphism g of V(F) then commutes with E_F (after the law's
transpose / inverse), which reduces Aut(F) to a diagonal torus computation in an eigenbasis."""
from __future__ import annotations

import math
from itertools import product

import numpy as np

from hlib import mon_index, monomials, rank_mod, inv_mod, pclean


def catalecticant(F: dict, a: int, p: int) -> np.ndarray:
    """C_{a, 6-a}: rows = degree-a differential monomials d^alpha, cols = degree-(6-a) monomials.
    Entry = coefficient of x^beta in d^alpha F = c_{alpha+beta} * (alpha+beta)! / beta!."""
    rows = monomials(a)
    cols = monomials(6 - a)
    M = np.zeros((len(rows), len(cols)), dtype=np.int64)
    for i, al in enumerate(rows):
        for j, be in enumerate(cols):
            g = tuple(x + y for x, y in zip(al, be))
            c = F.get(g, 0)
            if c:
                num = 1
                for gi, bi in zip(g, be):
                    num *= math.factorial(gi) // math.factorial(bi)
                M[i, j] = (c * num) % p
    return M


def middle_form(F: dict, p: int) -> np.ndarray:
    """B[alpha, beta] = d^(alpha+beta) F = (alpha+beta)! c_{alpha+beta} (56 x 56 symmetric)."""
    mons = monomials(3)
    n = len(mons)
    B = np.zeros((n, n), dtype=np.int64)
    for i, al in enumerate(mons):
        for j, be in enumerate(mons):
            g = tuple(x + y for x, y in zip(al, be))
            c = F.get(g, 0)
            if c:
                f = 1
                for gi in g:
                    f *= math.factorial(gi)
                B[i, j] = (c * f) % p
    return B


def rho_matrices(p: int) -> dict:
    """rho(E_ij) on cubic polynomials: a -> x_i d_j a, as matrices acting on coefficient column vectors."""
    mons = monomials(3)
    idx = mon_index(3)
    out = {}
    for i in range(6):
        for j in range(6):
            R = np.zeros((len(mons), len(mons)), dtype=np.int64)
            for c, m in enumerate(mons):
                if m[j]:
                    mm = list(m)
                    mm[j] -= 1
                    mm[i] += 1
                    R[idx[tuple(mm)], c] = (R[idx[tuple(mm)], c] + m[j]) % p
            out[(i, j)] = R
    return out


def covariant_E(F: dict, p: int, rho=None) -> np.ndarray:
    B = middle_form(F, p)
    Binv = inv_mod(B, p)
    rho = rho or rho_matrices(p)
    # Theta(X, Y) = Tr(rho(X) Binv rho(Y)^T B)
    # precompute P(Y) = Binv rho(Y)^T B
    PY = {k: (Binv @ ((v.T @ B) % p)) % p for k, v in rho.items()}
    E = np.zeros((6, 6), dtype=np.int64)
    for j in range(6):
        for k in range(6):
            s = 0
            for i in range(6):
                s += int(np.sum((rho[(i, j)] * PY[(k, i)].T) % p))
            E[j, k] = s % p
    return E


def act_on_form(F: dict, g: np.ndarray, p: int) -> dict:
    """(F o g)(x) = F(g x) for g in GL_6(F_p)."""
    lin = [{tuple(1 if t == k else 0 for t in range(6)): int(g[i, k]) % p for k in range(6) if g[i, k] % p} for i in range(6)]
    from hlib import pmul, padd
    pw = [[{(0,) * 6: 1}] for _ in range(6)]
    for i in range(6):
        for _ in range(6):
            pw[i].append(pmul(pw[i][-1], lin[i], p))
    out: dict = {}
    for m, c in F.items():
        t = {(0,) * 6: c}
        for i in range(6):
            if m[i]:
                t = pmul(t, pw[i][m[i]], p)
        out = padd(out, t, p)
    return pclean(out, p)


def theta_matrix(F: dict, p: int, rho=None) -> np.ndarray:
    """Theta_F[(ij),(kl)] = Tr(rho(E_ij) B^-1 rho(E_kl)^T B), index (ij) -> 6 i + j."""
    B = middle_form(F, p)
    Binv = inv_mod(B, p)
    rho = rho or rho_matrices(p)
    PY = {k: (Binv @ ((v.T @ B) % p)) % p for k, v in rho.items()}
    Th = np.zeros((36, 36), dtype=np.int64)
    keys = [(i, j) for i in range(6) for j in range(6)]
    for a, ka in enumerate(keys):
        Ra = rho[ka]
        for b, kb in enumerate(keys):
            Th[a, b] = int(np.sum((Ra * PY[kb].T) % p)) % p
    return Th


def trace_form() -> np.ndarray:
    T = np.zeros((36, 36), dtype=np.int64)
    for i in range(6):
        for j in range(6):
            for k in range(6):
                for l in range(6):
                    if j == k and i == l:
                        T[6 * i + j, 6 * k + l] = 1
    return T


def covariant_operator(F: dict, p: int, rho=None) -> np.ndarray:
    """M_F = T^{-1} Theta_F acting on coordinate vectors of gl_6 (basis E_ij)."""
    T = trace_form()
    return (inv_mod(T, p) @ theta_matrix(F, p, rho)) % p


def ad_matrix(g: np.ndarray, p: int) -> np.ndarray:
    """Matrix of X -> g X g^{-1} on gl_6 coordinates (basis E_ij, index 6 i + j)."""
    gi = inv_mod(g, p)
    A = np.zeros((36, 36), dtype=np.int64)
    for i in range(6):
        for j in range(6):
            E = np.zeros((6, 6), dtype=np.int64)
            E[i, j] = 1
            Y = (g @ E @ gi) % p
            A[:, 6 * i + j] = Y.reshape(-1)
    return A
