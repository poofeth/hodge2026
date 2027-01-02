#!/usr/bin/env python3
"""annfilter.py: the degree 1 annihilator tensor, a secondary filter inside N'.

Setting.  N' is computed from (F, P_target) alone by `hlab ann12`, together with the Hessian H_Q of
every basis element Q of N'.  The pencil of Wave 3d splits A_6 = R_6 / Ann(P)_6 by the eigenspaces
of H_P^{-1} H_Q.  It needs two things: N' must equal span(P_1, ..., P_k), and A_6 must be the
direct sum of the atom pieces (M_a)_6, which is rank additivity.  This module removes both needs
for atoms that contain a linear form, such as planes.

The filter.  For a linear form l and a class Q in R_12, l Q = 0 in R_13 exactly when H_Q vanishes
on the image of l S_5 in R_6, because R_13 x R_11 -> R_24 is perfect and R_11 = S_5 R_6.  For a
plane atom Ann(P_a)_1 = V_a is the three dimensional space of its linear forms, and for a generic
element of N' the degree 1 annihilator is zero.  Fix a random four dimensional W inside S_1, which
meets every V_a in a line w_a.  The linear system

        sum_{t, b} X[t, b] H_{Q_b}( w_t S_5 ) = 0 ,     X in W (x) N' ,

has the planted solutions w_a (x) P_a, so when nothing else in W (x) N' is killed its kernel is
exactly span{ w_a (x) P_a }, a rank k tensor of shape k x 4 x dim N'.  Jennrich's simultaneous
diagonalization splits it: two random contractions along the W mode give M_1, M_2 with
M_1 M_2^{-1} diagonal in the basis of the k terms, and its eigenvalues phi_1(w_a) / phi_2(w_a) lie
in F_p.  Each term returns one atom class P_a, and Ann(P_a)_d for d = 1..4 is read off H_{P_a} by
the same kind of linear solve.

Nothing here uses the hidden data, rank additivity, or the eigen split of A_6.
"""
from __future__ import annotations

import random

import numpy as np

from hlib import (charpoly_mod, left_kernel, mon_index, monomials, nullspace_right, poly_of,
                  rank_mod, read_hdump, row_space, vec_of)
from w3lib import complement

NV = 6


def _mm(A, B, p):
    """Exact (A @ B) mod p through float64 BLAS, valid while the dot products stay below 2^53."""
    A = np.asarray(A, dtype=np.int64) % p
    B = np.asarray(B, dtype=np.int64) % p
    n = A.shape[1]
    if n * (p - 1) ** 2 < 2 ** 52:
        with np.errstate(all="ignore"):
            R = A.astype(np.float64) @ B.astype(np.float64)
        if np.isfinite(R).all() and float(np.abs(R).max(initial=0.0)) < 2.0 ** 52:
            return R.astype(np.int64) % p
        return _mm_exact(A, B, p)
    out = np.zeros((A.shape[0], B.shape[1]), dtype=np.int64)
    step = max(1, (2 ** 52) // ((p - 1) ** 2))
    for s in range(0, n, step):
        out = (out + (A[:, s:s + step].astype(np.float64)
                      @ B[s:s + step].astype(np.float64)).astype(np.int64)) % p
    return out


def _mm_exact(A, B, p):
    """Exact int64 product in column chunks small enough that no partial sum overflows."""
    out = np.zeros((A.shape[0], B.shape[1]), dtype=np.int64)
    step = max(1, (2 ** 62) // ((p - 1) ** 2 + 1))
    for s in range(0, A.shape[1], step):
        out = (out + (A[:, s:s + step] @ B[s:s + step]) % p) % p
    return out


def multiples_in_R6(forms_d: list[np.ndarray], d: int, C6: np.ndarray, p: int) -> list[np.ndarray]:
    """For each degree d form f (dense S_d vector) the R_6 coordinates of f * (every monomial of
    degree 6 - d), as a (dim S_{6-d}) x r6 matrix."""
    idx6 = mon_index(6)
    md, mu = monomials(d), monomials(6 - d)
    out = []
    for fv in forms_d:
        rows = np.zeros((len(mu), 462), dtype=np.int64)
        nz = [(md[i], int(c)) for i, c in enumerate(fv) if int(c) % p]
        for r, u in enumerate(mu):
            for m, c in nz:
                rows[r, idx6[tuple(m[i] + u[i] for i in range(NV))]] += c
        out.append(_mm(rows % p, C6, p))
    return out


def annihilator_from_hessian(H: np.ndarray, C6: np.ndarray, d: int, p: int) -> np.ndarray:
    """Ann(Q)_d = { f in S_d : H_Q vanishes on f S_{6-d} }, from the Hessian of Q alone."""
    basis = [np.eye(len(monomials(d)), dtype=np.int64)[i] for i in range(len(monomials(d)))]
    Ys = multiples_in_R6(basis, d, C6, p)                     # one (dim S_{6-d}) x r6 per monomial
    blocks = [_mm(Y, H, p).reshape(-1) for Y in Ys]
    M = np.array(blocks, dtype=np.int64)                      # dim S_d x (dim S_{6-d} r18)
    # a random projection keeps the left kernel with overwhelming probability, then verify
    rng = np.random.default_rng(7)
    G = rng.integers(0, p, size=(M.shape[1], min(M.shape[1], 3 * M.shape[0] + 40)))
    K = left_kernel(_mm(M, G, p), p)
    if K.shape[0] and (_mm(K, M, p) % p).any():
        K = left_kernel(M % p, p)
    return row_space(K, p) if K.shape[0] else K


def deg1_kernel(C6, Hs, p: int, W: np.ndarray, proj_extra: int = 60, seed: int = 11,
                verify_cap: int = 128):
    """Kernel of X -> sum X[t, b] H_b(w_t S_5) over W (x) span(Q_b); rows have length tw * D.

    The 252 x r18 equation blocks are compressed by a random two sided projection, computed as
    G_m (Y_t (H_b G_j)) so that no 252 x r18 product is ever stored.  When the kernel is at most
    verify_cap dimensional every kernel vector is verified on the full, uncompressed equations,
    folding the classes first: sum_t Y_t (sum_b x[t, b] H_b).  A larger kernel is only counted,
    and then it is at least the count bound 4 D - dim R_13 anyway."""
    D = len(Hs)
    tw = W.shape[0]
    Ys = multiples_in_R6([w for w in W], 1, C6, p)           # tw matrices, 252 x r6
    ncol = tw * D
    rng = np.random.default_rng(seed)
    # Z -> Z G_j keeps 252 S of the 252 r18 equations; S is chosen so that 252 S exceeds the number
    # of unknowns by a margin, otherwise the compression alone would inflate the kernel
    S = max(3, -(-(ncol + proj_extra) // 252) + 2)
    Gj = rng.integers(0, p, size=(Hs[0].shape[1], S), dtype=np.int64)
    HG = [_mm(H, Gj, p) for H in Hs]                          # r6 x S each
    cols = np.zeros((252 * S, ncol), dtype=np.int64)
    for t in range(tw):
        for b in range(D):
            cols[:, t * D + b] = _mm(Ys[t], HG[b], p).reshape(-1)
    K = nullspace_right(cols % p, p)
    bad, checked = 0, 0
    if K.shape[0] <= verify_cap:
        for x in K:
            acc = np.zeros((252, Hs[0].shape[1]), dtype=np.int64)
            for t in range(tw):
                Hsum = np.zeros_like(Hs[0])
                for b in range(D):
                    c = int(x[t * D + b]) % p
                    if c:
                        Hsum = (Hsum + c * Hs[b]) % p
                acc = (acc + _mm(Ys[t], Hsum, p)) % p
            checked += 1
            if acc.any():
                bad += 1
    return K, {"unknowns": int(ncol), "kernel_dim": int(K.shape[0]), "unverified": int(bad),
               "verified": int(checked), "equations": int(252 * Hs[0].shape[1]),
               "compressed_equations": int(252 * S)}


def _eig_split(Y: np.ndarray, p: int):
    """Eigenspaces of Y over F_p as a list of (eigenvalue, basis rows of the left eigenspace)."""
    cp = charpoly_mod(Y, p)
    roots = [c for c in range(p) if sum(int(a) * pow(c, i, p) for i, a in enumerate(cp)) % p == 0]
    out = []
    for c in roots:
        E = left_kernel((Y - c * np.eye(Y.shape[0], dtype=np.int64)) % p, p)
        if E.shape[0]:
            out.append((c, E))
    return out


def jennrich(K: np.ndarray, tw: int, D: int, p: int, rng: random.Random, depth: int = 0):
    """Split span(K) (rows = tensors tw x D) into rank one terms w (x) c.  Returns the list of c."""
    r = K.shape[0]
    if r == 0:
        return []
    T = K.reshape(r, tw, D) % p
    if r == 1:
        M = T[0]
        rk = rank_mod(M, p)
        if rk != 1:
            return None
        nz = [i for i in range(tw) if M[i].any()]
        return [M[nz[0]] % p]
    for _ in range(8):
        phi1 = np.array([rng.randrange(p) for _ in range(tw)], dtype=np.int64)
        phi2 = np.array([rng.randrange(p) for _ in range(tw)], dtype=np.int64)
        M1 = np.einsum("t,rtd->rd", phi1, T) % p
        M2 = np.einsum("t,rtd->rd", phi2, T) % p
        G = np.array([[rng.randrange(p) for _ in range(r)] for _ in range(D)], dtype=np.int64)
        A1, A2 = _mm(M1, G, p), _mm(M2, G, p)
        if rank_mod(A2, p) != r:
            continue
        from hlib import inv_mod
        # K = E (terms), A_i = E Lambda_i B, so A1 A2^{-1} = E (Lambda_1 / Lambda_2) E^{-1} and its
        # left eigenvectors are the rows of E^{-1}, which turn the kernel rows into single terms
        Y = _mm(A1, inv_mod(A2, p), p)
        parts = _eig_split(Y, p)
        if sum(E.shape[0] for _, E in parts) != r:
            continue
        out = []
        ok = True
        for _, E in parts:
            sub = _mm(E, K, p)                   # combinations of the kernel rows
            got = jennrich(row_space(sub, p), tw, D, p, rng, depth + 1) if E.shape[0] > 1 \
                else jennrich(sub, tw, D, p, rng, depth + 1)
            if got is None:
                ok = False
                break
            out.extend(got)
        if ok:
            return out
    return None


def solve_deg1(dump_path: str, p: int, seed: int = 20270103, verbose: bool = True):
    """Atom classes inside N' from the degree 1 annihilator tensor, then their linear annihilators."""
    _, C6, Hs = read_hdump(dump_path)
    HP, HQ = Hs[0], Hs[1:]
    D = len(HQ)
    rng = random.Random(seed)
    W = np.array([[rng.randrange(p) for _ in range(6)] for _ in range(4)], dtype=np.int64)
    K, info = deg1_kernel(C6, HQ, p, W)
    if verbose:
        print(f"  [deg1] dim N' {D}, unknowns {info['unknowns']}, kernel {info['kernel_dim']}, "
              f"unverified {info['unverified']}", flush=True)
    rep = {"nprime_dim": D, **info}
    if K.shape[0] == 0 or info["unverified"]:
        rep["status"] = "no_clean_kernel"
        return rep, None
    cs = jennrich(K, 4, D, p, rng)
    if cs is None:
        rep["status"] = "jennrich_failed"
        return rep, None
    rep["terms"] = len(cs)
    classes = []
    for c in cs:
        H = np.zeros_like(HP)
        for b, cb in enumerate(c):
            if int(cb) % p:
                H = (H + int(cb) * HQ[b]) % p
        classes.append({"coeffs": [int(x) for x in c], "H": H})
    rep["status"] = "ok"
    return rep, {"C6": C6, "HP": HP, "classes": classes}
