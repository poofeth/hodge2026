#!/usr/bin/env python3
"""modlin.py: small numpy-only helpers for linear algebra modulo a prime and ideal membership of sextics in six
variables (no compiled kernel needed; used by the quick verifiers of Wave 3e)."""
from __future__ import annotations

import itertools
from fractions import Fraction

import numpy as np

NV = 6
_MON = {}


def monomials(d):
    if d not in _MON:
        out = []
        for c in itertools.combinations_with_replacement(range(NV), d):
            e = [0] * NV
            for i in c:
                e[i] += 1
            out.append(tuple(e))
        _MON[d] = (out, {m: i for i, m in enumerate(out)})
    return _MON[d]


def rref(M, p):
    A = np.array(M, dtype=np.int64) % p
    if A.ndim != 2 or A.size == 0:
        return A.reshape(0, A.shape[1] if A.ndim == 2 else 0), []
    n, m = A.shape
    piv, r = [], 0
    for c in range(m):
        if r >= n:
            break
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0:
            continue
        i = r + nz[0]
        if i != r:
            A[[r, i]] = A[[i, r]]
        A[r] = (A[r] * pow(int(A[r, c]), p - 2, p)) % p
        col = A[:, c].copy()
        col[r] = 0
        nzr = np.nonzero(col)[0]
        if nzr.size:
            A[nzr] = (A[nzr] - np.outer(col[nzr], A[r])) % p
        piv.append(c)
        r += 1
    return A[:r], piv


def rank_mod(M, p):
    M = np.array(M, dtype=np.int64)
    if M.size == 0:
        return 0
    return len(rref(M, p)[1])


def pmul(f, g, p):
    h = {}
    for m1, c1 in f.items():
        for m2, c2 in g.items():
            m = tuple(a + b for a, b in zip(m1, m2))
            h[m] = (h.get(m, 0) + c1 * c2) % p
    return {m: c for m, c in h.items() if c}


def reduce_poly(f, p):
    return {m: c % p for m, c in f.items() if c % p}


def in_ideal(F, gens, p, deg=6):
    """True iff the form F of degree deg lies in the ideal (gens) modulo p (exact linear algebra in degree deg)"""
    mons, idx = monomials(deg)
    cols = []
    for g in gens:
        g = reduce_poly(g, p)
        if not g:
            continue
        dg = sum(next(iter(g)))
        for m in monomials(deg - dg)[0]:
            v = np.zeros(len(mons), dtype=np.int64)
            for mm, c in pmul(g, {m: 1}, p).items():
                v[idx[mm]] = c
            cols.append(v)
    b = np.zeros(len(mons), dtype=np.int64)
    for mm, c in reduce_poly(F, p).items():
        b[idx[mm]] = c
    if not cols:
        return not b.any()
    A = np.array(cols, dtype=np.int64)
    r0 = rank_mod(A, p)
    return rank_mod(np.vstack([A, b.reshape(1, -1)]), p) == r0


def det_Q(Mx):
    """exact determinant of a square matrix of Fractions or integers"""
    A = [[Fraction(x) for x in row] for row in Mx]
    n = len(A)
    det = Fraction(1)
    for c in range(n):
        piv = next((i for i in range(c, n) if A[i][c] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            det = -det
        det *= A[c][c]
        inv = 1 / A[c][c]
        for i in range(c + 1, n):
            if A[i][c] != 0:
                f = A[i][c] * inv
                A[i] = [x - f * y for x, y in zip(A[i], A[c])]
    return det
