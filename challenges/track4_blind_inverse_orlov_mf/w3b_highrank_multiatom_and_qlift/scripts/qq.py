#!/usr/bin/env python3
"""qq.py: exact characteristic zero layer.

Three groups of helpers:

  1. Polynomials over Z and over Q in six variables, in the same sparse dictionary format as
     hlib but with no modular reduction: zadd, zmul, zdiff, and the Carlson-Griffiths Jacobian
     determinant jac6 of six forms whose degrees sum to 18, which has degree 12.

  2. Certified modular to rational lifting. Every rational object here is produced by solving the
     same problem modulo several primes, reconstructing each coordinate with the standard
     half-modulus rational reconstruction, and then verifying the reconstructed object exactly
     over Q. Nothing is accepted on the strength of the reconstruction alone.

  3. Exact rational linear solving built on top of 2: solve_exact(A, b) with integer A and b runs
     the modular solve, reconstructs, and then checks A x = b over Q by exact arithmetic, so the
     returned solution carries its own certificate.

The identity that makes the class bookkeeping exact is

    P_KL(Koszul block of F = sum_i u_i g_i)  =  - det( d(u_0, u_1, u_2, g_0, g_1, g_2) / dx )

in R(F)_12, measured against the independent C++20 kernel (check Q1 of the verifier). Writing the
target through that determinant keeps the blind input an explicit integral degree 12 form and
removes every modular normalization from the statement of the problem.
"""
from __future__ import annotations

import itertools
from fractions import Fraction

import numpy as np

from hlib import monomials

NV = 6


# ---------------------------------------------------------------------------------------
# 1. exact polynomials
# ---------------------------------------------------------------------------------------
def zclean(f: dict) -> dict:
    return {m: c for m, c in f.items() if c}


def zadd(f: dict, g: dict, cg=1) -> dict:
    h = dict(f)
    for m, c in g.items():
        h[m] = h.get(m, 0) + cg * c
    return zclean(h)


def zscale(f: dict, c) -> dict:
    return zclean({m: v * c for m, v in f.items()})


def zmul(f: dict, g: dict) -> dict:
    if not f or not g:
        return {}
    h: dict = {}
    h_get = h.get
    g_items = list(g.items())
    for m1, c1 in f.items():
        m10, m11, m12, m13, m14, m15 = m1
        for m2, c2 in g_items:
            m = (m10 + m2[0], m11 + m2[1], m12 + m2[2],
                 m13 + m2[3], m14 + m2[4], m15 + m2[5])
            h[m] = h_get(m, 0) + c1 * c2
    return {m: c for m, c in h.items() if c}


def zdiff(f: dict, v: int) -> dict:
    h: dict = {}
    for m, c in f.items():
        if m[v]:
            mm = list(m)
            mm[v] -= 1
            h[tuple(mm)] = h.get(tuple(mm), 0) + c * m[v]
    return zclean(h)


def zdeg(f: dict) -> int:
    ds = {sum(m) for m in f}
    if not ds:
        return -1
    assert len(ds) == 1, "inhomogeneous polynomial"
    return ds.pop()


def zmod(f: dict, p: int) -> dict:
    out = {}
    for m, c in f.items():
        if isinstance(c, Fraction):
            v = (c.numerator % p) * pow(c.denominator % p, p - 2, p) % p
        else:
            v = c % p
        if v:
            out[m] = int(v)
    return out


def zto_json(f: dict) -> list:
    """Sparse serialization. An integral coefficient is one trailing field, a genuinely rational
    one is two, numerator then denominator, so rational data round trips without truncation."""
    out = []
    for m, c in sorted(f.items()):
        if isinstance(c, Fraction) and c.denominator != 1:
            out.append(list(m) + [int(c.numerator), int(c.denominator)])
        else:
            out.append(list(m) + [int(c)])
    return out


def zfrom_json(lst) -> dict:
    out = {}
    for t in lst:
        m = tuple(t[:6])
        out[m] = Fraction(int(t[6]), int(t[7])) if len(t) > 7 else int(t[6])
    return out


def clear_denominators(forms: list[dict]) -> list[dict]:
    """Scale each form by the least positive integer making all coefficients integral."""
    out = []
    for f in forms:
        den = 1
        for c in f.values():
            if isinstance(c, Fraction):
                den = den * c.denominator // _gcd(den, c.denominator)
        g = {m: int(c * den) for m, c in f.items()}
        cont = 0
        for c in g.values():
            cont = _gcd(cont, abs(c))
        if cont > 1:
            g = {m: c // cont for m, c in g.items()}
        out.append(g)
    return out


def _gcd(a: int, b: int) -> int:
    while b:
        a, b = b, a % b
    return abs(a)


def jac6(forms: list[dict]):
    """det of the 6 by 6 matrix of first partial derivatives of six forms.

    For six forms whose degrees sum to 18 the determinant is homogeneous of degree 12. On a Koszul
    complete intersection block F = sum_i u_i g_i the six forms u_0, u_1, u_2, g_0, g_1, g_2 have
    degree sum 6 + 12 = 18, and minus this determinant is the Kapustin-Li class of the block in
    R(F)_12.
    """
    assert len(forms) == 6
    D = [[zdiff(f, v) for v in range(NV)] for f in forms]
    # expansion over subsets of columns: 192 polynomial products instead of 4320
    cur: dict = {0: {(0,) * NV: 1}}
    for k in range(NV):
        nxt: dict = {}
        for S, val in cur.items():
            if not val:
                continue
            for j in range(NV):
                if (S >> j) & 1:
                    continue
                d = D[k][j]
                if not d:
                    continue
                sgn = -1 if bin(S >> (j + 1)).count("1") % 2 else 1
                t = zmul(val, d)
                if not t:
                    continue
                key = S | (1 << j)
                nxt[key] = zadd(nxt.get(key, {}), t, sgn)
        cur = nxt
    return zclean(cur.get((1 << NV) - 1, {}))


def zkoszul_block(u: list[dict], v: list[dict]):
    """A B = B A = (u_0 v_0 + u_1 v_1 + u_2 v_2) I_4 over Z, matching the kernel convention."""
    u0, u1, u2 = u
    v0, v1, v2 = v
    neg = lambda f: zscale(f, -1)  # noqa: E731
    A = [[v0, v1, v2, {}], [neg(u1), u0, {}, v2], [neg(u2), {}, u0, neg(v1)], [{}, neg(u2), u1, v0]]
    B = [[u0, neg(v1), neg(v2), {}], [u1, v0, {}, neg(v2)], [u2, {}, v0, v1], [{}, u2, neg(u1), u0]]
    return A, B


def zmatmul(A, B):
    n, m, k = len(A), len(B), len(B[0])
    out = [[{} for _ in range(k)] for _ in range(n)]
    for i in range(n):
        for j in range(k):
            acc: dict = {}
            for t in range(m):
                if A[i][t] and B[t][j]:
                    acc = zadd(acc, zmul(A[i][t], B[t][j]))
            out[i][j] = acc
    return out


def zcheck_mf(A, B, F: dict) -> bool:
    """A B = B A = F I exactly over Q, with no modular reduction anywhere."""
    r = len(A)
    for M in (zmatmul(A, B), zmatmul(B, A)):
        for i in range(r):
            for j in range(r):
                want = F if i == j else {}
                if zclean(M[i][j]) != zclean(want):
                    return False
    return True


# ---------------------------------------------------------------------------------------
# 2. certified modular to rational lifting
# ---------------------------------------------------------------------------------------
def crt_pair(r1: int, m1: int, r2: int, m2: int):
    g, s, _ = _egcd(m1, m2)
    assert g == 1, "moduli must be coprime"
    m = m1 * m2
    r = (r1 + m1 * ((s * (r2 - r1)) % m2)) % m
    return r, m


def _egcd(a: int, b: int):
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    return old_r, old_s, old_t


def rational_reconstruct(a: int, m: int, bound: int | None = None):
    """The unique n / d with |n|, d <= sqrt(m / 2) and n = a d mod m, or None."""
    if bound is None:
        bound = int((m // 2) ** 0.5)
    a %= m
    r0, r1 = m, a
    s0, s1 = 0, 1
    while r1 > bound:
        if r1 == 0:
            return None
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    if _gcd(r1, abs(s1)) != 1:
        return None
    return Fraction(r1 if s1 > 0 else -r1, abs(s1))


def reconstruct_array(mods: list[np.ndarray], primes: list[int]):
    """Coordinatewise rational reconstruction of a list of residue arrays of the same shape."""
    shape = mods[0].shape
    flat = [m.reshape(-1) for m in mods]
    n = flat[0].size
    out = np.empty(n, dtype=object)
    M = primes[0]
    res = [int(x) % primes[0] for x in flat[0]]
    for k in range(1, len(primes)):
        newres = []
        for i in range(n):
            r, _ = crt_pair(res[i], M, int(flat[k][i]) % primes[k], primes[k])
            newres.append(r)
        res = newres
        M *= primes[k]
    for i in range(n):
        v = rational_reconstruct(res[i], M)
        if v is None:
            return None
        out[i] = v
    return out.reshape(shape)


def frac_to_mod(X, p: int) -> np.ndarray:
    """Reduce an object array of Fractions modulo p."""
    flat = np.array(X, dtype=object).reshape(-1)
    out = np.zeros(flat.size, dtype=np.int64)
    for i, v in enumerate(flat):
        if isinstance(v, Fraction):
            out[i] = (v.numerator % p) * pow(v.denominator % p, p - 2, p) % p
        else:
            out[i] = int(v) % p
    return out.reshape(np.array(X, dtype=object).shape)


def rref_frac(M):
    """Reduced row echelon form of a matrix of Fractions. Returns (R, pivots)."""
    A = [[Fraction(x) for x in row] for row in M]
    n = len(A)
    m = len(A[0]) if n else 0
    piv = []
    r = 0
    for c in range(m):
        if r >= n:
            break
        sel = None
        for i in range(r, n):
            if A[i][c] != 0:
                sel = i
                break
        if sel is None:
            continue
        A[r], A[sel] = A[sel], A[r]
        inv = Fraction(1, 1) / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(n):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
    return A[:r], piv


def nullspace_frac(M):
    """Basis (rows) of the right null space of a matrix of Fractions."""
    R, piv = rref_frac(M)
    m = len(M[0]) if M else 0
    free = [c for c in range(m) if c not in set(piv)]
    out = []
    for f in free:
        x = [Fraction(0)] * m
        x[f] = Fraction(1)
        for i, c in enumerate(piv):
            x[c] = -R[i][f]
        out.append(x)
    return out


def solve_exact(Acols: list[dict], target: dict, d: int, primes: list[int]):
    """Solve target = sum_j Acols[j] * coeff_j over Q for homogeneous data of total degree d.

    Acols is a list of degree d forms over Z; the solution is a rational vector. The system is
    solved modulo each prime, reconstructed, and then verified by exact polynomial arithmetic, so
    a returned solution is certified and a failed verification returns None.
    """
    idx = {m: i for i, m in enumerate(monomials(d))}
    nrow = len(idx)
    Amat = np.zeros((nrow, len(Acols)), dtype=object)
    for j, f in enumerate(Acols):
        for m, c in f.items():
            Amat[idx[m], j] = c
    bvec = np.zeros(nrow, dtype=object)
    for m, c in target.items():
        bvec[idx[m]] = c
    sols = []
    for p in primes:
        Ap = np.zeros((nrow, len(Acols)), dtype=np.int64)
        for j in range(len(Acols)):
            for i in range(nrow):
                Ap[i, j] = int(Amat[i, j]) % p
        bp = np.array([int(x) % p for x in bvec], dtype=np.int64)
        from w3lib import solve_affine
        x, _ = solve_affine(Ap, bp, p)
        if x is None:
            return None
        sols.append(x.reshape(1, -1))
    rec = reconstruct_array(sols, primes)
    if rec is None:
        return None
    coeff = list(rec.reshape(-1))
    acc: dict = {}
    for f, c in zip(Acols, coeff):
        if c:
            acc = zadd(acc, zscale(f, c))
    if zclean(acc) != zclean(target):
        return None
    return coeff


def ideal_columns(gens: list[dict], d: int):
    """Columns g * monomial spanning (gens)_d, with their labels."""
    cols, lab = [], []
    for j, g in enumerate(gens):
        dg = zdeg(g)
        if dg < 0 or dg > d:
            continue
        for m in monomials(d - dg):
            cols.append(zmul(g, {m: 1}))
            lab.append((j, m))
    return cols, lab


def atom_jacobian(u: list[dict], F: dict, primes: list[int]):
    """The canonical integral data of a Koszul atom: (partner triple, Jacobian determinant).

    Both the fixture generator and the characteristic zero lift call this one function, so a
    solver that recovers the net as a subspace of S_2 reproduces exactly the same partner triple
    and exactly the same degree 12 determinant, with no residual gauge freedom anywhere.
    """
    g = partner_exact(u, F, primes)
    if g is None:
        return None
    J = jac6(list(u) + list(g))
    if zdeg(J) != 12:
        return None
    return g, J


def lcm_denominator(f: dict) -> int:
    """Least common multiple of the denominators of the coefficients of a rational form."""
    L = 1
    for c in f.values():
        d = c.denominator if isinstance(c, Fraction) else 1
        L = L * d // _gcd(L, d)
    return L


def partner_exact(u: list[dict], F: dict, primes: list[int]):
    """The canonical partner triple of a complete intersection: solve F = sum_i u_i g_i over Q.

    Deterministic: the particular solution of the reduced row echelon form of the expanded system,
    so the same net always yields the same partner and therefore the same Jacobian determinant.
    """
    cols, lab = ideal_columns(u, 6)
    coeff = solve_exact(cols, F, 6, primes)
    if coeff is None:
        return None
    g = [dict() for _ in u]
    for c, (j, m) in zip(coeff, lab):
        if c:
            g[j] = zadd(g[j], {m: c})
    return g
