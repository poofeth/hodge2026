#!/usr/bin/env python3
"""w6lib.py: exact integer tools for the weighted Fano fourfold W_6 = X / tau inside P(1^5, 2).

Coordinates on P(1^5, 2): x0..x4 (weight 1) and w (weight 2).  A weighted form G of weighted
degree 6 is a dict {(a0, a1, a2, a3, a4, b): coeff} with a0 + ... + a4 + 2 b = 6.  The sextic
fourfold is X = {F = G(x0, .., x4, x5^2) = 0} in P^5 and tau(x5) = -x5.

Rational curves of weighted degree e: x_i = L_i(s, t) binary forms of degree e, w = Q(s, t) of
degree 2e.  Incidence: G(L(s, t), Q(s, t)) == 0 as a binary form of degree 6e.
Everything here is exact over Z (Python integers); reductions mod p happen in the verifiers.
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction


def weighted_monomials(deg: int = 6, even_vars: tuple[int, ...] = (3, 4)) -> list[tuple[int, ...]]:
    """Monomials x0^a0..x4^a4 w^b of weighted degree deg with a_i even for i in even_vars."""
    out = []
    for b in range(deg // 2 + 1):
        rem = deg - 2 * b
        for a in itertools.product(range(rem + 1), repeat=5):
            if sum(a) != rem:
                continue
            if any(a[i] % 2 for i in even_vars):
                continue
            out.append(tuple(a) + (b,))
    return out


# ---- univariate integer polynomials in t (lists, low to high) ----
def umul(a: list[int], b: list[int]) -> list[int]:
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def uadd(a: list[int], b: list[int], cb: int = 1) -> list[int]:
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + cb * (b[i] if i < len(b) else 0) for i in range(n)]


def upow_cache(base: list[int], emax: int) -> list[list[int]]:
    pw = [[1]]
    for _ in range(emax):
        pw.append(umul(pw[-1], base))
    return pw


def binary_to_affine(coeffs_st: list[int]) -> list[int]:
    """Binary form sum c_j s^(n-j) t^j -> affine polynomial in t (s = 1)."""
    return list(coeffs_st)


def eval_G_on_curve(G: dict, L: list[list[int]], Q: list[int], deg_t: int) -> list[int]:
    """G(L_0(t), ..., L_4(t), Q(t)) as a polynomial in t, padded to length deg_t + 1."""
    emax = 6
    pL = [upow_cache(Li, emax) for Li in L]
    pQ = upow_cache(Q, 3)
    acc: list[int] = []
    for mon, c in G.items():
        if c == 0:
            continue
        term = [c]
        for i in range(5):
            if mon[i]:
                term = umul(term, pL[i][mon[i]])
        if mon[5]:
            term = umul(term, pQ[mon[5]])
        acc = uadd(acc, term)
    acc = acc + [0] * (deg_t + 1 - len(acc))
    return acc[: deg_t + 1] if all(x == 0 for x in acc[deg_t + 1:]) else acc


def dG(G: dict, var: int) -> dict:
    """Partial derivative of G with respect to x_var (var < 5) or w (var == 5)."""
    out = {}
    for mon, c in G.items():
        if mon[var]:
            m = list(mon)
            m[var] -= 1
            out[tuple(m)] = out.get(tuple(m), 0) + c * mon[var]
    return {m: c for m, c in out.items() if c}


def eval_weighted(G: dict, L: list[list[int]], Q: list[int]) -> list[int]:
    """Same as eval_G_on_curve but for arbitrary weighted degree (no padding)."""
    pL = [upow_cache(Li, 6) for Li in L]
    pQ = upow_cache(Q, 3)
    acc: list[int] = []
    for mon, c in G.items():
        term = [c]
        for i in range(5):
            if mon[i]:
                term = umul(term, pL[i][mon[i]])
        if mon[5]:
            term = umul(term, pQ[mon[5]])
        acc = uadd(acc, term)
    return acc


def coeff_vector(poly: list[int], lo: int, hi: int) -> list[int]:
    return [(poly[k] if k < len(poly) else 0) for k in range(lo, hi + 1)]


def incidence_matrix(mons: list[tuple[int, ...]], L: list[list[int]], Q: list[int], e: int) -> list[list[int]]:
    """Rows: coefficients t^0..t^{6e} of G(L, Q); columns: G monomials.  M g = 0 <=> curve in W_G."""
    cols = []
    for mon in mons:
        col = eval_G_on_curve({mon: 1}, L, Q, 6 * e)
        cols.append(coeff_vector(col, 0, 6 * e))
    return [[cols[j][i] for j in range(len(mons))] for i in range(6 * e + 1)]


def fraction_nullspace(M: list[list[int]]) -> list[list[Fraction]]:
    rows = [[Fraction(x) for x in r] for r in M]
    n = len(rows[0])
    piv = []
    r = 0
    for c in range(n):
        sel = None
        for i in range(r, len(rows)):
            if rows[i][c] != 0:
                sel = i
                break
        if sel is None:
            continue
        rows[r], rows[sel] = rows[sel], rows[r]
        inv = 1 / rows[r][c]
        rows[r] = [x * inv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                f = rows[i][c]
                rows[i] = [a - f * b for a, b in zip(rows[i], rows[r])]
        piv.append(c)
        r += 1
        if r == len(rows):
            break
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        x = [Fraction(0)] * n
        x[f] = Fraction(1)
        for i, c in enumerate(piv):
            x[c] = -rows[i][f]
        basis.append(x)
    return basis, piv


def int_rank_mod(M: list[list[int]], p: int) -> int:
    A = [[x % p for x in r] for r in M]
    rank = 0
    ncols = len(A[0]) if A else 0
    for c in range(ncols):
        sel = None
        for i in range(rank, len(A)):
            if A[i][c]:
                sel = i
                break
        if sel is None:
            continue
        A[rank], A[sel] = A[sel], A[rank]
        inv = pow(A[rank][c], p - 2, p)
        A[rank] = [(x * inv) % p for x in A[rank]]
        for i in range(len(A)):
            if i != rank and A[i][c]:
                f = A[i][c]
                A[i] = [(a - f * b) % p for a, b in zip(A[i], A[rank])]
        rank += 1
    return rank


def int_det(M: list[list[int]]) -> int:
    """Exact integer determinant via fraction-free Bareiss elimination."""
    A = [list(r) for r in M]
    n = len(A)
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            sel = None
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    sel = i
                    break
            if sel is None:
                return 0
            A[k], A[sel] = A[sel], A[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def curve_jacobian_through_point(G: dict, L: list[list[int]], Q: list[int], e: int) -> list[list[int]]:
    """Jacobian of the coefficients t^1..t^{6e} of G(f(t)) with respect to the free coefficients of f
    (all coefficients of L_i and Q except the constant terms, which fix f(0) = pt0).
    Columns: L_i coefficient of t^k (k = 1..e) for i = 0..4, then Q coefficient of t^j (j = 1..2e)."""
    Gx = [dG(G, i) for i in range(5)]
    Gw = dG(G, 5)
    gx_t = [eval_weighted(g, L, Q) for g in Gx]
    gw_t = eval_weighted(Gw, L, Q)
    cols = []
    for i in range(5):
        for k in range(1, e + 1):
            cols.append(coeff_vector([0] * k + gx_t[i], 1, 6 * e))
    for j in range(1, 2 * e + 1):
        cols.append(coeff_vector([0] * j + gw_t, 1, 6 * e))
    return [[cols[c][r] for c in range(len(cols))] for r in range(6 * e)]


def full_tangent_matrix(G: dict, Lb: list[list[int]], Qb: list[int], e: int) -> list[list[int]]:
    """Linearisation of G(L(s,t), Q(s,t)) == 0 in all (5 (e+1) + 2e + 1) coefficients of the
    binary forms (affine t-model, s = 1): rows t^0..t^{6e}."""
    Gx = [dG(G, i) for i in range(5)]
    Gw = dG(G, 5)
    gx_t = [eval_weighted(g, Lb, Qb) for g in Gx]
    gw_t = eval_weighted(Gw, Lb, Qb)
    cols = []
    for i in range(5):
        for k in range(0, e + 1):
            cols.append(coeff_vector([0] * k + gx_t[i], 0, 6 * e))
    for j in range(0, 2 * e + 1):
        cols.append(coeff_vector([0] * j + gw_t, 0, 6 * e))
    return [[cols[c][r] for c in range(len(cols))] for r in range(6 * e + 1)]


def sextic_from_weighted(G: dict) -> dict:
    """F(x0..x5) = G(x0..x4, x5^2) as {6-exponent tuple: coeff}."""
    return {tuple(m[:5]) + (2 * m[5],): c for m, c in G.items() if c}


def quantum_period_coefficients(nmax: int = 4) -> dict:
    """G_W(t) = exp(-c1 t) * sum_d (6d)! / ((d!)^5 (2d)!) t^d for W_6 in P(1^5, 2) (index 1).
    Returns exact rational coefficients; c_2 is the 1-point invariant <[pt]>_{0,1,2} = #conics
    through a general point (quantum Lefschetz for weighted hypersurfaces, Coates-Corti-Galkin-Kasprzyk)."""
    a = [Fraction(math.factorial(6 * d), math.factorial(d) ** 5 * math.factorial(2 * d)) for d in range(nmax + 1)]
    c1 = a[1]
    # exp(-c1 t) series
    ex = [Fraction((-c1) ** k, math.factorial(k)) for k in range(nmax + 1)]
    g = [sum(ex[k] * a[d - k] for k in range(d + 1)) for d in range(nmax + 1)]
    return {"I_coeffs": [str(x) for x in a], "G_coeffs": [str(x) for x in g], "c1": str(c1)}
