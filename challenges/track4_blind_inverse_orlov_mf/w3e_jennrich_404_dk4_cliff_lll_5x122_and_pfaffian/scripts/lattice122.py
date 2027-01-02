#!/usr/bin/env python3
"""lattice122.py: the integer lattice C_6 cap Z^462 of five rational (1,2,2) atoms, and LLL.

C_6 is the space of sextics containing the five surfaces Z_a = V(l_a, q_a1, q_a2).  Modulo a prime
it is the null space of the stacked orthogonal complements of the five degree 6 ideal pieces, and
its reduced row echelon basis is an invariant of the subspace, so the bases at many 31 bit primes
are reductions of one rational basis.  CRT plus half modulus rational reconstruction returns that
basis exactly once the modulus is large enough; the reconstruction is accepted only after it
reduces correctly at two primes that took no part in it.  Clearing denominators row by row gives
an integral basis of a full rank sublattice of C_6 cap Z^462, which LLL then reduces.

The product part of C_6, spanned by Pi S_1 with Pi = l_1 ... l_5 and by (Pi / l_b) q_{b,i}, is 16
dimensional and consists of singular sextics (Wave 3d section 9.1), so a smooth member must have a
nonzero component outside it; `product_part` gives that subspace for the test.
"""
from __future__ import annotations

import random
from fractions import Fraction

import numpy as np

from hlib import (ideal_degree_part, monomials, nullspace_right, pmul, rank_mod, row_space,
                  vec_of)
from qq import crt_pair, rational_reconstruct, zmod

PRIMES31 = [2147483647, 2147483629, 2147483587, 2147483579, 2147483563, 2147483549,
            2147483543, 2147483497, 2147483489, 2147483477, 2147483423, 2147483399,
            2147483353, 2147483323, 2147483269, 2147483249, 2147483237, 2147483179,
            2147483171, 2147483137, 2147483123, 2147483077, 2147483069, 2147483059,
            2147483053, 2147483033, 2147483029, 2147482951, 2147482949, 2147482943,
            2147482937, 2147482921, 2147482877, 2147482873, 2147482867, 2147482859,
            2147482819, 2147482817, 2147482811, 2147482801, 2147482763, 2147482739,
            2147482697, 2147482693, 2147482681, 2147482663, 2147482661, 2147482621,
            2147482591, 2147482583, 2147482577, 2147482507, 2147482501, 2147482481,
            2147482417, 2147482409, 2147482367, 2147482361, 2147482349, 2147482343,
            2147482327, 2147482291, 2147482273, 2147482237, 2147482231, 2147482223,
            2147482121, 2147482093, 2147482091, 2147482081, 2147482063, 2147482021,
            2147481997, 2147481967, 2147481949, 2147481937, 2147481907, 2147481901,
            2147481899, 2147481887, 2147481863, 2147481853, 2147481827, 2147481811]


def c6_mod(atoms, p: int) -> np.ndarray:
    """RREF basis of C_6 modulo p, for atoms given over Z."""
    comps = []
    for u in atoms:
        up = [zmod(f, p) for f in u]
        G = row_space(ideal_degree_part(up, 6, p), p)
        comps.append(nullspace_right(G, p))
    K = nullspace_right(np.vstack(comps) % p, p)
    return row_space(K, p)


def _rref_pivots(R):
    piv = []
    for r in R:
        nz = np.nonzero(r)[0]
        piv.append(int(nz[0]) if nz.size else -1)
    return tuple(piv)


def c6_rational(atoms, primes=PRIMES31, start: int = 4, step: int = 4, log=print):
    """Exact rational RREF basis of C_6 by CRT with a growing prime set, plus the bit heights."""
    mods, used, pivs = [], [], None
    for p in primes:
        R = c6_mod(atoms, p)
        pv = _rref_pivots(R)
        if pivs is None:
            pivs = pv
        elif pv != pivs:
            log(f"    prime {p}: pivot pattern differs, skipped as unlucky")
            continue
        mods.append(R)
        used.append(p)
        if len(used) >= start and (len(used) - start) % step == 0:
            rec = _reconstruct(mods, used)
            if rec is not None:
                # independent check at two fresh primes
                fresh = [q for q in primes if q not in used][:2]
                ok = all(_reduces(rec, c6_mod(atoms, q), q) for q in fresh)
                log(f"    {len(used)} primes ({sum(int(q).bit_length() for q in used)} bit "
                    f"modulus): reconstruction found, fresh prime check {ok}")
                if ok:
                    return rec, used, fresh
            else:
                log(f"    {len(used)} primes ({sum(int(q).bit_length() for q in used)} bit "
                    f"modulus): reconstruction not yet possible")
    return None, used, []


def _reconstruct(mods, primes):
    n, m = mods[0].shape
    res = [[int(x) for x in row] for row in mods[0]]
    M = primes[0]
    for R, p in zip(mods[1:], primes[1:]):
        for i in range(n):
            for j in range(m):
                res[i][j], _ = crt_pair(res[i][j], M, int(R[i, j]), p)
        M *= p
    out = []
    for i in range(n):
        row = []
        for j in range(m):
            v = rational_reconstruct(res[i][j], M)
            if v is None:
                return None
            row.append(v)
        out.append(row)
    return out


def _reduces(rows, Rmod, p):
    for i, row in enumerate(rows):
        for j, v in enumerate(row):
            if (v.numerator - int(Rmod[i, j]) * v.denominator) % p:
                return False
    return True


def integral_rows(rows):
    """Clear denominators of each rational row and remove the content."""
    from math import gcd
    out = []
    for row in rows:
        L = 1
        for v in row:
            L = L * v.denominator // gcd(L, v.denominator)
        ir = [int(v * L) for v in row]
        c = 0
        for x in ir:
            c = gcd(c, abs(x))
        out.append([x // c for x in ir] if c > 1 else ir)
    return out


def lll_reduce(rows, delta: str = "3/4"):
    from sympy.polys.matrices import DomainMatrix
    from sympy import ZZ, QQ
    Dm = DomainMatrix([[ZZ(int(x)) for x in r] for r in rows], (len(rows), len(rows[0])), ZZ)
    red = Dm.lll(delta=QQ(delta))
    return [[int(x) for x in r] for r in red.to_list()]


def product_part(atoms):
    """The 16 dimensional product subspace of C_6 over Z: Pi S_1 and (Pi / l_b) q_{b,i}."""
    from qq import zmul
    ls = [u[0] for u in atoms]
    Pi = {(0,) * 6: 1}
    for l in ls:
        Pi = zmul(Pi, l)
    forms = []
    for i in range(6):
        e = [0] * 6
        e[i] = 1
        forms.append(zmul(Pi, {tuple(e): 1}))
    for b in range(len(atoms)):
        rest = {(0,) * 6: 1}
        for a, l in enumerate(ls):
            if a != b:
                rest = zmul(rest, l)
        for q in atoms[b][1:]:
            forms.append(zmul(rest, q))
    return forms


def height_bits(rows) -> int:
    best = 0
    for r in rows:
        for x in r:
            if isinstance(x, Fraction):
                best = max(best, abs(x.numerator).bit_length(), x.denominator.bit_length())
            else:
                best = max(best, abs(int(x)).bit_length())
    return best


# ---------------------------------------------------------------------------------------
# saturation: the full lattice C_6 cap Z^462 from the rational RREF basis
# ---------------------------------------------------------------------------------------
def _xgcd(a: int, b: int):
    x0, x1, y0, y1 = 1, 0, 0, 1
    while b:
        q, a, b = a // b, b, a % b
        x0, x1 = x1, x0 - q * x1
        y0, y1 = y1, y0 - q * y1
    return a, x0, y0


def hnf_mod(gens: list[list[int]], n: int, D: int) -> list[list[int]]:
    """Upper triangular basis of the lattice spanned by gens together with D Z^n."""
    H = [[(D if i == j else 0) for j in range(n)] for i in range(n)]
    for v0 in gens:
        v = [x % D for x in v0]
        for i in range(n):
            if v[i] == 0:
                continue
            h = H[i]
            g, a, b = _xgcd(h[i], v[i])
            ci, cv = h[i] // g, v[i] // g
            newh = [(a * h[j] + b * v[j]) % D for j in range(n)]
            newv = [(cv * h[j] - ci * v[j]) % D for j in range(n)]
            newh[i] = g
            H[i] = newh
            v = newv
            v[i] = 0
            if not any(v):
                break
    # keep every diagonal entry a divisor of D, which it already is
    return H


def saturate(rows: list[list[Fraction]]):
    """Integral basis of span_Q(rows) cap Z^n for a rational RREF basis `rows`.

    Writing the basis as [I | R'] on the pivot columns, an integer vector of the span is y R with
    y in Z^r and y R' integral, so y runs over the dual of the lattice M generated by Z^r and the
    columns of R'.  With D the common denominator, D M is generated by D e_i and the columns of
    D R', an upper triangular basis H comes from a Hermite reduction modulo D, and the dual basis
    is D H^{-T}.
    """
    from math import gcd
    r, n = len(rows), len(rows[0])
    piv = []
    for row in rows:
        j = next(j for j, v in enumerate(row) if v != 0)
        piv.append(j)
    D = 1
    for row in rows:
        for v in row:
            D = D * v.denominator // gcd(D, v.denominator)
    nonpiv = [j for j in range(n) if j not in set(piv)]
    gens = [[int(rows[i][j] * D) for i in range(r)] for j in nonpiv]
    H = hnf_mod(gens, r, D)
    # dual basis D H^{-T}: solve H^T Y^T = D I for the upper triangular H
    Hf = [[Fraction(x) for x in row] for row in H]
    inv = [[Fraction(0)] * r for _ in range(r)]          # inverse of H (upper triangular)
    for j in range(r):
        inv[j][j] = Fraction(1) / Hf[j][j]
        for i in range(j - 1, -1, -1):
            s = sum(Hf[i][k] * inv[k][j] for k in range(i + 1, j + 1))
            inv[i][j] = -s / Hf[i][i]
    Y = [[D * inv[j][i] for j in range(r)] for i in range(r)]     # rows of D H^{-T}
    out = []
    for yrow in Y:
        assert all(x.denominator == 1 for x in yrow), "dual basis not integral"
        vec = [Fraction(0)] * n
        for i, yi in enumerate(yrow):
            if yi:
                for j in range(n):
                    if rows[i][j]:
                        vec[j] += yi * rows[i][j]
        assert all(x.denominator == 1 for x in vec), "saturated vector not integral"
        out.append([int(x) for x in vec])
    return out, {"common_denominator_bits": D.bit_length(),
                 "index_bits": sum(int(H[i][i]).bit_length() for i in range(r))}
