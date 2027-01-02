#!/usr/bin/env python3
"""All Q-rational split surfaces of the family F = sum_{i<6} u_i^3 on a sextic fourfold in P^5.

Setup. u_4 = x_4^2, u_5 = x_5^2 and u_0, ..., u_3 are quadrics in x_0, ..., x_3, so
F = G(x_0..x_3) + x_4^6 + x_5^6 and the Jacobian ring of F is a tensor product.

For a pairing of {0..5} into three pairs (i_l, j_l) the identity
    F = sum_l z_l q_l,    z_l = u_{i_l} + u_{j_l},    q_l = u_{i_l}^2 - u_{i_l} u_{j_l} + u_{j_l}^2
puts V(z_1, z_2, z_3) on X, and the same holds after any invertible change of basis of the generators
with the inverse transpose applied to the cofactors. This module finds every element of the span
<z_1, z_2, z_3> whose quadratic form has rank at most two and factors over Q into two linear forms,
using exact integer arithmetic only:

  * each element of the span is (a combination of u_0..u_3) + alpha x_4^2 + beta x_5^2, and the
    symmetric matrix is block diagonal, so its rank is the rank of the four variable block plus the
    number of nonzero coefficients among alpha and beta;
  * rank at most two with alpha and beta both nonzero needs the four variable block to vanish, which
    is a linear system;
  * rank at most two with exactly one of them nonzero needs the four variable block to have rank at
    most one, that is to be a multiple of a square, which is tested on a pencil by taking the greatest
    common divisor of the two by two minors as binary forms;
  * rank at most two with both zero is a point of the span where the four variable block itself has
    rank at most two.
A rank two form factors over Q exactly when, after diagonalising, the product of the two nonzero
eigenvalues is minus a square; the factorisation is produced explicitly and verified.

Two independent split elements give four (1,1,2) surfaces, one gives two (1,2,2) surfaces, and the
complete intersection itself is always available as a (2,2,2) surface.
"""
import argparse
import itertools
import json
import random
import sys
from fractions import Fraction as Fr

NV = 6


def mons(d, nv=NV):
    out = []

    def rec(v, rem, cur):
        if v == nv - 1:
            out.append(tuple(cur + [rem]))
            return
        for e in range(rem, -1, -1):
            rec(v + 1, rem - e, cur + [e])
    rec(0, d, [])
    return out


MON = {d: mons(d) for d in range(0, 13)}
IDX = {d: {m: i for i, m in enumerate(MON[d])} for d in MON}


class Poly:
    __slots__ = ("d", "c")

    def __init__(self, d, c=None):
        self.d = d
        self.c = list(c) if c is not None else [0] * len(MON[d])

    def __add__(self, o):
        return Poly(self.d, [a + b for a, b in zip(self.c, o.c)])

    def __sub__(self, o):
        return Poly(self.d, [a - b for a, b in zip(self.c, o.c)])

    def __mul__(self, o):
        if isinstance(o, (int, Fr)):
            return Poly(self.d, [a * o for a in self.c])
        R = Poly(self.d + o.d)
        MA, MB, ID = MON[self.d], MON[o.d], IDX[self.d + o.d]
        for i, a in enumerate(self.c):
            if not a:
                continue
            ma = MA[i]
            for j, b in enumerate(o.c):
                if not b:
                    continue
                mb = MB[j]
                R.c[ID[tuple(ma[t] + mb[t] for t in range(NV))]] += a * b
        return R

    __rmul__ = __mul__

    def is_zero(self):
        return all(x == 0 for x in self.c)


def quad_from_matrix(A):
    """The quadric of a symmetric matrix with the convention q = sum_{i<=j} ..."""
    q = Poly(2)
    for i in range(NV):
        for j in range(i, NV):
            m = [0] * NV
            m[i] += 1
            m[j] += 1
            v = A[i][i] if i == j else 2 * A[i][j]
            if v:
                q.c[IDX[2][tuple(m)]] += v // 2 if i == j else v // 2 * 0 + A[i][j] * 2 // 2
    return q


def sym_matrix(q):
    """Half of the Hessian: q(x) = x^T A x with A symmetric and rational entries."""
    A = [[Fr(0)] * NV for _ in range(NV)]
    for i, a in enumerate(q.c):
        if not a:
            continue
        m = MON[2][i]
        idxs = [t for t in range(NV) for _ in range(m[t])]
        if idxs[0] == idxs[1]:
            A[idxs[0]][idxs[0]] += Fr(a)
        else:
            A[idxs[0]][idxs[1]] += Fr(a, 2)
            A[idxs[1]][idxs[0]] += Fr(a, 2)
    return A


def mat_rank(A):
    B = [[Fr(x) for x in row] for row in A]
    n, m = len(B), len(B[0])
    r = 0
    for c in range(m):
        p = next((i for i in range(r, n) if B[i][c] != 0), None)
        if p is None:
            continue
        B[r], B[p] = B[p], B[r]
        pv = B[r][c]
        B[r] = [x / pv for x in B[r]]
        for i in range(n):
            if i != r and B[i][c] != 0:
                f = B[i][c]
                B[i] = [x - f * y for x, y in zip(B[i], B[r])]
        r += 1
    return r


def square_root_of_rational(x):
    """sqrt(x) as a Fraction when x is a square of a rational, else None."""
    if x < 0:
        return None
    n, d = x.numerator, x.denominator
    rn = int(n ** 0.5)
    while rn * rn > n:
        rn -= 1
    while (rn + 1) * (rn + 1) <= n:
        rn += 1
    rd = int(d ** 0.5)
    while rd * rd > d:
        rd -= 1
    while (rd + 1) * (rd + 1) <= d:
        rd += 1
    if rn * rn == n and rd * rd == d:
        return Fr(rn, rd)
    return None


def factor_rank2(q):
    """Factor a rank two quadric into two rational linear forms, or return None.

    Diagonalise by completing squares: q = a1 l1^2 + a2 l2^2 with l1, l2 rational linear forms.
    Then q factors over Q iff -a1 a2 is a square, and q = a1 (l1 - t l2)(l1 + t l2) with t^2 = -a2/a1.
    """
    A = sym_matrix(q)
    n = NV
    # congruence diagonalisation over Q
    M = [[A[i][j] for j in range(n)] for i in range(n)]
    T = [[Fr(1 if i == j else 0) for j in range(n)] for i in range(n)]   # rows: new basis in old coords
    diag = []
    used = []
    for _ in range(n):
        p = next((i for i in range(n) if i not in used and M[i][i] != 0), None)
        if p is None:
            # all remaining diagonal entries vanish: look for an off diagonal pivot
            pr = None
            for i in range(n):
                if i in used:
                    continue
                for j in range(n):
                    if j in used or j == i:
                        continue
                    if M[i][j] != 0:
                        pr = (i, j)
                        break
                if pr:
                    break
            if pr is None:
                break
            i, j = pr
            # replace basis vector i by i + j, which makes the diagonal entry nonzero
            for k in range(n):
                M[i][k] += M[j][k]
            for k in range(n):
                M[k][i] += M[k][j]
            T[i] = [T[i][k] + T[j][k] for k in range(n)]
            p = i
        used.append(p)
        diag.append((p, M[p][p]))
        for i in range(n):
            if i in used or M[i][p] == 0:
                continue
            f = M[i][p] / M[p][p]
            for k in range(n):
                M[i][k] -= f * M[p][k]
            for k in range(n):
                M[k][i] -= f * M[k][p]
            T[i] = [T[i][k] - f * T[p][k] for k in range(n)]
    nz = [(p, v) for p, v in diag if v != 0]
    if len(nz) != 2:
        return None
    (p1, a1), (p2, a2) = nz
    t = square_root_of_rational(-a2 / a1)
    if t is None:
        return None
    # the linear forms: q = a1 l1^2 + a2 l2^2 where l_i are the dual basis rows of T^{-1}
    Tin = invert(T)
    l1 = [Tin[k][p1] for k in range(n)]
    l2 = [Tin[k][p2] for k in range(n)]
    L1 = lin([l1[k] - t * l2[k] for k in range(n)])
    L2 = lin([(l1[k] + t * l2[k]) * a1 for k in range(n)])
    prod = L1 * L2
    if not (prod - q).is_zero():
        return None
    return clear_denoms(L1, L2, q)


def clear_denoms(L1, L2, q):
    """Scale the two factors so that both are primitive integer forms and the product is q."""
    from math import gcd
    def den(p):
        d = 1
        for x in p.c:
            d = d * Fr(x).denominator // gcd(d, Fr(x).denominator)
        return d
    d1, d2 = den(L1), den(L2)
    A = Poly(1, [int(x * d1) for x in L1.c])
    B = Poly(1, [Fr(x) * d2 for x in L2.c])
    g1 = 0
    for x in A.c:
        g1 = gcd(g1, abs(int(x)))
    if g1 > 1:
        A = Poly(1, [int(x) // g1 for x in A.c])
    # rescale B so that A * B = q exactly
    scale = Fr(d1 * g1, d2)
    B = Poly(1, [x * scale for x in B.c])
    B = Poly(1, [x for x in B.c])
    if any(Fr(x).denominator != 1 for x in B.c):
        return None
    B = Poly(1, [int(x) for x in B.c])
    if not (A * B - q).is_zero():
        return None
    return A, B


def invert(T):
    n = len(T)
    A = [[Fr(T[i][j]) for j in range(n)] + [Fr(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next((i for i in range(c, n) if A[i][c] != 0), None)
        if p is None:
            raise ValueError("singular")
        A[c], A[p] = A[p], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[c])]
    return [[A[i][n + j] for j in range(n)] for i in range(n)]


def lin(coeffs):
    p = Poly(1)
    for i, a in enumerate(coeffs):
        if a:
            m = [0] * NV
            m[i] = 1
            p.c[IDX[1][tuple(m)]] = a
    return p


def var(i):
    return lin([1 if t == i else 0 for t in range(NV)])


def pairings():
    out = []
    items = [0, 1, 2, 3, 4, 5]
    for j1 in range(1, 6):
        rest = [t for t in items[1:] if t != j1]
        for k in range(3):
            second = rest[1:][k]
            r2 = [t for t in rest[1:] if t != second]
            out.append([(0, j1), (rest[0], second), (r2[0], r2[1])])
    return out


def span_rank2_elements(Z):
    """Every rational rank two element of the span of three quadrics, as (lambda, factors)."""
    out = []
    mats = [sym_matrix(z) for z in Z]
    # alpha and beta are the x_4^2 and x_5^2 coefficients
    ab = [(mats[t][4][4], mats[t][5][5]) for t in range(3)]
    # mixed x_4 x_5 terms never occur in this family
    cands = []
    # case both alpha and beta zero: two linear conditions
    sol = solve_linear_rows([[ab[t][0] for t in range(3)], [ab[t][1] for t in range(3)]])
    cands.extend(sol)
    # case alpha nonzero, beta zero, and the mirror: one linear condition leaves a pencil
    for which in (0, 1):
        rows = [[ab[t][which] for t in range(3)]]
        basis = kernel_basis(rows)
        if len(basis) == 2:
            cands.extend(pencil_rank_le1(basis, Z, 1 - which))
    # case both nonzero: the four variable block must vanish
    cands.extend(block_zero(Z))
    seen = []
    for lam in cands:
        lam = normalise(lam)
        if lam is None or lam in seen:
            continue
        seen.append(lam)
        q = Z[0] * lam[0] + Z[1] * lam[1] + Z[2] * lam[2]
        if q.is_zero():
            continue
        if mat_rank(sym_matrix(q)) > 2:
            continue
        f = factor_rank2(q)
        out.append((lam, f, q))
    return out


def normalise(lam):
    from math import gcd
    d = 1
    for x in lam:
        d = d * Fr(x).denominator // gcd(d, Fr(x).denominator)
    v = [int(Fr(x) * d) for x in lam]
    g = 0
    for x in v:
        g = gcd(g, abs(x))
    if g == 0:
        return None
    v = [x // g for x in v]
    for x in v:
        if x != 0:
            if x < 0:
                v = [-t for t in v]
            break
    return tuple(v)


def solve_linear_rows(rows):
    """Kernel vectors of a system of rows in three unknowns (returns a list of vectors)."""
    return kernel_basis(rows)


def kernel_basis(rows):
    n = 3
    A = [[Fr(x) for x in r] for r in rows]
    piv = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
    free = [c for c in range(n) if c not in piv]
    out = []
    for fc in free:
        v = [Fr(0)] * n
        v[fc] = Fr(1)
        for i, c in enumerate(piv):
            v[c] = -A[i][fc]
        out.append(v)
    return out


def pencil_rank_le1(basis, Z, zero_index):
    """Points of the pencil s b1 + t b2 at which the four variable block has rank at most one.

    Each two by two minor of the block is a binary quadratic in (s, t); the rank is at most one exactly
    where all of them vanish, so the common roots of their greatest common divisor are the points
    wanted. Coefficients are indexed by the power of s, matching the root convention r = s / t.
    """
    B = []
    for b in basis:
        q = Z[0] * b[0] + Z[1] * b[1] + Z[2] * b[2]
        B.append(sym_matrix(q))
    polys = []
    for r1 in range(4):
        for r2 in range(r1 + 1, 4):
            for c1 in range(4):
                for c2 in range(c1 + 1, 4):
                    a0, a1 = B[0][r1][c1], B[1][r1][c1]
                    d0, d1 = B[0][r2][c2], B[1][r2][c2]
                    b0, b1 = B[0][r1][c2], B[1][r1][c2]
                    c0, c1_ = B[0][r2][c1], B[1][r2][c1]
                    p = [a1 * d1 - b1 * c1_,
                         a0 * d1 + a1 * d0 - b0 * c1_ - b1 * c0,
                         a0 * d0 - b0 * c0]
                    if any(x != 0 for x in p):
                        polys.append(p)
    if not polys:
        return [[basis[0][t] for t in range(3)], [basis[1][t] for t in range(3)]]
    g = polys[0]
    for p in polys[1:]:
        g = bin_gcd(g, p)
        if len(g) <= 1:
            break
    out = []
    if len(g) > 1:
        for (s, t) in bin_roots(g):
            out.append([basis[0][k] * s + basis[1][k] * t for k in range(3)])
    # the point t = 0 is a root of the homogeneous form exactly when every minor has zero s^2 coefficient
    if all(len(p) < 3 or p[2] == 0 for p in polys):
        out.append([basis[0][k] for k in range(3)])
    if all(p[0] == 0 for p in polys):
        out.append([basis[1][k] for k in range(3)])
    return out


def bin_gcd(a, b):
    a = trim(a)
    b = trim(b)
    while b:
        a, b = b, trim(bin_mod(a, b))
    return a


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def bin_mod(a, b):
    a = list(a)
    while len(a) >= len(b) and a:
        f = Fr(a[-1]) / b[-1]
        sh = len(a) - len(b)
        for i in range(len(b)):
            a[sh + i] -= f * b[i]
        a = trim(a)
    return a


def bin_roots(p):
    """Rational roots (s:t) of a binary form given by coefficients of s^k t^(n-k) ... here p is in the
    dehomogenised variable r = s/t with p[i] the coefficient of r^i."""
    p = trim(p)
    if not p:
        return []
    out = []
    # r = infinity corresponds to t = 0
    deg = len(p) - 1
    # rational root test on the integer primitive form
    from math import gcd
    d = 1
    for x in p:
        d = d * Fr(x).denominator // gcd(d, Fr(x).denominator)
    ip = [int(Fr(x) * d) for x in p]
    g = 0
    for x in ip:
        g = gcd(g, abs(x))
    if g:
        ip = [x // g for x in ip]
    lead, const = ip[-1], ip[0]
    if const == 0:
        out.append((0, 1))
    def divisors(n):
        n = abs(n)
        ds = []
        i = 1
        while i * i <= n:
            if n % i == 0:
                ds.append(i)
                ds.append(n // i)
            i += 1
        return sorted(set(ds))
    if const != 0 and lead != 0:
        for a in divisors(const):
            for b in divisors(lead):
                for sgn in (1, -1):
                    r = Fr(sgn * a, b)
                    if sum(Fr(c) * r ** i for i, c in enumerate(ip)) == 0:
                        out.append((r.numerator, r.denominator))
    return list(dict.fromkeys(out))


def block_zero(Z):
    rows = []
    for i in range(4):
        for j in range(i, 4):
            rows.append([sym_matrix(Z[t])[i][j] for t in range(3)])
    return kernel_basis(rows)


def build_surfaces(u, F, verbose=False):
    x4, x5 = var(4), var(5)
    surfaces = []
    stats = {"pairings": 0, "with_two_splits": 0, "with_one_split": 0, "plane_alarm": 0}
    for pr in pairings():
        stats["pairings"] += 1
        Z = [u[pr[t][0]] + u[pr[t][1]] for t in range(3)]
        Q = [u[pr[t][0]] * u[pr[t][0]] - u[pr[t][0]] * u[pr[t][1]] + u[pr[t][1]] * u[pr[t][1]] for t in range(3)]
        chk = Z[0] * Q[0] + Z[1] * Q[1] + Z[2] * Q[2]
        assert (chk - F).is_zero(), "pairing identity failed"
        r2 = span_rank2_elements(Z)
        # the plane alarm counts independent rank two elements over the algebraic closure, where every
        # rank two quadric splits; three of them put a plane on X
        rowsall = []
        for lam, fac, q in r2:
            test = rowsall + [list(lam)]
            if mat_rank([[Fr(x) for x in r] for r in test]) > len(rowsall):
                rowsall = test
        if len(rowsall) >= 3:
            stats["plane_alarm"] += 1
            continue
        # independence of the lambda vectors, now only those that factor over Q
        keep = []
        rows = []
        for lam, fac, q in r2:
            if fac is None:
                continue
            test = rows + [list(lam)]
            if mat_rank([[Fr(x) for x in r] for r in test]) > len(rows):
                rows = test
                keep.append((lam, fac, q))
        if len(keep) == 2:
            stats["with_two_splits"] += 1
        elif len(keep) == 1:
            stats["with_one_split"] += 1
        # change of basis: the kept lambdas first
        rows = [list(lam) for lam, _, _ in keep]
        for e in range(3):
            if len(rows) == 3:
                break
            cand = rows + [[1 if t == e else 0 for t in range(3)]]
            if mat_rank([[Fr(x) for x in r] for r in cand]) > len(rows):
                rows = cand
        C = [[Fr(x) for x in r] for r in rows]
        Cin = invert(C)
        G = [Z[0] * C[l][0] + Z[1] * C[l][1] + Z[2] * C[l][2] for l in range(3)]
        H = [Q[0] * Cin[0][l] + Q[1] * Cin[1][l] + Q[2] * Cin[2][l] for l in range(3)]
        assert (G[0] * H[0] + G[1] * H[1] + G[2] * H[2] - F).is_zero(), "changed basis identity"
        nk = len(keep)
        for signs in itertools.product(*[[0, 1]] * nk):
            g = []
            h = []
            degs = []
            ok = True
            for l in range(3):
                if l < nk:
                    A, B = keep[l][1]
                    if signs[l]:
                        A, B = B, A
                    if not (A * B - G[l]).is_zero():
                        ok = False
                        break
                    g.append(A)
                    h.append(B * H[l])
                    degs.append(1)
                else:
                    g.append(G[l])
                    h.append(H[l])
                    degs.append(2)
            if not ok:
                continue
            tot = g[0] * h[0] + g[1] * h[1] + g[2] * h[2]
            if not (tot - F).is_zero():
                continue
            if any(any(Fr(x).denominator != 1 for x in p.c) for p in g + h):
                continue
            surfaces.append({"tag": "p" + "".join("%d%d" % t for t in pr) + "s" + "".join(map(str, signs)),
                             "type": {2: "112", 1: "122", 0: "222"}[nk],
                             "degs": degs, "g": g, "h": h})
    return surfaces, stats


def designed_family(params):
    """The family of the report: two pairing groups each carrying four Q-rational (1,1,2) surfaces.

        A   = x_0 x_1 - M^2 + R^2                  (rank four, the third generator of group one)
        u_0 = -L^2 - g A
        u_1 = -x_0 x_1 - R^2
        u_2 = L^2 + g A + x_0 x_1
        u_3 = (1 - g) A - L^2 - x_0 x_1
    Then u_2 + u_3 = A, u_0 + u_2 = x_0 x_1, u_0 + g A = -L^2 and u_1 + x_0 x_1 = -R^2, so the pairings
    (0,4),(1,5),(2,3) and (1,4),(0,5),(2,3) split along x_4^2 - L^2 and x_5^2 - M'^2 while the pairings
    (1,4),(3,5),(0,2) and (3,4),(1,5),(0,2) split along x_0 x_1 and x_4^2 - R^2.
    """
    L = lin(params["L"] + [0, 0])
    M = lin(params["M"] + [0, 0])
    R = lin(params["R"] + [0, 0])
    g = params["g"]
    x0x1 = var(0) * var(1)
    A = x0x1 - M * M + R * R
    u0 = (L * L) * -1 - A * g
    u1 = x0x1 * -1 - R * R
    u2 = L * L + A * g + x0x1
    u3 = A * (1 - g) - L * L - x0x1
    us = [u0, u1, u2, u3]
    assert (u2 + u3 - A).is_zero()
    assert (u0 + u2 - x0x1).is_zero()
    assert (u0 + A * g + L * L).is_zero()
    assert (u1 + x0x1 + R * R).is_zero()
    return us, {"A_rank": mat_rank(sym_matrix(A))}


def overdetermined_family(Lforms, C):
    """u_i = sum_k C[i][k] L_k^2 for six linear forms L_k in x_0..x_3.

    Six squares span a six dimensional subspace of the ten dimensional space of quadrics in four
    variables, so the four quadrics are not simultaneously diagonalisable in four linear forms, yet
    every combination supported on two of the squares has rank two and factors over Q as soon as minus
    the product of its two coefficients is a square. That is what makes rational splits plentiful here
    while the determinant of the Jacobian of u stays a general sextic rather than a monomial.
    """
    sq = [lin(list(Lf) + [0, 0]) * lin(list(Lf) + [0, 0]) for Lf in Lforms]
    us = []
    for i in range(4):
        q = Poly(2)
        for k in range(len(sq)):
            if C[i][k]:
                q = q + sq[k] * C[i][k]
        us.append(q)
    return us


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--u", default="", help="four quadrics, each 21 integers, separated by semicolons")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--bound", type=int, default=2)
    ap.add_argument("--out", default="")
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--design", default="", help="python dict of design parameters")
    ap.add_argument("--over", default="", help="python dict with six linear forms L and a 4 x 6 matrix C")
    a = ap.parse_args()
    if a.over:
        import ast
        spec = ast.literal_eval(a.over)
        us = overdetermined_family(spec["L"], spec["C"])
    elif a.design:
        import ast
        params = ast.literal_eval(a.design)
        us, info = designed_family(params)
    elif a.u:
        us = []
        for part in a.u.split(";"):
            vals = [int(x) for x in part.split(",")]
            assert len(vals) == len(MON[2]), "each quadric needs %d coefficients" % len(MON[2])
            us.append(Poly(2, vals))
    else:
        rng = random.Random(a.seed)
        us = []
        for _ in range(4):
            c = [0] * len(MON[2])
            for i, m in enumerate(MON[2]):
                if m[4] or m[5]:
                    continue
                c[i] = rng.randint(-a.bound, a.bound)
            us.append(Poly(2, c))
    u = us + [var(4) * var(4), var(5) * var(5)]
    F = Poly(6)
    for i in range(6):
        F = F + u[i] * u[i] * u[i]
    surf, stats = build_surfaces(u, F)
    res = {"stats": stats, "counts": {t: sum(1 for s in surf if s["type"] == t) for t in ("112", "122", "222")},
           "u": [x.c for x in u], "F": F.c, "nsurf": len(surf),
           "surfaces": [{"tag": s["tag"], "type": s["type"], "degs": s["degs"]} for s in surf],
           "degflat": [d for s in surf for d in s["degs"]],
           "gflat": [int(c) for s in surf for p in s["g"] for c in p.c],
           "hflat": [int(c) for s in surf for p in s["h"] for c in p.c]}
    if a.out:
        json.dump(res, open(a.out, "w"))
    if not a.quiet:
        print(json.dumps({"stats": stats, "counts": res["counts"], "nsurf": len(surf)}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())


