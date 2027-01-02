#!/usr/bin/env python3
"""w6quad.py: four-quadric grids on x_5-even sextic fourfolds (Wave 3g, Task 2).  Exact integer arithmetic only
(polynomials are dicts {6-tuple exponent: int}, helpers of lib/w6hexa.py, lib/w6grid.py, lib/w6tri.py).

(A) THE TWELVE-PLANE IDENTITY AND THE SECOND COMPLETE GRID (g144).

Let y_1..y_4 be four independent linear forms in x_0..x_4 and

    b_1 = y_1,                      c_1 = y_2,
    b_2 = y_1 + y_2 - 4 y_4,        c_2 = 3 y_1 + y_2 + 4 y_3 + 4 y_4,
    b_3 = y_1 - y_2 + 2 y_3 - 4 y_4,  c_3 = y_3,
    b_4 = y_1 - y_2 + y_3,          c_4 = 3 y_1 + y_2 + y_3 - 2 y_4,
    b_5 = y_1 + y_2 + y_3 + y_4,    c_5 = y_4,
    b_6 = y_1 + 2 y_3 + y_4,        c_6 = 3 y_1 - 2 y_2 + 4 y_3 - 2 y_4,

    beta_1 = y_1^2 + 2 y_1 y_3 + y_1 y_4 - y_2^2 + 2 y_2 y_3 - y_2 y_4,
    beta_2 = y_1^2 - y_1 y_2 + y_1 y_3 - 3 y_1 y_4 - y_2 y_4 - 4 y_3 y_4 - 4 y_4^2,
    beta_3 = y_1^2 + y_1 y_2 + 3 y_1 y_3 - 4 y_1 y_4 + 2 y_2 y_3 + 2 y_3^2 - 4 y_3 y_4.

THEOREM 34 (twelve-plane identity).   b_1 b_2 b_3 b_4 b_5 b_6 - c_1 c_2 c_3 c_4 c_5 c_6 = beta_1 beta_2 beta_3.
Moreover every beta_k restricted to every one of the twelve hyperplanes is a product of two of the forms of the
OTHER family:  beta_k = lam c_m c_m' mod b_j  with {m, m'} = {m : KMAP[j][m] = k},  and  beta_k = mu b_j b_j' mod c_m
with {j, j'} = {j : KMAP[j][m] = k};  KMAP[j][m] = class(2 j + 2 m + 1 mod 12), classes {1, 11} -> 0, {3, 9} -> 1,
{5, 7} -> 2 (indices j, m = 0..5).  So the codimension-two space V(b_j, c_m) lies on the cone V(beta_k) exactly for
k = KMAP[j][m], every quadric contains 12 of the 36 spaces V(b_j, c_m), and the 36 spaces are partitioned 12 + 12 + 12.

ORIGIN.  In the dual P^3 the twelve planes are the twelve points k P (k in Z/12) of the elliptic curve
E : y^2 + x y + y = x^3 - x^2 - 122 x + 1721 (P = (-9, 49) of order 12) embedded by |4 O| as [1 : x : y : x^2];
b_(j+1) is the point (2 j) P, c_(m+1) the point (2 m + 1) P, in the projective frame in which 0, P, 5 P, 9 P are the
coordinate points and 8 P is (1 : 1 : 1 : 1).  The secant line through u = (2 j) P and w = (2 m + 1) P lies on the
quadric Q_D of the pencil of quadrics through the curve that belongs to the class D = u + w (Q_D = Q_(-D)); the six
odd classes give the three smooth quadrics {1, 11}, {3, 9}, {5, 7}, and beta_k is the dual quadric (adjugate matrix).
Dually the line V(b_j, c_m) of P^3 lies on beta_k, a sextic of the pencil prod b - lam prod c that contains beta_1
contains beta_2 and beta_3 (a quartic through six lines of one ruling of a quadric contains the quadric), and the
identity follows.  elliptic_certificate() recomputes all of this in exact rational arithmetic.

THE SEXTIC.  With rows a_1..a_6 (linear forms in x_0..x_4), an even quadric E = x_5^2 + q_E, nonzero integers kappa_1,
kappa_2, kappa_3 with product kappa (KAPPA, set_kappa) and Q_k = E - kappa_k beta_k:

    F = c_a prod a_i + kappa prod b_j + Q_1 Q_2 Q_3  =  c_a prod a_i + kappa prod c_m + E W,
    W = E^2 - sigma_1 E + sigma_2      (sigma_i the elementary symmetric functions of the kappa_k beta_k),

so X = V(F) is a triple grid on (Q_1, Q_2, Q_3) with the columns b_j (108 surfaces S_k(a_i, b_j) = V(a_i, b_j, Q_k)) AND
a complete grid on the fourth quadric E with the six NEW columns c_m (36 surfaces T(a_i, c_m) = V(a_i, c_m, E)):
144 surfaces.  F(P_5) = 1.  On V(b_j, c_m) the quadrics E and Q_k agree exactly for k = KMAP[j][m]; so T(a, c_m) and
S_k(a', b_j) meet like surfaces on the SAME quadric for that k (-6 if a = a': the common conic; 2 otherwise) and like
surfaces on different quadrics otherwise (4 if a = a', 0 otherwise).  The predicted 144 x 144 matrix has exact rank
75 = 5 * 15 (Theorem 35).  Two conditions for smoothness: the planes V(a_i, a_i') must avoid the lines joining the vertex
to finitely many special points (special_points_y, rows_compatible), and the scalings (1, 1, 1) (equivalently
(-1, -1, -1)) are excluded: for them every V(a_i, a_i') contains a singular point of X (observed modulo small primes).

(B) THE SAME SECOND GRID ON THE TWO COMPLETE ROWS OF THE DETERMINANTAL MEMBER grid16tt, next to the non-Koszul residual R:
see the second half of this file (grid16r, Theorem 36).
"""
from __future__ import annotations

import itertools
import random
import sys
from fractions import Fraction
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import w6hexa as H  # noqa: E402
import w6grid as WG  # noqa: E402
import w6tri as WT  # noqa: E402

X5SQ = WG.X5SQ
add, sub, mul, scale, is_zero = WG.add, WG.sub, WG.mul, WG.scale, WG.is_zero
P5 = (0, 0, 0, 0, 0, 6)
AKEYS = ["a1", "a2", "a3", "a4", "a5", "a6"]
BKEYS = ["b1", "b2", "b3", "b4", "b5", "b6"]
CKEYS = ["c1", "c2", "c3", "c4", "c5", "c6"]
QKEYS = ["Q1", "Q2", "Q3"]

# the twelve planes and the three quadrics in the coordinates y_1..y_4 (see the module docstring)
BY = [(1, 0, 0, 0), (1, 1, 0, -4), (1, -1, 2, -4), (1, -1, 1, 0), (1, 1, 1, 1), (1, 0, 2, 1)]
CY = [(0, 1, 0, 0), (3, 1, 4, 4), (0, 0, 1, 0), (3, 1, 1, -2), (0, 0, 0, 1), (3, -2, 4, -2)]
BETA_Y = [{(0, 0): 1, (0, 2): 2, (0, 3): 1, (1, 1): -1, (1, 2): 2, (1, 3): -1},
          {(0, 0): 1, (0, 1): -1, (0, 2): 1, (0, 3): -3, (1, 3): -1, (2, 3): -4, (3, 3): -4},
          {(0, 0): 1, (0, 1): 1, (0, 2): 3, (0, 3): -4, (1, 2): 2, (2, 2): 2, (2, 3): -4}]
KAPPA = [1, 1, 1]                       # Q_k = E - kappa_k beta_k; the coefficient of prod b (and of prod c) is kappa_1 kappa_2 kappa_3
CLASS_OF = {1: 0, 11: 0, 3: 1, 9: 1, 5: 2, 7: 2}
KMAP = [[CLASS_OF[(2 * j + 2 * m + 1) % 12] for m in range(6)] for j in range(6)]
CURVE = (1, -1, 1, -122, 1721)          # a_1, a_2, a_3, a_4, a_6
POINT12 = (-9, 49)
FRAME = ((0, 1, 5, 9), 8)               # coordinate points and unit point (multiples of P)


def kmap(bkey, ckey):
    return KMAP[BKEYS.index(bkey)][CKEYS.index(ckey)]


def set_kappa(kappa):
    """choose the scalings kappa_k (nonzero integers) of the three quadrics: t_k = kappa_k beta_k, Q_k = E - t_k"""
    global _SPECIAL
    assert len(kappa) == 3 and all(isinstance(k, int) and k != 0 for k in kappa)
    KAPPA[:] = list(kappa)
    _SPECIAL = None


def kappa_prod():
    return KAPPA[0] * KAPPA[1] * KAPPA[2]


def _scaled_mats():
    return [[[KAPPA[k] * x for x in row] for row in _quad4(BETA_Y[k])] for k in range(3)]


# ---------------------------------------------------------------------------------------------------------
# the configuration as forms in x_0..x_4
# ---------------------------------------------------------------------------------------------------------
def default_Y():
    """y_i = x_i, i = 1..4 (the vertex of the three cones is the point (1 : 0 : 0 : 0 : 0))"""
    return [H.lin([0, 1, 0, 0, 0, 0]), H.lin([0, 0, 1, 0, 0, 0]), H.lin([0, 0, 0, 1, 0, 0]), H.lin([0, 0, 0, 0, 1, 0])]


def col_forms(Y):
    B = {BKEYS[j]: add(*[scale(Y[i], BY[j][i]) for i in range(4) if BY[j][i]]) for j in range(6)}
    C = {CKEYS[m]: add(*[scale(Y[i], CY[m][i]) for i in range(4) if CY[m][i]]) for m in range(6)}
    betas = []
    for q in BETA_Y:
        f = {}
        for (i, j), c in q.items():
            f = add(f, scale(mul(Y[i], Y[j]), c))
        betas.append(scale(f, KAPPA[len(betas)]))
    return B, C, betas


def twelve_plane_identity(Y=None):
    """asserts prod b - prod c = beta_1 beta_2 beta_3 (exact); returns the three polynomials"""
    B, C, betas = col_forms(Y or default_Y())
    PB, PC, P3 = mul(*B.values()), mul(*C.values()), mul(*betas)
    assert is_zero(sub(scale(sub(PB, PC), kappa_prod()), P3)), "twelve-plane identity fails"
    return PB, PC, P3


def _lin_vec4(v):
    return [Fraction(x) for x in v]


def _solve(A, b):
    """one solution of A x = b over Q (A: list of rows), or None; A has full column rank in all uses here"""
    n, m = len(A), len(A[0])
    M = [[Fraction(x) for x in A[i]] + [Fraction(b[i])] for i in range(n)]
    piv, r = [], 0
    for c in range(m):
        sel = next((i for i in range(r, n) if M[i][c] != 0), None)
        if sel is None:
            continue
        M[r], M[sel] = M[sel], M[r]
        inv = 1 / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(n):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    if any(all(x == 0 for x in row[:m]) and row[m] != 0 for row in M):
        return None
    x = [Fraction(0)] * m
    for i, c in enumerate(piv):
        x[c] = M[i][m]
    return x


def _quad4(q):
    """symmetric 4 x 4 rational matrix of a quadric given as {(i, j): c}"""
    M = [[Fraction(0)] * 4 for _ in range(4)]
    for (i, j), c in q.items():
        if i == j:
            M[i][i] += c
        else:
            M[i][j] += Fraction(c, 2)
            M[j][i] += Fraction(c, 2)
    return M


def _restrict_to_line(Mq, f, g):
    """binary quadric (A, B, C): restriction of the quadric with matrix Mq to the line V(f, g) of P^3 (f, g 4-vectors)"""
    K = H.left_kernel_Q([[f[i], g[i]] for i in range(4)])[1]
    assert len(K) == 2
    u, v = K

    def bil(a, b):
        return sum(Fraction(a[i]) * Mq[i][j] * b[j] for i in range(4) for j in range(4))
    return bil(u, u), 2 * bil(u, v), bil(v, v)


def tangency_certificate():
    """Exact statements about the configuration in y-coordinates (P^3):
    (i)   beta_k vanishes identically on the line V(b_j, c_m) iff k = KMAP[j][m], and otherwise its restriction to the
          line is a binary quadric with nonzero discriminant (two distinct points);
    (ii)  beta_k = lam c_m c_m' modulo b_j and beta_k = mu b_j b_j' modulo c_m for the two partners given by KMAP;
    (iii) for two different b (or two different c) and k != k' the difference beta_k - beta_k' does not vanish
          identically on the line V(b_j, b_j') (resp. V(c_m, c_m')), and no beta_k vanishes identically there;
    (iv)  no three of the twelve planes pass through a common line (no three of the dual points are collinear)."""
    Mq = [_quad4(q) for q in BETA_Y]
    out = {"lines_on_quadrics": 0, "lines_off_with_two_points": 0, "partner_factorisations": 0, "bb_cc_lines_ok": 0, "collinear_triples": 0, "ok": True}
    for j in range(6):
        for m in range(6):
            for k in range(3):
                A, Bc, C = _restrict_to_line(Mq[k], BY[j], CY[m])
                zero = (A == 0 and Bc == 0 and C == 0)
                if k == KMAP[j][m]:
                    out["lines_on_quadrics"] += int(zero)
                    out["ok"] &= zero
                else:
                    good = (not zero) and (Bc * Bc - 4 * A * C != 0)
                    out["lines_off_with_two_points"] += int(good)
                    out["ok"] &= good
    # (ii): beta_k - lam c_m c_m' in (b_j): solve for lam and a linear cofactor
    mons = [(i, j) for i in range(4) for j in range(i, 4)]

    def qvec(q):
        return [Fraction(q.get(mm, 0)) for mm in mons]

    def prod_lin(f, g):
        q = {}
        for i in range(4):
            for j in range(4):
                if f[i] and g[j]:
                    key = (min(i, j), max(i, j))
                    q[key] = q.get(key, 0) + f[i] * g[j]
        return q
    for (fam, oth, famv, othv, sel) in (("b", "c", BY, CY, lambda j, k: [m for m in range(6) if KMAP[j][m] == k]),
                                        ("c", "b", CY, BY, lambda m, k: [j for j in range(6) if KMAP[j][m] == k])):
        for j in range(6):
            for k in range(3):
                pr = sel(j, k)
                if len(pr) != 2:
                    out["ok"] = False
                    continue
                cols = [qvec(prod_lin(othv[pr[0]], othv[pr[1]]))] + [qvec(prod_lin(famv[j], tuple(int(i == t) for i in range(4)))) for t in range(4)]
                A = [[cols[c][r] for c in range(5)] for r in range(len(mons))]
                x = _solve(A, qvec(BETA_Y[k]))
                good = x is not None and x[0] != 0
                out["partner_factorisations"] += int(good)
                out["ok"] &= good
    for fam in (BY, CY):
        for j, j2 in itertools.combinations(range(6), 2):
            good = True
            for k in range(3):
                A, Bc, C = _restrict_to_line(Mq[k], fam[j], fam[j2])
                good &= not (A == 0 and Bc == 0 and C == 0)
            for k, k2 in itertools.combinations(range(3), 2):
                D = [[Mq[k][i][t] - Mq[k2][i][t] for t in range(4)] for i in range(4)]
                A, Bc, C = _restrict_to_line(D, fam[j], fam[j2])
                good &= not (A == 0 and Bc == 0 and C == 0)
            out["bb_cc_lines_ok"] += int(good)
            out["ok"] &= good
    allv = BY + CY
    for T in itertools.combinations(range(12), 3):
        if WG.rank_Q([list(allv[i]) for i in T]) < 3:
            out["collinear_triples"] += 1
            out["ok"] = False
    out["dependent_quadruples_of_columns"] = sum(1 for T in itertools.combinations(range(12), 4) if WG.rank_Q([list(allv[i]) for i in T]) < 4)
    return out


# ---------------------------------------------------------------------------------------------------------
# the elliptic origin of the configuration (exact rational arithmetic; certificate of Theorem 34)
# ---------------------------------------------------------------------------------------------------------
def _ec_add(P, Q, ainv):
    a1, a2, a3, a4, a6 = ainv
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and y1 + y2 + a1 * x2 + a3 == 0:
        return None
    lam = Fraction(3 * x1 * x1 + 2 * a2 * x1 + a4 - a1 * y1, 2 * y1 + a1 * x1 + a3) if P == Q else Fraction(y2 - y1, x2 - x1)
    x3 = lam * lam + a1 * lam - a2 - x1 - x2
    return (x3, -(lam + a1) * x3 - (y1 - lam * x1) - a3)


def _det(M):
    n = len(M)
    A = [[Fraction(x) for x in r] for r in M]
    det = Fraction(1)
    for c in range(n):
        piv = next((i for i in range(c, n) if A[i][c] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            det = -det
        det *= A[c][c]
        for i in range(c + 1, n):
            f = A[i][c] / A[c][c]
            for j in range(c, n):
                A[i][j] -= f * A[c][j]
    return det


def _adjugate(M):
    n = len(M)
    out = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            minor = [[M[r][c] for c in range(n) if c != i] for r in range(n) if r != j]
            out[i][j] = (-1) ** (i + j) * _det(minor)
    return out


def _primitive(v):
    den = 1
    for x in v:
        d = Fraction(x).denominator
        den = den * d // gcd(den, d)
    w = [int(Fraction(x) * den) for x in v]
    g = 0
    for x in w:
        g = gcd(g, abs(x))
    w = [x // g for x in w]
    s = next(x for x in w if x)
    return [x if s > 0 else -x for x in w]


def elliptic_certificate():
    """Recomputes the configuration from the elliptic curve: the point P has order 12; the twelve points lie on the two
    quadrics q_1 = X_3 X_0 - X_1^2 and q_2 (the Weierstrass equation) of P^3; in the frame FRAME their primitive
    coordinate vectors are BY (even multiples) and CY (odd multiples); the secant through (2 j) P and (2 m + 1) P lies
    on the member M_2 + t M_1 of the pencil with t depending only on the class {n, 12 - n} of n = 2 j + 2 m + 1; the
    three members are smooth, and their adjugates in the frame are proportional to BETA_Y."""
    a1, a2, a3, a4, a6 = CURVE
    pts, R = [None], None
    for _ in range(11):
        R = _ec_add(R, (Fraction(POINT12[0]), Fraction(POINT12[1])), CURVE)
        pts.append(R)
    order12 = _ec_add(R, (Fraction(POINT12[0]), Fraction(POINT12[1])), CURVE) is None and all(p is not None for p in pts[1:]) and len(set(pts[1:])) == 11
    V = [[Fraction(0), Fraction(0), Fraction(0), Fraction(1)] if p is None else [Fraction(1), p[0], p[1], p[0] * p[0]] for p in pts]
    M1 = [[Fraction(0)] * 4 for _ in range(4)]
    M2 = [[Fraction(0)] * 4 for _ in range(4)]

    def setq(M, i, j, c):
        if i == j:
            M[i][i] += Fraction(c)
        else:
            M[i][j] += Fraction(c, 2)
            M[j][i] += Fraction(c, 2)
    setq(M1, 3, 0, 1)
    setq(M1, 1, 1, -1)
    for (i, j, c) in ((2, 2, 1), (1, 2, a1), (2, 0, a3), (1, 3, -1), (3, 0, -a2), (1, 0, -a4), (0, 0, -a6)):
        setq(M2, i, j, c)

    def bil(u, M, w):
        return sum(u[i] * M[i][j] * w[j] for i in range(4) for j in range(4))
    on_curve = all(bil(v, M1, v) == 0 and bil(v, M2, v) == 0 for v in V)
    tcls = {}
    for i in range(0, 12, 2):
        for j in range(1, 12, 2):
            t = -bil(V[i], M2, V[j]) / bil(V[i], M1, V[j])
            tcls.setdefault(t, set()).add((i + j) % 12)
    classes_ok = sorted(tuple(sorted(s)) for s in tcls.values()) == [(1, 11), (3, 9), (5, 7)]
    basis, unit = FRAME
    cols = [V[i] for i in basis]
    s = _solve([[cols[j][i] for j in range(4)] for i in range(4)], V[unit])
    N = [[s[j] * cols[j][i] for j in range(4)] for i in range(4)]                 # columns s_j p_j
    coords = [_primitive(_solve(N, V[k])) for k in range(12)]
    frame_ok = [tuple(coords[2 * j]) for j in range(6)] == BY and [tuple(coords[2 * m + 1]) for m in range(6)] == CY
    adj_ok, smooth = True, True
    for t, cls in tcls.items():
        k = CLASS_OF[min(cls)]
        M = [[M2[i][j] + t * M1[i][j] for j in range(4)] for i in range(4)]
        Mp = [[sum(N[a][i] * M[a][b] * N[b][j] for a in range(4) for b in range(4)) for j in range(4)] for i in range(4)]
        smooth &= _det(Mp) != 0
        adj = _adjugate(Mp)
        target = _quad4(BETA_Y[k])
        ratio = next(adj[i][j] / target[i][j] for i in range(4) for j in range(4) if target[i][j] != 0)
        adj_ok &= ratio != 0 and all(adj[i][j] == ratio * target[i][j] for i in range(4) for j in range(4))
    return {"order_12": bool(order12), "points_on_both_quadrics": bool(on_curve), "secant_classes": {str(t): sorted(s) for t, s in tcls.items()},
            "three_classes": bool(classes_ok), "frame_coordinates_match": bool(frame_ok), "pencil_members_smooth": bool(smooth),
            "adjugates_proportional_to_beta": bool(adj_ok),
            "ok": bool(order12 and on_curve and classes_ok and frame_ok and smooth and adj_ok)}


# ---------------------------------------------------------------------------------------------------------
# the sextic g144
# ---------------------------------------------------------------------------------------------------------
_SPECIAL = None


def _rational_roots_on_line(Mq, f, g):
    """the rational points of the line V(f, g) of P^3_y at which the quadric with matrix Mq vanishes (primitive integer
    vectors); None if the quadric vanishes identically on the line"""
    from math import isqrt
    K = H.left_kernel_Q([[f[i], g[i]] for i in range(4)])[1]
    u, v = K

    def bil(a, b):
        return sum(Fraction(a[i]) * Mq[i][j] * b[j] for i in range(4) for j in range(4))
    A, Bc, C = bil(u, u), 2 * bil(u, v), bil(v, v)               # A s^2 + B s t + C t^2 at the point s u + t v
    if A == 0 and Bc == 0 and C == 0:
        return None
    if A == 0:
        out = [tuple(_primitive(u))]
        if Bc != 0:
            out.append(tuple(_primitive([-C * u[i] + Bc * v[i] for i in range(4)])))
        return sorted(set(out))
    disc = Bc * Bc - 4 * A * C
    if disc < 0:
        return []
    rn, rd = isqrt(disc.numerator), isqrt(disc.denominator)
    if rn * rn != disc.numerator or rd * rd != disc.denominator:
        return []
    r = Fraction(rn, rd)
    return sorted({tuple(_primitive([(-Bc + sg * r) * u[i] + 2 * A * v[i] for i in range(4)])) for sg in (1, -1)})


def _binary_quadric(Mq, u, v):
    def bil(a, b):
        return sum(Fraction(a[i]) * Mq[i][j] * b[j] for i in range(4) for j in range(4))
    return [bil(v, v), 2 * bil(u, v), bil(u, u)]                 # coefficients of t^2, s t, s^2 at the point s u + t v


def _pmul(f, g):
    out = [Fraction(0)] * (len(f) + len(g) - 1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            out[i + j] += x * y
    return out


def _padd(f, g, c=1):
    n = max(len(f), len(g))
    return [(f[i] if i < len(f) else 0) + c * (g[i] if i < len(g) else 0) for i in range(n)]


def _rational_roots_binary(coeffs):
    """rational zeros (s : t) of the binary form sum_i coeffs[i] s^i t^(n-i) (rational coefficients), as pairs of
    coprime integers; None if the form is zero"""
    if all(c == 0 for c in coeffs):
        return None
    den = 1
    for c in coeffs:
        d = Fraction(c).denominator
        den = den * d // gcd(den, d)
    c = [int(Fraction(x) * den) for x in coeffs]
    n = len(c) - 1
    roots = set()
    if c[n] == 0:
        roots.add((1, 0))                                       # t = 0
    if c[0] == 0:
        roots.add((0, 1))                                       # s = 0
    lo = next(i for i in range(n + 1) if c[i] != 0)
    hi = max(i for i in range(n + 1) if c[i] != 0)
    core = c[lo:hi + 1]                                         # core[0] != 0 != core[-1]; zeros with s t != 0
    if len(core) > 1:
        def divisors(m):
            m = abs(m)
            return [d for d in range(1, m + 1) if m % d == 0]
        for pn in divisors(core[0]):
            for qd in divisors(core[-1]):
                if gcd(pn, qd) != 1:
                    continue
                for sg in (1, -1):
                    sv, tv = sg * pn, qd                        # s / t = sv / tv
                    if sum(core[i] * sv ** i * tv ** (len(core) - 1 - i) for i in range(len(core))) == 0:
                        roots.add((sv, tv))
    return sorted(roots)


def _grad_disc_zero(z):
    """does the gradient of disc = sigma_1^2 - 4 sigma_2 (sigma_i the elementary symmetric functions of beta_1, beta_2,
    beta_3) vanish at the point z of P^3_y?"""
    Mq = _scaled_mats()
    val = [sum(Fraction(z[a]) * M[a][b] * z[b] for a in range(4) for b in range(4)) for M in Mq]
    grad = [[2 * sum(M[a][b] * z[b] for b in range(4)) for a in range(4)] for M in Mq]
    s1 = sum(val)
    # d disc = 2 s1 d s1 - 4 d s2,  d s2 = sum_k (s1 - beta_k) d beta_k
    return all(sum((2 * s1 - 4 * (s1 - val[k])) * grad[k][a] for k in range(3)) == 0 for a in range(4))


def special_points_y(with_kinds=False):
    """The points z of P^3_y over which the sextic acquires singular points, or an intersection number changes, as soon
    as a plane V(a, a') of two rows passes through the line joining z to the vertex.  On the line to P_5 over a node
    q = V(a, a', x, x') the sextic is a cubic in E: prod_k (E - beta_k(q)) over a node of the first grid (x, x' two b)
    and E W = E (E^2 - sigma_1 E + sigma_2) over a node of the second grid (x, x' two c).
      (i)   the rational zeros of beta_k - beta_k' on a line V(b_j, b_j') (Q_k and Q_k' vanish together: singular point);
      (ii)  the zeros of beta_k on a line V(b_j, c_m) with k != KMAP[j][m] (they are the points where two b and two c
            meet; E, Q_k and Q_KMAP agree on the line to P_5);
      (iii) the rational zeros of sigma_2 = beta_1 beta_2 + beta_1 beta_3 + beta_2 beta_3 on a line V(c_m, c_m') (E and W
            vanish together: singular point);
      (iv)  the rational zeros of disc = sigma_1^2 - 4 sigma_2 on a line V(c_m, c_m') at which the gradient of disc
            vanishes (W has a double zero and E grad W = 0: singular point).
    Returns the sorted list of primitive integer vectors.  Exact rational arithmetic."""
    global _SPECIAL
    if _SPECIAL is None:
        Mq = _scaled_mats()
        Z = {}
        for j, j2 in itertools.combinations(range(6), 2):
            for k, k2 in itertools.combinations(range(3), 2):
                D = [[Mq[k][a][b] - Mq[k2][a][b] for b in range(4)] for a in range(4)]
                for z in _rational_roots_on_line(D, BY[j], BY[j2]) or []:
                    Z.setdefault(z, set()).add("bb")
        for j in range(6):
            for m in range(6):
                for k in range(3):
                    if k != KMAP[j][m]:
                        for z in _rational_roots_on_line(Mq[k], BY[j], CY[m]) or []:
                            Z.setdefault(z, set()).add("bc")
        for m, m2 in itertools.combinations(range(6), 2):
            u, v = H.left_kernel_Q([[CY[m][i], CY[m2][i]] for i in range(4)])[1]
            bq = [_binary_quadric(M, u, v) for M in Mq]
            s1 = _padd(_padd(bq[0], bq[1]), bq[2])
            s2 = _padd(_padd(_pmul(bq[0], bq[1]), _pmul(bq[0], bq[2])), _pmul(bq[1], bq[2]))
            disc = _padd(_pmul(s1, s1), s2, -4)
            for (sv, tv) in _rational_roots_binary(s2) or []:
                Z.setdefault(tuple(_primitive([sv * u[i] + tv * v[i] for i in range(4)])), set()).add("cc_sigma2")
            for (sv, tv) in _rational_roots_binary(disc) or []:
                z = tuple(_primitive([sv * u[i] + tv * v[i] for i in range(4)]))
                if _grad_disc_zero(z):
                    Z.setdefault(z, set()).add("cc_disc")
        _SPECIAL = {z: sorted(k) for z, k in sorted(Z.items())}
    return dict(_SPECIAL) if with_kinds else sorted(_SPECIAL)


def rows_compatible(a, a2, Z=None):
    """a, a2: coefficient vectors (a_0, .., a_4) of two rows (with y_i = x_i): the plane V(a, a2) of P^4 meets no line
    joining the vertex to a special point, i.e. (a2_0 abar - a_0 abar2) . z != 0 for every special point z"""
    Z = special_points_y() if Z is None else Z
    nu = [a2[0] * a[i + 1] - a[0] * a2[i + 1] for i in range(4)]
    if not any(nu):
        return False
    return all(nu[0] * z[0] + nu[1] * z[1] + nu[2] * z[2] + nu[3] * z[3] != 0 for z in Z)


def make_g144(seed, flo=-3, fhi=3, lo=-2, hi=2):
    """random design with y_i = x_i: rows with coefficients in [flo, fhi], not through the vertex, pairwise compatible
    with the special points (greedy, restarted when it gets stuck), E = x_5^2 + random quadric"""
    rng = random.Random(seed)
    Z = special_points_y()
    A, draws = [], 0
    while len(A) < 6:
        f = WG.rand_lin(rng, flo, fhi)
        v = H.lin_coeffs(f)[:5]
        draws += 1
        if v[0] != 0 and sum(1 for x in v if x) >= 3 and all(rows_compatible(v, H.lin_coeffs(g)[:5], Z) for g in A):
            A.append(f)
            draws = 0
        elif draws > 4000:
            A, draws = [], 0
    E = H.gadd({X5SQ: 1}, WG.rand_quad5(rng, lo, hi))
    ca = rng.choice([1, -1])
    return g144_from_parts(A, default_Y(), E, ca, seed=seed)


def g144_from_parts(A, Y, E, ca, seed=None):
    B, C, betas = col_forms(Y)
    kp = kappa_prod()
    PB, PC, P3 = scale(mul(*B.values()), kp), scale(mul(*C.values()), kp), mul(*betas)
    assert is_zero(sub(sub(PB, PC), P3)), "twelve-plane identity fails"
    Qs = [sub(E, bk) for bk in betas]
    Ad = {AKEYS[i]: A[i] for i in range(6)}
    PA = scale(mul(*A), ca)
    F = add(PA, PB, mul(*Qs))
    s1 = add(*betas)
    s2 = add(mul(betas[0], betas[1]), mul(betas[0], betas[2]), mul(betas[1], betas[2]))
    W = add(mul(E, E), scale(mul(E, s1), -1), s2)
    assert is_zero(sub(add(PA, PC, mul(E, W)), F)), "F != c_a prod a + prod c + E W"
    assert all(mm[5] % 2 == 0 for mm in F), "F is not even in x_5"
    return {"seed": seed, "kind": "g144", "A": Ad, "B": B, "C": C, "Y": list(Y), "betas": betas, "Qs": Qs, "E": E, "W": W, "ca": ca, "cb": kp, "cq": 1,
            "kappa": list(KAPPA), "F": H.gclean(F)}


def g144_surfaces():
    """the 144 surfaces as (name, a_key, column key, quadric key)"""
    out = [(f"S{k+1}({a},{b})", a, b, f"Q{k+1}") for k in range(3) for a in AKEYS for b in BKEYS]
    out += [(f"T({a},{c})", a, c, "E") for a in AKEYS for c in CKEYS]
    return out


def g144_cofactors(con, a_key, c_key, qk):
    """(P_a, P_col, P_Q) with F = a P_a + col P_col + Q P_Q, asserted exactly"""
    A, B, C, Qs = con["A"], con["B"], con["C"], con["Qs"]
    Pa = scale(mul(*[A[x] for x in AKEYS if x != a_key]), con["ca"])
    if qk == "E":
        Pc = scale(mul(*[C[x] for x in CKEYS if x != c_key]), con["cb"])
        chk = add(mul(A[a_key], Pa), mul(C[c_key], Pc), mul(con["E"], con["W"]))
        assert is_zero(sub(chk, con["F"])), f"cofactor identity fails for T({a_key},{c_key})"
        return Pa, Pc, con["W"]
    k = QKEYS.index(qk)
    Pb = scale(mul(*[B[x] for x in BKEYS if x != c_key]), con["cb"])
    PQ = mul(*[Qs[j] for j in range(3) if j != k])
    chk = add(mul(A[a_key], Pa), mul(B[c_key], Pb), mul(Qs[k], PQ))
    assert is_zero(sub(chk, con["F"])), f"cofactor identity fails for S{k+1}({a_key},{c_key})"
    return Pa, Pb, PQ


def same_quadric_g144(c, q, c2, q2, kmap_fn=kmap):
    """do the surfaces with (column, quadric) = (c, q) and (c2, q2) lie on quadrics that agree on V(c, c2)?"""
    if q == q2:
        return True
    if q == "E" and q2 != "E":
        return QKEYS[kmap_fn(c2, c)] == q2
    if q2 == "E" and q != "E":
        return QKEYS[kmap_fn(c, c2)] == q
    return False


def predicted_gram_g144(surfs, kmap_fn=kmap):
    """3 <S', T'> for surfaces (a_key, column key, quadric key) of g144 (forms in general position).  kmap_fn is a
    parameter only for the planted-fault control (a wrong pairing of the secant classes must be rejected)."""
    n = len(surfs)
    G = [[0] * n for _ in range(n)]
    for x in range(n):
        a, c, q = surfs[x]
        for y in range(n):
            a2, c2, q2 = surfs[y]
            share = int(a == a2) + int(c == c2)
            if c == c2:
                G[x][y] = WT.SAME_Q[share] if q == q2 else WT.DIFF_Q[share]
            else:
                G[x][y] = WT.SAME_Q[share] if same_quadric_g144(c, q, c2, q2, kmap_fn) else WT.DIFF_Q[share]
    return G


def g144_lines(surfaces):
    """complete lines of the 144 surfaces (list of dicts name, a, b, q): 24 rows (a, quadric) of six, 24 columns
    (column form, its quadric) of six, 36 planes (a, b_j) of three: 84 relations sum = 2 h^2 or h^2"""
    groups = {}
    for s in surfaces:
        groups.setdefault(("row", s["a"], s["q"]), []).append(s["name"])
        groups.setdefault(("col", s["b"], s["q"]), []).append(s["name"])
        if s["q"] != "E":
            groups.setdefault(("plane", s["a"], s["b"]), []).append(s["name"])
    return {"|".join(k): v for k, v in groups.items() if (k[0] in ("row", "col") and len(v) == 6) or (k[0] == "plane" and len(v) == 3)}


def g144_special_points(con):
    """the points V(a, a', x, x') of P^4 for two rows and two of the twelve column forms (dict label -> point), and the
    list of dependent quadruples"""
    forms = {**con["A"], **con["B"], **con["C"]}
    vec = {k: H.lin_coeffs(forms[k])[:5] for k in forms}
    cols = BKEYS + CKEYS
    pts, bad = {}, []
    for (a, a2) in itertools.combinations(AKEYS, 2):
        for (c, c2) in itertools.combinations(cols, 2):
            pt = WT.det4([vec[a], vec[a2], vec[c], vec[c2]])
            if pt is None:
                bad.append((a, a2, c, c2))
            else:
                pts[f"{a},{a2},{c},{c2}"] = pt
    return pts, bad


def g144_general(con):
    """Exact general-position test behind the predicted intersection numbers and necessary for smoothness:
    (i)   every quadruple (a, a', x, x') of two rows and two columns is independent;
    (ii)  no row passes through the vertex (so a row and three columns are independent: no three columns are dependent);
    (iii) over a point q = V(a, a', x, x') the cubic in E cut on the line to P_5 has no forced double zero:
          for two b's, beta_k(q) != beta_k'(q) for k != k' (otherwise Q_k and Q_k' vanish together and X is singular);
          for b_j, c_m: beta_k(q) != 0 for k != KMAP[j][m] (otherwise q lies on a second b and a second c, E, Q_k and
          Q_KMAP vanish together and X is singular);
          for two c's: sigma_2(q) != 0 (otherwise E and W vanish together) and not (disc(q) = 0 and grad disc(q) = 0)
          (otherwise W has a double zero at which E grad W = 0); in both cases X is singular.
    (Two quadrics Q_k, Q_k' with k, k' != KMAP[j][m] may vanish together over a node V(a, a', b_j, c_m): there only b_j
    vanishes among the b's, grad F = (prod of the other b) d b_j != 0, and no intersection number changes.)
    Returns the list of failures (empty for an admissible design)."""
    pts, bad = g144_special_points(con)
    out = [("dependent",) + t for t in bad]
    p0 = WT.point_of(con["Y"])
    for a in AKEYS:
        if p0 is not None and WT.ev5(con["A"][a], p0) == 0:
            out.append(("row through the vertex", a))
    betas = con["betas"]
    for label, pt in pts.items():
        a, a2, c, c2 = label.split(",")
        vals = [WT.ev5(bk, pt) for bk in betas]
        if c[0] == "b" and c2[0] == "b":
            for k, k2 in itertools.combinations(range(3), 2):
                if vals[k] == vals[k2]:
                    out.append(("two Q vanish together", label, k, k2))
        elif c[0] != c2[0]:
            bk, ck = (c, c2) if c[0] == "b" else (c2, c)
            k0 = kmap(bk, ck)
            if vals[k0] != 0:
                out.append(("beta_k0 does not vanish on V(b, c)", label))
            for k in range(3):
                if k != k0 and vals[k] == 0:
                    out.append(("E meets Q_k over a node", label, k))
        else:
            s1 = vals[0] + vals[1] + vals[2]
            s2 = vals[0] * vals[1] + vals[0] * vals[2] + vals[1] * vals[2]
            if s2 == 0:
                out.append(("E and W vanish together", label))
            if s1 * s1 - 4 * s2 == 0:
                zy = [sum(Fraction(H.lin_coeffs(yf)[i]) * pt[i] for i in range(5)) for yf in con["Y"]]
                if _grad_disc_zero(zy):
                    out.append(("W has a double zero with vanishing gradient", label))
    return out


# =========================================================================================================
# (B) grid16r: the second grid of the twelve-plane configuration on the two complete rows of the determinantal
#     member grid16tt (Wave 3f, Theorem 27), next to the non-Koszul residual R
# =========================================================================================================
# grid16tt (lib/w6tri.py, coupling "g0"):  F = Q Q_2 Q_3 + c_2 c' prod B + l_1 l_2 K_4',  B = {l_4, l_5, l_6, m_1, m_2, m_3},
#     Q_2 = Q_D + alpha kappa l_1 l_2 (Q_D = M_00 a FREE even quadric),   Q_3 = g_0 = kappa (g_1 + alpha sigma_1 l_3 L_1) + l_4 ell,
#     g_1 = c_2 c' E_w + c_2 sigma_1 Q - mu_1 l_1 l_2,   E_w = (n_1 n_2 n_3 - m_1 m_2 m_3) / L_1,   n_k = m_k + s_k L_1  (s_k = +-1),
# so that  Q_3 = eps_3 Q + N_3,  eps_3 = kappa c_2 sigma_1,  N_3 = kappa c_2 c' E_w - kappa mu_1 l_1 l_2 + kappa alpha sigma_1 l_3 L_1 + l_4 ell.
# Take B = the six planes b_j of the twelve-plane configuration (in the coordinates y_i = x_i), a fourth quadric
#     E = Q + t_1,   Q_D = E - t_2,   (t_1, t_2, t_3) = (tau_1 beta_ka, tau_2 beta_kb, tau_3 beta_kc),   tau_1 tau_2 tau_3 = c_2 c',
# and require the COUPLING   eps_3 t_1 - t_3 = N_3 + kappa mu_1 l_1 l_2,   i.e. Q_3 = eps_3 E - t_3',  t_3' = t_3 + kappa mu_1 l_1 l_2.  Then
#     F = E W_E + c_2 c' prod c_m + l_1 l_2 (K_4' - t_1 (kappa mu_1 t_2 - alpha kappa t_3 - alpha mu_1 l_1 l_2)),
#     W_E = eps_3 E^2 - (t_3' + eps_3 t_1 + eps_3 t_2') E + t_1 t_3' + t_2' t_3' + eps_3 t_1 t_2',   t_2' = t_2 - alpha kappa l_1 l_2,
# so the two rows l_1, l_2 carry the twelve further surfaces T(l_i, c_m) = V(l_i, c_m, E).
# With E_w = e_2 + L_1 lam_E, e_2 = s_1 m_2 m_3 + s_2 m_1 m_3 + s_3 m_1 m_2, lam_E = s_1 s_2 m_3 + s_1 s_3 m_2 + s_2 s_3 m_1 + s_1 s_2 s_3 L_1,
# the coupling reads (th1 = eps_3 tau_1, th3 = tau_3, u0 = kappa c_2 c')
#     Theta := th1 beta_ka - th3 beta_kc - u0 e_2  =  L_1 (u0 lam_E + kappa alpha sigma_1 l_3) + l_4 ell :
# the quadric Theta lies in the ideal (L_1, l_4).  So the conic Theta | {l_4 = 0} must be a pair of rational lines and L_1 is
# one of them; then l_3 and ell are read off.  coupling_candidates() lists all solutions with l_4 = b_p, m_k = b_(q_k).
def _sym_prod4(f, g):
    return [[(Fraction(f[i]) * g[j] + Fraction(f[j]) * g[i]) / 2 for j in range(4)] for i in range(4)]


def _is_square(fr):
    from math import isqrt
    if fr < 0:
        return None
    rn, rd = isqrt(fr.numerator), isqrt(fr.denominator)
    return Fraction(rn, rd) if rn * rn == fr.numerator and rd * rd == fr.denominator else None


def _line_pair(C):
    """3 x 3 symmetric rational matrix of rank <= 2: two rational linear forms l1, l2 with C proportional to l1 l2, or None"""
    for i in range(3):
        if C[i][i] != 0:
            j, k = [t for t in range(3) if t != i]
            A = C[i][j] ** 2 - C[i][i] * C[j][j]
            Bm = C[i][j] * C[i][k] - C[i][i] * C[j][k]
            D = C[i][k] ** 2 - C[i][i] * C[k][k]
            if A * D != Bm * Bm:
                return None
            ra, rd = _is_square(A), _is_square(D)
            if ra is None or rd is None:
                return None
            if ra * rd != Bm:
                rd = -rd
            if ra * rd != Bm:
                return None
            out = []
            for sg in (1, -1):
                l = [Fraction(0)] * 3
                l[i], l[j], l[k] = C[i][i], C[i][j] + sg * ra, C[i][k] + sg * rd
                out.append(l)
            return out
    nz = [(i, j) for i, j in ((0, 1), (0, 2), (1, 2)) if C[i][j] != 0]
    if len(nz) in (0, 3):
        return None
    if len(nz) == 1:
        i, j = nz[0]
        l1, l2 = [Fraction(0)] * 3, [Fraction(0)] * 3
        l1[i], l2[j] = Fraction(1), Fraction(1)
        return [l1, l2]
    common = (set(nz[0]) & set(nz[1])).pop()
    others = [t for t in range(3) if t != common]
    l1, l2 = [Fraction(0)] * 3, [Fraction(0)] * 3
    l1[common] = Fraction(1)
    for o in others:
        l2[o] = C[min(common, o)][max(common, o)]
    return [l1, l2]


def _theta(c):
    Mq = [_quad4(q) for q in BETA_Y]
    m = [BY[j] for j in c["m"]]
    s = c["sgn"]
    e2 = [[s[0] * _sym_prod4(m[1], m[2])[i][j] + s[1] * _sym_prod4(m[0], m[2])[i][j] + s[2] * _sym_prod4(m[0], m[1])[i][j] for j in range(4)] for i in range(4)]
    return [[c["th1"] * Mq[c["ka"]][i][j] - c["th3"] * Mq[c["kc"]][i][j] - c["u0"] * e2[i][j] for j in range(4)] for i in range(4)]


def coupling_candidates():
    """all (p, (q_1 < q_2 < q_3), signs s, k_a != k_c, th1, th3, u0) for which the conic Theta | {b_p = 0} is a pair of rational
    lines; every entry carries the two lines as y-forms modulo b_p (primitive integer 4-vectors, a small representative)"""
    out = []
    for p in range(6):
        U = H.left_kernel_Q([[BY[p][i]] for i in range(4)])[1]
        rest = [j for j in range(6) if j != p]
        for qs in itertools.combinations(rest, 3):
            for sgn in itertools.product((1, -1), repeat=3):
                for ka, kc in itertools.permutations(range(3), 2):
                    for th1, th3, u0 in itertools.product((1, -1), repeat=3):
                        c = {"p": p, "m": list(qs), "sgn": list(sgn), "ka": ka, "kc": kc, "th1": th1, "th3": th3, "u0": u0}
                        Th = _theta(c)
                        C = [[sum(Fraction(U[a][i]) * Th[i][j] * U[b][j] for i in range(4) for j in range(4)) for b in range(3)] for a in range(3)]
                        det = (C[0][0] * (C[1][1] * C[2][2] - C[1][2] * C[2][1]) - C[0][1] * (C[1][0] * C[2][2] - C[1][2] * C[2][0])
                               + C[0][2] * (C[1][0] * C[2][1] - C[1][1] * C[2][0]))
                        if det != 0:
                            continue
                        lp = _line_pair(C)
                        if lp is None:
                            continue
                        lines = []
                        for l in lp:
                            sol = _solve([[Fraction(U[a][i]) for i in range(4)] for a in range(3)], l)      # L . U_a = l_a
                            if sol is None:
                                continue
                            best = None
                            for t in range(-6, 7):
                                cand = _primitive([sol[i] * 1 + 0 for i in range(4)])
                                # add multiples of b_p to the primitive representative
                                v = [cand[i] + t * BY[p][i] for i in range(4)]
                                if any(v):
                                    v = _primitive(v)
                                    key = (max(abs(x) for x in v), sum(abs(x) for x in v))
                                    if best is None or key < best[0]:
                                        best = (key, tuple(v))
                            lines.append(best[1])
                        c["lines"] = lines
                        out.append(c)
    return out


def coupling_data(c, which=0, alpha=1, sigma1=1):
    """For a candidate c and the choice L_1 = c['lines'][which]: solves Theta = L_1 X_1 + l_4 X_2 and returns the y-forms
    (integer 4-vectors) L1, l3 = alpha sigma_1 (X_1 - u0 lam_E), ell = X_2, together with the signs of the member
    (kappa = c_2 = 1, c' = u0, eps_3 = sigma_1, tau_1 = th1 sigma_1, tau_3 = th3, tau_2 = u0 th1 th3 sigma_1), or None when no
    integral solution in general position exists."""
    p, (q1, q2, q3), s = c["p"], c["m"], c["sgn"]
    L1 = list(c["lines"][which])
    l4, m = BY[p], [BY[q1], BY[q2], BY[q3]]
    Th = _theta(c)
    mons = [(i, j) for i in range(4) for j in range(i, 4)]

    def qv(Mx):
        return [Mx[i][i] if i == j else 2 * Mx[i][j] for (i, j) in mons]
    cols = [qv(_sym_prod4(L1, tuple(int(i == t) for i in range(4)))) for t in range(4)] + [qv(_sym_prod4(l4, tuple(int(i == t) for i in range(4)))) for t in range(4)]
    sol = _solve([[cols[cc][r] for cc in range(8)] for r in range(len(mons))], qv(Th))
    if sol is None:
        return None
    lamE = [s[0] * s[1] * m[2][i] + s[0] * s[2] * m[1][i] + s[1] * s[2] * m[0][i] + s[0] * s[1] * s[2] * L1[i] for i in range(4)]
    best = None
    for num in range(-8, 9):
        for den in (1, 2, 3, 4):
            cc = Fraction(num, den)
            X1 = [sol[i] + cc * l4[i] for i in range(4)]
            X2 = [sol[4 + i] - cc * L1[i] for i in range(4)]
            l3 = [alpha * sigma1 * (X1[i] - c["u0"] * lamE[i]) for i in range(4)]
            if all(x.denominator == 1 for x in l3) and all(x.denominator == 1 for x in X2) and any(l3):
                key = (max(abs(x) for x in l3 + X2), sum(abs(x) for x in l3 + X2))
                if best is None or key < best[0]:
                    best = (key, [int(x) for x in l3], [int(x) for x in X2])
    if best is None:
        return None
    l3, ell = best[1], best[2]
    n = [[m[k][i] + s[k] * L1[i] for i in range(4)] for k in range(3)]
    others = [j for j in range(6) if j not in (p, q1, q2, q3)]
    Ay = [l3] + n
    cols_y = [BY[j] for j in others] + m + list(CY)
    rk = WG.rank_Q
    ok = all(rk([list(a), list(a2), list(l4)]) == 3 for a, a2 in itertools.combinations(Ay, 2))
    ok = ok and all(rk([list(a), list(a2), list(a3), list(l4)]) == 4 for a, a2, a3 in itertools.combinations(Ay, 3))
    ok = ok and all(rk([list(a), list(l4), list(x)]) == 3 for a in Ay for x in cols_y)
    ok = ok and rk([list(L1), list(l4)]) == 2
    if not ok:
        return None
    tau1, tau3 = c["th1"] * sigma1, c["th3"]
    tau2 = c["u0"] * c["th1"] * c["th3"] * sigma1
    eff = [0, 0, 0]
    kb = 3 - c["ka"] - c["kc"]
    eff[c["ka"]], eff[kb], eff[c["kc"]] = tau1, tau2, sigma1 * tau3
    if eff[0] == eff[1] == eff[2]:
        return None                                   # the scalings (1, 1, 1): the fourfold V(G) is singular along a surface
    return {"cand": dict(c), "which": which, "alpha": alpha, "sigma1": sigma1, "L1": L1, "l3": l3, "ell": ell, "n": n, "others": others, "kb": kb,
            "tau": [tau1, tau2, tau3], "eps3": sigma1, "kappa_eff": eff}


def yform(v):
    """the linear form sum_i v_i x_(i+1) (y_i = x_i)"""
    return H.lin([0, v[0], v[1], v[2], v[3], 0])


def build_16r(cd, l1, l2, Q, M10, M11, sig0=0, mu0=0, b=1, mu1=None, seed=None):
    """the member of grid16tt with the coupling data cd (from coupling_data) and free forms l_1, l_2 (rows), the even quadric
    Q = x_5^2 + q, the linear forms M_10, M_11; returns (design, member) with the fourth quadric E, the six new columns c_m,
    the twelve new surfaces and their cofactors (all identities asserted exactly)"""
    c = cd["cand"]
    p, (q1, q2, q3) = c["p"], c["m"]
    B, C, betas0 = col_forms(default_Y())          # betas scaled by the current KAPPA: use raw quadrics below
    raw = []
    for q in BETA_Y:
        f = {}
        for (i, j), cc in q.items():
            f = add(f, scale(mul(default_Y()[i], default_Y()[j]), cc))
        raw.append(f)
    tau1, tau2, tau3 = cd["tau"]
    t1, t2, t3 = scale(raw[c["ka"]], tau1), scale(raw[cd["kb"]], tau2), scale(raw[c["kc"]], tau3)
    eps3 = cd["eps3"]
    l3, l4 = yform(cd["l3"]), yform(BY[p])
    l5, l6 = yform(BY[cd["others"][0]]), yform(BY[cd["others"][1]])
    ms = [yform(BY[q1]), yform(BY[q2]), yform(BY[q3])]
    L1, ell = yform(cd["L1"]), yform(cd["ell"])
    E = add(Q, t1)
    QD = sub(E, t2)
    # mu_1 != 0 is NECESSARY: all of l_3, l_4, .., m_k, L_1, ell vanish at the vertex (1 : 0 : 0 : 0 : 0), so for mu_1 = 0 one has
    # Q_3 = eps_3 Q modulo the square of the ideal of the vertex line, Q and Q_3 vanish together at its points with E = 0,
    # the rest of F lies in that square as well, and every member is singular there.  With mu_1 != 0 the three quadrics
    # are E, E + alpha l_1 l_2, eps_3 E - mu_1 l_1 l_2 on the vertex line; mu_1 = eps_3 alpha keeps their zeros apart.
    if mu1 is None:
        mu1 = eps3 * cd["alpha"]
    par = {"c2": 1, "alpha": cd["alpha"], "cp": c["u0"], "b": b, "kappa": 1, "sig0": sig0, "sig1": cd["sigma1"], "mu0": mu0, "mu1": mu1}
    d, mem = WT.build_16tt(Q, [l1, l2, l3, l4, l5, l6], ms, L1, list(c["sgn"]), par, QD, ell, M10, M11, seed=seed, coupling="g0")
    quads = mem["quads"]
    l12 = mul(l1, l2)
    assert is_zero(sub(quads["Q"], sub(E, t1))), "Q != E - t_1"
    assert is_zero(sub(quads["Q2"], add(sub(E, t2), scale(l12, cd["alpha"])))), "Q_2 != E - t_2 + alpha l_1 l_2"
    t2p = sub(t2, scale(l12, cd["alpha"]))
    t3p = add(t3, scale(l12, mu1))
    assert is_zero(sub(quads["Q3"], sub(scale(E, eps3), t3p))), "the coupling fails: Q_3 != eps_3 E - t_3 - mu_1 l_1 l_2"
    WE = add(scale(mul(E, E), eps3), scale(mul(E, add(t3p, scale(t1, eps3), scale(t2p, eps3))), -1), mul(t1, t3p), mul(t2p, t3p), scale(mul(t1, t2p), eps3))
    cc = c["u0"]                                                  # c_2 c'
    Cf = {CKEYS[mm]: yform(CY[mm]) for mm in range(6)}
    K4r = sub(mem["K4p"], mul(t1, add(scale(t2, mu1), scale(t3, -cd["alpha"]), scale(l12, -cd["alpha"] * mu1))))
    F = mem["F"]
    assert is_zero(sub(add(mul(E, WE), scale(mul(*Cf.values()), cc), mul(l12, K4r)), F)), "F != E W_E + c_2 c' prod c + l_1 l_2 (K_4' - t_1 (mu_1 t_2 - alpha t_3 - alpha mu_1 l_1 l_2))"
    bkey_to_j = {"b1": p, "b2": cd["others"][0], "b3": cd["others"][1], "b4": q1, "b5": q2, "b6": q3}
    key_of = {c["ka"]: "Q", cd["kb"]: "Q2", c["kc"]: "Q3"}
    match = {CKEYS[mm]: {bk: key_of[KMAP[j][mm]] for bk, j in bkey_to_j.items()} for mm in range(6)}
    newsurf, newcof = [], {}
    for a_key, other in (("a1", l2), ("a2", l1)):
        for ck in CKEYS:
            Pa = mul(other, K4r)
            Pc = scale(mul(*[Cf[x] for x in CKEYS if x != ck]), cc)
            chk = add(mul(mem["A"][a_key], Pa), mul(Cf[ck], Pc), mul(E, WE))
            assert is_zero(sub(chk, F)), f"cofactor identity fails for T({a_key},{ck})"
            newsurf.append((f"T({a_key},{ck})", a_key, ck, "E"))
            newcof[f"T({a_key},{ck})"] = (Pa, Pc, WE)
    mem["quads"] = dict(quads, E=E)
    mem["B"] = dict(mem["B"], **Cf)
    mem["surfaces"] = list(mem["surfaces"]) + newsurf
    mem.update({"kind": "grid16r", "E": E, "WE": WE, "C": Cf, "t": [t1, t2, t3], "match": match, "newcof": newcof, "coupling_data": cd, "K4r": K4r, "mu1": mu1})
    return d, mem


def predicted_gram_16r(surfs, match):
    """3 <S', T'> for the surfaces (a key, column key, quadric key) of grid16r: old surfaces as in Wave 3f (same quadric:
    100 / -20 / 4; different quadrics: -50 / 10 / -2); a surface T(a, c_m) on E and a surface S_q(a', b) meet like surfaces on
    the same quadric exactly when q = match[c_m][b] (E and Q_q agree on V(b, c_m))"""
    n = len(surfs)
    G = [[0] * n for _ in range(n)]
    for x in range(n):
        a, c, q = surfs[x]
        for y in range(n):
            a2, c2, q2 = surfs[y]
            share = int(a == a2) + int(c == c2)
            if q == q2:
                same = True
            elif q == "E":
                same = match[c][c2] == q2
            elif q2 == "E":
                same = match[c2][c] == q
            else:
                same = False
            G[x][y] = WT.SAME_Q[share] if same else WT.DIFF_Q[share]
    return G


def lines_16r(surfaces):
    """complete lines of grid16r: (row, quadric) and (column, quadric) with six surfaces (sum 2 h^2), planes (a, b) with three
    quadrics (sum h^2)"""
    groups = {}
    for s in surfaces:
        groups.setdefault(("row", s["a"], s["q"]), []).append(s["name"])
        groups.setdefault(("col", s["b"], s["q"]), []).append(s["name"])
        if s["q"] != "E":
            groups.setdefault(("plane", s["a"], s["b"]), []).append(s["name"])
    return {"|".join(k): v for k, v in groups.items() if (k[0] in ("row", "col") and len(v) == 6) or (k[0] == "plane" and len(v) == 3)}
