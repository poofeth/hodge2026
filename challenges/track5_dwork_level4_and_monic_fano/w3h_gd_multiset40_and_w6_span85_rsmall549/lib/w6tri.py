#!/usr/bin/env python3
"""w6tri.py: three-quadric grids on x_5-even sextic fourfolds (Wave 3f, Task 2).  Exact integer arithmetic only
(polynomials are dicts {6-tuple exponent: int}, helpers of lib/w6hexa.py and lib/w6grid.py).

THREE-QUADRIC LEMMA.  Let F be an x_5-even sextic, a, b linear forms in x_0..x_4 and Q_k = e_k x_5^2 + q_k(x_0..x_4),
k = 1, 2, 3, even quadrics.  If F = c Q_1 Q_2 Q_3 modulo (a, b), c != 0, then
    X cap V(a, b) = S_1 + S_2 + S_3,      S_k = V(a, b, Q_k),
so X contains the three weighted complete intersections S_k and [S_1] + [S_2] + [S_3] = h^2.  In particular a sextic
F = Phi(x_0..x_4) + c Q_1 Q_2 Q_3 carries three surfaces over every plane of the threefold V(Phi) of P^4, and a sextic
that carries one grid on two quadrics, F = Phi + Q_1 Q_2 H, carries it on the third quadric H as well.

TRIPLE GRID.  F = c_a prod a_i + c_b prod b_j + c_q Q_1 Q_2 Q_3 (six a_i, six b_j): 108 surfaces S_k(a_i, b_j) with
the cofactor identities F = a_i P_a + b_j P_b + Q_k P_Q,
    P_a = c_a prod_{i' != i} a_i',   P_b = c_b prod_{j' != j} b_j',   P_Q = c_q prod_{k' != k} Q_k'.
Relations of the classes: sum over j = 2 h^2 (fixed i, k), sum over i = 2 h^2 (fixed j, k), sum over k = h^2
(fixed i, j): the primitive classes are a tensor on [6] x [6] x [3] with all line sums zero (dimension 5 * 5 * 2).

INTERSECTION NUMBERS on a smooth X (h^4 = 6, S . h^2 = 2, K_X = 0, forms in general position):
    same quadric:       S^2 = 34,   one common form: -6 (common conic),   no common form: 2 (two points);
    different quadrics: same plane: -16 (clean intersection along the elliptic quartic V(a, b, Q_k, Q_k'):
                        deg T_X - deg T_S - deg T_S' + deg T_C = 0 - 8 - 8 + 0),
                        one common form: 4 (the four points of V(a, b, b', Q_k, Q_k')),   no common form: 0.
Primitive pairing <S', T'> = S . T - 2/3.  Three times the primitive Gram matrix is the integer matrix with entries
100, -20, 4 (same quadric) and -50, 10, -2 (different quadrics), and for the triple grid
    6 G = (12 I_6 - 2 J_6) (x) (12 I_6 - 2 J_6) (x) (3 I_3 - J_3),         G^2 = 72 G,   rank G = trace G / 72 = 50.

DETERMINANTAL SUBFAMILIES WITH THE RESIDUAL R (F = w . g + D h, lib/w6grid.py).
  grid16t: the grid16 member with M_02 = 0, M_01 = alpha l_1 l_2, lam' = 0, t = 0, s_0 = s_1 = 0:
        F = c_2 Q Q_D rho + c_2 c' l_4 l_5 l_6 m_1 m_2 m_3 + l_1 l_2 K_4,       Q_D = M_00,
        K_4 = Q (alpha g_1 - mu_0 Q_D) + l_3 v_1 + b D l_4 + l_4 l_5 l_6 mu,
     so the rows l_1, l_2 (six columns each) are carried by the three quadrics Q, Q_D, rho; the column l_4 keeps its
     four extra faces on Q.  40 surfaces.
  grid21t: the grid21 member with M_02 = 0, A_D = alpha l_1 l_2, s_0 = c_2 sigma_0, s_1 = c_2 sigma_1,
     lam' = sigma_0 l_4 + sigma_1 L_1 (so lam = 0):
        F = Q Q_D g_0 + c_b prod B + l_1 l_2 K_4,       K_4 = Q (alpha g_1 + l_3 lam' + b L_1 n_3) + n_3 C_3,
     so the rows l_1, l_2 are carried by the three quadrics Q, Q_D, g_0 (g_0 has x_5^2 coefficient s_0), the row n_3
     and the three extra faces of the column l_4 stay on Q.  45 surfaces.
All identities are asserted in exact integer arithmetic each time a member is built.
"""
from __future__ import annotations

import itertools
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import w6hexa as H  # noqa: E402
import w6grid as WG  # noqa: E402

X5SQ = WG.X5SQ
Z6 = WG.Z6
add, sub, mul, scale, is_zero = WG.add, WG.sub, WG.mul, WG.scale, WG.is_zero
P5 = (0, 0, 0, 0, 0, 6)
AKEYS = ["a1", "a2", "a3", "a4", "a5", "a6"]
BKEYS = ["b1", "b2", "b3", "b4", "b5", "b6"]


# ---------------------------------------------------------------------------------------------------------
# general position of linear forms (exact)
# ---------------------------------------------------------------------------------------------------------
def dependent_quadruples(forms):
    """all 4-subsets of the linear forms (dict key -> form in x_0..x_4) that are linearly dependent over Q"""
    keys = sorted(forms)
    vec = {k: H.lin_coeffs(forms[k])[:5] for k in keys}
    bad = []
    for T in itertools.combinations(keys, 4):
        if WG.rank_Q([vec[k] for k in T]) < 4:
            bad.append(T)
    return bad


def point_of(forms4):
    """the point of P^4 cut out by four independent linear forms (integer coordinates), or None"""
    K = H.left_kernel_Q([[H.lin_coeffs(f)[i] for f in forms4] for i in range(5)])[1]
    return K[0] if len(K) == 1 else None


def ev5(G, pt, y=0):
    """exact value of an x_5-even form G at (pt, x_5^2 = y)"""
    tot = Fraction(0)
    for mm, c in G.items():
        t = Fraction(c)
        for i in range(5):
            if mm[i]:
                t *= Fraction(pt[i]) ** mm[i]
        if mm[5]:
            t *= Fraction(y) ** (mm[5] // 2)
        tot += t
    return tot


def quad_parts(Q):
    e = Q.get(X5SQ, 0)
    q = {mm: c for mm, c in Q.items() if mm != X5SQ}
    assert all(mm[5] == 0 for mm in q), "not an even quadric of the shape e x_5^2 + q(x_0..x_4)"
    return e, q


# ---------------------------------------------------------------------------------------------------------
# the triple grid
# ---------------------------------------------------------------------------------------------------------
def make_tri(seed, flo=-3, fhi=3, lo=-2, hi=2):
    rng = random.Random(seed)
    A = [WG.rand_lin(rng, flo, fhi) for _ in range(6)]
    B = [WG.rand_lin(rng, flo, fhi) for _ in range(6)]
    Qs = [H.gadd({X5SQ: 1}, WG.rand_quad5(rng, lo, hi)) for _ in range(3)]
    ca, cb, cq = rng.choice([1, -1]), rng.choice([1, -1]), rng.choice([1, -1, 2, -2])
    return tri_from_parts(A, B, Qs, ca, cb, cq, seed=seed)


def tri_from_parts(A, B, Qs, ca, cb, cq, seed=None):
    Ad = {AKEYS[i]: A[i] for i in range(6)}
    Bd = {BKEYS[j]: B[j] for j in range(6)}
    F = add(scale(mul(*A), ca), scale(mul(*B), cb), scale(mul(*Qs), cq))
    assert all(mm[5] % 2 == 0 for mm in F), "F is not even in x_5"
    return {"seed": seed, "kind": "tri108", "A": Ad, "B": Bd, "Qs": list(Qs), "ca": ca, "cb": cb, "cq": cq, "F": H.gclean(F)}


def tri_surfaces():
    """the 108 surfaces as (name, a_key, b_key, k), k = 0, 1, 2 the index of the quadric"""
    return [(f"S{k+1}({a},{b})", a, b, k) for k in range(3) for a in AKEYS for b in BKEYS]


def tri_cofactors(tri, a_key, b_key, k):
    A, B, Qs = tri["A"], tri["B"], tri["Qs"]
    Pa = scale(mul(*[A[x] for x in AKEYS if x != a_key]), tri["ca"])
    Pb = scale(mul(*[B[x] for x in BKEYS if x != b_key]), tri["cb"])
    PQ = scale(mul(*[Qs[j] for j in range(3) if j != k]), tri["cq"])
    chk = add(mul(A[a_key], Pa), mul(B[b_key], Pb), mul(Qs[k], PQ))
    assert is_zero(sub(chk, tri["F"])), f"cofactor identity fails for S{k+1}({a_key},{b_key})"
    return Pa, Pb, PQ


def tri_bad_nodes(tri):
    """Exact necessary condition for smoothness.  Over a node p = V(a, a', b, b') of the grid threefold the products
    prod a and prod b vanish to order two, so on the line joining p to P_5 one has grad F = c_q grad(Q_1 Q_2 Q_3), and X
    is singular at a point of that line iff two of the quadrics vanish there: e_k q_k'(p) = e_k' q_k(p).  Returns the
    list of (a, a', b, b', k, k') where this happens (must be empty), dependent quadruples are reported as well."""
    A, B, Qs = tri["A"], tri["B"], tri["Qs"]
    parts = [quad_parts(Q) for Q in Qs]
    bad = []
    for (a, a2) in itertools.combinations(AKEYS, 2):
        for (b, b2) in itertools.combinations(BKEYS, 2):
            pt = point_of([A[a], A[a2], B[b], B[b2]])
            if pt is None:
                bad.append((a, a2, b, b2, "dependent"))
                continue
            vals = [ev5(q, pt) for (_, q) in parts]
            for k, k2 in ((0, 1), (0, 2), (1, 2)):
                if parts[k][0] * vals[k2] == parts[k2][0] * vals[k]:
                    bad.append((a, a2, b, b2, k, k2))
    return bad


def tri_bad_nodes_mod(tri, p):
    """the same test modulo a prime p (integer points of the nodes, which must be defined): list of
    (a, a', b, b', k, k') with e_k q_k'(p) = e_k' q_k(p) mod p.  Each of the 675 conditions fails with probability about
    1 / p for a random design, so most designs are singular modulo 251 at one of these points; the builder filters on
    this before running a smoothness tower."""
    A, B, Qs = tri["A"], tri["B"], tri["Qs"]
    parts = [quad_parts(Q) for Q in Qs]
    bad = []
    for (a, a2) in itertools.combinations(AKEYS, 2):
        for (b, b2) in itertools.combinations(BKEYS, 2):
            pt = point_of([A[a], A[a2], B[b], B[b2]])
            if pt is None or all(c % p == 0 for c in pt):
                bad.append((a, a2, b, b2, "dependent"))
                continue
            vals = [int(ev5(q, pt)) % p for (_, q) in parts]
            for k, k2 in ((0, 1), (0, 2), (1, 2)):
                if (parts[k][0] * vals[k2] - parts[k2][0] * vals[k]) % p == 0:
                    bad.append((a, a2, b, b2, k, k2))
    return bad


def phi_of_tri(tri):
    """the x_5-free part Phi = c_a prod a + c_b prod b (the grid threefold of P^4)"""
    return add(scale(mul(*tri["A"].values()), tri["ca"]), scale(mul(*tri["B"].values()), tri["cb"]))


# ---------------------------------------------------------------------------------------------------------
# the ruled grid: a fourth quadric E carrying a second grid with the same rows (132 surfaces)
# ---------------------------------------------------------------------------------------------------------
# Let M = [[b_5, b_3], [b_4, b_6]] (det M = b_5 b_6 - b_3 b_4, a rank 4 quadric in the four forms b_3..b_6) and, for
# integer vectors v, w, pi_{v w} = v^T M w.  For two unimodular pairs (v, v'), (w, w') put
#     pi_A = pi_{v w},  pi_B = pi_{v w'},  pi_C = pi_{v' w},  pi_D = pi_{v' w'},   kappa = det[v v'] det[w w'] = +-1,
# so that b_5 b_6 - b_3 b_4 = kappa (pi_A pi_D - pi_B pi_C) (the two rulings of the quadric cone).  With an even quadric E
#     Q_1 = E - b_1 b_2,     Q_2 = E - b_3 b_4 + kappa pi_B pi_C,     Q_3 = E - b_5 b_6 - kappa pi_B pi_C,
#     F = c_a prod a_i + b_1 .. b_6 + Q_1 Q_2 Q_3
# is a triple grid on (Q_1, Q_2, Q_3) with columns b_1..b_6, and modulo E it is the grid threefold
#     F = c_a prod a_i + b_1 b_2 pi_A pi_B pi_C pi_D        (mod E),
# so X also contains the 24 surfaces T_X(a_i) = V(a_i, pi_X, E), X = A, B, C, D (the columns b_1, b_2 of the second grid
# give the old surfaces S_1(a_i, b_1), S_1(a_i, b_2), because E = Q_1 modulo b_1 b_2).  Exact cofactors:
#     F = a_i (c_a prod_{i' != i} a_i') + pi_X (b_1 b_2 prod_{Y != X} pi_Y) + E W,
#     W = E^2 - E (t_1 + t_2 + t_3) + t_1 t_2 + t_1 t_3 + t_2 t_3,   t_k = E - Q_k.
# On a plane V(pi_X, b_j) the quadric E agrees with exactly one Q_k, k = m_X(j):
#     m_X(1) = m_X(2) = 1;   X = B, C: m(3) = m(4) = 2, m(5) = m(6) = 3;   X = A, D: m(3) = m(4) = 3, m(5) = m(6) = 2
# (t_2 = b_3 b_4 - kappa pi_B pi_C = b_5 b_6 - kappa pi_A pi_D and t_3 = b_5 b_6 + kappa pi_B pi_C = b_3 b_4 + kappa pi_A pi_D),
# and T_X(a_i) meets S_k(a_i', b_j) like a surface of the same quadric when k = m_X(j) (-6 for i = i', 2 otherwise) and
# like a surface of another quadric otherwise (4 for i = i', 0 otherwise).
# (First version, with det M = b_5 b_6 + b_3 b_4 and Q_2 = E - b_3 b_4 - kappa pi_B pi_C: there Q_3 - Q_2 = b_3 b_4 - b_5 b_6
# vanishes at the sixty nodes V(a, a', b_j, b_j'), j in {3, 4}, j' in {5, 6}, of the grid threefold, so two of the three
# quadrics vanish together over them and every member is singular at 120 points; found by the small-prime scan.)
PKEYS = ["pA", "pB", "pC", "pD"]
MATCH = {"pB": {"b1": "Q1", "b2": "Q1", "b3": "Q2", "b4": "Q2", "b5": "Q3", "b6": "Q3"},
         "pA": {"b1": "Q1", "b2": "Q1", "b3": "Q3", "b4": "Q3", "b5": "Q2", "b6": "Q2"}}
MATCH["pC"] = MATCH["pB"]
MATCH["pD"] = MATCH["pA"]
UNIMODULAR = [((1, 1), (1, 2)), ((1, -1), (2, -1)), ((1, 2), (1, 3)), ((2, 1), (1, 1)), ((1, -2), (1, -1)), ((2, -1), (-1, 1)), ((3, 2), (1, 1)), ((1, -1), (-2, 3))]


def make_quad(seed, flo=-2, fhi=2, lo=-2, hi=2, first_version=False):
    rng = random.Random(seed)
    A = [WG.rand_lin(rng, -3, 3) for _ in range(6)]
    B = [WG.rand_lin(rng, flo, fhi) for _ in range(6)]
    E = H.gadd({X5SQ: 1}, WG.rand_quad5(rng, lo, hi))
    (v, vp), (w, wp) = rng.choice(UNIMODULAR[:6]), rng.choice(UNIMODULAR[:6])
    ca = rng.choice([1, -1])
    return quad_from_parts(A, B, E, v, vp, w, wp, ca, seed=seed, first_version=first_version)


def quad_from_parts(A, B, E, v, vp, w, wp, ca, seed=None, first_version=False):
    b1, b2, b3, b4, b5, b6 = B
    sg = -1 if first_version else 1               # M_12 = sg * b_3

    def pi(x, y):
        return add(scale(b5, x[0] * y[0]), scale(b3, sg * x[0] * y[1]), scale(b4, x[1] * y[0]), scale(b6, x[1] * y[1]))
    pA, pB, pC, pD = pi(v, w), pi(v, wp), pi(vp, w), pi(vp, wp)
    kappa = (v[0] * vp[1] - v[1] * vp[0]) * (w[0] * wp[1] - w[1] * wp[0])
    assert kappa in (1, -1), "the pairs (v, v'), (w, w') must be unimodular"
    assert is_zero(sub(sub(mul(b5, b6), scale(mul(b3, b4), sg)), scale(sub(mul(pA, pD), mul(pB, pC)), kappa))), "ruling identity"
    t1 = mul(b1, b2)
    t2 = sub(mul(b3, b4), scale(mul(pB, pC), sg * kappa))
    t3 = add(mul(b5, b6), scale(mul(pB, pC), kappa))
    Qs = [sub(E, t1), sub(E, t2), sub(E, t3)]
    tri = tri_from_parts(A, B, Qs, ca, 1, 1, seed=seed)
    F = tri["F"]
    W = add(mul(E, E), scale(mul(E, add(t1, t2, t3)), -1), mul(t1, t2), mul(t1, t3), mul(t2, t3))
    grid2 = scale(mul(b1, b2, pA, pB, pC, pD), sg)
    assert is_zero(sub(add(scale(mul(*A), ca), grid2, mul(E, W)), F)), "F != c_a prod a +- b_1 b_2 pi_A pi_B pi_C pi_D + E W"
    tri.update({"kind": "quad132", "E": E, "W": W, "P": {"pA": pA, "pB": pB, "pC": pC, "pD": pD}, "v": [list(v), list(vp)], "w": [list(w), list(wp)],
                "kappa": kappa, "c2nd": sg, "first_version": first_version})
    return tri


def quad_surfaces():
    """the 132 surfaces as (name, a_key, column key, quadric key)"""
    out = [(f"S{k+1}({a},{b})", a, b, f"Q{k+1}") for k in range(3) for a in AKEYS for b in BKEYS]
    out += [(f"T({a},{x})", a, x, "E") for a in AKEYS for x in PKEYS]
    return out


def quad_cofactors(quad, a_key, c_key, qk):
    if qk != "E":
        return tri_cofactors(quad, a_key, c_key, int(qk[1]) - 1)
    A, B, Pf = quad["A"], quad["B"], quad["P"]
    Pa = scale(mul(*[A[x] for x in AKEYS if x != a_key]), quad["ca"])
    Pc = scale(mul(B["b1"], B["b2"], *[Pf[x] for x in PKEYS if x != c_key]), quad["c2nd"])
    chk = add(mul(A[a_key], Pa), mul(Pf[c_key], Pc), mul(quad["E"], quad["W"]))
    assert is_zero(sub(chk, quad["F"])), f"cofactor identity fails for T({a_key},{c_key})"
    return Pa, Pc, quad["W"]


def predicted_gram_quad(surfs):
    """3 <S', T'> for surfaces (a_key, column key, quadric key) of the ruled grid"""
    n = len(surfs)
    G = [[0] * n for _ in range(n)]

    def same_quadric(c, q, c2, q2):
        if q == q2:
            return True
        if q == "E" and q2 != "E":
            return MATCH[c][c2] == q2
        if q2 == "E" and q != "E":
            return MATCH[c2][c] == q
        return False
    for x in range(n):
        a, c, q = surfs[x]
        for y in range(n):
            a2, c2, q2 = surfs[y]
            share = int(a == a2) + int(c == c2)
            if c == c2:
                G[x][y] = SAME_Q[share] if q == q2 else DIFF_Q[share]
            else:
                G[x][y] = SAME_Q[share] if same_quadric(c, q, c2, q2) else DIFF_Q[share]
    return G


def quad_general(quad):
    """exact general-position test of the ruled grid: returns the list of dependent form sets among (i) two a-forms and
    two column forms, (ii) one a-form and three column forms, where the column forms range over b_1..b_6, pi_A..pi_D"""
    forms = {**quad["A"], **quad["B"], **quad["P"]}
    vec = {k: H.lin_coeffs(forms[k])[:5] for k in forms}
    cols = BKEYS + PKEYS
    bad = []
    for (a, a2) in itertools.combinations(AKEYS, 2):
        for (c, c2) in itertools.combinations(cols, 2):
            if det4([vec[a], vec[a2], vec[c], vec[c2]]) is None:
                bad.append((a, a2, c, c2))
    for a in AKEYS:
        for T in itertools.combinations(cols, 3):
            if det4([vec[a]] + [vec[c] for c in T]) is None:
                bad.append((a,) + T)
    return bad


def det4(rows):
    """the point of P^4 cut out by four linear forms given by their coefficient vectors: the vector of signed 4 x 4
    minors of the 4 x 5 matrix (primitive integer vector), or None if the forms are dependent"""
    from math import gcd

    def det(m):
        n = len(m)
        if n == 1:
            return m[0][0]
        tot = 0
        for j in range(n):
            if m[0][j]:
                tot += (-1) ** j * m[0][j] * det([r[:j] + r[j + 1:] for r in m[1:]])
        return tot
    pt = [(-1) ** i * det([r[:i] + r[i + 1:] for r in rows]) for i in range(5)]
    g = 0
    for x in pt:
        g = gcd(g, abs(x))
    if g == 0:
        return None
    return [x // g for x in pt]


# ---------------------------------------------------------------------------------------------------------
# predicted intersection form
# ---------------------------------------------------------------------------------------------------------
SAME_Q = {2: 100, 1: -20, 0: 4}          # 3 <S', T'>: S.T = 34, -6, 2
DIFF_Q = {2: -50, 1: 10, 0: -2}          # 3 <S', T'>: S.T = -16, 4, 0


def predicted_gram3(surfs, diff_same_plane=-50):
    """surfs: list of (a_key, b_key, quadric key).  Returns the integer matrix 3 <S', T'> for forms in general
    position.  diff_same_plane is a parameter only for the planted-fault control (a wrong value must be rejected)."""
    n = len(surfs)
    G = [[0] * n for _ in range(n)]
    for x in range(n):
        a, b, k = surfs[x]
        for y in range(n):
            a2, b2, k2 = surfs[y]
            share = int(a == a2) + int(b == b2)
            if k == k2:
                G[x][y] = SAME_Q[share]
            else:
                G[x][y] = diff_same_plane if share == 2 else DIFF_Q[share]
    return G


def kron3(M1, M2, M3):
    n1, n2, n3 = len(M1), len(M2), len(M3)
    out = [[0] * (n1 * n2 * n3) for _ in range(n1 * n2 * n3)]
    for i in range(n1):
        for j in range(n2):
            for k in range(n3):
                r = (i * n2 + j) * n3 + k
                for i2 in range(n1):
                    for j2 in range(n2):
                        for k2 in range(n3):
                            out[r][(i2 * n2 + j2) * n3 + k2] = M1[i][i2] * M2[j][j2] * M3[k][k2]
    return out


def tri_gram_certificate():
    """exact certificate for the 108 x 108 matrix T = 3 G of the triple grid, in the order (a, b, k) with k fastest:
    (i) 2 T = (12 I - 2 J)_6 (x) (12 I - 2 J)_6 (x) (3 I - J)_3 entrywise; (ii) T symmetric, T^2 = 216 T (so G^2 = 72 G, the
    eigenvalues of G are 0 and 72, G is positive semidefinite); (iii) rank = trace T / 216 = 50."""
    surfs = [(a, b, k) for a in AKEYS for b in BKEYS for k in range(3)]
    T = predicted_gram3(surfs)
    A6 = [[(12 if i == j else 0) - 2 for j in range(6)] for i in range(6)]
    C3 = [[(3 if i == j else 0) - 1 for j in range(3)] for i in range(3)]
    K = kron3(A6, A6, C3)
    n = len(T)
    kron_ok = all(2 * T[i][j] == K[i][j] for i in range(n) for j in range(n))
    sym = all(T[i][j] == T[j][i] for i in range(n) for j in range(n))
    T2 = [[sum(T[i][k] * T[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    idem = all(T2[i][j] == 216 * T[i][j] for i in range(n) for j in range(n))
    tr = sum(T[i][i] for i in range(n))
    return {"kronecker_identity": kron_ok, "symmetric": sym, "T_squared_equals_216_T": idem, "trace_T": tr, "rank": tr // 216 if tr % 216 == 0 else None,
            "rank_factor_A6": WG.rank_Q(A6), "rank_factor_C3": WG.rank_Q(C3)}, surfs, T


def leading_minors(Gm):
    """leading principal minors of a symmetric rational matrix by fraction elimination without pivoting (returns None as
    soon as a pivot is not positive: then the matrix is not positive definite in this order)"""
    A = [[Fraction(x) for x in row] for row in Gm]
    n = len(A)
    det = Fraction(1)
    minors = []
    for c in range(n):
        piv = A[c][c]
        if piv <= 0:
            return None
        det *= piv
        minors.append(det)
        inv = 1 / piv
        for i in range(c + 1, n):
            if A[i][c] != 0:
                f = A[i][c] * inv
                Ai, Ac = A[i], A[c]
                for j in range(c, n):
                    Ai[j] -= f * Ac[j]
    return minors


def rank_int(Mx):
    """exact rank of an integer matrix by fraction-free (Bareiss) elimination"""
    A = [list(map(int, row)) for row in Mx]
    nr, nc = len(A), (len(A[0]) if A else 0)
    r, prev = 0, 1
    for c in range(nc):
        piv = next((i for i in range(r, nr) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        p = A[r][c]
        for i in range(r + 1, nr):
            f = A[i][c]
            Ai, Ar = A[i], A[r]
            for j in range(c + 1, nc):
                Ai[j] = (Ai[j] * p - f * Ar[j]) // prev
            Ai[c] = 0
        prev = p
        r += 1
        if r == nr:
            break
    return r


def independent_subset(T):
    """greedy maximal subset of indices with nonsingular Gram submatrix (exact, by incremental elimination)"""
    n = len(T)
    idx = []
    basis = []                  # echelon basis of the chosen rows of T (full length), as (pivot column, row)
    for i in range(n):
        v = [Fraction(x) for x in T[i]]
        for (pc, br) in basis:
            if v[pc] != 0:
                f = v[pc] / br[pc]
                v = [x - f * y for x, y in zip(v, br)]
        pc = next((j for j, x in enumerate(v) if x != 0), None)
        if pc is not None:
            basis.append((pc, v))
            idx.append(i)
    return idx


# ---------------------------------------------------------------------------------------------------------
# determinantal subfamilies with three quadrics on two rows
# ---------------------------------------------------------------------------------------------------------
def make_design16t(seed, lo=-2, hi=2, flo=-3, fhi=3):
    rng = random.Random(seed)
    Q = H.gadd({X5SQ: 1}, WG.rand_quad5(rng, lo, hi))
    ls = [WG.rand_lin(rng, flo, fhi) for _ in range(6)]
    ms = [WG.rand_lin(rng, flo, fhi) for _ in range(3)]
    L1 = WG.rand_lin(rng, flo, fhi)
    beta = [rng.choice([1, -1]) for _ in range(3)]
    c2 = rng.choice([1, -1, 2, -2])
    alpha = rng.choice([1, -1, 2, -2])
    M00 = H.gadd({X5SQ: 1}, WG.rand_quad5(rng, lo, hi))
    M10, M11 = WG.rand_lin(rng, lo, hi), WG.rand_lin(rng, lo, hi)
    return design16t_from_parts(Q, ls, ms, L1, beta, c2, alpha, M00, M10, M11, seed=seed)


def design16t_from_parts(Q, ls, ms, L1, beta, c2, alpha, M00, M10, M11, seed=None):
    M01 = scale(mul(ls[0], ls[1]), alpha)
    d = WG.design_from_parts(Q, ls, ms, L1, beta, c2, M00, M01, {}, M10, M11, seed=seed)
    d["kind"] = "grid16t"
    d["alpha"] = alpha
    assert is_zero(sub(d["QD"], M00)) and is_zero(sub(d["AD"], M01)), "Q_D = M_00 and A_D = M_01 when M_02 = 0"
    assert is_zero(sub(d["D"], sub(mul(L1, M00), scale(mul(ls[3], ls[0], ls[1]), alpha)))), "D = L_1 Q_D - alpha l_4 l_1 l_2"
    return d


def rand_theta16t(rng, lo=-2, hi=2):
    nz = [x for x in range(lo, hi + 1) if x]
    rho = WG.rand_quad5(rng, lo, hi)
    rho = H.gadd({X5SQ: rng.choice([1, -1])}, rho)
    return {"cp": rng.choice(nz), "b": rng.choice(nz), "lamp": {}, "t": {}, "rho": rho, "s0": 0, "s1": 0, "mu0": rng.randint(lo, hi), "mu1": rng.randint(lo, hi)}


def member16t(d, theta):
    """grid16 member in the three-quadric subfamily; returns the member dict with K4, the quadrics and the surface list"""
    assert is_zero(theta["lamp"]) and is_zero(theta["t"]) and theta["s0"] == 0 and theta["s1"] == 0
    mem = WG.member(d, theta)
    l1, l2, l3, l4, l5, l6 = d["l"]
    Q, QD, c2, cp, b = d["Q"], d["QD"], d["c2"], theta["cp"], theta["b"]
    rho = theta["rho"]
    g1 = mem["g"][1]
    v1 = mem["v"][1]
    K4 = add(mul(Q, sub(scale(g1, d["alpha"]), scale(QD, theta["mu0"]))), mul(l3, v1), scale(mul(d["D"], l4), b), mul(l4, l5, l6, mem["mu"]))
    chk = add(scale(mul(Q, QD, rho), c2), scale(mul(l4, l5, l6, d["M3"]), c2 * cp), mul(l1, l2, K4))
    assert is_zero(sub(chk, mem["F"])), "F != c_2 Q Q_D rho + c_2 c' l_4 l_5 l_6 m_1 m_2 m_3 + l_1 l_2 K_4"
    quads = {"Q": Q, "QD": QD, "rho": rho}
    assert all(quad_parts(x)[0] != 0 for x in quads.values()), "a quadric without x_5^2"
    mem.update({"K4": K4, "quads": quads, "cq": c2, "cb": c2 * cp, "A": dict(d["A"]), "B": dict(d["B"]), "kind": "grid16t"})
    surfs = [(f"S_{qk}({a},{bb})", a, bb, qk) for qk in ("Q", "QD", "rho") for a in ("a1", "a2") for bb in BKEYS]
    surfs += [(f"S_Q({a},b1)", a, "b1", "Q") for a in ("a3", "a4", "a5", "a6")]
    mem["surfaces"] = surfs
    return mem


def cofactors16t(d, mem, a_key, b_key, qk):
    """(P_a, P_b, P_Q) with F = a P_a + b P_b + Q_k P_Q (asserted)"""
    quads = mem["quads"]
    if a_key in ("a1", "a2"):
        other = d["A"]["a2" if a_key == "a1" else "a1"]
        Pa = mul(other, mem["K4"])
        Pb = scale(mul(*[d["B"][x] for x in BKEYS if x != b_key]), mem["cb"])
        PQ = scale(mul(*[quads[x] for x in quads if x != qk]), mem["cq"])
        chk = add(mul(d["A"][a_key], Pa), mul(d["B"][b_key], Pb), mul(quads[qk], PQ))
        assert is_zero(sub(chk, mem["F"])), f"cofactor identity fails for S_{qk}({a_key},{b_key})"
        return Pa, Pb, PQ
    assert qk == "Q" and b_key == "b1"
    return WG.cofactors(d, mem, a_key, b_key)


# ---------------------------------------------------------------------------------------------------------
# grid16tt: two complete rows AND the complete column l_4 on three quadrics, with R
# ---------------------------------------------------------------------------------------------------------
# grid16 member with M_02 = 0, M_01 = alpha l_1 l_2 (alpha = +-1), t = 0, lam' = sigma_0 l_4 + sigma_1 L_1,
# s_0 = c_2 sigma_0, s_1 = c_2 sigma_1 (so lam = 0), g_1 = c_2 c' E + c_2 sigma_1 Q - mu_1 l_1 l_2.  Modulo (a, l_4), for a
# in {l_3, n_1, n_2, n_3}, one has F = Q [Q_D g_0 + l_1 l_2 X], X = alpha g_1 + sigma_1 l_3 L_1, so the column is carried by
# three quadrics as soon as X is proportional to one of Q_D, g_0 modulo l_4.  Two couplings:
#   coupling "g0" (the construction):  g_0 = kappa (g_1 + alpha sigma_1 l_3 L_1) + l_4 ell   (kappa = +-1, ell linear),
#        i.e. rho = c_2 (g_0 - c_2 sigma_0 Q + mu_0 l_1 l_2), Q_D = M_00 a FREE even quadric.  Then X = alpha kappa (g_0 - l_4 ell)
#        and with Q_2 = Q_D + alpha kappa l_1 l_2, Q_3 = g_0:
#            F = Q Q_2 Q_3 + c_2 c' prod B + l_1 l_2 K_4'        (rows l_1, l_2: six columns each, three quadrics),
#            F = Q Q_2 Q_3 + c' prod A + l_4 B'                  (column l_4: six rows, three quadrics),
#            K_4' = c' l_3 n_1 n_2 n_3 + l_4 Z,   B' = c_2 c' l_5 l_6 m_1 m_2 m_3 + l_1 l_2 Z,
#            Z = -alpha kappa Q ell + sigma_0 Q l_3 + l_3 rho + l_5 l_6 mu + b D.
#   coupling "QD" (first version, kept as the witness of an obstruction):  Q_D = alpha g_1 + sigma_1 l_3 L_1 + l_4 ell,
#        rho free, Q_2 = Q_D, Q_3 = g_0 + l_1 l_2, Z = -Q ell + sigma_0 Q l_3 + l_3 rho + l_5 l_6 mu + b D.  The same two
#        identities hold, but Q_D = alpha g_1 modulo (l_3, l_4) forces B' = 0 at the four points of V(l_3, n_k, l_4, Q, Q_D)
#        (on l_3 = l_4 = Q = 0 one has B' = L_1 (b l_1 l_2 Q_D - l_5 l_6 g_1) + c_2 c' l_5 l_6 n_1 n_2 n_3), where
#        grad F = B' grad l_4: every member is singular at these twelve points.
# 16 planes, 48 surfaces; A = {l_1, l_2, l_3, n_1, n_2, n_3}, B = {l_4, l_5, l_6, m_1, m_2, m_3}.
def make_16tt(seed, lo=-2, hi=2, flo=-3, fhi=3, coupling="g0"):
    rng = random.Random(seed)
    Q = H.gadd({X5SQ: 1}, WG.rand_quad5(rng, lo, hi))
    ls = [WG.rand_lin(rng, flo, fhi) for _ in range(6)]
    ms = [WG.rand_lin(rng, flo, fhi) for _ in range(3)]
    L1 = WG.rand_lin(rng, flo, fhi)
    beta = [rng.choice([1, -1]) for _ in range(3)]
    par = {"c2": rng.choice([1, -1]), "alpha": rng.choice([1, -1]), "cp": rng.choice([1, -1]), "b": rng.choice([1, -1]), "kappa": rng.choice([1, -1]),
           "sig0": rng.choice([0, 1, -1]), "sig1": rng.choice([1, -1]), "mu0": rng.randint(lo, hi), "mu1": rng.randint(lo, hi)}
    free_quad = H.gadd({X5SQ: rng.choice([1, -1])}, WG.rand_quad5(rng, lo, hi))      # Q_D (coupling g0) or rho (coupling QD)
    if coupling == "QD" and par["sig0"] + free_quad[X5SQ] == 0:
        par["sig0"] = 0                                    # keeps the x_5^2 coefficient of Q_3 = g_0 + l_1 l_2 nonzero
    ell = WG.rand_lin(rng, lo, hi)
    M10, M11 = WG.rand_lin(rng, lo, hi), WG.rand_lin(rng, lo, hi)
    return build_16tt(Q, ls, ms, L1, beta, par, free_quad, ell, M10, M11, seed=seed, coupling=coupling)


def build_16tt(Q, ls, ms, L1, beta, par, free_quad, ell, M10, M11, seed=None, coupling="g0"):
    c2, alpha, cp, b, kappa = par["c2"], par["alpha"], par["cp"], par["b"], par["kappa"]
    sig0, sig1, mu0, mu1 = par["sig0"], par["sig1"], par["mu0"], par["mu1"]
    assert c2 in (1, -1) and alpha in (1, -1) and kappa in (1, -1) and sig1 != 0
    l1, l2, l3, l4, l5, l6 = ls
    l12 = mul(l1, l2)
    d0 = WG.design_from_parts(Q, ls, ms, L1, beta, c2, Q, {}, {}, M10, M11)          # preliminary design: only E is used
    g1 = add(scale(d0["E"], c2 * cp), scale(Q, c2 * sig1), scale(l12, -mu1))
    X = add(scale(g1, alpha), scale(mul(l3, L1), sig1))
    if coupling == "g0":
        g0_target = add(scale(X, alpha * kappa), mul(l4, ell))
        rho = scale(add(g0_target, scale(Q, -c2 * sig0), scale(l12, mu0)), c2)
        M00 = free_quad
    else:
        rho = free_quad
        M00 = add(X, mul(l4, ell))
    d = design16t_from_parts(Q, ls, ms, L1, beta, c2, alpha, M00, M10, M11, seed=seed)
    d["kind"] = "grid16tt"
    theta = {"cp": cp, "b": b, "lamp": add(scale(l4, sig0), scale(L1, sig1)), "t": {}, "rho": rho, "s0": c2 * sig0, "s1": c2 * sig1, "mu0": mu0, "mu1": mu1}
    mem = WG.member(d, theta)
    assert is_zero(mem["lam"]), "lam must vanish"
    assert is_zero(sub(mem["g"][1], g1)), "g_1 is not the quadric used in the coupling"
    g0 = mem["g"][0]
    if coupling == "g0":
        assert is_zero(sub(g0, g0_target)), "g_0 is not kappa (g_1 + alpha sigma_1 l_3 L_1) + l_4 ell"
        Q2, Q3 = add(M00, scale(l12, alpha * kappa)), g0
        Zq = add(scale(mul(Q, ell), -alpha * kappa), scale(mul(Q, l3), sig0), mul(l3, rho), mul(l5, l6, mem["mu"]), scale(d["D"], b))
    else:
        Q2, Q3 = M00, add(g0, l12)
        Zq = add(scale(mul(Q, ell), -1), scale(mul(Q, l3), sig0), mul(l3, rho), mul(l5, l6, mem["mu"]), scale(d["D"], b))
    K4p = add(scale(mul(l3, d["N3"]), cp), mul(l4, Zq))
    Bp = add(scale(mul(l5, l6, d["M3"]), c2 * cp), mul(l12, Zq))
    F = mem["F"]
    core = mul(Q, Q2, Q3)
    assert is_zero(sub(add(core, scale(mul(*d["B"].values()), c2 * cp), mul(l12, K4p)), F)), "F != Q Q_2 Q_3 + c_2 c' prod B + l_1 l_2 K_4'"
    assert is_zero(sub(add(core, scale(mul(*d["A"].values()), cp), mul(l4, Bp)), F)), "F != Q Q_2 Q_3 + c' prod A + l_4 B'"
    quads = {"Q": Q, "Q2": Q2, "Q3": Q3}
    assert all(quad_parts(x)[0] != 0 for x in quads.values()), "a quadric without x_5^2"
    mem.update({"K4p": K4p, "Bp": Bp, "Z": Zq, "quads": quads, "cq": 1, "ca": cp, "cb": c2 * cp, "A": dict(d["A"]), "B": dict(d["B"]), "kind": "grid16tt",
                "par": dict(par), "free_quad": free_quad, "ell": ell, "coupling": coupling})
    surfs = [(f"S_{qk}({a},{bb})", a, bb, qk) for qk in ("Q", "Q2", "Q3") for a in ("a1", "a2") for bb in BKEYS]
    surfs += [(f"S_{qk}({a},b1)", a, "b1", qk) for qk in ("Q", "Q2", "Q3") for a in ("a3", "a4", "a5", "a6")]
    mem["surfaces"] = surfs
    return d, mem


def cofactors16tt(d, mem, a_key, b_key, qk):
    quads = mem["quads"]
    A, B = mem["A"], mem["B"]
    PQ = scale(mul(*[quads[x] for x in quads if x != qk]), mem["cq"])
    if a_key in ("a1", "a2"):
        other = A["a2" if a_key == "a1" else "a1"]
        Pa = mul(other, mem["K4p"])
        Pb = scale(mul(*[B[x] for x in BKEYS if x != b_key]), mem["cb"])
    else:
        assert b_key == "b1"
        Pa = scale(mul(*[A[x] for x in AKEYS if x != a_key]), mem["ca"])
        Pb = mem["Bp"]
    chk = add(mul(A[a_key], Pa), mul(B[b_key], Pb), mul(quads[qk], PQ))
    assert is_zero(sub(chk, mem["F"])), f"cofactor identity fails for S_{qk}({a_key},{b_key})"
    return Pa, Pb, PQ


def make_design21t(seed, lo=-2, hi=2, flo=-3, fhi=3):
    rng = random.Random(seed)
    Q = H.gadd({X5SQ: 1}, WG.rand_quad5(rng, lo, hi))
    ls = [WG.rand_lin(rng, flo, fhi) for _ in range(6)]
    ms = [WG.rand_lin(rng, flo, fhi) for _ in range(3)]
    L1 = WG.rand_lin(rng, flo, fhi)
    beta = [rng.choice([1, -1]) for _ in range(3)]
    betap3 = rng.choice([1, -1, 2, -2])
    x1 = rng.choice([1, -1, 2, -2])
    c2 = rng.choice([1, -1])
    cp = rng.choice([1, -1, 2, -2])
    b = rng.choice([1, -1])
    alpha = rng.choice([1, -1, 2, -2])
    zeta1, eta = WG.rand_lin(rng, lo, hi), WG.rand_lin(rng, lo, hi)
    M10, M11 = WG.rand_lin(rng, lo, hi), WG.rand_lin(rng, lo, hi)
    return design21t_from_parts(Q, ls, ms, L1, beta, betap3, x1, c2, cp, b, alpha, zeta1, eta, M10, M11, seed=seed)


def design21t_from_parts(Q, ls, ms, L1, beta, betap3, x1, c2, cp, b, alpha, zeta1, eta, M10, M11, seed=None):
    AD = scale(mul(ls[0], ls[1]), alpha)
    d = WG.design21_from_parts(Q, ls, ms, L1, beta, betap3, x1, c2, cp, b, zeta1, eta, AD, {}, M10, M11, seed=seed)
    d["kind"] = "grid21t"
    d["alpha"] = alpha
    return d


def rand_theta21t(rng, d, lo=-2, hi=2):
    nz = [x for x in range(lo, hi + 1) if x]
    sig0, sig1 = rng.choice([1, -1]), rng.choice([0, 0, 1, -1])
    lamp = add(scale(d["L0"], sig0), scale(d["L1"], sig1))
    return {"lamp": lamp, "t": WG.rand_lin(rng, lo, hi), "zeta0": WG.rand_lin(rng, lo, hi), "s0": d["c2"] * sig0, "s1": d["c2"] * sig1, "sig0": sig0, "sig1": sig1}


def member21t(d, theta):
    th = {k: theta[k] for k in ("lamp", "t", "zeta0", "s0", "s1")}
    mem = WG.member21(d, th)
    assert is_zero(mem["lam"]), "lam must vanish in the three-quadric subfamily"
    l1, l2, l3, l4, l5, l6 = d["l"]
    Q, QD, b = d["Q"], d["QD"], d["b"]
    g0, g1 = mem["g"][0], mem["g"][1]
    K4 = add(mul(Q, add(scale(g1, d["alpha"]), mul(l3, th["lamp"]), scale(mul(d["L1"], d["n3"]), b))), mul(d["n3"], mem["C3"]))
    chk = add(mul(Q, QD, g0), scale(mul(*mem["B"].values()), mem["cb"]), mul(l1, l2, K4))
    assert is_zero(sub(chk, mem["F"])), "F != Q Q_D g_0 + c_b prod B + l_1 l_2 K_4"
    quads = {"Q": Q, "QD": QD, "g0": g0}
    assert all(quad_parts(x)[0] != 0 for x in quads.values()), "a quadric without x_5^2"
    mem.update({"K4": K4, "quads": quads, "cq": 1, "kind": "grid21t", "theta_full": theta})
    surfs = [(f"S_{qk}({a},{bb})", a, bb, qk) for qk in ("Q", "QD", "g0") for a in ("a1", "a2") for bb in BKEYS]
    surfs += [(f"S_Q(a3,{bb})", "a3", bb, "Q") for bb in BKEYS]
    surfs += [(f"S_Q({a},b1)", a, "b1", "Q") for a in ("a4", "a5", "a6")]
    mem["surfaces"] = surfs
    return mem


def cofactors21t(d, mem, a_key, b_key, qk):
    quads = mem["quads"]
    A, B = mem["A"], mem["B"]
    if a_key in ("a1", "a2"):
        other = A["a2" if a_key == "a1" else "a1"]
        Pa = mul(other, mem["K4"])
        Pb = scale(mul(*[B[x] for x in BKEYS if x != b_key]), mem["cb"])
        PQ = scale(mul(*[quads[x] for x in quads if x != qk]), mem["cq"])
        chk = add(mul(A[a_key], Pa), mul(B[b_key], Pb), mul(quads[qk], PQ))
        assert is_zero(sub(chk, mem["F"])), f"cofactor identity fails for S_{qk}({a_key},{b_key})"
        return Pa, Pb, PQ
    assert qk == "Q"
    return WG.grid21_cofactors(mem, a_key, b_key)


def three_quadric_points_bad(d, mem):
    """Exact necessary conditions for smoothness of a three-quadric determinantal member (rows a1 = l_1, a2 = l_2).
    (i) at the two points of V(Q_k) over p = V(l_1, l_2, beta, beta') the sextic is F = c Q_1 Q_2 Q_3 + c_b prod B up to
    order two, so X is singular iff a second quadric vanishes there: e_k q_k'(p) = e_k' q_k(p);
    (ii) hidden dependences among the forms of the planted planes.  Returns the list of failures."""
    quads = mem["quads"]
    A, B = mem["A"], mem["B"]
    parts = {k: quad_parts(q) for k, q in quads.items()}
    bad = []
    keys = list(quads)
    for (b, b2) in itertools.combinations(BKEYS, 2):
        pt = point_of([A["a1"], A["a2"], B[b], B[b2]])
        if pt is None:
            bad.append(("a1", "a2", b, b2, "dependent"))
            continue
        vals = {k: ev5(parts[k][1], pt) for k in keys}
        for k, k2 in itertools.combinations(keys, 2):
            if parts[k][0] * vals[k2] == parts[k2][0] * vals[k]:
                bad.append(("a1", "a2", b, b2, k, k2))
    return bad


def gradient_parts(F):
    """the six polynomials dF/dx_0, .., dF/dx_4 and (dF/dx_5) / x_5 of an x_5-even form (all even in x_5)"""
    parts = [dict() for _ in range(6)]
    for mm, c in F.items():
        for j in range(5):
            if mm[j]:
                m2 = list(mm)
                m2[j] -= 1
                parts[j][tuple(m2)] = parts[j].get(tuple(m2), 0) + c * mm[j]
        if mm[5]:
            m2 = list(mm)
            m2[5] -= 2
            parts[5][tuple(m2)] = parts[5].get(tuple(m2), 0) + c * mm[5]
    return parts


def _ev_mod(G, pw, ypw, p):
    tot = 0
    for mm, c in G.items():
        tot += c * pw[0][mm[0]] * pw[1][mm[1]] * pw[2][mm[2]] * pw[3][mm[3]] * pw[4][mm[4]] * ypw[mm[5] // 2]
    return tot % p if p else tot


def singular_over_points(F, points, quads, p=None):
    """points: dict label -> integer point of P^4; quads: dict key -> even quadric e x_5^2 + q.  For every point and
    every quadric the two points of X over it with x_5^2 = y = -q(pt) / e are tested: all six partial derivatives of F
    vanish there (modulo the prime p, or exactly over Q when p is None).  Returns the list of (label, quadric key) of
    singular points.  (F must vanish there for the answer to be meaningful; this is the caller's business.)"""
    parts = gradient_parts(F)
    bad = []
    for key, Q in quads.items():
        e, q = quad_parts(Q)
        for label, pt in points.items():
            if p:
                pw = [[pow(int(pt[i]), k, p) for k in range(7)] for i in range(5)]
                qv = _ev_mod(q, pw, [1] * 4, p)
                y = (-qv * pow(e, p - 2, p)) % p
                ypw = [pow(y, k, p) for k in range(4)]
                vals = [_ev_mod(G, pw, ypw, p) for G in parts]
                fval = _ev_mod(F, pw, ypw, p)
            else:
                y = -ev5(q, pt) / e
                vals = [ev5(G, pt, y) for G in parts]
                fval = ev5(F, pt, y)
            if fval == 0 and all(v == 0 for v in vals[:5]) and (y == 0 or vals[5] == 0):
                bad.append((label, key))
    return bad


def grid_points(forms, akeys, bkeys):
    """the points V(a, a', b, b') of P^4 for all pairs of a-forms and pairs of b-forms (dependent quadruples skipped)"""
    pts = {}
    for (a, a2) in itertools.combinations(akeys, 2):
        for (b, b2) in itertools.combinations(bkeys, 2):
            pt = point_of([forms[a], forms[a2], forms[b], forms[b2]])
            if pt is not None:
                pts[f"{a},{a2},{b},{b2}"] = pt
    return pts


def line_groups(surfaces):
    """complete lines of a planted configuration (surfaces: list of dicts with name, a, b, q): (form, quadric) with six
    surfaces (class sum 2 h^2) and planes (a, b) with three quadrics (class sum h^2); dict label -> surface names"""
    groups = {}
    for s in surfaces:
        groups.setdefault(("row", s["a"], s["q"]), []).append(s["name"])
        groups.setdefault(("col", s["b"], s["q"]), []).append(s["name"])
        groups.setdefault(("plane", s["a"], s["b"]), []).append(s["name"])
    out = {}
    for key, names in groups.items():
        if (key[0] in ("row", "col") and len(names) == 6) or (key[0] == "plane" and len(names) == 3):
            out["|".join(key)] = names
    # the ruled grid: a row of the second grid consists of four surfaces on E and the two surfaces S_1(a, b_1), S_1(a, b_2)
    by_name = {s["name"] for s in surfaces}
    for key, names in groups.items():
        if key[0] == "row" and key[2] == "E" and len(names) == 4:
            extra = [f"S1({key[1]},b1)", f"S1({key[1]},b2)"]
            if all(x in by_name for x in extra):
                out["rowE|" + key[1]] = names + extra
    return out


def restrict_to_plane(G, a, b):
    """restriction of an x_5-even form G to the linear space V(a, b) of P^5 (a, b linear forms in x_0..x_4): the
    coordinates x_0, x_1, x_2 are reused as parameters of the plane V(a, b) of P^4, x_5 is kept"""
    ca, cb = H.lin_coeffs(a)[:5], H.lin_coeffs(b)[:5]
    pts = H.left_kernel_Q([[ca[i], cb[i]] for i in range(5)])[1]
    assert len(pts) == 3, "the two forms are dependent"
    subs = [H.lin([pts[0][i], pts[1][i], pts[2][i], 0, 0, 0]) for i in range(5)]
    out = {}
    for mm, c in G.items():
        term = {(0, 0, 0, 0, 0, mm[5]): c}
        for i in range(5):
            for _ in range(mm[i]):
                term = H.gmul(term, subs[i])
        out = H.gadd(out, term)
    return H.gclean(out)


def hidden_pairs(forms, surfs):
    """pairs of planted planes without a common form key whose four forms are dependent (they would share a line), and
    pairs with a common form whose three forms are dependent (the planes would coincide)"""
    vec = {k: H.lin_coeffs(forms[k])[:5] for k in forms}
    planes = sorted({(a, b) for (_, a, b, _) in surfs})
    bad = []
    for (a, b), (a2, b2) in itertools.combinations(planes, 2):
        keys = sorted({a, b, a2, b2})
        if WG.rank_Q([vec[k] for k in keys]) < len(keys):
            bad.append(((a, b), (a2, b2)))
    return bad
