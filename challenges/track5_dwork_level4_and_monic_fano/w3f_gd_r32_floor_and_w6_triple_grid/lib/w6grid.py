#!/usr/bin/env python3
"""w6grid.py: grid plantings on x_5-even sextic fourfolds (Wave 3e, Task 2).

PLANE LEMMA.  Let F be an x_5-even sextic, Q = e x_5^2 + q(x_0..x_4) an even quadric, and
    Phi_Q(x_0..x_4) = e^3 F(x, x_5^2 -> -q / e)
the sextic form obtained by eliminating x_5^2.  For linear forms a, b in x_0..x_4 the weighted complete
intersection S(a, b) = V(a, b, Q) (type (1,1,2) in P(1^5, 2), tau-invariant) lies on X = V(F) if and only if the
plane V(a, b) of P^4 lies on the sextic threefold Y_Q = V(Phi_Q).  (F = Phi_Q / e^3 modulo Q.)  So planted
surfaces with a common quadric are planes on one sextic threefold, and a threefold of the shape
    Phi = (product of the a_i) A + (product of the b_j) B
contains the planes V(a_i, b_j): a GRID.  Two grid surfaces sharing a linear form meet along a conic, two others
meet in the two points over V(a, a', b, b').

GRID DATUM inside the deg(D) = 3 determinantal family.  F = w . g + D h with w = M^T u, D = det M,
deg u = (2,3,3), deg M = [[2,2,1],[1,1,0],[1,1,0]], deg g = (2,2,3), deg h = 3.  Take
    u = (Q, l_1 l_2 l_3, l_4 l_5 l_6),       M_12 = 1, M_22 = c_2,
    L_0 = c_2 M_10 - M_20 = l_4,             L_1 = c_2 M_11 - M_21          (the two linear forms of the splitting
                                              D = L_1 Q_D - L_0 A_D of Wave 3c),
    h = b l_1 l_2 l_4.
Then F = Q v_0 + l_1 l_2 l_3 v_1 + l_4 l_5 l_6 v_2 + b D l_1 l_2 l_4 with v = M g, and (v_1, v_2) range over the pairs
of even cubics with c_2 v_1 - v_2 in (L_0, L_1).  With m_1, m_2, m_3 linear, n_k = m_k + beta_k L_1 and
    v_1 = c' n_1 n_2 n_3 + Q lam' + l_4 rho,        v_2 = c_2 c' m_1 m_2 m_3 + Q lam + l_1 l_2 mu,
    lam = c_2 lam' - s_0 L_0 - s_1 L_1,             mu = mu_0 L_0 + mu_1 L_1,
the linkage is solved by the explicit integer forms
    g_0 = s_0 Q + c_2 rho - mu_0 l_1 l_2 + t L_1,
    g_1 = c_2 c' E + s_1 Q - mu_1 l_1 l_2 - t L_0,      E = (n_1 n_2 n_3 - m_1 m_2 m_3) / L_1,
    g_2 = v_1 - M_10 g_0 - M_11 g_1
(parameters: c', b integers; lam', t linear forms in x_0..x_4; rho an even quadric; s_0, s_1, mu_0, mu_1 integers).
Modulo (Q, l_i), i = 1, 2:  F = c_2 c' l_4 l_5 l_6 m_1 m_2 m_3      (two ROWS of six faces),
modulo (Q, l_4):            F = c' l_1 l_2 l_3 n_1 n_2 n_3          (one COLUMN of six faces),
so X contains the sixteen surfaces S(l_i, beta) (i = 1, 2; beta in {l_4, l_5, l_6, m_1, m_2, m_3}) and
S(alpha, l_4) (alpha in {l_3, n_1, n_2, n_3}), for every value of the parameters, with the cofactors below; and
it contains the determinantal residual R = V(w, D).  No condition is imposed on g beyond the shape above, and
F is not in (u) when b != 0.

Polynomials are dicts {6-tuple exponent: int}; everything here is exact integer arithmetic (lib/w6hexa.py).
"""
from __future__ import annotations

import itertools
import random
import sys
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import w6hexa as H  # noqa: E402

Z6 = (0,) * 6
X5SQ = (0, 0, 0, 0, 0, 2)
ONE = {Z6: 1}


def add(*fs):
    out = {}
    for f in fs:
        out = H.gadd(out, f)
    return out


def sub(f, g):
    return H.gadd(f, g, None, -1)


def mul(*fs):
    out = dict(ONE)
    for f in fs:
        out = H.gmul(out, f)
    return out


def scale(f, c):
    return H.gscale(f, c)


def is_zero(f):
    return H.gclean(f) == {}


def content(f):
    g = 0
    for c in f.values():
        g = gcd(g, abs(c))
    return g


def rand_lin(rng, lo=-2, hi=2):
    """random linear form in x_0..x_4 with at least two nonzero coefficients"""
    while True:
        c = [rng.randint(lo, hi) for _ in range(5)] + [0]
        if sum(1 for x in c if x) >= 2:
            return H.lin(c)


def rand_quad5(rng, lo=-2, hi=2):
    return H.gclean({m: rng.randint(lo, hi) for m in H.monomials_n(2, range(5))})


def rand_even(d, rng, lo=-2, hi=2):
    return H.gclean({m: rng.randint(lo, hi) for m in H.even_monomials(d)})


# ---------------------------------------------------------------------------------------------------------
# the grid datum
# ---------------------------------------------------------------------------------------------------------
def make_design(seed, lo=-2, hi=2):
    rng = random.Random(seed)
    q = rand_quad5(rng, lo, hi)
    Q = H.gadd({X5SQ: 1}, q)
    l = [None] + [rand_lin(rng, lo, hi) for _ in range(6)]            # l[1..6]
    m = [None] + [rand_lin(rng, lo, hi) for _ in range(3)]            # m[1..3]
    L1 = rand_lin(rng, lo, hi)
    beta = [None] + [rng.choice([1, -1]) for _ in range(3)]
    c2 = rng.choice([1, -1, 2, -2])
    M00 = rand_even(2, rng, lo, hi)
    if M00.get(X5SQ, 0) == 0:
        M00[X5SQ] = 1
    M01 = rand_even(2, rng, lo, hi)
    M02, M10, M11 = rand_lin(rng, lo, hi), rand_lin(rng, lo, hi), rand_lin(rng, lo, hi)
    return design_from_parts(Q, l[1:], m[1:], L1, beta[1:], c2, M00, M01, M02, M10, M11, seed=seed)


def design_from_parts(Q, ls, ms, L1, beta, c2, M00, M01, M02, M10, M11, seed=None):
    l = [None] + list(ls)
    m = [None] + list(ms)
    bt = [None] + list(beta)
    n = [None] + [H.gadd(m[k], scale(L1, bt[k])) for k in (1, 2, 3)]
    L0 = l[4]
    M20 = sub(scale(M10, c2), L0)
    M21 = sub(scale(M11, c2), L1)
    M = [[M00, M01, M02], [M10, M11, dict(ONE)], [M20, M21, {Z6: c2}]]
    u = [Q, mul(l[1], l[2], l[3]), mul(l[4], l[5], l[6])]
    N = [[M[j][i] for j in range(3)] for i in range(3)]
    D = H.det3(N)
    w = H.w_of(u, M)
    s = H.split_D(M)
    assert s["c1"] == 1 and s["c2"] == c2 and is_zero(sub(s["L0"], L0)) and is_zero(sub(s["L1"], L1)) and H.check_split(M, D), "splitting of D"
    M3 = mul(m[1], m[2], m[3])
    N3 = mul(n[1], n[2], n[3])
    # E = (N3 - M3) / L1, written out (no division)
    E = add(scale(mul(m[2], m[3]), bt[1]), scale(mul(m[1], m[3]), bt[2]), scale(mul(m[1], m[2]), bt[3]),
            mul(L1, add(scale(m[3], bt[1] * bt[2]), scale(m[2], bt[1] * bt[3]), scale(m[1], bt[2] * bt[3]))),
            scale(mul(L1, L1), bt[1] * bt[2] * bt[3]))
    assert is_zero(sub(sub(N3, M3), mul(L1, E))), "E identity"
    rows_a = {"a1": l[1], "a2": l[2], "a3": l[3], "a4": n[1], "a5": n[2], "a6": n[3]}
    cols_b = {"b1": l[4], "b2": l[5], "b3": l[6], "b4": m[1], "b5": m[2], "b6": m[3]}
    return {"seed": seed, "Q": Q, "l": l[1:], "m": m[1:], "n": n[1:], "L0": L0, "L1": L1, "beta": list(beta), "c2": c2,
            "M": M, "u": u, "w": w, "D": D, "QD": s["QD"], "AD": s["AD"], "M3": M3, "N3": N3, "E": E, "A": rows_a, "B": cols_b}


def surface_index(design):
    """the sixteen planted surfaces as (name, key of A, key of B): two rows a1, a2 and the column b1"""
    out = [(f"S({a},{b})", a, b) for a in ("a1", "a2") for b in ("b1", "b2", "b3", "b4", "b5", "b6")]
    out += [(f"S({a},b1)", a, "b1") for a in ("a3", "a4", "a5", "a6")]
    return out


def rand_theta(rng, lo=-2, hi=2):
    nz = [x for x in range(lo, hi + 1) if x]
    return {"cp": rng.choice(nz), "b": rng.choice(nz), "lamp": rand_lin(rng, lo, hi), "t": rand_lin(rng, lo, hi), "rho": rand_even(2, rng, lo, hi),
            "s0": rng.randint(lo, hi), "s1": rng.randint(lo, hi), "mu0": rng.randint(lo, hi), "mu1": rng.randint(lo, hi)}


def member(design, theta):
    """the member of the grid family with parameters theta; all identities are asserted exactly"""
    d = design
    Q, L0, L1, c2, M = d["Q"], d["L0"], d["L1"], d["c2"], d["M"]
    l1, l2, l3, l4, l5, l6 = d["l"]
    cp, b = theta["cp"], theta["b"]
    l12 = mul(l1, l2)
    v1 = add(scale(d["N3"], cp), mul(Q, theta["lamp"]), mul(l4, theta["rho"]))
    lam = sub(sub(scale(theta["lamp"], c2), scale(L0, theta["s0"])), scale(L1, theta["s1"]))
    mu = add(scale(L0, theta["mu0"]), scale(L1, theta["mu1"]))
    v2 = add(scale(d["M3"], c2 * cp), mul(Q, lam), mul(l12, mu))
    g0 = add(scale(Q, theta["s0"]), scale(theta["rho"], c2), scale(l12, -theta["mu0"]), mul(theta["t"], L1))
    g1 = add(scale(d["E"], c2 * cp), scale(Q, theta["s1"]), scale(l12, -theta["mu1"]), scale(mul(theta["t"], L0), -1))
    g2 = sub(sub(v1, mul(M[1][0], g0)), mul(M[1][1], g1))
    assert is_zero(sub(add(mul(M[2][0], g0), mul(M[2][1], g1), scale(g2, c2)), v2)), "linkage: (M g)_2 != v_2"
    assert is_zero(sub(add(mul(M[1][0], g0), mul(M[1][1], g1), g2), v1)), "(M g)_1 != v_1"
    v0 = add(mul(M[0][0], g0), mul(M[0][1], g1), mul(M[0][2], g2))
    h = scale(mul(l12, l4), b)
    g = [g0, g1, g2]
    F = add(*[mul(d["w"][j], g[j]) for j in range(3)], mul(d["D"], h))
    Fu = add(mul(Q, v0), mul(d["u"][1], v1), mul(d["u"][2], v2), mul(d["D"], h))
    assert is_zero(sub(F, Fu)), "F != u . v + D h"
    assert all(mm[5] % 2 == 0 for mm in F), "F is not even in x_5"
    return {"g": g, "h": h, "F": H.gclean(F), "v": [v0, v1, v2], "lam": lam, "mu": mu, "theta": theta}


def cofactors(design, mem, a_key, b_key):
    """(P_a, P_b, P_Q) with F = a P_a + b P_b + Q P_Q exactly (asserted).  Rows a1, a2: any b; column b1: any a."""
    d = design
    Q = d["Q"]
    l1, l2, l3, l4, l5, l6 = d["l"]
    th = mem["theta"]
    v0, v1, v2 = mem["v"]
    a, b = d["A"][a_key], d["B"][b_key]
    if a_key in ("a1", "a2"):
        other = l2 if a_key == "a1" else l1
        PQ = add(v0, mul(l4, l5, l6, mem["lam"]))
        Pa = mul(other, add(mul(l3, v1), scale(mul(d["D"], l4), th["b"]), mul(l4, l5, l6, mem["mu"])))
        Pb = scale(mul(*[d["B"][k] for k in ("b1", "b2", "b3", "b4", "b5", "b6") if k != b_key]), d["c2"] * th["cp"])
    else:
        assert b_key == "b1", "only the column b1 is complete"
        PQ = add(v0, mul(l1, l2, l3, th["lamp"]))
        Pb = add(mul(l1, l2, l3, th["rho"]), mul(l5, l6, v2), scale(mul(d["D"], l1, l2), th["b"]))
        Pa = scale(mul(*[d["A"][k] for k in ("a1", "a2", "a3", "a4", "a5", "a6") if k != a_key]), th["cp"])
    chk = add(mul(a, Pa), mul(b, Pb), mul(Q, PQ))
    assert is_zero(sub(chk, mem["F"])), f"cofactor identity fails for S({a_key},{b_key})"
    return Pa, Pb, PQ


# ---------------------------------------------------------------------------------------------------------
# the plane lemma: Phi_Q and the planes on it
# ---------------------------------------------------------------------------------------------------------
def phi_Q(F, Q):
    """e^3 F(x, x_5^2 -> -q/e): the sextic form in x_0..x_4 cut by F on the quadric fourfold V(Q)"""
    e = Q[X5SQ]
    q = {mm: c for mm, c in Q.items() if mm != X5SQ}
    assert all(mm[5] == 0 for mm in q)
    qp = [dict(ONE)]
    for _ in range(3):
        qp.append(mul(qp[-1], scale(q, -1)))
    out = {}
    for mm, c in F.items():
        k = mm[5] // 2
        base = {mm[:5] + (0,): c * e ** (3 - k)}
        out = H.gadd(out, mul(base, qp[k]))
    return H.gclean(out)


def plane_on_threefold(Phi, a, b):
    """exact test whether the plane V(a, b) of P^4 lies on V(Phi): substitute a parametrisation of the plane"""
    ca, cb = H.lin_coeffs(a)[:5], H.lin_coeffs(b)[:5]
    pts = H.left_kernel_Q([[ca[i], cb[i]] for i in range(5)])[1]          # integer points spanning {a = b = 0}
    if len(pts) != 3:
        return False
    subs = [H.lin([pts[0][i], pts[1][i], pts[2][i], 0, 0, 0]) for i in range(5)]
    out = {}
    for mm, c in Phi.items():
        term = {Z6: c}
        for i in range(5):
            for _ in range(mm[i]):
                term = H.gmul(term, subs[i])
        out = H.gadd(out, term)
    return H.gclean(out) == {}


# ---------------------------------------------------------------------------------------------------------
# the complete 6 x 6 grid in the full family of x_5-even sextics (no determinantal datum, no residual)
# ---------------------------------------------------------------------------------------------------------
def make_grid66(seed, lo=-2, hi=2):
    rng = random.Random(seed)
    q = rand_quad5(rng, lo, hi)
    Q = H.gadd({X5SQ: 1}, q)
    A = [rand_lin(rng, lo, hi) for _ in range(6)]
    B = [rand_lin(rng, lo, hi) for _ in range(6)]
    ca, cb = rng.choice([1, -1]), rng.choice([1, -1, 2, -2])
    G4 = rand_even(4, rng, lo, hi)
    if G4.get((0, 0, 0, 0, 0, 4), 0) == 0:
        G4[(0, 0, 0, 0, 0, 4)] = 1
    F = add(scale(mul(*A), ca), scale(mul(*B), cb), mul(Q, G4))
    return {"seed": seed, "Q": Q, "A": {f"a{i+1}": A[i] for i in range(6)}, "B": {f"b{j+1}": B[j] for j in range(6)}, "ca": ca, "cb": cb, "G4": G4, "F": H.gclean(F)}


def grid66_cofactors(g66, a_key, b_key):
    A, B = g66["A"], g66["B"]
    Pa = scale(mul(*[A[k] for k in A if k != a_key]), g66["ca"])
    Pb = scale(mul(*[B[k] for k in B if k != b_key]), g66["cb"])
    chk = add(mul(A[a_key], Pa), mul(B[b_key], Pb), mul(g66["Q"], g66["G4"]))
    assert is_zero(sub(chk, g66["F"]))
    return Pa, Pb, g66["G4"]


# ---------------------------------------------------------------------------------------------------------
# predicted intersection form of grid surfaces (primitive parts), as exact rationals
# ---------------------------------------------------------------------------------------------------------
def predicted_gram(pairs):
    """pairs: list of (a_key, b_key).  S^2 = 34, S.S' = -6 if the two surfaces share a linear form (they meet along
    a conic), 2 otherwise (two points), S.h^2 = 2, h^4 = 6; primitive pairing <S', T'> = S.T - 2/3.
    Returns the matrix of 3 <S', T'> (integers): 100 on the diagonal, -20 for conic-sharing pairs, 4 otherwise."""
    n = len(pairs)
    G = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                G[i][j] = 100
            elif pairs[i][0] == pairs[j][0] or pairs[i][1] == pairs[j][1]:
                G[i][j] = -20
            else:
                G[i][j] = 4
    return G


def rank_Q(Mx):
    """exact rank of an integer matrix (fraction-free elimination with Python integers)"""
    from fractions import Fraction
    A = [[Fraction(x) for x in row] for row in Mx]
    r = 0
    ncol = len(A[0]) if A else 0
    for c in range(ncol):
        piv = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = 1 / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        r += 1
    return r


# ---------------------------------------------------------------------------------------------------------
# the COMPLETE 6 x 6 grid inside the determinantal family, with the residual R (grid36)
# ---------------------------------------------------------------------------------------------------------
# Datum: u = (Q, l_1 l_2 l_3, l_4 l_5 l_6), M_12 = 1, M_22 = c_2, L_0 = l_4, L_1 free, and
#     M_00 = Q_D + M_02 M_10,   Q_D = Q + alpha n_1 n_2 + l_3 zeta,
#     M_01 = A_D + M_02 M_11,   A_D = -alpha' n_1 n_2 + l_3 xi                    (zeta, xi linear forms),
# so that, with l_D = alpha L_1 + alpha' l_4 and q_a = L_1 zeta - l_4 xi,
#     D = L_1 Q_D - L_0 A_D = L_1 Q + n_1 n_2 l_D + l_3 q_a.
# Here n_k = m_k + eps_k with eps_k = beta_k L_1 + beta'_k L_0, so n_k = m_k modulo (L_0, L_1).  With
#     h   = b l_1 l_2 n_3,
#     v_1 = c' n_1 n_2 n_3 - b n_3 q_a + Q lam',        v_2 = c_2 c' m_1 m_2 m_3 + Q lam,
#     lam = c_2 lam' - s_0 L_0 - s_1 L_1,               n_1 n_2 n_3 - m_1 m_2 m_3 = L_1 E_1 + L_0 E_0,
#     g_0 = s_0 Q + c_2 c' E_0 + c_2 b n_3 xi + t L_1,   g_1 = s_1 Q + c_2 c' E_1 - c_2 b n_3 zeta - t L_0,
#     g_2 = v_1 - M_10 g_0 - M_11 g_1
# (so that (M g)_1 = v_1 and (M g)_2 = c_2 v_1 - L_0 g_0 - L_1 g_1 = v_2) one gets, exactly,
#     F = w . g + D h = Q G_4 + l_1 l_2 n_1 n_2 n_3 l_o + c_2 c' l_4 l_5 l_6 m_1 m_2 m_3,       l_o = c' l_3 + b l_D,
# (the two terms b l_1 l_2 l_3 n_3 q_a cancel).  So X contains the complete 6 x 6 grid on
# A = {l_1, l_2, l_o, n_1, n_2, n_3}, B = {l_4, l_5, l_6, m_1, m_2, m_3} and the residual R = V(w, D), and F is not in (u)
# when b alpha != 0: X contains seven of the nine components of V(u) (S(l_o, l_4) = S(l_3, l_4), but neither
# S(l_3, l_5) nor S(l_3, l_6)).  The forms zeta, xi matter: for zeta = xi = 0 the first two rows of M are
# proportional on the threefolds V(Q, n_1), V(Q, n_2), v_0 vanishes there, and every member has nodes over the
# points V(n_i, l_j, b, b') with b in {l_4, l_5, l_6} (found by machine: 110 singular points on the first draw).
# WARNING (Theorem 16 (b) of REPORT_W3E.md): also with general zeta, xi EVERY member of this family is singular, at
# the two points over each of V(l_3, L_0, L_1, m_k), k = 1, 2 (there four planted surfaces meet, h does not vanish,
# and the gradient identity forces Q_D = A_D = v_0 = 0).  The family is kept as the exact witness of that
# obstruction (node_G4, grid_nodes_with_G4_zero); no smooth member exists and none is claimed.
def make_design36(seed, lo=-2, hi=2, flo=-3, fhi=3):
    """the linear forms of the grid are drawn from the larger box [flo, fhi] to make accidental dependencies of four
    forms rare"""
    rng = random.Random(seed)
    q = rand_quad5(rng, lo, hi)
    Q = H.gadd({X5SQ: 1}, q)
    ls = [rand_lin(rng, flo, fhi) for _ in range(6)]
    ms = [rand_lin(rng, flo, fhi) for _ in range(3)]
    L1 = rand_lin(rng, flo, fhi)
    while True:
        beta = [rng.choice([1, -1]) for _ in range(3)]
        betap = [rng.choice([1, -1, 2, -2]) for _ in range(3)]
        if all(beta[k] * betap[j] != beta[j] * betap[k] for k in range(3) for j in range(k)):
            break
    c2 = rng.choice([1, -1, 2, -2])
    while True:
        alpha, alphap = rng.choice([1, -1]), rng.choice([1, -1, 2, -2, 3, -3])
        if all(alpha * betap[k] != alphap * beta[k] for k in range(3)):       # l_D not proportional to an eps_k
            break
    M02, M10, M11 = rand_lin(rng, lo, hi), rand_lin(rng, lo, hi), rand_lin(rng, lo, hi)
    zeta, xi = rand_lin(rng, lo, hi), rand_lin(rng, lo, hi)
    return design36_from_parts(Q, ls, ms, L1, beta, betap, c2, alpha, alphap, M02, M10, M11, zeta, xi, seed=seed)


def design36_from_parts(Q, ls, ms, L1, beta, betap, c2, alpha, alphap, M02, M10, M11, zeta, xi, seed=None):
    l = [None] + list(ls)
    m = [None] + list(ms)
    L0 = l[4]
    eps = [None] + [add(scale(L1, beta[k]), scale(L0, betap[k])) for k in range(3)]
    n = [None] + [add(m[k], eps[k]) for k in (1, 2, 3)]
    n12 = mul(n[1], n[2])
    QD = add(Q, scale(n12, alpha), mul(l[3], zeta))
    AD = add(scale(n12, -alphap), mul(l[3], xi))
    M00 = add(QD, mul(M02, M10))
    M01 = add(AD, mul(M02, M11))
    M20 = sub(scale(M10, c2), L0)
    M21 = sub(scale(M11, c2), L1)
    M = [[M00, M01, M02], [M10, M11, dict(ONE)], [M20, M21, {Z6: c2}]]
    u = [Q, mul(l[1], l[2], l[3]), mul(l[4], l[5], l[6])]
    N = [[M[j][i] for j in range(3)] for i in range(3)]
    D = H.det3(N)
    w = H.w_of(u, M)
    lD = add(scale(L1, alpha), scale(L0, alphap))
    qa = sub(mul(L1, zeta), mul(L0, xi))
    s = H.split_D(M)
    assert s["c1"] == 1 and is_zero(sub(s["QD"], QD)) and is_zero(sub(s["AD"], AD)) and H.check_split(M, D), "splitting of D"
    assert is_zero(sub(D, add(mul(L1, Q), mul(n12, lD), mul(l[3], qa)))), "D != L_1 Q + n_1 n_2 l_D + l_3 q_a"
    M3, N3 = mul(m[1], m[2], m[3]), mul(n[1], n[2], n[3])
    # telescoping: N3 - M3 = eps_1 m_2 m_3 + n_1 eps_2 m_3 + n_1 n_2 eps_3 = L_1 E_1 + L_0 E_0
    T = [mul(m[2], m[3]), mul(n[1], m[3]), n12]
    E1 = add(*[scale(T[k], beta[k]) for k in range(3)])
    E0 = add(*[scale(T[k], betap[k]) for k in range(3)])
    assert is_zero(sub(sub(N3, M3), add(mul(L1, E1), mul(L0, E0)))), "E identity"
    return {"seed": seed, "kind": "grid36", "Q": Q, "l": l[1:], "m": m[1:], "n": n[1:], "L0": L0, "L1": L1, "beta": list(beta), "betap": list(betap), "c2": c2,
            "alpha": alpha, "alphap": alphap, "zeta": zeta, "xi": xi, "lD": lD, "qa": qa, "M02": M02, "M10": M10, "M11": M11,
            "M": M, "u": u, "w": w, "D": D, "QD": QD, "AD": AD, "M3": M3, "N3": N3, "E0": E0, "E1": E1}


def rand_theta36(rng, lo=-2, hi=2):
    nz = [x for x in range(lo, hi + 1) if x]
    return {"cp": rng.choice(nz), "b": rng.choice(nz), "lamp": rand_lin(rng, lo, hi), "t": rand_lin(rng, lo, hi), "s0": rng.choice(nz), "s1": rng.randint(lo, hi)}


def member36(design, theta):
    d = design
    Q, L0, L1, c2, M = d["Q"], d["L0"], d["L1"], d["c2"], d["M"]
    l1, l2, l3, l4, l5, l6 = d["l"]
    n1, n2, n3 = d["n"]
    cp, b = theta["cp"], theta["b"]
    v1 = add(scale(d["N3"], cp), scale(mul(n3, d["qa"]), -b), mul(Q, theta["lamp"]))
    lam = sub(sub(scale(theta["lamp"], c2), scale(L0, theta["s0"])), scale(L1, theta["s1"]))
    v2 = add(scale(d["M3"], c2 * cp), mul(Q, lam))
    g0 = add(scale(Q, theta["s0"]), scale(d["E0"], c2 * cp), scale(mul(n3, d["xi"]), c2 * b), mul(theta["t"], L1))
    g1 = add(scale(Q, theta["s1"]), scale(d["E1"], c2 * cp), scale(mul(n3, d["zeta"]), -c2 * b), scale(mul(theta["t"], L0), -1))
    g2 = sub(sub(v1, mul(M[1][0], g0)), mul(M[1][1], g1))
    assert is_zero(sub(add(mul(M[2][0], g0), mul(M[2][1], g1), scale(g2, c2)), v2)), "linkage: (M g)_2 != v_2"
    v0 = add(mul(M[0][0], g0), mul(M[0][1], g1), mul(M[0][2], g2))
    h = scale(mul(l1, l2, n3), b)
    g = [g0, g1, g2]
    F = add(*[mul(d["w"][j], g[j]) for j in range(3)], mul(d["D"], h))
    lo_ = add(scale(l3, cp), scale(d["lD"], b))
    G4 = add(v0, mul(l1, l2, l3, theta["lamp"]), mul(l4, l5, l6, lam), scale(mul(L1, l1, l2, n3), b))
    A = {"a1": l1, "a2": l2, "a3": lo_, "a4": n1, "a5": n2, "a6": n3}
    B = {"b1": l4, "b2": l5, "b3": l6, "b4": d["m"][0], "b5": d["m"][1], "b6": d["m"][2]}
    ca, cb = 1, c2 * cp
    chk = add(mul(Q, G4), scale(mul(*A.values()), ca), scale(mul(*B.values()), cb))
    assert is_zero(sub(chk, F)), "F != Q G_4 + prod A + c_b prod B"
    assert all(mm[5] % 2 == 0 for mm in F), "F is not even in x_5"
    return {"g": g, "h": h, "F": H.gclean(F), "v": [v0, v1, v2], "lam": lam, "theta": theta, "A": A, "B": B, "ca": ca, "cb": cb, "G4": G4, "Q": Q}


def grid_cofactors(mem, a_key, b_key):
    """cofactors of a complete-grid member F = Q G_4 + c_a prod A + c_b prod B"""
    A, B = mem["A"], mem["B"]
    Pa = scale(mul(*[A[k] for k in A if k != a_key]), mem["ca"])
    Pb = scale(mul(*[B[k] for k in B if k != b_key]), mem["cb"])
    chk = add(mul(A[a_key], Pa), mul(B[b_key], Pb), mul(mem["Q"], mem["G4"]))
    assert is_zero(sub(chk, mem["F"]))
    return Pa, Pb, mem["G4"]


def predicted_gram_forms(forms, pairs):
    """as predicted_gram, but the incidence of two planes is decided by the exact rank of their four linear forms:
    rank 4: one common point (two points on X, entry 4); rank 3: a common line (a common conic, entry -20).
    Returns (matrix of 3 <S', T'>, list of conic-sharing index pairs that do not share a form of the grid)."""
    n = len(pairs)
    G = [[0] * n for _ in range(n)]
    hidden = []
    for i in range(n):
        G[i][i] = 100
        for j in range(i + 1, n):
            keys = [pairs[i][0], pairs[i][1], pairs[j][0], pairs[j][1]]
            r = rank_Q([H.lin_coeffs(forms[k])[:5] for k in keys])
            assert r in (3, 4), "two planted planes coincide"
            G[i][j] = G[j][i] = 4 if r == 4 else -20
            if r == 3 and pairs[i][0] != pairs[j][0] and pairs[i][1] != pairs[j][1]:
                hidden.append((i, j))
    return G, hidden


# ---------------------------------------------------------------------------------------------------------
# exact node test for a complete grid F = Q G_4 + c_a prod A + c_b prod B
# ---------------------------------------------------------------------------------------------------------
def node_G4(mem, a, a2, b, b2):
    """G_4 at the two points of V(Q) over the point V(a, a2, b, b2) of P^4 (exact Fraction), or None if the four
    forms are dependent"""
    from fractions import Fraction
    A, B, Q, G4 = mem["A"], mem["B"], mem["Q"], mem["G4"]
    e = Q[X5SQ]
    K = H.left_kernel_Q([[H.lin_coeffs(f)[i] for f in (A[a], A[a2], B[b], B[b2])] for i in range(5)])[1]
    if len(K) != 1:
        return None
    pt = K[0]

    def ev(G, y):
        tot = Fraction(0)
        for mm, c in G.items():
            t = Fraction(c)
            for i in range(5):
                if mm[i]:
                    t *= Fraction(pt[i]) ** mm[i]
            if mm[5]:
                t *= y ** (mm[5] // 2)
            tot += t
        return tot
    y = -ev({mm: c for mm, c in Q.items() if mm != X5SQ}, Fraction(0)) / e
    return ev(G4, y)


def grid_nodes_with_G4_zero(mem):
    """The grid threefold Y = V(c_a prod A + c_b prod B) of P^4 is singular at the 225 points p = V(a, a', b, b');
    over such a point grad F = G_4 grad Q, so X is singular there iff G_4(p, x_5^2 = -q(p) / e) = 0.  Returns the
    list of (a, a', b, b') with G_4 = 0 (exact rational arithmetic); it must be empty for a smooth member."""
    from fractions import Fraction
    A, B, Q, G4 = mem["A"], mem["B"], mem["Q"], mem["G4"]
    e = Q[X5SQ]
    q = {mm: c for mm, c in Q.items() if mm != X5SQ}

    def ev(G, pt, y):
        tot = Fraction(0)
        for mm, c in G.items():
            t = Fraction(c)
            for i in range(5):
                if mm[i]:
                    t *= Fraction(pt[i]) ** mm[i]
            if mm[5]:
                t *= y ** (mm[5] // 2)
            tot += t
        return tot
    bad = []
    for (a, a2) in itertools.combinations(A, 2):
        for (b, b2) in itertools.combinations(B, 2):
            K = H.left_kernel_Q([[H.lin_coeffs(f)[i] for f in (A[a], A[a2], B[b], B[b2])] for i in range(5)])[1]
            if len(K) != 1:
                bad.append((a, a2, b, b2, "four forms dependent"))
                continue
            y = -ev(q, K[0], Fraction(0)) / e
            if ev(G4, K[0], y) == 0:
                bad.append((a, a2, b, b2))
    return bad


# ---------------------------------------------------------------------------------------------------------
# grid21: three complete rows and one complete column inside the determinantal family, with the residual R
# ---------------------------------------------------------------------------------------------------------
# Datum: u = (Q, l_1 l_2 l_3, l_4 l_5 l_6), M_12 = 1, M_22 = c_2, L_0 = l_4, L_1 free.  Linear forms
#     n_3 = m_3 + beta_3 L_1 + beta'_3 L_0     (third row),
#     nt_1 = m_1 + beta_1 L_1,  nt_2 = m_2 + beta_2 L_1,  a' = l_3 + x_1 L_1     (the three extra faces of the column l_4),
# and with W_1 = (a' nt_1 nt_2 - l_3 m_1 m_2) / L_1 (written out below), integers c' and b = +-1, linear forms zeta_1, eta
# and an arbitrary quadric A_D in x_0..x_4:
#     Q_D = Q + W_D,   W_D = b (c' W_1 - l_3 zeta_1) + l_4 eta,       D = L_1 Q_D - L_0 A_D.
# Member: h = b l_1 l_2 n_3, rho_2 = c' m_1 m_2 + L_1 zeta_1 + l_4 zeta_0,
#     v_1 = n_3 rho_2 + Q lam',     v_2 = c_2 c' m_1 m_2 m_3 + Q lam,     lam = c_2 lam' - s_0 L_0 - s_1 L_1,
#     g_0 = s_0 Q + c_2 c' beta'_3 m_1 m_2 + c_2 n_3 zeta_0 + t L_1,   g_1 = s_1 Q + c_2 c' beta_3 m_1 m_2 + c_2 n_3 zeta_1 - t L_0,
#     g_2 = v_1 - M_10 g_0 - M_11 g_1
# (zeta_0, lam', t linear forms in x_0..x_4, s_0, s_1 integers).  Then, exactly,
#     F = Q G_4 + l_1 l_2 n_3 C_3 + c_2 c' l_4 l_5 l_6 m_1 m_2 m_3,     C_3 = c' a' nt_1 nt_2 + l_4 q'',   q'' = l_3 zeta_0 + b L_1 eta - b A_D,
# so X contains the three complete rows S(a, beta), a in {l_1, l_2, n_3}, beta in B = {l_4, l_5, l_6, m_1, m_2, m_3}, and
# the column surfaces S(a, l_4), a in {nt_1, nt_2, a'} (with the three row surfaces on l_4: a complete column of six
# faces on V(Q, l_4)): 21 surfaces, and the residual R.  X contains six of the nine components of V(u).
# Design rule (Theorem 16 of REPORT_W3E.md): at a point p of V(Q, l_i, l_4, a*, beta), a* an extra column face, three
# planted surfaces meet and grad F(p) = v_0(p) grad Q with
#     v_0(p) = W_D [g_0 - b n_3 (c_2 A_D + L_1 M_02) / l_3] - A_D v_2 / L_1        (L_1(p) != 0; v_2(p) = 0 for beta = m_k);
# the first version of this design had W_D = alpha nt_1 nt_2, which vanishes at the points with a* = nt_j, beta = m_k,
# and every member was singular there.
def make_design21(seed, lo=-2, hi=2, flo=-3, fhi=3):
    rng = random.Random(seed)
    q = rand_quad5(rng, lo, hi)
    Q = H.gadd({X5SQ: 1}, q)
    ls = [rand_lin(rng, flo, fhi) for _ in range(6)]
    ms = [rand_lin(rng, flo, fhi) for _ in range(3)]
    L1 = rand_lin(rng, flo, fhi)
    beta = [rng.choice([1, -1]) for _ in range(3)]
    betap3 = rng.choice([1, -1, 2, -2])
    x1 = rng.choice([1, -1, 2, -2])
    c2 = rng.choice([1, -1, 2, -2])
    cp = rng.choice([1, -1, 2, -2])
    b = rng.choice([1, -1])
    zeta1, eta = rand_lin(rng, lo, hi), rand_lin(rng, lo, hi)
    AD = rand_quad5(rng, lo, hi)
    M02, M10, M11 = rand_lin(rng, lo, hi), rand_lin(rng, lo, hi), rand_lin(rng, lo, hi)
    return design21_from_parts(Q, ls, ms, L1, beta, betap3, x1, c2, cp, b, zeta1, eta, AD, M02, M10, M11, seed=seed)


def design21_from_parts(Q, ls, ms, L1, beta, betap3, x1, c2, cp, b, zeta1, eta, AD, M02, M10, M11, seed=None):
    assert b in (1, -1), "b must be +-1 (W_D is divided by b)"
    l = [None] + list(ls)
    m = [None] + list(ms)
    L0 = l[4]
    n3 = add(m[3], scale(L1, beta[2]), scale(L0, betap3))
    nt1 = add(m[1], scale(L1, beta[0]))
    nt2 = add(m[2], scale(L1, beta[1]))
    ap = add(l[3], scale(L1, x1))
    m12 = mul(m[1], m[2])
    # W_1 = (a' nt_1 nt_2 - l_3 m_1 m_2) / L_1
    W1 = add(scale(m12, x1), mul(l[3], add(scale(m[2], beta[0]), scale(m[1], beta[1]))),
             mul(L1, add(scale(m[2], x1 * beta[0]), scale(m[1], x1 * beta[1]), scale(l[3], beta[0] * beta[1]))),
             scale(mul(L1, L1), x1 * beta[0] * beta[1]))
    assert is_zero(sub(sub(mul(ap, nt1, nt2), mul(l[3], m12)), mul(L1, W1))), "W_1 identity"
    WD = add(scale(sub(scale(W1, cp), mul(l[3], zeta1)), b), mul(L0, eta))
    QD = add(Q, WD)
    assert all(mm[5] == 0 for mm in AD), "A_D must not involve x_5"
    M00 = add(QD, mul(M02, M10))
    M01 = add(AD, mul(M02, M11))
    M20 = sub(scale(M10, c2), L0)
    M21 = sub(scale(M11, c2), L1)
    M = [[M00, M01, M02], [M10, M11, dict(ONE)], [M20, M21, {Z6: c2}]]
    u = [Q, mul(l[1], l[2], l[3]), mul(l[4], l[5], l[6])]
    N = [[M[j][i] for j in range(3)] for i in range(3)]
    D = H.det3(N)
    w = H.w_of(u, M)
    s = H.split_D(M)
    assert s["c1"] == 1 and is_zero(sub(s["QD"], QD)) and is_zero(sub(s["AD"], AD)) and H.check_split(M, D), "splitting of D"
    assert is_zero(sub(D, sub(mul(L1, QD), mul(L0, AD)))), "D != L_1 Q_D - L_0 A_D"
    return {"seed": seed, "kind": "grid21", "Q": Q, "l": l[1:], "m": m[1:], "n3": n3, "nt1": nt1, "nt2": nt2, "ap": ap, "L0": L0, "L1": L1,
            "beta": list(beta), "betap3": betap3, "x1": x1, "c2": c2, "cp": cp, "b": b, "zeta1": zeta1, "eta": eta,
            "M02": M02, "M10": M10, "M11": M11, "M": M, "u": u, "w": w, "D": D, "QD": QD, "WD": WD, "AD": AD, "W1": W1,
            "M3": mul(m[1], m[2], m[3]), "m12": m12}


def rand_theta21(rng, lo=-2, hi=2):
    nz = [x for x in range(lo, hi + 1) if x]
    return {"lamp": rand_lin(rng, lo, hi), "t": rand_lin(rng, lo, hi), "zeta0": rand_lin(rng, lo, hi), "s0": rng.choice(nz), "s1": rng.randint(lo, hi)}


GRID21_PAIRS = [(a, b) for a in ("a1", "a2", "a3") for b in ("b1", "b2", "b3", "b4", "b5", "b6")] + [("a4", "b1"), ("a5", "b1"), ("a6", "b1")]


def member21(design, theta):
    d = design
    Q, L0, L1, c2, cp, b, M = d["Q"], d["L0"], d["L1"], d["c2"], d["cp"], d["b"], d["M"]
    l1, l2, l3, l4, l5, l6 = d["l"]
    n3, m12 = d["n3"], d["m12"]
    rho2 = add(scale(m12, cp), mul(L1, d["zeta1"]), mul(l4, theta["zeta0"]))
    v1 = add(mul(n3, rho2), mul(Q, theta["lamp"]))
    lam = sub(sub(scale(theta["lamp"], c2), scale(L0, theta["s0"])), scale(L1, theta["s1"]))
    v2 = add(scale(d["M3"], c2 * cp), mul(Q, lam))
    g0 = add(scale(Q, theta["s0"]), scale(m12, c2 * cp * d["betap3"]), scale(mul(n3, theta["zeta0"]), c2), mul(theta["t"], L1))
    g1 = add(scale(Q, theta["s1"]), scale(m12, c2 * cp * d["beta"][2]), scale(mul(n3, d["zeta1"]), c2), scale(mul(theta["t"], L0), -1))
    g2 = sub(sub(v1, mul(M[1][0], g0)), mul(M[1][1], g1))
    assert is_zero(sub(add(mul(M[2][0], g0), mul(M[2][1], g1), scale(g2, c2)), v2)), "linkage: (M g)_2 != v_2"
    v0 = add(mul(M[0][0], g0), mul(M[0][1], g1), mul(M[0][2], g2))
    h = scale(mul(l1, l2, n3), b)
    g = [g0, g1, g2]
    F = add(*[mul(d["w"][j], g[j]) for j in range(3)], mul(d["D"], h))
    qpp = add(mul(l3, theta["zeta0"]), scale(mul(L1, d["eta"]), b), scale(d["AD"], -b))
    C3 = add(scale(mul(d["ap"], d["nt1"], d["nt2"]), cp), mul(l4, qpp))
    G4 = add(v0, mul(l1, l2, l3, theta["lamp"]), mul(l4, l5, l6, lam), scale(mul(L1, l1, l2, n3), b))
    A = {"a1": l1, "a2": l2, "a3": n3, "a4": d["nt1"], "a5": d["nt2"], "a6": d["ap"]}
    B = {"b1": l4, "b2": l5, "b3": l6, "b4": d["m"][0], "b5": d["m"][1], "b6": d["m"][2]}
    cb = c2 * cp
    chk = add(mul(Q, G4), mul(l1, l2, n3, C3), scale(mul(*B.values()), cb))
    assert is_zero(sub(chk, F)), "F != Q G_4 + l_1 l_2 n_3 C_3 + c_b prod B"
    assert all(mm[5] % 2 == 0 for mm in F), "F is not even in x_5"
    return {"g": g, "h": h, "F": H.gclean(F), "v": [v0, v1, v2], "lam": lam, "theta": theta, "A": A, "B": B, "cb": cb, "cp": cp, "G4": G4, "Q": Q, "C3": C3,
            "qpp": qpp}


def grid21_cofactors(mem, a_key, b_key):
    """(P_a, P_b, P_Q) with F = a P_a + b P_b + Q P_Q for the 21 planted surfaces of a grid21 member"""
    A, B = mem["A"], mem["B"]
    rows3 = mul(A["a1"], A["a2"], A["a3"])
    if a_key in ("a1", "a2", "a3"):
        Pa = mul(*[A[k] for k in ("a1", "a2", "a3") if k != a_key], mem["C3"])
        Pb = scale(mul(*[B[k] for k in B if k != b_key]), mem["cb"])
    else:
        assert b_key == "b1"
        Pa = scale(mul(rows3, *[A[k] for k in ("a4", "a5", "a6") if k != a_key]), mem["cp"])
        Pb = add(mul(rows3, mem["qpp"]), scale(mul(*[B[k] for k in B if k != "b1"]), mem["cb"]))
    chk = add(mul(A[a_key], Pa), mul(B[b_key], Pb), mul(mem["Q"], mem["G4"]))
    assert is_zero(sub(chk, mem["F"])), f"cofactor identity fails for S({a_key},{b_key})"
    return Pa, Pb, mem["G4"]
