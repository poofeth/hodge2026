#!/usr/bin/env python3
"""t2_double_hexa_explore.py: the mixed double adapted hexahedron on the deg(D) = 3 determinantal W_6 family
(Wave 3d, Task 2(A) exploration).

Datum (u, M, w, D) of data/w6_multi3_construction_Q.json, exact splitting c1 D = L1 Q_D - L0 A_D with
L0 = gamma0 l, L1 = gamma1 lam_1 (lib/w6hexa, w6_hexa_build.adapted_frame), e5 = x_5^2 coefficient of Q_D, A_D
without x_5^2 term.

Second threefold.  For any quadric q, on T_1 = V(lam_1, A_D + q) one has c1 D = -L0 A_D = L0 q = gamma0 l q, so
D = (gamma0 / c1) l q modulo (lam_1, A_1), A_1 := A_D + q.  With q = kappa2 nu_2 nu_3 + e' x_5^2 (e' != 0) the
threefold T_1 is a weighted P^3 and, for F = w . g + D h with g in (lam_1, A_1) and h = c0 lam_4 lam_5 lam_6
modulo (lam_1, A_1), F = (gamma0 c0 / c1) l q lam_4 lam_5 lam_6 on T_1: X cap T_1 is the union of the weighted
planes over l, lam_4, lam_5, lam_6 and of Sigma = V(lam_1, A_1, q) = V(lam_1, A_D, q) (degrees 1, 2, 2).

Shared face.  V(l, lam_1, Q_0) = V(lam_1, l, A_1) iff Q_0 - c A_1 in (l, lam_1) for a nonzero constant c; the
x_5^2 terms force c e' = e5, and modulo (l, lam_1) the condition is the identity of ternary quadratic forms
    q_0 := (Q_D - e5 x_5^2 - c A_D)|_Pi = c kappa2 nu_2 nu_3 - kappa lam_2 lam_3      on Pi = {l = lam_1 = 0},
solved by the pencil construction: P a rational point of the conic q_0 = 0, lam_2 the tangent at P, P', P''
two further rational points with lam_3 the line P'P'', nu_2 = PP', nu_3 = PP'': then q_0 = alpha lam_2 lam_3 +
beta nu_2 nu_3 exactly (the pencil through 2P + P' + P''), kappa = -alpha, kappa2 = beta / c.

Sufficient family.  I_d = (l, Q_0)_d cap (lam_1, A_1)_d (even forms); g_0, g_1 in I_2, g_2 in I_3,
h in c0 lam_4 lam_5 lam_6 + I_3.

Usage: python3 scratch/t2_double_hexa_explore.py [seed] [c_list]   (writes logs/t2_dhexa_explore_seed<seed>.json)
"""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from fractions import Fraction
from math import gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "lib"))
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402

import w6hexa as H  # noqa: E402
import w6_hexa_build as WB  # noqa: E402
import w6classes as WC  # noqa: E402
from hlib import left_kernel, rank_mod, run_hlab, to_json_poly  # noqa: E402

Z5 = (0, 0, 0, 0, 0, 2)
T_START = time.time()
LOG_LINES = []


def log(*a):
    s = " ".join(str(x) for x in a)
    LOG_LINES.append(s)
    print(s, flush=True)


# ---------------------------------------------------------------------------------------------------------
# exact helpers
# ---------------------------------------------------------------------------------------------------------
def rref_polys(polys, mons):
    """exact RREF of a list of polynomials (dicts) w.r.t. the monomial list mons; returns (basis rows as dicts,
    pivot columns)"""
    idx = {m: i for i, m in enumerate(mons)}
    rows = []
    for f in polys:
        v = [Fraction(0)] * len(mons)
        for m, c in f.items():
            v[idx[m]] += Fraction(c)
        rows.append(v)
    piv = []
    r = 0
    n = len(mons)
    for col in range(n):
        sel = next((i for i in range(r, len(rows)) if rows[i][col] != 0), None)
        if sel is None:
            continue
        rows[r], rows[sel] = rows[sel], rows[r]
        inv = 1 / rows[r][col]
        rows[r] = [x * inv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col] != 0:
                f_ = rows[i][col]
                rows[i] = [a - f_ * b for a, b in zip(rows[i], rows[r])]
        piv.append(col)
        r += 1
        if r == len(rows):
            break
    out = []
    for i in range(r):
        out.append({mons[j]: rows[i][j] for j in range(n) if rows[i][j] != 0})
    return out, piv


def primitive(f):
    """clear denominators and content of a rational polynomial"""
    den = 1
    for c in f.values():
        c = Fraction(c)
        den = den * c.denominator // gcd(den, c.denominator)
    g = {m: int(Fraction(c) * den) for m, c in f.items()}
    cont = 0
    for c in g.values():
        cont = gcd(cont, abs(c))
    if cont == 0:
        return {}
    g = {m: c // cont for m, c in g.items()}
    # sign: first monomial in sorted order positive
    m0 = sorted(g)[0]
    if g[m0] < 0:
        g = {m: -c for m, c in g.items()}
    return g


def ideal_degree_part(gens, d):
    """exact generators of (gens)_d among even forms"""
    out = []
    for gg in gens:
        dg = H.gdeg(gg)
        if dg > d:
            continue
        for m in H.even_monomials(d - dg):
            out.append(H.gmul(gg, {m: 1}))
    return out


def intersect_ideals_degree(gensA, gensB, d):
    """exact basis (primitive integer polynomials) of (gensA)_d cap (gensB)_d among even forms"""
    mons = H.even_monomials(d)
    BA, _ = rref_polys(ideal_degree_part(gensA, d), mons)
    BB, _ = rref_polys(ideal_degree_part(gensB, d), mons)
    idx = {m: i for i, m in enumerate(mons)}
    rows = []
    for f in BA + BB:
        v = [0] * len(mons)
        for m, c in f.items():
            v[idx[m]] = c
        rows.append(v)
    # kernel of the stacked rows: x . BA + y . BB = 0 -> intersection element x . BA
    rk, K = left_kernel_Q_frac(rows)
    inter = []
    for vec in K:
        f = {}
        for x, b in zip(vec[:len(BA)], BA):
            if x:
                f = H.gadd(f, H.gscale(b, x))
        f = H.gclean(f)
        if f:
            inter.append(f)
    basis, _ = rref_polys(inter, mons)
    return [primitive(f) for f in basis], len(BA), len(BB)


def left_kernel_Q_frac(rows):
    """left kernel of a matrix with Fraction/int entries (rows): (rank, basis of {x : x . rows = 0}) exact"""
    n, m = len(rows), len(rows[0])
    Mt = [[Fraction(rows[k][c]) for k in range(n)] for c in range(m)]
    piv, r = [], 0
    for col in range(n):
        sel = next((i for i in range(r, m) if Mt[i][col] != 0), None)
        if sel is None:
            continue
        Mt[r], Mt[sel] = Mt[sel], Mt[r]
        inv = 1 / Mt[r][col]
        Mt[r] = [x * inv for x in Mt[r]]
        pr = Mt[r]
        for i in range(m):
            if i != r and Mt[i][col] != 0:
                f_ = Mt[i][col]
                Mt[i] = [a - f_ * b for a, b in zip(Mt[i], pr)]
        piv.append(col)
        r += 1
        if r == m:
            break
    pset = set(piv)
    free = [c for c in range(n) if c not in pset]
    K = []
    for fcol in free:
        vec = [Fraction(0)] * n
        vec[fcol] = Fraction(1)
        for i, c in enumerate(piv):
            vec[c] = -Mt[i][fcol]
        K.append(vec)
    return len(piv), K


def solve_exact(polys, target):
    """exact coefficients x with sum x_k polys_k = target (None if impossible)"""
    mons = sorted(set(m for f in polys + [target] for m in f))
    idx = {m: i for i, m in enumerate(mons)}
    rows = []
    for f in polys + [target]:
        v = [0] * len(mons)
        for m, c in f.items():
            v[idx[m]] = c
        rows.append(v)
    rk, K = left_kernel_Q_frac(rows)
    for vec in K:
        if vec[-1] != 0:
            s = -1 / vec[-1]
            return [x * s for x in vec[:-1]]
    return None


# ---------------------------------------------------------------------------------------------------------
# the plane Pi = {l = lam_1 = 0}: x_0 = x_2 - x_4, x_1 = -2 x_2  (coordinates x_2, x_3, x_4)
# ---------------------------------------------------------------------------------------------------------
def pi_substitution(l, lam1):
    """exact substitution polynomials for x_0 and x_1 from l = 0, lam_1 = 0 (they must be solvable for x_0, x_1)"""
    lc, mc = H.lin_coeffs(l), H.lin_coeffs(lam1)
    # solve [[lc0, lc1],[mc0, mc1]] (x0, x1)^T = -(rest)
    det = lc[0] * mc[1] - lc[1] * mc[0]
    assert det != 0, "l, lam_1 do not determine x_0, x_1"
    sub0, sub1 = {}, {}
    for i in (2, 3, 4):
        # x0 = (-(lc_i x_i) mc1 + (mc_i x_i) lc1)/det ; x1 = (-(mc_i x_i) lc0 + (lc_i x_i) mc0)/det
        e = [0] * 6
        e[i] = 1
        a0 = Fraction(-lc[i] * mc[1] + mc[i] * lc[1], det)
        a1 = Fraction(-mc[i] * lc[0] + lc[i] * mc[0], det)
        if a0:
            sub0[tuple(e)] = a0
        if a1:
            sub1[tuple(e)] = a1
    return sub0, sub1


def restrict_Pi(f, sub0, sub1):
    """restriction of an even form to Pi (x_5 terms kept as they are); exact"""
    pw0 = [H.gpow(sub0, k) for k in range(7)]
    pw1 = [H.gpow(sub1, k) for k in range(7)]
    out = {}
    for m, c in f.items():
        mm = list(m)
        k0, k1 = mm[0], mm[1]
        mm[0] = mm[1] = 0
        term = H.gmul(H.gmul({tuple(mm): Fraction(c)}, pw0[k0]), pw1[k1])
        out = H.gadd(out, term)
    return H.gclean(out)


def tern(f):
    """ternary quadratic form on Pi as a 3x3 symmetric Fraction matrix in (x_2, x_3, x_4)"""
    G = [[Fraction(0)] * 3 for _ in range(3)]
    for m, c in f.items():
        assert m[0] == m[1] == m[5] == 0 and sum(m) == 2
        idx = [i - 2 for i in (2, 3, 4) for _ in range(m[i])]
        a, b = idx
        if a == b:
            G[a][a] += Fraction(c)
        else:
            G[a][b] += Fraction(c) / 2
            G[b][a] += Fraction(c) / 2
    return G


def qval(G, P):
    return sum(G[i][j] * P[i] * P[j] for i in range(3) for j in range(3))


def bil(G, P, Q):
    return sum(G[i][j] * P[i] * Q[j] for i in range(3) for j in range(3))


def det3f(G):
    return (G[0][0] * (G[1][1] * G[2][2] - G[1][2] * G[2][1]) - G[0][1] * (G[1][0] * G[2][2] - G[1][2] * G[2][0])
            + G[0][2] * (G[1][0] * G[2][1] - G[1][1] * G[2][0]))


def prim_vec(v):
    den = 1
    for x in v:
        x = Fraction(x)
        den = den * x.denominator // gcd(den, x.denominator)
    w = [int(Fraction(x) * den) for x in v]
    g = 0
    for x in w:
        g = gcd(g, abs(x))
    w = [x // g for x in w]
    k = next(i for i, x in enumerate(w) if x)
    if w[k] < 0:
        w = [-x for x in w]
    return w


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def conic_points(G, bound=12):
    pts = []
    for x in range(-bound, bound + 1):
        for y in range(-bound, bound + 1):
            for z in range(0, bound + 1):
                if (x, y, z) == (0, 0, 0):
                    continue
                if gcd(gcd(abs(x), abs(y)), z) != 1:
                    continue
                if z == 0 and (y < 0 or (y == 0 and x < 0)):
                    continue
                if qval(G, (x, y, z)) == 0:
                    pts.append((x, y, z))
    return pts


def second_point(G, P, Q):
    """second intersection of the line PQ with the conic (P on the conic, Q not)"""
    qQ = qval(G, Q)
    assert qQ != 0
    b = bil(G, P, Q)
    R = [qQ * P[i] - 2 * b * Q[i] for i in range(3)]
    return prim_vec(R)


def line_form(P, Q):
    """linear form on Pi (coefficients for x_2, x_3, x_4) vanishing at P and Q"""
    return prim_vec(cross(P, Q))


def pi_form_to_P4(coef3):
    """linear form on P^4 with the given restriction coefficients (x_2, x_3, x_4), no l, lam_1 component"""
    return H.lin([0, 0, coef3[0], coef3[1], coef3[2], 0])


def conic_decomposition(c, fr, rng, tries=50):
    """q_0 = alpha lam_2 lam_3 + beta nu_2 nu_3 on Pi; returns dict or None"""
    sub0, sub1 = pi_substitution(fr["l"], fr["lam1"])
    e5 = fr["QD"][Z5]
    f = H.gadd(H.gadd(fr["QD"], {Z5: -e5}), H.gscale(fr["AD"], -c))
    q0 = restrict_Pi(f, sub0, sub1)
    G = tern(q0)
    dt = det3f(G)
    if dt == 0:
        return {"c": c, "status": "degenerate conic"}
    pts = conic_points(G)
    if not pts:
        return {"c": c, "status": "no small rational point", "det": str(dt)}
    # candidate triples (P, P', P''): small rational points of the conic first (small coefficients), then points
    # derived from random rational lines
    triples = []
    if len(pts) >= 3:
        triples = [list(t) for t in itertools.permutations(pts, 3)]
        rng.shuffle(triples)
        triples.sort(key=lambda t: sum(abs(x) for P_ in t for x in P_))
    for k in range(tries + len(triples)):
        if k < len(triples):
            P, Pp, Ppp = (list(x) for x in triples[k])
            Pp, Ppp = prim_vec(Pp), prim_vec(Ppp)
        else:
            P = list(rng.choice(pts))
            Q = [rng.randint(-3, 3) for _ in range(3)]
            if Q == [0, 0, 0] or qval(G, Q) == 0 or bil(G, P, Q) == 0:
                continue
            Pp = second_point(G, P, Q)
            if Pp == prim_vec(P):
                continue
            Qp = [rng.randint(-3, 3) for _ in range(3)]
            if Qp == [0, 0, 0] or qval(G, Qp) == 0 or bil(G, Pp, Qp) == 0:
                continue
            Ppp = second_point(G, Pp, Qp)
            if Ppp in (prim_vec(P), Pp):
                continue
        grad = [2 * sum(G[i][j] * P[j] for j in range(3)) for i in range(3)]
        lam2 = prim_vec(grad)                                   # tangent at P
        lam3 = line_form(Pp, Ppp)
        if sum(a * b for a, b in zip(lam3, P)) == 0:             # lam_3 must not pass through P
            continue
        nu2 = line_form(P, Pp)
        nu3 = line_form(P, Ppp)
        # solve q0 = alpha lam2 lam3 + beta nu2 nu3 on Pi
        L2, L3, N2, N3 = (pi_form_to_P4(x) for x in (lam2, lam3, nu2, nu3))
        sol = solve_exact([H.gmul(L2, L3), H.gmul(N2, N3)], q0)
        if sol is None:
            continue
        alpha, beta = sol
        if alpha == 0 or beta == 0:
            continue
        chk = H.gclean(H.gadd(H.gadd(H.gscale(H.gmul(L2, L3), alpha), H.gscale(H.gmul(N2, N3), beta)), q0, None, -1))
        assert chk == {}, "pencil identity fails"
        return {"c": c, "status": "ok", "q0": q0, "P": prim_vec(P), "Pp": Pp, "Ppp": Ppp, "lam2": lam2, "lam3": lam3, "nu2": nu2, "nu3": nu3,
                "alpha": alpha, "beta": beta, "det": dt, "n_points": len(pts)}
    return {"c": c, "status": "no good triple found"}


# ---------------------------------------------------------------------------------------------------------
# lifts, Q_0, A_1, family
# ---------------------------------------------------------------------------------------------------------
def lift(coef3, fr, rng, lo=-2, hi=2):
    f = pi_form_to_P4(coef3)
    f = H.gadd(f, H.gscale(fr["l"], rng.randint(lo, hi)))
    f = H.gadd(f, H.gscale(fr["lam1"], rng.randint(lo, hi)))
    return H.gclean(f)


def frac_scale_to_int(f):
    """(integer polynomial, denominator) with f = poly / den"""
    den = 1
    for c in f.values():
        c = Fraction(c)
        den = den * c.denominator // gcd(den, c.denominator)
    return {m: int(Fraction(c) * den) for m, c in f.items()}, den


def build_frame(dec, fr, rng, lift_range=2):
    """Q_0, A_1, q, kappa, kappa2, e' from a conic decomposition; exact; returns dict (all polynomials integral)"""
    c = Fraction(dec["c"])
    e5 = fr["QD"][Z5]
    ep = e5 / c                                   # e' with c e' = e5
    lam2 = lift(dec["lam2"], fr, rng, -lift_range, lift_range)
    lam3 = lift(dec["lam3"], fr, rng, -lift_range, lift_range)
    nu2 = lift(dec["nu2"], fr, rng, -lift_range, lift_range)
    nu3 = lift(dec["nu3"], fr, rng, -lift_range, lift_range)
    kappa = -dec["alpha"]
    kappa2 = dec["beta"] / c
    Q0 = H.gadd(fr["QD"], H.gscale(H.gmul(lam2, lam3), kappa))
    q = H.gadd(H.gscale(H.gmul(nu2, nu3), kappa2), {Z5: ep})
    A1 = H.gadd(fr["AD"], q)
    # shared face: Q_0 - c A_1 in (l, lam_1): solve for L_0, L_0'
    diff = H.gclean(H.gadd(Q0, H.gscale(A1, c), None, -1))
    gens = [H.gmul(fr["l"], {m: 1}) for m in H.even_monomials(1)] + [H.gmul(fr["lam1"], {m: 1}) for m in H.even_monomials(1)]
    sol = solve_exact(gens, diff)
    assert sol is not None, "Q_0 - c A_1 not in (l, lam_1)"
    L0 = {}
    for x, m in zip(sol[:5], H.even_monomials(1)):
        if x:
            L0 = H.gadd(L0, {m: x})
    Qt = H.gclean(H.gadd(Q0, H.gmul(fr["l"], L0), None, -1))            # Q-tilde = Q_0 - l L_0 in (lam_1, A_1)
    # integral versions (scale Q_0, A_1, q by their denominators; the ideals are unchanged)
    Q0i, dQ = frac_scale_to_int(Q0)
    A1i, dA = frac_scale_to_int(A1)
    qi, dq = frac_scale_to_int(q)
    return {"c": c, "e_prime": ep, "kappa": kappa, "kappa2": kappa2, "lam2": lam2, "lam3": lam3, "nu2": nu2, "nu3": nu3,
            "Q0": Q0, "A1": A1, "q": q, "Q0_int": Q0i, "A1_int": A1i, "q_int": qi, "den_Q0": dQ, "den_A1": dA, "den_q": dq, "L0": L0, "Qtilde": Qt}


def family_basis(frame, fr, lams456):
    """I_2, I_3 bases and the unit members (g, h) of the sufficient family"""
    l, lam1 = fr["l"], fr["lam1"]
    I2, nA2, nB2 = intersect_ideals_degree([l, frame["Q0_int"]], [lam1, frame["A1_int"]], 2)
    I3, nA3, nB3 = intersect_ideals_degree([l, frame["Q0_int"]], [lam1, frame["A1_int"]], 3)
    units = []
    for f in I2:
        units.append({"g": [f, {}, {}], "h": {}, "c0": 0})
    for f in I2:
        units.append({"g": [{}, f, {}], "h": {}, "c0": 0})
    for f in I3:
        units.append({"g": [{}, {}, f], "h": {}, "c0": 0})
    for f in I3:
        units.append({"g": [{}, {}, {}], "h": f, "c0": 0})
    units.append({"g": [{}, {}, {}], "h": H.gprod(lams456), "c0": 1})
    return I2, I3, units, {"dim_lQ0_2": nA2, "dim_lam1A1_2": nB2, "dim_lQ0_3": nA3, "dim_lam1A1_3": nB3}


def member(units, coef, w, D):
    g = [{}, {}, {}]
    h = {}
    c0 = 0
    for cf, q in zip(coef, units):
        if not cf:
            continue
        for j in range(3):
            g[j] = H.gadd(g[j], H.gscale(q["g"][j], cf))
        h = H.gadd(h, H.gscale(q["h"], cf))
        c0 += cf * q["c0"]
    F = {}
    for j in range(3):
        F = H.gadd(F, H.gmul(w[j], g[j]))
    F = H.gadd(F, H.gmul(D, h))
    return g, h, H.gclean(F), c0


def content(f):
    g = 0
    for c in f.values():
        g = gcd(g, abs(c))
    return g


def second_threefold_genericity(lam1, planes, A1, p):
    return WB.hexa_genericity(lam1, planes, A1, p)


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 20270112
    clist = [Fraction(x) for x in (sys.argv[2].split(",") if len(sys.argv) > 2 else ["1", "-1", "2", "-2", "4", "-4", "1/2", "-1/2"])]
    rng = random.Random(seed)
    con, u, M, w, D = WB.load_datum()
    fr = WB.adapted_frame(M, D)
    l, lam1 = fr["l"], fr["lam1"]
    e5 = fr["QD"][Z5]
    log(f"frame: c1={fr['c1']} gamma0={fr['gamma0']} gamma1={fr['gamma1']} l={H.lin_coeffs(l)[:5]} lam1={H.lin_coeffs(lam1)[:5]} e5={e5} AD_x5^2={fr['AD'].get(Z5, 0)}")
    rec = {"seed": seed, "frame": {"c1": fr["c1"], "gamma0": fr["gamma0"], "gamma1": fr["gamma1"], "e5": e5}, "conics": [], "attempts": []}
    # ---- step 3: conic decompositions for the candidate values of c
    decs = []
    for c in clist:
        dec = conic_decomposition(c, fr, rng)
        d = {k: (str(v) if isinstance(v, Fraction) else v) for k, v in dec.items() if k != "q0"}
        log(f"c = {c}: {d}")
        rec["conics"].append(d)
        if dec["status"] == "ok":
            decs.append(dec)
    if not decs:
        log("no usable c")
        return rec
    p = 251
    good = None
    for attempt in range(40):
        dec = decs[attempt % len(decs)]
        frame = build_frame(dec, fr, rng)
        lams456 = [WB.rand_lin(rng) for _ in range(3)]
        lams = [lam1, frame["lam2"], frame["lam3"]] + lams456
        planes2 = [l] + lams456
        # genericity of both hexahedra modulo p (quick)
        ok1, d1 = WB.hexa_genericity(l, lams, frame["Q0_int"], p)
        ok2, d2 = second_threefold_genericity(lam1, planes2, frame["A1_int"], p)
        att = {"attempt": attempt, "c": str(dec["c"]), "kappa": str(frame["kappa"]), "kappa2": str(frame["kappa2"]), "e_prime": str(frame["e_prime"]),
               "den_Q0": frame["den_Q0"], "den_A1": frame["den_A1"], "lam456": [H.lin_coeffs(x)[:5] for x in lams456], "generic_T0": d1, "generic_T1": d2}
        if not (ok1 and ok2):
            log(f"attempt {attempt}: hexahedra not generic mod {p}: {d1} {d2}")
            rec["attempts"].append(att)
            continue
        # ---- step 4: family
        I2, I3, units, dims = family_basis(frame, fr, lams456)
        att.update({"dim_I2": len(I2), "dim_I3": len(I3), **dims, "n_params": len(units)})
        # exact identities on the unit members: restrictions to T_0 and T_1
        t0 = H.T0(l, frame["Q0_int"], None)
        t1 = H.T0(lam1, frame["A1_int"], None)
        prodlam = H.gprod(lams)
        lqlam = H.gmul(H.gmul(l, frame["q_int"]), H.gprod(lams456))
        tgt0 = t0.restrict(prodlam, 0)
        tgt1 = t1.restrict(lqlam, 3)
        ident_ok = True
        for k, q_ in enumerate(units):
            g, h, F, c0 = member(units, [1 if i == k else 0 for i in range(len(units))], w, D)
            r0 = t0.restrict(F, 3)
            r1 = t1.restrict(F, 3)
            if c0 == 0:
                ident_ok &= (r0 == {} and r1 == {})
            else:
                # F|T0 = cprod prod lam with cprod = c0 * dcoef * (den scaling): solve the scalar exactly
                s0 = solve_exact([tgt0], r0)
                s1 = solve_exact([tgt1], r1)
                ident_ok &= s0 is not None and s1 is not None
                att["c_prod_T0_over_c0"] = str(s0[0]) if s0 else None
                att["c_T1_over_c0"] = str(s1[0]) if s1 else None
        att["restriction_identities_exact"] = bool(ident_ok)
        # exact kernel of the full planting system (both threefolds)
        basis, labels, rows0 = H.hexa_system(w, D, t0, lams, None)
        rows1 = []
        for f in basis:
            rows1.append(t1.vec(t1.restrict(f, 3), 6))
        rows1.append([-c for c in t1.vec(tgt1, 6)])
        nb = len(basis)
        full = []
        for k in range(nb):
            full.append(list(rows0[k]) + list(rows1[k]))
        full.append(list(rows0[nb]) + [0] * len(rows1[0]))      # c'_0 column block
        full.append([0] * len(rows0[0]) + list(rows1[nb]))       # c'_1
        rk_full, Kfull = H.left_kernel_Q(full)
        rk0, _ = H.left_kernel_Q(rows0)
        rk1, _ = H.left_kernel_Q(rows1)
        c0_free = any(v[nb] != 0 for v in Kfull)
        c1_free = any(v[nb + 1] != 0 for v in Kfull)
        both_free = any(v[nb] != 0 and v[nb + 1] != 0 for v in Kfull)
        att.update({"full_system": {"unknowns": nb + 2, "conditions": len(full[0]), "rank": rk_full, "kernel": len(Kfull), "rank_T0_alone": rk0, "rank_T1_alone": rk1,
                                    "c_T0_free": c0_free, "c_T1_free": c1_free, "some_vector_with_both_c_nonzero": both_free}})
        # effective dimension of the sufficient family mod p and the x5^6 functional
        mon6 = H.even_monomials(6)
        idx6 = {m: i for i, m in enumerate(mon6)}
        FU = np.zeros((len(units), len(mon6)), dtype=np.int64)
        x56 = []
        for k in range(len(units)):
            g, h, F, c0 = member(units, [1 if i == k else 0 for i in range(len(units))], w, D)
            for m, cc in F.items():
                FU[k, idx6[m]] = cc % p
            x56.append(F.get((0, 0, 0, 0, 0, 6), 0))
        eff = int(rank_mod(FU, p))
        att.update({"effective_dim_mod_p": eff, "x5^6_nonzero_directions": int(sum(1 for x in x56 if x))})
        log(f"attempt {attempt}: c={dec['c']} kappa={frame['kappa']} kappa2={frame['kappa2']} e'={frame['e_prime']} dims I2={len(I2)} I3={len(I3)} params={len(units)} eff={eff} "
            f"ident={ident_ok} full kernel={len(Kfull)} (rank {rk_full}; T0 alone {rk0}, T1 alone {rk1}) c0free={c0_free} c1free={c1_free} both={both_free} ({time.time()-T_START:.1f}s)")
        rec["attempts"].append(att)
        if not ident_ok:
            continue
        # ---- step 5: random members, smoothness
        trials = []
        for trial in range(8):
            coef = [rng.randint(-2, 2) for _ in units]
            coef[-1] = rng.choice([1, -1, 2, -2])                          # c0 != 0
            g, h, F, c0 = member(units, coef, w, D)
            if not F or F.get((0, 0, 0, 0, 0, 6), 0) == 0:
                trials.append({"trial": trial, "skip": "F(P5) = 0"})
                continue
            cont = content(F)
            if cont != 1:
                trials.append({"trial": trial, "skip": f"content {cont}"})
                continue
            r = WB.reduction_checks(p, u, M, w, D, g, h, F, l, lams, frame["Q0_int"], log, tag=f"attempt {attempt} trial {trial}")
            rp = lambda f_: H.reduce_mod(f_, p)  # noqa: E731
            Fp = rp(F)
            surf = {"shared_face_via_A1": WC.ideal_rep(Fp, [rp(lam1), rp(l), rp(frame["A1_int"])], p) is not None,
                    "faces_T1_lam456": [WC.ideal_rep(Fp, [rp(lam1), rp(x), rp(frame["A1_int"])], p) is not None for x in lams456],
                    "sigma": WC.ideal_rep(Fp, [rp(lam1), rp(fr["AD"]), rp(frame["q_int"])], p) is not None}
            tr = {"trial": trial, "coef": coef, "F_monomials": len(F), "F_max_abs": max(abs(x) for x in F.values()), "F_at_P5": F.get((0, 0, 0, 0, 0, 6), 0),
                  "checks": {k: v for k, v in r.items() if k not in ("tower_dims", "parity_dims")}, "surfaces_T1_on_X": surf}
            trials.append(tr)
            log(f"   trial {trial}: ok={r.get('ok')} smooth={r.get('smooth')} F(P5)={tr['F_at_P5']} max|c|={tr['F_max_abs']} T1 surfaces {surf} ({time.time()-T_START:.1f}s)")
            if r.get("ok") and surf["shared_face_via_A1"] and all(surf["faces_T1_lam456"]) and surf["sigma"]:
                good = {"attempt": attempt, "trial": trial, "dec": dec, "frame": frame, "lams": lams, "lams456": lams456, "g": g, "h": h, "F": F, "c0": c0, "coef": coef,
                        "units": units, "I2": I2, "I3": I3, "red251": r, "att": att}
                break
        att["trials"] = trials
        if good:
            break
    rec["good"] = None
    if good:
        fr_ = good["frame"]
        rec["good"] = {"attempt": good["attempt"], "trial": good["trial"], "c": str(fr_["c"]), "kappa": str(fr_["kappa"]), "kappa2": str(fr_["kappa2"]), "e_prime": str(fr_["e_prime"]),
                       "P": good["dec"]["P"], "Pp": good["dec"]["Pp"], "Ppp": good["dec"]["Ppp"], "F_monomials": len(good["F"]), "F_max_abs": max(abs(x) for x in good["F"].values())}
        log(f"GOOD member found: attempt {good['attempt']} trial {good['trial']}; checking p = 1009 ({time.time()-T_START:.1f}s)")
        r1009 = WB.reduction_checks(1009, u, M, w, D, good["g"], good["h"], good["F"], l, good["lams"], fr_["Q0_int"], log, tag="p1009")
        rec["good"]["p1009_ok"] = r1009.get("ok")
        rec["good"]["p1009"] = {k: v for k, v in r1009.items() if k not in ("tower_dims", "parity_dims")}
        write_data(good, fr, u, M, w, D, {251: good["red251"], 1009: r1009}, seed)
    rec["elapsed_s"] = round(time.time() - T_START, 1)
    (HERE / "logs").mkdir(exist_ok=True)
    (HERE / "logs" / f"t2_dhexa_explore_seed{seed}.json").write_text(json.dumps(rec, default=str, indent=1))
    (HERE / "logs" / f"t2_dhexa_explore_seed{seed}.log").write_text("\n".join(LOG_LINES) + "\n")
    return rec


def write_data(good, fr, u, M, w, D, reds, seed):
    J = H.to_json
    fr_ = good["frame"]
    l, lam1 = fr["l"], fr["lam1"]
    lams, lams456 = good["lams"], good["lams456"]
    F, g, h = good["F"], good["g"], good["h"]
    Q0i, A1i, qi = fr_["Q0_int"], fr_["A1_int"], fr_["q_int"]
    cis = [{"name": f"face_{t + 1}", "l": J(l), "lam": J(lam), "Q0": J(Q0i), "degrees": [1, 1, 2]} for t, lam in enumerate(lams)]
    for k, x in enumerate(lams456):
        cis.append({"name": f"face2_{4 + k}", "l": J(lam1), "lam": J(x), "Q0": J(A1i), "degrees": [1, 1, 2], "threefold": "T1"})
    cis.append({"name": "sigma", "l": J(lam1), "lam": J(fr["AD"]), "Q0": J(qi), "degrees": [1, 2, 2], "threefold": "T1",
                "note": "complete intersection V(lam_1, A_D, q) = V(lam_1, A_1, q); the 'lam' slot holds the quadric A_D"})
    shared = {"name": "face_1_as_T1_face", "l": J(lam1), "lam": J(l), "Q0": J(A1i), "degrees": [1, 1, 2], "same_scheme_as": "face_1"}
    t0 = H.T0(l, Q0i, None)
    t1 = H.T0(lam1, A1i, None)
    s0 = solve_exact([t0.restrict(H.gprod(lams), 0)], t0.restrict(F, 3))
    s1 = solve_exact([t1.restrict(H.gmul(H.gmul(l, qi), H.gprod(lams456)), 3)], t1.restrict(F, 3))
    primes = [251, 1009]
    out = {"seed": seed, "attempt": good["attempt"], "trial": good["trial"], "primes": primes, "n_ci": len(cis),
           "profile": "mixed double adapted hexahedron: six faces on T_0 = V(l, Q_0), and on T_1 = V(lam_1, A_1) the shared face, three faces over lam_4, lam_5, lam_6 and the (1,2,2) surface Sigma",
           "datum_source": "w6_multi3_construction_Q.json",
           "u": [J(f) for f in u], "M": [[J(f) for f in r] for r in M], "w": [J(f) for f in w], "D": J(D),
           "g": [J(f) for f in g], "h": J(h), "F": J(F), "F_content": content(F), "F_max_abs_coeff": max(abs(c) for c in F.values()), "F_monomials": len(F),
           "ci_data": cis, "shared_face_second_presentation": shared,
           "hexa": {"l": J(l), "lam": [J(x) for x in lams], "Q0": J(Q0i), "kappa": str(fr_["kappa"]), "den_Q0": fr_["den_Q0"],
                    "c_prod_e5cubed_over_restriction": str(s0[0]) if s0 else None, "params": {"coef": good["coef"], "c0": good["c0"]}},
           "hexa2": {"lam1": J(lam1), "nu2": J(fr_["nu2"]), "nu3": J(fr_["nu3"]), "A1": J(A1i), "q": J(qi), "AD": J(fr["AD"]), "kappa2": str(fr_["kappa2"]),
                     "e_prime": str(fr_["e_prime"]), "c": str(fr_["c"]), "den_A1": fr_["den_A1"], "den_q": fr_["den_q"], "lam456": [J(x) for x in lams456],
                     "c_T1_scalar": str(s1[0]) if s1 else None, "L0": J(fr_["L0"]) if all(Fraction(v).denominator == 1 for v in fr_["L0"].values()) else str(fr_["L0"])},
           "conic": {"c": str(good["dec"]["c"]), "P": good["dec"]["P"], "Pp": good["dec"]["Pp"], "Ppp": good["dec"]["Ppp"], "lam2_on_Pi": good["dec"]["lam2"], "lam3_on_Pi": good["dec"]["lam3"],
                     "nu2_on_Pi": good["dec"]["nu2"], "nu3_on_Pi": good["dec"]["nu3"], "alpha": str(good["dec"]["alpha"]), "beta": str(good["dec"]["beta"])},
           "family": {"dim_I2": len(good["I2"]), "dim_I3": len(good["I3"]), "n_params": len(good["units"]), "I2": [J(f) for f in good["I2"]], "I3": [J(f) for f in good["I3"]],
                      "full_system": good["att"]["full_system"], "effective_dim_mod_251": good["att"]["effective_dim_mod_p"]},
           "reductions": {str(p): {k: v for k, v in reds[p].items()} for p in primes}, "even_vars": [5], "elapsed_s": round(time.time() - T_START, 1)}
    (HERE / "data" / "w6_dhexa_construction_Q.json").write_text(json.dumps(out))
    for p in primes:
        rp = lambda f: H.reduce_mod(f, p)  # noqa: E731
        red = {"p": p, "source": "Q_lift", "n_ci": len(cis), "u": [to_json_poly(rp(f)) for f in u], "M": [[to_json_poly(rp(f)) for f in r] for r in M],
               "w": [to_json_poly(rp(f)) for f in w], "D": to_json_poly(rp(D)), "g": [to_json_poly(rp(f)) for f in g], "h": to_json_poly(rp(h)), "F": to_json_poly(rp(F)),
               "ci_data": [{"name": cd["name"], "l": to_json_poly(rp(H.from_json(cd["l"]))), "lam": to_json_poly(rp(H.from_json(cd["lam"]))), "Q0": to_json_poly(rp(H.from_json(cd["Q0"]))),
                            "degrees": cd["degrees"]} for cd in cis],
               "even_vars": [5], "tower_dims": reds[p].get("tower_dims"), "parity_dims": reds[p].get("parity_dims")}
        (HERE / "data" / f"w6_dhexa_construction_Q_p{p}.json").write_text(json.dumps(red))
    log(f"WROTE data/w6_dhexa_construction_Q.json and reductions ({len(cis)} planted surfaces)")


if __name__ == "__main__":
    main()
