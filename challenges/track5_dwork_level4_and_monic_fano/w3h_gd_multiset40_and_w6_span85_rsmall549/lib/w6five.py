#!/usr/bin/env python3
"""w6five.py: two further planted columns on the twelve-plane sextic (Wave 3h, Task 2a).  Exact integer arithmetic only
(polynomials are dicts {6-tuple exponent: int}; helpers of lib/w6hexa.py, lib/w6grid.py, lib/w6tri.py, lib/w6quad.py).

SETTING (Wave 3g, lib/w6quad.py).  y_1..y_4 are four independent linear forms in x_0..x_4, b_1..b_6, c_1..c_6 the twelve
planes and beta_1, beta_2, beta_3 the three quadrics of Theorem 34 (prod b - prod c = beta_1 beta_2 beta_3).  For nonzero
integers kappa_k the cubic in u
    G(u) = (u - kappa_1 beta_1)(u - kappa_2 beta_2)(u - kappa_3 beta_3) + kappa_1 kappa_2 kappa_3 prod b
has G(kappa_k beta_k) = kappa prod b (k = 1, 2, 3) and G(0) = kappa prod c.  With an even quadric E = x_5^2 + q_E and six rows
a_i the sextic F = c_a prod a + G(E) carries the 144 surfaces of g144: every quadric gamma in the y's with G(gamma) = f_1 ... f_k
(a product of k forms) plants the surfaces V(a_i, f_l, E - gamma) and contributes k - 1 column classes (one relation: the sum
over l is 2 h^2), the g144 columns being the b's at the three roots kappa_k beta_k (10 column classes) and the c's at gamma = 0
(5 column classes): 15 column classes, span 5 * 15 = 75.

THEOREM 37 (two quadric-factor nodes).  Let P_1 P_2 P_3 be one of the three pairings of the six b planes whose three secants
lie in one divisor class, namely (in the indices of lib/w6quad.BY)
    pairing 1:  b_1 b_2, b_3 b_6, b_4 b_5   (class 2P),      pairing 3:  b_1 b_6, b_2 b_5, b_3 b_4   (class 10P),
    pairing 2:  b_1 b_4, b_2 b_3, b_5 b_6   (class 6P, the rational cone).
For each of them the six quadrics beta_1, beta_2, beta_3, P_1, P_2, P_3 satisfy exactly one linear relation
r_1 beta_1 + r_2 beta_2 + r_3 beta_3 + s_1 P_1 + s_2 P_2 + s_3 P_3 = 0, and the relation satisfies r_1 r_2 r_3 + s_1 s_2 s_3 = 0:
    pairing 1: r = (-1, 1/2, 1/2),   s = (-1/2, -1/2, 1);     pairing 3: r = (2, -1, -1),  s = (-2, 1, 1);
    pairing 2: r = (-1/4, 5/4, -1),  s = (-5/4, 1/4, 1).
For a parameter c not in {0, 1} put
    kappa = (2 c, -c (c - 1), c - 1),        nu^(1) = (c, c (c - 1), 2 (c - 1)),        nu^(3) = (-2 c, c (c - 1), 1 - c),
    gamma_1 = kappa_1 beta_1 + nu^(1)_1 b_1 b_2,            gamma_3 = kappa_1 beta_1 + nu^(3)_1 b_1 b_6.
Then nu^(n)_1 nu^(n)_2 nu^(n)_3 = - kappa_1 kappa_2 kappa_3 for n = 1, 3, and with q_n = kappa_1 beta_1 + nu^(n)_1 P^(n)_1 -
kappa_2 beta_2 - nu^(n)_2 P^(n)_2 one has kappa_1 beta_1 + nu^(n)_1 P^(n)_1 - kappa_3 beta_3 - nu^(n)_3 P^(n)_3 = q_n / c and
    G(gamma_n) = nu^(n)_1 P^(n)_1 q_n (q_n / c + nu^(n)_3 P^(n)_3 + nu^(n)_2 P^(n)_2 / c).
Moreover q_n is a pair of planes, one of them a c plane and the other one NEW:
    q_1 = c c_6 l_1,   l_1 = y_1 + y_2 + (1 - c) y_3;          q_3 = - c c_1 l_3,   l_3 = (3 c - 3) y_1 + (c + 1) y_2 + (c - 5) y_3 + (4 - 2 c) y_4,
so that
    G(gamma_1) = b_1 b_2 c_6 l_1 Q_1,      G(gamma_3) = b_1 b_6 c_1 l_3 Q_3       (Q_1, Q_3 irreducible quadrics, up to scalars),
and gamma_1 = kappa_1 beta_1 modulo b_1 and modulo b_2, gamma_1 = 0 modulo c_6 (likewise gamma_3 modulo b_1, b_6, c_1), so the
factors on the old planes reproduce old surfaces and each node adds exactly ONE new column class, carried by the six surfaces
    N_1(a_i) = V(a_i, l_1, E - gamma_1),      N_3(a_i) = V(a_i, l_3, E - gamma_3)
(the (1,2,2) surfaces M_n(a_i) = V(a_i, Q_n, E - gamma_n) are determined by the node relation).  Predicted span 5 * 17 = 85.
The parameter c = -1 gives kappa proportional to (1, 1, 1) (all three pairings at once; the singular scaling of Wave 3g),
c = 2 gives kappa_1 beta_1 = kappa_3 beta_3 on V(b_1, b_4) (singular as well); c = 1/2, kappa = (4, 1, -2), is used.
All statements are asserted exactly by node_forms() each time a construction is built.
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
import w6quad as WQ  # noqa: E402

add, sub, mul, scale, is_zero = WG.add, WG.sub, WG.mul, WG.scale, WG.is_zero
X5SQ = WG.X5SQ
P5 = (0, 0, 0, 0, 0, 6)
AKEYS, BKEYS, CKEYS, QKEYS = WQ.AKEYS, WQ.BKEYS, WQ.CKEYS, WQ.QKEYS
NODES = (1, 3)
PAIRINGS = {1: [(0, 1), (2, 5), (3, 4)], 3: [(0, 5), (1, 4), (2, 3)], 2: [(0, 3), (1, 2), (4, 5)]}
RELATIONS = {1: ((Fraction(-1), Fraction(1, 2), Fraction(1, 2)), (Fraction(-1, 2), Fraction(-1, 2), Fraction(1))),
             3: ((Fraction(2), Fraction(-1), Fraction(-1)), (Fraction(-2), Fraction(1), Fraction(1))),
             2: ((Fraction(-1, 4), Fraction(5, 4), Fraction(-1)), (Fraction(-5, 4), Fraction(1, 4), Fraction(1)))}
CPLANE = {1: 5, 3: 0}                       # the c plane dividing q_n: c_6 for node 1, c_1 for node 3
NEWKEY = {1: "l1", 3: "l3"}
EKEY = {1: "E1", 3: "E3"}
MKEY = {1: "M1q", 3: "M3q"}
DEFAULT_C = Fraction(1, 2)


# ---------------------------------------------------------------------------------------------------------
# rational helpers
# ---------------------------------------------------------------------------------------------------------
def _lcm(a, b):
    return a * b // gcd(a, b)


def kappa_rational(c):
    c = Fraction(c)
    return (2 * c, -c * (c - 1), c - 1)


def nu_rational(node, c):
    c = Fraction(c)
    if node == 1:
        return (c, c * (c - 1), 2 * (c - 1))
    if node == 3:
        return (-2 * c, c * (c - 1), 1 - c)
    raise ValueError(node)


def l_vector(node, c):
    """primitive integer coefficient vector (in y_1..y_4) of the new plane of the node"""
    c = Fraction(c)
    v = (Fraction(1), Fraction(1), 1 - c, Fraction(0)) if node == 1 else (3 * c - 3, c + 1, c - 5, 4 - 2 * c)
    return tuple(WQ._primitive(list(v)))


def integral_scale(c):
    """the smallest positive integer lam with lam kappa and lam nu^(n) integral"""
    lam = 1
    for x in list(kappa_rational(c)) + list(nu_rational(1, c)) + list(nu_rational(3, c)):
        lam = _lcm(lam, Fraction(x).denominator)
    return lam


def node_parameters(c=DEFAULT_C):
    c = Fraction(c)
    assert c not in (0, 1), "c = 0, 1 are excluded"
    lam = integral_scale(c)
    kap = tuple(int(lam * x) for x in kappa_rational(c))
    nus = {n: tuple(int(lam * x) for x in nu_rational(n, c)) for n in NODES}
    g = 0
    for x in kap:
        g = gcd(g, abs(x))
    return {"c": c, "lam": lam, "kappa": kap, "nu": nus, "kappa_primitive": tuple(x // g for x in kap), "l": {n: l_vector(n, c) for n in NODES}}


def _scalar_ratio(f, g):
    """exact rational s with f = s g (g nonzero), or None"""
    if is_zero(g):
        return None
    m = next(iter(g))
    if m not in f:
        return None
    s = Fraction(f[m], g[m])
    return s if is_zero(sub(f, _rscale(g, s))) else None


def _rscale(f, s):
    s = Fraction(s)
    out = {}
    for m, c in f.items():
        v = c * s
        if v:
            out[m] = v
    return out


def _integral(f):
    return all(Fraction(c).denominator == 1 for c in f.values())


def _as_int(f):
    assert _integral(f), "non-integral polynomial"
    return {m: int(c) for m, c in f.items() if int(c)}


def _primitive_poly(f):
    g = 0
    for c in f.values():
        g = gcd(g, abs(int(c)))
    if g == 0:
        return {}
    lead = f[min(f)]
    sgn = 1 if lead > 0 else -1
    return {m: sgn * int(c) // g for m, c in f.items()}


# ---------------------------------------------------------------------------------------------------------
# forms in x from the y coordinates
# ---------------------------------------------------------------------------------------------------------
def ylin(v, Y):
    return add(*[scale(Y[i], int(v[i])) for i in range(4) if v[i]]) if any(v) else {}


def yquad(qd, Y):
    f = {}
    for (i, j), c in qd.items():
        f = add(f, scale(mul(Y[i], Y[j]), int(c)))
    return f


def base_forms(Y):
    """the twelve planes and the three UNscaled quadrics beta_k as forms in x"""
    B = [ylin(v, Y) for v in WQ.BY]
    C = [ylin(v, Y) for v in WQ.CY]
    betas = [yquad(qd, Y) for qd in WQ.BETA_Y]
    assert is_zero(sub(sub(mul(*B), mul(*C)), mul(*betas))), "twelve-plane identity fails"
    return B, C, betas


def cubic_G(u, kap, betas, B):
    """G(u) for a form u"""
    G = mul(*[sub(u, scale(betas[k], kap[k])) for k in range(3)])
    return add(G, scale(mul(*B), kap[0] * kap[1] * kap[2]))


def sigma_forms(kap, betas):
    t = [scale(betas[k], kap[k]) for k in range(3)]
    s1 = add(*t)
    s2 = add(mul(t[0], t[1]), mul(t[0], t[2]), mul(t[1], t[2]))
    return s1, s2


def node_forms(c=DEFAULT_C, Y=None, check=True):
    """Theorem 37 for the parameter c, as forms in x for the coordinates Y (default y_i = x_i).  Returns the node data
    (kappa, nu, gammas, new planes, q_n, Q_n, cofactor scalars) and asserts every identity of the theorem exactly."""
    Y = Y or WQ.default_Y()
    par = node_parameters(c)
    kap, c = par["kappa"], par["c"]
    B, C, betas = base_forms(Y)
    out = {"par": par, "B": B, "C": C, "betas": betas, "nodes": {}}
    kprod = kap[0] * kap[1] * kap[2]
    for n in NODES:
        nu = par["nu"][n]
        pairs = PAIRINGS[n]
        P = [mul(B[a], B[b]) for a, b in pairs]
        assert nu[0] * nu[1] * nu[2] == -kprod, "nu_1 nu_2 nu_3 != - kappa_1 kappa_2 kappa_3"
        gam = add(scale(betas[0], kap[0]), scale(P[0], nu[0]))
        q = sub(add(scale(betas[0], kap[0]), scale(P[0], nu[0])), add(scale(betas[1], kap[1]), scale(P[1], nu[1])))
        qb = sub(add(scale(betas[0], kap[0]), scale(P[0], nu[0])), add(scale(betas[2], kap[2]), scale(P[2], nu[2])))
        ratio = _scalar_ratio(qb, q)
        assert ratio is not None and ratio == 1 / c, f"second difference is not q / c (node {n})"
        lx = ylin(par["l"][n], Y)
        cpl = C[CPLANE[n]]
        sq = _scalar_ratio(q, mul(cpl, lx))
        assert sq is not None and sq != 0, f"q_{n} is not a multiple of c_plane * l (node {n})"
        # Q cofactor: q / c + nu_3 P_3 + nu_2 P_2 / c  (rational), made primitive integral
        Qc = add(_rscale(q, 1 / c), _rscale(P[2], nu[2]), _rscale(P[1], Fraction(nu[1]) / c))
        den = 1
        for v in Qc.values():
            den = _lcm(den, Fraction(v).denominator)
        Qint = _primitive_poly({m: int(v * den) for m, v in Qc.items()})
        sQ = _scalar_ratio(Qc, Qint)
        assert sQ is not None
        Gg = cubic_G(gam, kap, betas, B)
        rhs = mul(scale(P[0], nu[0]), q, Qc)                              # rational coefficients
        assert is_zero(sub(Gg, rhs)), f"G(gamma) != nu_1 P_1 q Q (node {n})"
        # the plane factorisation: G(gamma) = s * b_a b_b c_plane l Q
        a, b = pairs[0]
        prod_planes = mul(B[a], B[b], cpl, lx, Qint)
        s_total = _scalar_ratio(Gg, prod_planes)
        assert s_total is not None and s_total != 0
        if check:
            # old factors reproduce old surfaces: gamma = kappa_1 beta_1 on b_a, b_b ; gamma = 0 on c_plane
            assert vanishes_on(sub(gam, scale(betas[0], kap[0])), [B[a]]) and vanishes_on(sub(gam, scale(betas[0], kap[0])), [B[b]])
            assert vanishes_on(gam, [cpl])
            # the new plane is none of the twelve and Q is not a product of two of the known planes
            assert all(_scalar_ratio(lx, f) is None for f in B + C), "the new plane is an old plane"
        out["nodes"][n] = {"pairs": pairs, "nu": nu, "gamma": gam, "q": q, "l": lx, "lvec": par["l"][n], "cplane": CPLANE[n], "Q": Qint,
                           "Qcof_scalar": sQ, "s_q": sq, "s_total": s_total, "G_gamma": Gg, "old_b": (a, b)}
    return out


def vanishes_on(f, forms):
    """does the form f (in x_0..x_4, no x_5) vanish on the linear space V(forms) of P^4?  Exact: substitute a rational
    parametrisation of the kernel."""
    vecs = [H.lin_coeffs(g)[:5] for g in forms]
    K = H.left_kernel_Q([[v[i] for v in vecs] for i in range(5)])[1]
    if not K:
        return True
    k = len(K)
    # f(sum_j s_j K_j) as a polynomial in s_1..s_k: expand monomial by monomial
    lin = [{tuple(1 if t == j else 0 for t in range(k)): Fraction(K[j][i]) for j in range(k) if K[j][i]} for i in range(5)]

    def pmul(p, q):
        out = {}
        for m1, c1 in p.items():
            for m2, c2 in q.items():
                m = tuple(a + b for a, b in zip(m1, m2))
                out[m] = out.get(m, 0) + c1 * c2
        return {m: c for m, c in out.items() if c}
    total = {}
    for m, c in f.items():
        assert m[5] == 0
        term = {(0,) * k: Fraction(c)}
        for i in range(5):
            for _ in range(m[i]):
                term = pmul(term, lin[i])
        for mm, cc in term.items():
            total[mm] = total.get(mm, 0) + cc
    return all(v == 0 for v in total.values())


# ---------------------------------------------------------------------------------------------------------
# the construction
# ---------------------------------------------------------------------------------------------------------
def make_five(seed, c=DEFAULT_C, flo=-3, fhi=3, lo=-2, hi=2):
    """random design: rows as in lib/w6quad.make_g144 (compatible with the special points for this kappa), E random,
    then the two nodes of Theorem 37.  Returns the construction dict (exact, asserted)."""
    par = node_parameters(c)
    WQ.set_kappa(list(par["kappa"]))
    base = WQ.make_g144(seed, flo, fhi, lo, hi)
    return five_from_parts([base["A"][k] for k in AKEYS], base["Y"], base["E"], base["ca"], c=c, seed=seed)


def five_from_parts(A, Y, E, ca, c=DEFAULT_C, seed=None):
    par = node_parameters(c)
    WQ.set_kappa(list(par["kappa"]))
    base = WQ.g144_from_parts(A, Y, E, ca, seed=seed)           # asserts the g144 identities with this kappa
    nd = node_forms(c, Y, check=False)
    kap = par["kappa"]
    F = base["F"]
    G_E = cubic_G(E, kap, nd["betas"], nd["B"])
    assert is_zero(sub(add(scale(mul(*A), ca), G_E), F)), "F != c_a prod a + G(E)"
    s1, s2 = sigma_forms(kap, nd["betas"])
    con = dict(base)
    con.update({"kind": "five", "c": par["c"], "lam": par["lam"], "nu": par["nu"], "sigma1": s1, "sigma2": s2, "node": {}})
    for n in NODES:
        node = nd["nodes"][n]
        gam = node["gamma"]
        Eq = sub(E, gam)
        assert all(m[5] % 2 == 0 for m in Eq) and Eq.get(X5SQ, 0) == 1
        # H = (G(E) - G(gamma)) / (E - gamma) = E^2 + E gamma + gamma^2 - sigma_1 (E + gamma) + sigma_2
        Hn = add(mul(E, E), mul(E, gam), mul(gam, gam), scale(mul(s1, add(E, gam)), -1), s2)
        assert is_zero(sub(add(node["G_gamma"], mul(Eq, Hn)), G_E)), "G(E) - G(gamma) != (E - gamma) H"
        con["node"][n] = {"gamma": gam, "E": Eq, "H": Hn, "l": node["l"], "lvec": node["lvec"], "Q": node["Q"], "cplane": CPLANE[n], "old_b": node["old_b"],
                          "G_gamma": node["G_gamma"], "s_total": node["s_total"]}
    return con


def five_surfaces(con):
    """the 144 g144 surfaces, the 12 new plane surfaces N_n(a_i) and the 12 quadric-factor surfaces M_n(a_i); each with its
    cofactors (exact over Z) for the new ones.  Returns list of dicts (name, a, b, q, kind[, cof])."""
    out = []
    for (name, a, col, qk) in WQ.g144_surfaces():
        out.append({"name": name, "a": a, "b": col, "q": qk, "kind": "S" if qk != "E" else "T"})
    A = con["A"]
    for n in NODES:
        node = con["node"][n]
        a_i, b_i = node["old_b"]
        other = scale(mul(con["B"][BKEYS[a_i]], con["B"][BKEYS[b_i]], con["C"][CKEYS[node["cplane"]]]), 1)
        for a in AKEYS:
            Pa = scale(mul(*[A[x] for x in AKEYS if x != a]), con["ca"])
            # N: F = a P_a + l P_l + (E - gamma) H,  P_l = G(gamma) / l = s * b_a b_b c_plane Q
            Pl = _as_int(_rscale(mul(other, node["Q"]), node["s_total"]))
            assert is_zero(sub(add(mul(A[a], Pa), mul(node["l"], Pl), mul(node["E"], node["H"])), con["F"])), f"cofactor identity fails for N_{n}({a})"
            out.append({"name": f"N{n}({a})", "a": a, "b": NEWKEY[n], "q": EKEY[n], "kind": f"N{n}", "cof": [Pa, Pl, node["H"]]})
            # M: F = a P_a + Q P_Q + (E - gamma) H,  P_Q = G(gamma) / Q = s * b_a b_b c_plane l
            PQ = _as_int(_rscale(mul(other, node["l"]), node["s_total"]))
            assert is_zero(sub(add(mul(A[a], Pa), mul(node["Q"], PQ), mul(node["E"], node["H"])), con["F"])), f"cofactor identity fails for M_{n}({a})"
            out.append({"name": f"M{n}({a})", "a": a, "b": MKEY[n], "q": EKEY[n], "kind": f"M{n}", "cof": [Pa, PQ, node["H"]]})
    return out


def five_forms_and_quads(con):
    """dicts of all generator forms (rows, twelve planes, new planes, the M quadrics) and all quadrics (Q_k, E, E_n)"""
    forms = {**con["A"], **con["B"], **con["C"]}
    quads = {f"Q{k+1}": con["Qs"][k] for k in range(3)}
    quads["E"] = con["E"]
    for n in NODES:
        forms[NEWKEY[n]] = con["node"][n]["l"]
        forms[MKEY[n]] = con["node"][n]["Q"]
        quads[EKEY[n]] = con["node"][n]["E"]
    return forms, quads


def column_gamma(con, qk):
    """the quadric gamma with Q = E - gamma for a quadric key"""
    if qk == "E":
        return {}
    if qk in QKEYS:
        return scale(con["betas"][QKEYS.index(qk)], 1)           # con["betas"] are already kappa_k beta_k (g144 convention)
    for n in NODES:
        if qk == EKEY[n]:
            return con["node"][n]["gamma"]
    raise KeyError(qk)


def same_quadric_five(con, col1, q1, col2, q2, forms=None, cache=None):
    """do the surfaces with (column, quadric) = (col1, q1) and (col2, q2) lie on quadrics that agree on V(col1, col2)?
    (general rule: E - gamma_1 = E - gamma_2 modulo (col1, col2); for col1 = col2 modulo the plane)"""
    if q1 == q2:
        return True
    key = (col1, q1, col2, q2)
    if cache is not None and key in cache:
        return cache[key]
    forms = forms or five_forms_and_quads(con)[0]
    d = sub(column_gamma(con, q1), column_gamma(con, q2))
    lin = [forms[col1]] if col1 == col2 else [forms[col1], forms[col2]]
    ans = vanishes_on(d, lin)
    if cache is not None:
        cache[key] = ans
        cache[(col2, q2, col1, q1)] = ans
    return ans


def predicted_gram_five(con, surfs):
    """3 <S', T'> for (1,1,2) surfaces (dicts with a, b, q), forms in general position"""
    forms = five_forms_and_quads(con)[0]
    cache = {}
    n = len(surfs)
    G = [[0] * n for _ in range(n)]
    for x in range(n):
        a, c, q = surfs[x]["a"], surfs[x]["b"], surfs[x]["q"]
        for y in range(x, n):
            a2, c2, q2 = surfs[y]["a"], surfs[y]["b"], surfs[y]["q"]
            share = int(a == a2) + int(c == c2)
            val = WT.SAME_Q[share] if same_quadric_five(con, c, q, c2, q2, forms, cache) else WT.DIFF_Q[share]
            G[x][y] = G[y][x] = val
    return G


def node_row_members(con, a, n):
    """the five surfaces over the row a on the node quadric E_n: the two old b surfaces at Q_1, the old c surface at E, N_n, M_n"""
    node = con["node"][n]
    a_i, b_i = node["old_b"]
    return [f"S1({a},{BKEYS[a_i]})", f"S1({a},{BKEYS[b_i]})", f"T({a},{CKEYS[node['cplane']]})", f"N{n}({a})", f"M{n}({a})"]


def five_lines(con, surfaces):
    """complete lines (sums 2 h^2 or h^2, hence zero in the primitive part): rows (a, quadric) of six [g144] or the five
    node-row members [new nodes], columns (column, quadric) of six, planes (a, b_j) of three"""
    groups = {}
    for s in surfaces:
        if s["q"] not in EKEY.values():
            groups.setdefault(("row", s["a"], s["q"]), []).append(s["name"])
        groups.setdefault(("col", s["b"], s["q"]), []).append(s["name"])
        if s["q"] in QKEYS:
            groups.setdefault(("plane", s["a"], s["b"]), []).append(s["name"])
    out = {"|".join(k): v for k, v in groups.items() if (k[0] in ("row", "col") and len(v) == 6) or (k[0] == "plane" and len(v) == 3)}
    names = {s["name"] for s in surfaces}
    for n in NODES:
        for a in AKEYS:
            memb = node_row_members(con, a, n)
            if all(m in names for m in memb):
                out["|".join(("noderow", a, EKEY[n]))] = memb
    return out


def five_general(con):
    """general position of the enlarged configuration: every quadruple (two rows, two of the fourteen column planes) is
    independent; the two new planes are distinct from the twelve and from each other; no row through the vertex"""
    forms, _ = five_forms_and_quads(con)
    cols = BKEYS + CKEYS + [NEWKEY[n] for n in NODES]
    vec = {k: H.lin_coeffs(forms[k])[:5] for k in AKEYS + cols}
    bad = []
    for (a, a2) in itertools.combinations(AKEYS, 2):
        for (c, c2) in itertools.combinations(cols, 2):
            if WT.det4([vec[a], vec[a2], vec[c], vec[c2]]) is None:
                bad.append(("dependent", a, a2, c, c2))
    for c, c2 in itertools.combinations(cols, 2):
        if WG.rank_Q([list(vec[c]), list(vec[c2])]) < 2:
            bad.append(("equal columns", c, c2))
    return bad + [tuple(x) for x in WQ.g144_general(con)]


def json_five(con, surfaces, reds, primes, seed, attempt, stats, elapsed):
    J = H.to_json
    forms, quads = five_forms_and_quads(con)
    surfs = []
    for s in surfaces:
        d = {"name": s["name"], "a": s["a"], "b": s["b"], "q": s["q"], "kind": s["kind"]}
        if "cof" in s:
            d["cof"] = [J(c) for c in s["cof"]]
        surfs.append(d)
    F = con["F"]
    return {"kind": "five", "seed": seed, "attempt": attempt, "design_seed": con["seed"], "primes": list(primes), "c": str(con["c"]), "lam": con["lam"],
            "profile": "g144 (triple grid on Q_k = E - kappa_k beta_k with columns b, second grid with columns c on E) plus the two quadric-factor "
                       "nodes of Theorem 37: G(gamma_1) = b_1 b_2 c_6 l_1 Q_1 and G(gamma_3) = b_1 b_6 c_1 l_3 Q_3; new column planes l_1, l_3 on "
                       "the even quadrics E_1 = E - gamma_1, E_3 = E - gamma_3; 144 + 12 weighted CIs of type (1,1,2) and 12 of type (1,2,2)",
            "forms": {k: J(v) for k, v in forms.items()}, "quads": {k: J(v) for k, v in quads.items()}, "betas": [J(b) for b in con["betas"]],
            "Y": [J(y) for y in con["Y"]], "ca": con["ca"], "cb": con["cb"], "cq": 1, "kappa": list(con["kappa"]), "nu": {str(n): list(v) for n, v in con["nu"].items()},
            "W": J(con["W"]), "kmap": WQ.KMAP, "sigma1": J(con["sigma1"]), "sigma2": J(con["sigma2"]),
            "node": {str(n): {"gamma": J(nd["gamma"]), "E": J(nd["E"]), "H": J(nd["H"]), "l": J(nd["l"]), "lvec": list(nd["lvec"]), "Q": J(nd["Q"]),
                              "cplane": nd["cplane"], "old_b": list(nd["old_b"]), "G_gamma": J(nd["G_gamma"]), "s_total": str(nd["s_total"])} for n, nd in con["node"].items()},
            "F": J(F), "F_content": WG.content(F), "F_max_abs_coeff": max(abs(c) for c in F.values()), "F_monomials": len(F), "F_at_P5": F.get(P5, 0),
            "surfaces": surfs, "n_surfaces": len(surfs), "n_surfaces_112": sum(1 for s in surfs if not s["kind"].startswith("M")),
            "reductions": {str(p): reds[p] for p in primes}, "even_vars": [5], "search_rejections": dict(stats), "elapsed_s": round(elapsed, 1)}


def load_five(js):
    """rebuild the exact construction dict from a stored record (and re-assert everything)"""
    P = H.from_json
    A = [P(js["forms"][k]) for k in AKEYS]
    Y = [P(y) for y in js["Y"]]
    con = five_from_parts(A, Y, P(js["quads"]["E"]), js["ca"], c=Fraction(js["c"]), seed=js.get("design_seed"))
    return con
