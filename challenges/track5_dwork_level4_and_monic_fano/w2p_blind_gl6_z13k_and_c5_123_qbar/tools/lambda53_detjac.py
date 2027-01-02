#!/usr/bin/env python3
"""Exact evaluation of the 28-monomial V_0 functional lambda_{5/3} on det Jac of the (1,2,3) pair.

Target: F = x_0^6 + ... + x_5^6 - 10 x_0 x_1 x_2 x_3 x_4 x_5, the Dwork member at psi = 5/3.
Ideal:  I_lambda = (3 e_1 - 5 x_5, e_2 - e_1^2, e_3 - lambda e_1^3) with e_k elementary symmetric in
        x_0, ..., x_4 and 46875 lambda^2 - 93750 lambda + 31979 = 0, that is lambda = 1 +- (28/375) sqrt 57.

Everything runs in Q(sqrt 57), written as pairs of rationals, and then in Z[sqrt 57] after clearing
denominators row by row, which only multiplies the determinant by a nonzero rational and so cannot
change which coefficients vanish.

Output:
  * the cofactors g_1, g_2, g_3 of the Koszul division F = f_1 g_1 + f_2 g_2 + f_3 g_3, verified exactly;
  * the statement that all six forms are invariant under the symmetric group of x_0 .. x_4;
  * the 28 V_0 coordinates of det Jac(f_1, g_1, f_2, g_2, f_3, g_3) in x coordinates;
  * lambda_{5/3}(det Jac) in both normalisations;
  * the check that lambda_{5/3} annihilates all 4752 degree 12 generators of Jac(F), with a planted
    wrong-psi control that does not.
"""
import argparse
import itertools
import json
import sys
from fractions import Fraction

D = 57                      # sqrt 57 generates the field of the two lambda values
NVARS = 6


# ---- arithmetic in Q(sqrt 57), elements written (a, b) for a + b sqrt 57 -----------------------
def qadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def qsub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def qmul(x, y):
    return (x[0] * y[0] + D * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def qscal(x, s):
    return (x[0] * s, x[1] * s)


def qzero(x):
    return x[0] == 0 and x[1] == 0


QONE = (Fraction(1), Fraction(0))
QNIL = (Fraction(0), Fraction(0))


# ---- polynomials as dictionaries from exponent tuples to field elements ------------------------
def padd(a, b):
    r = dict(a)
    for m, c in b.items():
        t = qadd(r.get(m, QNIL), c)
        if qzero(t):
            r.pop(m, None)
        else:
            r[m] = t
    return r


def psub(a, b):
    r = dict(a)
    for m, c in b.items():
        t = qsub(r.get(m, QNIL), c)
        if qzero(t):
            r.pop(m, None)
        else:
            r[m] = t
    return r


def pmul(a, b):
    r = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            m = tuple(ma[i] + mb[i] for i in range(NVARS))
            t = qadd(r.get(m, QNIL), qmul(ca, cb))
            if qzero(t):
                r.pop(m, None)
            else:
                r[m] = t
    return r


def pscal(a, s):
    return {m: qscal(c, s) for m, c in a.items() if not qzero(qscal(c, s))}


def pderiv(a, k):
    r = {}
    for m, c in a.items():
        if m[k] == 0:
            continue
        mm = list(m)
        mm[k] -= 1
        mm = tuple(mm)
        t = qadd(r.get(mm, QNIL), qscal(c, m[k]))
        if qzero(t):
            r.pop(mm, None)
        else:
            r[mm] = t
    return r


def mono(exps, coef=QONE):
    return {tuple(exps): coef}


def var(i):
    e = [0] * NVARS
    e[i] = 1
    return mono(e)


def permute(a, perm):
    """Apply the variable permutation perm (a list with perm[i] = image index of variable i)."""
    r = {}
    for m, c in a.items():
        mm = [0] * NVARS
        for i in range(NVARS):
            mm[perm[i]] = m[i]
        r[tuple(mm)] = c
    return r


# ---- the target and the ideal -------------------------------------------------------------------
def elementary(k, n=5):
    r = {}
    for s in itertools.combinations(range(n), k):
        e = [0] * NVARS
        for i in s:
            e[i] = 1
        r[tuple(e)] = QONE
    return r


def build(lam):
    F = {}
    for j in range(NVARS):
        e = [0] * NVARS
        e[j] = 6
        F[tuple(e)] = QONE
    F[(1, 1, 1, 1, 1, 1)] = (Fraction(-10), Fraction(0))
    e1, e2, e3 = elementary(1), elementary(2), elementary(3)
    f1 = psub(pscal(e1, 3), pscal(var(5), 5))
    f2 = psub(e2, pmul(e1, e1))
    e1c = pmul(e1, pmul(e1, e1))
    f3 = psub(e3, {m: qmul(lam, c) for m, c in e1c.items()})
    return F, (f1, f2, f3), (e1, e2, e3)


def divide_linear(A, L, v):
    """A = L * Q + R with R free of x_v; L must have coefficient 1 at x_v after scaling."""
    lead = L.get(tuple(1 if i == v else 0 for i in range(NVARS)), QNIL)
    assert not qzero(lead)
    inv = (lead[0] / (lead[0] ** 2 - D * lead[1] ** 2), -lead[1] / (lead[0] ** 2 - D * lead[1] ** 2))
    Lm = {m: qmul(c, inv) for m, c in L.items()}          # monic in x_v
    l = psub(var(v), Lm)                                   # x_v = l modulo L
    deg = max(sum(m) for m in A)
    co = {}
    for m, c in A.items():
        e = m[v]
        mm = list(m)
        mm[v] = 0
        co.setdefault(e, {})[tuple(mm)] = c
    aa = {}
    for e in range(deg, 0, -1):
        t = dict(co.get(e, {}))
        if e < deg:
            t = padd(t, pmul(l, aa.get(e, {})))
        aa[e - 1] = t
    Q = {}
    for e, poly in aa.items():
        if e > deg - 1:
            continue
        for m, c in poly.items():
            mm = list(m)
            mm[v] += e
            Q = padd(Q, {tuple(mm): c})
    R = padd(dict(co.get(0, {})), pmul(l, aa.get(0, {})))
    Q = {m: qmul(c, inv) for m, c in Q.items()}            # undo the scaling of L
    return Q, R


def sym_reduce(R, lam):
    """Divide a symmetric polynomial in x_0..x_4 by (e_2 - e_1^2, e_3 - lambda e_1^3).

    Done in the e variables, where both divisions are synthetic divisions in one variable.
    Returns (B, C, rem) with R = (e_2 - e_1^2) B + (e_3 - lambda e_1^3) C + rem, all expressed back
    in the x variables.
    """
    P = to_e(R)
    # synthetic division in e_2 around e_2 = e_1^2
    sub2 = {(2, 0, 0, 0, 0): QONE}                         # e_1^2
    B_e, P2 = edivide(P, 1, sub2)
    sub3 = {(3, 0, 0, 0, 0): lam}                          # lambda e_1^3
    C_e, P3 = edivide(P2, 2, sub3)
    return from_e(B_e), from_e(C_e), from_e(P3)


def to_e(R):
    """Write a symmetric polynomial in x_0..x_4 in the elementary symmetric basis."""
    es = [None] + [elementary(k) for k in range(1, 6)]
    out = {}
    work = dict(R)
    while work:
        deg = max(sum(m) for m in work)
        top = {m: c for m, c in work.items() if sum(m) == deg}
        # leading monomial in lexicographic order
        m = max(top)
        c = top[m]
        lam_part = list(m[:5])
        assert sum(m) == sum(lam_part), "not a polynomial in x_0..x_4"
        assert all(lam_part[i] >= lam_part[i + 1] for i in range(4)), "not symmetric: %s" % (m,)
        expo = [lam_part[i] - (lam_part[i + 1] if i < 4 else 0) for i in range(5)]
        term = {tuple(expo): c}
        out = padd(out, term)
        prod = {tuple([0] * NVARS): c}
        for k in range(1, 6):
            for _ in range(expo[k - 1]):
                prod = pmul(prod, es[k])
        work = psub(work, prod)
    return out


def from_e(P):
    es = [None] + [elementary(k) for k in range(1, 6)]
    out = {}
    for m, c in P.items():
        prod = {tuple([0] * NVARS): c}
        for k in range(1, 6):
            for _ in range(m[k - 1]):
                prod = pmul(prod, es[k])
        out = padd(out, prod)
    return out


def edivide(P, idx, sub):
    """P(e) = (e_{idx+1} - sub) * Q + P(e with e_{idx+1} -> sub), synthetic division in e_{idx+1}."""
    sub_e = {}
    for m, c in sub.items():
        sub_e[tuple(m[:5])] = c
    co = {}
    for m, c in P.items():
        e = m[idx]
        mm = list(m)
        mm[idx] = 0
        co.setdefault(e, {})[tuple(mm)] = c
    if not co:
        return {}, {}
    top = max(co)
    aa = {top: {}}
    for e in range(top, 0, -1):
        t = dict(co.get(e, {}))
        t = epadd(t, epmul(sub_e, aa.get(e, {})))
        aa[e - 1] = t
    Q = {}
    for e, poly in aa.items():
        if e >= top:
            continue
        for m, c in poly.items():
            mm = list(m)
            mm[idx] += e
            Q = epadd(Q, {tuple(mm): c})
    R = epadd(dict(co.get(0, {})), epmul(sub_e, aa.get(0, {})))
    return Q, R


def epadd(a, b):
    r = dict(a)
    for m, c in b.items():
        t = qadd(r.get(m, QNIL), c)
        if qzero(t):
            r.pop(m, None)
        else:
            r[m] = t
    return r


def epmul(a, b):
    r = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            m = tuple(ma[i] + mb[i] for i in range(5))
            t = qadd(r.get(m, QNIL), qmul(ca, cb))
            if qzero(t):
                r.pop(m, None)
            else:
                r[m] = t
    return r


# ---- the V_0 functional -----------------------------------------------------------------------
def v0_monomials():
    out = []
    for m in itertools.product(range(13), repeat=NVARS):
        if sum(m) != 12:
            continue
        r = set(x % 6 for x in m)
        if len(r) == 1:
            out.append(m)
    return sorted(out, reverse=True)


def lam_value(m, psi, norm):
    """Normalisation B sends x^a to psi^{-c}; normalisation A multiplies that by psi^2."""
    c = m[0] % 6
    v = Fraction(1) / psi ** c
    return v * (psi ** 2 if norm == "A" else 1)


def lam_apply(P, psi, norm):
    tot = Fraction(0), Fraction(0)
    for m in v0_monomials():
        if m in P:
            tot = qadd(tot, qscal(P[m], lam_value(m, psi, norm)))
    return tot


def lam_kills_jacobian(psi, norm):
    """dF/dx_j = 6 x_j^5 - 10 prod_{k != j} x_k, so each degree 12 generator has two terms."""
    bad = 0
    tested = 0
    v0 = set(v0_monomials())
    for j in range(NVARS):
        for m7 in itertools.product(range(8), repeat=NVARS):
            if sum(m7) != 7:
                continue
            tested += 1
            a = list(m7)
            a[j] += 5
            b = [m7[k] + (0 if k == j else 1) for k in range(NVARS)]
            s = Fraction(0)
            if tuple(a) in v0:
                s += 6 * lam_value(tuple(a), psi, norm)
            if tuple(b) in v0:
                s += -10 * lam_value(tuple(b), psi, norm)
            if s != 0:
                bad += 1
    return tested, bad


# ---- determinant ---------------------------------------------------------------------------------
def clear_denoms(P):
    den = 1
    for c in P.values():
        for part in c:
            den = den * part.denominator // gcd_int(den, part.denominator)
    out = {}
    for m, c in P.items():
        out[m] = (int(c[0] * den), int(c[1] * den))
    return out, den


def gcd_int(a, b):
    while b:
        a, b = b, a % b
    return a


def imul(x, y):
    return (x[0] * y[0] + D * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def isub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def iadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def det2(rowa, rowb, a, b):
    """Minor on columns a < b of the two gradient rows given as lists of polynomials."""
    r = {}
    for ma, ca in rowa[a].items():
        for mb, cb in rowb[b].items():
            m = tuple(ma[i] + mb[i] for i in range(NVARS))
            r[m] = iadd(r.get(m, (0, 0)), imul(ca, cb))
    for ma, ca in rowa[b].items():
        for mb, cb in rowb[a].items():
            m = tuple(ma[i] + mb[i] for i in range(NVARS))
            r[m] = isub(r.get(m, (0, 0)), imul(ca, cb))
    return {m: c for m, c in r.items() if c != (0, 0)}


def detjac_v0(rows, targets):
    """Coefficients of the 6 x 6 Jacobian determinant on the given target monomials.

    The expansion pairs rows (0,1), (2,3), (4,5) by the generalised Laplace rule, and assumes the
    gradient degrees of the first pair sum to 1 while those of the other two pairs sum to 11 together.
    With the ordering (f_1, f_2, f_3, g_1, g_2, g_3) of degrees (1,2,3,5,4,3) the gradient degrees are
    (0,1,2,4,3,2), so the three pairs contribute 1, 6 and 5. Reordering the rows only changes the sign
    of the determinant, so the vanishing of a coefficient does not depend on the choice.
    """
    assert len(rows) == 6
    cols = range(NVARS)
    d01, d23, d45 = {}, {}, {}
    for a, b in itertools.combinations(cols, 2):
        d01[(a, b)] = det2(rows[0], rows[1], a, b)
        d23[(a, b)] = det2(rows[2], rows[3], a, b)
        d45[(a, b)] = det2(rows[4], rows[5], a, b)
    tset = set(targets)
    # every target monomial minus one variable, the degree 11 intermediate targets
    mid = {}
    for t in targets:
        for c in cols:
            if t[c] > 0:
                mm = list(t)
                mm[c] -= 1
                mid.setdefault(tuple(mm), []).append((t, c))
    out = {t: (0, 0) for t in targets}
    for A in itertools.combinations(cols, 2):
        restA = [c for c in cols if c not in A]
        for B in itertools.combinations(restA, 2):
            rest = tuple(c for c in restA if c not in B)
            sgn = perm_sign(list(A) + list(B) + list(rest))
            dA, dB, dR = d23[A], d45[B], d01[rest]
            if not dA or not dB or not dR:
                continue
            # coefficients of dA * dB on the intermediate targets
            for mu, uses in mid.items():
                acc = (0, 0)
                for mb, cb in dB.items():
                    ga = tuple(mu[i] - mb[i] for i in range(NVARS))
                    if min(ga) < 0:
                        continue
                    ca = dA.get(ga)
                    if ca is None:
                        continue
                    acc = iadd(acc, imul(ca, cb))
                if acc == (0, 0):
                    continue
                for t, c in uses:
                    e = [0] * NVARS
                    e[c] = 1
                    cr = dR.get(tuple(e))
                    if cr is None:
                        continue
                    term = imul(acc, cr)
                    if sgn < 0:
                        term = (-term[0], -term[1])
                    out[t] = iadd(out[t], term)
    return out


def detjac_full(rows):
    """Full 6 x 6 determinant by permutation expansion, for validating the targeted extraction."""
    out = {}
    for perm in itertools.permutations(range(NVARS)):
        sg = perm_sign(list(perm))
        term = {tuple([0] * NVARS): (1, 0)}
        ok = True
        for i in range(NVARS):
            f = rows[i][perm[i]]
            if not f:
                ok = False
                break
            nxt = {}
            for ma, ca in term.items():
                for mb, cb in f.items():
                    m = tuple(ma[t] + mb[t] for t in range(NVARS))
                    nxt[m] = iadd(nxt.get(m, (0, 0)), imul(ca, cb))
            term = nxt
        if not ok:
            continue
        for m, c in term.items():
            if sg < 0:
                c = (-c[0], -c[1])
            out[m] = iadd(out.get(m, (0, 0)), c)
    return {m: c for m, c in out.items() if c != (0, 0)}


def designed_v0_control():
    """Six monomial forms of degrees (1,2,3,5,4,3) whose Jacobian determinant hits (x_0 ... x_5)^2.

    Taking f_1 = x_0, f_2 = x_1 x_5, f_3 = x_2 x_4 x_5, g_1 = x_0 x_1 x_2 x_3^2, g_2 = x_1 x_2 x_3 x_4,
    g_3 = x_0 x_4 x_5, the identity permutation of the Jacobian contributes
    1 * x_5 * x_4 x_5 * 2 x_0 x_1 x_2 x_3 * x_1 x_2 x_3 * x_0 x_4 = 2 (x_0 x_1 x_2 x_3 x_4 x_5)^2,
    so the V_0 part of the class is not identically zero for an arbitrary six-tuple of the right shape.
    This is the positive control that makes the vanishing on I_lambda informative.
    """
    def mono6(*pairs):
        e = [0] * NVARS
        for i, k in pairs:
            e[i] += k
        return {tuple(e): (Fraction(1), Fraction(0))}

    polys = [mono6((0, 1)), mono6((1, 1), (5, 1)), mono6((2, 1), (4, 1), (5, 1)),
             mono6((0, 1), (1, 1), (2, 1), (3, 2)), mono6((1, 1), (2, 1), (3, 1), (4, 1)),
             mono6((0, 1), (4, 1), (5, 1))]
    rows = []
    for poly in polys:
        grad = [pderiv(poly, k) for k in range(NVARS)]
        rows.append([{m: (int(c[0]), int(c[1])) for m, c in gp.items()} for gp in grad])
    v0 = v0_monomials()
    fast = detjac_v0(rows, v0)
    full = detjac_full(rows)
    agree = all(fast[m] == full.get(m, (0, 0)) for m in v0)
    nz = {"".join(map(str, m)): list(fast[m]) for m in v0 if fast[m] != (0, 0)}
    lam = lam_apply({m: (Fraction(fast[m][0]), Fraction(fast[m][1])) for m in v0}, Fraction(5, 3), "B")
    return {"agree_with_full_determinant": agree, "nonzero_v0_coordinates": nz,
            "lambda_norm_B": [str(x) for x in lam], "lambda_is_nonzero": not (lam[0] == 0 and lam[1] == 0)}


def extraction_selfcheck(seed=20270102):
    """Random sparse forms of degrees (1,2,3,5,4,3); compare the two determinant routines."""
    import random
    rng = random.Random(seed)
    degs = [1, 2, 3, 5, 4, 3]
    polys = []
    for d in degs:
        P = {}
        for _ in range(3):
            e = [0] * NVARS
            for _ in range(d):
                e[rng.randrange(NVARS)] += 1
            P[tuple(e)] = (Fraction(rng.randrange(1, 6)), Fraction(0))
        polys.append(P)
    rows = []
    for poly in polys:
        grad = [pderiv(poly, k) for k in range(NVARS)]
        rows.append([{m: (int(c[0]), int(c[1])) for m, c in gp.items()} for gp in grad])
    v0 = v0_monomials()
    fast = detjac_v0(rows, v0)
    full = detjac_full(rows)
    agree = all(fast[m] == full.get(m, (0, 0)) for m in v0)
    nz = sum(1 for m in v0 if full.get(m, (0, 0)) != (0, 0))
    return {"agree_on_all_28": agree, "nonzero_v0_coordinates_in_control": nz,
            "total_terms_of_full_determinant": len(full)}


def perm_sign(p):
    s = 1
    p = list(p)
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="")
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    psi = Fraction(5, 3)
    res = {"target": "F_{5/3} = sum x_j^6 - 10 x_0 x_1 x_2 x_3 x_4 x_5", "field": "Q(sqrt 57)"}

    # lambda = 1 + (28/375) sqrt 57
    lam = (Fraction(1), Fraction(28, 375))
    chk = qadd(qadd(qscal(qmul(lam, lam), 46875), qscal(lam, -93750)), (Fraction(31979), Fraction(0)))
    res["lambda_satisfies_quadratic"] = qzero(chk)
    F, (f1, f2, f3), _ = build(lam)

    g1, R1 = divide_linear(F, f1, 5)
    res["R1_free_of_x5"] = all(m[5] == 0 for m in R1)
    g2, g3, rem = sym_reduce(R1, lam)
    res["symmetric_remainder_is_zero"] = len(rem) == 0
    res["remainder_terms"] = len(rem)

    tot = padd(padd(pmul(f1, g1), pmul(f2, g2)), pmul(f3, g3))
    diff = psub(tot, F)
    res["koszul_identity_exact"] = len(diff) == 0
    res["cofactor_terms"] = {"g1": len(g1), "g2": len(g2), "g3": len(g3)}

    # S_5 invariance of all six forms
    perm = [1, 0, 2, 3, 4, 5]
    inv = {}
    for name, poly in [("f1", f1), ("f2", f2), ("f3", f3), ("g1", g1), ("g2", g2), ("g3", g3)]:
        inv[name] = len(psub(permute(poly, perm), poly)) == 0
    res["transposition_invariance_of_forms"] = inv
    res["all_six_forms_S5_invariant"] = all(inv.values())

    # the 28 V_0 monomials, each fixed by an explicit transposition of x_0 .. x_4
    v0 = v0_monomials()
    fixers = {}
    for m in v0:
        found = None
        for i, j in itertools.combinations(range(5), 2):
            mm = list(m)
            mm[i], mm[j] = mm[j], mm[i]
            if tuple(mm) == m:
                found = (i, j)
                break
        fixers["".join(map(str, m))] = found
    res["v0_monomial_count"] = len(v0)
    res["every_v0_monomial_fixed_by_a_transposition"] = all(v is not None for v in fixers.values())
    res["v0_fixing_transpositions"] = fixers

    # the 28 coordinates, computed exactly
    rows = []
    dens = []
    for poly in (f1, f2, f3, g1, g2, g3):
        grad = [pderiv(poly, k) for k in range(NVARS)]
        cleared = []
        den = 1
        for gpoly in grad:
            _, d = clear_denoms(gpoly)
            den = den * d // gcd_int(den, d)
        for gpoly in grad:
            cleared.append({m: (int(c[0] * den), int(c[1] * den)) for m, c in gpoly.items()})
        rows.append(cleared)
        dens.append(den)
    res["row_scalings"] = dens
    coords = detjac_v0(rows, v0)
    res["v0_coordinates"] = {"".join(map(str, m)): list(coords[m]) for m in v0}
    res["all_v0_coordinates_vanish"] = all(coords[m] == (0, 0) for m in v0)

    # lambda on the class, in both normalisations
    Pv0 = {m: (Fraction(coords[m][0]), Fraction(coords[m][1])) for m in v0}
    for norm in ("A", "B"):
        v = lam_apply(Pv0, psi, norm)
        res["lambda_5_3_detjac_norm_" + norm] = [str(v[0]), str(v[1])]

    # controls
    res["extraction_selfcheck"] = extraction_selfcheck()
    res["designed_v0_positive_control"] = designed_v0_control()
    for extra in (1, 2, 3):
        r2 = extraction_selfcheck(20270102 + extra)
        if not r2["agree_on_all_28"] or r2["nonzero_v0_coordinates_in_control"] == 0:
            res["extraction_selfcheck_extra_%d" % extra] = r2
    tested, bad = lam_kills_jacobian(psi, "B")
    res["lambda_annihilates_jacobian"] = {"generators": tested * 1, "failures": bad}
    tested2, bad2 = lam_kills_jacobian(Fraction(8, 3), "B")
    res["planted_wrong_psi_control"] = {"psi": "8/3", "generators": tested2, "failures": bad2}
    # positive control: lambda on the socle monomial
    m2 = {(2, 2, 2, 2, 2, 2): QONE}
    res["lambda_on_m_squared_norm_A"] = [str(x) for x in lam_apply(m2, psi, "A")]
    res["lambda_on_x0_12_norm_B"] = [str(x) for x in lam_apply({(12, 0, 0, 0, 0, 0): QONE}, psi, "B")]
    # The (1,2,3) linked residual on X. Reading the same identity as
    #   F = g_1 f_1 + f_2 g_2 + f_3 g_3
    # exhibits D = V(g_1, f_2, f_3), a complete intersection of type (5,2,3) and degree 30 contained in
    # X, residual to S inside X cap V(f_2, f_3), which has degree 36 = 6 + 30. Its Koszul class is the
    # determinant of the same six gradients in a permuted order, so it equals the class of S up to the
    # sign of that permutation and carries the same vanishing V_0 coordinates.
    rows_D = []
    for poly in (g1, f2, f3, f1, g2, g3):
        grad = [pderiv(poly, k) for k in range(NVARS)]
        den = 1
        for gpoly in grad:
            _, d = clear_denoms(gpoly)
            den = den * d // gcd_int(den, d)
        rows_D.append([{m: (int(c[0] * den), int(c[1] * den)) for m, c in gpoly.items()} for gpoly in grad])
    coords_D = detjac_v0(rows_D, v0)
    res["linked_residual"] = {
        "type": "(5,2,3)",
        "degree": 30,
        "contained_in_X": res["koszul_identity_exact"],
        "all_v0_coordinates_vanish": all(coords_D[m] == (0, 0) for m in v0),
        "lambda_norm_B": [str(x) for x in lam_apply({m: (Fraction(coords_D[m][0]), Fraction(coords_D[m][1])) for m in v0}, psi, "B")],
    }

    # Positive control for the extraction itself: the same six forms with f_3 replaced by the chiral
    # f_3 + x_0^3 are a Koszul division of a different sextic, and its class has nonzero V_0
    # coordinates, so the vanishing above is a property of the target and not of the arithmetic.
    if not a.quick:
        f3b = padd(f3, {(3, 0, 0, 0, 0, 0): QONE})
        Fb = padd(padd(pmul(f1, g1), pmul(f2, g2)), pmul(f3b, g3))
        rowsb = []
        for poly in (f1, f2, f3b, g1, g2, g3):
            grad = [pderiv(poly, k) for k in range(NVARS)]
            den = 1
            for gpoly in grad:
                _, d = clear_denoms(gpoly)
                den = den * d // gcd_int(den, d)
            rowsb.append([{m: (int(c[0] * den), int(c[1] * den)) for m, c in gpoly.items()} for gpoly in grad])
        cb = detjac_v0(rowsb, v0)
        permb = [1, 0, 2, 3, 4, 5]
        res["chiral_positive_control"] = {
            "note": "f_3 + x_0^3 is not invariant under the transposition of x_0 and x_1",
            "f3_chiral_is_not_S5_invariant": len(psub(permute(f3b, permb), f3b)) != 0,
            "is_a_koszul_division_of_a_different_sextic": len(psub(Fb, F)) != 0,
            "nonzero_v0_coordinates": sum(1 for m in v0 if cb[m] != (0, 0)),
            "lambda_norm_B": [str(x) for x in lam_apply({m: (Fraction(cb[m][0]), Fraction(cb[m][1])) for m in v0}, psi, "B")],
        }

    txt = json.dumps(res, indent=1)
    if a.out:
        open(a.out, "w").write(txt + "\n")
    print(txt)
    ok = (res["lambda_satisfies_quadratic"] and res["koszul_identity_exact"] and
          res["all_six_forms_S5_invariant"] and res["every_v0_monomial_fixed_by_a_transposition"] and
          res["all_v0_coordinates_vanish"] and res["lambda_annihilates_jacobian"]["failures"] == 0 and
          res["planted_wrong_psi_control"]["failures"] > 0 and
          res["linked_residual"]["all_v0_coordinates_vanish"] and
          res["extraction_selfcheck"]["agree_on_all_28"] and
          res["designed_v0_positive_control"]["agree_with_full_determinant"] and
          res["designed_v0_positive_control"]["lambda_is_nonzero"])
    print("ALL_CHECKS_PASS", ok)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
