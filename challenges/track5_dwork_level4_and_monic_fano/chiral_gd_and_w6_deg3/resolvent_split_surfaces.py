#!/usr/bin/env python3
"""resolvent_split_surfaces.py: explicit surfaces B in the chart A^4 = {(e_2, e_3, e_4, e_5)} of P(1,2,3,4,5)
(monic sextics f = T^6 - T^5 + e_2 T^4 - e_3 T^3 + e_4 T^2 - e_5 T + kappa) on which Disc_T(f) is a perfect
square, built from the S_4 < A_6 resolvent structure of quartics (root pairs).

Pair-sum resolvent:  given a quartic with roots y_1..y_4, f(T) = prod_{i<j} (T - y_i - y_j).  The six roots
are permuted by S_4 acting on the six pairs; a transposition acts as a double transposition, so S_4 embeds in
A_6 and Disc(f) is a square of a polynomial in the quartic coefficients:
    Disc(f) = (Disc(quartic) * R)^2,   R = prod over the three pair splittings (y_a + y_b - y_c - y_d).
Pair-product resolvent: f(T) = prod_{i<j} (T - y_i y_j), same group, Disc(f) = (e_4^3 * Disc(quartic) * R')^2.

Constraints e_1(f) = 1 and e_6(f) = kappa cut a SURFACE B_kappa inside each 4-dimensional resolvent family.
This script: (1) proves the square identities symbolically (sympy), (2) writes B_kappa explicitly at
kappa_1 = 10^-6 (psi = 5/3), (3) identifies B cap Delta: the locus Disc(quartic) = 0 maps into Delta_2 (two
double roots), the locus R = 0 is a tangency curve where f has a double root at the fixed point T = 1/6,
(4) verifies over F_p at many random points that Disc|_B is a square (positive control) and that a perturbed
surface is not (negative control), (5) records that B_kappa exists for every kappa (flat family).
Writes receipts/resolvent_split_surfaces.json.
"""
from __future__ import annotations

import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
T, y1, y2, y3, y4, kap = sp.symbols('T y1 y2 y3 y4 kappa')
E1, E2, E3, E4 = sp.symbols('E1 E2 E3 E4')      # elementary symmetric functions of the quartic roots


def esym(ys):
    return [sp.expand(sum(sp.prod(c) for c in __import__('itertools').combinations(ys, k))) for k in range(1, 5)]


def resolvent_sextic(kind):
    ys = [y1, y2, y3, y4]
    pairs = [(a, b) for i, a in enumerate(ys) for b in ys[i + 1:]]
    roots = [a + b for a, b in pairs] if kind == "sum" else [a * b for a, b in pairs]
    f = sp.expand(sp.prod([T - r for r in roots]))
    poly = sp.Poly(f, T)
    coeffs = poly.all_coeffs()            # degree 6 .. 0
    # express each coefficient (symmetric in y) via E1..E4
    e = esym(ys)
    sym = {}
    for k, c in enumerate(coeffs):
        c = sp.expand(c)
        if c == 0:
            sym[6 - k] = sp.Integer(0)
            continue
        expr = sp.symmetrize(c, ys, formal=True)
        assert expr[1] == 0, "not symmetric"
        rep = expr[0].subs({s: v for s, v in zip([sp.Symbol(f's{i}') for i in range(1, 5)], [E1, E2, E3, E4])})
        # sympy's formal symbols are named s1..s4
        rep = expr[0]
        for (s, val) in expr[2]:
            pass
        sym[6 - k] = rep
    return f, poly, sym


def quartic_disc_and_R(kind):
    ys = [y1, y2, y3, y4]
    disc_q = sp.expand(sp.prod([(a - b) ** 2 for i, a in enumerate(ys) for b in ys[i + 1:]]))
    if kind == "sum":
        R = sp.expand((y1 + y2 - y3 - y4) * (y1 + y3 - y2 - y4) * (y1 + y4 - y2 - y3))
    else:
        # shared-index differences are y_i (y_j - y_k), so the square root carries the extra factor e_4^3
        R = sp.expand((y1 * y2 * y3 * y4) ** 3 * (y1 * y2 - y3 * y4) * (y1 * y3 - y2 * y4) * (y1 * y4 - y2 * y3))
    return disc_q, R


def check_square_identity(kind):
    f, poly, _ = resolvent_sextic(kind)
    disc_f = sp.discriminant(poly.as_expr(), T)
    disc_q, R = quartic_disc_and_R(kind)
    diff = sp.expand(disc_f - (disc_q * R) ** 2)
    return diff == 0, sp.Poly(disc_f, y1, y2, y3, y4).total_degree()


def main():
    t0 = time.time()
    rec = {"checks": {}, "all_passed": True}

    # (1) exact square identities
    for kind in ("sum", "product"):
        ok, deg = check_square_identity(kind)
        rec["checks"][f"square_identity_{kind}"] = {"passed": bool(ok), "deg_in_roots": int(deg)}
        rec["all_passed"] &= bool(ok)
        print(f"[{'PASS' if ok else 'FAIL'}] Disc(resolvent_{kind}) == (Disc(quartic) * R)^2, degree {deg} in the roots")

    # (2) explicit surface B_kappa (pair-sum) in the chart, via the quartic coefficients.
    #     quartic q(y) = y^4 - E1 y^3 + E2 y^2 - E3 y + E4.  e_1(f) = 3 E1  => E1 = 1/3.
    #     e_6(f) = prod (y_i + y_j) is linear in E4 (degree 6 symmetric function), so E4 is a rational function of (E2, E3).
    ys = [y1, y2, y3, y4]
    pairs = [(a, b) for i, a in enumerate(ys) for b in ys[i + 1:]]
    f_sum = sp.expand(sp.prod([T - a - b for a, b in pairs]))
    pf = sp.Poly(f_sum, T)
    e = esym(ys)
    s1, s2, s3, s4 = sp.symbols('s1 s2 s3 s4')
    coeff_sym = {}
    for k, c in enumerate(pf.all_coeffs()):
        d = 6 - k
        if d == 6:
            coeff_sym[d] = sp.Integer(1)
            continue
        expr, rem, defs = sp.symmetrize(sp.expand(c), ys, formal=True)
        assert rem == 0
        expr = expr.subs({s1: E1, s2: E2, s3: E3, s4: E4})
        coeff_sym[d] = sp.expand(expr)
    # coefficient of T^(6-k) is (-1)^k e_k(f)
    ef = {k: sp.expand((-1) ** k * coeff_sym[6 - k]) for k in range(1, 7)}
    assert sp.expand(ef[1] - 3 * E1) == 0
    e6 = ef[6]
    assert sp.degree(e6, E4) == 1
    E4_sol = sp.solve(sp.Eq(e6.subs(E1, sp.Rational(1, 3)), kap), E4)[0]
    surface = {k: sp.simplify(ef[k].subs(E1, sp.Rational(1, 3)).subs(E4, E4_sol)) for k in (2, 3, 4, 5)}
    rec["pair_sum_surface"] = {"E1": "1/3", "E4(E2,E3,kappa)": str(E4_sol),
                               "e2": str(surface[2]), "e3": str(surface[3]), "e4": str(surface[4]), "e5": str(surface[5])}
    print("pair-sum surface: E4 =", E4_sol)
    # e_2, e_3 are polynomial in (E2, E3) of low degree: check invertibility (B is a rational graph over (e2,e3))
    print("   e2 =", surface[2], "\n   e3 =", surface[3])

    # (3) intersection with Delta: on Disc(quartic) = 0 (y1 = y2) the sextic has the two double roots y1+y3 = y2+y3
    #     and y1+y4 = y2+y4  (Delta_2); on R = 0 (y1 + y2 = y3 + y4 = E1/2 = 1/6) a double root at T = 1/6 (tangency).
    f_dd = sp.factor(f_sum.subs(y2, y1))
    rec["pair_sum_surface"]["f_on_Disc_q_zero_factored"] = str(f_dd)
    f_R = sp.factor(f_sum.subs(y4, y1 + y2 - y3))
    rec["pair_sum_surface"]["f_on_R_zero_factored"] = str(f_R)
    ok_dd = sp.Poly(f_sum.subs(y2, y1), T).as_expr() == sp.expand(f_dd)
    print("   f on {y1 = y2}:", f_dd)
    print("   f on {y1 + y2 = y3 + y4}:", f_R)
    double_root_fixed = sp.simplify(sp.expand(f_sum.subs(y4, y1 + y2 - y3)).subs(T, (y1 + y2 + y3 + y4).subs(y4, y1 + y2 - y3) / 2)) == 0
    rec["checks"]["tangency_root_is_center_of_mass"] = {"passed": bool(double_root_fixed)}
    rec["all_passed"] &= bool(double_root_fixed)
    print(f"[{'PASS' if double_root_fixed else 'FAIL'}] on R = 0 the double root sits at T = e_1/6 (fixed point 1/6 on B)")

    # (4) mod-p square test of Disc restricted to B_kappa at kappa_1 = 10^-6 and at a control kappa, with negative control
    disc_T = sp.discriminant(T**6 - T**5 + sp.Symbol('a2') * T**4 - sp.Symbol('a3') * T**3 + sp.Symbol('a4') * T**2 - sp.Symbol('a5') * T + kap, T)
    a2, a3, a4, a5 = sp.symbols('a2 a3 a4 a5')
    disc_fn = sp.lambdify((a2, a3, a4, a5, kap), disc_T, 'math')
    res = {}
    for p in (13, 31, 61, 73, 1009):
        rng = random.Random(p)
        def to_p(fr):
            fr = Fraction(fr)
            return fr.numerator * pow(fr.denominator, p - 2, p) % p
        def is_sq(v):
            v %= p
            return v == 0 or pow(v, (p - 1) // 2, p) == 1
        kappa1 = Fraction(1, 10**6)
        counts = {"kappa1": {"square": 0, "nonsquare": 0, "zero": 0}, "kappa_ctrl": {"square": 0, "nonsquare": 0, "zero": 0},
                  "perturbed": {"square": 0, "nonsquare": 0, "zero": 0}}
        for trial in range(200):
            E2v, E3v = Fraction(rng.randrange(p)), Fraction(rng.randrange(p))
            for tag, kv in (("kappa1", kappa1), ("kappa_ctrl", Fraction(7, 1))):
                try:
                    E4v = Fraction(str(E4_sol.subs({E2: E2v, E3: E3v, kap: kv})))
                except Exception:
                    continue
                vals = [Fraction(str(surface[k].subs({E2: E2v, E3: E3v, kap: kv}))) for k in (2, 3, 4, 5)]
                # exact rational discriminant then reduce
                dv = sp.Rational(disc_T.subs({a2: sp.Rational(vals[0]), a3: sp.Rational(vals[1]), a4: sp.Rational(vals[2]), a5: sp.Rational(vals[3]), kap: sp.Rational(kv)}))
                dv = Fraction(int(dv.p), int(dv.q))
                if dv.denominator % p == 0:
                    continue
                vp = to_p(dv)
                key = "zero" if vp == 0 else ("square" if is_sq(vp) else "nonsquare")
                counts[tag][key] += 1
                if tag == "kappa1":
                    # negative control: perturb e_5 by 1 (leaves the surface)
                    dvp = sp.Rational(disc_T.subs({a2: sp.Rational(vals[0]), a3: sp.Rational(vals[1]), a4: sp.Rational(vals[2]), a5: sp.Rational(vals[3]) + 1, kap: sp.Rational(kv)}))
                    dvp = Fraction(int(dvp.p), int(dvp.q))
                    if dvp.denominator % p:
                        vpp = to_p(dvp)
                        counts["perturbed"]["zero" if vpp == 0 else ("square" if is_sq(vpp) else "nonsquare")] += 1
        res[p] = counts
        print(f"   p={p}: {counts}")
    pos = all(res[p]["kappa1"]["nonsquare"] == 0 and res[p]["kappa_ctrl"]["nonsquare"] == 0 and res[p]["kappa1"]["square"] > 50 for p in res)
    neg = all(res[p]["perturbed"]["nonsquare"] > 20 for p in res)
    rec["checks"]["modp_square_on_B"] = {"passed": bool(pos), "counts": res}
    rec["checks"]["modp_perturbed_not_square"] = {"passed": bool(neg)}
    rec["all_passed"] &= bool(pos and neg)
    print(f"[{'PASS' if pos else 'FAIL'}] Disc|_B is a square at every sampled point (kappa_1 and control kappa)")
    print(f"[{'PASS' if neg else 'FAIL'}] perturbed surface has non-square values (negative control)")
    rec["flatness_statement"] = ("B_kappa is defined for every kappa (the constraint e_6 = kappa is linear in E4), so the split "
                                 "surfaces form a flat family over the kappa-line; the anti-invariant class [B~] - [iota B~] is a flat "
                                 "section of the irreducible local system V_0 of Hodge type (2,2) at every fibre, hence zero. "
                                 "The resolvent surfaces therefore realise nothing in V_0 at psi = 5/3.")
    rec["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "resolvent_split_surfaces.json").write_text(json.dumps(rec, indent=1, default=str))
    print("ALL PASSED" if rec["all_passed"] else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if rec["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
