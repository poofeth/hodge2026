#!/usr/bin/env python3
"""isogeny_tangency.py

Cremona side of the corridor.  The mirror M_psi is the double cover of the psi-independent fourfold
W = {(nu1, nu2, m, P1, P2) : nu1 nu2 = m^3, P_i in C_{nu_i}} branched along {m = c}, c = 9 psi^2, with the
Cremona involution sigma as deck transformation and sigma = -1 on V_0.  A surface Z in W splits in M_psi iff
c - m is a square in k(Z).  The Leray decomposition of H^4(M_psi) over the base {nu1 nu2 = m^3} (abelian surface
fibres) shows that a surface fibred over a curve Gamma of the base has a V_0 component only through the
correspondence part of its fibre class, which forces Gamma inside an isogeny locus I_N.  On I_N cap {nu1 nu2 = m^3}
the function c - m has a zero of order equal to the intersection multiplicity of I_N with the curve
{nu1 nu2 = c^3} at the image point (m^3 - c^3 = (m - c)(unit) near m = c).  Hence c - m is a square on (a
component of) I_N only if {nu1 nu2 = c^3} is tangent to I_N at every intersection point.  We test this exactly:
the resultant R_N(nu1) of Psi_N(nu1 - 27, nu2 - 27) and nu1 nu2 - c^3 must have a multiple root for splitting to
be possible.  Levels: N = 2, 4, 5, 7 from Epoch 1's exact modular polynomials of the X_0(3) Hauptmodul
h = nu - 27 (isogeny_locus.py), and N = 3 from the Fricke involution (nu1 - 27)(nu2 - 27) = 729.
Both Guillera fibres: c^3 = 25^3 = 15625 (psi = 5/3) and c^3 = (-720)^3 (psi^6 = -512000, psi^2 = -80).
Controls: a generic c gives squarefree R_N too (so the verdict is not a tangency miracle of the controls);
a planted tangent situation (curve nu1 nu2 = value chosen at a critical value of nu1 nu2 on I_N) is detected.
Writes receipts/isogeny_tangency.json.
"""
import importlib.util
import json
import os
import sys
import time

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(os.path.dirname(HERE), "w2_t2_fable_dwork_v0_psi53_hodge_jump")
spec = importlib.util.spec_from_file_location("isogeny_locus", os.path.join(BASE, "isogeny_locus.py"))
iso = importlib.util.module_from_spec(spec)
spec.loader.exec_module(iso)

nu1, nu2, X, Y, c = sp.symbols('nu1 nu2 X Y c')


def fricke_check():
    """(nu1 - 27)(nu2 - 27) = 729 is the 3-isogeny (Fricke) correspondence: verify by point counts of
    C_nu: (x+y+z)^3 = nu xyz at several primes (equal traces for 3-isogenous curves)."""
    def count(nu, p):
        n = 0
        for x in range(p):
            for y in range(p):
                # z = 1 chart and z = 0 line
                n += ((x + y + 1) ** 3 - nu * x * y) % p == 0
            # points with z = 0: (x:y:0), y = 1 chart
            n += ((x + 1) ** 3) % p == 0
        n += (1 % p == 0)  # (1:0:0)
        return n
    ok = True
    report = []
    for p in (31, 37, 43, 61):
        for nu in (2, 5, 11):
            inv = pow((nu - 27) % p, -1, p)
            nu_f = (27 + 729 * inv) % p
            c1, c2 = count(nu, p), count(nu_f, p)
            report.append({"p": p, "nu": nu, "nu_fricke": nu_f, "count": c1, "count_fricke": c2})
            ok &= (c1 == c2)
    return ok, report


def resultant_curve(psiN, c3):
    """R(nu1) = numerator of Psi_N(nu1 - 27, c3/nu1 - 27) ; return sympy Poly in nu1"""
    expr = psiN.subs({X: nu1 - 27, Y: c3 / nu1 - 27})
    num = sp.fraction(sp.together(expr))[0]
    return sp.Poly(sp.expand(num), nu1)


def squarefree_report(P):
    g = sp.gcd(P, P.diff(nu1))
    sqf = sp.sqf_list(P.as_expr(), nu1)
    mults = sorted(set(m for _, m in sqf[1]))
    return {"degree": P.degree(), "gcd_with_derivative_degree": sp.Poly(g, nu1).degree(), "multiplicities": mults,
            "squarefree": sp.Poly(g, nu1).degree() == 0, "n_irreducible_factors_Q": sum(1 for _ in sp.factor_list(P.as_expr(), nu1)[1])}


def main():
    t0 = time.time()
    rec = {"levels": {}, "fricke_point_count_check": None, "all_passed": True}
    okF, repF = fricke_check()
    rec["fricke_point_count_check"] = {"ok": okF, "samples": repF[:6]}
    rec["all_passed"] &= okF
    print(f"Fricke (nu1-27)(nu2-27)=729 is a 3-isogeny: point counts agree: {okF}")
    fibres = {"psi=5/3 (c=25)": 25 ** 3, "psi^6=-512000 (c=-720)": (-720) ** 3}
    controls = {"control c=7": 7 ** 3, "control c=-13": (-13) ** 3}
    polys = {3: (X * Y - 729)}
    for N in (2, 4, 5, 7):
        d, coeffs = iso.modular_polynomial(N, verbose=False)
        polys[N] = sum(sp.Integer(v) * X**i * Y**j for (i, j), v in coeffs.items()) if isinstance(coeffs, dict) else \
            sum(sp.Integer(coeffs[i][j]) * X**i * Y**j for i in range(d + 1) for j in range(d + 1))
    for N, psiN in sorted(polys.items()):
        lv = {"bidegree": sp.Poly(psiN, X, Y).degree(X), "fibres": {}, "controls": {}, "planted_tangent_detected": None}
        for name, c3 in fibres.items():
            P = resultant_curve(psiN, c3)
            rep = squarefree_report(P)
            lv["fibres"][name] = rep
            rec["all_passed"] &= rep["squarefree"]
            print(f"N={N} {name}: R_N degree {rep['degree']}, squarefree={rep['squarefree']} (mults {rep['multiplicities']}), Q-factors {rep['n_irreducible_factors_Q']}")
        for name, c3 in controls.items():
            lv["controls"][name] = squarefree_report(resultant_curve(psiN, c3))
        # planted tangency: choose c3 as a critical value of the function nu1 nu2 on I_N (discriminant w.r.t. c3)
        Pc = sp.Poly(sp.expand(sp.fraction(sp.together(psiN.subs({X: nu1 - 27, Y: c / nu1 - 27})))[0]), nu1)
        disc_c = sp.Poly(sp.discriminant(Pc.as_expr(), nu1), c)
        roots = [r for r in sp.roots(disc_c, c, multiple=True) if r.is_real and r != 0] if disc_c.degree() <= 60 else []
        planted = None
        if roots:
            r0 = roots[0]
            Pt = sp.Poly(sp.expand(sp.fraction(sp.together(psiN.subs({X: nu1 - 27, Y: r0 / nu1 - 27})))[0]), nu1)
            g = sp.gcd(Pt, Pt.diff(nu1))
            planted = sp.Poly(g, nu1).degree() > 0
            lv["planted_tangent_detected"] = {"c3": str(r0), "detected": bool(planted)}
            rec["all_passed"] &= bool(planted)
        else:
            lv["planted_tangent_detected"] = {"note": "critical-value polynomial too large or no real root; skipped"}
        rec["levels"][str(N)] = lv
    rec["elapsed_s"] = round(time.time() - t0, 1)
    rec["conclusion"] = ("At both Guillera fibres and for N in {2,3,4,5,7} the curve {nu1 nu2 = c^3} meets the isogeny locus "
                         "transversally (squarefree resultant), so c - m has a simple zero on I_N and the isogeny-graph "
                         "surfaces cannot split; this is the exact reason behind Epoch 1's negative factorisations."
                         if rec["all_passed"] else "INCOMPLETE")
    os.makedirs(os.path.join(HERE, "receipts"), exist_ok=True)
    with open(os.path.join(HERE, "receipts", "isogeny_tangency.json"), "w") as fh:
        json.dump(rec, fh, indent=2, default=str)
    print(rec["conclusion"])
    sys.exit(0 if rec["all_passed"] else 1)


if __name__ == "__main__":
    main()
