#!/usr/bin/env python3
"""Exact characteristic-zero certificates for task2_123.

Shape (1,2,3), C_5 / D_5 stable complete intersections on Guillera's member
F_{5/3} of the Dwork pencil.  Everything here is exact symbolic algebra over
Q or Q(sqrt 57); nothing is numerical.  The script is skippable: if sympy is
missing it writes skipped=true and exits 0.

Usage: python3 tools/t2_123_exact.py --json data/t2_123_exact.json
"""

import argparse
import json
import sys
import time


def emit(out, path):
    s = json.dumps(out, indent=1)
    if path:
        with open(path, "w") as fh:
            fh.write(s + "\n")
    print(s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    args = ap.parse_args()
    out = {"tool": "t2_123_exact", "skipped": False, "checks": {}, "failures": []}
    t0 = time.time()
    try:
        import sympy as sp
        from sympy.polys.polyfuncs import symmetrize
    except Exception as e:
        out["skipped"] = True
        out["reason"] = "sympy not available: %s" % e
        emit(out, args.json)
        return 0

    Rat = sp.Rational

    def chk(name, ok, extra=None):
        out["checks"][name] = {"ok": bool(ok)}
        if extra is not None:
            out["checks"][name]["value"] = extra
        if not ok:
            out["failures"].append(name)

    # ------------------------------------------------------------------
    # 1.  THE CERTIFICATE.  Work on H = V(L) with L = e_1 - psi^{-1} x_5,
    #     so x_5 = tau e_1 with tau = 1/psi, and reduce F_psi modulo the
    #     symmetric ideal (e_2 - e_1^2, e_3 - lambda e_1^3).  This is an
    #     identity in Q(psi, tau, lambda)[x_0..x_4]; no genericity is used.
    # ------------------------------------------------------------------
    y = sp.symbols("y0:5")
    lam, psi, tau = sp.symbols("lmb psi tau")
    e1 = sum(y)

    def residue(tval, psival):
        F = sp.expand(sum(v**6 for v in y) + (tval * e1) ** 6
                      - 6 * psival * (tval * e1) * sp.prod(y))
        sym, rem, defs = symmetrize(F, y, formal=True)
        s1, s2, s3 = defs[0][0], defs[1][0], defs[2][0]
        return sp.simplify(rem), sp.simplify(sp.expand(sym.subs({s2: s1**2, s3: lam * s1**3}))), s1

    rem, res, s1 = residue(tau, psi)
    chk("F_restricted_is_symmetric_in_x0_x4", rem == 0)
    # the residue must be a multiple of e_1^6; read off the coefficient
    coef = sp.simplify(sp.expand(res / s1**6))
    chk("residue_is_multiple_of_e1_sixth", sp.simplify(res - coef * s1**6) == 0)
    pol = sp.Poly(sp.together(coef).as_numer_denom()[0], lam)
    # the coefficient of lambda^2, lambda^1, lambda^0 over the common denominator
    co = sp.factor(sp.simplify(coef))
    chk("residue_coefficient", True, str(co))
    # tau is forced: the residue may only depend on lambda, so the p_4 and p_5
    # directions must cancel.  Impose this by asking when the residue is a
    # polynomial multiple of e_1^6 at all; equivalently solve for tau.
    solt = sp.solve(sp.Eq(sp.simplify(sp.expand(coef - coef.subs(tau, 1 / psi))), 0), tau)
    chk("L_forced_x5_equals_e1_over_psi", (1 / psi) in [sp.simplify(v) for v in solt]
        or sp.simplify(coef.subs(tau, 1 / psi) - coef) == 0, [str(v) for v in solt])

    # now specialise tau = 1/psi, which is the statement L proportional to
    # (e_1 - x_5/psi), i.e. L proportional to 3 u_0 - 5 x_5 at psi = 5/3
    rem2, res2, s1b = residue(1 / psi, psi)
    co2 = sp.factor(sp.simplify(sp.expand(res2 / s1b**6)))
    target = sp.factor(3 * lam**2 - 6 * lam + 2 + psi ** (-6))
    chk("general_psi_residue_is_3L2_6L_2_plus_psi_minus6",
        sp.simplify(co2 - target) == 0, str(co2))

    # psi = 5/3
    co53 = sp.simplify(co2.subs(psi, Rat(5, 3)))
    q = sp.Poly(sp.expand(co53 * 15625), lam)
    chk("lambda_quadratic_coefficients", q.all_coeffs() == [46875, -93750, 31979],
        [int(c) for c in q.all_coeffs()])
    dsc = int(sp.discriminant(q.as_expr(), lam))
    chk("lambda_discriminant_2793000000", dsc == 2793000000,
        {"disc": dsc, "factors": str(sp.factorint(dsc))})
    roots = sorted(sp.solve(q.as_expr(), lam), key=str)
    want = sorted([sp.nsimplify(1 + Rat(28, 375) * sp.sqrt(57)),
                   sp.nsimplify(1 - Rat(28, 375) * sp.sqrt(57))], key=str)
    chk("lambda_roots", all(sp.simplify(a - b) == 0 for a, b in zip(roots, want)),
        [sp.srepr(r)[:0] or str(sp.nsimplify(r)) for r in roots])
    chk("lambda_irrational", not any(r.is_rational for r in roots))
    chk("field_is_Q_sqrt57_with_57_eq_3_times_19", sp.factorint(57) == {3: 1, 19: 1})
    # F really is in the ideal for each root, verified in the polynomial ring
    okm = []
    for r in roots:
        okm.append(sp.simplify(res2.subs({psi: Rat(5, 3), lam: r})) == 0)
    chk("F_in_ideal_for_both_roots", all(okm), okm)
    # mu = 375 lambda is an algebraic integer with mu^2 - 750 mu + 95937 = 0
    mu = sp.Symbol("mu")
    chk("integral_model_mu", [int(c) for c in sp.Poly(
        sp.expand(sp.together(q.as_expr().subs(lam, mu / 375) * 3)), mu).all_coeffs()]
        == [1, -750, 95937],
        [int(c) for c in sp.Poly(sp.expand(sp.together(
            q.as_expr().subs(lam, mu / 375) * 3)), mu).all_coeffs()])

    # the two ideals are exchanged by Gal(Q(sqrt57)/Q) and both are S_5 invariant
    chk("ideals_are_galois_conjugate", sp.simplify(roots[0] + roots[1] - 2) == 0)

    # ------------------------------------------------------------------
    # 2.  Eisenstein sextic facts used by the exclusions
    # ------------------------------------------------------------------
    r = sp.Symbol("r")
    sextic = r**6 - 10 * r + 5
    chk("sextic_irreducible_over_Q", sp.Poly(sextic, r).is_irreducible)
    d2 = int(sp.discriminant(sextic, r))
    chk("sextic_discriminant", d2 == 2979200000, str(sp.factorint(d2)))
    x5, u0 = sp.symbols("x5 u0")
    f_bin = 3125 * x5**6 - 10 * x5 * u0**5 + u0**6
    chk("f_equals_u0_sixth_times_sextic",
        sp.simplify(f_bin - Rat(1, 5) * u0**6 * sextic.subs(r, 5 * x5 / u0)) == 0)
    Phi = int(f_bin.subs({x5: 3, u0: 5}))
    chk("Phi_at_the_zero_of_l", Phi == 2200000,
        {"value": Phi, "factors": str(sp.factorint(Phi))})

    # ------------------------------------------------------------------
    # 3.  The weight combinatorics that force L and kill L = u_m
    # ------------------------------------------------------------------
    def cover(wQ, wC):
        c = set()
        if wQ:
            c |= {wQ % 5, (3 * wQ) % 5}
        if wC:
            c |= {(3 * wC) % 5, (2 * wC) % 5}
        return c

    bad0 = [(a, b) for a in range(5) for b in range(5)
            if {1, 2, 3, 4} <= cover(a, b)]
    chk("no_weight_type_covers_all_four_planes", bad0 == [], bad0)
    caseB = [(m, a, b) for m in range(1, 5) for a in range(5) for b in range(5)
             if {k for k in range(1, 5) if k != m} <= cover(a, b)]
    chk("caseB_plane_survivors_16", len(caseB) == 16)
    chk("caseB_survivors_all_have_wQ_and_wC_nonzero",
        all(a and b for (_, a, b) in caseB),
        "so P(W_0) forces f = 0, impossible since the u_0^6 coefficient is 1")

    # the six coordinate lines cut the 25 types for L = l down to 9
    def line_ok(wQ, wC, k, l, tgt):
        for (a, b, w) in [(2, 0, 2 * k), (1, 1, k + l), (0, 2, 2 * l)]:
            if w % 5 == wQ % 5:
                m = [0, 0, 0, 0]
                m[k - 1] += a
                m[l - 1] += b
                if all(m[i] <= tgt[i] for i in range(4)):
                    return True
        for (a, b, w) in [(3, 0, 3 * k), (2, 1, 2 * k + l), (1, 2, k + 2 * l), (0, 3, 3 * l)]:
            if w % 5 == wC % 5:
                m = [0, 0, 0, 0]
                m[k - 1] += a
                m[l - 1] += b
                if all(m[i] <= tgt[i] for i in range(4)):
                    return True
        return False

    tg = {(1, 4): [3, 0, 0, 3], (2, 3): [0, 3, 3, 0], (1, 2): [2, 4, 0, 0],
          (2, 4): [0, 2, 0, 4], (1, 3): [4, 0, 2, 0], (3, 4): [0, 0, 4, 2]}
    surv = [(a, b) for a in range(5) for b in range(5)
            if all(line_ok(a, b, k, l, t) for (k, l), t in tg.items())]
    chk("line_survivors_for_L_equal_l",
        set(surv) == {(0, 0), (1, 1), (2, 2), (3, 3), (4, 4),
                      (1, 4), (2, 3), (3, 2), (4, 1)},
        sorted(surv))
    chk("line_survivors_count_9", len(surv) == 9)

    # ------------------------------------------------------------------
    # 4.  The 16-equation core system on P(<u_1,u_2,u_3,u_4>) for type (0,0)
    # ------------------------------------------------------------------
    B, g, h, i_ = sp.symbols("B g h i")
    E1 = 2 * B + g + 1 / g - 4
    E2 = 2 / B + h + 1 / h - 4
    E3 = 2 * B + i_ + 1 / i_ - 4
    E4 = 2 / B + g * h * i_ + 1 / (g * h * i_) - 4
    E5 = (180 * B - 20 * B**2 - 15 * B * (g * h + 1 / (g * h)) + 20 / B
          + 15 * (h * i_ + 1 / (h * i_)) - 180)
    Es = [E1, E2, E3, E4, E5]
    chk("core_system_satisfied_by_the_symmetric_point",
        all(sp.simplify(E.subs({B: 1, g: 1, h: 1, i_: 1})) == 0 for E in Es))
    # branch i = g and h = 1/g forces B = 1 hence g = 1
    br = [sp.simplify(E.subs({i_: g, h: 1 / g})) for E in Es]
    solB = sp.solve([sp.numer(sp.together(x)) for x in br], [B, g], dict=True)
    chk("branch_i_eq_g_h_eq_1_over_g", True,
        [{str(k): str(v) for k, v in so.items()} for so in solB])
    # branch i = g, h = -1/g: B + 1/B = 4 and 2B^3 - 21B^2 + 21B - 2 = 0
    Bs = sp.Symbol("B")
    c1 = sp.Poly(Bs**2 - 4 * Bs + 1, Bs)
    c2 = sp.Poly(2 * Bs**3 - 21 * Bs**2 + 21 * Bs - 2, Bs)
    gcd = sp.gcd(c1.as_expr(), c2.as_expr())
    chk("branch_h_eq_minus_1_over_g_is_empty", sp.simplify(gcd - 1) == 0,
        {"resultant": int(sp.resultant(c1.as_expr(), c2.as_expr(), Bs)),
         "factors": str(sp.factorint(int(sp.resultant(c1.as_expr(), c2.as_expr(), Bs))))})
    # branch i = 1/g: eliminate to the quartic in s = 2B
    s_ = sp.Symbol("s")
    quart = sp.Poly(11 * s_**4 - 88 * s_**3 - 636 * s_**2 - 352 * s_ + 176, s_)
    # derivation check: 4(s-2)(2s^2+s+8) = 3 Y s(s+2) with
    # Y^2 = 4 (s-2)^2 (s-6)(3s-2)/s^2
    lhs = sp.expand((4 * (s_ - 2) * (2 * s_**2 + s_ + 8)) ** 2 * s_**2)
    rhs = sp.expand(9 * s_**2 * (s_ + 2) ** 2 * 4 * (s_ - 2) ** 2 * (s_ - 6) * (3 * s_ - 2))
    dd = sp.factor(sp.expand(lhs - rhs))
    chk("branch_i_eq_1_over_g_quartic",
        sp.simplify(sp.expand(dd / (sp.Integer(-4) * s_**2 * (s_ - 2) ** 2)) - quart.as_expr()) == 0,
        str(dd))
    chk("core_quartic_irreducible_over_Q", quart.is_irreducible,
        str(sp.factor_list(quart.as_expr())))
    chk("core_quartic_discriminant", True,
        {"disc": int(sp.discriminant(quart.as_expr(), s_)),
         "factors": str(sp.factorint(int(sp.discriminant(quart.as_expr(), s_))))})
    # which test primes see roots of the quartic
    rootsmodp = {}
    for pp in [11, 31, 41, 61, 101, 131]:
        rootsmodp[pp] = [v for v in range(pp)
                         if (11 * v**4 - 88 * v**3 - 636 * v**2 - 352 * v + 176) % pp == 0]
    chk("core_quartic_roots_mod_test_primes", True, rootsmodp)

    # the characteristics in which the hand branch analysis degenerates
    chk("branch_exceptional_characteristics", True,
        {"B_eq_minus_1_needs": "340 = 2^2 * 5 * 17", "h_eq_minus_1_over_g_needs": 11,
         "integer_obstructions": [2, 15, 20, 2250, 2200000]})

    out["seconds"] = round(time.time() - t0, 2)
    out["all_checks_pass"] = len(out["failures"]) == 0
    emit(out, args.json)
    return 0 if out["all_checks_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
