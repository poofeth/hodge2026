#!/usr/bin/env python3
"""Independent symbolic cross-check for task2_p.

Everything here duplicates, in sympy over Q and Q(zeta_5), facts that the C++
engine computes over finite fields.  The script is skippable: when sympy is not
installed it writes {"skipped": true} and exits 0.

  python3 tools/t2p_exact.py --json data/t2p_exact.json
"""
import argparse, json, sys

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default=None)
    args = ap.parse_args()
    out = {"tool": "t2p_exact", "skipped": False, "checks": {}}
    try:
        import sympy
    except Exception as e:                                   # sympy absent
        out["skipped"] = True
        out["reason"] = "sympy not importable: %s" % e
        emit(out, args.json)
        return 0
    from sympy import (symbols, Poly, QQ, GF, groebner, expand, simplify, Rational,
                       factorint, discriminant, prod, Matrix, factor_list, Integer)

    ok = {}

    # ---- 1. the integral Fourier form, checked over Q(zeta_5) ----------------
    z = symbols("z")
    u0, u1, u2, u3, u4, x5 = symbols("u0 u1 u2 u3 u4 x5")
    us = [u0, u1, u2, u3, u4]
    cyc = Poly(z**4 + z**3 + z**2 + z + 1, z)
    xs = [sum(z**((j*k) % 5) * us[k] for k in range(5)) / 5 for j in range(5)]
    lhs = 3125 * (sum(x**6 for x in xs) + x5**6 - 10 * x5 * prod(xs))
    from sympy import factorial
    def multinom(a):
        t = factorial(sum(a))
        for v in a:
            t /= factorial(v)
        return t
    mono = 0
    for a0 in range(7):
        for a1 in range(7 - a0):
            for a2 in range(7 - a0 - a1):
                for a3 in range(7 - a0 - a1 - a2):
                    a4 = 6 - a0 - a1 - a2 - a3
                    if a4 < 0:
                        continue
                    if (a1 + 2*a2 + 3*a3 + 4*a4) % 5:
                        continue
                    mono += multinom([a0, a1, a2, a3, a4]) * u0**a0*u1**a1*u2**a2*u3**a3*u4**a4
    C = Matrix(5, 5, lambda i, j: us[(j - i) % 5])
    rhs = 3125 * x5**6 + mono - 10 * x5 * C.det()
    diff = Poly(sympy.expand(lhs - rhs), z).rem(cyc)
    ok["fourier_integral_form"] = bool(diff.as_expr() == 0)

    # ---- 2. E1, E2, E3 over Q and the unit Groebner basis --------------------
    B1, B2, X = symbols("B1 B2 X")
    f = 3125*X**6 - 10*X + 1
    b = X**2 + B1*X + B2
    q, r = sympy.div(Poly(f, X), Poly(b, X))
    E1 = r.as_expr().coeff(X, 1)
    E2 = r.as_expr().coeff(X, 0)
    qm = Poly(q.as_expr(), X).rem(Poly(b, X)).as_expr()
    g1 = sympy.expand(qm).coeff(X, 1)
    g0 = sympy.expand(qm).coeff(X, 0)
    E3 = sympy.expand(50*g0 - 30*g1)
    ok["E3_matches_prior_wave"] = bool(sympy.expand(
        E3 - (156250*B1**4 + 375000*B1**3 - 937500*B1**2*B2 - 562500*B1*B2 + 468750*B2**2)) == 0)
    G = groebner([E1, E2, E3], B1, B2, order="lex")
    ok["gb_over_Q_is_unit"] = bool(list(G.exprs) == [Integer(1)])
    out["checks_detail"] = {"E3": str(sympy.expand(E3))}

    # ---- 3. modular Groebner bases at the three open characteristics ---------
    mod_gb = {}
    for p in (11, 3109, 8854169):
        Gp = groebner([Poly(E1, B1, B2, modulus=p), Poly(E2, B1, B2, modulus=p),
                       Poly(E3, B1, B2, modulus=p)], B1, B2, order="lex", modulus=p)
        mod_gb[str(p)] = [str(e) for e in Gp.exprs]
    out["modular_gb"] = mod_gb
    # the C++ engine reports B1 = -1936, 2 resp.  Check the unique point per p.
    want = {"11": (2, 6), "3109": (1173, 2114), "8854169": (3132206, 8052184)}
    agree = True
    for p, (wb1, wb2) in want.items():
        pp = int(p)
        v1 = sympy.Poly(E1, B1, B2, modulus=pp).eval({B1: wb1, B2: wb2})
        v2 = sympy.Poly(E2, B1, B2, modulus=pp).eval({B1: wb1, B2: wb2})
        v3 = sympy.Poly(E3, B1, B2, modulus=pp).eval({B1: wb1, B2: wb2})
        if not (int(v1) % pp == 0 and int(v2) % pp == 0 and int(v3) % pp == 0):
            agree = False
    ok["pinned_b_satisfies_E123_mod_p"] = agree

    # ---- 4. the cubic 25 (c-1)^3 = 151 --------------------------------------
    n, c = symbols("n c")
    expr = Rational(704, 5)*n**6 + 60*n**4*(-c*n**2) + 60*n**2*(c*n**2)**2 + 20*(-c*n**2)**3
    cubic = sympy.expand(sympy.simplify(expr / n**6))
    ok["cubic_is_25_c_minus_1_cubed_eq_151"] = bool(
        sympy.expand(-5*cubic - 4*(25*(c - 1)**3 - 151)) == 0)
    out["checks_detail"]["cubic"] = str(cubic)

    # ---- 5. the integer obstruction product ---------------------------------
    r_ = symbols("r")
    g = r_**6 - 10*r_ + 5
    ok["eisenstein_at_5"] = bool(sympy.Poly(g, r_).is_irreducible)
    disc = sympy.discriminant(g, r_)
    ok["discriminant"] = (int(disc) == 2979200000 and
                          factorint(2979200000) == {2: 10, 5: 5, 7: 2, 19: 1})
    # prod_{i<j} Phi(r_i,r_j) through resultants only, no algebraic number arithmetic.
    y_, z_ = symbols("y_ z_")
    H = 5*y_*z_*(y_ + z_) - 3*(y_ + z_)**2 + 36*y_*z_ - 9*(y_ + z_)
    inner = sympy.resultant(sympy.Poly(g.subs(r_, z_), z_), sympy.Poly(H, z_), z_)
    R = sympy.resultant(sympy.Poly(g.subs(r_, y_), y_), sympy.Poly(sympy.expand(inner), y_), y_)
    diag = sympy.expand(H.subs(z_, y_))
    Dg = sympy.resultant(sympy.Poly(g.subs(r_, y_), y_), sympy.Poly(diag, y_), y_)
    target = 1980318148954606039040000
    # R = prod_{i,j} H(r_i,r_j) = (prod_{i<j} Phi)^2 * prod_i H(r_i,r_i)
    ok["pair_product"] = (int(Dg) != 0 and int(R) % int(Dg) == 0
                          and int(R) // int(Dg) == target**2)
    out["pair_product_squared"] = str(int(R) // int(Dg)) if int(Dg) != 0 else None
    out["pair_product_factorisation"] = {str(k): v for k, v in factorint(target).items()}

    # ---- 6. smoothness locus -------------------------------------------------
    ok["smooth_locus"] = (10**6 - 6**6 == 953344 and factorint(953344) == {2: 10, 7: 2, 19: 1})

    out["checks"] = {k: bool(v) for k, v in ok.items()}
    out["all_pass"] = all(bool(v) for v in ok.values())
    emit(out, args.json)
    return 0 if out["all_pass"] else 1


def emit(out, path):
    txt = json.dumps(out, indent=1, sort_keys=True)
    print(txt)
    if path:
        with open(path, "w") as fp:
            fp.write(txt + "\n")


if __name__ == "__main__":
    sys.exit(main())
