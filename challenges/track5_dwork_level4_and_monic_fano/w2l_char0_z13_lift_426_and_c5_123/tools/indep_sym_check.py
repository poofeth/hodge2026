#!/usr/bin/env python3
"""Independent symbolic check of the (1,2,3) witness on X_{5/3}, in the ring of symmetric functions.

Claim to test: with e_i the elementary symmetric polynomials in x_0, ..., x_4,

    F = sum_{j<5} x_j^6 + x_5^6 - 10 x_5 x_0 x_1 x_2 x_3 x_4

lies in the ideal ( 3 e_1 - 5 x_5, e_2 - e_1^2, e_3 - lambda e_1^3 ) exactly when
3 lambda^2 - 6 lambda + 2 + (3/5)^6 = 0.

Reduction modulo the first generator substitutes x_5 = (3/5) e_1 and leaves a symmetric polynomial.
Because the invariant ring is a direct summand of the polynomial ring in characteristic zero, a
symmetric polynomial lies in the big ideal exactly when it lies in the ideal of the invariant ring,
so the test is the substitution e_2 -> e_1^2, e_3 -> lambda e_1^3, after which e_1, e_4, e_5 are
algebraically independent and the result must vanish identically.
"""
import sys
try:
    import sympy as sp
except ImportError:
    print("sympy not available, check skipped")
    sys.exit(0)

e1, e4, e5, lam = sp.symbols("e1 e4 e5 lam")
E = {1: e1, 2: e1**2, 3: lam * e1**3, 4: e4, 5: e5, 6: 0}

# Newton's identities in five variables
p = {0: sp.Integer(5)}
for k in range(1, 7):
    s = sp.Integer(0)
    for i in range(1, min(k, 5) + 1):
        s += (-1) ** (i - 1) * E[i] * p[k - i]
    if k <= 5:
        s = sum((-1) ** (i - 1) * E[i] * p[k - i] for i in range(1, k)) + (-1) ** (k - 1) * k * E[k]
    p[k] = sp.expand(s)

x5 = sp.Rational(3, 5) * e1
G = sp.expand(p[6] + x5**6 - 10 * x5 * e5)
G = sp.expand(G)
print("reduced form, collected in e_4 and e_5:")
poly = sp.Poly(G, e4, e5)
for mono, coef in zip(poly.monoms(), poly.coeffs()):
    print("   e4^%d e5^%d :  %s" % (mono[0], mono[1], sp.factor(sp.simplify(coef))))

# the coefficient of e_1^6 must vanish, every other coefficient must vanish identically
cond = sp.simplify(poly.coeff_monomial(1))
print("\ncondition from the e_4^0 e_5^0 part:", sp.factor(cond))
others = [sp.simplify(c) for m, c in zip(poly.monoms(), poly.coeffs()) if m != (0, 0)]
print("all other coefficients vanish identically:", all(c == 0 for c in others), others)

quad = sp.simplify(cond / e1**6) if cond != 0 else sp.Integer(0)
quad = sp.simplify(sp.expand(quad))
print("the condition divided by e_1^6:", sp.factor(quad))
roots = sp.solve(sp.Eq(quad, 0), lam)
print("roots:", [sp.simplify(sp.radsimp(r)) for r in roots])
num = sp.Poly(sp.together(quad * 15625).as_numer_denom()[0], lam)
print("integral quadratic:", num.all_coeffs())
disc = sp.discriminant(num.as_expr(), lam)
print("discriminant:", disc, sp.factorint(int(disc)))
ok = all(c == 0 for c in others) and len(roots) == 2
print("\nindependent symbolic check:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
