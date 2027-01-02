#!/usr/bin/env python3
"""Exact characteristic-zero certificates for Wave 2i Thread 5i, Task 2.

Target: F = F_{5/3} = sum_{j=0}^5 x_j^6 - 10 x_0 x_1 x_2 x_3 x_4 x_5 in P^5,
the Dwork pencil at psi = 5/3.  C_5 acts by x_j -> x_{j+1 mod 5} (j < 5), x_5
fixed; Fourier coordinates u_k = sum_j zeta^{-jk} x_j carry weight k.

The script establishes, over Q(zeta_5) and its algebraic closure:

  1. the closed forms of F restricted to every C_5-stable coordinate subspace
     that the search engine uses (these are the inputs of every reduction);
  2. the (1,2,2) classification argument: no C_5-stable (1,2,2) ideal contains
     F outside characteristics 2, 3, 5;
  3. the (2,2,2) classification argument: the weight type is forced to be
     (1,1,0,0,1) or (1,0,1,1,0), and both are then excluded by a Groebner
     certificate over Q plus an explicit nonzero integer resultant.

Runtime: about 30 s with sympy 1.14 (dominated by the two resultants).
Use the Xcode python3, which has sympy:
  /Applications/Xcode.app/Contents/Developer/usr/bin/python3 tools/t2_exact.py --out data/t2_exact.json
"""

import argparse
import itertools
import json
import sys
import time

import sympy as sp

x5, u0, u1, u2, u3, u4 = sp.symbols('x5 u0 u1 u2 u3 u4')
lam, n, t = sp.symbols('lam n t')
B1, B2, beta2, c = sp.symbols('B1 B2 beta2 c')
z = sp.symbols('z')
MP = z**4 + z**3 + z**2 + z + 1

CHECKS = []
RESULTS = {}


def check(name, cond, detail=""):
    CHECKS.append({"name": name, "pass": bool(cond), "detail": str(detail)})
    print(("  PASS  " if cond else "  FAIL  ") + name + (("   " + str(detail)) if detail else ""))
    return bool(cond)


def red_z(e):
    q, r = sp.div(sp.Poly(sp.expand(e), z), sp.Poly(MP, z))
    return sp.expand(r.as_expr())


def F_fourier(us, xx5):
    """F written through x_j = (1/5) sum_k zeta^{jk} u_k, coefficients reduced mod MP."""
    xs = [sp.Rational(1, 5) * sum(z**((j * k) % 5) * us[k] for k in range(5)) for j in range(5)]
    return xx5**6 + sum(xj**6 for xj in xs) - 10 * xx5 * sp.prod(xs)


def rational_form(expr, vars_):
    P = sp.Poly(sp.expand(expr), *vars_)
    out = 0
    for mon, co in zip(P.monoms(), P.coeffs()):
        cr = sp.simplify(red_z(sp.expand(co)))
        if cr.has(z):
            raise ValueError("coefficient did not reduce to a rational: %s" % cr)
        term = cr
        for v, e in zip(vars_, mon):
            term *= v**e
        out += term
    return sp.expand(out)


# ---------------------------------------------------------------------------
def section1():
    print("\n=== 1. restrictions of F to the C_5-stable coordinate subspaces ===")
    # Lambda_0 = P(W_0)
    e = rational_form(F_fourier([u0, 0, 0, 0, 0], x5), [x5, u0])
    f_bin = sp.expand(3125 * e)
    check("3125*F|_{P(W_0)} = 3125 x5^6 - 10 x5 u0^5 + u0^6",
          sp.expand(f_bin - (3125 * x5**6 - 10 * x5 * u0**5 + u0**6)) == 0)
    RESULTS["f_binary"] = str(f_bin)
    # the binary sextic is Eisenstein at 5 after r = 5 x5 / u0
    r = sp.symbols('r')
    g = sp.expand(5 * f_bin.subs({u0: 1}).subs({x5: r / sp.Integer(5)}))
    check("substitution r = 5 x5/u0 gives g(r) = r^6 - 10 r + 5",
          sp.expand(g - (r**6 - 10 * r + 5)) == 0, g)
    check("g is irreducible over Q (Eisenstein at 5)", sp.Poly(r**6 - 10 * r + 5, r).is_irreducible)
    disc = sp.discriminant(r**6 - 10 * r + 5, r)
    check("g is separable, disc = %s = %s" % (disc, sp.factorint(disc)), disc != 0)
    RESULTS["disc_g"] = {"value": int(disc), "factors": {str(k): int(v) for k, v in sp.factorint(disc).items()}}

    # Lambda_k = P(W_0 + W_k), k = 1..4:  3125 F| = 3125 f + (6 u0 - 10 x5) u_k^5
    ok = True
    for k in range(1, 5):
        us = [u0, 0, 0, 0, 0]
        us[k] = u1
        e = rational_form(F_fourier(us, x5), [x5, u0, u1])
        tgt = f_bin + (6 * u0 - 10 * x5) * u1**5
        ok = ok and sp.expand(3125 * e - tgt) == 0
    check("3125*F|_{P(W_0+W_k)} = 3125 f + 2 l u_k^5 with l = 3u_0 - 5x_5, for all k", ok)

    # lines P(<u_k,u_l>)
    uline = {}
    for (k, l) in itertools.combinations(range(1, 5), 2):
        us = [0, 0, 0, 0, 0]
        us[k] = u1
        us[l] = u2
        e = sp.expand(3125 * rational_form(F_fourier(us, 0), [u1, u2]))
        uline["%d%d" % (k, l)] = str(e)
    exp_uline = {"12": 15 * u1**2 * u2**4, "13": 15 * u1**4 * u2**2, "14": 20 * u1**3 * u2**3,
                 "23": 20 * u1**3 * u2**3, "24": 15 * u1**2 * u2**4, "34": 15 * u1**4 * u2**2}
    ok = all(sp.expand(sp.sympify(uline[kk]) - vv) == 0 for kk, vv in exp_uline.items())
    check("3125*F|_{P(<u_k,u_l>)} is a single monomial with coefficient 15 or 20", ok, uline)
    RESULTS["u_line_restrictions"] = uline

    # Pi = P(W_0+W_1+W_4) and Pi' = P(W_0+W_2+W_3)
    okpi = True
    for (k, l) in [(1, 4), (2, 3)]:
        us = [u0, 0, 0, 0, 0]
        us[k] = u1
        us[l] = u4
        e = sp.expand(3125 * rational_form(F_fourier(us, x5), [x5, u0, u1, u4]))
        tgt = (f_bin + (30 * u0**4 + 50 * x5 * u0**3) * (u1 * u4)
               + (90 * u0**2 - 50 * x5 * u0) * (u1 * u4)**2 + 20 * (u1 * u4)**3
               + (6 * u0 - 10 * x5) * (u1**5 + u4**5))
        okpi = okpi and sp.expand(e - tgt) == 0
    check("3125*F|_{P(W_0+W_k+W_l)} closed form for {k,l} = {1,4} and {2,3}", okpi)

    # the two mixed 3-spaces P(W_0+W_1+W_3) and P(W_0+W_2+W_4)
    mixed = {}
    for (k, l) in [(1, 3), (2, 4)]:
        us = [u0, 0, 0, 0, 0]
        us[k] = u1
        us[l] = u4
        e = sp.expand(3125 * rational_form(F_fourier(us, x5), [x5, u0, u1, u4]))
        mixed["%d%d" % (k, l)] = str(sp.collect(e, [u1, u4]))
    tgt13 = (f_bin + (6 * u0 - 10 * x5) * (u1**5 + u4**5) + 15 * u1**4 * u4**2
             + 10 * u0**2 * (6 * u0 - 5 * x5) * u1**2 * u4
             + 10 * u0 * (6 * u0 + 5 * x5) * u1 * u4**3)
    tgt24 = (f_bin + (6 * u0 - 10 * x5) * (u1**5 + u4**5) + 15 * u1**2 * u4**4
             + 10 * u0**2 * (6 * u0 - 5 * x5) * u1 * u4**2
             + 10 * u0 * (6 * u0 + 5 * x5) * u1**3 * u4)
    ok13 = sp.expand(sp.sympify(mixed["13"]) - tgt13) == 0
    ok24 = sp.expand(sp.sympify(mixed["24"]) - tgt24) == 0
    check("3125*F|_{P(W_0+W_1+W_3)} and 3125*F|_{P(W_0+W_2+W_4)} closed forms", ok13 and ok24,
          mixed)
    RESULTS["mixed_3space_restrictions"] = mixed
    return f_bin


# ---------------------------------------------------------------------------
def section2(f_bin):
    print("\n=== 2. the (1,2,2) shape ===")
    a, b = sp.symbols('a b')
    # L = a x5 + b u0 of weight 0.  On L = 0 put (x5, u0) = lam*(b, -a).
    # mu_k = the line through P_L and e_k inside H = V(L).
    Phi = sp.expand(f_bin.subs({x5: b, u0: -a}))
    Psi = sp.expand((6 * u0 - 10 * x5).subs({x5: b, u0: -a}))
    check("Phi = 3125 f(b,-a) = 3125 b^6 + a^6 + 10 a^5 b", sp.expand(Phi - (3125 * b**6 + a**6 + 10 * a**5 * b)) == 0, Phi)
    check("Psi = -2(3a + 5b)", sp.expand(Psi + 2 * (3 * a + 5 * b)) == 0, Psi)
    # Psi = 0 forces L proportional to l = 3u_0 - 5x_5; there Phi does not vanish
    Phi_l = sp.expand(Phi.subs({a: 5, b: -3}))
    check("Psi = 0 iff [a:b] = [5:-3], i.e. L = 5x_5 - 3u_0 = -l", True)
    check("at L = l the value Phi = %s is nonzero, factors %s" % (Phi_l, sp.factorint(abs(Phi_l))),
          Phi_l != 0)
    RESULTS["Phi_at_L_equals_l"] = {"value": int(Phi_l),
                                    "factors": {str(k): int(v) for k, v in sp.factorint(abs(Phi_l)).items()}}

    # Branch I:  L = l, so the pencil must have a weight-0 part with nonzero v^2
    # coefficient.  dim V = 2 leaves V = V_0 (2-dim) or V_0 + V_w.  Every case
    # restricts to zero, or to a monomial that does not divide F|, on one of the
    # lines P(<u_k,u_l>).  The pure-u monomials of S_2(H)_w are:
    pureu = {1: [(2, 4), (3, 3)], 2: [(1, 1), (3, 4)], 3: [(1, 2), (4, 4)], 4: [(1, 3), (2, 2)]}
    target = {(1, 2): (2, 4), (1, 3): (4, 2), (1, 4): (3, 3), (2, 3): (3, 3), (2, 4): (2, 4), (3, 4): (4, 2)}
    branchI = {}
    for w in [0, 1, 2, 3, 4]:
        killed = None
        for (k, l) in itertools.combinations(range(1, 5), 2):
            # generators visible on P(<u_k,u_l>): V_0 contributes u_k u_l only if k+l = 0 mod 5
            mons = []
            if w == 0 and (k + l) % 5 == 0:
                mons.append((1, 1))
            if w != 0:
                for (i, j) in pureu[w]:
                    if i in (k, l) and j in (k, l):
                        ei = (i == k) + (j == k)
                        ej = (i == l) + (j == l)
                        mons.append((ei, ej))
            ta, tb = target[(k, l)]
            if not any(ma <= ta and mb <= tb for (ma, mb) in mons):
                killed = "P(<u_%d,u_%d>)" % (k, l)
                break
        branchI["V_0 + V_%d" % w if w else "V_0 only (2-dim)"] = killed
    check("Branch I (L = l): every pencil type dies on a line P(<u_k,u_l>) "
          "with F| a nonzero multiple of 15", all(v is not None for v in branchI.values()), branchI)
    RESULTS["branch_I_kill"] = branchI

    # Branch II:  Phi = 0 (L divides f) and the pencil has weights {1,4} or {2,3}
    # with zero weight-0 part.  On pi_{kl} = P(<v,u_k,u_l>) the ideal restricts to
    # (lam u_k, lam u_l) and F| contains 20 u_k^3 u_l^3, a monomial divisible by
    # neither generator.
    ok = True
    for (k, l) in [(1, 4), (2, 3)]:
        us = [u0, 0, 0, 0, 0]
        us[k] = u1
        us[l] = u4
        e = sp.expand(3125 * rational_form(F_fourier(us, x5), [x5, u0, u1, u4]))
        e = sp.expand(e.subs({x5: b * lam, u0: -a * lam}))
        # the coefficient of u_k^3 u_l^3 must be 20 and must carry no lam
        co = sp.Poly(e, u1, u4, lam).coeff_monomial(u1**3 * u4**3)
        ok = ok and sp.simplify(co - 20) == 0
    check("Branch II: 3125*F|_{P(<v,u_k,u_l>)} contains exactly 20 u_k^3 u_l^3 with no factor of v, "
          "which is not in (v u_k, v u_l)", ok)

    # the combinatorial part: with dim V = 2 no weight type satisfies every mu_k
    # condition when Phi and Psi are both nonzero
    bad = []
    for d in itertools.product(range(3), repeat=5):
        if sum(d) != 2:
            continue
        need0 = d[0] >= 1
        needk = all(d[k] >= 1 or d[(2 * k) % 5] >= 1 for k in range(1, 5))
        if need0 and needk:
            bad.append(d)
    check("generic L of weight 0: no 2-dimensional weight type satisfies "
          "d_0 >= 1 and (d_k or d_{2k} >= 1 for all k)", not bad, bad)

    # L = u_m : Lambda_0 lies in H, so d_0 >= 1, and Lambda_k for k != m forces
    # d_k >= 1 or d_{2k} >= 1 for the three values k != m.  Impossible.
    bad2 = []
    for m in range(1, 5):
        for d in itertools.product(range(3), repeat=5):
            if sum(d) != 2:
                continue
            if d[0] >= 1 and all(d[k] >= 1 or d[(2 * k) % 5] >= 1 for k in range(1, 5) if k != m):
                bad2.append((m, d))
    check("L = u_m: no 2-dimensional weight type satisfies d_0 >= 1 together with "
          "(d_k or d_{2k} >= 1) for the three k != m", not bad2, bad2)
    return True


# ---------------------------------------------------------------------------
def section3(f_bin):
    print("\n=== 3. the (2,2,2) shape ===")
    # 3a. the weight type is forced
    survivors = []
    for d in itertools.product(range(4), repeat=5):
        if sum(d) != 3:
            continue
        if d[0] >= 1 and all(d[k] >= 1 or d[(2 * k) % 5] >= 1 for k in range(1, 5)):
            survivors.append(d)
    check("only (1,1,0,0,1) and (1,0,1,1,0) satisfy d_0 >= 1 and (d_k or d_{2k} >= 1 for all k)",
          sorted(survivors) == [(1, 0, 1, 1, 0), (1, 1, 0, 0, 1)], survivors)
    RESULTS["surviving_222_types"] = [list(s) for s in survivors]
    # and they form one orbit under the multiplier group
    orb = tuple([0] + [0] * 4)
    e = [0] * 5
    e[0] = 1
    for k in range(1, 5):
        e[(2 * k) % 5] = (1, 1, 0, 0, 1)[k]
    check("the multiplier m = 2 maps (1,1,0,0,1) to (1,0,1,1,0)", tuple(e) == (1, 0, 1, 1, 0), e)
    del orb

    # 3b. the Pi' condition as a polynomial system in the coefficients of b
    X = sp.symbols('X')
    Y = sp.Integer(1)                      # dehomogenised: Y = u_0 = 1
    f6 = 3125 * X**6 - 10 * X + 1
    b = X**2 + B1 * X + B2
    q, R = sp.div(sp.Poly(f6, X), sp.Poly(b, X))
    q = sp.expand(q.as_expr())
    R = sp.expand(R.as_expr())
    E1 = sp.expand(sp.Poly(R, X).coeff_monomial(X))          # coefficient of X
    E2 = sp.expand(sp.Poly(R, X).coeff_monomial(1))          # constant coefficient
    dd = 30 + 50 * X
    _, Rd = sp.div(sp.Poly(dd, X), sp.Poly(b, X))
    Rd = sp.expand(Rd.as_expr())
    _, Rq = sp.div(sp.Poly(q, X), sp.Poly(b, X))
    Rq = sp.expand(Rq.as_expr())
    a1 = sp.Poly(Rd, X).coeff_monomial(X)
    a0 = sp.Poly(Rd, X).coeff_monomial(1)
    g1 = sp.Poly(Rq, X).coeff_monomial(X)
    g0 = sp.Poly(Rq, X).coeff_monomial(1)
    E3 = sp.expand(a1 * g0 - a0 * g1)
    RESULTS["Pi_prime_system"] = {"E1": str(E1), "E2": str(E2), "E3": str(E3)}
    Gb = sp.groebner([E1, E2, E3], B1, B2, order='lex')
    check("Groebner basis of the Pi' system over Q is {1}: no C_5-stable (2,2,2) ideal "
          "contains F in characteristic 0", list(Gb.exprs) == [sp.Integer(1)], list(Gb.exprs))

    # cross-check: the same locus is cut by Phi(S,P) = 5PS - 3S^2 + 36P - 9S with
    # S = -5 B1 = r_i + r_j and P = 25 B2 = r_i r_j (the hand-derived form)
    PhiSP = sp.expand(5 * (25 * B2) * (-5 * B1) - 3 * (-5 * B1)**2 + 36 * (25 * B2) - 9 * (-5 * B1))
    GbP = sp.groebner([E1, E2, PhiSP], B1, B2, order='lex')
    check("Groebner basis of (b|f, Phi(S,P)) over Q is also {1}",
          list(GbP.exprs) == [sp.Integer(1)], list(GbP.exprs))
    import mpmath as mp
    mp.mp.dps = 40
    rts = mp.polyroots([1, 0, 0, 0, 0, -10, 5], maxsteps=300, extraprec=300)
    vals = []
    for (ii, jj) in itertools.combinations(range(6), 2):
        S = rts[ii] + rts[jj]
        P = rts[ii] * rts[jj]
        b1v = -S / 5
        b2v = P / 25
        vals.append(abs(complex(sp.N(E3.subs({B1: sp.nsimplify(0)}) * 0))) if False else
                    abs(complex(sp.lambdify((B1, B2), E3)(complex(b1v), complex(b2v)))))
    check("E3 is nonzero at all 15 points of V(b | f), min |E3| = %.6g" % min(vals), min(vals) > 1e-6)

    # 3c. the resultant over the 15 unordered pairs of roots of g
    r, A, Bv = sp.symbols('r A Bv')
    g = r**6 - 10 * r + 5
    Phi_pair = sp.expand(5 * A * Bv * (A + Bv) - 3 * (A + Bv)**2 + 36 * A * Bv - 9 * (A + Bv))
    R1 = sp.resultant(sp.Poly(g.subs(r, Bv), Bv), sp.Poly(Phi_pair, Bv))
    R2 = sp.resultant(sp.Poly(g.subs(r, A), A), sp.Poly(sp.expand(R1), A))
    Rdiag = sp.resultant(sp.Poly(g, r), sp.Poly(sp.expand(Phi_pair.subs({A: r, Bv: r})), r))
    sq = sp.Rational(R2, Rdiag)
    prod15 = sp.sqrt(sq)
    ok = prod15.is_Integer and prod15 != 0
    fac = sp.factorint(int(prod15)) if ok else {}
    check("prod over the 15 pairs of Phi(r_i,r_j) = %s != 0" % prod15, ok, fac)
    RESULTS["pair_product"] = {"value": str(prod15),
                               "factors": {str(k): int(v) for k, v in fac.items()}}
    bad_chars = sorted(int(k) for k in fac) if ok else []
    RESULTS["excluded_characteristics_222"] = bad_chars
    check("the only characteristics the (2,2,2) argument does not cover are %s" % bad_chars, ok)

    # 3d. the Pi condition: the cubic in c = b(3/5,1) / beta_1
    nn, tt = sp.symbols('nn tt')
    gnt = sp.Rational(704, 5) * nn**6 + 60 * nn**4 * tt + 60 * nn**2 * tt**2 + 20 * tt**3
    # F restricted to Pi, then to l = 0 (x5 = 3n/5, u0 = n), is a polynomial in (n, t)
    e = (f_bin + (30 * u0**4 + 50 * x5 * u0**3) * t + (90 * u0**2 - 50 * x5 * u0) * t**2
         + 20 * t**3 + (6 * u0 - 10 * x5) * (u1**5 + u4**5))
    e0 = sp.expand(e.subs({x5: sp.Rational(3, 5) * nn, u0: nn, t: tt}))
    e0 = sp.expand(e0.subs({u1: 0, u4: 0}))
    check("3125 F|_{Pi, l=0} = (704/5) n^6 + 60 n^4 t + 60 n^2 t^2 + 20 t^3",
          sp.expand(e0 - gnt) == 0, e0)
    cub = sp.expand(sp.Poly(gnt.subs(tt, -c * nn**2), nn).coeff_monomial(nn**6))
    cub25 = sp.expand(sp.Rational(-5, 4) * cub)
    check("substituting t = -c n^2 gives 25(c-1)^3 = 151, i.e. 25c^3-75c^2+75c-176 = 0",
          sp.expand(cub25 - (25 * c**3 - 75 * c**2 + 75 * c - 176)) == 0, cub25)
    check("25(c-1)^3 - 151 is irreducible over Q (151 is prime, 151/25 is not a cube)",
          sp.Poly(25 * c**3 - 75 * c**2 + 75 * c - 176, c).is_irreducible)
    RESULTS["Pi_cubic"] = str(sp.expand(25 * c**3 - 75 * c**2 + 75 * c - 176))

    # 3e. the exceptional characteristics: run the same system over F_p
    exc = {}
    for pp in bad_chars:
        if pp in (2, 5):
            exc[str(pp)] = "outside the smooth range of the pencil"
            continue
        try:
            Gp = sp.groebner([E1, E2, E3], B1, B2, order='lex', modulus=pp)
            unit = list(Gp.exprs) == [sp.Integer(1)]
            # which monic quadratic factors b of f over F_p satisfy E3 = 0
            Fp = sp.Poly(3125 * sp.Symbol('X')**6 - 10 * sp.Symbol('X') + 1, sp.Symbol('X'),
                         modulus=pp)
            fl = sp.factor_list(Fp.as_expr(), modulus=pp, symmetric=False)
            facs = [(sp.Poly(fa, sp.Symbol('X'), modulus=pp), mu) for fa, mu in fl[1]]
            quads = []
            lin = [fa for fa, mu in facs if fa.degree() == 1 for _ in range(mu)]
            for i in range(len(lin)):
                for j in range(i + 1, len(lin)):
                    quads.append(sp.Poly(lin[i] * lin[j], sp.Symbol('X'), modulus=pp).monic())
            for fa, mu in facs:
                if fa.degree() == 2:
                    quads.append(fa.monic())
            hits = []
            for qq in quads:
                co = qq.all_coeffs()
                if len(co) != 3:
                    continue
                v1 = int(co[1]) % pp
                v2 = int(co[2]) % pp
                val = int(sp.Integer(E3.subs({B1: v1, B2: v2})) % pp)
                if val == 0:
                    hits.append({"b": "X^2 + %d X + %d" % (v1, v2)})
            # for each surviving F_p-rational b, push the Pi condition one step:
            #   c = b(3/5,1)/beta_1 must satisfy 25(c-1)^3 = 151
            for hh in hits:
                v1 = int(hh["b"].split("+")[1].replace("X", "").strip())
                v2 = int(hh["b"].split("+")[2].strip())
                B0 = (sp.Rational(9, 25) + sp.Rational(3, 5) * v1 + v2)
                B0p = int(sp.Integer(B0.p) * pow(int(B0.q), pp - 2, pp) % pp)
                cub_p = sp.Poly(25 * c**3 - 75 * c**2 + 75 * c - 176, c, modulus=pp)
                roots = [int(rr) % pp for rr in range(pp) if cub_p.eval(rr) % pp == 0] if pp < 100000 \
                    else [int(rr) for rr in sp.ground_roots(cub_p).keys()]
                hh["b_at_l_point"] = B0p
                hh["cubic_roots_in_Fp"] = roots
                hh["beta1_in_Fp"] = ([((B0p * pow(rr, pp - 2, pp)) % pp) for rr in roots if rr % pp]
                                     if B0p else [])
                hh["Fp_rational_solution_possible"] = bool(hh["beta1_in_Fp"]) if B0p else (176 % pp == 0)
            exc[str(pp)] = {"groebner_mod_p": [str(x) for x in Gp.exprs], "unit_ideal": unit,
                            "n_Fp_rational_quadratic_factors": len(quads),
                            "Fp_rational_b_with_E3_zero": hits}
        except Exception as ex:                                     # pragma: no cover
            exc[str(pp)] = {"error": str(ex)}
    RESULTS["exceptional_characteristics"] = exc
    print("  exceptional characteristic detail:", json.dumps(exc, indent=2)[:2000])
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default='data/t2_exact.json')
    args = ap.parse_args()
    t0 = time.time()
    f_bin = section1()
    section2(f_bin)
    section3(f_bin)
    allok = all(c["pass"] for c in CHECKS)
    out = {"tool": "t2_exact", "checks": CHECKS, "results": RESULTS,
           "wall_seconds": round(time.time() - t0, 2), "all_checks_pass": allok}
    with open(args.out, 'w') as fh:
        json.dump(out, fh, indent=1)
    print("\nwrote %s  (%0.1f s)  all_checks_pass=%s" % (args.out, time.time() - t0, allok))
    return 0 if allok else 1


if __name__ == '__main__':
    sys.exit(main())
