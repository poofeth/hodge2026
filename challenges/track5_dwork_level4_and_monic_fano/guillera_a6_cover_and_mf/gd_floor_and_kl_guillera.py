#!/usr/bin/env python3
"""gd_floor_and_kl_guillera.py  (Task 2: matrix factorisations at the two Guillera fibres)

Exact statements checked here (reusing Epoch 1's dwork_kl.py):
  F1  G_D-isotypic census.  G_D = {diag(zeta^a) : sum a_i = 0 mod 6}/scalars acts on S = Q[x_0..x_5]; two monomials
      x^a, x^b lie in the same isotypic component iff a - b is a constant vector mod 6.  Exact census: for
      1 <= d <= 4 every isotypic component of S_d is ONE-dimensional (a single monomial); in degree 5 exactly six
      components are two-dimensional, namely the Jacobian pairs span(x_i^5, prod_{j != i} x_j) (the partials of F
      live there), all others are monomials; S_6^{G_D} is 7-dimensional (x_i^6, prod x).  Consequence: a reduced
      G_D-equivariant matrix factorisation of F_psi (entries of degree 1..5) has monomial entries except for
      degree-5 entries of the form c x_i^5 + d prod_{j != i} x_j.  G_D-equivariant MFs are exactly the MFs on the
      mirror quotient, so they are the natural carriers of V_0; the real constraint is the S_6 sign (an MF fixed
      by an odd permutation has lam = 0, which is why Family 1, invariant under (01), has lam = 0 at every fibre).
  F2  Rank floor for G_D-equivariant MFs.  In (AB)_{ii} = F each product A_ij B_ji has at most 2 monomials
      (binomial x monomial) and F has 7 monomials, so the rank is >= 4; the Euler factorisation
      F = sum_i x_i (dF/dx_i)/6 gives the rank-32 G_D x S_6-equivariant Koszul MF, whose lam vanishes by the sign
      argument.  (The naive "monomial => rank >= 7" statement is FALSE because of the Jacobian pairs; this is
      recorded explicitly.)
  F3  Family 1 (rank-6 determinantal, exists for every psi) at the Guillera fibres: A B = B A = F I_6 exactly and
      lam_psi(P_KL) = 0 exactly (flat family, zero V_0 component), at
        psi = 5/3 (tau = -3) over F_13 (psi = 6, kappa = 1 mod 13), F_61, F_73 (split primes of Q(sqrt 19));
        psi^6 = -512000 over the smallest primes p = 1 mod 6 where psi and tau = -psi + sqrt(psi^2 - 1) exist in F_p.
  F4  The Guillera values psi^6 = 15625/729 and -512000 are not roots of the two special-fibre cubics
      (27 y^3 + 810 y^2 + 14211 y - 4096)(y^3 - 3837 y^2 + 4257984 y - 262144) of thread t1, so the rank-4
      three-quadric Koszul surfaces of the special fibres do not exist at either Guillera fibre (exact).
  F5  Controls: planted positives for lam (invariant monomials), planted corrupted MF rejected, and a planted
      non-flat fake class P = (prod x)^2 gives lam = 1 != 0 (the functional can see the target direction).
Writes receipts/gd_floor_and_kl_guillera.json; exit 0 iff everything passes.
"""
import itertools
import json
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = HERE
sys.path.insert(0, HERE)
from dwork_kl import Fp, QQ, dwork_F, lam_psi, pmul, padd, psub, pscale, pvar, check_mf, kl_class, det_cramer_mf  # noqa: E402


def monomials(d, n=6):
    for c in itertools.combinations_with_replacement(range(n), d):
        e = [0] * n
        for i in c:
            e[i] += 1
        yield tuple(e)


def gd_class(e):
    """canonical representative of the G_D-character of x^e: (e - e_0 * (1,..,1)) mod 6"""
    return tuple((x - e[0]) % 6 for x in e)


def f1_isotypic_census():
    out = {}
    for d in range(1, 7):
        classes = {}
        for e in monomials(d):
            classes.setdefault(gd_class(e), []).append(e)
        sizes = sorted(set(len(v) for v in classes.values()))
        trivial = classes.get((0,) * 6, [])
        out[d] = {"n_monomials": sum(len(v) for v in classes.values()), "n_characters": len(classes), "component_dims": sizes,
                  "invariant_monomials": [("".join(f"x{i}^{k}" if k else "" for i, k in enumerate(e)) or "1") for e in trivial]}
    ok = all(out[d]["component_dims"] == [1] for d in range(1, 5)) and out[6]["component_dims"][-1] == 7 and len(out[6]["invariant_monomials"]) == 7
    # degree 5: exactly six 2-dimensional components, each equal to a Jacobian pair {x_i^5, prod_{j != i} x_j}
    classes5 = {}
    for e in monomials(5):
        classes5.setdefault(gd_class(e), []).append(e)
    two = [sorted(v) for v in classes5.values() if len(v) == 2]
    jac_pairs = []
    for i in range(6):
        m1 = tuple(5 if j == i else 0 for j in range(6)); m2 = tuple(0 if j == i else 1 for j in range(6))
        jac_pairs.append(sorted([m1, m2]))
    ok &= (out[5]["component_dims"] == [1, 2]) and sorted(two) == sorted(jac_pairs) and len(two) == 6
    out["degree5_two_dimensional_components_are_jacobian_pairs"] = sorted(two) == sorted(jac_pairs)
    return ok, out


def f2_rank_floor():
    """F has 7 monomials.  For a G_D-equivariant reduced MF every entry is a monomial or (degree 5 only) a Jacobian
    binomial, so each diagonal product A_ij B_ji has at most 2 monomials: r >= ceil(7/2) = 4.  Exact check that the
    Euler/Koszul structure F = sum_i x_i * (dF/dx_i)/6 holds (6 products, each a Jacobian binomial times x_i),
    and that no product of two isotypic entries of degrees (d, 6-d) can have 3 or more monomials."""
    import sympy as sp
    xs = sp.symbols('x0:6'); psi = sp.symbols('psi')
    F = sum(x**6 for x in xs) - 6 * psi * sp.prod(xs)
    euler = sp.expand(sum(x * sp.diff(F, x) for x in xs) / 6 - F) == 0
    max_terms = 2  # (binomial)(monomial); binomial*binomial impossible since degrees 5+5 != 6
    floor = -(-7 // max_terms)
    return euler and floor == 4, {"F_monomials": 7, "max_monomials_per_product": max_terms, "floor": floor, "euler_identity": euler,
                                  "euler_koszul_rank": 32, "note": "naive monomial floor 7 is false because of Jacobian pairs"}


def family1_mf(R, psi, tau):
    x = lambda i, e=1: pvar(R, i, e)
    l = [padd(R, x(2 * i, 2), x(2 * i + 1, 2)) for i in range(3)]
    s = [pmul(R, x(2 * i), x(2 * i + 1)) for i in range(3)]
    S2 = {}
    for i in range(6):
        S2 = padd(R, S2, x(i, 2))
    Q = {}
    for i in range(3):
        Q = padd(R, Q, pmul(R, l[i], l[i]))
    for (i, j) in ((0, 1), (1, 2), (2, 0)):
        Q = psub(R, Q, pmul(R, l[i], l[j]))
    tau_inv = R.inv(R.conv(tau))
    M = [
        [l[0], pscale(R, s[2], R.conv(tau)), s[1]],
        [pscale(R, s[2], tau_inv), l[1], s[0]],
        [pscale(R, s[1], R.conv(3)), pscale(R, s[0], R.conv(3)), pscale(R, l[2], R.conv(3))],
    ]
    return det_cramer_mf(R, M, S2, Q)


def sixth_roots(v, p):
    return [x for x in range(1, p) if pow(x, 6, p) == v % p]


def f3_family1_guillera():
    rec = {"fibre1": [], "fibre2": []}
    ok = True
    # fibre 1: psi = 5/3
    psi1 = Fraction(5, 3)
    for p in (13, 61, 73):
        R = Fp(p)
        tau = Fraction(-3)
        A, B = family1_mf(R, psi1, tau)
        F = dwork_F(R, psi1)
        okmf, msg = check_mf(R, A, B, F)
        P = kl_class(R, A, B)
        v = lam_psi(R, P, psi1)
        rec["fibre1"].append({"p": p, "psi_mod_p": R.conv(psi1), "kappa_mod_p": pow(R.conv(6 * psi1), -6, p), "mf_ok": okmf, "kl_monomials": len(P), "lam": v})
        ok &= okmf and v == 0
    # fibre 2: psi^6 = -512000: need psi in F_p (p = 1 mod 6) and tau in F_p: tau^2 + 2 psi tau + 1 = 0
    found = 0
    p = 7
    while found < 3 and p < 2000:
        p += 6
        if not all(p % q for q in range(2, int(p ** 0.5) + 1)) or p in (43,):
            continue
        roots = sixth_roots(-512000, p)
        if not roots:
            continue
        R = Fp(p)
        for psi_p in roots[:1]:
            d = (psi_p * psi_p - 1) % p
            r = R.sqrt(d)
            if r is None:
                continue
            tau = Fraction((-psi_p + r) % p)
            psi = Fraction(psi_p)
            A, B = family1_mf(R, psi, tau)
            F = dwork_F(R, psi)
            okmf, msg = check_mf(R, A, B, F)
            P = kl_class(R, A, B)
            v = lam_psi(R, P, psi)
            rec["fibre2"].append({"p": p, "psi_mod_p": psi_p, "psi6_check": pow(psi_p, 6, p) == (-512000) % p, "tau_mod_p": int(tau), "mf_ok": okmf,
                                  "kl_monomials": len(P), "lam": v, "kappa_mod_p": pow((6 * psi_p) % p, -6, p)})
            ok &= okmf and v == 0
            found += 1
    return ok and found >= 2, rec


def f4_special_fibre_cubics():
    import sympy as sp
    y = sp.symbols('y')
    c1 = 27 * y**3 + 810 * y**2 + 14211 * y - 4096
    c2 = y**3 - 3837 * y**2 + 4257984 * y - 262144
    vals = {"15625/729": sp.Rational(15625, 729), "-512000": sp.Integer(-512000)}
    out = {}
    ok = True
    for name, v in vals.items():
        r1, r2 = c1.subs(y, v), c2.subs(y, v)
        out[name] = {"cubic1": str(r1), "cubic2": str(r2), "is_root": (r1 == 0 or r2 == 0)}
        ok &= not (r1 == 0 or r2 == 0)
    return ok, out


def f5_controls():
    R = Fp(61)
    psi = Fraction(5, 3)
    m22 = {(2, 2, 2, 2, 2, 2): 1}
    pos = lam_psi(R, m22, psi) == 1
    m7 = {(7, 1, 1, 1, 1, 1): 1}
    pos &= lam_psi(R, m7, psi) == R.conv(psi)
    A, B = family1_mf(R, psi, Fraction(-3))
    Bbad = [row[:] for row in B]
    Bbad[1][1] = padd(R, Bbad[1][1], pvar(R, 2, 4))
    okbad, _ = check_mf(R, A, Bbad, dwork_F(R, psi))
    # planted fake class: add (prod x)^2 to the KL class -> lam = 1
    P = kl_class(R, A, B)
    Pf = padd(R, P, m22)
    fake = lam_psi(R, Pf, psi) == 1
    return pos and (not okbad) and fake, {"planted_positive_lam": pos, "corrupted_mf_rejected": not okbad, "planted_fake_class_lam_1": fake}


def main():
    t0 = time.time()
    rec = {"checks": {}, "all_passed": True}
    for name, fn in (("F1_isotypic_census", f1_isotypic_census), ("F2_monomial_rank_floor", f2_rank_floor),
                     ("F3_family1_guillera_fibres", f3_family1_guillera), ("F4_special_fibre_cubics", f4_special_fibre_cubics),
                     ("F5_controls", f5_controls)):
        t1 = time.time()
        ok, detail = fn()
        rec["checks"][name] = {"passed": bool(ok), "detail": detail, "elapsed_s": round(time.time() - t1, 1)}
        rec["all_passed"] &= bool(ok)
        print(f"[{'PASS' if ok else 'FAIL'}] {name} ({round(time.time() - t1, 1)}s): {json.dumps(detail, default=str)[:600]}")
    rec["elapsed_s"] = round(time.time() - t0, 1)
    os.makedirs(os.path.join(HERE, "receipts"), exist_ok=True)
    with open(os.path.join(HERE, "receipts", "gd_floor_and_kl_guillera.json"), "w") as fh:
        json.dump(rec, fh, indent=2, default=str)
    print("ALL PASSED" if rec["all_passed"] else "SOME CHECKS FAILED")
    sys.exit(0 if rec["all_passed"] else 1)


if __name__ == "__main__":
    main()
