#!/usr/bin/env python3
"""gcd degree of the restricted partials of F along the triple conics C_{1t} = S_1 cap S_t cap S'_t (t = 4, 5, 6)
of the double hexahedron, for several members: a positive degree means singular points of X on C_{1t} over the
algebraic closure (forced by the construction)."""
import sys, random
from fractions import Fraction
sys.path.insert(0, "lib"); sys.path.insert(0, "."); sys.path.insert(0, "scratch")
import numpy as np
import w6hexa as H, w6_hexa_build as WB
import t2_double_hexa_explore as T
import t2_dhexa_singular_locus as SL
from hlib import nullspace_right, pdiff, upoly_gcd, ptrim

p = 251
Z5 = (0,0,0,0,0,2)

def binary_form_to_upoly(f, p):
    """f in y0, y1 (slots 0,1) homogeneous of degree d -> coefficient list in t = y1/y0 ... we return the list of
    coefficients of y0^(d-k) y1^k, k = 0..d"""
    d = max(sum(m[:2]) for m in f) if f else 0
    co = [0] * (d + 1)
    for m, c in f.items():
        co[m[1]] = (co[m[1]] + c) % p
    return co, d

def gcd_degree(forms, p):
    """degree of the gcd of binary forms given as coefficient lists (including the factor y0 at infinity)"""
    g = None
    for co, d in forms:
        # as a polynomial in t = y1: co[k] t^k ; the power of y0 dividing the form = d - deg(poly) ... handle the
        # common y0-power separately: min over forms of (d - degree in y1)
        poly = ptrim(co)
        if g is None:
            g = poly
        else:
            g = upoly_gcd(g, poly, p) if poly else g
    y0pow = min(d - (len(ptrim(co)) - 1) for co, d in forms)
    y1pow = min(next((k for k, c in enumerate(co) if c % p), d + 1) for co, d in forms)
    return (len(g) - 1 if g else 0) + y0pow, g, y0pow

def analyse(mem, t_index):
    fr, frame = mem["fr"], mem["frame"]
    rp = lambda f: H.reduce_mod(f, p)
    F = rp(mem["F"])
    l, lam1 = rp(fr["l"]), rp(fr["lam1"])
    lamt = rp(mem["lams"][t_index])
    A = np.array([H.lin_coeffs(l)[:5], H.lin_coeffs(lam1)[:5], H.lin_coeffs(lamt)[:5]], dtype=np.int64) % p
    K = nullspace_right(A, p)
    assert K.shape[0] == 2
    pts = [list(map(int, K[j])) for j in range(2)]
    Q0 = rp(frame["Q0_int"])
    e = Q0[Z5]; qrest = {m: c for m, c in Q0.items() if m != Z5}
    forms = []
    for i in range(5):
        g, _ = SL.restrict_even(pdiff(F, i, p), pts, qrest, e, p)
        forms.append(binary_form_to_upoly(g, p))
    f5 = pdiff(F, 5, p)
    G = {}
    for m, c in f5.items():
        mm = list(m); mm[5] -= 1; G[tuple(mm)] = c
    gG, _ = SL.restrict_even(G, pts, qrest, e, p)
    forms.append(binary_form_to_upoly(gG, p))
    # x5 = 0 points of the conic are where qrest|L = 0; there dF/dx5 = 0 automatically: the singular set on C is
    # zeros of (d0..d4) intersected with (zeros of G union zeros of qrest|L)
    qL, _ = SL.restrict_even(qrest, pts, qrest, e, p)   # just substitution (no x5)
    deg_five, g5, _ = gcd_degree(forms[:5], p)
    deg_all, gall, _ = gcd_degree(forms, p)
    qco = binary_form_to_upoly(qL, p)
    deg_with_branch, gb, _ = gcd_degree(forms[:5] + [qco], p)
    return {"t": t_index + 1, "gcd_deg_partials0to4": deg_five, "gcd_deg_with_G": deg_all, "gcd_deg_with_branch_conic": deg_with_branch,
            "degrees_of_forms": [d for _, d in forms]}

for seed in (20270112, 1, 2, 3):
    for c in ("-1", "1"):
        try:
            mem = SL.build_member(seed, c)
        except SystemExit:
            print("seed", seed, "c", c, "no member"); continue
        res = [analyse(mem, t) for t in (3, 4, 5)]
        # also a non-triple conic: S_1 cap S_2 (over l = lam1 = lam2 = 0) for comparison
        res2 = analyse(mem, 1)
        print(f"seed {seed} c {c}: triple conics t=4,5,6:", [(r['t'], r['gcd_deg_partials0to4'], r['gcd_deg_with_G'], r['gcd_deg_with_branch_conic']) for r in res],
              " control conic S1 cap S2:", (res2['gcd_deg_partials0to4'], res2['gcd_deg_with_G'], res2['gcd_deg_with_branch_conic']), flush=True)
