#!/usr/bin/env python3
"""verification of the obstruction: F = Qt Phi_1 + l lam_1 Phi_2 + c0 D lam_4 lam_5 lam_6 exactly over Q, and on the
triple conic C_{1t} the gcd of the restricted partials equals Phi_1 restricted to the line L_{1t} (a binary quartic)."""
import sys, random, json
from fractions import Fraction
sys.path.insert(0, "lib"); sys.path.insert(0, "."); sys.path.insert(0, "scratch")
import numpy as np
import w6hexa as H, w6_hexa_build as WB
import t2_double_hexa_explore as T
import t2_dhexa_singular_locus as SL
import t2_dhexa_triple_conics as TC
from hlib import nullspace_right, pdiff, upoly_gcd, ptrim

p = 251
Z5 = (0,0,0,0,0,2)
out = {}
for seed in (20270112, 1):
    mem = SL.build_member(seed, "-1")
    fr, frame = mem["fr"], mem["frame"]
    l, lam1 = fr["l"], fr["lam1"]
    Qt = frame["Qtilde"]
    Qt_int, dq = T.frac_scale_to_int(Qt)
    F, D, c0 = mem["F"], mem["D"], mem["c0"]
    lam456 = H.gprod(mem["lams456"])
    rest = H.gadd(F, H.gscale(H.gmul(D, lam456), -c0))
    # solve rest = Qt_int * Phi1 + (l lam1) * Phi2 with Phi1, Phi2 even quartics (exact)
    gens = [H.gmul(Qt_int, {m: 1}) for m in H.even_monomials(4)] + [H.gmul(H.gmul(l, lam1), {m: 1}) for m in H.even_monomials(4)]
    sol = T.solve_exact(gens, rest)
    assert sol is not None, "F - c0 D lam456 not in (Qt, l lam1)"
    n4 = len(H.even_monomials(4))
    Phi1 = {}
    for x, m in zip(sol[:n4], H.even_monomials(4)):
        if x:
            Phi1 = H.gadd(Phi1, {m: x})
    Phi1_int, d1 = T.frac_scale_to_int(Phi1)
    rp = lambda f: H.reduce_mod(f, p)
    Fp = rp(F)
    res = {"decomposition_exact": True, "Phi1_monomials": len(Phi1), "conics": []}
    for t_index in (3, 4, 5, 1):
        lamt = rp(mem["lams"][t_index])
        A = np.array([H.lin_coeffs(rp(l))[:5], H.lin_coeffs(rp(lam1))[:5], H.lin_coeffs(lamt)[:5]], dtype=np.int64) % p
        K = nullspace_right(A, p); pts = [list(map(int, K[j])) for j in range(2)]
        Q0 = rp(frame["Q0_int"]); e = Q0[Z5]; qrest = {m: c for m, c in Q0.items() if m != Z5}
        forms = []
        for i in range(5):
            g, _ = SL.restrict_even(pdiff(Fp, i, p), pts, qrest, e, p)
            forms.append(TC.binary_form_to_upoly(g, p))
        f5 = pdiff(Fp, 5, p); G = {}
        for m, c in f5.items():
            mm = list(m); mm[5] -= 1; G[tuple(mm)] = c
        gG, _ = SL.restrict_even(G, pts, qrest, e, p)
        forms.append(TC.binary_form_to_upoly(gG, p))
        deg, g, y0p = TC.gcd_degree(forms, p)
        ph, _ = SL.restrict_even(rp(Phi1_int), pts, qrest, e, p)
        phco, phd = TC.binary_form_to_upoly(ph, p)
        # is the gcd proportional to Phi1|L ?  compare monic forms (as univariate in t = y1/y0)
        gm = ptrim(g); pm = ptrim(phco)
        def monic(a):
            a = ptrim([x % p for x in a]); inv = pow(a[-1], p - 2, p); return [x * inv % p for x in a]
        same = (len(gm) > 1 and monic(gm) == monic(pm)) if gm and pm else False
        res["conics"].append({"t": t_index + 1, "gcd_degree": deg, "Phi1_restricted_degree": len(pm) - 1 if pm else -1, "gcd_equals_Phi1_on_line": bool(same),
                              "Phi1_on_line_identically_zero": not pm})
    print(seed, res, flush=True)
    out[str(seed)] = res
json.dump(out, open("logs/t2_dhexa_phi1_check.json", "w"), indent=1, default=str)
