#!/usr/bin/env python3
"""transversality_special_locus.py

Follow-up of coordinate_plane_transversality.py.  For the coordinate-pair planes with free (e2,e3), (e2,e4), (e3,e4)
the ideal I of alpha-coefficients of N(alpha) = numerator of (dDisc/de_i)(P(alpha)) is not the unit ideal, so there
is a locus V(I) of (a, b, kappa) where the directional derivative vanishes identically along the double-root curve
(the curve is then inside Delta_2 or Delta_3, or degenerate).  Here we
  1. compute the minimal associated primes of I (Singular primdecGTZ / minAssGTZ) and their dimensions;
  2. for each prime, eliminate to see the constraint on kappa (is kappa free, fixed, or zero?);
  3. pick a point on each prime component (exact, over Q or a small number field) and factor Disc|_B there over
     Q-bar-ish (sympy factor over the extension if needed) to see whether ANY odd-multiplicity factor remains
     (if yes the plane still does not split; the odd factors are listed);
  4. record whether either Guillera value kappa = 10^-6 or kappa = -1/2880^3 lies on V(I) with a, b in Q-bar.
Writes receipts/transversality_special_locus.json.
"""
import itertools
import json
import os
import re
import subprocess
import sys
import tempfile
import time

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
T, e2, e3, e4, e5, k, a, b, al = sp.symbols('T e2 e3 e4 e5 kappa a b alpha')
E = {2: e2, 3: e3, 4: e4, 5: e5}
K1 = sp.Rational(1, 10**6)
K2 = sp.Rational(-1, 2880**3)


def sextic(subs):
    return (T**6 - T**5 + e2 * T**4 - e3 * T**3 + e4 * T**2 - e5 * T + k).subs(subs)


def run_singular(script):
    with tempfile.NamedTemporaryFile('w', suffix='.sing', delete=False) as fh:
        fh.write(script)
        path = fh.name
    proc = subprocess.run(["Singular", "-q", path], capture_output=True, text=True, timeout=6000)
    os.unlink(path)
    return proc.stdout


def coefficient_ideal(free):
    i, j = free
    fixed = [q for q in (2, 3, 4, 5) if q not in free]
    f = sextic({E[fixed[0]]: a, E[fixed[1]]: b})
    D = sp.discriminant(f, T)
    fa, fpa = f.subs(T, al), sp.diff(f, T).subs(T, al)
    sol = sp.solve([fa, fpa], [E[i], E[j]], dict=True)[0]
    val = sp.together(sp.diff(D, E[i]).subs(sol))
    num = sp.expand(sp.fraction(val)[0])
    coeffs = [c for c in sp.Poly(num, al).all_coeffs() if c != 0]
    return D, sol, coeffs, fixed


def decompose(coeffs):
    gens = ",\n".join(str(sp.expand(g)).replace('**', '^') for g in coeffs)
    script = f"""LIB "primdec.lib";
ring r = 0, (a, b, kappa), dp;
ideal I = {gens};
ideal G = groebner(I);
print("DIM"); print(dim(G));
list L = minAssGTZ(I);
print("NCOMP"); print(size(L));
int q;
for (q = 1; q <= size(L); q++) {{ print("COMP"); print(q); print(dim(groebner(L[q]))); print(L[q]); print("ELIM"); print(eliminate(L[q], a*b)); }}
$
"""
    return run_singular(script)


def parse_components(out):
    comps = []
    lines = out.splitlines()
    idx = 0
    while idx < len(lines):
        if lines[idx].strip() == "COMP":
            q = int(lines[idx + 1]); d = int(lines[idx + 2]); idx += 3
            gens = []
            while idx < len(lines) and lines[idx].strip() != "ELIM":
                m = re.match(r"_\[\d+\]=(.*)", lines[idx].strip())
                if m:
                    gens.append(m.group(1))
                idx += 1
            idx += 1
            elim = []
            while idx < len(lines) and lines[idx].strip() not in ("COMP",):
                m = re.match(r"_\[\d+\]=(.*)", lines[idx].strip())
                if m:
                    elim.append(m.group(1))
                idx += 1
            comps.append({"index": q, "dim": d, "generators": gens, "kappa_elimination": elim})
        else:
            idx += 1
    return comps


def to_sympy(s):
    return sp.sympify(s.replace('^', '**'), locals={'a': a, 'b': b, 'kappa': k})


def sample_point(gens):
    """find a point (a, b, kappa) with kappa != 0 on the component: solve the generator system; prefer rational"""
    eqs = [to_sympy(g) for g in gens]
    sols = sp.solve(eqs, [a, b, k], dict=True)
    pts = []
    for s in sols:
        free_syms = set().union(*[sp.sympify(v).free_symbols for v in s.values()]) if s else set()
        # substitute generic rational values for free parameters
        subs = {}
        for fsym in sorted(free_syms, key=str):
            subs[fsym] = sp.Rational(3, 7) if fsym != k else sp.Rational(1, 11)
        pt = {a: s.get(a, a), b: s.get(b, b), k: s.get(k, k)}
        pt = {key: sp.nsimplify(sp.sympify(v).subs(subs)) for key, v in pt.items()}
        for key in (a, b, k):
            if pt[key].free_symbols:
                pt[key] = pt[key].subs({sym: subs.get(sym, sp.Rational(2, 5)) for sym in pt[key].free_symbols})
        if pt[k] != 0:
            pts.append(pt)
    return pts


def odd_factors(D, fixed, pt, free):
    """factor Disc|_B at the point over Q (and over the splitting field of irrational parameters); list odd factors"""
    Dp = D.subs({a: pt[a], b: pt[b], k: pt[k]})
    Dp = sp.expand(Dp)
    if Dp == 0:
        return {"disc_identically_zero": True}
    ext = [s for s in (pt[a], pt[b], pt[k]) if not s.is_rational]
    try:
        fl = sp.factor_list(Dp, E[free[0]], E[free[1]], extension=ext if ext else None)
    except Exception:
        fl = sp.factor_list(Dp, E[free[0]], E[free[1]])
    odd = [(str(fac), m) for fac, m in fl[1] if m % 2 == 1 and fac.free_symbols & {E[free[0]], E[free[1]]}]
    return {"n_factors": len(fl[1]), "multiplicities": [m for _, m in fl[1]], "odd_nonconstant_factors": odd[:6],
            "is_square_up_to_constant": len(odd) == 0}


def main():
    t0 = time.time()
    rec = {"pairs": [], "guillera_on_special_locus": {}, "all_nonsplit": True}
    for free in ((2, 3), (2, 4), (3, 4)):
        t1 = time.time()
        D, sol, coeffs, fixed = coefficient_ideal(free)
        out = decompose(coeffs)
        comps = parse_components(out)
        dimline = re.search(r"DIM\n(-?\d+)", out)
        pair_rec = {"free": [f"e{free[0]}", f"e{free[1]}"], "fixed": [f"e{fixed[0]}=a", f"e{fixed[1]}=b"],
                    "dim_V(I)": int(dimline.group(1)) if dimline else None, "components": []}
        for comp in comps:
            crec = dict(comp)
            # is kappa constrained?  kappa-elimination ideal in Q[kappa]
            kpolys = [to_sympy(g) for g in comp["kappa_elimination"]]
            kpolys = [p for p in kpolys if p.free_symbols <= {k}]
            crec["kappa_constraint"] = [str(sp.factor(p)) for p in kpolys]
            crec["contains_guillera1"] = all(p.subs(k, K1) == 0 for p in kpolys) if kpolys else True
            crec["contains_guillera2"] = all(p.subs(k, K2) == 0 for p in kpolys) if kpolys else True
            # sample points and factor the discriminant there
            pts = sample_point(comp["generators"])
            crec["sample_points"] = []
            for pt in pts[:3]:
                of = odd_factors(D, fixed, pt, free)
                crec["sample_points"].append({"a": str(pt[a]), "b": str(pt[b]), "kappa": str(pt[k]), "factorisation": of})
                if of.get("is_square_up_to_constant"):
                    rec["all_nonsplit"] = False
            pair_rec["components"].append(crec)
            print(f"free {pair_rec['free']}: component {comp['index']} dim {comp['dim']} gens {comp['generators'][:4]} kappa-constraint {crec['kappa_constraint']} "
                  f"G1={crec['contains_guillera1']} G2={crec['contains_guillera2']} samples={[ (s['kappa'], s['factorisation'].get('is_square_up_to_constant'), s['factorisation'].get('multiplicities')) for s in crec['sample_points']]}")
        pair_rec["elapsed_s"] = round(time.time() - t1, 1)
        pair_rec["singular_raw"] = out[-3000:]
        rec["pairs"].append(pair_rec)
    rec["elapsed_s"] = round(time.time() - t0, 1)
    os.makedirs(os.path.join(HERE, "receipts"), exist_ok=True)
    with open(os.path.join(HERE, "receipts", "transversality_special_locus.json"), "w") as fh:
        json.dump(rec, fh, indent=2, default=str)
    print("all sampled special planes still non-split:", rec["all_nonsplit"])
    sys.exit(0 if rec["all_nonsplit"] else 1)


if __name__ == "__main__":
    main()
