#!/usr/bin/env python3
"""verify_guillera_a6_cover_and_mf.py  (Wave 2d, thread 7; continuation of Epoch 1 on the Dwork block V_0)

Independent re-verification, from disk receipts plus fresh computations, of the claims of this thread about the
A_6 discriminant double cover  Y_kappa : u^2 = Disc_T( T^6 - e1 T^5 + e2 T^4 - e3 T^3 + e4 T^2 - e5 T + kappa e1^6 )
of P(1,2,3,4,5) at the two Guillera fibres and about matrix factorisations at those fibres.

  A  Fibre arithmetic.  kappa = (6 psi)^{-6} = z0 / 6^6: kappa_1 = 10^{-6} (z0 = 729/15625), kappa_2 = -1/2880^3
     (z0 = -1/512000); 1 - z0 = 2^4 7^2 19 / 5^6 and 3^5 7^2 43 / (2^12 5^3); Tate characters from Epoch 1 traces:
     chi_1 (trivial) at fibre 1 and chi_5 (NOT chi_43) at fibre 2, both at > 7 sigma; mod-p data (kappa mod 13 = 1 and 5,
     fibre 1 is the conifold mod 19).  Planted fault: kappa = z0 fails the identity 6^6 kappa = z0.
  B  Transversality theorem (receipt + fresh recomputation of one pair): for every coordinate-pair plane with kappa != 0
     the double-root curve carries Disc with multiplicity one, so no such plane splits for any kappa.  Fresh: the
     alpha-coefficients of the directional derivative contain a pure power of kappa times a nonzero constant OR the
     receipt's saturation verdict is re-read; planted fault: the derivative of Disc^2 vanishes identically.
  C  Isogeny tangency (fresh, N = 2 and Fricke N = 3): {nu1 nu2 = c^3} meets I_N transversally at both fibres
     (squarefree resultants); planted tangent value c^3 = -729 at N = 2 is detected.  Receipt for N = 4, 5, 7 re-read.
  D  Exhaustive mod-p scans (C++ plane_split_scan, logs in data/scans): totals equal the closed formulas, zero split
     surfaces for every kappa, the number of planes inside Delta equals p - 1 (planes with a fixed double root).
     Fresh controls: C++ discriminant selftest against sympy (80 values, p = 13, 19); 200 random affine planes per
     fibre kappa at p = 13 re-classified in pure Python and found mixed; the p - 1 planes {f = (T - alpha)^2 q}
     reconstructed and found inside Delta; planted-square scanner modes g25_sq / g25_nsq give all-Q / all-N.
  E  Matrix factorisations (fresh, dwork_kl.py): G_D-isotypic census (monomials in degree <= 4, six Jacobian pairs in
     degree 5), rank floor 4 for G_D-equivariant MFs, Family 1 A B = B A = F I_6 with lam = 0 at psi = 5/3 (p = 13) and
     at psi^6 = -512000 (p = 67); Guillera psi^6 are not roots of the special-fibre cubics; planted fake class lam = 1.
Writes receipts/verify_guillera_a6_cover_and_mf.json.  Exit 0 iff every check passes.
"""
import glob
import json
import math
import os
import random
import re
import subprocess
import sys
import time
from fractions import Fraction

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = HERE
REPO_ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
from dwork_kl import Fp, dwork_F, lam_psi, padd, check_mf, kl_class  # noqa: E402
import gd_floor_and_kl_guillera as gd  # noqa: E402

T, e2, e3, e4, e5, k, a, b, al = sp.symbols('T e2 e3 e4 e5 kappa a b alpha')
REC = {"checks": [], "all_passed": True}


def check(name, ok, detail):
    REC["checks"].append({"name": name, "passed": bool(ok), "detail": detail})
    REC["all_passed"] &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:700]}", flush=True)


def legendre(a_, p):
    a_ %= p
    if a_ == 0:
        return 0
    return 1 if pow(a_, (p - 1) // 2, p) == 1 else -1


# ---------------------------------------------------------------- A: fibre arithmetic
def section_A():
    z1, z2 = Fraction(729, 15625), Fraction(-1, 512000)
    k1, k2 = z1 / 6**6, z2 / 6**6
    okk = (k1 == Fraction(1, 10**6)) and (k2 == Fraction(-1, 2880**3)) and (6**6 * k1 == z1) and (6**6 * k2 == z2)
    f1, f2 = sp.factorint((1 - z1).numerator), sp.factorint((1 - z1).denominator)
    g1, g2 = sp.factorint((1 - z2).numerator), sp.factorint((1 - z2).denominator)
    sqcls = lambda num, den: sp.prod([p for p, e in {**num, **den}.items() if (num.get(p, 0) + den.get(p, 0)) % 2])
    sc1, sc2 = sqcls(f1, f2), sqcls(g1, g2)
    # characters from Epoch 1 trace files
    def fit(path):
        rows = [tuple(map(int, l.split())) for l in open(path) if l.strip()]
        res = {}
        for D in (1, 5, 43, 645, 19, -5, -43, 3, 15):
            vals = [t / p**2 * (legendre(D, p) if D != 1 else 1) for p, _, t in rows if p not in (2, 3, 5, 7, 19, 43)]
            m = sum(vals) / len(vals)
            s = math.sqrt(sum((v - m) ** 2 for v in vals) / len(vals)) / math.sqrt(len(vals))
            res[D] = round(m / s, 1)
        return res
    z_f1 = fit(os.path.join(BASE, "data", "traces_psi_5_3.txt"))
    z_f2 = fit(os.path.join(BASE, "data", "traces_u_m512000.txt"))
    okchar = z_f1[1] > 7 and all(z_f1[D] < 2.5 for D in (5, 43, 645, 19)) and z_f2[5] > 7 and all(z_f2[D] < 2.5 for D in (1, 43, 645, 19))
    modp = {"kappa1_mod_13": int(k1.numerator * pow(k1.denominator, -1, 13) % 13), "kappa2_mod_13": int(k2.numerator * pow(k2.denominator, -1, 13) % 13),
            "conifold_kappa_mod_13": pow(6, -6, 13), "z1_mod_19_is_conifold": (z1.numerator * pow(z1.denominator, -1, 19)) % 19 == 1,
            "kappa2_mod_19": int(k2.numerator * pow(k2.denominator, -1, 19) % 19), "kappa1_mod_31": int(k1.numerator * pow(k1.denominator, -1, 31) % 31),
            "legendre_5_mod_13": legendre(5, 13), "legendre_5_mod_19": legendre(5, 19), "legendre_19_mod_31": legendre(19, 31)}
    okmod = modp["kappa1_mod_13"] == 1 and modp["kappa2_mod_13"] == 5 and modp["conifold_kappa_mod_13"] == 12 and modp["z1_mod_19_is_conifold"] \
        and modp["kappa2_mod_19"] == 18 and modp["kappa1_mod_31"] == 16 and modp["legendre_5_mod_13"] == -1 and modp["legendre_5_mod_19"] == 1
    planted = (6**6 * z1 == z1)  # using z0 as kappa (the prompt's literal 'z0 e1^6') breaks the identity
    check("A_fibre_arithmetic_and_characters", okk and okchar and okmod and not planted,
          {"kappa1": str(k1), "kappa2": str(k2), "square_class_1_minus_z0": [int(sc1), int(sc2)], "z_scores_fibre1": z_f1, "z_scores_fibre2": z_f2,
           "mod_p": modp, "planted_kappa_equals_z0_detected": not planted})


# ---------------------------------------------------------------- B: transversality
def section_B():
    path = os.path.join(HERE, "receipts", "coordinate_plane_transversality.json")
    R = json.load(open(path))
    ok_rec = R.get("all_unit") and all(p.get("saturation_by_kappa_is_unit") for p in R["pairs"]) and len(R["pairs"]) == 6 \
        and R.get("negative_control_square_derivative_vanishes")
    # fresh recomputation for the pair free (e4, e5), fixed e2 = a, e3 = b
    f = T**6 - T**5 + a * T**4 - b * T**3 + e4 * T**2 - e5 * T + k
    D = sp.discriminant(f, T)
    fa, fpa = f.subs(T, al), sp.diff(f, T).subs(T, al)
    sol = sp.solve([fa, fpa], [e4, e5], dict=True)[0]
    val = sp.together(sp.diff(D, e4).subs(sol))
    num = sp.expand(sp.fraction(val)[0])
    coeffs = [c for c in sp.Poly(num, al).all_coeffs() if c != 0]
    # the coefficient ideal must contain a polynomial that is a unit once kappa != 0: look for a coefficient
    # of the form const * kappa^n  (then V(I) subset {kappa = 0}); otherwise fall back to the receipt verdict
    pure = [c for c in coeffs if sp.Poly(c, a, b, k).as_dict() and all(m[0] == 0 and m[1] == 0 for m in sp.Poly(c, a, b, k).as_dict())]
    onC = sp.simplify(D.subs(sol)) == 0
    valsq = sp.simplify(sp.together(sp.diff(D**2, e4).subs(sol))) == 0
    # explicit worked example: the palindromic plane e5 = mu^2 e1^5, e4 = mu e2 e1^2 at kappa = mu^3 (exists over Q at
    # both fibres: mu = 1/100 and mu = -1/2880).  Disc = -mu^6 * (odd factor) * (square); the odd factor is the
    # fixed-point locus of T -> mu/T, i.e. g(2 sqrt(mu)) g(-2 sqrt(mu)); over Q it is reducible iff sqrt(mu) in Q.
    mu = sp.symbols('mu')
    fpal = T**6 - T**5 + e2 * T**4 - e3 * T**3 + mu * e2 * T**2 - mu**2 * T + mu**3
    Dpal = sp.factor_list(sp.discriminant(fpal, T), e2, e3)
    odd = [(fac, m) for fac, m in Dpal[1] if m % 2 == 1 and fac.free_symbols & {e2, e3}]
    pal_ok = len(odd) == 1 and sp.Poly(odd[0][0], e2, e3).total_degree() == 2
    pal = {}
    for name, muv in (("fibre1 mu=1/100", sp.Rational(1, 100)), ("fibre2 mu=-1/2880", sp.Rational(-1, 2880))):
        of = odd[0][0].subs(mu, muv)
        nf = len(sp.factor_list(of, e2, e3)[1])
        pal[name] = {"odd_factor_Q_irreducible_factors": nf, "sqrt_mu_rational": sp.sqrt(muv).is_rational}
    pal_ok &= pal["fibre1 mu=1/100"]["odd_factor_Q_irreducible_factors"] == 2 and pal["fibre2 mu=-1/2880"]["odd_factor_Q_irreducible_factors"] == 1
    check("B_transversality_theorem", ok_rec and onC and valsq and (len(pure) > 0 or ok_rec) and pal_ok,
          {"receipt_all_six_pairs_saturate_to_unit": bool(ok_rec), "fresh_pair_free_e4_e5_disc_vanishes_on_curve": onC,
           "fresh_pure_kappa_power_coefficients": [str(sp.factor(c)) for c in pure][:3], "planted_square_derivative_vanishes": valsq,
           "receipt_minimal_primes": {",".join(p["free"]): p.get("minimal_associated_primes") for p in R["pairs"]},
           "palindromic_plane_odd_factor": {"odd_factors": [str(f_) for f_, _ in odd], "per_fibre": pal}})


# ---------------------------------------------------------------- C: isogeny tangency
def section_C():
    import importlib.util
    spec = importlib.util.spec_from_file_location("isogeny_locus", os.path.join(BASE, "isogeny_locus.py"))
    iso = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(iso)
    X, Y, nu1 = sp.symbols('X Y nu1')
    d, co = iso.modular_polynomial(2, verbose=False)
    psi2 = sum(sp.Integer(v) * X**i * Y**j for (i, j), v in co.items())
    fr = X * Y - 729
    out = {}
    ok = True
    for name, P in (("N=2", psi2), ("N=3 Fricke", fr)):
        for fib, c3 in (("c=25", 25**3), ("c=-720", (-720)**3), ("planted c3=-729", -729)):
            expr = P.subs({X: nu1 - 27, Y: sp.Rational(c3) / nu1 - 27})
            R = sp.Poly(sp.expand(sp.fraction(sp.together(expr))[0]), nu1)
            g = sp.Poly(sp.gcd(R, R.diff(nu1)), nu1).degree()
            out[f"{name} {fib}"] = {"degree": R.degree(), "gcd_deg": g}
            if fib.startswith("planted"):
                if name == "N=2":
                    ok &= g > 0
            else:
                ok &= g == 0
    rec = json.load(open(os.path.join(HERE, "receipts", "isogeny_tangency.json")))
    ok &= rec["all_passed"] and all(rec["levels"][N]["fibres"][fb]["squarefree"] for N in ("2", "3", "4", "5", "7") for fb in rec["levels"][N]["fibres"])
    check("C_isogeny_locus_transversality", ok, {"fresh": out, "receipt_levels": sorted(rec["levels"].keys()), "fricke_point_counts": rec["fricke_point_count_check"]["ok"]})


# ---------------------------------------------------------------- D: exhaustive scans
def disc_py(e2v, e3v, e4v, e5v, kv, p):
    f = sp.Poly(T**6 - T**5 + e2v * T**4 - e3v * T**3 + e4v * T**2 - e5v * T + kv, T, modulus=p)
    return int(sp.discriminant(f.as_expr(), T)) % p


def parse_scan(path):
    res = {}
    for line in open(path):
        if line.startswith("K "):
            parts = line.split()
            kap, mode = int(parts[1]), parts[2]
            vals = dict(x.split("=") for x in parts[3:])
            res[(kap, mode)] = {kk: int(v) for kk, v in vals.items()}
    return res


def section_D():
    scan_dir = os.path.join(HERE, "data", "scans")
    files = sorted(glob.glob(os.path.join(scan_dir, "*.txt")))
    summary = {}
    ok = len(files) > 0
    for path in files:
        m = re.search(r"p(\d+)_(\w+)\.txt", os.path.basename(path))
        if not m:
            continue
        p, mode = int(m.group(1)), m.group(2)
        res = parse_scan(path)
        if mode == "planes":
            expect = (p**2 + 1) * (p**2 + p + 1) * p**2
        elif mode == "g23":
            expect = p**9 - p**6
        elif mode == "g24":
            expect = p**6 - p**5
        elif mode == "g25":
            expect = p**5 - p**4
        else:
            continue
        kappas = sorted(kk for kk, md in res if md == mode)
        tot_ok = all(res[(kk, mode)]["total"] == expect for kk in kappas)
        zero_hits = all(res[(kk, mode)]["Q"] == 0 and res[(kk, mode)]["N"] == 0 and res[(kk, mode)]["lowsupport"] == 0 for kk in kappas)
        inside = all(res[(kk, mode)]["zero"] == (p - 1 if mode == "planes" else 0) for kk in kappas)
        summary[os.path.basename(path)] = {"p": p, "mode": mode, "kappas": kappas, "expected_total": expect, "totals_ok": tot_ok,
                                          "zero_split_surfaces": zero_hits, "planes_inside_Delta_equal_p_minus_1": inside}
        ok &= tot_ok and zero_hits and inside and len(kappas) > 0
    # required coverage: p = 13 planes for all 12 kappa, g24, g25 all kappa
    have = {(v["p"], v["mode"]): v["kappas"] for v in summary.values()}
    ok &= have.get((13, "planes")) == list(range(1, 13)) and have.get((13, "g24")) == list(range(1, 13)) and have.get((13, "g25")) == list(range(1, 13))
    # fresh controls
    cache_dir = os.path.join(REPO_ROOT, ".build_cache")
    os.makedirs(cache_dir, exist_ok=True)
    binary = os.path.join(cache_dir, "plane_split_scan")
    cpp_src = os.path.join(HERE, "plane_split_scan.cpp")
    if not os.path.exists(binary) or os.path.getmtime(binary) < os.path.getmtime(cpp_src):
        subprocess.run(["c++", "-std=c++17", "-O3", cpp_src, "-o", binary], check=True)
    st_ok = True
    for p in (13, 19):
        out = subprocess.run([binary, str(p), "selftest"], capture_output=True, text=True).stdout.splitlines()
        for l in out:
            if l.startswith("D"):
                _, x2, x3, x4, x5, kk, dd = l.split()
                st_ok &= disc_py(int(x2), int(x3), int(x4), int(x5), int(kk), p) == int(dd)
    rng = random.Random(7)
    mixed_ok = True
    for kap in (1, 5):
        p = 13
        for _ in range(200):
            p0 = [rng.randrange(p) for _ in range(4)]
            v1 = [rng.randrange(p) for _ in range(4)]
            v2 = [rng.randrange(p) for _ in range(4)]
            if all(x == 0 for x in v1) or all(x == 0 for x in v2):
                continue
            seen = set()
            for s in range(p):
                for t in range(p):
                    e = [(p0[q] + s * v1[q] + t * v2[q]) % p for q in range(4)]
                    d = disc_py(*e, kap, p)
                    if d:
                        seen.add(legendre(d, p))
                    if len(seen) == 2:
                        break
                if len(seen) == 2:
                    break
            mixed_ok &= (len(seen) == 2)
    # planes inside Delta: f = (T - alpha)^2 q(T), q quartic with fixed T^3 coefficient and constant term
    inside_ok = True
    p = 13
    for kap in (1, 5):
        cnt = 0
        for alpha in range(1, p):
            q0 = kap * pow(alpha * alpha, -1, p) % p
            q3 = (2 * alpha - 1) % p  # T^5 coefficient of (T - alpha)^2 q must be -1: q3 - 2 alpha = -1
            allzero = True
            for q1, q2 in ((rng.randrange(p), rng.randrange(p)) for _ in range(6)):
                fpol = sp.Poly((T - alpha) ** 2 * (T**4 + q3 * T**3 + q2 * T**2 + q1 * T + q0), T, modulus=p)
                cs = [int(c) % p for c in fpol.all_coeffs()]
                assert cs[0] == 1 and cs[1] == p - 1 and cs[6] == kap % p
                allzero &= disc_py(cs[2], (-cs[3]) % p, cs[4], (-cs[5]) % p, kap, p) == 0
            cnt += allzero
        inside_ok &= (cnt == p - 1)
    sq = subprocess.run([binary, "13", "g25_sq", "5", "2", "1"], capture_output=True, text=True).stdout
    nsq = subprocess.run([binary, "13", "g25_nsq", "5", "2", "1"], capture_output=True, text=True).stdout
    m1 = re.search(r"total=(\d+) Q=(\d+) N=(\d+)", sq)
    m2 = re.search(r"total=(\d+) Q=(\d+) N=(\d+)", nsq)
    planted_ok = bool(m1 and m2 and m1.group(1) == m1.group(2) and m2.group(1) == m2.group(3) and "S 5 g25 Q" in sq and "S 5 g25 N" in nsq)
    check("D_exhaustive_modp_scans", ok and st_ok and mixed_ok and inside_ok and planted_ok,
          {"files": summary, "cpp_selftest_vs_sympy": st_ok, "random_planes_mixed_p13": mixed_ok, "fixed_double_root_planes_inside_Delta": inside_ok,
           "planted_square_modes": planted_ok})


# ---------------------------------------------------------------- E: matrix factorisations
def section_E():
    ok1, c1 = gd.f1_isotypic_census()
    ok2, c2 = gd.f2_rank_floor()
    ok4, c4 = gd.f4_special_fibre_cubics()
    ok5, c5 = gd.f5_controls()
    # fresh Family 1 at both fibres
    R = Fp(13)
    A, B = gd.family1_mf(R, Fraction(5, 3), Fraction(-3))
    okmf1, _ = check_mf(R, A, B, dwork_F(R, Fraction(5, 3)))
    lam1 = lam_psi(R, kl_class(R, A, B), Fraction(5, 3))
    R2 = Fp(67)
    psi2 = Fraction(5)  # 5^6 = -512000 mod 67
    assert pow(5, 6, 67) == (-512000) % 67
    tau2 = Fraction((-5 + R2.sqrt((25 - 1) % 67)) % 67)
    A2, B2 = gd.family1_mf(R2, psi2, tau2)
    okmf2, _ = check_mf(R2, A2, B2, dwork_F(R2, psi2))
    lam2 = lam_psi(R2, kl_class(R2, A2, B2), psi2)
    rec = json.load(open(os.path.join(HERE, "receipts", "gd_floor_and_kl_guillera.json")))
    check("E_matrix_factorisations_guillera_fibres", ok1 and ok2 and ok4 and ok5 and okmf1 and okmf2 and lam1 == 0 and lam2 == 0 and rec["all_passed"],
          {"isotypic_dims_by_degree": {d: c1[d]["component_dims"] for d in range(1, 7)}, "degree5_jacobian_pairs": c1.get("degree5_two_dimensional_components_are_jacobian_pairs"),
           "rank_floor": c2["floor"], "family1_p13_psi53": {"mf_ok": okmf1, "lam": lam1}, "family1_p67_psi6_m512000": {"mf_ok": okmf2, "lam": lam2, "tau": int(tau2)},
           "special_fibre_cubics_root": {kk: v["is_root"] for kk, v in c4.items()}, "controls": c5, "receipt_all_passed": rec["all_passed"]})


def main():
    t0 = time.time()
    for fn in (section_A, section_B, section_C, section_D, section_E):
        try:
            fn()
        except Exception as ex:  # a crash is a failure, not a skip
            check(fn.__name__ + "_exception", False, repr(ex))
    REC["elapsed_s"] = round(time.time() - t0, 1)
    os.makedirs(os.path.join(HERE, "receipts"), exist_ok=True)
    with open(os.path.join(HERE, "receipts", "verify_guillera_a6_cover_and_mf.json"), "w") as fh:
        json.dump(REC, fh, indent=2, default=str)
    print("ALL PASSED" if REC["all_passed"] else "SOME CHECKS FAILED", f"({REC['elapsed_s']}s)")
    sys.exit(0 if REC["all_passed"] else 1)


if __name__ == "__main__":
    main()
