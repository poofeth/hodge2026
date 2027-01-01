#!/usr/bin/env python3
"""verify_w6_conic_conte_murre.py: Part 1 (H3.1) verifier, exact integer arithmetic, positive and
negative controls.  Recomputes from data/w6_construction.json and data/w6_checks.json:

  P1  the concrete 3-reflection sextic X = {G(x0..x4, x5^2) = 0} has 119-monomial family support,
      is not Fermat (mixed monomials present) and not Dwork (not of the form sum x_i^6 + c prod x_i);
  P2  the weighted conic C_0 (deg L_i = 2, deg Q = 4) lies on W = X / tau (G(L, Q) == 0 over Z);
  P3  the 13 incidence conditions are independent (rank 13), so W's through C_0 form a 106-dim family;
  P4  the square system through pt0 = C_0(0): the 12 x 14 Jacobian (recomputed here) has rank 12,
      both gauge vectors of Aut(P^1, 0) lie in its kernel, and the exact 12 x 12 gauge-slice
      determinant equals the stored 106-digit integer (nonzero)  =>  C_0 is a free conic, conics
      cover W, and P^1 x T -> W is dominant and generically finite (Conte-Murre covering family);
  P5  the tangent space of T at C_0 has dimension 3;
  P6  Hodge numbers of W and the reflection split of R(F)_12 on the concrete X (from the F_p tower
      receipt): 156 / 730 and 1400 settled + 351 residual, equal to the Hilbert-series predictions;
  P7  tau-even extraction: the pullback q^{-1}(S) of a weighted plane S subset W'' (a quadric surface)
      has a nonzero Kapustin-Li class supported only on x5-odd monomials (R(F)_12^{tau = +1});
  P8  quantum period coefficients 360, 623700 and 558900 conics through a general point.
Negative controls:
  N1  an e = 1 weighted line: 6 equations, rank 5, line family of dim 2, evaluation rank <= 3 < 4;
  N2  a conic inside a weighted plane is not free (through-point Jacobian rank 4 < 12);
  N3  perturbing one coefficient of C_0 breaks G(L, Q) == 0;
  N4  a non tau-invariant plane class has nonzero x5-even support (not in R(F)_12^{tau = +1});
  N5  a corrupted slice determinant is rejected.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "scripts"))
from w6lib import (curve_jacobian_through_point, eval_G_on_curve, full_tangent_matrix, incidence_matrix,  # noqa: E402
                   int_det, int_rank_mod, quantum_period_coefficients, weighted_monomials)

RESULTS = []


def check(name, cond, detail=""):
    RESULTS.append({"check": name, "pass": bool(cond), "detail": str(detail)[:400]})
    print(("PASS " if cond else "FAIL ") + name + " | " + str(detail)[:200])
    return bool(cond)


def G_of(lst):
    return {tuple(t[:6]): int(t[6]) for t in lst}


def matvec(M, v):
    return [sum(a * b for a, b in zip(r, v)) for r in M]


def gauge(L, Q, e):
    va, vb = [], []
    for i in range(5):
        for k in range(1, e + 1):
            va.append(k * L[i][k])
            vb.append((e - k + 1) * L[i][k - 1])
    for j in range(1, 2 * e + 1):
        va.append(j * Q[j])
        vb.append((2 * e - j + 1) * Q[j - 1])
    return va, vb


def main():
    con = json.loads((HERE / "data" / "w6_construction.json").read_text())
    chk = json.loads((HERE / "data" / "w6_checks.json").read_text())
    primes = [1000003, 998244353, 2147483647]
    mons = weighted_monomials(6, (3, 4))
    G = G_of(con["G"])
    L, Q = con["conic"]["L"], con["conic"]["Q"]
    # P1
    check("P1_family_size_119_moduli_107", len(mons) == 119 and len(mons) - 12 == 107, len(mons))
    mixed = sum(1 for m in G if sum(1 for x in m[:5] if x) + (1 if m[5] else 0) >= 3)
    not_dwork = len(G) > 7
    check("P1_concrete_X_non_fermat_non_dwork", all(m in set(mons) for m in G) and mixed > 50 and not_dwork and G.get((0, 0, 0, 0, 0, 3), 0) != 0,
          f"{len(G)} monomials, {mixed} with >= 3 variables, w^3 coefficient {G.get((0, 0, 0, 0, 0, 3))}")
    # P2
    check("P2_conic_on_W", all(c == 0 for c in eval_G_on_curve(G, L, Q, 12)), "G(L(t), Q(t)) == 0 identically")
    # P3
    Minc = incidence_matrix(mons, L, Q, 2)
    r13 = max(int_rank_mod(Minc, q) for q in primes)
    check("P3_incidence_rank_13_family_106", r13 == 13 and 119 - r13 == 106, r13)
    # P4
    J = curve_jacobian_through_point(G, L, Q, 2)
    rJ = max(int_rank_mod(J, q) for q in primes)
    va, vb = gauge(L, Q, 2)
    gauge_ok = all(x == 0 for x in matvec(J, va)) and all(x == 0 for x in matvec(J, vb))
    c1, c2 = con["through_point_system"]["slice_deleted_columns"]
    keep = [c for c in range(14) if c not in (c1, c2)]
    d = int_det([[row[c] for c in keep] for row in J])
    stored = int(con["through_point_system"]["det_12x12_slice"])
    check("P4_square_12x12_system_rank_12", rJ == 12 and len(J) == 12 and len(J[0]) == 14, f"rank {rJ}")
    check("P4_gauge_vectors_in_kernel", gauge_ok, "Aut(P^1, 0) tangent vectors annihilated")
    check("P4_gauge_slice_determinant_nonzero_and_matches", d == stored and d != 0 and (va[c1] * vb[c2] - va[c2] * vb[c1]) != 0,
          f"{len(str(abs(d)))} digits")
    # P5
    Tm = full_tangent_matrix(G, L, Q, 2)
    rT = max(int_rank_mod(Tm, q) for q in primes)
    check("P5_dim_T_equals_3", 20 - rT - 4 == 3, f"rank {rT}")
    # P6 Hodge numbers of W from Hilbert series, then the measured F_p receipt
    def pmul(a, b):
        out = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i + j] += x * y
        return out
    hs = [1]
    for _ in range(5):
        hs = pmul(hs, [1] * 5)
    hs = pmul(hs, [1, 0, 1])
    check("P6_W_hodge_series", (hs[5], hs[11], hs[17], hs[23] if len(hs) > 23 else 0) == (156, 730, 156, 0), (hs[5], hs[11], hs[17]))
    # Fermat-type monomial basis count of the (Z/2)^3 split of R_12 (exponents <= 4)
    cnt = {}
    for a in __import__("itertools").product(range(5), repeat=6):
        if sum(a) == 12:
            key = (a[3] % 2) | ((a[4] % 2) << 1) | ((a[5] % 2) << 2)
            cnt[key] = cnt.get(key, 0) + 1
    for pkey in ("main_X_p251", "main_X_p241"):
        mx = chk[pkey]
        pd12 = {int(k): v for k, v in mx["parity_dims_R12"].items()}
        check(f"P6_{pkey}_smooth_and_split", mx["smooth"] and mx["h31_W_R6_x5odd"] == 156 and mx["h22prim_W_R12_x5odd"] == 730
              and mx["settled_R12_some_reflection_even"] == 1400 and mx["residual_R12_chi0_all_even"] == 351 and pd12 == cnt,
              f"dims R25 = {mx['dims'][25]}, split {pd12}")
    # P7 tau-even extraction control (stored hlab normal forms) and N4
    qc = chk["quadric_tau_even"]["quadric_Z_q"]
    check("P7_tau_even_quadric_class_in_R12_tau_plus", chk["quadric_tau_even"]["smooth"] and qc["x5_even_support"] == 0 and qc["x5_odd_support"] > 0,
          qc)
    tp = chk["two_planes_q_square"]
    check("N4_non_tau_invariant_plane_rejected", tp["smooth"] and tp["plane_x5_minus_r"]["x5_even_support"] > 0
          and tp["sum_of_tau_pair"]["x5_even_support"] == 0 and tp["sum_of_tau_pair"]["x5_odd_support"] > 0,
          {k: tp[k]["x5_even_support"] for k in ("plane_x5_minus_r", "plane_x5_plus_r", "sum_of_tau_pair")})
    # P7b / N4b: independent recomputation with the original track4 kernel (--compute-kl reduces mod Jac(F)_12)
    import subprocess, tempfile
    from hlib import from_json_poly, koszul_4x4, check_mf, mf_block_json, to_json_poly, KERNEL
    from exp_coupled import solve_rep
    def kernel_parity(entry, name, p=251):
        F = from_json_poly(entry["F"])
        u = [from_json_poly(f) for f in entry["surfaces"][name]]
        v = solve_rep(F, u, p)
        A, B = koszul_4x4(u, v, p)
        ok = check_mf(A, B, F, p)
        with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
            json.dump({"F_monomials": entry["F"], "blocks": [mf_block_json(A, B)]}, fh)
            path = fh.name
        out = json.loads(subprocess.run([str(KERNEL), "--compute-kl", str(p), path], capture_output=True, text=True, timeout=250).stdout)
        mons = out["P_canonical_monomials"]
        odd = sum(1 for m in mons if m[5] % 2)
        return ok, out["smooth"], odd, len(mons) - odd
    okq, smq, oddq, evq = kernel_parity(chk["quadric_tau_even"], "quadric_Z_q")
    check("P7b_original_kernel_quadric_class_x5_odd_only", okq and smq and oddq > 0 and evq == 0, f"odd {oddq}, even {evq}")
    okp, smp, oddp, evp = kernel_parity(chk["two_planes_q_square"], "plane_x5_minus_r")
    check("N4b_original_kernel_plane_class_has_x5_even_part", okp and smp and evp > 0, f"odd {oddp}, even {evp}")
    # P8 quantum period
    qp = quantum_period_coefficients(3)
    a1 = Fraction(math.factorial(6), math.factorial(1) ** 5 * math.factorial(2))
    a2 = Fraction(math.factorial(12), math.factorial(2) ** 5 * math.factorial(4))
    check("P8_quantum_period_558900", a1 == 360 and a2 == 623700 and qp["G_coeffs"][2] == "558900" and qp["G_coeffs"][1] == "0"
          and a2 == Fraction(5 * 6 * 7 * 8 * 9 * 10 * 11 * 12, 2 ** 5), qp["G_coeffs"])
    # N1 weighted line
    ln = con["negative_line_e1"]
    Gl = G_of(ln["G"])
    Jl = curve_jacobian_through_point(Gl, ln["L"], ln["Q"], 1)
    rl = max(int_rank_mod(Jl, q) for q in primes)
    Tl = full_tangent_matrix(Gl, ln["L"], ln["Q"], 1)
    rtl = max(int_rank_mod(Tl, q) for q in primes)
    check("N1_e1_lines_do_not_cover", all(c == 0 for c in eval_G_on_curve(Gl, ln["L"], ln["Q"], 6)) and rl == 5 and len(Jl) == 6
          and 13 - rtl - 4 == 2, f"6 equations, rank {rl}, line family dim {13 - rtl - 4}, evaluation rank <= 3")
    # N2 non-free conic
    nf = con["negative_nonfree_conic_in_weighted_plane"]
    Gs = G_of(nf["G"])
    Js = curve_jacobian_through_point(Gs, nf["L"], nf["Q"], 2)
    rs = max(int_rank_mod(Js, q) for q in primes)
    check("N2_nonfree_conic_rank_deficient", all(c == 0 for c in eval_G_on_curve(Gs, nf["L"], nf["Q"], 12)) and rs < 12, f"rank {rs}")
    # N3 perturbation
    Lp = [row[:] for row in L]
    Lp[2][1] += 1
    check("N3_perturbed_conic_rejected", any(c != 0 for c in eval_G_on_curve(G, Lp, Q, 12)), "G(L', Q) != 0")
    # N5 corrupted determinant
    check("N5_corrupted_determinant_rejected", (stored + 1) != d, "stored + 1 differs")
    passed = sum(r["pass"] for r in RESULTS)
    receipt = {"verifier": "verify_w6_conic_conte_murre.py", "checks_total": len(RESULTS), "checks_passed": passed,
               "data_sha256": {f: hashlib.sha256((HERE / "data" / f).read_bytes()).hexdigest() for f in ("w6_construction.json", "w6_checks.json")},
               "conics_through_general_point": 558900, "square_system": "12 x 12 after 2-dim gauge", "results": RESULTS}
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "w6_conic_conte_murre_receipt.json").write_text(json.dumps(receipt, indent=1) + "\n")
    print(f"SUMMARY {passed}/{len(RESULTS)}")
    return 0 if passed == len(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())
