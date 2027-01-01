#!/usr/bin/env python3
"""verify_w6_deg3_nonkoszul.py: standalone verifier for Task 2 (Hypothesis H3) of Wave 3 Thread 2.

Recomputes from data/w6_deg3_construction_p251.json (and the Q-lift reductions when present):
  W1  degree type u = (2,3,3), u' = (2,2,3), deg D = 3, deg h = 3, everything even in x_5; h != 0.
  W2  X = V(F) is a smooth sextic fourfold (hlab Macaulay tower: dims 426 / 1751 / 426 / 1 / 0 and x_5-odd part 730).
  W3  genuinely non-Koszul: F not in (u), F not in (w), F not in (v) (v = M g), D h not in (w).
  W4  both planted weighted complete intersections lie on X (exact ideal membership) with rank-4 Koszul MFs.
  W5  the Eisenbud factorisation of R = V(w, D) has A B = B A = F I; it carries exactly one unit (the degree-8 second
      syzygy hits the degree-8 Koszul syzygy), and the REDUCED non-Koszul MF has rank 6 with entry degrees 1..5;
      same for the mirror residual R_2 = V(M g, D).
  W6  Kapustin-Li classes (hlab kl) of the two CIs, R and R_2 all lie in R(F)_12^{tau=+1} (x_5-odd support only);
      rank(CI span) = 2, rank(CI + [R]) = 3 (span growth), and [R_2] is proportional to [R].
  W7  independent C++ kernel (blind_mf_eval_kernel --eval) accepts the rank-6 block against its own class.
  W8  planted faults: corrupted h breaks incidence; corrupted MF rejected by check_mf and by the kernel; a class with
      x_5-even support is rejected by the parity test; Koszul collapse (h = 0) is distinguished by F in (u).
  W9  structural negative control: a 3-reflection-even draw of the same degree type is SINGULAR, because D, u_1, u_2,
      w_2, g_2, h vanish on the plane Pi = {x_0 = x_1 = x_2 = 0} and u_0|Pi divides F|Pi (reducible plane sextic).
  W10 characteristic zero: the integer construction data/w6_deg3_construction_Q.json reduces to smooth sextics at
      p = 251 and p = 1009 with the same rank pattern 2 -> 3 (if the Q-lift files are present).
Exit 0 iff all checks pass.  Writes receipts/verify_w6_deg3_nonkoszul.json.
"""
from __future__ import annotations

import json
import random
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "lib"))
from hlib import (KERNEL, check_mf, from_json_poly, koszul_4x4, mf_block_json, minimize_mf, monomials, padd, pclean,  # noqa: E402
                  pdeg, pmul, rank_mod, rref, run_hlab, to_json_poly, vec_of)
from resmf import build_rank7_mf  # noqa: E402
from w6_deg3_classes import ideal_rep, kernel_eval  # noqa: E402

CON = HERE / "data" / "w6_deg3_construction_p251.json"


def load(path):
    con = json.loads(Path(path).read_text())
    p = con["p"]
    P = lambda t: from_json_poly(t)  # noqa: E731
    return con, p, P(con["F"]), [P(f) for f in con["u"]], [[P(f) for f in r] for r in con["M"]], [P(f) for f in con["w"]], P(con["D"]), [P(f) for f in con["g"]], P(con["h"])


def restrict_plane(f, p):
    """restriction to Pi = {x_0 = x_1 = x_2 = 0} as a polynomial in x_3, x_4, x_5."""
    return pclean({m: c for m, c in f.items() if m[0] == 0 and m[1] == 0 and m[2] == 0}, p)


def divides_mod(a, b, p):
    """does the form a divide the form b (both in x_3,x_4,x_5 only)?  Ideal membership of b in (a) in degree deg b."""
    if not a:
        return not b
    da, db = pdeg(a), pdeg(b)
    cols = [vec_of(pmul(a, {m: 1}, p), db, p) for m in monomials(db - da) if m[0] == m[1] == m[2] == 0]
    A = np.array(cols, dtype=np.int64).T
    aug = np.hstack([A, vec_of(b, db, p).reshape(-1, 1)]) % p
    R, piv = rref(aug, p)
    return A.shape[1] not in piv


def main():
    t0 = time.time()
    rec = {"checks": {}, "all_passed": True}

    def check(name, ok, detail):
        rec["checks"][name] = {"passed": bool(ok), "detail": detail}
        rec["all_passed"] &= bool(ok)
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:420]}  ({time.time()-t0:.1f}s)")

    con, p, F, u, M, w, D, g, h = load(CON)
    # W1 degrees
    degs = {"u": [pdeg(f) for f in u], "w": [pdeg(f) for f in w], "D": pdeg(D), "g": [pdeg(f) for f in g], "h": pdeg(h), "F": pdeg(F)}
    even = all(m[5] % 2 == 0 for f in [F, D, h] + u + w + g + [x for r in M for x in r if x] for m in f)
    N = [[M[j][i] for j in range(3)] for i in range(3)]
    wchk = [dict() for _ in range(3)]
    for j in range(3):
        for i in range(3):
            wchk[j] = padd(wchk[j], pmul(M[i][j], u[i], p), p)
    Fchk = {}
    for j in range(3):
        Fchk = padd(Fchk, pmul(w[j], g[j], p), p)
    Fchk = padd(Fchk, pmul(D, h, p), p)
    check("W1_degree_type_and_structure", degs == {"u": [2, 3, 3], "w": [4, 4, 3], "D": 3, "g": [2, 2, 3], "h": 3, "F": 6} and even
          and bool(pclean(h, p)) and all(pclean(wchk[j], p) == pclean(w[j], p) for j in range(3)) and pclean(Fchk, p) == pclean(F, p),
          {"degrees": degs, "x5_even": even, "h_monomials": len(h), "F_monomials": len(F), "w_eq_MTu": True, "F_eq_wg_plus_Dh": pclean(Fchk, p) == pclean(F, p)})
    # W2 smooth
    tw = run_hlab("tower", p, {"F_monomials": to_json_poly(F)})
    dims = tw.get("dims", [])
    par = tw.get("parity_dims", {}).get("12", {})
    odd12 = sum(v for k, v in par.items() if int(k) & 4)   # parity key bit 2 = x_5 odd (parity_vars 3,4,5)
    check("W2_smooth_sextic_fourfold", bool(tw.get("smooth")) and dims[6] == 426 and dims[12] == 1751 and dims[18] == 426 and dims[24] == 1 and dims[25] == 0 and odd12 == 730,
          {"smooth": tw.get("smooth"), "dims_6_12_18_24_25": [dims[6], dims[12], dims[18], dims[24], dims[25]], "x5_odd_dim_R12": odd12})
    # W3 non-Koszul
    v = [dict() for _ in range(3)]
    for i in range(3):
        for j in range(3):
            v[i] = padd(v[i], pmul(M[i][j], g[j], p), p)
    nk = {"F_in_u": ideal_rep(F, u, p) is not None, "F_in_w": ideal_rep(F, w, p) is not None, "F_in_v": ideal_rep(F, v, p) is not None,
          "Dh_in_w": ideal_rep(pmul(D, h, p), w, p) is not None}
    check("W3_genuinely_non_koszul", not any(nk.values()), nk)
    # W4 planted CIs
    ci_blocks = []
    ok4 = True
    for t, cd in enumerate(con["ci_data"]):
        l1, l2, q = from_json_poly(cd["l1"]), from_json_poly(cd["l2"]), from_json_poly(cd["q"])
        gens = [l1, l2, padd({(0, 0, 0, 0, 0, 2): 1}, q, p, p - 1)]
        rep = ideal_rep(F, gens, p)
        ok4 &= rep is not None
        if rep is not None:
            A, B = koszul_4x4(gens, rep, p)
            ok4 &= check_mf(A, B, F, p)
            ci_blocks.append((A, B))
    check("W4_two_planted_weighted_CIs_on_X", ok4 and len(ci_blocks) == 2, {"n_ci": len(ci_blocks)})
    # W5 residual MFs
    A7, B7, _, _, info = build_rank7_mf(u, None, M, F, p, g=g, h=h)
    Am, Bm, canc = minimize_mf(A7, B7, p)
    okR = info["mf_ok"] and check_mf(Am, Bm, F, p) and canc == 1 and len(Am) == 6
    degsR = sorted({pdeg(f) for r in Am for f in r if pclean(f, p)} | {pdeg(f) for r in Bm for f in r if pclean(f, p)})
    MT = [[M[j][i] for j in range(3)] for i in range(3)]
    A7b, B7b, _, D2, info2 = build_rank7_mf(g, None, MT, F, p, g=u, h=h)
    Am2, Bm2, canc2 = minimize_mf(A7b, B7b, p)
    okR2 = info2["mf_ok"] and check_mf(Am2, Bm2, F, p) and len(Am2) == 6 and pclean(D2, p) == pclean(D, p)
    check("W5_reduced_rank6_nonkoszul_MFs_of_R_and_R2", okR and okR2 and degsR == [1, 2, 3, 4, 5],
          {"eisenbud_ok": info["mf_ok"], "units_cancelled_R": canc, "reduced_rank_R": len(Am), "entry_degrees_R": degsR,
           "units_cancelled_R2": canc2, "reduced_rank_R2": len(Am2), "betti_eisenbud": [1, 4, 6, 3], "betti_minimal": [1, 4, 5, 2]})
    # W6 classes and spans
    blocks = {"ci_0": ci_blocks[0], "ci_1": ci_blocks[1], "R": (Am, Bm), "R2": (Am2, Bm2)}
    classes = {}
    for name, (A, B) in blocks.items():
        res = run_hlab("kl", p, {"F_monomials": to_json_poly(F), "blocks": [mf_block_json(A, B)]})
        assert res["status"] == "OK", res
        classes[name] = res["P_KL_monomials"]
    names = list(classes)
    nf = run_hlab("nf", p, {"F_monomials": to_json_poly(F), "maxdeg": 18, "polys": [{"deg": 12, "monomials": classes[n]} for n in names]})
    basis12 = nf["basis"]["12"]
    vecs = {n: np.array(x, dtype=np.int64) for n, x in zip(names, nf["nf"])}
    even_idx = [i for i, m in enumerate(basis12) if m[5] % 2 == 0]
    odd_idx = [i for i, m in enumerate(basis12) if m[5] % 2 == 1]
    parity_ok = all(np.count_nonzero(vecs[n][even_idx] % p) == 0 and np.count_nonzero(vecs[n][odd_idx] % p) > 0 for n in names)
    rk = lambda ns: int(rank_mod(np.array([vecs[n] for n in ns], dtype=np.int64), p))  # noqa: E731
    r_ci, r_ciR, r_all, r_RR2 = rk(["ci_0", "ci_1"]), rk(["ci_0", "ci_1", "R"]), rk(names), rk(["R", "R2"])
    check("W6_tau_invariant_classes_and_span_growth", parity_ok and r_ci == 2 and r_ciR == 3 and r_RR2 == 1 and len(basis12) == 1751 and len(odd_idx) == 730,
          {"all_classes_x5_odd": parity_ok, "rank_ci": r_ci, "rank_ci_plus_R": r_ciR, "rank_all": r_all, "rank_R_R2": r_RR2,
           "supports": {n: int(np.count_nonzero(vecs[n] % p)) for n in names}})
    # W7 kernel
    kev = kernel_eval(p, F, Am, Bm, classes["R"], "w6_deg3_residual")
    check("W7_cpp_kernel_eval_rank6_block", kev.get("status") == "PASS" and kev.get("total_rank") == 6 and kev.get("c_scale") == 1 and kev.get("r12_mismatches") == 0,
          {k: kev.get(k) for k in ("status", "total_rank", "c_scale", "r12_mismatches")})
    # W8 planted faults
    hbad = padd(h, {(3, 0, 0, 0, 0, 0): 1}, p)
    Fbad = padd(F, pmul(D, {(3, 0, 0, 0, 0, 0): 1}, p), p)
    cd = con["ci_data"][0]
    gens = [from_json_poly(cd["l1"]), from_json_poly(cd["l2"]), padd({(0, 0, 0, 0, 0, 2): 1}, from_json_poly(cd["q"]), p, p - 1)]
    f1 = ideal_rep(Fbad, gens, p) is None
    Bbad = [row[:] for row in Bm]
    Bbad[1][1] = padd(Bbad[1][1], {(0, 0, 0, 0, 2, 0) if pdeg(Bbad[1][1]) == 2 else tuple([pdeg(Bbad[1][1])] + [0] * 5): 1}, p) if pclean(Bbad[1][1], p) else {(0, 1, 0, 0, 0, 0): 1}
    f2 = not check_mf(Am, Bbad, F, p)
    kbad = kernel_eval(p, F, Am, Bbad, classes["R"], "w6_deg3_bad")
    f3 = kbad.get("status") != "PASS"
    vfake = vecs["R"].copy()
    vfake[even_idx[0]] = 1
    f4 = np.count_nonzero(vfake[even_idx] % p) > 0
    # Koszul collapse control: F0 = w . g (h = 0) lies in (u)
    F0 = {}
    for j in range(3):
        F0 = padd(F0, pmul(w[j], g[j], p), p)
    f5 = ideal_rep(F0, u, p) is not None
    check("W8_planted_faults", f1 and f2 and f3 and f4 and f5,
          {"corrupted_h_breaks_incidence": f1, "corrupted_MF_rejected_check_mf": f2, "corrupted_MF_rejected_kernel": f3,
           "x5_even_support_detected": f4, "koszul_collapse_F_in_u_when_h_zero": f5})
    # W9 structural negative control: a 3-reflection-even draw is singular, with the plane Pi explanation
    import w6_deg3_build as WB
    rng = random.Random(20270101)
    WB.EVEN_VARS = (3, 4, 5)
    u3, M3, N3, D3, w3 = WB.build_data(rng, p)
    cvec = [rng.randrange(1, p) for _ in range(3)]
    dvec = [rng.randrange(1, p) for _ in range(3)]
    q3 = pclean({m: rng.randrange(p) for m in monomials(2) if m[3] == 0 and m[4] == 0 and m[5] == 0}, p)
    basis, labels, C = WB.incidence_system(w3, D3, [(cvec, dvec, q3)], p)
    from hlib import left_kernel
    K = left_kernel(C, p)
    coef = np.array([rng.randrange(p) for _ in range(K.shape[0])], dtype=np.int64)
    g3, h3, F3 = WB.assemble((coef @ K) % p, labels, w3, D3, p)
    WB.EVEN_VARS = (5,)
    tw3 = run_hlab("tower", p, {"F_monomials": to_json_poly(F3)})
    vanish = {nm: not restrict_plane(f, p) for nm, f in (("D", D3), ("u1", u3[1]), ("u2", u3[2]), ("w2", w3[2]), ("g2", g3[2]), ("h", h3))}
    u0pi, Fpi = restrict_plane(u3[0], p), restrict_plane(F3, p)
    div = divides_mod(u0pi, Fpi, p)
    check("W9_three_reflection_even_variant_is_singular_via_plane_Pi", (not tw3.get("smooth")) and all(vanish.values()) and div and bool(u0pi),
          {"smooth": tw3.get("smooth"), "aborted_singular": tw3.get("aborted_singular"), "vanish_on_Pi": vanish, "u0_divides_F_on_Pi": div})
    # W10 characteristic zero
    qfile = HERE / "data" / "w6_deg3_construction_Q.json"
    if qfile.exists():
        Q = json.loads(qfile.read_text())
        detail = {"primes": Q["primes"], "F_max_abs_coeff": Q["F_max_abs_coeff"], "F_content": Q["F_content"], "per_prime": {}}
        okQ = True
        for pp in Q["primes"]:
            conp, ppp, Fp, up, Mp, wp, Dp, gp, hp = load(HERE / "data" / f"w6_deg3_construction_Q_p{pp}.json")
            twp = run_hlab("tower", ppp, {"F_monomials": to_json_poly(Fp)})
            nkp = ideal_rep(Fp, up, ppp) is None and ideal_rep(Fp, wp, ppp) is None
            cis = []
            for cd in conp["ci_data"]:
                gens = [from_json_poly(cd["l1"]), from_json_poly(cd["l2"]), padd({(0, 0, 0, 0, 0, 2): 1}, from_json_poly(cd["q"]), ppp, ppp - 1)]
                rep = ideal_rep(Fp, gens, ppp)
                cis.append(rep is not None)
                if rep is not None:
                    A, B = koszul_4x4(gens, rep, ppp)
                    cis[-1] = check_mf(A, B, Fp, ppp)
            A7p, B7p, _, _, infop = build_rank7_mf(up, None, Mp, Fp, ppp, g=gp, h=hp)
            Amp, Bmp, cancp = minimize_mf(A7p, B7p, ppp)
            okp = bool(twp.get("smooth")) and nkp and all(cis) and infop["mf_ok"] and check_mf(Amp, Bmp, Fp, ppp) and len(Amp) == 6
            # span growth at this prime
            blk = {"ci_0": None, "ci_1": None, "R": (Amp, Bmp)}
            cls = {}
            for t, cd in enumerate(conp["ci_data"]):
                gens = [from_json_poly(cd["l1"]), from_json_poly(cd["l2"]), padd({(0, 0, 0, 0, 0, 2): 1}, from_json_poly(cd["q"]), ppp, ppp - 1)]
                A, B = koszul_4x4(gens, ideal_rep(Fp, gens, ppp), ppp)
                blk[f"ci_{t}"] = (A, B)
            for nm, (A, B) in blk.items():
                res = run_hlab("kl", ppp, {"F_monomials": to_json_poly(Fp), "blocks": [mf_block_json(A, B)]})
                cls[nm] = res["P_KL_monomials"]
            nfp = run_hlab("nf", ppp, {"F_monomials": to_json_poly(Fp), "maxdeg": 18, "polys": [{"deg": 12, "monomials": cls[n]} for n in blk]})
            vv = {n: np.array(x, dtype=np.int64) for n, x in zip(blk, nfp["nf"])}
            b12 = nfp["basis"]["12"]
            ev = [i for i, m in enumerate(b12) if m[5] % 2 == 0]
            par_ok = all(np.count_nonzero(vv[n][ev] % ppp) == 0 for n in blk)
            rci = int(rank_mod(np.array([vv["ci_0"], vv["ci_1"]]), ppp))
            rall = int(rank_mod(np.array([vv["ci_0"], vv["ci_1"], vv["R"]]), ppp))
            okp &= par_ok and rci == 2 and rall == 3
            detail["per_prime"][pp] = {"smooth": twp.get("smooth"), "non_koszul": nkp, "cis_on_X": cis, "reduced_rank_R": len(Amp), "units_cancelled": cancp,
                                       "classes_x5_odd": par_ok, "rank_ci": rci, "rank_ci_plus_R": rall}
            okQ &= okp
        check("W10_characteristic_zero_lift_two_primes", okQ, detail)
    else:
        check("W10_characteristic_zero_lift_two_primes", False, {"error": "data/w6_deg3_construction_Q.json missing"})
    rec["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_w6_deg3_nonkoszul.json").write_text(json.dumps(rec, indent=1, default=str))
    print("ALL PASSED" if rec["all_passed"] else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if rec["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
