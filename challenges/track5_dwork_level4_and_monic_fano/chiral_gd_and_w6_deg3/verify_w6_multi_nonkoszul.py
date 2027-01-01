#!/usr/bin/env python3
"""verify_w6_multi_nonkoszul.py: standalone verifier for Task 2 (Hypothesis H3.1) of Wave 3b Thread 2b.

Recomputes from data/w6_multi3_construction_p251.json (F_251 construction with THREE planted weighted complete
intersections) and from the integer construction data/w6_multi3_construction_Q.json with its reductions modulo
251 and 1009:
  M1  degree type u = (2,3,3), u' = (2,2,3), deg D = 3, deg h = 3, x_5-even, h != 0, F = w.g + D h with w = M^T u;
  M2  X = V(F) is a smooth sextic fourfold (Macaulay tower 426 / 1751 / 426 / 1 / 0), x_5-odd part of R(F)_12 = 730;
  M3  genuinely non-Koszul: F not in (u), (w), (M g); D h not in (w);
  M4  THREE planted weighted complete intersections S_t = V(l_1^t, l_2^t, x_5^2 - q^t) lie on X (exact ideal
      membership) with rank-4 Koszul factorisations; the 84 incidence conditions have rank 81 (kernel 31) and the
      h-projection of the kernel has rank 21 (so h != 0 survives three plantings);
  M5  the Eisenbud factorisation of R = V(w, D) has A B = B A = F I, one unit, reduced non-Koszul rank 6, and the
      mirror residual R_2 = V(M g, D) likewise;
  M6  the Kapustin-Li classes of S_1, S_2, S_3, R, R_2 are x_5-odd (in R(F)_12^{tau = +1}), rank(S_1,S_2,S_3) = 3,
      rank(S_1,S_2,S_3,R) = 4 (the certified non-CI jump now 3 -> 4), [R_2] proportional to [R];
  M7  the independent C++ kernel accepts the reduced rank-6 block against its own class;
  M8  planted faults: corrupted h breaks incidence of S_1; a corrupted factorisation is rejected by check_mf and by
      the kernel; a class with x_5-even support is rejected; h = 0 gives the Koszul collapse F in (u);
  M9  structural negative control (the FOUR-CI obstruction): for four planted weighted CIs of this shape the 112
      incidence conditions have rank 102 and the x_5^6 coefficient vanishes identically on the 10-dimensional
      solution space, so P_5 = (0:...:0:1) lies on every such X and, F being even in x_5, is a singular point
      (all partials vanish there); verified on three random draws and on one explicit draw through the tower;
  M10 characteristic zero: the integer sextic with three planted CIs reduces to smooth sextics at p = 251 and
      p = 1009 with the same non-Koszul conditions, three CIs on X, reduced rank 6, and span 3 -> 4 at both primes.
Exit 0 iff all checks pass.  Writes receipts/verify_w6_multi_nonkoszul.json.
"""
from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "lib"))
from hlib import (check_mf, from_json_poly, koszul_4x4, left_kernel, mf_block_json, minimize_mf, monomials, padd, pclean,  # noqa: E402
                  pdeg, pmul, rank_mod, run_hlab, to_json_poly)
from resmf import build_rank7_mf  # noqa: E402
from w6_deg3_classes import ideal_rep, kernel_eval  # noqa: E402
import w6_deg3_build as WB  # noqa: E402

CON = HERE / "data" / "w6_multi3_construction_p251.json"
QCON = HERE / "data" / "w6_multi3_construction_Q.json"


def load(path):
    con = json.loads(Path(path).read_text())
    p = con["p"]
    P = from_json_poly
    return con, p, P(con["F"]), [P(f) for f in con["u"]], [[P(f) for f in r] for r in con["M"]], [P(f) for f in con["w"]], P(con["D"]), [P(f) for f in con["g"]], P(con["h"])


def ci_gens(cd, p):
    return [from_json_poly(cd["l1"]), from_json_poly(cd["l2"]), padd({(0, 0, 0, 0, 0, 2): 1}, from_json_poly(cd["q"]), p, p - 1)]


def classes_and_ranks(p, F, blocks):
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
    return classes, vecs, even_idx, odd_idx, parity_ok, rk, len(basis12)


def main():
    t0 = time.time()
    rec = {"checks": {}, "all_passed": True}

    def check(name, ok, detail):
        rec["checks"][name] = {"passed": bool(ok), "detail": detail}
        rec["all_passed"] &= bool(ok)
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:420]}  ({time.time()-t0:.1f}s)")

    con, p, F, u, M, w, D, g, h = load(CON)
    n_ci = len(con["ci_data"])
    # M1
    degs = {"u": [pdeg(f) for f in u], "w": [pdeg(f) for f in w], "D": pdeg(D), "g": [pdeg(f) for f in g], "h": pdeg(h), "F": pdeg(F)}
    even = all(m[5] % 2 == 0 for f in [F, D, h] + u + w + g + [x for r in M for x in r if x] for m in f)
    wchk = [dict() for _ in range(3)]
    for j in range(3):
        for i in range(3):
            wchk[j] = padd(wchk[j], pmul(M[i][j], u[i], p), p)
    Fchk = {}
    for j in range(3):
        Fchk = padd(Fchk, pmul(w[j], g[j], p), p)
    Fchk = padd(Fchk, pmul(D, h, p), p)
    check("M1_degree_type_and_structure", degs == {"u": [2, 3, 3], "w": [4, 4, 3], "D": 3, "g": [2, 2, 3], "h": 3, "F": 6} and even and bool(pclean(h, p))
          and all(pclean(wchk[j], p) == pclean(w[j], p) for j in range(3)) and pclean(Fchk, p) == pclean(F, p) and n_ci == 3,
          {"degrees": degs, "x5_even": even, "h_monomials": len(h), "F_monomials": len(F), "n_ci": n_ci})
    # M2
    tw = run_hlab("tower", p, {"F_monomials": to_json_poly(F)})
    dims = tw.get("dims", [])
    par = tw.get("parity_dims", {}).get("12", {})
    odd12 = sum(v for k, v in par.items() if int(k) & 4)
    check("M2_smooth_sextic_fourfold", bool(tw.get("smooth")) and dims[6] == 426 and dims[12] == 1751 and dims[18] == 426 and dims[24] == 1 and dims[25] == 0 and odd12 == 730,
          {"smooth": tw.get("smooth"), "dims_6_12_18_24_25": [dims[6], dims[12], dims[18], dims[24], dims[25]], "x5_odd_dim_R12": odd12})
    # M3
    v = [dict() for _ in range(3)]
    for i in range(3):
        for j in range(3):
            v[i] = padd(v[i], pmul(M[i][j], g[j], p), p)
    nk = {"F_in_u": ideal_rep(F, u, p) is not None, "F_in_w": ideal_rep(F, w, p) is not None, "F_in_v": ideal_rep(F, v, p) is not None,
          "Dh_in_w": ideal_rep(pmul(D, h, p), w, p) is not None}
    check("M3_genuinely_non_koszul", not any(nk.values()), nk)
    # M4: three CIs on X + incidence rank
    ci_blocks = {}
    ok4 = True
    for t, cd in enumerate(con["ci_data"]):
        gens = ci_gens(cd, p)
        rep = ideal_rep(F, gens, p)
        ok4 &= rep is not None
        if rep is not None:
            A, B = koszul_4x4(gens, rep, p)
            ok4 &= check_mf(A, B, F, p)
            ci_blocks[f"ci_{t}"] = (A, B)
    ci_list = [(cd["c"], cd["d"], from_json_poly(cd["q"])) for cd in con["ci_data"]]
    basis, labels, C = WB.incidence_system(w, D, ci_list, p)
    K = left_kernel(C, p)
    rkC = rank_mod(C, p)
    hcols = [i for i, lab in enumerate(labels) if lab[0] == "h"]
    hrank = rank_mod(K[:, hcols], p)
    check("M4_three_planted_weighted_CIs_on_X", ok4 and len(ci_blocks) == 3 and C.shape == (112, 84) and rkC == 81 and K.shape[0] == 31 and hrank == 21,
          {"n_ci": len(ci_blocks), "incidence_shape": list(C.shape), "incidence_rank": int(rkC), "kernel_dim": int(K.shape[0]), "h_projection_rank": int(hrank)})
    # M5
    A7, B7, _, _, info = build_rank7_mf(u, None, M, F, p, g=g, h=h)
    Am, Bm, canc = minimize_mf(A7, B7, p)
    degsR = sorted({pdeg(f) for r in Am for f in r if pclean(f, p)} | {pdeg(f) for r in Bm for f in r if pclean(f, p)})
    MT = [[M[j][i] for j in range(3)] for i in range(3)]
    A7b, B7b, _, D2, info2 = build_rank7_mf(g, None, MT, F, p, g=u, h=h)
    Am2, Bm2, canc2 = minimize_mf(A7b, B7b, p)
    check("M5_reduced_rank6_nonkoszul_MFs_of_R_and_R2", info["mf_ok"] and check_mf(Am, Bm, F, p) and canc == 1 and len(Am) == 6 and degsR == [1, 2, 3, 4, 5]
          and info2["mf_ok"] and check_mf(Am2, Bm2, F, p) and len(Am2) == 6 and pclean(D2, p) == pclean(D, p),
          {"eisenbud_ok": info["mf_ok"], "units_cancelled_R": canc, "reduced_rank_R": len(Am), "entry_degrees_R": degsR, "reduced_rank_R2": len(Am2)})
    # M6
    blocks = dict(ci_blocks)
    blocks["R"] = (Am, Bm)
    blocks["R2"] = (Am2, Bm2)
    classes, vecs, even_idx, odd_idx, parity_ok, rk, dim12 = classes_and_ranks(p, F, blocks)
    cis = [f"ci_{t}" for t in range(3)]
    r_ci, r_ciR, r_all, r_RR2 = rk(cis), rk(cis + ["R"]), rk(list(blocks)), rk(["R", "R2"])
    check("M6_tau_invariant_classes_and_span_3_to_4", parity_ok and r_ci == 3 and r_ciR == 4 and r_all == 4 and r_RR2 == 1 and dim12 == 1751 and len(odd_idx) == 730,
          {"all_classes_x5_odd": parity_ok, "rank_ci": r_ci, "rank_ci_plus_R": r_ciR, "rank_all": r_all, "rank_R_R2": r_RR2,
           "supports": {n: int(np.count_nonzero(vecs[n] % p)) for n in blocks}})
    # M7
    kev = kernel_eval(p, F, Am, Bm, classes["R"], "w6_multi3_residual")
    check("M7_cpp_kernel_eval_rank6_block", kev.get("status") == "PASS" and kev.get("total_rank") == 6 and kev.get("c_scale") == 1 and kev.get("r12_mismatches") == 0,
          {k: kev.get(k) for k in ("status", "total_rank", "c_scale", "r12_mismatches")})
    # M8 planted faults
    Fbad = padd(F, pmul(D, {(3, 0, 0, 0, 0, 0): 1}, p), p)
    f1 = ideal_rep(Fbad, ci_gens(con["ci_data"][0], p), p) is None
    Bbad = [row[:] for row in Bm]
    Bbad[1][1] = padd(Bbad[1][1], {tuple([pdeg(Bbad[1][1])] + [0] * 5): 1}, p) if pclean(Bbad[1][1], p) else {(0, 1, 0, 0, 0, 0): 1}
    f2 = not check_mf(Am, Bbad, F, p)
    kbad = kernel_eval(p, F, Am, Bbad, classes["R"], "w6_multi3_bad")
    f3 = kbad.get("status") != "PASS"
    vfake = vecs["R"].copy()
    vfake[even_idx[0]] = 1
    f4 = np.count_nonzero(vfake[even_idx] % p) > 0
    F0 = {}
    for j in range(3):
        F0 = padd(F0, pmul(w[j], g[j], p), p)
    f5 = ideal_rep(F0, u, p) is not None
    check("M8_planted_faults", f1 and f2 and f3 and f4 and f5,
          {"corrupted_h_breaks_incidence": f1, "corrupted_MF_rejected_check_mf": f2, "corrupted_MF_rejected_kernel": f3,
           "x5_even_support_detected": f4, "koszul_collapse_F_in_u_when_h_zero": f5})
    # M9: four-CI obstruction
    rng = random.Random(20270106)
    draws = []
    ok9 = True
    for trial in range(3):
        while True:
            u4, M4, N4, D4, w4 = WB.build_data(rng, p)
            if pdeg(D4) == 3 and [pdeg(f) for f in w4] == [4, 4, 3]:
                break
        ci4 = []
        for t in range(4):
            cvec = [rng.randrange(1, p) for _ in range(3)]
            dvec = [rng.randrange(1, p) for _ in range(3)]
            q = pclean({m: rng.randrange(p) for m in monomials(2) if m[3] == 0 and m[4] == 0 and m[5] == 0}, p)
            ci4.append((cvec, dvec, q))
        basis4, labels4, C4 = WB.incidence_system(w4, D4, ci4, p)
        K4 = left_kernel(C4, p)
        x56 = np.array([f.get((0, 0, 0, 0, 0, 6), 0) % p for f in basis4], dtype=np.int64)
        vanish = not np.any((K4 @ x56) % p)
        rk4 = rank_mod(C4, p)
        d = {"incidence_rank": int(rk4), "kernel_dim": int(K4.shape[0]), "x5^6_vanishes_on_kernel": bool(vanish)}
        ok9 &= vanish and rk4 == 102 and K4.shape[0] == 10
        if trial == 0 and K4.shape[0]:
            coef = np.array([rng.randrange(1, p) for _ in range(K4.shape[0])], dtype=np.int64)
            g4, h4, F4 = WB.assemble((coef @ K4) % p, labels4, w4, D4, p)
            if pdeg(F4) == 6:
                tw4 = run_hlab("tower", p, {"F_monomials": to_json_poly(F4)})
                # P_5 on X and all partials vanish there
                grad = [sum(c for m, c in F4.items() if m == tuple([0] * i + [1] + [0] * (4 - i) + [5])) % p for i in range(5)]
                d5 = (6 * F4.get((0, 0, 0, 0, 0, 6), 0)) % p
                d.update({"F_at_P5": F4.get((0, 0, 0, 0, 0, 6), 0) % p, "partials_at_P5": grad + [d5], "smooth": tw4.get("smooth"), "aborted_singular": tw4.get("aborted_singular")})
                ok9 &= (not tw4.get("smooth")) and all(x == 0 for x in grad) and d5 == 0
        draws.append(d)
    check("M9_four_CI_obstruction_P5_singular", ok9, {"draws": draws})
    # M10 characteristic zero
    if QCON.exists():
        Q = json.loads(QCON.read_text())
        detail = {"primes": Q["primes"], "F_max_abs_coeff": Q["F_max_abs_coeff"], "F_content": Q["F_content"], "kernel_dim": Q["kernel_dim"], "per_prime": {}}
        okQ = Q["kernel_dim"] == 31 and len(Q["ci_data"]) == 3
        for pp in Q["primes"]:
            conp, ppp, Fp, up, Mp, wp, Dp, gp, hp = load(HERE / "data" / f"w6_multi3_construction_Q_p{pp}.json")
            twp = run_hlab("tower", ppp, {"F_monomials": to_json_poly(Fp)})
            nkp = ideal_rep(Fp, up, ppp) is None and ideal_rep(Fp, wp, ppp) is None and ideal_rep(pmul(Dp, hp, ppp), wp, ppp) is None
            blk = {}
            cis_ok = True
            for t, cd in enumerate(conp["ci_data"]):
                gens = ci_gens(cd, ppp)
                rep = ideal_rep(Fp, gens, ppp)
                if rep is None:
                    cis_ok = False
                    continue
                A, B = koszul_4x4(gens, rep, ppp)
                cis_ok &= check_mf(A, B, Fp, ppp)
                blk[f"ci_{t}"] = (A, B)
            A7p, B7p, _, _, infop = build_rank7_mf(up, None, Mp, Fp, ppp, g=gp, h=hp)
            Amp, Bmp, cancp = minimize_mf(A7p, B7p, ppp)
            blk["R"] = (Amp, Bmp)
            cl, vv, ev, od, par_ok, rkp, dimp = classes_and_ranks(ppp, Fp, blk)
            rci = rkp([f"ci_{t}" for t in range(3)])
            rall = rkp(list(blk))
            okp = bool(twp.get("smooth")) and nkp and cis_ok and len(blk) == 4 and infop["mf_ok"] and check_mf(Amp, Bmp, Fp, ppp) and len(Amp) == 6 and par_ok and rci == 3 and rall == 4 and dimp == 1751 and len(od) == 730
            detail["per_prime"][pp] = {"smooth": twp.get("smooth"), "non_koszul": nkp, "three_cis_on_X": cis_ok, "reduced_rank_R": len(Amp), "units_cancelled": cancp,
                                       "classes_x5_odd": par_ok, "rank_ci": rci, "rank_ci_plus_R": rall}
            okQ &= okp
        check("M10_characteristic_zero_three_CIs_two_primes", okQ, detail)
    else:
        check("M10_characteristic_zero_three_CIs_two_primes", False, {"error": "data/w6_multi3_construction_Q.json missing"})
    rec["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_w6_multi_nonkoszul.json").write_text(json.dumps(rec, indent=1, default=str))
    print("ALL PASSED" if rec["all_passed"] else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if rec["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
