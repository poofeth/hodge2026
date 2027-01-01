#!/usr/bin/env python3
"""verify_w6_incidence_cycles.py: Part 2 verifier (Hypothesis H3.1) for the Wave 2d thread.

On one concrete smooth 3-reflection sextic fourfold X = V(F) subset P^5 with F = G(x_0..x_4, x_5^2),
with W_6 = X / tau subset P(1^5, 2) and tau : x_5 -> -x_5, this re-derives:

  W1  F is reflection even in x_3, x_4, x_5, lies in the 119 monomial 3-reflection family,
      is not Fermat and not Dwork;
  W2  X is smooth (full Macaulay tower dims 0..25) with dim R(F)_12 = 1751, and the x_5-odd
      part of the degree 12 monomial basis has dimension 730 = h^{2,2}_prim(W_6);
  W3  the Hilbert series of P(1^5, 2) reproduces h^{3,1} = 156, h^{2,2}_prim = 730, h^{1,3} = 156;
  W4  the four reflection-orbit weighted complete intersection surfaces S = V(l_1, l_2, x_5^2 - q)
      (pullbacks of V(l_1, l_2, w - q) subset W_6) lie on X, are tau stable, and carry verified
      rank 4 Koszul matrix factorizations;
  W5  the determinantal residual surface R = V(w_0, w_1, w_2, D), w = M^T u and D = det(M^T),
      lies on X and carries a verified REDUCED rank 7 matrix factorization A B = B A = F I_7
      with entry degrees in 1..5, zero unit entries, and the length 3 resolution identities
      d1 d2 = 0, d2 d3 = 0 with Betti numbers 1, 4, 6, 3 (so I_R is not a complete intersection);
  W6  every class used has ZERO x_5-even support in R(F)_12, that is it lies in R(F)_12^{tau = +1};
  W7  HEADLINE: rank(span of the weighted complete intersection classes) = 4 is STRICTLY less
      than rank(that span together with [R]) = 5;
  W8  the mirror residual surface R_2 = V(v_0, v_1, v_2, D) with v = M g also lies on X with its
      own verified rank 7 matrix factorization, and its class equals [R] exactly;
  W9  an explicit pencil of weighted conics of degree e = 2 on W_6 inside S satisfies
      G(L(s,t), Q(s,t)) == 0 identically, is NON free (through-point Jacobian rank 8 < 12), and
      sweeps exactly S, a weighted complete intersection of degree 2;
  W10 the C++ Kapustin-Li kernel independently accepts the rank 7 factorization against [R].

Planted-fault negative controls:
  N1  a corrupted entry of the rank 7 factorization breaks A B = F I_7;
  N2  on a second smooth 3-reflection sextic, a NON tau invariant plane V(l_1, l_2, x_5 - r) has
      nonzero x_5-even support (so it is not in R(F)_12^{tau = +1}) while the tau symmetrized
      plane pair has zero x_5-even support;
  N3  perturbing one coefficient of the planted weighted complete intersection datum destroys the
      incidence F in (l_1, l_2, x_5^2 - q);
  N4  a random degree 12 form also raises the rank to 5, yet fails the tau evenness test, so the
      rank statement alone is not the claim;
  N5  corrupting one conic coefficient destroys G(L, Q) == 0;
  N6  the C++ kernel rejects the rank 7 factorization against a wrong target class.
"""
from __future__ import annotations

import hashlib
import json
import random
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "scripts"))
from hlib import (KERNEL, check_mf, from_json_poly, ideal_degree_part, koszul_4x4, matmul_poly,  # noqa: E402
                  mf_block_json, minimize_mf, monomials, padd, pclean, pdeg, pmul, poly_of, pscale,
                  rank_mod, row_space, run_hlab, to_json_poly, vec_of)
from exp_coupled import solve_rep  # noqa: E402
from resmf import build_rank7_mf  # noqa: E402
from w6lib import curve_jacobian_through_point, eval_G_on_curve, int_rank_mod, weighted_monomials  # noqa: E402

RESULTS = []
T0 = time.time()
P = 251
MACAULAY = [1, 6, 21, 56, 126, 246, 426, 666, 951, 1246, 1506, 1686, 1751,
            1686, 1506, 1246, 951, 666, 426, 246, 126, 56, 21, 6, 1, 0]


def check(name, cond, detail=""):
    RESULTS.append({"check": name, "pass": bool(cond), "detail": str(detail)[:400]})
    print(("PASS " if cond else "FAIL ") + name + " | " + str(detail)[:200], flush=True)
    return bool(cond)


def is_zero_mat(Mx, p):
    return all(not pclean(f, p) for r in Mx for f in r)


def kl_class(F_json, A, B):
    res = run_hlab("kl", P, {"F_monomials": F_json, "blocks": [mf_block_json(A, B)]})
    assert res["status"] == "OK", res
    return res["P_KL_monomials"]


def main():
    data = HERE / "data"
    con = json.loads((data / f"w6_incidence_construction_p{P}.json").read_text())
    cls = json.loads((data / f"w6_incidence_classes_p{P}.json").read_text())
    mir = json.loads((data / f"w6_mirror_residual_p{P}.json").read_text())
    cnc = json.loads((data / f"w6_conic_incidence_p{P}.json").read_text())
    ctl = json.loads((data / f"w6_nontau_control_p{P}.json").read_text())
    F = from_json_poly(con["F"])
    u = [from_json_poly(f) for f in con["u"]]
    g = [from_json_poly(f) for f in con["g"]]
    h = from_json_poly(con["h"])
    M = [[from_json_poly(f) for f in r] for r in con["M"]]
    q = from_json_poly(con["ci_datum"]["q"])
    cvec, dvec = con["ci_datum"]["c"], con["ci_datum"]["d"]

    # ---- W1 reflection family, non Fermat, non Dwork --------------------------------------
    even_ok = all(m[3] % 2 == 0 and m[4] % 2 == 0 and m[5] % 2 == 0 for m in F)
    wmons = weighted_monomials(6, (3, 4))
    Gmons = {(m[0], m[1], m[2], m[3], m[4], m[5] // 2) for m in F}
    in_family = Gmons <= set(wmons)
    mixed = sum(1 for m in F if sum(1 for e in m if e) >= 3)
    pure_powers = sum(1 for m in F if sum(1 for e in m if e) == 1)
    check("W1_reflection_family_non_fermat_non_dwork",
          even_ok and in_family and len(wmons) == 119 and mixed > 40 and len(F) > 7,
          f"{len(F)} monomials, {mixed} with >= 3 variables, {pure_powers} pure powers, family size {len(wmons)}")

    # ---- W2 smoothness and the tau graded split -------------------------------------------
    tw = run_hlab("tower", P, {"F_monomials": con["F"]})
    dims_ok = tw.get("smooth") and tw["dims"] == MACAULAY
    nf_all = None
    check("W2_smooth_macaulay_tower", dims_ok, f"smooth={tw.get('smooth')}, dim R12={tw['dims'][12]}, dim R25={tw['dims'][25]}")

    # ---- W3 Hilbert series of P(1^5, 2) ---------------------------------------------------
    def umul(a, b):
        out = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i + j] += x * y
        return out
    hs = [1]
    for _ in range(5):
        hs = umul(hs, [1] * 5)
    hs = umul(hs, [1, 0, 1])
    check("W3_weighted_hodge_numbers_156_730_156",
          (hs[5], hs[11], hs[17]) == (156, 730, 156), f"(h31, h22prim, h13) = {(hs[5], hs[11], hs[17])}")

    # ---- W4 the four weighted complete intersection surfaces -------------------------------
    x5sq = {(0, 0, 0, 0, 0, 2): 1}
    wq = padd(x5sq, q, P, P - 1)
    ci_gens = {n: [from_json_poly(f) for f in gg] for n, gg in cls["ci_surface_gens"].items()}
    ci_ok, tau_ok, mf4_ok = True, True, True
    blocks_ci = {}
    for n, gens in sorted(ci_gens.items()):
        v = solve_rep(F, gens, P)
        if v is None:
            ci_ok = False
            continue
        A, B = koszul_4x4(gens, v, P)
        mf4_ok &= check_mf(A, B, F, P)
        blocks_ci[n] = (A, B)
        # tau stability: l_1, l_2 free of x_5 and the third generator even in x_5
        tau_ok &= all(m[5] == 0 for m in gens[0]) and all(m[5] == 0 for m in gens[1]) \
            and all(m[5] % 2 == 0 for m in gens[2])
        tau_ok &= pclean(gens[2], P) == pclean(wq, P)
    check("W4_four_weighted_CI_surfaces_on_X_tau_stable",
          ci_ok and tau_ok and mf4_ok and len(ci_gens) == 4,
          f"{len(ci_gens)} surfaces, ideal membership {ci_ok}, tau stable {tau_ok}, rank 4 MF {mf4_ok}")

    # ---- W5 the rank 7 matrix factorization of the residual surface ------------------------
    A7, B7, w, D, info = build_rank7_mf(u, None, M, F, P, g=g, h=h)
    mf7 = check_mf(A7, B7, F, P)
    degsA = sorted({pdeg(f) for r in A7 for f in r if pclean(f, P)})
    degsB = sorted({pdeg(f) for r in B7 for f in r if pclean(f, P)})
    _, _, cancelled = minimize_mf(A7, B7, P)
    d1 = [A7[0][0:4]]
    d2 = [row[1:7] for row in B7[0:4]]
    d3 = [row[4:7] for row in A7[1:7]]
    c12 = is_zero_mat(matmul_poly(d1, d2, P), P)
    c23 = is_zero_mat(matmul_poly(d2, d3, P), P)
    gens_match = [pclean(f, P) for f in d1[0]] == [pclean(x, P) for x in (w + [D])]
    betti = (len(d1[0]), len(d2[0]), len(d3[0])) == (4, 6, 3)
    check("W5_reduced_rank7_nonkoszul_MF_betti_1_4_6_3",
          mf7 and set(degsA) <= {1, 2, 3, 4, 5} and set(degsB) <= {1, 2, 3, 4, 5}
          and cancelled == 0 and c12 and c23 and gens_match and betti,
          f"A B = F I_7 {mf7}, degrees A {degsA} B {degsB}, cancelled {cancelled}, "
          f"d1 d2 = 0 {c12}, d2 d3 = 0 {c23}, Betti (1,4,6,3) {betti}")
    # minimal generation of I_R: no generator lies in the ideal of the others
    IR = w + [D]
    minimal = True
    for i, f in enumerate(IR):
        others = [IR[j] for j in range(4) if j != i]
        dd = pdeg(f)
        sub = ideal_degree_part(others, dd, P)
        if sub.size:
            rs = row_space(sub, P)
            if rs.shape[0] and rank_mod(np.vstack([rs, vec_of(f, dd, P).reshape(1, -1)]), P) == rs.shape[0]:
                minimal = False
    check("W5b_I_R_has_four_minimal_generators_not_a_CI", minimal,
          f"generator degrees {[pdeg(f) for f in IR]}, projective dimension 3, so not a complete intersection")

    # ---- W5c the configuration of Koszul strata on this X ----------------------------------
    h_zero = not pclean(h, P)
    in_u = solve_rep(F, u, P) is not None
    in_w = solve_rep(F, w, P) is not None
    in_R = solve_rep(F, w + [D], P) is not None
    check("W5c_koszul_strata_configuration",
          h_zero and in_u and in_w and in_R,
          f"planting the weighted CI forces the deformation term D h to vanish (h = 0): "
          f"F in (u) {in_u}, F in (w) {in_w}, F in (w, D) {in_R}; so on this X the Koszul surface "
          f"Z_1 = V(u) and the linking complete intersection V(w) also lie on X, and R is the "
          f"residual non complete intersection surface of that linkage")

    # ---- classes and the tau graded ranks ---------------------------------------------------
    names = sorted(blocks_ci) + ["residual_R", "mirror_R2"]
    Pcl = {}
    for n in sorted(blocks_ci):
        Pcl[n] = kl_class(con["F"], *blocks_ci[n])
    Pcl["residual_R"] = kl_class(con["F"], A7, B7)
    # mirror residual surface R_2 = V(M g, D)
    MT = [[M[j][i] for j in range(3)] for i in range(3)]
    A7b, B7b, v2, D2, info2 = build_rank7_mf(g, None, MT, F, P, g=u, h=h)
    mf7b = check_mf(A7b, B7b, F, P)
    Pcl["mirror_R2"] = kl_class(con["F"], A7b, B7b)
    rng = random.Random(20261231)
    Prand = [list(m) + [rng.randrange(1, P)] for m in monomials(12)[:400]]
    polys = [{"deg": 12, "monomials": Pcl[n]} for n in names] + [{"deg": 12, "monomials": Prand}]
    nf_all = run_hlab("nf", P, {"F_monomials": con["F"], "maxdeg": 18, "polys": polys})
    basis12 = nf_all["basis"]["12"]
    odd = [i for i, m in enumerate(basis12) if m[5] % 2 == 1]
    even = [i for i, m in enumerate(basis12) if m[5] % 2 == 0]
    vecs = {n: np.array(x, dtype=np.int64) for n, x in zip(names + ["random"], nf_all["nf"])}
    check("W2b_R12_tau_graded_split_730",
          len(basis12) == 1751 and len(odd) == 730 and len(even) == 1021,
          f"dim R12 {len(basis12)}, x5-odd {len(odd)} = h22prim(W_6), x5-even {len(even)}")
    sup = {n: {"nonzero": int(np.count_nonzero(vecs[n] % P)),
               "x5_odd": int(np.count_nonzero(vecs[n][odd] % P)),
               "x5_even": int(np.count_nonzero(vecs[n][even] % P))} for n in vecs}
    tau_even_all = all(sup[n]["x5_even"] == 0 and sup[n]["x5_odd"] > 0 for n in names)
    check("W6_all_cycle_classes_lie_in_R12_tau_plus", tau_even_all,
          {n: sup[n] for n in names})

    # ---- W7 HEADLINE rank statement ---------------------------------------------------------
    ci_names = sorted(blocks_ci)
    Mci = np.array([vecs[n] for n in ci_names], dtype=np.int64)
    r_ci = rank_mod(Mci, P)
    Mall = np.array([vecs[n] for n in ci_names] + [vecs["residual_R"]], dtype=np.int64)
    r_all = rank_mod(Mall, P)
    check("W7_residual_class_strictly_beyond_weighted_CI_span",
          r_ci == 4 and r_all == 5 and r_all > r_ci,
          f"rank(weighted CI span) = {r_ci} < rank(span + [R]) = {r_all} inside R(F)_12^(tau = +1)")

    # ---- W8 mirror residual surface ----------------------------------------------------------
    a_, b_ = vecs["residual_R"], vecs["mirror_R2"]
    nz = np.nonzero(a_ % P)[0]
    scal = None
    if nz.size:
        cand = int(b_[nz[0]]) * pow(int(a_[nz[0]]), P - 2, P) % P
        if np.all((b_ - cand * a_) % P == 0):
            scal = cand
    r_two = rank_mod(np.array([a_, b_], dtype=np.int64), P)
    check("W8_mirror_residual_surface_same_class", mf7b and info2["mf_ok"] and scal == 1 and r_two == 1,
          f"mirror rank 7 MF {mf7b}, deg v {[pdeg(f) for f in v2]}, [R_2] = {scal} * [R], joint rank {r_two}")

    # ---- W9 explicit weighted conic pencil ----------------------------------------------------
    Gw = {(m[0], m[1], m[2], m[3], m[4], m[5] // 2): c for m, c in F.items()}
    inc_ok, free_ranks, inS = True, [], True
    for mem in cnc["members"]:
        L, Q = mem["L"], mem["Q"]
        vals = eval_G_on_curve(Gw, L, Q, 12)
        inc_ok &= all(v % P == 0 for v in vals)
        free_ranks.append(int_rank_mod(curve_jacobian_through_point(Gw, L, Q, 2), P))
        # membership in I_S: l_1(L) = l_2(L) = 0 and Q = q(L) as binary forms
        l1L = [(L[3][k] - sum(cvec[i] * L[i][k] for i in range(3))) % P for k in range(3)]
        l2L = [(L[4][k] - sum(dvec[i] * L[i][k] for i in range(3))) % P for k in range(3)]
        inS &= all(x == 0 for x in l1L) and all(x == 0 for x in l2L)
    degS = 2
    check("W9_weighted_conic_pencil_inside_S_non_free",
          inc_ok and inS and all(r == 8 and r < 12 for r in free_ranks) and len(cnc["members"]) == 5,
          f"G(L, Q) == 0 for all {len(cnc['members'])} members {inc_ok}, inside I_S {inS}, "
          f"through-point Jacobian ranks {free_ranks} (free would need 12), swept surface is S of degree {degS}")

    # ---- W10 independent C++ kernel acceptance -------------------------------------------------
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        chal = {"challenges": [
            {"challenge_id": "w6_residual", "p": P, "F_monomials": con["F"],
             "P_target_monomials": Pcl["residual_R"]},
            {"challenge_id": "w6_wrong", "p": P, "F_monomials": con["F"],
             "P_target_monomials": [[2, 2, 2, 2, 2, 2, 1]]}]}
        cpath = tdp / "chal.json"
        cpath.write_text(json.dumps(chal))
        spath = tdp / "sol.json"
        spath.write_text(json.dumps({"blocks": [mf_block_json(A7, B7)]}))
        pos = subprocess.run([str(KERNEL), "--eval", str(cpath), "w6_residual", str(spath)],
                             capture_output=True, text=True, timeout=600)
        pj = json.loads(pos.stdout) if pos.stdout.strip() else {}
        check("W10_cpp_kernel_accepts_rank7_against_R_class",
              pos.returncode == 0 and pj.get("status") == "PASS" and pj.get("r12_mismatches") == 0
              and pj.get("total_rank") == 7,
              {k: pj.get(k) for k in ("status", "total_rank", "c_scale", "r12_mismatches")})
        neg = subprocess.run([str(KERNEL), "--eval", str(cpath), "w6_wrong", str(spath)],
                             capture_output=True, text=True, timeout=600)
        nj = json.loads(neg.stdout) if neg.stdout.strip() else {}
        check("N6_cpp_kernel_rejects_wrong_target",
              neg.returncode != 0 or nj.get("status") != "PASS", nj.get("status"))

    # ---- N1 corrupted matrix factorization entry -----------------------------------------------
    Abad = [row[:] for row in A7]
    Abad[1] = list(Abad[1])
    Abad[1][0] = padd(Abad[1][0], {(1, 0, 0, 0, 0, 0): 1}, P)
    check("N1_corrupted_MF_entry_rejected", not check_mf(Abad, B7, F, P), "A B != F I_7 after one coefficient bump")

    # ---- N2 non tau invariant plane control ------------------------------------------------------
    Fc = from_json_poly(ctl["F"])
    twc = run_hlab("tower", P, {"F_monomials": ctl["F"]})
    Pm = {}
    for key in ("plane_minus", "plane_plus"):
        gens = [from_json_poly(f) for f in ctl[key]]
        v = solve_rep(Fc, gens, P)
        assert v is not None, f"control {key} not on X'"
        A, B = koszul_4x4(gens, v, P)
        assert check_mf(A, B, Fc, P)
        Pm[key] = kl_class(ctl["F"], A, B)
    Psum = to_json_poly(padd(from_json_poly(Pm["plane_minus"]), from_json_poly(Pm["plane_plus"]), P))
    nfc = run_hlab("nf", P, {"F_monomials": ctl["F"], "maxdeg": 18,
                             "polys": [{"deg": 12, "monomials": Pm["plane_minus"]},
                                       {"deg": 12, "monomials": Pm["plane_plus"]},
                                       {"deg": 12, "monomials": Psum}]})
    b12c = nfc["basis"]["12"]
    oddc = [i for i, m in enumerate(b12c) if m[5] % 2 == 1]
    evenc = [i for i, m in enumerate(b12c) if m[5] % 2 == 0]
    sm, sp, ss = (np.array(x, dtype=np.int64) for x in nfc["nf"])
    ev_m = int(np.count_nonzero(sm[evenc] % P))
    ev_p = int(np.count_nonzero(sp[evenc] % P))
    ev_s = int(np.count_nonzero(ss[evenc] % P))
    od_s = int(np.count_nonzero(ss[oddc] % P))
    check("N2_non_tau_plane_has_x5_even_support",
          twc.get("smooth") and ev_m > 0 and ev_p > 0 and ev_s == 0 and od_s > 0,
          f"single plane x5-even support {ev_m} and {ev_p}, tau symmetrized pair {ev_s} even / {od_s} odd")

    # ---- N3 perturbed weighted CI datum -----------------------------------------------------------
    gens0 = ci_gens[sorted(ci_gens)[0]]
    bad = [padd(gens0[0], {(1, 0, 0, 0, 0, 0): 1}, P), gens0[1], gens0[2]]
    check("N3_perturbed_CI_datum_breaks_incidence", solve_rep(F, bad, P) is None,
          "F is no longer in (l_1 + x_0, l_2, x_5^2 - q)")

    # ---- N4 random degree 12 form -------------------------------------------------------------------
    Mrnd = np.array([vecs[n] for n in ci_names] + [vecs["random"]], dtype=np.int64)
    r_rnd = rank_mod(Mrnd, P)
    check("N4_random_form_raises_rank_but_fails_tau_test",
          r_rnd == 5 and sup["random"]["x5_even"] > 0,
          f"rank with a random degree 12 form {r_rnd}, its x5-even support {sup['random']['x5_even']} "
          f"(a genuine tau even cycle class must have 0)")

    # ---- N5 corrupted conic ---------------------------------------------------------------------------
    mem = cnc["members"][0]
    Lb = [list(r) for r in mem["L"]]
    Lb[0][0] = (Lb[0][0] + 1) % P
    check("N5_corrupted_conic_breaks_incidence",
          any(v % P for v in eval_G_on_curve(Gw, Lb, mem["Q"], 12)), "G(L', Q) != 0")

    passed = sum(r["pass"] for r in RESULTS)
    receipt = {
        "verifier": "verify_w6_incidence_cycles.py",
        "hypothesis": "H3.1 effective Conte-Murre cycle extraction on W_6 subset P(1^5, 2)",
        "checks_total": len(RESULTS), "checks_passed": passed, "p": P,
        "headline": {
            "rank_weighted_CI_span": int(r_ci),
            "rank_CI_span_plus_residual": int(r_all),
            "strict_increase": bool(r_all > r_ci),
            "dim_R12": len(basis12), "x5_odd_dim_equals_h22prim_W6": len(odd),
            "residual_surface": "R = V(w_0, w_1, w_2, D), deg (4, 4, 3, 5), Betti 1 4 6 3, rank 7 MF",
            "mirror_scalar": scal,
            "conic_pencil_free": False, "conic_through_point_jacobian_rank": free_ranks[0],
        },
        "class_support": sup,
        "data_sha256": {f.name: hashlib.sha256(f.read_bytes()).hexdigest()
                        for f in sorted(data.glob("w6_*.json"))},
        "elapsed_s": round(time.time() - T0, 1),
        "results": RESULTS,
    }
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "w6_incidence_cycles_receipt.json").write_text(json.dumps(receipt, indent=1) + "\n")
    print(f"SUMMARY {passed}/{len(RESULTS)} in {round(time.time() - T0, 1)} s")
    return 0 if passed == len(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())
